using Test
using LinearAlgebra
using StaticArrays
using Buckler

@testset "Buckler.jl" begin
    @testset "GRO I/O" begin
        # 1. Synthetic GRO with velocities (ignored), large atom numbers (touching atomname), and 9-value rectangular box
        gro_text = """
        Test bilayer frame
        3
            1POPC   NC3    1   1.234   2.345   3.456  0.1000 -0.2000  0.3000
          900POPC   GL210792  25.328   0.469   8.650
          900POPC   C4B10800  25.148   0.365   9.850
          35.00000   8.00000  20.00000   0.00000   0.00000   0.00000   0.00000   0.00000   0.00000
        """

        mktempdir() do dir
            in_path = joinpath(dir, "in.gro")
            out_path = joinpath(dir, "out.gro")
            write(in_path, gro_text)

            frame = read_gro(in_path)
            @test frame.title == "Test bilayer frame"
            @test length(frame.atoms) == 3
            @test frame.box == SVector(35.0, 8.0, 20.0)

            @test frame.atoms[1] == Atom(1, "POPC", "NC3", 1, SVector(1.234, 2.345, 3.456))
            @test frame.atoms[2] == Atom(900, "POPC", "GL2", 10792, SVector(25.328, 0.469, 8.650))
            @test frame.atoms[3] == Atom(900, "POPC", "C4B", 10800, SVector(25.148, 0.365, 9.850))

            # Round-trip write -> read
            write_gro(out_path, frame)
            roundtrip = read_gro(out_path)
            @test roundtrip.title == frame.title
            @test roundtrip.box == frame.box
            @test roundtrip.atoms == frame.atoms

            # Verify no velocities are written (atom lines have 44 chars)
            out_lines = readlines(out_path)
            @test length(out_lines) == 6
            @test length(out_lines[3]) == 44
        end

        # 2. Wrapping residue/atom IDs >= 100_000 on write
        mktempdir() do dir
            p = joinpath(dir, "wrap.gro")
            f = GroFrame("Wrap test", [Atom(100_005, "POPC", "PO4", 100_012, SVector(1.0, 2.0, 3.0))], SVector(10.0, 10.0, 10.0))
            write_gro(p, f)
            f2 = read_gro(p)
            @test f2.atoms[1].resnum == 5
            @test f2.atoms[1].atomnum == 12
        end

        # 3. Reject non-rectangular (triclinic) box
        mktempdir() do dir
            p = joinpath(dir, "triclinic.gro")
            write(
                p,
                """
                Triclinic box
                1
                    1POPC   PO4    1   1.000   2.000   3.000
                  10.0 10.0 10.0 0.0 0.0 1.5 0.0 0.0 0.0
                """,
            )
            @test_throws ArgumentError read_gro(p)
        end

        # 4. Read the real sample flat_popc.gro if present in parent directory
        sample_gro = joinpath(@__DIR__, "..", "..", "flat_popc.gro")
        if isfile(sample_gro)
            sample = read_gro(sample_gro)
            @test length(sample.atoms) == 10_800
            @test sample.box == SVector(35.0, 8.0, 20.0)
            @test sample.atoms[1] == Atom(1, "POPC", "NC3", 1, SVector(21.570, 5.882, 11.950))
            @test sample.atoms[end] == Atom(900, "POPC", "C4B", 10800, SVector(25.148, 0.365, 9.850))
        end
    end

    @testset "Bilayer PBC & Geometry" begin
        box = SVector(10.0, 8.0, 20.0)

        # 1. Bilayer split across z = 0 / Lz periodic boundary
        # Upper leaflet at z = 1.0, 2.0; lower leaflet at z = 19.0, 18.0 (midplane is at z = 0 / 20)
        split_atoms = [
            Atom(1, "POPC", "PO4", 1, SVector(2.0, 3.0, 2.0)),
            Atom(1, "POPC", "C4A", 2, SVector(2.0, 3.0, 1.0)),
            Atom(2, "POPC", "C4A", 3, SVector(5.0, 4.0, 19.0)),
            Atom(2, "POPC", "PO4", 4, SVector(5.0, 4.0, 18.0)),
        ]
        centered, z_mid = center_bilayer_z(split_atoms, box)
        @test z_mid ≈ 10.0 atol = 1e-12
        # Upper leaflet atoms should now be at z = 12.0, 11.0; lower at z = 9.0, 8.0
        @test [a.pos[3] for a in centered] ≈ [12.0, 11.0, 9.0, 8.0] atol = 1e-12

        # 2. Grouping contiguous lipids (including wrapped residue number reuse)
        wrapped_res_atoms = [
            Atom(1, "POPC", "NC3", 1, SVector(1.0, 1.0, 11.0)),
            Atom(1, "POPC", "PO4", 2, SVector(1.0, 1.0, 10.5)),
            Atom(2, "POPC", "NC3", 3, SVector(2.0, 1.0, 9.0)),
            Atom(1, "POPC", "NC3", 4, SVector(3.0, 1.0, 11.0)), # wrapped ID after 99999
        ]
        @test group_lipids(wrapped_res_atoms) == [1:2, 3:3, 4:4]

        # 3. Unwrapping a lipid split across X and Y periodic boundaries
        split_lipid = [
            Atom(1, "POPC", "PO4", 1, SVector(9.9, 7.9, 12.0)),
            Atom(1, "POPC", "C1A", 2, SVector(0.1, 0.1, 11.0)),
            Atom(1, "POPC", "C4A", 3, SVector(0.3, 0.3, 10.5)),
        ]
        whole, cog = unwrap_lipid(split_lipid, box)
        # Relative distances between atoms should be small (~0.2 nm), not ~9.8 nm
        @test norm(whole[2].pos - whole[1].pos) ≈ norm(SVector(0.2, 0.2, -1.0)) atol = 1e-12
        @test norm(whole[3].pos - whole[1].pos) ≈ norm(SVector(0.4, 0.4, -1.5)) atol = 1e-12
        # COG should be wrapped inside [0, Lx] x [0, Ly]
        @test 0.0 <= cog[1] < box[1]
        @test 0.0 <= cog[2] < box[2]
        @test cog ≈ SVector(0.1, 0.1, 11.166666666666666) atol = 1e-12

        # 4. Full extract_lipids on split-Z synthetic bilayer
        frame = GroFrame("Split Z", split_atoms, box)
        lipids, mid = extract_lipids(frame)
        @test mid ≈ 10.0 atol = 1e-12
        @test length(lipids) == 2
        @test lipids[1].leaflet == :upper
        @test lipids[1].cog ≈ SVector(2.0, 3.0, 11.5) atol = 1e-12
        @test lipids[1].projection ≈ SVector(2.0, 3.0, 10.0) atol = 1e-12
        @test lipids[2].leaflet == :lower
        @test lipids[2].cog ≈ SVector(5.0, 4.0, 8.5) atol = 1e-12
        @test lipids[2].projection ≈ SVector(5.0, 4.0, 10.0) atol = 1e-12

        # 5. Verify on real sample flat_popc.gro (450 upper + 450 lower POPC lipids)
        sample_gro = joinpath(@__DIR__, "..", "..", "flat_popc.gro")
        if isfile(sample_gro)
            sample = read_gro(sample_gro)
            lipids_popc, mid_popc = extract_lipids(sample)
            @test length(lipids_popc) == 900
            @test count(l -> l.leaflet == :upper, lipids_popc) == 450
            @test count(l -> l.leaflet == :lower, lipids_popc) == 450
            @test mid_popc ≈ 10.0 atol = 0.05
            @test all(l -> 0.0 <= l.cog[1] <= sample.box[1], lipids_popc)
            @test all(l -> 0.0 <= l.cog[2] <= sample.box[2], lipids_popc)
        end
    end

    @testset "Sine Buckle Curve" begin
        # 1. Input validation
        @test_throws ArgumentError solve_amplitude(35.0, 0.0)
        @test_throws ArgumentError solve_amplitude(35.0, -0.5)
        @test_throws ArgumentError solve_amplitude(35.0, 1.1)
        @test_throws ArgumentError solve_amplitude(-10.0, 0.9)

        # 2. Flat case (fraction == 1.0)
        flat = SineBuckle(35.0, 1.0, 10.0)
        @test flat.amplitude == 0.0
        @test flat.Lx_new == 35.0
        p_flat = map_to_buckle(flat, 12.34)
        @test p_flat.x ≈ 12.34 atol = 1e-12
        @test p_flat.z ≈ 10.0 atol = 1e-12
        @test p_flat.theta ≈ 0.0 atol = 1e-12
        @test surface_normal(flat, 12.34, :upper) ≈ SVector(0.0, 0.0, 1.0) atol = 1e-12
        @test surface_normal(flat, 12.34, :lower) ≈ SVector(0.0, 0.0, -1.0) atol = 1e-12
        @test_throws ArgumentError surface_normal(flat, 12.34, :middle)

        # 3. Total arc length matches Lx_orig for several compression fractions
        for f in (0.95, 0.9, 0.8, 0.5)
            b = SineBuckle(35.0, f, 10.0)
            @test b.Lx_new ≈ 35.0 * f atol = 1e-12
            @test b.amplitude > 0.0
            @test arc_length(b, b.Lx_new) ≈ 35.0 atol = 1e-11
        end

        # 4. Peak centered in the middle of X (x' = Lx_new / 2) and troughs at boundaries (0, Lx_new)
        b = SineBuckle(35.0, 0.9, 10.0)
        A = b.amplitude

        p0 = map_to_buckle(b, 0.0)
        @test p0.x ≈ 0.0 atol = 1e-12
        @test p0.z ≈ 10.0 - A atol = 1e-12
        @test p0.theta ≈ 0.0 atol = 1e-12

        p_q1 = map_to_buckle(b, 35.0 / 4)
        @test p_q1.x ≈ b.Lx_new / 4 atol = 1e-11
        @test p_q1.z ≈ 10.0 atol = 1e-11
        @test p_q1.theta > 0.0 # rising toward peak

        p_mid = map_to_buckle(b, 35.0 / 2)
        @test p_mid.x ≈ b.Lx_new / 2 atol = 1e-11
        @test p_mid.z ≈ 10.0 + A atol = 1e-11 # peak in the middle!
        @test p_mid.theta ≈ 0.0 atol = 1e-11

        p_q3 = map_to_buckle(b, 3 * 35.0 / 4)
        @test p_q3.x ≈ 3 * b.Lx_new / 4 atol = 1e-11
        @test p_q3.z ≈ 10.0 atol = 1e-11
        @test p_q3.theta ≈ -p_q1.theta atol = 1e-11 # falling symmetrically

        p_end = map_to_buckle(b, 35.0)
        @test p_end.x ≈ b.Lx_new atol = 1e-12
        @test p_end.z ≈ 10.0 - A atol = 1e-12
        @test p_end.theta ≈ 0.0 atol = 1e-12

        # 5. Arc-length inversion round-trip & tangent/normal orthogonality at arbitrary points
        for x in (1.7, 8.2, 17.5, 24.9, 33.1)
            pt = map_to_buckle(b, x)
            @test arc_length(b, pt.x) ≈ x atol = 1e-11

            tangent = SVector(cos(pt.theta), 0.0, sin(pt.theta))
            n_up = surface_normal(b, pt.x, :upper)
            n_down = surface_normal(b, pt.x, :lower)

            @test norm(n_up) ≈ 1.0 atol = 1e-12
            @test norm(n_down) ≈ 1.0 atol = 1e-12
            @test n_down ≈ -n_up atol = 1e-12
            @test dot(tangent, n_up) ≈ 0.0 atol = 1e-12
            @test n_up[3] > 0.0
            @test n_down[3] < 0.0
        end

        @test_throws ArgumentError map_to_buckle(b, -1.0)
        @test_throws ArgumentError map_to_buckle(b, 36.0)
    end

    @testset "Lipid Transformation & Buckle Pipeline" begin
        # 1. Rotation matrix properties & leaflet normal alignment
        b = SineBuckle(20.0, 0.85, 10.0)
        for x in (0.0, 5.0, 10.0, 15.0, 18.0)
            pt = map_to_buckle(b, x)
            R = rotation_matrix_y(pt.theta)
            @test R' * R ≈ SMatrix{3, 3, Float64}(I) atol = 1e-12
            @test det(R) ≈ 1.0 atol = 1e-12
            @test R * SVector(0.0, 0.0, 1.0) ≈ surface_normal(b, pt.x, :upper) atol = 1e-12
            @test R * SVector(0.0, 0.0, -1.0) ≈ surface_normal(b, pt.x, :lower) atol = 1e-12
        end

        # 2. Rigid-body preservation & normal alignment for both upper and lower lipids
        box = SVector(20.0, 8.0, 20.0)
        upper_atoms = [
            Atom(1, "POPC", "NC3", 1, SVector(5.0, 2.0, 12.0)),
            Atom(1, "POPC", "PO4", 2, SVector(5.2, 2.1, 11.5)),
            Atom(1, "POPC", "C4A", 3, SVector(4.8, 1.9, 10.5)),
        ]
        lower_atoms = [
            Atom(2, "POPC", "NC3", 4, SVector(5.0, 2.0, 8.0)),
            Atom(2, "POPC", "PO4", 5, SVector(5.2, 2.1, 8.5)),
            Atom(2, "POPC", "C4A", 6, SVector(4.8, 1.9, 9.5)),
        ]
        frame_pair = GroFrame("Upper+Lower pair", vcat(upper_atoms, lower_atoms), box)
        lipids_pair, z_mid = extract_lipids(frame_pair)
        @test z_mid ≈ 10.0 atol = 1e-12

        for lipid in lipids_pair
            new_atoms = transform_lipid(lipid, b)
            # Every internal pairwise distance must be preserved exactly
            for i in 1:length(new_atoms), j in (i + 1):length(new_atoms)
                d_orig = norm(lipid.atoms[i].pos - lipid.atoms[j].pos)
                d_new = norm(new_atoms[i].pos - new_atoms[j].pos)
                @test d_new ≈ d_orig atol = 1e-12
            end

            # Vector from new projection point to new COG must align with local leaflet normal
            mapped = map_to_buckle(b, lipid.projection[1])
            p_new = SVector(mapped.x, lipid.projection[2], mapped.z)
            cog_new = sum(a.pos for a in new_atoms) / length(new_atoms)
            v_new = cog_new - p_new
            @test norm(v_new) ≈ norm(lipid.cog - lipid.projection) atol = 1e-12
            @test normalize(v_new) ≈ surface_normal(b, mapped.x, lipid.leaflet) atol = 1e-12
        end

        # 3. fraction == 1.0 preserves flat bilayer centered in Z with all atoms wrapped in box
        flat_out = buckle_frame(frame_pair, 1.0)
        @test flat_out.box ≈ box atol = 1e-12
        @test sum(a.pos[3] for a in flat_out.atoms) / length(flat_out.atoms) ≈ 10.0 atol = 1e-12
        @test [a.pos for a in flat_out.atoms] ≈ [a.pos for a in frame_pair.atoms] atol = 1e-12

        # 4. Z-box auto-expansion with warning when buckle exceeds original Lz
        thin_box = SVector(20.0, 8.0, 5.0)
        thin_atoms = [
            Atom(1, "POPC", "PO4", 1, SVector(0.0, 2.0, 3.5)),   # trough upper
            Atom(2, "POPC", "PO4", 2, SVector(0.0, 2.0, 1.5)),   # trough lower
            Atom(3, "POPC", "PO4", 3, SVector(10.0, 2.0, 3.5)),  # peak upper
            Atom(4, "POPC", "PO4", 4, SVector(10.0, 2.0, 1.5)),  # peak lower
        ]
        thin_frame = GroFrame("Thin box", thin_atoms, thin_box)
        expanded = @test_logs (:warn, r"expanding box Z") buckle_frame(thin_frame, 0.7)
        @test expanded.box[3] > thin_box[3]
        zs_exp = [a.pos[3] for a in expanded.atoms]
        @test sum(zs_exp) / length(zs_exp) ≈ expanded.box[3] / 2 atol = 1e-12
        @test minimum(zs_exp) >= 0.0
        @test maximum(zs_exp) <= expanded.box[3]
        # Expanded just enough: either min touches 0 or max touches Lz_out
        @test isapprox(minimum(zs_exp), 0.0; atol = 1e-12) ||
              isapprox(maximum(zs_exp), expanded.box[3]; atol = 1e-12)

        # 5. All atoms wrapped within [0, Lx_new) x [0, Ly) x [0, Lz_out]
        edge_atoms = [
            Atom(1, "POPC", "PO4", 1, SVector(19.95, 7.95, 11.5)),
            Atom(1, "POPC", "C4A", 2, SVector(0.15, 0.15, 10.5)),
            Atom(2, "POPC", "PO4", 3, SVector(10.0, 4.0, 8.5)),
            Atom(2, "POPC", "C4A", 4, SVector(10.0, 4.0, 9.5)),
        ]
        edge_out = buckle_frame(GroFrame("Edge wrap", edge_atoms, box), 0.9)
        @test all(a -> 0.0 <= a.pos[1] < edge_out.box[1], edge_out.atoms)
        @test all(a -> 0.0 <= a.pos[2] < edge_out.box[2], edge_out.atoms)
        @test all(a -> 0.0 <= a.pos[3] <= edge_out.box[3], edge_out.atoms)

        # 6. End-to-end buckle() on real sample flat_popc.gro (90% compression)
        sample_gro = joinpath(@__DIR__, "..", "..", "flat_popc.gro")
        if isfile(sample_gro)
            mktempdir() do dir
                out_gro = joinpath(dir, "buckled_popc_90.gro")
                buckled = buckle(sample_gro, out_gro, 0.9)

                @test isfile(out_gro)
                @test length(buckled.atoms) == 10_800
                @test buckled.box ≈ SVector(31.5, 8.0, 20.0) atol = 1e-12

                # Average Z centered at Lz / 2
                mean_z = sum(a.pos[3] for a in buckled.atoms) / length(buckled.atoms)
                @test mean_z ≈ 10.0 atol = 1e-12

                # Every atom wrapped strictly inside new periodic box
                @test all(a -> 0.0 <= a.pos[1] < buckled.box[1], buckled.atoms)
                @test all(a -> 0.0 <= a.pos[2] < buckled.box[2], buckled.atoms)
                @test all(a -> 0.0 <= a.pos[3] <= buckled.box[3], buckled.atoms)

                # Peak is in the middle of X (atoms near x = Lx_new/2 have higher average Z than near x = 0)
                mid_x = buckled.box[1] / 2
                center_zs = [a.pos[3] for a in buckled.atoms if abs(a.pos[1] - mid_x) < 2.0]
                edge_zs = [a.pos[3] for a in buckled.atoms if a.pos[1] < 2.0 || a.pos[1] > buckled.box[1] - 2.0]
                @test (sum(center_zs) / length(center_zs)) > (sum(edge_zs) / length(edge_zs)) + 4.0

                # Output GRO file reads back cleanly and preserves intact molecules under PBC
                reloaded = read_gro(out_gro)
                @test length(reloaded.atoms) == 10_800
                @test reloaded.box ≈ SVector(31.5, 8.0, 20.0) atol = 1e-5
                ranges = group_lipids(reloaded.atoms)
                @test length(ranges) == 900
                # Check that every lipid is intact under minimum-image (max internal extent < 4.0 nm)
                for r in ranges
                    whole_l, _ = unwrap_lipid(@view(reloaded.atoms[r]), reloaded.box)
                    r1 = whole_l[1].pos
                    @test maximum(norm(a.pos - r1) for a in whole_l) < 4.0
                end
            end
        end
    end

    @testset "CLI" begin
        # 1. Argument parsing
        @test parse_cli_args(["-h"]).action === :help
        @test parse_cli_args(["--help"]).action === :help
        @test parse_cli_args(["-v"]).action === :version
        @test parse_cli_args(["--version"]).action === :version
        @test parse_cli_args(String[]).action === :error
        @test parse_cli_args(["only_one.gro"]).action === :error
        @test parse_cli_args(["in.gro", "out.gro", "not_a_number"]).action === :error
        @test parse_cli_args(["in.gro", "out.gro", "0.0"]).action === :error
        @test parse_cli_args(["in.gro", "out.gro", "1.5"]).action === :error
        @test parse_cli_args(["in.gro", "out.gro", "NaN"]).action === :error

        ok = parse_cli_args(["in.gro", "out.gro", "0.9"])
        @test ok.action === :run
        @test ok.input == "in.gro"
        @test ok.output == "out.gro"
        @test ok.fraction == 0.9

        # 2. Help and version output via cli_main
        out_buf = IOBuffer()
        err_buf = IOBuffer()
        @test cli_main(["--help"]; io = out_buf, err_io = err_buf) == Cint(0)
        @test occursin("Usage:", String(take!(out_buf)))
        @test isempty(String(take!(err_buf)))

        @test cli_main(["--version"]; io = out_buf, err_io = err_buf) == Cint(0)
        @test occursin("Buckler.jl v", String(take!(out_buf)))
        @test isempty(String(take!(err_buf)))

        # 3. Error handling (missing arguments, missing input file)
        @test cli_main(String[]; io = out_buf, err_io = err_buf) == Cint(1)
        @test occursin("Error:", String(take!(err_buf)))

        @test cli_main(["nonexistent_file.gro", "out.gro", "0.9"]; io = out_buf, err_io = err_buf) == Cint(1)
        @test occursin("Input file not found", String(take!(err_buf)))

        # 4. Successful end-to-end CLI run
        mktempdir() do dir
            in_path = joinpath(dir, "flat.gro")
            out_path = joinpath(dir, "buckled.gro")
            atoms = [
                Atom(1, "POPC", "PO4", 1, SVector(5.0, 2.0, 11.5)),
                Atom(1, "POPC", "C4A", 2, SVector(5.0, 2.0, 10.5)),
                Atom(2, "POPC", "PO4", 3, SVector(15.0, 2.0, 8.5)),
                Atom(2, "POPC", "C4A", 4, SVector(15.0, 2.0, 9.5)),
            ]
            write_gro(in_path, GroFrame("CLI test", atoms, SVector(20.0, 8.0, 20.0)))

            code = cli_main([in_path, out_path, "0.9"]; io = out_buf, err_io = err_buf)
            @test code == Cint(0)
            stdout_str = String(take!(out_buf))
            @test occursin("Buckled", stdout_str)
            @test occursin("18.000", stdout_str)
            @test isempty(String(take!(err_buf)))
            @test isfile(out_path)

            res = read_gro(out_path)
            @test res.box ≈ SVector(18.0, 8.0, 20.0) atol = 1e-5
            @test length(res.atoms) == 4
        end
    end
end

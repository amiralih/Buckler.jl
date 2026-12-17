using Test
import Chemfiles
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

    @testset "PDB Parsing & Bead Selection" begin
        # 1. Synthetic Martini PDB with odd-length helix (3 residues), POPC lipid, water, and ions
        martini_pdb = """
        CRYST1  360.000   80.000  190.000  90.00  90.00  90.00 P 1           1
        ATOM      1  NC3 POPC    1      10.000  20.000  30.000  1.00  0.00      MEMB
        ATOM      2  PO4 POPC    1      10.000  20.000  32.000  1.00  0.00      MEMB
        ATOM      3  GL1 POPC    1      10.000  20.000  34.000  1.00  0.00      MEMB
        ATOM      4  C1A POPC    1      10.000  20.000  36.000  1.00  0.00      MEMB
        ATOM      5  D2A POPC    1      10.000  20.000  38.000  1.00  0.00      MEMB
        ATOM      6  C4B POPC    1      10.000  20.000  40.000  1.00  0.00      MEMB
        ATOM      7  BB  LEU     1      50.000  40.000 100.000  1.00  0.00      PROA
        ATOM      8  SC1 LEU     1      51.000  40.000 100.000  1.00  0.00      PROA
        ATOM      9  BB  SER     2      55.000  40.000 101.000  1.00  0.00      PROA
        ATOM     10  SC1 SER     2      56.000  40.000 101.000  1.00  0.00      PROA
        ATOM     11  BB  ALA     3      60.000  40.000 102.000  1.00  0.00      PROA
        ATOM     12  W   W       1      15.000  15.000  15.000  1.00  0.00      WAT
        ATOM     13  NA  NA      2      25.000  25.000  25.000  1.00  0.00      IONS
        ATOM     14  CL  CL      3      35.000  35.000  35.000  1.00  0.00      IONS
        END
        """
        mktempdir() do dir
            p = joinpath(dir, "martini.pdb")
            write(p, martini_pdb)
            pdb = read_pdb(p)
            @test length(pdb.atoms) == 14
            @test pdb.box ≈ SVector(36.0, 8.0, 19.0) atol = 1e-12
            @test pdb.atoms[1].pos ≈ SVector(1.0, 2.0, 3.0) atol = 1e-12
            @test pdb.atoms[1].segid == "MEMB"
            @test select_tail_indices(pdb) == [4, 5, 6]
            @test select_helix_middle_indices(pdb) == [9]

            # Custom overrides
            @test select_tail_indices(pdb; tail_atoms = ["C4B"]) == [6]
            @test select_tail_indices(pdb; tail_atoms = r"^C\d+[AB]$", lipid_resnames = ["POPC"]) == [4, 6]
        end

        # 2. Synthetic all-atom (CHARMM36) PDB with even-length helix (4 residues), POPC, TIP3, and CA2+ ion
        allatom_pdb = """
        ATOM      1  N   POPC    1      10.000  20.000  30.000  1.00  0.00      MEMB
        ATOM      2  C11 POPC    1      10.000  20.000  31.000  1.00  0.00      MEMB
        ATOM      3  C2  POPC    1      10.000  20.000  32.000  1.00  0.00      MEMB
        ATOM      4  C21 POPC    1      10.000  20.000  33.000  1.00  0.00      MEMB
        ATOM      5  C22 POPC    1      10.000  20.000  34.000  1.00  0.00      MEMB
        ATOM      6  H2R POPC    1      10.000  20.000  34.500  1.00  0.00      MEMB
        ATOM      7 C218 POPC    1      10.000  20.000  44.000  1.00  0.00      MEMB
        ATOM      8  C31 POPC    1      11.000  20.000  33.000  1.00  0.00      MEMB
        ATOM      9  C32 POPC    1      11.000  20.000  34.000  1.00  0.00      MEMB
        ATOM     10 C316 POPC    1      11.000  20.000  42.000  1.00  0.00      MEMB
        ATOM     11  CA  LEU A   1      50.000  40.000 100.000  1.00  0.00      PROA
        ATOM     12  CA  SER A   2      54.000  40.000 101.000  1.00  0.00      PROA
        ATOM     13  CA  ALA A   3      58.000  40.000 102.000  1.00  0.00      PROA
        ATOM     14  CA  VAL A   4      62.000  40.000 103.000  1.00  0.00      PROA
        ATOM     15  OH2 TIP3    1      15.000  15.000  15.000  1.00  0.00      WAT
        ATOM     16  CA  CA      1      25.000  25.000  25.000  1.00  0.00      IONS
        END
        """
        mktempdir() do dir
            p = joinpath(dir, "allatom.pdb")
            write(p, allatom_pdb)
            pdb = read_pdb(p)
            @test pdb.box === nothing
            @test select_tail_indices(pdb) == [5, 7, 9, 10]
            # Must ignore the CA ion (atom 16) and select the 2 middle residues (atoms 12 and 13)
            @test select_helix_middle_indices(pdb) == [12, 13]
            @test select_helix_middle_indices(pdb; backbone_atom = "CA") == [12, 13]
        end

        # 3. Error handling for missing backbone / missing tails / non-rectangular box
        mktempdir() do dir
            p = joinpath(dir, "triclinic.pdb")
            write(p, "CRYST1  100.000  100.000  100.000  90.00  90.00 120.00 P 1\nATOM      1  W   W       1       1.000   1.000   1.000  1.00  0.00\nEND\n")
            @test_throws ArgumentError read_pdb(p)

            p2 = joinpath(dir, "water_only.pdb")
            write(p2, "ATOM      1  W   W       1       1.000   1.000   1.000  1.00  0.00\nEND\n")
            pdb_w = read_pdb(p2)
            @test_throws ArgumentError select_tail_indices(pdb_w)
            @test_throws ArgumentError select_helix_middle_indices(pdb_w)
        end

        # 4. Real sample.pdb in test/
        sample_pdb = joinpath(@__DIR__, "sample.pdb")
        if isfile(sample_pdb)
            pdb = read_pdb(sample_pdb)
            @test length(pdb.atoms) == 47_065
            @test pdb.box ≈ SVector(36.0, 8.0, 18.9321) atol = 1e-6
            # 1040 POPC lipids × 8 tail beads (C1A, D2A, C3A, C4A, C1B, C2B, C3B, C4B) = 8320
            tails = select_tail_indices(pdb)
            @test length(tails) == 8_320
            # 16-residue helix (even): middle residues 8 (LEU) and 9 (LEU), BB atoms 12495 and 12497
            mid = select_helix_middle_indices(pdb)
            @test mid == [12_495, 12_497]
            @test pdb.atoms[mid[1]].atomname == "BB" && pdb.atoms[mid[1]].resnum == 8
            @test pdb.atoms[mid[2]].atomname == "BB" && pdb.atoms[mid[2]].resnum == 9
        end
    end

    @testset "XTC Trajectory Reader" begin
        # 1. Synthetic 2-frame XTC round-trip verifying Å -> nm conversion, box, and steps
        mktempdir() do dir
            p = joinpath(dir, "synth.xtc")
            Chemfiles.Trajectory(p, 'w') do traj
                for (step_val, shift) in ((0, 0.0), (100, 5.0))
                    f = Chemfiles.Frame()
                    resize!(f, 3)
                    pos = Chemfiles.positions(f)
                    pos[:, 1] = [10.0 + shift, 20.0, 30.0]   # Å -> (1.0 + shift/10, 2.0, 3.0) nm
                    pos[:, 2] = [50.0, 40.0, 60.0]
                    pos[:, 3] = [90.0, 60.0, 90.0]
                    Chemfiles.set_cell!(f, Chemfiles.UnitCell([100.0, 80.0, 150.0]))
                    Chemfiles.set_step!(f, step_val)
                    write(traj, f)
                end
            end

            frames = read_xtc(p; expected_natoms = 3)
            @test length(frames) == 2
            @test frames[1].index == 1 && frames[1].step == 0
            @test frames[2].index == 2 && frames[2].step == 100
            @test frames[1].box ≈ SVector(10.0, 8.0, 15.0) atol = 1e-4
            @test frames[1].positions[:, 1] ≈ [1.0, 2.0, 3.0] atol = 1e-3
            @test frames[2].positions[:, 1] ≈ [1.5, 2.0, 3.0] atol = 1e-3

            # Streaming iterator yields identical frames
            streamed_steps = Int[]
            foreach_xtc_frame(p) do fr
                push!(streamed_steps, fr.step)
            end
            @test streamed_steps == [0, 100]

            # Atom count mismatch raises ArgumentError
            @test_throws ArgumentError read_xtc(p; expected_natoms = 5)
            @test_throws ArgumentError read_xtc(joinpath(dir, "missing.xtc"))

            # Non-rectangular unit cell rejected
            p_tri = joinpath(dir, "triclinic.xtc")
            Chemfiles.Trajectory(p_tri, 'w') do traj
                f = Chemfiles.Frame()
                resize!(f, 1)
                Chemfiles.positions(f)[:, 1] = [10.0, 10.0, 10.0]
                Chemfiles.set_cell!(f, Chemfiles.UnitCell([100.0, 100.0, 100.0], [90.0, 90.0, 120.0]))
                write(traj, f)
            end
            @test_throws ArgumentError read_xtc(p_tri)
        end

        # 2. Real sample.xtc in test/
        sample_xtc = joinpath(@__DIR__, "sample.xtc")
        if isfile(sample_xtc)
            nframes = 0
            first_box = SVector(0.0, 0.0, 0.0)
            foreach_xtc_frame(sample_xtc; expected_natoms = 47_065) do fr
                nframes += 1
                if nframes == 1
                    first_box = fr.box
                end
            end
            @test nframes == 41
            @test first_box ≈ SVector(36.0, 8.0, 18.9425) atol = 1e-3
        end
    end

    @testset "Frame Binning & Helix Midpoint" begin
        # 1. Default nbins rounding
        @test default_nbins(36.0) == 36
        @test default_nbins(35.6) == 36
        @test default_nbins(35.4) == 35
        @test_throws ArgumentError default_nbins(0.0)

        # 2. Exact binning on a known cosine profile with Z-PBC wrapping across z = 0 / Lz
        Lx, Ly, Lz = 10.0, 8.0, 12.0
        N = 10
        # Place 2 tail beads per bin symmetrically offset in Z around z_true(x) = 0.2 + 2.5*cos(2πx/Lx)
        # Note: near the trough (x ≈ 5), z_true ≈ -2.3 wraps to ~9.7, crossing z = 0 / 12!
        pos = Matrix{Float64}(undef, 3, 2N)
        for b in 1:N
            xc = (b - 0.5) * (Lx / N)
            zt = 0.2 + 2.5 * cos(2π * xc / Lx)
            pos[:, 2b - 1] = [xc - 0.1, 1.0, mod(zt - 0.4, Lz)]
            pos[:, 2b]     = [xc + 0.1, 2.0, mod(zt + 0.4, Lz)]
        end
        prof = bin_tail_profile(pos, SVector(Lx, Ly, Lz), collect(1:(2N)))
        @test prof.nbins == 10
        @test prof.x ≈ [(b - 0.5) for b in 1:10] atol = 1e-12
        @test all(==(2), prof.counts)
        # Unwrapped binned Z must match z_true(x) up to a constant integer multiple of Lz
        z_true = [0.2 + 2.5 * cos(2π * xc / Lx) for xc in prof.x]
        diffs = prof.z .- z_true
        @test maximum(diffs) - minimum(diffs) < 1e-12

        # 3. Empty bins are skipped cleanly; negative / >Lx X coords wrap properly
        pos_sparse = [
            -0.5  2.5  10.5;
             1.0  1.0   1.0;
             5.0  7.0   6.0
        ]
        # -0.5 wraps to 9.5 (bin 10), 2.5 -> bin 3, 10.5 wraps to 0.5 (bin 1)
        prof_sp = bin_tail_profile(pos_sparse, SVector(10.0, 8.0, 20.0), [1, 2, 3]; nbins = 10)
        @test prof_sp.x ≈ [0.5, 2.5, 9.5] atol = 1e-12
        @test prof_sp.z ≈ [6.0, 7.0, 5.0] atol = 1e-12
        @test prof_sp.counts == [1, 1, 1]

        # 4. Helix middle (X, Z): odd (1 index), even (2 indices normal), even (straddling X and Z PBC)
        hbox = SVector(36.0, 8.0, 20.0)
        hpos = [
            12.3  35.8   0.4  -1.0;
             4.0   4.0   4.0   4.0;
            10.0  19.7   0.5  -0.5
        ]
        @test helix_middle_xz(hpos, [1], hbox) ≈ SVector(12.3, 10.0) atol = 1e-12
        @test helix_middle_xz(hpos, [4], hbox) ≈ SVector(35.0, 19.5) atol = 1e-12
        @test helix_middle_xz(hpos, [1, 3], hbox) ≈ SVector(6.35, 5.25) atol = 1e-12
        # Straddling X PBC (35.8 & 0.4 -> 0.1) and Z PBC (19.7 & 0.5 -> 0.1)
        @test helix_middle_xz(hpos, [2, 3], hbox) ≈ SVector(0.1, 0.1) atol = 1e-12
        @test_throws ArgumentError helix_middle_xz(hpos, Int[], hbox)
        @test_throws ArgumentError helix_middle_xz(hpos, [1, 2, 3], hbox)
    end

    @testset "Fourier Curve Fitting and Curvature" begin
        # 1. Exact analytical sinusoidal buckle: z(x) = 10 - A*cos(k*x), k = 2π/Lx
        #    Crest at x = Lx/2 (κ = +A*k^2 > 0), trough at x = 0 (κ = -A*k^2 < 0),
        #    inflection at x = Lx/4 and 3Lx/4 (κ = 0)
        Lx = 36.0
        A = 4.5
        k = 2π / Lx
        N = 36
        xs = [(b - 0.5) * (Lx / N) for b in 1:N]
        zs = [10.0 - A * cos(k * x) for x in xs]
        prof = BinnedProfile(xs, zs, fill(100, N), Lx, N)

        exact_kappa(x) = begin
            dz = A * k * sin(k * x)
            d2z = A * k^2 * cos(k * x)
            -d2z / (1.0 + dz^2)^1.5
        end

        fcurve = fit_fourier_curve(prof; max_mode = 3)
        @test fcurve isa FourierProfileCurve

        # Upper-leaflet sign convention: crest > 0, trough < 0, inflection == 0
        @test curve_curvature(fcurve, Lx / 2) ≈ +A * k^2 atol = 1e-12
        @test curve_curvature(fcurve, 0.0) ≈ -A * k^2 atol = 1e-12
        @test curve_curvature(fcurve, Lx / 4) ≈ 0.0 atol = 1e-12
        @test curve_curvature(fcurve, 3Lx / 4) ≈ 0.0 atol = 1e-12

        # Accurate across all X, including slopes and periodic boundary x = 0 / Lx
        for x in (0.0, 3.7, 9.0, 14.2, 18.0, 27.0, 35.9, Lx)
            @test curve_height(fcurve, x) ≈ 10.0 - A * cos(k * x) atol = 1e-12
            @test curve_curvature(fcurve, x) ≈ exact_kappa(x) atol = 1e-12
            @test curve_curvature(fcurve, x) ≈ curve_curvature(fcurve, x + Lx) atol = 1e-12
        end

        # 2. Multi-harmonic profile (k=1 + k=2 + k=3): Fourier K=3 recovers it exactly
        z_multi(x) = 8.0 - 4.0 * cos(k * x) + 0.4 * sin(2k * x) - 0.3 * cos(3k * x)
        dz_multi(x) = 4.0 * k * sin(k * x) + 0.8 * k * cos(2k * x) + 0.9 * k * sin(3k * x)
        d2z_multi(x) = 4.0 * k^2 * cos(k * x) - 1.6 * k^2 * sin(2k * x) + 2.7 * k^2 * cos(3k * x)
        prof_m = BinnedProfile(xs, [z_multi(x) for x in xs], fill(50, N), Lx, N)
        fm = fit_fourier_curve(prof_m; max_mode = 3)
        for x in (1.2, 11.5, 19.3, 31.8)
            k_true = -d2z_multi(x) / (1.0 + dz_multi(x)^2)^1.5
            @test curve_curvature(fm, x) ≈ k_true atol = 1e-12
        end

        # 3. Flat membrane has identically zero curvature
        prof_flat = BinnedProfile(xs, fill(9.5, N), fill(50, N), Lx, N)
        @test abs(curve_curvature(fit_fourier_curve(prof_flat), 12.3)) < 1e-12

        # 4. High-frequency noise rejection: Fourier K=3 cleanly filters out k=8 ripple
        zs_noisy = [10.0 - A * cos(k * x) + 0.15 * cos(8k * x) for x in xs]
        prof_noisy = BinnedProfile(xs, zs_noisy, fill(50, N), Lx, N)
        k_f = curve_curvature(fit_fourier_curve(prof_noisy; max_mode = 3), Lx / 2)
        @test abs(k_f - (+A * k^2)) < 1e-12

        # 5. Closest point on curve in X–Z plane (normal projection)
        #    Place a point offset by h = 2.0 nm along the exact outward normal at x0 on the slope:
        #    (x_h, z_h) = (x0 - h*sin(θ), z(x0) + h*cos(θ)) -> closest_curve_x must recover x0 exactly!
        for x0 in (0.0, 5.5, 9.0, 18.0, 25.0, 35.2)
            z0 = curve_height(fcurve, x0)
            dz0, _ = curve_derivatives(fcurve, x0)
            θ = atan(dz0)
            h = 2.0
            xh = mod(x0 - h * sin(θ), Lx)
            zh = z0 + h * cos(θ)
            x_star = closest_curve_x(fcurve, xh, zh)
            # Periodic distance between x_star and x0 must be ~0
            dx_err = (x_star - x0) - Lx * round((x_star - x0) / Lx)
            @test abs(dx_err) < 1e-10
            # Verify orthogonality: vector from curve to helix is perpendicular to tangent (1, z')
            dx_vec = (xh - x_star) - Lx * round((xh - x_star) / Lx)
            dz_vec = zh - curve_height(fcurve, x_star)
            dz_star, _ = curve_derivatives(fcurve, x_star)
            @test abs(dx_vec + dz_vec * dz_star) < 1e-10
        end

        # Verify Z-PBC branch alignment (shifting zh by ±Lz gives the identical closest X)
        x0_pbc = 24.0
        z0_pbc = curve_height(fcurve, x0_pbc)
        dz0_pbc, _ = curve_derivatives(fcurve, x0_pbc)
        θ_pbc = atan(dz0_pbc)
        xh_pbc = mod(x0_pbc - 2.0 * sin(θ_pbc), Lx)
        zh_pbc = z0_pbc + 2.0 * cos(θ_pbc)
        @test closest_curve_x(fcurve, xh_pbc, zh_pbc - 20.0; Lz = 20.0) ≈ x0_pbc atol = 1e-10
        @test closest_curve_x(fcurve, xh_pbc, zh_pbc + 20.0; Lz = 20.0) ≈ x0_pbc atol = 1e-10

        # Flat membrane: closest X is always x_h
        f_flat = fit_fourier_curve(prof_flat)
        @test closest_curve_x(f_flat, 14.7, 13.0) ≈ 14.7 atol = 1e-12

        # 6. Error handling
        @test_throws ArgumentError fit_fourier_curve(prof; max_mode = 0)
        tiny_prof = BinnedProfile([1.0, 2.0, 3.0], [1.0, 2.0, 1.0], [1, 1, 1], 4.0, 4)
        @test_throws ArgumentError fit_fourier_curve(tiny_prof; max_mode = 2)
    end

    @testset "Multi-Trajectory Curvature Pipeline" begin
        # 1. End-to-end synthetic Martini multi-trajectory test with exact analytical buckle
        #    z(x) = 10 - A*cos(2πx/Lx), Lx = 20 nm, A = 3 nm, k = 2π/20
        Lx, Ly, Lz = 20.0, 8.0, 20.0
        A = 3.0
        k = 2π / Lx
        nbins_synth = 20

        mktempdir() do dir
            pdb_path = joinpath(dir, "martini.pdb")
            xtc1_path = joinpath(dir, "traj1.xtc")
            xtc2_path = joinpath(dir, "traj2.xtc")
            out_path = joinpath(dir, "curvatures.txt")

            # 20 POPC lipids (each PO4 + C4A) + 3-residue helix (odd -> middle residue #2) + 1 water
            open(pdb_path, "w") do io
                println(io, "CRYST1  200.000   80.000  200.000  90.00  90.00  90.00 P 1           1")
                idx = 0
                for b in 1:nbins_synth
                    xc = (b - 0.5) * 10.0  # Å
                    idx += 1
                    println(io, "ATOM  $(lpad(idx, 5))  PO4 POPC $(lpad(b, 4))    $(lpad(round(xc; digits=3), 8))  40.000 120.000  1.00  0.00      MEMB")
                    idx += 1
                    println(io, "ATOM  $(lpad(idx, 5))  C4A POPC $(lpad(b, 4))    $(lpad(round(xc; digits=3), 8))  40.000 100.000  1.00  0.00      MEMB")
                end
                for r in 1:3
                    idx += 1
                    println(io, "ATOM  $(lpad(idx, 5))  BB  LEU  $(lpad(r, 4))     100.000  40.000 150.000  1.00  0.00      PROA")
                end
                idx += 1
                println(io, "ATOM  $(lpad(idx, 5))  W   W       1      10.000  10.000  10.000  1.00  0.00      WAT")
                println(io, "END")
            end

            natoms = 2 * nbins_synth + 4
            # Place the middle helix bead offset by h = 2.0 nm along the outward upper normal
            # at each target x0 on z(x) = 10 - A*cos(k*x), so the closest point on the curve
            # in the X-Z plane is guaranteed to be x0 (even on steep slopes where x_helix != x0).
            function write_synth_xtc(path, target_x0s_nm)
                Chemfiles.Trajectory(path, 'w') do traj
                    for (fi, x0) in enumerate(target_x0s_nm)
                        f = Chemfiles.Frame()
                        resize!(f, natoms)
                        pos = Chemfiles.positions(f)
                        for b in 1:nbins_synth
                            xc = (b - 0.5) * (Lx / nbins_synth)
                            zt = 10.0 - A * cos(k * xc)
                            # PO4 headgroup (ignored) and C4A tail bead (used), in Å
                            pos[:, 2b - 1] = [xc * 10.0, 40.0, (zt + 2.0) * 10.0]
                            pos[:, 2b]     = [xc * 10.0, 40.0, zt * 10.0]
                        end
                        z0 = 10.0 - A * cos(k * x0)
                        θ = atan(A * k * sin(k * x0))
                        h = 2.0
                        xh = mod(x0 - h * sin(θ), Lx)
                        zh = z0 + h * cos(θ)
                        # 3 helix BB beads: middle is residue 2 at (xh, zh)
                        pos[:, 2nbins_synth + 1] = [(xh - 0.4) * 10.0, 40.0, zh * 10.0]
                        pos[:, 2nbins_synth + 2] = [xh * 10.0,         40.0, zh * 10.0]
                        pos[:, 2nbins_synth + 3] = [(xh + 0.4) * 10.0, 40.0, zh * 10.0]
                        # Water bead
                        pos[:, natoms] = [10.0, 10.0, 10.0]
                        Chemfiles.set_cell!(f, Chemfiles.UnitCell([Lx * 10.0, Ly * 10.0, Lz * 10.0]))
                        Chemfiles.set_step!(f, fi)
                        write(traj, f)
                    end
                end
            end

            # traj1: helix at crest (x = 10 -> +A*k^2) and inflection (x = 5 -> 0)
            write_synth_xtc(xtc1_path, [10.0, 5.0])
            # traj2: helix at trough (x = 0 -> -A*k^2)
            write_synth_xtc(xtc2_path, [0.0])

            ks = analyze_curvature(pdb_path, [xtc1_path, xtc2_path], out_path)
            @test length(ks) == 3
            @test ks[1] ≈ +A * k^2 atol = 1e-4
            @test ks[2] ≈ 0.0 atol = 1e-4
            @test ks[3] ≈ -A * k^2 atol = 1e-4

            # Verify plain-text file output (one value per line)
            lines = readlines(out_path)
            @test length(lines) == 3
            @test parse.(Float64, lines) ≈ ks atol = 1e-7

            # Empty xtc list rejected
            @test_throws ArgumentError trajectory_curvatures(pdb_path, String[])
        end

        # 2. End-to-end synthetic all-atom test (CA backbone, C22 tail carbons, CA2+ ion)
        mktempdir() do dir
            pdb_path = joinpath(dir, "allatom.pdb")
            xtc_path = joinpath(dir, "allatom.xtc")
            open(pdb_path, "w") do io
                idx = 0
                for b in 1:nbins_synth
                    xc = (b - 0.5) * 10.0
                    idx += 1
                    println(io, "ATOM  $(lpad(idx, 5))  C22 POPC $(lpad(b, 4))    $(lpad(round(xc; digits=3), 8))  40.000 100.000  1.00  0.00      MEMB")
                end
                # 2-residue helix (even -> midpoint of residues 1 and 2) + 1 CA ion (ignored)
                idx += 1
                println(io, "ATOM  $(lpad(idx, 5))  CA  LEU A   1      98.000  40.000 150.000  1.00  0.00      PROA")
                idx += 1
                println(io, "ATOM  $(lpad(idx, 5))  CA  SER A   2     102.000  40.000 150.000  1.00  0.00      PROA")
                idx += 1
                println(io, "ATOM  $(lpad(idx, 5))  CA  CA      1      10.000  10.000  10.000  1.00  0.00      IONS")
                println(io, "END")
            end

            natoms = nbins_synth + 3
            Chemfiles.Trajectory(xtc_path, 'w') do traj
                f = Chemfiles.Frame()
                resize!(f, natoms)
                pos = Chemfiles.positions(f)
                for b in 1:nbins_synth
                    xc = (b - 0.5) * (Lx / nbins_synth)
                    zt = 10.0 - A * cos(k * xc)
                    pos[:, b] = [xc * 10.0, 40.0, zt * 10.0]
                end
                # Even helix straddling crest x = 10.0 nm (9.8 and 10.2 nm)
                pos[:, nbins_synth + 1] = [98.0, 40.0, 150.0]
                pos[:, nbins_synth + 2] = [102.0, 40.0, 150.0]
                pos[:, nbins_synth + 3] = [10.0, 10.0, 10.0]
                Chemfiles.set_cell!(f, Chemfiles.UnitCell([Lx * 10.0, Ly * 10.0, Lz * 10.0]))
                write(traj, f)
            end

            ks_aa = trajectory_curvatures(pdb_path, xtc_path)
            @test length(ks_aa) == 1
            @test ks_aa[1] ≈ +A * k^2 atol = 1e-4
        end

        # 3. Real sample.pdb + sample.xtc integration test (single & multi-trajectory)
        sample_pdb = joinpath(@__DIR__, "sample.pdb")
        sample_xtc = joinpath(@__DIR__, "sample.xtc")
        if isfile(sample_pdb) && isfile(sample_xtc)
            mktempdir() do dir
                out1 = joinpath(dir, "sample_fourier.txt")
                out2 = joinpath(dir, "sample_multi.txt")

                ks_f = analyze_curvature(sample_pdb, sample_xtc, out1)
                @test length(ks_f) == 41
                @test all(isfinite, ks_f)
                @test length(readlines(out1)) == 41

                # Multi-trajectory concatenation produces 2 * 41 = 82 values
                ks_multi = analyze_curvature(sample_pdb, [sample_xtc, sample_xtc], out2)
                @test length(ks_multi) == 82
                @test ks_multi[1:41] == ks_f
                @test ks_multi[42:82] == ks_f
                @test length(readlines(out2)) == 82
            end
        end
    end

    @testset "CLI Subcommands (buckle & curvature)" begin
        # 1. Explicit `buckle` subcommand parsing
        ok_b = parse_cli_args(["buckle", "in.gro", "out.gro", "0.85"])
        @test ok_b.action === :run
        @test ok_b.input == "in.gro"
        @test ok_b.output == "out.gro"
        @test ok_b.fraction == 0.85
        @test parse_cli_args(["buckle", "--help"]).action === :help
        @test parse_cli_args(["buckle", "in.gro"]).action === :error

        # 2. `curvature` subcommand parsing
        @test parse_cli_args(["curvature"]).action === :error
        @test parse_cli_args(["curvature", "--help"]).action === :help
        @test parse_cli_args(["curvature", "top.pdb", "t1.xtc"]).action === :error  # missing -o
        @test parse_cli_args(["curvature", "top.pdb", "-o", "out.txt"]).action === :error  # missing xtc
        @test parse_cli_args(["curvature", "top.pdb", "t1.xtc", "-o", "out.txt", "-n", "0"]).action === :error
        @test parse_cli_args(["curvature", "top.pdb", "t1.xtc", "-o", "out.txt", "--max-mode", "0"]).action === :error
        @test parse_cli_args(["curvature", "top.pdb", "t1.xtc", "-o", "out.txt", "--unknown"]).action === :error

        ok_c = parse_cli_args([
            "curvature", "top.pdb", "t1.xtc", "t2.xtc",
            "-o", "curv.txt",
            "--nbins=40",
            "--max-mode", "4",
            "--backbone", "CA",
            "--tail-atoms", "C22,C32",
            "--lipid-resnames", "POPC,POPE",
            "--chain", "A",
            "--segid", "PROA",
        ])
        @test ok_c.action === :curvature
        @test ok_c.pdb == "top.pdb"
        @test ok_c.xtcs == ["t1.xtc", "t2.xtc"]
        @test ok_c.output == "curv.txt"
        @test ok_c.nbins == 40
        @test ok_c.max_mode == 4
        @test ok_c.backbone_atom == "CA"
        @test ok_c.tail_atoms == ["C22", "C32"]
        @test ok_c.lipid_resnames == ["POPC", "POPE"]
        @test ok_c.chain == "A"
        @test ok_c.segid == "PROA"

        # 3. End-to-end `cli_main` for `curvature` on sample.pdb + sample.xtc
        out_buf = IOBuffer()
        err_buf = IOBuffer()
        @test cli_main(["curvature", "missing.pdb", "missing.xtc", "-o", "out.txt"]; io = out_buf, err_io = err_buf) == Cint(1)
        @test occursin("PDB file not found", String(take!(err_buf)))

        sample_pdb = joinpath(@__DIR__, "sample.pdb")
        sample_xtc = joinpath(@__DIR__, "sample.xtc")
        if isfile(sample_pdb) && isfile(sample_xtc)
            mktempdir() do dir
                out_file = joinpath(dir, "cli_curv.txt")
                code = cli_main(
                    ["curvature", sample_pdb, sample_xtc, sample_xtc, "-o", out_file];
                    io = out_buf,
                    err_io = err_buf,
                )
                @test code == Cint(0)
                @test isempty(String(take!(err_buf)))
                stdout_str = String(take!(out_buf))
                @test occursin("Wrote 82 curvature values", stdout_str)
                @test isfile(out_file)
                @test length(readlines(out_file)) == 82
            end
        end
    end
end

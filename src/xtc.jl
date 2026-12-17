"""
    TrajectoryFrame

A single coordinate frame read from an `.xtc` trajectory file.

# Fields
- `index::Int`: 1-based frame index within the trajectory
- `step::Int`: simulation step recorded in the frame header
- `positions::Matrix{Float64}`: `3 × N` atomic coordinates `(x, y, z)` in nanometers
- `box::SVector{3, Float64}`: rectangular box lengths `(Lx, Ly, Lz)` in nanometers
"""
struct TrajectoryFrame
    index::Int
    step::Int
    positions::Matrix{Float64}
    box::SVector{3, Float64}
end

"""
    foreach_xtc_frame(f, path::AbstractString; expected_natoms::Union{Nothing, Int} = nothing)

Stream frames sequentially from a GROMACS `.xtc` trajectory file at `path`, invoking
`f(frame::TrajectoryFrame)` on each frame.

Coordinates and rectangular box lengths are converted from Chemfiles' internal Ångström
representation to **nanometers** (`× 0.1`). Throws `ArgumentError` if the file does not
exist, contains a non-rectangular (triclinic) unit cell, or has an atom count different from
`expected_natoms` (when provided).
"""
function foreach_xtc_frame(
    f,
    path::AbstractString;
    expected_natoms::Union{Nothing, Int} = nothing,
)::Nothing
    isfile(path) || throw(ArgumentError("XTC file not found: '$path'."))

    Chemfiles.Trajectory(String(path), 'r') do traj
        nframes = length(traj)
        cf = Chemfiles.Frame()
        for idx in 1:nframes
            Chemfiles.read!(traj, cf)
            cell = Chemfiles.UnitCell(cf)
            angs = Chemfiles.angles(cell)
            if any(a -> abs(a - 90.0) > 1e-2, angs)
                throw(
                    ArgumentError(
                        "Non-rectangular unit cell in '$path' frame $idx (angles = $(Tuple(angs))); only orthorhombic boxes are supported.",
                    ),
                )
            end
            lens = Chemfiles.lengths(cell)
            box = SVector{3, Float64}(lens[1] * 0.1, lens[2] * 0.1, lens[3] * 0.1)
            all(>(0.0), box) || throw(
                ArgumentError("Unit cell lengths must be positive in '$path' frame $idx, got $box nm."),
            )

            raw_pos = Chemfiles.positions(cf)
            natoms = size(raw_pos, 2)
            if expected_natoms !== nothing && natoms != expected_natoms
                throw(
                    ArgumentError(
                        "Atom count mismatch in '$path' frame $idx: XTC has $natoms atoms, expected $expected_natoms.",
                    ),
                )
            end

            pos_nm = Matrix{Float64}(undef, 3, natoms)
            @inbounds for j in 1:natoms
                pos_nm[1, j] = raw_pos[1, j] * 0.1
                pos_nm[2, j] = raw_pos[2, j] * 0.1
                pos_nm[3, j] = raw_pos[3, j] * 0.1
            end

            frame = TrajectoryFrame(idx, Int(Chemfiles.step(cf)), pos_nm, box)
            f(frame)
        end
    end
    return nothing
end

"""
    read_xtc(path::AbstractString; expected_natoms::Union{Nothing, Int} = nothing) -> Vector{TrajectoryFrame}

Read all frames from a GROMACS `.xtc` trajectory file into memory with coordinates and box
dimensions in nanometers. For large trajectories, prefer [`foreach_xtc_frame`](@ref).
"""
function read_xtc(
    path::AbstractString;
    expected_natoms::Union{Nothing, Int} = nothing,
)::Vector{TrajectoryFrame}
    frames = TrajectoryFrame[]
    foreach_xtc_frame(path; expected_natoms = expected_natoms) do frame
        push!(frames, frame)
    end
    return frames
end

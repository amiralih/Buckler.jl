"""
    Atom

A single atom (or coarse-grained bead) record from a GROMACS `.gro` file.

# Fields
- `resnum::Int`: residue number
- `resname::String`: residue name (up to 5 characters in `.gro` format)
- `atomname::String`: atom/bead name (up to 5 characters in `.gro` format)
- `atomnum::Int`: atom serial number
- `pos::SVector{3, Float64}`: `(x, y, z)` coordinates in nanometers
"""
struct Atom
    resnum::Int
    resname::String
    atomname::String
    atomnum::Int
    pos::SVector{3, Float64}
end

"""
    GroFrame

Contents of a GROMACS `.gro` structure file with a rectangular simulation box.

# Fields
- `title::String`: title line from the `.gro` header
- `atoms::Vector{Atom}`: ordered list of atoms
- `box::SVector{3, Float64}`: rectangular box lengths `(Lx, Ly, Lz)` in nanometers
"""
struct GroFrame
    title::String
    atoms::Vector{Atom}
    box::SVector{3, Float64}
end

"""
    read_gro(path::AbstractString) -> GroFrame

Read a GROMACS `.gro` file using fixed-width columns (ignoring any velocity columns).
Supports both 3-value and 9-value box lines, requiring a rectangular (orthorhombic) box
with positive dimensions.
"""
function read_gro(path::AbstractString)::GroFrame
    lines = readlines(path)
    length(lines) >= 3 || throw(ArgumentError("Invalid GRO file '$path': fewer than 3 lines."))

    title = lines[1]
    natoms = parse(Int, strip(lines[2]))
    natoms >= 0 || throw(ArgumentError("Invalid atom count $natoms in GRO file '$path'."))
    length(lines) >= natoms + 3 || throw(
        ArgumentError("GRO file '$path' declares $natoms atoms, but only has $(length(lines)) lines."),
    )

    atoms = Vector{Atom}(undef, natoms)
    for i in 1:natoms
        line = lines[i + 2]
        ncodeunits(line) >= 44 || throw(
            ArgumentError("GRO atom line $(i + 2) in '$path' is shorter than 44 characters: '$line'"),
        )
        resnum = parse(Int, strip(SubString(line, 1, 5)))
        resname = String(strip(SubString(line, 6, 10)))
        atomname = String(strip(SubString(line, 11, 15)))
        atomnum = parse(Int, strip(SubString(line, 16, 20)))
        x = parse(Float64, strip(SubString(line, 21, 28)))
        y = parse(Float64, strip(SubString(line, 29, 36)))
        z = parse(Float64, strip(SubString(line, 37, 44)))
        atoms[i] = Atom(resnum, resname, atomname, atomnum, SVector{3, Float64}(x, y, z))
    end

    box_vals = parse.(Float64, split(lines[natoms + 3]))
    if length(box_vals) == 3
        box = SVector{3, Float64}(box_vals[1], box_vals[2], box_vals[3])
    elseif length(box_vals) == 9
        if any(v -> abs(v) > 1e-12, @view box_vals[4:9])
            throw(
                ArgumentError(
                    "Triclinic (non-rectangular) boxes are not supported; off-diagonal box components must be zero.",
                ),
            )
        end
        box = SVector{3, Float64}(box_vals[1], box_vals[2], box_vals[3])
    else
        throw(
            ArgumentError(
                "Invalid GRO box line in '$path': expected 3 or 9 values, got $(length(box_vals)).",
            ),
        )
    end

    all(>(0.0), box) || throw(ArgumentError("GRO box dimensions must be positive, got $box."))

    return GroFrame(title, atoms, box)
end

"""
    write_gro(path::AbstractString, frame::GroFrame)

Write a `GroFrame` to a GROMACS `.gro` file using standard fixed-width formatting
(without velocities). Residue and atom numbers are wrapped modulo `100_000` per the
`.gro` specification.
"""
function write_gro(path::AbstractString, frame::GroFrame)::Nothing
    open(path, "w") do io
        println(io, frame.title)
        @printf(io, "%5d\n", length(frame.atoms))
        for atom in frame.atoms
            resnum = mod(atom.resnum, 100_000)
            atomnum = mod(atom.atomnum, 100_000)
            resname = first(atom.resname, 5)
            atomname = first(atom.atomname, 5)
            @printf(
                io,
                "%5d%-5s%5s%5d%8.3f%8.3f%8.3f\n",
                resnum,
                resname,
                atomname,
                atomnum,
                atom.pos[1],
                atom.pos[2],
                atom.pos[3],
            )
        end
        @printf(io, "%10.5f%10.5f%10.5f\n", frame.box[1], frame.box[2], frame.box[3])
    end
    return nothing
end

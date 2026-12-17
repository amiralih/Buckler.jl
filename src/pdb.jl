"""
    PdbAtom

A single atom (or coarse-grained bead) record parsed from a `.pdb` topology file.

# Fields
- `index::Int`: 1-based sequential atom index (matching trajectory coordinate order)
- `atomnum::Int`: atom serial number from columns 7–11 (falls back to `index` if non-decimal)
- `atomname::String`: trimmed atom/bead name (columns 13–16)
- `resname::String`: trimmed residue name (columns 18–21)
- `chain::String`: trimmed chain identifier (column 22)
- `resnum::Int`: residue sequence number from columns 23–26 (falls back to `0` if non-decimal)
- `segid::String`: trimmed segment identifier (columns 73–76, empty if absent)
- `pos::SVector{3, Float64}`: `(x, y, z)` coordinates in nanometers
"""
struct PdbAtom
    index::Int
    atomnum::Int
    atomname::String
    resname::String
    chain::String
    resnum::Int
    segid::String
    pos::SVector{3, Float64}
end

"""
    PdbStructure

Parsed topology and coordinates from the first model of a `.pdb` file.

# Fields
- `atoms::Vector{PdbAtom}`: ordered list of atoms
- `box::Union{SVector{3, Float64}, Nothing}`: rectangular box lengths `(Lx, Ly, Lz)` in
  nanometers from `CRYST1`, or `nothing` if absent
"""
struct PdbStructure
    atoms::Vector{PdbAtom}
    box::Union{SVector{3, Float64}, Nothing}
end

const PROTEIN_RESNAMES = Set([
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
    # Common protonation / force-field variants & terminal caps
    "HSD", "HSE", "HSP", "HID", "HIE", "HIP", "CYX", "CYM", "ASH", "GLH",
    "LYN", "NLE", "MSE", "SEC", "PYL", "ACE", "NME", "NMA",
])

const WATER_RESNAMES = Set([
    "W", "WF", "PW", "WN", "WP", "WM",
    "SOL", "WAT", "HOH", "TIP3", "TIP4", "TIP5", "SPC", "SPCE", "OPC", "TP3", "T3P", "T4P",
])

const ION_RESNAMES = Set([
    "NA", "CL", "K", "CA", "MG", "ZN", "LI", "CS", "RB", "BR", "I", "F",
    "SOD", "CLA", "POT", "CAL", "MG2", "ZN2", "NA+", "CL-", "K+", "CA2+", "MG2+",
    "ION", "IONS",
])

# Martini acyl-chain beads: e.g. C1A, D2A, C3A, C4A, C1B, C2B, T1A, F1A, C1C, C4D
const MARTINI_TAIL_REGEX = r"^[CDTF]\d+[A-D]$"

# All-atom acyl-chain carbons:
# - CHARMM36 / Slipids: C22..C229 (sn-2), C32..C329 (sn-1); excludes glycerol C1..C3,
#   choline headgroup C11..C15, and carbonyls C21/C31
# - GROMOS / OPLS / AMBER style named chain carbons: CA1..CA29, CB1..CB29
const ALLATOM_TAIL_REGEX = r"^(?:C[23](?:[2-9]|[12]\d)|C[AB]\d+)$"

@inline function _pdb_slice(line::AbstractString, first_col::Int, last_col::Int)::SubString{String}
    n = ncodeunits(line)
    first_col > n && return SubString("", 1, 0)
    return SubString(String(line), first_col, min(last_col, n))
end

"""
    read_pdb(path::AbstractString) -> PdbStructure

Read the first model of a `.pdb` file, extracting `ATOM`/`HETATM` records and an optional
orthorhombic `CRYST1` box. Coordinates and box dimensions are converted from Ångströms to
nanometers (`× 0.1`).
"""
function read_pdb(path::AbstractString)::PdbStructure
    isfile(path) || throw(ArgumentError("PDB file not found: '$path'."))

    atoms = PdbAtom[]
    box::Union{SVector{3, Float64}, Nothing} = nothing

    open(path, "r") do io
        for line in eachline(io)
            if startswith(line, "ENDMDL")
                break
            elseif startswith(line, "CRYST1")
                ncodeunits(line) >= 33 || throw(
                    ArgumentError("Invalid CRYST1 record in '$path': '$line'"),
                )
                a = parse(Float64, strip(_pdb_slice(line, 7, 15))) * 0.1
                b = parse(Float64, strip(_pdb_slice(line, 16, 24))) * 0.1
                c = parse(Float64, strip(_pdb_slice(line, 25, 33))) * 0.1
                if ncodeunits(line) >= 54
                    alpha = tryparse(Float64, strip(_pdb_slice(line, 34, 40)))
                    beta = tryparse(Float64, strip(_pdb_slice(line, 41, 47)))
                    gamma = tryparse(Float64, strip(_pdb_slice(line, 48, 54)))
                    if alpha !== nothing && beta !== nothing && gamma !== nothing
                        if any(ang -> abs(ang - 90.0) > 1e-2, (alpha, beta, gamma))
                            throw(
                                ArgumentError(
                                    "Non-rectangular CRYST1 angles ($alpha, $beta, $gamma) are not supported.",
                                ),
                            )
                        end
                    end
                end
                all(>(0.0), (a, b, c)) || throw(
                    ArgumentError("CRYST1 box dimensions must be positive, got ($a, $b, $c) nm."),
                )
                box = SVector{3, Float64}(a, b, c)
            elseif startswith(line, "ATOM  ") || startswith(line, "HETATM")
                ncodeunits(line) >= 54 || throw(
                    ArgumentError("PDB atom record shorter than 54 characters in '$path': '$line'"),
                )
                idx = length(atoms) + 1
                serial_str = strip(_pdb_slice(line, 7, 11))
                atomnum = something(tryparse(Int, serial_str), idx)
                atomname = String(strip(_pdb_slice(line, 13, 16)))
                resname = String(strip(_pdb_slice(line, 18, 21)))
                chain = String(strip(_pdb_slice(line, 22, 22)))
                resnum_str = strip(_pdb_slice(line, 23, 26))
                resnum = something(tryparse(Int, resnum_str), 0)
                x = parse(Float64, strip(_pdb_slice(line, 31, 38))) * 0.1
                y = parse(Float64, strip(_pdb_slice(line, 39, 46))) * 0.1
                z = parse(Float64, strip(_pdb_slice(line, 47, 54))) * 0.1
                segid = String(strip(_pdb_slice(line, 73, 76)))
                push!(
                    atoms,
                    PdbAtom(idx, atomnum, atomname, resname, chain, resnum, segid, SVector(x, y, z)),
                )
            end
        end
    end

    isempty(atoms) && throw(ArgumentError("No ATOM/HETATM records found in PDB file '$path'."))
    return PdbStructure(atoms, box)
end

"""
    select_helix_middle_indices(
        pdb::PdbStructure;
        backbone_atom::Union{Nothing, AbstractString} = nothing,
        chain::Union{Nothing, AbstractString} = nothing,
        segid::Union{Nothing, AbstractString} = nothing,
    ) -> Vector{Int}

Return the 1-based atom index (for odd residue count `M`) or two indices (for even `M`) of
the middle residue backbone atom(s) of the peptide helix in `pdb`.

When `backbone_atom === nothing`, auto-detects `"BB"` (Martini coarse-grained) first, then
`"CA"` within standard amino-acid residues (all-atom). Optional `chain` and `segid` filters
restrict selection when needed.
"""
function select_helix_middle_indices(
    pdb::PdbStructure;
    backbone_atom::Union{Nothing, AbstractString} = nothing,
    chain::Union{Nothing, AbstractString} = nothing,
    segid::Union{Nothing, AbstractString} = nothing,
)::Vector{Int}
    matches_scope(a::PdbAtom) =
        (chain === nothing || a.chain == chain) && (segid === nothing || a.segid == segid)

    bb_indices = Int[]
    if backbone_atom !== nothing
        target = String(backbone_atom)
        for a in pdb.atoms
            if matches_scope(a) && a.atomname == target
                # When explicitly selecting CA without chain/segid filter, still ignore CA ions
                if target == "CA" && chain === nothing && segid === nothing && (uppercase(a.resname) in ION_RESNAMES)
                    continue
                end
                push!(bb_indices, a.index)
            end
        end
    else
        # Auto-detect Martini BB first
        for a in pdb.atoms
            if matches_scope(a) && a.atomname == "BB"
                push!(bb_indices, a.index)
            end
        end
        # Fallback to all-atom CA on standard protein residues
        if isempty(bb_indices)
            for a in pdb.atoms
                if matches_scope(a) && a.atomname == "CA" && (uppercase(a.resname) in PROTEIN_RESNAMES)
                    push!(bb_indices, a.index)
                end
            end
        end
    end

    isempty(bb_indices) && throw(
        ArgumentError(
            "No peptide backbone atoms found in PDB (checked " *
            (backbone_atom === nothing ? "'BB' and protein 'CA'" : "'$backbone_atom'") *
            ").",
        ),
    )

    m = length(bb_indices)
    if isodd(m)
        return [bb_indices[(m + 1) ÷ 2]]
    else
        half = m ÷ 2
        return [bb_indices[half], bb_indices[half + 1]]
    end
end

"""
    is_default_tail_atom(atomname::AbstractString) -> Bool

Return `true` if `atomname` matches standard Martini acyl-chain bead names (e.g. `C1A`,
`D2A`, `C4B`) or all-atom lipid acyl-chain carbon names (e.g. CHARMM36 `C22`–`C218`,
`C32`–`C316`, or GROMOS/OPLS `CA1`–`CA18`, `CB1`–`CB18`).
"""
function is_default_tail_atom(atomname::AbstractString)::Bool
    return occursin(MARTINI_TAIL_REGEX, atomname) || occursin(ALLATOM_TAIL_REGEX, atomname)
end

"""
    select_tail_indices(
        pdb::PdbStructure;
        tail_atoms::Union{Nothing, AbstractVector{<:AbstractString}, Regex} = nothing,
        lipid_resnames::Union{Nothing, AbstractVector{<:AbstractString}} = nothing,
    ) -> Vector{Int}

Return the 1-based atom indices of all lipid acyl-chain tail beads/atoms in `pdb`.

By default, excludes water, ion, and protein residues and selects atoms matching
[`is_default_tail_atom`](@ref) (supporting both Martini coarse-grained and all-atom lipids).
Pass `tail_atoms` (a list of atom names or a `Regex`) and/or `lipid_resnames` to override
selection for custom lipids or force fields.
"""
function select_tail_indices(
    pdb::PdbStructure;
    tail_atoms::Union{Nothing, AbstractVector{<:AbstractString}, Regex} = nothing,
    lipid_resnames::Union{Nothing, AbstractVector{<:AbstractString}} = nothing,
)::Vector{Int}
    # Identify any residues carrying Martini BB beads so non-standard peptide residues are excluded
    bb_res_keys = Set{Tuple{String, String, Int, String}}()
    for a in pdb.atoms
        if a.atomname == "BB"
            push!(bb_res_keys, (a.segid, a.chain, a.resnum, a.resname))
        end
    end

    allowed_res = lipid_resnames === nothing ? nothing : Set(uppercase.(String.(lipid_resnames)))
    allowed_atoms = tail_atoms isa AbstractVector ? Set(String.(tail_atoms)) : nothing

    indices = Int[]
    for a in pdb.atoms
        res_upper = uppercase(a.resname)
        if allowed_res !== nothing
            res_upper in allowed_res || continue
        else
            if res_upper in WATER_RESNAMES ||
               res_upper in ION_RESNAMES ||
               res_upper in PROTEIN_RESNAMES ||
               ((a.segid, a.chain, a.resnum, a.resname) in bb_res_keys)
                continue
            end
        end

        matched = if tail_atoms === nothing
            is_default_tail_atom(a.atomname)
        elseif tail_atoms isa Regex
            occursin(tail_atoms, a.atomname)
        else
            a.atomname in allowed_atoms
        end

        if matched
            push!(indices, a.index)
        end
    end

    isempty(indices) && throw(
        ArgumentError("No lipid tail atoms matched in PDB. Consider specifying `tail_atoms` or `lipid_resnames`."),
    )
    return indices
end

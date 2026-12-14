"""
    Lipid

A single unwrapped lipid molecule in a flat bilayer, together with its geometric metadata.

# Fields
- `atoms::Vector{Atom}`: whole-molecule atoms (Z-centered, unwrapped across PBC, with COG inside `[0, Lx) × [0, Ly)`)
- `cog::SVector{3, Float64}`: center of geometry `(xc, yc, zc)` of the lipid
- `projection::SVector{3, Float64}`: projection `(xc, yc, z_mid)` of the COG onto the bilayer midplane
- `leaflet::Symbol`: `:upper` if `zc >= z_mid`, or `:lower` if `zc < z_mid`
"""
struct Lipid
    atoms::Vector{Atom}
    cog::SVector{3, Float64}
    projection::SVector{3, Float64}
    leaflet::Symbol
end

"""
    center_bilayer_z(atoms::AbstractVector{Atom}, box::SVector{3, Float64}) -> (Vector{Atom}, Float64)

Center the bilayer along the Z axis using the circular mean so that periodic boundary
splits across `z = 0 / Lz` do not introduce discontinuities.

Returns `(centered_atoms, z_mid)`, where `centered_atoms` have Z coordinates wrapped into
`[0, Lz)` around `Lz / 2`, and `z_mid` is the arithmetic mean of all centered Z coordinates.
"""
function center_bilayer_z(
    atoms::AbstractVector{Atom},
    box::SVector{3, Float64},
)::Tuple{Vector{Atom}, Float64}
    isempty(atoms) && throw(ArgumentError("Cannot center an empty list of atoms."))

    Lz = box[3]
    two_pi_over_Lz = 2π / Lz

    sum_sin = 0.0
    sum_cos = 0.0
    for atom in atoms
        θ = atom.pos[3] * two_pi_over_Lz
        s, c = sincos(θ)
        sum_sin += s
        sum_cos += c
    end

    z_circ = mod(atan(sum_sin, sum_cos) / two_pi_over_Lz, Lz)
    dz = Lz / 2 - z_circ

    centered = Vector{Atom}(undef, length(atoms))
    z_sum = 0.0
    for (i, atom) in enumerate(atoms)
        z_new = mod(atom.pos[3] + dz, Lz)
        z_sum += z_new
        pos_new = SVector{3, Float64}(atom.pos[1], atom.pos[2], z_new)
        centered[i] = Atom(atom.resnum, atom.resname, atom.atomname, atom.atomnum, pos_new)
    end

    z_mid = z_sum / length(centered)
    return centered, z_mid
end

"""
    group_lipids(atoms::AbstractVector{Atom}) -> Vector{UnitRange{Int}}

Group consecutive atoms sharing the same `(resnum, resname)` into contiguous index ranges,
one range per lipid molecule. Using contiguous runs handles GRO residue-number wrapping
modulo `100_000`.
"""
function group_lipids(atoms::AbstractVector{Atom})::Vector{UnitRange{Int}}
    isempty(atoms) && return UnitRange{Int}[]

    ranges = UnitRange{Int}[]
    start_idx = 1
    prev_resnum = atoms[1].resnum
    prev_resname = atoms[1].resname

    for i in 2:length(atoms)
        a = atoms[i]
        if a.resnum != prev_resnum || a.resname != prev_resname
            push!(ranges, start_idx:(i - 1))
            start_idx = i
            prev_resnum = a.resnum
            prev_resname = a.resname
        end
    end
    push!(ranges, start_idx:length(atoms))
    return ranges
end

"""
    unwrap_lipid(atoms::AbstractVector{Atom}, box::SVector{3, Float64}) -> (Vector{Atom}, SVector{3, Float64})

Make a single lipid molecule whole across periodic boundaries using the minimum-image
convention relative to its first atom, compute its center of geometry (COG), and rigidly
shift the whole molecule by integer box lengths along X and Y so its COG lies in
`[0, Lx] × [0, Ly]`.
"""
function unwrap_lipid(
    atoms::AbstractVector{Atom},
    box::SVector{3, Float64},
)::Tuple{Vector{Atom}, SVector{3, Float64}}
    isempty(atoms) && throw(ArgumentError("Cannot unwrap an empty lipid."))

    n = length(atoms)
    r1 = atoms[1].pos
    unwrapped_pos = Vector{SVector{3, Float64}}(undef, n)

    pos_sum = zero(SVector{3, Float64})
    for (i, atom) in enumerate(atoms)
        dr = atom.pos - r1
        dr_mic = dr - box .* round.(dr ./ box)
        p = r1 + dr_mic
        unwrapped_pos[i] = p
        pos_sum += p
    end

    cog = pos_sum / n
    shift_x = -floor(cog[1] / box[1]) * box[1]
    shift_y = -floor(cog[2] / box[2]) * box[2]
    shift = SVector{3, Float64}(shift_x, shift_y, 0.0)

    whole_atoms = Vector{Atom}(undef, n)
    for (i, atom) in enumerate(atoms)
        whole_atoms[i] = Atom(
            atom.resnum,
            atom.resname,
            atom.atomname,
            atom.atomnum,
            unwrapped_pos[i] + shift,
        )
    end

    cog_wrapped = cog + shift
    return whole_atoms, cog_wrapped
end

"""
    extract_lipids(frame::GroFrame) -> (Vector{Lipid}, Float64)

Center the bilayer in Z, group atoms into lipids, unwrap each lipid across PBC, compute
each lipid's COG and midplane projection, and assign each lipid to `:upper` or `:lower`.

Returns `(lipids, z_mid)`.
"""
function extract_lipids(frame::GroFrame)::Tuple{Vector{Lipid}, Float64}
    centered_atoms, z_mid = center_bilayer_z(frame.atoms, frame.box)
    ranges = group_lipids(centered_atoms)

    lipids = Vector{Lipid}(undef, length(ranges))
    for (i, r) in enumerate(ranges)
        whole_atoms, cog = unwrap_lipid(@view(centered_atoms[r]), frame.box)
        proj = SVector{3, Float64}(cog[1], cog[2], z_mid)
        leaflet = cog[3] >= z_mid ? :upper : :lower
        lipids[i] = Lipid(whole_atoms, cog, proj, leaflet)
    end

    return lipids, z_mid
end

"""
    rotation_matrix_y(theta::Real) -> SMatrix{3, 3, Float64}

Construct the right-handed rotation matrix `R_y(-theta)` around the Y axis that maps:
- `+ẑ = (0, 0,  1)` to the upper-leaflet normal `(-sin(theta), 0,  cos(theta))`
- `-ẑ = (0, 0, -1)` to the lower-leaflet normal `( sin(theta), 0, -cos(theta))`
- `+x̂ = (1, 0,  0)` to the curve tangent `(cos(theta), 0, sin(theta))`
"""
@inline function rotation_matrix_y(theta::Real)::SMatrix{3, 3, Float64}
    s, c = sincos(Float64(theta))
    return SMatrix{3, 3, Float64}(
        c, 0.0, s,
        0.0, 1.0, 0.0,
        -s, 0.0, c,
    )
end

"""
    transform_lipid(lipid::Lipid, buckle::SineBuckle) -> Vector{Atom}

Rotate `lipid` rigidly around its midplane projection point so that the vector from the
projection point to its center of geometry aligns with the local surface normal of `buckle`
(upward normal for `:upper`, downward normal for `:lower`), then translate the rotated
atoms to the equivalent projection point on the buckled midplane.

Returns the transformed whole-molecule atoms (before X/Y periodic wrapping).
"""
function transform_lipid(lipid::Lipid, buckle::SineBuckle)::Vector{Atom}
    p_old = lipid.projection
    mapped = map_to_buckle(buckle, p_old[1])
    p_new = SVector{3, Float64}(mapped.x, p_old[2], mapped.z)
    R = rotation_matrix_y(mapped.theta)

    out = Vector{Atom}(undef, length(lipid.atoms))
    for (i, atom) in enumerate(lipid.atoms)
        pos_new = p_new + R * (atom.pos - p_old)
        out[i] = Atom(atom.resnum, atom.resname, atom.atomname, atom.atomnum, pos_new)
    end
    return out
end

"""
    center_and_fit_z(atoms::AbstractVector{Atom}, Lz_orig::Real) -> (Vector{Atom}, Float64)

Shift all atoms along Z so their mean Z coordinate lies at the exact midpoint `Lz_out / 2`
of the output box. Keeps `Lz_out = Lz_orig` unless the buckled atoms would extend outside
`[0, Lz_orig]`, in which case `Lz_out` is increased just enough to fit every atom while
keeping the mean Z centered, and a warning is emitted.
"""
function center_and_fit_z(
    atoms::AbstractVector{Atom},
    Lz_orig::Real,
)::Tuple{Vector{Atom}, Float64}
    isempty(atoms) && throw(ArgumentError("Cannot center an empty list of atoms."))

    Lz = Float64(Lz_orig)
    z_min = Inf
    z_max = -Inf
    z_sum = 0.0
    for atom in atoms
        z = atom.pos[3]
        z_sum += z
        if z < z_min
            z_min = z
        end
        if z > z_max
            z_max = z
        end
    end
    z_mean = z_sum / length(atoms)

    half_span_needed = max(z_mean - z_min, z_max - z_mean)
    Lz_needed = 2.0 * half_span_needed

    if Lz_needed > Lz
        @warn(
            "Buckled membrane Z extent exceeds original box height; expanding box Z just enough to fit all atoms centered at Lz/2.",
            Lz_original = Lz,
            z_span = z_max - z_min,
            Lz_new = Lz_needed,
        )
        Lz_out = Lz_needed
    else
        Lz_out = Lz
    end

    dz = Lz_out / 2.0 - z_mean
    shifted = Vector{Atom}(undef, length(atoms))
    for (i, atom) in enumerate(atoms)
        # Clamp tiny floating-point rounding drift at 0 or Lz_out when Lz_out == Lz_needed
        z_new = clamp(atom.pos[3] + dz, 0.0, Lz_out)
        pos_new = SVector{3, Float64}(atom.pos[1], atom.pos[2], z_new)
        shifted[i] = Atom(atom.resnum, atom.resname, atom.atomname, atom.atomnum, pos_new)
    end
    return shifted, Lz_out
end

@inline function _wrap_coord(v::Float64, L::Float64)::Float64
    w = mod(v, L)
    return w >= L ? 0.0 : w
end

"""
    wrap_xy(atoms::AbstractVector{Atom}, Lx::Real, Ly::Real) -> Vector{Atom}

Wrap every atom's X and Y coordinates into the periodic box `[0, Lx) × [0, Ly)`.
Z coordinates are left unchanged.
"""
function wrap_xy(atoms::AbstractVector{Atom}, Lx::Real, Ly::Real)::Vector{Atom}
    Lx_f = Float64(Lx)
    Ly_f = Float64(Ly)
    wrapped = Vector{Atom}(undef, length(atoms))
    for (i, atom) in enumerate(atoms)
        pos_new = SVector{3, Float64}(
            _wrap_coord(atom.pos[1], Lx_f),
            _wrap_coord(atom.pos[2], Ly_f),
            atom.pos[3],
        )
        wrapped[i] = Atom(atom.resnum, atom.resname, atom.atomname, atom.atomnum, pos_new)
    end
    return wrapped
end

"""
    buckle_frame(frame::GroFrame, fraction::Real) -> GroFrame

Buckle a flat lipid bilayer `frame` into a single-period sine wave (with its peak centered
at `Lx_new / 2`) inside a box of X-length `fraction * frame.box[1]`.

Steps performed:
1. Center the bilayer in Z (circular mean) and extract whole unwrapped lipids with midplane
   projections and `:upper`/`:lower` leaflet assignments.
2. Solve for the sine buckle amplitude conserving total arc length `Lx`.
3. Rotate and translate each lipid rigidly onto the buckled surface aligned with its local
   leaflet normal.
4. Center the average Z of all buckled atoms at `Lz_out / 2` (expanding `Lz_out` with a
   warning if needed so every atom fits inside `[0, Lz_out]`).
5. Wrap all atoms into the new periodic X and Y boundaries `[0, Lx_new) × [0, Ly)`.
"""
function buckle_frame(frame::GroFrame, fraction::Real)::GroFrame
    lipids, z_mid = extract_lipids(frame)
    buckle_curve = SineBuckle(frame.box[1], fraction, z_mid)

    transformed = Atom[]
    sizehint!(transformed, length(frame.atoms))
    for lipid in lipids
        append!(transformed, transform_lipid(lipid, buckle_curve))
    end

    centered_z, Lz_out = center_and_fit_z(transformed, frame.box[3])
    final_atoms = wrap_xy(centered_z, buckle_curve.Lx_new, frame.box[2])
    new_box = SVector{3, Float64}(buckle_curve.Lx_new, frame.box[2], Lz_out)

    new_title = @sprintf(
        "%s | Buckled (fraction=%.4g, A=%.3f nm)",
        frame.title,
        Float64(fraction),
        buckle_curve.amplitude,
    )
    return GroFrame(new_title, final_atoms, new_box)
end

"""
    buckle(input_gro::AbstractString, output_gro::AbstractString, fraction::Real) -> GroFrame

Read a flat lipid bilayer from `input_gro`, buckle it to `fraction` of its original X box
length (e.g., `0.9` for 90%), write the buckled structure to `output_gro`, and return the
resulting `GroFrame`.
"""
function buckle(
    input_gro::AbstractString,
    output_gro::AbstractString,
    fraction::Real,
)::GroFrame
    frame = read_gro(input_gro)
    buckled = buckle_frame(frame, fraction)
    write_gro(output_gro, buckled)
    return buckled
end

"""
    BinnedProfile

Binned lipid-tail midplane profile `(x, z)` for a single trajectory frame.

# Fields
- `x::Vector{Float64}`: bin center X coordinates in `[0, Lx)` (nm) for all populated bins
- `z::Vector{Float64}`: Z-PBC-unwrapped average tail Z coordinate (nm) in each populated bin
- `counts::Vector{Int}`: number of tail beads contributing to each populated bin
- `Lx::Float64`: box X length (nm)
- `nbins::Int`: total number of X bins dividing `[0, Lx)`
"""
struct BinnedProfile
    x::Vector{Float64}
    z::Vector{Float64}
    counts::Vector{Int}
    Lx::Float64
    nbins::Int
end

"""
    default_nbins(Lx::Real) -> Int

Return the default number of X slices for a box of X length `Lx` (in nm): the closest whole
number to `Lx`, clamped to at least 1.
"""
@inline function default_nbins(Lx::Real)::Int
    Lx_f = Float64(Lx)
    Lx_f > 0.0 || throw(ArgumentError("Box X length Lx must be positive, got $Lx_f."))
    return max(1, round(Int, Lx_f))
end

"""
    bin_tail_profile(
        positions::AbstractMatrix{<:Real},
        box::SVector{3, Float64},
        tail_indices::AbstractVector{Int};
        nbins::Union{Nothing, Int} = nothing,
    ) -> BinnedProfile

Divide the box `[0, Lx)` into `N` equal slices along X (defaulting to `round(Int, Lx)`),
compute the Z-PBC-safe average Z coordinate of all lipid tail beads in each populated bin,
and assign that average to the bin center `(b - 0.5) * Lx / N`.

Within each bin, beads are unwrapped by minimum-image distance around the bin's circular
mean in Z before averaging (giving the exact arithmetic mean when no beads cross `z = 0/Lz`,
and preventing periodic boundary splits when they do). Consecutive populated bins are then
unwrapped along Z so the binned curve is continuous across X.
"""
function bin_tail_profile(
    positions::AbstractMatrix{<:Real},
    box::SVector{3, Float64},
    tail_indices::AbstractVector{Int};
    nbins::Union{Nothing, Int} = nothing,
)::BinnedProfile
    size(positions, 1) == 3 || throw(
        ArgumentError("Expected a 3 × N positions matrix, got size $(size(positions))."),
    )
    isempty(tail_indices) && throw(ArgumentError("tail_indices must not be empty."))

    Lx, _, Lz = box
    (Lx > 0.0 && Lz > 0.0) || throw(ArgumentError("Box dimensions must be positive, got $box."))

    N = nbins === nothing ? default_nbins(Lx) : nbins
    N >= 1 || throw(ArgumentError("nbins must be at least 1, got $N."))

    dx = Lx / N
    two_pi_over_Lz = 2π / Lz

    # Pass 1: assign each tail bead to an X bin and accumulate sin/cos for per-bin circular mean in Z
    bin_z = [Float64[] for _ in 1:N]
    sin_sum = zeros(Float64, N)
    cos_sum = zeros(Float64, N)

    natoms = size(positions, 2)
    @inbounds for idx in tail_indices
        (1 <= idx <= natoms) || throw(
            BoundsError("Tail index $idx out of bounds for positions with $natoms atoms."),
        )
        xw = mod(Float64(positions[1, idx]), Lx)
        b = clamp(floor(Int, xw / dx) + 1, 1, N)
        z = Float64(positions[3, idx])
        push!(bin_z[b], z)
        s, c = sincos(z * two_pi_over_Lz)
        sin_sum[b] += s
        cos_sum[b] += c
    end

    # Pass 2: compute exact PBC-unwrapped arithmetic mean in each populated bin
    x_out = Float64[]
    z_out = Float64[]
    counts_out = Int[]
    sizehint!(x_out, N)
    sizehint!(z_out, N)
    sizehint!(counts_out, N)

    for b in 1:N
        zs = bin_z[b]
        isempty(zs) && continue
        z_circ = mod(atan(sin_sum[b], cos_sum[b]) / two_pi_over_Lz, Lz)
        z_acc = 0.0
        @inbounds for z in zs
            dz = z - z_circ
            dz_mic = dz - Lz * round(dz / Lz)
            z_acc += z_circ + dz_mic
        end
        push!(x_out, (b - 0.5) * dx)
        push!(z_out, z_acc / length(zs))
        push!(counts_out, length(zs))
    end

    # Pass 3: unwrap consecutive bin averages along Z so the profile never jumps by ±Lz
    for i in 2:length(z_out)
        dz = z_out[i] - z_out[i - 1]
        z_out[i] = z_out[i - 1] + (dz - Lz * round(dz / Lz))
    end

    return BinnedProfile(x_out, z_out, counts_out, Lx, N)
end

"""
    helix_middle_xz(
        positions::AbstractMatrix{<:Real},
        mid_indices::AbstractVector{Int},
        box::SVector{3, Float64},
    ) -> SVector{2, Float64}

Return the `(x, z)` coordinates (in `[0, Lx) × [0, Lz)`, nm) of the middle of the
amphipathic helix:
- For an odd number of residues (`length(mid_indices) == 1`): `(x, z)` of that backbone
  bead wrapped into `[0, Lx) × [0, Lz)`.
- For an even number of residues (`length(mid_indices) == 2`): periodic minimum-image
  midpoint in both X and Z of the two middle backbone beads.
"""
function helix_middle_xz(
    positions::AbstractMatrix{<:Real},
    mid_indices::AbstractVector{Int},
    box::SVector{3, Float64},
)::SVector{2, Float64}
    size(positions, 1) == 3 || throw(
        ArgumentError("Expected a 3 × N positions matrix, got size $(size(positions))."),
    )
    Lx, _, Lz = box
    (Lx > 0.0 && Lz > 0.0) || throw(ArgumentError("Box dimensions must be positive, got $box."))

    natoms = size(positions, 2)
    m = length(mid_indices)
    if m == 1
        i1 = mid_indices[1]
        (1 <= i1 <= natoms) || throw(BoundsError("Helix index $i1 out of bounds for $natoms atoms."))
        return SVector{2, Float64}(
            _wrap_coord(Float64(positions[1, i1]), Lx),
            _wrap_coord(Float64(positions[3, i1]), Lz),
        )
    elseif m == 2
        i1, i2 = mid_indices[1], mid_indices[2]
        (1 <= i1 <= natoms && 1 <= i2 <= natoms) || throw(
            BoundsError("Helix indices ($i1, $i2) out of bounds for $natoms atoms."),
        )
        x1, z1 = Float64(positions[1, i1]), Float64(positions[3, i1])
        x2, z2 = Float64(positions[1, i2]), Float64(positions[3, i2])
        dx = x2 - x1
        dx_mic = dx - Lx * round(dx / Lx)
        dz = z2 - z1
        dz_mic = dz - Lz * round(dz / Lz)
        return SVector{2, Float64}(
            _wrap_coord(x1 + 0.5 * dx_mic, Lx),
            _wrap_coord(z1 + 0.5 * dz_mic, Lz),
        )
    else
        throw(ArgumentError("mid_indices must have length 1 (odd residues) or 2 (even residues), got $m."))
    end
end

"""
    FourierProfileCurve

Truncated periodic Fourier series fit over `[0, Lx)`:

    z(x) = a0 + sum_{k=1}^{K} (a[k] * cos(2π k x / Lx) + b[k] * sin(2π k x / Lx))
"""
struct FourierProfileCurve
    a0::Float64
    a::Vector{Float64}
    b::Vector{Float64}
    Lx::Float64
end

"""
    fit_fourier_curve(profile::BinnedProfile; max_mode::Int = 3) -> FourierProfileCurve

Fit a periodic truncated Fourier series with harmonics `k = 1:max_mode` to `profile` using
ordinary least squares. Requires at least `2 * max_mode + 1` populated bins.
"""
function fit_fourier_curve(
    profile::BinnedProfile;
    max_mode::Int = 3,
)::FourierProfileCurve
    max_mode >= 1 || throw(ArgumentError("max_mode must be at least 1, got $max_mode."))
    m = length(profile.x)
    nparams = 2 * max_mode + 1
    m >= nparams || throw(
        ArgumentError(
            "Need at least $nparams populated bins to fit Fourier max_mode = $max_mode, got $m.",
        ),
    )

    Lx = profile.Lx
    A = Matrix{Float64}(undef, m, nparams)
    @inbounds for i in 1:m
        A[i, 1] = 1.0
        xi = profile.x[i]
        for k in 1:max_mode
            ω = 2π * k / Lx
            s, c = sincos(ω * xi)
            A[i, 2k] = c
            A[i, 2k + 1] = s
        end
    end

    coeffs = A \ profile.z
    a0 = coeffs[1]
    a = Vector{Float64}(undef, max_mode)
    b = Vector{Float64}(undef, max_mode)
    @inbounds for k in 1:max_mode
        a[k] = coeffs[2k]
        b[k] = coeffs[2k + 1]
    end
    return FourierProfileCurve(a0, a, b, Lx)
end

"""
    curve_height(curve::FourierProfileCurve, x::Real) -> Float64

Evaluate the fitted height `z(x)` (in nm) at coordinate `x` (periodic modulo `Lx`).
"""
function curve_height(curve::FourierProfileCurve, x::Real)::Float64
    xf = Float64(x)
    Lx = curve.Lx
    val = curve.a0
    @inbounds for k in eachindex(curve.a)
        s, c = sincos((2π * k / Lx) * xf)
        val += curve.a[k] * c + curve.b[k] * s
    end
    return val
end

"""
    curve_derivatives(curve::FourierProfileCurve, x::Real) -> Tuple{Float64, Float64}

Evaluate the first and second spatial derivatives `(dz/dx, d²z/dx²)` of `curve` at `x`
(periodic modulo `Lx`).
"""
function curve_derivatives(curve::FourierProfileCurve, x::Real)::Tuple{Float64, Float64}
    xf = Float64(x)
    Lx = curve.Lx
    dz = 0.0
    d2z = 0.0
    @inbounds for k in eachindex(curve.a)
        ω = 2π * k / Lx
        s, c = sincos(ω * xf)
        ak = curve.a[k]
        bk = curve.b[k]
        dz += ω * (-ak * s + bk * c)
        d2z -= (ω * ω) * (ak * c + bk * s)
    end
    return dz, d2z
end

"""
    curve_curvature(curve::FourierProfileCurve, x::Real) -> Float64

Compute the signed curvature `κ(x)` in `nm⁻¹` using the upper-leaflet convention:

    κ(x) = -z''(x) / (1 + z'(x)^2)^(3/2)

so a buckle crest (`z'' < 0`) has positive curvature and a trough (`z'' > 0`) has negative
curvature.
"""
function curve_curvature(curve::FourierProfileCurve, x::Real)::Float64
    dz, d2z = curve_derivatives(curve, x)
    return -d2z / (1.0 + dz * dz)^1.5
end

"""
    closest_curve_x(
        curve::FourierProfileCurve,
        x_h::Real,
        z_h::Real;
        Lz::Union{Nothing, Real} = nothing,
        ngrid::Int = 256,
    ) -> Float64

Find the X coordinate `x* ∈ [0, Lx)` on `curve` minimizing the direct periodic X–Z plane
distance `sqrt(Δx_mic(x, x_h)^2 + (z(x) - z_h)^2)` to the point `(x_h, z_h)`.

When `Lz` is provided, `z_h` is first shifted by an integer multiple of `Lz` to the nearest
periodic Z branch of `curve_height(curve, x_h)`. Performs a global scan over `ngrid` points
across `[-Lx/2, Lx/2]` and refines every local minimum to machine precision by solving the
normal-projection condition `δ + (z(x_h + δ) - z_h) * z'(x_h + δ) = 0`.
"""
function closest_curve_x(
    curve::FourierProfileCurve,
    x_h::Real,
    z_h::Real;
    Lz::Union{Nothing, Real} = nothing,
    ngrid::Int = 256,
)::Float64
    ngrid >= 8 || throw(ArgumentError("ngrid must be at least 8, got $ngrid."))

    Lx = curve.Lx
    xh = _wrap_coord(Float64(x_h), Lx)
    zh = Float64(z_h)
    if Lz !== nothing
        Lz_f = Float64(Lz)
        Lz_f > 0.0 || throw(ArgumentError("Lz must be positive, got $Lz_f."))
        z_ref = curve_height(curve, xh)
        dz_branch = zh - z_ref
        zh = z_ref + (dz_branch - Lz_f * round(dz_branch / Lz_f))
    end

    @inline function dist2(δ::Float64)::Float64
        dz = curve_height(curve, xh + δ) - zh
        return δ * δ + dz * dz
    end

    @inline function half_ddist2(δ::Float64)::Float64
        x = xh + δ
        z = curve_height(curve, x)
        dz_dx, _ = curve_derivatives(curve, x)
        return δ + (z - zh) * dz_dx
    end

    half_Lx = 0.5 * Lx
    deltas = range(-half_Lx, half_Lx; length = ngrid + 1)
    d2_vals = Vector{Float64}(undef, ngrid + 1)
    @inbounds for j in 1:(ngrid + 1)
        d2_vals[j] = dist2(Float64(deltas[j]))
    end

    # Track best point from the coarse scan
    best_j = argmin(d2_vals)
    best_δ = Float64(deltas[best_j])
    best_d2 = d2_vals[best_j]

    # Collect every interior local minimum (plus best_j if interior) for exact Brent refinement
    candidates = Int[]
    @inbounds for j in 2:ngrid
        if d2_vals[j] <= d2_vals[j - 1] && d2_vals[j] <= d2_vals[j + 1]
            push!(candidates, j)
        end
    end

    for j in candidates
        a = Float64(deltas[j - 1])
        b = Float64(deltas[j + 1])
        ga = half_ddist2(a)
        gb = half_ddist2(b)
        δ_ref = if ga == 0.0
            a
        elseif gb == 0.0
            b
        elseif ga * gb < 0.0
            Roots.find_zero(half_ddist2, (a, b), Roots.Brent())
        else
            Float64(deltas[j])
        end
        d2_ref = dist2(δ_ref)
        if d2_ref < best_d2
            best_d2 = d2_ref
            best_δ = δ_ref
        end
    end

    return _wrap_coord(xh + best_δ, Lx)
end

"""
    frame_curvature(
        frame::TrajectoryFrame,
        tail_indices::AbstractVector{Int},
        mid_indices::AbstractVector{Int};
        nbins::Union{Nothing, Int} = nothing,
        max_mode::Int = 3,
    ) -> Float64

Compute the upper-leaflet signed membrane curvature (in `nm⁻¹`) at the point on the fitted
buckle curve closest (in direct X–Z plane distance) to the middle of the amphipathic helix
for a single `TrajectoryFrame`.
"""
function frame_curvature(
    frame::TrajectoryFrame,
    tail_indices::AbstractVector{Int},
    mid_indices::AbstractVector{Int};
    nbins::Union{Nothing, Int} = nothing,
    max_mode::Int = 3,
)::Float64
    profile = bin_tail_profile(frame.positions, frame.box, tail_indices; nbins = nbins)
    curve = fit_fourier_curve(profile; max_mode = max_mode)
    xh, zh = helix_middle_xz(frame.positions, mid_indices, frame.box)
    x_closest = closest_curve_x(curve, xh, zh; Lz = frame.box[3])
    return curve_curvature(curve, x_closest)
end

"""
    trajectory_curvatures(
        pdb_path::AbstractString,
        xtc_paths::Union{AbstractString, AbstractVector{<:AbstractString}};
        nbins::Union{Nothing, Int} = nothing,
        max_mode::Int = 3,
        tail_atoms::Union{Nothing, AbstractVector{<:AbstractString}, Regex} = nothing,
        lipid_resnames::Union{Nothing, AbstractVector{<:AbstractString}} = nothing,
        backbone_atom::Union{Nothing, AbstractString} = nothing,
        chain::Union{Nothing, AbstractString} = nothing,
        segid::Union{Nothing, AbstractString} = nothing,
    ) -> Vector{Float64}

Compute per-frame membrane curvature values (in `nm⁻¹`, upper-leaflet sign convention) for
one or multiple `.xtc` trajectories sharing the topology in `pdb_path`.
"""
function trajectory_curvatures(
    pdb_path::AbstractString,
    xtc_paths::AbstractVector{<:AbstractString};
    nbins::Union{Nothing, Int} = nothing,
    max_mode::Int = 3,
    tail_atoms::Union{Nothing, AbstractVector{<:AbstractString}, Regex} = nothing,
    lipid_resnames::Union{Nothing, AbstractVector{<:AbstractString}} = nothing,
    backbone_atom::Union{Nothing, AbstractString} = nothing,
    chain::Union{Nothing, AbstractString} = nothing,
    segid::Union{Nothing, AbstractString} = nothing,
)::Vector{Float64}
    isempty(xtc_paths) && throw(ArgumentError("At least one XTC trajectory path is required."))

    pdb = read_pdb(pdb_path)
    natoms = length(pdb.atoms)
    tail_indices = select_tail_indices(
        pdb;
        tail_atoms = tail_atoms,
        lipid_resnames = lipid_resnames,
    )
    mid_indices = select_helix_middle_indices(
        pdb;
        backbone_atom = backbone_atom,
        chain = chain,
        segid = segid,
    )

    curvatures = Float64[]
    for xtc_path in xtc_paths
        foreach_xtc_frame(xtc_path; expected_natoms = natoms) do frame
            k_val = frame_curvature(
                frame,
                tail_indices,
                mid_indices;
                nbins = nbins,
                max_mode = max_mode,
            )
            push!(curvatures, k_val)
        end
    end
    return curvatures
end

function trajectory_curvatures(
    pdb_path::AbstractString,
    xtc_path::AbstractString;
    kwargs...,
)::Vector{Float64}
    return trajectory_curvatures(pdb_path, [xtc_path]; kwargs...)
end

"""
    write_curvatures(path::AbstractString, curvatures::AbstractVector{<:Real})

Write curvature values (in `nm⁻¹`) to a plain-text file with one value per line.
"""
function write_curvatures(
    path::AbstractString,
    curvatures::AbstractVector{<:Real},
)::Nothing
    open(path, "w") do io
        for k_val in curvatures
            @printf(io, "%.8f\n", Float64(k_val))
        end
    end
    return nothing
end

"""
    analyze_curvature(
        pdb_path::AbstractString,
        xtc_paths::Union{AbstractString, AbstractVector{<:AbstractString}},
        output_path::AbstractString;
        kwargs...,
    ) -> Vector{Float64}

Compute per-frame membrane curvature values at the helix midpoint for one or more `.xtc`
trajectories and write them (one value per line, in `nm⁻¹`) to `output_path`. Returns the
vector of computed curvature values.
"""
function analyze_curvature(
    pdb_path::AbstractString,
    xtc_paths::Union{AbstractString, AbstractVector{<:AbstractString}},
    output_path::AbstractString;
    kwargs...,
)::Vector{Float64}
    curvatures = trajectory_curvatures(pdb_path, xtc_paths; kwargs...)
    write_curvatures(output_path, curvatures)
    return curvatures
end

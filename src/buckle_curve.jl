"""
    SineBuckle

Parameters describing a one-period sinusoidal buckle along the X axis with its peak centered
in the middle of the new box (`x' = Lx_new / 2`) and troughs at the box boundaries (`x' = 0`
and `x' = Lx_new`):

    z(x') = z_mid - A * cos(k * x') = z_mid + A * sin(k * x' - π/2),   k = 2π / Lx_new

# Fields
- `Lx_orig::Float64`: original flat bilayer box X-length
- `Lx_new::Float64`: buckled box X-length (`fraction * Lx_orig`)
- `amplitude::Float64`: sine wave amplitude `A >= 0`
- `z_mid::Float64`: baseline midplane height
- `k::Float64`: angular wavenumber `2π / Lx_new`
"""
struct SineBuckle
    Lx_orig::Float64
    Lx_new::Float64
    amplitude::Float64
    z_mid::Float64
    k::Float64
end

"""
    _arc_length_integrand(u, A, k)

Integrand `sqrt(1 + (dz/dx')^2)` for `z(x') = z_mid - A * cos(k * x')`, whose derivative
is `dz/dx' = A * k * sin(k * x')`.
"""
@inline function _arc_length_integrand(u::Float64, A::Float64, k::Float64)::Float64
    slope = A * k * sin(k * u)
    return hypot(1.0, slope)
end

"""
    _period_arc_length(A::Float64, Lx_new::Float64) -> Float64

Total arc length of one full period of `z(x') = -A * cos(2π x' / Lx_new)` over `[0, Lx_new]`,
computed via 4-fold quarter-wave symmetry.
"""
function _period_arc_length(A::Float64, Lx_new::Float64)::Float64
    A == 0.0 && return Lx_new
    k = 2π / Lx_new
    quarter_len, _ = quadgk(u -> _arc_length_integrand(u, A, k), 0.0, Lx_new / 4; rtol = 1e-12)
    return 4.0 * quarter_len
end

"""
    solve_amplitude(Lx_orig::Real, fraction::Real) -> Float64

Find the unique non-negative amplitude `A` such that one full period of the sine buckle
over `[0, fraction * Lx_orig]` has arc length equal to `Lx_orig`.
"""
function solve_amplitude(Lx_orig::Real, fraction::Real)::Float64
    Lx = Float64(Lx_orig)
    f = Float64(fraction)
    Lx > 0.0 || throw(ArgumentError("Original box length Lx_orig must be positive, got $Lx."))
    (0.0 < f <= 1.0) || throw(ArgumentError("Compression fraction must be in (0, 1], got $f."))

    f == 1.0 && return 0.0

    Lx_new = f * Lx
    # Guaranteed bracket: at A = 0, S(0) = Lx_new < Lx;
    # at A = Lx / 4, total vertical travel alone is 4A = Lx, so S(Lx/4) > Lx.
    return find_zero(A -> _period_arc_length(A, Lx_new) - Lx, (0.0, Lx / 4), Roots.Brent())
end

"""
    SineBuckle(Lx_orig::Real, fraction::Real, z_mid::Real)

Construct a `SineBuckle` with peak at `Lx_new / 2` whose full-period arc length equals
`Lx_orig` inside a compressed box of length `Lx_new = fraction * Lx_orig`.
"""
function SineBuckle(Lx_orig::Real, fraction::Real, z_mid::Real)::SineBuckle
    Lx = Float64(Lx_orig)
    f = Float64(fraction)
    A = solve_amplitude(Lx, f)
    Lx_new = f * Lx
    k = 2π / Lx_new
    return SineBuckle(Lx, Lx_new, A, Float64(z_mid), k)
end

"""
    buckle_height(buckle::SineBuckle, xp::Real) -> Float64

Evaluate the buckled midplane height `z(x') = z_mid - A * cos(k * x')`.
"""
@inline function buckle_height(buckle::SineBuckle, xp::Real)::Float64
    return buckle.z_mid - buckle.amplitude * cos(buckle.k * Float64(xp))
end

"""
    buckle_slope(buckle::SineBuckle, xp::Real) -> Float64

Evaluate the slope `dz/dx' = A * k * sin(k * x')` of the buckled midplane at `x'`.
"""
@inline function buckle_slope(buckle::SineBuckle, xp::Real)::Float64
    return buckle.amplitude * buckle.k * sin(buckle.k * Float64(xp))
end

"""
    surface_normal(buckle::SineBuckle, xp::Real, leaflet::Symbol) -> SVector{3, Float64}

Compute the outward unit normal vector to the buckled midplane at `x'` for the given
`leaflet` (`:upper` points toward the upper leaflet side with positive Z component;
`:lower` points toward the lower leaflet side with negative Z component).
"""
function surface_normal(buckle::SineBuckle, xp::Real, leaflet::Symbol)::SVector{3, Float64}
    θ = atan(buckle_slope(buckle, xp))
    s, c = sincos(θ)
    if leaflet === :upper
        return SVector{3, Float64}(-s, 0.0, c)
    elseif leaflet === :lower
        return SVector{3, Float64}(s, 0.0, -c)
    else
        throw(ArgumentError("Invalid leaflet '$leaflet'; expected :upper or :lower."))
    end
end

"""
    arc_length(buckle::SineBuckle, xp::Real) -> Float64

Compute the arc length along the buckled curve from `0` to `xp`.
"""
function arc_length(buckle::SineBuckle, xp::Real)::Float64
    x_end = Float64(xp)
    x_end == 0.0 && return 0.0
    buckle.amplitude == 0.0 && return x_end
    val, _ = quadgk(
        u -> _arc_length_integrand(u, buckle.amplitude, buckle.k),
        0.0,
        x_end;
        rtol = 1e-12,
    )
    return val
end

"""
    map_to_buckle(buckle::SineBuckle, x::Real) -> NamedTuple{(:x, :z, :theta)}

Map a flat-bilayer coordinate `x ∈ [0, Lx_orig]` to the equivalent point on the buckled
midplane whose arc length from `0` equals `x`.

Returns a named tuple `(x = x', z = z', theta = θ)`, where `θ = atan(dz/dx')` is the local
tangent tilt angle in radians.
"""
function map_to_buckle(buckle::SineBuckle, x::Real)
    x_val = Float64(x)
    tol = 1e-12 * buckle.Lx_orig
    if x_val < -tol || x_val > buckle.Lx_orig + tol
        throw(ArgumentError("x = $x_val is outside [0, $(buckle.Lx_orig)]."))
    end
    x_clamped = clamp(x_val, 0.0, buckle.Lx_orig)

    if x_clamped == 0.0
        xp = 0.0
    elseif x_clamped == buckle.Lx_orig
        xp = buckle.Lx_new
    elseif buckle.amplitude == 0.0
        xp = x_clamped
    else
        xp = find_zero(u -> arc_length(buckle, u) - x_clamped, (0.0, buckle.Lx_new), Roots.Brent())
    end

    zp = buckle_height(buckle, xp)
    θ = atan(buckle_slope(buckle, xp))
    return (x = xp, z = zp, theta = θ)
end

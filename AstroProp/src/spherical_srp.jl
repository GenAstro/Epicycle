# Copyright (C) 2025 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0
#
# Solar radiation pressure — cannonball (spherical) SRP with a pluggable shadow model.
# Shadow-factor formulas adapted from Hammerhead-Space AstroForceModels.jl (MIT) and
# Montenbruck & Gill §3.4.2.
#   Copyright (c) Hammerhead Space, MIT License.

const _C_M_S = 2.99792458e8        # speed of light [m/s]

# ─────────────────────────────── shadow model ────────────────────────────────
# The type of the `shadow` keyword. Each eclipse model is a subtype with a `_shadow_factor` method.
# The type stays internal: a model becomes supported when it ships with tests.
abstract type AbstractShadowModel end

"""
    DualCone()

A dual-cone shadow with both umbra and penumbra — a realistic eclipse (Montenbruck & Gill,
*Satellite Orbits*, §3.4.2).

# Examples
```julia
SolarRadiationPressure(earth; shadow = DualCone())
```
"""
struct DualCone <: AbstractShadowModel end

"""
    SmoothedConical(; sharpness = 3.25)

A dual-cone shadow whose penumbra is a smooth logistic curve rather than the exact overlap of two
disks, so the lighting factor and every derivative of it are continuous through eclipse entry and
exit. Use it where SRP feeds a gradient: optimal control, targeting with automatic-differentiation
partials, or a state transition matrix propagated across an eclipse boundary.

The lighting factor is

```math
F = \\frac{1}{1 + e^{-k u}}, \\qquad u = \\frac{\\alpha_D - \\alpha_B}{\\alpha_S}
```

where ``\\alpha_S`` and ``\\alpha_B`` are the apparent radii of the Sun and the occulting body seen
from the spacecraft, ``\\alpha_D`` is the angle between them, and ``k`` is `sharpness`. The curve is
centred where the Sun's centre sits on the body's limb and scaled by the Sun's apparent radius, so it
tracks the [`DualCone`](@ref) penumbra at any altitude. With the default `sharpness = 3.25` the
lighting factor is within 0.042 of `DualCone` at LEO and at GEO, and the two agree to within 1e-6
once the Sun's centre is more than about four of its apparent radii from the body's limb.

# Arguments
- `sharpness::Real`: ``k``, the slope of the transition in units of the Sun's apparent radius. Must
  be positive. Larger values approach `DualCone` and steepen the derivative.

# Notes
The logistic form follows Aziz et al., "A Smoothed Eclipse Model for Solar Electric Propulsion
Trajectory Optimization" (2019), which centres the curve on the outer edge of the penumbra with a
fixed width in radians. That form, as published, reports half sunlight where `DualCone` has full
sunlight at GEO, so this model centres and scales the curve on the penumbra instead.

The model assumes the occulting body looks larger than the Sun, which holds out to roughly 1.4
million km from the Earth. Beyond that, where the body only partly covers the Sun, the lighting factor
does not fall below the annular value ``1 - \\alpha_B^2/\\alpha_S^2``.

# Examples
```julia
SolarRadiationPressure(earth; shadow = SmoothedConical())
```
"""
struct SmoothedConical <: AbstractShadowModel
    sharpness::Float64

    function SmoothedConical(sharpness::Real)
        sharpness > 0 || throw(ArgumentError(
            "sharpness must be positive; got sharpness = $sharpness"))
        return new(Float64(sharpness))
    end
end

SmoothedConical(; sharpness::Real = 3.25) = SmoothedConical(sharpness)


# ─────────────────────────── solar radiation pressure ────────────────────────
"""
    SolarRadiationPressure(body; shadow = DualCone(),
                             solar_flux = 1367.0, nominal_sun = 149597870.691)

Solar radiation pressure on the spacecraft — the push of sunlight, with an eclipse model for the
central body's shadow.

The acceleration follows the cannonball model:

```math
\\vec{a}_{\\mathrm{SRP}} = F \\cdot \\frac{C_r A}{m} \\cdot \\frac{\\Phi}{c}
                          \\left(\\frac{r_{\\mathrm{AU}}}{|\\vec{r}_{s/c \\to \\odot}|}\\right)^{\\!2}
                          \\hat{r}_{\\odot \\to s/c}
```

where ``F \\in [0, 1]`` is the lighting factor from `shadow`, ``\\Phi`` is `solar_flux`, ``c`` is the
speed of light, and ``r_{\\mathrm{AU}}`` is `nominal_sun`.

# Arguments
- `body::CelestialBody`: positional, required — the central body whose shadow can eclipse the
  spacecraft.
- `shadow`: the eclipse model. [`DualCone`](@ref), umbra and penumbra, is the default.
  [`SmoothedConical`](@ref) is a differentiable approximation of it for gradient-based work.
- `solar_flux::Real`: the solar irradiance at 1 AU, W/m². Must be positive. Default `1367.0`
  (GMAT `SRP.Flux`).
- `nominal_sun::Real`: the reference Sun distance used for 1/r² scaling, km. Must be positive.
  Default `149597870.691` (GMAT `SRP.Nominal_Sun`).

# Notes
Reads reflectivity ``C_r`` and area ``A`` from the spacecraft's `SphericalSRP`, and mass from the
spacecraft — set `sc.srp` before propagating. The Sun's position is looked up from the ephemeris
via `AstroUniverse.translate(body, sun, t)` in km, inertial.

With `DualCone` the acceleration has a kink at each edge of the penumbra, and `propagate!` ends a
step at each one rather than stepping across it, so the integration error stays what the tolerance
asks for through eclipses. `SmoothedConical` has no kinks and needs no such steps.

Cross-validated against GMAT (`SRPModel = Spherical`); see `test/force_srp_spherical.jl`.

# Examples
```julia
using AstroProp, AstroUniverse
srp = SolarRadiationPressure(earth; shadow = DualCone(), solar_flux = 1367.0)
```
"""
struct SolarRadiationPressure{S<:AbstractShadowModel} <: OrbitODE
    central_body::CelestialBody
    shadow::S
    solar_flux::Float64        # W/m² at 1 AU   (GMAT SRP.Flux)
    nominal_sun::Float64       # km             (GMAT SRP.Nominal_Sun; the AU used for 1/r² scaling)
    R_sun::Float64             # km
    R_occ::Float64             # km (occulting body radius)
    dependencies::Vector{Type{<:AbstractVarTag}}
    num_funs::Int
end

function SolarRadiationPressure(body::CelestialBody;
                                  shadow::AbstractShadowModel = DualCone(),
                                  solar_flux::Real = 1367.0,           # GMAT default
                                  nominal_sun::Real = 149597870.691)   # GMAT default [km]
    solar_flux > 0 || throw(ArgumentError(
        "solar_flux must be positive; got solar_flux = $solar_flux W/m²"))
    nominal_sun > 0 || throw(ArgumentError(
        "nominal_sun must be positive; got nominal_sun = $nominal_sun km"))
    return SolarRadiationPressure(body, shadow, Float64(solar_flux), Float64(nominal_sun),
                                  sun.equatorial_radius, body.equatorial_radius,
                                  Type{<:AbstractVarTag}[PosVel], 6)
end

function Base.show(io::IO, ::MIME"text/plain", f::SolarRadiationPressure)
    println(io, "SolarRadiationPressure:")
    println(io, "  central_body = ", f.central_body.name)
    println(io, "  shadow       = ", nameof(typeof(f.shadow)), "()")
    println(io, "  solar_flux   = ", f.solar_flux,  " W/m²")
    println(io, "  nominal_sun  = ", f.nominal_sun, " km")
end
Base.show(io::IO, f::SolarRadiationPressure) = show(io, MIME"text/plain"(), f)

# Numerically stable angle between two vectors (Montenbruck/AstroForceModels form).
@inline function _angle_between(v1, v2)
    u1 = v1 ./ norm(v1)
    u2 = v2 ./ norm(v2)
    return 2.0 * atan(norm(u1 .- u2), norm(u1 .+ u2))
end

# Inside the occulting body the apparent radius is capped at π/2, a point in full shadow. A trial
# step of an adaptive integrator can put a stage there, and asin of a ratio above 1 threw a
# DomainError where the integrator would have rejected the step.
function _shadow_factor(::DualCone, r_sat, r_sun, R_sun, R_occ)
    R_ss = r_sat .- r_sun
    a = asin(min(R_sun / norm(R_ss), one(R_sun)))   # apparent radius of the Sun
    b = asin(min(R_occ / norm(r_sat), one(R_occ)))  # apparent radius of the occulting body; π/2 inside it
    c = _angle_between(R_ss, r_sat)       # apparent separation
    if c ≥ (b + a)
        return 1.0                        # full sun
    elseif c < (b - a)
        return 0.0                        # umbra
    elseif c < (a - b)
        return 1.0 - b^2 / a^2            # occulting body fully within the Sun disk
    else                                  # penumbra
        # The overlap of the two disks is two circular segments, one of each disk, cut by their
        # common chord at distance x from the Sun's centre with half-length y. Each segment is
        # r²(θ − sinθ cosθ) for its half-angle θ, taken by atan from the chord, which stays
        # accurate as the overlap closes. The usual form, a² acos(x/a) + b² acos((c − x)/b) − c y,
        # takes acos of ratios near 1, which loses half the digits; close to the planet, where b is
        # near a radian and a a few milliradians, that left the lighting factor wrong by parts in
        # 10⁴ near the edge, above 1 just inside it, and its gradient noise.
        x = (c^2 + a^2 - b^2) / (2.0 * c)
        y = sqrt(max((a - x) * (a + x), 1e-300))   # off zero so the derivative stays finite on the edge
        area = _segment(a, atan(y, x)) + _segment(b, atan(y, c - x))
        return 1.0 - area / (π * a^2)
    end
end

# The area of the segment of a disk of radius r cut off by a chord that subtends 2θ at the centre:
# r²(2θ − sin 2θ)/2, by its series where the difference would cancel.
@inline function _segment(r, θ)
    φ = 2θ
    s = abs(φ) < 1e-2 ? φ^3 / 6 * (1 - φ^2 / 20 * (1 - φ^2 / 42)) : φ - sin(φ)
    return r^2 * s / 2
end

# The logistic written so that neither branch overflows: deep in the umbra x is a few hundred.
# Both branches are the same function, so the value and its derivatives are continuous.
@inline _logistic(x) = x ≥ 0 ? 1 / (1 + exp(-x)) : exp(x) / (1 + exp(x))

function _shadow_factor(m::SmoothedConical, r_sat, r_sun, R_sun, R_occ)
    R_ss = r_sat .- r_sun
    a = asin(min(R_sun / norm(R_ss), one(R_sun)))   # apparent radius of the Sun
    b = asin(min(R_occ / norm(r_sat), one(R_occ)))  # apparent radius of the occulting body; π/2 inside it
    c = _angle_between(R_ss, r_sat)       # apparent separation
    F = _logistic(m.sharpness * (c - b) / a)
    floor = max(zero(F), 1 - b^2 / a^2)   # annular eclipse: the body cannot cover the whole Sun
    return floor + (1 - floor) * F
end

_sun_centred(force::SolarRadiationPressure) = force.central_body.naifid == sun.naifid

# The state Jacobian. With u = r − r_sun and K = Cr·A/m · Ψ · AU² / 10³, the acceleration is
# a = K F u/|u|³, F the shadow factor, so
#
#     ∂a/∂r = K (u ∇Fᵀ/|u|³ + F (I/|u|³ − 3 u uᵀ/|u|⁵)),   ∂a/∂v = 0,
#
# closed form but for ∇F, the gradient of a scalar of position, by ForwardDiff on the shadow
# function alone. It is zero in full sunlight and in the umbra; at a dual cone's penumbra edge it is
# the one-sided derivative of the side the state is on. About the Sun F = 1.
state_jac!(out::AbstractMatrix, force::SolarRadiationPressure, t::Time, y::AbstractVector, sc::Spacecraft) =
    _state_jac_ctx!(out, force, t, y, sc, nothing)

function _state_jac_ctx!(out::AbstractMatrix, force::SolarRadiationPressure, t::Time, y::AbstractVector,
                         sc::Spacecraft, params)
    geom = sc.srp
    geom === nothing && throw(ArgumentError(
        "sc.srp must be a SphericalSRP for SolarRadiationPressure; got nothing. " *
        "Set sc.srp = SphericalSRP(; c_r, srp_area) before propagating."))
    r = SVector{3}(y[1], y[2], y[3])
    r_sun = force_position(params, force.central_body, sun, t)
    K = geom.c_r * geom.srp_area / total_mass(sc) * (force.solar_flux / _C_M_S) * force.nominal_sun^2 / 1.0e3
    if _sun_centred(force)
        F, ∇F = 1.0, zero(SVector{3,Float64})
    else
        shadow(x) = _shadow_factor(force.shadow, x, r_sun, force.R_sun, force.R_occ)
        F = shadow(r)
        ∇F = SVector{3}(ForwardDiff.gradient(x -> shadow(SVector{3}(x[1], x[2], x[3])), Vector(r)))
    end
    u = r - r_sun
    d = norm(u)
    J = K * ((u * ∇F') / d^3 + F * (SMatrix{3,3,Float64}(I) / d^3 - 3 * (u * u') / d^5))
    @inbounds for i in 1:3
        out[i, i + 3] += 1.0
    end
    @inbounds for j in 1:3, i in 1:3
        out[3 + i, j] += J[i, j]
    end
    return nothing
end

param_jac!(out::AbstractVector, force::SolarRadiationPressure, tag::Mass, t::Time, y::AbstractVector, sc::Spacecraft) =
    _param_jac_ctx!(out, force, tag, t, y, sc, nothing)
_param_jac_ctx!(out::AbstractVector, force::SolarRadiationPressure, ::Mass, t, y, sc, params) =
    _inverse_mass_partial!(out, force, t, y, sc, params)

function accel_eval!(force::SolarRadiationPressure, t::Time, x̄::AbstractVector, x̄̇::AbstractVector,
                     sc::Spacecraft, params; jac::Dict = Dict())
    geom = sc.srp
    geom === nothing && throw(ArgumentError(
        "sc.srp must be a SphericalSRP for SolarRadiationPressure; got nothing. " *
        "Set sc.srp = SphericalSRP(; c_r, srp_area) before propagating."))
    r_sat  = SVector{3}(x̄[1], x̄[2], x̄[3])
    r_sun  = force_position(params, force.central_body, sun, t)       # Earth→Sun, km, inertial
    RC = geom.c_r * geom.srp_area / total_mass(sc)                    # Cr·A/m [m²/kg]
    Ψ  = force.solar_flux / _C_M_S                                    # N/m²
    # About the Sun there is no shadow: the light source cannot occult itself.
    F  = _sun_centred(force) ? one(eltype(r_sat)) :
         _shadow_factor(force.shadow, r_sat, r_sun, force.R_sun, force.R_occ)
    R_ss  = r_sat - r_sun
    d     = norm(R_ss)
    F_srp = F * RC * Ψ * (force.nominal_sun / d)^2 / 1.0e3            # → km/s², away from Sun
    x̄̇[1] = x̄[4]; x̄̇[2] = x̄[5]; x̄̇[3] = x̄[6]
    x̄̇[4] = F_srp * R_ss[1] / d
    x̄̇[5] = F_srp * R_ss[2] / d
    x̄̇[6] = F_srp * R_ss[3] / d
    return x̄̇
end

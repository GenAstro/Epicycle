# Copyright (C) 2025 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

"""
    PointMassGravity(body, perturbers = (); include_center = true)

Newtonian point-mass gravity from the central `body` and any perturbing bodies, each treated as a
point mass.

# Arguments
- `body::CelestialBody`: the central body.
- `perturbers`: a tuple of additional bodies — the Moon, the Sun, the planets — as point-mass
  perturbers.
- `include_center`: whether to add the central body's own gravity. Set it `false` to get *only* the
  perturbing bodies, so you can add third bodies alongside a `HarmonicGravity` model of the same
  central body without counting the central gravity twice.

# Examples
```julia
grav  = PointMassGravity(earth, (moon, sun))                          # Earth + third bodies
third = PointMassGravity(earth, (moon, sun); include_center = false)  # third bodies only
```
"""
struct PointMassGravity <: AbstractGravityForce
    central_body::CelestialBody
    pert_bodies::Tuple{Vararg{CelestialBody}}
    include_center::Bool
    dependencies::Vector{Type{<:AbstractVarTag}}
    num_funs::Int

    function PointMassGravity(central_body::CelestialBody,
                              perturbers::Tuple{Vararg{CelestialBody}} = ();
                              include_center::Bool = true)
        all_bodies = (central_body, perturbers...)
        check_duplicates(all_bodies)
        return new(central_body, perturbers, include_center, [PosVel], 6)
    end
end

# ---------------------------------------------------------------------------
# Kernel — generic in mu for ForwardDiff
# ---------------------------------------------------------------------------

"""
    _gravity_accel(mu, r) -> Vector

Point-mass gravitational acceleration kernel.  Generic in `mu::T` so that
`ForwardDiff.derivative` can seed mu with a Dual number for exact ∂f/∂μ.

a = -μ · r / ‖r‖³
"""
@inline function _gravity_accel(mu::T, r̄::AbstractVector) where T
    return -mu .* r̄ ./ norm(r̄)^3
end

"""
    compute_point_mass_gravity!(t, posvel, dy, center, pert_bodies;
                               include_center = true, tol = 1e-12, params = nothing)

Write the Cartesian state derivative for point-mass gravity into `dy`.

`posvel` holds position in km and velocity in km/s, relative to `center` in inertial axes.
The first three entries of `dy` are the input velocity; the last three are acceleration in km/s².
Each third-body contribution includes the spacecraft's direct acceleration and subtracts the
central body's acceleration. Set `include_center = false` to omit the central gravity term.

`tol` is the minimum permitted distance in km from the central body or a perturbing body;
the default is 1e-12. A distance below it raises an error. `params` can supply a shared force
context for ephemeris calculations. Body gravitational parameters must be in km³/s².

# Returns
`nothing`; the result is written into `dy`.
"""
function compute_point_mass_gravity!(
    t::Time,
    posvel::AbstractVector{T},
    x̄̇::AbstractVector{T},
    center::CelestialBody,
    pert_bodies::Tuple{Vararg{CelestialBody}};
    include_center::Bool = true,
    tol::Real = 1e-12,
    params = nothing,
) where T
    r̄ = posvel[1:3]
    r = norm(r̄)

    if r < tol
        error("Computation of acceleration failed: Position is less than tol and approaching singularity.")
    end

    acc = include_center ? _gravity_accel(center.mu, r̄) : zeros(T, 3)

    for pert in pert_bodies
        r̄ₖ = force_position(params, center, pert, t)
        r̄ᵣ = r̄ₖ - r̄
        rᵣ = norm(r̄ᵣ)
        if rᵣ < tol
            error("Computation of acceleration failed: Perturbing body vector is less than tol and approaching singularity.")
        end
        acc += pert.mu * (r̄ᵣ / rᵣ^3 - r̄ₖ / norm(r̄ₖ)^3)
    end

    x̄̇[1:3] = posvel[4:6]
    x̄̇[4:6] = acc
    return nothing
end

"""
    accel_eval!(model::PointMassGravity, t::Time, x̄::AbstractVector,
                 x̄̇::AbstractVector, sc::Spacecraft, params)

Evaluate the acceleration due to point-mass gravity from central and perturbing bodies.
"""
function accel_eval!(model::PointMassGravity, t::Time, x̄::AbstractVector,
                        x̄̇::AbstractVector, sc::Spacecraft, params)
    compute_point_mass_gravity!(t, x̄, x̄̇, model.central_body, model.pert_bodies;
                                include_center = model.include_center, params = params)
    return x̄̇
end

# ---------------------------------------------------------------------------
# state_jac! — A = ∂f/∂y  (analytic registration via dispatch)
# ---------------------------------------------------------------------------

state_jac!(out::AbstractMatrix, m::PointMassGravity, t::Time, y::AbstractVector, sc::Spacecraft) =
    _state_jac_ctx!(out, m, t, y, sc, nothing)

# The perturbers' positions come through force_position, as in the acceleration: from the shared
# context when eval_jacobian! passes one, and from the ephemeris directly otherwise.
function _state_jac_ctx!(out::AbstractMatrix, m::PointMassGravity, t::Time,
                         y::AbstractVector, sc::Spacecraft, params)
    r̄ = SVector{3}(y[1], y[2], y[3])
    r = norm(r̄)
    I3 = SMatrix{3,3,Float64}(I)

    # ∂ṙ/∂v = I₃
    @inbounds for i in 1:3
        out[i, i + 3] += 1.0
    end

    # ∂v̇/∂r = μ·(3r̂r̂ᵀ − I)/r³  for the central body, when this force includes it
    ∂v̇∂r = m.include_center ? m.central_body.mu * (3 * (r̄ * r̄') / r^5 - I3 / r^3) :
                              zero(SMatrix{3,3,Float64})

    # Perturber contributions
    for pert in m.pert_bodies
        r̄ₖ = force_position(params, m.central_body, pert, t)
        r̄ᵣ = r̄ₖ - r̄
        rᵣ = norm(r̄ᵣ)
        ∂v̇∂r += pert.mu * (-I3 / rᵣ^3 + 3 * (r̄ᵣ * r̄ᵣ') / rᵣ^5)
    end

    @inbounds for j in 1:3, i in 1:3
        out[3 + i, j] += ∂v̇∂r[i, j]
    end
    return nothing
end

# ---------------------------------------------------------------------------
# param_jac! — B = ∂f/∂p  (analytic registration via dispatch)
# ---------------------------------------------------------------------------

# With the tag alone, the μ is the central body's.
function param_jac!(out::AbstractVector, m::PointMassGravity, ::Mu, t::Time,
                     y::AbstractVector, sc::Spacecraft)
    # Without the central term this force does not depend on the central body's μ.
    m.include_center || return nothing
    r̄ = y[1:3]
    out[4:6] .+= ForwardDiff.derivative(
        μ -> _gravity_accel(μ, r̄), m.central_body.mu)
    return nothing
end

# Gravity does not depend on the spacecraft's mass.
param_jac!(::AbstractVector, ::PointMassGravity, ::Mass, ::Time, ::AbstractVector, ::Spacecraft) = nothing

# With the body, the μ is that body's: the central term, a perturber's direct and indirect terms, or
# nothing for a body this force does not hold. Bodies are matched by identity, not by name, because
# changing the μ of a separate object of the same name does not change this force.
function _param_jac_of!(out::AbstractVector, m::PointMassGravity, body::CelestialBody, tag::Mu,
                        t, y, sc, params)
    body === m.central_body && return param_jac!(out, m, tag, t, y, sc)
    any(b -> b === body, m.pert_bodies) || return nothing
    r̄ₖ = force_position(params, m.central_body, body, t)
    r̄ᵣ = r̄ₖ - SVector{3}(y[1], y[2], y[3])
    out[4:6] .+= r̄ᵣ / norm(r̄ᵣ)^3 - r̄ₖ / norm(r̄ₖ)^3
    return nothing
end

"""
    function check_duplicates(bodies::Tuple{Vararg{CelestialBody}})
    
Validate that all names in force model are unique
"""
function check_duplicates(bodies::Tuple{Vararg{CelestialBody}})
    seen = Dict{String, Int}()
    for b in bodies
        name = b.name
        seen[name] = get(seen, name, 0) + 1
        if seen[name] > 1
            error("The CelestialBody $name is included in force model multiple times.")
        end
    end
end

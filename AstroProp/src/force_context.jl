# Copyright (C) 2026 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0
#
# What the forces in one evaluation of the equations of motion share.
#
# Every force in a ForceModel is evaluated at the same epoch, and several need the same things
# there: the epoch in TDB, TT and UTC, the central body's rotation into its fixed axes, and the
# positions of the Sun and Moon. Each force used to compute its own. Converting TT to TDB runs the
# full TDB−TT series, and with gravity, drag, relativity, third bodies, SRP and tides each doing
# it, time conversion was a third of the right-hand side in the one-day LEO full-force benchmark,
# and the Earth's rotation, computed three times, another quarter.
#
# `_build_odes!` hands the forces a `ForceContext` in `params`, reset at each evaluation. A force
# asks it through `force_epoch`, `force_rotation`, `force_position` and `force_state`, which
# compute a value on first use in that evaluation and return the same value after that. With no
# context, or one for another epoch, they compute the value directly, so a force gives the same
# result inside a propagation and out of it.
#
# A context belongs to one propagation and is not safe to share between threads.

mutable struct ForceContext
    time::Union{Nothing, Time{Float64}}
    epoch::Union{Nothing, EpochScales{Float64}}
    rotation_keys::Vector{Tuple{UInt, Int}}
    rotations::Vector{SMatrix{6,6,Float64,36}}
    position_keys::Vector{Tuple{Int, Int}}
    positions::Vector{SVector{3,Float64}}
    state_keys::Vector{Tuple{Int, Int}}
    states::Vector{SVector{6,Float64}}
    # An epoch inside the stretch between force breakpoints the integrator is in, or `nothing`
    # when the solve has no breakpoints. It outlives `_reset!`: the integration moves it on as it
    # passes each breakpoint (discontinuities.jl).
    piece::Union{Nothing, Time{Float64}}
end

ForceContext() = ForceContext(nothing, nothing,
                              Tuple{UInt, Int}[], SMatrix{6,6,Float64,36}[],
                              Tuple{Int, Int}[], SVector{3,Float64}[],
                              Tuple{Int, Int}[], SVector{6,Float64}[], nothing)

# Start an evaluation at `t`. A time that is not Float64, as when the epoch itself is
# differentiated, leaves the context unused.
function _reset!(ctx::ForceContext, t)
    ctx.time  = t isa Time{Float64} ? t : nothing
    ctx.epoch = nothing
    empty!(ctx.rotation_keys); empty!(ctx.rotations)
    empty!(ctx.position_keys); empty!(ctx.positions)
    empty!(ctx.state_keys);    empty!(ctx.states)
    return ctx
end
_reset!(::Nothing, t) = nothing

# The context in `params` if it is for epoch `t`, otherwise `nothing`.
_context(params::NamedTuple, t::Time) =
    haskey(params, :context) && params.context isa ForceContext && params.context.time === t ?
        params.context : nothing
_context(params, t) = nothing

"""
    force_epoch(params, t::Time) -> EpochScales

The epoch `t` as TDB, TT and UTC Julian dates (`.tdb`, `.tt`, `.utc`), converted once per
evaluation of the equations of motion. A force reads its time scales here rather than from
`t.tdb` and `t.utc`, which convert again on every call.
"""
# AstroFrames' own conversion, which carries UTC in two parts, so a rotation from the context is the
# one `body_fixed_rotation(model, naifid, t)` gives, to the bit.
function force_epoch(params, t::Time)
    ctx = _context(params, t)
    ctx === nothing && return EpochScales(t)
    e = ctx.epoch
    if e === nothing
        e = EpochScales(t)
        ctx.epoch = e
    end
    return e
end

"""
    force_rotation(params, orientation, naifid, t::Time) -> SMatrix{6,6}

`body_fixed_rotation(orientation, naifid, t)`, computed once per evaluation for each orientation
and body.
"""
function force_rotation(params, orientation::AbstractOrientationModel, naifid::Integer, t::Time)
    ctx = _context(params, t)
    ctx === nothing && return body_fixed_rotation(orientation, naifid, t)
    key = (objectid(orientation), Int(naifid))
    i = findfirst(==(key), ctx.rotation_keys)
    i === nothing || return ctx.rotations[i]
    M = SMatrix{6,6,Float64,36}(body_fixed_rotation(orientation, naifid, force_epoch(params, t)))
    push!(ctx.rotation_keys, key)
    push!(ctx.rotations, M)
    return M
end

"""
    force_position(params, from::CelestialBody, to::CelestialBody, t::Time) -> SVector{3}

`translate(from, to, t)`, km in ICRF axes, looked up once per evaluation for each pair.
"""
function force_position(params, from::CelestialBody, to::CelestialBody, t::Time)
    ctx = _context(params, t)
    ctx === nothing && return SVector{3}(translate(from, to, t))
    key = (from.naifid, to.naifid)
    i = findfirst(==(key), ctx.position_keys)
    i === nothing || return ctx.positions[i]
    r = SVector{3,Float64}(translate(from, to, epoch_tdb_time(force_epoch(params, t))))
    push!(ctx.position_keys, key)
    push!(ctx.positions, r)
    return r
end

"""
    force_state(params, from::CelestialBody, to::CelestialBody, t::Time) -> SVector{6}

`translate_state(from, to, t)`, km and km/s in ICRF axes, looked up once per evaluation for
each pair.
"""
function force_state(params, from::CelestialBody, to::CelestialBody, t::Time)
    ctx = _context(params, t)
    ctx === nothing && return SVector{6}(translate_state(from, to, t))
    key = (from.naifid, to.naifid)
    i = findfirst(==(key), ctx.state_keys)
    i === nothing || return ctx.states[i]
    s = SVector{6,Float64}(translate_state(from, to, epoch_tdb_time(force_epoch(params, t))))
    push!(ctx.state_keys, key)
    push!(ctx.states, s)
    return s
end

# ─────────────────────────── analytic partials with the context ───────────────────────────
#
# A force's analytic partials are registered through EpicycleBase's state_jac!(out, force, t, y,
# sc) and param_jac!(out, force, tag, t, y, sc), which carry no context. eval_jacobian! calls these
# two instead, so a force of this package can take the context and share the epoch, rotations and
# ephemeris already computed at t; any other force falls through to its registered method.
_state_jac_ctx!(out, force, t, y, sc, params) = state_jac!(out, force, t, y, sc)
_param_jac_ctx!(out::AbstractMatrix, force, tag, t, y, sc, params) = param_jac!(out, force, tag, t, y, sc)
# A scalar parameter takes a vector of partials; a vector quantity that happens to have one
# component still reaches the force's matrix method, as one column.
function _param_jac_ctx!(out::AbstractVector, force, tag, t, y, sc, params)
    applicable(param_jac!, out, force, tag, t, y, sc) && return param_jac!(out, force, tag, t, y, sc)
    return param_jac!(reshape(out, :, 1), force, tag, t, y, sc)
end
# The tag says which quantity; the model says whose. A force that can depend on the same quantity of
# several models, as gravity does on the μ of several bodies, adds a method here for the model.
_param_jac_of!(out, force, model, tag, t, y, sc, params) = _param_jac_ctx!(out, force, tag, t, y, sc, params)

# A mass is one spacecraft's: another's does not move this one.
_param_jac_of!(out, force, model::Spacecraft, tag::Mass, t, y, sc, params) =
    model === sc ? _param_jac_ctx!(out, force, tag, t, y, sc, params) : nothing

# A force on the spacecraft's surface gives an acceleration proportional to 1/m, so ∂a/∂m = −a/m. The
# mass is constant through an integration: an impulsive burn in a trajectory does not change it.
function _inverse_mass_partial!(out::AbstractVector, force, t, y, sc, params)
    acc = zeros(eltype(out), 6)
    accel_eval!(force, t, y, acc, sc, params)
    out[4:6] .-= view(acc, 4:6) ./ total_mass(sc)
    return nothing
end

"""
    accel_and_jac!(acc, jac, force, t, y, sc, params)

Evaluate `force`'s acceleration and its state Jacobian together, for a force that shares work
between the two (a gravity field whose recursion gives both, a density evaluated once for its value
and gradient). Writes the force's state derivative into `acc` (six elements, as `accel_eval!` does)
and adds ∂f/∂y into `jac` (6 × 6), with `params` carrying the shared `ForceContext`.

Defining a method for a force type is the registration; there is no default. A force without one
is evaluated by `accel_eval!` and its own Jacobian route (`state_jac!`, or ForwardDiff), so a
method here is an optimization, never a requirement. Parameter partials keep their own route
through `param_jac!`.
"""
function accel_and_jac! end

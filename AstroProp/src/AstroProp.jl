# Copyright (C) 2025 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

__precompile__()

"""
    module AstroProp

Propagate spacecraft orbits, locate orbital events and compute trajectory sensitivities.
"""
module AstroProp

# The solvers we name, and nothing else. OrdinaryDiffEq the metapackage pulls 176 packages
# against 91 for these, so eighty-five packages of stiff and specialist solvers used to load on
# every `using` and were never called. SciMLBase carries ODEProblem and the callbacks;
# CommonSolve carries `solve`.
using SciMLBase, CommonSolve
using OrdinaryDiffEqTsit5, OrdinaryDiffEqVerner
using LinearAlgebra
using ForwardDiff

using EpicycleBase
using AstroStates
using AstroEpochs
using AstroUniverse
using AstroFrames
using AstroModels: Spacecraft, to_posvel, set_posvel!, total_mass, SphericalDrag, AbstractDragGeometry, SphericalSRP, AbstractSRPGeometry
using AstroModels: HistorySegment, SpacecraftHistory, push_segment!
using AstroCallbacks: Calc
import AstroCallbacks

using SatelliteToolboxTransformations: r_eci_to_ecef, ecef_to_geodetic,
                                       J2000, ITRF, DCM
import SatelliteToolboxBase: EARTH_ANGULAR_SPEED
using StaticArrays: SVector, SMatrix

import EpicycleBase: AbstractFun
import AstroUniverse: translate
import AstroUniverse: Mu                   # re-export below
import AstroModels: Mass                   # re-export below
import EpicycleBase: AbstractStateTag, AbstractParamTag, AbstractVarTag
import EpicycleBase: ModelVariable, get_field, set_field!
# state_jac! and param_jac! are EpicycleBase's extension interface, declared there as
# bare generics. They have to be imported to be extended: defined at this module's top
# level after a plain `using`, each definition creates a NEW AstroProp function, and the
# eight force-model methods below hang off it where nobody dispatching on the interface
# can see them.
import EpicycleBase: state_jac!, param_jac!
import CommonSolve: solve                  # extended below for OrbitODEProblem

export IntegratorConfig
export Tsit5, Vern7, Vern9                 # the integrators AstroProp loads, so `using AstroProp` runs
export propagate!, ForceModel
export PosVel
export PointMassGravity, accel_eval!
export HarmonicGravity, AtmosphericDrag, SolarRadiationPressure
export Zonal, Exponential
export DualCone, SmoothedConical
export AbstractGeopotential, AbstractDensityModel, density, density_gradient
export geopotential_accel, geopotential_gradient, geopotential_accel_gradient, geopotential_data, max_degree, max_order
export AbstractTideModel, field_radius, tide_system, atmosphere_body
export gravity_center, includes_central
export SphericalDrag, SphericalSRP, total_mass

export OrbitODE
export OrbitPropagator, StopAt
export PropDurationSeconds, PropDurationDays
export duration, duration!

export Mu, Mass                            # pass-through from AstroUniverse / AstroModels
export JacobianConfig, JacobianResult
export eval_jacobian!, eval_jacobian, eval_accel_and_jacobian!, accel_and_jac!, state_jac!, param_jac!
export fd_differentiate_wrt
export STMConfig, OrbitODEProblem, PropagationResult, solve
export TrajectoryLayout, AbstractTrajectory, TrajectoryData, AbstractEvent, ImpulseEvent
export sensitivity, stm, transition_matrix, columns, column, segments, dynamics_columns, force_breakpoints, component_labels
export DeltaV                               # pass-through from AstroManeuvers

"""
    PosVel <: AbstractStateTag

Tag singleton identifying the 6-element position–velocity state on a `Spacecraft`.
Use with `get_field` / `set_field!` and as the `tag` for state-vector solve-fors
and sensitivity blocks.

# Identity
`(sc, PosVel())` is the canonical `(obj, tag)` pair for the propagated
spacecraft state.  `get_field(sc, PosVel())` returns `[r..., v...]` (length 6);
`set_field!(sc, PosVel(), x)` writes back through `set_posvel!`.
"""
struct PosVel <: AbstractStateTag end

"""Return the position–velocity state of `sc` as a length-6 vector `[r..., v...]`."""
get_field(sc::Spacecraft, ::PosVel) = to_posvel(sc)

"""Write the position–velocity state of `sc` from a length-6 vector `[r..., v...]`."""
function set_field!(sc::Spacecraft, ::PosVel, x::AbstractVector)
    set_posvel!(sc, x)
    return nothing
end

"""
    OrbitODE

Abstract type for a force that acts on a spacecraft during propagation.

A force of your own subtypes `OrbitODE` and adds one method of [`accel_eval!`](@ref). A
`ForceModel` then sums it with the built-in forces for `propagate!`, for a collocation phase flown
by a `ForceModel`, and for the state transition matrix and sensitivity propagation.
"""
abstract type OrbitODE <: AbstractFun end

"""
    accel_eval!(force, t, y, dy, sc, params) -> dy

Write one force's contribution to the time derivative of a spacecraft's state.

# Arguments
- `force`: The force, a subtype of [`OrbitODE`](@ref).
- `t::Time`: The epoch of the evaluation.
- `y`: The state: position and velocity in km and km/s, followed by any further components the
  caller integrates, such as mass in a collocation phase.
- `dy`: The buffer this force writes into, the same length as `y`.
- `sc`: The spacecraft the force acts on, which carries its mass and drag and SRP geometry.
- `params`: Passed through by the caller. A collocation phase flown by a `ForceModel` passes
  `(control = u, params = p)`; `propagate!` passes internal bookkeeping a force does not read.

# Returns
`dy`.

# Notes
Every caller hands each force a buffer of zeros and sums the forces afterwards, so a method may
assign its contribution or add it, with the same result. Rows 4 to 6 are this force's acceleration
in km/s². Rows past 6 are summed across forces in the same way, so two thrusters that each write
a mass flow rate both count. Rows 1 to 3, ṙ = v, are written once by the caller, and whatever a
force writes there is ignored.

A method should accept `y` and `dy` of any element type, not only `Float64`: the Jacobian of a
force with no analytic `state_jac!` is taken by automatic differentiation through this method.
"""
function accel_eval! end


# Common supertype for gravity force models recognised by `_find_center`.
abstract type AbstractGravityForce <: OrbitODE end

include("force_context.jl")
include("point_mass_gravity.jl")
include("harmonic_gravity.jl")
include("zonal_gravity.jl")
include("atmospheric_drag.jl")
include("exponential_atmosphere.jl")
include("spherical_srp.jl")

"""
    IntegratorConfig(integrator; dt = 5000.0, reltol = 1e-9, abstol = 1e-9)

Set the numerical integration algorithm, initial step and local error tolerances for orbit
propagation. The tolerances control the solver's error estimate, not a bound on the final orbit error.

# Fields
- `integrator::Any`: ODE solver algorithm (e.g., `Vern7()`, `Tsit5()`)
- `dt::Float64`: First step, in seconds. The integrator then adjusts its steps to meet `reltol` and `abstol`,
  unless `propagate!` is called with `adaptive = false`, which makes every step `dt`. `propagate!` uses
  `dt`; `TrajectoryData` and `OrbitODEProblem` choose their own first step from the tolerances
- `reltol::Float64`: Relative tolerance for integration accuracy
- `abstol::Float64`: Absolute scale for the local error estimate, in the units of each integrated
  component: km for position and km/s for velocity

# Example
```julia
integ = IntegratorConfig(Vern7(); dt=3600.0, abstol = 1e-12, reltol=1e-12)
```
"""
struct IntegratorConfig
    integrator::Any                         
    dt::Float64
    reltol::Float64                       
    abstol::Float64                        

    function IntegratorConfig(
        integrator;
        dt::Real = 5000.0,
        reltol = 1e-9,
        abstol = 1e-9
    )
        new(integrator, dt, reltol, abstol)
    end
end

"""
    ForceModel(forces...)
    ForceModel(force_tuple)

Combine the forces acting on a spacecraft. The resulting acceleration is the sum of their
contributions.

# Fields
- `forces::NTuple{N, OrbitODE}`: Tuple of force models (e.g., gravity, drag, solar radiation pressure)
- `center::Union{CelestialBody, Nothing}`: Central gravitational body, determined automatically from forces


Forces that name a central body must name the same one. At most one may supply its central
gravity term; duplicate central gravity is an error. A model is not required to contain central gravity.

# Example
```julia
gravity = PointMassGravity(earth, ())
model = ForceModel(gravity)
```
"""
struct ForceModel{N} <: OrbitODE
    forces::NTuple{N, OrbitODE}
    center::Union{CelestialBody, Nothing}
end

include("discontinuities.jl")
include("orbit_propagator.jl")
include("jacobian_config.jl")
include("orbit_ode_problem.jl")
include("variational.jl")
include("trajectory.jl")

"""
    ForceModel(forces...)
    ForceModel(force_tuple)

Create a force model for orbital propagation from one or more force components.

# Arguments
- `forces...`: Variable number of force objects (e.g., `PointMassGravity`)
- `force_tuple`: Tuple of force objects

# Returns
- `ForceModel{N}`: Force model with N force components

The central body is taken from the forces that name one. These bodies must agree, and at most
one force may supply the central gravity term.

# Examples
```julia
gravity = PointMassGravity(earth)
model = ForceModel(gravity)
```
"""
function ForceModel(forces::Tuple{Vararg{OrbitODE}})
    center = _find_center(forces)
    return ForceModel{length(forces)}(forces, center)
end

ForceModel(force::T) where {T<:OrbitODE} = ForceModel((force,))

# Varargs form so heterogeneous forces compose as `ForceModel(gravity, drag, ...)`.
ForceModel(forces::OrbitODE...) = ForceModel(forces)

"""
    gravity_center(force) -> Union{CelestialBody, Nothing}

The central body a force is referenced to, or `nothing`, the default, if it names none. Gravity,
drag and solar radiation pressure return theirs, and `ForceModel` checks that they all name the same
one. A new force joins that check by adding a method here.
"""
gravity_center(::OrbitODE)             = nothing
gravity_center(f::PointMassGravity)    = f.central_body
gravity_center(f::HarmonicGravity)     = f.central_body
gravity_center(f::AtmosphericDrag)     = f.central_body
gravity_center(f::SolarRadiationPressure) = f.central_body

"""
    includes_central(force) -> Bool

Whether a gravity force adds the central body's own gravity (the monopole term). `ForceModel` uses
this to prevent more than one model from supplying the central term for a given body. Defaults
to `false`; it does not check that a central term is present.
"""
includes_central(::OrbitODE)          = false
includes_central(f::PointMassGravity) = f.include_center
includes_central(f::HarmonicGravity)  = true

function _find_center(forces::Tuple)
    centers      = CelestialBody[]   # every gravity force's reference body
    with_central = CelestialBody[]   # the forces that add the central monopole
    for f in forces
        c = gravity_center(f)
        c === nothing && continue
        push!(centers, c)
        includes_central(f) && push!(with_central, c)
    end
    # FR-FORCE-16: only one force may add the central term for a given body.
    for i in eachindex(with_central), j in (i + 1):lastindex(with_central)
        with_central[i] === with_central[j] &&
            error("ForceModel: two gravity forces both include the central term for " *
                  "'$(with_central[i].name)'. Set `include_center = false` on the point-mass " *
                  "force so only one model provides the central gravity for that body.")
    end
    isempty(centers) && return nothing
    all(c -> c === centers[1], centers) ||
        error("ForceModel: the gravity forces reference different central bodies.")
    return centers[1]
end

# The epoch a propagation's equations of motion are integrated from, in the time scale they are
# integrated in: TT about the Earth, TDB about any other body, where the dynamics and the ephemeris
# are barycentric. Every path that integrates, `propagate!` and `OrbitODEProblem`, starts here, so
# its elapsed seconds are seconds of that scale and the forces' time arguments are exact.
_dynamical_epoch(forces::ForceModel, t::Time) = forces.center === earth ? t.tt : t.tdb

# The spacecraft and forces of one propagation, as the engine below consumes them. Internal:
# `propagate!(::OrbitPropagator, ...)` builds one per call.
struct DynSys
    spacecraft::Vector{<:Spacecraft}
    forces::OrbitODE

    function DynSys(; spacecraft::Vector{<:Spacecraft},
                      forces::OrbitODE,
                      )
        return new(spacecraft, forces)
    end
end

# ─────────────────────────────── the integration frame ──────────────────────────────────
#
# The forces work in one frame: centred on the force model's central body, with ICRF axes. A
# spacecraft keeps its state in whatever coordinate system it carries, so the state is converted
# into the integration frame when a propagation starts, out of it wherever a stop condition reads
# the spacecraft, and back into the spacecraft's own coordinate system when the propagation ends.
# Until 2026-09-30 none of this happened: the raw numbers went in and came out, so a spacecraft
# held in Moon-centred coordinates and propagated by an Earth-centred force model was integrated as
# if its state were relative to the Earth, with no error.
#
# When the two frames are the same, which is the usual case, nothing is converted.

"""
    _integration_frame(forces, sc) -> CoordinateSystem

The frame the forces integrate `sc` in: the force model's central body with ICRF axes, or the
spacecraft's own coordinate system when the model has no central body.
"""
function _integration_frame(forces::ForceModel, sc::Spacecraft)
    c  = forces.center
    cs = sc.coord_sys
    # The spacecraft's own object when it already is that frame, so its history keeps its label.
    (c === nothing || (cs.origin === c && _icrf_axes(cs.axes))) && return cs
    return CoordinateSystem(c, ICRF())
end

_integration_frame(forces, sc::Spacecraft) = sc.coord_sys     # a force that is not a ForceModel

"""
    _start_epoch(forces, sc) -> Time

The epoch a propagation counts from, on the dynamical time scale of the integration: TT when the
central body is the Earth, TDB otherwise. `propagate!`, its time-based stops and `OrbitODEProblem`
all use this one rule.
"""
_start_epoch(forces::ForceModel, sc::Spacecraft) = _dynamical_epoch(forces, sc.time)
_start_epoch(forces, sc::Spacecraft) = sc.time.tdb

"""
    _epoch_at(start, t) -> Time

The epoch `t` seconds after `start`, on `start`'s scale, as a Julian date. Added to the fraction of
the day, so the two-part date keeps its precision.
"""
_epoch_at(start::Time, t::Real) = Time(start.jd1, start.jd2 + t / 86400.0, start.scale, JD())

"""
    _same_frame(a, b) -> Bool

Whether two coordinate systems are the same frame: the same origin and the same axes, counting
`GCRF` as `ICRF`. `CoordinateSystem` is mutable and defines no `==`, so two equal frames built
separately are not `==`.
"""
_same_frame(a, b) = a === b ||
    (a.origin === b.origin && (typeof(a.axes) === typeof(b.axes) || (_icrf_axes(a.axes) && _icrf_axes(b.axes))))

# GCRF is ICRF's orientation at the Earth; AstroFrames rotates between them by the identity.
_icrf_axes(axes) = axes isa ICRF || axes isa GCRF

"""
    _posvel_in(sc, cs) -> Vector

The spacecraft's position and velocity expressed in coordinate system `cs`, at its own epoch.
"""
_posvel_in(sc::Spacecraft, cs) =
    _same_frame(cs, sc.coord_sys) ? to_posvel(sc) : to_vector(CartesianState(sc, cs))

"""
    _set_posvel_from!(sc, x, cs)

Write `x`, a position and velocity in coordinate system `cs` at the spacecraft's current epoch,
into the spacecraft in its own coordinate system. Set the epoch first.
"""
function _set_posvel_from!(sc::Spacecraft, x::AbstractVector, cs)
    if _same_frame(cs, sc.coord_sys)
        set_posvel!(sc, x)
    else
        set_posvel!(sc, to_vector(CartesianState(Coordinate(x, cs, sc.time), sc.coord_sys)))
    end
    return sc
end

function _build_odereg(spacecraft_list::Vector{<:Spacecraft})
    reg = Dict{Spacecraft, Dict{Symbol, UnitRange{Int}}}()
    index = 1
    for sc in spacecraft_list
        reg[sc] = Dict(:posvel => index:(index+5))
        index += 6
    end
    return reg
end

function _build_odes!(model::ForceModel, start_epoch, du, u, p, t, spacecraft_list::Vector{<:Spacecraft})
    odereg = p[:odereg]
    # One epoch for every force and spacecraft, and the context the forces share at it.
    current_time = start_epoch + t/86400.0
    haskey(p, :context) && _reset!(p.context, current_time)
    for sc in spacecraft_list
        idxs = odereg[sc][:posvel]
        posvel = u[idxs[1:6]]

        acc = zeros(eltype(posvel), 6)
        a_sum = zeros(eltype(posvel), 3)
        for force in model.forces
            # A fresh buffer per force. Built-in forces overwrite what they write and a user force
            # may add to it; without the reset an additive force counted every earlier force again.
            fill!(acc, zero(eltype(acc)))
            accel_eval!(force, _piece_time(force, current_time, p), posvel, acc, sc, p)
            # Superimpose acceleration contributions only; kinematics set once below.
            a_sum[1] += acc[4]; a_sum[2] += acc[5]; a_sum[3] += acc[6]
        end
        du[idxs[1]] = posvel[4]; du[idxs[2]] = posvel[5]; du[idxs[3]] = posvel[6]
        du[idxs[4]] = a_sum[1];  du[idxs[5]] = a_sum[2];  du[idxs[6]] = a_sum[3]
    end
end

function _build_state(model::ForceModel, spacecraft_list::Vector{<:Spacecraft}, odereg::Dict)
    max_index = maximum([maximum(v[:posvel]) for v in values(odereg)])

    # Each spacecraft's state in the integration frame, whatever coordinate system it is held in.
    states = Dict(sc => _posvel_in(sc, _integration_frame(model, sc)) for sc in spacecraft_list)
    state_vector = zeros(eltype(states[first(spacecraft_list)]), max_index)
    for sc in spacecraft_list
        state_vector[odereg[sc][:posvel]] .= states[sc]
    end
    return state_vector
end

"""
    _update_structs!(forces, sol_u, odereg, start_epochs, sol_t = 0.0, full_sol = nothing)

Deliver the end of a propagation to each spacecraft: its epoch, its state converted from the
integration frame into its own coordinate system, and, if it keeps one, a history segment.
`start_epochs` are the epochs each spacecraft started from, taken before the solve, because stop
conditions move `sc.time` while they are evaluated.

The history segment is stored in the integration frame and labelled as such, so no saved point is
converted; a reader converts what it reads.
"""
function _update_structs!(forces::ForceModel, sol_u::Vector{<:Real}, odereg::Dict,
                          start_epochs::AbstractDict, sol_t::Real = 0.0,
                          full_sol::Union{Nothing,ODESolution} = nothing)
    # The segments are added last, once nothing else can fail.
    segments = Tuple{Spacecraft,HistorySegment}[]
    for (sc, idx_map) in odereg
        cs    = _integration_frame(forces, sc)
        start = start_epochs[sc]

        if full_sol !== nothing && sc.save_history
            # A caller's callback can save one point twice, before it acts and after. If it changed
            # nothing the second is dropped; if it changed the state, the segment refuses the repeat,
            # because history would interpolate across the jump.
            ts, us = full_sol.t, full_sol.u
            kept   = [k for k in eachindex(ts) if k == firstindex(ts) || ts[k] != ts[k - 1] || us[k] != us[k - 1]]
            times  = [_epoch_at(start, ts[k]) for k in kept]
            states = [CartesianState(copy(us[k][idx_map[:posvel]])) for k in kept]
            push!(segments, (sc, HistorySegment(times, states, cs, name = "propagate")))
        end

        # The epoch first: the conversion into the spacecraft's coordinate system is at the end
        # epoch, which matters whenever the two origins move relative to each other.
        sc.time = _epoch_at(start, sol_t)
        :posvel in keys(idx_map) && _set_posvel_from!(sc, sol_u[idx_map[:posvel]], cs)
    end
    for (sc, segment) in segments
        push_segment!(sc.history, segment)
    end
end

# Spacecraft propagated together are integrated on one clock, so they must start at one epoch, to the
# microsecond `TrajectoryData` allows.
function _check_same_epoch(spacecraft, start_epoch::Time, start_epochs::AbstractDict)
    for sc in spacecraft
        dt = _seconds(start_epochs[sc], start_epoch)
        abs(dt) < 1e-6 || throw(ArgumentError(
            "propagate!: $(_label(sc)) is at another epoch than $(_label(first(spacecraft))), " *
            "$(abs(dt)) s $(dt > 0 ? "later" : "earlier"). Spacecraft propagated together must start at " *
            "the same epoch; propagate each to a common epoch first."))
    end
end

# The integration engine behind `propagate!(::OrbitPropagator, ...)`: integrates `model` with
# `config`, stopping on the callbacks and at most one time-based condition in `stop_conditions`.
function _propagate_dynsys!(model::DynSys, config::IntegratorConfig,
    stop_conditions...;
    direction::Symbol = :forward,
    kwargs...)

    # Validate direction keyword
    direction in (:forward, :backward, :infer) ||
        error("Invalid direction: $direction. Must be :forward, :backward, or :infer.")

    # Separate time-based from state-based stopping conditions
    time_conds = filter(_is_time_condition, stop_conditions)
    state_conds = filter(!_is_time_condition, stop_conditions)

    # The epochs the propagation counts from, taken now: a time-based stop becomes a duration from
    # them, and stop conditions move `sc.time` while they are evaluated.
    start_epoch  = _start_epoch(model.forces, model.spacecraft[1])
    start_epochs = Dict(sc => _start_epoch(model.forces, sc) for sc in model.spacecraft)
    _check_same_epoch(model.spacecraft, start_epoch, start_epochs)

    # Validate at most one time-based condition
    if length(time_conds) > 1
        error("Multiple time-based stopping conditions not allowed. Found $(length(time_conds)) conditions.")
    end

    # Infer direction if requested
    actual_direction = if direction == :infer
        if isempty(time_conds)
            :forward  # Default for state-based or no conditions
        else
            _infer_direction(time_conds[1], start_epoch)
        end
    else
        direction
    end

    # Validate explicit direction matches duration sign
    # Duration sign is semantically meaningful: positive = forward, negative = backward
    if direction != :infer && !isempty(time_conds)
        target = _stop_duration(time_conds[1], start_epoch)
        # Check for contradictions between sign and explicit direction
        if target >= 0 && actual_direction == :backward
            error("Duration is positive (forward) but explicit direction is :backward. Use negative duration or direction=:infer.")
        elseif target < 0 && actual_direction == :forward
            error("Duration is negative (backward) but explicit direction is :forward. Use positive duration or direction=:infer.")
        end
    end

    # Compute tspan from time condition or use default
    tf = if isempty(time_conds)
        actual_direction == :forward ? 1.0e12 : -1.0e12
    else
        _compute_tf(time_conds[1], actual_direction, start_epoch)
    end
    tspan = (0.0, tf)

    # Build callbacks only from state-based conditions
    callbackset = isempty(state_conds) ? nothing :
       length(state_conds) == 1 ? state_conds[1] :
       CallbackSet(state_conds...)

    odereg = _build_odereg(model.spacecraft)
    params = (forces = model.forces, odereg = odereg, context = ForceContext())
    state0 = _build_state(model.forces, model.spacecraft, odereg)
    
    # End a step at every kink in a force, such as a shadow boundary; see discontinuities.jl. The
    # predictor reads the state in the integration frame, where the forces evaluate it.
    posvels = [odereg[sc][:posvel][1:6] for sc in model.spacecraft]
    callbackset = _with_callback(callbackset, _kink_callback(model.forces, start_epoch, posvels))
    callbackset = _with_callback(callbackset, _piece_callback(model.forces, params.context, start_epoch, tspan...))

    # A saving interval without an end time; see _save_every_callback.
    saveat = get(kwargs, :saveat, ())
    if isempty(time_conds) && saveat isa Number && !iszero(saveat)
        callbackset = _with_callback(callbackset, _save_every_callback(saveat))
        kwargs = (; save_everystep = false, dense = false, kwargs..., saveat = ())
    end

    # The caller's callback and step times join the package's own. Passed on with the other keywords
    # they would replace them, and the propagation would run through its stops. The callback goes
    # last, so it sees a step already ended at a stop.
    callbackset = _with_callback(callbackset, get(kwargs, :callback, nothing))
    tstops = collect(Float64, _breakpoints_between(model.forces, start_epoch, tspan...))
    for t in get(kwargs, :tstops, ())
        push!(tstops, t)
    end

    actual_direction == :forward || actual_direction == :backward ||
        error("Unknown direction: $actual_direction. Use :forward or :backward.")

    prob = ODEProblem((du, u, p, t) -> _build_odes!(model.forces, start_epoch,
         du, u, p, t, model.spacecraft), state0, tspan, params)

    # The end is saved whatever else is, because the spacecraft are left at the last saved point.
    sol = solve(prob, config.integrator;
    dt=config.dt,
    reltol=config.reltol,
    abstol=config.abstol,
    kwargs...,
    callback=callbackset,
    tstops=tstops,
    save_end=true)
    _check_integration(sol, start_epoch, join((string(sc.name) for sc in model.spacecraft), " and "))

    _update_structs!(model.forces, sol.u[end], odereg, start_epochs, sol.t[end], sol)

    return sol
end

# Helper: infer propagation direction from time-based stop condition
function _infer_direction(stop::StopAt{<:Any, <:IntegratorTimeCalc}, start::Time)
    # Infer from sign of duration
    return _stop_duration(stop, start) >= 0 ? :forward : :backward
end

# The signed duration [s] of a time-based stop, counted from `start` on its time scale.
function _stop_duration(stop::StopAt{<:Any, <:IntegratorTimeCalc}, start::Time)
    var = stop.var
    var isa PropDurationSeconds && return Float64(stop.target)
    var isa PropDurationDays    && return Float64(stop.target) * 86400.0
    var isa PropEpoch           && return (Time(stop.target, start.scale) - start) * 86400.0
    error("Unknown IntegratorTimeCalc type: $(typeof(var))")
end

# Helper: compute final time from time-based stopping condition
function _compute_tf(stop::StopAt{<:Any, <:IntegratorTimeCalc}, direction::Symbol, start::Time)
    stop_dir = stop.direction

    # Compute elapsed time in seconds (magnitude)
    tf_magnitude = abs(_stop_duration(stop, start))
    
    # Validate target is non-zero
    if tf_magnitude == 0.0
        error("Time-based stopping condition duration must be non-zero")
    end
    
    # Validate direction compatibility with stop_dir parameter (if specified)
    if stop_dir != 0
        if stop_dir > 0 && direction == :backward
            error("StopAt direction parameter is positive (increasing) but propagation direction is :backward")
        elseif stop_dir < 0 && direction == :forward
            error("StopAt direction parameter is negative (decreasing) but propagation direction is :forward")
        end
    end
    
    # Apply sign based on propagation direction
    return direction == :backward ? -tf_magnitude : tf_magnitude
end

include("precompile.jl")

end

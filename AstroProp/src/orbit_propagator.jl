# Copyright (C) 2025 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

# ============================================================================
# Time-based stopping condition types
# ============================================================================

"""
    IntegratorTimeCalc

Base type for stopping conditions based on integrator time rather than spacecraft state.
They are not quantities, and are used only in `StopAt`.

# Subtypes
- `PropDurationSeconds`: Stop after a specified number of seconds
- `PropDurationDays`: Stop after a specified number of days

# Notes
These types are handled specially in `propagate!()` by setting the integration time span
directly rather than using callbacks.
"""
abstract type IntegratorTimeCalc end

"""
    PropDurationSeconds <: IntegratorTimeCalc

Stopping condition based on elapsed time in seconds.

# Usage
```julia
# Stop after 1 hour (3600 seconds)
StopAt(sc, PropDurationSeconds(), 3600.0)
```
"""
struct PropDurationSeconds <: IntegratorTimeCalc end

"""
    PropDurationDays <: IntegratorTimeCalc

Stopping condition based on elapsed time in days.

# Usage
```julia
# Stop after 2.5 days
StopAt(sc, PropDurationDays(), 2.5)
```
"""
struct PropDurationDays <: IntegratorTimeCalc end

"""
    PropEpoch <: IntegratorTimeCalc

An absolute epoch, the target of `StopAt(sc, time)`. It becomes a duration only when the
propagation starts: from the spacecraft's epoch then, on the integration's dynamical time scale
(TT about the Earth, TDB otherwise), so a stop built before an earlier propagation still lands on
its epoch.
"""
struct PropEpoch <: IntegratorTimeCalc end

# ============================================================================
# Propagator and Stopping Condition Definitions
# ============================================================================

"""
    OrbitPropagator(forces, integ)

Combine a force model with the numerical integration settings used to propagate spacecraft.

# Fields
- `forces::ForceModel`: Force model defining the orbital dynamics
- `integ::IntegratorConfig`: Integration configuration (solver, tolerances, step size)

# Examples
```julia
gravity = PointMassGravity(earth,(moon,sun))
forces  = ForceModel(gravity)
integ   = IntegratorConfig(Tsit5(); dt=10.0, reltol=1e-9, abstol=1e-9)
prop    = OrbitPropagator(forces, integ)
```
"""
struct OrbitPropagator
    forces::ForceModel
    integ::IntegratorConfig
end

"""
    StopAt(subject, var, target; direction = 0, detection = :discrete, rootfind_tol = 1e-9)

Specify a quantity or time at which `propagate!` stops. For quantity-function syntax, see
`StopAt(quantity, subject, deps...; equals, direction)`.

# Fields
- `subject::S`: The spacecraft, or spacecraft collection, used by the quantity
- `var::V`: What is monitored: a `Calc`, which the quantity form builds, or a time such as `PropDurationSeconds()`
- `target::T`: Scalar target value for a quantity or duration; an epoch for an absolute-time stop
- `direction::Int`: Event crossing direction for state-based stops (-1: decreasing, 0: any, +1: increasing)
  * For time-based stops (PropDuration*), must be 0 (event crossing not applicable)
  * For state-based stops, controls which direction of zero-crossing triggers the event. The
    direction follows the calendar, not the integration: +1 is a quantity that increases with
    time, so +1 on `position_dot_velocity` is periapsis forward and backward
- `detection::Symbol`: how the crossing is polled during integration.
  * `:discrete` (default): checks the quantity and its rate of change at the ends of each
    integration step, and looks inside the step only when they show a crossing, or a turn
    that may have crossed the target and returned. It can miss a quantity that turns more
    than once within a step.
  * `:continuous`: also checks points inside every step. It is slower. Use it for a quantity
    that varies faster than the orbit does.
- `rootfind_tol::Float64`: how close to `target` the search takes the quantity, in its own units.
  Default `1e-9`. With `:discrete`, the search ends when the quantity is this close or the time of
  the crossing is known to a microsecond, whichever comes first. `:continuous` usually locates the
  event more closely.

# Constructor
    StopAt(subject, var, target; direction::Int=0,
           detection::Symbol=:discrete, rootfind_tol::Real=1e-9)

# Notes
The `direction` field is for **event crossing direction** (state-based stops only).
For **time integration direction** (forward/backward), use the `direction` keyword in `propagate!()`.
A call accepts at most one time-based stop. It can be combined with quantity stops, and the first
one reached in the propagation direction ends the propagation.

A propagation that starts on the event goes on to the next one, so repeating a stop at periapsis
moves one orbit each time. A spacecraft is on the event when the crossing is within a millisecond
of the start, or the quantity stays within `rootfind_tol` of the target over that millisecond.

Both modes deliver the crossing they find to `sol.u[end]` and `sc.state`. Unless the spacecraft was
built with `save_history = false`, it is also the last state in the spacecraft's history.

# Examples
```julia
# The default detection
stop_cond = StopAt(position_z, sc; equals = 0.0, direction = 1)

# Check points inside every step as well
stop_polled = StopAt(position_magnitude, sc; equals = 7000.1, detection = :continuous)

# Loosen the bisection tolerance if 1e-9 is tighter than needed
stop_loose = StopAt(position_dot_velocity, sc; equals = 0.0, direction = -1, rootfind_tol = 1e-6)

# Time-based stops don't use root-finding at all; both fields are inert.
stop_time = StopAt(sc, PropDurationSeconds(), 3600.0)
```
"""
mutable struct StopAt{S,V,T}     # mutable so a solver can vary a duration; see `duration`
    subject::S
    var::V
    target::T
    direction::Int
    detection::Symbol
    rootfind_tol::Float64
end

# Positional target (required) with validation
function StopAt(subject, var, target;
                direction::Int = 0,
                detection::Symbol = :discrete,
                rootfind_tol::Real = 1e-9)
    var isa IntegratorTimeCalc || var isa Calc ||
        throw(ArgumentError("StopAt monitors a quantity or a time. Use StopAt(quantity, subject; equals = target) for a quantity; got $(typeof(var))."))

    detection in (:discrete, :continuous) ||
        throw(ArgumentError("detection must be :discrete or :continuous; got detection = $(repr(detection))"))
    rootfind_tol > 0 ||
        throw(ArgumentError("rootfind_tol must be > 0; got rootfind_tol = $rootfind_tol"))

    # Time-based stops don't use event crossing direction
    if var isa IntegratorTimeCalc && direction != 0
        error("Time-based stopping conditions must use direction=0 (event crossing direction not applicable for time-based stops)")
    end

    # A duration is held as a float, so a solver can write a fractional value into it.
    var isa Union{PropDurationSeconds,PropDurationDays} && (target = float(target))
    StopAt(subject, var, target, direction, detection, Float64(rootfind_tol))
end

# Convenience constructor for absolute time stopping
"""
    StopAt(subject::Spacecraft, target_time::Time; direction::Int=0)

Stop at an absolute epoch. The target epoch is retained and converted to a duration when
propagation starts, using the spacecraft's epoch at that point. Use `direction = :infer` on
`propagate!` to select forward or backward propagation from the target epoch.

# Arguments
- `subject::Spacecraft`: The spacecraft being propagated
- `target_time::Time`: The absolute time to stop at (can be past or future)
- `direction::Int=0`: Event crossing direction (must be 0 for time-based stops)

# Notes
This `direction` parameter is for event crossing (not applicable to time stops, always use 0).
For **time integration direction** (forward/backward in time), use the `direction` keyword
in `propagate!()` with values `:forward`, `:backward`, or `:infer`.

# Example
```julia
using AstroEpochs

sat = Spacecraft(
    time=Time("2025-12-25T11:00:00", UTC(), ISOT()),
)
# Forward to future time (default direction=:forward in propagate! works)
stop_future = StopAt(sat, Time("2025-12-26T12:00:00", UTC(), ISOT()))
propagate!(prop, sat, stop_future)  # Uses default direction=:forward

# Backward to past time (use direction=:infer in propagate! to auto-detect)
stop_past = StopAt(sat, Time("2025-12-24T12:00:00", UTC(), ISOT()))
propagate!(prop, sat, stop_past; direction=:infer)  # Infers :backward from negative elapsed time
```
"""
function StopAt(subject::Spacecraft, target_time::Time; direction::Int=0)
    # The epoch is kept, and becomes a duration when the propagation starts (see PropEpoch). A
    # target before the spacecraft's epoch supports backward propagation with direction=:infer.
    return StopAt(subject, PropEpoch(), target_time, direction, :discrete, 1e-9)
end

# ============================================================================
# The duration of a time stop, as a quantity a solver can vary
# ============================================================================

const _DurationStop = StopAt{<:Any,<:Union{PropDurationSeconds,PropDurationDays}}

"""
    duration(stop::StopAt) -> Real

How long a time stop propagates, in the units it was built with: seconds for
`PropDurationSeconds()`, days for `PropDurationDays()`.

It is a quantity, so a solver can vary it. Build the stop once, propagate to it in an event, and
`Vary` its duration:

```julia
coast = StopAt(sat, PropDurationSeconds(), 1500.0)
Event(name = "Coast", event = () -> propagate!(prop, sat, coast),
      vars  = [Vary(duration, coast; lower_bound = 100.0, upper_bound = 4000.0)],
      funcs = [Constraint(position_magnitude, sat; equals = 7050.0)])
```

# Returns
The stop's duration. Throws an `ArgumentError` for a stop that is not a duration, such as one at
a quantity or an absolute epoch.
"""
duration(stop::_DurationStop) = stop.target
duration(stop::StopAt) = throw(ArgumentError(
    "duration applies to a stop built with PropDurationSeconds() or PropDurationDays(); " *
    "this stop monitors $(_stop_what(stop))."))

_stop_what(stop::StopAt{<:Any,PropEpoch}) = "an epoch. Vary the epoch instead"
_stop_what(stop::StopAt) = "a quantity"

"""
    duration!(stop::StopAt; to::Real) -> stop

Set how long a time stop propagates, in the units it was built with. A negative duration
propagates backward, as it does when the stop is built.

# Returns
The stop. Throws an `ArgumentError` for a duration that is not finite.
"""
function duration!(stop::_DurationStop; to::Real)
    isfinite(to) || throw(ArgumentError(
        "a duration must be finite; got $to. The stop is unchanged."))
    stop.target = to
    return stop
end

EpicycleBase.set_quantity!(stop::_DurationStop, ::typeof(duration); to) = duration!(stop; to = to)
EpicycleBase.label(::typeof(duration)) = "Duration"

"""
    StopAt(quantity::Function, subject, deps...; equals, direction=0,
           detection=:discrete, rootfind_tol=1e-9)

Stop when `quantity` reaches `equals`.

Pass a quantity function and the spacecraft it reads. Additional dependencies, such as a
coordinate system, follow the spacecraft:

```julia
propagate!(prop, sat, StopAt(position_dot_velocity, sat; equals = 0.0, direction = 1))  # periapsis
propagate!(prop, sat, StopAt(position_z, sat, EarthMJ2000Ec; equals = 0.0))
```

`equals` gives the target in the quantity's units. Every spacecraft read by the quantity must
be included in the `propagate!` call.

A quantity that repeats, such as an angle, stops where it reaches `equals` in any turn, so
`equals = -0.1` and `equals = 2π - 0.1` are one stop. The angles of AstroCallbacks say they repeat.
A quantity of your own says it by declaring its cycle, in its own units:

```julia
argument_of_latitude(sat) = argument_of_periapsis(sat) + true_anomaly(sat)
EpicycleBase.cycle(::typeof(argument_of_latitude)) = 2π
propagate!(prop, sat, StopAt(argument_of_latitude, sat; equals = 1.0))
```

Without that line the value's jump back to the start of its range can be taken for the crossing.
"""
StopAt(quantity::Function, subject, deps...; equals, direction::Int = 0,
       detection::Symbol = :discrete, rootfind_tol::Real = 1e-9) =
    StopAt(subject, AstroCallbacks.Calc(quantity, subject, deps...), equals;
           direction = direction, detection = detection, rootfind_tol = rootfind_tol)

"""
   _subject_update_from_u!(subject, dynsys, u, start, t)

Update a subject from the integrator state u at elapsed time t (specialize per subject type)
"""
_subject_update_from_u!(subject, dynsys, u, start, t) =
    error("No _subject_update_from_u! for $(typeof(subject))")

"""
   _subject_update_from_u!(sc::Spacecraft, dynsys, u, start::Time, t::Real)

Set the spacecraft to the integrator point `u` at elapsed time `t` [s] from `start`: its epoch,
and its state converted from the integration frame into its own coordinate system. A stop
condition reads both; a distance from the Moon needs the Moon where it is at `t`.
"""
_subject_update_from_u!(sc::Spacecraft, dynsys, u, start::Time, t::Real) = begin
    sc.time = _epoch_at(start, t)
    _set_posvel_from!(sc, _posvel_from_u(u, dynsys, sc), _integration_frame(dynsys.forces, sc))
    nothing
end

"""
    _update_for_stop!(subject, dynsys, u, start, t)

Bring everything a stop may read to the integrator point `u` at elapsed time `t`: every spacecraft
in the propagation, because a quantity such as a separation reads more than its subject, and the
subject itself when it is neither a spacecraft nor a list of them.
"""
function _update_for_stop!(subject, dynsys, u, start, t)
    for sc in dynsys.spacecraft
        _subject_update_from_u!(sc, dynsys, u, start, t)
    end
    isempty(_spacecraft_in(subject)) && _subject_update_from_u!(subject, dynsys, u, start, t)
    return nothing
end

# The spacecraft a stop names: its subject and the arguments of its quantity, alone or in a list.
_spacecraft_in(sc::Spacecraft) = (sc,)
_spacecraft_in(v::Union{Tuple,AbstractVector}) = Iterators.flatten(_spacecraft_in(x) for x in v)
_spacecraft_in(::Any) = ()
_spacecraft_of(stop::StopAt) =
    _spacecraft_in((stop.subject, stop.var isa AstroCallbacks.Calc ? stop.var.args : ()))

# A spacecraft outside the propagation stays where it is, so a stop that reads one is refused.
function _check_stop_spacecraft(stop::StopAt, spacecraft)
    for sc in _spacecraft_of(stop)
        any(s -> s === sc, spacecraft) || throw(ArgumentError(
            "propagate!: a stop uses $(_label(sc)), which is not being propagated. " *
            "Add it to the spacecraft in the call, as in propagate!(prop, [sc1, sc2], stop)."))
    end
end

# Normalize to a Vector{Spacecraft}
_as_scvec(sc::Spacecraft) = Spacecraft[sc]
_as_scvec(v::Vector{<:Spacecraft}) = v

"""
   _sc_index(dynsys, sc::Spacecraft)

Find spacecraft index in a DynSys
"""
_sc_index(dynsys, sc::Spacecraft) = findfirst(x -> x === sc, getfield(dynsys, :spacecraft))

"""
   function _posvel_from_u(u, dynsys, sc::Spacecraft)
    
Extract a 6x1 Cartesian pos/vel slice for a spacecraft from integrator state u
"""
function _posvel_from_u(u, dynsys, sc::Spacecraft)
    idx = _sc_index(dynsys, sc)
    idx === nothing && error("StopAt: spacecraft not found in DynamicsSystem")
    i0 = 6*(idx-1) + 1
    return collect(@view u[i0:i0+5])
end

"""
    _stop_residual(value, target, calc) -> Real

The quantity the root-finder brackets: zero when the stop is reached.

For a quantity that repeats, which says so with `EpicycleBase.cycle`, the difference jumps by a whole
cycle where the value does. Its sine does not, whatever turn the value is in. It is scaled to the
quantity's units, so near the target it is the difference. The sine is also zero half a cycle from
the target, and `_at_target` tells the two apart.
"""
function _stop_residual(value, target, calc)
    C = EpicycleBase.cycle(calc)
    return C === nothing ? value - target : C / 2π * sin(2π * (value - target) / C)
end

# Whether `value` is in the half of the cycle around the target.
function _at_target(value, target, calc)
    C = EpicycleBase.cycle(calc)
    return C === nothing || cos(2π * (value - target) / C) > 0
end

# The pieces of a step a stop on a repeating quantity looks at. Between two points the sine shows the
# crossing as long as the quantity moves less than half a cycle, and a long step near the periapsis
# of an eccentric orbit moves true anomaly further than that.
const _CYCLE_PIECES = 10

# The points of a step, ends included, that `detection = :continuous` looks at.
const _STEP_POINTS = 10

# A crossing this close to the start [s] is the event the propagation started on, not the next one.
# A stop lands within a microsecond of its root, so a millisecond covers where it left a spacecraft.
const _ON_EVENT_SPAN = 1.0e-3

"""
    _watch_from(g_at, integ, tol) -> Float64

The elapsed time from which a stop looks for its crossing, found once the first step is taken: just
past the start, so that the event the propagation started on is behind it and an event later in the
first step is not missed. When `g_at(u, t)`, the quantity less its target, is still within `tol`
there, the propagation has not left the event yet, and the stop looks from the end of the step.
"""
function _watch_from(g_at, integ, tol)
    t = integ.tprev + integ.tdir * min(_ON_EVENT_SPAN, abs(integ.t - integ.tprev))
    on_event = abs(g_at(integ.uprev, integ.tprev)) <= tol && abs(g_at(integ(t), t)) <= tol
    return on_event ? integ.t : t
end

# How far apart two points are that show which way a quantity is moving [s].
const _RATE_SPAN = 1.0e-2

# How closely the turn of a quantity is located [s]. Within a millisecond of it the quantity has not
# moved by more than a few nanometres, or the equal of that in its own units.
const _TURN_SPAN = 1.0e-3

# The rate of change of the quantity at `(u, t)`, where it is `g`. It costs one evaluation of the
# forces, against sixteen in a step of Vern9, and no dense output.
function _rate(g_at, integ, u, t, g)
    du = similar(u)
    integ.f(du, u, integ.p, t)
    h = integ.tdir * _RATE_SPAN
    return (g_at(u .+ h .* du, t + h) - g) / h
end

"""
    _past_target(g_at, integ, g_prev, t_prev, rate_prev, g_now, rate_now) -> Float64

A time inside the step just taken, after `t_prev`, at which the quantity is on the other side of its
target, for a quantity that is on the same side at both; `NaN` when there is none. `g_at(u, t)` is the
quantity less its target, `g_prev` its value at `t_prev` and `g_now` at the end of the step, each with
its rate of change there.

The quantity can cross and return only if it heads for the target at the start and away from it at
the end. Where it curves one way between them, it stays beyond the point where its two tangents meet,
so it is followed inside the step only when they meet near the target or past it.
"""
function _past_target(g_at, integ, g_prev, t_prev, rate_prev, g_now, rate_now)
    g_prev * g_now > 0 || return NaN
    side = sign(g_prev)                                       # side * g is positive at both ends
    t, dt = integ.t, integ.t - t_prev
    s0, s1 = side * rate_prev, side * rate_now
    s0 * integ.tdir < 0 && s1 * integ.tdir > 0 || return NaN
    meet = side * (g_now - g_prev) - s1 * dt                  # over s0 - s1, the time the tangents meet
    2 * s0 * meet / (s0 - s1) <= -side * g_prev || return NaN # twice the drop, for a curve not quite so

    lo, hi, h = t_prev, t, integ.tdir * _TURN_SPAN / 10
    while abs(hi - lo) > _TURN_SPAN
        mid = 0.5 * (lo + hi)
        g = g_at(integ(mid), mid)
        side * g <= 0 && return mid
        side * (g_at(integ(mid + h), mid + h) - g) < 0 ? (lo = mid) : (hi = mid)
    end
    return NaN
end

"""
    _build_callback(cond::StopAt, dynsys)

Build a callback for a `StopAt` condition. Dispatches on `cond.detection`:
`:discrete` (default) → `_build_hybrid_callback`; `:continuous` → `_build_continuous_callback`.
"""
function _build_callback(cond::StopAt, dynsys; beside_caller::Bool = false)
    return cond.detection === :discrete ? _build_hybrid_callback(cond, dynsys) :
                                          _build_continuous_callback(cond, dynsys; beside_caller)
end

"""
    _end_step_at!(integ, t)

Shorten the step just taken to end at `t`, as if the integrator had stepped there. The step's
interpolation is rebuilt for the shorter step, so `sol(t)` is right inside it, and the points the
solver had already saved beyond `t` are dropped. The solver saves the new end point when it finishes.
"""
function _end_step_at!(integ, t)
    t_over = integ.t
    SciMLBase.change_t_via_interpolation!(integ, t)
    # The solver counts its saved points and trims the arrays to the count at the end, so a point is
    # dropped by lowering the count. Only the end of the step carries interpolation data of its own.
    while integ.saveiter > 0 && integ.tdir * (integ.sol.t[integ.saveiter] - t) > 0
        integ.opts.dense && integ.sol.t[integ.saveiter] == t_over && (integ.saveiter_dense -= 1)
        integ.saveiter -= 1
    end
    return nothing
end

"""
    _save_every_callback(interval) -> DiscreteCallback

Save the solution every `interval` seconds for as long as the propagation runs. The solver's own
`saveat = interval` lists every time up to the end of the span before it starts, which a propagation
that ends at an event does not have. Runs after the stops, so it saves nothing beyond the event.
"""
function _save_every_callback(interval::Real)
    k = Ref(1)
    function save!(_u, t, integ)
        while k[] * abs(interval) <= abs(t)
            push!(integ.opts.saveat, k[] * abs(interval))     # kept in the direction of integration
            k[] += 1
        end
        SciMLBase.savevalues!(integ, false, false)
        return false
    end
    return DiscreteCallback(save!, _ -> nothing; save_positions = (false, false))
end

"""
    _build_hybrid_callback(cond::StopAt, dynsys)

Fast path (default). One `g(u,t)` evaluation per accepted step on `integrator.u` (no dense
interpolant polling), or several points of each step for a quantity that repeats. A quantity on the
same side of its target at both ends may have crossed and returned; `_past_target` finds a point
beyond the target when it has. When a sign change appears between two consecutive points,
bisect on the Vern9 dense output to locate the exact root, rewind the integrator to that
root, and terminate. `sol.u[end]`/`sol.t[end]` land at the root state and time; the existing
`_update_structs!` path then delivers the root to `sc.state` and `sc.history` unchanged.

`:continuous` runs this too, at `_STEP_POINTS` points of each step: see `_build_continuous_callback`.

The first endpoint is the one `_watch_from` gives. `cond.direction` is in calendar time, so it is
reversed when the integration runs backward.
"""
function _build_hybrid_callback(cond::StopAt, dynsys)
    subject = cond.subject
    var     = cond.var
    target  = cond.target
    dir     = cond.direction
    tol     = cond.rootfind_tol
    calc    = var                  # a Calc: the quantity, its subject and dependencies

    g_prev = Ref(NaN)     # (calc - target) at the previous accepted-step endpoint
    t_prev = Ref(NaN)     # elapsed time at that endpoint
    rate   = Ref(NaN)     # how fast the quantity changes there
    t_end  = Ref(NaN)     # and the time at the end of the piece the crossing is in
    cyclic = EpicycleBase.cycle(calc) !== nothing
    pieces = cyclic ? _CYCLE_PIECES : cond.detection === :continuous ? _STEP_POINTS - 1 : 1
    start  = _start_epoch(dynsys.forces, dynsys.spacecraft[1])   # the integrator's t = 0

    # g(u, t) = calc - target, or its cyclic form, at the point u, time t. Mutates the spacecraft states and epochs as a
    # side effect via _update_for_stop! (a Calc reads the live subject);
    # _update_structs! sets both when the propagation ends.
    function g_at(u, t)
        _update_for_stop!(subject, dynsys, u, start, t)
        return _stop_residual(calc(), target, calc)
    end

    # Of the two ends of a piece, the one nearer the crossing says which half of the cycle it is in.
    function reached(ga, ta, gb, tb, integ)
        cyclic || return true
        g_at(abs(ga) < abs(gb) ? integ(ta) : integ(tb), abs(ga) < abs(gb) ? ta : tb)
        return _at_target(calc(), target, calc)
    end

    function cond_fn(u, t, integ)
        if isnan(t_prev[])
            t_prev[] = _watch_from(g_at, integ, tol)
            u_prev   = integ(t_prev[])
            g_prev[] = g_at(u_prev, t_prev[])
            cyclic || (rate[] = _rate(g_at, integ, u_prev, t_prev[], g_prev[]))
        end
        sense = dir * integ.tdir
        # Whether the crossing is between the last point looked at and this one, which becomes the last.
        function crossed_by(t_now, g_now)
            crossed = sense < 0 ? (g_prev[] > 0 && g_now ≤ 0) :
                      sense > 0 ? (g_prev[] < 0 && g_now ≥ 0) :
                                  (g_prev[] != 0 && sign(g_prev[]) != sign(g_now))
            if crossed && reached(g_prev[], t_prev[], g_now, t_now, integ)
                t_end[] = t_now
                return true
            end
            g_prev[] = g_now; t_prev[] = t_now
            return false
        end
        t_from, g_from, same_side = t_prev[], g_prev[], true
        for k in 1:pieces
            t_now = k == pieces ? t : t_from + (t - t_from) * k / pieces
            g_now = g_at(k == pieces ? u : integ(t_now), t_now)
            same_side &= g_from * g_now > 0
            if k == pieces && !cyclic
                rate_now = _rate(g_at, integ, u, t, g_now)
                t_past = same_side ? _past_target(g_at, integ, g_from, t_from, rate[], g_now, rate_now) : NaN
                rate[] = rate_now
                if !isnan(t_past)
                    g_prev[], t_prev[] = g_from, t_from
                    crossed_by(t_past, g_at(integ(t_past), t_past)) && return true
                end
            end
            crossed_by(t_now, g_now) && return true
        end
        return false
    end

    function affect!(integ)
        t_end[] == integ.t && abs(g_at(integ.u, integ.t)) <= tol && return terminate!(integ)     # the step ends on it
        tl, th = t_prev[], t_end[]
        gl     = g_prev[]                       # opposite sign of g_at(u_th) at entry
        t_mid  = 0.5 * (tl + th)
        u_mid  = integ(t_mid)                   # Vern9 dense output
        for _ in 1:60
            gm = g_at(u_mid, t_mid)
            (abs(gm) < tol || abs(th - tl) < 1e-6) && break
            if (gl > 0) == (gm > 0)
                tl = t_mid; gl = gm
            else
                th = t_mid
            end
            t_mid = 0.5 * (tl + th)
            u_mid = integ(t_mid)
        end
        _end_step_at!(integ, t_mid)
        terminate!(integ)
    end

    return DiscreteCallback(cond_fn, affect!; save_positions=(false, false))
end

"""
    _build_continuous_callback(cond::StopAt, dynsys; beside_caller = false)

For a quantity that can cross the target and return more than once within a step. Full `ContinuousCallback`
that evaluates the quantity at `_STEP_POINTS` points of each step, ends included, or
`_CYCLE_PIECES + 1` for a quantity that repeats, with save_positions disabled. It pays for a
dense-output evaluation at every accepted step whether or not a sign change exists.

Before the time `_watch_from` gives, the condition holds its value there, so the event the
propagation started on is not seen as a crossing.

Going backward, the solver acts on only one of the continuous callbacks that cross in a step, and
not the first it reaches. With a continuous callback of the caller's (`beside_caller`) this one then
stays silent, so that the caller's is the one, and `_build_hybrid_callback` ends the step at the stop.
DiffEqBase 7 takes the first one reached.
"""
function _build_continuous_callback(cond::StopAt, dynsys; beside_caller::Bool = false)
    subject = cond.subject
    var     = cond.var
    target  = cond.target
    dir     = cond.direction

    calc  = var
    start = _start_epoch(dynsys.forces, dynsys.spacecraft[1])   # the integrator's t = 0

    function g_at(u, t)
        _update_for_stop!(subject, dynsys, u, start, t)
        val = calc()
        return _stop_residual(val, target, calc)
    end

    t_watch = Ref(NaN)
    function g(u, t, integ)
        beside_caller && integ.tdir < 0 && return 1.0
        isnan(t_watch[]) && (t_watch[] = _watch_from(g_at, integ, cond.rootfind_tol))
        integ.tdir * (t - t_watch[]) < 0 && return g_at(integ(t_watch[]), t_watch[])
        return g_at(u, t)
    end

    # The solver calls the first on a rise and the second on a fall, in the order it integrates,
    # which is the reverse of the calendar's when it runs backward.
    function stop_at!(integ)
        g_at(integ.u, integ.t)
        _at_target(calc(), target, calc) && terminate!(integ)
        return nothing
    end
    rise!(integ) = dir * integ.tdir >= 0 ? stop_at!(integ) : nothing
    fall!(integ) = dir * integ.tdir <= 0 ? stop_at!(integ) : nothing

    # With Vern9 the cost is in building the interpolant, which two points need as much as ten.
    # save_positions=(false,false): don't re-save the ODE state per eval.
    return ContinuousCallback(g, rise!, fall!;
        interp_points = EpicycleBase.cycle(calc) === nothing ? _STEP_POINTS : _CYCLE_PIECES + 1,
        save_positions=(false, false), rootfind=true)
end

"""
    propagate!(op::OrbitPropagator, sc_or_scs, stops...; direction=:forward, kwargs...)

Propagate one or more spacecraft until a stopping condition is reached. Update each
spacecraft's state and epoch, append to its history unless it was built with
`save_history = false`, and return the numerical solution.

# Arguments
- `op::OrbitPropagator`: Propagator configuration containing force model and integrator settings
- `sc_or_scs`: Single `Spacecraft` or `Vector{Spacecraft}` to propagate
- `stops...`: One or more `StopAt` conditions. A call accepts at most one time-based stop, which
  can be combined with quantity stops. The first one reached in the propagation direction ends
  propagation for all spacecraft in the call

# Keyword Arguments
- `direction::Symbol=:forward`: Time integration direction
  * `:forward` - Integrate forward in time (default)
  * `:backward` - Integrate backward in time
  * `:infer` - Automatically determine from time-based stop conditions (duration sign or time comparison)
- `kwargs...`: Additional arguments passed to the underlying ODE solver. `saveat` chooses the times
  kept in the solution and in the history: an interval in seconds, or a list of elapsed seconds. The
  end of the propagation is always kept as well. A `callback` runs alongside the stops, and `tstops`,
  a list of elapsed seconds, adds times a step must end at

# Notes
The `direction` keyword controls **time integration direction** (which way time moves).
This is different from `StopAt`'s `direction` field, which controls **event crossing direction**
for state-based stops (increasing/decreasing zero-crossing detection).

Spacecraft propagated together share one clock, so they must start at the same epoch, to a
microsecond; otherwise `propagate!` throws an `ArgumentError` and moves none of them. A stop on a
quantity may use any of them, such as the separation of two; one that names a spacecraft not in
the call is an `ArgumentError` too.

The equations of motion are integrated in the force model's frame: its central body with ICRF
axes. A spacecraft held in another coordinate system is converted into that frame at the start and
back at the end, so its state and coordinate system after the call are consistent, and stop
conditions see it in its own coordinate system at the epoch being tested. After `propagate!`, its
epoch is in TT about the Earth and TDB about any other body, whatever scale it started in. Unless
the spacecraft was built with `save_history = false`, the call also appends a history segment,
stored in the integration frame and labelled with it. A propagation that ends in an error leaves
every spacecraft, and its history, as it was before the call.

# Returns
The integrator's `ODESolution`, with saved states in the integration frame. `sol.t` is elapsed
seconds from the start epoch. With several spacecraft, each saved state holds all of them in
the order given, six numbers each: position in km followed by velocity in km/s. Read the final
state from `sol.u[end]`; use `sol(t)` for interpolation when dense output is retained.

# Examples
```julia
using AstroEpochs, AstroStates, AstroFrames, AstroUniverse 
using AstroModels, AstroCallbacks, AstroProp, OrdinaryDiffEqTsit5

# Spacecraft
sat = Spacecraft(
    state=CartesianState([7000.0, 300.0, 0.0, 0.0, 7.5, 0.03]),
    time=Time("2015-09-21T12:23:12", TAI(), ISOT()),
    coord_sys=CoordinateSystem(earth, ICRF()),
)

# Forces + integrator
gravity = PointMassGravity(earth, (moon,sun))
forces  = ForceModel(gravity)
integ   = IntegratorConfig(Tsit5(); dt=10.0, reltol=1e-9, abstol=1e-9)
prop    = OrbitPropagator(forces, integ)

# Propagate to periapsis
propagate!(prop, sat, StopAt(position_dot_velocity, sat; equals = 0.0, direction = 1))

# Propagate backwards to the plane x = 0
propagate!(prop, sat, StopAt(position_x, sat; equals = 0.0); direction=:backward)

# Propagate multiple spacecraft with multiple stopping conditions
sc1 = Spacecraft(); sc2 = Spacecraft()
stop_sc1_node = StopAt(position_z, sc1; equals = 0.0)
stop_sc2_periapsis = StopAt(position_dot_velocity, sc2; equals = 0.0, direction = 1)
propagate!(prop, [sc1,sc2], stop_sc1_node, stop_sc2_periapsis)

```
"""
function propagate!(op::OrbitPropagator, sc_or_scs, stops...;
                   direction::Symbol = :forward, kwargs...)
    recorder = _RECORDER[]
    recorder === nothing ||
        return recorder("propagate", () -> _propagate_now!(op, sc_or_scs, stops...;
                                                            direction = direction, kwargs...))
    return _propagate_now!(op, sc_or_scs, stops...; direction = direction, kwargs...)
end

# While a targeting block records (AstroSolve's `target!`), a call to `propagate!` is not run: it
# is handed to the recorder as a deferred action, and runs each time the solver replays the
# sequence. The hook lives here rather than in AstroSolve because the verb a script writes is this
# one, and AstroSolve cannot add a method of the same signature without replacing it. Nothing is
# recorded when no block is active, which is every call outside `target!`.
const _RECORDER = Ref{Any}(nothing)

function _propagate_now!(op::OrbitPropagator, sc_or_scs, stops...;
                         direction::Symbol = :forward, kwargs...)
    scv = _as_scvec(sc_or_scs)
    dyn = DynSys(spacecraft=scv, forces=op.forces)

    # Separate time-based from state-based stopping conditions
    # Time-based conditions will be handled by setting tspan in the main propagate!()
    time_conds = filter(_is_time_condition, stops)
    state_conds = filter(!_is_time_condition, stops)
    foreach(s -> _check_stop_spacecraft(s, scv), state_conds)

    # Build callbacks only from state-based conditions
    beside_caller = _is_continuous(get(kwargs, :callback, nothing))
    callbacks = Any[_build_callback(s, dyn; beside_caller) for s in state_conds]
    # When several continuous stops cross in one step the solver takes the one with the smallest
    # signed time, which going backward is the last it reaches, not the first. The discrete form of
    # each stop, run after them, moves the end back to the first, and finds a crossing too brief for
    # the points the solver looks at.
    append!(callbacks, [_build_hybrid_callback(s, dyn) for s in state_conds if s.detection === :continuous])
    cbset = isempty(callbacks) ? nothing :
            length(callbacks) == 1 ? callbacks[1] : CallbackSet(callbacks...)

    # Time conditions go separately, not as callbacks: they set the integration span.
    # Stops move the spacecraft as they are evaluated, so a propagation that does not finish, through an
    # error or an interrupt, puts them back.
    before = [(sc.time, sc.state) for sc in scv]
    try
        return _propagate_dynsys!(dyn, op.integ, cbset, time_conds...; direction=direction, kwargs...)
    catch
        for (sc, (time, state)) in zip(scv, before)
            sc.time, sc.state = time, state
        end
        rethrow()
    end
end

# Whether the solver root-finds a callback of the caller's, or one in a set of them.
_is_continuous(cb) = cb isa SciMLBase.AbstractContinuousCallback ||
                     (cb isa CallbackSet && !isempty(cb.continuous_callbacks))

# Helper: detect time-based stopping conditions
_is_time_condition(::StopAt{<:Any, <:IntegratorTimeCalc}) = true
_is_time_condition(::Any) = false
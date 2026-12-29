# Copyright (C) 2026 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

# The integrated motion of several spacecraft and its sensitivity to the varied quantities, as two
# values.
#
# `TrajectoryLayout` says what is integrated: the spacecraft and their propagators, which of them
# are integrated together, the varied quantities in column order, and the event schedule. It is
# built once from a problem and shared.
#
# `TrajectoryData` is one integration of a layout from given initial states at an initial time,
# over a time span that may start before the initial time. It is made once and never changed: an
# estimator that changes the estimate makes a new one. It answers a spacecraft's state, and its
# sensitivity to the varied quantities, at any epoch in the span.
#
# Events are typed values that answer when, which spacecraft, the state across the event in either
# direction, and the Jacobian of the jump. Every integration is split into segments at the events
# that affect it, so nothing is interpolated across a change in the problem, and the sensitivity is
# carried across each one.

using AstroManeuvers: ImpulsiveManeuver, DeltaV, rot_mat_axes_to_inertial, get_deltav_elements
using AstroCallbacks: delta_v, delta_v!

# ─────────────────────────────── events ───────────────────────────────

"""
    AbstractEvent

An event that changes a spacecraft's state or dynamics during a trajectory. Integration is
split at events so interpolation does not span a change, and sensitivities are carried across it.

The supported public event is [`ImpulseEvent`](@ref). Events spanning an interval are not
supported. A custom event subtype implements:

- `event_span(e) -> (start, stop)`: the `Time`s the event begins and ends. An impulse has
  `start == stop`.
- `affects(e) -> Spacecraft`: the spacecraft it acts on.
- `apply(e, y⁻) -> y⁺`: the position and velocity just after the event from the state just before,
  km and km/s in the integration frame.
- `unapply(e, y⁺) -> y⁻`: the inverse, for an integration that runs backward through the event.
- `jump_jacobian(e, y⁻) -> Matrix`: ∂y⁺/∂y⁻, 6 × 6.
- `varies(e, mv::ModelVariable) -> Bool`: whether `mv` is one of the event's own parameters.
- `param_jacobian(e, y⁻, mv) -> Matrix`: ∂y⁺/∂p for such a parameter, 6 × its width.
"""
abstract type AbstractEvent end

function event_span end
function affects end
function apply end
function unapply end
function jump_jacobian end
varies(::AbstractEvent, ::ModelVariable) = false
function param_jacobian end

"""
    ImpulseEvent(spacecraft, maneuver::ImpulsiveManeuver; epoch, name = "burn")

An impulsive burn on `spacecraft` at `epoch`: its velocity changes by the maneuver's delta-v, in
the maneuver's axes, and its position is continuous. The maneuver is the same object a
`maneuver!` call or a targeting sequence uses, so `Vary(delta_v, event)` estimates the burn.

The burn changes velocity only. The maneuver's `Isp` and `g0` are not read, and the spacecraft's
mass is unchanged across the event.

# Example
```julia
tcm = ImpulseEvent(sc, ImpulsiveManeuver(axes = VNB(), element1 = 0.002, element3 = 0.001);
                   epoch = t_burn, name = "TCM-1")
```
"""
struct ImpulseEvent{M<:ImpulsiveManeuver} <: AbstractEvent
    spacecraft::Spacecraft
    maneuver::M
    epoch::Time
    name::String
end
ImpulseEvent(sc::Spacecraft, maneuver::ImpulsiveManeuver; epoch::Time, name::AbstractString = "burn") =
    ImpulseEvent(sc, maneuver, epoch, String(name))

function Base.show(io::IO, e::ImpulseEvent)
    Δv = delta_v(e.maneuver)
    print(io, "ImpulseEvent ", repr(e.name), " on ", _label(e.spacecraft), " at ", e.epoch.isot, " ",
          string(nameof(typeof(e.epoch.scale))), ": Δv = ", Δv, " km/s in ", nameof(typeof(e.maneuver.axes)), " axes")
end

event_span(e::ImpulseEvent) = (e.epoch, e.epoch)
affects(e::ImpulseEvent) = e.spacecraft

# The burn's delta-v in the integration frame, from the state just before it.
_inertial_dv(e::ImpulseEvent, y) = rot_mat_axes_to_inertial(e.maneuver.axes, y) *
                                   collect(eltype(y), get_deltav_elements(e.maneuver))

apply(e::ImpulseEvent, y) = vcat(y[1:3], y[4:6] + _inertial_dv(e, y))

# For a burn in axes that depend on the state, the pre-burn velocity is found by fixed-point
# iteration on v⁻ = v⁺ − R(r, v⁻) Δv, which contracts by about |Δv| / |v| per pass.
function unapply(e::ImpulseEvent, y⁺)
    e.maneuver.axes isa Inertial && return vcat(y⁺[1:3], y⁺[4:6] - _inertial_dv(e, y⁺))
    y = copy(y⁺)
    for _ in 1:50
        v = y⁺[4:6] - _inertial_dv(e, y)
        done = norm(v - y[4:6]) <= 4eps(norm(v))
        y[4:6] = v
        done && return y
    end
    throw(ErrorException("unapply: the velocity before the burn $(repr(e.name)) did not converge"))
end

function jump_jacobian(e::ImpulseEvent, y)
    e.maneuver.axes isa Inertial && return Matrix(1.0I, 6, 6)
    return Matrix(1.0I, 6, 6) + vcat(zeros(3, 6), ForwardDiff.jacobian(x -> _inertial_dv(e, x), y))
end

varies(e::ImpulseEvent, mv::ModelVariable) = (mv.model === e || mv.model === e.maneuver) && mv.tag isa DeltaV
param_jacobian(e::ImpulseEvent, y, ::ModelVariable) =
    vcat(zeros(3, 3), rot_mat_axes_to_inertial(e.maneuver.axes, y))

# The event is the maneuver's delta-v for `Vary` and for a `ModelVariable`, so a script can name
# either.
AstroCallbacks.delta_v(e::ImpulseEvent) = delta_v(e.maneuver)
EpicycleBase.set_quantity!(e::ImpulseEvent, ::typeof(delta_v); to) = (delta_v!(e.maneuver; to = to); e)
get_field(e::ImpulseEvent, tag::DeltaV) = get_field(e.maneuver, tag)
set_field!(e::ImpulseEvent, tag::DeltaV, v) = set_field!(e.maneuver, tag, v)

# A change of propagator from an epoch on, with the state continuous across it. Internal: this is
# the mechanism a finite burn will stand on, kept exercised until `ThrustEvent` exists.
struct _PropagatorChange <: AbstractEvent
    spacecraft::Spacecraft
    epoch::Time
    propagator::OrbitPropagator
end
_PropagatorChange(sc::Spacecraft; epoch::Time, propagator::OrbitPropagator) =
    _PropagatorChange(sc, epoch, propagator)
event_span(e::_PropagatorChange) = (e.epoch, e.epoch)
affects(e::_PropagatorChange) = e.spacecraft
apply(::_PropagatorChange, y) = copy(y)
unapply(::_PropagatorChange, y) = copy(y)
jump_jacobian(::_PropagatorChange, y) = Matrix(1.0I, 6, 6)

# ─────────────────────────────── varied quantities ───────────────────────────────
#
# A varied quantity is a ModelVariable: a spacecraft's position and velocity (6 columns), a burn's
# delta-v (3), or a scalar parameter (1). Its width is the length of its value. Columns follow the
# order given.

_width(mv::ModelVariable) = length(get_field(mv))

function _column_ranges(varied)
    k = 0
    return map(varied) do mv
        r = k + 1:k + _width(mv)
        k = last(r)
        r
    end
end

_label(sc::Spacecraft) = isempty(sc.name) ? "spacecraft" : sc.name
_label(e::ImpulseEvent) = e.name
_label(m) = hasproperty(m, :name) ? string(m.name) : string(nameof(typeof(m)))
# A tag with fields shows them, so every label is distinct.
_tag_label(tag) = (T = typeof(tag); n = string(nameof(T));
                   fieldcount(T) == 0 ? n : n * "(" * join((string(getfield(tag, f)) for f in fieldnames(T)), ", ") * ")")

_labels(mv::ModelVariable{PosVel}) = ["$(_label(mv.model)) $c" for c in ("x", "y", "z", "vx", "vy", "vz")]
function _labels(mv::ModelVariable{DeltaV})
    axes = (mv.model isa ImpulseEvent ? mv.model.maneuver : mv.model).axes
    comps = axes isa VNB ? ("V", "N", "B") : ("x", "y", "z")
    return ["$(_label(mv.model)) Δv$c" for c in comps]
end
function _labels(mv::ModelVariable)
    w = _width(mv)
    own = component_labels(mv.model, mv.tag)
    own === nothing || (length(own) == w || throw(ArgumentError(
        "component_labels of $(_tag_label(mv.tag)) on $(_label(mv.model)) gives $(length(own)) labels for $w components")))
    own === nothing || return ["$(_label(mv.model)) $l" for l in own]
    base = string(_tag_label(mv.tag), " of ", _label(mv.model))
    return w == 1 ? [base] : ["$base [$i]" for i in 1:w]
end

"""
    component_labels(model, tag) -> Vector{String} or nothing

Return a label for each component of a varied quantity, or `nothing` to use generic labels.
A model with a vector parameter can supply names such as `"along constant day 3"` for its components.
"""
component_labels(model, tag) = nothing

# ─────────────────────────────── the layout ───────────────────────────────

"""
    TrajectoryLayout(sc => propagator, ...; varied = ModelVariable[], events = AbstractEvent[],
                     together = [])

Associate each spacecraft with a propagator, select the quantities to vary and schedule the
events. Spacecraft in each `together` group share one integration; all others are integrated
separately. `varied` determines the sensitivities retained for each state.

`varied` lists `ModelVariable`s in the column order of the varied vector: `ModelVariable(sc,
PosVel())` for a spacecraft's position and velocity, `ModelVariable(event, DeltaV())` for a burn's
delta-v, `ModelVariable(sc, DragCoefficient())` or `ModelVariable(sc, Mass())` for a parameter. The
mass is constant through a trajectory, the same before and after a burn. Each spacecraft's integration
carries only the columns its dynamics depend on; see [`dynamics_columns`](@ref).

# Example
```julia
layout = TrajectoryLayout(leo => leo_prop, meo => meo_prop;
                          varied = [ModelVariable(leo, PosVel()), ModelVariable(tcm, DeltaV())],
                          events = [tcm])
```
"""
struct TrajectoryLayout
    spacecraft::Vector{Spacecraft}
    propagators::Vector{OrbitPropagator}       # in effect at the start, per spacecraft
    integration_groups::Vector{Vector{Int}}    # indices into spacecraft
    varied::Vector{ModelVariable}
    event_schedule::Vector{AbstractEvent}      # in time order
end

# Days from J2000 on the TT scale, so events sort and compare whatever scale they were given in.
_order(t::Time) = (t.tt.jd1 - 2451545.0) + t.tt.jd2
_index(layout::TrajectoryLayout, sc) = findfirst(s -> s === sc, layout.spacecraft)

function TrajectoryLayout(pairs::Pair{<:Spacecraft,<:OrbitPropagator}...; varied = ModelVariable[],
                          events = AbstractEvent[], together = [])
    spacecraft  = Spacecraft[first(p) for p in pairs]
    propagators = OrbitPropagator[last(p) for p in pairs]
    isempty(spacecraft) && throw(ArgumentError("TrajectoryLayout: give at least one spacecraft => propagator"))
    index(sc) = findfirst(s -> s === sc, spacecraft)
    for (i, sc) in enumerate(spacecraft)
        index(sc) == i || throw(ArgumentError("TrajectoryLayout: $(_label(sc)) is listed twice"))
    end
    varied = collect(ModelVariable, varied)
    for mv in varied
        _width(mv) >= 1 || throw(ArgumentError("TrajectoryLayout: $(_tag_label(mv.tag)) of $(_label(mv.model)) has no value to vary"))
    end
    events = collect(AbstractEvent, events)
    for e in events
        index(affects(e)) === nothing && throw(ArgumentError(
            "TrajectoryLayout: an event affects $(_label(affects(e))), which is not integrated here"))
        start, stop = event_span(e)
        _order(start) == _order(stop) || throw(ArgumentError(
            "TrajectoryLayout: an event of $(_label(affects(e))) spans an interval; only impulsive " *
            "events are integrated so far"))
    end
    for mv in varied
        mv.tag isa DeltaV && !any(e -> varies(e, mv), events) && throw(ArgumentError(
            "TrajectoryLayout: the delta-v of $(_label(mv.model)) is varied but no event applies it"))
    end
    groups = Vector{Vector{Int}}()
    grouped = falses(length(spacecraft))
    for g in together
        members = Int[]
        for sc in g
            i = index(sc)
            i === nothing && throw(ArgumentError("TrajectoryLayout: $(_label(sc)) has no propagator"))
            grouped[i] && throw(ArgumentError("TrajectoryLayout: $(_label(sc)) is in two groups"))
            grouped[i] = true
            push!(members, i)
        end
        push!(groups, members)
    end
    append!(groups, [[i] for i in eachindex(spacecraft) if !grouped[i]])
    for g in groups, i in g
        p, p1 = propagators[i], propagators[first(g)]
        p.forces.center === p1.forces.center || throw(ArgumentError(
            "TrajectoryLayout: $(_label(spacecraft[i])) is integrated about another body than " *
            "$(_label(spacecraft[first(g)])); spacecraft integrated together need the same central body"))
        _same_integ(p.integ, p1.integ) || throw(ArgumentError(
            "TrajectoryLayout: $(_label(spacecraft[i])) and $(_label(spacecraft[first(g)])) are " *
            "integrated together, so they need the same integrator settings"))
    end
    schedule = sort(events; by = e -> _order(first(event_span(e))))
    return TrajectoryLayout(spacecraft, propagators, groups, varied, schedule)
end

_same_integ(a, b) = a === b || (typeof(a.integrator) === typeof(b.integrator) &&
                                a.reltol == b.reltol && a.abstol == b.abstol)

function Base.show(io::IO, layout::TrajectoryLayout)
    println(io, "TrajectoryLayout: ", length(layout.spacecraft), " spacecraft in ",
            length(layout.integration_groups), " integration", length(layout.integration_groups) == 1 ? "" : "s")
    for g in layout.integration_groups
        println(io, "  ", join((_label(layout.spacecraft[i]) for i in g), " + "))
    end
    labels = columns(layout)
    println(io, "  varied, ", length(labels), " column", length(labels) == 1 ? "" : "s", ": ", join(labels, ", "))
    print(io, "  events: ", length(layout.event_schedule))
end

"""    columns(layout) -> Vector{String}     a label for each column of the varied vector."""
columns(layout::TrajectoryLayout) = reduce(vcat, [_labels(mv) for mv in layout.varied]; init = String[])

"""
    column(layout, mv::ModelVariable) -> Vector{Int}
    column(layout, model) -> Vector{Int}

The columns of the varied vector a varied quantity occupies. Given a model alone, the columns of
every varied quantity on it.
"""
function column(layout::TrajectoryLayout, mv::ModelVariable)
    k = findfirst(it -> it == mv, layout.varied)
    k === nothing && throw(ArgumentError("column: $(_tag_label(mv.tag)) of $(_label(mv.model)) is not varied"))
    return collect(_column_ranges(layout.varied)[k])
end
function column(layout::TrajectoryLayout, model)
    out = Int[]
    for (mv, r) in zip(layout.varied, _column_ranges(layout.varied))
        mv.model === model && append!(out, r)
    end
    isempty(out) && throw(ArgumentError("column: nothing on $(_label(model)) is varied"))
    return out
end

# Whether a varied quantity enters spacecraft `i`'s equations of motion: its own parameters, a
# body's, a force's in any of its force models, or a burn on it. Another spacecraft's parameter,
# a station's, or a measurement's does not.
function _acts_on(layout::TrajectoryLayout, mv::ModelVariable, i::Int)
    sc = layout.spacecraft[i]
    m = mv.model
    m === sc && return true
    m isa Spacecraft && return false
    m isa CelestialBody && return true
    for e in layout.event_schedule
        affects(e) === sc && varies(e, mv) && return true
    end
    for p in _propagators_of(layout, i)
        any(f -> f === m, p.forces.forces) && return true
    end
    return false
end

# Every propagator spacecraft i flies under: the one at the start and every change in the schedule.
function _propagators_of(layout::TrajectoryLayout, i::Int)
    out = OrbitPropagator[layout.propagators[i]]
    for e in layout.event_schedule
        e isa _PropagatorChange && affects(e) === layout.spacecraft[i] && push!(out, e.propagator)
    end
    return out
end

"""
    dynamics_columns(layout, sc) -> Vector{Int}

The columns of the varied vector that `sc`'s dynamics depend on, in the order its integration
carries them: its own state, then the parameters that act on it, then its burns. A measurement
parameter or another spacecraft's state takes a column of the varied vector and none here.
"""
function dynamics_columns(layout::TrajectoryLayout, sc::Spacecraft)
    i = _index(layout, sc)
    i === nothing && throw(ArgumentError("dynamics_columns: $(_label(sc)) is not integrated here"))
    own, pars, burns = Int[], Int[], Int[]
    for (mv, r) in zip(layout.varied, _column_ranges(layout.varied))
        if mv.model === sc && mv.tag isa PosVel
            append!(own, r)
        elseif any(e -> affects(e) === sc && varies(e, mv), layout.event_schedule)
            append!(burns, r)
        elseif _acts_on(layout, mv, i)
            append!(pars, r)
        end
    end
    return vcat(own, pars, burns)
end

# Where each member of group g sits in the integrated vector z: its state y, its sensitivity
# S = ∂y/∂x (6 × length(cols), column-major), and the columns of x that S carries.
function _members(layout::TrajectoryLayout, g::Int)
    next = 1
    return map(layout.integration_groups[g]) do i
        sc   = layout.spacecraft[i]
        cols = dynamics_columns(layout, sc)
        y    = next:next + 5
        S    = next + 6:next + 5 + 6 * length(cols)
        next = last(S) + 1
        (index = i, sc = sc, y = y, S = S, cols = cols,
         n_own = any(mv -> mv.model === sc && mv.tag isa PosVel, layout.varied) ? 6 : 0)
    end
end

_group(layout::TrajectoryLayout, i::Int) = findfirst(g -> i in g, layout.integration_groups)

# The propagator in effect for spacecraft i at `t`, before any change at `t` itself; or just before
# the schedule's k-th event.
function _propagator_at(layout, i, t::Time)
    sc = layout.spacecraft[i]
    changes = [e for e in layout.event_schedule
               if e isa _PropagatorChange && affects(e) === sc && _order(e.epoch) < _order(t)]
    return isempty(changes) ? layout.propagators[i] : last(changes).propagator
end
function _propagator_before(layout, i, k::Int)
    sc = layout.spacecraft[i]
    changes = [e for e in layout.event_schedule[1:k - 1] if e isa _PropagatorChange && affects(e) === sc]
    return isempty(changes) ? layout.propagators[i] : last(changes).propagator
end

# ─────────────────────────────── the data ───────────────────────────────

"""
One piece of an integration between events: its span, s from the initial time, the epochs that span
starts and stops at, on the scale it was integrated in, and the interpolant.
"""
struct Segment
    time_span::Tuple{Float64,Float64}
    epochs::Tuple{Time,Time}
    integrator_interpolant::Any
end

"""
    AbstractTrajectory

What a signal model reads a spacecraft's motion from: `state(td, sc, t)`, `sensitivity(td, sc, t)`,
and a `layout` field saying which spacecraft it holds, the body each is about and what is varied.
[`TrajectoryData`](@ref) is one, integrated.
"""
abstract type AbstractTrajectory end

"""
    TrajectoryData(layout, time_span; initial_time = time_span[1], initial_states = nothing)
    TrajectoryData(layout, stop)

Integrate a layout over `time_span = (start, stop)` and retain the state and sensitivity
interpolants for later queries. Constructing a trajectory does not advance its spacecraft.

Supply `initial_states` as one 6-vector per spacecraft, in km and km/s in its propagator's
integration frame, at `initial_time`. If omitted, the spacecraft's own states are used, and each
spacecraft must be at `initial_time`. The span may begin before the initial time; that part is
integrated backward. The second form runs from the spacecraft's common epoch to `stop`.

The initial states are before any event at the initial time, and an event at the stop time is not
applied. Every sensitivity is relative to the varied quantities at the initial time. A span may
have no length, its start and stop the same epoch: it holds the initial states.

The data is fixed once built. Changing a spacecraft, a force or a maneuver afterwards does not
change it; an estimator that changes its estimate makes a new one. The layout is shared, not
copied: do not change its lists of spacecraft, propagators, varied quantities or events after
building a trajectory from it.

# Example
```julia
td = TrajectoryData(layout, epoch + 2 / 24)
state(td, leo, epoch + 1 / 24)
```
"""
struct TrajectoryData <: AbstractTrajectory
    layout::TrajectoryLayout
    initial_time::Time
    segments::Vector{Vector{Segment}}          # per integration group, in time order
    # Per integration group, the integrated vector at the start of the span where no segment holds it:
    # just before an event at the start, or the whole of a span of no length. `nothing` otherwise.
    before_start::Vector{Union{Nothing,Vector{Float64}}}
end

function TrajectoryData(layout::TrajectoryLayout, time_span::Tuple{Time,Time};
                        initial_time::Time = time_span[1], initial_states = nothing)
    states = initial_states === nothing ? _states_of_spacecraft(layout, initial_time) :
             [collect(Float64, s) for s in initial_states]
    length(states) == length(layout.spacecraft) || throw(ArgumentError(
        "TrajectoryData: $(length(states)) initial states for $(length(layout.spacecraft)) spacecraft"))
    all(s -> length(s) == 6, states) || throw(ArgumentError(
        "TrajectoryData: each initial state is a position and velocity, 6 elements"))
    runs = [_integrate(layout, g, initial_time, states, time_span) for g in eachindex(layout.integration_groups)]
    return TrajectoryData(layout, initial_time, first.(runs), last.(runs))
end

function TrajectoryData(layout::TrajectoryLayout, stop::Time)
    t0 = first(layout.spacecraft).time
    for sc in layout.spacecraft
        abs(_order(sc.time) - _order(t0)) * 86400 < 1e-6 || throw(ArgumentError(
            "TrajectoryData: $(_label(sc)) is at another epoch than $(_label(first(layout.spacecraft))); " *
            "give the initial time and states"))
    end
    return TrajectoryData(layout, (t0, stop))
end

function _states_of_spacecraft(layout, initial_time)
    return map(eachindex(layout.spacecraft)) do i
        sc, prop = layout.spacecraft[i], layout.propagators[i]
        abs(_order(sc.time) - _order(initial_time)) * 86400 < 1e-6 || throw(ArgumentError(
            "TrajectoryData: $(_label(sc)) is not at the initial time; give its initial state"))
        collect(Float64, _posvel_in(sc, _integration_frame(prop.forces, sc)))
    end
end

function Base.show(io::IO, td::TrajectoryData)
    n = sum(length, td.segments)
    spans = [s.time_span for segs in td.segments for s in segs]
    lo, hi = minimum(first, spans; init = 0.0), maximum(last, spans; init = 0.0)   # no segments: no length
    print(io, "TrajectoryData: ", length(td.layout.spacecraft), " spacecraft, ", n, " segment",
          n == 1 ? "" : "s", ", ", round(lo; digits = 3), " to ", round(hi; digits = 3), " s from the initial time")
end

# ─────────────────────────────── integrating one group ───────────────────────────────

# The state of one integration while it is built: thrown away once its segments exist.
mutable struct _Run
    members::Vector{Any}
    forces::Vector{ForceModel}
    jac::Vector{Any}                           # JacobianResult, or nothing without sensitivity
    integ::IntegratorConfig
    t0::Time                                   # the initial time on the group's dynamical scale
    t::Time                                    # where the integration now is, on that scale
    τ::Float64                                 # and s from t0
    z::Vector{Float64}
end

# Seconds between two epochs on one scale. `Time` refuses the difference of two scales.
_seconds(t::Time, t0::Time) = (t - t0) * 86400.0

# The varied quantity a column of the varied vector belongs to.
function _item_at(layout, c)
    k = findfirst(r -> c in r, _column_ranges(layout.varied))
    return layout.varied[k]
end

# The parameters in a member's sensitivity that enter the equations of motion: (column of S,
# variable, component of the variable), one entry per component of a vector parameter. A burn's
# delta-v enters at the jump, not the right-hand side, so it is left out here.
function _params(layout, m)
    ranges = _column_ranges(layout.varied)
    out = Tuple{Int,ModelVariable,Int}[]
    for (k, c) in enumerate(m.cols)
        mv = _item_at(layout, c)
        mv.tag isa PosVel && continue
        any(e -> affects(e) === m.sc && varies(e, mv), layout.event_schedule) && continue
        j = c - first(ranges[findfirst(it -> it == mv, layout.varied)]) + 1
        push!(out, (k, mv, j))
    end
    return out
end

# The event parameters a member carries: (event, columns of S).
function _event_params(layout, m)
    out = Tuple{AbstractEvent,ModelVariable,Vector{Int}}[]
    for mv in layout.varied, e in layout.event_schedule
        affects(e) === m.sc && varies(e, mv) || continue
        c = column(layout, mv)
        push!(out, (e, mv, [findfirst(==(j), m.cols) for j in c]))
    end
    return out
end

_jacobian(forces, sc, params, t0, carries) =
    carries ? JacobianResult(JacobianConfig(partial_y = true, partial_p = unique(p[2] for p in params));
                             n_state = 6, forces = forces, sc = sc, t_example = t0) : nothing

function _integrate(layout, g, initial_time, states, (start, stop))
    members = _members(layout, g)
    i1 = first(members).index
    forces1 = layout.propagators[i1].forces
    t0 = _dynamical_epoch(forces1, initial_time)
    # Two epochs within a nanosecond are one instant, `Time`'s own ≈: an instant written on two time
    # scales differs by roundoff, far less than that. Each is replaced by the first one met, so a burn
    # given in UTC at a start given in TDB is at the start, and not just outside the span.
    instants = Time[t0]
    function instant(t)
        t = _dynamical_epoch(forces1, t)
        i = findfirst(known -> t ≈ known, instants)
        i === nothing || return instants[i]
        push!(instants, t)
        return t
    end
    start, stop = instant(start), instant(stop)
    τ_start, τ_stop = _seconds(start, t0), _seconds(stop, t0)
    τ_start <= 0 <= τ_stop || throw(ArgumentError(
        "TrajectoryData: the initial time must lie in the time span"))
    props = [_propagator_at(layout, m.index, initial_time) for m in members]
    z0 = zeros(last(last(members).S))
    for m in members
        z0[m.y] .= states[m.index]
        S = reshape(view(z0, m.S), 6, length(m.cols))
        for r in 1:m.n_own                     # ∂y/∂y₀ = I in the spacecraft's own columns
            S[r, r] = 1.0
        end
    end
    fresh() = _Run(members, ForceModel[p.forces for p in props],
                   Any[_jacobian(p.forces, m.sc, _params(layout, m), t0, !isempty(m.cols))
                       for (p, m) in zip(props, members)],
                   first(props).integ, t0, t0, 0.0, copy(z0))
    mine = [(k, instant(first(event_span(e))), e) for (k, e) in enumerate(layout.event_schedule)
            if any(m -> m.sc === affects(e), members)]

    forward = Segment[]
    run = fresh()
    for (k, te, e) in mine
        t0 <= te < stop || continue
        _advance!(forward, run, layout, te)
        _apply!(run, layout, e, k)
    end
    _advance!(forward, run, layout, stop)

    backward = Segment[]
    run = fresh()
    for (k, te, e) in reverse(mine)
        start < te < t0 || continue
        _advance!(backward, run, layout, te)
        _unapply!(run, layout, e, k)
    end
    _advance!(backward, run, layout, start)

    # An event at the start of the span has no segment before it. An integration that starts there has
    # the state before the event as its initial state; one that reached it backward undoes the event.
    at_start = [(k, e) for (k, te, e) in mine if te == start]
    before = nothing
    if !isempty(at_start)
        for (k, e) in reverse(at_start)
            start < t0 && _unapply!(run, layout, e, k)
        end
        before = run.z
    end
    start == stop && (before = copy(z0))     # no length: the initial states, and no segment
    return vcat(reverse(backward), forward), before
end

# The right-hand side over every member: forces, then Ṡ = A S + ∂f/∂p for the members that carry S.
# It reads the run's current forces, so it is valid only during its own segment's solve.
function _rhs(run::_Run, layout, context::ForceContext = ForceContext())
    params = (context = context,)
    pars = [_params(layout, m) for m in run.members]
    return function (dz, z, _p, τ)
        t = _epoch_at(run.t0, τ)
        _reset!(params.context, t)               # one context, shared by every spacecraft
        for (k, m) in enumerate(run.members)
            y, dy = view(z, m.y), view(dz, m.y)
            jac = run.jac[k]
            if jac === nothing
                _eval_all!(run.forces[k], t, y, dy, m.sc, params)
                continue
            end
            eval_accel_and_jacobian!(dy, jac, run.forces[k], y, m.sc, t, params)
            n  = length(m.cols)
            S  = reshape(view(z, m.S), 6, n)
            dS = reshape(view(dz, m.S), 6, n)
            mul!(dS, jac.partial_y, S)
            for (c, mv, j) in pars[k]
                B = jac.partial_p[mv]
                view(dS, :, c) .+= B isa AbstractVector ? B : view(B, :, j)
            end
        end
        return nothing
    end
end

# Steps end at each spacecraft's force kinks, found from its own force model.
function _callbacks(run::_Run)
    cbs = filter(!isnothing, [_kink_callback(run.forces[k], run.t0, (m.y,)) for (k, m) in enumerate(run.members)])
    return isempty(cbs) ? nothing : length(cbs) == 1 ? only(cbs) : CallbackSet(cbs...)
end

# The integrator with lazy interpolation off. A lazy interpolant (Vern6 to Vern9) computes its
# extra stages the first time it is queried inside a step, by calling the right-hand side again
# then, with whatever forces and spacecraft parameters exist at that moment. Off, they are computed
# during the solve, and the interpolant never calls back: the TrajectoryData is fixed once built.
# A method with no lazy option (Tsit5) has no extra stages. OrdinaryDiffEq holds `lazy` as a Bool
# in older versions and as `Val{true}()` or `Val{false}()` in newer ones, so the method is rebuilt
# through its keyword constructor, which both have, with the other fields as they are and `lazy`
# off in the form it came in.
function _eager(alg)
    hasfield(typeof(alg), :lazy) || return alg
    _is_lazy(alg.lazy) || return alg
    T = typeof(alg)
    others = (f => getfield(alg, f) for f in fieldnames(T) if f !== :lazy)
    return T.name.wrapper(; others..., lazy = alg.lazy isa Val ? Val(false) : false)
end

_is_lazy(lazy::Bool) = lazy
_is_lazy(::Val{on}) where {on} = on::Bool
_is_lazy(lazy) = throw(ArgumentError(
    "AstroProp: cannot tell whether this integrator's interpolation is lazy; its `lazy` is " *
    "$(repr(lazy)), neither a Bool nor a Val. TrajectoryData needs it off."))

# Integrate from where the run is to the epoch t_to, forward or backward, and keep the segment. A step ends
# at every breakpoint a force declares inside the span, so no step straddles a change in a force.
function _advance!(out, run::_Run, layout, t_to::Time)
    τ_to = _seconds(t_to, run.t0)
    τ_to == run.τ && return nothing
    context = ForceContext()
    ode = ODEProblem(_rhs(run, layout, context), copy(run.z), (run.τ, τ_to))
    stops = _breakpoints_between(run.forces, run.t0, run.τ, τ_to)
    callback = _with_callback(_callbacks(run), _piece_callback(run.forces, context, run.t0, run.τ, τ_to))
    sol = CommonSolve.solve(ode, _eager(run.integ.integrator); callback, tstops = stops,
                            reltol = run.integ.reltol, abstol = run.integ.abstol,
                            save_everystep = true, dense = true)
    _check_integration(sol, run.t0, join((string(m.sc.name) for m in run.members), " and "))
    push!(out, τ_to > run.τ ? Segment((run.τ, τ_to), (run.t, t_to), sol) : Segment((τ_to, run.τ), (t_to, run.t), sol))
    run.z = copy(sol.u[end])
    run.t, run.τ = t_to, τ_to
    return nothing
end


# An integration that stopped short of where it was sent: the integrator's step limit, a step size
# that vanished, or a state that stopped being finite. It is an error, so nothing goes on from part
# of an orbit as if it were all of it. An orbit that has fallen into an atmosphere ends this way,
# its steps shrinking with the density.
function _check_integration(sol, start_epoch::Time, who)
    SciMLBase.successful_retcode(sol) && return sol
    t = start_epoch + sol.t[end] / 86400.0
    why = sol.retcode == SciMLBase.ReturnCode.MaxIters ? "it reached the integrator's step limit" :
          sol.retcode == SciMLBase.ReturnCode.DtLessThanMin ? "its step size fell below the smallest allowed" :
          sol.retcode in (SciMLBase.ReturnCode.Unstable, SciMLBase.ReturnCode.DtNaN) ? "the state stopped being finite" :
          "the integrator returned $(sol.retcode)"
    r = norm(view(sol.u[end], 1:3))
    error("the propagation of $who stopped at $(t.isot) $(string(nameof(typeof(t.scale)))), $(sol.stats.naccept) steps in: " *
          "$why, $(round(r, digits = 1)) km from the central body's center")
end

_member_of(run, sc) = findfirst(m -> m.sc === sc, run.members)

# Forward across an event: y⁺ = apply(y⁻), S⁺ = J S⁻, and a varied event parameter adds ∂y⁺/∂p in
# its own columns. A propagator change puts the new forces in for the next segment.
function _apply!(run::_Run, layout, e::AbstractEvent, k::Int)
    j = _member_of(run, affects(e)); m = run.members[j]
    y = run.z[m.y]
    n = length(m.cols)
    if n > 0
        S⁺ = jump_jacobian(e, y) * reshape(run.z[m.S], 6, n)
        for (ev, mv, pos) in _event_params(layout, m)
            ev === e && (S⁺[:, pos] .+= param_jacobian(e, y, mv))
        end
        run.z[m.S] .= vec(S⁺)
    end
    run.z[m.y] .= apply(e, y)
    e isa _PropagatorChange && _use!(run, layout, j, e.propagator)
    return nothing
end

# Backward across an event: y⁻ = unapply(y⁺), S⁻ = J⁻¹ (S⁺ − ∂y⁺/∂p), with J at y⁻. A propagator
# change puts back the forces in effect before it.
function _unapply!(run::_Run, layout, e::AbstractEvent, k::Int)
    j = _member_of(run, affects(e)); m = run.members[j]
    y⁻ = unapply(e, run.z[m.y])
    n = length(m.cols)
    if n > 0
        S = reshape(run.z[m.S], 6, n)
        for (ev, mv, pos) in _event_params(layout, m)
            ev === e && (S[:, pos] .-= param_jacobian(e, y⁻, mv))
        end
        run.z[m.S] .= vec(jump_jacobian(e, y⁻) \ S)
    end
    run.z[m.y] .= y⁻
    e isa _PropagatorChange && _use!(run, layout, j, _propagator_before(layout, m.index, k))
    return nothing
end

function _use!(run::_Run, layout, j, prop::OrbitPropagator)
    prop.forces.center === run.forces[j].center || throw(ArgumentError(
        "TrajectoryData: a propagator change cannot change the central body of an integration"))
    if length(run.members) == 1
        run.integ = prop.integ
    else
        _same_integ(prop.integ, run.integ) || throw(ArgumentError(
            "TrajectoryData: a propagator change inside a joint integration must keep its integrator settings"))
    end
    m = run.members[j]
    run.forces[j] = prop.forces
    run.jac[j] = _jacobian(prop.forces, m.sc, _params(layout, m), run.t0, !isempty(m.cols))
    return nothing
end

# ─────────────────────────────── queries ───────────────────────────────

columns(td::AbstractTrajectory) = columns(td.layout)
column(td::AbstractTrajectory, item) = column(td.layout, item)

function _where(td::TrajectoryData, sc::Spacecraft)
    i = _index(td.layout, sc)
    i === nothing && throw(ArgumentError("TrajectoryData: $(_label(sc)) is not integrated here"))
    g = _group(td.layout, i)
    return g, only(m for m in _members(td.layout, g) if m.index == i)
end

"""    segments(td, sc) -> Vector{Segment}     the segments of the integration holding `sc`, in time order."""
segments(td::TrajectoryData, sc::Spacecraft) = td.segments[first(_where(td, sc))]

# A query this far outside the span is at its end, as in a spacecraft's history.
const _SPAN_EDGE = 1e-6    # s

# The integrated vector of group g at t. Within a nanosecond of an event epoch, `Time`'s own ≈, `t` is
# at the event and `side` picks the arc that ends there (:before) or starts there (:after). At any
# other epoch it is interpolated on the arc that holds it. Epochs are compared as `Time`s: seconds
# from the initial time resolve only 60 ns after ten years.
function _z(td::TrajectoryData, g::Int, t::Time, side::Symbol)
    side in (:before, :after) || throw(ArgumentError("TrajectoryData: side must be :before or :after"))
    forces = td.layout.propagators[first(td.layout.integration_groups[g])].forces
    q, t0 = _dynamical_epoch(forces, t), _dynamical_epoch(forces, td.initial_time)
    segs, before = td.segments[g], td.before_start[g]
    start, stop = isempty(segs) ? (t0, t0) : (first(first(segs).epochs), last(last(segs).epochs))
    _seconds(q, start) >= -_SPAN_EDGE && _seconds(q, stop) <= _SPAN_EDGE ||
        throw(ArgumentError("TrajectoryData: $t is outside the integrated span"))
    isempty(segs) && return copy(before)       # a span of no length
    side === :before && before !== nothing && (q < start || q ≈ start) && return copy(before)
    k = findfirst(s -> q < last(s.epochs) || q ≈ last(s.epochs), segs)
    k === nothing && (k = length(segs))        # just past the stop
    side === :after && k < length(segs) && q ≈ last(segs[k].epochs) && (k += 1)
    (lo, hi), (from, to) = segs[k].time_span, segs[k].epochs
    # At an end of the arc, exactly there, whatever the roundoff of the query's scale.
    τ = q ≈ from ? lo : q ≈ to ? hi : clamp(_seconds(q, t0), lo, hi)
    return segs[k].integrator_interpolant(τ)
end

"""
    state(td::TrajectoryData, sc, t; side = :after) -> Vector

Position and velocity of `sc` at `t`, km and km/s, in its propagator's integration frame. `t` may be
in any time scale. `side` matters only at an event epoch, within a nanosecond of it: `:before` the
event or `:after` it. At any other epoch the state is interpolated between events, never across one.
A `t` up to a microsecond outside the span is taken as its end; further out is an error.
"""
function AstroCallbacks.state(td::TrajectoryData, sc::Spacecraft, t::Time; side::Symbol = :after)
    g, m = _where(td, sc)
    return _z(td, g, t, side)[m.y]
end

"""
    sensitivity(td, sc, t; side = :after) -> Matrix

∂y(t)/∂x for `sc`, 6 × the number of varied columns, relative to the varied quantities at the
initial time, with zeros in the columns its dynamics do not depend on.
"""
function sensitivity(td::TrajectoryData, sc::Spacecraft, t::Time; side::Symbol = :after)
    g, m = _where(td, sc)
    out = zeros(6, length(columns(td)))
    isempty(m.cols) || (out[:, m.cols] .= reshape(_z(td, g, t, side)[m.S], 6, length(m.cols)))
    return out
end

"""    stm(td, sc, t; side = :after) -> Matrix     Φ(t, initial time) for `sc`'s own state, 6 × 6."""
function stm(td::TrajectoryData, sc::Spacecraft, t::Time; side::Symbol = :after)
    _, m = _where(td, sc)
    m.n_own == 6 || throw(ArgumentError("TrajectoryData: $(_label(sc))'s state is not varied"))
    return sensitivity(td, sc, t; side)[:, m.cols[1:6]]
end

"""
    transition_matrix(td, t; side = :after) -> Matrix

How the whole varied vector at the initial time maps to `t`: the sensitivity of each varied
spacecraft state in its rows, the identity in the rows of parameters. A filter propagates its
covariance with it.
"""
function transition_matrix(td::TrajectoryData, t::Time; side::Symbol = :after)
    n = length(columns(td))
    Φ = Matrix(1.0I, n, n)
    for sc in td.layout.spacecraft
        any(mv -> mv.model === sc && mv.tag isa PosVel, td.layout.varied) || continue
        Φ[column(td, ModelVariable(sc, PosVel())), :] .= sensitivity(td, sc, t; side)
    end
    return Φ
end

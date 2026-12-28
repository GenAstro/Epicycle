# Copyright (C) 2026 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

# The orbit determination problem, and what the estimators and the simulator read from it: the
# trajectory layout it needs, the row one measurement contributes for one observation, and which of
# its measurements an observation belongs to.

using AstroProp: AstroProp, TrajectoryLayout, AbstractTrajectory, TrajectoryData, AbstractEvent, PosVel, sensitivity, columns, column
import AstroModels
# The observation contract's accessors, under other names here because `epoch` and `value` are
# local names throughout the estimators.
const _epoch, _value, _participants = epoch, value, participants

"""
    ODProblem(; propagators, measurements, solve_for = [], events = [], signal = nothing)
    ODProblem(; spacecraft, propagator, measurements, solve_for = [], events = [], signal = nothing)

What an orbit determination problem is made of: the spacecraft with their propagators, the
measurements, what is estimated, and the events along the way. The same problem is simulated
with [`simulate`](@ref) and solved with [`solve!`](@ref), so the truth and the estimate are
described once.

# Arguments
- `propagators`: `spacecraft => propagator` pairs, one per spacecraft. The second form takes one
  `spacecraft` and its `propagator`.
- `measurements`: the measurement models, each carrying its own `SignalPath`, noise and signal
  model. A spacecraft named in a path is integrated whether or not it is estimated. A set from
  [`measurements`](@ref) brings its records, which `solve!(problem; method)` fits.
- `solve_for`: the `Vary` declarations, in the order the estimate is laid out:
  `Vary(state, sc)`, `Vary(delta_v, burn)`, `Vary(drag_coefficient, sc)`, `Vary(bias, meas)`.
- `events`: the `ImpulseEvent`s (AstroProp) the trajectories include. An event's spacecraft must have a
  propagator.
- `signal`: a signal model the problem computes every measurement with in place of the one it
  carries, so one word makes the whole problem light time where a package provides that model.
  The measurements themselves are not changed, so another problem built from them computes with
  their own. A measurement that can only be computed one way, such as a DSN measurement under
  `LightTime`, is refused. `nothing` leaves each measurement's own.

# Example
```julia
tcm = ImpulseEvent(sat, ImpulsiveManeuver(axes = VNB(), element1 = 0.002); epoch = t_burn, name = "TCM")
problem = ODProblem(propagators  = [sat => prop],
                    measurements = [TwoWayRange(SignalPath(gs, sat, gs); noise = MeasurementNoise(1e-3))],
                    solve_for    = [Vary(state, sat; covariance = P0), Vary(delta_v, tcm; sigma = 1e-3)],
                    events       = [tcm])
```
"""
struct ODProblem
    spacecraft   :: Vector{Spacecraft}
    propagators  :: Vector{OrbitPropagator}
    measurements :: Vector{AbstractMeasurement}
    solve_for    :: Vector{Any}
    events       :: Vector{AbstractEvent}
    signal       :: Union{Nothing,AbstractSignalModel}
    records      :: Vector{AbstractObservation}     # a measurement set's, which solve!(problem) fits
end

function ODProblem(; propagators = nothing, spacecraft = nothing, propagator = nothing,
                     measurements::AbstractVector, solve_for::AbstractVector = Any[], events::AbstractVector = AbstractEvent[],
                     signal::Union{Nothing,AbstractSignalModel} = nothing)
    if signal !== nothing
        for m in measurements
            accepts_signal(m, signal) || throw(ArgumentError(
                "ODProblem: $(_od_name(m)) is computed only under its own $(m.signal), so the problem's signal " *
                "$signal cannot replace it. Leave `signal` out, or give the other measurements the signal themselves."))
        end
    end
    if propagators === nothing
        (spacecraft === nothing || propagator === nothing) && throw(ArgumentError(
            "ODProblem: give `propagators = [sc => prop, ...]`, or one `spacecraft` and its `propagator`"))
        propagators = [spacecraft => propagator]
    elseif spacecraft !== nothing || propagator !== nothing
        throw(ArgumentError("ODProblem: give either `propagators` or `spacecraft` and `propagator`, not both"))
    end
    scs = Spacecraft[first(p) for p in propagators]
    props = OrbitPropagator[last(p) for p in propagators]
    isempty(scs) && throw(ArgumentError("ODProblem: at least one spacecraft and its propagator are required"))
    for (i, sc) in enumerate(scs)
        findfirst(s -> s === sc, scs) == i || throw(ArgumentError(
            "ODProblem: $(_od_name(sc)) is given two propagators"))
    end
    evs = collect(AbstractEvent, events)
    for e in evs
        any(s -> s === AstroProp.affects(e), scs) || throw(ArgumentError(
            "ODProblem: an event acts on $(_od_name(AstroProp.affects(e))), which has no propagator here"))
    end
    records = measurements isa MeasurementSet ? getfield(measurements, :records) : AbstractObservation[]
    return ODProblem(scs, props, collect(AbstractMeasurement, measurements), _od_flat(solve_for), evs, signal, records)
end

_od_name(x) = hasproperty(x, :name) && !isempty(string(x.name)) ? string(x.name) : string(nameof(typeof(x)))
# A measurement is known by its kind and its path, so two stations' biases read apart; a round
# trip from one station is written once, `DSS-14 ↔ Sat`.
function _od_name(m::AbstractMeasurement)
    ns = m.path.names
    path = length(ns) == 3 && ns[1] == ns[3] ? "$(ns[1]) ↔ $(ns[2])" : join(ns, " → ")
    return string(nameof(typeof(m)), " ", path)
end

function Base.show(io::IO, p::ODProblem)
    println(io, "ODProblem: ", length(p.spacecraft), " spacecraft, ", length(p.measurements), " measurement",
            length(p.measurements) == 1 ? "" : "s", ", ", length(p.events), " event", length(p.events) == 1 ? "" : "s")
    for (sc, prop) in zip(p.spacecraft, p.propagators)
        println(io, "  ", _od_name(sc), " under ", length(prop.forces.forces), " force", length(prop.forces.forces) == 1 ? "" : "s")
    end
    if p.signal !== nothing
        println(io, "  signal: ", p.signal, " for every measurement (the problem's)")
    else
        signals = unique(string(m.signal) for m in p.measurements)
        isempty(signals) || println(io, "  signal: ", join(signals, ", "))
    end
    print(io, "  solve for: ", isempty(p.solve_for) ? "nothing" :
          join((_od_variable_label(sv) for sv in p.solve_for), ", "))
end

# ─────────────────────────────── the varied quantities ───────────────────────────────
#
# A `Vary` names a quantity and a subject. The quantity's tag (`tag(drag_coefficient)` is
# `DragCoefficient()`) and the subject make the `ModelVariable` the trajectory layout carries, so
# any quantity with a tag and a `set_quantity!` method is estimable, from any package.

function _od_variable(sv::SolverVariable)
    f, subject = sv.calc.f, first(sv.calc.args)
    f === state && subject isa Spacecraft && return ModelVariable(subject, PosVel())
    t = EpicycleBase.tag(f)
    t === nothing && throw(ArgumentError(
        "solve!: cannot estimate $(EpicycleBase.label(f)) of a $(nameof(typeof(subject))): the quantity " *
        "has no variable tag, so no dynamics or measurement partial can be taken with respect to it"))
    return ModelVariable(subject, t)
end
_od_variable(x) = throw(ArgumentError("solve!: solve_for holds a $(typeof(x)); give `Vary(...)` declarations"))

# Its owner first, as a state's `Sat x` reads: `Sat drag coefficient`, `TwoWayRange DSS-14 ↔ Sat measurement bias`.
_od_variable_label(sv::SolverVariable) = string(_od_name(first(sv.calc.args)), " ", _od_lowercase_word(EpicycleBase.label(sv.calc.f)))
# A label's first word in lower case unless it is an acronym: `SRP coefficient` stays.
_od_lowercase_word(s) = length(s) > 1 && islowercase(s[nextind(s, 1)]) ? lowercasefirst(s) : s
_od_variable_label(x) = string(typeof(x))

# The name of each element of an estimate, in the solve-for order, as the problem prints its
# solve-for list: a spacecraft's state and a burn's Δv as the layout names them, every other
# quantity by its own label and its owner, component by component when the owner names them.
function _od_labels(p::ODProblem, layout)
    out = String[]
    for sv in _od_solve_for(p)
        sv.role isa Fixed && continue
        mv = _od_variable(sv)
        cols = column(layout, mv)
        kept = sv.components === nothing ? eachindex(cols) : sv.components
        if mv.tag isa PosVel || mv.tag isa AstroProp.DeltaV
            append!(out, columns(layout)[cols[kept]])
            continue
        end
        own = AstroProp.component_labels(mv.model, mv.tag)
        if own !== nothing
            append!(out, ["$(_od_name(mv.model)) $l" for l in own[kept]])
        elseif length(cols) == 1
            push!(out, _od_variable_label(sv))
        else
            append!(out, ["$(_od_variable_label(sv)) [$i]" for i in kept])
        end
    end
    return out
end

# The unit of each element of an estimate, in the order `_od_labels` names them: a state's
# position and velocity in km and km/s, a measurement's bias in its records' unit (from `records`
# and the measurement of each, `meas`), a time bias in seconds, anything else the unit its
# quantity declares (`EpicycleBase.unit`), "" when it declares none.
function _od_units(p::ODProblem, layout, records, meas)
    out = String[]
    for sv in _od_solve_for(p)
        sv.role isa Fixed && continue
        mv = _od_variable(sv)
        cols = column(layout, mv)
        kept = sv.components === nothing ? eachindex(cols) : sv.components
        unit = if mv.tag isa PosVel
            nothing
        elseif mv.tag isa Bias
            k = findfirst(m -> m === mv.model, meas)
            k === nothing ? "" : units(records[k])
        elseif mv.tag isa TimeBias
            "s"
        else
            EpicycleBase.unit(sv.calc.f)
        end
        if unit === nothing
            n = length(cols) ÷ 6                    # one spacecraft's position and velocity per six columns
            append!(out, repeat(["km", "km", "km", "km/s", "km/s", "km/s"], n)[kept])
        else
            append!(out, fill(unit, length(kept)))
        end
    end
    return out
end

# The layout's columns the estimate takes, in the estimate's order. The layout carries each varied
# quantity whole; a component its `Vary` leaves out is held, so its column is dropped from every row
# and every transition.
function _od_kept_columns(svs, layout)
    out = Int[]
    for sv in svs
        cols = column(layout, _od_variable(sv))
        append!(out, sv.components === nothing ? cols : cols[sv.components])
    end
    return out
end

# The variables an estimator moves, in order, and the check that their roles are ones it handles.
function _od_solve_for(p::ODProblem)
    svs = identity.(p.solve_for)
    isempty(svs) && throw(ArgumentError("solve!: nothing to estimate — give the problem `solve_for = [Vary(...)]`."))
    for sv in svs
        sv isa SolverVariable || throw(ArgumentError("solve!: solve_for holds a $(typeof(sv)); give `Vary(...)` declarations"))
        sv.role isa Consider && throw(ArgumentError(
            "solve!: $(sv.name) has role Consider, which is not implemented; use Fixed to hold it or SolveFor to estimate it"))
        sv.components === nothing && continue
        sv.calc.f === state && throw(ArgumentError(
            "solve!: a spacecraft's state is estimated whole; components selects part of a parameter"))
        sv.process_noise isa GaussMarkov && throw(ArgumentError(
            "solve!: GaussMarkov process noise ties every interval of $(_od_variable_label(sv)) together, so it is " *
            "estimated whole; leave out components"))
    end
    return svs
end

"""
    TrajectoryLayout(problem::ODProblem; varied = true) -> TrajectoryLayout

The layout the problem's trajectories need. Every spacecraft a measurement path names is
integrated, estimated or not, and so is every spacecraft whose state is estimated. The varied
quantities are the problem's `Vary` declarations in order, except with `varied = false`, which
gives the layout a simulation integrates. A `Fixed` variable is held and takes no column.
"""
function AstroProp.TrajectoryLayout(p::ODProblem; varied::Bool = true)
    mvs = ModelVariable[]
    if varied
        for sv in _od_solve_for(p)
            sv.role isa Fixed && continue
            push!(mvs, _od_variable(sv))
        end
    end
    needed = falses(length(p.spacecraft))
    index(sc) = findfirst(s -> s === sc, p.spacecraft)
    for m in p.measurements, part in m.path.participants
        part isa Spacecraft || continue
        i = index(part)
        i === nothing && throw(ArgumentError(
            "ODProblem: $(_od_name(part)) is in a measurement path but has no propagator"))
        needed[i] = true
    end
    for mv in mvs
        mv.model isa Spacecraft || continue
        i = index(mv.model)
        i === nothing && throw(ArgumentError(
            "ODProblem: $(_od_name(mv.model)) is estimated but has no propagator"))
        needed[i] = true
    end
    for e in p.events
        needed[index(AstroProp.affects(e))] = true
    end
    pairs = [p.spacecraft[i] => p.propagators[i] for i in eachindex(p.spacecraft) if needed[i]]
    isempty(pairs) && throw(ArgumentError("ODProblem: no spacecraft is in a measurement or estimated"))
    return TrajectoryLayout(pairs...; varied = mvs, events = p.events)
end

# ─────────────────────────────── a measurement at an epoch ───────────────────────────────

# A trajectory is a state source for `observe`: a spacecraft's state is the one it holds, about its
# propagator's centre, or the spacecraft's own origin when the forces have none.
posvel(td::AbstractTrajectory, sc::Spacecraft, t) = state(td, sc, t)
origin(td::AbstractTrajectory, sc::Spacecraft) = origin(td.layout, sc)
function origin(layout::TrajectoryLayout, sc::Spacecraft)
    k = findfirst(s -> s === sc, layout.spacecraft)
    center = k === nothing ? nothing : layout.propagators[k].forces.center
    return center === nothing ? sc.coord_sys.origin : center
end

# What a measurement computes for an observation is `observe`, under the signal model
# the problem gives it, with the participants read from the trajectory. Here its partials with
# respect to each participant's state are carried through that spacecraft's sensitivity into the
# trajectory's varied columns, and its partials with respect to a model's parameters go into that
# parameter's columns when it is varied.

"""
    accepts_signal(m, signal) -> Bool

Whether measurement `m` can be computed under `signal` in place of its own, as an
[`ODProblem`](@ref)'s `signal` asks. Every measurement can by default; a measurement defined by
one signal model, such as a DSN measurement by light time, adds a method saying so.
"""
accepts_signal(::AbstractMeasurement, ::AbstractSignalModel) = true

# The signal a problem computes measurement `m` with: the problem's when it gives one, else the
# measurement's own.
_od_signal(p::ODProblem, m::AbstractMeasurement) = p.signal === nothing ? m.signal : p.signal

# The row of partials with respect to the trajectory's varied columns.
function _od_row(td::AbstractTrajectory, partials::Partials)
    H = zeros(1, length(columns(td)))
    for s in partials.states
        s.participant isa Spacecraft || continue
        H .+= s.row' * sensitivity(td, s.participant, s.epoch)
    end
    for q in partials.parameters
        any(mv -> mv == q.variable, td.layout.varied) || continue
        H[1, column(td, q.variable)] .+= q.row
    end
    return H
end

# The lanes of one fit: each ambiguous observation's shift, a whole number of moduli, and how far
# from a whole number the observed and computed values were when it was taken, in moduli. While
# `locked` is false each evaluation takes the nearest lane afresh; once true the shifts are held.
# The lane is the one nearest the observed value, which makes the residual smallest. `EKF` takes it
# on the filter's estimate just before the observation's update. `Batch` and `SRIF` take it afresh
# on each iteration's trajectory while the orbit is still moving, and lock every lane at the end of
# the first iteration whose correction moves each ambiguous computed value by less than a tenth of
# its modulus; from then on the lanes are held, and only then are iterations judged for
# convergence. A fit from a good a priori locks after its first iteration.
mutable struct _Lanes
    shift  :: IdDict{AbstractObservation,Float64}
    offset :: IdDict{AbstractObservation,Float64}
    locked :: Bool
end
_Lanes(; locked = false) = _Lanes(IdDict{AbstractObservation,Float64}(), IdDict{AbstractObservation,Float64}(), locked)

# The computed `value` of `obs` moved to its lane: the held one once the lanes are locked, the
# nearest the observed value until then.
function _od_lane!(lanes::_Lanes, signal, m::AbstractMeasurement, obs::AbstractObservation, value)
    M = ambiguity(signal, m, obs)
    M > 0 || return value
    lanes.locked && haskey(lanes.shift, obs) && return value + lanes.shift[obs]
    x = (_value(obs) - value) / M
    lanes.shift[obs] = M * round(x)
    lanes.offset[obs] = x - round(x)
    return value + lanes.shift[obs]
end

# Whether a correction `δ` moves every ambiguous record's computed value by less than a tenth of
# its modulus, the rows being each record's at the current estimate; records not computed are skipped.
function _od_lanes_settled(rows, δ, moduli, computed)
    for k in eachindex(moduli)
        moduli[k] > 0 && computed[k] || continue
        abs(dot(view(rows, k, :), δ)) < moduli[k] / 10 || return false
    end
    return true
end

# A line per ambiguous measurement for the fit's summary: how many lanes it took, and the
# observation furthest from a whole number of moduli when it did.
function _od_lane_notes(p::ODProblem, meas, records, lanes::_Lanes)
    notes = String[]
    for m in unique(objectid, meas)
        ks = [k for k in eachindex(records) if meas[k] === m && haskey(lanes.offset, records[k])]
        isempty(ks) && continue
        worst = ks[argmax([abs(lanes.offset[records[k]]) for k in ks])]
        obs = records[worst]
        M = ambiguity(_od_signal(p, m), m, obs)
        unit = units(obs)
        # How far the worst record's lane is from a whole number of ambiguities, as a fraction of one
        # and in the record's unit: a long ambiguity makes the fraction tiny and the size the useful one.
        off = abs(lanes.offset[obs])
        push!(notes, "$(_od_name(m)): $(length(ks)) ambiguities of $(M == round(M) ? string(Int(M)) : string(round(M; sigdigits = 6))) $unit; " *
                     "the furthest from a whole number is off by $(round(off; sigdigits = 2)) of one, " *
                     "$(_od_sigma(off * M)) $unit, at $(_epoch(obs).isot)")
    end
    return notes
end

# ─────────────────────────────── the time-tag bias ───────────────────────────────
# A range tagged t was taken at t + time_bias. `observe` computes the value at the shifted epoch;
# when the bias is varied its partial is the value's rate there, taken as a central difference over
# a tenth of a second. The estimators and the simulation read an observation through `_od_observe`.

const _OD_TIME_STEP = 0.05               # s, either side of the shifted epoch

_od_time_bias(m::TwoWayRange) = m.time_bias
_od_time_bias(::AbstractMeasurement) = 0.0
_od_time_varied(m::AbstractMeasurement, layout) = (tb = ModelVariable(m, TimeBias()); any(mv -> mv == tb, layout.varied))

# How many seconds beyond an observation's own window its time bias and the bias's partial read.
function _od_time_pad(m::AbstractMeasurement, layout)
    δ = _od_time_bias(m)
    δ == 0 && !_od_time_varied(m, layout) && return 0.0
    return abs(δ) + _OD_TIME_STEP + 1e-6
end

# The observation with one field replaced, everything else kept: its epoch moved, or a simulated
# value filled in.
_od_with(obs::AbstractObservation, field::Symbol, x) =
    typeof(obs)((f === field ? x : getfield(obs, f) for f in fieldnames(typeof(obs)))...)
_od_at(obs::AbstractObservation, t) = _od_with(obs, :epoch, t)

function _od_observe(td::AbstractTrajectory, m::AbstractMeasurement, obs::AbstractObservation, signal = m.signal)
    value, partials = observe(m, obs, td; signal)
    H = _od_row(td, partials)
    if _od_time_varied(m, td.layout)
        h = _OD_TIME_STEP / 86400.0
        v_after  = observe(m, _od_at(obs, _epoch(obs) + h), td; signal)[1]
        v_before = observe(m, _od_at(obs, _epoch(obs) + (-h)), td; signal)[1]
        H[1, only(column(td, ModelVariable(m, TimeBias())))] = (v_after - v_before) / (2 * _OD_TIME_STEP)
    end
    return value, H
end


# The widest window any observation needs, in days before the earliest and after the latest. Each
# window is widened by _OD_SPAN_MARGIN: a signal model reaches its window's ends through its own
# light-time solution, which lands microseconds from where `window` puts them, and the trajectory
# takes no query more than a microsecond outside its span.
const _OD_SPAN_MARGIN = 1e-3    # s
function _od_span(p::ODProblem, meas, observations, layout)
    lo, hi = Inf, -Inf
    lo_t = hi_t = _epoch(first(observations))
    for (m, o) in zip(meas, observations)
        t = _epoch(o)
        before, after = window(_od_signal(p, m), m, o)
        pad = _od_time_pad(m, layout) + _OD_SPAN_MARGIN
        before += pad; after += pad
        d = _od_order(t)
        d - before / 86400.0 < lo && (lo = d - before / 86400.0; lo_t = t + (-before / 86400.0))
        d + after / 86400.0 > hi && (hi = d + after / 86400.0; hi_t = t + after / 86400.0)
    end
    return lo_t, hi_t
end

# ─────────────────────────────── observations and measurements ───────────────────────────────

_od_path_text(ns) = join((isempty(n) ? "?" : n for n in ns), " → ")

# Whether an observation's participants fit a measurement's path: the observation names no more
# participants than the path has, and each name it gives is the path's participant at that
# position, by name or by one of the tracking IDs its files use. An empty name fits any.
_od_path_fits(names, path) =
    length(names) <= length(path.names) &&
    all(isempty(n) || n == path.names[k] || n in _od_tracking_ids(path.participants[k]) for (k, n) in enumerate(names))
_od_tracking_ids(p) = hasfield(typeof(p), :tracking_ids) ? getfield(p, :tracking_ids) : String[]

# The problem's measurement an observation was made by: the one of its kind whose path the
# observation's participants fit, position by position from the first. Two spacecraft tracked by
# one station, or two-way and three-way paths from one transmitter, are told apart by the
# participants the observation names. The measurement must compute the observation's time tag.
function _od_measurement_of(p::ODProblem, o::AbstractObservation)
    kind = _kind_name(o)
    names = _participants(o)
    matches = filter(m -> o isa observation_type(m) && _od_path_fits(names, m.path), p.measurements)
    isempty(matches) && throw(ArgumentError(
        "the data has a $kind observation along $(_od_path_text(names)), and the problem has no " *
        "$kind measurement on such a path. Add the measurement, or drop the observations."))
    length(matches) == 1 || throw(ArgumentError(
        "a $kind observation along $(_od_path_text(names)) fits $(length(matches)) measurements of the " *
        "problem: " * join((_od_path_text(m.path.names) for m in matches), "; ") *
        ". The observation must name more of its participants to tell them apart."))
    m = only(matches)
    computes_timetag(_od_signal(p, m), m, o) || throw(ArgumentError(
        "the $kind observation at $(_epoch(o).isot) along $(_od_path_text(names)) is " *
        _tag_text(o) * ", and $(nameof(typeof(m))) under $(_od_signal(p, m)) computes only " *
        "an epoch at reception with any count centred on it."))
    return m
end

# Each observation's measurement, looked up once per distinct kind, participants and time tag.
function _od_measurements_of(p::ODProblem, observations)
    cache = Dict{Tuple{DataType,Vector{String},Symbol,Symbol},AbstractMeasurement}()
    found = [get!(cache, (typeof(o), _participants(o), timetag(o), integration_ref(o))) do
                 _od_measurement_of(p, o)
             end for o in observations]
    for (o, m) in zip(observations, found)
        left = unapplied(_od_signal(p, m), m, o)
        isempty(left) || throw(ArgumentError(
            "the $(_kind_name(o)) observation at $(_epoch(o).isot) along $(_od_path_text(_participants(o))) " *
            "carries " * join(left, " and ") * ", which $(nameof(typeof(m))) under $(_od_signal(p, m)) does not " *
            "include in its computed value."))
    end
    return found
end

# ─────────────────────────────── an observation's weight ───────────────────────────────

# The Sun-Earth-probe angle of measurement `m` at `t`, degrees: the angle at the Earth between the
# Sun and the first spacecraft on the path, that spacecraft at `position` (km, ICRF axes) from the
# central body it is integrated about. NaN when the path has no spacecraft.
function _od_sun_angle(layout, m::AbstractMeasurement, t, position)
    i = findfirst(p -> p isa Spacecraft, m.path.participants)
    i === nothing && return NaN
    sc = m.path.participants[i]
    k = findfirst(s -> s === sc, layout.spacecraft)
    k === nothing && return NaN
    center = layout.propagators[k].forces.center
    probe = (center === nothing ? zeros(3) : AstroUniverse.translate(AstroUniverse.earth, center, t)) .+ position[1:3]
    to_sun = AstroUniverse.translate(AstroUniverse.earth, AstroUniverse.sun, t)
    return acosd(clamp(dot(probe, to_sun) / (norm(probe) * norm(to_sun)), -1.0, 1.0))
end

# An observation's standard deviation: its measurement's noise at its Sun-Earth-probe angle, for
# a noise model that depends on it, otherwise the measurement's own.
_od_sigma(td::AbstractTrajectory, m::AbstractMeasurement, t) =
    m.noise isa SunAngleNoise ?
        sigma(m.noise, _od_sun_angle(td.layout, m, t, _od_first_position(td, m, t))) :
        sqrt(variance(m.noise))

_od_first_position(td, m, t) = (sc = m.path.participants[findfirst(p -> p isa Spacecraft, m.path.participants)];
                                state(td, sc, t))

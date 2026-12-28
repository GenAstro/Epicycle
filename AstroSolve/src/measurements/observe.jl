# Copyright (C) 2026 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

# What a measurement computes for an observation, from the participants' motion. A signal model
# says how: `Geometric` here, a light-time model in another package. Each reads the participants
# from a state source, which gives any participant's position and velocity at any epoch, and returns
# the value with its partials with respect to each participant's state at the epoch it read and
# with respect to the model's own parameters. An estimator carries those through its sensitivities;
# nothing here knows about one.

using EpicycleBase: ModelVariable

# =============================================================================
# 1. The state source
# =============================================================================

"""
    posvel(source, participant, t) -> Vector{Float64}

The position and velocity of a signal path's `participant` at epoch `t`, km and km/s, in ICRF axes
about the body [`origin`](@ref AstroSolve.origin) gives. A ground station's comes from the
station itself, whatever the source. A source that holds spacecraft, such as a
`SpacecraftHistory` or an integrated trajectory, adds a method for them.
"""
function posvel end
posvel(_, gs::GroundStation, t) = vcat(get_state(gs, t)...)
posvel(source, p, t) = throw(ArgumentError(
    "a signal path names $(repr(p)), which is neither a spacecraft the state source holds nor a ground station"))

"""
    origin(source, participant) -> CelestialBody or nothing

The body the state [`posvel`](@ref AstroSolve.posvel) gives for `participant` is about: a
station's is the body it stands on; a spacecraft's is the source's to say. `nothing` when the
participant has no state.
"""
function origin end
origin(_, gs::GroundStation) = gs.body
origin(_, p) = nothing


# A history is one spacecraft's, so it answers for any spacecraft on the path, about the center of
# its first segment in ICRF axes. Where segments overlap, the history's overlap setting chooses.
posvel(h::SpacecraftHistory, ::Spacecraft, t) =
    to_vector(CartesianState(Coordinate(state_at(h, t), _history_frame(h))))
origin(h::SpacecraftHistory, ::Spacecraft) = _history_frame(h).origin

function _history_frame(h::SpacecraftHistory)
    segs = segments(h)
    isempty(segs) && throw(ArgumentError("the SpacecraftHistory is empty, so it gives no state"))
    return CoordinateSystem(first(segs).coordinate_system.origin, ICRF())
end

"""
    path_states(path, t, source) -> (state_of, offset)

The participants of `path` at `t` about one origin, so the path can difference them:
`state_of(p)` is participant `p`'s position and velocity, and `offset(body)` is `body`'s position
from that origin, for checks made about a body. The origin is the first station's body, or the
first participant's when the path has no station. When every participant is about it the states
are as the source gives them.
"""
function path_states(path::SignalPath, t, source)
    parts = path.participants
    origins = [origin(source, p) for p in parts]
    s = findfirst(p -> p isa GroundStation, parts)
    common = origins[s === nothing ? 1 : s]
    raw(p) = posvel(source, p, t)
    all(o -> o === common, origins) && return raw, _ -> zeros(3)
    any(o -> o === nothing, origins) && throw(ArgumentError(
        "the path $(path_text(path)) has participants about different bodies, and " *
        "$(path.names[findfirst(o -> o === nothing, origins)]) is about none, so their states cannot be differenced"))
    shift = IdDict{Any,Vector{Float64}}(p => (o === common ? zeros(6) : collect(AstroUniverse.translate_state(common, o, t)))
                                         for (p, o) in zip(parts, origins))
    offset(body) = body === common ? zeros(3) : collect(AstroUniverse.translate(common, body, t))
    return (p -> raw(p) .+ shift[p]), offset
end

# =============================================================================
# 2. Partials
# =============================================================================

"""
    StatePartial

The partials of a computed value with respect to one participant's position and velocity at one
epoch: `participant`, `epoch` and `row`, the six partials with respect to `[x, y, z, vx, vy, vz]`
of the state [`posvel`](@ref AstroSolve.posvel) gives.
"""
struct StatePartial
    participant::Any
    epoch::AstroEpochs.Time
    row::SVector{6,Float64}
end

"""
    ParameterPartial

The partials of a computed value with respect to a model's own parameter: `variable`, the
`ModelVariable` naming the model and its quantity, such as a measurement's bias, and `row`, one
partial per component of the quantity.
"""
struct ParameterPartial
    variable::ModelVariable
    row::Vector{Float64}
end

"""
    Partials

What [`observe`](@ref) returns beside the value: `states`, a [`StatePartial`](@ref AstroSolve.StatePartial)
for each participant at each epoch the value read, and `parameters`, a
[`ParameterPartial`](@ref AstroSolve.ParameterPartial) for each model parameter the value depends
on. A participant read at several epochs has an entry at each. Partials add and scale, so a value
built from other values builds its partials the same way.
"""
struct Partials
    states::Vector{StatePartial}
    parameters::Vector{ParameterPartial}
end
Partials() = Partials(StatePartial[], ParameterPartial[])
Partials(p::ParameterPartial) = Partials(StatePartial[], [p])

Base.:+(a::Partials, b::Partials) = Partials(vcat(a.states, b.states), vcat(a.parameters, b.parameters))
Base.:*(k::Real, p::Partials) = Partials([StatePartial(s.participant, s.epoch, k * s.row) for s in p.states],
                                         [ParameterPartial(q.variable, k * q.row) for q in p.parameters])
Base.:*(p::Partials, k::Real) = k * p
Base.:/(p::Partials, k::Real) = (1 / k) * p
Base.:-(p::Partials) = -1 * p
Base.:-(a::Partials, b::Partials) = a + (-b)

function Base.show(io::IO, p::Partials)
    print(io, "Partials(")
    print(io, join((string(_participant_text(s.participant), " at ", s.epoch) for s in p.states), ", "))
    isempty(p.parameters) || print(io, isempty(p.states) ? "" : "; ",
                                   join((string(nameof(typeof(q.variable.tag)), " of ", _participant_text(q.variable.model))
                                         for q in p.parameters), ", "))
    print(io, ")")
end
_participant_text(p) = hasproperty(p, :name) && !isempty(string(p.name)) ? string(p.name) : string(nameof(typeof(p)))

# The partial with respect to the measurement's bias, which every value carries one-for-one.
_bias_partial(m::AbstractMeasurement) = Partials(ParameterPartial(ModelVariable(m, Bias()), [1.0]))

# =============================================================================
# 3. The signal-model interface
# =============================================================================

"""
    observe(m, obs, source; signal = m.signal) -> (value, partials)
    observe(signal, m, obs, source) -> (value, partials)

The value measurement `m` computes for observation `obs`, with the participants read from
`source`, and its [`Partials`](@ref AstroSolve.Partials). `source` is anything
[`posvel`](@ref AstroSolve.posvel) reads: a `SpacecraftHistory` for a path with one spacecraft,
or a propagated trajectory. The epoch is `obs`'s, as its time tag says, and the observation carries
whatever else its kind needs, such as a Doppler's count interval.

The first form is the one to call. It takes the measurement's time bias, computing the value at the
tagged epoch moved by it, and computes under `signal`. The second is the signal model's: a signal
model from another package adds methods to it, and to [`window`](@ref AstroSolve.window), for the
measurements it computes. Its partials leave out the time bias, which is the value's rate.

# Example
```julia
m = TwoWayDoppler(SignalPath(dss14, sat, dss14); count_time = 60.0)
obs = Observation(TwoWayDoppler, t, NaN, "DSS-14", "Sat", "DSS-14"; count_time = 60.0)
value, partials = observe(m, obs, sat.history)
```
"""
function observe end

function observe(m::AbstractMeasurement, obs::AbstractObservation, source; signal::AbstractSignalModel = m.signal)
    δ = _time_bias(m)
    return observe(signal, m, δ == 0 ? obs : _with_epoch(obs, epoch(obs) + δ / 86400.0), source)
end

_time_bias(m::TwoWayRange) = m.time_bias
_time_bias(::AbstractMeasurement) = 0.0

# The observation at another epoch, everything else kept.
_with_epoch(obs::AbstractObservation, t) =
    typeof(obs)((f === :epoch ? t : getfield(obs, f) for f in fieldnames(typeof(obs)))...)

"""
    window(signal, m, obs) -> (before, after)

How many seconds before and after the epoch of observation `obs` measurement `m` under `signal`
reads its participants, so an estimator integrates far enough: half the count interval either way
for a Doppler, and for a light-time model the signal's travel too.
"""
function window end

"""
    elevations(signal, m, obs, source) -> Vector{Pair{GroundStation,Float64}}

The elevation, in degrees, at which each ground station on the path of observation `obs` of
measurement `m` sees its leg, as `station => elevation`, one entry for each leg a station ends: a
two-way path gives the station twice, for the uplink and the downlink. These are the angles
[`excluded`](@ref AstroSolve.excluded) tests against each station's `min_elevation`. A signal
model's geometry is written here once; a model with no stations, or a signal model with no method,
gives an empty vector.

Under the `Geometric` model each station looks at its neighbouring spacecraft at the epoch.
"""
function elevations end
elevations(::AbstractSignalModel, m, obs, source) = Pair{GroundStation,Float64}[]

"""
    excluded(signal, m, obs, source) -> Symbol

Whether observation `obs` of measurement `m` can be computed at all on `source`, before any
residual is looked at: `:none` when it can, otherwise the reason. `:elevation` is a station on the
path seeing its leg below its `min_elevation`; a model may give reasons of its own, such as a DSN
observation whose ramp table does not cover it.

The default tests the angles [`elevations`](@ref AstroSolve.elevations) gives against each
station's `min_elevation`, so a signal model writes its geometry once, in `elevations`, and a
measurement model adds a method here only for a reason of its own.
"""
function excluded end
excluded(signal::AbstractSignalModel, m, obs, source) = all_seen(elevations(signal, m, obs, source)) ? :none : :elevation

"""
    all_seen(elevations) -> Bool

Whether each station sees its leg at or above its minimum elevation, for the
`station => elevation` pairs [`elevations`](@ref AstroSolve.elevations) gives. A leg with no line
of sight is not seen.
"""
all_seen(els) = all(((gs, el),) -> !isnan(el) && el >= gs.min_elevation_deg, els)

"""
    ambiguity(signal, m, obs) -> Float64

The modulus of observation `obs`'s value, in its units, when measurement `m` under `signal`
computes it only to within a whole number of that modulus, as a sequential or modulo range does;
zero when the value is not ambiguous. [`observe`](@ref) then returns the value in any one lane,
and whoever compares it with the data chooses the lane. The default is zero; a measurement whose
value is ambiguous adds a method.
"""
ambiguity(::AbstractSignalModel, ::AbstractMeasurement, ::AbstractObservation) = 0.0

"""
    computes_timetag(signal, m, obs) -> Bool

Whether measurement `m` under `signal` computes an observation tagged the way `obs` is, by
[`timetag`](@ref AstroSolve.timetag) and [`integration_ref`](@ref AstroSolve.integration_ref).
Every model computes the default, an epoch at reception and a count centred on it; a model that
computes another tag adds a method.
"""
computes_timetag(::AbstractSignalModel, ::AbstractMeasurement, obs::AbstractObservation) =
    timetag(obs) === :receive && integration_ref(obs) === :middle

"""
    unapplied(signal, m, obs) -> Vector{String}

What observation `obs` carries that measurement `m` under `signal` leaves out of its computed
value, each described for an error: a signal delay ([`signal_delay`](@ref AstroSolve.signal_delay)),
a range modulus ([`range_modulus`](@ref AstroSolve.range_modulus)) or a correction the data has
not applied ([`value_correction`](@ref AstroSolve.value_correction)). Empty when the model
includes everything the observation carries. The default lists each one present; a model that
applies one adds a method.
"""
function unapplied(signal::AbstractSignalModel, m::AbstractMeasurement, obs::AbstractObservation)
    out = String[]
    signal_delay(obs) == 0 || push!(out, "a signal delay of $(signal_delay(obs)) s")
    range_modulus(obs) == 0 || ambiguity(signal, m, obs) > 0 ||
        push!(out, "a range modulus of $(range_modulus(obs)) $(units(obs))")
    value_correction(obs) == 0 || push!(out, "a correction not yet applied of $(value_correction(obs)) $(units(obs))")
    return out
end

"""
    count_interval(m, obs) -> Float64

The count interval, in seconds, that observation `obs` of measurement `m` integrates over: the
observation's own when it has one, else the measurement's, which is what a simulated observation
takes. Zero for a measurement that is not counted.
"""
count_interval(m::TwoWayDoppler, obs::TwoWayDopplerObservation) = isnan(obs.count_time) ? m.count_time : obs.count_time
count_interval(m::TwoWayDoppler, ::AbstractObservation) = m.count_time
count_interval(::AbstractMeasurement, ::AbstractObservation) = 0.0

# =============================================================================
# 4. The geometric signal model
# =============================================================================

# Geometric two-way range includes all three: the delay as the light time it adds, the correction
# by taking it out of the computed value, and the modulus as its ambiguity. Geometric two-way
# Doppler includes the correction and not a delay.
unapplied(::Geometric, ::TwoWayRange, ::AbstractObservation) = String[]
unapplied(::Geometric, ::TwoWayDoppler, obs::AbstractObservation) =
    signal_delay(obs) == 0 ? String[] : ["a signal delay of $(signal_delay(obs)) s"]

window(::Geometric, m::AbstractMeasurement, obs::AbstractObservation) = (half = count_interval(m, obs) / 2; (half, half))

ambiguity(::Geometric, ::TwoWayRange, obs::AbstractObservation) = range_modulus(obs)

# The measurement's value at t with every participant at t about one origin, bias included, and
# its partials with respect to each participant's state. The shift to a common origin does not
# depend on the states, so the partials are unchanged by it.
function _geometric(m::AbstractMeasurement, t, source)
    state_of, _ = path_states(m.path, t, source)
    value = predict(m, t, state_of)
    rows = predict_partials(m, t, state_of)
    states = [StatePartial(p, t, rows[i]) for (i, p) in enumerate(m.path.participants)]
    return value, Partials(states, ParameterPartial[])
end

function observe(::Geometric, m::AbstractMeasurement, obs::AbstractObservation, source)
    value, partials = _geometric(m, epoch(obs), source)
    return value, partials + _bias_partial(m)
end

# Two-way range with what the observation carries: the fixed delay along the path is light time the
# value includes; a correction the data has not applied is not in the value, which is the corrected
# one less it (CCSDS 503.0-B-2 §3.4.15).
function observe(::Geometric, m::TwoWayRange, obs::AbstractObservation, source)
    value, partials = _geometric(m, epoch(obs), source)
    value += 299792.458 * signal_delay(obs) - value_correction(obs)
    return value, partials + _bias_partial(m)
end

# Two-way Doppler, less a correction the data has not applied, as for range. Counted, it is the
# change of the range over the count divided by the count.
function observe(::Geometric, m::TwoWayDoppler, obs::AbstractObservation, source)
    t = epoch(obs)
    Tc = count_interval(m, obs)
    if Tc > 0
        half = Tc / 2 / 86400.0
        ρe, Pe = _geometric(TwoWayRange(m.path), t + half, source)
        ρs, Ps = _geometric(TwoWayRange(m.path), t + (-half), source)
        return (ρe - ρs) / Tc + m.bias - value_correction(obs), (Pe - Ps) / Tc + _bias_partial(m)
    end
    value, partials = _geometric(m, t, source)
    return value - value_correction(obs), partials + _bias_partial(m)
end

# Each station looks at its neighbouring spacecraft at the epoch, the spacecraft's position taken
# about the station's body.
function elevations(::Geometric, m::AbstractMeasurement, obs::AbstractObservation, source)
    t = epoch(obs)
    state_of, offset = path_states(m.path, t, source)
    parts = m.path.participants
    out = Pair{GroundStation,Float64}[]
    for (i, p) in enumerate(parts)
        p isa GroundStation || continue
        for j in (i - 1, i + 1)
            (1 <= j <= length(parts) && parts[j] isa Spacecraft) || continue
            push!(out, p => elevation(p, state_of(parts[j])[1:3] - offset(p.body), t))
        end
    end
    return out
end

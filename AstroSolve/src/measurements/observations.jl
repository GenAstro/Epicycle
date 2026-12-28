# Copyright (C) 2025 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

# Tracking observations: what a station or spacecraft recorded, one type per kind of tracking
# data, each paired with the measurement type that computes it. A reader makes them from a file
# and `simulate` from a measurement's defaults; an estimator pairs each with the measurement of
# its kind whose path its participants fit.

# =============================================================================
# 1. The observation contract
# =============================================================================

"""
    AbstractObservation

Supertype of tracking observations. Each kind of tracking data has an observation type and a
measurement type, paired by [`observation_type`](@ref).

# Notes
A concrete subtype has the fields `epoch::Time`, the time tag, `value`, the measured value in the
kind's units, and `participants::Vector{String}`, the names on the signal's path as the data gives
them, plus whatever else its kind's computation needs. The functions [`epoch`](@ref),
[`value`](@ref) and [`participants`](@ref) read those three. The epoch is the time the signal is
received at the last participant on its path unless the observation records otherwise, which
[`timetag`](@ref) and [`integration_ref`](@ref) report.

# Example
```julia
using AstroEpochs, AstroSolve
t = Time("2020-03-01T00:00:00.000", UTC(), ISOT())
Observation(TwoWayRange, t, 4030.6548, "DSS-14", "Sat", "DSS-14")
```
"""
abstract type AbstractObservation end

"""
    epoch(o::AbstractObservation) -> Time

The observation's time tag, in the time scale its data gives it.
"""
epoch(o::AbstractObservation) = o.epoch

"""
    value(o::AbstractObservation)

The observation's measured value, in its kind's units.
"""
value(o::AbstractObservation) = o.value

"""
    participants(o::AbstractObservation) -> Vector{String}

The names of the participants on the observation's signal path, in the signal's order, as the
data gives them. An empty name stands for one the data does not give.
"""
participants(o::AbstractObservation) = o.participants

"""
    timetag(o::AbstractObservation) -> Symbol

The event the observation's epoch marks: `:receive`, the signal's arrival at the last participant
on its path, or `:transmit`, its departure from the first. `:receive` unless the observation
records otherwise.
"""
timetag(o::AbstractObservation) = hasfield(typeof(o), :timetag) ? o.timetag : :receive

"""
    integration_ref(o::AbstractObservation) -> Symbol

Where in its count interval a counted observation's epoch falls: `:start`, `:middle` or `:end`.
`:middle` unless the observation records otherwise; an observation without a count reports
`:middle`.
"""
integration_ref(o::AbstractObservation) = hasfield(typeof(o), :integration_ref) ? o.integration_ref : :middle

"""
    signal_delay(o::AbstractObservation) -> Float64

The fixed delay, s, that the observation's value carries along its signal path: the time from
each transmitter's electronics to its transmit point and from each receiver's tracking point to
its electronics, summed over the legs, as a tracking file states it (CCSDS 503.0-B-2,
`TRANSMIT_DELAY_n` and `RECEIVE_DELAY_n`). A model that computes the observation includes it.
Zero unless the observation records one.
"""
signal_delay(o::AbstractObservation) = hasfield(typeof(o), :delay) ? o.delay : 0.0

"""
    range_modulus(o::AbstractObservation) -> Float64

The modulus of an ambiguous range observation, in the units of its value: the true value is the
observed one plus a whole number of moduli (CCSDS 503.0-B-2, `RANGE_MODULUS`). Zero, meaning
unambiguous, unless the observation records one.
"""
range_modulus(o::AbstractObservation) = hasfield(typeof(o), :modulus) ? o.modulus : 0.0

"""
    value_correction(o::AbstractObservation) -> Float64

A correction the data says should be added to the observation's value and has not been, in the
units of its value: the corrected value is `value(o) + value_correction(o)` (CCSDS 503.0-B-2,
`CORRECTION_RANGE` and `CORRECTION_DOPPLER` with `CORRECTIONS_APPLIED = NO`). The value keeps what
the file holds, and a model that computes the observation takes the correction out of its computed
value. Zero unless the observation records one.
"""
value_correction(o::AbstractObservation) = hasfield(typeof(o), :correction) ? o.correction : 0.0

function _check_corrections(kind, delay, modulus = 0.0, correction = 0.0)
    (isfinite(delay) && delay >= 0) || throw(ArgumentError(
        "$kind: delay is a time in seconds, zero or positive; got $delay"))
    (isfinite(modulus) && modulus >= 0) || throw(ArgumentError(
        "$kind: modulus is zero (unambiguous) or positive; got $modulus"))
    isfinite(correction) || throw(ArgumentError(
        "$kind: correction is a finite number in the units of the value; got $correction"))
    return nothing
end

const _TIMETAGS = (:receive, :transmit)
const _INTEGRATION_REFS = (:start, :middle, :end)

"""
    check_tags(kind, timetag, integration_ref = :middle)

Check an observation's time tag and integration reference, for the constructor of a new
observation type. `kind` names the type in the error.

Throws an `ArgumentError` unless `timetag` is `:receive` or `:transmit` and `integration_ref`
is `:start`, `:middle` or `:end`.
"""
function check_tags(kind, timetag, integration_ref = :middle)
    timetag in _TIMETAGS || throw(ArgumentError(
        "$kind: timetag is :receive or :transmit; got $(repr(timetag))"))
    integration_ref in _INTEGRATION_REFS || throw(ArgumentError(
        "$kind: integration_ref is :start, :middle or :end; got $(repr(integration_ref))"))
    return nothing
end

"""
    observation_type(M) -> Type{<:AbstractObservation}
    observation_type(m::AbstractMeasurement) -> Type{<:AbstractObservation}

The observation type a measurement type computes: `TwoWayRangeObservation` for
[`TwoWayRange`](@ref). A new kind of tracking data defines this method for its measurement type.

# Returns
The observation type. Throws `ArgumentError` for a measurement type that defines none.

# Example
```julia
using AstroSolve
observation_type(TwoWayDoppler)
```
"""
observation_type(m::AbstractMeasurement) = observation_type(typeof(m))
observation_type(M::Type) = throw(ArgumentError(
    "$(nameof(M)) has no observation type; a kind of tracking data defines observation_type(::Type{<:$(nameof(M))})"))

"""
    measurement_type(O) -> Type{<:AbstractMeasurement}
    measurement_type(obs::AbstractObservation) -> Type{<:AbstractMeasurement}

The measurement type that computes observation type `O`, the inverse of
[`observation_type`](@ref): `TwoWayRange` for `TwoWayRangeObservation`. It is how a set of
measurements is built from records, one model for each kind and link the records hold. A new kind
of tracking data defines this method beside its `observation_type`; `nothing` for a record no
measurement computes.

# Example
```julia
using AstroSolve
measurement_type(TwoWayRangeObservation)
```
"""
measurement_type(obs::AbstractObservation) = measurement_type(typeof(obs))
measurement_type(::Type) = nothing

"""
    Observation(Kind, epoch, value, names...; kwargs...)
    Observation(Kind, epoch, value, names::AbstractVector; kwargs...)

An observation of the kind `Kind`, a measurement type such as [`TwoWayRange`](@ref): the epoch,
the value in the kind's units, and the participants' names in the signal's order. Keywords are
the kind's own data, such as `count_time` for a Doppler.

# Notes
The epoch is the time the signal is received at the last participant unless a keyword such as
`timetag` says otherwise; the kind's observation type lists its keywords. A name left empty, `""`,
matches any participant when the observation is paired with a measurement.

# Returns
An observation of the kind's observation type, such as `TwoWayDopplerObservation`. Throws
`ArgumentError` for a keyword value the kind refuses, such as a negative count interval.

# Example
```julia
using AstroEpochs, AstroSolve
t = Time("2020-03-01T00:00:00.000", UTC(), ISOT())
Observation(TwoWayDoppler, t, 1.2083e-3, "DSS-14", "Sat", "DSS-14"; count_time = 60.0)
```
"""
function Observation(K::Type{<:AbstractMeasurement}, epoch::AstroEpochs.Time, value, names::AbstractVector{<:AbstractString}; kwargs...)
    O = observation_type(K)
    args = (epoch, value, String.(names))
    if !hasmethod(O, typeof(args), Tuple(keys(kwargs)))
        accepted = unique(reduce(vcat, (Base.kwarg_decl(m) for m in methods(O, typeof(args))); init = Symbol[]))
        throw(ArgumentError("Observation: a $(nameof(K)) observation takes the keywords " *
                            join(accepted, ", ") * "; got " * join(keys(kwargs), ", ")))
    end
    return O(args...; kwargs...)
end
Observation(K::Type{<:AbstractMeasurement}, epoch::AstroEpochs.Time, value, names::AbstractString...; kwargs...) =
    Observation(K, epoch, value, collect(String, names); kwargs...)

"""
    observation(m::AbstractMeasurement, epoch, value = NaN) -> AbstractObservation

The observation of measurement `m` at `epoch` that `AstroSolve.simulate` makes, every detail taken
from the measurement: the participants of its path, a receive tag, and its own settings, such as
a Doppler's count interval. A new kind of tracking data defines this method for its measurement
type.
"""
observation(m::AbstractMeasurement, epoch, value = NaN) = throw(ArgumentError(
    "$(nameof(typeof(m))) cannot make an observation from its own settings; observations of it come from tracking files"))

"""
    units(o::AbstractObservation) -> String

The units of the observation's value, for printing.
"""
units(::AbstractObservation) = ""

# The kind an observation is of, by its measurement type's name: TwoWayRangeObservation is a
# TwoWayRange observation.
_kind_name(o::AbstractObservation) = replace(string(nameof(typeof(o))), r"Observation$" => "")

"""
    details_text(o::AbstractObservation) -> String

What an observation adds to its printed line beyond its epoch, value and path, such as a
Doppler's count interval. Empty by default; a new observation type with more to show adds a
method.
"""
details_text(::AbstractObservation) = ""

function _correction_text(o::AbstractObservation)
    parts = String[]
    signal_delay(o) == 0 || push!(parts, "delay $(signal_delay(o)) s")
    range_modulus(o) == 0 || push!(parts, "modulus $(range_modulus(o)) $(units(o))")
    value_correction(o) == 0 || push!(parts, "correction $(value_correction(o)) $(units(o)) not applied")
    return join(parts, ", ")
end

function _tag_text(o::AbstractObservation)
    parts = String[]
    timetag(o) === :transmit && push!(parts, "tagged at transmission")
    integration_ref(o) === :middle || push!(parts, "tagged at the count's $(integration_ref(o))")
    return join(parts, ", ")
end

function Base.show(io::IO, o::AbstractObservation)
    t = epoch(o)
    u = units(o)
    print(io, _kind_name(o), " observation at ", t.isot, " ", string(nameof(typeof(t.scale))), ": ", value(o),
          isempty(u) ? "" : " " * u)
    isempty(participants(o)) || print(io, ", ", join((isempty(p) ? "?" : p for p in participants(o)), " → "))
    d = details_text(o)
    isempty(d) || print(io, ", ", d)
    tags = _tag_text(o)
    isempty(tags) || print(io, ", ", tags)
    corrections = _correction_text(o)
    isempty(corrections) || print(io, ", ", corrections)
end

# =============================================================================
# 2. Two-way range and Doppler
# =============================================================================

"""
    TwoWayRangeObservation(epoch, value, participants; timetag = :receive, delay = 0.0, modulus = 0.0,
                           correction = 0.0)

An observation of [`TwoWayRange`](@ref): the distance from the transmitting station to the
spacecraft and back to the receiving station, in km. Made with
`Observation(TwoWayRange, epoch, value, names...)`.

# Fields
- `epoch::Time`: the time the signal is received, or with `timetag = :transmit` the time it is
  sent.
- `value::Float64`: the round-trip range, km.
- `participants::Vector{String}`: the names on the path in the signal's order.
- `timetag::Symbol`: `:receive` or `:transmit`, as the data tags it.
- `delay::Float64`: the fixed delay along the path the value carries, s; see [`signal_delay`](@ref).
- `modulus::Float64`: the range ambiguity, km, or zero for unambiguous range; see
  [`range_modulus`](@ref).
- `correction::Float64`: a correction to add to the value that the data has not applied, km; see
  [`value_correction`](@ref).

# Example
```julia
using AstroEpochs, AstroSolve
t = Time("2020-03-01T00:00:00.000", UTC(), ISOT())
Observation(TwoWayRange, t, 4030.6548, "DSS-14", "Sat", "DSS-14"; delay = 1.2e-6)
```
"""
struct TwoWayRangeObservation <: AbstractObservation
    epoch::AstroEpochs.Time
    value::Float64
    participants::Vector{String}
    timetag::Symbol
    delay::Float64
    modulus::Float64
    correction::Float64
end
function TwoWayRangeObservation(epoch::AstroEpochs.Time, value::Real, participants::AbstractVector{<:AbstractString};
                                timetag::Symbol = :receive, delay::Real = 0.0, modulus::Real = 0.0,
                                correction::Real = 0.0)
    check_tags("TwoWayRangeObservation", timetag)
    _check_corrections("TwoWayRangeObservation", delay, modulus, correction)
    return TwoWayRangeObservation(epoch, Float64(value), String.(participants), timetag, Float64(delay), Float64(modulus),
                                  Float64(correction))
end

observation_type(::Type{<:TwoWayRange}) = TwoWayRangeObservation
measurement_type(::Type{TwoWayRangeObservation}) = TwoWayRange
units(::TwoWayRangeObservation) = "km"
observation(m::TwoWayRange, epoch, value = NaN) = TwoWayRangeObservation(epoch, value, collect(String, m.path.names))

"""
    TwoWayDopplerObservation(epoch, value, participants; count_time = NaN, timetag = :receive,
                             integration_ref = :middle, delay = 0.0, correction = 0.0)

An observation of [`TwoWayDoppler`](@ref): the two-way range rate averaged over a count interval,
in km/s, positive when the range is increasing. Made with
`Observation(TwoWayDoppler, epoch, value, names...; count_time)`.

# Fields
- `epoch::Time`: the middle of the count at the receiving station, unless `timetag` and
  `integration_ref` say otherwise.
- `value::Float64`: the range rate, km/s.
- `participants::Vector{String}`: the names on the path in the signal's order.
- `count_time::Float64`: the count interval, s, or `NaN` when the data does not give one, in
  which case the measurement's own is used.
- `timetag::Symbol`: `:receive` or `:transmit`, as the data tags it.
- `integration_ref::Symbol`: `:start`, `:middle` or `:end` of the count, as the data tags it.
- `delay::Float64`: the fixed delay along the path, s; see [`signal_delay`](@ref).
- `correction::Float64`: a correction to add to the value that the data has not applied, km/s;
  see [`value_correction`](@ref).

# Example
```julia
using AstroEpochs, AstroSolve
t = Time("2020-03-01T00:00:00.000", UTC(), ISOT())
Observation(TwoWayDoppler, t, 1.2083e-3, "DSS-14", "Sat", "DSS-14"; count_time = 60.0, integration_ref = :end)
```
"""
struct TwoWayDopplerObservation <: AbstractObservation
    epoch::AstroEpochs.Time
    value::Float64
    participants::Vector{String}
    count_time::Float64
    timetag::Symbol
    integration_ref::Symbol
    delay::Float64
    correction::Float64
end
function TwoWayDopplerObservation(epoch::AstroEpochs.Time, value::Real, participants::AbstractVector{<:AbstractString};
                                  count_time::Real = NaN, timetag::Symbol = :receive, integration_ref::Symbol = :middle,
                                  delay::Real = 0.0, correction::Real = 0.0)
    check_tags("TwoWayDopplerObservation", timetag, integration_ref)
    _check_corrections("TwoWayDopplerObservation", delay, 0.0, correction)
    (isnan(count_time) || (isfinite(count_time) && count_time >= 0)) || throw(ArgumentError(
        "TwoWayDopplerObservation: count_time is a finite interval in seconds and cannot be negative; got $count_time"))
    return TwoWayDopplerObservation(epoch, Float64(value), String.(participants), Float64(count_time), timetag, integration_ref,
                                    Float64(delay), Float64(correction))
end

observation_type(::Type{<:TwoWayDoppler}) = TwoWayDopplerObservation
measurement_type(::Type{TwoWayDopplerObservation}) = TwoWayDoppler
units(::TwoWayDopplerObservation) = "km/s"
details_text(o::TwoWayDopplerObservation) = isnan(o.count_time) ? "" : "count $(o.count_time) s"
observation(m::TwoWayDoppler, epoch, value = NaN) =
    TwoWayDopplerObservation(epoch, value, collect(String, m.path.names); count_time = m.count_time)

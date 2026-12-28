# Copyright (C) 2025 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

# The measurement types, the signal model that says how one is computed, the geometric two-way range
# and Doppler, and their bias and time-bias quantities.
# =============================================================================
# 3. Measurement types
# =============================================================================

"""
    AbstractMeasurement

Supertype of tracking measurement models.

# Notes
A concrete subtype carries its `SignalPath`, its noise model, its bias, and any
measurement-specific parameters, and implements [`predict`](@ref) and
[`predict_partials`](@ref). Subtypes are mutable, since the bias is an estimable parameter.

# Example
```julia
using AstroSolve
station = (name = "DSS-14",)
sat = (name = "Sat",)
path = SignalPath(station, sat, station)
tracking = AbstractMeasurement[
    TwoWayRange(path; noise = MeasurementNoise(15.0e-3)),
    TwoWayDoppler(path; noise = MeasurementNoise(2.0e-5))]
```
"""
abstract type AbstractMeasurement end

"""
    AbstractSignalModel

How a measurement's value follows from its participants' motion: the `signal` slot of a
measurement. The public model is [`Geometric`](@ref). Another model subtypes this and adds the
methods the estimators call, `AstroSolve.observe` for a measurement's value and row of partials on
a trajectory and `AstroSolve.window` for how far around the receive epoch it reads.
"""
abstract type AbstractSignalModel end

"""
    Geometric()

The signal model with every participant taken at the receive epoch: the range is the sum of the
legs' distances and the Doppler the range rate, or with a count interval the change of the range
over the count divided by the count. No light time, no atmosphere, no relativity. It is the
default of every measurement.
"""
struct Geometric <: AbstractSignalModel end

"""
    TwoWayRange(path::SignalPath; noise = MeasurementNoise(0.0), bias = 0.0, time_bias = 0.0,
                signal = Geometric())

Two-way range measurement model, in kilometres.

# Fields
- `path::P`: Signal path, `P <: SignalPath`.
- `noise::AbstractMeasurementNoise`: the noise model; a set of measurements can change it after
  the model is built, `MeasurementNoise` for one sigma or `SunAngleNoise`.
- `bias::Float64`: Constant measurement bias in km, added to the predicted value. An
  estimable parameter; see [`bias`](@ref).
- `time_bias::Float64`: the station's time-tag bias in seconds: an observation tagged `t` was taken at
  `t + time_bias`, so the value is predicted there. Ranging equipment often tags its measurements
  a few milliseconds off, which shows as a residual proportional to the range rate. An estimable
  parameter; see [`time_bias`](@ref).
- `signal::AbstractSignalModel`: how the value follows from the participants' motion; see
  [`Geometric`](@ref).

# Notes
With the `Geometric` signal the predicted value is the sum of the geometric distance of every leg
of `path`, plus the bias. A one-way path is not doubled; the two-way path is
`SignalPath(station, spacecraft, station)`. Noise is specified as a standard deviation in
kilometres.

Its observations are [`TwoWayRangeObservation`](@ref)s, the round-trip range in km, tagged at the
time the signal is received at the last participant. `Geometric` computes only that tag; an
observation tagged at transmission is refused when the problem is built. `Geometric` includes
everything the observation can carry: a fixed path delay, added as the distance light travels in
it; a range modulus, by computing the value in the ambiguity interval nearest the observed one; and
a correction the data has not applied, taken out of the computed value.

# Example
```julia
using AstroSolve
station = (name = "DSS-14",)
sat = (name = "Sat",)
TwoWayRange(SignalPath(station, sat, station); noise = MeasurementNoise(15.0e-3))
```
"""
mutable struct TwoWayRange{P<:SignalPath} <: AbstractMeasurement
    path::P
    noise::AbstractMeasurementNoise
    bias::Float64
    time_bias::Float64
    signal::AbstractSignalModel
end
TwoWayRange(path::SignalPath;
            noise::AbstractMeasurementNoise = MeasurementNoise(0.0), bias::Real = 0.0, time_bias::Real = 0.0,
            signal::AbstractSignalModel = Geometric()) =
    TwoWayRange{typeof(path)}(path, noise, _finite(bias, "TwoWayRange: bias"),
                              _finite(time_bias, "TwoWayRange: time_bias"), signal)

# A model parameter as stored: a finite Float64, or an ArgumentError naming it.
function _finite(x::Real, what::AbstractString)
    isfinite(x) || throw(ArgumentError("$what must be finite; got $x"))
    return Float64(x)
end

"""
    TwoWayDoppler(path::SignalPath; noise = MeasurementNoise(0.0), bias = 0.0, count_time = 0.0,
                  signal = Geometric())

Two-way Doppler measurement model, expressed as range rate in kilometres per second.

# Fields
- `path::P`: Signal path, `P <: SignalPath`.
- `noise::AbstractMeasurementNoise`: the noise model; a set of measurements can change it after
  the model is built, `MeasurementNoise` for one sigma or `SunAngleNoise`.
- `bias::Float64`: Constant measurement bias in km/s, added to the predicted value. An
  estimable parameter; see [`bias`](@ref).
- `count_time::Float64`: the count interval in seconds, centred on the receive epoch, that
  `AstroSolve.simulate` gives the observations it makes. Zero means an instantaneous range rate. An observation
  read from a tracking file carries its own interval, which is the one a fit uses.
- `signal::AbstractSignalModel`: how the value follows from the participants' motion; see
  [`Geometric`](@ref).

# Notes
With the `Geometric` signal the predicted value is the sum of the range rate of every leg of `path`,
plus the bias; with a count interval, the change of the path's range over the count divided by
the count. For `SignalPath(station, spacecraft, station)` this is twice the one-way range rate of
the spacecraft relative to the station. Noise is specified as a standard deviation in kilometres
per second.

Its observations are [`TwoWayDopplerObservation`](@ref)s, the range rate in km/s, positive when
the range is increasing, tagged at the middle of the count at the time the signal is received.
`Geometric` computes only that tag; an observation tagged at transmission, or at the start or end
of its count, is refused when the problem is built. `Geometric` takes a correction the data has not
applied out of its computed value, and refuses an observation that carries a path delay.

# Example
```julia
using AstroSolve
station = (name = "DSS-14",)
sat = (name = "Sat",)
TwoWayDoppler(SignalPath(station, sat, station); noise = MeasurementNoise(2.0e-5), count_time = 60.0)
```
"""
mutable struct TwoWayDoppler{P<:SignalPath} <: AbstractMeasurement
    path::P
    noise::AbstractMeasurementNoise
    bias::Float64
    count_time::Float64
    signal::AbstractSignalModel
end
function TwoWayDoppler(path::SignalPath;
                       noise::AbstractMeasurementNoise = MeasurementNoise(0.0), bias::Real = 0.0,
                       count_time::Real = 0.0, signal::AbstractSignalModel = Geometric())
    count_time >= 0 || throw(ArgumentError("TwoWayDoppler: count_time is an interval in seconds and cannot be negative; got $count_time"))
    return TwoWayDoppler{typeof(path)}(path, noise, _finite(bias, "TwoWayDoppler: bias"),
                                       _finite(count_time, "TwoWayDoppler: count_time"), signal)
end

# What a measurement is, read back: its path, its noise and its signal model, so the model in use is
# never a surprise. A path prints as its participants' names in order.
"""
    path_text(p::SignalPath) -> String

The path as its participants' names in order, `"DSS-14 → Sat → DSS-14"`, for a measurement's
printed form.
"""
path_text(p::SignalPath) = join(p.names, " → ")
Base.show(io::IO, p::SignalPath) = print(io, "SignalPath(", path_text(p), ")")
function Base.show(io::IO, m::TwoWayRange)
    print(io, "TwoWayRange(", path_text(m.path), "; noise = ", m.noise)
    m.bias == 0 || print(io, ", bias = ", m.bias)
    m.time_bias == 0 || print(io, ", time_bias = ", m.time_bias)
    print(io, ", signal = ", m.signal, ")")
end
function Base.show(io::IO, m::TwoWayDoppler)
    print(io, "TwoWayDoppler(", path_text(m.path), "; noise = ", m.noise)
    m.bias == 0 || print(io, ", bias = ", m.bias)
    m.count_time == 0 || print(io, ", count_time = ", m.count_time)
    print(io, ", signal = ", m.signal, ")")
end

# =============================================================================
# 4. Bias as an estimable quantity
# =============================================================================

"""
    bias(m::AbstractMeasurement) -> Float64

Constant bias of the measurement model, in the measurement's units.

# Notes
A settable quantity: `bias!(m; to = value)` writes it, and the tag [`Bias`](@ref) identifies
it to an estimator. The default method reads the measurement's `bias` field.

# Example
```jldoctest
using AstroSolve
m = TwoWayRange(SignalPath("DSS-14", "Sat", "DSS-14"); bias = 0.002)
bias(m)

# output
0.002
```
"""
bias(m::AbstractMeasurement) = m.bias

"""
    bias!(m::AbstractMeasurement; to)

Set the constant bias of the measurement model to `to`, in the measurement's units.

# Returns
The measurement.
"""
bias!(m::AbstractMeasurement; to::Real) = (m.bias = _finite(to, "bias!: the bias"); m)

label(::typeof(bias)) = "Measurement bias"
set_quantity!(m::AbstractMeasurement, ::typeof(bias); to) = bias!(m; to = to)

"""
    Bias <: AbstractParamTag

Tag identifying the constant bias of a measurement model. `tag(bias)` returns it.

# Example
```jldoctest
Bias() isa Bias

# output
true
```
"""
struct Bias <: AbstractParamTag end
tag(::typeof(bias)) = Bias()
get_field(m::AbstractMeasurement, ::Bias) = m.bias
set_field!(m::AbstractMeasurement, ::Bias, v) = bias!(m; to = v)

"""
    time_bias(m::TwoWayRange) -> Float64

The time-tag bias of the measurement model, in seconds: a record tagged `t` was taken at
`t + time_bias`.

# Notes
A settable quantity: `time_bias!(m; to = value)` writes it, and the tag [`TimeBias`](@ref)
identifies it to an estimator, which predicts the record at the shifted epoch and takes the
partial as the range rate there. Only a range carries one; a Doppler, being a difference of
ranges over its count, does not see a shift of its tag at this level.

# Example
```jldoctest
using AstroSolve
m = TwoWayRange(SignalPath("WS1S", "LRO", "WS1S"); time_bias = 3.0e-3)
time_bias(m)

# output
0.003
```
"""
time_bias(m::TwoWayRange) = m.time_bias

"""
    time_bias!(m::TwoWayRange; to)

Set the time-tag bias of the measurement model to `to` seconds.

# Returns
The measurement.
"""
time_bias!(m::TwoWayRange; to::Real) = (m.time_bias = _finite(to, "time_bias!: the time bias"); m)

label(::typeof(time_bias)) = "Time bias"
set_quantity!(m::TwoWayRange, ::typeof(time_bias); to) = time_bias!(m; to = to)

"""
    TimeBias <: AbstractParamTag

Tag identifying the time-tag bias of a range measurement model. `tag(time_bias)` returns it.

# Example
```jldoctest
TimeBias() isa TimeBias

# output
true
```
"""
struct TimeBias <: AbstractParamTag end
tag(::typeof(time_bias)) = TimeBias()
get_field(m::TwoWayRange, ::TimeBias) = m.time_bias
set_field!(m::TwoWayRange, ::TimeBias, v) = time_bias!(m; to = v)

# =============================================================================
# 5. Observation models
# =============================================================================

"""
    predict(m::AbstractMeasurement, t, posvel) -> Real

Predicted value of measurement `m` at epoch `t` from the participants' states.

# Arguments
- `m`: The measurement model.
- `t`: The epoch of the measurement.
- `posvel`: A function mapping a participant of `m.path` to its position and velocity at
  `t`, as a 6-vector `[x, y, z, vx, vy, vz]` in km and km/s. All participants must be
  expressed in the same inertial axes. For a `GroundStation`, `vcat(get_state(gs, t)...)`.

# Returns
The predicted measurement in the model's units, including the model's bias. The numeric
type follows the states, so a dual-number state yields a dual-number prediction.

# Example
```jldoctest
using AstroSolve
a = (name = "A",); b = (name = "B",)
states = Dict(a => [0.0, 0.0, 0.0, 0.0, 0.0, 0.0], b => [3.0, 4.0, 0.0, 0.0, 0.0, 0.0])
predict(TwoWayRange(SignalPath(a, b, a)), nothing, p -> states[p])

# output
10.0
```
"""
function predict(m::TwoWayRange, t, posvel)
    path = m.path
    n = length(path)
    n >= 2 || throw(ArgumentError(
        "predict: range requires a path with at least two participants; got $(n)"))
    r_prev = _position(posvel(path[1]))
    total  = zero(eltype(r_prev))
    for i in 2:n
        r_next = _position(posvel(path[i]))
        total += norm(r_next - r_prev)
        r_prev = r_next
    end
    return total + m.bias
end

function predict(m::TwoWayDoppler, t, posvel)
    path = m.path
    n = length(path)
    n >= 2 || throw(ArgumentError(
        "predict: Doppler requires a path with at least two participants; got $(n)"))
    x_prev = posvel(path[1])
    r_prev, v_prev = _position(x_prev), _velocity(x_prev)
    total = zero(eltype(r_prev))
    for i in 2:n
        x_next = posvel(path[i])
        r_next, v_next = _position(x_next), _velocity(x_next)
        Δr = r_next - r_prev
        Δv = v_next - v_prev
        total += dot(Δr, Δv) / norm(Δr)
        r_prev, v_prev = r_next, v_next
    end
    return total + m.bias
end

"""
    predict_partials(m::AbstractMeasurement, t, posvel) -> Vector{SVector{6}}

Partial derivatives of the predicted measurement with respect to each participant's position
and velocity.

# Arguments
As for [`predict`](@ref).

# Returns
A vector with one element per participant of `m.path`, in path order. Element `i` is the
6-vector of partial derivatives of the prediction with respect to `[x, y, z, vx, vy, vz]` of
participant `i`. A participant that appears more than once in the path has a separate
element at each position; the partial with respect to that participant's state is the sum.

# Notes
The partial with respect to the bias is 1 and is not returned.

# Example
```jldoctest
using AstroSolve
a = (name = "A",); b = (name = "B",)
states = Dict(a => [0.0, 0.0, 0.0, 0.0, 0.0, 0.0], b => [3.0, 4.0, 0.0, 0.0, 0.0, 0.0])
H = predict_partials(TwoWayRange(SignalPath(a, b, a)), nothing, p -> states[p])
H[2]

# output
6-element StaticArraysCore.SVector{6, Float64} with indices SOneTo(6):
 1.2
 1.6
 0.0
 0.0
 0.0
 0.0
```
"""
function predict_partials(m::TwoWayRange, t, posvel)
    path = m.path
    n = length(path)
    n >= 2 || throw(ArgumentError(
        "predict_partials: range requires a path with at least two participants; got $(n)"))
    states = [posvel(p) for p in path]
    T = float(promote_type(map(eltype, states)...))
    H = [zero(SVector{6,T}) for _ in 1:n]
    for i in 2:n
        Δr = _position(states[i]) - _position(states[i-1])
        u  = Δr / norm(Δr)
        du = SVector{6,T}(u[1], u[2], u[3], 0, 0, 0)
        H[i]   += du
        H[i-1] -= du
    end
    return H
end

function predict_partials(m::TwoWayDoppler, t, posvel)
    path = m.path
    n = length(path)
    n >= 2 || throw(ArgumentError(
        "predict_partials: Doppler requires a path with at least two participants; got $(n)"))
    states = [posvel(p) for p in path]
    T = float(promote_type(map(eltype, states)...))
    H = [zero(SVector{6,T}) for _ in 1:n]
    for i in 2:n
        Δr = _position(states[i]) - _position(states[i-1])
        Δv = _velocity(states[i]) - _velocity(states[i-1])
        ρ  = norm(Δr)
        ρ̇  = dot(Δr, Δv) / ρ
        # ∂ρ̇/∂r = (Δv − ρ̇ Δr/ρ)/ρ,  ∂ρ̇/∂v = Δr/ρ, for the receiving end of the leg; the
        # transmitting end carries the opposite sign.
        dr = (Δv - (ρ̇ / ρ) * Δr) / ρ
        dv = Δr / ρ
        d  = SVector{6,T}(dr[1], dr[2], dr[3], dv[1], dv[2], dv[3])
        H[i]   += d
        H[i-1] -= d
    end
    return H
end

_position(x) = SVector{3}(x[1], x[2], x[3])
_velocity(x) = SVector{3}(x[4], x[5], x[6])

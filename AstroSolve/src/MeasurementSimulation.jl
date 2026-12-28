# Copyright (C) 2025 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

# Simulated tracking data.
#
# An estimator needs observations, and the observations a test, a study or a documentation page
# needs are the ones a known trajectory would have produced. `simulate` integrates the problem's
# spacecraft through its events exactly as the estimator does, evaluates every measurement whose
# participants can see each other at each requested epoch, and makes an observation of each with a
# draw from its noise added. Its observations are what the estimators and `write_records` read.


"""
    simulate(measurements, propagator; span, dt, noise = true, seed = nothing)
    simulate(measurements, propagator; at, noise = true, seed = nothing)
    simulate(problem::ODProblem; span, dt | at, noise = true, seed = nothing)

Tracking data a known trajectory would have produced.

`measurements` are the models to observe, a set from [`measurements`](@ref) or models built by
hand, and the spacecraft on their paths carries the truth state at its epoch. `propagator` flies it.
A problem is the general case: several spacecraft, each with its own propagator, and the events,
the burns that truly happened. At each epoch every measurement whose participants can see each
other is evaluated and observed with a draw from its noise added. The spacecraft are not moved.

# Arguments
- `span = (start, stop)` with `dt`: epochs from `start` every `dt` seconds, the last at or before
  `stop`.
- `at`: the epochs to observe, ascending, for a schedule that is not evenly spaced.
- `noise`: `false` keeps the computed value, with no draw added.
- `seed`: an integer seeds the draws, so a run repeats. Omitted, the global generator is used.

Measurements taken at different rates, in scheduled passes or at given epochs are separate calls,
whose records are joined: `[doppler; range]`.

# Notes
A measurement is skipped, rather than observed, when a leg of its path is out of sight: a
`GroundStation` applies its `min_elevation` cutoff to the spacecraft it sees, a spacecraft about
another body than the station's is hidden when the line to it passes inside that body, and a leg
between two spacecraft is blocked when the straight line between them passes inside the central
body. A pass
therefore yields fewer observations than epochs asked for, and an arc that is never in view yields none.

An observation takes every detail from its measurement: the names of its whole path, an epoch at
reception, and the measurement's own settings, such as a Doppler's count interval. Epochs are in
the first spacecraft's time scale.

Truth and estimate stay separate. Simulate from the truth, then fit with a set built from the
records and another spacecraft, `Spacecraft(truth; state = ...)`; fitting with the truth's own
models fits data to itself.

# Returns
A vector of observations, of the type each measurement computes, in time order. Pass it to
[`measurements`](@ref) to fit it, or to [`write_records`](@ref) to write a tracking data file.

Throws `ArgumentError` when there is no measurement, when neither or both of `span` and `at` are
given, when `dt` is not positive or `stop` is before `start`, when `at` is empty or not ascending,
when the first epoch is before the spacecraft's, when the measurements' paths hold more than one
spacecraft for one propagator, or when a measurement cannot make an observation from its own
settings, as the DSN's kinds cannot.

# Example
```julia
simulated = measurements([TwoWayRange, TwoWayDoppler], truth, stations)
simulated[TwoWayRange].sigma = 0.005                  # km
simulated[TwoWayDoppler].sigma = 1e-6                 # km/s
records = simulate(simulated, propagator; span = (epoch, epoch + 2), dt = 10.0, seed = 1)   # s
```
"""
function simulate(measurements::AbstractVector, propagator::OrbitPropagator; kwargs...)
    craft = unique(p for m in measurements for p in m.path.participants if p isa Spacecraft)
    isempty(measurements) && throw(ArgumentError("simulate: at least one measurement is required; got none."))
    length(craft) == 1 || throw(ArgumentError(
        "simulate: the measurements' paths hold $(length(craft)) spacecraft, " * join(_od_name.(craft), ", ") *
        ", and one propagator flies one; give an ODProblem(propagators = [sc => propagator, ...]) instead"))
    return simulate(ODProblem(spacecraft = only(craft), propagator = propagator, measurements = collect(measurements)); kwargs...)
end

function simulate(problem::ODProblem; span = nothing, dt = nothing, at = nothing, kwargs...)
    epoch = first(problem.spacecraft).time
    (span === nothing) == (at === nothing) && throw(ArgumentError(
        "simulate: give span = (start, stop) with dt, or at = [epochs]; got " *
        (span === nothing ? "neither" : "both")))
    if at !== nothing
        dt === nothing || throw(ArgumentError("simulate: dt goes with span; at gives the epochs themselves"))
        isempty(at) && throw(ArgumentError("simulate: at least one observation epoch is required; got none."))
        return _simulate(problem, _ascending([_seconds_between(epoch, t) for t in at]); kwargs...)
    end
    dt === nothing && throw(ArgumentError("simulate: span needs dt, the spacing of the epochs in seconds"))
    dt > 0 || throw(ArgumentError("simulate: dt must be a positive number of seconds; got $(dt)."))
    start, stop = span
    seconds = _seconds_between(start, stop)
    seconds >= 0 || throw(ArgumentError(
        "simulate: stop is $(-seconds) s before start; the epochs run forward from start."))
    # Each epoch is start plus a whole number of steps, so rounding does not build up along a long
    # arc. The last is the one at or before stop, within a nanosecond.
    n = floor(Int, (seconds + 1e-9) / dt)
    s0 = _seconds_between(epoch, start)
    return _simulate(problem, _ascending([s0 + k * dt for k in 0:n]); kwargs...)
end

# The observations at `offsets`, seconds past the spacecraft's epoch.
function _simulate(problem::ODProblem, offsets::Vector{Float64}; noise::Bool = true, seed = nothing)
    isempty(problem.measurements) && throw(ArgumentError(
        "simulate: at least one measurement is required; got none."))
    epoch = first(problem.spacecraft).time
    rng = seed === nothing ? Random.default_rng() : Random.Xoshiro(seed)

    layout = TrajectoryLayout(problem; varied = false)
    # The arc, plus what the rows read before the first epoch and after the last.
    first_t, last_t = _simulate_epoch(epoch, offsets[1]), _simulate_epoch(epoch, offsets[end])
    before = maximum(window(_od_signal(problem, m), m, observation(m, first_t))[1] for m in problem.measurements) + _OD_SPAN_MARGIN
    after  = maximum(window(_od_signal(problem, m), m, observation(m, last_t))[2] for m in problem.measurements) + _OD_SPAN_MARGIN
    start = _od_order(first_t) - before / 86400.0 < _od_order(epoch) ? first_t + (-before / 86400.0) : epoch
    td = TrajectoryData(layout, (start, last_t + after / 86400.0); initial_time = epoch)
    observations = AbstractObservation[]
    for dt in offsets
        t = _simulate_epoch(epoch, dt)
        for m in problem.measurements
            state_of, offset = path_states(m.path, t, td)
            _simulate_visible(m.path.participants, state_of, offset, t, layout) || continue
            obs = observation(m, t)
            value = _od_observe(td, m, obs, _od_signal(problem, m))[1]
            noise && (value += m.noise isa SunAngleNoise ?
                      draw(m.noise, rng, _od_sun_angle(layout, m, t, posvel(td, first(p for p in m.path.participants if p isa Spacecraft), t))) :
                      draw(m.noise, rng))
            push!(observations, _od_with(obs, :value, value))
        end
    end
    return observations
end

# Every leg of the path is in sight: a station sees the spacecraft above its cutoff, and two
# spacecraft see each other past the central body. `posvel` gives every participant about one
# origin and `offset(body)` a body's position from it, so each check is made about its own body.
function _simulate_visible(participants, posvel, offset, t, layout)
    for k in 1:length(participants) - 1
        a, b = participants[k], participants[k + 1]
        if a isa GroundStation || b isa GroundStation
            gs, other = a isa GroundStation ? (a, b) : (b, a)
            other isa GroundStation && continue
            is_visible(gs, posvel(other)[1:3] - offset(gs.body), t) || return false
            # A spacecraft about another body, a lunar orbiter seen from the Earth, is hidden behind it.
            body = other isa Spacecraft ? _simulate_center(layout, other) : nothing
            if body !== nothing && body !== gs.body
                o = offset(body)
                _clear_of_body(posvel(gs)[1:3] - o, posvel(other)[1:3] - o, body) || return false
            end
        elseif a isa Spacecraft && b isa Spacecraft
            body = _simulate_center(layout, a)
            o = body === nothing ? zeros(3) : offset(body)
            _clear_of_body(posvel(a)[1:3] - o, posvel(b)[1:3] - o, body) || return false
        else
            is_visible(a, posvel(b)[1:3], t) && is_visible(b, posvel(a)[1:3], t) || return false
        end
    end
    return true
end

_simulate_center(layout, sc) = layout.propagators[findfirst(s -> s === sc, layout.spacecraft)].forces.center

# Whether the segment from p to q stays outside the body's equatorial radius. With no central
# body, nothing is in the way.
function _clear_of_body(p, q, body)
    body === nothing && return true
    d = q - p
    s = clamp(-dot(p, d) / dot(d, d), 0.0, 1.0)
    return norm(p + s * d) > body.equatorial_radius
end

# The epoch `seconds` after `epoch`, measured as `_seconds_between` measures them and in `epoch`'s
# scale. Adding directly would count them in that scale, which in UTC is not elapsed time.
_simulate_epoch(epoch, seconds) = AstroEpochs.Time(epoch.tt + seconds / 86400.0, epoch.scale)

# Seconds from `a` to `b`, differencing the two parts of each date separately so the result keeps
# the precision of the epochs rather than of one Julian date.
_seconds_between(a::AstroEpochs.Time, b::AstroEpochs.Time) =
    ((b.tt.jd1 - a.tt.jd1) + (b.tt.jd2 - a.tt.jd2)) * 86400.0

function _ascending(offsets::Vector{Float64})
    issorted(offsets) || throw(ArgumentError(
        "simulate: observation epochs must ascend; they are recorded in the order given."))
    offsets[1] >= 0.0 || throw(ArgumentError(
        "simulate: observation epochs start $(-offsets[1]) s before the spacecraft's epoch; " *
        "the arc is flown forward from it."))
    return offsets
end

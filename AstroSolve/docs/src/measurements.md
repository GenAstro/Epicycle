# Measurements

A measurement model describes one kind of tracking observation: the participants the signal
visits, the noise on the observation, and a constant bias. An estimator in AstroSolve
evaluates the model on a trajectory and compares the result with the observations; a
simulator evaluates it on a truth trajectory and adds the noise.

## Signal Path

A `SignalPath` lists the participants in the order the signal visits them. Participants are
objects with a `name` field or strings; a station or a spacecraft is the usual case. A
participant may appear more than once, as in the two-way path from a station to a spacecraft
and back, but adjacent participants must have different names.

```julia
using AstroModels, AstroSolve, AstroUniverse, AstroEpochs

station = GroundStation(name = "DSS-14", body = earth,
                        latitude = 35.4267, longitude = -116.89, altitude = 1.0)
sc = Spacecraft(name = "Sat")

path = SignalPath(station, sc, station)
participant_names(path)       # ("DSS-14", "Sat", "DSS-14")
```

## Noise

`MeasurementNoise(sigma)` is zero-mean Gaussian noise with the given standard deviation, in
the measurement's units. A sigma of zero is noise-free. An estimator weights the measurement
by `1/sigma^2`; a simulator draws from the distribution.

`SunAngleNoise` describes noise that grows as the line of sight to the spacecraft nears the
Sun. Its `angle => sigma` pairs give the Sun-Earth-probe angle in degrees and the standard
deviation in the measurement's units. Between the supplied angles, sigma is interpolated
geometrically; outside them, it stays at the nearest endpoint's value.

```julia
sun_noise = SunAngleNoise([10.0 => 5.0e-7, 3.0 => 1.2e-5])
# For TwoWayDoppler: 0.5 mm/s at 10 degrees and above, 12 mm/s at 3 degrees and below.
# The sigmas passed to SunAngleNoise are in km/s.
```

## Range and Doppler

`TwoWayRange` returns the sum of the leg lengths in km. `TwoWayDoppler` expresses Doppler as
range rate in km/s. Their `signal` slot defaults to `Geometric()`, which computes without
light time, atmospheric delay or relativity.

<!-- doc-continue -->
```julia
range_model = TwoWayRange(path; noise = MeasurementNoise(0.015))  # sigma 15 m, given in km
doppler_model = TwoWayDoppler(path; noise = MeasurementNoise(2.0e-5),
                             bias = 1.0e-6, count_time = 60.0)
```

The `bias` keyword is a constant added to the computed value, in the measurement's units.
For `TwoWayDoppler`, `count_time` is in seconds and defaults to `0.0`, an instantaneous range
rate. With a positive count interval, `observe` computes the change in range over the count
divided by the count interval, centred on the observation epoch.

`TwoWayRange` also has a `time_bias` keyword, in seconds, defaulting to `0.0`. `observe`
computes the value at the tagged epoch shifted by this amount. Read it with `time_bias` and
set it with `time_bias!`:

<!-- doc-continue -->
```julia
time_bias!(range_model; to = 3.0e-3)
time_bias(range_model)       # 0.003 seconds
```

Bias and time bias are solve-for parameters; see [Estimation](estimation.md).

!!! note "Enterprise Feature"
    The light-time range and Doppler models, with their transponder, atmospheric and relativistic corrections, require the `EpicycleEnterprise` package.

## Observations

An observation is one tracking record: an epoch, a value and the participants' names in
signal order, with any data specific to its kind. `Observation(Kind, epoch, value, names...;
kwargs...)` builds one:

<!-- doc-continue -->
```julia
t = Time("2020-06-01T00:00:00", UTC(), ISOT())
range_obs = Observation(TwoWayRange, t, NaN, "DSS-14", "Sat", "DSS-14")
doppler_obs = Observation(TwoWayDoppler, t, NaN, "DSS-14", "Sat", "DSS-14";
                          count_time = 60.0)
```

`AstroSolve.observation(m, epoch, value = NaN)` builds a record from a measurement's path
and settings. `observation_type(M)` gives the observation kind paired with measurement kind
`M`; `measurement_type(O)` gives the measurement kind paired with observation kind `O`.

<!-- doc-continue -->
```julia
model_obs = AstroSolve.observation(doppler_model, t)
observation_type(TwoWayRange)                # TwoWayRangeObservation
measurement_type(TwoWayDopplerObservation)   # TwoWayDoppler
```

A Doppler record may carry its own `count_time`, in seconds. Its default is `NaN`, meaning
that the record supplies no count interval. `AstroSolve.count_interval(m, obs)` uses the
record's interval when present, otherwise the measurement's. A record made by
`AstroSolve.observation` takes the measurement's interval.

## Computing a Measurement on a Trajectory

`observe(m, obs, source)` returns `(value, partials)`. The source is a `SpacecraftHistory`
for a path with one spacecraft, or a propagated trajectory. After propagation,
`sat.history` can supply that spacecraft's states; it must cover every epoch the measurement
reads, including both ends of a Doppler count.

The value includes the measurement's bias. For range, the measurement's time bias shifts
the epoch at which it is computed. A range record's `delay` is in seconds and adds
`299792.458 * delay` km; its `correction`, in km, is subtracted from the computed value.
Doppler also subtracts a record's `correction`, in km/s.

This example uses the calls in the `observe` docstring. The saved samples below supply a
short straight-line trajectory for the example; a propagation can supply the history instead.

<!-- doc-continue -->
```julia
using AstroStates

dss14 = station
sat = Spacecraft(name = "Sat", time = t)
times = [t + dt / 86400.0 for dt in (-60.0, 0.0, 60.0)]
states = [CartesianState([7000.0, 7.5 * dt, 0.0, 0.0, 7.5, 0.0])
          for dt in (-60.0, 0.0, 60.0)]
push_segment!(sat.history, HistorySegment(times, states, sat.coord_sys))

m = TwoWayDoppler(SignalPath(dss14, sat, dss14); count_time = 60.0)
obs = Observation(TwoWayDoppler, t, NaN, "DSS-14", "Sat", "DSS-14"; count_time = 60.0)
value, partials = observe(m, obs, sat.history)
```

`partials` is an `AstroSolve.Partials` with two lists:

- `states` contains an `AstroSolve.StatePartial` for each participant each time its state
  is read: `participant`, `epoch` and `row`, a six-vector of partial derivatives with respect
  to `[x, y, z, vx, vy, vz]` at that epoch.
- `parameters` contains an `AstroSolve.ParameterPartial` for each model parameter returned
  by the computation: `variable`, a solve-for such as the measurement's bias, and `row`,
  one partial derivative per component of that quantity.

A participant appearing twice in a path has an entry for each occurrence. A counted Doppler
has state entries at both ends of the count. Keep the participant and epoch with each row.
`predict` and `predict_partials` remain available for evaluating a model on states the caller
supplies.

## Evaluating a Model

`predict(m, t, posvel)` returns the model's prediction at epoch `t`, including its bias. The
third argument is a function from a participant to its position and velocity at `t`, a
six-vector in km and km/s, with every participant in the same inertial axes. For a ground
station that is `vcat(get_state(station, t)...)`. For a spacecraft it is the state the caller
wants evaluated.

`predict_partials(m, t, posvel)` returns one six-vector per position in the path. A
participant that appears twice gets two entries; the derivative with respect to its state
at that epoch is their sum. These rows do not include the derivative with respect to bias.
These calls evaluate the supplied states at one epoch; use `observe` for a trajectory,
an observation's count interval and record corrections, or a measurement's time bias.

<!-- doc-continue -->
```julia
epoch = Time("2020-06-01T00:00:00", UTC(), ISOT())
posvel(p) = p isa GroundStation ? vcat(get_state(p, epoch)...) : to_posvel(p)

rho = predict(range_model, epoch, posvel)           # km
H = predict_partials(range_model, epoch, posvel)    # one six-vector per path position
```

## Adding a Measurement

A new measurement kind supplies:

- A mutable subtype of `AbstractMeasurement` with `path`, `noise` and `bias` fields.
- Methods of `predict` and `predict_partials`.
- Methods of `observation_type`, `measurement_type` and `AstroSolve.observation` to pair
  the kind with tracking records and build those records.
- A method of `observe(signal, m, obs, source)` for each signal model that computes it.
- A method of `AstroSolve.window(signal, m, obs)` giving the seconds before and after
  the observation epoch that the computation reads.

The `observe(m, obs, source)` call uses `m.signal` by default, so a measurement used through
that form also carries a `signal` field. Its default can be `Geometric()`.

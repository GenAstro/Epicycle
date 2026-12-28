```@meta
CurrentModule = AstroSolve
```

# Tracking Data

AstroSolve fits a trajectory to tracking data by pairing each observation with a measurement
model. An observation is what a station or spacecraft recorded: a value, the time it was taken, and
the participants on the signal's path. A measurement computes that value from the trajectory. Each
kind of tracking data has a measurement type and an observation type, and you name both with the
kind: `TwoWayRange` is the measurement, and `Observation(TwoWayRange, ...)` is an observation of it.

## Observations and measurements

A fit takes a vector of observations and a problem holding one measurement for each signal path
and kind. The example below simulates six hours of range and Doppler from one station, writes them
to a CCSDS Tracking Data Message, reads them back and fits them.

```julia
using Epicycle

station = GroundStation(name = "DSS-14", body = earth, latitude = 35.4267, longitude = -116.89,
                        altitude = 1.0, min_elevation = 5.0)
epoch = Time("2020-03-01T00:00:00.000", TT(), ISOT())
sat = Spacecraft(name = "Sat", time = epoch,
                 state = CartesianState([6878.137, 0.0, 0.0, 0.0, 4.71754, 5.99820]))
propagator = OrbitPropagator(ForceModel(PointMassGravity(earth, ())),
                             IntegratorConfig(DP8(); dt = 60.0, reltol = 1e-12, abstol = 1e-12))

path = SignalPath(station, sat, station)
measurements = [TwoWayRange(path; noise = MeasurementNoise(15.0e-3)),
                TwoWayDoppler(path; noise = MeasurementNoise(2.0e-5), count_time = 10.0)]

observations = simulate(measurements, propagator; span = (epoch, Time("2020-03-01T06:00:00.000", TT(), ISOT())), dt = 60.0, seed = 1)

file = TDMFile(tempname() * ".tdm")
write_records(file, observations, TDMHeader("2020-03-01T12:00:00", "GEN ASTRO"),
              TDMSegmentMeta(time_system = "TT", participants = ["DSS-14", "Sat"]))
observations = read_records(file)

problem = ODProblem(spacecraft = sat, propagator = propagator, measurements = measurements,
                    solve_for = [Vary(state, sat; sigma = [10.0, 10.0, 10.0, 0.1, 0.1, 0.1]])
fit = solve!(problem, observations; method = Batch())
```

`simulate` returns observations of the same types a reader returns, so simulated and real data go
through the same fit and the same writers. Each observation prints its kind, epoch, value and path:

```julia
observations[2]
```
```
TwoWayDoppler observation at 2020-03-01T00:10:00.000 TT: -12.535562809635472 km/s, DSS-14 → Sat → DSS-14, count 10.0 s
```

An observation can also be written by hand, with the epoch, the value and the participants' names:

```julia
t = Time("2020-03-01T00:00:00.000", UTC(), ISOT())
Observation(TwoWayRange, t, 4030.6548, "DSS-14", "Sat", "DSS-14")
```
```
TwoWayRange observation at 2020-03-01T00:00:00.000 UTC: 4030.6548 km, DSS-14 → Sat → DSS-14
```

Participants are matched by name, as the tracking file gives them. An observation from
DSS-14 → Sat → DSS-14 is computed by the `TwoWayRange` whose path has those three names in that
order, and a name the file leaves empty matches any participant. If no measurement matches an
observation, or two do, the problem says which observation when it is built. A sigma that changes
from pass to pass belongs in the noise model, not in a second measurement on the same path.

The fit holds the residuals, not the observations, so the same observations can be fit any number
of times with different models. `fit.residuals`, `fit.used` and `fit.reason` are in the
observations' order.

## Kinds of tracking data

Each kind fixes the units and sign of its value, and a reader converts what the file holds to
them, so observations of one kind mean the same thing whichever format they came from.

The epoch is the time the signal is received at the last participant on its path, unless the
observation says otherwise. Almost all tracking data is tagged that way, and a simulated
observation always is. The epoch is never moved to suit the model: where the data standard lets
the file choose, as a TDM does with `TIMETAG_REF` and `INTEGRATION_REF`, the observation records
the choice, and a measurement that cannot compute for it says so when the problem is built.

| Kind | Value | Epoch | Read from |
|:--|:--|:--|:--|
| [`TwoWayRange`](@ref) | round-trip range, km | reception, or transmission as recorded | TDM |
| [`TwoWayDoppler`](@ref) | range rate over a count, km/s, positive receding | middle of the count at reception, or as recorded | TDM |

Epicycle Enterprise adds the DSN kinds (sequential range and Doppler, with their ramp tables), ΔDOR
and satellite laser ranging, with readers for ODF, TRK-2-34, UTDF, ΔDOR and CRD files.

## Readers and writers

A reader reads loosely and a writer writes strictly. A reader converts each record in a file to an
observation of its kind and reads everything it can. What the file holds that the reader does not
use, and departures from the format's specification that leave the meaning clear, are named in one
warning per file, with a count and the reason:

```
┌ Warning: read_records: pass.tdm: read 58 observations. Not used or noted:
│   ANGLE_1 (1 record): angles, a kind of tracking data Epicycle does not read from a TDM
```

What changes a value is carried rather than dropped, and the value stays what the file holds. A
delay along the path, a range ambiguity, and a correction the file says has not been applied go on
the observation; the measurement includes them or, if it cannot, the problem is refused when it is
built. A reader raises an error only where the meaning cannot be determined, naming the line and
the section of the specification. A writer writes each kind its format can hold, conforming to the
specification, and refuses one it cannot.

## Reference

```@docs
Observation
AbstractObservation
TwoWayRange
TwoWayRangeObservation
TwoWayDoppler
TwoWayDopplerObservation
observation_type
AstroSolve.Geometric
AstroSolve.bias
AstroSolve.Bias
AstroSolve.time_bias
AstroSolve.TimeBias
TDMFile
CCSDS_KVN
read_records
write_records
TDMHeader
TDMSegmentMeta
```

The fields of an observation are read with these, which are not exported:

```@docs
AstroSolve.epoch
AstroSolve.value
AstroSolve.participants
AstroSolve.timetag
AstroSolve.integration_ref
AstroSolve.signal_delay
AstroSolve.range_modulus
AstroSolve.value_correction
```

## Adding a kind of tracking data

A new kind is needed when the data differs, or when the computation of the value differs. A
different file format is not a new kind: its reader converts to an existing one. Modeling an
existing kind more precisely, with light time or media corrections, is a choice of signal model,
not a new kind.

A kind defines:

- an observation type, a subtype of `AbstractObservation` with `epoch`, `value` and `participants`
  and whatever else the kind's computation needs;
- a measurement type, a subtype of `AbstractMeasurement` with its signal path, noise model and
  bias, and whatever settings the kind's model needs;
- `observation_type(::Type{MyKind}) = MyKindObservation`, which pairs the two;
- AstroModels' `observe`, `window` and `excluded` for its signal model, which compute the value and its
  partials, say how far around the epoch they read, and say whether the observation can be in a
  fit at all;
- `computes_timetag` and `unapplied`, when its model computes an epoch other than reception or
  includes what an observation carries;
- `AstroSolve.observation`, the observation `simulate` makes from the measurement's settings,
  when the kind can be simulated;
- a reader method and a writer method for each format that holds the kind.

Its docstring states the units, the sign, and the event the epoch marks.

A new kind is tested at three levels: its geometry against a closed form, its partials against
finite differences of a re-integrated trajectory, and its full value against an external tool. Each
reader is tested against a real file from its source, with the conversion of one record worked by
hand. A kind also arrives with a fit in which it is the only data type.

```@docs
AstroSolve.observe
AstroSolve.posvel
AstroSolve.origin
AstroSolve.Partials
AstroSolve.StatePartial
AstroSolve.ParameterPartial
AstroSolve.window
AstroSolve.elevations
AstroSolve.excluded
AstroSolve.computes_timetag
AstroSolve.unapplied
accepts_signal
AstroSolve.ambiguity
AstroSolve.observation
AstroSolve.measurement_type
TrackingDataIO.tdm_observation
```

## Design

This section records why tracking data is modeled this way, for those extending it or deciding
whether to.

### Data flow

```@raw html
<pre class="mermaid">
%%{init: {"themeVariables": {"fontFamily": "Arial, sans-serif", "fontSize": "13px"}, "flowchart": {"useMaxWidth": true, "htmlLabels": true, "padding": 12}}}%%
flowchart LR
    FILE[Tracking file] -->|reader| OBS[Observations]
    RAMP[Ramp table] -.-> OBS
    OBS -->|matched by kind and names| MEAS[Measurement]
    TRAJ[Trajectory] -->|state and partials| MEAS
    MEAS -->|C and partials| EST[Estimator]
    OBS -->|O| EST
    EST --> FIT[Fit: residuals, estimate]
    MEAS -->|simulate| SIM[Observations] -->|writer| OUT[Tracking file]
</pre>
```

### Decisions

**2026-10-19. A measurement type and an observation type for each kind.** A single record type with
a field naming its kind had nowhere to put what one kind needs and another does not, so DSN Doppler,
sequential range and ΔDOR kept their reader's file and looked their row up by time tag. A pair of
types lets each kind carry its own data. The measurement holds what is fixed for a signal path (the
path, noise, bias and model settings) and the observation what changes with each record. Rejected:
one record type with a metadata dictionary, which is untyped and fails on a misspelled key in the
middle of a fit; and one type holding both, which would put the noise model on every record.

**2026-10-19. One name for the user.** Two types cannot share a name, so the measurement takes the
kind's name and the observation is `<Kind>Observation`. You write the kind's name for both, through
`Observation(TwoWayRange, ...)`, and both print with it.

**2026-10-19. A new kind for different data or a different computation, never for a file format.**
A reader converts to the kind's convention, so one kind means the same thing from every source.
Fidelity, such as light time or media corrections, is a signal model choice.

**2026-10-19. Residuals on the fit.** The computed value depends on the trajectory, so it changes
every iteration and differs between a batch fit, a filter and a smoother on the same data. An
observation is what was measured and does not change; the fit holds O, C, the sigma and the editing.

**2026-10-19. Ramp tables are tracking data.** A ramp is what one station's transmitter did, for one
spacecraft, over one interval, and arrives with the tracking files. On the station it would make a
model object hold one arc's data and need keying by spacecraft. GMAT keeps its ramp table with the
tracking file set for the same reason.

**2026-10-19. The epoch is the time tag the data defines.** A `Time` carries its scale, and the
measurement converts scales as it needs, but not whether the epoch is reception, transmission or a
point in a count. That event is part of what was measured, so the observation keeps it as the data
gives it and the measurement computes for it. Rejected: moving every epoch to one convenient event
in the reader. That is exact for some data, such as SLR, where the time of flight is the value, and
impossible for others, such as Doppler tagged at transmission, and it hides from the user what the
file said. A wrong assumption about the event gives a fit that converges with a timing bias in it.

Units are different: converting km to range units or seconds of flight to km is exact and does not
change what was measured, so the reader converts them to the kind's units.

**2026-10-19. Readers read loosely and warn; writers write strictly.** A reader reads everything
it can, names what it did not use in one warning per file, and raises an error only where the
meaning cannot be determined. Data that changes a value, such as a delay or a range modulus, goes
on the observation for the model to include. Rejected: refusing a file for anything the reader
does not use, which made every example in the TDM specification unreadable; and skipping it
without a word, which loses data unnoticed.

**2026-10-19. A correction not yet applied is carried, not added.** A TDM can give a range or
Doppler correction with `CORRECTIONS_APPLIED = NO`, one that should be added to the values and has
not been. The observation keeps the file's value and carries the correction, and the model takes it
out of its computed value, as for a delay. Rejected: adding it to the value in the reader, which
gives the same fit but leaves an observation holding a number the file never held, with nothing on
it to say so.

**2026-10-19. Participants are matched by name.** Tracking files name their participants, and the
names are the only link between a file and the model. Two measurements of one kind on one path are
an error, because nothing in an observation could say which of them computes it.

#### Changed in building it

**2026-10-19. A ramp table that does not cover an observation excludes it.** The design said a gap
is an error. The fits already leave such an observation out with the reason `:ramps`, decided on
the a priori trajectory with a margin for its light-time error, and the MESSENGER workflow depends
on it at the ends of the ramp tables. A table with no ramps at all for the transmitter is still an
error.

**2026-10-19. Duplicate ramps are kept once; disagreeing ones stop the read.** MESSENGER's
overlapping ODFs repeated ramps, and the merged table counted the repeated coverage twice, which
dropped 806 observations as `:ramps`; merging them left 13. A disagreeing overlap is an error
rather than a warning because the ramp sets the frequency every DSN value through it is computed
with, and a wrong choice gives a fit that converges with a bias in it. `prefer = :first` or
`:last` on the reader says which file wins.

**2026-10-19. The SLR observation carries no wavelength.** The model never reads it: the
Mendes–Pavlis troposphere takes the wavelength from the CRD file along with the meteorology. The
value stays in one-way km, as the ILRS quotes residuals and as the fits did before.

**2026-10-19. DSN range stays in one-way km.** The reader has always converted range units to
one-way km at the record's reference frequency, and the ambiguity is resolved on that value, so
keeping it changes no number. The public TDM reader notes range in range units and reads
none of it until Enterprise defines it.

**2026-10-21. The estimator resolves a range ambiguity, the same way in every estimator.** A
measurement says its value is ambiguous with `ambiguity` and returns it in any lane; the estimator
takes the lane nearest the observed value, the one with the smallest residual. `EKF` takes
it on the filter's estimate just before the record's update. `Batch` and `SRIF` take it afresh on
each iteration's trajectory while the orbit is still moving, and lock every lane once a correction
moves each ambiguous value by less than a tenth of its modulus; iterations are judged for
convergence only on locked lanes. GMAT locks the lanes on the first iteration whatever the a
priori; locking only once the orbit has settled lets a fit start from an a priori too poor for
that, without fitting the other data first. Resolving every record up front on the a priori
trajectory, as the DSN range did before, failed for a filter whose dynamics drift from that
trajectory over the arc.

**2026-10-19. DSN and ΔDOR observations are not simulated.** They carry a reference frequency, a
ramp table or a session of quasar scans that only real data has, and the measurement has no
settings to make them from; `simulate` refuses them with a message saying where they come from.

**2026-10-19. The accessors are not exported.** `AstroSolve.epoch`, `value` and `participants`
read the three common fields, but `AstroCallbacks` already exports an `epoch`, so the fields are what
a script uses.

**2026-10-19. A residuals table is not built yet.** The fits keep `residuals`, `used` and `reason`
as vectors in the observations' order. A table with a row per observation, its O, C, sigma and
editing, is still to come.

### Planned kinds

`AzEl`, the spacecraft's azimuth and elevation seen from a station, and `RADec`, its topocentric
right ascension and declination, both in radians and tagged at reception, are designed and not
built. Their value is a two-element vector, as is a position fix's. The noise of a vector kind is a
covariance, from the measurement's noise model or, when the file gives one for each observation,
from the observation itself. An observation with several components is edited as a whole, and its
residuals take one row with a column for each component.

### Open questions

- The time tag of each kind, confirmed against its data standard: CRD. The ODF (TRK-2-18 Rev. E
  App. A), UTDF (453-HDBK-GN §4.2.2.4), TRK-2-34 (Rev. J-1 App. A notes 35 and 39) and ΔDOR files
  are checked, and each kind's tag is in its reader's docstring; the TRK-2-34 tag of a carrier
  observable, which the document gives two ways, was settled against the ODF made from the same
  pass. The TDM is checked against CCSDS 503.0-B-2: neither `TIMETAG_REF` nor
  `INTEGRATION_REF` has a default. A missing `TIMETAG_REF` is reception, as §3.4.9 gives for
  received data, and integrated Doppler without `INTEGRATION_REF` is refused.

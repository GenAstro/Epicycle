# Batch Estimation and Measurement Editing

## Batch Estimation

### Algorithm

Epicycle's `BatchEstimator` estimator uses a classical least squares method
to esimate states and parameters by processing measurement/tracking data.  Implementing an operational
batch least squares estimator requires care and the algorthms implemented are based on those found
in GTDS and GMAT. The sections below present the algorithm, numerical implementations, measurement editing, and 
convergence criteria. 

The example below tracks a low Earth orbit from Goldstone for six hours, with range and Doppler
every minute while the spacecraft is above 5°, and fits the state from an a priori that is 150 m
and 0.15 m/s off.

```julia
using Epicycle

station = GroundStation(name = "DSS-14", body = earth, latitude = 35.4267,
                        longitude = -116.89, altitude = 1.0, min_elevation = 5.0)
prop = OrbitPropagator(ForceModel(PointMassGravity(earth, ())),
                       IntegratorConfig(Vern9(); dt = 60.0, reltol = 1e-12, abstol = 1e-12))
epoch = Time("2020-03-01T00:00:00.000", TT(), ISOT())
x_truth = [6878.137, 0.0, 0.0, 0.0, 4.71754, 5.99820]

tracking(sc) = [TwoWayRange(SignalPath(station, sc, station); noise = MeasurementNoise(0.001)),
                TwoWayDoppler(SignalPath(station, sc, station); noise = MeasurementNoise(1.0e-6))]

truth = Spacecraft(name = "Sat", state = CartesianState(x_truth), time = epoch,
                   coord_sys = CoordinateSystem(earth, ICRF()))
stop = Time("2020-03-01T06:00:00.000", TT(), ISOT())
records = simulate(ODProblem(propagators = [truth => prop], measurements = tracking(truth)); span = (epoch, stop), dt = 60.0, seed = 1)

sat = Spacecraft(name = "Sat", state = CartesianState(x_truth + [0.1, -0.1, 0.05, 1e-4, -1e-4, 5e-5]),
                 time = epoch, coord_sys = CoordinateSystem(earth, ICRF()))
problem = ODProblem(spacecraft = sat, propagator = prop, measurements = tracking(sat),
                    solve_for = [Vary(state, sat; sigma = [1.0, 1.0, 1.0, 1e-3, 1e-3, 1e-3])])

fit = solve!(problem, records; method = Batch())
```

```
Batch: 58 records (29 TwoWayRange, 29 TwoWayDoppler), 6 parameters, estimated at 2020-03-01T00:00:00.000 TT
iteration 1   3 s   weighted RMS 14130.3 → predicted 9.62286   largest correction 423 σ
  TwoWayRange     29 used   RMS 2.8 km      mean -0.1281 km
  TwoWayDoppler   29 used   RMS 19.96 m/s   mean +14.69 m/s
iteration 2   0 s   weighted RMS 19.2852 → predicted 0.992154   largest correction 57.9 σ
  TwoWayRange     29 used   RMS 9.53 m      mean -5.073 m
  TwoWayDoppler   29 used   RMS 25.8 mm/s   mean -1.027 mm/s
iteration 3   0 s   weighted RMS 0.992163 → predicted 0.992161   largest correction 0.000176 σ
  TwoWayRange     29 used   RMS 0.8771 m    mean +0.06678 m
  TwoWayDoppler   29 used   RMS 1.11 mm/s   mean +0.1439 mm/s
Batch fit: converged in 3 iterations (relative tolerance), weighted RMS 0.9922
  2020-03-01T00:08 to 2020-03-01T05:18 UTC, 0.215 days
  58 records, 58 used

  type            used   left out         RMS           mean    sigma
  TwoWayRange       29          0    0.8771 m     +0.06678 m      1 m
  TwoWayDoppler     29          0   1.11 mm/s   +0.1439 mm/s   1 mm/s

  estimate at 2020-03-01T00:00:00.000 TT   unit   a priori       ±           estimate          ±
  Sat x                                    km     6878.237       1        6878.137007   0.000278
  Sat y                                    km         -0.1       1    0.0002189594744   0.000569
  Sat z                                    km         0.05       1   -1.034054889e-05   0.000137
  Sat vx                                   km/s     0.0001   0.001   -2.076199053e-08   5.01e-07
  Sat vy                                   km/s    4.71744   0.001        4.717540045    2.7e-07
  Sat vz                                   km/s    5.99825   0.001        5.998199954   2.43e-07
```

When the fit finishes, the spacecraft holds the estimate, and `fit` holds the estimate, its
covariance, every record's residual and the history of each iteration.

### Settings

`Batch` takes these keywords.

| Name | Type | Range | Default | Description |
|---|---|---|---|---|
| `iterations` | `Int` | 1 or more | 15 | The most iterations run. |
| `editing` | `Editor`, `SigmaEdit`, `Real` or `nothing` | an `Editor`; a `SigmaEdit`; a number greater than 0, `Inf` for no editing; `nothing` | `nothing` | Which records are used. An `Editor` holds `Accept` and `Reject` rules and a statistical edit. A number `k` means `SigmaEdit(multiplier = k)`, and `nothing` keeps every record. |
| `abs_tol` | `Float64` | greater than 0 | 1e-3 | The fit has converged when the weighted RMS is at or below this. |
| `rel_tol` | `Float64` | greater than 0 | 1e-4 | The fit has converged when the predicted RMS is within this fraction of the best RMS so far. |
| `max_divergences` | `Int` | 1 or more | 3 | The fit stops after this many iterations in a row with a rising RMS. |
| `reset_best` | `Bool` | `true`, `false` | `false` | Whether a diverging iteration's RMS becomes the best RMS for the next convergence test. |
| `print_status` | `Bool` | `true`, `false` | `true` | Whether to print a block as each iteration finishes. |
| `report` | `String` or `nothing` | a file name or path | `nothing` | A file to write the full report to as the fit runs: the setup, every record of each iteration with its observed and computed values and residual, the summaries by link and measurement type, the estimate after each iteration, and the final covariance and correlation. |

`SigmaEdit`, the `editing` setting, takes these.

| Name | Type | Range | Default | Description |
|---|---|---|---|---|
| `initial` | `Float64` | greater than 0 | 3000 | The editing level on the first iteration, in sigmas. |
| `multiplier` | `Float64` | greater than 0 | 3 | After the first iteration, the level is `multiplier` × RMS + `additive`. |
| `additive` | `Float64` | any finite number | 0 | The constant added to the level. |
| `predicted` | `Bool` | `true`, `false` | `true` | Whether the RMS in the level is the one the previous iteration predicted for this one, rather than the one it had. |
| `freeze_after` | `Int` | 0 or more | 0 | After this iteration the accepted records are kept as they are; 0 never freezes them. |
| `inner_loop` | `Bool` | `true`, `false` | `false` | Whether each iteration's accepted records are tested again against its own solution. |
| `inner_multiplier` | `Float64` | greater than 0 | 3 | The inner loop's level, × the predicted RMS. |
| `inner_iters` | `Int` | 1 or more | 15 | The most passes the inner loop makes. |

## Example

The example tracks a spacecraft in low Earth orbit from Goldstone (DSS-14) for six hours. The
station takes two-way range and two-way Doppler every minute while the spacecraft is more than 5°
above the horizon. The estimator starts from an a priori state that is about 150 m and 0.15 m/s from
the truth, and estimates the Cartesian position and velocity.

The script has three parts. It sets up the station, the force model, and the measurements. It then
simulates tracking data from a truth spacecraft. Finally, it builds a second spacecraft at the
a priori state, which the estimator starts from, and fits it to the data.

```julia
using Epicycle

# Ground station, force model and integrator
station = GroundStation(name = "DSS-14", body = earth, latitude = 35.4267,
                        longitude = -116.89, altitude = 1.0, min_elevation = 5.0)
prop = OrbitPropagator(ForceModel(PointMassGravity(earth, ())),
                       IntegratorConfig(Vern9(); dt = 60.0, reltol = 1e-12, abstol = 1e-12))
epoch = Time("2020-03-01T00:00:00.000", TT(), ISOT())

# Two-way range (1 m noise) and two-way Doppler (1 mm/s noise) from DSS-14 to a spacecraft
tracking(sc) = [TwoWayRange(SignalPath(station, sc, station); noise = MeasurementNoise(0.001)),
                TwoWayDoppler(SignalPath(station, sc, station); noise = MeasurementNoise(1.0e-6))]

# Simulate six hours of tracking data from the true orbit, one measurement time per minute
x_truth = [6878.137, 0.0, 0.0, 0.0, 4.71754, 5.99820]       # km and km/s
truth = Spacecraft(name = "Sat", state = CartesianState(x_truth), time = epoch,
                   coord_sys = CoordinateSystem(earth, ICRF()))
stop = Time("2020-03-01T06:00:00.000", TT(), ISOT())
records = simulate(ODProblem(propagators = [truth => prop], measurements = tracking(truth)); span = (epoch, stop), dt = 60.0, seed = 1)

# The spacecraft to estimate, starting from an a priori state that is off by about 150 m and 0.15 m/s
x_apriori = x_truth + [0.1, -0.1, 0.05, 1e-4, -1e-4, 5e-5]
sat = Spacecraft(name = "Sat", state = CartesianState(x_apriori), time = epoch,
                 coord_sys = CoordinateSystem(earth, ICRF()))
problem = ODProblem(spacecraft = sat, propagator = prop, measurements = tracking(sat),
                    solve_for = [Vary(state, sat; sigma = [1.0, 1.0, 1.0, 1e-3, 1e-3, 1e-3])])

fit = solve!(problem, records; method = Batch())
```

`Vary(state, sat; ...)` tells the estimator to solve for the state of `sat`. Its `sigma` is the
a priori uncertainty, one-sigma: 1 km on each position component and 10⁻³ km/s (1 m/s) on each
velocity component. Units throughout are kilometres, seconds, and
kilometres per second. The `MeasurementNoise` values are one-sigma: 0.001 km (1 m) for range and
10⁻⁶ km/s (1 mm/s) for Doppler.

The estimator prints a block as each iteration finishes, and the REPL prints the result:

```
Batch: 58 records (29 TwoWayRange, 29 TwoWayDoppler), 6 parameters, estimated at 2020-03-01T00:00:00.000 TT
iteration 1   3 s   weighted RMS 14130.3 → predicted 9.62286   largest correction 423 σ
  TwoWayRange     29 used   RMS 2.8 km      mean -0.1281 km
  TwoWayDoppler   29 used   RMS 19.96 m/s   mean +14.69 m/s
iteration 2   0 s   weighted RMS 19.2852 → predicted 0.992154   largest correction 57.9 σ
  TwoWayRange     29 used   RMS 9.53 m      mean -5.073 m
  TwoWayDoppler   29 used   RMS 25.8 mm/s   mean -1.027 mm/s
iteration 3   0 s   weighted RMS 0.992163 → predicted 0.992161   largest correction 0.000176 σ
  TwoWayRange     29 used   RMS 0.8771 m    mean +0.06678 m
  TwoWayDoppler   29 used   RMS 1.11 mm/s   mean +0.1439 mm/s
Batch fit: converged in 3 iterations (relative tolerance), weighted RMS 0.9922
  2020-03-01T00:08 to 2020-03-01T05:18 UTC, 0.215 days
  58 records, 58 used

  type            used   left out         RMS           mean    sigma
  TwoWayRange       29          0    0.8771 m     +0.06678 m      1 m
  TwoWayDoppler     29          0   1.11 mm/s   +0.1439 mm/s   1 mm/s

  estimate at 2020-03-01T00:00:00.000 TT   unit   a priori       ±           estimate          ±
  Sat x                                    km     6878.237       1        6878.137007   0.000278
  Sat y                                    km         -0.1       1    0.0002189594744   0.000569
  Sat z                                    km         0.05       1   -1.034054889e-05   0.000137
  Sat vx                                   km/s     0.0001   0.001   -2.076199053e-08   5.01e-07
  Sat vy                                   km/s    4.71744   0.001        4.717540045    2.7e-07
  Sat vz                                   km/s    5.99825   0.001        5.998199954   2.43e-07
```

Each iteration's first line gives:

- **the time** the iteration took.
- **weighted RMS**: how well the current estimate fits the data, measured in units of the
  measurement noise. A value near 1 means the residuals are about as large as the noise.
- **predicted**: the weighted RMS that the iteration's correction should produce on the next
  iteration if the problem were linear.
- **largest correction**: the largest change to any estimated component, divided by that
  component's formal one-sigma uncertainty.

The lines under it give, for each measurement type, the records used and the RMS and mean of their
residuals. When records are left out, a last line counts them by reason.

The first iteration's RMS of 14,130 shows how far the a priori trajectory is from the data. After
three iterations the RMS is 0.99, the predicted and actual RMS agree, and the last correction is
negligible compared with the uncertainty. The fit has converged.

The summary gives the reason the fit stopped (relative tolerance), the final weighted RMS, the span
of the data and how many records were used. For each measurement type it gives the records used and
left out, and the RMS and mean of the residuals and the noise sigma, in units chosen to read
easily. It then lists each estimated component with its a priori value and sigma, and the estimate
with its formal one-sigma uncertainty. Here the position is determined to a few tenths of a metre and the
velocity to a fraction of a millimetre per second.

## Reading the Result

`solve!` returns a `BatchFit`, and it also writes the estimate back into the spacecraft. After the
solve, `sat` holds the estimated state at the epoch, so it can be propagated or reported like any
other spacecraft.

The fields of the `BatchFit` you will use most often:

| Field | Contents |
|:------|:---------|
| `fit.estimate` | The estimated values, in the order of `solve_for` |
| `fit.labels` | A name for each element of `estimate`, such as `"Sat x"` |
| `fit.sigma` | Formal one-sigma uncertainty of each element |
| `fit.covariance` | The full covariance of the estimate |
| `fit.correlation` | The correlation matrix |
| `fit.converged` | `true` if the fit met a convergence tolerance |
| `fit.status` | Why the fit stopped; see [Convergence](@ref batch-convergence) |
| `fit.iterations` | Number of iterations run |
| `fit.wrms` | Final weighted RMS |
| `fit.residuals` | Observed minus computed for each record, from the final iteration |
| `fit.used` | `true` for each record that was used in the final iteration |
| `fit.reason` | Why each unused record was left out; see [Measurement Editing](@ref batch-editing) |
| `fit.history` | The numbers from each iteration's printed line, and a little more |

`residuals`, `used` and `reason` have one entry per record, in the same order as `records`.

Because this example uses simulated data, the estimate can be checked against the truth:

```julia
err = fit.estimate .- x_truth
println("position error (m)   : ", err[1:3] .* 1e3)
println("position sigma (m)   : ", fit.sigma[1:3] .* 1e3)
println("velocity error (mm/s): ", err[4:6] .* 1e6)
println("velocity sigma (mm/s): ", fit.sigma[4:6] .* 1e6)
```

For a sound fit, each error is usually within two or three sigma.

To look at the residuals of the records that were used, divide each by its noise sigma. A good fit
gives normalized residuals scattered around zero with a spread of about 1:

```julia
range_used = [fit.used[k] && records[k] isa TwoWayRangeObservation for k in eachindex(records)]
fit.residuals[range_used] ./ 0.001          # range residuals in sigmas
```

## How an Iteration Works

The measurements are nonlinear functions of the state, so the estimator linearizes about its
current estimate, solves the linear problem, and repeats. Each iteration follows the same steps:

```mermaid
%%{init: {"themeVariables": {"fontFamily": "Arial, sans-serif", "fontSize": "13px"}, "flowchart": {"useMaxWidth": true, "htmlLabels": true, "padding": 12}, "sequence": {"useMaxWidth": true}}}%%
flowchart LR
    A[Integrate from<br/>the estimate] --> B[Exclude records<br/>it cannot model]
    B --> C[Residuals and<br/>partials]
    C --> D[Edit outliers]
    D --> E[Solve the normal<br/>equations]
    E --> F{Converged?}
    F -- no --> G[Apply the<br/>correction]
    G --> A
    F -- yes --> H[Estimate and<br/>covariance]
```

1. **Integrate.** The trajectory is propagated from the current estimate over the span of the data,
   together with the variational equations that give the state transition matrix. The span can
   start before the epoch, in which case that part is integrated backward.
2. **Exclude.** Records the models cannot compute on this trajectory are set aside, such as a
   measurement taken while the spacecraft is below the station's elevation mask. Exclusion is
   re-evaluated every iteration, so a record that was below the mask on the a priori trajectory
   can return once the estimate improves.
3. **Residuals and partials.** For each remaining record the estimator computes the residual
   (observed minus computed) and the partial derivatives of the measurement with respect to every
   estimated parameter.
4. **Edit.** Records whose residuals are too large to be believable are rejected for this
   iteration. Editing is off unless you turn it on; see [Measurement Editing](@ref batch-editing).
5. **Solve.** The normal equations are solved for a correction to the estimate. See
   [Numerical Method](@ref batch-numerics).
6. **Test.** The weighted RMS is tested against the convergence tolerances. If the fit has not
   converged, the correction is applied and the next iteration begins.

## A Priori Information

The a priori is what you know about the estimated quantities before the data are processed. It has
two parts:

- **The a priori value** is whatever the quantity holds when `solve!` is called. In the example,
  that is the state `sat` was built with.
- **The a priori covariance** is given to `Vary` in one of two ways:
    - `sigma`, a one-sigma value in the units of the quantity, either one number for every
      component or a vector of one per component. The components are independent.
    - `covariance`, a matrix, for components that are correlated.

`sigma` is a standard deviation, as `MeasurementNoise` is. A position uncertainty of 1 km is
`sigma = 1.0`; a velocity uncertainty of 1 m/s is `sigma = 1e-3`.

The a priori acts as one more measurement of the estimated quantities. It pulls the estimate toward
the a priori value, and how strongly depends on its covariance. A tight a priori covariance holds a
quantity close to its a priori value whatever the data say. A loose one lets the data decide. The
pull is always toward the original a priori value, not toward the previous iteration's estimate.

A `Vary` without a `sigma` or `covariance` has no a priori, and the data alone determine that quantity. With or
without an a priori, each iteration needs at least as many usable records as there are estimated
parameters.

## [Measurement Editing](@id batch-editing)

Real tracking data contain outliers: bad points from a station, a mis-tagged time, a lost lock.
Least squares weights every residual by its square, so a single wild point can pull the whole
solution. Sigma editing removes such points. On each iteration, any record whose normalized
residual |residual / σ| is above an editing level is left out of that iteration's solution.

### Turning Editing On

Editing is off by default: every record that can be modelled is used. The `editing` option of
`Batch` turns it on:

```julia
Batch(editing = 3.0)                                   # edit at 3 × RMS, all other settings default
Batch(editing = SigmaEdit(multiplier = 3.5, freeze_after = 4))
Batch(editing = nothing)                               # no editing, the default
```

A number `k` is shorthand for `SigmaEdit(multiplier = k)`. Use `SigmaEdit` itself to set more than
the multiplier. The settings and their defaults, which match GMAT's, are:

| Setting | Default | Meaning |
|:--------|:--------|:--------|
| `initial` | `3000.0` | Editing level on the first iteration, in sigmas |
| `multiplier` | `3.0` | Multiplier on the RMS for the editing level on later iterations |
| `additive` | `0.0` | Constant added to the editing level on later iterations |
| `predicted` | `true` | Use the predicted RMS rather than the previous iteration's RMS |
| `freeze_after` | `0` | Iteration after which the set of edited records is fixed; `0` never fixes it |
| `inner_loop` | `false` | Run the inner editing loop after each solution |
| `inner_multiplier` | `3.0` | Multiplier on the predicted RMS for the inner loop |
| `inner_iters` | `15` | Most passes of the inner loop per iteration |

### The Editing Level

On the first iteration the editing level is `initial`, 3000 sigmas by default. It is deliberately
loose, because the a priori trajectory may be far from the data and large residuals are expected.
It removes only grossly wrong points.

On every later iteration the editing level is

```math
\text{level} = \texttt{multiplier} \times \mathrm{RMS} + \texttt{additive}
```

where RMS is the weighted RMS that the previous iteration predicted for this one (with
`predicted = true`) or the weighted RMS the previous iteration actually had (with
`predicted = false`). Because the level scales with the RMS, it tightens as the fit converges: when
the RMS reaches 1, the default level is 3 sigmas.

The predicted RMS is usually the better guide, since it reflects the corrected trajectory. If the
a priori is poor and the first corrections overshoot, the predicted RMS can be optimistic and edit
good data. Setting `predicted = false` edits less aggressively in that situation.

### Edited Records Can Return

Every record is tested again on every iteration against that iteration's level. A record edited
early, when the trajectory was still poor, comes back once its residual falls below the level.

To stop the set of edited records from changing, set `freeze_after`. After iteration
`freeze_after`, the records edited at the end of that iteration stay edited and all others stay
in, for the rest of the fit. Freezing helps when a few marginal points move in and out of the
solution from one iteration to the next and keep the fit from converging.

### The Inner Loop

The outer-loop edit tests residuals from the trajectory at the start of the iteration. With
`inner_loop = true`, the estimator also tests them again after it has solved for the correction:

1. Each accepted record's residual is corrected by the solution, giving the residual it is expected
   to have after the correction is applied.
2. Records whose corrected residual is above `inner_multiplier` × the predicted RMS are dropped.
   The inner loop always uses the predicted RMS, whatever `predicted` is set to.
3. The normal equations are solved again without them.
4. Steps 1 to 3 repeat until the same records are dropped on two passes in a row, or until
   `inner_iters` passes have run.

The inner loop's correction replaces the outer loop's for that iteration. The reported covariance
remains the one from the outer loop. The inner loop does not run once the edits are frozen.

### Excluded and Edited Records

A record can be left out of an iteration for two different reasons:

- It is **excluded** when the model cannot compute it on the current trajectory, for example when
  the spacecraft is below the station's elevation mask.
- It is **edited** when it can be computed but its residual is too large.

`fit.reason` records why each record was left out of the final iteration:

| Reason | Meaning |
|:-------|:--------|
| `:none` | The record was used |
| `:initial` | Edited on the first iteration, against the `initial` level |
| `:sigma` | Edited by the outer loop on a later iteration |
| `:inner` | Edited by the inner loop |
| `:elevation` | Excluded: below the station's elevation mask |

A measurement model can give exclusion reasons of its own, which also appear in `fit.reason`.
`fit.residuals` is `NaN` for an excluded record, since it has no computed value. An edited
record still has its residual, which shows how far off it was.

### Example: Removing Outliers

The example below takes the records from the first example and corrupts three range measurements
by 50 m, which is 50 sigmas. It then fits with editing at 3 × RMS.

```julia
range_records = findall(r -> r isa TwoWayRangeObservation, records)
bad = range_records[[5, 12, 20]]       # three range records to corrupt
corrupted = copy(records)
for k in bad
    r = records[k]
    corrupted[k] = Observation(TwoWayRange, r.epoch, r.value + 0.050, r.participants)
end

sat.state = CartesianState(x_apriori)   # restore the a priori; the first fit changed it
fit = solve!(problem, corrupted; method = Batch(editing = 3.0))

fit.reason[bad]                         # why each corrupted record was left out
```

On the first iteration the level is 3000 sigmas, so the bad points are still in the solution and
the RMS is high. As the RMS falls, the level falls with it, and the three bad points are edited once
it drops below 50 sigmas. The left-out line in each printed block shows when that happens, and
`fit.reason[bad]` shows `:sigma` for each of them. Without editing, the same fit converges to a
weighted RMS well above 1, and the bad points pull the estimate away from the truth.

## [Convergence](@id batch-convergence)

### Weighted RMS and Predicted RMS

The convergence tests and the editing level are both based on the weighted RMS, which measures how
well the current estimate fits the data. It is the root mean square of the used records'
residuals, each divided by its noise sigma. The a priori misfit counts as one more record:

```math
\mathrm{RMS} = \sqrt{\frac{\sum_k (r_k / \sigma_k)^2 + (x - \bar x)^T \bar P^{-1} (x - \bar x)}{m + 1}}
```

where ``r_k`` is record ``k``'s residual, ``\sigma_k`` its noise sigma, ``m`` the number of records
used, ``x`` the current estimate, ``\bar x`` the a priori value, and ``\bar P`` the a priori
covariance. Without an a priori covariance, the second term and the ``+1`` are dropped.

A weighted RMS near 1 means the residuals are consistent with the measurement noise you specified.
A value well above 1 points to a poor estimate, an outlier, a force or measurement model that
does not match the data, or noise sigmas that are too small.

The **predicted RMS** is the same quantity computed with the iteration's correction ``\delta``
applied: each residual becomes ``r_k - H_k \delta``, and the estimate becomes ``x + \delta``. It is
the RMS the next iteration should have if the problem were linear.

### Convergence Tests

After each iteration, the fit has converged if either test passes:

- **Absolute:** the weighted RMS is at or below `abs_tol`.
- **Relative:** the predicted RMS is within `rel_tol` of the best (lowest) RMS of any iteration so
  far:

```math
\frac{|\mathrm{RMS_P} - \mathrm{RMS_B}|}{\mathrm{RMS_B}} \le \texttt{rel\_tol}
```

The relative test is the one that normally stops a fit. With realistic noise the RMS settles near 1,
well above the default `abs_tol` of 10⁻³. The relative test detects that further iterations will
not improve it. In the example, iteration 3 predicted an RMS of 0.992161 against a best RMS of
0.992163, a relative difference of 2 × 10⁻⁶, so the fit stopped.

### Divergence

When neither test passes and the RMS has risen since the previous iteration, that iteration counts
as a divergence. After `max_divergences` divergences in a row, the fit stops. With
`reset_best = true`, the RMS of a diverging iteration replaces the best RMS in the next relative
test. The fit also stops after `iterations` iterations, whether or not it has converged.

The convergence options and their defaults, which match GMAT's, are:

```julia
Batch(iterations = 15, abs_tol = 1e-3, rel_tol = 1e-4, max_divergences = 3, reset_best = false)
```

### Why the Fit Stopped

`fit.status` gives the reason the fit stopped, and `fit.converged` is `true` for the first three:

| Status | Meaning |
|:-------|:--------|
| `:relative_tolerance` | Converged on the relative test |
| `:absolute_tolerance` | Converged on the absolute test |
| `:both_tolerances` | Converged on both tests in the same iteration |
| `:max_iterations` | Ran `iterations` iterations without converging |
| `:max_divergences` | Diverged on `max_divergences` iterations in a row |
| `:diverged` | A correction produced a trajectory that could not be evaluated |

With `:diverged`, the fit returns the estimate from the last iteration that could be evaluated.
`fit.history` holds each iteration's weighted RMS, predicted RMS, largest correction, edited and
excluded counts, the RMS trend, and a summary of the inner loop if it ran. It is the first place to
look when a fit does not converge.

## [Numerical Method](@id batch-numerics)

Each iteration solves the normal equations for the correction ``\delta`` to the current estimate
``x``:

```math
\left(\bar P^{-1} + \sum_k \frac{H_k^T H_k}{\sigma_k^2}\right)\delta
  = \bar P^{-1}(\bar x - x) + \sum_k \frac{H_k^T r_k}{\sigma_k^2}
```

The sums run over the records used in the iteration. ``H_k`` is the row of partial derivatives of
record ``k`` with respect to the estimated parameters, and the other symbols are as defined under
[Weighted RMS and Predicted RMS](@ref). This is GTDS equation 8-57. The partials come from the
variational equations integrated with the trajectory, through any events along the way.

**Scaling.** The estimated parameters mix kilometres, kilometres per second, and dimensionless
coefficients, so the entries of the normal matrix can span many orders of magnitude. The matrix is
scaled to a unit diagonal before it is factored by Cholesky decomposition, and the solution is
scaled back. Without the scaling, the small corrections near convergence would be lost to
round-off.

**Unobserved parameters.** A parameter that no used record informs in an iteration, and that has
no a priori covariance, has a row and column of zeros in the normal matrix. This can happen to a
station's range bias when every record from that station has been edited. As in GMAT, the parameter
is removed before the matrix is factored and gets no correction in that iteration, so it keeps its
current value. A later iteration can inform it again.

**Covariance.** The reported covariance is the inverse of the normal matrix from the final
iteration.

## Errors and Warnings

**Too few records.** Each iteration needs at least as many used records as estimated parameters,
after exclusion and editing, whether or not there is an a priori covariance. This follows GMAT.
If there are too few, the fit stops with an error:

```
solve!: 4 of 180 records are left after exclusion and editing, for 6 estimated parameters; add data,
loosen the editing (SigmaEdit(predicted = false) edits less from a poor a priori), or start from a
better a priori
```

**Unobserved parameter.** A parameter that nothing informs in an iteration keeps its current value,
with a warning that names it:

```
solve!: iteration 2: no record used in this iteration informs TwoWayRange DSS-14 ↔ Sat
measurement bias, so it keeps its current value until one does
```

**Trajectory cannot be evaluated.** If the a priori trajectory cannot be evaluated on the data, the
state or models are not usable as given, and the fit stops with an error:

```
solve!: the a priori trajectory cannot be evaluated on the data; the problem's state or models are
not usable as given
```

If this happens on a later iteration, the last correction went too far. The fit returns the
previous iteration's estimate with `status = :diverged`. With `print_status` on, it also prints where
the evaluation failed and why.

## References

- Long, A. C., Cappellari, J. O., Velez, C. E., and Fuchs, A. J. (eds.), *Goddard Trajectory
  Determination System (GTDS) Mathematical Theory, Revision 1*, NASA Goddard Space Flight Center,
  FDD/552-89/001, 1989.
- *General Mission Analysis Tool (GMAT) Estimation Specification*, NASA Goddard Space Flight
  Center.

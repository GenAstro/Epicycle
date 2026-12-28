```@meta
CurrentModule = AstroProp
```

# AstroProp

AstroProp propagates spacecraft orbits about the Earth, the Moon, Mars, the Sun or any other body you
define. The forces include point-mass, third-body and spherical harmonic gravity, atmospheric drag,
solar radiation pressure, solid tides and relativity, and you can write your own. Some models
require `EpicycleEnterprise`; [Force Models](force_models.md) says which. Choose the forces and a
numerical integrator, then propagate for a duration, to an epoch, or until an orbital quantity
reaches a target.

AstroProp and the Enterprise force models are verified against GMAT and Orekit on Earth orbits from
LEO to Molniya, and about the Sun, the Moon, Mars, Phobos and Bennu. Configured the same way, the
tools agree to millimeters in most cases. The
[Verification](https://genastro.github.io/Epicycle/Epicycle/dev/verification/) page gives the cases,
the measured agreement and the known differences.

Use `propagate!` to update a spacecraft's state and epoch. Use `OrbitODEProblem` for a fixed-duration
calculation that returns a result without advancing the spacecraft, or `TrajectoryData` for
repeated state and sensitivity queries along a trajectory.

## Installation

AstroProp is in the Gen Astro registry and its dependencies are in Julia's General registry. Add both
registries once, then install as usual:

```@raw html
<!-- doc-fragment -->
```
```julia
using Pkg
pkg"registry add General https://github.com/GenAstro/GenAstroRegistry.git"
pkg"add AstroProp"
```

Versions through 0.4.0 are also in General. Without the Gen Astro registry, `pkg"add AstroProp"`
installs 0.4.0 and not the latest version.

## Quick Start

This example propagates an Earth-orbiting spacecraft for 1 hour (3600 seconds). It defines the
spacecraft, combines the forces and selects the numerical integrator.

```julia
using AstroEpochs, AstroStates, AstroFrames, AstroUniverse 
using AstroModels, AstroCallbacks, AstroProp

# Spacecraft — define time, state, and physical properties
sat = Spacecraft(
    state=CartesianState([7000.0, 300.0, 0.0, 0.0, 7.5, 0.03]),
    time=Time("2015-09-21T12:23:12", TAI(), ISOT()),
    coord_sys=CoordinateSystem(earth, ICRF()),
    mass=1000.0,
    drag=SphericalDrag(c_d=2.2, drag_area=10.0),
    srp=SphericalSRP(c_r=1.8, srp_area=10.0),
)

# Propagator - define forces, integrator, and propagator
gravity = HarmonicGravity(earth; degree=4, order=0, model=Zonal())
drag    = AtmosphericDrag(earth; model=Exponential())
srp     = SolarRadiationPressure(earth; shadow=DualCone())
forces  = ForceModel(gravity, drag, srp)
integ   = IntegratorConfig(Tsit5(); dt=10.0, reltol=1e-9, abstol=1e-9)
prop    = OrbitPropagator(forces, integ)

# Propagate for 1 hour (3600 seconds)
sol = propagate!(prop, sat, StopAt(sat, PropDurationSeconds(), 3600.0))
```

The call updates `sat` to the end of the propagation and returns the numerical solution in `sol`.
Unless the spacecraft was built with `save_history = false`, the call also appends a history segment.

```julia
println(sol.t[end])                  # elapsed seconds
println(to_posvel(sat))              # final position and velocity
println(length(sat.history))         # recorded history segments
```

Position is in kilometers and velocity is in kilometers per second. The returned `sol.u` states
are in the integration frame: the force model's central body with ICRF axes. The spacecraft's
state is converted back to its own coordinate system after propagation; each history segment
is labelled with the integration frame in which it was recorded.

After `propagate!`, the spacecraft's epoch is in TT about the Earth and TDB about any other body,
whatever scale it started in. See [Time Scale Handling](#Time-Scale-Handling).

## Function Syntax

### propagate!

Propagate one or more spacecraft until a stopping condition is reached.

**Syntax:**

```@raw html
<!-- doc-fragment -->
```
```julia
sol = propagate!(propagator, spacecraft, stops...; direction=:forward, kwargs...)
```

**Parameters:**

- `propagator`: An `OrbitPropagator` containing the force model and integrator configuration
- `spacecraft`: A `Spacecraft` or `Vector{Spacecraft}` to propagate. Spacecraft propagated together must start at the same epoch
- `stops...`: One or more `StopAt` conditions. A call accepts at most one time-based stop. It can
  be combined with quantity stops; the first one reached in the propagation direction ends the
  propagation for every spacecraft in the call
- `direction`: (optional) `:forward` (default), `:backward`, or `:infer` - controls time integration direction
- `kwargs...`: Additional keyword arguments passed to the ODE solver. `saveat` chooses the times kept in the solution and the history, as an interval in seconds or a list of elapsed seconds; the end of the propagation is always kept. A `callback` runs alongside the stops, and `tstops`, a list of elapsed seconds, adds times a step must end at

**Returns:**
- `sol`: the `ODESolution` from the integrator, with elapsed times in seconds and Cartesian states
  in the integration frame. With several spacecraft, each saved state contains all of them in
  the order given to `propagate!`, six numbers each: position followed by velocity

**Common usage patterns:**

```@raw html
<!-- doc-fragment -->
```
```julia
# Single spacecraft, single stop
propagate!(prop, sat, stop)

# Single spacecraft, multiple stops
propagate!(prop, sat, stop1, stop2, stop3)

# Multiple spacecraft, multiple stops
propagate!(prop, [sat1, sat2], stop1, stop2)

# With direction keyword
propagate!(prop, sat, stop; direction=:backward)
```

See also:
- [Force Model Configuration](#Force-Model-Configuration) - Setting up gravitational forces
- [Integrator Selection](#Integrator-Selection) - Choosing integrators and tolerances
- [Stopping Conditions](#Stopping-Conditions) - Stopping on a quantity or a time

## Propagator Configuration

An `OrbitPropagator` combines the forces acting on the spacecraft with the settings used to
integrate its motion.

**Basic setup pattern:**

```@raw html
<!-- doc-fragment -->
```
```julia
# 1. Define the gravitational forces
gravity = PointMassGravity(central_body, (perturbers...,))
forces = ForceModel(gravity)

# 2. Configure the numerical integrator
integ = IntegratorConfig(algorithm; dt=step, reltol=rtol, abstol=atol)

# 3. Create the propagator
prop = OrbitPropagator(forces, integ)
```

### Force Model Configuration

`ForceModel` sums the forces acting on a spacecraft. This configuration uses point-mass gravity
from the Earth, with the Moon and Sun as third bodies:

```julia
forces = ForceModel(PointMassGravity(earth, (moon, sun)))     # the Earth, with the Moon and Sun
```

Gravity fields, drag, solar radiation pressure, tides and relativity, the full models for the
Earth, Mars and the Moon, and how to write a force of your own are on the
[Force Models](force_models.md) page.

### Integrator Selection

AstroProp uses OrdinaryDiffEq integrators. Choose an algorithm and error tolerances to suit the
accuracy and runtime your calculation needs.

#### Common Integrators

**Recommended integrators for orbital mechanics:**

- **`Tsit5()`**: Tsitouras 5th order adaptive method. Good default choice for most applications with moderate accuracy requirements.
- **`Vern7()`**: Verner 7th order method. Balance between Vern9 accuracy and Tsit5 speed.
- **`Vern9()`**: Verner 9th order adaptive method. Higher accuracy for demanding applications like precision orbit determination.

AstroProp exports these three. To use another OrdinaryDiffEq integrator, load its solver package; see the [DifferentialEquations.jl documentation](https://docs.sciml.ai/DiffEqDocs/stable/solvers/ode_solve/#Full-List-of-Methods) for the full list.

#### Integrator Parameters

`IntegratorConfig` sets the initial step and the solver's local error tolerances. These tolerances
do not specify a bound on the final orbit error; check the result at tighter tolerances when the
required accuracy matters.

**`dt`** - Initial/suggested step size (seconds)
- Sets the initial time step for adaptive integrators
- Used by `propagate!`. `TrajectoryData` and `OrbitODEProblem` choose their own first step from the tolerances
- Typical values: 10-60 seconds for LEO, 60-600 seconds for GEO, 86400.0 for interplanetary
- Smaller steps increase computation time but may improve accuracy near discontinuities

**`reltol`** - Relative error tolerance
- Scales the local error estimate relative to the state components
- Typical values: `1e-9` to `1e-12` for high-precision work, `1e-6` to `1e-9` for general use
- Smaller values = higher accuracy but slower computation

**`abstol`** - Absolute error tolerance  
- Sets the absolute scale for the local error estimate, especially near zero
- Typical values: `1e-9` to `1e-12` for position/velocity
- Applies in the units of each integrated component: km for position and km/s for velocity.
  `reltol` is dimensionless, so matching their numeric values is a choice, not a requirement

**Example configurations:**

```julia
# Fast propagation (lower accuracy)
integ_fast = IntegratorConfig(Tsit5(); dt=60.0, reltol=1e-6, abstol=1e-6)

# Standard propagation (good balance)
integ_standard = IntegratorConfig(Tsit5(); dt=10.0, reltol=1e-9, abstol=1e-9)

# High-precision propagation
integ_precise = IntegratorConfig(Vern9(); dt=10.0, reltol=1e-12, abstol=1e-12)
```

!!! tip "Starting Point"
    If you're unsure, start with `Tsit5()` with `dt=10.0`, `reltol=1e-9`, and `abstol=1e-9`. Adjust based on your accuracy requirements and performance needs.

## Stopping Conditions

A quantity stop ends propagation when an orbital quantity reaches a target. A time-based stop
ends it after a duration or at an epoch. A `propagate!` call accepts at most one time-based stop;
it can be combined with quantity stops, and the first one reached ends the propagation.

### Stopping on a Quantity

`StopAt(quantity, subject, deps...; equals, direction)` stops propagation when a quantity of the
spacecraft reaches `equals`. Use a function from AstroCallbacks, such as `position_dot_velocity`,
`position_z` or `position_magnitude`, or a function of your own that takes the spacecraft as its
first argument.

A coordinate system after the subject evaluates the quantity in that system. For example,
`position_z` with `EarthMJ2000Ec` stops at the ecliptic plane rather than the equator.

`direction = 1` selects an increasing crossing, `-1` a decreasing one, and `0`, the default,
either. Increasing means increasing with time, so `direction = 1` on `position_dot_velocity`
selects periapsis whether you propagate forward or backward. A propagation that starts on the
event goes on to the next one, so repeating a periapsis stop moves one orbit each time.

A quantity may use more than one spacecraft, such as the separation of two. Each spacecraft
it reads must be included in the `propagate!` call.

A stop on an angle, such as `true_anomaly` or `raan`, is reached in any turn: `equals = -0.1` and `equals = 2π - 0.1` are the same stop. For a custom cyclic quantity, declare the cycle length in the quantity's own units:

```julia
using EpicycleBase

argument_of_latitude(sat) = argument_of_periapsis(sat) + true_anomaly(sat)    # rad
EpicycleBase.cycle(::typeof(argument_of_latitude)) = 2π
propagate!(prop, sat, StopAt(argument_of_latitude, sat; equals = 1.0))
```

An angle must be defined on the orbit to stop on it. True anomaly is not on a circular orbit, nor `raan` on an equatorial one.

```julia
# Periapsis and apoapsis: r·v reaches zero, increasing and decreasing
propagate!(prop, sat, StopAt(position_dot_velocity, sat; equals = 0.0, direction = 1))
println(get_state(sat, Keplerian()))     # the orbit at periapsis
propagate!(prop, sat, StopAt(position_dot_velocity, sat; equals = 0.0, direction = -1))

# A radius of 7000 km, crossed in either direction
propagate!(prop, sat, StopAt(position_magnitude, sat; equals = 7000.0))

# The ascending node on the ecliptic; the quantity is evaluated in EarthMJ2000Ec axes
propagate!(prop, sat, StopAt(position_z, sat, EarthMJ2000Ec; equals = 0.0, direction = 1))
position_z(sat, EarthMJ2000Ec)     # zero at the stop
```

The default detection checks the quantity and its rate of change at the ends of each integration
step. It finds a quantity that crosses the target and returns within one step, such as a radius
just above periapsis. It can miss a quantity that turns more than once within a step.

Use `detection = :continuous` to also check points inside every step. It is slower.

```julia
StopAt(position_magnitude, sat; equals = 7000.1, detection = :continuous)
```

Time-based stops, below, take a duration or an epoch rather than a quantity.

### Time-Based Stopping Conditions

Time-based stops allow propagation for a specified duration or until an absolute epoch:

**Elapsed Time Stops:**

```julia
# Propagate forward for 3600 seconds
propagate!(prop, sat, StopAt(sat, PropDurationSeconds(), 3600.0))

# Propagate forward for 2.5 days
propagate!(prop, sat, StopAt(sat, PropDurationDays(), 2.5))

# Propagate backward for 1 hour (negative duration)
propagate!(prop, sat, StopAt(sat, PropDurationSeconds(), -3600.0); direction=:infer)
```

**Absolute Time Stops:**

```julia
# Propagate to a future epoch
sat = Spacecraft(
    time=Time("2015-09-21T12:23:12", TAI(), ISOT()),
    mass=1000.0,
    drag=SphericalDrag(c_d=2.2, drag_area=10.0),
    srp=SphericalSRP(c_r=1.8, srp_area=10.0),
)
target = Time("2015-09-22T12:00:00", UTC(), ISOT())
propagate!(prop, sat, StopAt(sat, target))

# Propagate backward to a past epoch
past = Time("2015-09-20T12:00:00", UTC(), ISOT())
propagate!(prop, sat, StopAt(sat, past); direction=:infer)
```

The target epoch can be in any time scale.

**A duration a solver can vary:**

A duration stop's length is the quantity [`duration`](@ref), so a targeter can vary how long a
coast lasts. Build the stop once and give the same stop to `propagate!` and to `Vary`:

```julia
coast = StopAt(sat, PropDurationSeconds(), 1500.0)
duration(coast)                       # 1500.0, in the stop's own units
Event(name = "Coast", event = () -> propagate!(prop, sat, coast),
      vars  = [Vary(duration, coast; lower_bound = 100.0, upper_bound = 4000.0)],
      funcs = [Constraint(position_magnitude, sat; equals = 7050.0)])
```

To vary when a sequence starts rather than how long it coasts, vary the spacecraft's epoch; see
`Vary` in AstroSolve.

!!! warning "Time-Based Direction Parameter"
    Time-based stopping conditions must use `direction=0` (the default). The event crossing direction concept does not apply to time-based stops. Use the `direction` keyword on `propagate!()` to control backward vs forward propagation.

## Direction Keywords

The `propagate!()` function accepts a `direction` keyword to control time integration:

- **`:forward`** (default): Integrate forward in time. This is the most common case.
- **`:backward`**: Integrate backward in time explicitly.
- **`:infer`**: Automatically infer direction from the time-based stop condition.

Use `:infer` when the sign of a duration may change, for example during optimization:

```julia
# A duration whose sign a solver may change, here negative
duration = -1000.0

# Using :infer allows the sign to determine direction automatically
propagate!(prop, sat, StopAt(sat, PropDurationSeconds(), duration); direction=:infer)
```

**Direction Sign Semantics:**

For `PropDurationSeconds` and `PropDurationDays`, the sign of the duration encodes the propagation direction:
- Positive duration: Forward propagation
- Negative duration: Backward propagation

With `direction = :infer`, a changed duration sign selects the propagation direction. Without a
time-based stop, `:infer` defaults to forward propagation.

**Conflict Detection:**

AstroProp validates that explicit directions don't contradict duration signs:

```@raw html
<!-- doc-fragment -->
```
```julia
# These cause errors:
propagate!(prop, sat, StopAt(sat, PropDurationSeconds(), -100.0); direction=:forward)  # Error!
propagate!(prop, sat, StopAt(sat, PropDurationDays(), 2.0); direction=:backward)      # Error!

# These are valid:
propagate!(prop, sat, StopAt(sat, PropDurationSeconds(), -100.0); direction=:backward) # ✓
propagate!(prop, sat, StopAt(sat, PropDurationSeconds(), -100.0); direction=:infer)    # ✓
propagate!(prop, sat, StopAt(sat, PropDurationSeconds(), 100.0); direction=:forward)   # ✓
```

## Multiple Spacecraft

Spacecraft propagated together must start at the same epoch. This example uses `prop` from the
quick start and stops when either spacecraft reaches its specified event. Both spacecraft advance
to that event's epoch.

```julia
# Propagate multiple spacecraft with multiple stopping conditions
sc1 = Spacecraft(state=CartesianState([7000.0, 300.0, 0.0, 0.0, 7.5, 0.03]),
                 time=Time("2015-09-21T12:23:12", TAI(), ISOT()),
                 mass=1000.0, drag=SphericalDrag(c_d=2.2, drag_area=10.0),
                 srp=SphericalSRP(c_r=1.8, srp_area=10.0))
sc2 = Spacecraft(state=CartesianState([6800.0, 0.0, 100.0, 0.2, 7.8, 0.05]),
                 time=Time("2015-09-21T12:23:12", TAI(), ISOT()),
                 mass=1000.0, drag=SphericalDrag(c_d=2.2, drag_area=10.0),
                 srp=SphericalSRP(c_r=1.8, srp_area=10.0))
stop_sc1_node = StopAt(position_z, sc1; equals = 0.0)
stop_sc2_periapsis = StopAt(position_dot_velocity, sc2; equals = 0.0, direction = 1)
sol_multi = propagate!(prop, [sc1, sc2], stop_sc1_node, stop_sc2_periapsis)
```

Each saved state in `sol_multi.u` holds both spacecraft in the order given, six numbers each.
For this call, `sol_multi.u[end][1:6]` is `sc1` and `sol_multi.u[end][7:12]` is `sc2`, expressed
in the integration frame. The spacecraft objects themselves retain their own coordinate systems.

## Fixed-Duration Results and Sensitivities

`OrbitODEProblem` runs for a fixed duration in seconds. It does not take `StopAt` conditions.
Solving it returns a `PropagationResult` without changing the input spacecraft's state or epoch.
Set `stm = STMConfig(Φ = true)` to propagate the 6×6 state transition matrix, and `dense = true`
to retain the numerical solution for interpolation.

This example uses `prop` from the quick start and a fresh spacecraft:

```julia
sc = Spacecraft(
    state=CartesianState([7000.0, 300.0, 0.0, 0.0, 7.5, 0.03]),
    time=Time("2015-09-21T12:23:12", TAI(), ISOT()),
    coord_sys=CoordinateSystem(earth, ICRF()),
    mass=1000.0,
    drag=SphericalDrag(c_d=2.2, drag_area=10.0),
    srp=SphericalSRP(c_r=1.8, srp_area=10.0),
)
result = solve(OrbitODEProblem(prop, sc; duration_s=3600.0,
                              stm=STMConfig(Φ=true), dense=true))
println(result.y_final)
println(size(result.Φ))
```

`y_final` is in the spacecraft's coordinate system. Dense output requires the spacecraft to be
in the integration frame. An STM or parameter sensitivities require ICRF-compatible axes;
an origin change alone is allowed. See [`OrbitODEProblem`](@ref), [`STMConfig`](@ref) and
[`PropagationResult`](@ref) for details.

## Querying a Trajectory

Use `TrajectoryLayout` to associate spacecraft with propagators, then construct `TrajectoryData`
over the interval you want to query. Include the initial spacecraft state in `varied` to retain
its sensitivities. The spacecraft is not advanced by constructing or querying the trajectory.

This example continues with `sc` and `prop` from the fixed-duration example:

```julia
using EpicycleBase: ModelVariable

layout = TrajectoryLayout(sc => prop; varied=[ModelVariable(sc, PosVel())])
trajectory = TrajectoryData(layout, sc.time.tt + 3600.0 / 86400.0)
query_time = sc.time.tt + 1800.0 / 86400.0
println(state(trajectory, sc, query_time))
println(size(sensitivity(trajectory, sc, query_time)))
```

Trajectory states are returned in each propagator's integration frame. Queries at an impulsive
event can select `side = :before` or `:after`. See [`TrajectoryLayout`](@ref),
[`TrajectoryData`](@ref) and [`ImpulseEvent`](@ref). Do not change a layout's lists after building
a trajectory from it.

## Time Scale Handling

Orbits are integrated in Terrestrial Time (TT) about the Earth and in Barycentric Dynamical Time
(TDB) about any other body. The central body of the force model decides which. Spacecraft epochs and
`StopAt` targets can be in any time scale, and AstroProp converts them. After `propagate!`, the
spacecraft's epoch is in the integration scale, whatever scale it started in.

## Reference

Every public name AstroProp defines, with its full signature, is in the [API Reference](api.md). The forces and
their models are described on the [Force Models](force_models.md) page.

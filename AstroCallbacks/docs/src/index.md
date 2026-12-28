```@meta
CurrentModule = AstroCallbacks
```

# AstroCallbacks

The AstroCallbacks package provides interfaces for reading and writing
spacecraft, maneuver, and celestial-body quantities among others. Sometimes these are
simple interfaces to simply get and set properties on structs.  Other times, 
they enable computing more complex quantities; for example the right ascension of the outgoing asymptote
of a spacecraft in a desired coordinate system. These quantities are used
throughout Epicycle: AstroProp uses them for stopping conditions, AstroSolve uses them for
optimization/estimation variables and
constraints, and reporting and plotting tools use them for data export and visualization.

## Installation

AstroCallbacks is in the Gen Astro registry and its dependencies are in Julia's General registry. Add both
registries once, then install as usual:

```julia
using Pkg
pkg"registry add General https://github.com/GenAstro/GenAstroRegistry.git"
pkg"add AstroCallbacks"
```

Versions through 0.4.0 are also in General. Without the Gen Astro registry, `pkg"add AstroCallbacks"`
installs 0.4.0 and not the latest version.

## Quick Start

The examples below compute orbital elements in different coordinate systems, compute maneuver and body quantities, set a quantity on a spacecraft and on a maneuver, and define a quantity held unapplied, the way `StopAt` and `Constraint` take it.

```julia
using AstroCallbacks, AstroModels, AstroStates, AstroEpochs, AstroFrames, AstroUniverse, AstroManeuvers

# Create a Spacecraft first
sat = Spacecraft(state = CartesianState([7000.0, 300.0, 1200.0, -0.4, 7.4, 0.9]),
                 time  = Time("2024-01-01T12:00:00", UTC(), ISOT()))

# Compute quantities of the spacecraft in the spacecraft's coordinates
semi_major_axis(sat)
eccentricity(sat)
inclination(sat)
position_magnitude(sat)

# Compute quantities of the spacecraft in different (in this case built-in) Coordinates
inclination(sat, EarthMJ2000Ec)
raan(sat, EarthMJ2000Ec)
position_z(sat, EarthMJ2000Ec)
velocity_magnitude(sat, EarthFixed) 

# Compute quantities of a maneuver and a celestial body
toi = ImpulsiveManeuver(axes = VNB(), element1 = 0.5)
delta_v(toi)                             # km/s, in the maneuver's axes
gravitational_parameter(earth)           # km³/s²

# Set quantities, which holds the rest of the representation the value belongs to
semi_major_axis!(sat; to = 7200.0)
inclination!(sat, EarthMJ2000Ec; to = deg2rad(30.0))
delta_v!(toi; to = [0.5, 0.0, 0.0])

# Define a quantity held unapplied for later execution
# This is used for constraints and where execution should be deferred 
# to the desired point in a simulation.  
q = Calc(inclination, sat, EarthMJ2000Ec)
q()
```

## Quantities Overview

A quantity in Epicycle is a function of the thing it describes rather than a method on it. Where an object-oriented library would offer `sat.getSMA()` and `sat.setSMA(value)`, Epicycle reads a spacecraft's semi-major axis with `semi_major_axis(sat)` and sets it with `semi_major_axis!(sat; to = value)`. The `!` is the Julia convention marking a function that changes one of its arguments. Written this way, a new spacecraft or state type supplies its own `semi_major_axis` and every script that already calls that name keeps working, with no change to Epicycle and no recompilation of the original struct.

In Epicycle, a quantity like `semi_major_axis` is a function of a subject, such as a `Spacecraft` named `sat` (i.e. `semi_major_axis(sat)`).  A subject may be a `Spacecraft`, a maneuver, or a
`CelestialBody` for example. Frame-dependent quantities accept a coordinate system after the
subject, as in `inclination(sat, EarthMJ2000Ec)`; without one, they use the
subject's coordinate system.

A settable quantity is set with its name followed by `!`, with the value as the keyword `to`: `semi_major_axis!(sat; to = 7200.0)`. `is_settable(subject, quantity)` answers whether a pair can be written.

Every quantity takes its subject first. Quantities that depend on a frame take an optional coordinate system second, and an optional `params` third for an orbit-relative coordinate system whose origin does not carry the reference orbit.  The table below illustrates a few built-in quantities. 

| Quantity | Subject | Units | Takes a coordinate system | Settable |
|---|---|---|---|---|
| `position_vector`, `velocity_vector` | spacecraft or coordinate | km, km/s | yes | on a spacecraft |
| `position_x`, `position_y`, `position_z` | spacecraft or coordinate | km | yes | on a spacecraft |
| `position_magnitude`, `velocity_magnitude` | spacecraft or coordinate | km, km/s | yes | on a spacecraft |
| `position_dot_velocity` | spacecraft or coordinate | km²/s | yes | no |
| `semi_major_axis` | spacecraft or coordinate | km | yes | on a spacecraft |
| `eccentricity` | spacecraft or coordinate | none | yes | on a spacecraft |
| `inclination`, `raan`, `argument_of_periapsis`, `true_anomaly` | spacecraft or coordinate | rad | yes | on a spacecraft |
| `mean_long_sma` | spacecraft or coordinate | km | no; always Earth's true equator of date; Earth orbits only | on a spacecraft |
| `outgoing_rla` | spacecraft or coordinate on a hyperbolic orbit | rad | yes | no |
| `state` | spacecraft or coordinate | km, km/s | no | on a spacecraft |
| `epoch` | spacecraft or coordinate | `Time` | no | on a spacecraft |
| `delta_v` | maneuver | km/s | no | yes |
| `delta_v_magnitude` | maneuver | km/s | no | yes |
| `gravitational_parameter` | celestial body | km³/s² | no | yes |

For a complete list of implemented quantities (you can easily write your own don't forget!) you can use the quantities function as illustrated below.

```julia
# List the quantities implemented for various structs
quantities(Spacecraft)
quantities(ImpulsiveManeuver)
quantities(CelestialBody)
```

!!! note "Extensible Property Access"

    A struct's fields are always reachable directly, as `sat.state`, and a mutable field can be
    assigned with `sat.state = value`. Reaching a value that way is fixed by how the struct was
    defined, so it cannot be extended without editing Epicycle itself. The quantity functions,
    `inclination(sat)` and `inclination!(sat; to = value)`, are the extension point: a third party
    adds a method for their own type and the core structs stay as they are.

## Using Quantities

The examples below illustrate how to evaluate and set various quantities on different structs such as `Spacecraft`, and `ImpulsiveManeuver`.

```julia
using AstroCallbacks, AstroModels, AstroStates, AstroEpochs, AstroFrames, AstroManeuvers

# Create the spacecraft
sat = Spacecraft(state = CartesianState([7000.0, 300.0, 1200.0, -0.4, 7.4, 0.9]),
                 time  = Time("2024-01-01T12:00:00", UTC(), ISOT()))

# Read the semi-major axis in the spacecraft's own coordinate system
semi_major_axis(sat)                            # km

# Read the inclination in EarthMJ2000Ec
inclination(sat, EarthMJ2000Ec)                 # rad

# Set the semi-major axis, holding the other five orbital elements
semi_major_axis!(sat; to = 7200.0)
semi_major_axis(sat)                            # 7200.0

# Set the inclination as expressed in EarthMJ2000Ec
inclination!(sat, EarthMJ2000Ec; to = deg2rad(30.0))
inclination(sat, EarthMJ2000Ec)                 # 0.5236

# Replace the whole state
state!(sat; to = [7000.0, 0.0, 0.0, 0.0, 7.5, 0.0])

# Set the delta-v on an impulsive maneuver
toi = ImpulsiveManeuver(axes = VNB())
delta_v!(toi; to = [0.5, 0.0, 0.0])             # km/s, in the maneuver's axes
delta_v_magnitude(toi)                          # 0.5

# Ask whether a subject and quantity pair can be written
is_settable(sat, semi_major_axis)               # true
is_settable(sat, position_dot_velocity)         # false
```

## Writing your own Quantity

A quantity is a plain Julia function whose first argument is its subject. There is nothing to
register and no type to subclass: once the function exists, `StopAt`, `Constraint`, `Vary` and
`history` take it the way they take a shipped quantity. A few one-line declarations give it what
the shipped quantities carry: a name, a unit, a period, and a way to set it.

The example below builds the argument of latitude, u = ω + ν, the angle from the ascending node to
the spacecraft, which Epicycle does not ship.

### Read it

```julia
argument_of_latitude(sc, cs) = mod2pi(argument_of_periapsis(sc, cs) + true_anomaly(sc, cs))
argument_of_latitude(sc)     = argument_of_latitude(sc, frame_of(sc))

argument_of_latitude(sat)                  # in the spacecraft's own coordinate system
argument_of_latitude(sat, EarthMJ2000Ec)   # in another one
```

The coordinate system as the second argument makes the quantity frame-aware. Because it is built
from quantities that are frame-aware already, it is read correctly in any coordinate system.
Leave the subject's type unannotated: `history` calls the quantity on each recorded sample, which
is not a `Spacecraft`.

### Describe it

```julia
AstroCallbacks.label(::typeof(argument_of_latitude))        = "Argument of latitude"
AstroCallbacks.unit(::typeof(argument_of_latitude))         = "rad"
AstroCallbacks.cycle(::typeof(argument_of_latitude))        = 2π
AstroCallbacks.subject_type(::typeof(argument_of_latitude)) = Spacecraft
```

Each declaration is optional, and each adds one thing.

- `label` names the quantity in reports, in the solver's status display and in error messages.
  A collocation phase also uses it to recognize the function as a quantity, so that
  `Constraint(argument_of_latitude, phase; at = Final(), ...)` reads it from the endpoint state.
- `unit` is shown beside its values in the solver's status display. It is written
  `AstroCallbacks.unit` because it is not exported; Unitful exports a `unit` as well.
- `cycle` declares that the value wraps, here every 2π. A stop needs it. Without it,
  `StopAt(argument_of_latitude, sat; equals = 0.1)` started at u = 6.0 treats the jump from 2π to
  0 as a crossing and stops there, instead of at 0.1.
- `subject_type` lists the quantity in `quantities(Spacecraft, Main)`.

### Set it

```julia
argument_of_latitude!(sc, cs; to) =
    true_anomaly!(sc, cs; to = to - argument_of_periapsis(sc, cs))
argument_of_latitude!(sc; to) = argument_of_latitude!(sc, frame_of(sc); to = to)
AstroCallbacks.set_quantity!(sc::Spacecraft, ::typeof(argument_of_latitude), cs...; to) =
    argument_of_latitude!(sc, cs...; to = to)

argument_of_latitude!(sat; to = 1.0)       # moves true anomaly; the other elements are held
is_settable(sat, argument_of_latitude)     # true
```

The setter, `argument_of_latitude!`, is what a user calls. The `set_quantity!` method is what a
solver calls, so it is what lets `Vary` change the quantity. It takes the same coordinate system
argument as the reader.

### Use it

```julia
# Stop at u = 0.1, past the wrap at 2π
propagate!(prop, sat, StopAt(argument_of_latitude, sat; equals = 0.1))

# Read it over the recorded history
t, u = history(Calc(epoch, sat), Calc(argument_of_latitude, sat))

# Let a solver change it: find the descending node, where u = π
Event(name = "Node", event = () -> nothing,
      vars  = [Vary(argument_of_latitude, sat; guess = 2.5, lower_bound = 1.0, upper_bound = 4.0)],
      funcs = [Constraint(position_z, sat; equals = 0.0)])
```

### A quantity that is not computed from the state

A quantity can read any property of its subject, such as the drag area:

```julia
drag_area(sc) = sc.drag.drag_area
drag_area!(sc::Spacecraft; to::Real) =
    (sc.drag = SphericalDrag(c_d = sc.drag.c_d, drag_area = to); sc)
AstroCallbacks.set_quantity!(sc::Spacecraft, ::typeof(drag_area); to) = drag_area!(sc; to = to)
```

It works in `StopAt`, `Constraint` and `Vary`, but not in `history`. A history records each
sample's epoch, position, velocity and coordinate system, and not the spacecraft's properties.

## Defining a quantity for later evaluation

There are times when you need to define a quantity to be evaluated later. For example, you may want to report a quantity or plot it during or after a simulation. The code `inclination(sat)` computes the quantity at the point where it appears in the code. A `Calc` allows you to define a quantity to be evaluated later for use in stopping conditions, plots, reports, solver variables, and constraints.

`Calc(quantity, subject, deps...)` holds a quantity together with its subject and coordinate system, unapplied. Calling it evaluates the quantity. 

```julia

# Define a calc for a Spacecraft's Z-component of postion in EarthMJ2000Ec coordinates
sat = Spacecraft()
q = Calc(position_z, sat, EarthMJ2000Ec)

# Evaluate the calc
q()                                  

# Apply the the same quantity and frame to a different Spacecraft
other = Spacecraft(state = CartesianState([0.0, 7000.0, 0.0, -5.3, 0.0, 5.3]),
                   time  = Time("2024-01-01T12:00:00", UTC(), ISOT()))
reapply(q, other)                    
```

```@index
```

## API Reference

```@autodocs
Modules = [AstroCallbacks]
Order = [:type, :function, :macro, :constant]
Public = true
Private = false
```

```@meta
CurrentModule = AstroModels
```

# AstroModels

The AstroModels package contains models of the physical objects in a space system: spacecraft, ground station, and their hardware. Other packages such as AstroProp and AstroSolve use these models to propagate, optimize, and estimate trajectories.

The Spacecraft model contains properties such as time, state, physical properties like drag and SRP, and attached hardware such as transponders.

The GroundStation model contains properties such as location, minimum elevation, displacement under tidal loading, and atmospheric properties used in media corrections.

Measurement models, in which a spacecraft and stations take part, are in AstroSolve.

## Installation

AstroModels and the other Epicycle packages are in the Gen Astro registry, and their third-party
dependencies are in Julia's General registry. Add both registries once, then install as usual:

```julia
using Pkg
pkg"registry add General https://github.com/GenAstro/GenAstroRegistry.git"
pkg"add AstroModels"
```

Versions through 0.2.0 are also in General. Without the Gen Astro registry, `pkg"add AstroModels"`
installs 0.2.0 and not the latest version.

## Quick Start

The example below creates a spacecraft and reads back its state and mass.

```julia
using AstroModels, AstroStates, AstroEpochs, AstroFrames, AstroUniverse

# Create a spacecraft
epoch = Time("2015-09-21T12:23:12", TAI(), ISOT())
sc = Spacecraft(
    state = CartesianState([7000.0, 300.0, 0.0, 0.0, 7.5, 0.03]),
    time = epoch,
    mass = 1000.0,
    coord_sys = CoordinateSystem(earth, ICRF()),
    name = "MySat"
)

# Read the state as a position and velocity vector
to_posvel(sc)       # [7000.0, 300.0, 0.0, 0.0, 7.5, 0.03]

# Read the mass
total_mass(sc)      # 1000.0
```

The example below creates a ground station and checks whether a position is visible from it.

```julia
using AstroModels, AstroEpochs, AstroUniverse

# Create a ground station from geodetic coordinates in degrees and km
station = GroundStation(
    name = "DSS-14",
    body = earth,
    latitude = 35.4267,
    longitude = -116.89,
    altitude = 1.0,
    min_elevation = 10.0
)

# Station position and velocity in GCRF at an epoch
epoch = Time("2015-09-21T12:23:12", TAI(), ISOT())
r_station, v_station = get_state(station, epoch)

# Elevation in degrees and visibility of a GCRF position 10% out along the station's geocentric
# radius. That is close to overhead but not exactly, because the local vertical is geodetic.
r = 1.1 * r_station
elevation(station, r, epoch)     # 89.82
is_visible(station, r, epoch)    # true
```

## Contents

- [Spacecraft](spacecraft.md): state, epoch, coordinate system, mass, drag and SRP geometry,
  transponders and CAD model.
- [Trajectory History](history.md): the recorded trajectory, and reading it back at any time with
  `state_at` and `coverage`.
- [Ground Station](ground_station.md): placement, state, elevation and visibility, with the
  [displacement](ground_station_displacement.md) and
  [atmospheric delay](ground_station_delay.md) models a station carries.
- [Solve-for Parameters](solve_for.md): the quantities an estimator can solve for, and how a
  model declares one.
- [Reference](reference.md): every exported name, with its docstring.

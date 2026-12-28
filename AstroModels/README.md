# AstroModels

AstroModels contains models of the physical objects in a space system: spacecraft, ground stations and their hardware.

- `Spacecraft`: orbital state, epoch, mass, tracking identifiers, drag and SRP geometry, and recorded history.
- `SpacecraftHistory`: segmented trajectory storage, with `state_at` for evaluating a state and `coverage` for its covered intervals.
- `GroundStation`: a geodetic or body-fixed location, with displacement, troposphere and ionosphere models.
- Solve-for parameters for spacecraft geometry.

Models accept ForwardDiff dual numbers.

## Installation

Add the registries, then install AstroModels:

```julia
using Pkg
pkg"registry add General https://github.com/GenAstro/GenAstroRegistry.git"
pkg"add AstroModels"
```

General is listed because it supplies dependencies and Julia adds it automatically only when no registry is present.

## Usage

Full documentation is available.

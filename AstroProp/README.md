# AstroProp

AstroProp propagates spacecraft orbits about the Earth, the Moon, Mars, the Sun or any other body you define. The forces include point-mass, third-body and spherical harmonic gravity, atmospheric drag, solar radiation pressure, solid tides and relativity, and you can write your own. Some models require `EpicycleEnterprise`. Propagation runs for a duration, to an epoch, or until an orbital quantity reaches a target, using the numerical integrators in OrdinaryDiffEq.jl. Several spacecraft can be propagated together.

AstroProp and the Enterprise force models are verified against GMAT and Orekit on Earth orbits from LEO to Molniya, and about the Sun, the Moon, Mars, Phobos and Bennu. Configured the same way, the tools agree to millimeters in most cases.

## Installation

Add the registries, then install AstroProp:

```julia
using Pkg
pkg"registry add General https://github.com/GenAstro/GenAstroRegistry.git"
pkg"add AstroProp"
```

General is listed because it supplies dependencies and Julia adds it automatically only when no registry is present.

## Usage

Full documentation is available.

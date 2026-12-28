```@meta
CurrentModule = AstroManeuvers
```

# AstroManeuvers

The AstroManeuvers module provides utilities and functions for orbital maneuver calculations in astrodynamics applications. The module includes impulsive maneuver models and functions for applying maneuvers to spacecraft objects.

## Installation

AstroManeuvers is in the Gen Astro registry and its dependencies are in Julia's General registry. Add both
registries once, then install as usual:

```julia
using Pkg
pkg"registry add General https://github.com/GenAstro/GenAstroRegistry.git"
pkg"add AstroManeuvers"
```

Versions through 0.2.0 are also in General. Without the Gen Astro registry, `pkg"add AstroManeuvers"`
installs 0.2.0 and not the latest version.

## Quick Start

Apply an impulsive orbital maneuver:

```julia
using AstroModels, AstroManeuvers
m = ImpulsiveManeuver(axes=Inertial(), 
                      Isp=300.0, 
                      element1=0.01, 
                      element2=0.0, 
                      element3=0.0)

sc = Spacecraft()
maneuver!(sc, m)
```

## Table of Contents

```@index
```

## API Reference

```@autodocs
Modules = [AstroManeuvers]
Public  = true
Private = false
Order = [:type, :function, :macro, :constant]
```






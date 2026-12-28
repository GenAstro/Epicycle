# Coordinate System

The `coord_sys` field is the `CoordinateSystem` the spacecraft's state is expressed in: an
origin and a set of axes. The origin is usually a celestial body; it may also be another
spacecraft. The default is Earth-centred ICRF.

```julia
using AstroModels, AstroFrames, AstroUniverse

sc = Spacecraft(coord_sys = CoordinateSystem(earth, ICRF()))   # the default
sc = Spacecraft(coord_sys = CoordinateSystem(mars, ICRF()))
sc = Spacecraft(coord_sys = CoordinateSystem(moon, ICRF()))
```

The origin and axes are the coordinate system's fields:

<!-- doc-continue -->
```julia
sc.coord_sys.origin   # a CelestialBody
sc.coord_sys.axes     # an AbstractAxes
```

A state conversion that needs a gravitational parameter, such as Cartesian to Keplerian,
takes it from the origin. If the origin has none, as a spacecraft does not, the conversion
raises an `ArgumentError`.

## Expressing the State in Another Coordinate System

`CartesianState(sc, cs)` returns the spacecraft's Cartesian state in the coordinate system
`cs`, applying the rotation between the axes and, when the origins differ, the translation
between them at the spacecraft's epoch. The spacecraft is unchanged.

<!-- doc-continue -->
```julia
fixed = CartesianState(sc, CoordinateSystem(earth, ITRF()))
```

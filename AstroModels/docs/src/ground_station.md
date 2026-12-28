# Ground Station

A `GroundStation` is a fixed site on a body, from which a spacecraft is tracked. Only Earth is
supported today, so `body = earth`. Give its location as geodetic latitude and longitude in
degrees and altitude in km above the reference ellipsoid, or as a body-fixed position in km.
The ellipsoid's equatorial radius and flattening come from the body.

```julia
using AstroModels, AstroUniverse, AstroEpochs, AstroFrames

madrid = GroundStation(name = "DSS-63", body = earth,
                       latitude = 40.43, longitude = -4.25, altitude = 0.8,
                       min_elevation = 10.0)
```

The constructor also accepts:

- `tracking_ids`: the station as its tracking files name it, one identifier or several,
  for example `tracking_ids = 14`. Integers or text are kept as text, and an identifier with leading
  zeros, such as `"00236"`, is given as text; the default is `String[]`.
- `position`: a body-fixed `[x, y, z]` position in km, given in place of `latitude`,
  `longitude` and `altitude`. The constructor computes those coordinates from it against
  `reference`. The default is `nothing`, so the geodetic coordinates must be supplied.
- `min_elevation`: the elevation cutoff for visibility, in degrees; -90 by default, so every
  position with a line of sight is visible.
- `reference`: the shape latitude and altitude are measured against; `Ellipsoid()` by default.
- `displacements`, `troposphere`, `ionosphere`: the models described under
  [Models a Station Carries](@ref).

A station can also be constructed from a catalogue's body-fixed position:

<!-- doc-continue -->
```julia
wettzell = GroundStation(name = "Wettzell", body = earth,
                         position = [4075.53, 931.78, 4801.62], min_elevation = 10.0)
```

Give either `position` or all three geodetic coordinates, not both. The constructor raises
an `ArgumentError` for a latitude outside [-90°, 90°], a `min_elevation` outside
[-90°, 90°), a nonfinite longitude or altitude, or a body other than Earth.

## State

`get_state` returns the station's position and velocity in km and km/s, in GCRF by default or
in any axes named by the `axes` keyword. In body-fixed axes the velocity is zero; in inertial
axes it is the velocity the Earth's rotation gives the site.

<!-- doc-continue -->
```julia
epoch = Time("2020-06-01T00:00:00", UTC(), ISOT())

r, v = get_state(madrid, epoch)                             # GCRF
r_fixed, v_fixed = get_state(madrid, epoch; axes = ITRF())  # v_fixed is zero
```

## Elevation and Visibility

`elevation` returns the angle in degrees of a GCRF position above the station's horizon, the
plane normal to the geodetic vertical. `is_visible` compares it with the station's
`min_elevation`.

<!-- doc-continue -->
```julia
elevation(madrid, 1.05 .* r, epoch)     # 89.8: nearly overhead; the geocentric and geodetic
                                        # verticals differ at 40° latitude
is_visible(madrid, 1.05 .* r, epoch)    # true
is_visible(madrid, -r, epoch)           # false: the far side of Earth
```

## Models a Station Carries

Three keyword arguments attach models to a station, each with a default that applies no
correction:

- `displacements`: models of the motion of the reference point with the Earth's crust. See
  [Displacement](ground_station_displacement.md).
- `troposphere` and `ionosphere`: models of the signal delay through the atmosphere. See
  [Atmospheric Delay](ground_station_delay.md).

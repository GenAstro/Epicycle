# Mass

A spacecraft carries its total mass in kg, set at construction and read with `total_mass`. The
field is private: `sc.mass` throws. There is no setter either; mass changes only when a
maneuver is applied.

```julia
using AstroModels

sc = Spacecraft(mass = 1500.0)
total_mass(sc)      # 1500.0
```

Mass, the state elements and the epoch's Julian day parts together set the spacecraft's
numeric type; see [Numeric Type](spacecraft.md#Numeric-Type). The drag and SRP coefficients
are not part of this promotion. They belong to the geometries in the `drag` and `srp` fields;
see [Drag and SRP Geometry](spacecraft_geometry.md).

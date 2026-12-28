# Drag and SRP Geometry

The `drag` and `srp` fields hold what the atmospheric drag and solar radiation pressure forces
need to know about the spacecraft's shape: a reference area and a coefficient. Each is
`nothing` by default, and a force that needs one raises an error if it is missing.

`SphericalDrag` and `SphericalSRP` are the isotropic models: one constant coefficient and one
constant area each. Coefficients are dimensionless, areas in m².

```julia
using AstroModels

sc = Spacecraft(
    drag = SphericalDrag(c_d = 2.2, drag_area = 4.0),
    srp  = SphericalSRP(c_r = 1.3, srp_area = 4.0)
)
```

## Coefficients

The drag coefficient and the reflectivity coefficient are read and written through the
spacecraft, so an estimator can treat them as parameters without knowing the geometry:

<!-- doc-continue -->
```julia
drag_coefficient(sc)                 # 2.2
drag_coefficient!(sc; to = 2.4)      # the area is unchanged
srp_coefficient(sc)                  # 1.3
srp_coefficient!(sc; to = 1.5)
```

`drag_coefficient(sc)` on a spacecraft with no drag geometry raises an `ArgumentError`, and
likewise for SRP. Both coefficients are solve-for parameters; see
[Solve-for Parameters](solve_for.md).

## Adding a Geometry

A higher-fidelity geometry is a subtype of `AbstractDragGeometry` or `AbstractSRPGeometry`.
If its coefficient is estimable, it also implements `drag_coefficient(g)` or
`srp_coefficient(g)` and the replacement method named in the abstract type's docstring, so
that the setters above work on it.

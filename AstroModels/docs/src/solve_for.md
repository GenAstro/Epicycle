# Solve-for Parameters

A solve-for parameter is a quantity an estimator adjusts along with the spacecraft state; a
consider parameter is held fixed while its uncertainty is carried into the covariance. In
AstroModels the candidates are the drag coefficient and the reflectivity coefficient. A
measurement's bias and time bias are AstroSolve's.

AstroSolve declares both with `Vary`: `Vary(drag_coefficient, sc; sigma = 0.2)`
declares the drag coefficient a solve-for parameter of the problem, and `role = Consider()`
marks it a consider parameter, which the present estimators accept in the declaration but do
not yet solve with.

!!! note "Coming in AstroSolve"
    The AstroSolve estimators currently solve for the spacecraft state only. Solving for the parameters below comes in a later release.

## Quantities in AstroModels

| Quantity | On | Setter | Tag |
|---|---|---|---|
| `drag_coefficient(sc)` | `Spacecraft` with a drag geometry | `drag_coefficient!(sc; to)` | `DragCoefficient()` |
| `srp_coefficient(sc)` | `Spacecraft` with an SRP geometry | `srp_coefficient!(sc; to)` | `SRPCoefficient()` |

```julia
using AstroModels

sc = Spacecraft(drag = SphericalDrag(c_d = 2.2, drag_area = 4.0),
                srp  = SphericalSRP(c_r = 1.3, srp_area = 4.0))

drag_coefficient(sc)             # 2.2
srp_coefficient!(sc; to = 1.4)
```

Mass has a tag too, `Mass()`, which names it in a sensitivity: `ModelVariable(sc, Mass())`. It has
no setter, because mass changes only through a maneuver, so it is not a solve-for parameter.

## Declaring a Solve-for Parameter

A quantity is a function of its object, such as `drag_coefficient(sc)`. Three declarations
make it a solve-for parameter, all defined by the package that owns the object:

- a setter, `drag_coefficient!(sc; to)`, and a method of `set_quantity!` that calls it, which
  is how a solver writes an iterate back;
- a label, `label(drag_coefficient)`, for reports and error messages;
- a tag, `tag(drag_coefficient) == DragCoefficient()`, which a force or measurement model uses
  to select the partial derivative of its output with respect to that parameter.

EpicycleBase defines these traits; the `set_quantity!` and `tag` docstrings describe them. Any
package declares its own solve-for parameters the same way; a force model in
EpicycleEnterprise exposes its coefficients to `Vary` exactly as AstroModels does.

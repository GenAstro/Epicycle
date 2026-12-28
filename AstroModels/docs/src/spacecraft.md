# Spacecraft

A `Spacecraft` carries an orbital state, its epoch, the coordinate system the state is
expressed in, the spacecraft's physical properties, and the trajectory history that
propagation records.

## Fields

- `state::OrbitState`: the orbital state, in any representation. See
  [State](spacecraft_state.md).
- `time::Time`: the epoch of the state. See [Time](spacecraft_time.md).
- `coord_sys::CoordinateSystem`: the origin and axes of the state. See
  [Coordinate System](spacecraft_coord_sys.md).
- mass (private): total mass in kg, set at construction and read with `total_mass(sc)`. See
  [Mass](spacecraft_mass.md).
- `name::String`: a label.
- `tracking_ids::Vector{String}`: the spacecraft as its tracking files name it, empty when the
  files use its name.
- `drag`, `srp`: the drag and solar radiation pressure geometries, or `nothing`. See
  [Drag and SRP Geometry](spacecraft_geometry.md).
- `transponders::Vector{AbstractTransponder}`: the transponders the spacecraft carries. See
  [Transponders](spacecraft_transponders.md).
- `cad_model::CADModel`: a 3D model for visualization. See [CAD Model](spacecraft_cad_model.md).
- `history::SpacecraftHistory`: the recorded trajectory. See [History](history.md).
- `save_history::Bool`: whether propagation appends to `history`.

## Construction

Every field has a default, so a spacecraft can be built from any subset of them.

```julia
using AstroModels, AstroStates, AstroEpochs, AstroFrames, AstroUniverse

sc = Spacecraft(
    state = CartesianState([7000.0, 300.0, 0.0, 0.0, 7.5, 0.03]),
    time = Time("2015-09-21T12:23:12", TAI(), ISOT()),
    mass = 1000.0,
    coord_sys = CoordinateSystem(earth, ICRF()),
    name = "MySat"
)
```

The defaults are a circular 7000 km Earth orbit, `CartesianState([7000.0, 0.0, 0.0, 0.0, 7.5,
0.0])`, at epoch 2015-09-21T12:23:12 UTC, 1000 kg, the name `"unnamed"`, Earth-centred ICRF, no
drag or SRP geometry, no transponders, an empty history and `save_history = true`.

## Numeric Type

The state elements, the epoch's Julian day parts and the mass share one numeric type, promoted
from whichever is widest, so a dual number in any of them makes the whole spacecraft
differentiable:

```julia
using AstroModels, AstroStates, AstroEpochs, ForwardDiff

sc = Spacecraft(
    state = CartesianState([7000.0, 300.0, 0.0, 0.0, 7.5, 0.03]),
    time = Time("2015-09-21T12:23:12", TAI(), ISOT()),
    mass = ForwardDiff.Dual(1000.0, 1.0)
)

sc.state        # OrbitState with Dual elements
total_mass(sc)  # Dual
sc.time         # Time with Dual jd1 and jd2
```

The history is stored in `Float64` whatever the spacecraft's type.

## Copying

`deepcopy(sc)` returns a spacecraft whose state, epoch, history and transponders are its own.
The coordinate system, CAD model and geometries are shared. The CAD model and geometries are
immutable, so sharing costs nothing; a coordinate system centred on another spacecraft must
keep pointing at that spacecraft, not at a private copy of it.

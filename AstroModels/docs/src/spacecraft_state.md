# State

The `state` field is the spacecraft's orbital state, held as an `OrbitState` from AstroStates.
A concrete state such as `CartesianState` or `KeplerianState` is accepted at construction and
kept in the representation it was given.

```julia
using AstroModels, AstroStates

# Cartesian position and velocity, km and km/s
sc = Spacecraft(state = CartesianState([7000.0, 300.0, 0.0, 0.0, 7.5, 0.03]))

# Keplerian elements, angles in radians
sc = Spacecraft(state = KeplerianState([7000.0, 0.01, deg2rad(45.0), 0.0, 0.0, 0.0]))

# An OrbitState directly
sc = Spacecraft(state = OrbitState([7000.0, 300.0, 0.0, 0.0, 7.5, 0.03], Cartesian()))
```

## Reading the State

`get_state` returns the state in the representation you ask for, converting if the stored one
differs. A conversion that needs a gravitational parameter takes it from the coordinate
system's origin. `to_posvel` returns the Cartesian state as a 6-vector.

<!-- doc-continue -->
```julia
cart = get_state(sc, Cartesian())
kep  = get_state(sc, Keplerian())
pv   = to_posvel(sc)        # [x, y, z, vx, vy, vz]
```

## Writing the State

`set_posvel!` writes a Cartesian 6-vector, converting it to the spacecraft's stored
representation. Assigning `sc.state` accepts a state in any representation and converts it the
same way.

<!-- doc-continue -->
```julia
set_posvel!(sc, [7050.0, 0.0, 0.0, 0.0, 7.6, 0.0])
sc.state = KeplerianState([7000.0, 0.01, deg2rad(45.0), 0.0, 0.0, 0.0])
```

The state elements take the spacecraft's numeric type; see
[Numeric Type](spacecraft.md#Numeric-Type).

# Displacement

A station's reference point moves with the Earth's crust. The solid Earth tide, the pole tide
and ocean tidal loading displace it by up to a few decimetres over a day, enough for laser
ranging and precise radiometric tracking to see.

A `GroundStation` carries its displacement models in `displacements`, a vector of
`AbstractDisplacement`. `displacement(station, t)` returns their sum in km in body-fixed
axes, and `get_state` adds it to the catalogue position. The default is no displacement.

The displacement moves the station's position only. Its rate, of order 10 μm/s for the solid
Earth tide, is not added to the velocity `get_state` returns.

!!! note "Enterprise Feature"
    The displacement models `SolidEarthTide`, `PoleTide` and `OceanLoading` require the `EpicycleEnterprise` package. The open package defines the slot and the interface, `displacement(model, station, t)`.

```julia
using AstroModels, AstroUniverse, AstroEpochs, EpicycleEnterprise

epoch = Time("2020-06-01T00:00:00", UTC(), ISOT())
blq = "matera.blq"      # ocean loading coefficients in BLQ format

matera = GroundStation(name = "Matera", body = earth,
                       latitude = 40.649, longitude = 16.705, altitude = 0.536,
                       displacements = [SolidEarthTide(), PoleTide(), OceanLoading(blq)])

displacement(matera, epoch)      # km, body-fixed
```

## Adding a Model

A displacement model is a subtype of `AbstractDisplacement` with one method,

```julia
AstroModels.displacement(model::MyDisplacement, station::GroundStation, t) -> SVector{3,Float64}
```

returning the offset of the reference point at epoch `t`, in km, in the body-fixed axes of the
station's coordinates. Nothing else changes: the station type and `get_state` are the same for
every model.

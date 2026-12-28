# Atmospheric Delay

A signal between a station and a spacecraft is delayed by the troposphere and, for a radio
signal, by the ionosphere. A `GroundStation` carries one model of each in `troposphere` and
`ionosphere`. The defaults, `NoTroposphere()` and `NoIonosphere()`, apply no correction.
Laser ranging is not subject to ionospheric delay and keeps that default.

!!! note "Enterprise Feature"
    The delay models, `MendesPavlis` for laser ranging and `DSNTroposphere` and `DSNIonosphere` for radiometric tracking, require the `EpicycleEnterprise` package. The open package defines the slots and the interface, `delay`.

```julia
using AstroModels, AstroUniverse, EpicycleEnterprise

csp_file = "goldstone.csp"    # Deep Space Network tropospheric calibration file
ion_file = "goldstone.ion"    # Deep Space Network ionospheric calibration file

goldstone = GroundStation(name = "DSS-14", body = earth,
                          latitude = 35.4267, longitude = -116.89, altitude = 1.0,
                          troposphere = DSNTroposphere(csp_file),
                          ionosphere  = DSNIonosphere(ion_file))
```

## The Interface

A measurement model that corrects for atmospheric delay calls

```julia
delay(station.troposphere, station, t, direction)             # km
delay(station.ionosphere,  station, t, direction, frequency)  # km, frequency in Hz
```

Each returns the one-way path delay in km along the unit vector `direction` (GCRF) from the
station at epoch `t`. The geometric range and Doppler models in AstroModels do not call these;
the light-time models in EpicycleEnterprise do.

## Adding a Model

A tropospheric model is a subtype of `AbstractTroposphere` with a method of `delay` taking
the four arguments above; an ionospheric model is a subtype of `AbstractIonosphere` with a
method taking the five. A model that needs further inputs, such as surface meteorological
data, holds them, or a source for them, in its own fields, so that every model is called the
same way.

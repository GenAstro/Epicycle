# Transponders

A transponder receives a tracking signal, applies a turnaround ratio and a delay, and
retransmits. A spacecraft lists the transponders it carries in `transponders`, a vector of
`AbstractTransponder`, empty by default. `transponder(sc)` returns the transponder of a
spacecraft that carries exactly one. With none or several it raises an `ArgumentError`; a
measurement on a spacecraft with several transponders must name the one it uses.

`AbstractTransponder` is a marker type. It declares no method; the measurement models that use
a transponder define the methods they call on it.

!!! note "Enterprise Feature"
    `Transponder`, and the light-time range and Doppler models that use it, require the `EpicycleEnterprise` package. The open package defines the slot and the marker type `AbstractTransponder`.

```julia
using AstroModels, EpicycleEnterprise

sc = Spacecraft(name = "Relay", transponders = [Transponder(turnaround_ratio = 880 / 749)])
transponder(sc)
```

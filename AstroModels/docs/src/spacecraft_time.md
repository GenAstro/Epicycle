# Time

The `time` field is the epoch of the spacecraft's state, a `Time` from AstroEpochs. The
default epoch is 2015-09-21T12:23:12 UTC.

```julia
using AstroModels, AstroEpochs

sc = Spacecraft(time = Time("2015-09-21T12:23:12", UTC(), ISOT()))
sc.time
```

The epoch may be given in any time scale AstroEpochs supports. TAI, UTC, TT and TDB are the
common ones; a `Time` converts between them, so use whichever scale your epoch is given in.

The epoch's Julian day parts take the spacecraft's numeric type; see
[Numeric Type](spacecraft.md#Numeric-Type).

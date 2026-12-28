# Reference

Every exported name in AstroModels, with its docstring.

```@autodocs
Modules = [AstroModels]
Public  = true
Private = false
```

## Public, Not Exported

These are part of the interface but not exported, because their names are short or meet a
package extending AstroModels rather than a script. Call them as `AstroModels.segments(h)`.

A history's segments:

```@docs
AstroModels.segments
```

Station geometry:

```@docs
AstroModels.geodetic_to_body_fixed
AstroModels.body_fixed_to_geodetic
```

For a package adding a geometry or a file format:

```@docs
AstroModels.with_drag_coefficient
AstroModels.with_srp_coefficient
AstroModels.ephemeris_format
```

## Index

```@index
```

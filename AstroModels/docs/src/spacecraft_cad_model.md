# CAD Model

The `cad_model` field links a spacecraft to a 3D model file for visualization. `CADModel` has
three fields: `file_path`, `scale` (positive, default 1.0) and `visible` (default `false`;
`true` requires a file path). The package that renders the model decides which file formats it
accepts; see the [Epicycle documentation](https://genastro.github.io/Epicycle/Epicycle/dev/).

```julia
using AstroModels

sc = Spacecraft(
    cad_model = CADModel(
        file_path = "models/spacecraft.obj",   # relative to the project, so the script travels
        scale = 100.0,
        visible = true
    )
)
```

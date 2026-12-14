# Reconstruction Plans

Reconstructions are algorithms and parameters of
[AbstractImageReconstruction.jl](https://github.com/JuliaImageRecon/AbstractImageReconstruction.jl).
The plans of CTReco, TOML files, give them names: `reconstruct("fdk", data; image)`.

| Plan | Algorithm | Parameters |
|:-----|:----------|:-----------|
| `"fdk"` | [`AnalyticReconstruction`](@ref) | [`FDKParameters`](@ref) |

```@autodocs
Modules = [CTReco]
Pages = ["algorithms/algorithms.jl", "algorithms/plans.jl", "algorithms/analytic.jl"]
Private = false
```

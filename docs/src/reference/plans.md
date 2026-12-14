# Reconstruction Plans

Reconstructions are algorithms and parameters of
[AbstractImageReconstruction.jl](https://github.com/JuliaImageRecon/AbstractImageReconstruction.jl).
The plans of CTReco, TOML files, give them names: `reconstruct("fdk", data; image)`.

| Plan | Algorithm | Steps |
|:-----|:----------|:------|
| `"fdk"`, `"fbp"` | [`AnalyticReconstruction`](@ref) | [`LineIntegralParameters`](@ref), [`FDKParameters`](@ref) |

`"fdk"` and `"fbp"` are the same plan, under the names of the method for cone beams and for parallel
beams. Keywords set the parameters of all steps by name.

```@autodocs
Modules = [CTReco]
Pages = ["algorithms/algorithms.jl", "algorithms/plans.jl", "algorithms/preprocessing.jl", "algorithms/analytic.jl"]
Private = false
```

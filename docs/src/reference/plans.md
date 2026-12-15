# Reconstruction Plans

Reconstructions are algorithms and parameters of
[AbstractImageReconstruction.jl](https://github.com/JuliaImageRecon/AbstractImageReconstruction.jl).
The plans of CTReco, TOML files, give them names: `reconstruct("fdk", data; image)`.

| Plan | Algorithm | Steps |
|:-----|:----------|:------|
| `"fdk"`, `"fbp"` | [`AnalyticReconstruction`](@ref) | [`LineIntegralParameters`](@ref), [`FDKParameters`](@ref) |
| `"iterative"` | [`IterativeReconstruction`](@ref) | [`LineIntegralParameters`](@ref), [`ProjectorParameters`](@ref), [`LeastSquaresSolverParameter`](@ref) with [`RegularizationParameters`](@ref) |
| `"sirt"`, `"sart"`, `"ossart"` | [`IterativeReconstruction`](@ref) | the same, with the projector in [`OrderedSubsetsParameters`](@ref) |

`"fdk"` and `"fbp"` are the same plan, under the names of the method for cone beams and for parallel
beams. `"iterative"` holds the steps with their defaults; `"sirt"`, `"sart"` and `"ossart"` choose
OSSART with one subset, a subset per view and 10 subsets. Keywords set the parameters of all steps by
name.

```@autodocs
Modules = [CTReco]
Pages = ["algorithms/algorithms.jl", "algorithms/plans.jl", "algorithms/preprocessing.jl", "algorithms/analytic.jl",
         "algorithms/iterative.jl"]
Private = false
```

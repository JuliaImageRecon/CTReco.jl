# FDK

Reconstruction in one pass for circular scans, with the voxel-driven back projection of
CTOperators.jl (see [Reconstruct with FDK](@ref) and [Filtered Back Projection](@ref)), and the
redundancy weighting: how lines measured more than once are weighted.

```@autodocs
Modules = [CTReco]
Pages = ["fdk/plan.jl", "fdk/redundancy.jl", "fdk/scan.jl"]
Private = false
```

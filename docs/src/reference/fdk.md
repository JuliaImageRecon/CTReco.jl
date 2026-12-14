# FDK

The module `CTReco.Analytic` reconstructs in one pass for circular scans, with the voxel-driven back
projection of CTOperators.jl (see [Reconstruct with FDK](@ref) and [Filtered Back Projection](@ref)),
and the redundancy weighting: how lines measured more than once are weighted. CTReco exports its
names.

```@docs
CTReco.Analytic
```

```@autodocs
Modules = [CTReco.Analytic]
Pages = ["analytic/plan.jl", "analytic/redundancy.jl", "analytic/scan.jl"]
Private = false
```

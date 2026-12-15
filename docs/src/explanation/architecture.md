# Package Architecture

CTReco is the top of a stack of packages of
[JuliaImageRecon](https://github.com/JuliaImageRecon), each with one task. This page describes the
stack and the layout of CTReco itself.

## The stack

| package | task |
|:--------|:-----|
| [Tomograms.jl](https://github.com/JuliaImageRecon/Tomograms.jl) | the image grid (`GridGeometry`) and the image with its grid (`Tomogram`) |
| [CTOperators.jl](https://github.com/JuliaImageRecon/CTOperators.jl) | the geometries of CT scans and the projectors between images and line integrals, on CPUs and GPUs |
| [RegularizedLeastSquares.jl](https://github.com/JuliaImageRecon/RegularizedLeastSquares.jl) | the solvers and the penalties |
| [Tomograph.jl](https://github.com/JuliaImageRecon/Tomograph.jl) | inverse problems for any modality: a forward operator, data, penalties and constraints, solved on any device |
| [AbstractImageReconstruction.jl](https://github.com/JuliaImageRecon/AbstractImageReconstruction.jl) | reconstruction algorithms with nested parameters, and plans that store them |
| CTReco.jl | CT data, preprocessing, FDK, and the reconstructions as plans |

CTOperators.jl knows nothing about reconstructions, and Tomograph.jl nothing about CT: CTReco brings
them together. MRIReco.jl builds on Tomograph.jl and AbstractImageReconstruction.jl in the same way,
so the reconstructions of both are configured alike.

## The layout of CTReco

- **`CTData`**: the input. The interface [`AbstractCTData`](@ref) and the data in memory,
  [`CTScan`](@ref). A file format becomes an input by implementing the interface
  ([Implement the Data Interface](@ref)).
- **`core`**: the methods, as modules of their own that work on geometries and arrays and do not use
  AbstractImageReconstruction.jl:
  - `CTReco.Analytic`: [`FDK`](@ref), the ramp filter and the redundancy weightings;
  - `CTReco.Iterative`: [`ctproblem`](@ref), the least-squares problem of a projector, with ordered
    subsets, for Tomograph.jl.
- **`algorithms`**: the reconstructions on AbstractImageReconstruction.jl, which wrap the methods:
  the preprocessing ([`LineIntegralParameters`](@ref)), [`AnalyticReconstruction`](@ref) and
  [`IterativeReconstruction`](@ref) with their parameters, and the plans that name them.

A reconstruction runs its steps in order: the preprocessing turns the data into line integrals, then
the analytic step reconstructs them, or the projection step states the problem and the solver step
solves it. Each step is a parameter with an abstract supertype, which a type of your own can replace
([Add Parameters of Your Own](@ref)).

## Plans

A plan is an algorithm whose parameters are still open, stored as a TOML file. The plans of CTReco
hold the structure of the reconstructions and a few preset values: `"sart"` sets one subset per view
and OS-SART, for example. What depends on the data, such as the image grid, is set when the plan is
used ([Configure a Reconstruction with Plans](@ref)).

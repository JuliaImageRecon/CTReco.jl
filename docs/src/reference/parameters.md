# Reconstruction Parameters

This page lists the parameters of the plans of CTReco for each step. Every parameter can be set by
its name, in `reconstruct(name, data; kwargs...)` and in [`CTRecoPlan`](@ref), regardless of the
step it belongs to. [Configure a Reconstruction with Plans](@ref) shows how. Parameters without a
default must be set.

## All plans: preprocessing

These are the parameters of [`LineIntegralParameters`](@ref), the step `preprocessing`. See
[Correct Dark Field, Flat Field and Drift](@ref).

| name | default | meaning |
|:-----|:--------|:--------|
| `dark` | `DarkField()` | the offset of the detector: [`DarkField`](@ref), [`ConstantDarkField`](@ref)`(; value)`, [`NoDarkField`](@ref) |
| `flat` | `FlatField()` | the intensity without the object: [`FlatField`](@ref)`(; scale=1.0)`, [`ConstantFlatField`](@ref)`(; value)` |
| `drift` | `NoDriftCorrection()` | the drift of the tube: [`NoDriftCorrection`](@ref), [`ReferenceCells`](@ref)`(; columns, rows=nothing)` |
| `floor` | `1e-6` | the smallest transmitted fraction |

## `"fdk"`, `"fbp"`: the analytic reconstruction

These are the parameters of [`FDKParameters`](@ref), the step `reconstruction` of
[`AnalyticParameters`](@ref). See [Reconstruct with FDK](@ref).

| name | default | meaning |
|:-----|:--------|:--------|
| `image` | | the image grid, a `GridGeometry` |
| `imagemask` | `nothing` | the voxels to reconstruct, a `Bool` array of the image size |
| `redundancy` | `FullScan()` | the weighting of lines measured twice: [`FullScan`](@ref), [`ParkerWeights`](@ref), [`ArrayRedundancy`](@ref) |
| `window` | `:hann` | the window of the ramp filter: `:ramp`, `:hann`, `:hamming`, `:cosine`, `:shepplogan` or a function |
| `cutoff` | `1.0` | the highest frequency passed, a fraction of the Nyquist frequency |
| `arrayType` | `Array` | the array type of the device |
| `launch` | `nothing` | the launch of the back projection (CTOperators.jl) |

## `"iterative"`, `"sirt"`, `"sart"`, `"ossart"`: the iterative reconstruction

The projector is set by [`ProjectorParameters`](@ref), the step `projection` of
[`IterativeParameters`](@ref). See [Reconstruction as an Inverse Problem](@ref). In `"sirt"`,
`"sart"` and `"ossart"`, [`OrderedSubsetsParameters`](@ref) wrap it and add `subsets`.

| name | default | meaning |
|:-----|:--------|:--------|
| `image` | | the image grid, a `GridGeometry` |
| `projector` | `JosephProjector` | the projector type of CTOperators.jl |
| `detector` | `nothing` | several rays per detector cell, a `DetectorSampling` ([Sample the Detector Cells](@ref)) |
| `imagemask` | `nothing` | the voxels to reconstruct |
| `subsets` | `"sirt"`: `1`, `"sart"`: `:views`, `"ossart"`: `10` | the ordered subsets of the views, not in `"iterative"` ([Use Ordered Subsets](@ref)) |
| `arrayType` | `Array` | the array type of the device |
| `launch` | `nothing` | the launch of the projector (CTOperators.jl) |

The solver is set by [`LeastSquaresSolverParameter`](@ref), the step `solverParams`. It contains the
step `regParams` with [`RegularizationParameters`](@ref).

| name | default | meaning |
|:-----|:--------|:--------|
| `solver` | `CGNRSpec` (`"sirt"`, `"sart"`, `"ossart"`: `OSSARTSpec`) | the solver of Tomograph.jl |
| `iterations` | `10` (`"sirt"`: `50`, `"sart"`: `5`) | the iterations, for OS-SART the passes through all subsets |
| `penalties` | `[]` | penalties of Tomograph.jl, such as `TV(λ)`, `L2(λ)`, `L1(λ)` |
| `constraints` | `[]` | constraints of Tomograph.jl, such as `PositiveProjection()` |
| `normalizeReg` | `NoNormalization()` | the scaling of the weights of the penalties |
| `relaxation` | `nothing` | the relaxation of OS-SART, in (0, 2) |
| `rho` | `nothing` | the penalty parameter of ADMM and Split Bregman, the step size of FISTA, POGM and OptISTA |
| `iterationsInner` | `nothing` | the inner iterations of Split Bregman |
| `iterationsCG` | `nothing` | the CG iterations of ADMM and Split Bregman |
| `absTol`, `relTol`, `tolInner` | `nothing` | tolerances |
| `verbose` | `false` | print the iterations |
| `restart` | `nothing` | the restart of FISTA and POGM, `:none` or `:gradient` |
| `vary_rho` | `nothing` | the adaptation of `rho` in ADMM |

Options that are `nothing` take the default of the solver.

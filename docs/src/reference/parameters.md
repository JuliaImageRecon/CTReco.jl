# Reconstruction Parameters

This page lists the parameters of the plans of CTReco for each step. Every parameter can be set by
its name, in `reconstruct(name, data; kwargs...)` and in [`CTRecoPlan`](@ref),
regardless of the step it belongs to. [Configure a Reconstruction](@ref) shows how.
Parameters without a default must be set.

The form of a reconstruction, [`CTRecoForm`](@ref), has the most common parameters under the same names. For `dark`,
`flat`, `drift`, `window`, `redundancy`, `projector`, `solver`, `normalizeReg`, `restart` and `vary_rho` it takes the
names of its choices as well,
such as `window="Hann"` instead of `window=:hann`. The settings `darkValue` and `flatValue` of the form are the `value` of
[`ConstantDarkField`](@ref) and [`ConstantFlatField`](@ref), and `darkScan` and `flatScan` are the `scan` of
[`DarkField`](@ref) and [`FlatField`](@ref). The limits of the form also apply to keywords of
`reconstruct`, but not to the plan.

## All plans: preprocessing

These are the parameters of [`LineIntegralParameters`](@ref), the step `preprocessing`. See
[Correct Dark Field, Flat Field and Drift](@ref).

| name | default | meaning |
|:-----|:--------|:--------|
| `dark` | `DarkField()` | the offset of the detector: [`DarkField`](@ref)`(; scan=nothing)`, [`ConstantDarkField`](@ref)`(; value)`, [`NoDarkField`](@ref) |
| `flat` | `FlatField()` | the intensity without the object: [`FlatField`](@ref)`(; scan=nothing, scale=1.0)`, [`ConstantFlatField`](@ref)`(; value)` |
| `drift` | `NoDriftCorrection()` | the drift of the tube: [`NoDriftCorrection`](@ref), [`ReferenceCells`](@ref)`(; columns, rows=nothing)` |
| `floor` | `1e-6` | the smallest transmitted fraction |

## All plans: the image grid

These are the parameters of [`ImageGridParameters`](@ref), the step `grid` of [`FDKParameters`](@ref)
and [`ProjectorParameters`](@ref). See [Choose the Image Grid](@ref). Tuples have one entry per axis,
two for a slice and three for a volume. Lengths are in the unit of the geometry.

| name | default | meaning |
|:-----|:--------|:--------|
| `recoSize` | | the number of voxels along each axis |
| `fov` | the region that the scan measures | the extent of the image |
| `spacing` | `fov ./ recoSize` | the voxel size, instead of `fov` |
| `center` | the center of the region that the scan measures | the center of the image |
| `space` | the space of the data, [`CTScanner`](@ref)`()` | the name of the coordinates of the geometry ([Image Grid and Coordinate Spaces](@ref)) |

## `"fdk"`, `"fbp"`: the analytic reconstruction

These are the parameters of [`FDKParameters`](@ref), the step `reconstruction` of
[`AnalyticReconstruction`](@ref). See [Reconstruct with FDK](@ref).

| name | default | meaning |
|:-----|:--------|:--------|
| `imagemask` | `nothing` | the voxels to reconstruct, a `Bool` array of the image size |
| `redundancy` | `FullScan()` | the weighting of lines measured twice: [`FullScan`](@ref), [`ParkerWeights`](@ref), [`ArrayRedundancy`](@ref) |
| `window` | `:hann` | the window of the ramp filter: `:ramp`, `:hann`, `:hamming`, `:cosine`, `:shepplogan` or a function |
| `cutoff` | `1.0` | the highest frequency passed, a fraction of the Nyquist frequency |
| `arrayType` | `Array` | the array type of the device |
| `launch` | `DefaultLaunch()` | how the back projection is distributed over the threads: [`DefaultLaunch`](@ref), [`TunedLaunch`](@ref) or [`CustomLaunch`](@ref) ([Configure the Kernel Launch](@ref)) |

## `"iterative"`, `"sirt"`, `"sart"`, `"ossart"`: the iterative reconstruction

The projector is set by [`ProjectorParameters`](@ref), the step `projection` of
[`IterativeReconstruction`](@ref). See [Reconstruction as an Inverse Problem](@ref). In `"sirt"`,
`"sart"` and `"ossart"`, [`OrderedSubsetsParameters`](@ref) wrap it and add `subsets`.

| name | default | meaning |
|:-----|:--------|:--------|
| `projector` | `JosephProjector` | the projector type of CTOperators.jl |
| `detector` | `nothing` | several rays per detector cell, a `DetectorSampling` ([Sample the Detector Cells](@ref)) |
| `imagemask` | `nothing` | the voxels to reconstruct |
| `subsets` | `"sirt"`: `1`, `"sart"`: `:views`, `"ossart"`: `10` | the ordered subsets of the views, not in `"iterative"` ([Use Ordered Subsets](@ref)) |
| `arrayType` | `Array` | the array type of the device |
| `launch` | `DefaultLaunch()` | how the projections are distributed over the threads: [`DefaultLaunch`](@ref), [`TunedLaunch`](@ref) or [`CustomLaunch`](@ref) ([Configure the Kernel Launch](@ref)) |

The step `solverParams`, [`LeastSquaresSolverParameter`](@ref), has the solver and the step `regParams` with
[`RegularizationParameters`](@ref).

| name | default | meaning |
|:-----|:--------|:--------|
| `solver` | `CGNRSpec()` (`"sirt"`, `"sart"`, `"ossart"`: `OSSARTSpec()`) | the solver of TomographicProblems.jl |
| `penalties` | none | a list of penalties of TomographicProblems.jl, such as `[TV(λ)]` (the default solver takes only `L2`), or an [`AbstractPenaltyParameters`](@ref) |
| `constraints` | `ConstraintParameters()` | [`ConstraintParameters`](@ref), or a list of constraints of TomographicProblems.jl, such as `[Projection(f)]`, or an [`AbstractConstraintParameters`](@ref) |
| `enforcePositive` | `false` | no negative values, an option of [`ConstraintParameters`](@ref) |

The solver is a step as well, with its own options:

| name | solvers | default | meaning |
|:-----|:--------|:--------|:--------|
| `iterations` | all | CGNR, ADMM, Split Bregman, `"ossart"`: `10`; FISTA, OptISTA, POGM, `"sirt"`: `50`; `"sart"`: `5` | the iterations, for OS-SART the passes through all subsets |
| `normalizeReg` | all | `NoNormalization()` | the scaling of the weights of the penalties, or `MeasurementBasedNormalization()` |
| `relaxation` | OS-SART | `1.0` | the size of the steps, in (0, 2) |
| `rho` | FISTA, OptISTA, POGM | `nothing` | the step size |
| `theta` | FISTA, OptISTA, POGM | `1.0` | the start value of the acceleration |
| `sigma_fac` | POGM | `1.0` | the momentum factor, in [0, 1] |
| `restart` | FISTA, POGM | `:none` | the restart, or `:gradient` |
| `rho` | ADMM, Split Bregman | `0.1` | the penalty parameter |
| `vary_rho` | ADMM | `:none` | the adaptation of `rho`, or `:balance` or `:PnP` |
| `iterationsCG` | ADMM, Split Bregman | `10` | the CG iterations |
| `iterationsInner` | Split Bregman | `10` | the inner iterations |
| `relTol` | all but OS-SART | `nothing` | the relative tolerance |
| `absTol` | ADMM, Split Bregman | `nothing` | the absolute tolerance |
| `tolInner` | ADMM, Split Bregman | `1e-5` | the tolerance of the CG iterations |

Options that are `nothing` are computed by the solver. The docstrings of the solvers, such as `?FISTASpec`, describe all
options.

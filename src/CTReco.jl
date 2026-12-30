# Code layout: `CTData/` (module `CTData`, the input), `core/` (the methods as modules of their own, without
# AbstractImageReconstruction: `Analytic` with FDK, `Iterative` with the least-squares problem for TomographicProblems and
# the intensity model) and `algorithms/` (the reconstruction steps and plans that wrap them).

"""
Reconstruction of computed tomography (CT) data on CPUs and GPUs, analytic and iterative.

[`CTScan`](@ref) holds the data with the geometry of the scan, and [`reconstruct`](@ref) computes the image, for example
`reconstruct("fdk", data; recoSize=(128, 128, 64))`. [`CTRecoForms`](@ref) lists the reconstructions, and
[`CTReco.help`](@ref) describes their settings.
"""
module CTReco

using Reexport
@reexport using AbstractImageReconstruction
@reexport using CTOperators
@reexport using Tomograms
@reexport using TomographicProblems

using Adapt
using KernelAbstractions
using RelocatableFolders
using Compat: @compat
using AbstractImageReconstruction.StructUtils
using RegularizedLeastSquares: RegularizedLeastSquares, SystemMatrixBasedNormalization
using TomographicProblems: AbstractLinearSolverSpec, RegLSSpec, AbstractPenalty, AbstractConstraint, PenaltyTerm, ConstraintTerm
using LinearOperatorCollection: LinearOperatorCollection
const KA = KernelAbstractions

include("CTData/CTData.jl")
@reexport using .CTData
using .CTData: check_field
include("core/core.jl")
@reexport using .Analytic
@reexport using .Iterative
using .Iterative: jacobian, gradient!, xyzdomain, imagegrid
using .Analytic: CircularScan, redundancy_weights, redundancy_weight, fdk, circular_scan, window_weight

export AbstractCTRecoAlgorithm, AbstractCTRecoParameters, AbstractCTModality, CT
export AbstractPreprocessingParameters, LineIntegralParameters, AbstractDarkFieldParameters, DarkField,
       ConstantDarkField, NoDarkField, AbstractFlatFieldParameters, FlatField, ConstantFlatField,
       AbstractDriftParameters, NoDriftCorrection, ReferenceCells
export AbstractImageGridParameters, ImageGridParameters
export AbstractLaunchParameters, DefaultLaunch, TunedLaunch, CustomLaunch
export AbstractAnalyticParameters, AnalyticReconstruction, FDKParameters
export AbstractProjectionParameters, ProjectorParameters, OrderedSubsetsParameters, RegularizationParameters,
       AbstractPenaltyParameters, AbstractConstraintParameters, ConstraintParameters,
       LeastSquaresSolverParameter, IterativeReconstruction
export CTRecoPlan, CTRecoPlans, CTRecoForm, CTRecoForms

# not exported, but part of the interface: for redundancy weightings of other packages
@compat public CircularScan, redundancy_weights, redundancy_weight, fdk
# not exported: a common name, called as `CTReco.help`
@compat public help
# not exported: the derivatives of IntensityModel
@compat public jacobian, gradient!

# functions and types of the packages below that the documentation uses, as `CTReco.tune`: tuning a projector, and the
# interfaces of algorithms, solvers and FDK weights
using CTOperators: tune, cell_ray
using AbstractImageReconstruction: perform
using TomographicProblems: Subproblem, check, init, solve!
@compat public tune, cell_ray, perform, AbstractLinearSolverSpec, Subproblem, check, init, solve!

include("algorithms/algorithms.jl")

__init__() = addplans!(CT(), DEFAULT_PLANS_PATH)

end

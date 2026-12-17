"""
    CTReco

Reconstruction of computed tomography (CT) data, on the projectors of
[CTOperators.jl](https://github.com/JuliaImageRecon/CTOperators.jl) and the reconstruction plans of
[AbstractImageReconstruction.jl](https://github.com/JuliaImageRecon/AbstractImageReconstruction.jl).
The input is measured data that implements [`AbstractCTData`](@ref) (module `CTReco.CTData`), the
output a `Tomogram` of [Tomograms.jl](https://github.com/JuliaImageRecon/Tomograms.jl).

Code layout: `CTData/` (module `CTData`, the input), `core/` (the methods as modules of their own,
without AbstractImageReconstruction: `Analytic` with FDK, `Iterative` with the least-squares problem
for [Tomograph.jl](https://github.com/JuliaImageRecon/Tomograph.jl) and the intensity model) and `algorithms/` (the
reconstruction steps and plans that wrap them).
"""
module CTReco

using Reexport
@reexport using AbstractImageReconstruction
@reexport using CTOperators
@reexport using Tomograms
@reexport using Tomograph

using Adapt
using KernelAbstractions
using RelocatableFolders
using Compat: @compat
using AbstractImageReconstruction.StructUtils
using RegularizedLeastSquares: RegularizedLeastSquares, AbstractRegularizationNormalization, NoNormalization
using Tomograph: solverspec
const KA = KernelAbstractions

include("CTData/CTData.jl")
@reexport using .CTData
include("core/core.jl")
@reexport using .Analytic
@reexport using .Iterative
using .Iterative: jacobian, gradient!
using .Analytic: CircularScan, redundancy_weights, redundancy_weight, fdk, circular_scan

export AbstractCTRecoAlgorithm, AbstractCTRecoParameters, CTRecoStyle
export AbstractPreprocessingParameters, LineIntegralParameters, AbstractDarkFieldParameters, DarkField,
       ConstantDarkField, NoDarkField, AbstractFlatFieldParameters, FlatField, ConstantFlatField,
       AbstractDriftParameters, NoDriftCorrection, ReferenceCells
export AbstractImageGridParameters, ImageGridParameters
export AbstractAnalyticParameters, AnalyticParameters, AnalyticReconstruction, FDKParameters
export AbstractProjectionParameters, ProjectorParameters, OrderedSubsetsParameters, RegularizationParameters,
       LeastSquaresSolverParameter, IterativeParameters, IterativeReconstruction
export CTRecoPlan

# not exported, but part of the interface: for redundancy weightings of other packages
@compat public CircularScan, redundancy_weights, redundancy_weight, fdk
# not exported: the derivatives of IntensityModel
@compat public jacobian, gradient!
# not exported, as MPIReco.jl exports the same names
@compat public addRecoPlanPath, getRecoPlanList, addRecoPlanModule, getRecoPlanModules

include("algorithms/algorithms.jl")

end

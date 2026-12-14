"""
    CTReco

Reconstruction of computed tomography (CT) data, on the projectors of
[CTOperators.jl](https://github.com/JuliaImageRecon/CTOperators.jl) and the reconstruction plans of
[AbstractImageReconstruction.jl](https://github.com/JuliaImageRecon/AbstractImageReconstruction.jl).
The input is measured data that implements [`AbstractCTData`](@ref) (module `CTReco.CTData`), the
output a `Tomogram` of [Tomograms.jl](https://github.com/JuliaImageRecon/Tomograms.jl).
"""
module CTReco

using Reexport
@reexport using AbstractImageReconstruction
@reexport using CTOperators
@reexport using Tomograms

using LinearAlgebra
using StaticArrays
using Adapt
using KernelAbstractions
using RelocatableFolders
using Compat: @compat
using CTOperators: AbstractVoxelScale, VoxelGrid, cell_ray, device_geometry, one_layer, storage_array
import FFTL
const KA = KernelAbstractions

include("CTData/CTData.jl")
@reexport using .CTData

export FDK, AbstractRedundancy, FullScan, ParkerWeights, ArrayRedundancy
export AbstractCTRecoAlgorithm, AbstractCTRecoParameters, CTRecoStyle
export AbstractAnalyticParameters, AnalyticReconstruction, FDKParameters
export ctreco_plan, add_plan_path, plan_paths, plan_list, add_plan_module, plan_modules

# not exported, but part of the interface: for redundancy weightings of other packages
@compat public CircularScan, redundancy_weights, redundancy_weight, fdk

include("fdk/utils.jl")
include("fdk/scan.jl")
include("fdk/filter.jl")
include("fdk/redundancy.jl")
include("fdk/fdk.jl")
include("algorithms/algorithms.jl")

end

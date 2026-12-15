# The reconstruction algorithms of CTReco on AbstractImageReconstruction.jl: abstract types, the
# style of the plan files, and the plans that come with the package.

"""
    AbstractCTRecoAlgorithm <: AbstractImageReconstructionAlgorithm

Supertype of the reconstruction algorithms of CTReco. An algorithm reconstructs
[`AbstractCTData`](@ref) with `reconstruct(algo, data)` and returns a `Tomogram`.
"""
abstract type AbstractCTRecoAlgorithm <: AbstractImageReconstructionAlgorithm end

"""
    AbstractCTRecoParameters <: AbstractImageReconstructionParameters

Supertype of the parameters of the reconstruction algorithms of CTReco.
"""
abstract type AbstractCTRecoParameters <: AbstractImageReconstructionParameters end

"""
    CTRecoStyle()

The style in which CTReco reads and writes the values of plan files (`loadPlan` and `savePlan` of
AbstractImageReconstruction.jl, keyword `field_style`).
"""
struct CTRecoStyle <: CustomPlanStyle end

include("plans.jl")
include("preprocessing.jl")
include("grid.jl")
include("analytic.jl")
include("iterative.jl")

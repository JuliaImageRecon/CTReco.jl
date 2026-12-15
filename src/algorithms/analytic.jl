# Analytic reconstruction: one pass of filtering and back projection.

"""
    AbstractAnalyticParameters <: AbstractCTRecoParameters

Supertype of the parameters of an analytic reconstruction step, such as [`FDKParameters`](@ref). A
subtype implements

    (params)(::Type{<:AbstractCTRecoAlgorithm}, data::AbstractCTData) -> Tomogram

for data of [`LineIntegrals`](@ref).
"""
abstract type AbstractAnalyticParameters <: AbstractCTRecoParameters end

"""
    AnalyticParameters(; preprocessing=LineIntegralParameters(), reconstruction)

The parameters of an [`AnalyticReconstruction`](@ref): the `preprocessing` of the data, an
[`AbstractPreprocessingParameters`](@ref), and the `reconstruction` of the image from the line
integrals, an [`AbstractAnalyticParameters`](@ref).
"""
@parameter struct AnalyticParameters{P<:AbstractPreprocessingParameters,R<:AbstractAnalyticParameters} <:
                  AbstractCTRecoParameters
  preprocessing::P = LineIntegralParameters()
  reconstruction::R
end

"""
    AnalyticReconstruction(parameter::AnalyticParameters)

A reconstruction in one pass, without iterations: the plans `"fdk"` and `"fbp"`, the
preprocessing with [`LineIntegralParameters`](@ref) and the reconstruction with
[`FDKParameters`](@ref). Their parameters are set by name:

```julia
x = reconstruct("fdk", data; reconSize=(128, 128, 64), window=:ramp, flat=ConstantFlatField(1e5))
```
"""
@reconstruction mutable struct AnalyticReconstruction{P<:AnalyticParameters} <: AbstractCTRecoAlgorithm
  @parameter parameter::P
end

(params::AnalyticParameters)(algo::Type{<:AnalyticReconstruction}, data::AbstractCTData) =
  params.reconstruction(algo, params.preprocessing(algo, data))

"""
    FDKParameters(; grid, imagemask=nothing, redundancy=FullScan(), window=:hann, cutoff=1.0,
                  arrayType=Array, launch=nothing)

[`FDK`](@ref) as the reconstruction step of an [`AnalyticReconstruction`](@ref): FDK for circular
cone beams, filtered back projection for parallel beams. `grid` chooses the grid of the image, an
[`AbstractImageGridParameters`](@ref) such as [`ImageGridParameters`](@ref), and `arrayType` is the
array type that selects the device; the other parameters are the keywords of [`FDK`](@ref).

The data must be [`LineIntegrals`](@ref). The result is a `Tomogram` in host memory, in the
floating-point type of the data.
"""
@parameter struct FDKParameters{G<:AbstractImageGridParameters,M,R<:AbstractRedundancy,W,AT,L} <:
                  AbstractAnalyticParameters
  grid::G
  imagemask::M = nothing
  redundancy::R = FullScan()
  window::W = :hann
  cutoff::Float64 = 1.0
  arrayType::Type{AT} = Array
  launch::L = nothing
end

function (params::FDKParameters)(algo::Type{<:AbstractCTRecoAlgorithm}, data::AbstractCTData)
  kind = datakind(data)
  kind isa LineIntegrals ||
    throw(ArgumentError("FDK reconstructs line integrals, the data are $(nameof(typeof(kind)))"))
  y = projections(data)
  image = params.grid(algo, data)
  plan = FDK(image, scangeometry(data); imagemask=params.imagemask, redundancy=params.redundancy,
             window=params.window, cutoff=params.cutoff, eltype=float(eltype(y)), storage=params.arrayType,
             launch=params.launch)
  x = plan * adapt(params.arrayType, y)
  Tomogram(adapt(Array, reshape(x, imagesize(plan))), image)
end

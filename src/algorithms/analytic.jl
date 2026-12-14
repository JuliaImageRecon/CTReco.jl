# Analytic reconstruction: one pass of filtering and back projection.

"""
    AbstractAnalyticParameters <: AbstractCTRecoParameters

Supertype of the parameters of an analytic reconstruction step, such as [`FDKParameters`](@ref). A
subtype implements

    (params)(::Type{<:AnalyticReconstruction}, data::AbstractCTData) -> Tomogram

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
x = reconstruct("fdk", data; image, window=:ramp, flux=1e5)
```
"""
@reconstruction mutable struct AnalyticReconstruction{P<:AnalyticParameters} <: AbstractCTRecoAlgorithm
  @parameter parameter::P
end

(params::AnalyticParameters)(algo::Type{<:AnalyticReconstruction}, data::AbstractCTData) =
  params.reconstruction(algo, params.preprocessing(algo, data))

"""
    FDKParameters(; image, imagemask=nothing, redundancy=FullScan(), window=:hann, cutoff=1.0,
                  elementtype=Float32, storage=Array, launch=nothing)

[`FDK`](@ref) as the reconstruction step of an [`AnalyticReconstruction`](@ref): FDK for circular
cone beams, filtered back projection for parallel beams. `image` is the grid of the image, a
`GridGeometry`, `elementtype` the element type of the computation, `storage` the array type that
selects the device; the other parameters are the keywords of [`FDK`](@ref).

The data must be [`LineIntegrals`](@ref). The result is a `Tomogram` on `image`, on the device of
`storage`.
"""
@parameter struct FDKParameters{G<:GridGeometry,M,R<:AbstractRedundancy,W,E<:AbstractFloat,S,L} <:
                  AbstractAnalyticParameters
  image::G
  imagemask::M = nothing
  redundancy::R = FullScan()
  window::W = :hann
  cutoff::Float64 = 1.0
  elementtype::Type{E} = Float32
  storage::Type{S} = Array
  launch::L = nothing
end

function (params::FDKParameters)(::Type{<:AnalyticReconstruction}, data::AbstractCTData)
  kind = datakind(data)
  kind isa LineIntegrals ||
    throw(ArgumentError("FDK reconstructs line integrals, the data are $(nameof(typeof(kind)))"))
  plan = FDK(params.image, scangeometry(data); imagemask=params.imagemask, redundancy=params.redundancy,
             window=params.window, cutoff=params.cutoff, eltype=params.elementtype, storage=params.storage,
             launch=params.launch)
  x = plan * adapt(params.storage, projections(data))
  Tomogram(reshape(x, imagesize(plan)), params.image)
end

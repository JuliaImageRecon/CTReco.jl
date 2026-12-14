# Analytic reconstruction: one pass of filtering and back projection.

"""
    AbstractAnalyticParameters <: AbstractCTRecoParameters

Supertype of the parameters of [`AnalyticReconstruction`](@ref). A subtype implements

    (params)(::Type{<:AnalyticReconstruction}, data::AbstractCTData) -> Tomogram
"""
abstract type AbstractAnalyticParameters <: AbstractCTRecoParameters end

"""
    AnalyticReconstruction(parameter::AbstractAnalyticParameters)

A reconstruction in one pass, without iterations, such as [`FDKParameters`](@ref), the plan `"fdk"`:

```julia
x = reconstruct("fdk", data; image)
```
"""
@reconstruction mutable struct AnalyticReconstruction{P<:AbstractAnalyticParameters} <: AbstractCTRecoAlgorithm
  @parameter parameter::P
end

"""
    FDKParameters(; image, imagemask=nothing, redundancy=FullScan(), window=:hann, cutoff=1.0,
                  elementtype=Float32, storage=Array, launch=nothing)

The parameters of [`FDK`](@ref) as an [`AnalyticReconstruction`](@ref), the plan `"fdk"`: FDK for
circular cone beams, filtered back projection for parallel beams. `image` is the grid of the image,
a `GridGeometry`, `elementtype` the element type of the computation, `storage` the array type that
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

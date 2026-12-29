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
    AnalyticReconstruction(; preprocessing=LineIntegralParameters(), reconstruction)

A reconstruction in one pass, without iterations: the `preprocessing` of the data, an
[`AbstractPreprocessingParameters`](@ref), and the `reconstruction` of the image from the line
integrals, an [`AbstractAnalyticParameters`](@ref). The plans `"fdk"` and `"fbp"` hold it with
[`LineIntegralParameters`](@ref) and [`FDKParameters`](@ref). Their parameters are set by name:

```julia
x = reconstruct("fdk", data; recoSize=(128, 128, 64), window=:ramp, flat=ConstantFlatField(1e5))
```
"""
@reconstruction struct AnalyticReconstruction{P<:AbstractPreprocessingParameters,R<:AbstractAnalyticParameters} <:
                       AbstractCTRecoAlgorithm
  preprocessing::P = LineIntegralParameters()
  reconstruction::R
end

AbstractImageReconstruction.perform(algo::AnalyticReconstruction, data::AbstractCTData) =
  algo.reconstruction(AnalyticReconstruction, algo.preprocessing(AnalyticReconstruction, data))

"""
    FDKParameters(; grid, imagemask=nothing, redundancy=FullScan(), window=:hann, cutoff=1.0,
                  arrayType=Array, launch=DefaultLaunch())

[`FDK`](@ref) as the reconstruction step of an [`AnalyticReconstruction`](@ref): FDK for circular
cone beams, filtered back projection for parallel beams. `grid` chooses the grid of the image, an
[`AbstractImageGridParameters`](@ref) such as [`ImageGridParameters`](@ref), and `arrayType` is the
array type that selects the device. `launch` is [`DefaultLaunch`](@ref), [`TunedLaunch`](@ref) or
[`CustomLaunch`](@ref) with `voxels`. The other parameters are the keywords of [`FDK`](@ref).

The data must be [`LineIntegrals`](@ref). The result is a `Tomogram` in host memory, in the
floating-point type of the data. The `FDK` plan, with its filter and buffers, is kept by the
algorithm and used again for data of the same scan geometry and element type.
"""
@parameter struct FDKParameters{G<:AbstractImageGridParameters,M,R<:AbstractRedundancy,W,AT,L<:AbstractLaunchParameters} <:
                  AbstractAnalyticParameters
  grid::G
  "The voxels to reconstruct, all if not given."
  imagemask::M = nothing
  "The weights of the rays that are measured twice."
  redundancy::R = FullScan()
  "The window of the ramp filter, which lowers noise and sharpness."
  window::W = :hann
  "The highest frequency that is kept, as a fraction of the highest one in the data."
  cutoff::Float64 = 1.0
  "The array type of the device, such as `CuArray` for an NVIDIA GPU."
  arrayType::Type{AT} = Array
  "How the projections are distributed over the threads of the device. It changes the computing time, not the image."
  launch::L = DefaultLaunch()

  @validate begin
    window isa Symbol && window_weight(window, 0.0) # throws for an unknown name
    @assert 0 < cutoff <= 1 "cutoff must lie in (0, 1], a fraction of the Nyquist frequency"
  end
end

function (params::FDKParameters)(algo::Type{<:AbstractCTRecoAlgorithm}, data::AbstractCTData)
  kind = datakind(data)
  kind isa LineIntegrals ||
    throw(ArgumentError("FDK reconstructs line integrals, the data are $(nameof(typeof(kind)))"))
  y = projections(data)
  image = params.grid(algo, data)
  T = float(eltype(y))
  launch = params.launch(algo, VoxelDrivenProjector, image, scangeometry(data); params.imagemask, eltype=T,
                         storage=params.arrayType)
  # masks and redundancy weights may be arrays too large to read for the key
  plan = @cached :algorithm FDK(image, scangeometry(data); imagemask=byidentity(params.imagemask),
                                redundancy=byidentity(params.redundancy), params.window, params.cutoff,
                                eltype=T, storage=params.arrayType, launch)
  x = plan * adapt(params.arrayType, y)
  Tomogram(adapt(Array, reshape(x, imagesize(plan))), xyzdomain(image))
end

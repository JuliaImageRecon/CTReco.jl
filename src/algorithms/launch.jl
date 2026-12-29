# The launch of the projectors: how the projections are distributed over the threads of the device. The parameters
# describe it independent of `LaunchConfig` of CTOperators.jl, with memory in MB.

"""
    AbstractLaunchParameters <: AbstractCTRecoParameters

Supertype of the parameters that choose how a projector distributes its work over the threads of the device:
[`DefaultLaunch`](@ref), [`TunedLaunch`](@ref) and [`CustomLaunch`](@ref). They change the computing time and the
memory, but the image only up to rounding. A subtype implements

    (params)(::Type{<:AbstractCTRecoAlgorithm}, projector::Type, image::GridGeometry, geometry; imagemask, eltype, storage)

for the type `projector` of a projector of CTOperators.jl, and returns its `LaunchConfig`, or `nothing` for the defaults
of the device. The keywords are those of the projector.
"""
abstract type AbstractLaunchParameters <: AbstractCTRecoParameters end

"""
    DefaultLaunch()

The rules of CTOperators.jl for the device and the scan.
"""
@parameter struct DefaultLaunch <: AbstractLaunchParameters end

(::DefaultLaunch)(::Type{<:AbstractCTRecoAlgorithm}, projector::Type, image::GridGeometry, geometry; kwargs...) = nothing

"""
    TunedLaunch(; maxbufferMB=nothing)

The fastest of a few settings, measured by `CTOperators.tune` before the first reconstruction. The result is used again
for the same scan geometry, image grid, projector, device and element type, by all algorithms built from the same plan
and, with `cache=true`, by later calls of `reconstruct` with the name of a plan.
"""
@parameter struct TunedLaunch <: AbstractLaunchParameters
  "The most memory in MB (`2^20` bytes) for the buffer of a projector, no limit if not given. FDK uses no buffer."
  maxbufferMB::Union{Nothing,Float64} = nothing

  @validate begin
    @assert isnothing(maxbufferMB) || maxbufferMB > 0 "maxbufferMB must be positive"
  end
end

(params::TunedLaunch)(::Type{<:AbstractCTRecoAlgorithm}, projector::Type, image::GridGeometry, geometry; imagemask,
                      eltype, storage) =
  @cached :shared maxsize=10 name=:launch CTOperators.tune(projector, image, geometry; eltype, storage,
                                                           imagemask=byidentity(imagemask),
                                                           maxbuffer=buffer_bytes(params.maxbufferMB))

"""
    CustomLaunch(; forwardprojection=:auto, backprojection=:auto, bufferMB=nothing, tile=nothing, voxels=nothing)

The launch with the given settings. Settings that are not given follow the rules of CTOperators.jl. `tile` is for the
projectors that trace rays, `JosephProjector`, `SiddonProjector` and `DistanceDrivenProjector`, and `voxels` for the
`VoxelDrivenProjector`, which is also the back projection of FDK. The `VoxelDrivenProjector` has only its own forward and
back projection and no buffer, and the `DistanceDrivenProjector` back projects only by `:rays`.
"""
@parameter struct CustomLaunch <: AbstractLaunchParameters
  "The forward projection: `:rays` through the whole image, `:blocks` of layers of the image, or `:auto`."
  forwardprojection::Symbol = :auto
  "The back projection: along the `:rays`, for each of the `:voxels`, or `:auto`."
  backprojection::Symbol = :auto
  "The memory in MB (`2^20` bytes) for the buffer that `:blocks` and `:voxels` use."
  bufferMB::Union{Nothing,Float64} = nothing
  "The detector columns, rows and views whose rays run together, such as `[8, 1, 8]`. `[]` keeps the order of the data."
  tile::Union{Nothing,Vector{Int}} = nothing
  "The number of neighboring voxels along `x` that a thread of the voxel-driven projector computes."
  voxels::Union{Nothing,Int} = nothing

  @validate begin
    @assert forwardprojection in (:auto, :rays, :blocks) "forwardprojection must be :auto, :rays or :blocks"
    @assert backprojection in (:auto, :rays, :voxels) "backprojection must be :auto, :rays or :voxels"
    @assert isnothing(bufferMB) || bufferMB > 0 "bufferMB must be positive"
    @assert(isnothing(bufferMB) || !(forwardprojection === backprojection === :rays),
            "bufferMB is not used if both projections go by :rays")
    @assert(isnothing(tile) || length(tile) in (0, 2, 3) && all(>(0), tile),
            "tile must have positive numbers of columns, rows and, if given, views")
    @assert isnothing(voxels) || voxels > 0 "voxels must be positive"
  end
end

function (params::CustomLaunch)(::Type{<:AbstractCTRecoAlgorithm}, projector::Type, image::GridGeometry, geometry;
                                kwargs...)
  isnothing(params.voxels) ||
    throw(ArgumentError("voxels is a setting of the VoxelDrivenProjector and FDK; the $(nameof(projector)) takes tile"))
  LaunchConfig(; params.forwardprojection, params.backprojection, buffersize=buffer_bytes(params.bufferMB),
               layout=isnothing(params.tile) ? nothing : Tuple(params.tile))
end
function (params::CustomLaunch)(::Type{<:AbstractCTRecoAlgorithm}, ::Type{<:VoxelDrivenProjector}, image::GridGeometry,
                                geometry; kwargs...)
  isnothing(params.tile) && isnothing(params.bufferMB) ||
    throw(ArgumentError("tile and bufferMB are settings of projectors that trace rays; the VoxelDrivenProjector, also in " *
                        "FDK, takes voxels"))
  LaunchConfig(; params.forwardprojection, params.backprojection,
               layout=isnothing(params.voxels) ? nothing : (params.voxels,))
end

buffer_bytes(::Nothing) = nothing
buffer_bytes(megabytes) = floor(Int, megabytes * 2^20)

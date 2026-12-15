"""
    CTReco.Iterative

The least-squares problem of CT for Tomograph.jl: [`ctproblem`](@ref) states it for a geometry and
line integrals, with a projector of CTOperators.jl and ordered subsets of the views, and Tomograph's
`solve` solves it. It does not use AbstractImageReconstruction; the reconstruction step
`IterativeParameters` wraps it. CTReco exports its names.
"""
module Iterative

using Adapt
using Compat: @compat
using Tomograms
using CTOperators
using Tomograph
using LinearOperatorCollection: RowBlockOp, normalOperator

export ctproblem
@compat public viewsubsets

"""
    viewsubsets(subsets, nviews)

The views of each of the ordered subsets: subset `k` of `n` holds the views `k, k + n, k + 2n, ...`,
so that every subset covers the whole scan. `subsets` is their number `n`, from 1 to `nviews`, or
`:views` for a subset per view.
"""
function viewsubsets(subsets::Integer, nviews::Integer)
  1 <= subsets <= nviews || throw(ArgumentError("$subsets subsets of $nviews views"))
  [k:subsets:nviews for k in 1:subsets]
end
viewsubsets(subsets::Symbol, nviews::Integer) =
  subsets === :views ? viewsubsets(nviews, nviews) :
  throw(ArgumentError("subsets are a number or :views, got :$subsets"))

"""
    ctproblem(image, geometry, y; projector=JosephProjector, detector=nothing, subsets=1, imagemask=nothing,
              arrayType=Array, launch=nothing, penalties=(), constraints=())

The problem `min ||A x - y||^2 + penalties(x)` subject to the constraints, as a `TomographicProblem`
of Tomograph.jl: `A` is the projector from the image grid `image`, a `GridGeometry`, to `geometry`,
and `y` are the line integrals, of the data size of the geometry. The image is real, in the
floating-point type of `y`, and the result of `solve` is a `Tomogram` on `image`.

`projector` is the type of the projector (`JosephProjector`, `SiddonProjector`,
`DistanceDrivenProjector` or `VoxelDrivenProjector`), `imagemask` and `launch` are its keywords, and
`arrayType` selects the device of the projector and the data. `detector`, a `DetectorSampling` of
CTOperators.jl, traces several rays per detector cell and averages their line integrals (`sampled`);
`nothing` traces one ray per cell. `penalties` and `constraints` are those
of `TomographicProblem`.

With `subsets` greater than 1 (see [`viewsubsets`](@ref)), `A` is a `RowBlockOp` of
LinearOperatorCollection.jl with a projector per subset, whose blocks the solvers of ordered subsets
(`OSSARTSpec`) visit one after another; the data are reordered to match, the views of the first
subset first. The subsets are taken from the operator of all views, so a sampling with random
positions places the rays of a view as in the full scan. With one subset, `A` is the projector, and
its normal operator projects and back projects in one pass over the rays.

```julia
problem = ctproblem(image, geometry, y; subsets=10, constraints=[PositiveProjection()])
x = solve(problem, OSSARTSpec(; iterations=5))
```
"""
function ctproblem(image::GridGeometry, geometry, y::AbstractArray; projector=JosephProjector, detector=nothing,
                   subsets=1, imagemask=nothing, arrayType=Array, launch=nothing, penalties=(), constraints=())
  g = projection_geometry(geometry)
  length(y) == prod(datasize(g)) ||
    throw(DimensionMismatch("the data have $(length(y)) values, the geometry $(prod(datasize(g))) $(datasize(g))"))
  T = float(eltype(y))
  views = viewsubsets(subsets, nviews(g))
  full = sampled(projector(image, g; imagemask, eltype=T, storage=arrayType, launch); detector)
  y = reshape(y, datasize(g))
  if length(views) == 1
    A = full
    term = DataTerm(; A, AHA=normalOperator(A), b=adapt(arrayType, vec(T.(y))))
  else
    A = RowBlockOp([CTOperators.subset(full, v) for v in views])
    term = DataTerm(; A, b=adapt(arrayType, vec(T.(y[:, :, reduce(vcat, views)]))))
  end
  TomographicProblem(ImageDomain(image), term; penalties, constraints)
end

end

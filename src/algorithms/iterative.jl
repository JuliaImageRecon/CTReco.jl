# Iterative reconstruction: the least-squares problem of CTReco.Iterative, solved with TomographicProblems.jl.

"""
    AbstractProjectionParameters <: AbstractCTRecoParameters

Supertype of the parameters that build the forward operator of an [`IterativeReconstruction`](@ref),
such as [`ProjectorParameters`](@ref) and [`OrderedSubsetsParameters`](@ref). A subtype implements

    (params)(::Type{<:AbstractCTRecoAlgorithm}, data::AbstractCTData) -> operator

for data of [`LineIntegrals`](@ref); the operator is one that [`CTProblem`](@ref) takes.
"""
abstract type AbstractProjectionParameters <: AbstractCTRecoParameters end

"""
    ProjectorParameters(; grid, projector=JosephProjector, detector=nothing, imagemask=nothing,
                        arrayType=Array, launch=DefaultLaunch())

The projector of CTOperators.jl as the forward operator. `grid` chooses the grid of the image, an
[`AbstractImageGridParameters`](@ref) such as [`ImageGridParameters`](@ref). `projector` is the type
of the projector (`JosephProjector`, `SiddonProjector`, `DistanceDrivenProjector` or
`VoxelDrivenProjector`), and `arrayType` the array type that selects the device. `detector`, a
`DetectorSampling`, traces several rays per detector cell and averages their line integrals; `nothing`
traces one ray per cell. `imagemask` is a keyword of the projector, and `launch` an
[`AbstractLaunchParameters`](@ref). The operator has the floating-point type of the
data; the algorithm keeps the projector and uses it again for data of the same scan geometry and element type.
"""
@parameter struct ProjectorParameters{G<:AbstractImageGridParameters,O,D,M,AT,L<:AbstractLaunchParameters} <:
                  AbstractProjectionParameters
  grid::G
  "The model of the rays through the voxels."
  projector::Type{O} = JosephProjector
  "Several rays per detector cell, a `DetectorSampling`."
  detector::D = nothing
  "The voxels to reconstruct, all if not given."
  imagemask::M = nothing
  "The array type of the device, such as `CuArray` for an NVIDIA GPU."
  arrayType::Type{AT} = Array
  "How the projections are distributed over the threads of the device. It changes the computing time, not the image."
  launch::L = DefaultLaunch()
end

function (params::ProjectorParameters)(algo::Type{<:AbstractCTRecoAlgorithm}, data::AbstractCTData)
  kind = datakind(data)
  kind isa LineIntegrals ||
    throw(ArgumentError("the projector takes line integrals, the data are $(nameof(typeof(kind)))"))
  image, geometry = params.grid(algo, data), projection_geometry(scangeometry(data))
  T = float(eltype(projections(data)))
  launch = params.launch(algo, params.projector, image, geometry; params.imagemask, eltype=T,
                         storage=params.arrayType)
  op = @cached :algorithm params.projector(image, geometry; imagemask=byidentity(params.imagemask), eltype=T,
                                           storage=params.arrayType, launch)
  sampled(op; params.detector)
end

"""
    OrderedSubsetsParameters(; projection, subsets=10)

The forward operator of `projection`, an [`AbstractProjectionParameters`](@ref), split into
[`OrderedSubsets`](@ref). `subsets` is the number of subsets of the views, or `:views` for a subset
per view. The plans `"sirt"`, `"sart"` and `"ossart"` use it.
"""
@parameter struct OrderedSubsetsParameters{P<:AbstractProjectionParameters} <: AbstractProjectionParameters
  projection::P
  "Groups of views that are used in turn. More subsets need fewer iterations and give more noise."
  subsets::Union{Int,Symbol} = 10
end

(params::OrderedSubsetsParameters)(algo::Type{<:AbstractCTRecoAlgorithm}, data::AbstractCTData) =
  OrderedSubsets(params.projection(algo, data), params.subsets)

"""
    AbstractPenaltyParameters <: AbstractCTRecoParameters

Supertype of penalties that are built for an image, instead of the list in [`RegularizationParameters`](@ref), such as a
penalty of a wavelet transform. A subtype implements

    (params)(algo, image::GridGeometry, ctx::Context) -> penalties

and returns the list of penalties for the image grid `image`. Operators in it are built for the element type and the array
type of `ctx`, the `Context` of TomographicProblems.jl.
"""
abstract type AbstractPenaltyParameters <: AbstractCTRecoParameters end

"""
    AbstractConstraintParameters <: AbstractCTRecoParameters

Supertype of constraints that are built for an image, like [`AbstractPenaltyParameters`](@ref) with the same method.
"""
abstract type AbstractConstraintParameters <: AbstractCTRecoParameters end

"""
    ConstraintParameters(; enforcePositive=false)

The usual constraint of an image: with `enforcePositive`, its values are not negative.
"""
@parameter struct ConstraintParameters <: AbstractConstraintParameters
  "Attenuation is never negative. Sets negative values to zero."
  enforcePositive::Bool = false
end
(params::ConstraintParameters)(::Type{<:AbstractCTRecoAlgorithm}, image::GridGeometry, ctx::Context) =
  params.enforcePositive ? [PositiveProjection()] : AbstractConstraint[]

"""
    RegularizationParameters(; penalties=AbstractPenalty[], constraints=ConstraintParameters())

The penalties and constraints of an iterative reconstruction. `penalties` is a list of terms of TomographicProblems.jl such
as `L2(λ)`, `L1(λ)`, `TV(λ)` or `Transformed(W, L1(λ))`, or an [`AbstractPenaltyParameters`](@ref) that builds the list for
the image. `constraints` are the [`ConstraintParameters`](@ref), other [`AbstractConstraintParameters`](@ref), or a list
such as `[Projection(f)]`.

```julia
RegularizationParameters(penalties=[TV(1e-3)], constraints=ConstraintParameters(enforcePositive=true))
```
"""
@parameter struct RegularizationParameters{P<:Union{Vector{<:PenaltyTerm},AbstractPenaltyParameters},
                                           C<:Union{Vector{<:ConstraintTerm},AbstractConstraintParameters}} <:
                  AbstractCTRecoParameters
  "Knowledge about the image, such as `[TV(0.01)]` for few edges. Larger numbers give a smoother image."
  penalties::P = AbstractPenalty[]
  "What the image must satisfy."
  constraints::C = ConstraintParameters()
end

# The terms of a list, or a function that builds them for the context of the problem
regularizers(terms::Vector, algo, image) = terms
regularizers(params, algo, image) = ctx -> params(algo, image, ctx)

"""
    LeastSquaresSolverParameter(; solver=CGNRSpec(), regParams=RegularizationParameters())

The solver of an [`IterativeReconstruction`](@ref) and its [`RegularizationParameters`](@ref). `solver` is a solver spec
of TomographicProblems.jl with the options of the solver, such as `CGNRSpec()`, `FISTASpec(iterations=50)` or
`OSSARTSpec(relaxation=0.5)`, or a subtype of `TomographicProblems.AbstractLinearSolverSpec` of your own.
"""
@parameter struct LeastSquaresSolverParameter{S<:AbstractLinearSolverSpec,R<:RegularizationParameters} <:
                  AbstractCTRecoParameters
  "The method that computes the image, with its options."
  solver::S = CGNRSpec()
  regParams::R = RegularizationParameters()
end

"""
    (params::LeastSquaresSolverParameter)(algo, A) -> (spec, penalties, constraints)

The solver spec, and the penalties and constraints of `regParams` for the image grid of the operator `A`.
"""
function (params::LeastSquaresSolverParameter)(algo::Type{<:AbstractCTRecoAlgorithm}, A)
  params.solver isa KaczmarzSpec &&
    throw(ArgumentError("KaczmarzSpec needs single rows of the operator, which the projectors do not have; OSSARTSpec " *
                        "uses blocks of rows"))
  params.solver isa RegLSSpec && params.solver.normalizeReg isa SystemMatrixBasedNormalization &&
    throw(ArgumentError("SystemMatrixBasedNormalization needs single rows of the operator, which the projectors do not " *
                        "have; MeasurementBasedNormalization uses the data"))
  (; penalties, constraints) = params.regParams
  image = imagegrid(A)
  params.solver, regularizers(penalties, algo, image), regularizers(constraints, algo, image)
end

"""
    IterativeReconstruction(; preprocessing=LineIntegralParameters(), projection,
                            solverParams=LeastSquaresSolverParameter())

A reconstruction that solves the least-squares problem of a projector ([`CTProblem`](@ref)) with
TomographicProblems.jl: the `preprocessing` of the data, an [`AbstractPreprocessingParameters`](@ref),
the `projection`, an [`AbstractProjectionParameters`](@ref), that builds the forward operator, and the
`solverParams`, [`LeastSquaresSolverParameter`](@ref), that solve it. The plan `"iterative"` holds its
steps with their defaults, `"sirt"`, `"sart"` and `"ossart"` choose OSSART with one subset, a subset
per view and 10 subsets. Parameters are set by name:

```julia
x = reconstruct("ossart", data; recoSize=(128, 128, 64), subsets=20, iterations=5, enforcePositive=true)
x = reconstruct("iterative", data; recoSize=(128, 128), solver=FISTASpec(), penalties=[TV(1e-3)])
```

The result is a `Tomogram` in host memory, in the floating-point type of the data.
"""
@reconstruction struct IterativeReconstruction{P<:AbstractPreprocessingParameters,O<:AbstractProjectionParameters,
                                               S<:LeastSquaresSolverParameter} <: AbstractCTRecoAlgorithm
  preprocessing::P = LineIntegralParameters()
  projection::O
  solverParams::S = LeastSquaresSolverParameter()
end

function AbstractImageReconstruction.perform(algo::IterativeReconstruction, data::AbstractCTData)
  lines = algo.preprocessing(IterativeReconstruction, data)
  A = algo.projection(IterativeReconstruction, lines)
  spec, penalties, constraints = algo.solverParams(IterativeReconstruction, A)
  solve(CTProblem(A, projections(lines); penalties, constraints), spec)
end

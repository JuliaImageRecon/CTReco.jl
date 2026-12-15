# Iterative reconstruction: the least-squares problem of CTReco.Iterative, solved with Tomograph.jl.

"""
    ProjectorParameters(; image, projector=JosephProjector, detector=nothing, imagemask=nothing, subsets=1,
                        arrayType=Array, launch=nothing)

The forward operator of an [`IterativeReconstruction`](@ref): the keywords of [`ctproblem`](@ref).
`image` is the grid of the image, a `GridGeometry`, `projector` the type of the projector of
CTOperators.jl, `detector` a `DetectorSampling` for several rays per detector cell, `subsets` the
number of ordered subsets of the views or `:views` for a subset per view, and `arrayType` the array
type that selects the device.
"""
@parameter struct ProjectorParameters{G<:GridGeometry,O,D,M,AT,L} <: AbstractCTRecoParameters
  image::G
  projector::Type{O} = JosephProjector
  detector::D = nothing
  imagemask::M = nothing
  subsets::Union{Int,Symbol} = 1
  arrayType::Type{AT} = Array
  launch::L = nothing
end

"""
    (params::ProjectorParameters)(algo, data::AbstractCTData; penalties, constraints) -> TomographicProblem

The problem of [`ctproblem`](@ref) for the line integrals of `data`.
"""
function (params::ProjectorParameters)(::Type{<:AbstractCTRecoAlgorithm}, data::AbstractCTData; penalties=(),
                                       constraints=())
  kind = datakind(data)
  kind isa LineIntegrals ||
    throw(ArgumentError("the projector takes line integrals, the data are $(nameof(typeof(kind)))"))
  ctproblem(params.image, scangeometry(data), projections(data); params.projector, params.detector,
            params.imagemask, params.subsets, params.arrayType, params.launch, penalties, constraints)
end

"""
    RegularizationParameters(; penalties=[], constraints=[])

The penalties and constraints of an iterative reconstruction, as terms of Tomograph.jl: penalties such
as `L2(λ)`, `L1(λ)`, `TV(λ)` or `Transformed(W, L1(λ))`, constraints such as `PositiveProjection()`.
Each is a vector, or a function of Tomograph's `Context` that builds the vector for the storage of the
problem (see `TomographicProblem`).

```julia
RegularizationParameters(penalties=[TV(1e-3)], constraints=[PositiveProjection()])
```
"""
@parameter struct RegularizationParameters{P,C} <: AbstractCTRecoParameters
  penalties::P = []
  constraints::C = []
end

"""
    LeastSquaresParameters(; solver=CGNRSpec, regParams=RegularizationParameters(), normalizeReg=NoNormalization(),
                           iterations=10, relaxation=nothing, rho=nothing, iterationsInner=nothing,
                           iterationsCG=nothing, absTol=nothing, relTol=nothing, tolInner=nothing,
                           verbose=false, restart=nothing, vary_rho=nothing)

The solver of an [`IterativeReconstruction`](@ref), its options and its
[`RegularizationParameters`](@ref). `solver` is a solver spec type of Tomograph.jl, such as
`OSSARTSpec`, `CGNRSpec` or `FISTASpec`, or a solver type of RegularizedLeastSquares.jl. Except for
`solver` and `regParams`, a field is an option of the solver of the same name; options that are
`nothing` and options the solver does not have are left out, and the solver uses its own default (see
`Tomograph.solverspec`).

* `normalizeReg`: the scaling of the weights of the penalties, `NoNormalization()`,
  `MeasurementBasedNormalization()` or `SystemMatrixBasedNormalization()`
* `iterations`: the iterations; for OSSART the passes through all subsets, for SplitBregman the
  outer iterations
* `relaxation`: the relaxation of OSSART, in (0, 2)
* `rho`: the penalty parameter of ADMM and SplitBregman, the step size of FISTA, POGM and OptISTA
* `iterationsInner`: the inner iterations of SplitBregman
* `iterationsCG`: the CG iterations of ADMM and SplitBregman
* `absTol`, `relTol`, `tolInner`: the absolute and relative tolerances, and that of the CG iterations
  of ADMM and SplitBregman
* `verbose`: print the iterations of the solvers that support it
* `restart`: the restart of FISTA and POGM, `:none` or `:gradient`
* `vary_rho`: the adaptation of `rho` in ADMM, `:none`, `:balance` or `:PnP`
"""
@parameter struct LeastSquaresParameters{SL,R<:RegularizationParameters,N<:AbstractRegularizationNormalization} <:
                  AbstractCTRecoParameters
  solver::Type{SL} = CGNRSpec
  regParams::R = RegularizationParameters()
  normalizeReg::N = NoNormalization()
  iterations::Int = 10
  relaxation::Union{Float64,Nothing} = nothing
  rho::Union{Float64,Nothing} = nothing
  iterationsInner::Union{Int,Nothing} = nothing
  iterationsCG::Union{Int,Nothing} = nothing
  absTol::Union{Float64,Nothing} = nothing
  relTol::Union{Float64,Nothing} = nothing
  tolInner::Union{Float64,Nothing} = nothing
  verbose::Bool = false
  restart::Union{Symbol,Nothing} = nothing
  vary_rho::Union{Symbol,Nothing} = nothing

  @validate begin
    @assert iterations > 0 "iterations must be positive"
    @assert isnothing(relaxation) || 0 < relaxation < 2 "relaxation must lie in (0, 2)"
  end
end

"""
    (params::LeastSquaresParameters)(algo) -> (spec, penalties, constraints)

The solver spec of Tomograph.jl with the options of `params`, and the penalties and constraints of its
`regParams`.
"""
function (params::LeastSquaresParameters{SL})(::Type{<:AbstractCTRecoAlgorithm}) where {SL}
  spec = solverspec(SL; params.normalizeReg, params.iterations, params.relaxation, params.rho, params.iterationsInner,
                    params.iterationsCG, params.absTol, params.relTol, params.tolInner, params.verbose,
                    params.restart, params.vary_rho)
  spec, params.regParams.penalties, params.regParams.constraints
end

"""
    IterativeParameters(; preprocessing=LineIntegralParameters(), projection, solverParams=LeastSquaresParameters())

The parameters of an [`IterativeReconstruction`](@ref): the `preprocessing` of the data, an
[`AbstractPreprocessingParameters`](@ref), the `projection`, [`ProjectorParameters`](@ref), that
states the problem, and the `solverParams`, [`LeastSquaresParameters`](@ref), that solve it.
"""
@parameter struct IterativeParameters{P<:AbstractPreprocessingParameters,O<:ProjectorParameters,
                                      S<:LeastSquaresParameters} <: AbstractCTRecoParameters
  preprocessing::P = LineIntegralParameters()
  projection::O
  solverParams::S = LeastSquaresParameters()
end

"""
    IterativeReconstruction(parameter::IterativeParameters)

A reconstruction that solves the least-squares problem of a projector ([`ctproblem`](@ref)) with
Tomograph.jl. The plan `"iterative"` holds its steps with their defaults, `"sirt"`, `"sart"` and
`"ossart"` choose OSSART with one subset, a subset per view and 10 subsets. Parameters are set by name:

```julia
x = reconstruct("ossart", data; image, subsets=20, iterations=5, constraints=[PositiveProjection()])
x = reconstruct("iterative", data; image, solver=FISTASpec, penalties=[TV(1e-3)], arrayType=CuArray)
```

The result is a `Tomogram` on `image` in host memory, in the floating-point type of the data.
"""
@reconstruction mutable struct IterativeReconstruction{P<:IterativeParameters} <: AbstractCTRecoAlgorithm
  @parameter parameter::P
end

function (params::IterativeParameters)(algo::Type{<:IterativeReconstruction}, data::AbstractCTData)
  spec, penalties, constraints = params.solverParams(algo)
  problem = params.projection(algo, params.preprocessing(algo, data); penalties, constraints)
  solve(problem, spec)
end

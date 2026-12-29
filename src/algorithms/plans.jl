# Plan files: the registry of the modality CT, plans and reconstruction by name, and the values of plan
# files that AbstractImageReconstruction.jl does not write itself.

const DEFAULT_PLANS_PATH = @path joinpath(@__DIR__, "..", "..", "reconstructions")
const PLANS = PlanRegistry(modules=[CTReco, CTOperators, Tomograms, TomographicProblems, RegularizedLeastSquares])
AbstractImageReconstruction.registry(::CT) = PLANS

"""
    CTRecoPlan(name; kwargs...) -> RecoPlan

The plan `name` of the modality [`CT`](@ref) with the parameters `kwargs` set: `RecoPlan(CT(), name;
kwargs...)` of AbstractImageReconstruction.jl. `name` is the name of a plan of CTReco such as `"fdk"`, of a
plan in a folder added with `addplans!(CT(), folder)`, or the path of a plan file. `build(plan)` gives the
algorithm.
"""
CTRecoPlan(name::AbstractString; kwargs...) = RecoPlan(CT(), name; kwargs...)

"""
    CTRecoPlans() -> Vector{String}

The names of the plans of the modality [`CT`](@ref) for [`CTRecoPlan`](@ref) and `reconstruct`: `RecoPlans(CT())` of
AbstractImageReconstruction.jl.
"""
CTRecoPlans() = RecoPlans(CT())

"""
    CTRecoForm(name; kwargs...) -> RecoForm

The form `name` of the modality [`CT`](@ref) with the settings `kwargs`: `RecoForm(CT(), name; kwargs...)` of
AbstractImageReconstruction.jl. `name` is one of the names in [`CTRecoForms`](@ref) or the path of a file with a form.
"""
CTRecoForm(name::AbstractString; kwargs...) = RecoForm(CT(), name; kwargs...)

"""
    CTRecoForms()

The forms of the modality [`CT`](@ref) with their names, labels and help texts: `RecoForms(CT())` of
AbstractImageReconstruction.jl.
"""
CTRecoForms() = RecoForms(CT())

"""
    reconstruct(name::AbstractString, data::AbstractCTData; cache=false, kwargs...)

Reconstruct `data` with the plan `name` of the modality [`CT`](@ref), with the parameters `kwargs`:
`reconstruct(CT(), name, data; cache, kwargs...)` of AbstractImageReconstruction.jl. `name` is the name
of a plan of CTReco such as `"fdk"`, of a plan in a folder added with `addplans!(CT(), folder)`, or the
path of a plan file.

# Example

```julia
x = reconstruct("fdk", data; recoSize=(128, 128, 64))
```
"""
AbstractImageReconstruction.reconstruct(name::AbstractString, data::AbstractCTData; kwargs...) =
  reconstruct(CT(), name, data; kwargs...)

# The version of the parameters in plan files, raised when a saved type or property is renamed or removed
AbstractImageReconstruction.planversion(::AbstractCTModality) = v"0.1"

# Values of plan files: the types listed here, of CTReco and of the packages whose types its parameters offer. Other
# types, such as `ArrayRedundancy` or spaces of other packages, define their own `lower` and `lift`. Penalties,
# constraints and normalizations are written by TomographicProblems.
for T in (FullScan, ParkerWeights, CTScanner, DefaultSpace, LPS, RAS)
  @eval StructUtils.lower(::AbstractCTModality, ::$T) = Dict{String,Any}()
  @eval StructUtils.lift(::AbstractCTModality, ::Type{$T}, source::AbstractDict) = $T(), source
end

# LaunchConfig by its fields; it has only the constructor without type parameters
StructUtils.lower(::AbstractCTModality, x::LaunchConfig) = StructUtils.make(Dict{String,Any}, x)
function StructUtils.lift(m::AbstractCTModality, ::Type{T}, source::AbstractDict) where {T<:LaunchConfig}
  # fields that the file does not have keep their defaults
  names = filter(name -> haskey(source, string(name)), fieldnames(LaunchConfig))
  fields = map(name -> first(StructUtils.lift(m, fieldtype(T, name), source[string(name)])), names)
  LaunchConfig(; NamedTuple{names}(fields)...), source
end

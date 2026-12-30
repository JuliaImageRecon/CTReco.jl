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
    CTReco.help(name)
    CTReco.help(name, setting)
    CTReco.help(form, setting)

A description of all settings of the form `name` with their values, limits and choices, or of one `setting`:
`help(CT(), name, setting)` of AbstractImageReconstruction.jl. The names are those in [`CTRecoForms`](@ref). A `form` can
stand for its name.

# Example

```julia
CTReco.help("iterative", :solver)
```
"""
help(name::AbstractString, setting...) = AbstractImageReconstruction.help(CT(), name, setting...)
help(form::RecoForm, setting...) = AbstractImageReconstruction.help(form, setting...)

"""
    reconstruct(name::AbstractString, data::AbstractCTData; cache=true, kwargs...)

Reconstruct `data` with the plan `name` of the modality [`CT`](@ref), with the parameters `kwargs`:
`reconstruct(CT(), name, data; cache, kwargs...)` of AbstractImageReconstruction.jl. `name` is the name
of a plan of CTReco such as `"fdk"`, of a plan in a folder added with `addplans!(CT(), folder)`, or the
path of a plan file.

Later calls with the same name reuse cached results, such as the setting found by [`TunedLaunch`](@ref), as long as what they depend on is the same.
The results stay in memory: `cache=false` turns this off for a call, `emptycaches!(CT())` frees the memory, and
`cachesize!(CT(), n)` sets how many plans keep their results, 3 by default.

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

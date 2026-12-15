# Plan files: TOML files of RecoPlans (AbstractImageReconstruction.jl), found by name in the folders
# of recoPlanPaths, the last added first. The names follow MPIReco.jl and MRIReco.jl.

const DEFAULT_PLANS_PATH = @path joinpath(@__DIR__, "..", "..", "reco_plans")
const recoPlanPaths = AbstractString[DEFAULT_PLANS_PATH]
const recoPlanModules = Module[AbstractImageReconstruction, CTOperators, CTData, CTReco, Tomograph, RegularizedLeastSquares]

"""
    CTReco.addRecoPlanPath(path)

Add the folder `path` to the folders in which [`CTRecoPlan`](@ref) and `reconstruct` look for plan
files, for the current Julia session. Added folders are searched first, the last added first, so a
plan file with the name of a plan of CTReco, for example `fdk.toml`, replaces it.
"""
addRecoPlanPath(path::AbstractString) = (path in recoPlanPaths || pushfirst!(recoPlanPaths, path); nothing)

"""
    CTReco.getRecoPlanList(; full=false)

The names of the plans that [`CTRecoPlan`](@ref) and `reconstruct` find; with `full`, the paths of
their files.
"""
function getRecoPlanList(; full::Bool=false)
  files = String[]
  for dir in recoPlanPaths
    isdir(dir) || continue
    for file in readdir(dir)
      endswith(file, ".toml") || continue
      push!(files, full ? joinpath(dir, file) : first(splitext(file)))
    end
  end
  files
end

"""
    CTReco.addRecoPlanModule(mod::Module)

Add the module `mod` to the modules whose exported types plan files can name, for example a module
with parameters of your own.
"""
addRecoPlanModule(mod::Module) = (mod in recoPlanModules || push!(recoPlanModules, mod); nothing)

"""
    CTReco.getRecoPlanModules()

The modules whose exported types plan files can name.
"""
getRecoPlanModules() = recoPlanModules

function planpath(name::AbstractString)
  isfile(name) && return name
  for dir in recoPlanPaths
    file = joinpath(dir, string(name, ".toml"))
    isfile(file) && return file
  end
  throw(ArgumentError("no plan $name: neither a file nor a plan in the folders $(join(recoPlanPaths, ", "))"))
end

"""
    CTRecoPlan(name, modules=CTReco.getRecoPlanModules(); kwargs...) -> RecoPlan

The plan `name`, the name of a plan of CTReco such as `"fdk"`, of a plan in a folder added with
[`CTReco.addRecoPlanPath`](@ref), or the path of a plan file, with the parameters `kwargs` set.
`build(plan)` (AbstractImageReconstruction.jl) gives the algorithm. `modules` are the modules whose
types the plan file can name.
"""
CTRecoPlan(name::AbstractString, modules=getRecoPlanModules(); kwargs...) = loadRecoPlan(name, modules; kwargs...)

function loadRecoPlan(name::AbstractString, modules; kwargs...)
  plan = open(io -> loadPlan(io, modules; field_style=CTRecoStyle()), planpath(name))
  # parameters and algorithms first, as they replace parts of the plan, then the values
  nested = filter(kw -> last(kw) isa Union{AbstractImageReconstructionAlgorithm,AbstractImageReconstructionParameters,
                                            AbstractRecoPlan}, collect(kwargs))
  setAll!(plan; nested...)
  setAll!(plan; filter(!in(nested), collect(kwargs))...)
  plan
end

"""
    reconstruct(name::AbstractString, data::AbstractCTData; modules=CTReco.getRecoPlanModules(), kwargs...)

Reconstruct `data` with the plan `name`, see [`CTRecoPlan`](@ref), with the parameters `kwargs`.

# Example

```julia
image = GridGeometry((128, 128, 64); center=(0, 0, 0))
x = reconstruct("fdk", data; image)
```
"""
AbstractImageReconstruction.reconstruct(name::AbstractString, data::AbstractCTData; modules=getRecoPlanModules(),
                                        kwargs...) =
  reconstruct(build(loadRecoPlan(name, modules; kwargs...)), data)

# The values of plan files in CTRecoStyle are read as in RecoPlanStyle: AbstractImageReconstruction's
# CustomPlanStyle delegates only writing to it. The values the plans of CTReco hold are types (the
# solver) and symbols.
StructUtils.lift(::CTRecoStyle, ::Type{Symbol}, source::AbstractString) =
  StructUtils.lift(RecoPlanStyle(), Symbol, source)
StructUtils.lift(::CTRecoStyle, T::Type{<:Type}, source::Dict) = StructUtils.lift(RecoPlanStyle(), T, source)
StructUtils.lift(::CTRecoStyle, ::Type{Nothing}, source::Dict) = StructUtils.lift(RecoPlanStyle(), Nothing, source)

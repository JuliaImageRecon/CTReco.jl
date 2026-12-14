# Plan files: TOML files of RecoPlans (AbstractImageReconstruction.jl), found by name in the folders
# of plan_paths(), the last added first.

const DEFAULT_PLAN_PATH = @path joinpath(@__DIR__, "..", "..", "reco_plans")
const PLAN_PATHS = AbstractString[DEFAULT_PLAN_PATH]
const PLAN_MODULES = Module[AbstractImageReconstruction, CTOperators, CTData, CTReco, Tomograph, RegularizedLeastSquares]

"""
    add_plan_path(path)

Add the folder `path` to the folders in which [`ctreco_plan`](@ref) and `reconstruct` look for plan
files, for the current Julia session. Added folders are searched first, the last added first, so a
plan file with the name of a plan of CTReco, for example `fdk.toml`, replaces it.
"""
add_plan_path(path::AbstractString) = (path in PLAN_PATHS || pushfirst!(PLAN_PATHS, path); nothing)

"""
    plan_paths()

The folders in which [`ctreco_plan`](@ref) and `reconstruct` look for plan files, in the order in
which they are searched.
"""
plan_paths() = copy(PLAN_PATHS)

"""
    plan_list(; full=false)

The names of the plan files in the folders of [`plan_paths`](@ref); with `full`, their paths.
"""
function plan_list(; full::Bool=false)
  files = String[]
  for dir in PLAN_PATHS
    isdir(dir) || continue
    for file in readdir(dir)
      endswith(file, ".toml") || continue
      push!(files, full ? joinpath(dir, file) : first(splitext(file)))
    end
  end
  files
end

"""
    add_plan_module(mod::Module)

Add the module `mod` to the modules whose types plan files can name, for example a module with
parameters of your own.
"""
add_plan_module(mod::Module) = (mod in PLAN_MODULES || push!(PLAN_MODULES, mod); nothing)

"""
    plan_modules()

The modules whose types plan files can name.
"""
plan_modules() = copy(PLAN_MODULES)

function plan_path(name::AbstractString)
  isfile(name) && return name
  for dir in PLAN_PATHS
    file = joinpath(dir, string(name, ".toml"))
    isfile(file) && return file
  end
  throw(ArgumentError("no plan $name: neither a file nor a plan in the folders $(join(PLAN_PATHS, ", "))"))
end

"""
    ctreco_plan(name; modules=plan_modules(), kwargs...) -> RecoPlan

The plan `name`, the name of a plan file in the folders of [`plan_paths`](@ref) (such as `"fdk"`) or
the path of a plan file, with the parameters `kwargs` set. `build(plan)` (AbstractImageReconstruction.jl)
gives the algorithm.
"""
function ctreco_plan(name::AbstractString; modules=PLAN_MODULES, kwargs...)
  plan = open(io -> loadPlan(io, modules; field_style=CTRecoStyle()), plan_path(name))
  # parameters and algorithms first, as they replace parts of the plan, then the values
  nested = filter(kw -> last(kw) isa Union{AbstractImageReconstructionAlgorithm,AbstractImageReconstructionParameters,
                                            AbstractRecoPlan}, collect(kwargs))
  setAll!(plan; nested...)
  setAll!(plan; filter(!in(nested), collect(kwargs))...)
  plan
end

"""
    reconstruct(name::AbstractString, data::AbstractCTData; kwargs...)

Reconstruct `data` with the plan `name`, see [`ctreco_plan`](@ref), with the parameters `kwargs`.

# Example

```julia
image = GridGeometry((128, 128, 64); center=(0, 0, 0))
x = reconstruct("fdk", data; image)
```
"""
AbstractImageReconstruction.reconstruct(name::AbstractString, data::AbstractCTData; modules=PLAN_MODULES, kwargs...) =
  reconstruct(build(ctreco_plan(name; modules, kwargs...)), data)

# The values of plan files in CTRecoStyle are read as in RecoPlanStyle: AbstractImageReconstruction's
# CustomPlanStyle delegates only writing to it. The values the plans of CTReco hold are types (the
# solver) and symbols.
StructUtils.lift(::CTRecoStyle, ::Type{Symbol}, source::AbstractString) =
  StructUtils.lift(RecoPlanStyle(), Symbol, source)
StructUtils.lift(::CTRecoStyle, T::Type{<:Type}, source::Dict) = StructUtils.lift(RecoPlanStyle(), T, source)
StructUtils.lift(::CTRecoStyle, ::Type{Nothing}, source::Dict) = StructUtils.lift(RecoPlanStyle(), Nothing, source)

# # Configure a Reconstruction with Plans
#
# A reconstruction of CTReco is an algorithm of
# [AbstractImageReconstruction.jl](https://github.com/JuliaImageRecon/AbstractImageReconstruction.jl)
# with its parameters, nested in steps. A plan is such an algorithm with parameters still open; the
# plans of CTReco are TOML files with names such as `"fdk"` or `"ossart"`. This guide sets
# parameters, builds an algorithm once to reuse it, replaces a step, and stores plans of its own.

using CTReco

# A small parallel-beam scan to reconstruct:

geometry = parallel_beam(; angles=range(0, pi, 91)[1:90], nu=64, nv=1, du=1.0)
image = GridGeometry((48, 48); center=(0, 0))
data = CTScan(rand(Float32, 64, 1, 90), geometry);

# ## Finding a plan
#
# [`CTReco.getRecoPlanList`](@ref) lists the plans that are found:

CTReco.getRecoPlanList()

# `"fdk"` and `"fbp"` are the analytic reconstruction under its two names; `"iterative"` holds the
# steps of the iterative reconstruction with their defaults, and `"sirt"`, `"sart"` and `"ossart"`
# preconfigure it for OS-SART ([Use Ordered Subsets](@ref)).
#
# ## Setting parameters by name
#
# `reconstruct(name, data; kwargs...)` loads the plan, sets the parameters by their names, wherever
# they are in the steps, builds the algorithm and reconstructs:

x = reconstruct("ossart", data; image, iterations=5, constraints=[PositiveProjection()]);

# [`CTRecoPlan`](@ref) returns the plan itself. Shown, it lists its steps and their parameters,
# with those not yet set:

plan = CTRecoPlan("ossart"; image)

# Parameters can also be set on the plan, step by step:

plan.parameter.solverParams.iterations = 3
plan.parameter.projection.subsets = 6;

# ## Reusing an algorithm
#
# `build` turns the plan into the algorithm. Applied to several data sets, the algorithm keeps its
# parameters:

algo = build(plan)
x1 = reconstruct(algo, data)
x2 = reconstruct(algo, CTScan(rand(Float32, 64, 1, 90), geometry));

# ## Replacing a step
#
# A step is itself a set of parameters, and a parameter of the right type replaces it. The solver of
# the iterative plan, for example, with FISTA and a total variation penalty:

solver = LeastSquaresSolverParameter(; solver=FISTASpec, iterations=50,
                                     regParams=RegularizationParameters(; penalties=[TV(0.01)]))
x = reconstruct("iterative", data; image, solverParams=solver);

# ## Storing your own plan
#
# A plan file is a TOML file that holds the structure of the algorithm and the parameters set in it.
# The plan `"ossart"` of CTReco, for example:

print(read(joinpath(pkgdir(CTReco), "reco_plans", "ossart.toml"), String))

# A plan of your own starts from a copy, here with 20 subsets and 4 passes:

dir = mktempdir()
text = read(joinpath(pkgdir(CTReco), "reco_plans", "ossart.toml"), String)
text = replace(text, "_value = 10" => "_value = 20", "iterations = 10" => "iterations = 4")
write(joinpath(dir, "fastossart.toml"), text);

# [`CTReco.addRecoPlanPath`](@ref) adds the folder to those in which plans are looked up, first; a plan of
# your own with the name of a plan of CTReco replaces it:

CTReco.addRecoPlanPath(dir)
plan = CTRecoPlan("fastossart"; image)
plan.parameter.projection.subsets, plan.parameter.solverParams.iterations

# A plan file can also be given by its path, `reconstruct(joinpath(dir, "fastossart.toml"), data;
# image)`. Plan files name types by their module; [`CTReco.addRecoPlanModule`](@ref) adds a module whose
# types they may name, for example one with parameters of your own (see
# [Add Parameters of Your Own](@ref)).
#
# The functions for folders and modules are not exported, because other packages such as MPIReco.jl
# export functions of the same names.

# # Configure a Reconstruction
#
# A reconstruction of CTReco has a name, such as `"fdk"` or `"ossart"`, and settings. A form lists the
# settings that matter for most scans. Behind it is a plan of
# [AbstractImageReconstruction.jl](https://github.com/JuliaImageRecon/AbstractImageReconstruction.jl),
# which describes all steps of the algorithm with all their parameters. This guide shows how to use
# the form and the plan, reuse an algorithm for several data sets, replace a step and store a
# reconstruction of your own.

using CTReco

# The examples reconstruct a small parallel-beam scan:

geometry = parallel_beam(; angles=range(0, pi, 91)[1:90], nu=64, nv=1, du=1.0)
data = CTScan(rand(Float32, 64, 1, 90), geometry);

# ## Finding a reconstruction
#
# [`CTRecoForms`](@ref) lists the reconstructions with a short description:

CTRecoForms()

# [`CTRecoForm`](@ref) shows the settings of one of them, with their values, limits and choices:

form = CTRecoForm("fbp")

# [`CTReco.help`](@ref) describes a setting, for example what its choices do, or without a key all settings. The page
# [Reconstructions](@ref) has this description of all reconstructions:

CTReco.help("fbp", :drift)

# ## Setting values by name
#
# `reconstruct(name, data; kwargs...)` takes the settings as keywords. A choice is given by its name:

x = reconstruct("fbp", data; recoSize=(48, 48), window="Shepp-Logan");

# The form can also be filled in first. The REPL completes the settings after `form.` and the tab key:

form.recoSize = (48, 48)
form.window = "Hamming"
x = reconstruct(build(form), data);

# Some choices replace a step of the reconstruction and bring settings of their own. The solver of the
# iterative reconstruction is such a choice, with the penalties as another setting. Not every solver takes
# every penalty, see [Reconstruction as an Inverse Problem](@ref):

x = reconstruct("iterative", data; recoSize=(48, 48), solver="FISTA", iterations=20, penalties=[TV(0.01)]);

# With a constant dark field, the form has a setting for its value:

form.dark = "constant"
form.darkValue = 100
form

# A wrong value gives an error that names the setting:

try
  form.cutoff = 2
catch err
  showerror(stdout, err)
end

# ## Setting all parameters
#
# The plan has more parameters than the form. They are set by their names as keywords as well, here
# the smallest transmitted fraction of the preprocessing:

x = reconstruct("ossart", data; recoSize=(48, 48), floor=1e-4);

# `RecoPlan(form)` is the plan of a form, and [`CTRecoPlan`](@ref) returns the plan of a name. Displaying it
# lists the steps and their parameters, including those that are not set:

plan = CTRecoPlan("ossart"; recoSize=(48, 48))

# Parameters can also be set directly in a step of the plan:

plan.solverParams.solver.iterations = 3
plan.projection.subsets = 6;

# ## Reusing an algorithm
#
# `build` turns the plan into the algorithm. The algorithm can be applied to several data sets with
# the same parameters. It keeps the projector, and uses it again for data of the same scan:

algo = build(plan)
x1 = reconstruct(algo, data)
x2 = reconstruct(algo, CTScan(rand(Float32, 64, 1, 90), geometry));

# ## Replacing a step
#
# A step is a set of parameters, and it can be replaced by another object of the right type. This is
# the reconstruction with FISTA from above with parameter objects:

solver = LeastSquaresSolverParameter(; solver=FISTASpec(; iterations=20),
                                     regParams=RegularizationParameters(; penalties=[TV(0.01)]))
x = reconstruct("iterative", data; recoSize=(48, 48), solverParams=solver);

# ## Creating the algorithm directly
#
# Names, forms and plans are optional. An algorithm is a struct with a set of parameters for each step, and all of
# them have keyword constructors. This is the same reconstruction without a plan:

algo = IterativeReconstruction(;
  preprocessing=LineIntegralParameters(),
  projection=ProjectorParameters(; grid=ImageGridParameters(; recoSize=(48, 48))),
  solverParams=solver)
reconstruct(algo, data) ≈ x

# The analytic reconstruction `"fbp"` is an [`AnalyticReconstruction`](@ref):

algo = AnalyticReconstruction(; reconstruction=FDKParameters(; grid=ImageGridParameters(; recoSize=(48, 48)), window=:hamming))
x = reconstruct(algo, data);

# The parameters can also be called on their own, for example to get the line integrals. The projector and the solver
# work without them as well, on arrays:

lines = LineIntegralParameters()(IterativeReconstruction, data)
A = JosephProjector(GridGeometry((48, 48); spacing=(1, 1), center=(0, 0)), geometry)
x = solve(CTProblem(A, projections(lines); penalties=[TV(0.01)]), FISTASpec(; iterations=20));

# [Add a Reconstruction Algorithm](@ref) combines the steps in another order.
#
# ## Storing your own reconstruction
#
# A reconstruction with other values can be stored under a name of its own. Here we change `"ossart"` to
# 20 subsets and 4 passes. `saveForm` writes the form together with its plan:

form = CTRecoForm("ossart"; subsets=20, iterations=4)
dir = mktempdir()
saveForm(joinpath(dir, "fastossart.toml"), form, CT())

# `addplans!` adds the folder to those in which reconstructions are looked up. It is searched first, so a
# file with the name of a reconstruction of CTReco replaces it:

addplans!(CT(), dir)
CTRecoForm("fastossart")

#-

x = reconstruct("fastossart", data; recoSize=(48, 48));
rm(joinpath(dir, "fastossart.toml")) #hide

# A plan can also be stored without a form, with `savePlan` and `loadPlan`. It works in `reconstruct` as
# well, but has no choices by name and is listed by [`CTRecoPlans`](@ref) only. The TOML file contains the
# structure of the algorithm and the values that are set:

savePlan(stdout, CTRecoPlan("ossart"), CT())

# A file can also be given by its path instead of a name. Plan files refer to types by their module.
# `addmodule!(CT(), mod)` registers a module so that plan files can use its types, for example a module with
# custom parameters (see [Add Parameters of Your Own](@ref)).

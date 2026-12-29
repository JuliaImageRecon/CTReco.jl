# # Add a Solver
#
# The iterative plans solve a least-squares problem with a solver of TomographicProblems.jl. A solver of
# your own can take its place, for example to test a new method or to call another package. This guide
# implements the method of steepest descent, uses it in the plan `"iterative"` and then adds it to a form,
# so that it can be chosen by its name.

using CTReco, ImagePhantoms
using CTReco.Tomograms: axiscoords
include(joinpath(pkgdir(CTReco), "docs", "utils", "figures.jl")) #hide
nothing #hide

# ## Writing the solver
#
# A solver has two types. The spec contains its options and is what a user sets. The state is what the
# solver needs while it runs. Three functions of TomographicProblems connect them:
#
# - `check(problem, spec)` throws an error if the solver cannot handle the penalties or constraints of the
#   problem.
# - `init(subproblem, spec; ctx)` creates the state. The data term `subproblem.term` contains the projector
#   `A`, its normal operator `AHA`, the data `b` and the start image `x0`, or `nothing`.
# - `solve!(state; callbacks)` runs the solver and returns the image as a vector.
#
# Steepest descent moves the image along the gradient ``g = A^\top (b - A x)`` of the data term. The
# step ``\lVert g \rVert^2 / \lVert A g \rVert^2`` is the best one along this direction, and the option
# `damping` shortens it. The spec is declared with `@parameter`, like all parameters of a plan. The code is
# in a module, as it would be in a package, because plan files refer to types by their module.

module DescentSolvers

using CTReco, LinearAlgebra
using CTReco.TomographicProblems: TomographicProblems, AbstractLinearSolverSpec, Subproblem
export SteepestDescent

@parameter struct SteepestDescent <: AbstractLinearSolverSpec
  "The number of steps."
  iterations::Int = 10
  "The length of the steps. Smaller steps for noisy data."
  damping::Float64 = 1.0
  @validate begin
    @assert iterations > 0 "iterations must be positive"
    @assert 0 < damping <= 1 "damping must lie in (0, 1]"
  end
end

struct DescentState{T}
  term::T
  spec::SteepestDescent
end

function TomographicProblems.check(problem::TomographicProblem, ::SteepestDescent)
  isempty(problem.penalties) && isempty(problem.constraints) ||
    throw(ArgumentError("SteepestDescent takes no penalties and no constraints"))
end

TomographicProblems.init(subproblem::Subproblem, spec::SteepestDescent; ctx) = DescentState(subproblem.term, spec)

function TomographicProblems.solve!(state::DescentState; callbacks=nothing)
  (; A, b, x0) = state.term
  (; iterations, damping) = state.spec
  x = x0 === nothing ? fill!(similar(b, size(A, 2)), 0) : copy(x0)
  for _ in 1:iterations
    g = A' * (b .- A * x)
    iszero(g) && break
    step = damping * norm(g)^2 / norm(A * g)^2
    x .+= eltype(x)(step) .* g
  end
  x
end

end
using .DescentSolvers

# `callbacks` are functions to call after each iteration, which this solver leaves out. The arrays come from `similar` and from products with `A`, so the solver also runs on a GPU.
#
# ## Using it in a plan
#
# We test the solver with the Shepp-Logan phantom and a parallel beam with 90 views:

grid = (; recoSize=(128, 128), spacing=(1, 1))
image = GridGeometry(grid.recoSize; grid.spacing, center=(0, 0))
shepp = shepp_logan(SheppLoganToft(); fovs=(128, 128))
x_true = Float32.(phantom(axiscoords(image, 1), axiscoords(image, 2), shepp, 2))
geometry = parallel_beam(; angles=range(0, pi, 91)[1:90], nu=192, nv=1, du=1.0)
data = CTScan(JosephProjector(image, geometry) * x_true, geometry);

# The setting `solver` takes the name of a solver or a spec, so the new solver is passed directly:

x_descent = reconstruct("iterative", data; grid..., solver=SteepestDescent(; iterations=20))
x_cgnr = reconstruct("iterative", data; grid..., solver="CGNR", iterations=20);

# Both start from zero and make 20 iterations. The titles show the relative error and the structural
# similarity (SSIM) of the image as shown ([Reading the error](@ref)):

fig = images_figure([("phantom", x_true), ("steepest descent", x_descent), ("CGNR", x_cgnr)]; #hide
                    colorrange=(0, 0.4), truth=x_true) #hide
save("own_solver_images.png", fig) #hide
nothing #hide
# ![Reconstructions with steepest descent and with CGNR](own_solver_images.png)

# CGNR reaches a smaller error and sharper edges, because it takes the earlier directions into account. It also
# fits finer structures already, which appear as weak stripes and lower its SSIM.
#
# The options of the new solver can also be set as keywords, like all parameters of a plan:

x = reconstruct("iterative", data; grid..., solver=SteepestDescent(), iterations=5, damping=0.8);

# ## Offering it in a form
#
# The form of the plan shows such a solver as `custom` and does not list its options, because it knows
# nothing about them:

CTRecoForm("iterative"; solver=SteepestDescent())

# To offer the solver to others, add it to a form as a choice with a name and with the options to show.
# A setting of a form is a `FormEntry`. Its choices are pairs of a name and a value, and a value with
# settings of its own is again a form, here for the parameters `SteepestDescent`. The docstrings of the fields are the help
# texts of the settings:

form = CTRecoForm("iterative")
builtin = only(entry for entry in form if entry.key == :solver)
descent = RecoForm(RecoPlan(SteepestDescent), [
  FormEntry(:iterations; label="Iterations", limits=(1, 1000)),
  FormEntry(:damping; label="Damping", limits=(0.01, 1))])
solver = FormEntry(:solver, "solverParams.solver"; label="Solver", group="Solver",
                   choices=[builtin.choices; "descent" => descent]);

# The new form has this setting and those of the image from the form of CTReco. All other parameters stay
# available as keywords:

others = [entry for entry in form if entry.group == "Image"]
own = RecoForm(RecoPlan(form), [solver; others]; label="Iterative reconstruction with descent")

# Saved to a folder of plans, the form is found by its name. The module is registered with the modality
# [`CT`](@ref), so that the file can use the type:

addmodule!(CT(), DescentSolvers)
dir = mktempdir()
saveForm(joinpath(dir, "descent.toml"), own, CT())
addplans!(CT(), dir)
x = reconstruct("descent", data; grid..., solver="descent", iterations=5, damping=0.8);
rm(joinpath(dir, "descent.toml")) #hide

# A package registers both when it is loaded:
#
# ```julia
# function __init__()
#   addmodule!(CT(), DescentSolvers)
#   addplans!(CT(), joinpath(pkgdir(DescentSolvers), "reconstructions"))
# end
# ```
#
# ## Next steps
#
# - [Reconstruction as an Inverse Problem](@ref) explains the problem and the solvers of CTReco.
# - [Add a Reconstruction Algorithm](@ref) shows how to change the steps around the solver.
# - The documentation of [TomographicProblems.jl](https://github.com/JuliaImageRecon/TomographicProblems.jl) describes
#   the interface of a solver in detail, including the reuse of its state.

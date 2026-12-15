# # Add a Reconstruction Algorithm
#
# The plans of CTReco run either an analytic or an iterative reconstruction. A custom algorithm can
# combine the steps in another way. It is used like the built-in ones, by its name and with
# parameters set as keywords. This guide adds an algorithm that first reconstructs with FDK and then
# improves the result with an iterative solver.
#
# An algorithm consists of
#
# - a parameter type that holds the steps,
# - an algorithm type that holds the parameters,
# - a method that runs the steps,
# - a plan file, to call it by name.

using CTReco, ImagePhantoms
using Tomograms: axiscoords
include(joinpath(pkgdir(CTReco), "docs", "utils", "figures.jl")) #hide
nothing #hide

# ## Writing the algorithm
#
# Each field of the parameters is a step of CTReco: the preprocessing, the FDK reconstruction that
# computes the start image, the projector and the solver. Because the fields have abstract type
# bounds, each step can be replaced by another one of the same kind. `@parameter` and
# `@reconstruction` come from AbstractImageReconstruction.jl. `@reconstruction` also defines
# `reconstruct` for the algorithm, which calls the parameters with the type of the algorithm and the
# data.
#
# The method calls every step in the same way, with the type of the algorithm and the input of the
# step. It converts the data to line integrals, reconstructs them with FDK and passes the FDK image
# to [`CTProblem`](@ref) as the start image `x0`.
#
# The types are defined in a module, as they would be in a package, because plan files refer to
# types by their module.

module StartedReconstructions

using CTReco
export StartedParameters, StartedReconstruction

@parameter struct StartedParameters{P<:AbstractPreprocessingParameters,A<:AbstractAnalyticParameters,
                                    O<:AbstractProjectionParameters,S<:LeastSquaresSolverParameter} <:
                  AbstractCTRecoParameters
  preprocessing::P = LineIntegralParameters()
  start::A
  projection::O
  solverParams::S = LeastSquaresSolverParameter()
end

@reconstruction mutable struct StartedReconstruction{P<:StartedParameters} <: AbstractCTRecoAlgorithm
  @parameter parameter::P
end

function (params::StartedParameters)(algo::Type{<:StartedReconstruction}, data::AbstractCTData)
  lines = params.preprocessing(algo, data)
  x0 = params.start(algo, lines)
  A = params.projection(algo, lines)
  spec, penalties, constraints = params.solverParams(algo)
  solve(CTProblem(A, projections(lines); x0, penalties, constraints), spec)
end

end
using .StartedReconstructions

# ## Reconstructing with it
#
# To test the algorithm, we use the Shepp-Logan phantom on 128 × 128 pixels and a parallel beam with
# 180 views. The data are simulated on a grid twice as fine.

grid = (; reconSize=(128, 128), spacing=(1, 1))
image = GridGeometry(grid.reconSize; grid.spacing, center=(0, 0))
fine = GridGeometry((256, 256); spacing=(0.5, 0.5), center=(0, 0))
shepp = shepp_logan(SheppLoganToft(); fovs=(128, 128))
voxelized(grid) = Float32.(phantom(axiscoords(grid, 1), axiscoords(grid, 2), shepp, 2))
x_true = voxelized(image)
geometry = parallel_beam(; angles=range(0, pi, 181)[1:180], nu=192, nv=1, du=1.0)
data = CTScan(JosephProjector(fine, geometry) * voxelized(fine), geometry);

# The algorithm is built from its parameters:

voxels = ImageGridParameters(; grid...)
parameter = StartedParameters(; start=FDKParameters(; grid=voxels), projection=ProjectorParameters(; grid=voxels),
                              solverParams=LeastSquaresSolverParameter(; iterations=3))
x = reconstruct(StartedReconstruction(parameter), data);

# ## Calling it by name
#
# A plan file contains the structure of the algorithm, that is, the type of each step and its
# module. Parameters that are not in the file keep their defaults or have to be set when the plan is
# used.

dir = mktempdir()
write(joinpath(dir, "started.toml"), """
_module = "$(StartedReconstructions)"
_type = "RecoPlan{StartedReconstruction}"

[parameter]
_module = "$(StartedReconstructions)"
_type = "RecoPlan{StartedParameters}"

[parameter.preprocessing]
_module = "CTReco"
_type = "RecoPlan{LineIntegralParameters}"

[parameter.start]
_module = "CTReco"
_type = "RecoPlan{FDKParameters}"

[parameter.start.grid]
_module = "CTReco"
_type = "RecoPlan{ImageGridParameters}"

[parameter.projection]
_module = "CTReco"
_type = "RecoPlan{ProjectorParameters}"

[parameter.projection.grid]
_module = "CTReco"
_type = "RecoPlan{ImageGridParameters}"

[parameter.solverParams]
_module = "CTReco"
_type = "RecoPlan{LeastSquaresSolverParameter}"

[parameter.solverParams.regParams]
_module = "CTReco"
_type = "RecoPlan{RegularizationParameters}"
""");

# CTReco needs the folder of the file and the module of the new types. A package does both in its
# `__init__` function:

CTReco.addRecoPlanPath(dir)
CTReco.addRecoPlanModule(StartedReconstructions)

# The algorithm then works like the plans of CTReco. A keyword sets the parameter in every step that
# has it. Here, `reconSize` and `spacing` set the image grid of FDK and of the projector.

x_started = reconstruct("started", data; grid..., iterations=3)
x_fdk = reconstruct("fdk", data; grid...)
x_zero = reconstruct("iterative", data; grid..., iterations=3);

# We compare FDK alone, 3 iterations of CGNR from zero and 3 iterations of CGNR from the FDK image,
# in a gray scale from 0 to 0.4. The titles show the relative error and the structural similarity
# (SSIM) of the image as shown ([Reading the error](@ref)):

fig = images_figure([("phantom", x_true), ("FDK", x_fdk), ("CGNR from zero", x_zero), ("CGNR from FDK", x_started)]; #hide
                    colorrange=(0, 0.4), truth=x_true) #hide
save("own_algorithm_images.png", fig) #hide
nothing #hide
# ![Reconstructions with FDK, CGNR from zero and CGNR from the FDK image](own_algorithm_images.png)

# After 3 iterations, CGNR from zero is still blurred. CGNR from the FDK image reaches the lowest
# error of the three, while FDK alone has the highest SSIM.

# ## Next steps
#
# - [Add Parameters of Your Own](@ref) shows how to replace a single step of an existing algorithm.
# - [Reconstruction as an Inverse Problem](@ref) explains the optimization problem and its solvers.
# - [Configure a Reconstruction with Plans](@ref) describes plans in more detail.

# # Run a Reconstruction on the GPU
#
# The projectors of CTOperators.jl, and with them FDK and the iterative reconstructions, run on the
# CPU and on GPUs from the same code. Where a reconstruction runs is a parameter: `arrayType`, the
# array type of the GPU package.
#
# ## Choosing the device
#
# Load the GPU package and pass its array type:
#
# ```julia
# using CTReco, CUDA
# x = reconstruct("fdk", data; image, arrayType=CuArray)
# x = reconstruct("ossart", data; image, arrayType=CuArray, constraints=[PositiveProjection()])
# ```
#
# For AMD GPUs use `ROCArray` (AMDGPU.jl), for Apple GPUs `MtlArray` (Metal.jl). The data can stay
# on the CPU; the reconstruction copies them to the device. The result is a `Tomogram`: the iterative
# plans return its array on the CPU, the analytic plans on the device (`Array(parent(x))` copies it
# back).
#
# This page runs on the CPU with `JLArray` of JLArrays.jl, an array type that behaves like a GPU
# array, to show the steps:

using CTReco, JLArrays

geometry = parallel_beam(; angles=range(0, pi, 91)[1:90], nu=64, nv=1, du=1.0)
image = GridGeometry((48, 48); center=(0, 0))
data = CTScan(rand(Float32, 64, 1, 90), geometry)
x = reconstruct("ossart", data; image, arrayType=JLArray, iterations=2)
typeof(parent(x))

# ## Precision
#
# The reconstruction computes in the floating-point type of the data: `Float32` data give a
# `Float32` image, which GPUs compute much faster than `Float64`. Convert integer counts to `Float32`
# before creating the data, `CTScan(Float32.(counts), geometry; kind=Intensities())`. Apple GPUs
# have no `Float64`.
#
# ## Penalties and constraints on the device
#
# Penalties and constraints of Tomograph.jl that hold arrays, such as a weighting, need them on the
# device too. A penalty can be given as a function of the context of the problem, which knows its
# storage; see `RegularizationParameters` and `TomographicProblem` of Tomograph.jl.
#
# ## Several GPUs and memory
#
# The projectors run on the GPU that is active when the reconstruction is built (`device!` of the GPU
# package). On the device, the reconstruction holds the image, the data, the geometry and the buffers
# of the solver: for an iterative reconstruction a few copies of the image and of the data. See
# [Run on a GPU](https://JuliaImageRecon.github.io/CTOperators.jl/dev/generated/howto/gpu/) of
# CTOperators.jl for the projectors on their own.

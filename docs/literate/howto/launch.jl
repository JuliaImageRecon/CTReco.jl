# # Configure the Kernel Launch
#
# The projectors of CTOperators.jl run as kernels: small functions that the device executes for
# every ray or voxel, with many threads at once. How the work is distributed over the threads
# affects the computing time, but not the image apart from rounding. The setting `launch` chooses the
# distribution. The default follows rules that work on every device, so most reconstructions do not
# need this guide. It helps if you reconstruct many scans of the same kind or if the GPU runs out of memory.

using CTReco

geometry = circular_cone_beam(; angles=range(0, 2pi, 61)[1:60], dso=200, dsd=400, nu=64, nv=32, du=2.0)
data = CTScan(rand(Float32, datasize(geometry)), geometry);

# ## Tuning for a scan
#
# With `"tuned"`, `CTOperators.tune` times a few settings for the scan, the image grid and the device before
# the first reconstruction, and the fastest one is used:

x = reconstruct("fdk", data; recoSize=(48, 48, 24), launch="tuned", cache=true);

# With `cache=true`, later calls use the result again for the same reconstruction, scan geometry, image grid
# and device. Without it, each call tunes again. Tuning takes longer than a single reconstruction with FDK, so it
# pays off for repeated reconstructions. No other program should use the device meanwhile, because it would change
# the measured times.
#
# ## Limiting the memory
#
# On a GPU, the projectors of the iterative reconstructions can use a buffer, which makes them faster
# but takes memory. `maxbufferMB` limits the buffer that tuning may choose, in MB:

x = reconstruct("ossart", data; recoSize=(48, 48, 24), iterations=2, launch="tuned", maxbufferMB=64,
                cache=true);

# ## Choosing the settings by hand
#
# With `"custom"`, the settings are given directly. Settings that are left out follow the default rules.
# The form shows which ones there are:

form = CTRecoForm("ossart"; launch="custom")

# `forwardprojection="blocks"` projects the image in blocks of layers, and `backprojection="voxels"` collects the
# rays for each voxel. Both are often faster for large images on GPUs and use the buffer of `bufferMB`.
# With `"rays"` for both, the projector needs no buffer, which saves the most memory:

x = reconstruct("ossart", data; recoSize=(48, 48, 24), iterations=2, launch="custom",
                forwardprojection="rays", backprojection="rays");

# `tile` gives the number of detector columns, rows and views whose rays run together on one part of the
# device, so that neighboring threads read neighboring voxels. It is for the projectors that trace rays.
#
# The threads of the `VoxelDrivenProjector` go over the voxels instead and need no buffer. Its setting is `voxels`, the
# number of neighboring voxels that each thread computes. FDK back projects with it, so this is its only setting:

x = reconstruct("fdk", data; recoSize=(48, 48, 24), launch="custom", voxels=4);

# ## Keeping a tuned setting
#
# With `cache=true`, the result of tuning is kept until Julia is closed. To use it in later sessions, call
# `CTOperators.tune` and store its result in a form. For FDK, it is measured with the
# `VoxelDrivenProjector`, and the layout contains the number of voxels per thread:

image = GridGeometry((48, 48, 24); center=(0, 0, 0))
config = CTOperators.tune(VoxelDrivenProjector, image, geometry)
form = CTRecoForm("fdk"; recoSize=(48, 48, 24), launch="custom", voxels=only(config.layout))
file = joinpath(mktempdir(), "fdk_tuned.toml")
saveForm(file, form, CT())
x = reconstruct(file, data);

# For a GPU, add its array type to `tune`, for example `storage=CuArray`. The fastest setting depends on the device,
# the projector and the size of the scan and the image, so tune again when one of them changes.
#
# ## Using the parameters in a plan
#
# In a plan, the choices are the parameters [`DefaultLaunch`](@ref), [`TunedLaunch`](@ref) and [`CustomLaunch`](@ref):

plan = CTRecoPlan("ossart"; recoSize=(48, 48, 24), iterations=2, launch=CustomLaunch(; tile=[8, 8]))
x = reconstruct(build(plan), data);

# [Workgroups, Ray Order and Runs of Voxels](https://JuliaImageRecon.github.io/CTOperators.jl/dev/generated/explanation/launch/)
# of CTOperators.jl explains why the launch affects the computing time. The docstring of
# `LaunchConfig` there lists the default rules.

# # Reconstruct with FDK
#
# FDK (Feldkamp, Davis & Kress 1984) reconstructs a circular cone-beam scan in one pass, without
# iterations: weight the data, filter each detector row with a ramp filter, back project. For
# parallel beams the same steps are filtered back projection (FBP); [Filtered Back Projection](@ref)
# explains why they recover the image. This guide uses [`FDK`](@ref) directly and through the plan
# `"fdk"`, compares the windows of the filter, lists what FDK requires of a scan, and uses the
# result as the start image of an iterative method. [Circular Cone Beam](@ref) and
# [Short Scans](@ref) compare FDK with iterative reconstructions.

using CTReco, ImagePhantoms, RegularizedLeastSquares, LinearOperatorCollection, CairoMakie, LinearAlgebra
using Tomograms: axiscoords
using ImagePhantoms: ellipsoid_parameters

# ## Phantom and data
#
# The 3D Shepp-Logan phantom in a volume of 64 × 64 × 48 voxels of 1 mm, and a circular scan with a
# flat detector: 180 views over one turn, the source 200 mm from the axis, the detector 400 mm from
# the source, cells of 2 mm (1 mm at the axis). The data are the forward projection of the phantom
# with Joseph's method.

image = GridGeometry((64, 64, 48); center=(0, 0, 0))
phantom_ellipsoids = ellipsoid(ellipsoid_parameters(; fovs=(64, 64, 48)))
x_true = Float32.(phantom(axiscoords(image, 1), axiscoords(image, 2), axiscoords(image, 3), phantom_ellipsoids, 2))
geometry = circular_cone_beam(; angles=range(0, 2pi, 181)[1:180], dso=200, dsd=400, nu=112, nv=64, du=2.0)
op = JosephProjector(image, geometry)
y = op * x_true;

# ## Reconstruction
#
# The plan `"fdk"` reconstructs measured data, with the keywords below as parameters:
# `reconstruct("fdk", CTScan(y, geometry); image, window=:ramp)`. Without the data interface,
# `FDK(image, geometry)` prepares the filter, the FFT plans and the buffers; applied to line integrals
# it returns the image. It can be reused for further data of the same scan.
# `CTReco.fdk(image, geometry, y)` (public, not exported) does both in one call.

plan = FDK(image, geometry)
x_fdk = plan * y;

# The axial slice through the middle of the volume and the sagittal slice through the axis (`z`
# up), with a gray scale from 0.95 (black) to 1.05 (white) for the small contrasts inside the skull:

slices(x) = (x[:, :, 25], x[33, :, :]) #hide
fig = Figure(size=(800, 560)) #hide
for (i, (name, x)) in enumerate((("phantom", x_true), ("FDK, Hann window", x_fdk))) #hide
  for (j, s) in enumerate(slices(x)) #hide
    ax = Axis(fig[j, i]; aspect=DataAspect(), title=j == 1 ? name : "", xticksvisible=false, yticksvisible=false, #hide
              xticklabelsvisible=false, yticklabelsvisible=false) #hide
    heatmap!(ax, s; colormap=:grays, colorrange=(0.95, 1.05)) #hide
  end #hide
end #hide
save("fdk_slices.png", fig) #hide
nothing #hide
# ![Axial and sagittal slices of the phantom and the FDK reconstruction](fdk_slices.png)

# The axial slice shows a faint pattern of streaks from the finite number of views. The sagittal
# slice deviates more from the phantom toward its top and bottom: away from the plane of the orbit,
# FDK is an approximation (Feldkamp et al. 1984).
#
# ## Windows
#
# A window lowers the ramp filter toward high frequencies: the keyword `window` takes `:ramp`
# (no window), `:hann` (the default), `:hamming`, `:cosine`, `:shepplogan` or a function `w(f)` of
# the frequency `f` as a fraction of the cutoff (`0 ≤ f ≤ 1`), and `cutoff` the highest frequency
# passed, as a fraction of the Nyquist frequency of the cells ([Write FDK Windows and
# Weights](@ref) passes windows and weightings of its own). A profile through the axial slice, along
# `x`:

x_ramp = CTReco.fdk(image, geometry, y; window=:ramp)
x_half = CTReco.fdk(image, geometry, y; window=:hann, cutoff=0.5)
fig = Figure(size=(800, 320)) #hide
ax = Axis(fig[1, 1]; xlabel="x (mm)", ylabel="value") #hide
for (name, x) in (("phantom", x_true), ("ramp", x_ramp), ("Hann", x_fdk), ("Hann, cutoff 0.5", x_half)) #hide
  lines!(ax, collect(axiscoords(image, 1)), x[:, 33, 25]; label=name) #hide
end #hide
axislegend(ax; position=:cb) #hide
save("fdk_windows.png", fig) #hide
nothing #hide
# ![A profile through the reconstructions with different windows](fdk_windows.png)

# The relative errors of the whole volume:

[(window=name, error=round(norm(x - x_true) / norm(x_true); sigdigits=3))
 for (name, x) in (("ramp", x_ramp), ("Hann", x_fdk), ("Hann, cutoff 0.5", x_half))]

# On these data, free of noise, the plain ramp gives the smallest error.
#
# ## Short scans
#
# A scan of less than a full turn needs [`ParkerWeights`](@ref) as `redundancy`, which weight the
# lines measured twice; [Short Scans](@ref) shows them.
#
# ## Start image for an iterative method
#
# An iterative method starts from an image, for example zero or the FDK image. With CGNR from
# RegularizedLeastSquares.jl, starting from `x_fdk` is the same as solving for the correction
# `x - x_fdk` from the residual of the data, starting from zero:

function cgnr(x0; iterations=10)
  errors = Float64[]
  solver = createLinearSolver(CGNR, op; AHA=normalOperator(op), iterations)
  dx = solve!(solver, vec(y - op * x0);
              callbacks=(s, _) -> push!(errors, norm(solversolution(s) + vec(x0) - vec(x_true)) / norm(x_true)))
  x0 + reshape(dx, size(x0)), errors
end
x_cg, errors_fdk = cgnr(x_fdk)
x_zero, errors_zero = cgnr(zero(x_true));

# The error after each iteration (0: the start image), from zero and from the FDK image. Here the
# FDK image is the better start: after 10 iterations its error is lower than that from zero.

fig = Figure(size=(500, 320)) #hide
ax = Axis(fig[1, 1]; xlabel="iteration", ylabel="relative error") #hide
lines!(ax, 0:length(errors_zero)-1, errors_zero; label="start at zero") #hide
lines!(ax, 0:length(errors_fdk)-1, errors_fdk; label="start at FDK") #hide
axislegend(ax) #hide
save("fdk_start.png", fig) #hide
nothing #hide
# ![Error of CGNR from zero and from the FDK image](fdk_start.png)

# ## Requirements
#
# FDK needs a circular scan:
#
# - the source on a circle about the rotation axis, in a plane perpendicular to it (no helix);
# - the rotation axis along the detector columns (`v`), the detector rows (`u`) perpendicular to it,
#   a flat detector perpendicular to the ray from the source to the axis, the same cell width in all
#   views;
# - views in order along the circle; the angle steps may differ.
#
# Geometries that break these give an `ArgumentError`. How much of the circle the views must cover
# is set by the keyword `redundancy`, an [`AbstractRedundancy`](@ref): how lines measured more than
# once are weighted. [`FullScan`](@ref), the default, needs the whole circle (parallel beams: half
# or the whole circle) and weights every view with half its angle step, since a full scan measures
# every line twice; [`ParkerWeights`](@ref) needs at least half the circle plus the fan angle, up to
# one turn. Weights computed elsewhere can be passed as arrays with [`ArrayRedundancy`](@ref): a
# weight per data element and a weight per view; only their sizes are checked. Whether the detector
# covers the whole object in every view is not checked: data of an object that reaches beyond the
# rays of the detector give a wrong image.
#
# `circular_cone_beam` (flat or arc detector, with offsets) and `parallel_beam` of CTOperators.jl
# build such scans, and geometries of Sinograms.jl work through its `projection_geometry`. With
# Sinograms.jl loaded, its function `fdk` also takes an `FDK` plan, `fdk(plan, y)`, or the image and
# a geometry of this package, `fdk(image, geometry, y)`.
#
# The back projection is that of the `VoxelDrivenProjector` of CTOperators.jl, with the weights of
# FDK; on a GPU, pass `storage` as for the projectors, or `arrayType` to the plan (see
# [Run a Reconstruction on the GPU](@ref)).
#
# References:
#
# - L. A. Feldkamp, L. C. Davis, J. W. Kress, "Practical cone-beam algorithm", J. Opt. Soc. Am. A
#   1(6), 612–619, 1984.
# - D. L. Parker, "Optimal short scan convolution reconstruction for fanbeam CT", Med. Phys. 9(2),
#   254–257, 1982.

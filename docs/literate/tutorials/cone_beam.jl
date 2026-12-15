# # Circular Cone Beam
#
# In a circular cone-beam scan, source and detector turn once around the object, and every view
# measures a whole volume at once. It is the scan that FDK was made for (Feldkamp, Davis & Kress
# 1984). This tutorial reconstructs such a scan with the analytic plan `"fdk"` and with the
# iterative plan `"ossart"`.
#
# How the scan is described, with all its parameters, is explained in
# [Parameters of a Scan](https://JuliaImageRecon.github.io/CTOperators.jl/dev/generated/explanation/scan_parameters/)
# of CTOperators.jl; [Circular Cone-Beam CT](https://JuliaImageRecon.github.io/CTOperators.jl/dev/generated/tutorials/cone_beam/)
# there shows what a circular orbit cannot measure.

using CTReco, ImagePhantoms
using Tomograms: axiscoords
using ImagePhantoms: ellipsoid_parameters
include(joinpath(pkgdir(CTReco), "docs", "utils", "figures.jl")) #hide
nothing #hide

# ## The scan and its data
#
# The 3D Shepp-Logan phantom, 64 × 48 mm along `x`, `y` and `z` as in [Getting Started](@ref), and
# 180 views over one turn: the source 200 mm from the rotation axis, a flat detector of 112 × 64
# cells of 2 mm, 400 mm from the source (lengths in mm).

geometry = circular_cone_beam(; angles=range(0, 2pi, 181)[1:180], dso=200, dsd=400, nu=112, nv=64, du=2.0)
ellipsoids = ellipsoid(ellipsoid_parameters(; fovs=(64, 64, 48)))
voxelized(grid) = Float32.(phantom(axiscoords(grid, 1), axiscoords(grid, 2), axiscoords(grid, 3), ellipsoids, 2))
nothing #hide

# The image is reconstructed on a grid of 1 mm. The data are simulated on a grid twice as fine, so
# that the iterative reconstruction does not use the same model as the simulation:

image = GridGeometry((64, 64, 48); center=(0, 0, 0))
fine = GridGeometry((128, 128, 96); spacing=(0.5, 0.5, 0.5), center=(0, 0, 0))
y = JosephProjector(fine, geometry) * voxelized(fine)
data = CTScan(y, geometry)
x_true = voxelized(image);

# ## Two reconstructions
#
# FDK in one pass, and OS-SART: 10 passes through the views in 10 subsets, with the image kept
# positive ([Analytic or Iterative?](@ref) compares the two kinds of methods):

x_fdk = reconstruct("fdk", data; image)
x_ossart = reconstruct("ossart", data; image, iterations=10, constraints=[PositiveProjection()]);

# The axial slice through the middle and the sagittal slice through the axis, in a gray scale from
# 0.95 to 1.05 for the small contrasts inside the skull, with the relative error
# `‖x − x_true‖ / ‖x_true‖` of the whole volume:

fig = slices_figure([("phantom", x_true), ("FDK, error $(relerr(x_fdk, x_true))", x_fdk), #hide
                     ("OS-SART, error $(relerr(x_ossart, x_true))", x_ossart)]; z=25, x=33, colorrange=(0.95, 1.05)) #hide
save("cone_beam_slices.png", fig) #hide
nothing #hide
# ![Axial and sagittal slices of the phantom and of both reconstructions](cone_beam_slices.png)

# The parameters of both plans are set by name: the window of the filter for FDK
# (`window=:ramp`), the subsets and passes for OS-SART, penalties such as `TV(λ)` for any iterative
# plan. FDK costs one filtering and one back projection; OS-SART here 10 projections and back
# projections of all views.
#
# ## Next steps
#
# - [Reconstruct with FDK](@ref) sets the window of the filter and the redundancy weighting.
# - [Short Scans](@ref) turns the scanner less than once around the object.
# - [Helical Scans](@ref) moves the source along the axis, where FDK no longer applies.
# - [Circular Cone-Beam CT](https://JuliaImageRecon.github.io/CTOperators.jl/dev/generated/tutorials/cone_beam/)
#   of CTOperators.jl shows what a circular orbit cannot measure away from its plane.
#
# References:
#
# - L. A. Feldkamp, L. C. Davis, J. W. Kress, "Practical cone-beam algorithm", J. Opt. Soc. Am. A
#   1(6), 612–619, 1984.

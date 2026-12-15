# # Helical Scans
#
# An object longer than the detector is high, such as a patient, does not fit into one circular
# scan. A helical scan moves the source along the rotation axis while it turns, so that it passes
# every height of the object. FDK requires the source on a circle and does not apply; an iterative
# reconstruction takes any geometry. This tutorial reconstructs a long object from a helical scan
# with the plan `"ossart"`.

using CTReco, ImagePhantoms
using Tomograms: axiscoords
using ImagePhantoms: ellipsoid_parameters
include(joinpath(pkgdir(CTReco), "docs", "utils", "figures.jl")) #hide
include(joinpath(pkgdir(CTReco), "docs", "utils", "scans.jl")) #hide
nothing #hide

# ## Simulating an object longer than the detector
#
# The 3D Shepp-Logan phantom stretched to 96 mm along `z`, on 48 × 48 × 64 voxels of 1.5 mm, and
# simulated on a grid twice as fine (lengths in mm):

image = GridGeometry((48, 48, 64); spacing=(1.5, 1.5, 1.5), center=(0, 0, 0))
fine = GridGeometry((96, 96, 128); spacing=(0.75, 0.75, 0.75), center=(0, 0, 0))
ellipsoids = ellipsoid(ellipsoid_parameters(; fovs=(72, 72, 96)))
voxelized(grid) = Float32.(phantom(axiscoords(grid, 1), axiscoords(grid, 2), axiscoords(grid, 3), ellipsoids, 2))
x_true = voxelized(image);

# ## Moving the source along the axis
#
# Source 150 mm from the axis, a flat detector of 96 × 32 cells of 2 mm, 300 mm from the source: at
# the axis the detector covers 32 mm along `z`, a third of the object. A circular scan in the middle
# of the object, and a helix with a pitch of 24 mm (the rise per turn) over 6 turns, from 72 mm below
# the center to 72 mm above it, both with 120 views per turn:

circle = circular_cone_beam(; angles=range(0, 2pi, 121)[1:120], dso=150, dsd=300, nu=96, nv=32, du=2.0)
helix = helical_cone_beam(; angles=range(0, 12pi, 721)[1:720], pitch=24, z0=-72, dso=150, dsd=300, nu=96, nv=32,
                          du=2.0)
data_circle = CTScan(JosephProjector(fine, circle) * voxelized(fine), circle)
data_helix = CTScan(JosephProjector(fine, helix) * voxelized(fine), helix);

# One view of each scan, with the path of the source (orange line). The detector (blue) sees a part of
# the object (gray box) at a time, and only the helix takes it along the whole object:

fig = cone_scans_figure([("circular scan, view 1", circle, 1), ("helical scan, view 361", helix, 361)], image) #hide
save("helical_scans.png", fig) #hide
nothing #hide
# ![A view of the circular and of the helical scan](helical_scans.png)

# ## Trying FDK on the helix
#
# FDK checks that the source lies on a circle. For the helix it does not:

try #hide
  reconstruct("fdk", data_helix; image)
catch err #hide
  showerror(stdout, err) #hide
end #hide

# For the circular scan, FDK reconstructs the slices that the detector covers:

x_fdk = reconstruct("fdk", data_circle; image);

# ## Reconstructing the helix with OS-SART
#
# OS-SART with 20 subsets of the views, 5 passes, positive images: an iterative reconstruction takes
# the geometry view by view, whatever the path of the source.

x_helix = reconstruct("ossart", data_helix; image, subsets=20, iterations=5, constraints=[PositiveProjection()]);

# The axial slice through the middle and the sagittal slice through the axis, in a gray scale from
# 0.95 to 1.05, with the relative error of the whole volume and the SSIM of the slices as shown
# ([Reading the error](@ref)):

fig = slices_figure([("phantom", x_true), ("FDK, circular scan", x_fdk), ("OS-SART, helical scan", x_helix)]; #hide
                    z=33, x=25, colorrange=(0.95, 1.05), truth=x_true) #hide
save("helical_slices.png", fig) #hide
nothing #hide
# ![Axial and sagittal slices of the phantom, of FDK of the circular scan and of OS-SART of the helix](helical_slices.png)

# The circular scan covers a band of slices around its orbit, and nothing above and below. The helix
# measures the whole object, and OS-SART reconstructs all of it; in this narrow gray window, its image
# shows a fine pattern of the voxel grid.
#
# Analytic methods for helical scans exist (Katsevich 2002 is exact, and many scanners use
# approximate ones that rebin the data). CTReco reconstructs helical scans iteratively.
# [Helical Cone-Beam CT](https://JuliaImageRecon.github.io/CTOperators.jl/dev/generated/tutorials/helical/)
# of CTOperators.jl compares helical scans of different pitches.
#
# References:
#
# - A. Katsevich, "Theoretically exact filtered backprojection-type inversion algorithm for spiral
#   CT", SIAM J. Appl. Math. 62(6), 2012–2026, 2002.

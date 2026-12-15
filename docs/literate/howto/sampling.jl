# # Sample the Detector Cells
#
# A detector cell measures the radiation over its whole area, but the projectors trace one ray
# through its center. When the cells are large compared to the voxels, this model misses parts of
# the voxels, and the reconstruction shows a pattern. The iterative plans can trace several rays per
# cell and average them, with the keyword `detector`. This guide reconstructs data of large cells
# with one and with four rays per cell.

using CTReco, ImagePhantoms
using Tomograms: axiscoords
include(joinpath(pkgdir(CTReco), "docs", "utils", "figures.jl")) #hide
include(joinpath(pkgdir(CTReco), "docs", "utils", "scans.jl")) #hide
nothing #hide

# ## Simulating large cells
#
# The Shepp-Logan phantom on 128 × 128 pixels of 0.5 mm, and a parallel-beam scan with 180 views and
# 48 cells of 2 mm: four pixels per cell. The data average 16 rays per cell through the phantom on a
# grid twice as fine, as a real cell averages over its area:

image = GridGeometry((128, 128); spacing=(0.5, 0.5), center=(0, 0))
fine = GridGeometry((256, 256); spacing=(0.25, 0.25), center=(0, 0))
shepp = shepp_logan(SheppLoganToft(); fovs=(64, 64))
voxelized(grid) = Float32.(phantom(axiscoords(grid, 1), axiscoords(grid, 2), shepp, 2))
x_true = voxelized(image)
geometry = parallel_beam(; angles=range(0, pi, 181)[1:180], nu=48, nv=1, du=2.0)
cells = DetectorSampling(RegularPoints(16, 1))
data = CTScan(sampled(JosephProjector(fine, geometry); detector=cells) * voxelized(fine), geometry);

# ## Tracing four rays per cell
#
# The rays (orange) of three neighboring cells (blue) through the pixels of the image (gray). With one
# ray per cell, whole columns of pixels lie between the rays of a view:

fig = cell_rays_figure((1, 4); du=2.0, dx=0.5) #hide
save("sampling_rays.png", fig) #hide
nothing #hide
# ![Rays of three detector cells, one and four per cell](sampling_rays.png)

# SART with positive images, 10 passes, with one ray per cell and with four rays per cell at the
# centers of four subcells (`RegularPoints(4, 1)`; in 2D the rays stay in the plane of the image):

x_one = reconstruct("sart", data; image, iterations=10, constraints=[PositiveProjection()])
x_four = reconstruct("sart", data; image, iterations=10, constraints=[PositiveProjection()],
                     detector=DetectorSampling(RegularPoints(4, 1)));

# In a gray scale from 0 to 0.4, with the relative error and the SSIM of the image as shown
# ([Reading the error](@ref)):

fig = images_figure([("phantom", x_true), ("one ray per cell", x_one), ("four rays per cell", x_four)]; #hide
                    colorrange=(0, 0.4), truth=x_true) #hide
save("sampling_images.png", fig) #hide
nothing #hide
# ![Reconstructions with one and with four rays per cell](sampling_images.png)

# With one ray per cell, the reconstruction shows rings; with four rays per cell they are weaker.
# Cells of 2 mm limit the resolution either way.
#
# ## Placing and weighting the rays
#
# - The point strategies of CTOperators.jl place the rays: `RegularPoints(su, sv)` on a regular
#   grid of subcells, `JitteredPoints(su, sv)` moved randomly within their subcells (fixed per
#   view, the same in every call), `RandomPoints(K)` anywhere in the cell, `GaussianPoints(K, σ)`
#   normally distributed about the center; `weights=GaussianWeights(σ)` weights the rays by their
#   distance from the center.
# - Siddon's and Joseph's methods trace the rays of a cell in their kernels; the voxel-driven
#   projector runs one projection per ray, which needs points that are the same in every cell
#   (`RegularPoints`, `Points`). The distance-driven projector already averages over the cell and
#   refuses the keyword.
# - Rays cost time: four rays per cell take about four times as long.
# - With ordered subsets, the rays of each view are those of the scan, whatever the subsets.
#
# Analytic reconstructions (`"fdk"`, `"fbp"`) do not take the keyword: their filter assumes the data
# of one ray per cell.
#
# [Sampling the Detector Cells](https://JuliaImageRecon.github.io/CTOperators.jl/dev/generated/explanation/sampling/)
# of CTOperators.jl explains the choices of points and weights.

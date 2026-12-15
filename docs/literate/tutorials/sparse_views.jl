# # Sparse Views
#
# Fewer views mean less dose and a faster scan. Filtered back projection needs many views: with few,
# every missing direction shows up as streaks. This tutorial reconstructs a slice from 30 views with
# filtered back projection and with three iterative plans: plain least squares, SART with a
# positivity constraint, and FISTA with total variation as a penalty.

using CTReco, ImagePhantoms
using Tomograms: axiscoords
include(joinpath(pkgdir(CTReco), "docs", "utils", "figures.jl")) #hide
include(joinpath(pkgdir(CTReco), "docs", "utils", "scans.jl")) #hide
nothing #hide

# ## Measuring fewer views
#
# The Shepp-Logan phantom on 128 × 128 pixels of 1 mm, simulated on a grid twice as fine, and a
# parallel-beam scan over half a turn with 192 cells of 1 mm: 30 views, 6° apart, against 180 for a
# complete scan.

image = GridGeometry((128, 128); center=(0, 0))
fine = GridGeometry((256, 256); spacing=(0.5, 0.5), center=(0, 0))
shepp = shepp_logan(SheppLoganToft(); fovs=(128, 128))
x_true = Float32.(phantom(axiscoords(image, 1), axiscoords(image, 2), shepp, 2))
x_fine = Float32.(phantom(axiscoords(fine, 1), axiscoords(fine, 2), shepp, 2))
scan(n) = parallel_beam(; angles=range(0, pi, n + 1)[1:n], nu=192, nv=1, du=1.0)
measure(g) = CTScan(JosephProjector(fine, g) * x_fine, g)
complete, sparse = measure(scan(180)), measure(scan(30));

# The directions of the rays of all views, drawn through the center of the image:

fig = directions_figure([("180 views", scan(180)), ("30 views", scan(30))], image; reach=110) #hide
save("sparse_views_directions.png", fig) #hide
nothing #hide
# ![Ray directions of both scans](sparse_views_directions.png)

# ## Comparing four reconstructions
#
# Filtered back projection (the plan `"fbp"`) of both scans, and three iterative reconstructions of
# the 30 views:
#
# - `"iterative"`: least squares with CGNR, 20 iterations;
# - `"sart"` with positive images, 10 passes;
# - `"iterative"` with FISTA, positive images and total variation `TV(λ)` as the penalty, which
#   adds `λ` times the sum of the jumps between neighboring pixels: 200 iterations.

x_complete = reconstruct("fbp", complete; image)
x_fbp = reconstruct("fbp", sparse; image)
x_cgnr = reconstruct("iterative", sparse; image, iterations=20)
x_sart = reconstruct("sart", sparse; image, iterations=10, constraints=[PositiveProjection()])
x_tv = reconstruct("iterative", sparse; image, solver=FISTASpec, iterations=200, penalties=[TV(0.005)],
                   constraints=[PositiveProjection()]);

# In a gray scale from 0 to 0.4, with the relative error and the SSIM of the image as shown
# ([Reading the error](@ref)):

fig = images_figure([("phantom", x_true), ("FBP, 180 views", x_complete), ("FBP, 30 views", x_fbp), #hide
                     ("CGNR, 30 views", x_cgnr), ("SART, 30 views", x_sart), ("FISTA + TV, 30 views", x_tv)]; #hide
                    colorrange=(0, 0.4), truth=x_true, rows=2) #hide
save("sparse_views_images.png", fig) #hide
nothing #hide
# ![Reconstructions of 180 and of 30 views](sparse_views_images.png)

# With 30 views, filtered back projection and plain least squares (CGNR) show streaks outside the
# object; SART with positive images and FISTA with total variation have fewer. The data of 30 views
# are matched by many images, and the constraints and penalties choose among them.
#
# The weight `λ` of the penalty trades the fit of the data against the jumps of the image: too small
# and streaks remain, too large and small details disappear. Its value and the number of iterations
# here are not tuned to this example; with noisy data, the best value also depends on the noise.
# [Reconstruction as an Inverse Problem](@ref) explains the problem that the iterative plans solve.
# [Sparse Views and Limited Angles](https://JuliaImageRecon.github.io/CTOperators.jl/dev/generated/tutorials/sparse_views/)
# of CTOperators.jl also takes away a part of the arc.

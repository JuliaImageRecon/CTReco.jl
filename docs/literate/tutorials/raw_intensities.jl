# # From Raw Intensities
#
# A scanner does not measure line integrals. Each detector cell counts photons, adds an offset of
# its electronics, and has a gain of its own; the tube does not emit exactly the same number of
# photons in every view. This tutorial simulates such raw intensities, reconstructs them with too
# simple a conversion to line integrals, and corrects the artifacts step by step with the
# preprocessing parameters of CTReco. [What a CT Scanner Measures](@ref) explains the steps.

using CTReco, ImagePhantoms, Random
using Tomograms: axiscoords
include(joinpath(pkgdir(CTReco), "docs", "utils", "figures.jl")) #hide
include(joinpath(pkgdir(CTReco), "docs", "utils", "scans.jl")) #hide
nothing #hide

# ## Setting up the scan
#
# The Shepp-Logan phantom on 128 × 128 pixels of 1 mm, as attenuation per mm: 0.1 times the values
# of the phantom, so 0.1 per mm in the skull and 0.02 to 0.03 per mm inside, about the attenuation of
# water. A parallel-beam scan with 180
# views and 192 cells of 1 mm: the detector is wider than the object, so the 16 cells at each edge
# are never shadowed.

image = GridGeometry((128, 128); center=(0, 0))
fine = GridGeometry((256, 256); spacing=(0.5, 0.5), center=(0, 0))
shepp = shepp_logan(SheppLoganToft(); fovs=(128, 128))
mu(grid) = 0.1f0 .* Float32.(phantom(axiscoords(grid, 1), axiscoords(grid, 2), shepp, 2))
x_true = mu(image)
geometry = parallel_beam(; angles=range(0, pi, 181)[1:180], nu=192, nv=1, du=1.0)
p = JosephProjector(fine, geometry) * mu(fine);   # the line integrals

# ## Simulating raw counts
#
# Without the object a cell would count `I0 = 10^4` photons. Every cell has its own gain, within
# ±5 %, and an offset of about 100 counts; the output of the tube drifts by up to 3 % over the scan.
# The counts are noisy: by Poisson statistics, with a standard deviation of the square root of the
# expected count (approximated by a normal distribution here).

Random.seed!(1)
I0 = 1.0f4
gain = 1 .+ 0.05f0 .* (2 .* rand(Float32, 192, 1) .- 1)
offset = 100 .+ 10 .* randn(Float32, 192, 1)
drift = reshape(1 .+ 0.03f0 .* sin.(range(0, 3, 180)), 1, 1, 180)
expected = gain .* I0 .* drift .* exp.(-p) .+ offset
counts = expected .+ sqrt.(expected) .* randn(Float32, size(expected));

# Before the scan, the scanner takes a dark field, with the tube off, and a flat field (an air scan),
# with the tube on and no object: each the mean of many frames, so with little noise.

dark = offset
flat = gain .* I0 .+ offset
data = CTScan(counts, geometry; kind=Intensities(), darkfield=dark, flatfield=flat)

# The line integrals of the object and the counts. The object absorbs photons, so it is dark in the
# counts. The gain of each cell shows as horizontal stripes:

fig = sinograms_figure([("line integrals", "line integral", p), ("raw intensities", "counts", counts)]) #hide
save("raw_intensities_counts.png", fig) #hide
nothing #hide
# ![Line integrals and raw counts of the scan](raw_intensities_counts.png)

# ## Correcting step by step
#
# [`LineIntegralParameters`](@ref) turn intensities into line integrals,
# `-log((I - D) / (F - D))`, with three exchangeable parts: the offset `D` (`dark`), the intensity
# without the object `F - D` (`flat`) and the drift of the tube (`drift`). They are parameters of
# every plan. Four reconstructions with filtered back projection:
#
# 1. no offset and the same intensity `I0` for every cell, as if the detector were ideal;
# 2. the dark field of the data as the offset, still `I0` for every cell;
# 3. the dark and the flat field of the data, the defaults;
# 4. additionally the drift, from the cells at the edges of the detector ([`ReferenceCells`](@ref)).

edges = [1:16; 177:192]
x_ideal = reconstruct("fbp", data; image, dark=NoDarkField(), flat=ConstantFlatField(I0))
x_dark = reconstruct("fbp", data; image, flat=ConstantFlatField(I0))
x_flat = reconstruct("fbp", data; image)
x_drift = reconstruct("fbp", data; image, drift=ReferenceCells(; columns=edges));

# In a gray scale from 0 to 0.04 per mm, with the relative error and the SSIM of the image as shown
# ([Reading the error](@ref)):

fig = images_figure([("1: no offset, no gain", x_ideal), ("2: dark field", x_dark), #hide
                     ("3: dark and flat field", x_flat), ("4: and drift", x_drift)]; #hide
                    colorrange=(0, 0.04), truth=x_true, rows=2, label="attenuation per mm") #hide
save("raw_intensities_images.png", fig) #hide
nothing #hide
# ![Reconstructions with the four preprocessings](raw_intensities_images.png)

# 1. Without the corrections, the gain of each cell enters every view the same way: each cell
#    draws a ring about the center.
# 2. The dark field removes the offset; the rings remain.
# 3. The flat field holds the gain of every cell, and dividing by it removes the rings.
# 4. The drift changes all cells of a view alike. The edge cells see the beam without the object,
#    so their transmitted fraction should be 1, and each view is divided by their mean. A drift of
#    3 % hardly shows in this example: the correction does not change the error, and the SSIM is
#    slightly lower. The step is the same for larger drifts.
#
# What remains is the noise of the counts and the blur of the filter.
#
# ## Next steps
#
# - [Correct Dark Field, Flat Field and Drift](@ref) lists the options of each step, for example a
#   flat field taken with another tube current.
# - [Add Parameters of Your Own](@ref) writes a correction of its own, here a drift correction from
#   a measured tube current.

# # Short Scans
#
# A full turn measures every line through the object twice, once from each side. Half a turn plus
# the fan angle measures every line at least once: a short scan, faster and with less dose. This
# tutorial reconstructs a slice from a full turn, a short scan and half a turn, with FDK and with an
# iterative plan, and shows the weights that FDK needs for the lines measured twice.
#
# The scanner is a fan beam with a curved detector, as in
# [Fan Beam with a Curved Detector](https://JuliaImageRecon.github.io/CTOperators.jl/dev/generated/tutorials/fan_beam/)
# of CTOperators.jl, which shows what each of the three scans measures.

using CTReco, ImagePhantoms
using Tomograms: axiscoords
include(joinpath(pkgdir(CTReco), "docs", "utils", "figures.jl")) #hide
nothing #hide

# ## The scans
#
# The Shepp-Logan phantom on 128 × 128 pixels of 1 mm, simulated on a grid twice as fine. One
# detector row of 192 cells of 2 mm on an arc 400 mm from the source, the source 200 mm from the
# center (lengths in mm). The outermost cells see the center at the half fan angle:

image = GridGeometry((128, 128); center=(0, 0))
fine = GridGeometry((256, 256); spacing=(0.5, 0.5), center=(0, 0))
shepp = shepp_logan(SheppLoganToft(); fovs=(128, 128))
x_true = Float32.(phantom(axiscoords(image, 1), axiscoords(image, 2), shepp, 2))
x_fine = Float32.(phantom(axiscoords(fine, 1), axiscoords(fine, 2), shepp, 2))
dsd, nu, du = 400, 192, 2.0
fan = (nu - 1) / 2 * du / dsd   # half the fan angle, in radians
rad2deg(fan)

# Three scans with views 1° apart: a full turn, a short scan of half a turn plus the fan angle, and
# half a turn:

scan(arc) = circular_cone_beam(; angles=range(0, arc, round(Int, rad2deg(arc)) + 1), dso=200, dsd, nu, nv=1, du,
                               detector=:arc)
scans = [("full turn", scan(2pi - deg2rad(1))), ("short scan", scan(pi + 2fan)), ("half turn", scan(pi))]
data = [(name, CTScan(JosephProjector(fine, g) * x_fine, g)) for (name, g) in scans];

# ## FDK and redundancy weights
#
# FDK back projects every line once, so a line measured twice must count half each time. The
# keyword `redundancy` sets how: [`FullScan`](@ref), the default, gives every view half its angle
# step; it requires a full turn and rejects the others:

try #hide
  reconstruct("fdk", data[2][2]; image)
catch err #hide
  showerror(stdout, err) #hide
end #hide

# [`ParkerWeights`](@ref) (Parker 1982) weight the views of a short scan smoothly so that every line
# counts once in total. Their weights for every cell and view: the first views count little for the
# cells on one side of the detector, the last views for those on the other side.

g_short = scans[2][2] #hide
w, _ = CTReco.redundancy_weights(ParkerWeights(), CTReco.circular_scan(g_short), g_short) #hide
weights = [CTReco.redundancy_weight(w, g_short, iu, 1, k) for iu in 1:nu, k in 1:nviews(g_short)] #hide
fig = Figure(size=(700, 300)) #hide
ax = Axis(fig[1, 1]; xlabel="view", ylabel="cell (u)") #hide
hm = heatmap!(ax, permutedims(weights); colormap=:grays, colorrange=(0, 1)) #hide
Colorbar(fig[1, 2], hm; label="weight") #hide
save("short_scans_parker.png", fig) #hide
nothing #hide
# ![Parker weights of the short scan](short_scans_parker.png)

# They need at least half a turn plus the fan angle; for half a turn there is no FDK weighting.

x_full = reconstruct("fdk", data[1][2]; image)
x_short = reconstruct("fdk", data[2][2]; image, redundancy=ParkerWeights());

# ## Iterative reconstruction
#
# An iterative reconstruction fits the image to the measured line integrals: a line measured twice
# is just two equations, and no weights are needed. OS-SART with 10 subsets of the views, 10 passes,
# positive images, for all three scans:

x_ossart = [reconstruct("ossart", d; image, iterations=10, constraints=[PositiveProjection()]) for (_, d) in data];

# The reconstructions in a gray scale from 0 to 0.4, where the soft tissue is visible, with their
# relative errors:

fig = images_figure([("FDK, full turn, $(relerr(x_full, x_true))", x_full), #hide
                     ("FDK, short scan, $(relerr(x_short, x_true))", x_short), #hide
                     ("phantom", x_true), #hide
                     [("OS-SART, $name, $(relerr(x, x_true))", x) for ((name, _), x) in zip(scans, x_ossart)]...]; #hide
                    colorrange=(0, 0.4), rows=2) #hide
save("short_scans_images.png", fig) #hide
nothing #hide
# ![FDK and OS-SART reconstructions of the three scans](short_scans_images.png)

# With Parker weights, FDK reconstructs the short scan about as well as the full turn in this
# example. OS-SART takes all three scans without weights. Half a turn misses some lines, which shows
# at the right edge of the object.
#
# References:
#
# - D. L. Parker, "Optimal short scan convolution reconstruction for fanbeam CT", Med. Phys. 9(2),
#   254–257, 1982.

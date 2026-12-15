# # Getting Started
#
# This page reconstructs the 3D Shepp-Logan phantom from a simulated circular cone-beam scan: the
# scan and its data, the data as input of CTReco, and the reconstruction with the plan `"fdk"`.

using CTReco, ImagePhantoms
using Tomograms: axiscoords
using ImagePhantoms: ellipsoid_parameters
include(joinpath(pkgdir(CTReco), "docs", "utils", "figures.jl")) #hide
include(joinpath(pkgdir(CTReco), "docs", "utils", "scans.jl")) #hide
nothing #hide

# ## Describing the scan
#
# The geometry of a scan says where the source and the detector are in each view. A circular scan
# with a flat detector: 180 views over one turn, the source 200 mm from the rotation axis, the
# detector 400 mm from the source, 112 × 64 cells of 2 mm (lengths in mm). `circular_cone_beam`
# comes from CTOperators.jl, which CTReco exports:

geometry = circular_cone_beam(; angles=range(0, 2pi, 181)[1:180], dso=200, dsd=400, nu=112, nv=64, du=2.0)

# ## Simulating the measurement
#
# The phantom on a grid of 64 × 64 × 48 voxels of 1 mm, and its line integrals: the forward
# projection with Joseph's method, one value per detector cell and view.

image = GridGeometry((64, 64, 48); center=(0, 0, 0))
ellipsoids = ellipsoid(ellipsoid_parameters(; fovs=(64, 64, 48)))
x_true = Float32.(phantom(axiscoords(image, 1), axiscoords(image, 2), axiscoords(image, 3), ellipsoids, 2))
y = JosephProjector(image, geometry) * x_true
size(y)

# The scan in 3D: the source (orange dot) on its path around the image grid (gray box), and the
# detector of the first view (blue) with some of its rays:

fig = cone_scans_figure([("view 1", geometry, 1)], image) #hide
save("getting_started_scan.png", fig) #hide
nothing #hide
# ![The first view of the circular scan](getting_started_scan.png)

# A reconstruction takes measured data, never bare arrays: here a [`CTScan`](@ref), the values with
# the geometry of their scan and what they are, line integrals. Data from a file would implement the
# interface [`AbstractCTData`](@ref) instead.

data = CTScan(y, geometry)

# ## Reconstructing with FDK
#
# The plan `"fdk"` reconstructs with [`FDK`](@ref). The image grid is a parameter of the
# reconstruction, as are the window of the filter and the device; the result is a `Tomogram` on
# the grid:

x = reconstruct("fdk", data; image)
typeof(x)

# The axial slice through the middle and the sagittal slice through the axis, with a gray scale
# from 0.95 to 1.05 for the small contrasts inside the skull:

fig = slices_figure([("phantom", x_true), ("FDK", x)]; z=25, x=33, colorrange=(0.95, 1.05)) #hide
save("getting_started.png", fig) #hide
nothing #hide
# ![Axial and sagittal slices of the phantom and the FDK reconstruction](getting_started.png)

# The parameters are those of its steps, [`LineIntegralParameters`](@ref) and
# [`FDKParameters`](@ref), for example the window of the filter:

x_ramp = reconstruct("fdk", data; image, window=:ramp);

# Measured intensities are converted into line integrals first. The values of the phantom are
# relative; as attenuation coefficients, 0.02 per mm (about that of water) times these values, a
# beam of 10^4 photons per cell without the object gives the intensities below, with the flat field
# as the intensities without the object. The reconstruction is 0.02 times the one above, up to
# rounding:

intensities = 1.0f4 .* exp.(-0.02f0 .* y)
flat = fill(1.0f4, 112, 64)
x_intensities = reconstruct("fdk", CTScan(intensities, geometry; kind=Intensities(), flatfield=flat); image)
maximum(abs, parent(x_intensities) ./ 0.02f0 .- parent(x))

# ## Next steps
#
# - [Circular Cone Beam](@ref) compares FDK with an iterative reconstruction of this scan, and the
#   other tutorials reconstruct other kinds of scans.
# - [From Raw Intensities](@ref) corrects measured intensities step by step.
# - [Configure a Reconstruction with Plans](@ref) shows the plans and their parameters.
# - [Analytic or Iterative?](@ref) explains when to use which.

# # Create Data from Arrays
#
# The reconstructions of CTReco take measured data, never bare arrays: the values together with the
# geometry of their scan and what they are. [`CTScan`](@ref) holds such data in memory. This guide
# creates it for line integrals, for intensities with their dark and flat fields, and for a geometry
# of Sinograms.jl. [Implement the Data Interface](@ref) makes data of a file format an input
# instead.

using CTReco, Sinograms

# ## Wrapping line integrals
#
# The geometry of the scan comes from CTOperators.jl (exported by CTReco), for example a circular
# cone-beam scan with 360 views and a detector of 256 × 128 cells. The values must have the data
# size of the geometry: cells along `u`, cells along `v`, views.

geometry = circular_cone_beam(; angles=range(0, 2pi, 361)[1:360], dso=500, dsd=1000, nu=256, nv=128, du=1.0)
datasize(geometry)

#-

y = rand(Float32, 256, 128, 360)   # line integrals, for example from a file
data = CTScan(y, geometry)

# By default the values are line integrals, [`LineIntegrals`](@ref). The element type of the values
# is that of the reconstruction: `Float64` values give a `Float64` image.
#
# ## Adding dark and flat fields
#
# Measured counts are [`Intensities`](@ref). Their dark field (the tube off) and flat field (no
# object) are arrays of the size of the detector, one value per cell, or of the size of the
# projections, one value per cell and view:

counts = rand(Float32, 256, 128, 360)
dark = fill(100.0f0, 256, 128)
flat = fill(1.0f4, 256, 128)
data = CTScan(counts, geometry; kind=Intensities(), darkfield=dark, flatfield=flat)

# The plans convert intensities to line integrals before they reconstruct, with the dark and the
# flat field of the data by default; [Correct Dark Field, Flat Field and Drift](@ref) shows the
# options. Data without fields need them as parameters, for example a known intensity without the
# object, `flat=ConstantFlatField(1e4)`.
#
# ## Catching wrong sizes
#
# Sizes are checked when the data are created:

try #hide
  CTScan(rand(Float32, 256, 128, 359), geometry)
catch err #hide
  showerror(stdout, err) #hide
end #hide

# ## Using a geometry of Sinograms.jl
#
# A geometry that `projection_geometry` of CTOperators.jl converts can be passed directly, such as
# those of Sinograms.jl. A fan beam with an arc detector:

rg = SinoFanArc(; nb=128, d=1.0f0, na=180, dsd=400.0f0, dod=200.0f0)
data = CTScan(rand(Float32, 128, 1, 180), rg)
scangeometry(data)

# 2D data of Sinograms.jl, of size `(nb, na)`, have a singleton dimension for the one detector row
# in the middle: `reshape(sino, nb, 1, na)`. See
# [Use Geometries of Sinograms.jl](https://JuliaImageRecon.github.io/CTOperators.jl/dev/generated/howto/sinograms/)
# of CTOperators.jl for the conversion.

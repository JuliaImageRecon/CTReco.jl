# # Implement the Data Interface
#
# Data of a file format, or of another package, become an input of every reconstruction of CTReco
# by implementing [`AbstractCTData`](@ref): three functions for the values, the geometry and what
# the values are, and two optional ones for the reference fields of intensities. The data need not
# be read before the reconstruction asks for them.

using CTReco

# ## Defining a data type
#
# As an example, a scan stored as raw `Float32` counts in a binary file, with the scanner described
# by a few numbers. The type holds the path and the description; the values are read when
# `projections` is called.

struct RawScan <: AbstractCTData
  path::String
  angles::Vector{Float64}
  dso::Float64
  dsd::Float64
  nu::Int
  nv::Int
  du::Float64
  air::Float64   # the counts without the object, measured at installation
end

# The three required functions. They are functions of the module `CTReco.CTData`, which CTReco
# exports:

CTReco.CTData.scangeometry(s::RawScan) =
  circular_cone_beam(; angles=s.angles, s.dso, s.dsd, s.nu, s.nv, s.du)
CTReco.CTData.projections(s::RawScan) =
  reshape(reinterpret(Float32, read(s.path)), s.nu, s.nv, length(s.angles))
CTReco.CTData.datakind(::RawScan) = Intensities()

# The optional ones, [`darkfield`](@ref) and [`flatfield`](@ref), return `nothing` unless
# implemented. Here the flat field is the same for every cell:

CTReco.CTData.flatfield(s::RawScan) = fill(s.air, s.nu, s.nv)

# ## Reconstructing from the file
#
# A file of counts of a scan of nothing, to try it out:

path = tempname()
angles = range(0, 2pi, 91)[1:90]
write(path, fill(1.0f4, 64, 32, 90))
scan = RawScan(path, angles, 200, 400, 64, 32, 2.0, 1e4)

# The plans take it like any other data:

image = GridGeometry((32, 32, 16); center=(0, 0, 0))
x = reconstruct("fdk", scan; image)
maximum(abs, x)

# ## Deciding what belongs to the data
#
# The data describe what was measured: the values, the geometry of the scan and the reference fields.
# Everything else that a reconstruction needs, such as the image grid, the filter, the solver or
# corrections of the geometry, is a parameter of the reconstruction, so that the same data can be
# reconstructed in different ways.
#
# The values can be any array, also a memory-mapped one (`Mmap.mmap`) for files larger than the
# memory; the reconstructions move them to the device of the reconstruction. The geometry can be any
# `AbstractProjectionGeometry` of CTOperators.jl: geometries given view by view (`ConeBeam`,
# `ArcConeBeam`, `ParallelBeam`) take any trajectory of the source.

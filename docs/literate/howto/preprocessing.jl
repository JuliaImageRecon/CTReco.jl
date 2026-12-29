# # Correct Dark Field, Flat Field and Drift
#
# Every plan of CTReco first turns measured intensities into line integrals with
# [`LineIntegralParameters`](@ref):
#
# ```math
# p = -\log \frac{I - D}{F - D},
# ```
#
# where `I` is the measured intensity, `D` the offset of the detector and `F` the intensity without
# the object. Before the logarithm, it corrects the drift of the tube and limits small fractions
# (`floor`). Each part is a separate parameter that can be
# set by name in any plan. This guide lists the options. [From Raw Intensities](@ref) shows the
# effect of each correction, and [What a CT Scanner Measures](@ref) explains why they are needed.

using CTReco

# In a form, the corrections are chosen by names: `dark="constant"` with `darkValue`, `flat="constant"` with
# `flatValue`, and `drift="reference"` with `columns` and `rows`. The guide uses the parameters behind them.
#
# The examples use a parallel-beam scan without an object, with a dark and a flat field.

geometry = parallel_beam(; angles=range(0, pi, 91)[1:90], nu=64, nv=1, du=1.0)
counts = fill(1.01f4, 64, 1, 90)
data = CTScan(counts, geometry; kind=Intensities(), darkfield=fill(100.0f0, 64, 1), flatfield=fill(1.01f4, 64, 1));

# ## Subtracting the offset with `dark`
#
# - [`DarkField`](@ref)`()`, the default, uses the dark field of the data, or no offset if the data
#   have none. With `scan`, it uses that of a separate measurement, see
#   [Using a separate calibration measurement](@ref).
# - [`ConstantDarkField`](@ref)`(; value)` uses the same known offset for every cell.
# - [`NoDarkField`](@ref)`()` uses no offset, for detectors that already subtract it.

x = reconstruct("fbp", data; recoSize=(48, 48), dark=ConstantDarkField(; value=100));

# ## Normalizing with `flat`
#
# - [`FlatField`](@ref)`(; scale=1.0)`, the default, uses the flat field of the data. If the flat
#   field was measured with a different tube current or exposure time than the scan of the object,
#   `scale` is their ratio, for example the current-time product (mAs) of the scan over that of the
#   air scan. `scan` is a separate measurement, as for the dark field.
# - [`ConstantFlatField`](@ref)`(; value)` uses the same intensity for every cell, for data without
#   a flat field such as simulated counts. `value` is the intensity as measured, before the offset
#   is subtracted.

x = reconstruct("fbp", data; recoSize=(48, 48), flat=FlatField(; scale=0.5));

# ## Using a separate calibration measurement
#
# The dark and the flat field are often measured apart from the scan and stored in files of their own.
# Such a file is another data object, a subtype of [`AbstractCTData`](@ref). A type for calibration files
# needs only the functions [`darkfield`](@ref) and [`flatfield`](@ref). In this example, a file contains
# the dark field followed by the flat field as `Float32`:

module CalibrationFiles

using CTReco
using CTReco.StructUtils
export CalibrationFile

struct CalibrationFile <: AbstractCTData
  path::String
  cells::NTuple{2,Int}   # the size of the detector
end

fields(file) = reinterpret(Float32, read(file.path))
CTReco.darkfield(file::CalibrationFile) = reshape(fields(file)[1:prod(file.cells)], file.cells)
CTReco.flatfield(file::CalibrationFile) = reshape(fields(file)[prod(file.cells)+1:end], file.cells)

## how a plan file stores it
StructUtils.lower(::AbstractCTModality, file::CalibrationFile) =
  Dict{String,Any}("path" => file.path, "cells" => collect(file.cells))
StructUtils.lift(::AbstractCTModality, ::Type{CalibrationFile}, source::AbstractDict) =
  CalibrationFile(source["path"], Tuple(source["cells"])), source

end
using .CalibrationFiles

dir = mktempdir()
write(joinpath(dir, "monday.bin"), fill(100.0f0, 64, 1), fill(1.01f4, 64, 1))
calibration = CalibrationFile(joinpath(dir, "monday.bin"), (64, 1));

# The scan has only its own intensities. The settings `darkScan` and `flatScan` give the two fields. Here
# both are in one file, but they can also be different files:

scan = CTScan(counts, geometry; kind=Intensities())
x = reconstruct("fbp", scan; recoSize=(48, 48), darkScan=calibration, flatScan=calibration);

# In code, they are the parameter `scan` of the steps:

lines = LineIntegralParameters(; dark=DarkField(; scan=calibration), flat=FlatField(; scan=calibration));

# The methods of `lower` and `lift` are only needed to save the file name in a plan. The module of the type
# is then registered with the modality [`CT`](@ref):

addmodule!(CT(), CalibrationFiles)
plan = CTRecoPlan("fbp"; recoSize=(48, 48), dark=DarkField(; scan=calibration))
savePlan(joinpath(dir, "calibrated.toml"), plan, CT())
CTRecoPlan(joinpath(dir, "calibrated.toml")).preprocessing.dark.scan == calibration

# ## Correcting tube drift with `drift`
#
# - [`NoDriftCorrection`](@ref)`()`, the default, corrects nothing.
# - [`ReferenceCells`](@ref)`(; columns, rows=nothing)` uses cells that the object never shadows,
#   such as columns at the edges of the detector. Each view is divided by the mean transmitted
#   fraction of these cells, which would be 1 without drift.

x = reconstruct("fbp", data; recoSize=(48, 48), drift=ReferenceCells(; columns=[1:4; 61:64]));

# ## Limiting empty cells with `floor`
#
# A cell behind very dense material may count no photons, and its signal can even be smaller than
# the offset. Its transmitted fraction `(I - D) / (F - D)` is then 0 or negative, and its logarithm
# is undefined. Fractions below `floor` are therefore set to `floor`. The default `1e-6` corresponds
# to a line integral of about 13.8:

x = reconstruct("fbp", data; recoSize=(48, 48), floor=1e-4);

# ## Inspecting the line integrals
#
# Data that are already [`LineIntegrals`](@ref) are not changed by the preprocessing. To inspect the
# line integrals that a reconstruction uses, apply the preprocessing step separately. It returns
# data of line integrals:

lines = LineIntegralParameters()(AnalyticReconstruction, data)
extrema(projections(lines))

# ## Writing your own correction
#
# Each part has an abstract type, and a new subtype can be used in every plan. The abstract types
# are [`AbstractDarkFieldParameters`](@ref), [`AbstractFlatFieldParameters`](@ref) and
# [`AbstractDriftParameters`](@ref). [Add Parameters of Your Own](@ref) shows an example.

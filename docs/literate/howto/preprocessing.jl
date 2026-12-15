# # Correct Dark Field, Flat Field and Drift
#
# Every plan of CTReco first turns measured intensities into line integrals with
# [`LineIntegralParameters`](@ref):
#
# ```math
# p = -\log \frac{I - D}{F - D},
# ```
#
# with the intensity `I`, the offset `D` of the detector and the intensity `F` without the object,
# and then corrects the drift of the tube. Each part is a parameter of its own, set by name in any
# plan. This guide lists the options; [From Raw Intensities](@ref) shows what each one corrects, and
# [What a CT Scanner Measures](@ref) why.

using CTReco

# Data for the examples: a parallel-beam scan of nothing, with a dark and a flat field.

geometry = parallel_beam(; angles=range(0, pi, 91)[1:90], nu=64, nv=1, du=1.0)
image = GridGeometry((48, 48); center=(0, 0))
counts = fill(1.01f4, 64, 1, 90)
data = CTScan(counts, geometry; kind=Intensities(), darkfield=fill(100.0f0, 64, 1), flatfield=fill(1.01f4, 64, 1));

# ## Subtracting the offset with `dark`
#
# - [`DarkField`](@ref)`()`, the default: the dark field of the data, or no offset if it has none.
# - [`ConstantDarkField`](@ref)`(; value)`: a known offset of every cell.
# - [`NoDarkField`](@ref)`()`: no offset, for detectors that subtract it themselves.

x = reconstruct("fbp", data; image, dark=ConstantDarkField(; value=100));

# ## Normalizing with `flat`
#
# - [`FlatField`](@ref)`(; scale=1.0)`, the default: the flat field of the data. If the air scan was
#   taken with another tube current or exposure time than the scan of the object, `scale` is their
#   ratio, for example the current-time product (mAs) of the scan over that of the air scan.
# - [`ConstantFlatField`](@ref)`(; value)`: the same intensity in every cell, as measured (before
#   the offset is subtracted), for data without a flat field such as simulated counts.

x = reconstruct("fbp", data; image, flat=FlatField(; scale=0.5));

# ## Correcting tube drift with `drift`
#
# - [`NoDriftCorrection`](@ref)`()`, the default.
# - [`ReferenceCells`](@ref)`(; columns, rows=nothing)`: cells that the object never shadows, such
#   as columns at the edges of the detector. Each view is divided by the mean transmitted fraction of
#   these cells, which is 1 without drift.

x = reconstruct("fbp", data; image, drift=ReferenceCells(; columns=[1:4; 61:64]));

# ## Limiting empty cells with `floor`
#
# A cell behind very dense material may count nothing, or less than the offset. Its transmitted
# fraction `(I - D) / (F - D)` is then 0 or negative, and its logarithm undefined. Fractions below
# `floor` (default `1e-6`, a line integral of about 13.8) are set to `floor`:

x = reconstruct("fbp", data; image, floor=1e-4);

# ## Inspecting the line integrals
#
# Data of [`LineIntegrals`](@ref) pass unchanged, whatever the parameters. To see the line integrals
# that a reconstruction takes, apply the preprocessing step on its own; it returns a `CTScan`:

lines = LineIntegralParameters()(AnalyticReconstruction, data)
extrema(projections(lines))

# ## Writing your own correction
#
# Each part is an abstract type with a few subtypes, and a new subtype works in every plan:
# [`AbstractDarkFieldParameters`](@ref), [`AbstractFlatFieldParameters`](@ref) and
# [`AbstractDriftParameters`](@ref). [Add Parameters of Your Own](@ref) writes one.

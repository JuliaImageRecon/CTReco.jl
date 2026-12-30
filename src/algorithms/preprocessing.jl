# Preprocessing: the measured data as line integrals, the input of the reconstructions.

"""
    AbstractPreprocessingParameters <: AbstractCTRecoParameters

Supertype of the preprocessing of the data before a reconstruction. A subtype implements

    (params)(::Type{<:AbstractCTRecoAlgorithm}, data::AbstractCTData) -> AbstractCTData

and returns the data the reconstruction takes, usually [`LineIntegrals`](@ref).
"""
abstract type AbstractPreprocessingParameters <: AbstractCTRecoParameters end

# --- The offset: what a cell measures without X-rays --------------------------------------------

"""
    AbstractDarkFieldParameters <: AbstractCTRecoParameters

Supertype of the offset of the detector in [`LineIntegralParameters`](@ref): what a cell measures
with the tube off. A subtype implements

    (params)(algo, data::AbstractCTData, T) -> D

with `D` a number or an array of the size of the detector or of the projections, in the element type
`T`; it is subtracted from the intensities and from the flat field.
"""
abstract type AbstractDarkFieldParameters <: AbstractCTRecoParameters end

"""
    DarkField(; scan=nothing)

The measured dark field ([`darkfield`](@ref)) as the offset. By default it is that of the data, or no offset if the data
has none. `scan` is another [`AbstractCTData`](@ref) with the dark field, such as a separate calibration measurement.
"""
@parameter struct DarkField{S<:Union{Nothing,AbstractCTData}} <: AbstractDarkFieldParameters
  "A separate measurement with the dark field, such as a `CTScan`. If not given, that of the data."
  scan::S = nothing
end
function (params::DarkField)(::Type{<:AbstractCTRecoAlgorithm}, data::AbstractCTData, ::Type{T}) where {T}
  dark = calibrationfield(darkfield, "dark field", params.scan, data)
  dark === nothing ? zero(T) : T.(dark)
end

# The field of the calibration `scan`, or that of the data if there is none
calibrationfield(field, name, ::Nothing, data) = field(data)
function calibrationfield(field, name, scan, data)
  values = field(scan)
  values === nothing && throw(ArgumentError("the calibration scan has no $name"))
  check_field(values, name, scangeometry(data), size(projections(data)))
  values
end

"""
    ConstantDarkField(; value)

A known offset `value` of every cell, instead of the dark field of the data.
"""
@parameter struct ConstantDarkField <: AbstractDarkFieldParameters
  "The signal of every detector cell without radiation."
  value::Float64
end
(params::ConstantDarkField)(::Type{<:AbstractCTRecoAlgorithm}, ::AbstractCTData, ::Type{T}) where {T} = T(params.value)

"""
    NoDarkField()

No offset: for detectors that subtract it themselves. A dark field of the data is ignored.
"""
@parameter struct NoDarkField <: AbstractDarkFieldParameters end
(::NoDarkField)(::Type{<:AbstractCTRecoAlgorithm}, ::AbstractCTData, ::Type{T}) where {T} = zero(T)

# --- The unattenuated intensity ------------------------------------------------------------------

"""
    AbstractFlatFieldParameters <: AbstractCTRecoParameters

Supertype of the intensity without the object in [`LineIntegralParameters`](@ref). A subtype
implements

    (params)(algo, data::AbstractCTData, D) -> F - D

the intensity without the object after the offset `D` is subtracted, in the element type of `D`: a
number or an array of the size of the detector or of the projections.
"""
abstract type AbstractFlatFieldParameters <: AbstractCTRecoParameters end

"""
    FlatField(; scan=nothing, scale=1.0)

The measured flat field ([`flatfield`](@ref)), the air scan, times `scale`: `scale (F - D)`. By default it is that of the
data. `scan` is another [`AbstractCTData`](@ref) with the flat field, such as a separate calibration measurement. If
the air scan was taken with another tube current or exposure time than the object scan, `scale` is
their ratio, for example the current-time product (mAs) of the object scan over that of the air scan.
Data without a flat field need `scan` or [`ConstantFlatField`](@ref).
"""
@parameter struct FlatField{S<:Union{Nothing,AbstractCTData}} <: AbstractFlatFieldParameters
  "A separate measurement with the flat field, such as a `CTScan`. If not given, that of the data."
  scan::S = nothing
  "Corrects a different exposure of the flat field and the scan."
  scale::Float64 = 1.0
end
function (params::FlatField)(::Type{<:AbstractCTRecoAlgorithm}, data::AbstractCTData, dark)
  flat = calibrationfield(flatfield, "flat field", params.scan, data)
  flat === nothing &&
    throw(ArgumentError("the data have no flat field: give a calibration scan that has one, or the intensity without " *
                        "the object with ConstantFlatField"))
  T = eltype(dark)
  @. T(params.scale) * (T(flat) - dark)
end

"""
    ConstantFlatField(; value)

The same intensity `value` without the object in every cell, as measured, before the offset is
subtracted: for data without a flat field, such as simulated counts.
"""
@parameter struct ConstantFlatField <: AbstractFlatFieldParameters
  "The intensity in every detector cell without an object."
  value::Float64
end
(params::ConstantFlatField)(::Type{<:AbstractCTRecoAlgorithm}, ::AbstractCTData, dark) = eltype(dark)(params.value) .- dark

# --- The drift of the tube -----------------------------------------------------------------------

"""
    AbstractDriftParameters <: AbstractCTRecoParameters

Supertype of the correction of the output of the tube over the scan in
[`LineIntegralParameters`](@ref). A subtype implements

    (params)(algo, data::AbstractCTData, ratio) -> ratio

on the transmitted fraction `ratio = (I - D) / (F - D)` of every cell, of the size of the
projections; it may change `ratio` in place.
"""
abstract type AbstractDriftParameters <: AbstractCTRecoParameters end

"""
    NoDriftCorrection()

No correction: the tube output is the same in every view and in the air scan.
"""
@parameter struct NoDriftCorrection <: AbstractDriftParameters end
(::NoDriftCorrection)(::Type{<:AbstractCTRecoAlgorithm}, ::AbstractCTData, ratio) = ratio

"""
    ReferenceCells(; columns, rows=nothing)

The drift of the tube from cells that the object never shadows, such as columns at the edge of the
detector: every view is divided by the mean transmitted fraction of its cells in the detector
`columns` (indices `u`) and `rows` (indices `v`, all rows with `nothing`), which is 1 without drift.
"""
@parameter struct ReferenceCells{C,R} <: AbstractDriftParameters
  "The detector columns that no ray through the object reaches, such as `1:4`."
  columns::C
  "The detector rows of these cells, such as `1:32`. All if not given."
  rows::R = nothing
end
function (params::ReferenceCells)(::Type{<:AbstractCTRecoAlgorithm}, ::AbstractCTData, ratio)
  rows = something(params.rows, axes(ratio, 2))
  reference = ratio[params.columns, rows, :]
  ratio ./= sum(reference; dims=(1, 2)) ./ (size(reference, 1) * size(reference, 2))
end

# --- Line integrals ------------------------------------------------------------------------------

"""
    LineIntegralParameters(; dark=DarkField(), flat=FlatField(), drift=NoDriftCorrection(), floor=1e-6)

The data as line integrals: [`Intensities`](@ref) `I` become `-log((I - D) / (F - D))`, by
Beer-Lambert the integral of the attenuation along each ray. The steps are interchangeable:

* `dark`: the offset `D`, an [`AbstractDarkFieldParameters`](@ref): [`DarkField`](@ref),
  [`ConstantDarkField`](@ref) or [`NoDarkField`](@ref)
* `flat`: the intensity without the object `F - D`, an [`AbstractFlatFieldParameters`](@ref):
  [`FlatField`](@ref) or [`ConstantFlatField`](@ref)
* `drift`: the correction of the tube output per view, an [`AbstractDriftParameters`](@ref):
  [`NoDriftCorrection`](@ref) or [`ReferenceCells`](@ref)

Transmitted fractions below `floor`, from cells that measured nothing or less than the offset, are set
to `floor`. [`LineIntegrals`](@ref) pass unchanged.

Returns the data with the line integrals as values, in the floating-point type of the intensities, on
the device of the projections; the geometry and the space are those of `data`.

```julia
reconstruct("fdk", data; recoSize, flat=FlatField(scale=2.0), drift=ReferenceCells(columns=1:8))
```
"""
@parameter struct LineIntegralParameters{D<:AbstractDarkFieldParameters,F<:AbstractFlatFieldParameters,
                                         R<:AbstractDriftParameters} <: AbstractPreprocessingParameters
  "The signal of the detector without radiation. Only for measured intensities."
  dark::D = DarkField()
  "The intensity without an object. Only for measured intensities."
  flat::F = FlatField()
  "Changes of the intensity of the tube during the scan. Only for measured intensities."
  drift::R = NoDriftCorrection()
  "The smallest transmitted fraction, which replaces smaller ones before the logarithm."
  floor::Float64 = 1e-6
end

(params::LineIntegralParameters)(algo::Type{<:AbstractCTRecoAlgorithm}, data::AbstractCTData) =
  params(algo, data, datakind(data))

(params::LineIntegralParameters)(::Type{<:AbstractCTRecoAlgorithm}, data::AbstractCTData, ::LineIntegrals) = data

function (params::LineIntegralParameters)(algo::Type{<:AbstractCTRecoAlgorithm}, data::AbstractCTData, ::Intensities)
  intensities = projections(data)
  T = float(eltype(intensities))
  dark = params.dark(algo, data, T)
  unattenuated = params.flat(algo, data, dark)
  ratio = params.drift(algo, data, @. (T(intensities) - dark) / unattenuated)
  lower = T(params.floor)
  ConvertedData(data, @.(-log(max(ratio, lower))))
end

# `data` with other values, line integrals. A type of its own, as a CTScan would lose what the type
# of the data states, such as its space.
struct ConvertedData{D<:AbstractCTData,A<:AbstractArray} <: AbstractCTData
  data::D
  projections::A
end
CTData.projections(c::ConvertedData) = c.projections
CTData.scangeometry(c::ConvertedData) = scangeometry(c.data)
CTData.datakind(::ConvertedData) = LineIntegrals()
Tomograms.space(c::ConvertedData) = space(c.data)

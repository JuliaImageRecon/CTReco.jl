# Preprocessing: the measured data as line integrals, the input of the reconstructions.

"""
    AbstractPreprocessingParameters <: AbstractCTRecoParameters

Supertype of the preprocessing of the data before a reconstruction. A subtype implements

    (params)(::Type{<:AbstractCTRecoAlgorithm}, data::AbstractCTData) -> AbstractCTData

and returns the data the reconstruction takes, usually [`LineIntegrals`](@ref).
"""
abstract type AbstractPreprocessingParameters <: AbstractCTRecoParameters end

"""
    LineIntegralParameters(; flux=nothing, floor=1e-6)

The data as line integrals: [`Intensities`](@ref) `I` become `-log((I - D) / (F - D))`, with the
dark field `D` of the data (0 if it has none) and its flat field `F`, the intensities without the
object. `flux`, the intensity without the object as a number or an array of the size of the detector
or of the projections, replaces the flat field of the data; data without a flat field needs it.
Ratios below `floor`, from cells that measured nothing or less than the dark field, are set to
`floor`. [`LineIntegrals`](@ref) pass unchanged.

Returns a [`CTScan`](@ref) of line integrals in the floating-point type of the intensities, on the
device of the projections.
"""
@parameter struct LineIntegralParameters{F} <: AbstractPreprocessingParameters
  flux::F = nothing
  floor::Float64 = 1e-6
end

(params::LineIntegralParameters)(algo::Type{<:AbstractCTRecoAlgorithm}, data::AbstractCTData) =
  params(algo, data, datakind(data))

(params::LineIntegralParameters)(::Type{<:AbstractCTRecoAlgorithm}, data::AbstractCTData, ::LineIntegrals) = data

function (params::LineIntegralParameters)(::Type{<:AbstractCTRecoAlgorithm}, data::AbstractCTData, ::Intensities)
  flat = something(params.flux, flatfield(data), Some(nothing))
  flat === nothing &&
    throw(ArgumentError("intensities without a flat field need the intensity without the object, the parameter flux"))
  intensities = projections(data)
  T = float(eltype(intensities))
  dark = something(darkfield(data), zero(T))
  lower = T(params.floor)
  y = @. -log(max((T(intensities) - T(dark)) / (T(flat) - T(dark)), lower))
  CTScan(y, scangeometry(data))
end

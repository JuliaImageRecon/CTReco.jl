# # Add Parameters of Your Own
#
# The steps of a reconstruction are parameters with abstract supertypes, and a new subtype works in
# every plan that has such a step. This guide writes a drift correction from the measured tube
# current, uses it by name in a plan, and makes plan files able to name it.

using CTReco

# ## The correction
#
# Some scanners record the tube current of every view. The intensity is proportional to it, so the
# transmitted fraction of a view is divided by the current of the view over that of the air scan. A
# drift correction is an [`AbstractDriftParameters`](@ref): it gets the transmitted fractions, of the
# size of the projections, and returns them corrected. Parameters are declared with `@parameter` of
# AbstractImageReconstruction.jl, keyword constructor included:

@parameter struct TubeCurrent <: AbstractDriftParameters
  current::Vector{Float64}   # the tube current of every view
  air::Float64               # the tube current of the air scan
end

function (params::TubeCurrent)(::Type{<:AbstractCTRecoAlgorithm}, ::AbstractCTData, ratio)
  T = eltype(ratio)
  ratio ./= reshape(T.(params.current ./ params.air), 1, 1, :)
end

# ## Using it
#
# Data of a scan of nothing, whose intensity follows the tube current:

geometry = parallel_beam(; angles=range(0, pi, 61)[1:60], nu=48, nv=1, du=1.0)
image = GridGeometry((32, 32); center=(0, 0))
current = 1 .+ 0.1 .* sin.(range(0, 2pi, 60))
counts = 1.0f4 .* reshape(Float32.(current), 1, 1, :) .* ones(Float32, 48, 1, 60)
data = CTScan(counts, geometry; kind=Intensities(), flatfield=fill(1.0f4, 48, 1));

# It is a parameter like those of CTReco, set by the name of its step, `drift`. The line integrals,
# without and with the correction:

lines(drift) = projections(LineIntegralParameters(; drift)(AnalyticReconstruction, data))
extrema(lines(NoDriftCorrection())), extrema(lines(TubeCurrent(; current, air=1.0)))

#-

x = reconstruct("fbp", data; image, drift=TubeCurrent(; current, air=1.0));

# ## Other steps
#
# The same works for every step:
#
# | step | supertype | implements |
# |:-----|:----------|:-----------|
# | the offset (`dark`) | [`AbstractDarkFieldParameters`](@ref) | `(params)(algo, data, T)`, the offset in type `T` |
# | the intensity without the object (`flat`) | [`AbstractFlatFieldParameters`](@ref) | `(params)(algo, data, dark)`, `F - D` |
# | the drift (`drift`) | [`AbstractDriftParameters`](@ref) | `(params)(algo, data, ratio)`, the corrected fractions |
# | the whole preprocessing (`preprocessing`) | [`AbstractPreprocessingParameters`](@ref) | `(params)(algo, data)`, data of line integrals |
# | the analytic step (`reconstruction`) | [`AbstractAnalyticParameters`](@ref) | `(params)(algo, data)`, a `Tomogram` |
#
# A new redundancy weighting of FDK is an [`AbstractRedundancy`](@ref) instead, see
# [Write FDK Windows and Weights](@ref).
#
# ## In plan files
#
# Plan files name the types of their parameters with their module. To store a plan with the new type,
# or load one, add its module with [`add_plan_module`](@ref), for example
# `add_plan_module(MyCorrections)` for a package `MyCorrections` that defines `TubeCurrent`.

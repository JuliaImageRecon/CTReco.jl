# CTReco.jl

*Reconstructs images from computed tomography (CT) data.*

A CT scanner measures how much X-rays are attenuated along many lines through an object; CTReco
computes the image of the attenuation inside the object from these measurements. It reconstructs
with the projectors of [CTOperators.jl](https://github.com/JuliaImageRecon/CTOperators.jl), which
describe the scan view by view, and returns the image as a `Tomogram` of
[Tomograms.jl](https://github.com/JuliaImageRecon/Tomograms.jl), together with its grid.

The input is the measured data, which implements [`AbstractCTData`](@ref): the values, the geometry
of the scan, and whether the values are intensities or line integrals. [`CTScan`](@ref) holds data
in memory; a file format becomes an input by implementing the same few functions. What a
reconstruction needs beyond the data, such as the image grid or the filter, are parameters of the
reconstruction. Reconstructions are plans of
[AbstractImageReconstruction.jl](https://github.com/JuliaImageRecon/AbstractImageReconstruction.jl),
called by name:

```@example home
using CTReco
using Tomograms: axiscoords

geometry = circular_cone_beam(; angles=range(0, 2pi, 121)[1:120], dso=200, dsd=400, nu=96, nv=64, du=1.0)
image = GridGeometry((48, 48, 32); center=(0, 0, 0))

# the line integrals of a ball of radius 10 at the center, measured by the forward projection
ball = [x^2 + y^2 + z^2 < 100 ? 0.02f0 : 0.0f0 for x in axiscoords(image, 1), y in axiscoords(image, 2), z in axiscoords(image, 3)]
y = VoxelDrivenProjector(image, geometry) * ball

x = reconstruct("fdk", CTScan(y, geometry); image)
size(x), maximum(x)
```

## Features

- **Analytic reconstruction**: FDK for circular cone-beam scans, with flat or curved detectors, and
  filtered back projection for parallel beams, with the common windows of the ramp filter, Parker
  weights for short scans, and windows and weightings of your own.
- **Any device**: the reconstructions run on the CPU and on GPUs, through the projectors of
  CTOperators.jl.
- **Data from anywhere**: the reconstructions take any data that implements
  [`AbstractCTData`](@ref).
- **Reconstruction plans**: reconstructions are stored, loaded and changed as plans of
  AbstractImageReconstruction.jl.

## Where to Go Next

- [Getting Started](@ref) reconstructs a phantom step by step.
- The how-to guides show [FDK](@ref "Reconstruct with FDK") and [windows and weightings of your
  own](@ref "Write FDK Windows and Weights"); the explanation shows why
  [filtered back projection](@ref "Filtered Back Projection") recovers the image.
- The reference lists the [data interface](reference/data.md), the [plans](reference/plans.md) and
  [FDK](reference/fdk.md).

## Package

```@docs
CTReco
```

## Related Packages

- [CTOperators.jl](https://github.com/JuliaImageRecon/CTOperators.jl): the geometries of the scans
  and the projectors.
- [Tomograms.jl](https://github.com/JuliaImageRecon/Tomograms.jl): the image grid and the images.
- [AbstractImageReconstruction.jl](https://github.com/JuliaImageRecon/AbstractImageReconstruction.jl):
  the reconstruction plans.

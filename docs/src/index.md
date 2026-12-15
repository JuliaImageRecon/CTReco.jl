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
- **Iterative reconstruction**: least squares with penalties such as total variation and
  constraints such as positivity, solved with SIRT, SART, OS-SART, CGNR, FISTA, ADMM and more, for
  any scan geometry: helical scans, tomosynthesis, sparse views.
- **Preprocessing**: raw intensities to line integrals, with exchangeable corrections of the
  detector offset, the gain of the cells and the drift of the tube.
- **Models of the measurement**: the projectors of CTOperators.jl (Siddon, Joseph, distance driven,
  voxel driven), with several rays per detector cell.
- **Any device**: the reconstructions run on the CPU and on GPUs.
- **Data from anywhere**: the reconstructions take any data that implements
  [`AbstractCTData`](@ref).
- **Reconstruction plans**: reconstructions are stored, loaded and changed as plans of
  AbstractImageReconstruction.jl, configured like those of MRIReco.jl.

## Where to Go Next

- [Getting Started](@ref) reconstructs a phantom step by step.
- The tutorials reconstruct one kind of scan each and compare the methods: a
  [circular cone beam](@ref "Circular Cone Beam"), [short scans](@ref "Short Scans"),
  [helical scans](@ref "Helical Scans"), [sparse views](@ref "Sparse Views"), and data
  [from raw intensities](@ref "From Raw Intensities").
- The how-to guides show how to [create data](@ref "Create Data from Arrays") or
  [implement the data interface](@ref "Implement the Data Interface"),
  [correct the raw data](@ref "Correct Dark Field, Flat Field and Drift"),
  [configure reconstructions with plans](@ref "Configure a Reconstruction with Plans"),
  [reconstruct with FDK](@ref "Reconstruct with FDK"),
  [use ordered subsets](@ref "Use Ordered Subsets"),
  [sample the detector cells](@ref "Sample the Detector Cells"),
  [run on a GPU](@ref "Run a Reconstruction on the GPU"), and add
  [parameters](@ref "Add Parameters of Your Own"),
  [a reconstruction algorithm](@ref "Add a Reconstruction Algorithm") or
  [FDK windows and weights](@ref "Write FDK Windows and Weights") of your own.
- The explanation pages describe the [architecture](@ref "Package Architecture"),
  [what a CT scanner measures](@ref "What a CT Scanner Measures"), when to reconstruct
  [analytically or iteratively](@ref "Analytic or Iterative?"),
  [filtered back projection](@ref "Filtered Back Projection") and
  [reconstruction as an inverse problem](@ref "Reconstruction as an Inverse Problem").
- The reference lists the [parameters](reference/parameters.md) of all plans, and the
  [data interface](reference/data.md), the [plans](reference/plans.md), [FDK](reference/fdk.md) and
  the [iterative problem](reference/iterative.md).
- How scans are described, and the projectors themselves, are documented in
  [CTOperators.jl](https://JuliaImageRecon.github.io/CTOperators.jl/dev/), for example the
  [parameters of a scan](https://JuliaImageRecon.github.io/CTOperators.jl/dev/generated/explanation/scan_parameters/)
  and its [conventions](https://JuliaImageRecon.github.io/CTOperators.jl/dev/generated/explanation/conventions/).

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

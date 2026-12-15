# Analytic or Iterative?

CTReco reconstructs in two ways. Analytic reconstructions (the plans `"fdk"` and `"fbp"`) filter the
data and back project them once. Iterative reconstructions (`"iterative"`, `"sirt"`, `"sart"`,
`"ossart"`) start from an image and improve it until its projections match the data. This page
explains what each assumes and when to use which.

## What the analytic reconstruction assumes

Filtered back projection inverts the projection exactly when every line through the object is
measured, with the views evenly spread over the arc ([Filtered Back Projection](@ref) shows why).
FDK extends this to cone beams on a circular orbit, where it is an approximation away from the plane
of the orbit. Both need:

- **a circular orbit**: the source on a circle about the rotation axis. Helical scans, tomosynthesis
  and scans along other paths are rejected.
- **enough of the circle**: a full turn, or half a turn plus the fan angle with
  [`ParkerWeights`](@ref) ([Short Scans](@ref)).
- **enough views**: with few views, every missing direction shows up as streaks
  ([Sparse Views](@ref)).
- **a detector that covers the object** in every view: truncated projections give a wrong image.
- **the data of the model**: one ray per cell, line integrals without noise. Noise passes through
  the filter, which amplifies high frequencies; the window of the filter trades it against sharpness.

When they hold, FDK is fast: one filtering and one back projection, a fraction of the cost of a
single iteration of most iterative methods.

## What the iterative reconstruction adds

An iterative reconstruction solves `A x ≈ y` for the image `x`, with the projector `A` of
CTOperators.jl ([Reconstruction as an Inverse Problem](@ref)). It takes any geometry the projector
takes, view by view, and needs no weights for lines measured twice. It can also add what the data
do not say:

- **constraints**, such as a positive image (`PositiveProjection()`);
- **penalties**, such as total variation (`TV(λ)`), which prefer images of a certain kind, for
  example where few views or a limited arc leave the image open;
- **a finer model of the measurement**, such as several rays per detector cell
  ([Sample the Detector Cells](@ref)).

It costs a projection and a back projection per iteration, and usually several to many iterations.

## Choosing for your scan

| scan | analytic | iterative |
|:-----|:---------|:----------|
| circular, full turn, many views | `"fdk"`: one pass | any plan, with constraints and penalties |
| circular, short scan | `"fdk"` with `redundancy=ParkerWeights()` | no weights needed, also for less than a short scan |
| helical, tomosynthesis, any other path | not applicable | `"ossart"` and others |
| few views or a limited arc | streaks | constraints and penalties such as `TV(λ)` |
| large detector cells | not modeled | `detector=DetectorSampling(...)` |

An iterative method can also start from the analytic image ([Reconstruct with FDK](@ref) shows this
with CGNR).

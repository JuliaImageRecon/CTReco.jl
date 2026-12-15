# Reconstruction as an Inverse Problem

The iterative plans of CTReco compute the image as the solution of an optimization problem. This
page states the problem, explains its parts and how the plans set them, and how the problem is
solved.

## Stating the problem

The projector `A` of CTOperators.jl maps an image `x`, the attenuation in every voxel, to the line
integrals of the scan ([System Matrix](https://JuliaImageRecon.github.io/CTOperators.jl/dev/generated/explanation/system_matrix/)
of CTOperators.jl explains what it computes). The measured line integrals `y` satisfy `y ≈ A x`, up
to noise and the errors of the model. The iterative plans solve

```math
\min_{x \in C} \; \frac{1}{2} \lVert A x - y \rVert_2^2 + \sum_k R_k(x),
```

the least-squares fit of the data, with penalties ``R_k`` that prefer certain images and constraints
``C`` that the image must satisfy.

The problem is usually ill-posed: many images fit the data almost equally well, for example when
views are missing, and the noise of the data would be amplified without limit. Penalties and
constraints select among them, and so does stopping early: the first iterations of most solvers fit
the coarse structures of the image, the later ones its details and the noise.

## How plans set up the problem

[`CTProblem`](@ref) takes the projector and the data and states the problem as a
`TomographicProblem` of [Tomograph.jl](https://github.com/JuliaImageRecon/Tomograph.jl). In the
plans, [`ProjectorParameters`](@ref) build the projector, and [`LeastSquaresSolverParameter`](@ref)
hold the penalties, the constraints and the solver:

- **the projector** `A`: `projector` (Joseph's method by default, see
  [Comparing Projectors](https://JuliaImageRecon.github.io/CTOperators.jl/dev/generated/explanation/comparing/)
  of CTOperators.jl), `imagemask` for the voxels to reconstruct, and `detector` for several rays per
  detector cell;
- **the data** `y`: the line integrals after the preprocessing ([What a CT Scanner Measures](@ref));
- **the penalties** ``R_k``: `penalties`, for example `L2(λ)` (small images, Tikhonov), `TV(λ)` (few
  jumps, total variation) or `L1(λ)`, terms of Tomograph.jl; `normalizeReg` scales their weights by
  the size of the data;
- **the constraints** ``C``: `constraints`, for example `PositiveProjection()`;
- **the solver**: `solver`, a solver of Tomograph.jl such as `CGNRSpec`, `OSSARTSpec` or `FISTASpec`,
  with `iterations` and the options of [`LeastSquaresSolverParameter`](@ref).

## Choosing a solver

The solvers come from [RegularizedLeastSquares.jl](https://github.com/JuliaImageRecon/RegularizedLeastSquares.jl):

- **CGNR**, the conjugate gradient method on the normal equations ``A^\top A x = A^\top y``: fast
  for least squares and an `L2` penalty, without constraints or other penalties. The
  projector computes ``A^\top A x`` in one pass over the rays.
- **OS-SART**: updates the image from one subset of the views at a time, scaled by the row and
  column sums of `A` ([Use Ordered Subsets](@ref)); with one subset it is SIRT, with one subset per
  view SART. Constraints apply after every subset; one further penalty is applied with its proximal
  map after every pass, a heuristic that does not minimize the problem above. The plans `"sirt"`,
  `"sart"` and `"ossart"` choose it.
- **FISTA** and related proximal gradient methods (POGM, OptISTA): a gradient step of the fit
  followed by the proximal map of the penalty, for penalties such as `TV(λ)` and `L1(λ)`, and
  constraints.
- **ADMM** and **Split Bregman**: split the problem into a least-squares part, solved with CG, and the
  penalties, for several penalties at once.

The weight `λ` of a penalty trades the fit of the data against what the penalty prefers. Its best
value depends on the noise of the data and the object, and is usually found by trying a few.

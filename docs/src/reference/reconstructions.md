# Reconstructions

This page describes the reconstructions of CTReco with all settings of their forms. The settings are keywords of
`reconstruct`. Only `recoSize`, the number of voxels per axis, is required. The calls on this page use small simulated scans, a
cone beam and a slice in a parallel beam:

```@example reconstructions
using CTReco

cone = circular_cone_beam(; angles=range(0, 2pi, 61)[1:60], dso=200, dsd=400, nu=64, nv=32, du=2.0)
volume = GridGeometry((32, 32, 16); center=(0, 0, 0))
cone_data = CTScan(JosephProjector(volume, cone) * ones(Float32, 32, 32, 16), cone)

parallel = parallel_beam(; angles=range(0, pi, 61)[1:60], nu=64, nv=1, du=1.0)
slice = GridGeometry((32, 32); center=(0, 0))
slice_data = CTScan(JosephProjector(slice, parallel) * ones(Float32, 32, 32), parallel)
nothing # hide
```

| Name | Use it for |
|:-----|:-----------|
| [`"fbp"`, `"fdk"`](@ref fbp-and-fdk) | complete scans with little noise, when speed matters |
| [`"iterative"`](@ref iterative-reconstruction) | few views, noise, prior knowledge such as few edges, all solvers |
| [`"ossart"`, `"sart"`, `"sirt"`](@ref os-sart-reconstructions) | iterative reconstructions of large scans, without penalties |

[Analytic or Iterative?](@ref) compares them in more detail.

## Giving values

In the descriptions, the first line of a setting is its key with the value it has if it is not set, followed by its name and
limits. The common kinds of values are given like this:

| Value | Example |
|:------|:--------|
| a number | `iterations=20`, `cutoff=0.8` |
| one number per axis | `recoSize=(32, 32, 16)`, `spacing=(1, 1, 1)` |
| a list | `penalties=[TV(0.01)]`, `columns=1:4` |
| yes or no | `enforcePositive=true` |
| a choice | the name in quotation marks, `window="Hamming"`. The settings of the choice are keywords too: `dark="constant", darkValue=100` |

`nothing` means that the value is computed. The following settings take objects, also of your own types:

| Setting | Values |
|:--------|:-------|
| `penalties` | `L1(λ)`, `L2(λ)`, `TV(λ)` and other penalties of TomographicProblems.jl. The larger `λ`, the stronger the penalty |
| `solver` | the name of a solver, or its options, such as `FISTASpec(; iterations=50)` |
| `darkScan`, `flatScan` | a [`CTScan`](@ref) or your own [data type](@ref "Implement the Data Interface") |
| `arrayType` | the array type of a GPU package, such as `CuArray` ([Run a Reconstruction on the GPU](@ref)) |

A wrong value gives an error that says what the setting takes. A form contains the common settings. Others, such as
`imagemask`, belong to the plan behind the form, and `reconstruct` takes them as keywords too. The docstrings of the
[steps of the reconstructions](plans.md) describe them. [Configure a Reconstruction](@ref) shows how to use forms and plans. The
descriptions below are those of [`CTReco.help`](@ref).

## [`"fbp"` and `"fdk"`](@id fbp-and-fdk)

Filtered back projection filters the data and projects them back into the image. For cone beams it is called FDK. Both names
stand for the same method:

```@example reconstructions
x = reconstruct("fdk", cone_data; recoSize=(32, 32, 16))
x = reconstruct("fbp", slice_data; recoSize=(32, 32), window="Hamming", cutoff=0.8)
nothing # hide
```

A scan with less than a full turn needs `redundancy="short"`.

Examples: [Circular Cone Beam](@ref), [Short Scans](@ref), [Reconstruct with FDK](@ref). Theory:
[Filtered Back Projection](@ref).

```@example reconstructions
CTReco.help("fdk")
```

## [`"iterative"`](@id iterative-reconstruction)

The image is the solution of a least-squares problem, with penalties for prior knowledge. The solver `"CGNR"` is a good start without
penalties or with `L2`. `"FISTA"` takes one penalty such as `TV`, and `"ADMM"` several:

```@example reconstructions
x = reconstruct("iterative", slice_data; recoSize=(32, 32), iterations=20)
x = reconstruct("iterative", slice_data; recoSize=(32, 32), solver="FISTA", iterations=20, penalties=[TV(0.01)])
x = reconstruct("iterative", slice_data; recoSize=(32, 32), solver="ADMM", rho=0.1, penalties=[TV(0.01), L1(0.001)])
nothing # hide
```

Examples: [Sparse Views](@ref), [Configure a Reconstruction](@ref), [Add a Solver](@ref). Theory:
[Reconstruction as an Inverse Problem](@ref).

```@example reconstructions
CTReco.help("iterative")
```

## [`"ossart"`, `"sart"` and `"sirt"`](@id os-sart-reconstructions)

These correct the image with the difference between the data and its projections. They differ in how many views they use for one
correction: `"sirt"` uses all, `"sart"` one, and `"ossart"` a group of views, whose number is set by `subsets`:

```@example reconstructions
x = reconstruct("ossart", cone_data; recoSize=(32, 32, 16), subsets=10, iterations=5, enforcePositive=true)
x = reconstruct("sirt", slice_data; recoSize=(32, 32), iterations=50)
nothing # hide
```

Examples: [Circular Cone Beam](@ref), [Helical Scans](@ref), [Use Ordered Subsets](@ref). Theory:
[Reconstruction as an Inverse Problem](@ref).

```@example reconstructions
CTReco.help("ossart")
```

`"sart"` and `"sirt"` have the same settings except `subsets`, and other iterations by default:

```@example reconstructions
(sart=CTRecoForm("sart").iterations, sirt=CTRecoForm("sirt").iterations)
```

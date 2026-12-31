using Documenter, DocumenterVitepress, Literate, CTReco
# loaded before the pages, which draw with it
using CairoMakie

# Pages are Literate scripts in literate/<section>/, rendered to src/generated/<section>/ and run
# when the documentation is built, so that they also test the package.
const LITERATE = joinpath(@__DIR__, "literate")
const GENERATED = joinpath(@__DIR__, "src", "generated")
for dir in readdir(LITERATE), file in filter(endswith(".jl"), readdir(joinpath(LITERATE, dir)))
  Literate.markdown(joinpath(LITERATE, dir, file), joinpath(GENERATED, dir); documenter=true)
end

# Pages of CTOperators.jl about scans, rendered from the sources of the version in use. Its docstrings and other pages are
# not part of this documentation: the first become plain code, the second links to the documentation of CTOperators.jl.
const CTOPERATORS_DOCS = "https://JuliaImageRecon.github.io/CTOperators.jl/dev/generated"
const CTOPERATORS_PAGES = Dict(
  "From Intensities to Line Integrals" => "explanation/intensities",
  "Set Up a Geometry" => "howto/geometries",
  "Use Geometries of Sinograms.jl" => "howto/sinograms",
)
function externallinks(text)
  text = replace(text, r"\[(`[^`]+`)\]\(@ref\)" => s"\1")
  for (title, path) in CTOPERATORS_PAGES
    text = replace(text, "[$title](@ref)" => "[$title]($CTOPERATORS_DOCS/$path/)")
  end
  text
end
for file in ("scan_parameters.jl", "conventions.jl")
  Literate.markdown(joinpath(pkgdir(CTReco.CTOperators), "docs", "literate", "explanation", file),
                    joinpath(GENERATED, "explanation"); documenter=true, preprocess=externallinks)
end

DocMeta.setdocmeta!(CTReco, :DocTestSetup, :(using CTReco); recursive=true)

makedocs(;
  modules=[CTReco],
  sitename="CTReco.jl",
  pagesonly=true,
  warnonly=get(ENV, "DOCS_DRAFT", "") == "1" ? [:cross_references, :missing_docs] : Symbol[],
  checkdocs=:public,
  authors="Niklas Hackelberg and contributors",
  repo=Remotes.GitHub("JuliaImageRecon", "CTReco.jl"),
  format=DocumenterVitepress.MarkdownVitepress(;
    repo="github.com/JuliaImageRecon/CTReco.jl",
    devbranch="main",
    devurl="dev",
  ),
  # Diataxis: tutorials to learn, how-to guides for tasks, explanation for understanding,
  # reference for looking things up
  pages=[
    "Home" => "index.md",
    "Getting Started" => "generated/examples/getting_started.md",
    "Tutorials" => [
      "Circular Cone Beam" => "generated/tutorials/cone_beam.md",
      "Short Scans" => "generated/tutorials/short_scans.md",
      "Helical Scans" => "generated/tutorials/helical.md",
      "Sparse Views" => "generated/tutorials/sparse_views.md",
      "Compressed Sensing with Wavelets" => "generated/tutorials/wavelets.md",
      "From Raw Intensities" => "generated/tutorials/raw_intensities.md",
    ],
    "How-To Guides" => [
      "Data" => [
        "Create Data from Arrays" => "generated/howto/data.md",
        "Implement the Data Interface" => "generated/howto/own_data.md",
        "Correct Dark Field, Flat Field and Drift" => "generated/howto/preprocessing.md",
      ],
      "Reconstruction" => [
        "Configure a Reconstruction" => "generated/howto/plans.md",
        "Choose the Image Grid" => "generated/howto/grid.md",
        "Reconstruct with FDK" => "generated/howto/fdk.md",
        "Use Ordered Subsets" => "generated/howto/subsets.md",
        "Sample the Detector Cells" => "generated/howto/sampling.md",
        "Use the Intensity Model" => "generated/howto/intensity.md",
        "Run a Reconstruction on the GPU" => "generated/howto/gpu.md",
        "Configure the Kernel Launch" => "generated/howto/launch.md",
      ],
      "Custom Components" => [
        "Add Parameters of Your Own" => "generated/howto/own_parameters.md",
        "Add a Solver" => "generated/howto/own_solver.md",
        "Add a Reconstruction Algorithm" => "generated/howto/own_algorithm.md",
        "Write FDK Windows and Weights" => "generated/howto/write_fdk.md",
      ],
    ],
    "Explanation" => [
      "CT Reconstruction" => [
        "What a CT Scanner Measures" => "generated/explanation/measurement.md",
        "Parameters of a Scan" => "generated/explanation/scan_parameters.md",
        "Coordinates and Conventions" => "generated/explanation/conventions.md",
        "Image Grid and Coordinate Spaces" => "generated/explanation/spaces.md",
        "Filtered Back Projection" => "generated/explanation/fbp.md",
        "Reconstruction as an Inverse Problem" => "explanation/inverse_problem.md",
        "Analytic or Iterative?" => "explanation/choosing.md",
        "Averaging over a Detector Cell" => "generated/explanation/intensity_model.md",
      ],
      "Package Architecture" => "explanation/architecture.md",
    ],
    "Reference" => [
      "Reconstructions" => "reference/reconstructions.md",
      "API" => [
        "Data" => "reference/data.md",
        "Reconstruction Plans" => "reference/plans.md",
        "FDK" => "reference/fdk.md",
        "Iterative Problem" => "reference/iterative.md",
      ],
    ],
  ],
)

DocumenterVitepress.deploydocs(;
  repo="github.com/JuliaImageRecon/CTReco.jl.git",
  target=joinpath(@__DIR__, "build"),
  devbranch="main",
  push_preview=true,
)

using Documenter, Literate, CTReco
# loaded before the pages, which draw with it
using CairoMakie

# Pages are Literate scripts in literate/<section>/, rendered to src/generated/<section>/ and run
# when the documentation is built, so that they also test the package.
const LITERATE = joinpath(@__DIR__, "literate")
const GENERATED = joinpath(@__DIR__, "src", "generated")
for dir in readdir(LITERATE), file in filter(endswith(".jl"), readdir(joinpath(LITERATE, dir)))
  Literate.markdown(joinpath(LITERATE, dir, file), joinpath(GENERATED, dir); documenter=true)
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
  format=Documenter.HTML(;
    prettyurls=get(ENV, "CI", "false") == "true",
    canonical="https://JuliaImageRecon.github.io/CTReco.jl",
    edit_link="main",
    collapselevel=1,
  ),
  # Diataxis: tutorials to learn, how-to guides for tasks, explanation for understanding,
  # reference for looking things up
  pages=[
    "Home" => "index.md",
    "Getting Started" => "generated/examples/getting_started.md",
    "How-To Guides" => [
      "Reconstruct with FDK" => "generated/howto/fdk.md",
      "Write FDK Windows and Weights" => "generated/howto/write_fdk.md",
    ],
    "Explanation" => [
      "Filtered Back Projection" => "generated/explanation/fbp.md",
    ],
    "Reference" => [
      "Data" => "reference/data.md",
      "Reconstruction Plans" => "reference/plans.md",
      "FDK" => "reference/fdk.md",
      "Iterative Problem" => "reference/iterative.md",
    ],
  ],
)

deploydocs(repo="github.com/JuliaImageRecon/CTReco.jl.git", devbranch="main", push_preview=true)

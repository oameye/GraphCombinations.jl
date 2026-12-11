CI = get(ENV, "CI", nothing) == "true" || get(ENV, "GITHUB_TOKEN", nothing) !== nothing
# DOCS_DRAFT=true skips the code execution for fast local previews.
DRAFT = get(ENV, "DOCS_DRAFT", "") == "true"

# The example pages are generated from `examples/` on CI; locally the checked-in pages are used,
# since a local run writes local paths into them.
CI && !DRAFT && include("make_md_examples.jl")

using GraphCombinations
using Documenter
using DocumenterCitations
using DocumenterCodeBlocks
using DocumenterInterLinks
using DocumenterLandingPage

DocMeta.setdocmeta!(
    GraphCombinations, :DocTestSetup, :(using GraphCombinations); recursive=true
)

include("pages.jl")

bib = CitationBibliography(joinpath(@__DIR__, "src", "refs.bib"); style=:authoryear)
links = InterLinks(
    "Julia" => "https://docs.julialang.org/en/v1/",
    "Graphs" => "https://juliagraphs.org/Graphs.jl/stable/",
)

makedocs(;
    sitename="GraphCombinations.jl",
    authors="Orjan Ameye",
    modules=GraphCombinations,
    format=Documenter.HTML(; canonical="https://oameye.github.io/GraphCombinations.jl"),
    pages=pages,
    plugins=[bib, CodeBlocks(), LandingPage(), links],
    clean=true,
    linkcheck=!DRAFT,
    warnonly=[:linkcheck],
    draft=DRAFT,
    doctest=true,
    checkdocs=:public,
)

if CI
    deploydocs(;
        repo="github.com/oameye/GraphCombinations.jl",
        devbranch="main",
        target="build",
        branch="gh-pages",
        push_preview=true,
    )
end

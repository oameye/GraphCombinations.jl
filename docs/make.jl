CI = get(ENV, "CI", "") == "true"
# DOCS_DRAFT=true skips the Literate examples and code execution for fast local previews.
DRAFT = get(ENV, "DOCS_DRAFT", "") == "true"

# On CI, turn on Documenter/Literate debug logging so each example page logs an
# "Expanding markdown page" line as it is built.
if CI
    ENV["JULIA_DEBUG"] = "Documenter,Literate"
end

# Generate and execute the Literate pages before loading the packages used by the
# rest of the documentation. Each generated example runs in its own Julia process.
DRAFT || include("make_md_examples.jl")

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

function existing_pages(page::Pair)
    if page.second isa AbstractVector
        page.first => filter(!isnothing, map(existing_pages, page.second))
    else
        isfile(joinpath(@__DIR__, "src", page.second)) ? page : nothing
    end
end
DRAFT && (pages = filter(!isnothing, map(existing_pages, pages)))

bib = CitationBibliography(joinpath(@__DIR__, "src", "refs.bib"); style=:authoryear)
links = InterLinks(
    "Julia" => "https://docs.julialang.org/en/v1/",
    "Graphs" => "https://juliagraphs.org/Graphs.jl/stable/",
)

# changelog.md mirrors the root Changelog.md: it is gitignored and regenerated on every
# build. `make servedocs` skips it so LiveServer does not loop on the regenerated copy.
cp(
    normpath(@__FILE__, "../../Changelog.md"),
    normpath(@__FILE__, "../src/changelog.md");
    force=true,
)

makedocs(;
    sitename="GraphCombinations.jl",
    authors="Orjan Ameye",
    modules=GraphCombinations,
    format=Documenter.HTML(;
        canonical="https://oameye.github.io/GraphCombinations.jl",
        assets=[asset("assets/favicon.ico"; class=:ico, islocal=true)],
    ),
    pages=pages,
    plugins=[bib, CodeBlocks(), LandingPage(), links],
    clean=true,
    linkcheck=!DRAFT,
    linkcheck_ignore=[
        r"^https://github\.com/oameye/GraphCombinations\.jl/(pull|issues)/\d+$"
    ],
    linkcheck_timeout=30,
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

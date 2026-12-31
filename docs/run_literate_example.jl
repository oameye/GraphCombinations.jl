using DataFrames
using Literate

cell_text(value) = replace(string(value), "_" => "\\_")
cell_text(value::AbstractFloat) = string(round(value; sigdigits=6))

# Show data frames as Markdown tables, without the row numbers and column types.
function Base.show(io::IO, ::MIME"text/markdown", table::DataFrame)
    row(cells) = println(io, "| ", join(cells, " | "), " |")
    row(replace.(names(table), "_" => " "))
    row([eltype(column) <: Number ? "---:" : ":---" for column in eachcol(table)])
    foreach(cells -> row(cell_text.(values(cells))), eachrow(table))
    return nothing
end

# Outside of `DocumenterFlavor` Literate removes `@ref` links, so hide them until it is done.
protect_references(content) = replace(content, "](@ref" => "](#ref-placeholder")
restore_references(content) = replace(content, "](#ref-placeholder" => "](@ref")

length(ARGS) == 2 || error("usage: julia run_literate_example.jl INPUT.jl OUTPUT_DIR")

input_file = abspath(ARGS[1])
output_dir = abspath(ARGS[2])
repo_root = normpath(joinpath(@__DIR__, ".."))

extra_literate_config = if isempty(get(ENV, "CI", ""))
    Dict("repo_root_path" => repo_root, "repo_root_url" => "file://" * repo_root)
else
    Dict()
end

Literate.markdown(
    input_file,
    output_dir;
    flavor=Literate.DefaultFlavor(),
    config=extra_literate_config,
    execute=true,
    credit=false,
    preprocess=protect_references,
    postprocess=restore_references,
)

using BenchmarkTools
using GraphCombinations
using GraphCombinations: allgraphs

include(joinpath(@__DIR__, "..", "reference", "ReferenceGraphCombinations.jl"))
const ReferenceGC = ReferenceGraphCombinations

const SUITE = BenchmarkGroup()

include("phi4_graphs.jl")
include("pipeline_stages.jl")
include("colored_port_generation.jl")
include("typed_multigraph_generation.jl")
include("native_connectivity.jl")
include("directed_canonicalization.jl")
include("directed_hard_corpus.jl")

phi_4_theory!(SUITE)
pipeline_stages!(SUITE)
colored_port_generation!(SUITE)
typed_multigraph_generation!(SUITE)
native_connectivity!(SUITE)
directed_canonicalization!(SUITE)
directed_hard_corpus!(SUITE)

BenchmarkTools.tune!(SUITE)
results = BenchmarkTools.run(SUITE; verbose=true)
display(median(results))

BenchmarkTools.save("benchmarks_output.json", median(results))

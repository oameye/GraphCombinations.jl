using BenchmarkTools
using GraphCombinations
using GraphCombinations: allgraphs

const SUITE = BenchmarkGroup()

include("phi4_graphs.jl")
include("colored_port_generation.jl")
include("typed_multigraph_generation.jl")
include("native_connectivity.jl")
include("directed_canonicalization.jl")
include("directed_hard_corpus.jl")
include("v08_coverage.jl")

phi_4_theory!(SUITE)
colored_port_generation!(SUITE)
typed_multigraph_generation!(SUITE)
native_connectivity!(SUITE)
directed_canonicalization!(SUITE)
directed_hard_corpus!(SUITE)
v08_coverage!(SUITE)

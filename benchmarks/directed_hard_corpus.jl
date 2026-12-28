include(joinpath(@__DIR__, "..", "test", "hard_corpus_fixtures.jl"))

const _HARD_CORPUS_KEEP = Set([
    "hypercube-5", "directed-c7x4", "cycle-31", "asymmetric-24", "k6-6", "triangular-6"
])

function _hard_corpus_colored_digraph(
    graph::GC.DirectedGCGraph, colors::Vector{Int}
)::GC.ColoredDiGraph
    n = graph.num_vertices
    edges = Pair{Int,Int}[]
    for source in 1:n, target in 1:n
        mult = graph.multiplicities[(source - 1) * n + target]
        for _ in 1:mult
            push!(edges, source => target)
        end
    end
    return GC.ColoredDiGraph(colors, edges)
end

function directed_hard_corpus!(SUITE)
    for (name, graph, colors, _) in hard_corpus()
        name in _HARD_CORPUS_KEEP || continue
        digraph = _hard_corpus_colored_digraph(graph, colors)
        ws = GC.CanonicalizationWorkspace()
        GC.canonicalize!(ws, digraph)
        SUITE["Directed hard corpus"][name]["public"] = @benchmarkable GC.canonicalize!(
            $ws, $digraph
        ) seconds = 0.8 samples = 50
    end
    return nothing
end

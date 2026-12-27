include(joinpath(@__DIR__, "..", "test", "hard_corpus_fixtures.jl"))

function _hard_corpus_benchmark!(
    group, label, canonicalize!, buffer, workspace, graph, colors
)
    canonicalize!(buffer, workspace, graph, colors)
    group[label] = @benchmarkable $canonicalize!($buffer, $workspace, $graph, $colors) seconds =
        2
    return nothing
end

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
        n = graph.num_vertices
        group = SUITE["Directed hard corpus"][name]
        buffer = GC.DirectedCanonicalizationBuffer(n; materialize_canonical=false)
        _hard_corpus_benchmark!(
            group,
            "selected",
            GC.canonicalize_directed_simple!,
            buffer,
            GC.DirectedSimpleCanonicalizationWorkspace(n),
            graph,
            colors,
        )
        digraph = _hard_corpus_colored_digraph(graph, colors)
        ws = GC.CanonicalizationWorkspace()
        GC.canonicalize!(ws, digraph)
        group["public"] = @benchmarkable GC.canonicalize!($ws, $digraph) seconds = 2
        name in ("hypercube-5", "directed-c7x4") && continue
        _hard_corpus_benchmark!(
            group,
            "general",
            GC.canonicalize_directed!,
            buffer,
            GC.DirectedCanonicalizationWorkspace(n),
            graph,
            colors,
        )
    end
    return nothing
end

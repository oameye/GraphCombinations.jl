include(joinpath(@__DIR__, "..", "test", "hard_corpus_fixtures.jl"))

function _hard_corpus_benchmark!(
    group, label, canonicalize!, buffer, workspace, graph, colors
)
    canonicalize!(buffer, workspace, graph, colors)
    group[label] = @benchmarkable $canonicalize!($buffer, $workspace, $graph, $colors) seconds =
        2
    return nothing
end

function directed_hard_corpus!(SUITE)
    recursive_kernel = GC.DirectedRecursive.canonicalize_recursive_stabilizers!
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
        _hard_corpus_benchmark!(
            group,
            "levelwise",
            GC.DirectedLevelwise.canonicalize_levelwise_incremental!,
            buffer,
            GC.DirectedLevelwise.PackedLevelwiseIncrementalWorkspace(n),
            graph,
            colors,
        )
        _hard_corpus_benchmark!(
            group,
            "recursive",
            recursive_kernel,
            buffer,
            GC.DirectedRecursive.PackedRecursiveStabilizerWorkspace(n),
            graph,
            colors,
        )
        _hard_corpus_benchmark!(
            group,
            "components recursive",
            GC.canonicalize_directed_components!,
            buffer,
            GC.DirectedComponentCanonicalizationWorkspace(n, Val(:recursive)),
            graph,
            colors,
        )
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

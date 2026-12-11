import GraphCombinations as GC

function pipeline_stages!(SUITE)
    vertices2 = [2, 0, 0, 2]
    vertices3 = [2, 0, 0, 3]
    vertices4 = [2, 0, 0, 4]
    vertices5 = [2, 0, 0, 5]
    degrees5 = GC._vertex_degrees(vertices5)
    points2 = ReferenceGC.create_points(vertices2)
    num_vertices2 = sum(vertices2)
    internal_indices2 = (vertices2[1] + 1):num_vertices2

    ReferenceGC.clear_corr_cache!()
    pairings2 = ReferenceGC.corr(points2)
    connected2 = ReferenceGC.filter_graphs(pairings2, num_vertices2)
    representative2 = first(connected2)

    # `corr` is globally memoized. Clear its cache in setup so this benchmark measures the
    # actual Wick-pairing generation cost rather than a lookup from a previous sample.
    SUITE["Feynman graph generation"]["Reference pipeline, 2 loops"]["Wick pairings, cold"] = @benchmarkable ReferenceGC.corr(
        $points2
    ) setup = (ReferenceGC.clear_corr_cache!()) evals = 1 seconds = 10

    # Populate the cache immediately before each sample to isolate memoized lookup overhead.
    SUITE["Feynman graph generation"]["Reference pipeline, 2 loops"]["Wick pairings, cached"] = @benchmarkable ReferenceGC.corr(
        $points2
    ) setup = begin
        ReferenceGC.clear_corr_cache!()
        ReferenceGC.corr($points2)
    end evals = 1 seconds = 10

    SUITE["Feynman graph generation"]["Reference pipeline, 2 loops"]["connected filter"] = @benchmarkable ReferenceGC.filter_graphs(
        $pairings2, $num_vertices2
    ) seconds = 10

    SUITE["Canonical form"]["2 internal vertices"]["production"] = @benchmarkable GC.canonical_form(
        $representative2, $internal_indices2
    ) seconds = 10

    SUITE["Feynman graph generation"]["Reference pipeline, 2 loops"]["isomorphism reduction"] = @benchmarkable ReferenceGC.reduce_isomorphic_graphs(
        $connected2, $internal_indices2
    ) seconds = 10

    # End-to-end production measurement. The historical Phi^4 benchmarks remain untouched and
    # now naturally track the direct production implementation as well.
    SUITE["Feynman graph generation"]["2 loops"]["production, single evaluation"] = @benchmarkable allgraphs(
        $vertices2
    ) evals = 1 seconds = 10

    # Isolate direct candidate-space growth from complete topology reduction costs.
    SUITE["Feynman graph generation"]["Labeled candidate count"]["2 loops"] = @benchmarkable GC._count_labeled_multigraphs(
        $vertices2
    ) seconds = 10
    SUITE["Feynman graph generation"]["Labeled candidate count"]["3 loops"] = @benchmarkable GC._count_labeled_multigraphs(
        $vertices3
    ) seconds = 10
    SUITE["Feynman graph generation"]["Labeled candidate count"]["4 loops"] = @benchmarkable GC._count_labeled_multigraphs(
        $vertices4
    ) seconds = 10
    SUITE["Feynman graph generation"]["Labeled candidate count"]["5 loops"] = @benchmarkable GC._count_labeled_multigraphs(
        $vertices5
    ) seconds = 10
    SUITE["Feynman graph generation"]["2 loops"]["direct"] = @benchmarkable GC._allgraphs_direct(
        $vertices2
    ) seconds = 10
    SUITE["Feynman graph generation"]["3 loops"]["direct"] = @benchmarkable GC._allgraphs_direct(
        $vertices3
    ) seconds = 10
    SUITE["Feynman graph generation"]["4 loops"]["direct"] = @benchmarkable GC._allgraphs_direct(
        $vertices4
    ) seconds = 10
    SUITE["Feynman graph generation"]["5 loops"]["direct"] = @benchmarkable GC._allgraphs_direct(
        $vertices5
    ) seconds = 10

    # Quotient partial states only after a complete multiplicity row has been fixed. This keeps the
    # efficient residual-degree recursion while measuring whether early exact isomorphism reduction
    # pays for its partition-canonicalization overhead.
    SUITE["Feynman graph generation"]["3 loops"]["row-reduced"] = @benchmarkable GC._allgraphs_row_reduced(
        $vertices3
    ) seconds = 10
    SUITE["Feynman graph generation"]["4 loops"]["row-reduced"] = @benchmarkable GC._allgraphs_row_reduced(
        $vertices4
    ) seconds = 10
    SUITE["Feynman graph generation"]["5 loops"]["row-reduced"] = @benchmarkable GC._allgraphs_row_reduced(
        $vertices5
    ) seconds = 10

    # Use fixed connected phi^4 representatives so canonical-label benchmarking itself does not
    # require running the complete order-four/five topology reduction during suite construction.
    canonical2 = [GC.Edge(1, 3), GC.Edge(2, 4), GC.Edge(3, 4), GC.Edge(3, 4), GC.Edge(3, 4)]
    canonical3 = [
        GC.Edge(1, 3),
        GC.Edge(2, 4),
        GC.Edge(3, 4),
        GC.Edge(3, 5),
        GC.Edge(3, 5),
        GC.Edge(4, 5),
        GC.Edge(4, 5),
    ]
    canonical4 = [
        GC.Edge(1, 3),
        GC.Edge(2, 4),
        GC.Edge(3, 4),
        GC.Edge(3, 5),
        GC.Edge(3, 5),
        GC.Edge(4, 6),
        GC.Edge(4, 6),
        GC.Edge(5, 6),
        GC.Edge(5, 6),
    ]
    canonical5 = [
        GC.Edge(1, 3),
        GC.Edge(2, 4),
        GC.Edge(3, 4),
        GC.Edge(3, 5),
        GC.Edge(3, 6),
        GC.Edge(4, 5),
        GC.Edge(4, 7),
        GC.Edge(5, 6),
        GC.Edge(5, 7),
        GC.Edge(6, 7),
        GC.Edge(6, 7),
    ]
    symmetric5 = [
        GC.Edge(1, 7),
        GC.Edge(2, 6),
        GC.Edge(3, 4),
        GC.Edge(3, 5),
        GC.Edge(3, 6),
        GC.Edge(3, 7),
        GC.Edge(4, 5),
        GC.Edge(4, 6),
        GC.Edge(4, 7),
        GC.Edge(5, 6),
        GC.Edge(5, 7),
    ]
    mixed_vertices = [2, 2, 0, 2]
    mixed_degrees = GC._vertex_degrees(mixed_vertices)
    mixed_graph = [
        GC.Edge(1, 6),
        GC.Edge(2, 6),
        GC.Edge(3, 5),
        GC.Edge(3, 6),
        GC.Edge(4, 5),
        GC.Edge(4, 5),
        GC.Edge(5, 6),
    ]
    canonical_indices2 = 3:4
    canonical_indices3 = 3:5
    canonical_indices4 = 3:6
    canonical_indices5 = 3:7
    mixed_indices = 3:6

    SUITE["Canonical form"]["2 internal vertices"]["reference"] = @benchmarkable ReferenceGC.canonical_form_reference(
        $canonical2, $canonical_indices2
    ) seconds = 10
    SUITE["Canonical form"]["2 internal vertices"]["scratch"] = @benchmarkable ReferenceGC.canonical_form_scratch(
        $canonical2, $canonical_indices2
    ) seconds = 10
    SUITE["Canonical form"]["2 internal vertices"]["in-place"] = @benchmarkable GC._canonical_form_inplace_permutations(
        $canonical2, $canonical_indices2
    ) seconds = 10
    SUITE["Canonical form"]["3 internal vertices"]["reference"] = @benchmarkable ReferenceGC.canonical_form_reference(
        $canonical3, $canonical_indices3
    ) seconds = 10
    SUITE["Canonical form"]["3 internal vertices"]["scratch"] = @benchmarkable ReferenceGC.canonical_form_scratch(
        $canonical3, $canonical_indices3
    ) seconds = 10
    SUITE["Canonical form"]["3 internal vertices"]["in-place"] = @benchmarkable GC._canonical_form_inplace_permutations(
        $canonical3, $canonical_indices3
    ) seconds = 10
    SUITE["Canonical form"]["3 internal vertices"]["matrix"] = @benchmarkable GC._canonical_form_multiplicity_permutations(
        $canonical3, $canonical_indices3
    ) seconds = 10
    SUITE["Canonical form"]["4 internal vertices"]["reference"] = @benchmarkable ReferenceGC.canonical_form_reference(
        $canonical4, $canonical_indices4
    ) seconds = 10
    SUITE["Canonical form"]["4 internal vertices"]["scratch"] = @benchmarkable ReferenceGC.canonical_form_scratch(
        $canonical4, $canonical_indices4
    ) seconds = 10
    SUITE["Canonical form"]["4 internal vertices"]["in-place"] = @benchmarkable GC._canonical_form_inplace_permutations(
        $canonical4, $canonical_indices4
    ) seconds = 10
    SUITE["Canonical form"]["4 internal vertices"]["matrix"] = @benchmarkable GC._canonical_form_multiplicity_permutations(
        $canonical4, $canonical_indices4
    ) seconds = 10
    SUITE["Canonical form"]["5 internal vertices"]["reference"] = @benchmarkable ReferenceGC.canonical_form_reference(
        $canonical5, $canonical_indices5
    ) seconds = 10
    SUITE["Canonical form"]["5 internal vertices"]["scratch"] = @benchmarkable ReferenceGC.canonical_form_scratch(
        $canonical5, $canonical_indices5
    ) seconds = 10
    SUITE["Canonical form"]["5 internal vertices"]["in-place"] = @benchmarkable GC._canonical_form_inplace_permutations(
        $canonical5, $canonical_indices5
    ) seconds = 10
    SUITE["Canonical form"]["5 internal vertices"]["matrix"] = @benchmarkable GC._canonical_form_multiplicity_permutations(
        $canonical5, $canonical_indices5
    ) seconds = 10

    # Partition-aware keys are internal equality keys, not replacements for public canonical labels.
    # The first phi^4 representative is fully individualized by refinement; the symmetric example
    # leaves one 3-vertex cell (3! candidates), and the mixed-valence example demonstrates the
    # degree-partition gain against the full 4! legacy search.
    SUITE["Canonical form"]["5 internal vertices"]["partition key"] = @benchmarkable GC._partition_canonicalize(
        $canonical5, $degrees5, 2
    ) seconds = 10
    SUITE["Canonical form"]["5 internal vertices, symmetric"]["partition key"] = @benchmarkable GC._partition_canonicalize(
        $symmetric5, $degrees5, 2
    ) seconds = 10
    SUITE["Canonical form"]["4 internal vertices, mixed valence"]["in-place"] = @benchmarkable GC._canonical_form_inplace_permutations(
        $mixed_graph, $mixed_indices
    ) seconds = 10
    SUITE["Canonical form"]["4 internal vertices, mixed valence"]["partition key"] = @benchmarkable GC._partition_canonicalize(
        $mixed_graph, $mixed_degrees, 2
    ) seconds = 10

    return nothing
end

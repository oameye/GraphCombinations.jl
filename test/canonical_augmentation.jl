using Test
using GraphCombinations
import GraphCombinations as GC

double_factorial_ccp(n) = n <= 0 ? big(1) : prod(big, n:-2:1)

struct _TestNoLoopsRule end
GC.keep(::_TestNoLoopsRule, _, edge) = edge.source != edge.target

struct _TestCustomSumTransport <: GC.AbstractTransport{Int} end
function GC.transport_weight(::_TestCustomSumTransport, parent::Int, mult::Int, _, _, _, _)
    return parent * mult
end

function _admissible_matchings_ccp(degrees, colors, allowed)
    half_edges = [v for v in eachindex(degrees) for _ in 1:degrees[v]]
    count_from(free) =
        if isempty(free)
            big(1)
        else
            first_end = half_edges[free[1]]
            sum(
                count_from(deleteat!(copy(free), [1, j])) for j in 2:length(free) if
                allowed[colors[first_end], colors[half_edges[free[j]]]];
                init=big(0),
            )
        end
    return count_from(collect(eachindex(half_edges)))
end

@testset "McKay CCP vs Wick oracle and exact invariants (DegreeHistogram & DegreeSequence)" begin
    # Small counts verified directly against brute-force Wick contractions
    for counts in (
        [0, 0, 0, 1],
        [0, 0, 0, 2],
        [2, 0, 0, 1],
        [2, 0, 0, 2],
        [2, 1, 2],
        [4, 0, 0, 1],
        [0, 0, 2, 1],
    )
        p = DegreeHistogram(counts)
        for conn in (Connected, AnyConnectivity)
            res = generate_graphs(p; connectivity=conn)
            legacy = ReferenceGC.allgraphs_wick_reference(
                counts; connected=conn == Connected
            )
            colors = vertex_colors(p)
            cf = combinatoric_factor(p)
            expected = sort([
                (canonical_form(ColoredGraph(colors, edges)), cf ÷ S) for
                (edges, S) in legacy
            ])
            @test [(r.graph, r.weight) for r in res] == expected
            @test issorted(res; by=r -> r.graph)
            if conn == AnyConnectivity
                @test sum(r.weight for r in res) ==
                    double_factorial_ccp(total_degree(p) - 1)
            end
        end
    end

    # Larger phi^4 vacuum (V=3..4) and 2-point self-energy (V=3..4) verified by exact counts & weights
    for (counts, expected_conn_count) in
        (([0, 0, 0, 3], 4), ([0, 0, 0, 4], 10), ([2, 0, 0, 3], 10), ([2, 0, 0, 4], 39))
        p = DegreeHistogram(counts)
        res_any = generate_graphs(p; connectivity=AnyConnectivity)
        res_conn = generate_graphs(p; connectivity=Connected)
        @test length(res_conn) == expected_conn_count
        @test issorted(res_any; by=r -> r.graph)
        @test issorted(res_conn; by=r -> r.graph)
        @test sum(r.weight for r in res_any) == double_factorial_ccp(total_degree(p) - 1)
        @test res_conn == filter(r -> GC.weakly_connected(r.graph), res_any)
        cf = combinatoric_factor(p)
        for r in res_any
            @test symmetry_factor(p, r) * r.weight == cf
        end
    end

    # DegreeSequence with non-trivial colors and admissibility matrices
    for (degrees, colors, allowed) in (
        ([3, 3, 2, 2, 2], [1, 1, 2, 2, 2], AllPairs()),
        ([2, 2, 2, 2], [1, 1, 2, 2], Bool[0 1; 1 0]),
        ([1, 1, 3, 3, 2], [1, 2, 3, 3, 4], AllPairs()),
        ([3, 1, 2, 2], [1, 2, 3, 3], Bool[1 1 0; 1 0 1; 0 1 1]),
        ([1, 1, 4, 4], [1, 2, 3, 3], Bool[0 0 1; 0 0 1; 1 1 1]),
    )
        p = DegreeSequence(degrees, colors, allowed)
        res_any = generate_graphs(p; connectivity=AnyConnectivity)
        res_conn = generate_graphs(p; connectivity=Connected)
        mat = allowed isa AllPairs ? trues(maximum(colors), maximum(colors)) : allowed
        @test sum(r.weight for r in res_any; init=big(0)) ==
            _admissible_matchings_ccp(degrees, colors, mat)
        @test res_conn == filter(r -> GC.weakly_connected(r.graph), res_any)
        @test length(unique(r -> r.graph, res_any)) == length(res_any)
        cf = combinatoric_factor(p)
        for r in res_any
            @test symmetry_factor(p, r) * r.weight == cf
        end
    end

    # DegreeSequence at n = 9 and n = 10 (previously hit the n! brute-force cliff)
    p9 = DegreeSequence(fill(2, 9))
    res9_conn = generate_graphs(p9; connectivity=Connected)
    @test length(res9_conn) == 1 # single 9-cycle
    @test only(res9_conn).weight == factorial(big(9)) * (big(2)^9) ÷ (big(18))
    res9_any = generate_graphs(p9; connectivity=AnyConnectivity)
    @test sum(r.weight for r in res9_any) == double_factorial_ccp(17)

    p9_mixed = DegreeSequence([3, 3, 2, 2, 2, 2, 2, 2, 2], [1, 1, 2, 2, 2, 2, 2, 2, 2])
    res9_mixed_any = generate_graphs(p9_mixed; connectivity=AnyConnectivity)
    @test sum(r.weight for r in res9_mixed_any) == double_factorial_ccp(19)
    res9_mixed_conn = generate_graphs(p9_mixed; connectivity=Connected)
    @test length(res9_mixed_conn) ==
        count(r -> GC.weakly_connected(r.graph), res9_mixed_any)

    p10 = DegreeSequence([1, 1, 3, 3, 2, 2, 2, 2, 2, 2], [1, 2, 3, 3, 4, 4, 4, 4, 4, 4])
    res10_conn = generate_graphs(p10; connectivity=Connected)
    @test !isempty(res10_conn)
    for r in res10_conn
        @test symmetry_factor(p10, r) * r.weight == combinatoric_factor(p10)
    end
end

@testset "McKay CCP PortMatching: Multiplicities and MatchingSigns" begin
    # Exact sum(W) == E! for unrestricted PortMatching AnyConnectivity
    for (s, t, cols) in (
        (ones(Int, 4, 1), ones(Int, 4, 1), ones(Int, 4)),
        ([1 1; 1 1; 1 1], [1 1; 1 1; 1 1], [1, 1, 2]),
        ([2 0; 0 2; 1 1], [1 1; 1 1; 1 1], [1, 1, 2]),
        ([1 0; 0 1; 1 1; 1 1], [0 1; 1 0; 1 1; 1 1], [1, 2, 3, 3]),
    )
        p = PortMatching(s, t, cols)
        res = generate_graphs(p; connectivity=AnyConnectivity)
        E = sum(s)
        @test sum(r.weight for r in res) == factorial(big(E))
        cf = combinatoric_factor(p)
        for r in res
            @test symmetry_factor(p, r) * r.weight == cf
            @test canonical_form(ColoredDiGraph(p, r.port_edges)) == r.graph
        end
    end

    # MatchingSigns fast-cancel cases:
    # 1. Multi-port on same vertex (> 1) cancels immediately
    p_multi = PortMatching(reshape([2, 1], 2, 1), reshape([1, 2], 2, 1), [1, 2])
    @test isempty(
        generate_graphs(
            p_multi; connectivity=AnyConnectivity, transport=GC.MatchingSigns(p_multi)
        ),
    )

    # 2. Interchangeable vertex class of size >= 2 with odd total port count cancels immediately
    p_odd_class = PortMatching([1 0; 1 0; 0 1; 0 1], [0 0; 0 0; 1 1; 1 1], [1, 1, 2, 2])
    @test isempty(
        generate_graphs(
            p_odd_class;
            connectivity=AnyConnectivity,
            transport=GC.MatchingSigns(p_odd_class),
        ),
    )
    # Sanity check against legacy frontier-DAG statistics
    legacy_odd, _ = GC.generation_statistics(
        p_odd_class; connectivity=AnyConnectivity, transport=GC.MatchingSigns(p_odd_class)
    )
    @test isempty(legacy_odd)

    # 3. Non-trivial chi === +1 case (all classes of size >= 2 have even total port count)
    p_even_class = PortMatching(
        ones(Int, 4, 2), ones(Int, 4, 2), ones(Int, 4), Bool[1 0; 0 1]
    )
    res_ms = generate_graphs(
        p_even_class; connectivity=Connected, transport=GC.MatchingSigns(p_even_class)
    )
    legacy_ms, _ = GC.generation_statistics(
        p_even_class; connectivity=Connected, transport=GC.MatchingSigns(p_even_class)
    )
    @test [(r.graph, r.weight) for r in res_ms] == [(r.graph, r.weight) for r in legacy_ms]
end

@testset "Exhaustive in-flight GraphConstraints vs post-filtering (L <= 4)" begin
    scratch = PruningScratch()

    # Undirected: 4-regular (V=1..4) and 2-leaf 4-regular (V=1..4)
    undirected_cases = [
        (DegreeHistogram([0, 0, 0, 1]), Int[]),
        (DegreeHistogram([0, 0, 0, 2]), Int[]),
        (DegreeHistogram([0, 0, 0, 3]), Int[]),
        (DegreeHistogram([0, 0, 0, 4]), Int[]),
        (DegreeHistogram([2, 0, 0, 1]), [1, 2]),
        (DegreeHistogram([2, 0, 0, 2]), [1, 2]),
        (DegreeHistogram([2, 0, 0, 3]), [1, 2]),
        (DegreeHistogram([2, 0, 0, 4]), [1, 2]),
        (DegreeSequence([1, 1, 3, 3, 3, 3], [1, 2, 3, 3, 3, 3]), [1, 2]),
    ]
    constraint_suite = [
        GraphConstraints(; connectivity=Connected, allow_loops=false),
        GraphConstraints(; connectivity=Connected, max_multiplicity=2),
        GraphConstraints(; connectivity=Connected, bridge_free=true),
        GraphConstraints(; connectivity=Connected, min_edge_connectivity=1),
        GraphConstraints(; connectivity=Connected, min_edge_connectivity=2),
        GraphConstraints(; connectivity=Connected, min_edge_connectivity=3),
        GraphConstraints(;
            connectivity=Connected, bridge_free=true, min_edge_connectivity=2
        ),
        GraphConstraints(;
            connectivity=Connected, bridge_free=true, min_edge_connectivity=3
        ),
        GraphConstraints(; connectivity=Connected, min_girth=3),
        GraphConstraints(; connectivity=Connected, min_girth=4),
        GraphConstraints(; connectivity=Connected, max_degree=3),
    ]

    for (p, bnd) in undirected_cases
        baseline = generate_graphs(p; connectivity=Connected)
        for c in constraint_suite
            in_flight = generate_graphs(p, c)
            expected = [
                r for r in baseline if
                satisfies_constraints(scratch, r.graph, c; boundary_vertices=bnd)
            ]
            @test [(r.graph, r.weight) for r in in_flight] == [(r.graph, r.weight) for r in expected]
        end
    end

    # Keyword shortcuts agree identically with positional GraphConstraints
    p_se4 = DegreeHistogram([2, 0, 0, 4])
    @test [(r.graph, r.weight) for r in generate_graphs(p_se4; min_edge_connectivity=3)] == [
        (r.graph, r.weight) for
        r in generate_graphs(p_se4, GraphConstraints(; min_edge_connectivity=3))
    ]
    @test [
        (r.graph, r.weight) for
        r in generate_graphs(p_se4; bridge_free=true, max_multiplicity=2)
    ] == [
        (r.graph, r.weight) for r in generate_graphs(
            p_se4, GraphConstraints(Connected; bridge_free=true, max_multiplicity=2)
        )
    ]

    # Directed PortMatching with constraints
    sources_dir1 = [0 1; 0 0; 1 0; 1 1]
    targets_dir1 = [0 0; 0 1; 1 1; 1 0]
    p_dir1 = PortMatching(sources_dir1, targets_dir1, [1, 2, 3, 3], Bool[1 0; 0 1])
    p_dir2 = PortMatching(ones(Int, 3, 2), ones(Int, 3, 2), ones(Int, 3), Bool[1 0; 0 1])
    for (p, bnd) in ((p_dir1, [1, 2]), (p_dir2, Int[]))
        base = generate_graphs(p; connectivity=Connected)
        for c in (
            GraphConstraints(; connectivity=Connected, bridge_free=true),
            GraphConstraints(; connectivity=Connected, min_edge_connectivity=2),
            GraphConstraints(; connectivity=Connected, min_edge_connectivity=3),
            GraphConstraints(;
                connectivity=Connected, allow_loops=false, max_multiplicity=1
            ),
            GraphConstraints(; connectivity=Connected, min_girth=3),
        )
            in_flight = generate_graphs(p, c)
            expected = [
                r for r in base if
                satisfies_constraints(scratch, r.graph, c; boundary_vertices=bnd)
            ]
            @test [(r.graph, r.weight) for r in in_flight] == [(r.graph, r.weight) for r in expected]
        end
    end

    # Known 3-edge-connected multigraph counts for V=4..6
    @test length(generate_graphs(DegreeHistogram([0, 0, 0, 4]); min_edge_connectivity=3)) ==
        2
    @test length(generate_graphs(DegreeHistogram([0, 0, 0, 5]); min_edge_connectivity=3)) ==
        4
    @test length(generate_graphs(DegreeHistogram([2, 0, 0, 5]); min_edge_connectivity=3)) ==
        11
    @test length(generate_graphs(DegreeHistogram([2, 0, 0, 6]); min_edge_connectivity=3)) ==
        47
end

@testset "Streaming foreach_graph, threads=true, and deterministic sharding" begin
    problems_undir = (
        DegreeHistogram([2, 0, 0, 3]),
        DegreeHistogram([0, 0, 0, 4]),
        DegreeSequence([3, 3, 2, 2, 2], [1, 1, 2, 2, 2]),
        DegreeSequence([0, 0]),
    )
    for p in problems_undir, conn in (Connected, AnyConnectivity)
        serial = generate_graphs(p; connectivity=conn, threads=false)
        threaded = generate_graphs(p; connectivity=conn, threads=true)
        @test [(r.graph, r.weight) for r in threaded] == [(r.graph, r.weight) for r in serial]

        # Streaming callback matches exactly
        streamed = GeneratedGraph{ColoredGraph,BigInt}[]
        foreach_graph(r -> push!(streamed, r), p; connectivity=conn)
        sort!(streamed; by=r -> r.graph)
        @test [(r.graph, r.weight) for r in streamed] == [(r.graph, r.weight) for r in serial]

        # Disjoint sharding union for M = 3 and M = 5
        for M in (3, 5)
            union_res = GeneratedGraph{ColoredGraph,BigInt}[]
            for res_idx in 0:(M - 1)
                part = generate_graphs(p; connectivity=conn, shard=(res_idx, M))
                append!(union_res, part)
            end
            @test length(union_res) == length(serial)
            sort!(union_res; by=r -> r.graph)
            @test [(r.graph, r.weight) for r in union_res] == [(r.graph, r.weight) for r in serial]
        end
    end

    # Sharding + threading with constraints (3-edge-connected 5-vertex graphs)
    p_3ec = DegreeHistogram([2, 0, 0, 5])
    ref_3ec = generate_graphs(p_3ec; min_edge_connectivity=3, threads=false)
    threaded_3ec = generate_graphs(p_3ec; min_edge_connectivity=3, threads=true)
    @test [(r.graph, r.weight) for r in threaded_3ec] == [(r.graph, r.weight) for r in ref_3ec]
    streamed_3ec = GeneratedGraph{ColoredGraph,BigInt}[]
    foreach_graph(r -> push!(streamed_3ec, r), p_3ec; min_edge_connectivity=3, threads=true)
    sort!(streamed_3ec; by=r -> r.graph)
    @test [(r.graph, r.weight) for r in streamed_3ec] == [(r.graph, r.weight) for r in ref_3ec]
    for M in (3, 5)
        parts = vcat(
            [
                generate_graphs(p_3ec; min_edge_connectivity=3, shard=(r, M)) for
                r in 0:(M - 1)
            ]...,
        )
        @test length(parts) == length(ref_3ec)
        sort!(parts; by=r -> r.graph)
        @test [(r.graph, r.weight) for r in parts] == [(r.graph, r.weight) for r in ref_3ec]
    end

    # PortMatching threading, sharding, and streaming across transports
    p_port = PortMatching(ones(Int, 3, 2), ones(Int, 3, 2), ones(Int, 3), Bool[1 0; 0 1])
    for transport in (
        GC.Multiplicities(),
        GC.MatchingSigns(p_port),
        GC.PrunedMultiplicities(_TestNoLoopsRule()),
        _TestCustomSumTransport(),
    )
        serial = generate_graphs(p_port; connectivity=Connected, transport, threads=false)
        threaded = generate_graphs(p_port; connectivity=Connected, transport, threads=true)
        @test [(r.graph, r.weight) for r in threaded] == [(r.graph, r.weight) for r in serial]

        streamed = empty(serial)
        foreach_graph(r -> push!(streamed, r), p_port; connectivity=Connected, transport)
        sort!(streamed; by=r -> r.graph)
        @test [(r.graph, r.weight) for r in streamed] == [(r.graph, r.weight) for r in serial]

        for M in (3, 5)
            parts = vcat(
                [
                    generate_graphs(
                        p_port; connectivity=Connected, transport, shard=(r, M)
                    ) for r in 0:(M - 1)
                ]...,
            )
            @test length(parts) == length(serial)
            sort!(parts; by=r -> r.graph)
            @test [(r.graph, r.weight) for r in parts] == [(r.graph, r.weight) for r in serial]
        end
    end

    # Argument validation
    @test_throws ArgumentError generate_graphs(DegreeHistogram([2, 0, 0, 2]); shard=(-1, 3))
    @test_throws ArgumentError generate_graphs(DegreeHistogram([2, 0, 0, 2]); shard=(3, 3))
    @test_throws ArgumentError generate_graphs(DegreeHistogram([2, 0, 0, 2]); shard=(0, 0))
    @test_throws ArgumentError generate_graphs(
        DegreeSequence([2, 2, 2], [1, 1, 1]); boundary_vertices=[1]
    )
end

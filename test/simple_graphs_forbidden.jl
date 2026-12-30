using Test
using GraphCombinations

function make_clique(k::Int; color::Int=1)::ColoredGraph
    edges = Tuple{Int,Int}[(i, j) for i in 1:k for j in (i + 1):k]
    return ColoredGraph(fill(color, k), edges)
end

function make_independent(k::Int; color::Int=1)::ColoredGraph
    return ColoredGraph(fill(color, k), Tuple{Int,Int}[])
end

function make_cycle(k::Int; colors::Vector{Int}=ones(Int, k))::ColoredGraph
    edges = Tuple{Int,Int}[(i, i == k ? 1 : i + 1) for i in 1:k]
    return ColoredGraph(colors, edges)
end

function make_path(k::Int; colors::Vector{Int}=ones(Int, k))::ColoredGraph
    edges = Tuple{Int,Int}[(i, i + 1) for i in 1:(k - 1)]
    return ColoredGraph(colors, edges)
end

function make_claw()::ColoredGraph
    return ColoredGraph(4, [1 => 2, 1 => 3, 1 => 4])
end

function make_diamond()::ColoredGraph
    return ColoredGraph(4, [1 => 2, 1 => 3, 1 => 4, 2 => 3, 3 => 4])
end

function postfilter_forbidden(
    graphs::Vector{ColoredGraph}, patterns::Vector{EmbeddingPattern{false}}
)::Vector{ColoredGraph}
    ws = EmbeddingWorkspace()
    out = ColoredGraph[]
    for g in graphs
        blocked = false
        for pat in patterns
            if has_embedding!(ws, pat, g)
                blocked = true
                break
            end
        end
        blocked || push!(out, g)
    end
    return out
end

function graph_to_adj64(g::ColoredGraph)::Vector{UInt64}
    n = num_vertices(g)
    adj = zeros(UInt64, n)
    for e in edge_entries(g)
        u = e.src
        v = e.dst
        if u != v
            adj[u] |= UInt64(1) << (v - 1)
            adj[v] |= UInt64(1) << (u - 1)
        end
    end
    return adj
end

function has_embedding_using_vertex(
    pat::EmbeddingPattern{false}, host::ColoredGraph, target_v::Int
)::Bool
    found = false
    foreach_embedding(pat, host; max_matches=typemax(Int)) do mapping
        for h in mapping
            if h == target_v
                found = true
                break
            end
        end
    end
    return found
end

@testset "PinnedForbiddenPattern direct verification and 0 B allocations" begin
    k2 = make_clique(2)
    i2 = make_independent(2)
    k3 = make_clique(3)
    k4 = make_clique(4)
    i4 = make_independent(4)
    c4 = make_cycle(4)
    p4 = make_path(4)
    claw = make_claw()
    diamond = make_diamond()
    k2_plus_k2 = ColoredGraph(4, [1 => 2, 3 => 4])
    asymmetric5 = ColoredGraph(5, [1 => 2, 2 => 3, 3 => 4, 4 => 5, 2 => 4, 3 => 5])
    colored_p3 = ColoredGraph([1, 2, 1], [1 => 2, 2 => 3])

    patterns = EmbeddingPattern{false}[
        EmbeddingPattern(k2; induced=true),
        EmbeddingPattern(i2; induced=true),
        EmbeddingPattern(k3; induced=true),
        EmbeddingPattern(k4; induced=true),
        EmbeddingPattern(i4; induced=true),
        EmbeddingPattern(c4; induced=true),
        EmbeddingPattern(c4; induced=false),
        EmbeddingPattern(p4; induced=true),
        EmbeddingPattern(p4; induced=false),
        EmbeddingPattern(claw; induced=true),
        EmbeddingPattern(claw; induced=false),
        EmbeddingPattern(diamond; induced=true),
        EmbeddingPattern(diamond; induced=false),
        EmbeddingPattern(k2_plus_k2; induced=true),
        EmbeddingPattern(k2_plus_k2; induced=false),
        EmbeddingPattern(asymmetric5; induced=true),
        EmbeddingPattern(c4; induced=true, labeled=true),
    ]

    hosts5 = generate_graphs(SimpleGraphs(5; connectivity=AnyConnectivity))
    matched = zeros(Int, 16)
    domains = zeros(UInt64, 16)

    for pat in patterns
        pfp = GraphCombinations.PinnedForbiddenPattern(pat)
        for g in hosts5
            adj = graph_to_adj64(g)
            cols = vertex_colors(g)
            n_host = num_vertices(g)
            for pv in 1:n_host
                got = GraphCombinations.has_pinned_forbidden64!(
                    matched, domains, pfp, adj, cols, n_host, pv
                )
                expected = has_embedding_using_vertex(pat, g, pv)
                @test got == expected
            end
        end
    end

    # Colored pattern cross-check on 2-colored hosts.
    pfp_col = GraphCombinations.PinnedForbiddenPattern(
        EmbeddingPattern(colored_p3; induced=true)
    )
    hosts_col = generate_graphs(
        SimpleGraphs(4; colors=[1, 1, 2, 2], connectivity=AnyConnectivity)
    )
    for g in hosts_col
        adj = graph_to_adj64(g)
        cols = vertex_colors(g)
        for pv in 1:4
            got = GraphCombinations.has_pinned_forbidden64!(
                matched, domains, pfp_col, adj, cols, 4, pv
            )
            expected = has_embedding_using_vertex(
                EmbeddingPattern(colored_p3; induced=true), g, pv
            )
            @test got == expected
        end
    end

    # Zero-allocation check on both hit and miss, induced and monomorphic.
    function check_zero_alloc_pinned(
        matched_buf::Vector{Int},
        domains_buf::Vector{UInt64},
        pfp::GraphCombinations.PinnedForbiddenPattern,
        adj::Vector{UInt64},
        cols::Vector{Int},
        n_host::Int,
        pv::Int,
    )::Bool
        return GraphCombinations.has_pinned_forbidden64!(
            matched_buf, domains_buf, pfp, adj, cols, n_host, pv
        )
    end

    adj_hit = graph_to_adj64(make_cycle(4))
    adj_miss = graph_to_adj64(make_path(4))
    cols4 = ones(Int, 4)
    pfp_c4_ind = GraphCombinations.PinnedForbiddenPattern(
        EmbeddingPattern(c4; induced=true)
    )
    pfp_c4_mono = GraphCombinations.PinnedForbiddenPattern(
        EmbeddingPattern(c4; induced=false)
    )
    for (pfp, adj, expected) in (
        (pfp_c4_ind, adj_hit, true),
        (pfp_c4_ind, adj_miss, false),
        (pfp_c4_mono, adj_hit, true),
        (pfp_c4_mono, adj_miss, false),
    )
        @test check_zero_alloc_pinned(matched, domains, pfp, adj, cols4, 4, 4) == expected
        if VERSION >= v"1.11" && iszero(Base.JLOptions().code_coverage)
            allocs = @allocated check_zero_alloc_pinned(
                matched, domains, pfp, adj, cols4, 4, 4
            )
            @test allocs == 0
        end
    end

    # Edge color validation: PinnedForbiddenPattern rejects non-1 edge colors.
    @test_throws ArgumentError GraphCombinations.PinnedForbiddenPattern(
        EmbeddingPattern(ColoredGraph(2, [(1, 2, 2)]); induced=true)
    )

    # Labeled pattern still receives full stabilizer symmetry breaking.
    pfp_k4_unlab = GraphCombinations.PinnedForbiddenPattern(
        EmbeddingPattern(k4; induced=true, labeled=false)
    )
    pfp_k4_lab = GraphCombinations.PinnedForbiddenPattern(
        EmbeddingPattern(k4; induced=true, labeled=true)
    )
    @test length(pfp_k4_lab.orbit_plans) == length(pfp_k4_unlab.orbit_plans) == 1
    @test pfp_k4_lab.orbit_plans[1].lb_offsets == pfp_k4_unlab.orbit_plans[1].lb_offsets
    @test pfp_k4_lab.orbit_plans[1].lb_sources == pfp_k4_unlab.orbit_plans[1].lb_sources
    @test pfp_k4_lab.orbit_plans[1].ub_margin == pfp_k4_unlab.orbit_plans[1].ub_margin
    @test !isempty(pfp_k4_lab.orbit_plans[1].lb_sources)

    # n_host == 64, pinned_v == 64 boundary test exercising bit 64 and 0 B allocations.
    adj64_hit = zeros(UInt64, 64)
    for (u, v) in ((61, 62), (62, 63), (63, 64), (64, 61))
        adj64_hit[u] |= UInt64(1) << (v - 1)
        adj64_hit[v] |= UInt64(1) << (u - 1)
    end
    adj64_miss = copy(adj64_hit)
    adj64_miss[61] &= ~(UInt64(1) << 63)
    adj64_miss[64] &= ~(UInt64(1) << 60)
    adj64_k4 = copy(adj64_hit)
    for (u, v) in ((61, 63), (62, 64))
        adj64_k4[u] |= UInt64(1) << (v - 1)
        adj64_k4[v] |= UInt64(1) << (u - 1)
    end
    cols64 = ones(Int, 64)
    for (pfp, adj, pv, expected) in (
        (pfp_c4_ind, adj64_hit, 64, true),
        (pfp_c4_ind, adj64_miss, 64, false),
        (pfp_c4_mono, adj64_hit, 64, true),
        (pfp_c4_mono, adj64_miss, 64, false),
        (pfp_k4_unlab, adj64_k4, 64, true),
        (pfp_k4_unlab, adj64_k4, 63, true),
        (pfp_k4_unlab, adj64_hit, 64, false),
    )
        @test check_zero_alloc_pinned(matched, domains, pfp, adj, cols64, 64, pv) ==
            expected
        if VERSION >= v"1.11" && iszero(Base.JLOptions().code_coverage)
            allocs = @allocated check_zero_alloc_pinned(
                matched, domains, pfp, adj, cols64, 64, pv
            )
            @test allocs == 0
        end
    end

    # Multi-level stabilizer patterns: 3 K_2 (Aut = C_2 wr S_3, order 48) and K_{2,3} (order 12).
    three_k2 = ColoredGraph(6, [1 => 2, 3 => 4, 5 => 6])
    k23 = ColoredGraph(5, [u => v for u in 1:2 for v in 3:5])
    all6 = generate_graphs(SimpleGraphs(6; connectivity=AnyConnectivity))
    for pat in (
        EmbeddingPattern(three_k2; induced=true),
        EmbeddingPattern(three_k2; induced=false),
        EmbeddingPattern(k23; induced=true),
        EmbeddingPattern(k23; induced=false),
        EmbeddingPattern(k4; induced=true, labeled=true),
    )
        expected = postfilter_forbidden(all6, [pat])
        got = generate_graphs(
            SimpleGraphs(6; connectivity=AnyConnectivity, forbidden=[pat])
        )
        @test got == expected
    end
    @test generate_graphs(
        SimpleGraphs(
            6;
            connectivity=AnyConnectivity,
            forbidden=[EmbeddingPattern(k4; induced=true, labeled=true)],
        ),
    ) == generate_graphs(
        SimpleGraphs(
            6;
            connectivity=AnyConnectivity,
            forbidden=[EmbeddingPattern(k4; induced=true, labeled=false)],
        ),
    )
end

@testset "SimpleGraphs forbidden exhaustive cross-check (n = 0..7)" begin
    k3 = make_clique(3)
    k4 = make_clique(4)
    i4 = make_independent(4)
    c4 = make_cycle(4)
    p4 = make_path(4)
    claw = make_claw()
    c5 = make_cycle(5)
    diamond = make_diamond()

    induced_cases = [
        ("K3", [k3]),
        ("K4", [k4]),
        ("I4", [i4]),
        ("C4", [c4]),
        ("P4", [p4]),
        ("K13", [claw]),
        ("C5", [c5]),
        ("diamond", [diamond]),
        ("K4+I4", [k4, i4]),
        ("K3+I4", [k3, i4]),
    ]

    mono_cases = [
        ("mono K3", [EmbeddingPattern(k3; induced=false)]),
        ("mono C4", [EmbeddingPattern(c4; induced=false)]),
        ("mono P4", [EmbeddingPattern(p4; induced=false)]),
        ("mono K4", [EmbeddingPattern(k4; induced=false)]),
        (
            "mixed ind P4 + mono C4",
            [EmbeddingPattern(p4; induced=true), EmbeddingPattern(c4; induced=false)],
        ),
        (
            "mixed ind claw + mono K3",
            [EmbeddingPattern(claw; induced=true), EmbeddingPattern(k3; induced=false)],
        ),
    ]

    for conn in (Connected, AnyConnectivity)
        for n in 0:6
            all_g = generate_graphs(SimpleGraphs(n; connectivity=conn))
            for (_, forb) in induced_cases
                pats = EmbeddingPattern{false}[
                    EmbeddingPattern(h; induced=true) for h in forb
                ]
                expected = postfilter_forbidden(all_g, pats)
                got = generate_graphs(SimpleGraphs(n; connectivity=conn, forbidden=forb))
                @test got == expected
            end
            for (_, pats) in mono_cases
                expected = postfilter_forbidden(all_g, pats)
                got = generate_graphs(SimpleGraphs(n; connectivity=conn, forbidden=pats))
                @test got == expected
            end
        end
    end

    # n = 7 exhaustive cross-check for both Connected and AnyConnectivity, plus threads & sharding.
    for conn in (Connected, AnyConnectivity)
        all7 = generate_graphs(SimpleGraphs(7; connectivity=conn))
        for forb_pats in (
            [EmbeddingPattern(c4; induced=true)],
            [EmbeddingPattern(c4; induced=false)],
            [EmbeddingPattern(p4; induced=true)],
            [EmbeddingPattern(claw; induced=true)],
            [EmbeddingPattern(c5; induced=true)],
            [EmbeddingPattern(diamond; induced=true)],
            [EmbeddingPattern(k4; induced=true), EmbeddingPattern(i4; induced=true)],
            [EmbeddingPattern(k3; induced=true), EmbeddingPattern(i4; induced=true)],
        )
            expected = postfilter_forbidden(all7, forb_pats)
            prob = SimpleGraphs(7; connectivity=conn, forbidden=forb_pats)
            got_serial = generate_graphs(prob; threads=false)
            got_threaded = generate_graphs(prob; threads=true)
            @test got_serial == expected
            @test got_threaded == expected
        end
    end

    # Sharding partition check with forbidden patterns.
    prob_shard = SimpleGraphs(7; connectivity=AnyConnectivity, forbidden=[c4])
    full_shard = generate_graphs(prob_shard)
    parts = ColoredGraph[]
    for res in 0:3
        append!(parts, generate_graphs(prob_shard; shard=(res, 4)))
    end
    @test sort!(parts) == full_shard

    # foreach_graph serial and threaded parity.
    collected = ColoredGraph[]
    foreach_graph(g -> push!(collected, g), prob_shard; threads=false)
    @test sort!(collected) == full_shard
    lk = ReentrantLock()
    collected_t = ColoredGraph[]
    foreach_graph(prob_shard; threads=true) do g
        lock(lk) do
            push!(collected_t, g)
        end
    end
    @test sort!(collected_t) == full_shard
end

@testset "Colored SimpleGraphs and BipartiteGraphs forbidden" begin
    # 2-colored C4 for bipartite graphs (colors 1, 2, 1, 2).
    bip_c4 = make_cycle(4; colors=[1, 2, 1, 2])
    bip_c4_mono = EmbeddingPattern(bip_c4; induced=false)

    for (n1, n2) in ((2, 3), (3, 3), (3, 4))
        for conn in (Connected, AnyConnectivity)
            all_b = generate_graphs(BipartiteGraphs(n1, n2; connectivity=conn))
            expected_c4 = postfilter_forbidden(
                all_b, [EmbeddingPattern(bip_c4; induced=true)]
            )
            got_ind = generate_graphs(
                BipartiteGraphs(n1, n2; connectivity=conn, forbidden=[bip_c4])
            )
            got_mono = generate_graphs(
                BipartiteGraphs(n1, n2; connectivity=conn, forbidden=[bip_c4_mono])
            )
            got_girth6 = generate_graphs(
                BipartiteGraphs(n1, n2; connectivity=conn, min_girth=6)
            )
            @test got_ind == expected_c4
            @test got_mono == expected_c4
            @test got_ind == got_girth6
        end
    end

    # General vertex-colored SimpleGraphs with colored forbidden subgraphs.
    col_k3_111 = make_clique(3; color=1)
    col_k3_112 = ColoredGraph([1, 1, 2], [1 => 2, 2 => 3, 1 => 3])
    col_p3_121 = ColoredGraph([1, 2, 1], [1 => 2, 2 => 3])

    for conn in (Connected, AnyConnectivity)
        p_base = SimpleGraphs(5; colors=[1, 1, 1, 2, 2], connectivity=conn)
        all_c = generate_graphs(p_base)
        for forb in ([col_k3_111], [col_k3_112], [col_p3_121], [col_k3_111, col_p3_121])
            pats = EmbeddingPattern{false}[EmbeddingPattern(h; induced=true) for h in forb]
            expected = postfilter_forbidden(all_c, pats)
            got = generate_graphs(
                SimpleGraphs(5; colors=[1, 1, 1, 2, 2], connectivity=conn, forbidden=forb)
            )
            @test got == expected
        end
    end

    # Monochrome K3 on a 2-colored host must NOT upgrade min_girth to 4 (mixed triangles remain allowed).
    p_col_k3 = SimpleGraphs(4; colors=[1, 1, 1, 2], forbidden=[col_k3_111])
    feasible_c, plan_c = GraphCombinations.build_simple_plan(p_col_k3)
    @test feasible_c
    @test plan_c.min_girth == 3
    @test length(plan_c.pinned_forbidden) == 1
end

@testset "SimpleGraphs forbidden edge cases and validation" begin
    empty_g = ColoredGraph(0, Tuple{Int,Int}[])
    v1_c1 = ColoredGraph([1], Tuple{Int,Int}[])
    v1_c2 = ColoredGraph([2], Tuple{Int,Int}[])
    v1_loop = ColoredGraph(1, [1 => 1])
    double_edge = ColoredGraph(2, [1 => 2, 1 => 2])
    edge_col2 = ColoredGraph(2, [(1, 2, 2)])
    mixed_edge_cols = ColoredGraph(3, [(1, 2, 1), (2, 3, 2)])
    k3 = make_clique(3)
    k6 = make_clique(6)

    # Empty forbidden pattern forbids everything, including n = 0 and n = 1.
    for n in 0:4
        @test isempty(
            generate_graphs(
                SimpleGraphs(n; connectivity=AnyConnectivity, forbidden=[empty_g])
            ),
        )
    end

    # 1-vertex pattern: matching color forbids all graphs for n >= 1, allows n = 0.
    @test length(
        generate_graphs(SimpleGraphs(0; connectivity=AnyConnectivity, forbidden=[v1_c1]))
    ) == 1
    for n in 1:4
        @test isempty(
            generate_graphs(
                SimpleGraphs(n; connectivity=AnyConnectivity, forbidden=[v1_c1])
            ),
        )
    end

    # 1-vertex pattern with non-matching color or self-loop is safely ignored.
    for pat in (v1_c2, v1_loop, double_edge, edge_col2, mixed_edge_cols, k6)
        @test generate_graphs(SimpleGraphs(4; forbidden=[pat])) ==
            generate_graphs(SimpleGraphs(4))
    end

    # Monochrome K3 upgrades min_girth to 4 and leaves pinned_forbidden empty.
    p_k3 = SimpleGraphs(6; forbidden=[k3])
    feasible_k3, plan_k3 = GraphCombinations.build_simple_plan(p_k3)
    @test feasible_k3
    @test plan_k3.min_girth == 4
    @test isempty(plan_k3.pinned_forbidden)
    @test generate_graphs(p_k3) == generate_graphs(SimpleGraphs(6; min_girth=4))

    # Directed patterns or invalid element types raise ArgumentError.
    d3 = ColoredDiGraph(3, [1 => 2, 2 => 3])
    @test_throws ArgumentError SimpleGraphs(4; forbidden=[d3])
    @test_throws ArgumentError SimpleGraphs(
        4; forbidden=[EmbeddingPattern(d3; induced=true)]
    )
    @test_throws ArgumentError SimpleGraphs(4; forbidden=[123])
    @test_throws ArgumentError BipartiteGraphs(2, 2; forbidden=[d3])

    # Tuple / heterogeneous iterable of ColoredGraph and EmbeddingPattern{false}.
    p_mix = SimpleGraphs(
        5; forbidden=(make_cycle(4), EmbeddingPattern(make_path(4); induced=false))
    )
    all5 = generate_graphs(SimpleGraphs(5))
    @test generate_graphs(p_mix) == postfilter_forbidden(
        all5,
        [
            EmbeddingPattern(make_cycle(4); induced=true),
            EmbeddingPattern(make_path(4); induced=false),
        ],
    )

    # General fallback path (n > 64) with forbidden patterns.
    p3 = make_path(3)
    gs66 = generate_graphs(
        SimpleGraphs(66; edges=0:2, connectivity=AnyConnectivity, forbidden=[p3])
    )
    # 0 edges (1), 1 edge (1), 2 disjoint edges (1) = 3 graphs (P3 with 2 edges is pruned).
    @test length(gs66) == 3
    ws_emb = EmbeddingWorkspace()
    pat_p3 = EmbeddingPattern(p3; induced=true)
    @test all(g -> !has_embedding!(ws_emb, pat_p3, g), gs66)
end

@testset "Larger n exact OEIS / Ramsey counts" begin
    c4_mono = EmbeddingPattern(make_cycle(4); induced=false)
    k3 = make_clique(3)
    ws_emb = EmbeddingWorkspace()

    # C4-free (monomorphic, no 4-cycle subgraph) simple graphs:
    # OEIS A006855 (all C4-free): n=5..10 -> 18, 44, 117, 351, 1230, 5069.
    # Connected C4-free:          n=5..10 ->  8, 19,  57, 186,  740, 3389.
    for (n, expected_all, expected_conn) in (
        (5, 18, 8),
        (6, 44, 19),
        (7, 117, 57),
        (8, 351, 186),
        (9, 1230, 740),
        (10, 5069, 3389),
    )
        gs_all = generate_graphs(
            SimpleGraphs(n; connectivity=AnyConnectivity, forbidden=[c4_mono])
        )
        @test length(gs_all) == expected_all
        @test length(unique(gs_all)) == expected_all
        @test all(g -> !has_embedding!(ws_emb, c4_mono, g), gs_all)

        gs_conn = generate_graphs(
            SimpleGraphs(n; connectivity=Connected, forbidden=[c4_mono])
        )
        @test length(gs_conn) == expected_conn
        @test length(unique(gs_conn)) == expected_conn
        @test all(g -> !has_embedding!(ws_emb, c4_mono, g), gs_conn)
    end

    # Exact equivalence between min_girth=5 and forbidden=[K3, mono C4] up to n=10.
    for n in 5:10
        @test generate_graphs(SimpleGraphs(n; connectivity=Connected, min_girth=5)) ==
            generate_graphs(
            SimpleGraphs(n; connectivity=Connected, forbidden=[k3, c4_mono])
        )
        @test generate_graphs(SimpleGraphs(n; connectivity=AnyConnectivity, min_girth=5)) ==
            generate_graphs(
            SimpleGraphs(n; connectivity=AnyConnectivity, forbidden=[k3, c4_mono])
        )
    end

    # Ramsey numbers:
    # R(3, 3) = 6: unique Ramsey(3,3) graph on 5 vertices is C5; none on 6.
    i3 = make_independent(3)
    @test length(
        generate_graphs(SimpleGraphs(5; connectivity=AnyConnectivity, forbidden=[k3, i3]))
    ) == 1
    @test isempty(
        generate_graphs(SimpleGraphs(6; connectivity=AnyConnectivity, forbidden=[k3, i3]))
    )

    # R(3, 4) = 9: 3 Ramsey(3,4) graphs on 8 vertices, 0 on 9.
    i4 = make_independent(4)
    r34_8 = generate_graphs(
        SimpleGraphs(8; connectivity=AnyConnectivity, forbidden=[k3, i4])
    )
    @test length(r34_8) == 3
    @test isempty(
        generate_graphs(SimpleGraphs(9; connectivity=AnyConnectivity, forbidden=[k3, i4]))
    )

    # R(4, 4) counts (McKay-Radziszowski): n=8 -> 2079, n=9 -> 14701.
    k4 = make_clique(4)
    @test length(
        generate_graphs(
            SimpleGraphs(8; connectivity=AnyConnectivity, forbidden=[k4, i4]); threads=true
        ),
    ) == 2079
    @test length(
        generate_graphs(
            SimpleGraphs(9; connectivity=AnyConnectivity, forbidden=[k4, i4]); threads=true
        ),
    ) == 14701
end

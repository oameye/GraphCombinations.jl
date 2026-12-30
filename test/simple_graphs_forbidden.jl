using Test
using GraphCombinations

function make_clique(k::Int; color::Int=1)
    return ColoredGraph(fill(color, k), [(i, j) for i in 1:k for j in (i + 1):k])
end
make_independent(k::Int; color::Int=1) = ColoredGraph(fill(color, k), Tuple{Int,Int}[])
function make_cycle(k::Int; colors::Vector{Int}=ones(Int, k))
    return ColoredGraph(colors, [(i, mod1(i + 1, k)) for i in 1:k])
end
function make_path(k::Int; colors::Vector{Int}=ones(Int, k))
    return ColoredGraph(colors, [(i, i + 1) for i in 1:(k - 1)])
end

function postfilter_forbidden(
    graphs::Vector{ColoredGraph}, patterns::Vector{EmbeddingPattern{false}}
)::Vector{ColoredGraph}
    ws = EmbeddingWorkspace()
    return filter(g -> !any(pat -> has_embedding!(ws, pat, g), patterns), graphs)
end

function graph_to_adj64(g::ColoredGraph)::Vector{UInt64}
    adj = zeros(UInt64, num_vertices(g))
    for e in edge_entries(g)
        e.src == e.dst && continue
        adj[e.src] |= UInt64(1) << (e.dst - 1)
        adj[e.dst] |= UInt64(1) << (e.src - 1)
    end
    return adj
end

function has_embedding_using_vertex(
    pat::EmbeddingPattern{false}, host::ColoredGraph, target_v::Int
)::Bool
    found = false
    foreach_embedding(pat, host; max_matches=typemax(Int)) do mapping
        return any(==(target_v), mapping) && (found = true)
    end
    return found
end

@testset "PinnedForbiddenPattern direct verification and 0 B allocations" begin
    c4 = make_cycle(4)
    p4 = make_path(4)
    claw = ColoredGraph(4, [1 => 2, 1 => 3, 1 => 4])
    diamond = ColoredGraph(4, [1 => 2, 1 => 3, 1 => 4, 2 => 3, 3 => 4])
    k2_plus_k2 = ColoredGraph(4, [1 => 2, 3 => 4])
    asym5 = ColoredGraph(5, [1 => 2, 2 => 3, 3 => 4, 4 => 5, 2 => 4, 3 => 5])
    col_p3 = ColoredGraph([1, 2, 1], [1 => 2, 2 => 3])

    patterns = EmbeddingPattern{false}[
        EmbeddingPattern(make_clique(2); induced=true),
        EmbeddingPattern(make_independent(2); induced=true),
        EmbeddingPattern(make_clique(3); induced=true),
        EmbeddingPattern(make_clique(4); induced=true),
        EmbeddingPattern(c4; induced=true),
        EmbeddingPattern(c4; induced=false),
        EmbeddingPattern(p4; induced=true),
        EmbeddingPattern(p4; induced=false),
        EmbeddingPattern(claw; induced=true),
        EmbeddingPattern(claw; induced=false),
        EmbeddingPattern(diamond; induced=true),
        EmbeddingPattern(k2_plus_k2; induced=true),
        EmbeddingPattern(asym5; induced=true),
        EmbeddingPattern(c4; induced=true, labeled=true),
    ]

    pws = GraphCombinations.PinnedForbiddenWorkspace(16)
    hosts5 = generate_graphs(SimpleGraphs(5; connectivity=AnyConnectivity))
    for pat in patterns
        pfp = GraphCombinations.PinnedForbiddenPattern(pat)
        for g in hosts5
            adj, cols = graph_to_adj64(g), vertex_colors(g)
            for pv in 1:5
                @test GraphCombinations.has_pinned_forbidden64!(
                    pws, pfp, adj, cols, 5, pv
                ) == has_embedding_using_vertex(pat, g, pv)
            end
        end
    end

    # 2-colored pattern cross-check.
    pat_col = EmbeddingPattern(col_p3; induced=true)
    pfp_col = GraphCombinations.PinnedForbiddenPattern(pat_col)
    for g in
        generate_graphs(SimpleGraphs(4; colors=[1, 1, 2, 2], connectivity=AnyConnectivity))
        adj, cols = graph_to_adj64(g), vertex_colors(g)
        for pv in 1:4
            @test GraphCombinations.has_pinned_forbidden64!(
                pws, pfp_col, adj, cols, 4, pv
            ) == has_embedding_using_vertex(pat_col, g, pv)
        end
    end

    # Zero-allocation check (hit & miss, induced & monomorphic).
    function check_zero_alloc(pws, pfp, adj, cols, n_host, pv)::Bool
        return GraphCombinations.has_pinned_forbidden64!(pws, pfp, adj, cols, n_host, pv)
    end
    adj_hit, adj_miss, cols4 = graph_to_adj64(c4), graph_to_adj64(p4), ones(Int, 4)
    for induced in (true, false), (adj, expected) in ((adj_hit, true), (adj_miss, false))
        pfp = GraphCombinations.PinnedForbiddenPattern(EmbeddingPattern(c4; induced))
        @test check_zero_alloc(pws, pfp, adj, cols4, 4, 4) == expected
        if VERSION >= v"1.11" && iszero(Base.JLOptions().code_coverage)
            @test (@allocated check_zero_alloc(pws, pfp, adj, cols4, 4, 4)) == 0
        end
    end
end

@testset "SimpleGraphs forbidden exhaustive cross-check (n = 0..6)" begin
    c4 = make_cycle(4)
    p4 = make_path(4)
    k3 = make_clique(3)
    claw = ColoredGraph(4, [1 => 2, 1 => 3, 1 => 4])
    diamond = ColoredGraph(4, [1 => 2, 1 => 3, 1 => 4, 2 => 3, 3 => 4])

    pattern_sets = (
        [EmbeddingPattern(k3; induced=true)],
        [EmbeddingPattern(c4; induced=true)],
        [EmbeddingPattern(c4; induced=false)],
        [EmbeddingPattern(p4; induced=true)],
        [EmbeddingPattern(p4; induced=false)],
        [EmbeddingPattern(claw; induced=true)],
        [EmbeddingPattern(diamond; induced=true)],
        [EmbeddingPattern(k3; induced=true), EmbeddingPattern(c4; induced=false)],
        [EmbeddingPattern(claw; induced=true), EmbeddingPattern(p4; induced=true)],
    )
    for n in 0:6, conn in (Connected, AnyConnectivity)
        all_gs = generate_graphs(SimpleGraphs(n; connectivity=conn))
        for pats in pattern_sets
            got = generate_graphs(SimpleGraphs(n; connectivity=conn, forbidden=pats))
            @test got == postfilter_forbidden(all_gs, pats)
        end
    end

    # Raw ColoredGraph defaults to induced=true, and matches threads=true + disjoint shards.
    p_forb = SimpleGraphs(6; connectivity=AnyConnectivity, forbidden=[c4, claw])
    serial = generate_graphs(p_forb)
    @test generate_graphs(p_forb; threads=true) == serial
    sharded = reduce(vcat, [generate_graphs(p_forb; shard=(r, 4)) for r in 0:3])
    @test sort!(sharded) == serial
    streamed = ColoredGraph[]
    foreach_graph(g -> push!(streamed, g), p_forb)
    @test sort!(streamed) == serial
end

@testset "Colored SimpleGraphs and BipartiteGraphs forbidden" begin
    c4_bip = make_cycle(4; colors=[1, 2, 1, 2])
    c4_mono = make_cycle(4)
    all_b33 = generate_graphs(BipartiteGraphs(3, 3))
    @test generate_graphs(BipartiteGraphs(3, 3; forbidden=[c4_bip])) ==
        postfilter_forbidden(all_b33, [EmbeddingPattern(c4_bip; induced=true)])
    @test generate_graphs(
        BipartiteGraphs(3, 3; forbidden=[EmbeddingPattern(c4_bip; induced=false)])
    ) == postfilter_forbidden(all_b33, [EmbeddingPattern(c4_bip; induced=false)])
    # Impossible edge colors under `allowed` are filtered out during planning.
    @test generate_graphs(BipartiteGraphs(2, 3; forbidden=[c4_mono])) ==
        generate_graphs(BipartiteGraphs(2, 3))

    # Monochrome K3 on a 2-colored host must NOT upgrade min_girth to 4.
    col_k3 = make_clique(3; color=1)
    p_col_k3 = SimpleGraphs(4; colors=[1, 1, 1, 2], forbidden=[col_k3])
    feas_c, plan_c = GraphCombinations.build_simple_plan(p_col_k3)
    @test feas_c && plan_c.min_girth == 3 && length(plan_c.forbidden.pinned) == 1
    @test generate_graphs(p_col_k3) == postfilter_forbidden(
        generate_graphs(SimpleGraphs(4; colors=[1, 1, 1, 2])),
        [EmbeddingPattern(col_k3; induced=true)],
    )
end

@testset "SimpleGraphs forbidden edge cases and validation" begin
    empty_g = ColoredGraph(0, Tuple{Int,Int}[])
    v1_c1 = ColoredGraph([1], Tuple{Int,Int}[])
    v1_c2 = ColoredGraph([2], Tuple{Int,Int}[])
    k3 = make_clique(3)

    for n in 0:3
        @test isempty(
            generate_graphs(
                SimpleGraphs(n; connectivity=AnyConnectivity, forbidden=[empty_g])
            ),
        )
    end
    @test length(
        generate_graphs(SimpleGraphs(0; connectivity=AnyConnectivity, forbidden=[v1_c1]))
    ) == 1
    @test isempty(
        generate_graphs(SimpleGraphs(2; connectivity=AnyConnectivity, forbidden=[v1_c1]))
    )

    for pat in (
        v1_c2,
        ColoredGraph(1, [1 => 1]),
        ColoredGraph(2, [1 => 2, 1 => 2]),
        ColoredGraph(2, [(1, 2, 2)]),
        make_clique(6),
    )
        @test generate_graphs(SimpleGraphs(4; forbidden=[pat])) ==
            generate_graphs(SimpleGraphs(4))
    end

    # Monochrome K3 upgrades min_girth to 4.
    p_k3 = SimpleGraphs(6; forbidden=[k3])
    feas_k3, plan_k3 = GraphCombinations.build_simple_plan(p_k3)
    @test feas_k3 && plan_k3.min_girth == 4 && isempty(plan_k3.forbidden.pinned)
    @test generate_graphs(p_k3) == generate_graphs(SimpleGraphs(6; min_girth=4))

    # Validation errors (directed, bad element, bare single pattern).
    d3 = ColoredDiGraph(3, [1 => 2, 2 => 3])
    @test_throws ArgumentError SimpleGraphs(4; forbidden=[d3])
    @test_throws ArgumentError SimpleGraphs(4; forbidden=[EmbeddingPattern(d3)])
    @test_throws ArgumentError SimpleGraphs(4; forbidden=[123])
    @test_throws ArgumentError SimpleGraphs(4; forbidden=k3)
    @test_throws ArgumentError SimpleGraphs(4; forbidden=EmbeddingPattern(k3))
    @test_throws ArgumentError BipartiteGraphs(2, 2; forbidden=[d3])

    # General fallback (n > 64) with forbidden P3.
    p3 = make_path(3)
    gs66 = generate_graphs(
        SimpleGraphs(66; edges=0:2, connectivity=AnyConnectivity, forbidden=[p3])
    )
    @test length(gs66) == 3
    @test all(g -> !has_embedding(p3, g), gs66)
end

@testset "Larger n exact OEIS / Ramsey counts" begin
    c4_mono = EmbeddingPattern(make_cycle(4); induced=false)
    k3, k4 = make_clique(3), make_clique(4)
    i3, i4 = make_independent(3), make_independent(4)

    # OEIS A006855 (all C4-free) and connected C4-free for n = 5..10.
    for (n, exp_all, exp_conn) in (
        (5, 18, 8),
        (6, 44, 19),
        (7, 117, 57),
        (8, 351, 186),
        (9, 1230, 740),
        (10, 5069, 3389),
    )
        @test length(
            generate_graphs(
                SimpleGraphs(n; connectivity=AnyConnectivity, forbidden=[c4_mono])
            ),
        ) == exp_all
        @test length(generate_graphs(SimpleGraphs(n; forbidden=[c4_mono]))) == exp_conn
    end

    # min_girth=5 == forbidden=[K3, mono C4].
    for n in 5:9
        @test generate_graphs(SimpleGraphs(n; min_girth=5)) ==
            generate_graphs(SimpleGraphs(n; forbidden=[k3, c4_mono]))
    end

    # Ramsey numbers: R(3,3)=6, R(3,4)=9, R(4,4) counts at n=8,9.
    @test length(
        generate_graphs(SimpleGraphs(5; connectivity=AnyConnectivity, forbidden=[k3, i3]))
    ) == 1
    @test isempty(
        generate_graphs(SimpleGraphs(6; connectivity=AnyConnectivity, forbidden=[k3, i3]))
    )
    @test length(
        generate_graphs(SimpleGraphs(8; connectivity=AnyConnectivity, forbidden=[k3, i4]))
    ) == 3
    @test isempty(
        generate_graphs(SimpleGraphs(9; connectivity=AnyConnectivity, forbidden=[k3, i4]))
    )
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

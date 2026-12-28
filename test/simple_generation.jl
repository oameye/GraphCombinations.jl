using Test
using GraphCombinations

function _brute_bipartite_canonical(
    n1::Int, n2::Int; connected::Bool=true, min_girth::Int=4
)
    total = n1 + n2
    colors = vcat(ones(Int, n1), fill(2, n2))
    pairs = [(u, n1 + v) for u in 1:n1 for v in 1:n2]
    m = length(pairs)
    seen = Set{ColoredGraph}()
    ws = CanonicalizationWorkspace()
    for mask in 0:((1 << m) - 1)
        edges = Tuple{Int,Int}[]
        for bit in 0:(m - 1)
            !iszero(mask & (1 << bit)) && push!(edges, pairs[bit + 1])
        end
        g = ColoredGraph(colors, edges)
        if connected && !GraphCombinations.weakly_connected(g)
            continue
        end
        if min_girth >= 6
            # Check C4-free: no pair of color-1 vertices shares >= 2 neighbors.
            adj = [Set{Int}() for _ in 1:total]
            for (u, v) in edges
                push!(adj[u], v)
                push!(adj[v], u)
            end
            has_c4 = false
            for u in 1:n1, w in (u + 1):n1
                if length(intersect(adj[u], adj[w])) >= 2
                    has_c4 = true
                    break
                end
            end
            has_c4 && continue
        end
        push!(seen, canonical_form(g, canonicalize!(ws, g)))
    end
    return sort!(collect(seen))
end

function _degree_sequences_for_sum(n::Int, target_sum::Int, max_deg::Int)
    seqs = Vector{Vector{Int}}()
    buf = zeros(Int, n)
    function rec(pos::Int, rem::Int, prev::Int)
        if pos == n
            if prev <= rem <= max_deg
                buf[n] = rem
                push!(seqs, copy(buf))
            end
            return nothing
        end
        slots_left = n - pos + 1
        hi = min(max_deg, div(rem, slots_left))
        for d in prev:hi
            buf[pos] = d
            rec(pos + 1, rem - d, d)
        end
        return nothing
    end
    rec(1, target_sum, 0)
    return seqs
end

function _multigraphs_via_degree_sequences(
    n::Int,
    edge_range::UnitRange{Int},
    max_mult::Int,
    allow_loops::Bool,
    conn::Connectivity;
    min_degree::Int=0,
    max_degree::Int=max_mult * (max(0, n - 1) + (allow_loops ? 2 : 0)),
)
    seen = Set{ColoredGraph}()
    for e in edge_range
        for degs in _degree_sequences_for_sum(n, 2 * e, max_degree)
            all(>=(min_degree), degs) || continue
            for r in generate_graphs(DegreeSequence(degs); connectivity=conn)
                g = r.graph
                ok = true
                for entry in edge_entries(g)
                    if entry.multiplicity > max_mult ||
                        (!allow_loops && entry.src == entry.dst)
                        ok = false
                        break
                    end
                end
                ok && push!(seen, g)
            end
        end
    end
    return sort!(collect(seen))
end

function _graph_girth(g::ColoredGraph)::Int
    n = num_vertices(g)
    adj = [Int[] for _ in 1:n]
    for e in edge_entries(g)
        e.src == e.dst && return 1
        push!(adj[e.src], e.dst)
        push!(adj[e.dst], e.src)
    end
    best = typemax(Int)
    for start in 1:n
        dist = fill(-1, n)
        parent = zeros(Int, n)
        dist[start] = 0
        queue = Int[start]
        head = 1
        while head <= length(queue)
            u = queue[head]
            head += 1
            for v in adj[u]
                if dist[v] == -1
                    dist[v] = dist[u] + 1
                    parent[v] = u
                    push!(queue, v)
                elseif parent[u] != v
                    best = min(best, dist[u] + dist[v] + 1)
                end
            end
        end
    end
    return best
end

mutable struct _TestCounter
    n::Int
end
(c::_TestCounter)(::ColoredGraph) = (c.n += 1; nothing)

@testset "SimpleGraphs OEIS counts and canonicality" begin
    # OEIS A000088: all unlabeled simple graphs on n vertices (n = 0..7).
    expected_all = [1, 1, 2, 4, 11, 34, 156, 1044]
    for (idx, expected) in enumerate(expected_all)
        n = idx - 1
        p = SimpleGraphs(n; connectivity=AnyConnectivity)
        graphs = generate_graphs(p)
        @test length(graphs) == expected
        @test allunique(graphs)
        if n <= 6
            @test all(g -> g == canonical_form(g), graphs)
        end
        counter = _TestCounter(0)
        foreach_graph(counter, p)
        @test counter.n == expected
    end

    # OEIS A001349: connected unlabeled simple graphs on n vertices (n = 0..8).
    expected_conn = [1, 1, 1, 2, 6, 21, 112, 853, 11117]
    for (idx, expected) in enumerate(expected_conn)
        n = idx - 1
        p = SimpleGraphs(n; connectivity=Connected)
        if n <= 7
            graphs = generate_graphs(p)
            @test length(graphs) == expected
            @test allunique(graphs)
            @test all(g -> g == canonical_form(g), graphs)
            @test all(GraphCombinations.weakly_connected, graphs)
        end
        counter = _TestCounter(0)
        foreach_graph(counter, p)
        @test counter.n == expected
    end
end

@testset "SimpleGraphs girth, degree, and edge filters" begin
    # OEIS A024607: connected triangle-free graphs on n = 1..8 vertices.
    expected_tf_conn = [1, 1, 1, 3, 6, 19, 59, 267]
    for (n, expected) in enumerate(expected_tf_conn)
        p = SimpleGraphs(n; min_girth=4, connectivity=Connected)
        graphs = generate_graphs(p)
        @test length(graphs) == expected
        @test allunique(graphs)
        if n <= 6
            @test all(g -> _graph_girth(g) >= 4, graphs)
        end
    end

    # OEIS A006785: all triangle-free graphs on n = 1..8 vertices.
    expected_tf_all = [1, 2, 3, 7, 14, 38, 107, 410]
    for (n, expected) in enumerate(expected_tf_all)
        p = SimpleGraphs(n; min_girth=4, connectivity=AnyConnectivity)
        graphs = generate_graphs(p)
        @test length(graphs) == expected
        @test allunique(graphs)
    end

    # Girth >= 5 cross-checked against filtering all connected graphs for n = 1..7.
    for n in 1:7
        direct = generate_graphs(SimpleGraphs(n; min_girth=5, connectivity=Connected))
        filtered = filter(g -> _graph_girth(g) >= 5, generate_graphs(SimpleGraphs(n)))
        @test direct == filtered
    end

    # OEIS A002851: connected cubic (3-regular) graphs on n = 4, 5, 6, 7, 8 vertices.
    @test length(generate_graphs(SimpleGraphs(4; min_degree=3, max_degree=3))) == 1
    @test length(generate_graphs(SimpleGraphs(5; min_degree=3, max_degree=3))) == 0
    @test length(generate_graphs(SimpleGraphs(6; min_degree=3, max_degree=3))) == 2
    @test length(generate_graphs(SimpleGraphs(7; min_degree=3, max_degree=3))) == 0
    @test length(generate_graphs(SimpleGraphs(8; min_degree=3, max_degree=3))) == 5

    # Connected 2-regular graphs are cycles C_n (1 for every n >= 3).
    for n in 3:8
        @test length(generate_graphs(SimpleGraphs(n; min_degree=2, max_degree=2))) == 1
    end

    # Edge bounds and degree bounds cross-checked against full n = 6 generation.
    all6_conn = generate_graphs(SimpleGraphs(6; connectivity=Connected))
    @test generate_graphs(SimpleGraphs(6; edges=6:8, min_degree=2, max_degree=3)) ==
        filter(all6_conn) do g
        6 <= num_edges(g) <= 8 || return false
        degs = zeros(Int, 6)
        for e in edge_entries(g)
            degs[e.src] += e.multiplicity
            degs[e.dst] += e.multiplicity
        end
        return all(d -> 2 <= d <= 3, degs)
    end
    @test generate_graphs(SimpleGraphs(6; edges=5)) ==
        filter(g -> num_edges(g) == 5, all6_conn)
end

@testset "BipartiteGraphs and colored SimpleGraphs" begin
    # Exact brute-force cross-check for connected and general bipartite graphs.
    for (n1, n2) in ((1, 1), (1, 3), (2, 2), (2, 3), (3, 3))
        @test generate_graphs(BipartiteGraphs(n1, n2; connectivity=Connected)) ==
            _brute_bipartite_canonical(n1, n2; connected=true)
        @test generate_graphs(BipartiteGraphs(n1, n2; connectivity=AnyConnectivity)) ==
            _brute_bipartite_canonical(n1, n2; connected=false)
        @test generate_graphs(
            BipartiteGraphs(n1, n2; min_girth=6, connectivity=Connected)
        ) == _brute_bipartite_canonical(n1, n2; connected=true, min_girth=6)
    end

    # Connected bipartite graphs on (4, 4) (2-colored parts): verify exact count and uniqueness.
    bip44 = generate_graphs(BipartiteGraphs(4, 4; connectivity=Connected))
    @test allunique(bip44)
    @test all(g -> g == canonical_form(g), bip44)
    @test all(GraphCombinations.weakly_connected, bip44)
    # Every edge goes between color 1 (1..4) and color 2 (5..8).
    @test all(bip44) do g
        all(e -> vertex_color(g, e.src) != vertex_color(g, e.dst), edge_entries(g))
    end
    # Cross-check against (3, 4) brute force and verified (4, 4) count (150 connected 2-colored bipartite graphs).
    @test generate_graphs(BipartiteGraphs(3, 4; connectivity=Connected)) ==
        _brute_bipartite_canonical(3, 4; connected=true)
    @test length(bip44) == 150

    # Degenerate part sizes.
    @test length(generate_graphs(BipartiteGraphs(0, 0))) == 1
    @test length(generate_graphs(BipartiteGraphs(1, 0))) == 1
    @test length(generate_graphs(BipartiteGraphs(0, 1))) == 1
    @test length(generate_graphs(BipartiteGraphs(2, 0; connectivity=Connected))) == 0
    @test length(generate_graphs(BipartiteGraphs(2, 0; connectivity=AnyConnectivity))) == 1

    # Unsorted input colors produce canonical sorted-color output.
    p_unsorted = SimpleGraphs(4; colors=[2, 1, 2, 1], allowed=Bool[0 1; 1 0])
    @test generate_graphs(p_unsorted) == generate_graphs(BipartiteGraphs(2, 2))
end

@testset "Multigraphs cross-checked against DegreeSequence" begin
    for conn in (Connected, AnyConnectivity), allow_loops in (false, true)
        for max_mult in (2, 3)
            p3 = Multigraphs(
                3;
                edges=0:4,
                max_multiplicity=max_mult,
                allow_loops=allow_loops,
                connectivity=conn,
            )
            got3 = generate_graphs(p3)
            ref3 = _multigraphs_via_degree_sequences(3, 0:4, max_mult, allow_loops, conn)
            @test got3 == ref3
        end

        p4 = Multigraphs(
            4; edges=0:4, max_multiplicity=2, allow_loops=allow_loops, connectivity=conn
        )
        got4 = generate_graphs(p4)
        ref4 = _multigraphs_via_degree_sequences(4, 0:4, 2, allow_loops, conn)
        @test got4 == ref4
    end

    # Multigraphs with degree bounds and colors.
    p_deg = Multigraphs(
        4;
        edges=4:5,
        max_multiplicity=2,
        allow_loops=true,
        min_degree=2,
        max_degree=4,
        connectivity=Connected,
    )
    ref_deg = _multigraphs_via_degree_sequences(
        4, 4:5, 2, true, Connected; min_degree=2, max_degree=4
    )
    @test generate_graphs(p_deg) == ref_deg

    # Colored bipartite multigraphs (loops forbidden by allowed[c, c] == false even if allow_loops=true).
    p_col = Multigraphs(
        4;
        colors=[1, 1, 2, 2],
        allowed=Bool[0 1; 1 0],
        edges=3:4,
        max_multiplicity=2,
        allow_loops=true,
        connectivity=Connected,
    )
    got_col = generate_graphs(p_col)
    @test allunique(got_col)
    @test all(got_col) do g
        all(e -> e.src != e.dst && e.multiplicity <= 2, edge_entries(g))
    end
    # Cross-check against colored DegreeSequence union.
    ref_col = Set{ColoredGraph}()
    for e in 3:4
        for d1 in 1:4, d2 in d1:4
            d1 + d2 == e || continue
            for d3 in 1:4, d4 in d3:4
                d3 + d4 == e || continue
                ds = DegreeSequence([d1, d2, d3, d4], [1, 1, 2, 2], Bool[0 1; 1 0])
                for r in generate_graphs(ds; connectivity=Connected)
                    all(entry -> entry.multiplicity <= 2, edge_entries(r.graph)) &&
                        push!(ref_col, r.graph)
                end
            end
        end
    end
    @test got_col == sort!(collect(ref_col))

    # Small n = 0, 1 with loops.
    @test length(generate_graphs(Multigraphs(0; edges=0:2, allow_loops=true))) == 1
    @test length(
        generate_graphs(Multigraphs(1; edges=0:3, max_multiplicity=3, allow_loops=true))
    ) == 4
    @test length(
        generate_graphs(Multigraphs(1; edges=1:2, max_multiplicity=3, allow_loops=false))
    ) == 0
end

@testset "Deterministic threads=true and disjoint shards" begin
    problems = (
        SimpleGraphs(3; connectivity=Connected),
        SimpleGraphs(4; connectivity=AnyConnectivity),
        SimpleGraphs(6; connectivity=Connected),
        SimpleGraphs(7; connectivity=Connected),
        BipartiteGraphs(3, 3; connectivity=Connected),
        Multigraphs(
            3; edges=2:4, max_multiplicity=2, allow_loops=true, connectivity=Connected
        ),
        Multigraphs(
            4;
            edges=3:4,
            max_multiplicity=2,
            allow_loops=false,
            connectivity=AnyConnectivity,
        ),
    )

    for p in problems
        serial = generate_graphs(p; threads=false)
        threaded = generate_graphs(p; threads=true)
        @test threaded == serial

        for modulus in (1, 3, 7)
            combined = ColoredGraph[]
            counter = _TestCounter(0)
            for res in 0:(modulus - 1)
                part = generate_graphs(p; shard=(res, modulus))
                part_threaded = generate_graphs(p; threads=true, shard=(res, modulus))
                @test part_threaded == part
                append!(combined, part)
                foreach_graph(counter, p; shard=(res, modulus))
            end
            @test length(combined) == length(serial)
            @test counter.n == length(serial)
            @test sort!(combined) == serial
        end
    end
end

@testset "foreach_graph across all problem types and n > 64 fallback" begin
    h = DegreeHistogram([2, 0, 0, 2])
    got_h = GeneratedGraph[]
    foreach_graph(r -> push!(got_h, r), h; connectivity=Connected)
    sort!(got_h; by=r -> r.graph)
    @test [(r.graph, r.weight) for r in got_h] == [(r.graph, r.weight) for r in generate_graphs(h; connectivity=Connected)]

    ds = DegreeSequence([2, 2, 2, 2])
    got_ds = GeneratedGraph[]
    foreach_graph(r -> push!(got_ds, r), ds; connectivity=AnyConnectivity)
    sort!(got_ds; by=r -> r.graph)
    @test [(r.graph, r.weight) for r in got_ds] == [(r.graph, r.weight) for r in generate_graphs(ds; connectivity=AnyConnectivity)]

    pm = PortMatching(ones(Int, 3, 1), ones(Int, 3, 1))
    got_pm = GeneratedGraph[]
    foreach_graph(r -> push!(got_pm, r), pm; connectivity=AnyConnectivity)
    sort!(got_pm; by=r -> r.graph)
    @test [(r.graph, r.weight, r.port_edges) for r in got_pm] == [
        (r.graph, r.weight, r.port_edges) for
        r in generate_graphs(pm; connectivity=AnyConnectivity)
    ]

    # General n > 64 fallback path.
    p70 = SimpleGraphs(70; edges=0:2, connectivity=AnyConnectivity)
    g70 = generate_graphs(p70)
    # 0 edges: 1; 1 edge: 1; 2 edges: 2 (disjoint pair or P_3) -> total 4.
    @test length(g70) == 4
    @test allunique(g70)
    @test all(g -> g == canonical_form(g), g70)

    # n > 64 Connected SimpleGraphs (max_degree=2 -> P_66 and C_66) and Multigraphs(66; edges=0:2).
    p66_conn = SimpleGraphs(66; edges=65:66, max_degree=2, connectivity=Connected)
    g66_conn = generate_graphs(p66_conn)
    @test length(g66_conn) == 2
    @test allunique(g66_conn)
    @test all(g -> g == canonical_form(g), g66_conn)
    @test sort!(map(num_edges, g66_conn)) == [65, 66]
    cnt66_c = _TestCounter(0)
    foreach_graph(cnt66_c, p66_conn)
    @test cnt66_c.n == 2

    p66_mg = Multigraphs(66; edges=0:2, max_multiplicity=2, connectivity=AnyConnectivity)
    g66_mg = generate_graphs(p66_mg)
    # 0 edges: 1; 1 edge: 1; 2 edges: 3 (double edge, two disjoint edges, P_3) -> total 5.
    @test length(g66_mg) == 5
    @test allunique(g66_mg)
    @test all(g -> g == canonical_form(g), g66_mg)
    cnt66_mg = _TestCounter(0)
    foreach_graph(cnt66_mg, p66_mg)
    @test cnt66_mg.n == 5

    # foreach_graph(..., threads=true) for SimpleGraphs and Multigraphs.
    for p_par in (
        SimpleGraphs(5; connectivity=Connected),
        Multigraphs(
            3; edges=1:3, max_multiplicity=2, allow_loops=true, connectivity=Connected
        ),
    )
        expected_par = generate_graphs(p_par)
        lk_par = ReentrantLock()
        got_par = ColoredGraph[]
        foreach_graph(p_par; threads=true) do g
            lock(lk_par) do
                push!(got_par, g)
            end
        end
        @test sort!(got_par) == expected_par
    end

    # [P0.2] n > 64 fallback enforces min_girth >= 4 pairwise among mandatory vertices.
    colors65 = vcat([fill(c, 3) for c in 1:20]..., fill(21, 5))
    allowed65 = [i == j for i in 1:21, j in 1:21]
    p65_girth = SimpleGraphs(
        65;
        colors=colors65,
        allowed=allowed65,
        min_degree=2,
        max_degree=2,
        min_girth=4,
        connectivity=AnyConnectivity,
    )
    @test isempty(generate_graphs(p65_girth))
    cnt65 = _TestCounter(0)
    foreach_graph(cnt65, p65_girth)
    @test cnt65.n == 0

    # [P1.2] foreach_graph emits canonical representatives for SimpleGraphs, BipartiteGraphs, Multigraphs.
    for p_can in (
        SimpleGraphs(5; connectivity=Connected),
        BipartiteGraphs(2, 3; connectivity=Connected),
        Multigraphs(
            3; edges=1:3, max_multiplicity=2, allow_loops=true, connectivity=Connected
        ),
        SimpleGraphs(70; edges=0:2, connectivity=AnyConnectivity),
    )
        emitted = ColoredGraph[]
        foreach_graph(g -> push!(emitted, g), p_can)
        @test all(g -> g == canonical_form(g), emitted)
        @test sort!(emitted) == generate_graphs(p_can)
    end

    # [P1.5] Non-Int Integer shard tuples (e.g. Int32) are accepted.
    @test generate_graphs(SimpleGraphs(4); shard=(Int32(0), Int32(2))) ==
        generate_graphs(SimpleGraphs(4); shard=(0, 2))
    @test generate_graphs(
        Multigraphs(3; edges=2:3, max_multiplicity=2); shard=(Int32(0), Int32(2))
    ) == generate_graphs(Multigraphs(3; edges=2:3, max_multiplicity=2); shard=(0, 2))
    cnt_s = _TestCounter(0)
    foreach_graph(cnt_s, SimpleGraphs(4); shard=(Int32(0), Int32(2)))
    @test cnt_s.n == length(generate_graphs(SimpleGraphs(4); shard=(0, 2)))
    cnt_m = _TestCounter(0)
    foreach_graph(
        cnt_m, Multigraphs(3; edges=2:3, max_multiplicity=2); shard=(Int32(0), Int32(2))
    )
    @test cnt_m.n == length(
        generate_graphs(Multigraphs(3; edges=2:3, max_multiplicity=2); shard=(0, 2))
    )
end

@testset "Argument validation" begin
    @test_throws ArgumentError SimpleGraphs(-1)
    @test_throws ArgumentError SimpleGraphs(3; colors=[1, 1])
    @test_throws ArgumentError SimpleGraphs(3; colors=[1, 3, 3])
    @test_throws ArgumentError SimpleGraphs(2; colors=[1, 2], allowed=Bool[1 0; 1 1])
    @test_throws ArgumentError SimpleGraphs(3; edges=-1)
    @test_throws ArgumentError SimpleGraphs(3; edges=-2:2)
    @test_throws ArgumentError SimpleGraphs(3; min_degree=-1)
    @test_throws ArgumentError SimpleGraphs(3; max_degree=-1)
    @test_throws ArgumentError SimpleGraphs(3; min_girth=2)
    @test_throws ArgumentError BipartiteGraphs(-1, 2)
    @test_throws ArgumentError Multigraphs(-1)
    @test_throws ArgumentError Multigraphs(3; max_multiplicity=0)
    @test_throws ArgumentError generate_graphs(SimpleGraphs(3); shard=(0, 0))
    @test_throws ArgumentError generate_graphs(SimpleGraphs(3); shard=(-1, 2))
    @test_throws ArgumentError generate_graphs(SimpleGraphs(3); shard=(2, 2))
    @test_throws ArgumentError foreach_graph(_ -> nothing, Multigraphs(3); shard=(3, 3))
end

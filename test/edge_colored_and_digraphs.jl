using Test
using GraphCombinations

mutable struct EdgeColoredCounter
    n::Int
end
(c::EdgeColoredCounter)(::ColoredGraph) = (c.n += 1; nothing)

mutable struct DiGraphCounter
    n::Int
end
(c::DiGraphCounter)(::ColoredDiGraph) = (c.n += 1; nothing)

function all_permutations_ref(n::Int)::Vector{Vector{Int}}
    n == 0 && return [Int[]]
    out = Vector{Vector{Int}}()
    p = collect(1:n)
    function rec(k::Int)
        if k == n
            push!(out, copy(p))
            return nothing
        end
        for i in k:n
            p[k], p[i] = p[i], p[k]
            rec(k + 1)
            p[k], p[i] = p[i], p[k]
        end
        return nothing
    end
    rec(1)
    return out
end

function is_first_appearance_colors(g::ColoredGraph)::Bool
    max_seen = 0
    for e in edge_entries(g)
        c = e.color
        (1 <= c <= max_seen + 1) || return false
        c > max_seen && (max_seen = c)
    end
    return true
end

function digraph_degrees(g::ColoredDiGraph)::Tuple{Vector{Int},Vector{Int}}
    n = num_vertices(g)
    out_d = zeros(Int, n)
    in_d = zeros(Int, n)
    for e in edge_entries(g)
        out_d[e.src] += e.multiplicity
        in_d[e.dst] += e.multiplicity
    end
    return (out_d, in_d)
end

function brute_edge_colored_count(
    n::Int,
    C::Int;
    vcolors::Vector{Int}=ones(Int, n),
    allowed::AbstractMatrix{Bool}=trues(
        max(1, isempty(vcolors) ? 0 : maximum(vcolors)),
        max(1, isempty(vcolors) ? 0 : maximum(vcolors)),
    ),
    edges_range::UnitRange{Int}=0:div(n * max(0, n - 1), 2),
    connected::Bool=false,
    color_sym::Bool=false,
)::Int
    pairs = [(u, v) for u in 1:n for v in (u + 1):n]
    m = length(pairs)
    pair_idx = Dict(pairs[i] => i for i in 1:m)
    vperms = [
        p for p in all_permutations_ref(n) if all(vcolors[p[i]] == vcolors[i] for i in 1:n)
    ]
    cperms = color_sym ? all_permutations_ref(C) : [collect(1:C)]
    eperms = [
        [pair_idx[p[u] < p[v] ? (p[u], p[v]) : (p[v], p[u])] for (u, v) in pairs] for
        p in vperms
    ]
    pair_allowed = [allowed[vcolors[u], vcolors[v]] for (u, v) in pairs]

    seen = Set{Vector{Int}}()
    vals = zeros(Int, m)
    function rec(pos::Int)
        if pos > m
            ne = count(>(0), vals)
            ne in edges_range || return nothing
            if connected && n >= 2
                adj = [Int[] for _ in 1:n]
                for i in 1:m
                    vals[i] > 0 || continue
                    u, v = pairs[i]
                    push!(adj[u], v)
                    push!(adj[v], u)
                end
                vis = falses(n)
                vis[1] = true
                q = Int[1]
                h = 1
                while h <= length(q)
                    u = q[h]
                    h += 1
                    for w in adj[u]
                        if !vis[w]
                            vis[w] = true
                            push!(q, w)
                        end
                    end
                end
                length(q) == n || return nothing
            end
            best = Int[]
            has_best = false
            for ep in eperms, cp in cperms
                cand = [vals[ep[i]] == 0 ? 0 : cp[vals[ep[i]]] for i in 1:m]
                if !has_best || cand < best
                    best = cand
                    has_best = true
                end
            end
            push!(seen, best)
            return nothing
        end
        hi = pair_allowed[pos] ? C : 0
        for c in 0:hi
            vals[pos] = c
            rec(pos + 1)
        end
        return nothing
    end
    rec(1)
    return length(seen)
end

function brute_digraphs_canonical(
    n::Int;
    vcolors::Vector{Int}=ones(Int, n),
    orientation::OrientationMode=AllDigraphs,
    connected::Bool=false,
)::Vector{ColoredDiGraph}
    pairs = [(u, v) for u in 1:n for v in (u + 1):n]
    m = length(pairs)
    choices = if orientation == AllDigraphs
        (0, 1, 2, 3) # 0=none, 1=u->v, 2=v->u, 3=both
    elseif orientation == Oriented
        (0, 1, 2)
    else
        (1, 2)
    end
    seen = Set{ColoredDiGraph}()
    ws = CanonicalizationWorkspace()
    state = zeros(Int, m)
    function rec(pos::Int)
        if pos > m
            edges = Tuple{Int,Int}[]
            for i in 1:m
                u, v = pairs[i]
                s = state[i]
                (s == 1 || s == 3) && push!(edges, (u, v))
                (s == 2 || s == 3) && push!(edges, (v, u))
            end
            g = ColoredDiGraph(vcolors, edges)
            if connected && !GraphCombinations.weakly_connected(g)
                return nothing
            end
            push!(seen, canonical_form(g, canonicalize!(ws, g)))
            return nothing
        end
        for s in choices
            state[pos] = s
            rec(pos + 1)
        end
        return nothing
    end
    rec(1)
    return sort!(collect(seen))
end

@testset "SimpleDiGraphs OEIS counts and canonicality" begin
    # OEIS A000273: unlabeled simple digraphs on n = 0..5 vertices.
    expected_all = [1, 1, 3, 16, 218, 9608]
    for (idx, expected) in enumerate(expected_all)
        n = idx - 1
        p = SimpleDiGraphs(n; orientation=AllDigraphs, connectivity=AnyConnectivity)
        graphs = generate_graphs(p)
        @test length(graphs) == expected
        @test allunique(graphs)
        if n <= 4
            @test all(g -> g == canonical_form(g), graphs)
            @test allunique(canonical_hash128.(graphs))
        end
        cnt = DiGraphCounter(0)
        foreach_graph(cnt, p)
        @test cnt.n == expected
    end

    # OEIS A003085: weakly connected simple digraphs on n = 1..4 vertices.
    expected_all_conn = [1, 2, 13, 199]
    for (n, expected) in enumerate(expected_all_conn)
        p = SimpleDiGraphs(n; orientation=AllDigraphs, connectivity=Connected)
        graphs = generate_graphs(p)
        @test length(graphs) == expected
        @test allunique(graphs)
        @test allunique(canonical_hash128.(graphs))
        @test all(g -> g == canonical_form(g), graphs)
        @test all(GraphCombinations.weakly_connected, graphs)
    end

    # OEIS A001174: oriented graphs on n = 0..5 vertices.
    expected_oriented = [1, 1, 2, 7, 42, 582]
    for (idx, expected) in enumerate(expected_oriented)
        n = idx - 1
        p = SimpleDiGraphs(n; orientation=Oriented, connectivity=AnyConnectivity)
        graphs = generate_graphs(p)
        @test length(graphs) == expected
        @test allunique(graphs)
        @test allunique(canonical_hash128.(graphs))
        @test all(g -> g == canonical_form(g), graphs)
        # Verify no antiparallel 2-cycles.
        @test all(graphs) do g
            eset = Set((e.src, e.dst) for e in edge_entries(g))
            all((v, u) ∉ eset for (u, v) in eset)
        end
    end

    # OEIS A001175: weakly connected oriented graphs on n = 1..5 vertices.
    expected_oriented_conn = [1, 1, 5, 34, 535]
    for (n, expected) in enumerate(expected_oriented_conn)
        p = SimpleDiGraphs(n; orientation=Oriented, connectivity=Connected)
        graphs = generate_graphs(p)
        @test length(graphs) == expected
        @test allunique(graphs)
        @test allunique(canonical_hash128.(graphs))
        @test all(GraphCombinations.weakly_connected, graphs)
    end

    # OEIS A000568: tournaments on n = 0..8 vertices.
    expected_tourn = [1, 1, 1, 2, 4, 12, 56, 456, 6880]
    for (idx, expected) in enumerate(expected_tourn)
        n = idx - 1
        p = SimpleDiGraphs(n; orientation=Tournament)
        graphs = generate_graphs(p)
        @test length(graphs) == expected
        @test allunique(graphs)
        if n <= 7
            @test allunique(canonical_hash128.(graphs))
            @test all(g -> g == canonical_form(g), graphs)
            @test all(g -> num_edges(g) == div(n * max(0, n - 1), 2), graphs)
        end
        cnt = DiGraphCounter(0)
        foreach_graph(cnt, p)
        @test cnt.n == expected
    end
end

@testset "EdgeColoredGraphs OEIS counts and color symmetry" begin
    # 2-edge-colorings of K_n (fixed palette) == OEIS A000088 (n = 0..7).
    expected_kn_fixed = [1, 1, 2, 4, 11, 34, 156, 1044]
    for (idx, expected) in enumerate(expected_kn_fixed)
        n = idx - 1
        p = EdgeColoredGraphs(
            n,
            2;
            edges=div(n * max(0, n - 1), 2),
            connectivity=AnyConnectivity,
            color_symmetry=false,
        )
        graphs = generate_graphs(p)
        @test length(graphs) == expected
        @test allunique(graphs)
        if n <= 6
            @test allunique(canonical_hash128.(graphs))
            @test all(g -> g == canonical_form(g), graphs)
        end
        cnt = EdgeColoredCounter(0)
        foreach_graph(cnt, p)
        @test cnt.n == expected
    end

    # 2-edge-colorings of K_n up to color swap == (A000088(n) + A000171(n)) / 2 (n = 1..6).
    expected_kn_sym = [1, 1, 2, 6, 18, 78]
    for (n, expected) in enumerate(expected_kn_sym)
        p = EdgeColoredGraphs(
            n,
            2;
            edges=div(n * max(0, n - 1), 2),
            connectivity=AnyConnectivity,
            color_symmetry=true,
        )
        graphs = generate_graphs(p)
        @test length(graphs) == expected
        @test allunique(graphs)
        @test all(is_first_appearance_colors, graphs)
        # Verify no two emitted graphs are equivalent under swapping colors 1 <-> 2.
        all_orbit_hashes = Set{UInt128}()
        for g in graphs
            h1 = canonical_hash128(g)
            swapped = ColoredGraph(
                vertex_colors(g), [(e.src, e.dst, 3 - e.color) for e in edge_entries(g)]
            )
            h2 = canonical_hash128(swapped)
            @test !(h1 in all_orbit_hashes)
            @test !(h2 in all_orbit_hashes)
            push!(all_orbit_hashes, h1)
            push!(all_orbit_hashes, h2)
        end
    end
end

@testset "Brute-force cross-checks for EdgeColoredGraphs and SimpleDiGraphs" begin
    # 3-color EdgeColoredGraphs on n = 4 (K_4, Connected, AnyConnectivity, both color_symmetry modes).
    for cs in (false, true)
        got_k4 = generate_graphs(
            EdgeColoredGraphs(
                4, 3; edges=6, connectivity=AnyConnectivity, color_symmetry=cs
            ),
        )
        ref_k4 = brute_edge_colored_count(
            4, 3; edges_range=6:6, connected=false, color_sym=cs
        )
        @test length(got_k4) == ref_k4
        if cs
            @test all(is_first_appearance_colors, got_k4)
        else
            @test allunique(canonical_hash128.(got_k4))
            @test all(g -> g == canonical_form(g), got_k4)
        end

        for conn in (Connected, AnyConnectivity)
            got_all = generate_graphs(
                EdgeColoredGraphs(4, 3; connectivity=conn, color_symmetry=cs)
            )
            ref_all = brute_edge_colored_count(
                4, 3; connected=(conn == Connected), color_sym=cs
            )
            @test length(got_all) == ref_all
            if cs
                @test all(is_first_appearance_colors, got_all)
            else
                @test allunique(canonical_hash128.(got_all))
                @test all(g -> g == canonical_form(g), got_all)
            end
        end
    end

    # Vertex-colored EdgeColoredGraphs (with and without allowed matrix and unsorted colors).
    allowed_bip = Bool[false true; true false]
    for cs in (false, true)
        got_vc = generate_graphs(
            EdgeColoredGraphs(
                4, 2; colors=[2, 1, 2, 1], connectivity=AnyConnectivity, color_symmetry=cs
            ),
        )
        ref_vc = brute_edge_colored_count(
            4, 2; vcolors=[1, 1, 2, 2], connected=false, color_sym=cs
        )
        @test length(got_vc) == ref_vc

        got_bip = generate_graphs(
            EdgeColoredGraphs(
                4,
                2;
                colors=[1, 1, 2, 2],
                allowed=allowed_bip,
                connectivity=Connected,
                color_symmetry=cs,
            ),
        )
        ref_bip = brute_edge_colored_count(
            4, 2; vcolors=[1, 1, 2, 2], allowed=allowed_bip, connected=true, color_sym=cs
        )
        @test length(got_bip) == ref_bip
    end

    # Vertex-colored SimpleDiGraphs across AllDigraphs, Oriented, and Tournament.
    for orient in (AllDigraphs, Oriented, Tournament)
        for conn in (Connected, AnyConnectivity)
            p_vc = SimpleDiGraphs(
                4; colors=[2, 1, 2, 1], orientation=orient, connectivity=conn
            )
            got_vc = generate_graphs(p_vc)
            ref_vc = brute_digraphs_canonical(
                4; vcolors=[1, 1, 2, 2], orientation=orient, connected=(conn == Connected)
            )
            @test got_vc == ref_vc
        end
    end
end

@testset "Degree and edge bounds for SimpleDiGraphs and EdgeColoredGraphs" begin
    # Cross-check SimpleDiGraphs degree and edge filters against filtering full generation.
    for orient in (AllDigraphs, Oriented)
        full4 = generate_graphs(
            SimpleDiGraphs(4; orientation=orient, connectivity=AnyConnectivity)
        )
        filtered_deg = filter(full4) do g
            4 <= num_edges(g) <= 6 || return false
            od, id = digraph_degrees(g)
            return all(d -> 1 <= d <= 2, od) && all(d -> 1 <= d <= 2, id)
        end
        direct_deg = generate_graphs(
            SimpleDiGraphs(
                4;
                orientation=orient,
                edges=4:6,
                min_out_degree=1,
                max_out_degree=2,
                min_in_degree=1,
                max_in_degree=2,
                connectivity=AnyConnectivity,
            ),
        )
        @test direct_deg == filtered_deg
    end

    # Regular and bounded-degree tournaments on n = 5 and n = 6.
    t5_all = generate_graphs(SimpleDiGraphs(5; orientation=Tournament))
    t5_reg = generate_graphs(
        SimpleDiGraphs(
            5;
            orientation=Tournament,
            min_out_degree=2,
            max_out_degree=2,
            min_in_degree=2,
            max_in_degree=2,
        ),
    )
    @test length(t5_reg) == 1
    @test t5_reg == filter(t5_all) do g
        od, id = digraph_degrees(g)
        all(==(2), od) && all(==(2), id)
    end

    t6_all = generate_graphs(SimpleDiGraphs(6; orientation=Tournament))
    t6_filt = generate_graphs(
        SimpleDiGraphs(
            6;
            orientation=Tournament,
            min_out_degree=1,
            max_out_degree=3,
            min_in_degree=2,
            max_in_degree=4,
        ),
    )
    @test t6_filt == filter(t6_all) do g
        od, id = digraph_degrees(g)
        all(d -> 1 <= d <= 3, od) && all(d -> 2 <= d <= 4, id)
    end
    # Impossible tournament edge count returns empty.
    @test isempty(generate_graphs(SimpleDiGraphs(4; orientation=Tournament, edges=5)))
    # Impossible tournament degree bounds return empty.
    @test isempty(
        generate_graphs(
            SimpleDiGraphs(4; orientation=Tournament, min_out_degree=2, max_out_degree=2)
        ),
    )

    # EdgeColoredGraphs degree and edge bounds.
    ec4_all = generate_graphs(EdgeColoredGraphs(4, 2; connectivity=Connected))
    ec4_filt = generate_graphs(
        EdgeColoredGraphs(
            4, 2; edges=4:5, min_degree=2, max_degree=3, connectivity=Connected
        ),
    )
    @test ec4_filt == filter(ec4_all) do g
        4 <= num_edges(g) <= 5 || return false
        degs = zeros(Int, 4)
        for e in edge_entries(g)
            degs[e.src] += e.multiplicity
            degs[e.dst] += e.multiplicity
        end
        return all(d -> 2 <= d <= 3, degs)
    end
end

@testset "Deterministic threads=true and disjoint shards" begin
    ec_problems = (
        EdgeColoredGraphs(4, 2; connectivity=Connected, color_symmetry=false),
        EdgeColoredGraphs(4, 2; connectivity=Connected, color_symmetry=true),
        EdgeColoredGraphs(
            5, 2; edges=10, connectivity=AnyConnectivity, color_symmetry=false
        ),
        EdgeColoredGraphs(
            5, 2; edges=10, connectivity=AnyConnectivity, color_symmetry=true
        ),
    )
    for p in ec_problems
        serial = generate_graphs(p; threads=false)
        threaded = generate_graphs(p; threads=true)
        @test threaded == serial

        lk = ReentrantLock()
        streamed = ColoredGraph[]
        foreach_graph(p; threads=true) do g
            lock(lk) do
                push!(streamed, g)
            end
        end
        @test sort!(streamed) == serial

        for modulus in (1, 3, 7)
            combined = ColoredGraph[]
            cnt = EdgeColoredCounter(0)
            for res in 0:(modulus - 1)
                part = generate_graphs(p; shard=(Int32(res), Int32(modulus)))
                part_t = generate_graphs(p; threads=true, shard=(res, modulus))
                @test part_t == part
                append!(combined, part)
                foreach_graph(cnt, p; shard=(res, modulus))
            end
            @test length(combined) == length(serial)
            @test cnt.n == length(serial)
            @test sort!(combined) == serial
        end
    end

    dg_problems = (
        SimpleDiGraphs(4; orientation=AllDigraphs, connectivity=Connected),
        SimpleDiGraphs(4; orientation=Oriented, connectivity=AnyConnectivity),
        SimpleDiGraphs(5; orientation=Oriented, connectivity=Connected),
        SimpleDiGraphs(6; orientation=Tournament),
        SimpleDiGraphs(7; orientation=Tournament),
        SimpleDiGraphs(5; colors=[1, 1, 2, 2, 2], orientation=Tournament),
    )
    for p in dg_problems
        serial = generate_graphs(p; threads=false)
        threaded = generate_graphs(p; threads=true)
        @test threaded == serial

        lk = ReentrantLock()
        streamed = ColoredDiGraph[]
        foreach_graph(p; threads=true) do g
            lock(lk) do
                push!(streamed, g)
            end
        end
        @test sort!(streamed) == serial

        for modulus in (1, 3, 7)
            combined = ColoredDiGraph[]
            cnt = DiGraphCounter(0)
            for res in 0:(modulus - 1)
                part = generate_graphs(p; shard=(Int32(res), Int32(modulus)))
                part_t = generate_graphs(p; threads=true, shard=(res, modulus))
                @test part_t == part
                append!(combined, part)
                foreach_graph(cnt, p; shard=(res, modulus))
            end
            @test length(combined) == length(serial)
            @test cnt.n == length(serial)
            @test sort!(combined) == serial
        end
    end
end

@testset "Small n, n > 64 fallback, accessors, and validation" begin
    # Small n = 0, 1
    @test length(generate_graphs(EdgeColoredGraphs(0, 2))) == 1
    @test length(generate_graphs(EdgeColoredGraphs(1, 2))) == 1
    @test length(generate_graphs(EdgeColoredGraphs(1, 2; edges=1))) == 0
    @test length(generate_graphs(SimpleDiGraphs(0; orientation=AllDigraphs))) == 1
    @test length(generate_graphs(SimpleDiGraphs(1; orientation=Oriented))) == 1
    @test length(
        generate_graphs(SimpleDiGraphs(1; orientation=AllDigraphs, min_out_degree=1))
    ) == 0
    @test length(
        generate_graphs(SimpleDiGraphs(1; orientation=Tournament, min_in_degree=1))
    ) == 0

    # n == 0 degree-bound consistency with SimpleGraphs(0; min_degree=1, max_degree=2) -> 0
    @test isempty(generate_graphs(EdgeColoredGraphs(0, 2; min_degree=1, max_degree=2)))
    @test length(generate_graphs(EdgeColoredGraphs(0, 2; min_degree=0, max_degree=2))) == 1
    for orient in (AllDigraphs, Oriented, Tournament)
        @test isempty(
            generate_graphs(
                SimpleDiGraphs(0; orientation=orient, min_out_degree=1, max_out_degree=2)
            ),
        )
        @test isempty(
            generate_graphs(
                SimpleDiGraphs(0; orientation=orient, min_in_degree=1, max_in_degree=2)
            ),
        )
        @test length(
            generate_graphs(
                SimpleDiGraphs(
                    0;
                    orientation=orient,
                    min_out_degree=0,
                    max_out_degree=2,
                    min_in_degree=0,
                    max_in_degree=2,
                ),
            ),
        ) == 1
    end

    # O(1) handshaking feasibility pruning on large n
    @test isempty(
        generate_graphs(
            SimpleDiGraphs(
                50;
                orientation=AllDigraphs,
                min_out_degree=3,
                max_out_degree=3,
                min_in_degree=4,
                max_in_degree=4,
            ),
        ),
    )
    @test isempty(
        generate_graphs(
            SimpleDiGraphs(
                50;
                orientation=Oriented,
                min_out_degree=3,
                max_out_degree=3,
                min_in_degree=4,
                max_in_degree=4,
            ),
        ),
    )
    @test isempty(
        generate_graphs(SimpleDiGraphs(50; orientation=Tournament, min_out_degree=30))
    )

    # Large num_colors OOM regression (both color_symmetry=true and color_symmetry=false)
    @test length(
        generate_graphs(
            EdgeColoredGraphs(
                3, 10^9; edges=1, connectivity=AnyConnectivity, color_symmetry=true
            ),
        ),
    ) == 1
    @test length(
        generate_graphs(
            EdgeColoredGraphs(3, 10^9; edges=2, connectivity=Connected, color_symmetry=true)
        ),
    ) == 2
    stop_exc = ErrorException("stop_after_3")
    for (e_cnt, conn) in ((1, AnyConnectivity), (2, Connected))
        seen_large = ColoredGraph[]
        try
            foreach_graph(
                EdgeColoredGraphs(
                    3, 10^9; edges=e_cnt, connectivity=conn, color_symmetry=false
                ),
            ) do g
                push!(seen_large, g)
                length(seen_large) >= 3 && throw(stop_exc)
            end
        catch err
            err === stop_exc || rethrow()
        end
        @test length(seen_large) == 3
        @test allunique(seen_large)
    end

    # n > 64 fallback paths
    ec66 = generate_graphs(
        EdgeColoredGraphs(66, 2; edges=0:1, connectivity=AnyConnectivity)
    )
    # 0 edges: 1; 1 edge with color 1 or 2: 2 -> total 3.
    @test length(ec66) == 3
    @test allunique(ec66)
    @test all(g -> g == canonical_form(g), ec66)

    ec66_sym = generate_graphs(
        EdgeColoredGraphs(
            66, 2; edges=0:1, connectivity=AnyConnectivity, color_symmetry=true
        ),
    )
    # 0 edges: 1; 1 edge (color 1 only): 1 -> total 2.
    @test length(ec66_sym) == 2

    dg66_all = generate_graphs(
        SimpleDiGraphs(66; edges=0:2, orientation=AllDigraphs, connectivity=AnyConnectivity)
    )
    # 0 arcs: 1; 1 arc: 1; 2 arcs: 2-cycle (1) + 2 disjoint arcs (1) + 3 orientations of P_3 (out-star, in-star, path = 3) -> total 7.
    @test length(dg66_all) == 7
    @test allunique(dg66_all)
    @test all(g -> g == canonical_form(g), dg66_all)

    dg66_ori = generate_graphs(
        SimpleDiGraphs(66; edges=0:2, orientation=Oriented, connectivity=AnyConnectivity)
    )
    # Same minus the 2-cycle -> total 6.
    @test length(dg66_ori) == 6
    @test allunique(dg66_ori)

    # n > 64 Tournament infeasible degree bound prunes cleanly.
    @test isempty(
        generate_graphs(SimpleDiGraphs(66; orientation=Tournament, min_out_degree=65))
    )

    # Accessors
    p_ec = EdgeColoredGraphs(3, 2; colors=[1, 2, 1])
    @test vertex_colors(p_ec) == [1, 2, 1]
    @test allowed_pairs(p_ec) == trues(2, 2)
    p_dg = SimpleDiGraphs(3; colors=[1, 2, 1])
    @test vertex_colors(p_dg) == [1, 2, 1]

    # Argument validation
    @test_throws ArgumentError EdgeColoredGraphs(-1, 2)
    @test_throws ArgumentError EdgeColoredGraphs(3, 0)
    @test_throws ArgumentError EdgeColoredGraphs(3, 2; colors=[1, 1])
    @test_throws ArgumentError EdgeColoredGraphs(3, 2; colors=[1, 3, 3])
    @test_throws ArgumentError EdgeColoredGraphs(
        2, 2; colors=[1, 2], allowed=Bool[1 0; 1 1]
    )
    @test_throws ArgumentError EdgeColoredGraphs(3, 2; edges=-1)
    @test_throws ArgumentError EdgeColoredGraphs(3, 2; min_degree=-1)
    @test_throws ArgumentError EdgeColoredGraphs(3, 2; max_degree=-1)
    @test_throws ArgumentError generate_graphs(EdgeColoredGraphs(3, 2); shard=(0, 0))
    @test_throws ArgumentError generate_graphs(EdgeColoredGraphs(3, 2); shard=(-1, 2))
    @test_throws ArgumentError generate_graphs(EdgeColoredGraphs(3, 2); shard=(2, 2))

    @test_throws ArgumentError SimpleDiGraphs(-1)
    @test_throws ArgumentError SimpleDiGraphs(3; colors=[1, 1])
    @test_throws ArgumentError SimpleDiGraphs(3; colors=[1, 3, 3])
    @test_throws ArgumentError SimpleDiGraphs(3; edges=-1)
    @test_throws ArgumentError SimpleDiGraphs(3; min_out_degree=-1)
    @test_throws ArgumentError SimpleDiGraphs(3; max_out_degree=-1)
    @test_throws ArgumentError SimpleDiGraphs(3; min_in_degree=-1)
    @test_throws ArgumentError SimpleDiGraphs(3; max_in_degree=-1)
    @test_throws ArgumentError generate_graphs(SimpleDiGraphs(3); shard=(0, 0))
    @test_throws ArgumentError foreach_graph(_ -> nothing, SimpleDiGraphs(3); shard=(3, 3))
end

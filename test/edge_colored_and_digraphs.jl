using Test
using GraphCombinations

function edge_colored_bruteforce(
    n::Int,
    num_edge_colors::Int;
    colors::Vector{Int}=ones(Int, n),
    allowed::Union{AllPairs,Matrix{Bool}}=AllPairs(),
    edges::UnitRange{Int}=0:div(n * (n - 1), 2),
    edge_color_symmetry::Bool=false,
)::Int
    pairs = Tuple{Int,Int}[
        (u, v) for u in 1:n for
        v in (u + 1):n if allowed isa AllPairs || allowed[colors[u], colors[v]]
    ]
    m = length(pairs)
    color_perms = Vector{Vector{Int}}()
    if edge_color_symmetry
        function gen_cp!(cur::Vector{Int}, used::BitVector, d::Int)
            d > num_edge_colors && (push!(color_perms, copy(cur)); return nothing)
            for c in 1:num_edge_colors
                used[c] && continue
                cur[d] = c
                used[c] = true
                gen_cp!(cur, used, d + 1)
                used[c] = false
            end
        end
        gen_cp!(zeros(Int, num_edge_colors), falses(num_edge_colors), 1)
    else
        push!(color_perms, collect(1:num_edge_colors))
    end

    seen = Set{ColoredGraph}()
    vals = zeros(Int, m)
    function visit(idx::Int, ne::Int)
        if idx > m
            ne in edges || return nothing
            best = nothing
            for cp in color_perms
                es = Tuple{Int,Int,Int}[
                    (pairs[i][1], pairs[i][2], cp[vals[i]]) for i in 1:m if vals[i] > 0
                ]
                cg = canonical_form(ColoredGraph(copy(colors), es))
                if best === nothing || cg < best
                    best = cg
                end
            end
            push!(seen, best)
            return nothing
        end
        for c in 0:num_edge_colors
            vals[idx] = c
            visit(idx + 1, ne + (c > 0 ? 1 : 0))
        end
    end
    visit(1, 0)
    return length(seen)
end

@testset "SimpleDiGraphs, OrientedGraphs, and Tournaments OEIS counts" begin
    # A000273 (all digraphs) & A003085 (weakly connected digraphs)
    for (n, exp_all, exp_conn) in ((1, 1, 1), (2, 3, 2), (3, 16, 13), (4, 218, 199))
        gs_all = generate_graphs(SimpleDiGraphs(n; connectivity=AnyConnectivity))
        gs_conn = generate_graphs(SimpleDiGraphs(n; connectivity=Connected))
        @test length(gs_all) == exp_all && allunique(gs_all)
        @test all(g -> g == canonical_form(g), gs_all)
        @test length(gs_conn) == exp_conn && allunique(gs_conn)
    end
    # A001174 (all oriented graphs) & A001175 (weakly connected oriented)
    for (n, exp_all, exp_conn) in
        ((1, 1, 1), (2, 2, 1), (3, 7, 5), (4, 42, 34), (5, 582, 535))
        gs_all = generate_graphs(OrientedGraphs(n; connectivity=AnyConnectivity))
        gs_conn = generate_graphs(OrientedGraphs(n; connectivity=Connected))
        @test length(gs_all) == exp_all && allunique(gs_all)
        @test all(g -> g == canonical_form(g), gs_all)
        @test length(gs_conn) == exp_conn && allunique(gs_conn)
    end
    # A000568 (tournaments): 1, 1, 2, 4, 12, 56, 456
    for (n, exp_t) in ((1, 1), (2, 1), (3, 2), (4, 4), (5, 12), (6, 56), (7, 456))
        gs = generate_graphs(Tournaments(n))
        @test length(gs) == exp_t && allunique(gs)
        @test all(g -> g == canonical_form(g), gs)
        @test all(g -> num_edges(g) == div(n * (n - 1), 2), gs)
    end
    # Regular tournaments (A096368): n=3 -> 1, n=5 -> 1, n=7 -> 3
    for (n, exp_reg) in ((3, 1), (5, 1), (7, 3))
        d = div(n - 1, 2)
        @test length(generate_graphs(Tournaments(n; min_out_degree=d, max_out_degree=d))) ==
            exp_reg
    end
end

@testset "EdgeColoredGraphs OEIS counts and color symmetry" begin
    # Complete-graph k-edge-colorings (A000088 for 2-color K_n; A007869 colorblind 2-color K_n)
    for (n, k, exp_fixed, exp_sym) in (
        (3, 2, 4, 2),
        (4, 2, 11, 6),
        (5, 2, 34, 18),
        (6, 2, 156, 78),
        (4, 3, 66, 15),
        (5, 3, 792, 142),
    )
        e = div(n * (n - 1), 2)
        gs_f = generate_graphs(
            EdgeColoredGraphs(n, k; edges=e, connectivity=AnyConnectivity)
        )
        @test length(gs_f) == exp_fixed && allunique(gs_f)
        @test all(g -> g == canonical_form(g), gs_f)

        gs_s = generate_graphs(
            EdgeColoredGraphs(
                n, k; edges=e, connectivity=AnyConnectivity, edge_color_symmetry=true
            ),
        )
        @test length(gs_s) == exp_sym && allunique(gs_s)
    end
    @test length(
        generate_graphs(EdgeColoredGraphs(7, 2; edges=21, connectivity=AnyConnectivity))
    ) == 1044

    # Brute-force cross-checks with vertex colors, allowed matrices, and color symmetry.
    bip = Bool[0 1; 1 0]
    for (p, ref) in (
        (
            EdgeColoredGraphs(
                4, 2; colors=[1, 1, 2, 2], edges=2:4, connectivity=AnyConnectivity
            ),
            edge_colored_bruteforce(4, 2; colors=[1, 1, 2, 2], edges=2:4),
        ),
        (
            EdgeColoredGraphs(
                4,
                2;
                colors=[1, 1, 2, 2],
                edges=2:4,
                connectivity=AnyConnectivity,
                edge_color_symmetry=true,
            ),
            edge_colored_bruteforce(
                4, 2; colors=[1, 1, 2, 2], edges=2:4, edge_color_symmetry=true
            ),
        ),
        (
            EdgeColoredGraphs(
                4,
                3;
                colors=[1, 1, 2, 2],
                allowed=bip,
                edges=0:4,
                connectivity=AnyConnectivity,
                edge_color_symmetry=true,
            ),
            edge_colored_bruteforce(
                4, 3; colors=[1, 1, 2, 2], allowed=bip, edges=0:4, edge_color_symmetry=true
            ),
        ),
    )
        gs = generate_graphs(p)
        @test length(gs) == ref && allunique(gs)
    end
end

@testset "Degree/edge bounds, threading, and disjoint shards" begin
    # Directed degree & edge bounds cross-checked against post-filtering.
    all_di4 = generate_graphs(SimpleDiGraphs(4; connectivity=AnyConnectivity))
    deg_filter(gs; e_lo=0, e_hi=100, o_lo=0, o_hi=100, i_lo=0, i_hi=100) = filter(gs) do g
        n = num_vertices(g)
        od, id = zeros(Int, n), zeros(Int, n)
        for e in edge_entries(g)
            od[e.src] += 1
            id[e.dst] += 1
        end
        return (e_lo <= num_edges(g) <= e_hi) &&
               all(d -> o_lo <= d <= o_hi, od) &&
               all(d -> i_lo <= d <= i_hi, id)
    end
    @test generate_graphs(
        SimpleDiGraphs(
            4;
            edges=4:6,
            min_out_degree=1,
            max_out_degree=2,
            min_in_degree=1,
            max_in_degree=2,
            connectivity=AnyConnectivity,
        ),
    ) == deg_filter(all_di4; e_lo=4, e_hi=6, o_lo=1, o_hi=2, i_lo=1, i_hi=2)

    # Threading determinism, foreach_graph, and disjoint shards across all problem families.
    for p in (
        EdgeColoredGraphs(4, 2; edges=3:5, connectivity=AnyConnectivity),
        EdgeColoredGraphs(
            4, 2; edges=3:5, connectivity=AnyConnectivity, edge_color_symmetry=true
        ),
        SimpleDiGraphs(4; edges=3:4, connectivity=Connected),
        OrientedGraphs(4; connectivity=AnyConnectivity),
        Tournaments(6),
    )
        serial = generate_graphs(p)
        @test generate_graphs(p; threads=true) == serial
        lk = ReentrantLock()
        streamed = empty(serial)
        foreach_graph(p; threads=true) do g
            lock(lk) do
                push!(streamed, g)
            end
        end
        @test sort!(streamed) == serial
        for m in (1, 3, 5)
            parts = [generate_graphs(p; shard=(Int32(r), Int32(m))) for r in 0:(m - 1)]
            for r in 0:(m - 1)
                @test generate_graphs(p; threads=true, shard=(r, m)) == parts[r + 1]
            end
            combined = reduce(vcat, parts)
            @test length(combined) == length(serial) && sort!(combined) == serial
        end
    end
end

@testset "Small n, n > 64 fallback, accessors, and validation" begin
    # Small n = 0, 1 and n == 0 degree-bound consistency.
    @test length(generate_graphs(EdgeColoredGraphs(0, 2))) == 1
    @test length(generate_graphs(EdgeColoredGraphs(1, 2))) == 1
    @test isempty(generate_graphs(EdgeColoredGraphs(1, 2; edges=1)))
    @test isempty(generate_graphs(EdgeColoredGraphs(0, 2; min_degree=1, max_degree=2)))
    for ctor in (SimpleDiGraphs, OrientedGraphs, Tournaments)
        @test length(generate_graphs(ctor(0))) == 1
        @test length(generate_graphs(ctor(1))) == 1
        @test isempty(generate_graphs(ctor(0; min_out_degree=1, max_out_degree=2)))
        @test isempty(generate_graphs(ctor(0; min_in_degree=1, max_in_degree=2)))
        @test isempty(generate_graphs(ctor(1; min_out_degree=1)))
    end

    # O(1) handshaking infeasibility on large n.
    @test isempty(
        generate_graphs(
            SimpleDiGraphs(
                50; min_out_degree=3, max_out_degree=3, min_in_degree=4, max_in_degree=4
            ),
        ),
    )
    @test isempty(generate_graphs(Tournaments(50; min_out_degree=30)))
    @test isempty(generate_graphs(Tournaments(66; min_out_degree=65)))

    # Large num_edge_colors OOM guard (both colorblind and fixed-palette).
    @test length(
        generate_graphs(
            EdgeColoredGraphs(
                3, 10^9; edges=2, connectivity=Connected, edge_color_symmetry=true
            ),
        ),
    ) == 2
    stop_exc = ErrorException("stop")
    seen_big = ColoredGraph[]
    try
        foreach_graph(EdgeColoredGraphs(3, 10^9; edges=2, connectivity=Connected)) do g
            push!(seen_big, g)
            length(seen_big) >= 3 && throw(stop_exc)
        end
    catch err
        err === stop_exc || rethrow()
    end
    @test length(seen_big) == 3 && allunique(seen_big)

    # n > 64 fallback paths.
    ec66 = generate_graphs(
        EdgeColoredGraphs(66, 2; edges=0:1, connectivity=AnyConnectivity)
    )
    @test length(ec66) == 3 && all(g -> g == canonical_form(g), ec66)
    @test length(
        generate_graphs(
            EdgeColoredGraphs(
                66, 2; edges=0:1, connectivity=AnyConnectivity, edge_color_symmetry=true
            ),
        ),
    ) == 2
    dg66 = generate_graphs(SimpleDiGraphs(66; edges=0:2, connectivity=AnyConnectivity))
    @test length(dg66) == 7 && all(g -> g == canonical_form(g), dg66)
    @test length(
        generate_graphs(OrientedGraphs(66; edges=0:2, connectivity=AnyConnectivity))
    ) == 6

    # Accessors and argument validation.
    p_ec = EdgeColoredGraphs(3, 2; colors=[1, 2, 1])
    @test vertex_colors(p_ec) == [1, 2, 1] && allowed_pairs(p_ec) == trues(2, 2)
    @test vertex_colors(SimpleDiGraphs(3; colors=[1, 2, 1])) == [1, 2, 1]
    @test vertex_colors(OrientedGraphs(3; colors=[1, 2, 1])) == [1, 2, 1]
    @test vertex_colors(Tournaments(3; colors=[1, 2, 1])) == [1, 2, 1]

    for thunk in (
        () -> EdgeColoredGraphs(-1, 2),
        () -> EdgeColoredGraphs(3, 0),
        () -> EdgeColoredGraphs(3, 2; colors=[1, 3, 3]),
        () -> EdgeColoredGraphs(2, 2; colors=[1, 2], allowed=Bool[1 0; 1 1]),
        () -> EdgeColoredGraphs(3, 2; edges=-1),
        () -> EdgeColoredGraphs(3, 2; min_degree=-1),
        () -> SimpleDiGraphs(-1),
        () -> SimpleDiGraphs(3; colors=[1, 3, 3]),
        () -> SimpleDiGraphs(3; edges=-1),
        () -> SimpleDiGraphs(3; min_out_degree=-1),
        () -> SimpleDiGraphs(3; max_in_degree=-1),
        () -> generate_graphs(EdgeColoredGraphs(3, 2); shard=(0, 0)),
        () -> generate_graphs(SimpleDiGraphs(3); shard=(3, 3)),
    )
        @test_throws ArgumentError thunk()
    end
end

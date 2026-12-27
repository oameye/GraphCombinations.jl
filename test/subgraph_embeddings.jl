using Test
using Random: MersenneTwister
using GraphCombinations

# Exact brute-force injective homomorphism oracle for cross-checking count_embeddings.
function _brute_force_embeddings(
    pattern::GraphCombinations.ColoredMultigraph{D},
    host::GraphCombinations.ColoredMultigraph{D};
    induced::Bool,
)::BigInt where {D}
    k = num_vertices(pattern)
    n = num_vertices(host)
    k == 0 && return BigInt(1)
    k > n && return BigInt(0)

    all_colors = sort!(unique!(vcat(copy(pattern.edge_colors), copy(host.edge_colors))))

    mapping = zeros(Int, k)
    used = falses(n)
    inj_count = BigInt(0)

    function check_pair(u::Int, v::Int, hu::Int, hv::Int)::Bool
        for col in all_colors
            pm = multiplicity(pattern, u, v, col)
            hm = multiplicity(host, hu, hv, col)
            if induced
                hm == pm || return false
            else
                hm >= pm || return false
            end
        end
        return true
    end

    function dfs(u::Int)
        if u > k
            inj_count += 1
            return nothing
        end
        ucol = vertex_color(pattern, u)
        for h in 1:n
            used[h] && continue
            vertex_color(host, h) == ucol || continue
            check_pair(u, u, h, h) || continue
            ok = true
            for prev in 1:(u - 1)
                hp = mapping[prev]
                if !check_pair(prev, u, hp, h)
                    ok = false
                    break
                end
                if D && !check_pair(u, prev, h, hp)
                    ok = false
                    break
                end
            end
            ok || continue
            used[h] = true
            mapping[u] = h
            dfs(u + 1)
            used[h] = false
        end
        return nothing
    end

    dfs(1)
    aut_order = group_order(automorphism_group(pattern))
    q, r = divrem(inj_count, aut_order)
    @assert iszero(r) "Brute-force count $inj_count not divisible by |Aut| = $aut_order"
    return q
end

function _emb_hypercube(d::Int)::ColoredGraph
    n = 1 << d
    edges = Pair{Int,Int}[]
    for mask in 0:(n - 1)
        for bit in 0:(d - 1)
            nbr = mask ⊻ (1 << bit)
            nbr > mask && push!(edges, (mask + 1) => (nbr + 1))
        end
    end
    return ColoredGraph(n, edges)
end

function _emb_petersen()::ColoredGraph
    edges = Pair{Int,Int}[
        1 => 2,
        2 => 3,
        3 => 4,
        4 => 5,
        5 => 1,
        6 => 8,
        8 => 10,
        10 => 7,
        7 => 9,
        9 => 6,
        1 => 6,
        2 => 7,
        3 => 8,
        4 => 9,
        5 => 10,
    ]
    return ColoredGraph(10, edges)
end

function _emb_complete_bipartite(a::Int, b::Int)::ColoredGraph
    return ColoredGraph(a + b, [u => (a + v) for u in 1:a for v in 1:b])
end

function _emb_random_graph(
    rng::MersenneTwister,
    n::Int;
    directed::Bool=false,
    p_edge::Float64=0.45,
    num_vcolors::Int=1,
    num_ecolors::Int=1,
    max_mult::Int=1,
    allow_loops::Bool=false,
)
    vcols = [rand(rng, 1:num_vcolors) for _ in 1:n]
    edges = NTuple{3,Int}[]
    for u in 1:n
        v_start = directed ? 1 : u
        for v in v_start:n
            (u == v && !allow_loops) && continue
            if rand(rng) < p_edge
                mult = rand(rng, 1:max_mult)
                for _ in 1:mult
                    push!(edges, (u, v, rand(rng, 1:num_ecolors)))
                end
            end
        end
    end
    return directed ? ColoredDiGraph(vcols, edges) : ColoredGraph(vcols, edges)
end

@testset "Exact count_embeddings vs brute-force oracle" begin
    # Undirected simple graphs (connected and disconnected patterns).
    simple_hosts = [
        ColoredGraph(5, [1 => 2, 2 => 3, 3 => 4, 4 => 5, 5 => 1, 1 => 3]),
        ColoredGraph(
            6, [1 => 2, 2 => 3, 3 => 4, 4 => 1, 1 => 5, 2 => 5, 3 => 6, 4 => 6, 5 => 6]
        ),
        ColoredGraph(6, [i => j for i in 1:6 for j in (i + 1):6]),
    ]
    simple_patterns = [
        ColoredGraph(0, Pair{Int,Int}[]),
        ColoredGraph(1, Pair{Int,Int}[]),
        ColoredGraph(2, Pair{Int,Int}[]),
        ColoredGraph(2, [1 => 2]),
        ColoredGraph(3, Pair{Int,Int}[]),
        ColoredGraph(3, [1 => 2]),
        ColoredGraph(3, [1 => 2, 2 => 3]),
        ColoredGraph(3, [1 => 2, 2 => 3, 3 => 1]),
        ColoredGraph(4, [1 => 2, 2 => 3, 3 => 4, 4 => 1]),
        ColoredGraph(4, [1 => 2, 1 => 3, 1 => 4]),
        ColoredGraph(4, [1 => 2, 3 => 4]),
        ColoredGraph(5, [1 => 2, 2 => 3, 3 => 1, 4 => 5]),
    ]
    for host in simple_hosts, pat in simple_patterns, induced in (true, false)
        @test count_embeddings(pat, host; induced=induced) ==
            _brute_force_embeddings(pat, host; induced=induced)
    end

    # Vertex-colored undirected graphs.
    vc_host = ColoredGraph(
        [1, 2, 1, 2, 1], [1 => 2, 2 => 3, 3 => 4, 4 => 5, 5 => 1, 1 => 4]
    )
    vc_pats = [
        ColoredGraph([1], Pair{Int,Int}[]),
        ColoredGraph([2], Pair{Int,Int}[]),
        ColoredGraph([3], Pair{Int,Int}[]),
        ColoredGraph([1, 2], [1 => 2]),
        ColoredGraph([1, 1], [1 => 2]),
        ColoredGraph([1, 2, 1], [1 => 2, 2 => 3]),
        ColoredGraph([1, 2, 1, 2], [1 => 2, 2 => 3, 3 => 4, 4 => 1]),
    ]
    for pat in vc_pats, induced in (true, false)
        @test count_embeddings(pat, vc_host; induced=induced) ==
            _brute_force_embeddings(pat, vc_host; induced=induced)
    end

    # Edge-colored undirected graphs.
    ec_host = ColoredGraph(
        [1, 1, 1, 1, 1, 1],
        [(1, 2, 1), (2, 3, 2), (3, 4, 3), (4, 5, 1), (5, 6, 2), (6, 1, 3), (1, 4, 2)],
    )
    ec_pats = [
        ColoredGraph(2, [(1, 2, 1)]),
        ColoredGraph(2, [(1, 2, 2)]),
        ColoredGraph(3, [(1, 2, 1), (2, 3, 2)]),
        ColoredGraph(4, [(1, 2, 1), (2, 3, 2), (3, 4, 3)]),
        ColoredGraph(4, [(1, 2, 1), (2, 3, 2), (3, 4, 3), (4, 1, 2)]),
    ]
    for pat in ec_pats, induced in (true, false)
        @test count_embeddings(pat, ec_host; induced=induced) ==
            _brute_force_embeddings(pat, ec_host; induced=induced)
    end

    # Multigraphs and self-loops (undirected).
    mg_host = ColoredGraph(
        [1, 1, 2, 1],
        [
            (1, 2, 1),
            (1, 2, 1),
            (1, 2, 2),
            (2, 3, 1),
            (3, 4, 1),
            (3, 4, 1),
            (1, 4, 1),
            (1, 1, 1),
            (1, 1, 1),
            (4, 4, 1),
        ],
    )
    mg_pats = [
        ColoredGraph([1], [(1, 1, 1)]),
        ColoredGraph([1], [(1, 1, 1), (1, 1, 1)]),
        ColoredGraph([1, 1], [(1, 2, 1)]),
        ColoredGraph([1, 1], [(1, 2, 1), (1, 2, 1)]),
        ColoredGraph([1, 1], [(1, 2, 1), (1, 2, 2), (1, 1, 1)]),
        ColoredGraph([1, 2, 1], [(1, 2, 1), (2, 3, 1), (3, 3, 1)]),
    ]
    for pat in mg_pats, induced in (true, false)
        @test count_embeddings(pat, mg_host; induced=induced) ==
            _brute_force_embeddings(pat, mg_host; induced=induced)
    end

    # Directed graphs: simple, vertex-colored, edge-colored, multigraphs, loops.
    dg_host = ColoredDiGraph(
        [1, 1, 2, 1, 2],
        [
            (1, 2, 1),
            (2, 1, 1),
            (2, 3, 1),
            (3, 4, 2),
            (4, 1, 1),
            (1, 5, 1),
            (5, 4, 2),
            (4, 4, 1),
            (2, 3, 1),
        ],
    )
    dg_pats = [
        ColoredDiGraph(0, Pair{Int,Int}[]),
        ColoredDiGraph([1], [(1, 1, 1)]),
        ColoredDiGraph([1, 1], [(1, 2, 1)]),
        ColoredDiGraph([1, 1], [(1, 2, 1), (2, 1, 1)]),
        ColoredDiGraph([1, 2], [(1, 2, 1)]),
        ColoredDiGraph([1, 2], [(1, 2, 1), (1, 2, 1)]),
        ColoredDiGraph([1, 2, 1], [(1, 2, 1), (2, 3, 2)]),
        ColoredDiGraph([1, 1, 2], [(1, 2, 1), (2, 3, 1), (1, 3, 1)]),
        ColoredDiGraph([1, 2, 1], [(1, 2, 1), (2, 3, 2), (3, 3, 1)]),
    ]
    for pat in dg_pats, induced in (true, false)
        @test count_embeddings(pat, dg_host; induced=induced) ==
            _brute_force_embeddings(pat, dg_host; induced=induced)
    end
end

@testset "High-symmetry patterns (BSGS symmetry-breaking)" begin
    k4 = ColoredGraph(4, [i => j for i in 1:4 for j in (i + 1):4])
    k6 = ColoredGraph(6, [i => j for i in 1:6 for j in (i + 1):6])
    c4 = ColoredGraph(4, [1 => 2, 2 => 3, 3 => 4, 4 => 1])
    c5 = ColoredGraph(5, [1 => 2, 2 => 3, 3 => 4, 4 => 5, 5 => 1])
    k23 = _emb_complete_bipartite(2, 3)
    k33 = _emb_complete_bipartite(3, 3)
    q3 = _emb_hypercube(3)
    q4 = _emb_hypercube(4)
    petersen = _emb_petersen()

    # Exact group orders confirm non-trivial BSGS chains.
    @test group_order(automorphism_group(k4)) == 24
    @test group_order(automorphism_group(c4)) == 8
    @test group_order(automorphism_group(k23)) == 12
    @test group_order(automorphism_group(q3)) == 48
    @test group_order(automorphism_group(petersen)) == 120

    # Every graph embeds into itself exactly once (both induced and non-induced).
    for g in (k4, c4, k23, q3, petersen)
        @test count_embeddings(g, g; induced=true) == 1
        @test count_embeddings(g, g; induced=false) == 1
    end

    # Known exact combinatorial counts.
    @test count_embeddings(k4, k6; induced=true) == binomial(6, 4)
    @test count_embeddings(k4, k6; induced=false) == binomial(6, 4)
    @test count_embeddings(c4, k6; induced=true) == 0
    @test count_embeddings(c4, k6; induced=false) == binomial(6, 4) * 3
    @test count_embeddings(c4, q3; induced=true) == 6
    @test count_embeddings(c4, q3; induced=false) == 6
    @test count_embeddings(q3, q4; induced=true) == 8
    @test count_embeddings(q3, q4; induced=false) == 8
    @test count_embeddings(k23, k33; induced=true) == 6
    @test count_embeddings(k23, k33; induced=false) == 6
    @test count_embeddings(c4, k33; induced=true) == 9
    @test count_embeddings(c4, k33; induced=false) == 9
    @test count_embeddings(c5, petersen; induced=true) == 12
    @test count_embeddings(c5, petersen; induced=false) == 12
    @test count_embeddings(c4, petersen; induced=false) == 0

    # Disjoint union of Petersen with an extra K_4: Petersen embeds once.
    pet_plus_k4_edges = vcat(
        [(e.src, e.dst) for e in edge_entries(petersen)],
        [(10 + i, 10 + j) for i in 1:4 for j in (i + 1):4],
    )
    pet_plus_k4 = ColoredGraph(14, pet_plus_k4_edges)
    @test count_embeddings(petersen, pet_plus_k4; induced=true) == 1
    @test count_embeddings(petersen, pet_plus_k4; induced=false) == 1
    @test count_embeddings(k4, pet_plus_k4; induced=true) == 1
    @test count_embeddings(k4, pet_plus_k4; induced=false) == 1
end

@testset "Random-host cross-check vs brute-force oracle" begin
    rng = MersenneTwister(20260417)

    # Undirected simple random hosts and patterns.
    for _ in 1:15
        host = _emb_random_graph(rng, 7; directed=false, p_edge=0.5)
        pat = _emb_random_graph(rng, rand(rng, 2:4); directed=false, p_edge=0.5)
        for induced in (true, false)
            @test count_embeddings(pat, host; induced=induced) ==
                _brute_force_embeddings(pat, host; induced=induced)
        end
    end

    # Undirected vertex- and edge-colored multigraphs with loops.
    for _ in 1:12
        host = _emb_random_graph(
            rng,
            6;
            directed=false,
            p_edge=0.5,
            num_vcolors=2,
            num_ecolors=2,
            max_mult=2,
            allow_loops=true,
        )
        pat = _emb_random_graph(
            rng,
            rand(rng, 2:3);
            directed=false,
            p_edge=0.5,
            num_vcolors=2,
            num_ecolors=2,
            max_mult=2,
            allow_loops=true,
        )
        for induced in (true, false)
            @test count_embeddings(pat, host; induced=induced) ==
                _brute_force_embeddings(pat, host; induced=induced)
        end
    end

    # Directed simple and colored multigraphs.
    for _ in 1:12
        host = _emb_random_graph(
            rng,
            6;
            directed=true,
            p_edge=0.35,
            num_vcolors=2,
            num_ecolors=2,
            max_mult=2,
            allow_loops=true,
        )
        pat = _emb_random_graph(
            rng,
            rand(rng, 2:3);
            directed=true,
            p_edge=0.4,
            num_vcolors=2,
            num_ecolors=2,
            max_mult=2,
            allow_loops=true,
        )
        for induced in (true, false)
            @test count_embeddings(pat, host; induced=induced) ==
                _brute_force_embeddings(pat, host; induced=induced)
        end
    end
end

@testset "Edge cases and large-host kernels (UInt128 and general CSR)" begin
    empty_g = ColoredGraph(0, Pair{Int,Int}[])
    k2 = ColoredGraph(2, [1 => 2])
    k3 = ColoredGraph(3, [1 => 2, 2 => 3, 3 => 1])

    # Empty pattern, pattern larger than host, more edges than host, uniform edge color mismatch.
    @test count_embeddings(empty_g, empty_g; induced=true) == 1
    @test count_embeddings(empty_g, k3; induced=true) == 1
    @test count_embeddings(empty_g, k3; induced=false) == 1
    @test count_embeddings(k3, k2; induced=true) == 0
    @test count_embeddings(k3, k2; induced=false) == 0
    @test count_embeddings(k3, ColoredGraph(3, [1 => 2]); induced=false) == 0
    @test count_embeddings(
        ColoredGraph(2, [(1, 2, 2)]), ColoredGraph(3, [(1, 2, 1), (2, 3, 1)]); induced=true
    ) == 0
    @test count_embeddings(
        ColoredGraph(2, [(1, 2, 2)]), ColoredGraph(3, [(1, 2, 1), (2, 3, 1)]); induced=false
    ) == 0

    # UInt128 bitset (n=70) and general CSR (n=135) paths.
    c70 = ColoredGraph(70, [i => mod1(i + 1, 70) for i in 1:70])
    c135 = ColoredGraph(135, [i => mod1(i + 1, 135) for i in 1:135])
    p3 = ColoredGraph(3, [1 => 2, 2 => 3])
    p4 = ColoredGraph(4, [1 => 2, 2 => 3, 3 => 4])
    @test count_embeddings(p3, c70; induced=true) == 70
    @test count_embeddings(p3, c70; induced=false) == 70
    @test count_embeddings(p4, c70; induced=true) == 70
    @test count_embeddings(p3, c135; induced=true) == 135
    @test count_embeddings(p3, c135; induced=false) == 135
    @test count_embeddings(p4, c135; induced=true) == 135

    dc70 = ColoredDiGraph(70, [i => mod1(i + 1, 70) for i in 1:70])
    dc135 = ColoredDiGraph(135, [i => mod1(i + 1, 135) for i in 1:135])
    dp3 = ColoredDiGraph(3, [1 => 2, 2 => 3])
    @test count_embeddings(dp3, dc70; induced=true) == 70
    @test count_embeddings(dp3, dc135; induced=false) == 135
end

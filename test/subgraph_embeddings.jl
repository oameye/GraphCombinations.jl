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

function _emb_pair_profile(
    g::GraphCombinations.ColoredMultigraph{D}, u::Int, v::Int
)::Dict{Int,Int} where {D}
    prof = Dict{Int,Int}()
    for e in edge_entries(g)
        if (e.src == u && e.dst == v) || (!D && e.src == v && e.dst == u)
            prof[e.color] = get(prof, e.color, 0) + e.multiplicity
        end
    end
    return prof
end

function _k_injections(n::Int, k::Int)::Vector{Vector{Int}}
    k == 0 && return [Int[]]
    out = Vector{Int}[]
    cur = Vector{Int}(undef, k)
    used = falses(n)
    function rec(step::Int)
        if step > k
            push!(out, copy(cur))
            return nothing
        end
        for h in 1:n
            used[h] && continue
            used[h] = true
            cur[step] = h
            rec(step + 1)
            used[h] = false
        end
        return nothing
    end
    rec(1)
    return out
end

function _verify_embedding_mapping(
    pat::GraphCombinations.ColoredMultigraph{D},
    host::GraphCombinations.ColoredMultigraph{D},
    phi::Vector{Int};
    induced::Bool=true,
    vertex_relation=nothing,
    edge_relation=nothing,
)::Bool where {D}
    k = num_vertices(pat)
    length(phi) == k || return false
    length(unique(phi)) == k || return false
    all(h -> 1 <= h <= num_vertices(host), phi) || return false
    for u in 1:k
        if isnothing(vertex_relation)
            vertex_color(pat, u) == vertex_color(host, phi[u]) || return false
        else
            vertex_relation(u, phi[u]) || return false
        end
    end
    for u in 1:k, v in (D ? (1:k) : (u:k))
        if isnothing(edge_relation)
            pe = _emb_pair_profile(pat, u, v)
            he = _emb_pair_profile(host, phi[u], phi[v])
            if induced
                pe == he || return false
            else
                for (c, m) in pe
                    get(he, c, 0) >= m || return false
                end
            end
        else
            p_has = !isempty(_emb_pair_profile(pat, u, v))
            h_has = !isempty(_emb_pair_profile(host, phi[u], phi[v]))
            if p_has
                (h_has && edge_relation(u, v, phi[u], phi[v])) || return false
            elseif induced && h_has
                return false
            end
        end
    end
    return true
end

function _brute_force_predicate_embeddings(
    pat::GraphCombinations.ColoredMultigraph{D},
    host::GraphCombinations.ColoredMultigraph{D};
    induced::Bool=true,
    vertex_relation=nothing,
    edge_relation=nothing,
    mandatory=(),
    forbidden=(),
)::Vector{Vector{Int}} where {D}
    k = num_vertices(pat)
    n = num_vertices(host)
    k > n && return Vector{Int}[]
    mand = Dict{Int,Int}(Int(u) => Int(h) for (u, h) in mandatory)
    forb = Set{Tuple{Int,Int}}((Int(u), Int(h)) for (u, h) in forbidden)
    matches = Vector{Int}[]
    for perm in _k_injections(n, k)
        ok = true
        for (u, h) in mand
            if perm[u] != h
                ok = false
                break
            end
        end
        ok || continue
        for (u, h) in forb
            if perm[u] == h
                ok = false
                break
            end
        end
        ok || continue
        if _verify_embedding_mapping(
            pat, host, perm; induced, vertex_relation, edge_relation
        )
            push!(matches, copy(perm))
        end
    end
    return matches
end

@testset "has_embedding, find_embedding, foreach_embedding, and labeled counting" begin
    tri = ColoredGraph(3, [1 => 2, 2 => 3, 3 => 1])
    c4 = ColoredGraph(4, [1 => 2, 2 => 3, 3 => 4, 4 => 1])
    k4 = ColoredGraph(4, [i => j for i in 1:4 for j in (i + 1):4])
    p3 = ColoredGraph(3, [1 => 2, 2 => 3])

    @test has_embedding(tri, k4; induced=true)
    @test !has_embedding(tri, c4; induced=true)
    @test !has_embedding(tri, c4; induced=false)
    @test !has_embedding(p3, k4; induced=true)
    @test has_embedding(p3, k4; induced=false)

    ok, phi = find_embedding(tri, k4; induced=true)
    @test ok && _verify_embedding_mapping(tri, k4, phi; induced=true)
    @test find_embedding(tri, c4; induced=true) == (false, Int[])

    # Empty pattern and 1-vertex pattern edge cases.
    empty_g = ColoredGraph(0, Pair{Int,Int}[])
    @test has_embedding(empty_g, k4)
    @test find_embedding(empty_g, k4) == (true, Int[])
    @test count_embeddings(empty_g, k4; max_matches=0) == 0
    seen_empty = Vector{Int}[]
    foreach_embedding(m -> push!(seen_empty, copy(m)), empty_g, k4)
    @test seen_empty == [Int[]]

    v1 = ColoredGraph([2], Pair{Int,Int}[])
    h_vc = ColoredGraph([1, 2, 2, 1], [1 => 2, 2 => 3, 3 => 4])
    @test has_embedding(v1, h_vc)
    ok1, phi1 = find_embedding(v1, h_vc; mandatory=[1 => 3])
    @test ok1 && phi1 == [3]
    @test !has_embedding(v1, h_vc; mandatory=[1 => 1])
    @test count_embeddings(v1, h_vc; labeled=true, forbidden=[1 => 2]) == 1

    # Unlabeled vs labeled streaming and exact |Aut(pattern)| factor.
    unlabeled = Vector{Int}[]
    foreach_embedding(m -> push!(unlabeled, copy(m)), tri, k4; induced=true)
    @test length(unlabeled) == 4
    @test all(m -> _verify_embedding_mapping(tri, k4, m; induced=true), unlabeled)
    @test length(unique(sort.(unlabeled))) == 4

    labeled_all = Vector{Int}[]
    foreach_embedding(m -> push!(labeled_all, copy(m)), tri, k4; induced=true, labeled=true)
    @test length(labeled_all) == 24
    @test length(unique(labeled_all)) == 24
    @test count_embeddings(tri, k4; induced=true, labeled=true) == 24

    # max_matches cap on both bitset and general paths.
    capped = Vector{Int}[]
    foreach_embedding(
        m -> push!(capped, copy(m)), tri, k4; induced=true, labeled=true, max_matches=5
    )
    @test length(capped) == 5
    @test count_embeddings(tri, k4; induced=true, labeled=true, max_matches=7) == 7
    @test count_embeddings(tri, k4; induced=true, max_matches=0) == 0

    c135 = ColoredGraph(135, [i => mod1(i + 1, 135) for i in 1:135])
    @test has_embedding(p3, c135; induced=true)
    ok135, phi135 = find_embedding(p3, c135; induced=true)
    @test ok135 && _verify_embedding_mapping(p3, c135, phi135; induced=true)
    capped135 = Vector{Int}[]
    foreach_embedding(m -> push!(capped135, copy(m)), p3, c135; induced=true, max_matches=3)
    @test length(capped135) == 3
    @test all(m -> _verify_embedding_mapping(p3, c135, m; induced=true), capped135)
    @test count_embeddings(p3, c135; induced=true, max_matches=10) == 10
end

@testset "VF2 predicates (vertex_relation, edge_relation), pins, and timeout" begin
    # Non-transitive SMARTS-style vertex_relation on a colored molecular-like graph.
    host = ColoredGraph(
        [1, 2, 3, 1, 2, 3],
        [(1, 2, 1), (2, 3, 2), (3, 4, 1), (4, 5, 2), (5, 6, 1), (6, 1, 2), (2, 5, 1)],
    )
    pat = ColoredGraph([1, 1, 1], [1 => 2, 2 => 3])

    # Pattern vertex 1 matches host color 1 or 2; vertex 2 matches 2 or 3; vertex 3 matches 1 or 3.
    vrel = (u, h) -> begin
        hc = vertex_color(host, h)
        if u == 1
            (hc == 1 || hc == 2)
        elseif u == 2
            (hc == 2 || hc == 3)
        else
            (hc == 1 || hc == 3)
        end
    end
    # Custom edge_relation: pattern edge (1,2) requires host edge color 1; (2,3) allows color 1 or 2.
    erel = (u, v, hu, hv) -> begin
        prof = _emb_pair_profile(host, hu, hv)
        if minmax(u, v) == (1, 2)
            haskey(prof, 1)
        else
            haskey(prof, 1) || haskey(prof, 2)
        end
    end

    # Bitset path with custom vertex_relation (on uniform-edge-color simple host).
    simple_host = ColoredGraph(
        [1, 2, 3, 1, 2, 3], [1 => 2, 2 => 3, 3 => 4, 4 => 5, 5 => 6, 6 => 1, 2 => 5]
    )
    for induced in (true, false)
        expected_vr = _brute_force_predicate_embeddings(
            pat, simple_host; induced, vertex_relation=vrel
        )
        got_vr = Vector{Int}[]
        foreach_embedding(
            m -> push!(got_vr, copy(m)),
            pat,
            simple_host;
            induced,
            labeled=true,
            vertex_relation=vrel,
        )
        @test Set(got_vr) == Set(expected_vr)
        @test count_embeddings(
            pat, simple_host; induced, labeled=true, vertex_relation=vrel
        ) == length(expected_vr)
        @test has_embedding(pat, simple_host; induced, vertex_relation=vrel) ==
            !isempty(expected_vr)
        ok_vr, phi_vr = find_embedding(pat, simple_host; induced, vertex_relation=vrel)
        @test ok_vr == !isempty(expected_vr)
        ok_vr && @test phi_vr in expected_vr
    end

    # General CSR path with custom vertex_relation + edge_relation + mandatory + forbidden.
    mand = Dict(1 => 1)
    forb = [3 => 6]
    for induced in (true, false)
        expected = _brute_force_predicate_embeddings(
            pat,
            host;
            induced,
            vertex_relation=vrel,
            edge_relation=erel,
            mandatory=mand,
            forbidden=forb,
        )
        got = Vector{Int}[]
        foreach_embedding(
            m -> push!(got, copy(m)),
            pat,
            host;
            induced,
            labeled=true,
            vertex_relation=vrel,
            edge_relation=erel,
            mandatory=mand,
            forbidden=forb,
        )
        @test Set(got) == Set(expected)
        @test count_embeddings(
            pat,
            host;
            induced,
            labeled=true,
            vertex_relation=vrel,
            edge_relation=erel,
            mandatory=mand,
            forbidden=forb,
        ) == length(expected)
        ok_e, phi_e = find_embedding(
            pat,
            host;
            induced,
            vertex_relation=vrel,
            edge_relation=erel,
            mandatory=mand,
            forbidden=forb,
        )
        @test ok_e == !isempty(expected)
        ok_e && @test phi_e in expected
    end

    # Directed graph with custom edge_relation and self-loop.
    dhost = ColoredDiGraph(
        [1, 1, 2, 2], [(1, 1, 1), (1, 2, 1), (2, 3, 2), (3, 1, 1), (2, 4, 1), (4, 4, 2)]
    )
    dpat = ColoredDiGraph([1, 1], [(1, 1, 1), (1, 2, 1)])
    derel =
        (u, v, hu, hv) -> begin
            prof = _emb_pair_profile(dhost, hu, hv)
            u == v ? haskey(prof, 1) : (haskey(prof, 1) || haskey(prof, 2))
        end
    dvrel = (u, h) -> true
    for induced in (true, false)
        expected_d = _brute_force_predicate_embeddings(
            dpat, dhost; induced, vertex_relation=dvrel, edge_relation=derel
        )
        @test count_embeddings(
            dpat, dhost; induced, labeled=true, vertex_relation=dvrel, edge_relation=derel
        ) == length(expected_d)
    end

    # Conflicting / non-injective pins return no matches; out-of-bounds throw ArgumentError.
    @test !has_embedding(pat, simple_host; mandatory=[1 => 1, 1 => 2])
    @test !has_embedding(pat, simple_host; mandatory=[1 => 1, 2 => 1])
    @test !has_embedding(pat, simple_host; mandatory=[1 => 1], forbidden=[1 => 1])
    @test_throws ArgumentError has_embedding(pat, simple_host; mandatory=[4 => 1])
    @test_throws ArgumentError has_embedding(pat, simple_host; mandatory=[1 => 7])
    @test_throws ArgumentError has_embedding(pat, simple_host; forbidden=[0 => 1])
    @test_throws ArgumentError count_embeddings(pat, simple_host; vertex_relation=vrel)
    @test_throws ArgumentError foreach_embedding(
        _ -> nothing, pat, simple_host; mandatory=[1 => 1]
    )
    @test_throws ArgumentError count_embeddings(pat, simple_host; max_matches=-1)
    @test_throws ArgumentError has_embedding(pat, simple_host; timeout=0.0)
    @test_throws ArgumentError has_embedding(pat, simple_host; timeout=NaN)

    # Timeout with generous budget still finds exact matches; tiny budget returns cleanly.
    @test count_embeddings(pat, simple_host; induced=false, timeout=10.0) ==
        count_embeddings(pat, simple_host; induced=false)
    k12 = ColoredGraph(12, [i => j for i in 1:12 for j in (i + 1):12])
    c_timed = count_embeddings(
        ColoredGraph(10, [i => j for i in 1:10 for j in (i + 1):10]),
        k12;
        labeled=true,
        timeout=1e-9,
    )
    @test c_timed < factorial(big(12))
end

@testset "EmbeddingPattern and EmbeddingWorkspace" begin
    ws = EmbeddingWorkspace()

    # 1. Agreement across undirected, directed, loops, colors, induced/monomorphic, labeled/unlabeled.
    undir_hosts = [
        ColoredGraph(0, Pair{Int,Int}[]),
        ColoredGraph([1], Pair{Int,Int}[]),
        ColoredGraph([1], [1 => 1]),
        ColoredGraph(6, [1 => 2, 2 => 3, 3 => 4, 4 => 5, 5 => 6, 6 => 1, 2 => 5]),
        ColoredGraph([1, 2, 1, 2, 1], [1 => 2, 2 => 3, 3 => 4, 4 => 5, 5 => 1, 1 => 3]),
        ColoredGraph(
            [1, 1, 2, 2, 1], [(1, 2, 1), (2, 3, 2), (3, 4, 1), (4, 5, 2), (5, 1, 1)]
        ),
        ColoredGraph(4, [1 => 2, 1 => 2, 2 => 3, 3 => 4, 4 => 1]),
    ]
    undir_pats = [
        ColoredGraph(0, Pair{Int,Int}[]),
        ColoredGraph([1], Pair{Int,Int}[]),
        ColoredGraph([1], [1 => 1]),
        ColoredGraph(3, [1 => 2, 2 => 3]),
        ColoredGraph(4, [1 => 2, 2 => 3, 3 => 4, 4 => 1]),
        ColoredGraph(3, Pair{Int,Int}[]),
        ColoredGraph([1, 2, 1], [1 => 2, 2 => 3]),
        ColoredGraph([1, 1, 2], [(1, 2, 1), (2, 3, 2)]),
        ColoredGraph(2, [1 => 2, 1 => 2]),
    ]
    for p in undir_pats, induced in (true, false), labeled in (false, true)
        pat = EmbeddingPattern(p; induced, labeled)
        @test occursin("EmbeddingPattern(", sprint(show, pat))
        for h in undir_hosts
            expected_count = count_embeddings(p, h; induced, labeled)
            expected_has = expected_count > 0
            @test has_embedding(pat, h) == expected_has
            @test has_embedding!(ws, pat, h) == expected_has
            @test count_embeddings(pat, h) == expected_count
            @test count_embeddings!(ws, pat, h) == expected_count

            ok_alloc, phi_alloc = find_embedding(pat, h)
            @test ok_alloc == expected_has
            out = fill(-1, num_vertices(p))
            ok_mut = find_embedding!(out, ws, pat, h)
            @test ok_mut == expected_has
            if expected_has
                @test length(phi_alloc) == num_vertices(p)
                @test out == phi_alloc
            else
                @test all(==(-1), out)
            end

            streamed = Ref(0)
            foreach_embedding!(ws, _ -> (streamed[] += 1), pat, h)
            @test streamed[] == expected_count
        end
    end

    # 1b. Large-host kernels: UInt128 (n=70) and general CSR (n=135).
    for n_big in (70, 135)
        cycle_big = ColoredGraph(n_big, [i => mod1(i + 1, n_big) for i in 1:n_big])
        p3_pat = EmbeddingPattern(ColoredGraph(3, [1 => 2, 2 => 3]); induced=true)
        c4_pat = EmbeddingPattern(
            ColoredGraph(4, [1 => 2, 2 => 3, 3 => 4, 4 => 1]); induced=true
        )
        @test has_embedding!(ws, p3_pat, cycle_big)
        @test count_embeddings!(ws, p3_pat, cycle_big) == n_big
        @test !has_embedding!(ws, c4_pat, cycle_big)
        @test count_embeddings!(ws, c4_pat, cycle_big) == 0
    end

    # 2. Directed graphs (simple <= 64, 65..128, multi-edge-color, self-loops).
    dir_hosts = [
        ColoredDiGraph(5, [1 => 2, 2 => 3, 3 => 4, 4 => 5, 5 => 1, 1 => 3, 2 => 2]),
        ColoredDiGraph([1, 1, 2, 2], [(1, 2, 1), (2, 3, 2), (3, 4, 1), (4, 1, 2)]),
        ColoredDiGraph(70, [i => mod1(i + 1, 70) for i in 1:70]),
    ]
    dir_pats = [
        ColoredDiGraph(2, [1 => 2]),
        ColoredDiGraph(3, [1 => 2, 2 => 3]),
        ColoredDiGraph(2, [1 => 2, 2 => 2]),
        ColoredDiGraph([1, 2], [(1, 2, 2)]),
    ]
    for p in dir_pats, induced in (true, false), labeled in (false, true)
        pat = EmbeddingPattern(p; induced, labeled)
        for h in dir_hosts
            expected = count_embeddings(p, h; induced, labeled)
            @test has_embedding!(ws, pat, h) == (expected > 0)
            @test count_embeddings!(ws, pat, h) == expected
        end
    end

    # 3. Exhaustive check over all 1044 simple graphs on 7 vertices for K5, I5, P4.
    gs7 = generate_graphs(SimpleGraphs(7; connectivity=AnyConnectivity))
    k5 = ColoredGraph(5, [i => j for i in 1:5 for j in (i + 1):5])
    i5 = ColoredGraph(5, Pair{Int,Int}[])
    p4 = ColoredGraph(4, [1 => 2, 2 => 3, 3 => 4])
    for (p, expected_hits) in ((k5, 58), (i5, 58), (p4, 864))
        pat = EmbeddingPattern(p; induced=true)
        @test count(g -> has_embedding!(ws, pat, g), gs7) == expected_hits
    end

    # 4. Zero-allocation check on simple <= 128 hosts after warmup.
    pat_p4 = EmbeddingPattern(p4; induced=true)
    host_hit = gs7[findfirst(g -> has_embedding!(ws, pat_p4, g), gs7)]
    host_miss = gs7[findfirst(g -> !has_embedding!(ws, pat_p4, g), gs7)]
    out_buf = Vector{Int}(undef, 4)
    has_embedding!(ws, pat_p4, host_hit)
    has_embedding!(ws, pat_p4, host_miss)
    find_embedding!(out_buf, ws, pat_p4, host_hit)
    find_embedding!(out_buf, ws, pat_p4, host_miss)
    cb_hits = Ref(0)
    cb = let r = cb_hits
        _ -> (r[] += 1; nothing)
    end
    foreach_embedding!(ws, cb, pat_p4, host_hit)
    @test (@allocated has_embedding!(ws, pat_p4, host_hit)) == 0
    @test (@allocated has_embedding!(ws, pat_p4, host_miss)) == 0
    @test (@allocated find_embedding!(out_buf, ws, pat_p4, host_hit)) == 0
    @test (@allocated find_embedding!(out_buf, ws, pat_p4, host_miss)) == 0
    @test (@allocated foreach_embedding!(ws, cb, pat_p4, host_hit)) == 0

    # 5. Edge cases: max_matches=0, invalid max_matches, invalid timeout.
    @test count_embeddings!(ws, pat_p4, host_hit; max_matches=0) == 0
    @test_throws ArgumentError count_embeddings!(ws, pat_p4, host_hit; max_matches=-1)
    @test_throws ArgumentError has_embedding!(ws, pat_p4, host_hit; timeout=0.0)
    @test_throws ArgumentError has_embedding!(ws, pat_p4, host_hit; timeout=NaN)
end

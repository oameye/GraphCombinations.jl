using Test
using GraphCombinations
using Random: Random
using StrictModeTest: @test_allocated_zero

function _random_graph(rng, ::Type{G}, n, m, num_colors, num_edge_colors) where {G}
    colors = rand(rng, 1:num_colors, n)
    edges = [(rand(rng, 1:n), rand(rng, 1:n), rand(rng, 1:num_edge_colors)) for _ in 1:m]
    return G(colors, edges)
end

# Canonical form, group order and the witness are invariant under relabeling.
function _check_canonical(rng, g)
    c = canonicalize(g)
    form = canonical_form(g, c)
    @test form == canonical_form(g)
    @test issorted(vertex_colors(form))
    @test canonical_permutation(c)[canonical_rank(c, 1)] == 1
    for _ in 1:3
        p = Random.randperm(rng, num_vertices(g))
        h = relabel(g, p)
        ch = canonicalize(h)
        @test canonical_form(h, ch) == form
        @test group_order(ch) == group_order(c)
        q = isomorphism(g, h)
        @test q !== nothing && relabel(g, q) == h
        @test is_isomorphic(g, h)
    end
    return c
end

@testset "invariance on random graphs" begin
    rng = Random.Xoshiro(7)
    for G in (ColoredGraph, ColoredDiGraph),
        (n, m) in ((1, 0), (5, 6), (12, 20), (30, 45), (70, 90))

        for (num_colors, num_edge_colors) in ((1, 1), (3, 1), (2, 3))
            _check_canonical(rng, _random_graph(rng, G, n, m, num_colors, num_edge_colors))
        end
    end
end

@testset "known group orders" begin
    cycle(n) = ColoredGraph(n, [i => mod1(i + 1, n) for i in 1:n])
    @test group_order(canonicalize(cycle(6))) == 12
    @test group_order(
        canonicalize(ColoredDiGraph(6, [i => mod1(i + 1, 6) for i in 1:6]))
    ) == 6
    complete = ColoredGraph(6, [i => j for i in 1:6 for j in (i + 1):6])
    @test group_order(canonicalize(complete)) == 720
    @test group_order(Int, canonicalize(ColoredGraph([1, 1, 2, 2, 2], []))) == 12
    petersen = ColoredGraph(
        10,
        [
            1 => 2,
            2 => 3,
            3 => 4,
            4 => 5,
            5 => 1,
            1 => 6,
            2 => 7,
            3 => 8,
            4 => 9,
            5 => 10,
            6 => 8,
            8 => 10,
            10 => 7,
            7 => 9,
            9 => 6,
        ],
    )
    @test group_order(canonicalize(petersen)) == 120
    # Edge colors and multiplicities restrict the group.
    @test group_order(canonicalize(ColoredGraph(3, [(1, 2, 1), (2, 3, 2)]))) == 1
    @test group_order(canonicalize(ColoredGraph(3, [(1, 2, 2), (2, 3, 2)]))) == 2
    @test group_order(canonicalize(ColoredGraph(3, [1 => 2, 1 => 2, 2 => 3]))) == 1
    @test has_trivial_automorphisms(canonicalize(ColoredGraph(3, [1 => 2, 1 => 2, 2 => 3])))
    e = canonicalize(ColoredGraph(0, []))
    @test isempty(canonical_permutation(e)) && group_order(e) == 1
end

@testset "non-isomorphic graphs" begin
    c6 = ColoredGraph(6, [i => mod1(i + 1, 6) for i in 1:6])
    two_triangles = ColoredGraph(6, [1 => 2, 2 => 3, 3 => 1, 4 => 5, 5 => 6, 6 => 4])
    @test !is_isomorphic(c6, two_triangles)
    @test isomorphism(c6, two_triangles) === nothing
    @test canonical_form(c6) != canonical_form(two_triangles)
    # Swapping edge colors, or vertex colors, gives a different class.
    @test !is_isomorphic(
        ColoredGraph([1, 2, 1], [(1, 2, 1), (2, 3, 2)]),
        ColoredGraph([2, 1, 1], [(1, 2, 1), (2, 3, 2)]),
    )
    @test !is_isomorphic(ColoredDiGraph(2, [(1, 2, 1)]), ColoredDiGraph(2, [(1, 2, 2)]))
    @test !is_isomorphic(ColoredGraph(2, [1 => 1]), ColoredGraph(2, [1 => 2]))
end

@testset "builder agrees with the graph and does not allocate" begin
    rng = Random.Xoshiro(3)
    ws = CanonicalizationWorkspace()
    b = GraphBuilder{ColoredDiGraph}()
    for _ in 1:20
        g = _random_graph(rng, ColoredDiGraph, 9, 14, 2, 1)
        empty!(b)
        foreach(c -> push_vertex!(b, c), vertex_colors(g))
        foreach(e -> push!(b, e), expanded_edges(g))
        c = canonicalize!(ws, b)
        @test canonical_form(b, c) == canonical_form(g)
        @test group_order(c) == group_order(canonicalize(g))
    end
    colored = GraphBuilder{ColoredGraph}()
    foreach(_ -> push_vertex!(colored), 1:3)
    push!(colored, (1, 2, 1))
    push!(colored, (2, 3, 2))
    @test group_order(canonicalize(colored)) == 1
    canonicalize!(ws, b)
    @test_allocated_zero canonicalize!(ws, b)
end

@testset "group orders beyond Int" begin
    big(n) = factorial(BigInt(n))
    empty21 = ColoredGraph(21, [])
    @test group_order(canonicalize(empty21)) == big(21)
    @test_throws OverflowError group_order(Int, canonicalize(empty21))
    @test !has_trivial_automorphisms(canonicalize(empty21))
    matching = ColoredGraph(42, [2i - 1 => 2i for i in 1:21])
    @test group_order(canonicalize(matching)) == BigInt(2)^21 * big(21)
    complete = ColoredDiGraph(25, [i => j for i in 1:25 for j in 1:25 if i != j])
    @test group_order(canonicalize(complete)) == big(25)
    large = ColoredGraph(80, [])
    @test group_order(canonicalize(large)) == big(80)
    @test group_order(copy(canonicalize!(CanonicalizationWorkspace(), empty21))) == big(21)
    # The rerouted form is still canonical.
    rng = Random.Xoshiro(11)
    form = canonical_form(matching)
    for _ in 1:3
        @test canonical_form(relabel(matching, Random.randperm(rng, 42))) == form
    end
end

@testset "disconnected graphs go by components" begin
    triangle_pair = ColoredGraph(6, [1 => 2, 2 => 3, 3 => 1, 4 => 5, 5 => 6, 6 => 4])
    @test group_order(canonicalize(triangle_pair)) == 72
    mixed = ColoredGraph([2, 1, 1, 2, 1], [1 => 2, 4 => 5])
    form = canonical_form(mixed)
    @test vertex_colors(form) == [1, 1, 1, 2, 2]
    @test group_order(canonicalize(mixed)) == 2
    rng = Random.Xoshiro(5)
    for _ in 1:20
        g = _random_graph(rng, ColoredDiGraph, 15, 6, 2, 2)
        _check_canonical(rng, g)
    end
    # Many identical components and isolated vertices.
    stars = ColoredGraph(40, [(5k + 1) => (5k + j) for k in 0:7 for j in 2:5])
    @test group_order(canonicalize(stars)) == factorial(big(4))^8 * factorial(big(8))
    ws = CanonicalizationWorkspace()
    b = GraphBuilder{ColoredGraph}()
    foreach(c -> push_vertex!(b, c), [1, 2, 1, 2, 3])
    push!(b, 1 => 2)
    push!(b, 3 => 4)
    canonicalize!(ws, b)
    @test group_order(Int, canonicalize!(ws, b)) == 2
    @test_allocated_zero canonicalize!(ws, b)
end

function _compose_perm(a::Vector{Int}, b::Vector{Int})
    n = length(a)
    c = Vector{Int}(undef, n)
    @inbounds for i in 1:n
        c[i] = a[b[i]]
    end
    return c
end

function _inv_perm(p::Vector{Int})
    n = length(p)
    q = Vector{Int}(undef, n)
    @inbounds for i in 1:n
        q[p[i]] = i
    end
    return q
end

_is_identity_perm(p::Vector{Int}) = all(i -> p[i] == i, eachindex(p))

# Exact order of the permutation group generated by `gens` on `1:n` via Schreier-Sims.
function _schreier_sims_order(gens::Vector{Vector{Int}}, n::Int)::BigInt
    isempty(gens) && return BigInt(1)
    base = Int[]
    level_gens = Vector{Vector{Vector{Int}}}()
    trans = Vector{Dict{Int,Vector{Int}}}()
    inv_trans = Vector{Dict{Int,Vector{Int}}}()

    function sift(g::Vector{Int}, start_level::Int)
        cur = g
        for i in start_level:length(base)
            x = cur[base[i]]
            haskey(trans[i], x) || return (i, cur)
            cur = _compose_perm(inv_trans[i][x], cur)
        end
        _is_identity_perm(cur) && return (0, cur)
        pt = findfirst(j -> cur[j] != j, 1:n)
        push!(base, pt)
        push!(level_gens, Vector{Vector{Int}}())
        id = collect(1:n)
        push!(trans, Dict(pt => id))
        push!(inv_trans, Dict(pt => id))
        return (length(base), cur)
    end

    pending = Tuple{Int,Vector{Int}}[]
    for g in gens
        _is_identity_perm(g) && continue
        lvl, rem = sift(g, 1)
        lvl > 0 && push!(pending, (lvl, rem))
    end

    while !isempty(pending)
        lvl, g = popfirst!(pending)
        lvl2, rem = sift(g, lvl)
        lvl2 == 0 && continue
        lvl, g = lvl2, rem
        for j in 1:lvl
            push!(level_gens[j], g)
            old_points = collect(keys(trans[j]))
            queue = Int[]
            for x in old_points
                u = trans[j][x]
                y = g[x]
                if !haskey(trans[j], y)
                    uy = _compose_perm(g, u)
                    trans[j][y] = uy
                    inv_trans[j][y] = _inv_perm(uy)
                    push!(queue, y)
                else
                    sg = _compose_perm(inv_trans[j][y], _compose_perm(g, u))
                    if !_is_identity_perm(sg)
                        sl, sr = sift(sg, j + 1)
                        sl > 0 && push!(pending, (sl, sr))
                    end
                end
            end
            while !isempty(queue)
                x = popfirst!(queue)
                u = trans[j][x]
                for s in level_gens[j]
                    y = s[x]
                    if !haskey(trans[j], y)
                        uy = _compose_perm(s, u)
                        trans[j][y] = uy
                        inv_trans[j][y] = _inv_perm(uy)
                        push!(queue, y)
                    else
                        sg = _compose_perm(inv_trans[j][y], _compose_perm(s, u))
                        if !_is_identity_perm(sg)
                            sl, sr = sift(sg, j + 1)
                            sl > 0 && push!(pending, (sl, sr))
                        end
                    end
                end
            end
        end
    end

    order = BigInt(1)
    for t in trans
        order *= length(t)
    end
    return order
end

function _check_group(g)
    G = automorphism_group(g)
    n = num_vertices(g)
    @test group_order(G) == group_order(canonicalize(g))
    for p in generators(G)
        @test relabel(g, p) == g
    end
    @test _schreier_sims_order(generators(G), n) == group_order(G)
    # Orbits: the smallest vertex reachable through the generators.
    for v in 1:n
        reached = Set([v])
        frontier = [v]
        while !isempty(frontier)
            w = pop!(frontier)
            for p in generators(G)
                p[w] in reached || (push!(reached, p[w]); push!(frontier, p[w]))
            end
        end
        @test orbits(G)[v] == minimum(reached)
    end
    return G
end

@testset "automorphism groups" begin
    petersen = ColoredGraph(
        10,
        [
            1 => 2,
            2 => 3,
            3 => 4,
            4 => 5,
            5 => 1,
            1 => 6,
            2 => 7,
            3 => 8,
            4 => 9,
            5 => 10,
            6 => 8,
            8 => 10,
            10 => 7,
            7 => 9,
            9 => 6,
        ],
    )
    @test group_order(_check_group(petersen)) == 120
    cube = ColoredGraph(
        8, [i => j for i in 1:8 for j in 1:8 if i < j && count_ones((i - 1) ⊻ (j - 1)) == 1]
    )
    @test group_order(_check_group(cube)) == 48
    @test group_order(
        _check_group(ColoredGraph(6, [i => j for i in 1:6 for j in (i + 1):6]))
    ) == 720
    @test group_order(
        _check_group(ColoredDiGraph(6, [i => mod1(i + 1, 6) for i in 1:6]))
    ) == 6
    triangles = ColoredGraph(6, [1 => 2, 2 => 3, 3 => 1, 4 => 5, 5 => 6, 6 => 4])
    @test group_order(_check_group(triangles)) == 72
    @test orbits(_check_group(ColoredGraph([1, 2, 1], [1 => 2, 2 => 3]))) == [1, 2, 1]
    @test group_order(_check_group(ColoredGraph(3, [(1, 2, 1), (2, 3, 2)]))) == 1
    @test isempty(generators(automorphism_group(ColoredGraph(3, [(1, 2, 1), (2, 3, 2)]))))
    @test group_order(_check_group(ColoredGraph(4, [1 => 2, 1 => 2, 3 => 4, 3 => 4]))) == 8
    rng = Random.Xoshiro(13)
    for G in (ColoredGraph, ColoredDiGraph), _ in 1:15
        _check_group(_random_graph(rng, G, 10, 9, 2, 2))
    end
    # Beyond Int: the generators still give the exact order, orbits and are automorphisms.
    empty21 = _check_group(ColoredGraph(21, []))
    @test group_order(empty21) == factorial(big(21))
    @test all(==(1), orbits(empty21))
    E = automorphism_group(ColoredGraph(0, []))
    @test group_order(E) == 1 && isempty(orbits(E)) && isempty(generators(E))
end

@testset "automorphism generators on hard corpus and KC fixture" begin
    isdefined(@__MODULE__, :hard_corpus) || include("hard_corpus_fixtures.jl")
    for (_, graph, colors, _) in hard_corpus()
        n = graph.num_vertices
        edges = Pair{Int,Int}[]
        for s in 1:n, t in 1:n
            for _ in 1:graph.multiplicities[(s - 1) * n + t]
                push!(edges, s => t)
            end
        end
        _check_group(ColoredDiGraph(colors, edges))
    end
    # Larger >64-vertex graphs from the general-graph benchmark suite.
    rook9_v(a, b) = (a - 1) * 9 + b
    rook9 = ColoredGraph(
        81,
        [
            rook9_v(a, b) => rook9_v(c, d) for
            a in 1:9, b in 1:9, c in 1:9, d in 1:9 if (a == c && b < d) || (b == d && a < c)
        ],
    )
    paley73_res = Set(mod(x^2, 73) for x in 1:72)
    paley73 = ColoredGraph(
        73, [i => j for i in 1:73 for j in (i + 1):73 if mod(j - i, 73) in paley73_res]
    )
    hypercube7 = ColoredGraph(
        128,
        [(u + 1) => ((u ⊻ (1 << b)) + 1) for u in 0:127 for b in 0:6 if u < (u ⊻ (1 << b))],
    )
    cycle80 = ColoredGraph(80, [i => mod1(i + 1, 80) for i in 1:80])
    for g in (rook9, paley73, hypercube7, cycle80)
        _check_group(g)
    end
    for line in eachline(joinpath(@__DIR__, "fixtures", "kc_graphs.txt"))
        (isempty(line) || startswith(line, "#")) && continue
        vertex_field, color_field, edge_field = split(line, '|')
        colors = parse.(Int, split(color_field, ','))
        edges = Pair{Int,Int}[]
        for edge in split(edge_field)
            pair, mult = occursin('*', edge) ? split(edge, '*') : (edge, "1")
            s, t = parse.(Int, split(pair, '>'))
            for _ in 1:parse(Int, mult)
                push!(edges, s => t)
            end
        end
        _check_group(ColoredDiGraph(colors, edges))
    end
end

@testset "canonicalize! allocation-free above 64 vertices" begin
    ws = CanonicalizationWorkspace()
    g = ColoredGraph(80, [i => mod1(i + 1, 80) for i in 1:80])
    canonicalize!(ws, g)
    allocated = @allocated canonicalize!(ws, g)
    @test !iszero(Base.JLOptions().code_coverage) || allocated == 0
    @test group_order(Int, canonicalize!(ws, g)) == 160
end

@testset "O(n) tree and cycle canonicalization" begin
    rng = Random.MersenneTwister(277)
    for (g, expected_order) in (
        (ColoredGraph([1, 2, 1, 2, 1, 2], [i => mod1(i + 1, 6) for i in 1:6]), big(6)),
        (ColoredGraph([1, 2, 3, 1, 2, 3], [i => mod1(i + 1, 6) for i in 1:6]), big(2)),
        (ColoredDiGraph([1, 2, 1, 2, 1, 2], [i => mod1(i + 1, 6) for i in 1:6]), big(3)),
        (ColoredGraph([1, 1, 2, 2], [1 => 2, 2 => 3, 3 => 4]), big(1)),
        (ColoredGraph([2, 1, 1, 2], [1 => 2, 2 => 3, 3 => 4]), big(2)),
        (
            ColoredGraph(ones(Int, 255), [v => (2v + b) for v in 1:127 for b in 0:1]),
            big(2)^127,
        ),
    )
        c = canonicalize(g)
        @test group_order(c) == expected_order
        cf = canonical_form(g, c)
        @test issorted(vertex_colors(cf))
        gp = relabel(g, Random.randperm(rng, num_vertices(g)))
        cp = canonicalize(gp)
        @test group_order(cp) == expected_order
        @test canonical_form(gp, cp) == cf
    end
end

@testset "Packed512 dense canonicalization (257..512)" begin
    rng = Random.MersenneTwister(291)
    p = 313
    qr = Set(mod(x^2, p) for x in 1:(p - 1))
    paley = ColoredGraph(
        ones(Int, p), [i => j for i in 1:p for j in (i + 1):p if mod(j - i, p) in qr]
    )
    dir_edges = [i => j for i in 1:300 for j in 1:300 if i != j && rand(rng) < 0.06]
    dir_graph = ColoredDiGraph([mod1(i, 3) for i in 1:300], dir_edges)
    ws = CanonicalizationWorkspace()
    for (g, expected_order) in ((paley, big(48828)), (dir_graph, big(1)))
        c = copy(canonicalize!(ws, g))
        allocated = @allocated canonicalize!(ws, g)
        @test !iszero(Base.JLOptions().code_coverage) || allocated == 0
        @test group_order(c) == expected_order
        cf = canonical_form(g, c)
        gp = relabel(g, Random.randperm(rng, num_vertices(g)))
        cp = copy(canonicalize!(ws, gp))
        @test group_order(cp) == expected_order
        @test canonical_form(gp, cp) == cf
    end
end

@testset "Twin module quotienting (true/false twins, loops, directed)" begin
    rng = Random.MersenneTwister(292)
    # Wreath K_4 wr C_36 (n=144, 36 true-twin cliques of size 4).
    wreath_edges = Pair{Int,Int}[]
    for blk in 0:35
        off = blk * 4
        nxt = mod(blk + 1, 36) * 4
        for i in 1:4
            for j in (i + 1):4
                push!(wreath_edges, (off + i) => (off + j))
            end
            for j in 1:4
                push!(wreath_edges, (off + i) => (nxt + j))
            end
        end
    end
    wreath = ColoredGraph(ones(Int, 144), wreath_edges)
    # Complete bipartite K_{60,80} (n=140, two false-twin classes).
    bip = ColoredGraph(140, [i => (60 + j) for i in 1:60 for j in 1:80])
    # Directed graph (n=140) with mutual true twins (loops), one-way false twins, and cycle.
    de = Pair{Int,Int}[]
    dcols = [i <= 20 ? 1 : (i <= 40 ? 2 : 1) for i in 1:140]
    for i in 1:20
        push!(de, i => i)
        for j in 1:20
            i != j && push!(de, i => j)
        end
        for k in 21:40
            push!(de, i => k)
        end
    end
    for i in 21:40, k in 41:140
        push!(de, i => k)
    end
    for i in 41:139
        push!(de, i => (i + 1))
    end
    push!(de, 140 => 41)
    dir_twin = ColoredDiGraph(dcols, de)
    ws = CanonicalizationWorkspace()
    for (g, expected_order) in (
        (wreath, big(24)^36 * big(72)),
        (bip, factorial(big(60)) * factorial(big(80))),
        (dir_twin, factorial(big(20)) * factorial(big(20)) * big(100)),
    )
        c = copy(canonicalize!(ws, g))
        allocated = @allocated canonicalize!(ws, g)
        @test !iszero(Base.JLOptions().code_coverage) || allocated == 0
        @test group_order(c) == expected_order
        cf = canonical_form(g, c)
        @test issorted(vertex_colors(cf))
        gp = relabel(g, Random.randperm(rng, num_vertices(g)))
        cp = copy(canonicalize!(ws, gp))
        @test group_order(cp) == expected_order
        @test canonical_form(gp, cp) == cf
    end
end

@testset "Step-by-step trace abort on 1-WL-blind SRGs" begin
    rng = Random.MersenneTwister(293)
    # Broken Latin square L_12 (n=144, Packed256) and Bose STS-27 (n=117, Packed128).
    k = 12
    tbl = [mod(i + j, k) for i in 0:(k - 1), j in 0:(k - 1)]
    h = div(k, 2) + 1
    tbl[1, 1], tbl[1, h], tbl[h, 1], tbl[h, h] = tbl[1, h], tbl[1, 1], tbl[h, h], tbl[h, 1]
    lat_edges = Pair{Int,Int}[]
    for r1 in 1:k, c1 in 1:k
        u = (r1 - 1) * k + c1
        s1 = tbl[r1, c1]
        for r2 in r1:k, c2 in 1:k
            v = (r2 - 1) * k + c2
            v <= u && continue
            (r1 == r2 || c1 == c2 || s1 == tbl[r2, c2]) && push!(lat_edges, u => v)
        end
    end
    latin12 = ColoredGraph(ones(Int, k * k), lat_edges)
    m = 9
    vid(x, i) = i * m + x + 1
    qop(x, y) = mod((x + y) * 5, m)
    blocks = NTuple{3,Int}[]
    for x in 0:(m - 1)
        push!(blocks, (vid(x, 0), vid(x, 1), vid(x, 2)))
    end
    for i in 0:2
        ni = mod(i + 1, 3)
        for x in 0:(m - 1), y in (x + 1):(m - 1)
            push!(blocks, (vid(x, i), vid(y, i), vid(qop(x, y), ni)))
        end
    end
    nb = length(blocks)
    sts_edges = Pair{Int,Int}[]
    for a in 1:nb, b in (a + 1):nb
        blk_a, blk_b = blocks[a], blocks[b]
        if blk_a[1] == blk_b[1] ||
            blk_a[1] == blk_b[2] ||
            blk_a[1] == blk_b[3] ||
            blk_a[2] == blk_b[1] ||
            blk_a[2] == blk_b[2] ||
            blk_a[2] == blk_b[3] ||
            blk_a[3] == blk_b[1] ||
            blk_a[3] == blk_b[2] ||
            blk_a[3] == blk_b[3]
            push!(sts_edges, a => b)
        end
    end
    sts27 = ColoredGraph(ones(Int, nb), sts_edges)
    ws = CanonicalizationWorkspace()
    for (g, expected_order) in ((latin12, big(96)), (sts27, big(486)))
        c = copy(canonicalize!(ws, g))
        allocated = @allocated canonicalize!(ws, g)
        @test !iszero(Base.JLOptions().code_coverage) || allocated == 0
        @test group_order(c) == expected_order
        cf = canonical_form(g, c)
        for _ in 1:3
            gp = relabel(g, Random.randperm(rng, num_vertices(g)))
            cp = copy(canonicalize!(ws, gp))
            @test group_order(cp) == expected_order
            @test canonical_form(gp, cp) == cf
        end
    end
end

@testset "Fast automorphism_group (structural, twin quotient, components, SRG)" begin
    # Complete binary tree of depth 6 (n = 127): O(n) minimal wreath generators.
    bt_edges = Pair{Int,Int}[]
    for u in 1:63
        push!(bt_edges, u => 2 * u, u => 2 * u + 1)
    end
    bt = ColoredGraph(ones(Int, 127), bt_edges)
    G_bt = automorphism_group(bt)
    @test group_order(G_bt) == big(2)^63
    @test length(generators(G_bt)) == 6
    @test all(p -> relabel(bt, p) == bt, generators(G_bt))

    # Wreath product K_4[C_32] (n = 128): twin quotienting + 1 representative S_4 per orbit.
    wr_edges = Pair{Int,Int}[]
    for blk in 0:31
        base = 4 * blk
        for i in 1:4, j in (i + 1):4
            push!(wr_edges, (base + i) => (base + j))
        end
        nxt = 4 * mod(blk + 1, 32)
        for i in 1:4, j in 1:4
            push!(wr_edges, (base + i) => (nxt + j))
        end
    end
    wr = ColoredGraph(ones(Int, 128), wr_edges)
    G_wr = automorphism_group(wr)
    @test group_order(G_wr) == big(64) * big(24)^32
    @test length(generators(G_wr)) <= 6
    @test all(p -> relabel(wr, p) == wr, generators(G_wr))
    @test all(==(1), orbits(G_wr))

    # Disconnected multi-component graph: 3 x C_10 + 2 x K_5 (n = 40).
    dc_edges = Pair{Int,Int}[]
    for c in 0:2
        off = 10 * c
        for i in 1:10
            push!(dc_edges, (off + i) => (off + mod1(i + 1, 10)))
        end
    end
    for c in 0:1
        off = 30 + 5 * c
        for i in 1:5, j in (i + 1):5
            push!(dc_edges, (off + i) => (off + j))
        end
    end
    dc = ColoredGraph(ones(Int, 40), dc_edges)
    G_dc = automorphism_group(dc)
    @test group_order(G_dc) == big(20)^3 * big(6) * big(120)^2 * big(2)
    @test _schreier_sims_order(generators(G_dc), 40) == group_order(G_dc)
    @test all(p -> relabel(dc, p) == dc, generators(G_dc))
end

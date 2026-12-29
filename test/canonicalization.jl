using Test
using GraphCombinations
using Random: Random
if !isdefined(@__MODULE__, Symbol("@test_allocated_zero"))
    if VERSION >= v"1.12" && Base.find_package("StrictModeTest") !== nothing
        using StrictModeTest: @test_allocated_zero
    else
        function fallback_check_zero_alloc(f::F, args...) where {F}
            f(args...)
            if VERSION >= v"1.11" && iszero(Base.JLOptions().code_coverage)
                @test (@allocated f(args...)) == 0
            else
                @test true
            end
            return f(args...)
        end
        macro test_allocated_zero(call)
            Meta.isexpr(call, :call) ||
                throw(ArgumentError("@test_allocated_zero needs a call expression"))
            fn = esc(call.args[1])
            args = esc.(call.args[2:end])
            return :($(fallback_check_zero_alloc)($fn, $(args...)))
        end
    end
end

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
        ok, q = isomorphism(g, h)
        @test ok && relabel(g, q) == h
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
    @test isomorphism(c6, two_triangles) == (false, Int[])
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
function _schreier_sims_order(gens::AbstractVector{<:AbstractVector{Int}}, n::Int)::BigInt
    isempty(gens) && return BigInt(1)
    dense_gens = Vector{Vector{Int}}(undef, length(gens))
    for i in eachindex(gens)
        dense_gens[i] = collect(Int, gens[i])
    end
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
    for g in dense_gens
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
    @test group_degree(G) == n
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
    for (_, digraph, _) in hard_corpus()
        _check_group(digraph)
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
    @test VERSION < v"1.11" || !iszero(Base.JLOptions().code_coverage) || allocated == 0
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
        @test VERSION < v"1.11" || !iszero(Base.JLOptions().code_coverage) || allocated == 0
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
        @test VERSION < v"1.11" || !iszero(Base.JLOptions().code_coverage) || allocated == 0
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
        @test VERSION < v"1.11" || !iszero(Base.JLOptions().code_coverage) || allocated == 0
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

@testset "SparsePermutation and SparseGeneratorList API" begin
    g = ColoredGraph(6, [1 => 2, 2 => 3, 3 => 1, 4 => 5])
    G = automorphism_group(g)
    @test num_generators(G) == length(generators(G)) == length(sparse_generators(G))
    @test generators(G) isa GraphCombinations.SparseGeneratorList
    for k in 1:num_generators(G)
        p = generator(G, k)
        @test p isa SparsePermutation
        @test p == generators(G)[k]
        @test length(p) == 6
        @test size(p) == (6,)
        @test GraphCombinations.support_size(p) ==
            length(GraphCombinations.support_domain(p))
        @test issorted(GraphCombinations.support_domain(p))
        @test all(
            GraphCombinations.support_domain(p)[j] !=
            GraphCombinations.support_images(p)[j] for
            j in 1:GraphCombinations.support_size(p)
        )
        @test p == copy(p)
        @test relabel(g, p) == g
    end
    @test_throws BoundsError generator(G, 0)
    @test_throws BoundsError generator(G, num_generators(G) + 1)
    # Detaching workspace views with copy(G) preserves values after workspace reuse.
    ws = CanonicalizationWorkspace()
    G_view = automorphism_group!(ws, g)
    G_detached = copy(G_view)
    other = ColoredGraph(5, [1 => 2, 2 => 3, 3 => 4, 4 => 5, 5 => 1])
    automorphism_group!(ws, other)
    @test group_order(G_detached) == group_order(G)
    @test orbits(G_detached) == orbits(G)
    @test generators(G_detached) == generators(G)
end

@testset "Zero-allocation automorphism_group! and single-pass canonicalize_with_group!" begin
    rng = Random.Xoshiro(301)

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
    bt = ColoredGraph(ones(Int, 127), [u => (2u + b) for u in 1:63 for b in 0:1])
    c80 = ColoredGraph(80, [i => mod1(i + 1, 80) for i in 1:80])
    dc80 = ColoredDiGraph(80, [i => mod1(i + 1, 80) for i in 1:80])
    colored_c = ColoredGraph([1, 2, 1, 2, 1, 2], [i => mod1(i + 1, 6) for i in 1:6])

    wr_edges = Pair{Int,Int}[]
    for blk in 0:35
        off = 4 * blk
        nxt = 4 * mod(blk + 1, 36)
        for i in 1:4
            for j in (i + 1):4
                push!(wr_edges, (off + i) => (off + j))
            end
            for j in 1:4
                push!(wr_edges, (off + i) => (nxt + j))
            end
        end
    end
    wreath = ColoredGraph(ones(Int, 144), wr_edges)
    bip = ColoredGraph(140, [i => (60 + j) for i in 1:60 for j in 1:80])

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
    disconnected = ColoredGraph(ones(Int, 40), dc_edges)

    hypercube7 = ColoredGraph(
        128,
        [(u + 1) => ((u ⊻ (1 << b)) + 1) for u in 0:127 for b in 0:6 if u < (u ⊻ (1 << b))],
    )
    dir_sparse = ColoredDiGraph(
        [mod1(i, 4) for i in 1:160],
        [i => j for i in 1:160 for j in 1:160 if i != j && rand(rng) < 0.03],
    )
    multi_ec_conn = ColoredGraph(
        [1, 1, 2, 2, 1, 1],
        [(1, 2, 1), (2, 3, 2), (3, 4, 1), (4, 5, 2), (5, 6, 1), (6, 1, 2), (1, 2, 1)],
    )
    multi_ec_disc = ColoredGraph(
        [1, 1, 2, 1, 1, 2], [(1, 2, 1), (2, 3, 2), (4, 5, 1), (5, 6, 2)]
    )
    empty_g = ColoredGraph(0, Pair{Int,Int}[])
    single_g = ColoredGraph(1, Pair{Int,Int}[])
    empty21 = ColoredGraph(21, Pair{Int,Int}[])

    all_cases = (
        petersen,
        bt,
        c80,
        dc80,
        colored_c,
        wreath,
        bip,
        disconnected,
        hypercube7,
        dir_sparse,
        multi_ec_conn,
        multi_ec_disc,
        empty_g,
        single_g,
        empty21,
    )

    ws = CanonicalizationWorkspace()
    for g in all_cases
        c_ref = canonicalize(g)
        G_ref = automorphism_group(g)

        # Warm up both in-place paths.
        G_w = copy(automorphism_group!(ws, g))
        alloc_aut = @allocated automorphism_group!(ws, g)
        @test VERSION < v"1.11" || !iszero(Base.JLOptions().code_coverage) || alloc_aut == 0

        c_wg, G_wg = canonicalize_with_group!(ws, g)
        c_wg_copy, G_wg_copy = copy(c_wg), copy(G_wg)
        alloc_cwg = @allocated canonicalize_with_group!(ws, g)
        @test VERSION < v"1.11" || !iszero(Base.JLOptions().code_coverage) || alloc_cwg == 0

        # Exact agreement across all three APIs.
        @test group_order(G_w) == group_order(G_ref) == group_order(c_ref)
        @test orbits(G_w) == orbits(G_ref)
        @test canonical_form(g, c_wg_copy) == canonical_form(g, c_ref)
        @test group_order(c_wg_copy) == group_order(c_ref)
        @test group_order(G_wg_copy) == group_order(G_ref)
        @test orbits(G_wg_copy) == orbits(G_ref)
        @test all(p -> relabel(g, p) == g, generators(G_wg_copy))

        # Detached one-shot canonicalize_with_group agrees too.
        c_one, G_one = canonicalize_with_group(g)
        @test canonical_form(g, c_one) == canonical_form(g, c_ref)
        @test group_order(G_one) == group_order(G_ref)
        @test orbits(G_one) == orbits(G_ref)

        if num_vertices(g) <= 64
            @test _schreier_sims_order(generators(G_wg_copy), num_vertices(g)) ==
                group_order(G_wg_copy)
        end
    end
end

@testset "vertex_orbits, edge_orbits, and restrict_to" begin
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
    G_pet = automorphism_group(petersen)
    @test vertex_orbits(G_pet) == [collect(1:10)]
    pet_eo = edge_orbits(petersen, G_pet)
    @test length(pet_eo) == 1
    @test length(pet_eo[1]) == 15
    @test edge_orbits(petersen) == pet_eo

    # K_{3,5}: 2 vertex orbits of sizes 3 and 5, 1 edge orbit of size 15.
    k35 = ColoredGraph(8, [i => j for i in 1:3 for j in 4:8])
    G_k35 = automorphism_group(k35)
    @test vertex_orbits(G_k35) == [[1, 2, 3], [4, 5, 6, 7, 8]]
    k35_eo = edge_orbits(k35, G_k35)
    @test length(k35_eo) == 1
    @test length(k35_eo[1]) == 15

    # Restrict K_{3,5} to each part (non-trivial kernel outside subset -> Schreier-Sims).
    G_part1 = restrict_to(G_k35, 1:3)
    @test group_order(G_part1) == 6
    @test vertex_orbits(G_part1) == [[1, 2, 3]]
    @test _schreier_sims_order(generators(G_part1), 3) == 6

    G_part2 = restrict_to(G_k35, [8, 7, 6, 5, 4]; reindex=true)
    @test group_order(G_part2) == 120
    @test vertex_orbits(G_part2) == [[1, 2, 3, 4, 5]]
    @test _schreier_sims_order(generators(G_part2), 5) == 120

    G_part1_noreidx = restrict_to(G_k35, 1:3; reindex=false)
    @test group_order(G_part1_noreidx) == 6
    @test orbits(G_part1_noreidx) == [1, 1, 1, 4, 5, 6, 7, 8]
    @test _schreier_sims_order(generators(G_part1_noreidx), 8) == 6

    # Non-invariant subset must throw ArgumentError.
    @test_throws ArgumentError restrict_to(G_k35, [1, 2])
    @test_throws ArgumentError restrict_to(G_pet, [1, 2, 3])
    @test_throws ArgumentError restrict_to(G_k35, [1, 1, 2, 3])
    @test_throws ArgumentError restrict_to(G_k35, [0, 1, 2, 3])
    @test_throws ArgumentError restrict_to(G_k35, [1, 2, 3, 9])

    # Empty subset is always invariant.
    G_empty_r = restrict_to(G_k35, Int[]; reindex=true)
    @test group_order(G_empty_r) == 1 &&
        isempty(orbits(G_empty_r)) &&
        isempty(generators(G_empty_r))
    G_empty_nr = restrict_to(G_k35, Int[]; reindex=false)
    @test group_order(G_empty_nr) == 1 && orbits(G_empty_nr) == collect(1:8)

    # Kernel-free restriction (all non-trivial motion lies inside subset): O(1) exact order.
    star_with_tail = ColoredGraph(
        [1, 2, 2, 2, 3, 4], [1 => 2, 1 => 3, 1 => 4, 1 => 5, 5 => 6]
    )
    G_st = automorphism_group(star_with_tail)
    @test group_order(G_st) == 6
    G_leaves = restrict_to(G_st, [2, 3, 4])
    @test group_order(G_leaves) == 6
    @test vertex_orbits(G_leaves) == [[1, 2, 3]]

    # Coupled quotient where a generator moves both inside and outside, with non-trivial kernel:
    # C_4 (vertices 1..4, color 1) disjoint union C_3 (vertices 5..7, color 2):
    # |Aut| = 8 * 6 = 48; restricting to C_4 gives order 8, to C_3 gives order 6.
    c4_c3 = ColoredGraph(
        [1, 1, 1, 1, 2, 2, 2], [1 => 2, 2 => 3, 3 => 4, 4 => 1, 5 => 6, 6 => 7, 7 => 5]
    )
    G_c4c3 = automorphism_group(c4_c3)
    @test group_order(G_c4c3) == 48
    @test group_order(restrict_to(G_c4c3, 1:4)) == 8
    @test group_order(restrict_to(G_c4c3, 5:7)) == 6
    @test length(edge_orbits(c4_c3, G_c4c3)) == 2

    # Edge-colored and directed edge_orbits.
    dc6 = ColoredDiGraph(6, [i => mod1(i + 1, 6) for i in 1:6])
    @test length(edge_orbits(dc6)) == 1
    @test length(edge_orbits(dc6)[1]) == 6
    ec_path = ColoredGraph([1, 2, 1], [(1, 2, 1), (2, 3, 2)])
    @test length(edge_orbits(ec_path)) == 2
    @test isempty(edge_orbits(ColoredGraph(4, Pair{Int,Int}[])))
    @test isempty(vertex_orbits(automorphism_group(ColoredGraph(0, Pair{Int,Int}[]))))

    # Overflow group order preserved through restrict_to (kernel-free and Schreier-Sims).
    k25_plus_fixed = ColoredGraph(
        vcat(ones(Int, 25), [2]),
        vcat([i => j for i in 1:25 for j in (i + 1):25], [i => 26 for i in 1:25]),
    )
    G_big = automorphism_group(k25_plus_fixed)
    @test group_order(restrict_to(G_big, 1:25)) == factorial(big(25))
    k22_22 = ColoredGraph(
        vcat(ones(Int, 22), fill(2, 22)), [i => (22 + j) for i in 1:22 for j in 1:22]
    )
    G_big2 = automorphism_group(k22_22)
    @test group_order(restrict_to(G_big2, 1:22)) == factorial(big(22))
end

@testset "Frontier kernels: queue trace abort, walk leaf hashing, blueprint replay, shallow BFS" begin
    rng = Random.MersenneTwister(305)

    function make_sp4(q::Int)
        pts = NTuple{4,Int}[]
        for a in 0:(q - 1), b in 0:(q - 1), c in 0:(q - 1), d in 0:(q - 1)
            (a == 0 && b == 0 && c == 0 && d == 0) && continue
            nz = a != 0 ? a : (b != 0 ? b : (c != 0 ? c : d))
            nz == 1 && push!(pts, (a, b, c, d))
        end
        n = length(pts)
        edges = Pair{Int,Int}[]
        for i in 1:n, j in (i + 1):n
            x, y = pts[i], pts[j]
            mod(x[1] * y[2] - x[2] * y[1] + x[3] * y[4] - x[4] * y[3], q) == 0 &&
                push!(edges, i => j)
        end
        return ColoredGraph(ones(Int, n), edges)
    end

    function make_rook(s::Int)
        idx(r, c) = (r - 1) * s + c
        edges = Pair{Int,Int}[]
        for r in 1:s, c in 1:s
            for c2 in (c + 1):s
                push!(edges, idx(r, c) => idx(r, c2))
            end
            for r2 in (r + 1):s
                push!(edges, idx(r, c) => idx(r2, c))
            end
        end
        return ColoredGraph(ones(Int, s * s), edges)
    end

    function make_php(m::Int)
        holes = m - 1
        nvars = m * holes
        n_pigeon_cl = m
        n_hole_cl = holes * (m * (m - 1) ÷ 2)
        n = 2 * nvars + n_pigeon_cl + n_hole_cl
        colors = Vector{Int}(undef, n)
        fill!(view(colors, 1:(2 * nvars)), 1)
        fill!(view(colors, (2 * nvars + 1):(2 * nvars + n_pigeon_cl)), 2)
        fill!(view(colors, (2 * nvars + n_pigeon_cl + 1):n), 3)
        edges = Pair{Int,Int}[]
        pos_v(i, j) = (i - 1) * holes + j
        neg_v(i, j) = nvars + (i - 1) * holes + j
        for i in 1:m, j in 1:holes
            push!(edges, pos_v(i, j) => neg_v(i, j))
        end
        for i in 1:m
            cl = 2 * nvars + i
            for j in 1:holes
                push!(edges, pos_v(i, j) => cl)
            end
        end
        cl = 2 * nvars + n_pigeon_cl
        for j in 1:holes, i1 in 1:m, i2 in (i1 + 1):m
            cl += 1
            push!(edges, neg_v(i1, j) => cl)
            push!(edges, neg_v(i2, j) => cl)
        end
        return ColoredGraph(colors, edges)
    end

    function make_latin_brk12()
        k = 12
        h = 6
        tbl = [mod(r + c, k) for r in 0:(k - 1), c in 0:(k - 1)]
        tbl[1, 1], tbl[1, h + 1] = tbl[1, h + 1], tbl[1, 1]
        tbl[h + 1, 1], tbl[h + 1, h + 1] = tbl[h + 1, h + 1], tbl[h + 1, 1]
        tbl[2, 2], tbl[2, h + 2] = tbl[2, h + 2], tbl[2, 2]
        tbl[h + 2, 2], tbl[h + 2, h + 2] = tbl[h + 2, h + 2], tbl[h + 2, 2]
        edges = Pair{Int,Int}[]
        for r1 in 0:(k - 1), c1 in 0:(k - 1)
            u = r1 * k + c1 + 1
            s1 = tbl[r1 + 1, c1 + 1]
            for r2 in 0:(k - 1), c2 in 0:(k - 1)
                v = r2 * k + c2 + 1
                v <= u && continue
                (r1 == r2 || c1 == c2 || s1 == tbl[r2 + 1, c2 + 1]) && push!(edges, u => v)
            end
        end
        return ColoredGraph(ones(Int, k * k), edges)
    end

    function make_sts_bose(t::Int)
        m = 2t + 1
        inv2 = t + 1
        qop(x, y) = mod((x + y) * inv2, m)
        vid(x, i) = i * m + x + 1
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
        edges = Pair{Int,Int}[]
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
                push!(edges, a => b)
            end
        end
        return ColoredGraph(ones(Int, nb), edges)
    end

    function make_paley(p::Int)
        qr = Set(mod(x * x, p) for x in 1:(p - 1))
        edges = [u => v for u in 1:p for v in (u + 1):p if mod(v - u, p) in qr]
        return ColoredGraph(ones(Int, p), edges)
    end

    cases = (
        ("sp4-5", make_sp4(5), big(9360000), 3),
        ("sp4-7", make_sp4(7), big(276595200), 2),
        ("rook-20", make_rook(20), big(2) * factorial(big(20))^2, 3),
        ("rook-25", make_rook(25), big(2) * factorial(big(25))^2, 3),
        ("php-12", make_php(12), factorial(big(12)) * factorial(big(11)), 3),
        ("php-15", make_php(15), factorial(big(15)) * factorial(big(14)), 2),
        ("latin-brk-12", make_latin_brk12(), big(32), 3),
        ("sts-15", make_sts_bose(2), big(60), 3),
        ("paley-733", make_paley(733), big(733) * big(366), 2),
    )

    for (label, g, expected_order, trials) in cases
        ws = CanonicalizationWorkspace()
        c = copy(canonicalize!(ws, g))
        allocated = @allocated canonicalize!(ws, g)
        @test VERSION < v"1.11" || !iszero(Base.JLOptions().code_coverage) || allocated == 0
        @test group_order(c) == expected_order
        cf = canonical_form(g, c)
        for _ in 1:trials
            gp = relabel(g, Random.randperm(rng, num_vertices(g)))
            cp = copy(canonicalize!(ws, gp))
            @test group_order(cp) == expected_order
            @test canonical_form(gp, cp) == cf
        end
    end
end

@testset "canonical_hash128! and 5-stage zero-alloc is_isomorphic! / isomorphism!" begin
    rng = Random.Xoshiro(401)

    # Rook(4) vs Shrikhande: 16-vertex 6-regular cospectral strongly regular graphs (1-WL blind).
    rook4_idx(r, c) = 4 * (r - 1) + c
    rook4 = ColoredGraph(
        16,
        [
            rook4_idx(r1, c1) => rook4_idx(r2, c2) for
            r1 in 1:4, c1 in 1:4, r2 in 1:4, c2 in 1:4 if
            (r1 == r2 && c1 < c2) || (c1 == c2 && r1 < r2)
        ],
    )
    shrik_steps = ((1, 0), (0, 1), (1, 1))
    shrik_edges = Pair{Int,Int}[]
    for r in 0:3, c in 0:3
        u = 4 * r + c + 1
        for (dr, dc) in shrik_steps
            v = 4 * mod(r + dr, 4) + mod(c + dc, 4) + 1
            u < v && push!(shrik_edges, u => v)
            v < u && push!(shrik_edges, v => u)
        end
    end
    shrikhande = ColoredGraph(16, unique(shrik_edges))

    @test canonical_hash128(rook4) != canonical_hash128(shrikhande)
    @test !is_isomorphic(rook4, shrikhande)
    @test isomorphism(rook4, shrikhande) == (false, Int[])

    # Relabeling invariance and witness correctness on Rook(4) and Shrikhande.
    ws = CanonicalizationWorkspace()
    out16 = collect(101:116)
    out16_orig = copy(out16)
    @test !isomorphism!(out16, ws, rook4, shrikhande)
    @test out16 == out16_orig
    @test_throws MethodError isomorphism!(ws, rook4, shrikhande)
    @test_throws MethodError isomorphism!(ws, rook4, rook4)
    for g in (rook4, shrikhande)
        h_ref = canonical_hash128(g)
        for _ in 1:5
            p = Random.randperm(rng, 16)
            gp = relabel(g, p)
            @test canonical_hash128(gp) == h_ref
            @test canonical_hash128!(ws, gp) == h_ref
            c = canonicalize!(ws, gp)
            @test canonical_hash128!(ws, gp, c) == h_ref
            @test is_isomorphic!(ws, g, gp)
            ok_iso, q = isomorphism(g, gp)
            @test ok_iso && relabel(g, q) == gp
            @test isomorphism!(out16, ws, g, gp)
            @test relabel(g, out16) == gp
        end
    end

    # Distinct hashes across directed vs undirected, empty, single-vertex, loops, edge colors, multiedges.
    @test canonical_hash128(ColoredGraph(0, Pair{Int,Int}[])) !=
        canonical_hash128(ColoredDiGraph(0, Pair{Int,Int}[]))
    @test canonical_hash128(ColoredGraph([1], [(1, 1, 1)])) !=
        canonical_hash128(ColoredGraph([1], [(1, 1, 2)]))
    @test canonical_hash128(ColoredGraph([1], [(1, 1, 1)])) !=
        canonical_hash128(ColoredGraph([1], [(1, 1, 1), (1, 1, 1)]))
    @test is_isomorphic!(
        ws, ColoredGraph(0, Pair{Int,Int}[]), ColoredGraph(0, Pair{Int,Int}[])
    )
    @test is_isomorphic!(ws, ColoredGraph([2], [(1, 1, 3)]), ColoredGraph([2], [(1, 1, 3)]))
    @test !is_isomorphic!(
        ws, ColoredGraph([2], [(1, 1, 3)]), ColoredGraph([2], [(1, 1, 4)])
    )
    @test !is_isomorphic!(
        ws, ColoredGraph([1, 2], Pair{Int,Int}[]), ColoredGraph([1, 1], Pair{Int,Int}[])
    )
    let g_empty = ColoredGraph([2, 1, 2, 1], Pair{Int,Int}[]),
        h_empty = ColoredGraph([1, 2, 1, 2], Pair{Int,Int}[]),
        out4 = Vector{Int}(undef, 4)

        @test is_isomorphic!(ws, g_empty, h_empty)
        @test isomorphism!(out4, ws, g_empty, h_empty)
        @test relabel(g_empty, out4) == h_empty
    end

    # Stage 4 rejection: two non-isomorphic graphs with identical group order (trivial Aut),
    # identical degree sequence and edge count.
    noniso_a = ColoredGraph(6, [1 => 2, 2 => 3, 3 => 4, 4 => 5, 5 => 6, 1 => 3, 2 => 5])
    noniso_b = ColoredGraph(6, [1 => 2, 2 => 3, 3 => 4, 4 => 5, 5 => 6, 1 => 4, 2 => 4])
    @test !is_isomorphic!(ws, noniso_a, noniso_b)
    @test isomorphism(noniso_a, noniso_b) == (false, Int[])

    # Broad corpus for relabeling invariance + zero-allocation verification:
    # undirected, directed, colored, multi-edge, disconnected, n = 16, 100, 200.
    undir_16 = rook4
    dir_16 = _random_graph(rng, ColoredDiGraph, 16, 40, 2, 1)
    colored_multi_16 = _random_graph(rng, ColoredGraph, 16, 36, 3, 3)
    disc_16 = ColoredGraph(
        [1, 1, 1, 1, 2, 2, 2, 2, 1, 1, 1, 1, 2, 2, 2, 2],
        [
            1 => 2,
            2 => 3,
            3 => 4,
            4 => 1,
            5 => 6,
            6 => 7,
            7 => 8,
            9 => 10,
            10 => 11,
            11 => 12,
            12 => 9,
            13 => 14,
            14 => 15,
            15 => 16,
        ],
    )
    undir_100 = ColoredGraph(
        [mod1(i, 4) for i in 1:100],
        [i => j for i in 1:100 for j in (i + 1):100 if rand(rng) < 0.08],
    )
    dir_100 = ColoredDiGraph(
        [mod1(i, 3) for i in 1:100],
        [i => j for i in 1:100 for j in 1:100 if i != j && rand(rng) < 0.05],
    )
    undir_200 = ColoredGraph(
        [mod1(i, 5) for i in 1:200],
        [i => j for i in 1:200 for j in (i + 1):200 if rand(rng) < 0.03],
    )
    dir_200 = ColoredDiGraph(
        [mod1(i, 4) for i in 1:200],
        [i => j for i in 1:200 for j in 1:200 if i != j && rand(rng) < 0.02],
    )

    alloc_cases = (
        undir_16, dir_16, colored_multi_16, disc_16, undir_100, dir_100, undir_200, dir_200
    )

    ws_alloc = CanonicalizationWorkspace()
    for g in alloc_cases
        n = num_vertices(g)
        p = Random.randperm(rng, n)
        gp = relabel(g, p)
        out = Vector{Int}(undef, n)

        # Warm up.
        h1 = canonical_hash128!(ws_alloc, g)
        h2 = canonical_hash128!(ws_alloc, gp)
        @test h1 == h2
        @test is_isomorphic!(ws_alloc, g, gp)
        @test isomorphism!(out, ws_alloc, g, gp)
        @test relabel(g, out) == gp

        # Also test non-isomorphic pair (flip color of one vertex or add edge).
        mod_colors = copy(vertex_colors(gp))
        mod_colors[1] += 100
        g_diff = typeof(g)(mod_colors, expanded_edges(gp))
        @test !is_isomorphic!(ws_alloc, g, g_diff)
        @test !isomorphism!(out, ws_alloc, g, g_diff)
        @test canonical_hash128!(ws_alloc, g) != canonical_hash128!(ws_alloc, g_diff)

        # Verify 0 B allocations after warmup.
        alloc_hash = @allocated canonical_hash128!(ws_alloc, g)
        alloc_iso_pos = @allocated is_isomorphic!(ws_alloc, g, gp)
        alloc_iso_neg = @allocated is_isomorphic!(ws_alloc, g, g_diff)
        alloc_map_pos = @allocated isomorphism!(out, ws_alloc, g, gp)
        alloc_map_neg = @allocated isomorphism!(out, ws_alloc, g, g_diff)
        if VERSION >= v"1.11" && iszero(Base.JLOptions().code_coverage)
            @test alloc_hash == 0
            @test alloc_iso_pos == 0
            @test alloc_iso_neg == 0
            @test alloc_map_pos == 0
            @test alloc_map_neg == 0
        end
    end

    # Also check 0 B on 1-WL-blind non-isomorphic pair (Rook(4) vs Shrikhande).
    is_isomorphic!(ws_alloc, rook4, shrikhande)
    isomorphism!(out16, ws_alloc, rook4, shrikhande)
    alloc_srg_iso = @allocated is_isomorphic!(ws_alloc, rook4, shrikhande)
    alloc_srg_map = @allocated isomorphism!(out16, ws_alloc, rook4, shrikhande)
    if VERSION >= v"1.11" && iszero(Base.JLOptions().code_coverage)
        @test alloc_srg_iso == 0
        @test alloc_srg_map == 0
    end
end

@testset "Audit regressions: weighted best-cell, directed twins with mutual neighbors, high-mult disconnected" begin
    rng = Random.Xoshiro(202612)
    ws = CanonicalizationWorkspace()

    # [P0.1] 8-vertex weighted multigraph where unweighted out-neighbor counts differ across
    # members of an equitable cell in the weighted queue kernel.
    w_colors = [1, 1, 1, 1, 2, 2, 3, 3]
    w_edges = Pair{Int,Int}[
        1 => 5,
        1 => 5,
        1 => 7,
        1 => 7,
        3 => 6,
        3 => 6,
        3 => 8,
        3 => 8,
        2 => 5,
        2 => 6,
        2 => 7,
        2 => 8,
        4 => 5,
        4 => 6,
        4 => 7,
        4 => 8,
    ]
    g_w = ColoredGraph(w_colors, w_edges)
    ref_w = canonical_form(g_w)
    ref_ord_w = group_order(canonicalize(g_w))
    @test ref_ord_w == 4
    for _ in 1:20
        p = Random.randperm(rng, 8)
        gp = relabel(g_w, p)
        c = canonicalize!(ws, gp)
        @test canonical_form(gp, c) == ref_w
        @test group_order(c) == ref_ord_w
    end

    # [P1.1] Directed true twins and directed false twins sharing mutual neighbors.
    # 20 vertices in 4 blocks of 5 (n - q = 16 triggers twin quotienting).
    true_twin_edges = Pair{Int,Int}[]
    for blk in 0:3
        off = 5 * blk
        # Mutual clique within each block (true twins).
        for i in 1:5, j in 1:5
            i != j && push!(true_twin_edges, (off + i) => (off + j))
        end
    end
    # Mutual edges between blocks (1 <-> 2, 3 <-> 4) and directed edges (2 -> 3, 4 -> 1).
    for i in 1:5, j in 1:5
        push!(true_twin_edges, i => (5 + j), (5 + j) => i)
        push!(true_twin_edges, (10 + i) => (15 + j), (15 + j) => (10 + i))
        push!(true_twin_edges, (5 + i) => (10 + j))
        push!(true_twin_edges, (15 + i) => j)
    end
    g_dt = ColoredDiGraph(ones(Int, 20), true_twin_edges)
    @test GC.detect_twins!(ws.twins, g_dt, 20) == 4
    ref_dt = canonical_form(g_dt)
    ref_dt_ord = group_order(canonicalize(g_dt))
    @test ref_dt_ord == BigInt(120)^4 * 2
    for _ in 1:10
        p = Random.randperm(rng, 20)
        gp = relabel(g_dt, p)
        c, G = canonicalize_with_group!(ws, gp)
        @test canonical_form(gp, c) == ref_dt
        @test group_order(c) == ref_dt_ord
        @test group_order(G) == ref_dt_ord
        @test all(gen -> relabel(gp, gen) == gp, generators(G))
    end
    canonicalize!(ws, g_dt)
    automorphism_group!(ws, g_dt)
    canonicalize_with_group!(ws, g_dt)
    if VERSION >= v"1.11" && iszero(Base.JLOptions().code_coverage)
        @test (@allocated canonicalize!(ws, g_dt)) == 0
        @test (@allocated automorphism_group!(ws, g_dt)) == 0
        @test (@allocated canonicalize_with_group!(ws, g_dt)) == 0
    end

    # Directed false twins sharing mutual neighbors (4 independent sets of 5).
    false_twin_edges = Pair{Int,Int}[]
    for i in 1:5, j in 1:5
        push!(false_twin_edges, i => (5 + j), (5 + j) => i)
        push!(false_twin_edges, (5 + i) => (10 + j), (10 + j) => (5 + i))
        push!(false_twin_edges, (10 + i) => (15 + j))
        push!(false_twin_edges, (15 + i) => j)
    end
    g_df = ColoredDiGraph(ones(Int, 20), false_twin_edges)
    @test GC.detect_twins!(ws.twins, g_df, 20) == 4
    ref_df = canonical_form(g_df)
    ref_df_ord = group_order(canonicalize(g_df))
    @test ref_df_ord == BigInt(120)^4
    for _ in 1:10
        p = Random.randperm(rng, 20)
        gp = relabel(g_df, p)
        c, G = canonicalize_with_group!(ws, gp)
        @test canonical_form(gp, c) == ref_df
        @test group_order(c) == ref_df_ord
        @test group_order(G) == ref_df_ord
        @test all(gen -> relabel(gp, gen) == gp, generators(G))
    end
    canonicalize!(ws, g_df)
    automorphism_group!(ws, g_df)
    canonicalize_with_group!(ws, g_df)
    if VERSION >= v"1.11" && iszero(Base.JLOptions().code_coverage)
        @test (@allocated canonicalize!(ws, g_df)) == 0
        @test (@allocated automorphism_group!(ws, g_df)) == 0
        @test (@allocated canonicalize_with_group!(ws, g_df)) == 0
    end

    # [P1.3] Disconnected uniform-color multigraph with multiplicity 10^7 (O(distinct_edges) memory).
    M = 10_000_000
    A_hi = zeros(Int, 6, 6)
    A_hi[1, 2] = A_hi[2, 1] = M
    A_hi[3, 4] = A_hi[4, 3] = M
    A_hi[5, 5] = M
    A_hi[6, 6] = M
    g_hi = ColoredGraph(A_hi)
    ref_hi = canonical_form(g_hi)
    ref_hi_ord = group_order(canonicalize(g_hi))
    # Two identical K_2(M) components (2^2 * 2! = 8) and two identical loops (2! = 2) -> 16.
    @test ref_hi_ord == 16
    for _ in 1:5
        p = Random.randperm(rng, 6)
        gp = relabel(g_hi, p)
        c = canonicalize!(ws, gp)
        @test canonical_form(gp, c) == ref_hi
        @test group_order(c) == ref_hi_ord
    end
    canonicalize!(ws, g_hi)
    if VERSION >= v"1.11" && iszero(Base.JLOptions().code_coverage)
        @test (@allocated canonicalize!(ws, g_hi)) == 0
    end

    # P0-C3: GraphBuilder vs ColoredGraph parity when 2-core peeling applies (n = 20..128).
    @testset "P0-C3 GraphBuilder 2-core peeling parity" begin
        for num_leaves in (16, 20, 30, 64, 124)
            n_b = 4 + num_leaves
            b = GraphBuilder{ColoredGraph}()
            for i in 1:n_b
                push_vertex!(b, i <= 4 ? 1 : 2)
            end
            for i in 1:4, j in (i + 1):4
                push!(b, i => j)
            end
            for k in 1:num_leaves
                push!(b, mod1(k, 4) => (4 + k))
            end
            g_b = ColoredGraph(b)
            cb = copy(canonicalize!(ws, b))
            cg = copy(canonicalize!(ws, g_b))
            @test canonical_form(b, cb) == canonical_form(g_b, cg)
            @test group_order(cb) == group_order(cg)
            @test canonical_hash128!(ws, b, cb) == canonical_hash128!(ws, b)
            @test canonical_hash128!(ws, b) == canonical_hash128!(ws, g_b)

            # Zero warmed allocations on canonicalize!(ws, b).
            canonicalize!(ws, b)
            if VERSION >= v"1.11" && iszero(Base.JLOptions().code_coverage)
                @test (@allocated canonicalize!(ws, b)) == 0
            end
        end
    end

    # P0-C4: Negative vertex colors (-1, typemin(Int)) in twin hashing & canonicalization.
    @testset "P0-C4 negative vertex colors on n=65 and n=129" begin
        # n = 65: twin-rich star/bipartite with negative colors.
        c65 = [isodd(i) ? -1 : typemin(Int) for i in 1:65]
        e65 = [i => mod1(i + 1, 65) for i in 1:65]
        g65 = ColoredGraph(c65, e65)
        G65 = automorphism_group(g65)
        @test group_order(G65) == group_order(canonicalize(g65))
        p65 = Random.randperm(rng, 65)
        g65_p = relabel(g65, p65)
        @test canonical_form(g65_p) == canonical_form(g65)
        @test canonical_hash128(g65_p) == canonical_hash128(g65)
        @test is_isomorphic(g65, g65_p)

        # n = 129: hits twin quotienting (129 <= n <= 8192, low degree diversity) with both
        # false twins (independent sets) and true twins (cliques) and negative colors!
        c129 = vcat(fill(-1, 64), fill(typemin(Int), 64), [0])
        e129 = Pair{Int,Int}[]
        # 16 cliques of 4 (true twins, color -1) and 16 independent sets of 4 (false twins, color typemin(Int))
        for blk in 0:15
            a_off = 4 * blk
            b_off = 64 + 4 * blk
            for i in 1:4, j in (i + 1):4
                push!(e129, (a_off + i) => (a_off + j))
            end
            for i in 1:4, j in 1:4
                push!(e129, (a_off + i) => (b_off + j))
            end
            for i in 1:4
                push!(e129, (b_off + i) => 129)
            end
        end
        g129 = ColoredGraph(c129, e129)
        c_129 = canonicalize(g129)
        h_129 = canonical_hash128(g129)
        G_129 = automorphism_group(g129)
        exp_129 = factorial(big(16)) * (big(24)^32)
        @test group_order(c_129) == exp_129
        @test group_order(G_129) == exp_129
        p129 = Random.randperm(rng, 129)
        g129_p = relabel(g129, p129)
        @test canonical_form(g129_p) == canonical_form(g129, c_129)
        @test canonical_hash128(g129_p) == h_129
        @test is_isomorphic(g129, g129_p)
    end

    # Critical coverage path 2: _cyclic_sparse_order! non-overflow & Int64-overflow prime-power LCM.
    @testset "_cyclic_sparse_order! and Int64-overflow prime-power LCM" begin
        # Non-overflow: directed C_6 disjoint union directed C_5 -> restrict_to(G, 1:6) has
        # non-trivial kernel (C_5) and 1 projected cyclic generator (C_6).
        e_c6c5 = vcat(
            [i => mod1(i + 1, 6) for i in 1:6], [6 + i => 6 + mod1(i + 1, 5) for i in 1:5]
        )
        g_c6c5 = ColoredDiGraph(vcat(fill(1, 6), fill(2, 5)), e_c6c5)
        G_c6c5 = automorphism_group(g_c6c5)
        @test group_order(G_c6c5) == 30
        G_res6 = restrict_to(G_c6c5, 1:6)
        @test group_order(G_res6) == 6
        @test vertex_orbits(G_res6) == [collect(1:6)]
        G_res6_nr = restrict_to(G_c6c5, 1:6; reindex=false)
        @test group_order(G_res6_nr) == 6

        # Int64-overflow prime-power LCM: single cyclic generator on 1:388 with disjoint cycles
        # of lengths [4, 9, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53] plus an outside
        # transposition (389, 390) so restrict_to(G, 1:388) hits the Int64 overflow path.
        cyc_lens = [4, 9, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53]
        n_in = sum(cyc_lens)
        n_tot = n_in + 2
        dom = Int32[]
        img = Int32[]
        orbs = Vector{Int}(undef, n_tot)
        cur = 0
        for L in cyc_lens
            for k in 1:L
                u = cur + k
                v = cur + mod1(k + 1, L)
                push!(dom, Int32(u))
                push!(img, Int32(v))
                orbs[u] = cur + 1
            end
            cur += L
        end
        g1_end = length(dom) + 1
        push!(dom, Int32(n_in + 1), Int32(n_in + 2))
        push!(img, Int32(n_in + 2), Int32(n_in + 1))
        orbs[n_in + 1] = n_in + 1
        orbs[n_in + 2] = n_in + 1
        gen_offs = [1, g1_end, length(dom) + 1]
        expected_lcm = reduce(lcm, big.(cyc_lens))
        @test expected_lcm > big(typemax(Int64))
        G_ovf_cyc = GC.AutomorphismGroup(n_tot, 0, Int[], orbs, gen_offs, dom, img)
        G_ovf_res = restrict_to(G_ovf_cyc, 1:n_in)
        @test G_ovf_res.order == 0
        @test group_order(G_ovf_res) == expected_lcm
    end

    @testset "Dense twin-rich canonicalization and with-group parity (n >= 65)" begin
        ws = CanonicalizationWorkspace()
        rng = Random.Xoshiro(20261228)
        for (g, expected_ord) in (
            (
                ColoredGraph(128, [i => j for i in 1:128 for j in (i + 1):128]),
                factorial(big(128)),
            ),
            (
                ColoredGraph(128, [i => (64 + j) for i in 1:64 for j in 1:64]),
                2 * factorial(big(64))^2,
            ),
            (
                ColoredDiGraph(80, [i => j for i in 1:40 for j in 41:80]),
                factorial(big(40))^2,
            ),
        )
            h = relabel(g, Random.randperm(rng, num_vertices(g)))
            c1 = copy(canonicalize!(ws, g))
            c2 = copy(canonicalize!(ws, h))
            @test group_order(c1) == expected_ord
            @test canonical_form(g, c1) == canonical_form(h, c2)
            cw1, Gw1 = canonicalize_with_group!(ws, g)
            @test group_order(cw1) == expected_ord
            @test group_order(Gw1) == expected_ord
            @test canonical_form(g, cw1) == canonical_form(g, c1)
            if VERSION >= v"1.11" && iszero(Base.JLOptions().code_coverage)
                @test (@allocated canonicalize!(ws, g)) == 0
                @test (@allocated canonicalize_with_group!(ws, g)) == 0
            end
        end
    end
end

@testset "public workspace and builder survive changing active sizes" begin
    ws = CanonicalizationWorkspace()
    builder = GraphBuilder{ColoredDiGraph}()

    fixtures = (
        ([1 => 2, 2 => 3, 3 => 1], 3, 3),
        ([1 => 2, 2 => 1, 3 => 4, 4 => 3, 5 => 6, 6 => 5], 6, 48),
        ([1 => 2, 2 => 3, 3 => 4, 4 => 1], 4, 4),
        (
            [
                1 => 2,
                2 => 3,
                3 => 4,
                4 => 5,
                5 => 1,
                1 => 3,
                2 => 4,
                3 => 5,
                4 => 1,
                5 => 2,
            ],
            5,
            5,
        ),
    )

    for (edges, n, expected_order) in fixtures
        g = ColoredDiGraph(n, edges)
        empty!(builder)
        foreach(_ -> push_vertex!(builder), 1:n)
        foreach(e -> push!(builder, e), edges)
        c = canonicalize!(ws, builder)
        @test group_order(c) == expected_order
        @test canonical_form(builder, c) == canonical_form(g)
        @test relabel(g, canonical_permutation(c)) == canonical_form(g, c)
        @test group_order(automorphism_group(g)) == expected_order
    end

    # Warmed repeated calls on the builder are allocation-free.
    canonicalize!(ws, builder)
    allocated = @allocated canonicalize!(ws, builder)
    @test VERSION < v"1.11" || !iszero(Base.JLOptions().code_coverage) || allocated == 0
end

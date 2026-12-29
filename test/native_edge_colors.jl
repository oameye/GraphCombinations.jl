using Test
using GraphCombinations
using GraphCombinations: ColoredMultigraph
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

function _nec_compose(a::Vector{Int}, b::Vector{Int})
    n = length(a)
    c = Vector{Int}(undef, n)
    @inbounds for i in 1:n
        c[i] = a[b[i]]
    end
    return c
end

function _nec_inv(p::Vector{Int})
    n = length(p)
    q = Vector{Int}(undef, n)
    @inbounds for i in 1:n
        q[p[i]] = i
    end
    return q
end

_nec_is_id(p::Vector{Int}) = all(i -> p[i] == i, eachindex(p))

function _nec_group_order(gens::AbstractVector{<:AbstractVector{Int}}, n::Int)::BigInt
    isempty(gens) && return BigInt(1)
    dense = [collect(Int, g) for g in gens]
    base = Int[]
    level_gens = Vector{Vector{Vector{Int}}}()
    trans = Vector{Dict{Int,Vector{Int}}}()
    inv_trans = Vector{Dict{Int,Vector{Int}}}()

    function sift(g::Vector{Int}, start_level::Int)
        cur = g
        for i in start_level:length(base)
            x = cur[base[i]]
            haskey(trans[i], x) || return (i, cur)
            cur = _nec_compose(inv_trans[i][x], cur)
        end
        return (length(base) + 1, cur)
    end

    function rebuild_orbit!(lvl::Int)
        b = base[lvl]
        t = Dict{Int,Vector{Int}}(b => collect(1:n))
        it = Dict{Int,Vector{Int}}(b => collect(1:n))
        queue = [b]
        head = 1
        while head <= length(queue)
            x = queue[head]
            head += 1
            tx = t[x]
            for g in level_gens[lvl]
                y = g[x]
                if !haskey(t, y)
                    ty = _nec_compose(g, tx)
                    t[y] = ty
                    it[y] = _nec_inv(ty)
                    push!(queue, y)
                end
            end
        end
        trans[lvl] = t
        inv_trans[lvl] = it
        return nothing
    end

    function add_gen!(g::Vector{Int}, lvl::Int)
        _nec_is_id(g) && return nothing
        pos, rem = sift(g, lvl)
        _nec_is_id(rem) && return nothing
        if pos > length(base)
            bp = findfirst(v -> rem[v] != v, 1:n)
            push!(base, bp)
            push!(level_gens, Vector{Vector{Int}}())
            push!(trans, Dict{Int,Vector{Int}}())
            push!(inv_trans, Dict{Int,Vector{Int}}())
            pos = length(base)
        end
        for j in lvl:pos
            push!(level_gens[j], rem)
            rebuild_orbit!(j)
        end
        for j in pos:-1:1
            for (_, tx) in collect(trans[j])
                for h in collect(level_gens[j])
                    prod_h = _nec_compose(h, tx)
                    y = prod_h[base[j]]
                    sch = _nec_compose(inv_trans[j][y], prod_h)
                    add_gen!(sch, j + 1)
                end
            end
        end
        return nothing
    end

    for g in dense
        add_gen!(g, 1)
    end
    order = BigInt(1)
    for t in trans
        order *= BigInt(length(t))
    end
    return order
end

function _nec_gen_orbits(gens::AbstractVector{<:AbstractVector{Int}}, n::Int)::Vector{Int}
    parent = collect(1:n)
    function find_r(v)
        while parent[v] != v
            parent[v] = parent[parent[v]]
            v = parent[v]
        end
        return v
    end
    for gen in gens
        for v in 1:n
            u = gen[v]
            u == v && continue
            a, b = find_r(v), find_r(u)
            if a < b
                parent[b] = a
            elseif b < a
                parent[a] = b
            end
        end
    end
    return [find_r(v) for v in 1:n]
end

function _nec_verify_all(rng, ws, g; relabels::Int=3, check_ss::Bool=true)
    n = num_vertices(g)
    c = copy(canonicalize!(ws, g))
    form = canonical_form(g, c)
    @test issorted(vertex_colors(form))
    @test relabel(g, canonical_permutation(c)) == form
    if n > 0
        @test all(v -> canonical_permutation(c)[canonical_rank(c, v)] == v, 1:n)
    end

    G = copy(automorphism_group!(ws, g))
    c_wg, G_wg = canonicalize_with_group!(ws, g)
    c_wg = copy(c_wg)
    G_wg = copy(G_wg)

    @test canonical_form(g, c_wg) == form
    @test group_order(c_wg) == group_order(c)
    @test group_order(G) == group_order(c)
    @test group_order(G_wg) == group_order(c)
    @test orbits(G) == orbits(G_wg)

    for grp in (G, G_wg)
        gens = generators(grp)
        @test all(gen -> relabel(g, gen) == g, gens)
        @test orbits(grp) == _nec_gen_orbits(gens, n)
        if check_ss && n <= 80 && group_order(grp) <= BigInt(10)^12
            @test _nec_group_order(gens, n) == group_order(grp)
        end
    end

    for _ in 1:relabels
        p = Random.randperm(rng, n)
        h = relabel(g, p)
        ch = copy(canonicalize!(ws, h))
        @test canonical_form(h, ch) == form
        @test group_order(ch) == group_order(c)
        c_h_wg, G_h_wg = canonicalize_with_group!(ws, h)
        @test canonical_form(h, c_h_wg) == form
        @test group_order(G_h_wg) == group_order(c)
    end
    return (c, G)
end

function _nec_make_builder(g::ColoredMultigraph{D}) where {D}
    b = GraphBuilder{ColoredMultigraph{D}}()
    for c in vertex_colors(g)
        push_vertex!(b, c)
    end
    for e in expanded_edges(g)
        push!(b, e)
    end
    return b
end

function _nec_rand_colored(
    rng, ::Type{G}, n::Int, m::Int, nvc::Int, nec::Int; allow_loops::Bool=true
) where {G}
    colors = rand(rng, 1:nvc, n)
    edges = NTuple{3,Int}[]
    for _ in 1:m
        u = rand(rng, 1:n)
        v = allow_loops ? rand(rng, 1:n) : mod1(u + rand(rng, 1:(max(n - 1, 1))), n)
        push!(edges, (u, v, rand(rng, 1:nec)))
    end
    return G(colors, edges)
end

@testset "random multi-edge-color invariance across 12 seeds" begin
    ws = CanonicalizationWorkspace()
    for seed in 1:12
        rng = Random.Xoshiro(1000 + seed)
        for G in (ColoredGraph, ColoredDiGraph)
            g = _nec_rand_colored(rng, G, 14, 35, 3, 4; allow_loops=true)
            _nec_verify_all(rng, ws, g; relabels=3)
        end
    end
end

@testset "parallel multi-color edges on the same pair and asymmetric directed edges" begin
    rng = Random.Xoshiro(2025)
    ws = CanonicalizationWorkspace()

    # Undirected: parallel edges of multiple colors + multiplicities between same (u, v).
    g_par_u = ColoredGraph(
        [1, 1, 1, 1],
        [
            (1, 2, 1),
            (1, 2, 1),
            (1, 2, 2),
            (2, 3, 1),
            (2, 3, 2),
            (3, 4, 1),
            (3, 4, 1),
            (3, 4, 2),
            (4, 1, 1),
            (4, 1, 2),
        ],
    )
    _, G_par_u = _nec_verify_all(rng, ws, g_par_u; relabels=5)
    @test group_order(G_par_u) == 4

    # Directed: asymmetric parallel multi-color bundles on (u, v) vs (v, u).
    g_par_d = ColoredDiGraph(
        [1, 1, 1, 1],
        [
            (1, 2, 1),
            (1, 2, 2),
            (2, 1, 2),
            (2, 1, 2),
            (2, 3, 1),
            (2, 3, 2),
            (3, 2, 2),
            (3, 2, 2),
            (3, 4, 1),
            (3, 4, 2),
            (4, 3, 2),
            (4, 3, 2),
            (4, 1, 1),
            (4, 1, 2),
            (1, 4, 2),
            (1, 4, 2),
        ],
    )
    _, G_par_d = _nec_verify_all(rng, ws, g_par_d; relabels=5)
    @test group_order(G_par_d) == 4

    # Non-isomorphic graphs that only differ in how parallel colors pair up on the same edge.
    g_a = ColoredGraph(3, [(1, 2, 1), (1, 2, 2), (2, 3, 1)])
    g_b = ColoredGraph(3, [(1, 2, 1), (1, 2, 1), (2, 3, 2)])
    @test !is_isomorphic(g_a, g_b)
    @test canonical_form(g_a) != canonical_form(g_b)
end

@testset "self-loops (single, multi-color, pure loops) and extreme Int colors" begin
    rng = Random.Xoshiro(3031)
    ws = CanonicalizationWorkspace()

    # Connected graphs with multi-color self-loops on top of multi-color edges.
    for G in (ColoredGraph, ColoredDiGraph)
        g_loop = G(
            [1, 1, 1, 1],
            [
                (1, 2, 1),
                (2, 3, 2),
                (3, 4, 1),
                (4, 1, 2),
                (1, 1, 5),
                (1, 1, 7),
                (3, 3, 5),
                (3, 3, 7),
                (2, 2, 5),
            ],
        )
        _nec_verify_all(rng, ws, g_loop; relabels=5)
    end

    # All non-loop edges share 1 bundle, while self-loops carry multiple colors (L = 1 path).
    g_l1_loops = ColoredGraph(
        [1, 1, 1, 1],
        [(1, 2, 1), (2, 3, 1), (3, 4, 1), (4, 1, 1), (1, 1, 2), (3, 3, 2), (2, 2, 3)],
    )
    _, G_l1 = _nec_verify_all(rng, ws, g_l1_loops; relabels=5)
    @test group_order(G_l1) == 2

    # Pure self-loop disconnected graph with distinct & repeated multi-color self-loops.
    g_pure = ColoredGraph(
        [1, 1, 1, 1, 1],
        [(1, 1, 1), (2, 2, 1), (3, 3, 2), (4, 4, 1), (4, 4, 2), (5, 5, 1), (5, 5, 2)],
    )
    _, G_pure = _nec_verify_all(rng, ws, g_pure; relabels=5)
    @test group_order(G_pure) == 4

    # Extreme vertex colors and edge colors near typemax(Int) and typemin(Int).
    vcols_ext = [
        typemax(Int), typemin(Int), typemax(Int) - 1, typemin(Int) + 1, 0, typemax(Int)
    ]
    for G in (ColoredGraph, ColoredDiGraph)
        g_ext = G(
            vcols_ext,
            [
                (1, 2, typemax(Int)),
                (2, 3, typemin(Int)),
                (3, 4, typemax(Int) - 1),
                (4, 5, 0),
                (5, 6, typemax(Int)),
                (6, 1, typemin(Int)),
                (1, 1, typemax(Int)),
                (6, 6, typemax(Int)),
            ],
        )
        _nec_verify_all(rng, ws, g_ext; relabels=5)
    end
end

@testset "disconnected multi-edge-color graphs and wreath automorphisms" begin
    rng = Random.Xoshiro(4041)
    ws = CanonicalizationWorkspace()

    # 3 isomorphic 4-cycles with alternating edge colors 1, 2 (|Aut(C4_alt)| = 4) -> 4^3 * 3! = 384,
    # plus 2 isomorphic 2-vertex components with parallel edges (1, 2) -> 2^2 * 2! = 8,
    # plus 1 distinct 2-vertex component with edge color 3 -> 2.
    # Total |Aut| = 384 * 8 * 2 = 6144.
    edges = NTuple{3,Int}[]
    for k in 0:2
        b = 4 * k
        push!(
            edges,
            (b + 1, b + 2, 1),
            (b + 2, b + 3, 2),
            (b + 3, b + 4, 1),
            (b + 4, b + 1, 2),
        )
    end
    push!(edges, (13, 14, 1), (13, 14, 2), (15, 16, 1), (15, 16, 2), (17, 18, 3))
    g_disc = ColoredGraph(ones(Int, 18), edges)
    _, G_disc = _nec_verify_all(rng, ws, g_disc; relabels=5)
    @test group_order(G_disc) == 6144

    # Directed disconnected multi-edge-color components with wreath swaps.
    dedges = NTuple{3,Int}[]
    for k in 0:3
        b = 3 * k
        push!(dedges, (b + 1, b + 2, 1), (b + 2, b + 3, 2), (b + 3, b + 1, 1))
    end
    push!(dedges, (13, 14, 1), (14, 13, 2), (15, 16, 1), (16, 15, 2))
    g_disc_d = ColoredDiGraph(ones(Int, 16), dedges)
    _, G_disc_d = _nec_verify_all(rng, ws, g_disc_d; relabels=5)
    # Each 3-cycle (1, 2, 1) has trivial Aut (1); 4 copies => 4! = 24.
    # Each 2-vertex asymmetric (1, 2) has trivial Aut (1); 2 copies => 2! = 2. Total = 48.
    @test group_order(G_disc_d) == 48

    # Overflow group order on disconnected multi-edge-color graph: 21 identical colored K_2s.
    big_edges = [(2k - 1, 2k, 1 + (k > 21)) for k in 1:21]
    append!(big_edges, [(2k - 1, 2k, 2) for k in 1:21])
    g_big = ColoredGraph(ones(Int, 42), big_edges)
    c_big, G_big = _nec_verify_all(rng, ws, g_big; relabels=2, check_ss=false)
    @test group_order(c_big) == BigInt(2)^21 * factorial(BigInt(21))
    @test group_order(G_big) == BigInt(2)^21 * factorial(BigInt(21))
end

@testset "Tier 1 bit-layering across Packed64, Packed128, Packed256, Packed512" begin
    rng = Random.Xoshiro(5051)
    ws = CanonicalizationWorkspace()

    # Exact specs hitting each packed width:
    # (n, L) -> b = ceil(log2(L + 1)), N_layered = b * n
    # (20, 3) -> b=2, N=40 (Packed64)
    # (40, 3) -> b=2, N=80 (Packed128)
    # (30, 5) -> b=3, N=90 (Packed128)
    # (80, 3) -> b=2, N=160 (Packed256)
    # (60, 9) -> b=4, N=240 (Packed256)
    # (160, 3) -> b=2, N=320 (Packed512)
    # (100, 17) -> b=5, N=500 (Packed512)
    specs = (
        (20, 3, 60),
        (40, 3, 120),
        (30, 5, 90),
        (80, 3, 240),
        (60, 9, 180),
        (160, 3, 400),
        (100, 17, 300),
    )
    for G in (ColoredGraph, ColoredDiGraph), (n, L, m) in specs
        # Build connected base cycle + random multi-color edges covering all 1:L colors.
        edges = NTuple{3,Int}[]
        for i in 1:n
            push!(edges, (i, mod1(i + 1, n), mod1(i, L)))
        end
        for _ in 1:m
            u = rand(rng, 1:n)
            v = mod1(u + rand(rng, 1:(n - 1)), n)
            push!(edges, (u, v, rand(rng, 1:L)))
        end
        g = G(rand(rng, 1:3, n), edges)
        _nec_verify_all(rng, ws, g; relabels=2, check_ss=(n <= 40))
    end
end

@testset "Tier 2 native edge-colored sparse queue (b * n > 512, L = 2, 3, 4, 10, 50)" begin
    rng = Random.Xoshiro(6061)
    ws = CanonicalizationWorkspace()

    # Connected random graphs guaranteed to exceed b * n > 512:
    # (260, 2) -> b=2, N=520; (260, 3) -> b=2, N=520; (180, 4) -> b=3, N=540;
    # (140, 10) -> b=4, N=560; (100, 50) -> b=6, N=600.
    tier2_specs = (
        (260, 2, 600), (260, 3, 600), (180, 4, 450), (140, 10, 400), (100, 50, 350)
    )
    for G in (ColoredGraph, ColoredDiGraph), (n, L, m) in tier2_specs
        edges = NTuple{3,Int}[]
        for i in 1:n
            push!(edges, (i, mod1(i + 1, n), mod1(i, L)))
        end
        for _ in 1:m
            u = rand(rng, 1:n)
            v = mod1(u + rand(rng, 1:(n - 1)), n)
            push!(edges, (u, v, rand(rng, 1:L)))
        end
        g = G(rand(rng, 1:4, n), edges)
        _nec_verify_all(rng, ws, g; relabels=2, check_ss=false)
    end

    # Symmetric Tier 2 graphs with known exact non-trivial automorphism groups!
    # 1. Undirected 260-cycle with alternating edge colors 1, 2: |Aut| = 260 (130 rotations * 2 reflections).
    c260_alt = ColoredGraph(
        ones(Int, 260), [(i, mod1(i + 1, 260), isodd(i) ? 1 : 2) for i in 1:260]
    )
    c1, G1 = _nec_verify_all(rng, ws, c260_alt; relabels=3, check_ss=false)
    @test group_order(c1) == 260
    @test group_order(G1) == 260
    @test all(==(1), orbits(G1))

    # 2. Directed 260-cycle with alternating edge colors 1, 2: |Aut| = 130 (rotations by 2).
    dc260_alt = ColoredDiGraph(
        ones(Int, 260), [(i, mod1(i + 1, 260), isodd(i) ? 1 : 2) for i in 1:260]
    )
    c2, G2 = _nec_verify_all(rng, ws, dc260_alt; relabels=3, check_ss=false)
    @test group_order(c2) == 130
    @test group_order(G2) == 130

    # 3. Undirected 100-cycle with repeating 50-color pattern (L = 50, b = 6, N = 600 > 512):
    # Pattern (1,2,...,50,1,2,...,50) has period 50 and no palindrome reflection -> |Aut| = 2.
    c100_50 = ColoredGraph(
        ones(Int, 100), [(i, mod1(i + 1, 100), mod1(i, 50)) for i in 1:100]
    )
    c3, G3 = _nec_verify_all(rng, ws, c100_50; relabels=3, check_ss=false)
    @test group_order(c3) == 2
    @test group_order(G3) == 2

    # 4. Directed 140-cycle with repeating 10-color pattern (L = 10, b = 4, N = 560 > 512):
    # Rotations by 10 -> |Aut| = 14.
    dc140_10 = ColoredDiGraph(
        ones(Int, 140), [(i, mod1(i + 1, 140), mod1(i, 10)) for i in 1:140]
    )
    c4, G4 = _nec_verify_all(rng, ws, dc140_10; relabels=3, check_ss=false)
    @test group_order(c4) == 14
    @test group_order(G4) == 14
end

@testset "0 B warmed allocations across Tier 1, Tier 2, and disconnected multi-edge-color" begin
    rng = Random.Xoshiro(7071)
    ws = CanonicalizationWorkspace()

    function make_conn_ec(G, n, L, m; loops::Bool=false, parallel::Bool=false)
        edges = NTuple{3,Int}[]
        for i in 1:n
            push!(edges, (i, mod1(i + 1, n), mod1(i, L)))
        end
        for _ in 1:m
            u = rand(rng, 1:n)
            v = mod1(u + rand(rng, 1:(n - 1)), n)
            push!(edges, (u, v, rand(rng, 1:L)))
        end
        if loops
            push!(edges, (1, 1, 1), (1, 1, 2), (2, 2, 2))
        end
        if parallel
            push!(edges, (1, 2, 1), (1, 2, 2), (1, 2, 2))
        end
        return G(rand(rng, 1:3, n), edges)
    end

    g_disc = ColoredGraph(
        ones(Int, 16),
        reduce(
            vcat,
            [
                [
                    (4k + 1, 4k + 2, 1),
                    (4k + 2, 4k + 3, 2),
                    (4k + 3, 4k + 4, 1),
                    (4k + 4, 4k + 1, 2),
                ] for k in 0:3
            ],
        ),
    )
    alloc_cases = (
        (
            "Tier1 Packed64 undir",
            make_conn_ec(ColoredGraph, 20, 3, 50; loops=true, parallel=true),
        ),
        (
            "Tier1 Packed64 dir",
            make_conn_ec(ColoredDiGraph, 20, 3, 50; loops=true, parallel=true),
        ),
        ("Tier1 Packed128 undir", make_conn_ec(ColoredGraph, 40, 3, 100)),
        ("Tier1 Packed256 undir", make_conn_ec(ColoredGraph, 80, 3, 200)),
        ("Tier1 Packed512 undir", make_conn_ec(ColoredGraph, 160, 3, 350)),
        ("Tier2 L=2 undir", make_conn_ec(ColoredGraph, 260, 2, 500)),
        ("Tier2 L=3 undir", make_conn_ec(ColoredGraph, 260, 3, 500)),
        ("Tier2 L=10 dir", make_conn_ec(ColoredDiGraph, 140, 10, 350)),
        ("Tier2 L=50 undir", make_conn_ec(ColoredGraph, 100, 50, 300)),
        ("Disconnected multi-ec", g_disc),
    )

    for (label, g) in alloc_cases
        @testset "$label" begin
            canonicalize!(ws, g)
            @test_allocated_zero canonicalize!(ws, g)
            automorphism_group!(ws, g)
            @test_allocated_zero automorphism_group!(ws, g)
            canonicalize_with_group!(ws, g)
            @test_allocated_zero canonicalize_with_group!(ws, g)
        end
    end
end

@testset "GraphBuilder exact equivalence and 0 B warmed allocations across all regimes" begin
    rng = Random.Xoshiro(8081)
    ws = CanonicalizationWorkspace()

    # Helper: verify exact bit-for-bit canonical_form equivalence, canonical_hash128!, and 0 B warmed allocs.
    function check_builder(b::GraphBuilder{G}, label::String) where {G}
        g = G(b)
        c_g = copy(canonicalize!(ws, g))
        form_g = canonical_form(g, c_g)
        h_g = canonical_hash128!(ws, g)
        G_g = copy(automorphism_group!(ws, g))
        c_b = copy(canonicalize!(ws, b))
        @testset "$label" begin
            @test canonical_form(b) == form_g
            @test canonical_form(b, c_b) == form_g
            @test group_order(c_b) == group_order(c_g)
            @test canonical_hash128(b) == h_g
            @test canonical_hash128!(ws, b) == h_g
            @test canonical_hash128!(ws, b, c_b) == h_g
            G_b = automorphism_group(b)
            @test group_order(G_b) == group_order(G_g)
            @test orbits(G_b) == orbits(G_g)
            cw_b, Gw_b = canonicalize_with_group(b)
            @test canonical_form(b, cw_b) == form_g
            @test group_order(cw_b) == group_order(c_g)
            @test group_order(Gw_b) == group_order(G_g)
            @test orbits(Gw_b) == orbits(G_g)
            canonicalize!(ws, b)
            @test_allocated_zero canonicalize!(ws, b)
            canonicalize_with_group!(ws, b)
            @test_allocated_zero canonicalize_with_group!(ws, b)
            automorphism_group!(ws, b)
            @test_allocated_zero automorphism_group!(ws, b)
            canonical_hash128!(ws, b)
            @test_allocated_zero canonical_hash128!(ws, b)
            canonical_hash128!(ws, b, c_b)
            @test_allocated_zero canonical_hash128!(ws, b, c_b)
        end
    end

    for G in (ColoredGraph, ColoredDiGraph)
        tag = G === ColoredGraph ? "undir" : "dir"

        # n = 0 and n = 1
        b0 = GraphBuilder{G}()
        check_builder(b0, "$tag n=0")
        b1 = GraphBuilder{G}()
        push_vertex!(b1, 5)
        check_builder(b1, "$tag n=1")
        push!(b1, (1, 1, 2))
        push!(b1, (1, 1, 3))
        check_builder(b1, "$tag n=1 multi-color loops")

        # Fast Path 1: simple uniform, no loops, non-tree/unicyclic, n = 16, 64, 128
        for n in (16, 64, 128)
            edges = NTuple{3,Int}[]
            for i in 1:n
                push!(edges, (i, mod1(i + 1, n), 1))
                push!(edges, (i, mod1(i + 2, n), 1))
            end
            for _ in 1:(2 * n)
                u = rand(rng, 1:n)
                v = mod1(u + rand(rng, 1:(n - 1)), n)
                push!(edges, (u, v, 1))
            end
            g = G(rand(rng, 1:3, n), edges)
            # Ensure simple by building builder from distinct edges of g
            b = GraphBuilder{G}()
            for c in vertex_colors(g)
                push_vertex!(b, c)
            end
            for e in edge_entries(g)
                push!(b, (e.src, e.dst, e.color))
            end
            check_builder(b, "$tag FastPath1 n=$n")
        end

        # Tree (m = n - 1) and unicyclic/cycle (m = n)
        b_tree = GraphBuilder{G}()
        for i in 1:20
            push_vertex!(b_tree, mod1(i, 3))
        end
        for i in 2:20
            push!(b_tree, (div(i, 2), i, 1))
        end
        check_builder(b_tree, "$tag tree n=20")

        b_cyc = GraphBuilder{G}()
        for i in 1:20
            push_vertex!(b_cyc, mod1(i, 2))
        end
        for i in 1:20
            push!(b_cyc, (i, mod1(i + 1, 20), 1))
        end
        check_builder(b_cyc, "$tag cycle n=20")

        # Self-loops on simple uniform graph
        b_loop = _nec_make_builder(
            G(
                rand(rng, 1:2, 12),
                vcat([(i, mod1(i + 1, 12), 1) for i in 1:12], [(1, 1, 1), (4, 4, 1)]),
            ),
        )
        check_builder(b_loop, "$tag self-loops n=12")

        # Multi-edge multiplicities (including reversed duplicates in undirected builder)
        b_mult = GraphBuilder{G}()
        for i in 1:12
            push_vertex!(b_mult, 1)
        end
        for i in 1:12
            push!(b_mult, (i, mod1(i + 1, 12), 1))
        end
        push!(b_mult, (2, 1, 1))
        push!(b_mult, (1, 2, 1))
        push!(b_mult, (5, 6, 1))
        check_builder(b_mult, "$tag multi-edges n=12")

        # Multi-edge-color + parallel multi-color edges on same (u, v) + multi-color loops
        b_ec = GraphBuilder{G}()
        for i in 1:24
            push_vertex!(b_ec, mod1(i, 3))
        end
        for i in 1:24
            push!(b_ec, (i, mod1(i + 1, 24), mod1(i, 3)))
            push!(b_ec, (i, mod1(i + 3, 24), mod1(i + 1, 4)))
        end
        push!(b_ec, (1, 2, 2), (2, 1, 1), (1, 2, 2), (3, 3, 5), (3, 3, 6))
        check_builder(b_ec, "$tag multi-ec+parallel+loops n=24")

        # Disconnected multi-edge-color builder
        b_disc = GraphBuilder{G}()
        for i in 1:15
            push_vertex!(b_disc, mod1(i, 2))
        end
        for k in 0:2
            o = 4 * k
            push!(
                b_disc,
                (o + 1, o + 2, 1),
                (o + 2, o + 3, 2),
                (o + 3, o + 4, 1),
                (o + 4, o + 1, 2),
            )
        end
        push!(b_disc, (13, 13, 2), (14, 14, 2), (15, 15, 3))
        check_builder(b_disc, "$tag disconnected multi-ec n=15")

        # Twin-rich large builder (n = 160, triggers twin quotient)
        b_twin = GraphBuilder{G}()
        for i in 1:160
            push_vertex!(b_twin, i <= 80 ? 1 : 2)
        end
        for i in 1:80, j in 81:96
            push!(b_twin, (i, j, 1))
        end
        for j in 97:160
            push!(b_twin, (1, j, 1))
        end
        check_builder(b_twin, "$tag twin-rich n=160")

        # Large n = 200 multi-edge-color builder (Tier 1 Packed512 & Tier 2)
        b_big = GraphBuilder{G}()
        for i in 1:200
            push_vertex!(b_big, mod1(i, 4))
        end
        for i in 1:200
            push!(b_big, (i, mod1(i + 1, 200), mod1(i, 5)))
            push!(b_big, (i, mod1(i + 7, 200), mod1(i + 2, 5)))
        end
        check_builder(b_big, "$tag large multi-ec n=200")
    end
end

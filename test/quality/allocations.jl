# Steady-state 0 B allocation contracts across workspace-reusing `!` verbs,
# GraphBuilder, GraphsExt, DynamicCanonicalState, CanonicalCache, and BSGS sampling.

using Test
using GraphCombinations
using Graphs: SimpleGraph, SimpleDiGraph, add_edge!
using Random: Xoshiro, rand!

function _check_zero_alloc(f::F) where {F}
    f()
    f()
    return @allocated f()
end

@testset "0 B warmed allocations" begin
    ws = CanonicalizationWorkspace()

    # Undirected & directed simple graphs (Packed64, Packed128, sparse queue)
    g20 = ColoredGraph(20, vcat([i => mod1(i + 1, 20) for i in 1:20], [1 => 6, 3 => 12]))
    d20 = ColoredDiGraph(20, vcat([i => mod1(i + 1, 20) for i in 1:20], [1 => 6, 3 => 12]))
    k80 = ColoredGraph(80, [u => v for u in 1:80 for v in (u + 1):80])
    out = zeros(Int, 20)

    for g in (g20, d20)
        @test _check_zero_alloc(() -> canonicalize!(ws, g)) == 0
        @test _check_zero_alloc(() -> automorphism_group!(ws, g)) == 0
        @test _check_zero_alloc(() -> canonicalize_with_group!(ws, g)) == 0
        @test _check_zero_alloc(() -> canonical_hash128!(ws, g)) == 0
        @test _check_zero_alloc(() -> is_isomorphic!(ws, g, g)) == 0
        @test _check_zero_alloc(() -> isomorphism!(out, ws, g, g)) == 0
    end

    # Dense twin-rich graph (Packed128)
    @test _check_zero_alloc(() -> canonicalize!(ws, k80)) == 0
    @test _check_zero_alloc(() -> automorphism_group!(ws, k80)) == 0

    # Sparse-queue graph (n = 300 chorded cycle)
    c300 = ColoredGraph(
        300,
        vcat(
            [i => mod1(i + 1, 300) for i in 1:300],
            [i => mod1(i + 17, 300) for i in 1:2:300],
        ),
    )
    out300 = zeros(Int, 300)
    @test _check_zero_alloc(() -> canonicalize!(ws, c300)) == 0
    @test _check_zero_alloc(() -> automorphism_group!(ws, c300)) == 0
    @test _check_zero_alloc(() -> canonicalize_with_group!(ws, c300)) == 0
    @test _check_zero_alloc(() -> canonical_hash128!(ws, c300)) == 0
    @test _check_zero_alloc(() -> is_isomorphic!(ws, c300, c300)) == 0
    @test _check_zero_alloc(() -> isomorphism!(out300, ws, c300, c300)) == 0

    # 2-component disconnected graph
    disc12 = ColoredGraph(
        12,
        vcat(
            [i => mod1(i + 1, 6) for i in 1:6],
            [(6 + i) => (6 + mod1(i + 1, 6)) for i in 1:6],
        ),
    )
    out12 = zeros(Int, 12)
    @test _check_zero_alloc(() -> canonicalize!(ws, disc12)) == 0
    @test _check_zero_alloc(() -> automorphism_group!(ws, disc12)) == 0
    @test _check_zero_alloc(() -> canonicalize_with_group!(ws, disc12)) == 0
    @test _check_zero_alloc(() -> canonical_hash128!(ws, disc12)) == 0
    @test _check_zero_alloc(() -> is_isomorphic!(ws, disc12, disc12)) == 0
    @test _check_zero_alloc(() -> isomorphism!(out12, ws, disc12, disc12)) == 0

    # Mixed-directedness fast exit
    @test _check_zero_alloc(() -> is_isomorphic!(ws, g20, d20)) == 0
    @test _check_zero_alloc(() -> isomorphism!(out, ws, g20, d20)) == 0

    # GraphBuilder fast paths
    b = GraphBuilder{ColoredGraph}()
    for i in 1:24
        push_vertex!(b, mod(i, 3))
    end
    for i in 1:24
        push!(b, (i, mod1(i + 1, 24), 1))
        push!(b, (i, mod1(i + 5, 24), 2))
    end
    @test _check_zero_alloc(() -> canonicalize!(ws, b)) == 0
    @test _check_zero_alloc(() -> automorphism_group!(ws, b)) == 0
    @test _check_zero_alloc(() -> canonicalize_with_group!(ws, b)) == 0
    @test _check_zero_alloc(() -> canonical_hash128!(ws, b)) == 0

    # GraphsExt direct verbs (undirected & directed, uncolored & colored, plus mixed)
    sg = SimpleGraph(16)
    sdg = SimpleDiGraph(16)
    for i in 1:16
        add_edge!(sg, i, mod1(i + 1, 16))
        add_edge!(sdg, i, mod1(i + 1, 16))
    end
    cols16 = [mod1(i, 3) for i in 1:16]
    out16 = zeros(Int, 16)
    for g_ext in (sg, sdg)
        @test _check_zero_alloc(() -> canonicalize!(ws, g_ext)) == 0
        @test _check_zero_alloc(() -> automorphism_group!(ws, g_ext)) == 0
        @test _check_zero_alloc(() -> canonicalize_with_group!(ws, g_ext)) == 0
        @test _check_zero_alloc(() -> canonical_hash128!(ws, g_ext)) == 0
        @test _check_zero_alloc(() -> is_isomorphic!(ws, g_ext, g_ext)) == 0
        @test _check_zero_alloc(() -> isomorphism!(out16, ws, g_ext, g_ext)) == 0

        @test _check_zero_alloc(() -> canonicalize!(ws, g_ext, cols16)) == 0
        @test _check_zero_alloc(() -> automorphism_group!(ws, g_ext, cols16)) == 0
        @test _check_zero_alloc(() -> canonicalize_with_group!(ws, g_ext, cols16)) == 0
        @test _check_zero_alloc(() -> canonical_hash128!(ws, g_ext, cols16)) == 0
        @test _check_zero_alloc(() -> is_isomorphic!(ws, g_ext, cols16, g_ext, cols16)) == 0
        @test _check_zero_alloc(
            () -> isomorphism!(out16, ws, g_ext, cols16, g_ext, cols16)
        ) == 0
    end
    @test _check_zero_alloc(() -> is_isomorphic!(ws, sg, sdg)) == 0
    @test _check_zero_alloc(() -> is_isomorphic!(ws, sg, cols16, sdg, cols16)) == 0
    @test _check_zero_alloc(() -> isomorphism!(out16, ws, sg, sdg)) == 0
    @test _check_zero_alloc(() -> isomorphism!(out16, ws, sg, cols16, sdg, cols16)) == 0

    # DynamicCanonicalState dirty canonicalize!, automorphism_group!, canonicalize_with_group!
    # (undirected and directed)
    g_dyn = ColoredGraph(ones(Int, 16), [i => mod1(i + 1, 16) for i in 1:16])
    d_dyn = ColoredDiGraph(ones(Int, 16), [i => mod1(i + 1, 16) for i in 1:16])
    for g_init in (g_dyn, d_dyn)
        st = DynamicCanonicalState(g_init)
        for _ in 1:3
            insert_edge!(st, 1, 5)
            canonicalize!(st)
            remove_edge!(st, 1, 5)
            automorphism_group!(st)
            canonicalize_with_group!(st)
            insert_edge!(st, 1, 5)
            canonicalize_with_group!(st)
            remove_edge!(st, 1, 5)
            canonicalize!(st)
        end
        insert_edge!(st, 1, 5)
        @test (@allocated canonicalize!(st)) == 0
        @test (@allocated automorphism_group!(st)) == 0
        @test (@allocated canonicalize_with_group!(st)) == 0
        remove_edge!(st, 1, 5)
        @test (@allocated automorphism_group!(st)) == 0
        @test (@allocated canonicalize_with_group!(st)) == 0
        insert_edge!(st, 1, 5)
        @test (@allocated canonicalize_with_group!(st)) == 0
        remove_edge!(st, 1, 5)
        @test (@allocated canonicalize!(st)) == 0
    end

    # CanonicalCache promoted 1-WL-colliding bucket lookup
    rook_e = Pair{Int,Int}[
        4 * r1 + c1 + 1 => 4 * r2 + c2 + 1 for r1 in 0:3 for c1 in 0:3 for r2 in 0:3 for
        c2 in 0:3 if (4 * r1 + c1 < 4 * r2 + c2) && (r1 == r2 || c1 == c2)
    ]
    shrik_e = Pair{Int,Int}[]
    for r in 0:3, c in 0:3
        u = 4 * r + c + 1
        for (dr, dc) in ((0, 1), (0, 3), (1, 0), (3, 0), (1, 1), (3, 3))
            v = 4 * mod(r + dr, 4) + mod(c + dc, 4) + 1
            u < v && push!(shrik_e, u => v)
        end
    end
    g_rook = ColoredGraph(ones(Int, 16), rook_e)
    g_shrik = ColoredGraph(ones(Int, 16), shrik_e)
    cache = CanonicalCache{false,Int}()
    cache[g_rook] = 1
    cache[g_shrik] = 2
    @test _check_zero_alloc(() -> haskey(cache, g_rook)) == 0
    @test _check_zero_alloc(() -> haskey(cache, g_shrik)) == 0
    @test _check_zero_alloc(() -> get(cache, g_shrik, 0)) == 0

    # Directed CanonicalCache{true,Int} (promoted 1-WL-colliding directed pair)
    d_rook = ColoredDiGraph(
        ones(Int, 16), vcat(rook_e, [last(e) => first(e) for e in rook_e])
    )
    d_shrik = ColoredDiGraph(
        ones(Int, 16), vcat(shrik_e, [last(e) => first(e) for e in shrik_e])
    )
    d_shrik_rel = relabel(d_shrik, collect(16:-1:1))
    dcache = CanonicalCache{true,Int}()
    dcache[d_rook] = 10
    dcache[d_shrik] = 20
    @test _check_zero_alloc(() -> haskey(dcache, d_rook)) == 0
    @test _check_zero_alloc(() -> haskey(dcache, d_shrik_rel)) == 0
    @test _check_zero_alloc(() -> dcache[d_shrik_rel]) == 0

    # Uniform BSGS random sampling
    B = bsgs(8, [[2, 1, 3, 4, 5, 6, 7, 8], [2, 3, 4, 5, 6, 7, 8, 1]])
    rng = Xoshiro(42)
    perm_buf = zeros(Int, 8)
    @test _check_zero_alloc(() -> rand!(rng, perm_buf, B)) == 0
end

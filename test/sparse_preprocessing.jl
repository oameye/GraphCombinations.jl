using Test
using Random
using GraphCombinations

function _sp_verify_graph(
    g::GraphCombinations.ColoredMultigraph{D};
    seeds::Int=10,
    check_bsgs::Bool=true,
    check_alloc::Bool=true,
    expected_order::Union{Nothing,BigInt}=nothing,
) where {D}
    ws = CanonicalizationWorkspace()
    c0 = copy(canonicalize!(ws, g))
    cf0 = canonical_form(g, c0)
    G0 = copy(automorphism_group!(ws, g))
    cw0_v, Gw0_v = canonicalize_with_group!(ws, g)
    cw0, Gw0 = copy(cw0_v), copy(Gw0_v)
    h0 = canonical_hash128!(ws, g)

    ord = group_order(c0)
    if expected_order !== nothing
        @test ord == expected_order
    end
    @test group_order(G0) == ord
    @test group_order(cw0) == ord
    @test group_order(Gw0) == ord
    @test canonical_form(g, cw0) == cf0
    @test orbits(G0) == orbits(Gw0)

    # Every generator must be a genuine automorphism of g.
    for gen in generators(G0)
        @test relabel(g, collect(gen)) == g
    end
    for gen in generators(Gw0)
        @test relabel(g, collect(gen)) == g
    end
    if check_bsgs
        @test group_order(bsgs(G0)) == ord
        @test group_order(bsgs(Gw0)) == ord
    end

    # Relabeling invariance across random permutations.
    n = num_vertices(g)
    for s in 1:seeds
        rng = MersenneTwister(5000 + s)
        perm = randperm(rng, n)
        gr = relabel(g, perm)
        cr = copy(canonicalize!(ws, gr))
        @test canonical_form(gr, cr) == cf0
        @test group_order(cr) == ord
        Gr = copy(automorphism_group!(ws, gr))
        @test group_order(Gr) == ord
        cwr, Gwr = canonicalize_with_group!(ws, gr)
        @test canonical_form(gr, cwr) == cf0
        @test group_order(cwr) == ord
        @test group_order(Gwr) == ord
        @test canonical_hash128!(ws, gr) == h0
    end

    if check_alloc && VERSION >= v"1.11" && iszero(Base.JLOptions().code_coverage)
        canonicalize!(ws, g)
        @test (@allocated canonicalize!(ws, g)) == 0
        automorphism_group!(ws, g)
        @test (@allocated automorphism_group!(ws, g)) == 0
        canonicalize_with_group!(ws, g)
        @test (@allocated canonicalize_with_group!(ws, g)) == 0
        canonical_hash128!(ws, g)
        @test (@allocated canonical_hash128!(ws, g)) == 0
    end
    return ord
end

# Helper: attach a deterministic colored tree of `sz` vertices rooted at `root`.
function _sp_attach_tree!(
    edges::Vector{Pair{Int,Int}},
    colors::Vector{Int},
    root::Int,
    start_v::Int,
    shape::Symbol,
)::Int
    if shape === :sym_binary
        # Root -> (a, b), a -> (a1, a2), b -> (b1, b2): 6 new vertices, |Aut| = 8.
        a, b = start_v, start_v + 1
        a1, a2, b1, b2 = start_v + 2, start_v + 3, start_v + 4, start_v + 5
        push!(edges, root => a, root => b, a => a1, a => a2, b => b1, b => b2)
        colors[a] = 2
        colors[b] = 2
        colors[a1] = 3
        colors[a2] = 3
        colors[b1] = 3
        colors[b2] = 3
        return 6
    elseif shape === :asym_branch
        # Root -> (a, b), a -> c -> d, b -> e: 5 new vertices, |Aut| = 1.
        a, b, c, d, e = start_v:(start_v + 4)
        push!(edges, root => a, root => b, a => c, c => d, b => e)
        colors[a] = 2
        colors[b] = 2
        colors[c] = 3
        colors[d] = 4
        colors[e] = 3
        return 5
    elseif shape === :star3
        # 3 identical leaves of color 3: |Aut| = 6.
        for j in 0:2
            push!(edges, root => (start_v + j))
            colors[start_v + j] = 3
        end
        return 3
    else
        # 2 leaves of different colors: |Aut| = 1.
        push!(edges, root => start_v, root => (start_v + 1))
        colors[start_v] = 2
        colors[start_v + 1] = 4
        return 2
    end
end

function _sp_build_mz(k::Int)
    base_n = 2k
    n = 10 * base_n
    parities = ((0, 0, 0), (0, 1, 1), (1, 0, 1), (1, 1, 0))
    center(w, pi) = 10 * (w - 1) + pi
    port(w, p, b) = 10 * (w - 1) + 4 + 2 * (p - 1) + b + 1
    e = Pair{Int,Int}[]
    for w in 1:base_n, (pi, (s1, s2, s3)) in enumerate(parities)
        c = center(w, pi)
        push!(e, c => port(w, 1, s1), c => port(w, 2, s2), c => port(w, 3, s3))
    end
    for i in 1:k
        u = 2i - 1
        v = 2i
        next_u = 2 * mod1(i + 1, k) - 1
        for b in 0:1
            push!(e, port(u, 1, b) => port(v, 1, b))
            push!(e, port(v, 2, b) => port(next_u, 2, b))
            push!(e, port(v, 3, b) => port(next_u, 3, b))
        end
    end
    colors = Vector{Int}(undef, n)
    col = 0
    for i in 1:k
        u, v = 2i - 1, 2i
        col += 1
        colors[port(u, 1, 0)] = col
        colors[port(u, 1, 1)] = col
        col += 1
        colors[port(v, 1, 0)] = col
        colors[port(v, 1, 1)] = col
    end
    for i in 1:k
        u, v = 2i - 1, 2i
        for p in 2:3
            col += 1
            colors[port(u, p, 0)] = col
            colors[port(u, p, 1)] = col
            col += 1
            colors[port(v, p, 0)] = col
            colors[port(v, p, 1)] = col
        end
    end
    for w in 1:base_n
        col += 1
        for pi in 1:4
            colors[center(w, pi)] = col
        end
    end
    return ColoredGraph(colors, e)
end

const _SP_FRUCHT_EDGES = Pair{Int,Int}[
    1 => 2,
    2 => 3,
    3 => 4,
    4 => 5,
    5 => 6,
    6 => 7,
    7 => 1,
    1 => 8,
    2 => 8,
    3 => 9,
    4 => 10,
    5 => 10,
    6 => 11,
    7 => 11,
    8 => 12,
    9 => 10,
    9 => 12,
    11 => 12,
]

# Augmented Miyazaki graph: attaches one rigid 3-regular 12-vertex Frucht gadget via
# uniform all-1 edges to port 1 of each bridge i = 1..k. Preserves exact group order
# 2^(k+1) == group_order(mz-k) while creating exponential branching without dynamic
# component recursion.
function _sp_build_mz_aug(k::Int)
    base_n = 2k
    n0 = 10 * base_n
    parities = ((0, 0, 0), (0, 1, 1), (1, 0, 1), (1, 1, 0))
    center(w, pi) = 10 * (w - 1) + pi
    port(w, p, b) = 10 * (w - 1) + 4 + 2 * (p - 1) + b + 1
    e = Pair{Int,Int}[]
    for w in 1:base_n, (pi, (s1, s2, s3)) in enumerate(parities)
        c = center(w, pi)
        push!(e, c => port(w, 1, s1), c => port(w, 2, s2), c => port(w, 3, s3))
    end
    for i in 1:k
        u = 2i - 1
        v = 2i
        next_u = 2 * mod1(i + 1, k) - 1
        for b in 0:1
            push!(e, port(u, 1, b) => port(v, 1, b))
            push!(e, port(v, 2, b) => port(next_u, 2, b))
            push!(e, port(v, 3, b) => port(next_u, 3, b))
        end
    end
    n = n0 + 12 * k
    colors = Vector{Int}(undef, n)
    col = 0
    for i in 1:k
        u, v = 2i - 1, 2i
        col += 1
        colors[port(u, 1, 0)] = col
        colors[port(u, 1, 1)] = col
        col += 1
        colors[port(v, 1, 0)] = col
        colors[port(v, 1, 1)] = col
    end
    for i in 1:k
        u, v = 2i - 1, 2i
        for p in 2:3
            col += 1
            colors[port(u, p, 0)] = col
            colors[port(u, p, 1)] = col
            col += 1
            colors[port(v, p, 0)] = col
            colors[port(v, p, 1)] = col
        end
    end
    for w in 1:base_n
        col += 1
        for pi in 1:4
            colors[center(w, pi)] = col
        end
    end
    for i in 1:k
        col += 1
        off = n0 + 12 * (i - 1)
        for x in 1:12
            colors[off + x] = col
        end
        for (a, b) in _SP_FRUCHT_EDGES
            push!(e, (off + a) => (off + b))
        end
        for x in 1:12
            push!(e, (off + x) => port(2i - 1, 1, 0))
            push!(e, (off + x) => port(2i - 1, 1, 1))
        end
    end
    return ColoredGraph(colors, e)
end

@testset "Part 1: 2-core degree-1 tree appendage peeling" begin
    # 1. Unicyclic graphs (cycle core hits O(n) cycle solver after peeling).
    @testset "unicyclic graphs" begin
        # Symmetric C_8 with identical sym_binary trees on every vertex: |Aut| = 16 * 8^8.
        k = 8
        n = k + 6 * k
        edges = [i => mod1(i + 1, k) for i in 1:k]
        colors = ones(Int, n)
        nxt = k + 1
        for i in 1:k
            nxt += _sp_attach_tree!(edges, colors, i, nxt, :sym_binary)
        end
        _sp_verify_graph(
            ColoredGraph(colors, edges); expected_order=BigInt(2 * k) * BigInt(8)^k
        )

        # Colored C_10 with alternating tree shapes: period 2, palindromic -> |Aut(K)| = 10.
        k = 10
        n = k + 5 * 6 + 5 * 3
        edges = [i => mod1(i + 1, k) for i in 1:k]
        colors = ones(Int, n)
        nxt = k + 1
        for i in 1:k
            shape = isodd(i) ? :sym_binary : :star3
            nxt += _sp_attach_tree!(edges, colors, i, nxt, shape)
        end
        _sp_verify_graph(
            ColoredGraph(colors, edges);
            expected_order=BigInt(10) * BigInt(8)^5 * BigInt(6)^5,
        )
    end

    # 2. Cliques + colored trees (including large core triggering twin quotient on K).
    @testset "cliques and twin-rich cores with trees" begin
        # K_6 with 3 sym_binary trees and 3 star3 trees: |Aut| = 3! * 3! * 8^3 * 6^3.
        k = 6
        n = k + 3 * 6 + 3 * 3
        edges = [i => j for i in 1:k for j in (i + 1):k]
        colors = ones(Int, n)
        nxt = k + 1
        for i in 1:3
            nxt += _sp_attach_tree!(edges, colors, i, nxt, :sym_binary)
        end
        for i in 4:6
            nxt += _sp_attach_tree!(edges, colors, i, nxt, :star3)
        end
        _sp_verify_graph(
            ColoredGraph(colors, edges);
            expected_order=BigInt(36) * BigInt(8)^3 * BigInt(6)^3,
        )

        # K_{140} with 1 leaf per vertex (n = 280): twin-free before peeling, then K = K_{140}
        # triggers twin quotienting with q = 1 (exact order 140!).
        k = 140
        n = 2 * k
        edges = [i => j for i in 1:k for j in (i + 1):k]
        for i in 1:k
            push!(edges, i => (k + i))
        end
        _sp_verify_graph(
            ColoredGraph(n, edges);
            seeds=5,
            check_bsgs=false,
            expected_order=factorial(BigInt(k)),
        )

        # Twin-rich K_{12,12} core with attached colored trees.
        a_sz = 12
        k = 2 * a_sz
        n = k + 8 * 3 + 4 * 2
        edges = [i => (a_sz + j) for i in 1:a_sz for j in 1:a_sz]
        colors = [i <= a_sz ? 1 : 2 for i in 1:n]
        nxt = k + 1
        for i in 1:8
            nxt += _sp_attach_tree!(edges, colors, i, nxt, :star3)
        end
        for i in 13:16
            nxt += _sp_attach_tree!(edges, colors, i, nxt, :asym_2)
        end
        expected =
            factorial(BigInt(8)) *
            factorial(BigInt(4)) *
            factorial(BigInt(4)) *
            factorial(BigInt(8)) *
            BigInt(6)^8
        _sp_verify_graph(ColoredGraph(colors, edges); expected_order=expected)
    end

    # 3. Petersen graph + symmetric and asymmetric trees.
    @testset "Petersen and hypercube cores with trees" begin
        pet_edges = Pair{Int,Int}[]
        for v in 1:5
            push!(pet_edges, v => mod1(v + 1, 5))
            push!(pet_edges, v => (5 + v))
            push!(pet_edges, (5 + v) => (5 + mod1(v + 2, 5)))
        end
        # Attach identical sym_binary trees to all 10 Petersen vertices: |Aut| = 120 * 8^10.
        n = 10 + 10 * 6
        edges = copy(pet_edges)
        colors = ones(Int, n)
        nxt = 11
        for v in 1:10
            nxt += _sp_attach_tree!(edges, colors, v, nxt, :sym_binary)
        end
        _sp_verify_graph(
            ColoredGraph(colors, edges); expected_order=BigInt(120) * BigInt(8)^10
        )

        # Attach asymmetric trees to vertices 1..5 and star3 to 6..10.
        n2 = 10 + 5 * 5 + 5 * 3
        edges2 = copy(pet_edges)
        colors2 = ones(Int, n2)
        nxt = 11
        for v in 1:5
            nxt += _sp_attach_tree!(edges2, colors2, v, nxt, :asym_branch)
        end
        for v in 6:10
            nxt += _sp_attach_tree!(edges2, colors2, v, nxt, :star3)
        end
        _sp_verify_graph(
            ColoredGraph(colors2, edges2); expected_order=BigInt(10) * BigInt(6)^5
        )

        # Hypercube Q_4 (16 vertices, |Aut| = 384) + identical star3 trees on all 16 vertices.
        q_edges = Pair{Int,Int}[]
        for v in 0:15, b in 0:3
            w = v ⊻ (1 << b)
            v < w && push!(q_edges, (v + 1) => (w + 1))
        end
        nq = 16 + 16 * 3
        colors_q = ones(Int, nq)
        nxt = 17
        for v in 1:16
            nxt += _sp_attach_tree!(q_edges, colors_q, v, nxt, :star3)
        end
        _sp_verify_graph(
            ColoredGraph(colors_q, q_edges); expected_order=BigInt(384) * BigInt(6)^16
        )
    end

    # 4. Random cores + random colored trees (n = 30..300), self-loop guard, and large peel -> strip.
    @testset "random cores, threshold, self-loop guard, and peel-to-strip" begin
        for (k, n, seed) in ((12, 36, 11), (25, 90, 22), (40, 220, 33), (60, 300, 44))
            rng = MersenneTwister(seed)
            edges = Pair{Int,Int}[]
            for i in 1:k
                push!(edges, i => mod1(i + 1, k))
                push!(edges, i => mod1(i + 3, k))
            end
            for v in (k + 1):n
                push!(edges, rand(rng, 1:(v - 1)) => v)
            end
            colors = [mod1(rand(rng, 1:4), 4) for _ in 1:n]
            _sp_verify_graph(ColoredGraph(colors, edges); seeds=10)
        end

        # Self-loop on core vertex + 25 leaves must bypass peeling cleanly.
        edges_loop = [1 => 2, 2 => 3, 3 => 1, 1 => 1]
        for v in 4:28
            push!(edges_loop, mod1(v, 3) => v)
        end
        _sp_verify_graph(ColoredGraph(28, edges_loop); seeds=10)

        # Large 2-core (|K| = 540 with backbone singletons) + 120 tree vertices (n = 660):
        # hits 2-core peeling first, then root 1-WL singleton stripping on K.
        k = 540
        n_r = 40
        n_s = k - n_r
        edges_big = Pair{Int,Int}[]
        for i in 1:n_s
            push!(edges_big, i => mod1(i + 1, n_s))
        end
        for i in 1:3:(n_s - 5)
            push!(edges_big, i => (i + 3 + mod(i, 3)))
        end
        for b in 0:(div(n_r, 4) - 1)
            base = n_s + 4 * b
            hub = mod1(b * 5 + 3, n_s)
            push!(
                edges_big,
                hub => (base + 1),
                hub => (base + 2),
                (base + 1) => (base + 3),
                (base + 2) => (base + 3),
                (base + 1) => (base + 4),
                (base + 2) => (base + 4),
            )
        end
        n_tot = k + 120
        rng = MersenneTwister(99)
        for v in (k + 1):n_tot
            push!(edges_big, rand(rng, 1:(v - 1)) => v)
        end
        colors_big = ones(Int, n_tot)
        colors_big[1] = 2
        _sp_verify_graph(ColoredGraph(colors_big, edges_big); seeds=10)
    end
end

@testset "Part 2: Root 1-WL singleton-cell stripping" begin
    # Helper: asymmetric backbone of size n_s with connected or disconnected symmetric R.
    function _build_hub_graph(
        n_s::Int, n_r::Int; directed::Bool=false, connected_R::Bool=false, loops::Bool=false
    )
        n = n_s + n_r
        edges = Pair{Int,Int}[]
        for i in 1:(n_s - 1)
            push!(edges, i => (i + 1))
        end
        for i in 1:3:(n_s - 5)
            push!(edges, i => (i + 3 + mod(i, 3)))
        end
        colors = ones(Int, n)
        colors[1] = 2
        if !connected_R
            for b in 0:(div(n_r, 4) - 1)
                base = n_s + 4 * b
                hub = mod1(b * 3 + 2, n_s)
                push!(
                    edges,
                    hub => (base + 1),
                    hub => (base + 2),
                    (base + 1) => (base + 3),
                    (base + 2) => (base + 3),
                    (base + 1) => (base + 4),
                    (base + 2) => (base + 4),
                )
            end
        else
            # Connected R: symmetric cycle C_{n_r} connected uniformly to hub 2.
            for i in 1:n_r
                u = n_s + i
                v = n_s + mod1(i + 1, n_r)
                push!(edges, u => v)
                push!(edges, 2 => u)
            end
        end
        if loops
            push!(edges, 1 => 1)
            for i in 1:n_r
                push!(edges, (n_s + i) => (n_s + i))
            end
        end
        return directed ? ColoredDiGraph(colors, edges) : ColoredGraph(colors, edges)
    end

    # 1. Undirected: disconnecting R (n = 800, |R| = 160 -> many small components).
    g_disc = _build_hub_graph(640, 160; directed=false, connected_R=false)
    _sp_verify_graph(g_disc; seeds=10, expected_order=BigInt(4)^40)

    # 2. Undirected: connected R with |R| <= 512 (drops into Packed / structural cycle!).
    g_conn_small = _build_hub_graph(560, 100; directed=false, connected_R=true)
    _sp_verify_graph(g_conn_small; seeds=10, expected_order=BigInt(200))

    # 3. Undirected: connected R with |R| > 512 and |S| >= max(32, n >> 2) (stays sparse).
    g_conn_big = _build_hub_graph(450, 550; directed=false, connected_R=true)
    _sp_verify_graph(g_conn_big; seeds=10, expected_order=BigInt(1100))

    # 4. Directed: disconnecting R and connected R, plus self-loops on S and R.
    g_dir_disc = _build_hub_graph(540, 120; directed=true, connected_R=false)
    _sp_verify_graph(g_dir_disc; seeds=10, expected_order=BigInt(4)^30)

    g_dir_conn = _build_hub_graph(540, 80; directed=true, connected_R=true, loops=true)
    _sp_verify_graph(g_dir_conn; seeds=10, expected_order=BigInt(80))

    # 5. Root 1-WL discrete graph (n = 600, n_R == 0 fast path).
    edges_rig = [i => (i + 1) for i in 1:599]
    for i in 1:3:594
        push!(edges_rig, i => (i + 3 + mod(i, 3)))
    end
    colors_rig = ones(Int, 600)
    colors_rig[1] = 2
    _sp_verify_graph(
        ColoredGraph(colors_rig, edges_rig); seeds=10, expected_order=BigInt(1)
    )
    _sp_verify_graph(
        ColoredDiGraph(colors_rig, edges_rig); seeds=10, expected_order=BigInt(1)
    )

    # 6. Stripping exposes degree-1 tree appendages in G[R] (strip -> 2-core peel!).
    n_s = 500
    k_c = 12
    n_t = 60
    n_tot = n_s + k_c + n_t
    edges_st = Pair{Int,Int}[]
    for i in 1:(n_s - 1)
        push!(edges_st, i => (i + 1))
    end
    for i in 1:3:(n_s - 5)
        push!(edges_st, i => (i + 3 + mod(i, 3)))
    end
    for i in 1:k_c
        u = n_s + i
        v = n_s + mod1(i + 1, k_c)
        push!(edges_st, u => v, 2 => u)
    end
    # Attach a 5-vertex symmetric tree to each cycle vertex in R.
    nxt = n_s + k_c + 1
    for i in 1:k_c
        r = n_s + i
        a, b = nxt, nxt + 1
        c1, c2, c3 = nxt + 2, nxt + 3, nxt + 4
        push!(edges_st, r => a, r => b, a => c1, a => c2, b => c3)
        nxt += 5
    end
    colors_st = ones(Int, n_tot)
    colors_st[1] = 2
    _sp_verify_graph(
        ColoredGraph(colors_st, edges_st);
        seeds=10,
        expected_order=BigInt(2 * k_c) * BigInt(2)^k_c,
    )
end

@testset "Part 3: Dynamic component recursion in sparse search" begin
    # 1. Miyazaki and augmented Miyazaki graphs (mz-20, mz-aug-20, mz-aug-30, mz-aug-50).
    @testset "Miyazaki and mz-aug" begin
        g_mz20 = _sp_build_mz(20)
        ord_mz20 = _sp_verify_graph(g_mz20; seeds=10, expected_order=BigInt(2)^21)

        g_aug20 = _sp_build_mz_aug(20)
        ord_aug20 = _sp_verify_graph(g_aug20; seeds=10, expected_order=ord_mz20)
        @test ord_aug20 == ord_mz20

        g_aug30 = _sp_build_mz_aug(30)
        _sp_verify_graph(g_aug30; seeds=10, expected_order=BigInt(2)^31)

        g_aug50 = _sp_build_mz_aug(50)
        _sp_verify_graph(g_aug50; seeds=10, check_bsgs=false, expected_order=BigInt(2)^51)
    end

    # 2. Deep decoupling at depth >= 2 (connected active cell graph at root, splits at depth 2).
    @testset "deep decoupling and mixed-branch ordering" begin
        # Two copies of Petersen + two copies of Frucht connected via a 2-vertex bridge pair
        # (u1, u2) so at depth 1 the active cell graph is 1 connected component, and
        # individualizing u1 or u2 turns the bridge into singletons and decouples the 4 gadgets!
        # Put n > 512 via a uniform rigid ring or build with k copies to enter sparse queue.
        # Even better: build n = 600 with 40 copies of a 12-vertex Frucht + 10-vertex Petersen
        # where bridge cell B = {1, 2} has partial edges to every gadget's port pair, or:
        # Build a clean 540-vertex graph:
        #   - Bridge cell B = {1, 2} (color 1)
        #   - 20 pairs of (port_i = {p0, p1} coupled 1-to-1 with B, plus 12-vertex Frucht_i
        #     coupled uniformly to p0 & p1, plus 10-vertex Petersen_i coupled uniformly to p0 & p1)
        #   Wait: at depth 1, B -> port_i is a matching (1-to-1 -> coupled!). So B is coupled to
        #   ALL 20 port_i's, and port_i is coupled to Frucht_i? Wait: if Frucht_i connects to ONLY
        #   p0 (1 of the 2 vertices in port_i), then deg(Frucht_i, port_i) = 1 < 2 -> COUPLED at depth 1!
        #   Once B is individualized at depth 2, every port_i splits into two singletons {p0} and {p1},
        #   so ALL 20 Frucht_i and ALL 20 Petersen_i DECOUPLE at depth 2 into 40 independent components!!
        k = 12
        # 2 bridge vertices + k * (2 port + 12 Frucht + 10 Petersen) = 2 + 24*k.
        # Choose k = 22 -> n = 530 (> 512, enters sparse queue, 0 root singletons!).
        k = 22
        n = 2 + 24 * k
        edges = Pair{Int,Int}[]
        colors = Vector{Int}(undef, n)
        colors[1] = 1
        colors[2] = 1
        pet_edges = Pair{Int,Int}[]
        for v in 1:5
            push!(
                pet_edges,
                v => mod1(v + 1, 5),
                v => (5 + v),
                (5 + v) => (5 + mod1(v + 2, 5)),
            )
        end
        col = 1
        for i in 1:k
            off = 2 + 24 * (i - 1)
            p0, p1 = off + 1, off + 2
            col += 1
            colors[p0] = col
            colors[p1] = col
            # Matching between bridge {1, 2} and {p0, p1}
            push!(edges, 1 => p0, 2 => p1)
            # Frucht_i attached uniformly to p0 ONLY (coupled at depth 1, decoupled at depth 2!)
            col += 1
            f_off = off + 2
            for x in 1:12
                colors[f_off + x] = col
                push!(edges, p0 => (f_off + x))
            end
            for (a, b) in _SP_FRUCHT_EDGES
                push!(edges, (f_off + a) => (f_off + b))
            end
            # Petersen_i attached uniformly to p1 ONLY (coupled at depth 1, decoupled at depth 2!)
            col += 1
            pe_off = off + 14
            for x in 1:10
                colors[pe_off + x] = col
                push!(edges, p1 => (pe_off + x))
            end
            for (a, b) in pet_edges
                push!(edges, (pe_off + a) => (pe_off + b))
            end
        end
        # Note: swapping bridge {1, 2} swaps p0 <-> p1, which cannot map Frucht to Petersen (different colors),
        # so bridge {1, 2} is actually asymmetric? Wait: p0 has deg 13, p1 has deg 11 -> 1-WL splits {p0, p1}
        # at root! To keep {p0, p1} in the SAME cell at root, attach 2 copies of the SAME 12-vertex gadget
        # (e.g. Frucht on p0 AND Frucht on p1, or Petersen on p0 AND Petersen on p1) with the SAME color!
        edges2 = Pair{Int,Int}[]
        k2 = 20
        # 2 bridge + 20 * (2 port + 12 + 12) = 522 vertices (> 512, 0 root singletons!).
        n2 = 2 + 26 * k2
        colors2 = Vector{Int}(undef, n2)
        colors2[1] = 1
        colors2[2] = 1
        col = 1
        for i in 1:k2
            off = 2 + 26 * (i - 1)
            p0, p1 = off + 1, off + 2
            col += 1
            colors2[p0] = col
            colors2[p1] = col
            push!(edges2, 1 => p0, 2 => p1)
            col += 1
            f0 = off + 2
            f1 = off + 14
            for x in 1:12
                colors2[f0 + x] = col
                colors2[f1 + x] = col
                push!(edges2, p0 => (f0 + x), p1 => (f1 + x))
            end
            for (a, b) in _SP_FRUCHT_EDGES
                push!(edges2, (f0 + a) => (f0 + b), (f1 + a) => (f1 + b))
            end
        end
        # At root: 0 singletons, 1 connected active cell component!
        # Individualizing 1 (or 2) splits all {p0, p1} and decouples into 40 independent Frucht components!
        # Exact group order = 2 (the global bridge flip swapping 1<->2 and f0<->f1 on all k2 pairs).
        _sp_verify_graph(ColoredGraph(colors2, edges2); seeds=10, expected_order=BigInt(2))

        # Mixed-branch adversarial test: root target cell has 4 vertices in 2 non-isomorphic
        # orbits ({1, 2} vs {3, 4}), all color 1 and forming K_4, with identical color degrees.
        # Side A has k_m = 4 port pairs in 2 disjoint 2-cycles (decouples when individualized),
        # while Side B has k_m = 4 port pairs in 1 4-cycle. Each port carries a 32-vertex
        # 3-regular rigid gadget so n = 532 > 512 (sparse queue, 0 root singletons).
        rigid32_edges = Pair{Int,Int}[i => mod1(i + 1, 32) for i in 1:32]
        for (a, b) in (
            (1, 4),
            (2, 7),
            (3, 11),
            (5, 14),
            (6, 18),
            (8, 21),
            (9, 25),
            (10, 28),
            (12, 31),
            (13, 20),
            (15, 24),
            (16, 29),
            (17, 26),
            (19, 30),
            (22, 32),
            (23, 27),
        )
            push!(rigid32_edges, a => b)
        end
        k_m = 4
        n_m = 4 + 2 * (66 * k_m)
        e_m = Pair{Int,Int}[1 => 2, 3 => 4, 1 => 3, 1 => 4, 2 => 3, 2 => 4]
        c_m = Vector{Int}(undef, n_m)
        c_m[1] = 1
        c_m[2] = 1
        c_m[3] = 1
        c_m[4] = 1
        base_a = 4
        for i in 1:k_m
            off = base_a + 66 * (i - 1)
            p0, p1 = off + 1, off + 2
            c_m[p0] = 2
            c_m[p1] = 2
            push!(e_m, 1 => p0, 2 => p1)
            f0, f1 = off + 2, off + 34
            for x in 1:32
                c_m[f0 + x] = 3
                c_m[f1 + x] = 3
                push!(e_m, p0 => (f0 + x), p1 => (f1 + x))
            end
            for (a, b) in rigid32_edges
                push!(e_m, (f0 + a) => (f0 + b), (f1 + a) => (f1 + b))
            end
        end
        for j in 1:div(k_m, 2)
            o1 = base_a + 66 * (2j - 2)
            o2 = base_a + 66 * (2j - 1)
            push!(e_m, (o1 + 1) => (o2 + 1), (o1 + 2) => (o2 + 2))
            push!(e_m, (o1 + 1) => (o2 + 2), (o1 + 2) => (o2 + 1))
        end
        base_b = 4 + 66 * k_m
        for i in 1:k_m
            off = base_b + 66 * (i - 1)
            p0, p1 = off + 1, off + 2
            c_m[p0] = 2
            c_m[p1] = 2
            push!(e_m, 3 => p0, 4 => p1)
            f0, f1 = off + 2, off + 34
            for x in 1:32
                c_m[f0 + x] = 3
                c_m[f1 + x] = 3
                push!(e_m, p0 => (f0 + x), p1 => (f1 + x))
            end
            for (a, b) in rigid32_edges
                push!(e_m, (f0 + a) => (f0 + b), (f1 + a) => (f1 + b))
            end
        end
        for i in 1:k_m
            o1 = base_b + 66 * (i - 1)
            o2 = base_b + 66 * mod(i, k_m)
            push!(e_m, (o1 + 1) => (o2 + 1), (o1 + 2) => (o2 + 2))
        end
        _sp_verify_graph(ColoredGraph(c_m, e_m); seeds=10, expected_order=BigInt(2048))

        # Same construction with Petersen instead of Frucht on 15 pairs + 20 Frucht pairs:
        # Huge group order overflowing Int64: 2 * (120^2)^15 = 2 * 120^30!
        k_pet = 12
        n_ovf = 2 + 22 * k_pet + 14 * 20
        edges_ovf = Pair{Int,Int}[]
        colors_ovf = Vector{Int}(undef, n_ovf)
        colors_ovf[1] = 1
        colors_ovf[2] = 1
        col = 1
        cur = 2
        for i in 1:k_pet
            p0, p1 = cur + 1, cur + 2
            col += 1
            colors_ovf[p0] = col
            colors_ovf[p1] = col
            push!(edges_ovf, 1 => p0, 2 => p1)
            col += 1
            a0 = cur + 2
            a1 = cur + 12
            for x in 1:10
                colors_ovf[a0 + x] = col
                colors_ovf[a1 + x] = col
                push!(edges_ovf, p0 => (a0 + x), p1 => (a1 + x))
            end
            for (a, b) in pet_edges
                push!(edges_ovf, (a0 + a) => (a0 + b), (a1 + a) => (a1 + b))
            end
            cur += 22
        end
        for i in 1:20
            p0, p1 = cur + 1, cur + 2
            col += 1
            colors_ovf[p0] = col
            colors_ovf[p1] = col
            push!(edges_ovf, 1 => p0, 2 => p1)
            col += 1
            f0 = cur + 2
            for x in 1:12
                colors_ovf[f0 + x] = col
                push!(edges_ovf, p0 => (f0 + x), p1 => (f0 + x))
            end
            for (a, b) in _SP_FRUCHT_EDGES
                push!(edges_ovf, (f0 + a) => (f0 + b))
            end
            cur += 14
        end
        _sp_verify_graph(
            ColoredGraph(colors_ovf, edges_ovf);
            seeds=10,
            check_bsgs=false,
            expected_order=BigInt(2) * BigInt(120)^(2 * k_pet),
        )
    end

    # 3. Directed decoupled graphs (root-decoupled and depth-2-decoupled) + nested recursion.
    @testset "directed decoupled and nested recursive decoupling" begin
        # Directed bridge {1, 2} coupled via directed edges to 20 pairs of 12-vertex directed
        # asymmetric 3-out/3-in regular gadgets + 10-vertex directed cycles: n = 522 (> 512).
        # Build a 12-vertex 2-regular directed rigid gadget (cycle 1..12 + asymmetric chords).
        dir_rigid = Pair{Int,Int}[
            1 => 2,
            2 => 3,
            3 => 4,
            4 => 5,
            5 => 6,
            6 => 7,
            7 => 8,
            8 => 9,
            9 => 10,
            10 => 11,
            11 => 12,
            12 => 1,
            1 => 3,
            2 => 5,
            3 => 7,
            4 => 9,
            5 => 10,
            6 => 11,
            7 => 12,
            8 => 1,
            9 => 2,
            10 => 4,
            11 => 6,
            12 => 8,
        ]
        # Verify out-deg == 2 and in-deg == 2 for every vertex in dir_rigid.
        k_d = 20
        n_d = 2 + 26 * k_d
        e_d = Pair{Int,Int}[]
        c_d = Vector{Int}(undef, n_d)
        c_d[1] = 1
        c_d[2] = 1
        col = 1
        for i in 1:k_d
            off = 2 + 26 * (i - 1)
            p0, p1 = off + 1, off + 2
            col += 1
            c_d[p0] = col
            c_d[p1] = col
            push!(e_d, 1 => p0, 2 => p1)
            col += 1
            f0 = off + 2
            f1 = off + 14
            for x in 1:12
                c_d[f0 + x] = col
                c_d[f1 + x] = col
                push!(e_d, p0 => (f0 + x), p1 => (f1 + x))
            end
            for (a, b) in dir_rigid
                push!(e_d, (f0 + a) => (f0 + b), (f1 + a) => (f1 + b))
            end
        end
        _sp_verify_graph(ColoredDiGraph(c_d, e_d); seeds=10, expected_order=BigInt(2))

        # Nested recursive decoupling: root decouples into 2 halves (joined uniformly to a
        # 2-vertex root pair? No, 2 bridge pairs B1, B2 each coupled to 10 Frucht pairs, joined
        # uniformly between B1 and B2 -> root splits into 2 components H1 (B1 + 10 pairs) and
        # H2 (B2 + 10 pairs), and INSIDE EACH of H1 and H2, individualizing B_j splits H_j
        # recursively into 20 Frucht sub-components!!).
        n_nest = 2 * (2 + 26 * 10)
        e_nest = Pair{Int,Int}[]
        c_nest = Vector{Int}(undef, n_nest)
        col = 0
        for h in 0:1
            base_h = h * (2 + 26 * 10)
            b1, b2 = base_h + 1, base_h + 2
            col += 1
            c_nest[b1] = col
            c_nest[b2] = col
            for i in 1:10
                off = base_h + 2 + 26 * (i - 1)
                p0, p1 = off + 1, off + 2
                col += 1
                c_nest[p0] = col
                c_nest[p1] = col
                push!(e_nest, b1 => p0, b2 => p1)
                col += 1
                f0 = off + 2
                f1 = off + 14
                for x in 1:12
                    c_nest[f0 + x] = col
                    c_nest[f1 + x] = col
                    push!(e_nest, p0 => (f0 + x), p1 => (f1 + x))
                end
                for (a, b) in _SP_FRUCHT_EDGES
                    push!(e_nest, (f0 + a) => (f0 + b), (f1 + a) => (f1 + b))
                end
            end
        end
        # Connect the two halves via ALL-1 edges between B1={1,2} and B2={263,264} so graph is
        # connected, 0 root singletons, root decouples into 2 halves, each half decouples at depth 2!
        for u in 1:2, v in 263:264
            push!(e_nest, u => v)
        end
        _sp_verify_graph(ColoredGraph(c_nest, e_nest); seeds=10, expected_order=BigInt(4))
    end

    # 4. Edge-colored decoupled graph (Tier 2 sparse queue, max_label = 3).
    @testset "edge-colored decoupled sparse queue" begin
        # 24 Frucht gadgets (288 vertices, b = 2 layers -> b * n = 576 > 512 -> Tier 2 sparse queue!)
        # joined sequentially by uniform color-2/color-3 complete bipartite links.
        k_ec = 24
        n_ec = 12 * k_ec
        ec_edges = Tuple{Int,Int,Int}[]
        ec_colors = Vector{Int}(undef, n_ec)
        for i in 1:k_ec
            off = 12 * (i - 1)
            for x in 1:12
                ec_colors[off + x] = i
            end
            for (idx, (a, b)) in enumerate(_SP_FRUCHT_EDGES)
                # Keep Frucht regular by coloring all internal Frucht edges with edge color 1.
                push!(ec_edges, (off + a, off + b, 1))
            end
            if i < k_ec
                nxt_off = 12 * i
                ec_link = isodd(i) ? 2 : 3
                for x in 1:12, y in 1:12
                    push!(ec_edges, (off + x, nxt_off + y, ec_link))
                end
            end
        end
        _sp_verify_graph(
            ColoredGraph(ec_colors, ec_edges); seeds=10, expected_order=BigInt(1)
        )
    end
end

@testset "Part 4: P0 regressions and sparse/packed/structural coverage paths" begin
    # P0-C1: n = 15 twin-transposition graphs (multiple twin pairs & twin triples in one target cell).
    @testset "P0-C1 twin transposition recording" begin
        # C_5 blown up with 3 false twins per vertex (n = 15, single target cell, 5 twin triples).
        e_blow = Pair{Int,Int}[]
        for blk in 0:4
            nxt = mod(blk + 1, 5)
            for i in 1:3, j in 1:3
                push!(e_blow, (3 * blk + i) => (3 * nxt + j))
            end
        end
        g_blow = ColoredGraph(15, e_blow)
        exp_blow = BigInt(10) * BigInt(6)^5
        _sp_verify_graph(g_blow; seeds=10, expected_order=exp_blow)
        G_blow = automorphism_group(g_blow)
        @test vertex_orbits(G_blow) == [collect(1:15)]
        @test group_order(bsgs(G_blow)) == exp_blow
        st_blow = DynamicCanonicalState(g_blow)
        r_blow = symmetry_factor_ratio(st_blow, 1, 2; add=true)
        g_blow_plus = ColoredGraph(15, vcat(e_blow, [1 => 2]))
        @test r_blow == symmetry_factor(g_blow_plus) // symmetry_factor(g_blow)

        # Rigid Frucht (1..12) + twin triple (13, 14, 15) attached to vertices 1, 2, 3 (n = 15).
        # With the compound-loop break bug, (13, 14) broke out before recording (13, 15).
        e_ft = copy(_SP_FRUCHT_EDGES)
        for t in 13:15, u in 1:3
            push!(e_ft, u => t)
        end
        c_ft = vcat(ones(Int, 12), [2, 2, 2])
        g_ft = ColoredGraph(c_ft, e_ft)
        _sp_verify_graph(g_ft; seeds=10, expected_order=BigInt(6))
        G_ft = automorphism_group(g_ft)
        @test [13, 14, 15] in vertex_orbits(G_ft)
        @test group_order(bsgs(G_ft)) == BigInt(6)
        cw_ft, Gw_ft = canonicalize_with_group(g_ft)
        @test group_order(cw_ft) == 6 && group_order(Gw_ft) == 6
        @test group_order(bsgs(Gw_ft)) == 6
        st_ft = DynamicCanonicalState(g_ft)
        r_ft = symmetry_factor_ratio(st_ft, 13, 14; add=true)
        g_ft_plus = ColoredGraph(c_ft, vcat(e_ft, [13 => 14]))
        @test r_ft == symmetry_factor(g_ft_plus) // symmetry_factor(g_ft)
    end

    # P0-C2: _comp_dfs! orbit/twin pruning order mismatch on decoupled components with twins.
    @testset "P0-C2 decoupled component orbit/twin ordering" begin
        # n = 133: two distinct-colored C_4 components (each with false twins) coupled uniformly
        # to a rigid 125-vertex cycle backbone -> sparse queue, 2 decoupled components, |Aut| = 64.
        e_133 = Pair{Int,Int}[
            1 => 2, 2 => 3, 3 => 4, 4 => 1, 5 => 6, 6 => 7, 7 => 8, 8 => 5
        ]
        for i in 0:124
            push!(e_133, (9 + i) => (9 + mod(i + 1, 125)))
        end
        for v in 1:8
            push!(e_133, 9 => v)
        end
        c_133 = vcat(fill(1, 4), fill(2, 4), [3, 4], fill(5, 123))
        g_133 = ColoredGraph(c_133, e_133)
        ws = CanonicalizationWorkspace()
        cf_133 = canonical_form(g_133)
        h_133 = canonical_hash128(g_133)
        G_133 = automorphism_group(g_133)
        @test group_order(G_133) == 64
        @test group_order(bsgs(G_133)) == 64
        for s in 1:30
            perm = randperm(MersenneTwister(9100 + s), 133)
            gr = relabel(g_133, perm)
            cr = copy(canonicalize!(ws, gr))
            @test canonical_form(gr, cr) == cf_133
            @test group_order(cr) == 64
            @test canonical_hash128!(ws, gr) == h_133
            @test is_isomorphic!(ws, g_133, gr)
            Gr = copy(automorphism_group!(ws, gr))
            @test group_order(Gr) == 64
            @test group_order(bsgs(Gr)) == 64
        end

        # n = 139: 12-vertex gadget (with twins + multiple orbits in one 1-WL cell) + K_2
        # decoupled via a rigid 125-vertex cycle backbone (12 + 2 + 125 = 139).
        # Gadget12: vertices 1..4 form C_4, 5..8 form C_4, 9..12 form K_{2,2} joined by
        # matching to 1..4 and 5..8, with 1..4 & 5..8 sharing color 1 and 9..12 color 2.
        e_139 = Pair{Int,Int}[
            1 => 2,
            2 => 3,
            3 => 4,
            4 => 1,
            5 => 6,
            6 => 7,
            7 => 8,
            8 => 5,
            9 => 10,
            10 => 11,
            11 => 12,
            12 => 9,
            1 => 9,
            2 => 10,
            3 => 11,
            4 => 12,
            5 => 9,
            6 => 10,
            7 => 11,
            8 => 12,
            13 => 14,
        ]
        for i in 0:124
            push!(e_139, (15 + i) => (15 + mod(i + 1, 125)))
        end
        for v in 1:14
            push!(e_139, 15 => v)
        end
        c_139 = vcat(fill(1, 8), fill(2, 4), fill(3, 2), [4, 5], fill(6, 123))
        g_139 = ColoredGraph(c_139, e_139)
        cf_139 = canonical_form(g_139)
        h_139 = canonical_hash128(g_139)
        G_139 = automorphism_group(g_139)
        ord_139 = group_order(G_139)
        @test ord_139 == group_order(bsgs(G_139))
        for s in 1:30
            perm = randperm(MersenneTwister(9200 + s), 139)
            gr = relabel(g_139, perm)
            cr = copy(canonicalize!(ws, gr))
            @test canonical_form(gr, cr) == cf_139
            @test group_order(cr) == ord_139
            @test canonical_hash128!(ws, gr) == h_139
            @test is_isomorphic!(ws, g_139, gr)
            Gr = copy(automorphism_group!(ws, gr))
            @test group_order(Gr) == ord_139
            @test group_order(bsgs(Gr)) == ord_139
        end
    end

    # Critical coverage path 1: _sort_children_by_id! median-of-3 quicksort (hi - lo > 16).
    @testset "structural _sort_children_by_id! quicksort (>16 children)" begin
        # Hub tree with 26 distinct colored children (n = 27).
        n_hub = 27
        e_hub = [1 => v for v in 2:n_hub]
        c_hub = vcat([1], collect(2:n_hub))
        _sp_verify_graph(ColoredGraph(c_hub, e_hub); seeds=10, expected_order=BigInt(1))

        # Hub tree with 26 children of mixed duplicate/distinct colors (4 pairs + 18 distinct).
        c_hub_mix = vcat([1], [2, 2, 3, 3, 4, 4, 5, 5], collect(6:23))
        _sp_verify_graph(
            ColoredGraph(c_hub_mix, e_hub); seeds=10, expected_order=BigInt(16)
        )

        # 2-core appendage (K_4 core + 24 distinct colored children on vertex 1, n = 28 >= 19).
        e_k4_ch = Pair{Int,Int}[i => j for i in 1:4 for j in (i + 1):4]
        for v in 5:28
            push!(e_k4_ch, 1 => v)
        end
        c_k4_ch = vcat(ones(Int, 4), collect(2:25))
        _sp_verify_graph(ColoredGraph(c_k4_ch, e_k4_ch); seeds=10, expected_order=BigInt(6))
    end

    # Critical coverage path 3: sparse-queue _directed_leaf_compare/_directed_leaf_hash,
    # Bit512 _pb_leaf_compare, directed Bit256/Bit512 _pb_is_automorphism_words,
    # and fused degree counting-sort root refinement (n = 530 uncolored simple non-regular).
    @testset "sparse leaf compare/hash, Bit256/Bit512 packed, and n=530 degree counting sort" begin
        # Sparse-queue _directed_leaf_compare & _directed_leaf_hash:
        # Rook(4) (16v, 48e) and Shrikhande (16v, 48e) share 1-WL signatures; attach all vertices
        # of Rook(4) to bridge vertex 1 and all of Shrikhande to bridge vertex 2, plus a rigid
        # 104-vertex cycle so n = 138, 2m <= 4n -> sparse queue directly!
        e_rs = Pair{Int,Int}[1 => 2]
        # Rook(4) on 3..18
        r_idx(r, c) = 2 + 4 * (r - 1) + c
        for r1 in 1:4, c1 in 1:4, r2 in 1:4, c2 in 1:4
            ((r1 == r2 && c1 < c2) || (c1 == c2 && r1 < r2)) &&
                push!(e_rs, r_idx(r1, c1) => r_idx(r2, c2))
        end
        for v in 3:18
            push!(e_rs, 1 => v)
        end
        # Shrikhande on 19..34
        sh_edges = Set{Tuple{Int,Int}}()
        for r in 0:3, c in 0:3
            u = 18 + 4 * r + c + 1
            for (dr, dc) in ((1, 0), (0, 1), (1, 1))
                v = 18 + 4 * mod(r + dr, 4) + mod(c + dc, 4) + 1
                push!(sh_edges, u < v ? (u, v) : (v, u))
            end
        end
        for (u, v) in sh_edges
            push!(e_rs, u => v)
        end
        for v in 19:34
            push!(e_rs, 2 => v)
        end
        # 104-vertex cycle on 35..138 attached uniformly to {1, 2} via vertex 35
        for i in 0:103
            push!(e_rs, (35 + i) => (35 + mod(i + 1, 104)))
        end
        push!(e_rs, 35 => 1, 35 => 2)
        c_rs = vcat([1, 1], fill(2, 32), [3, 4], fill(5, 102))
        # |Aut| = |Aut(Rook(4))| * |Aut(Shrikhande)| = 1152 * 192 = 221184.
        _sp_verify_graph(
            ColoredGraph(c_rs, e_rs);
            seeds=5,
            check_bsgs=false,
            expected_order=BigInt(1152) * BigInt(192),
        )

        # Bit512 _pb_leaf_compare: n = 270 dense undirected (2m > 12n) with Rook(4) + Shrikhande
        # embedded into a dense uniform core so two non-isomorphic leaves tie on node codes.
        # Build K_{238} (vertices 33..270, color 3) joined uniformly to 1..32, with Rook(4) on
        # 1..16 (color 1) and Shrikhande on 17..32 (color 1), n = 270, twin-free? Wait: K_{238}
        # triggers twin quotient! Instead make 33..270 a rigid 20-regular circulant + asymmetry!
        # Even simpler: 33..270 = circulant with shifts 1..9 (18-regular) + 1 vertex color 3 ->
        # twin-free, 2m > 12n -> enters Packed512 directly!
        e_b512 = Pair{Int,Int}[]
        for r1 in 1:4, c1 in 1:4, r2 in 1:4, c2 in 1:4
            ((r1 == r2 && c1 < c2) || (c1 == c2 && r1 < r2)) &&
                push!(e_b512, (4 * (r1 - 1) + c1) => (4 * (r2 - 1) + c2))
        end
        for (u, v) in sh_edges
            push!(e_b512, (u - 2) => (v - 2))
        end
        n_ring = 238
        for i in 0:(n_ring - 1), s in 1:9
            push!(e_b512, (33 + i) => (33 + mod(i + s, n_ring)))
        end
        for v in 1:32
            push!(e_b512, 33 => v)
        end
        c_b512 = vcat(fill(1, 32), [2, 3], fill(4, n_ring - 2))
        _sp_verify_graph(
            ColoredGraph(c_b512, e_b512);
            seeds=5,
            check_bsgs=false,
            expected_order=BigInt(1152) * BigInt(192),
        )

        # Directed Bit256 _pb_is_automorphism_words: n = 140 directed circulant (shifts 1, 3).
        e_d256 = Pair{Int,Int}[]
        for i in 1:140
            push!(e_d256, i => mod1(i + 1, 140), i => mod1(i + 3, 140))
        end
        _sp_verify_graph(ColoredDiGraph(140, e_d256); seeds=5, expected_order=BigInt(140))

        # Directed Bit512 _pb_is_automorphism_words: n = 270 directed circulant (shifts 1..9, m = 2430 > 8*270).
        e_d512 = Pair{Int,Int}[]
        for i in 1:270, s in 1:9
            push!(e_d512, i => mod1(i + s, 270))
        end
        _sp_verify_graph(ColoredDiGraph(270, e_d512); seeds=5, expected_order=BigInt(270))

        # Fused degree counting-sort root refinement: n = 530 uncolored undirected simple non-regular.
        e_530 = Pair{Int,Int}[i => mod1(i + 1, 530) for i in 1:530]
        for i in 1:5:525
            push!(e_530, i => (i + 3))
        end
        for i in 2:11:515
            push!(e_530, i => (i + 7))
        end
        _sp_verify_graph(ColoredGraph(530, e_530); seeds=5, check_bsgs=false)
    end
end

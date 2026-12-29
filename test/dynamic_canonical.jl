using Test
using GraphCombinations
using Random: Random

function _dyn_petersen()
    return ColoredGraph(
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
end

function _dyn_hypercube(d::Int)
    n = 1 << d
    edges = Pair{Int,Int}[]
    for u in 0:(n - 1), bit in 0:(d - 1)
        v = u ⊻ (1 << bit)
        u < v && push!(edges, (u + 1) => (v + 1))
    end
    return ColoredGraph(n, edges)
end

function _dyn_grid(rows::Int, cols::Int)
    edges = Pair{Int,Int}[]
    idx(r, c) = (r - 1) * cols + c
    for r in 1:rows, c in 1:cols
        r < rows && push!(edges, idx(r, c) => idx(r + 1, c))
        c < cols && push!(edges, idx(r, c) => idx(r, c + 1))
    end
    return ColoredGraph(rows * cols, edges)
end

function _dyn_rook4()
    edges = Pair{Int,Int}[]
    idx(r, c) = (r - 1) * 4 + c
    for r in 1:4, c in 1:4
        u = idx(r, c)
        for c2 in (c + 1):4
            push!(edges, u => idx(r, c2))
        end
        for r2 in (r + 1):4
            push!(edges, u => idx(r2, c))
        end
    end
    return ColoredGraph(16, edges)
end

function _dyn_shrikhande()
    edges = Pair{Int,Int}[]
    idx(x, y) = mod(x, 4) * 4 + mod(y, 4) + 1
    deltas = ((1, 0), (0, 1), (1, 1))
    for x in 0:3, y in 0:3
        u = idx(x, y)
        for (dx, dy) in deltas
            v = idx(x + dx, y + dy)
            push!(edges, min(u, v) => max(u, v))
        end
    end
    return ColoredGraph(16, edges)
end

function _random_graph(
    rng, ::Val{D}, n::Int, m::Int, n_vcolors::Int, n_ecolors::Int
) where {D}
    colors = Int[rand(rng, 1:n_vcolors) for _ in 1:n]
    edges = NTuple{3,Int}[]
    for _ in 1:m
        u = rand(rng, 1:n)
        v = rand(rng, 1:n)
        ec = rand(rng, 1:n_ecolors)
        push!(edges, (u, v, ec))
    end
    return GraphCombinations.ColoredMultigraph{D}(colors, edges)
end

@testset "DynamicCanonicalState basics and error handling" begin
    g = ColoredGraph([1, 1, 2, 2], [1 => 2, 2 => 3, (3, 4, 2)])
    st = DynamicCanonicalState(g)
    @test current_graph(st) == g
    @test num_vertices(st) == 4
    @test num_edges(st) == 3
    @test vertex_colors(st) == [1, 1, 2, 2]
    @test vertex_color(st, 1) == 1 && vertex_color(st, 3) == 2
    @test !st.cache.canon_valid
    @test occursin("DynamicCanonicalState{false}", sprint(show, st))

    c = canonicalize!(st)
    @test st.cache.canon_valid
    @test canonical_form(st) == canonical_form(g)
    @test group_order(c) == group_order(canonicalize(g))
    @test canonicalize!(st) == c

    # Undirected normalization: adding (3, 2) increments (2, 3).
    insert_edge!(st, 3, 2, 1)
    @test !st.cache.canon_valid
    @test num_edges(st) == 4
    @test multiplicity(current_graph(st), 2, 3, 1) == 2

    # Removing decrements back to 1.
    remove_edge!(st, 2, 3, 1)
    @test num_edges(st) == 3
    @test multiplicity(current_graph(st), 2, 3, 1) == 1
    @test current_graph(st) == g

    # Removing absent edge throws ArgumentError.
    @test_throws ArgumentError remove_edge!(st, 1, 4, 1)
    @test_throws ArgumentError insert_edge!(st, 0, 1)
    @test_throws ArgumentError insert_edge!(st, 1, 5)
    @test_throws ArgumentError remove_edge!(st, 1, 5)
    @test_throws ArgumentError set_vertex_color!(st, 0, 1)
    @test_throws ArgumentError rollback!(st, -1)
    @test_throws ArgumentError rollback!(st, 100)

    # No-op vertex color set preserves canon_valid.
    canonicalize!(st)
    @test st.cache.canon_valid
    set_vertex_color!(st, 1, 1)
    @test st.cache.canon_valid
    set_vertex_color!(st, 2, 9)
    @test vertex_color(st, 2) == 9 && vertex_colors(st) == [1, 9, 2, 2]

    # vertex_colors(st) returns a detached copy; mutating it must not corrupt st.
    vc = vertex_colors(st)
    vc[1] = 999
    @test vertex_color(st, 1) == 1
    @test vertex_colors(st) == [1, 9, 2, 2]

    # Symmetric ! vs non-! contract: detached canonicalize/automorphism_group/canonicalize_with_group
    # survive subsequent mutations on st.
    c_det = canonicalize(st)
    c_det_perm = copy(canonical_permutation(c_det))
    c_det_ord = group_order(c_det)
    c_wg_det, G_wg_det = canonicalize_with_group(st)
    c_wg_perm = copy(canonical_permutation(c_wg_det))
    G_wg_orbs = copy(orbits(G_wg_det))
    G_wg_ord = group_order(G_wg_det)
    insert_edge!(st, 1, 4)
    canonicalize!(st)
    automorphism_group!(st)
    @test canonical_permutation(c_det) == c_det_perm
    @test group_order(c_det) == c_det_ord
    @test canonical_permutation(c_wg_det) == c_wg_perm
    @test orbits(G_wg_det) == G_wg_orbs
    @test group_order(G_wg_det) == G_wg_ord
end

@testset "Checkpoint and O(1) rollback canonical restoration" begin
    g = _dyn_petersen()
    st = DynamicCanonicalState(g)
    c0 = canonicalize!(st)
    @test st.cache.canon_valid
    perm0 = copy(st.cache.perm)
    cf0 = canonical_form(st)

    m0 = checkpoint!(st)
    insert_edge!(st, 1, 3)
    @test !st.cache.canon_valid
    c1 = canonicalize!(st)
    @test st.cache.canon_valid
    m1 = checkpoint!(st)

    insert_edge!(st, 2, 4, 2)
    set_vertex_color!(st, 5, 3)
    @test !st.cache.canon_valid
    c2 = canonicalize!(st)
    @test group_order(c2) == group_order(canonicalize(current_graph(st)))

    # Rollback to m1 restores c1 with canon_valid == true immediately.
    rollback!(st, m1)
    @test st.cache.canon_valid
    @test st.cache.aut_valid
    @test group_order(canonicalize!(st)) == group_order(c1)
    @test canonical_form(st) == canonical_form(current_graph(st))

    # Rollback to m0 restores c0 with canon_valid == true immediately.
    rollback!(st, m0)
    @test st.cache.canon_valid
    @test st.cache.aut_valid
    @test st.cache.perm == perm0
    @test canonical_form(st) == cf0
    @test current_graph(st) == g
    @test group_order(canonicalize!(st)) == 120

    # Repeated rollbacks to the same checkpoint mark (MCMC/branch-and-bound loop).
    for (u, v) in ((1, 3), (1, 4), (2, 5))
        insert_edge!(st, u, v)
        @test !st.cache.canon_valid
        rollback!(st, m0)
        @test st.cache.canon_valid
        @test current_graph(st) == g
    end

    # Checkpoint taken before canonicalize! gets upgraded when canonicalize! runs at same position.
    st2 = DynamicCanonicalState(g)
    m_pre = checkpoint!(st2)
    @test !st2.cache.canon_valid
    canonicalize!(st2)
    @test st2.cache.canon_valid
    insert_edge!(st2, 1, 3)
    @test !st2.cache.canon_valid
    rollback!(st2, m_pre)
    @test st2.cache.canon_valid
    @test current_graph(st2) == g
end

@testset "1,000-step randomized fuzz test (undirected and directed)" begin
    rng = Random.Xoshiro(20261227)

    for (D, n, n_vcolors, n_ecolors, steps) in ((false, 9, 3, 2, 500), (true, 8, 3, 2, 500))
        g0 = _random_graph(rng, Val(D), n, 10, n_vcolors, n_ecolors)
        st = DynamicCanonicalState(g0)
        marks = Int[checkpoint!(st)]

        for step in 1:steps
            op = rand(rng, 1:10)
            if op <= 4
                # Add edge (including occasional self-loops and multi-edges).
                u = rand(rng, 1:n)
                v = rand(rng, 1:n)
                ec = rand(rng, 1:n_ecolors)
                insert_edge!(st, u, v, ec)
            elseif op <= 7
                # Remove an existing edge if present, else add one.
                cur = current_graph(st)
                entries = edge_entries(cur)
                if !isempty(entries)
                    e = entries[rand(rng, eachindex(entries))]
                    remove_edge!(st, e.src, e.dst, e.color)
                else
                    insert_edge!(st, rand(rng, 1:n), rand(rng, 1:n), rand(rng, 1:n_ecolors))
                end
            elseif op == 8
                # Change vertex color.
                set_vertex_color!(st, rand(rng, 1:n), rand(rng, 1:n_vcolors))
            elseif op == 9
                # Push nested checkpoint.
                push!(marks, checkpoint!(st))
            else
                # Rollback to a random earlier mark (possibly skipping nested marks).
                pick = rand(rng, 1:length(marks))
                target_mark = marks[pick]
                rollback!(st, target_mark)
                resize!(marks, pick)
            end

            g_cur = current_graph(st)
            c_st = canonicalize!(st)
            c_ref = canonicalize(g_cur)
            G_st = automorphism_group(st)
            G_ref = automorphism_group(g_cur)

            @test canonical_form(st) == canonical_form(g_cur, c_ref)
            @test group_order(c_st) == group_order(c_ref)
            @test orbits(G_st) == orbits(G_ref)
            @test group_order(G_st) == group_order(G_ref)
        end
    end
end

@testset "Surviving automorphisms and Single-Edge Stabilizer Invariance Theorem" begin
    for (name, g, edit_u, edit_v) in (
        ("Petersen", _dyn_petersen(), 1, 3),
        ("Hypercube Q4", _dyn_hypercube(4), 1, 4),
        ("Grid 3x3", _dyn_grid(3, 3), 1, 9),
    )
        st = DynamicCanonicalState(g)
        G_before = automorphism_group(st)
        order_before = group_order(G_before)
        orbits_before = copy(orbits(G_before))
        gens_before = [copy(p) for p in generators(G_before)]
        B_before = bsgs(G_before)

        # Single edge addition; detached G_before must survive subsequent edits + automorphism_group!(st).
        insert_edge!(st, edit_u, edit_v)
        g_after = current_graph(st)
        surv = surviving_automorphisms(st)
        for p in surv
            @test relabel(g_after, p) == g_after
        end
        G_after_view = automorphism_group!(st)
        @test group_order(G_after_view) == group_order(automorphism_group(g_after))
        @test group_order(G_before) == order_before
        @test orbits(G_before) == orbits_before
        @test generators(G_before) == gens_before

        # Verify Single-Edge Stabilizer Invariance Theorem: Aut(G) ∩ Aut(G') == Aut(G)_e == Aut(G')_e.
        B_after = bsgs(automorphism_group(g_after))
        stab_before = edge_stabilizer(B_before, edit_u, edit_v; directed=false)
        stab_after = edge_stabilizer(B_after, edit_u, edit_v; directed=false)
        @test group_order(stab_before) == group_order(stab_after)
        for _ in 1:10
            p = rand(stab_before)
            @test p in B_before
            @test p in B_after
            @test relabel(g_after, p) == g_after
        end

        # Also check surviving automorphisms on vertex-color edit.
        set_vertex_color!(st, edit_u, 2)
        g_colored = current_graph(st)
        surv_colored = surviving_automorphisms(st)
        for p in surv_colored
            @test relabel(g_colored, p) == g_colored
        end
    end

    # Directed single-edge stabilizer check on directed 6-cycle.
    dc6 = ColoredDiGraph(6, [i => mod1(i + 1, 6) for i in 1:6])
    st_d = DynamicCanonicalState(dc6)
    B_d = bsgs(automorphism_group(st_d))
    stab_d = edge_stabilizer(B_d, 1, 3; directed=true)
    @test group_order(stab_d) == 1
    insert_edge!(st_d, 1, 3)
    @test group_order(
        edge_stabilizer(bsgs(automorphism_group(st_d)), 1, 3; directed=true)
    ) == 1

    # Non-trivial surviving generators on hypercube Q4 when adding a symmetric diagonal.
    q4 = _dyn_hypercube(4)
    st_q = DynamicCanonicalState(q4)
    automorphism_group(st_q)
    insert_edge!(st_q, 1, 16) # opposite corners of Q4: preserves S_4 x Z_2 symmetries
    g_q_after = current_graph(st_q)
    surv_q = surviving_automorphisms(st_q)
    @test !isempty(surv_q)
    @test all(p -> relabel(g_q_after, p) == g_q_after, surv_q)
end

@testset "MCMC symmetry_factor_ratio" begin
    rng = Random.Xoshiro(777)

    # Test undirected graphs: simple, multi-edge, self-loop, colored edges, symmetric & asymmetric.
    undirected_cases = [
        _dyn_petersen(),
        ColoredGraph(4, [1 => 2, 2 => 3, 3 => 4, 4 => 1]),
        ColoredGraph([1, 1, 2, 2], [1 => 2, 1 => 2, 2 => 3, 3 => 3, (3, 4, 2)]),
        ColoredGraph(5, [1 => 2, 2 => 3, 3 => 4]),
        _random_graph(rng, Val(false), 7, 10, 2, 2),
    ]
    for g in undirected_cases
        st = DynamicCanonicalState(g)
        canonicalize!(st)
        sf_g = symmetry_factor(g)
        n = num_vertices(g)

        # Test additions (including loops, multi-edge increments, new edge colors).
        for u in 1:min(n, 4), v in u:min(n, 4), ec in 1:2
            ratio = symmetry_factor_ratio(st, u, v, ec; add=true)
            @test st.cache.canon_valid
            @test current_graph(st) == g

            mk = checkpoint!(st)
            insert_edge!(st, u, v, ec)
            sf_gp = symmetry_factor(current_graph(st))
            rollback!(st, mk)
            @test ratio == sf_gp // sf_g
        end

        # Test removals of all existing distinct edges.
        for e in edge_entries(g)
            ratio = symmetry_factor_ratio(st, e.src, e.dst, e.color; add=false)
            @test st.cache.canon_valid
            @test current_graph(st) == g

            mk = checkpoint!(st)
            remove_edge!(st, e.src, e.dst, e.color)
            sf_gp = symmetry_factor(current_graph(st))
            rollback!(st, mk)
            @test ratio == sf_gp // sf_g
        end
    end

    # Test directed graphs: cycle, colored multigraph with loops, random directed.
    directed_cases = [
        ColoredDiGraph(5, [i => mod1(i + 1, 5) for i in 1:5]),
        ColoredDiGraph([1, 1, 2], [1 => 2, 2 => 1, 1 => 1, (2, 3, 2), (2, 3, 2)]),
        _random_graph(rng, Val(true), 6, 9, 2, 2),
    ]
    for g in directed_cases
        st = DynamicCanonicalState(g)
        canonicalize!(st)
        sf_g = symmetry_factor(g)
        n = num_vertices(g)
        for u in 1:min(n, 4), v in 1:min(n, 4), ec in 1:2
            ratio = symmetry_factor_ratio(st, u, v, ec; add=true)
            @test st.cache.canon_valid
            @test current_graph(st) == g
            mk = checkpoint!(st)
            insert_edge!(st, u, v, ec)
            sf_gp = symmetry_factor(current_graph(st))
            rollback!(st, mk)
            @test ratio == sf_gp // sf_g
        end
        for e in edge_entries(g)
            ratio = symmetry_factor_ratio(st, e.src, e.dst, e.color; add=false)
            @test st.cache.canon_valid
            @test current_graph(st) == g
            mk = checkpoint!(st)
            remove_edge!(st, e.src, e.dst, e.color)
            sf_gp = symmetry_factor(current_graph(st))
            rollback!(st, mk)
            @test ratio == sf_gp // sf_g
        end
    end

    # Absent edge removal raises ArgumentError.
    st_err = DynamicCanonicalState(ColoredGraph(3, [1 => 2]))
    @test_throws ArgumentError symmetry_factor_ratio(st_err, 2, 3; add=false)
end

@testset "equivalent_edge_orbit" begin
    # 6-cycle: all edges (distance 1) share orbit (1, 2); all distance-2 pairs share (1, 3);
    # all diagonals (distance 3) share (1, 4); all loops share (1, 1).
    c6 = ColoredGraph(6, [i => mod1(i + 1, 6) for i in 1:6])
    st = DynamicCanonicalState(c6)
    reps_nonedge = Set(equivalent_edge_orbit(st, u, v) for u in 1:6 for v in (u + 1):6)
    @test reps_nonedge == Set([(1, 2), (1, 3), (1, 4)])
    @test all(v -> equivalent_edge_orbit(st, v, v) == (1, 1), 1:6)

    # Adding two edges in the same orbit yields isomorphic graphs.
    @test equivalent_edge_orbit(st, 2, 4) == equivalent_edge_orbit(st, 5, 1)
    mk = checkpoint!(st)
    insert_edge!(st, 2, 4)
    g1 = canonical_form(st)
    rollback!(st, mk)
    insert_edge!(st, 5, 1)
    g2 = canonical_form(st)
    rollback!(st, mk)
    @test g1 == g2

    # Directed 4-cycle: (1, 2) and (2, 1) are in DIFFERENT orbits!
    dc4 = ColoredDiGraph(4, [1 => 2, 2 => 3, 3 => 4, 4 => 1])
    st_d = DynamicCanonicalState(dc4)
    @test equivalent_edge_orbit(st_d, 1, 2) == (1, 2)
    @test equivalent_edge_orbit(st_d, 3, 4) == (1, 2)
    @test equivalent_edge_orbit(st_d, 2, 1) == (1, 4)
    @test equivalent_edge_orbit(st_d, 4, 3) == (1, 4)
    @test equivalent_edge_orbit(st_d, 1, 2) != equivalent_edge_orbit(st_d, 2, 1)
end

@testset "CanonicalCache two-tier lazy deduplication and 1-WL bypass" begin
    # Basic API checks.
    cache = CanonicalCache(ColoredGraph, Int)
    @test length(cache) == 0
    @test occursin("CanonicalCache(undirected", sprint(show, cache))

    c4 = ColoredGraph(4, [1 => 2, 2 => 3, 3 => 4, 4 => 1])
    c4_rot = relabel(c4, [2, 3, 4, 1])
    p4 = ColoredGraph(4, [1 => 2, 2 => 3, 3 => 4])

    @test !haskey(cache, c4)
    @test_throws KeyError cache[c4]
    @test get(cache, c4, -1) == -1
    @test get(() -> -2, cache, c4) == -2

    cache[c4] = 42
    @test length(cache) == 1
    @test cache_stats(cache).full_canon_calls == 0 # Tier-1 miss never canonicalized!
    @test cache_stats(cache).wl1_shortcuts > 0

    # Exact raw hit also bypasses canonicalization!
    @test cache[c4] == 42
    @test cache_stats(cache).full_canon_calls == 0

    # Relabeled hit triggers lazy promotion and resolves to same value.
    @test haskey(cache, c4_rot)
    @test cache[c4_rot] == 42
    @test get(cache, c4_rot, -1) == 42
    @test get(() -> -1, cache, c4_rot) == 42
    @test get!(cache, c4_rot, 99) == 42
    @test get!(() -> 99, cache, c4_rot) == 42
    @test length(cache) == 1

    # Overwriting via relabeled key preserves length == 1.
    cache[c4_rot] = 100
    @test length(cache) == 1
    @test cache[c4] == 100

    # New non-isomorphic graph via get!.
    @test get!(() -> 7, cache, p4) == 7
    @test length(cache) == 2
    @test cache[relabel(p4, [4, 3, 2, 1])] == 7

    empty!(cache)
    @test length(cache) == 0
    cs0 = cache_stats(cache)
    @test cs0 isa GraphCombinations.CacheStats
    @test cs0 == GraphCombinations.CacheStats(0, 0, 0, 0)
    @test occursin("CacheStats(hits=0", sprint(show, cs0))

    # 1-WL-blind pair: Rook(4) vs Shrikhande (both 6-regular on 16 vertices).
    rook4 = _dyn_rook4()
    shrik = _dyn_shrikhande()
    @test GraphCombinations.wl1_signature_hash(rook4) ==
        GraphCombinations.wl1_signature_hash(shrik)
    @test !is_isomorphic(rook4, shrik)

    cache_srg = CanonicalCache{false,Int}()
    cache_srg[rook4] = 1
    @test !haskey(cache_srg, shrik)
    cache_srg[shrik] = 2
    @test length(cache_srg) == 2
    @test cache_srg[relabel(rook4, collect(16:-1:1))] == 1
    @test cache_srg[relabel(shrik, collect(16:-1:1))] == 2

    # Re-entrant get!(f, cache, g) on a 1-WL collision (Rook(4) vs Shrikhande):
    # inserting Shrikhande inside f() while get! is computing Rook(4) must not overwrite the
    # bucket or miscount length(cache).
    re_cache = CanonicalCache{false,Int}()
    val_rook = get!(re_cache, rook4) do
        re_cache[shrik] = 200
        return 100
    end
    @test val_rook == 100
    @test length(re_cache) == 2
    @test haskey(re_cache, rook4)
    @test haskey(re_cache, shrik)
    @test re_cache[rook4] == 100
    @test re_cache[shrik] == 200

    # Re-entrant get!(f, cache, g) inserting an isomorphic copy of g inside f() must not
    # double-increment length(cache).
    re_cache2 = CanonicalCache{false,Int}()
    c4_re = ColoredGraph(4, [1 => 2, 2 => 3, 3 => 4, 4 => 1])
    c4_re_rot = relabel(c4_re, [2, 3, 4, 1])
    v_re2 = get!(re_cache2, c4_re) do
        re_cache2[c4_re_rot] = 10
        return 20
    end
    @test v_re2 == 20
    @test length(re_cache2) == 1
    @test re_cache2[c4_re] == 20

    # Re-entrant get!(f, cache, g) calling empty!(cache) on a bucket collision miss.
    re_cache3 = CanonicalCache{false,Int}()
    re_cache3[rook4] = 1
    v_re3 = get!(re_cache3, shrik) do
        empty!(re_cache3)
        return 2
    end
    @test v_re3 == 2
    @test length(re_cache3) == 1
    @test re_cache3[shrik] == 2

    # 500 random + isomorphic + 1-WL-blind workload verifying exact canonical deduplication
    # AND >95% full-canonicalization bypass rate on unique random graphs!
    rng = Random.Xoshiro(12345)
    distinct_cache = CanonicalCache{false,Int}()
    distinct_ref = Dict{ColoredGraph,Int}()
    for i in 1:400
        g = _random_graph(rng, Val(false), 12, 18, 2, 2)
        val_c = get!(() -> i, distinct_cache, g)
        val_r = get!(() -> i, distinct_ref, canonical_form(g))
        @test val_c == val_r
    end
    st_distinct = cache_stats(distinct_cache)
    @test length(distinct_cache) == length(distinct_ref)
    @test st_distinct.wl1_shortcuts > 0
    bypass_rate = st_distinct.wl1_shortcuts / 400
    @test bypass_rate > 0.95

    # Mixed workload: 100 random graphs + relabeled isomorphic copies + Rook(4) + Shrikhande.
    mixed_cache = CanonicalCache{false,Int}()
    mixed_ref = Dict{ColoredGraph,Int}()
    pool = ColoredGraph[rook4, shrik]
    for _ in 1:100
        push!(pool, _random_graph(rng, Val(false), 10, 14, 2, 2))
    end
    for (id, g) in enumerate(pool)
        val1 = get!(() -> id, mixed_cache, g)
        ref1 = get!(() -> id, mixed_ref, canonical_form(g))
        @test val1 == ref1
        # Query 4 random relabelings of g.
        n = num_vertices(g)
        for _ in 1:4
            p = Random.randperm(rng, n)
            g_iso = relabel(g, p)
            @test haskey(mixed_cache, g_iso)
            @test mixed_cache[g_iso] == ref1
        end
    end
    @test length(mixed_cache) == length(mixed_ref)

    # Directed CanonicalCache workload (including relabeled isomorphic queries).
    dcache = CanonicalCache{true,Float64}()
    dref = Dict{ColoredDiGraph,Float64}()
    for i in 1:100
        g = _random_graph(rng, Val(true), 10, 15, 2, 2)
        vc = get!(() -> Float64(i), dcache, g)
        vr = get!(() -> Float64(i), dref, canonical_form(g))
        @test vc == vr
        for _ in 1:3
            p = Random.randperm(rng, num_vertices(g))
            g_iso = relabel(g, p)
            @test haskey(dcache, g_iso)
            @test dcache[g_iso] == vr
        end
    end
    @test length(dcache) == length(dref)
    @test cache_stats(dcache).wl1_shortcuts > 90

    # Directed 1-WL-colliding promoted bucket lookup (exercises directed canonical_matches_graph).
    rook_d = ColoredDiGraph(
        ones(Int, 16),
        vcat(
            [(e.src => e.dst) for e in edge_entries(_dyn_rook4())],
            [(e.dst => e.src) for e in edge_entries(_dyn_rook4())],
        ),
    )
    shrik_d = ColoredDiGraph(
        ones(Int, 16),
        vcat(
            [(e.src => e.dst) for e in edge_entries(_dyn_shrikhande())],
            [(e.dst => e.src) for e in edge_entries(_dyn_shrikhande())],
        ),
    )
    dcache_prom = CanonicalCache{true,Int}()
    dcache_prom[rook_d] = 101
    dcache_prom[shrik_d] = 202
    for (g_d, val) in ((rook_d, 101), (shrik_d, 202))
        for _ in 1:4
            g_rel = relabel(g_d, Random.randperm(rng, 16))
            @test haskey(dcache_prom, g_rel)
            @test dcache_prom[g_rel] == val
        end
    end
    @test cache_stats(dcache_prom).full_canon_calls >= 2
end

@testset "DynamicEdit 64-bit Int vertex and edge colors" begin
    c_max = typemax(Int)
    c_min = typemin(Int)
    g0 = ColoredGraph([c_max, c_min, 0], [(1, 2, c_max)])
    st = DynamicCanonicalState(g0)
    canonicalize!(st)
    mk1 = checkpoint!(st)

    insert_edge!(st, 2, 3, c_min)
    insert_edge!(st, 1, 3, c_max)
    set_vertex_color!(st, 1, c_min)
    set_vertex_color!(st, 2, c_max)
    @test vertex_colors(current_graph(st)) == [c_min, c_max, 0]
    @test multiplicity(current_graph(st), 2, 3, c_min) == 1
    @test multiplicity(current_graph(st), 1, 3, c_max) == 1
    @test canonical_form(st) == canonical_form(current_graph(st))

    mk2 = checkpoint!(st)
    remove_edge!(st, 1, 2, c_max)
    set_vertex_color!(st, 3, c_max)
    @test multiplicity(current_graph(st), 1, 2, c_max) == 0
    @test vertex_color(current_graph(st), 3) == c_max

    rollback!(st, mk2)
    @test multiplicity(current_graph(st), 1, 2, c_max) == 1
    @test vertex_colors(current_graph(st)) == [c_min, c_max, 0]

    rollback!(st, mk1)
    @test current_graph(st) == g0
    @test canonical_form(st) == canonical_form(g0)
end

@testset "Zero-allocation warmed dynamic canonicalization and promoted cache lookup" begin
    # DynamicCanonicalState dirty canonicalize!, automorphism_group!, canonicalize_with_group! allocate 0 B.
    g_k30 = ColoredGraph(30, [i => j for i in 1:30 for j in (i + 1):30])
    st = DynamicCanonicalState(g_k30)
    for _ in 1:3
        insert_edge!(st, 1, 3, 2)
        canonicalize!(st)
        automorphism_group!(st)
        canonicalize_with_group!(st)
        remove_edge!(st, 1, 3, 2)
        canonicalize!(st)
        automorphism_group!(st)
        canonicalize_with_group!(st)
    end
    insert_edge!(st, 1, 3, 2)
    if VERSION >= v"1.11" && iszero(Base.JLOptions().code_coverage)
        @test (@allocated canonicalize!(st)) == 0
        @test (@allocated automorphism_group!(st)) == 0
        @test (@allocated canonicalize_with_group!(st)) == 0
        remove_edge!(st, 1, 3, 2)
        @test (@allocated automorphism_group!(st)) == 0
        @test (@allocated canonicalize_with_group!(st)) == 0
        insert_edge!(st, 1, 3, 2)
        @test (@allocated canonicalize_with_group!(st)) == 0
        remove_edge!(st, 1, 3, 2)
        @test (@allocated canonicalize!(st)) == 0
    else
        @test group_order(canonicalize!(st)) > 0
        @test group_order(automorphism_group!(st)) > 0
        remove_edge!(st, 1, 3, 2)
        @test group_order(canonicalize!(st)) > 0
    end

    # CanonicalCache promoted bucket lookups allocate 0 B (including 1-WL-colliding pair).
    rook4 = _dyn_rook4()
    shrik = _dyn_shrikhande()
    rook4_rel = relabel(rook4, collect(16:-1:1))
    shrik_rel = relabel(shrik, collect(16:-1:1))
    cache = CanonicalCache{false,Int}()
    cache[rook4] = 1
    cache[shrik] = 2
    for gq in (rook4_rel, shrik_rel)
        haskey(cache, gq)
        get(cache, gq, 0)
        cache[gq]
        @test (@allocated haskey(cache, gq)) == 0
        @test (@allocated get(cache, gq, 0)) == 0
        @test (@allocated cache[gq]) == 0
    end
end

import GraphCombinations as GC
using Graphs: SimpleGraph, add_edge!
using Random: MersenneTwister, Xoshiro, rand!, randperm

include(joinpath(@__DIR__, "solver_suite", "corpora.jl"))

function _to_colored_graph(bg::BenchmarkGraph)
    if isempty(bg.edge_colors)
        return if bg.directed
            GC.ColoredDiGraph(bg.colors, bg.edges)
        else
            GC.ColoredGraph(bg.colors, bg.edges)
        end
    end
    triples = [
        (bg.edges[i].first, bg.edges[i].second, bg.edge_colors[i]) for
        i in eachindex(bg.edges)
    ]
    return if bg.directed
        GC.ColoredDiGraph(bg.colors, triples)
    else
        GC.ColoredGraph(bg.colors, triples)
    end
end

function _complete_graph(n::Int)
    return GC.ColoredGraph(n, [u => v for u in 1:n for v in (u + 1):n])
end

function _biclique_graph(a::Int, b::Int)
    return GC.ColoredGraph(a + b, [u => (a + v) for u in 1:a for v in 1:b])
end

function _wreath_s5_gens(k::Int)
    n = 5 * k
    p1 = collect(1:n)
    p1[1], p1[2] = 2, 1
    p2 = collect(1:n)
    p2[1:5] .= (2, 3, 4, 5, 1)
    q1 = collect(1:n)
    for i in 1:5
        q1[i] = 5 + i
        q1[5 + i] = i
    end
    q2 = collect(1:n)
    for b in 0:(k - 1)
        nb = mod(b + 1, k)
        for i in 1:5
            q2[5 * b + i] = 5 * nb + i
        end
    end
    return n, [p1, p2, q1, q2]
end

function v08_coverage!(SUITE)
    ws = GC.CanonicalizationWorkspace()

    # Representative fixtures across every kernel tier
    petersen = _to_colored_graph(_g_petersen())
    ec_32 = _to_colored_graph(_g_edge_colored_dense("ec-32-3col", 32, 0.5, 3, false, 42))
    paley_101 = _to_colored_graph(_g_paley(101, :dense))
    k128 = _complete_graph(128)
    k64_64 = _biclique_graph(64, 64)
    rook_12 = _to_colored_graph(_g_rook(12, :dense))
    hadamard_64 = _to_colored_graph(_g_hadamard_sylvester(6, :dense))
    latin_brk_12 = _to_colored_graph(_g_latin_square(12; perturb=true))
    sts_21 = _to_colored_graph(_g_sts_bose(3))
    paley_313 = _to_colored_graph(_g_paley(313, :dense))
    k512 = _complete_graph(512)
    paley_733 = _to_colored_graph(_g_paley(733, :dense))
    rand_di_200 = _to_colored_graph(
        _g_random_dir("random-di-200", 200, 0.25, 42, :directed)
    )
    bintree_4095 = _to_colored_graph(_g_bintree(12))
    mz_20 = _to_colored_graph(_g_miyazaki_true(20))
    mz_aug_20 = _to_colored_graph(_g_miyazaki_aug(20))
    cfi_p20 = _to_colored_graph(_g_cfi_prism_frontier(20; rigid=true))
    grid_25 = _to_colored_graph(_g_grid(25, 25))

    builder48 = GC.GraphBuilder{GC.ColoredGraph}()
    for i in 1:48
        GC.push_vertex!(builder48, mod(i, 3))
    end
    for i in 1:48
        push!(builder48, (i, mod1(i + 1, 48), 1))
        push!(builder48, (i, mod1(i + 7, 48), 2))
    end

    # 1. Canonicalization kernels (Packed64/128/256/512, dense twins, sparse 2-queue, 2-core, GraphBuilder)
    canon_group = SUITE["Canonicalization kernels"]
    for (tier, name, obj) in (
        ("Packed64", "petersen (n=10)", petersen),
        ("Packed64", "edge-colored-32", ec_32),
        ("Packed64", "GraphBuilder-48", builder48),
        ("Packed128", "paley-101", paley_101),
        ("Packed128", "K_128 (dense twins)", k128),
        ("Packed128", "K_64_64 (dense twins)", k64_64),
        ("Packed128", "sts-21 (trace-abort SRG)", sts_21),
        ("Packed256", "rook-12 (n=144)", rook_12),
        ("Packed256", "latin-brk-12 (trace-abort SRG)", latin_brk_12),
        ("Packed256", "hadamard-64 (n=256)", hadamard_64),
        ("Packed256", "random-di-200 (directed)", rand_di_200),
        ("Packed512", "paley-313", paley_313),
        ("Packed512", "K_512 (dense twins)", k512),
        ("Dense (>512)", "paley-733", paley_733),
        ("Structural O(n)", "bintree-4095", bintree_4095),
        ("Sparse", "mz-20 (n=400)", mz_20),
        ("Sparse", "mz-aug-20 (2-core peel)", mz_aug_20),
        ("Sparse", "cfi-rigid-p20 (n=280)", cfi_p20),
        ("Sparse", "grid-25x25 (n=625)", grid_25),
    )
        GC.canonicalize!(ws, obj)
        canon_group[tier][name] = @benchmarkable GC.canonicalize!($ws, $obj) seconds = 0.8 samples =
            50
    end

    # 2. Automorphism group & canonicalize_with_group!
    aut_group = SUITE["Automorphism group"]
    k256 = _complete_graph(256)
    for (name, obj) in (
        ("paley-101", paley_101),
        ("hadamard-64", hadamard_64),
        ("mz-20", mz_20),
        ("K_256 (dense twins)", k256),
        ("bintree-4095 (O(n) tree)", bintree_4095),
    )
        GC.automorphism_group!(ws, obj)
        aut_group["automorphism_group!"][name] = @benchmarkable GC.automorphism_group!(
            $ws, $obj
        ) seconds = 0.8 samples = 50
    end
    GC.canonicalize_with_group!(ws, rook_12)
    aut_group["canonicalize_with_group!"]["rook-12"] = @benchmarkable GC.canonicalize_with_group!(
        $ws, $rook_12
    ) seconds = 0.8 samples = 50

    # 3. Canonical hashing, 5-stage isomorphism & GraphsExt
    hash_group = SUITE["Hashing and isomorphism"]
    GC.canonical_hash128!(ws, paley_101)
    GC.canonical_hash128!(ws, builder48)
    hash_group["canonical_hash128!"]["paley-101"] = @benchmarkable GC.canonical_hash128!(
        $ws, $paley_101
    ) seconds = 0.8 samples = 60
    hash_group["canonical_hash128!"]["GraphBuilder-48"] = @benchmarkable GC.canonical_hash128!(
        $ws, $builder48
    ) seconds = 0.8 samples = 60

    rng = MersenneTwister(42)
    rook_12_rel = GC.relabel(rook_12, randperm(rng, GC.num_vertices(rook_12)))
    rook_4 = _to_colored_graph(_g_rook(4, :dense))
    shrikhande = _to_colored_graph(_g_shrikhande())
    iso_out = zeros(Int, GC.num_vertices(rook_12))
    GC.is_isomorphic!(ws, rook_12, rook_12_rel)
    GC.is_isomorphic!(ws, rook_4, shrikhande)
    GC.isomorphism!(iso_out, ws, rook_12, rook_12_rel)
    hash_group["is_isomorphic!"]["rook-12 isomorphic"] = @benchmarkable GC.is_isomorphic!(
        $ws, $rook_12, $rook_12_rel
    ) seconds = 0.8 samples = 50
    hash_group["is_isomorphic!"]["Rook4 vs Shrikhande (1-WL collision)"] = @benchmarkable GC.is_isomorphic!(
        $ws, $rook_4, $shrikhande
    ) seconds = 0.8 samples = 60
    hash_group["isomorphism!"]["rook-12 witness"] = @benchmarkable GC.isomorphism!(
        $iso_out, $ws, $rook_12, $rook_12_rel
    ) seconds = 0.8 samples = 50

    sg64 = SimpleGraph(64)
    for i in 1:64
        add_edge!(sg64, i, mod1(i + 1, 64))
        add_edge!(sg64, i, mod1(i + 7, 64))
    end
    GC.canonicalize!(ws, sg64)
    hash_group["GraphsExt"]["canonicalize! SimpleGraph n=64"] = @benchmarkable GC.canonicalize!(
        $ws, $sg64
    ) seconds = 0.8 samples = 60

    # 4. BSGS & double-coset canonicalization
    bsgs_group = SUITE["BSGS and double-coset"]
    aut_pet = GC.automorphism_group(petersen)
    pet_gens = [collect(1:10) for _ in 1:GC.num_generators(aut_pet)]
    for idx in 1:GC.num_generators(aut_pet)
        g_sp = GC.generator(aut_pet, idx)
        for (k, v) in zip(GC.support_domain(g_sp), GC.support_images(g_sp))
            pet_gens[idx][k] = v
        end
    end
    n60, gens_w12 = _wreath_s5_gens(12)
    n100, gens_w20 = _wreath_s5_gens(20)
    B_w12 = GC.bsgs(n60, gens_w12)
    perm_buf = zeros(Int, n60)
    rng_bsgs = Xoshiro(7)

    bsgs_group["bsgs"]["Aut(Petersen)"] = @benchmarkable GC.bsgs(10, $pet_gens) seconds =
        0.8 samples = 50
    bsgs_group["bsgs"]["S_5 wr S_12 (n=60)"] = @benchmarkable GC.bsgs($n60, $gens_w12) seconds =
        1.0 samples = 30 evals = 1
    bsgs_group["bsgs"]["S_5 wr S_20 (n=100)"] = @benchmarkable GC.bsgs($n100, $gens_w20) seconds =
        1.5 samples = 20 evals = 1
    bsgs_group["stabilizer"]["S_5 wr S_12 pt=1"] = @benchmarkable GC.stabilizer($B_w12, 1) seconds =
        0.8 samples = 50
    bsgs_group["setwise_pair_stabilizer"]["S_5 wr S_12 (1,2)"] = @benchmarkable GC.setwise_pair_stabilizer(
        $B_w12, 1, 2
    ) seconds = 0.8 samples = 50
    B_pet = GC.bsgs(10, pet_gens)
    pet_mat = [Float64(mod(i * 7 + j * 3, 11)) for i in 1:10, j in 1:10]
    bsgs_group["project_invariant"]["Aut(Petersen) 10x10 matrix"] = @benchmarkable GC.project_invariant(
        $B_pet, $pet_mat
    ) seconds = 0.8 samples = 60
    bsgs_group["rand!"]["S_5 wr S_12"] = @benchmarkable rand!($rng_bsgs, $perm_buf, $B_w12) seconds =
        0.8 samples = 60

    s6_alt = GC.bsgs(6, [[2, 1, 3, 4, 5, 6], [2, 3, 4, 5, 6, 1]]; signs=Int8[-1, -1])
    D_anti = GC.PairSymmetry([(1, 2), (3, 4), (5, 6)], GC.AntisymmetricPair)
    D_sym = GC.PairSymmetry([(1, 2), (3, 4), (5, 6)], GC.SymmetricPair)
    bsgs_group["double_coset_canonicalize"]["S_6 antisymmetric"] = @benchmarkable GC.double_coset_canonicalize(
        $s6_alt, $D_anti, $([2, 1, 4, 3, 6, 5])
    ) seconds = 0.8 samples = 60
    bsgs_group["double_coset_canonicalize"]["S_6 vanishing"] = @benchmarkable GC.double_coset_canonicalize(
        $s6_alt, $D_sym, $([1, 2, 3, 4, 5, 6])
    ) seconds = 0.8 samples = 60

    # 5. McKay CCP generation & structural constraints
    ccp_group = SUITE["McKay CCP generation"]
    prob_s7 = GC.SimpleGraphs(7)
    prob_bip = GC.BipartiteGraphs(4, 4)
    prob_2ec = GC.DegreeHistogram([0, 0, 6])
    cons_2ec = GC.GraphConstraints(;
        min_edge_connectivity=2, allow_loops=false, max_multiplicity=2
    )
    prob_mg = GC.Multigraphs(4; edges=5, max_multiplicity=2)

    ccp_group["SimpleGraphs"]["n=7"] = @benchmarkable GC.generate_graphs($prob_s7) seconds =
        1.5 samples = 20 evals = 1
    ccp_group["BipartiteGraphs"]["4x4"] = @benchmarkable GC.generate_graphs($prob_bip) seconds =
        1.0 samples = 30 evals = 1
    ccp_group["Constrained"]["3-regular n=6 2-edge-connected"] = @benchmarkable GC.generate_graphs(
        $prob_2ec, $cons_2ec
    ) seconds = 1.0 samples = 30 evals = 1
    ccp_group["Multigraphs"]["n=4 edges=5 mult<=2"] = @benchmarkable GC.generate_graphs(
        $prob_mg
    ) seconds = 1.0 samples = 40
    ccp_group["Streaming (threaded)"]["foreach_graph SimpleGraphs(7)"] = @benchmarkable begin
        cnt = Threads.Atomic{Int}(0)
        GC.foreach_graph(_ -> Threads.atomic_add!(cnt, 1), $prob_s7; threads=true)
        cnt[]
    end seconds = 1.5 samples = 20 evals = 1
    prob_dseq = GC.DegreeSequence([2, 2, 2, 2, 2, 2])
    ccp_group["DegreeSequence"]["2-regular n=6"] = @benchmarkable GC.generate_graphs(
        $prob_dseq
    ) seconds = 0.8 samples = 50
    pm_src = zeros(Int, 4, 1)
    pm_dst = zeros(Int, 4, 1)
    pm_src[1, 1] = 1
    pm_dst[2, 1] = 1
    for v in 3:4
        pm_src[v, 1] = 2
        pm_dst[v, 1] = 2
    end
    prob_pm = GC.PortMatching(pm_src, pm_dst, [1, 2, 3, 3])
    transport_ms = GC.MatchingSigns(prob_pm)
    ccp_group["MatchingSigns"]["order 2 signed port matching"] = @benchmarkable GC.generate_graphs(
        $prob_pm; connectivity=GC.Connected, transport=$transport_ms
    ) seconds = 0.8 samples = 50

    # 6. Exact subgraph embedding counting
    emb_group = SUITE["Subgraph embeddings"]
    c5 = GC.ColoredGraph(5, [1 => 2, 2 => 3, 3 => 4, 4 => 5, 5 => 1])
    c4 = GC.ColoredGraph(4, [1 => 2, 2 => 3, 3 => 4, 4 => 1])
    k3 = GC.ColoredGraph(3, [1 => 2, 2 => 3, 3 => 1])
    k10 = _complete_graph(10)
    cubic20 = GC.ColoredGraph(
        20, vcat([i => mod1(i + 1, 20) for i in 1:20], [i => (i + 10) for i in 1:10])
    )

    emb_group["induced"]["C_5 in Petersen"] = @benchmarkable GC.count_embeddings(
        $c5, $petersen; induced=true
    ) seconds = 0.8 samples = 50
    emb_group["induced"]["C_4 in cubic-20"] = @benchmarkable GC.count_embeddings(
        $c4, $cubic20; induced=true
    ) seconds = 0.8 samples = 50
    emb_group["edge-monomorphic"]["K_3 in K_10"] = @benchmarkable GC.count_embeddings(
        $k3, $k10; induced=false
    ) seconds = 0.8 samples = 50
    d_c3 = GC.ColoredDiGraph(3, [1 => 2, 2 => 3, 3 => 1])
    d_circ20 = GC.ColoredDiGraph(
        20, vcat([i => mod1(i + 1, 20) for i in 1:20], [i => mod1(i + 2, 20) for i in 1:20])
    )
    emb_group["directed induced"]["C_3 in circulant-20"] = @benchmarkable GC.count_embeddings(
        $d_c3, $d_circ20; induced=true
    ) seconds = 0.8 samples = 50

    # 7. Dynamic canonicalization & CanonicalCache
    dyn_group = SUITE["Dynamic canonicalization and cache"]
    g_dyn = GC.ColoredGraph(ones(Int, 64), [i => mod1(i + 1, 64) for i in 1:64])
    st64 = GC.DynamicCanonicalState(g_dyn)
    for _ in 1:3
        GC.insert_edge!(st64, 1, 17)
        GC.canonicalize!(st64)
        GC.remove_edge!(st64, 1, 17)
        GC.canonicalize!(st64)
    end
    dyn_group["DynamicCanonicalState"]["dirty edit + canonicalize! (n=64)"] = @benchmarkable begin
        GC.insert_edge!($st64, 1, 17)
        GC.canonicalize!($st64)
        GC.remove_edge!($st64, 1, 17)
        GC.canonicalize!($st64)
    end seconds = 0.8 samples = 50

    g_dyn32 = GC.ColoredGraph(ones(Int, 32), [i => mod1(i + 1, 32) for i in 1:32])
    st32 = GC.DynamicCanonicalState(g_dyn32)
    GC.canonicalize!(st32)
    dyn_group["DynamicCanonicalState"]["symmetry_factor_ratio (n=32)"] = @benchmarkable GC.symmetry_factor_ratio(
        $st32, 1, 9
    ) seconds = 0.8 samples = 50

    cache = GC.CanonicalCache{false,Int}()
    cache[rook_4] = 1
    cache[shrikhande] = 2
    shrik_rel = GC.relabel(shrikhande, randperm(MersenneTwister(9), 16))
    haskey(cache, shrik_rel)
    dyn_group["CanonicalCache"]["promoted 1-WL lookup (Shrikhande)"] = @benchmarkable haskey(
        $cache, $shrik_rel
    ) seconds = 0.8 samples = 60

    return nothing
end

using Test
using GraphCombinations
import GraphCombinations as GC

@test !any(pkgid -> pkgid.name == "Graphs", keys(Base.loaded_modules))

using Graphs

@testset "native graph core" begin
    graph = GCGraph([1 => 2, 1 => 2, 2 => 3], 3)
    @test graph.num_vertices == 3
    @test graph.multiplicities == [0, 2, 0, 0, 1, 0]
    @test GC._gcgraph_num_edges(graph) == 3
    @test GC._gcgraph_multiplicity(graph, 1, 2) == 2
    @test GC._gcgraph_multiplicity(graph, 2, 1) == 2
    @test GC._is_connected_gcgraph(graph)

    disconnected = GCGraph([1 => 2, 3 => 4], 4)
    @test !GC._is_connected_gcgraph(disconnected)

    @test_throws ArgumentError GCGraph([1 => 3], 2)
    @test_throws ArgumentError GCGraph([0 => 1], 1)
    @test_throws ArgumentError GCGraph(Pair{Int,Int}[], -1)
end

@testset "Graphs extension" begin
    sparse = build_graph([1 => 3])
    @test sparse isa Graphs.AbstractGraph
    @test nv(sparse) == 3
    @test has_vertex(sparse, 2)
    @test has_edge(sparse, 1, 3)
    @test !is_connected(sparse)

    parallel = build_graph([1 => 2, 1 => 2])
    @test ne(parallel) == 2
    @test collect(edges(parallel)) == [Graphs.SimpleEdge(1, 2), Graphs.SimpleEdge(1, 2)]
    @test GC.gen_distances(parallel; inc=0.25) ≈ [-0.25, 0.25]

    loop = build_graph([1 => 1])
    @test nv(loop) == 1
    @test ne(loop) == 1
    @test collect(edges(loop)) == [Graphs.SimpleEdge(1, 1)]
    @test is_connected(loop)

    mixed = build_graph([1 => 2, 1 => 2, 2 => 3, 2 => 3, 2 => 3])
    @test sort(inneighbors(mixed, 2)) == [1, 3]
    @test sort(outneighbors(mixed, 2)) == [1, 3]
    dists = GC.gen_distances(mixed; inc=0.25)
    @test length(dists) == 5
    @test count(x -> isapprox(x, -0.25), dists) == 2
    @test count(x -> isapprox(x, 0.0), dists) == 1
    @test count(x -> isapprox(x, 0.25), dists) == 2

    @test_throws ArgumentError build_graph([1 => 3], 2)
    @test_throws ArgumentError build_graph([0 => 1], 1)
    @test_throws ArgumentError build_graph(Pair{Int,Int}[], -1)
end

function _relabel_simple(g::Graphs.SimpleGraph{T}, p::AbstractVector{<:Integer}) where {T}
    n = Int(Graphs.nv(g))
    rank = invperm(Int[x for x in p])
    out = Graphs.SimpleGraph{T}(n)
    for e in Graphs.edges(g)
        Graphs.add_edge!(out, T(rank[Int(Graphs.src(e))]), T(rank[Int(Graphs.dst(e))]))
    end
    return out
end

function _relabel_simple(g::Graphs.SimpleDiGraph{T}, p::AbstractVector{<:Integer}) where {T}
    n = Int(Graphs.nv(g))
    rank = invperm(Int[x for x in p])
    out = Graphs.SimpleDiGraph{T}(n)
    for e in Graphs.edges(g)
        Graphs.add_edge!(out, T(rank[Int(Graphs.src(e))]), T(rank[Int(Graphs.dst(e))]))
    end
    return out
end

@testset "Direct zero-allocation GraphsExt verbs" begin
    using Aqua: Aqua
    using Random: Random

    Aqua.test_ambiguities([GraphCombinations, Graphs]; broken=false)

    rng = Random.Xoshiro(505)

    # Undirected test suite: n = 10 (Petersen), 64 (tree), 100 (cycle + disconnected),
    # 300 (dense/twin), 600 (sparse), plus empty, singleton, self-loop, Int32.
    pet = Graphs.smallgraph(:petersen)
    tree64 = Graphs.SimpleGraph(64)
    for u in 1:31
        Graphs.add_edge!(tree64, u, 2u)
        2u + 1 <= 64 && Graphs.add_edge!(tree64, u, 2u + 1)
    end
    cycle100 = Graphs.cycle_graph(100)
    disc100 = Graphs.SimpleGraph(100)
    for blk in 0:9
        off = 10 * blk
        for i in 1:10
            Graphs.add_edge!(disc100, off + i, off + mod1(i + 1, 10))
        end
    end
    # Twin-rich wreath K_4 wr C_75 (n = 300).
    twin300 = Graphs.SimpleGraph(300)
    for blk in 0:74
        off = 4 * blk
        nxt = 4 * mod(blk + 1, 75)
        for i in 1:4
            for j in (i + 1):4
                Graphs.add_edge!(twin300, off + i, off + j)
            end
            for j in 1:4
                Graphs.add_edge!(twin300, off + i, nxt + j)
            end
        end
    end
    sparse600 = Graphs.SimpleGraph(600)
    for i in 1:600
        Graphs.add_edge!(sparse600, i, mod1(i + 1, 600))
        Graphs.add_edge!(sparse600, i, mod1(i + 7, 600))
    end
    loop_g = Graphs.SimpleGraph(5)
    Graphs.add_edge!(loop_g, 1, 2)
    Graphs.add_edge!(loop_g, 2, 2)
    Graphs.add_edge!(loop_g, 3, 4)
    g_i32 = Graphs.SimpleGraph{Int32}(6)
    for i in 1:6
        Graphs.add_edge!(g_i32, Int32(i), Int32(mod1(i + 1, 6)))
    end

    # Directed test suite: n = 10, 64, 100, 300, 600 (cycles, sparse, disconnected, loops).
    dg10 = Graphs.cycle_digraph(10)
    Graphs.add_edge!(dg10, 1, 4)
    Graphs.add_edge!(dg10, 5, 5)
    dg64 = Graphs.SimpleDiGraph(64)
    for i in 1:64
        Graphs.add_edge!(dg64, i, mod1(i + 1, 64))
        Graphs.add_edge!(dg64, i, mod1(i + 5, 64))
    end
    dg100 = Graphs.SimpleDiGraph(100)
    for blk in 0:9
        off = 10 * blk
        for i in 1:10
            Graphs.add_edge!(dg100, off + i, off + mod1(i + 1, 10))
        end
    end
    dg300 = Graphs.SimpleDiGraph(300)
    for i in 1:300
        Graphs.add_edge!(dg300, i, mod1(i + 1, 300))
        Graphs.add_edge!(dg300, i, mod1(i + 11, 300))
        Graphs.add_edge!(dg300, i, mod1(i + 29, 300))
    end
    dg600 = Graphs.SimpleDiGraph(600)
    for i in 1:600
        Graphs.add_edge!(dg600, i, mod1(i + 1, 600))
        Graphs.add_edge!(dg600, i, mod1(i + 13, 600))
    end

    # Edge cases: empty and single vertex.
    @test group_order(canonicalize(Graphs.SimpleGraph(0))) == 1
    @test group_order(canonicalize(Graphs.SimpleGraph(1))) == 1
    @test group_order(canonicalize(Graphs.SimpleDiGraph(0))) == 1
    @test group_order(canonicalize(Graphs.SimpleDiGraph(1))) == 1
    @test is_isomorphic(Graphs.SimpleGraph(0), Graphs.SimpleGraph(0))
    @test is_isomorphic(Graphs.SimpleDiGraph(1), Graphs.SimpleDiGraph(1))
    @test canonical_form(Graphs.SimpleGraph(0)) == Graphs.SimpleGraph(0)
    @test canonical_form(Graphs.SimpleDiGraph(1)) == Graphs.SimpleDiGraph(1)
    @test_throws ArgumentError canonicalize(pet, [1, 2])
    @test_throws ArgumentError is_isomorphic(pet, [1, 2], pet, ones(Int, 10))

    # Mixed-directedness SimpleGraph vs SimpleDiGraph returns false / nothing with 0 B warmed.
    ws_mix = CanonicalizationWorkspace()
    for (ug, dg) in (
        (Graphs.SimpleGraph(0), Graphs.SimpleDiGraph(0)),
        (Graphs.SimpleGraph(1), Graphs.SimpleDiGraph(1)),
        (Graphs.cycle_graph(4), Graphs.cycle_digraph(4)),
    )
        n_mix = Int(Graphs.nv(ug))
        c_mix = ones(Int, n_mix)
        out_mix = Vector{Int}(undef, n_mix)
        @test !is_isomorphic(ug, dg)
        @test !is_isomorphic(dg, ug)
        @test !is_isomorphic!(ws_mix, ug, dg)
        @test !is_isomorphic!(ws_mix, dg, ug)
        @test !is_isomorphic(ug, c_mix, dg, c_mix)
        @test !is_isomorphic(dg, c_mix, ug, c_mix)
        @test !is_isomorphic!(ws_mix, ug, c_mix, dg, c_mix)
        @test !is_isomorphic!(ws_mix, dg, c_mix, ug, c_mix)

        @test isomorphism(ug, dg) === nothing
        @test isomorphism(dg, ug) === nothing
        @test isomorphism!(ws_mix, ug, dg) === nothing
        @test isomorphism!(ws_mix, dg, ug) === nothing
        @test !isomorphism!(out_mix, ws_mix, ug, dg)
        @test !isomorphism!(out_mix, ws_mix, dg, ug)
        @test isomorphism(ug, c_mix, dg, c_mix) === nothing
        @test isomorphism(dg, c_mix, ug, c_mix) === nothing
        @test isomorphism!(ws_mix, ug, c_mix, dg, c_mix) === nothing
        @test isomorphism!(ws_mix, dg, c_mix, ug, c_mix) === nothing
        @test !isomorphism!(out_mix, ws_mix, ug, c_mix, dg, c_mix)
        @test !isomorphism!(out_mix, ws_mix, dg, c_mix, ug, c_mix)

        if iszero(Base.JLOptions().code_coverage)
            @test (@allocated is_isomorphic(ug, dg)) == 0
            @test (@allocated is_isomorphic(dg, ug)) == 0
            @test (@allocated is_isomorphic!(ws_mix, ug, dg)) == 0
            @test (@allocated is_isomorphic!(ws_mix, dg, ug)) == 0
            @test (@allocated is_isomorphic!(ws_mix, ug, c_mix, dg, c_mix)) == 0
            @test (@allocated isomorphism(ug, dg)) == 0
            @test (@allocated isomorphism!(ws_mix, ug, dg)) == 0
            @test (@allocated isomorphism!(out_mix, ws_mix, ug, dg)) == 0
            @test (@allocated isomorphism!(out_mix, ws_mix, dg, c_mix, ug, c_mix)) == 0
        end
    end
    @test_throws ArgumentError is_isomorphic(
        Graphs.cycle_graph(4), [1, 2], Graphs.cycle_digraph(4), ones(Int, 4)
    )
    @test_throws ArgumentError isomorphism(
        Graphs.cycle_digraph(4), ones(Int, 4), Graphs.cycle_graph(4), [1, 2]
    )

    ws = CanonicalizationWorkspace()

    for sg in (
        pet,
        tree64,
        cycle100,
        disc100,
        twin300,
        sparse600,
        loop_g,
        g_i32,
        dg10,
        dg64,
        dg100,
        dg300,
        dg600,
    )
        n = Int(Graphs.nv(sg))
        cg_ref = Graphs.is_directed(sg) ? ColoredDiGraph(sg) : ColoredGraph(sg)
        p = Random.randperm(rng, n)
        sg_perm = _relabel_simple(sg, p)
        colors = [mod1(i, 3) for i in 1:n]
        colors_perm = colors[p]
        cg_col_ref =
            Graphs.is_directed(sg) ? ColoredDiGraph(sg, colors) : ColoredGraph(sg, colors)

        # Uncolored correctness: exact match with ColoredGraph / ColoredDiGraph.
        c_sg = canonicalize(sg)
        c_ref = canonicalize(cg_ref)
        @test canonical_permutation(c_sg) == canonical_permutation(c_ref)
        @test group_order(c_sg) == group_order(c_ref)
        @test canonical_hash128(sg) == canonical_hash128(cg_ref)
        @test canonical_hash128(sg) == canonical_hash128(sg_perm)

        cf_sg = canonical_form(sg)
        @test typeof(cf_sg) == typeof(sg)
        @test cf_sg == canonical_form(sg, c_sg)
        @test cf_sg == canonical_form(sg_perm)
        @test cf_sg == (
            if Graphs.is_directed(sg)
                Graphs.SimpleDiGraph(canonical_form(cg_ref))
            else
                Graphs.SimpleGraph(canonical_form(cg_ref))
            end
        )

        G_sg = automorphism_group(sg)
        G_ref = automorphism_group(cg_ref)
        @test group_order(G_sg) == group_order(G_ref)
        @test orbits(G_sg) == orbits(G_ref)

        cw_sg, Gw_sg = canonicalize_with_group(sg)
        @test group_order(cw_sg) == group_order(c_ref)
        @test group_order(Gw_sg) == group_order(G_ref)
        @test orbits(Gw_sg) == orbits(G_ref)

        @test is_isomorphic(sg, sg_perm)
        q = isomorphism(sg, sg_perm)
        @test q !== nothing && _relabel_simple(sg, q) == sg_perm
        q_ws = isomorphism!(ws, sg, sg_perm)
        @test q_ws !== nothing && _relabel_simple(sg, q_ws) == sg_perm

        # Colored correctness.
        c_col = canonicalize(sg, colors)
        c_col_ref = canonicalize(cg_col_ref)
        @test canonical_permutation(c_col) == canonical_permutation(c_col_ref)
        @test group_order(c_col) == group_order(c_col_ref)
        @test canonical_hash128(sg, colors) == canonical_hash128(cg_col_ref)
        @test canonical_hash128(sg, colors) == canonical_hash128(sg_perm, colors_perm)
        @test canonical_form(sg, colors) == canonical_form(sg_perm, colors_perm)
        @test group_order(automorphism_group(sg, colors)) ==
            group_order(automorphism_group(cg_col_ref))
        cw_col, Gw_col = canonicalize_with_group(sg, colors)
        @test group_order(cw_col) == group_order(c_col_ref)
        @test group_order(Gw_col) == group_order(automorphism_group(cg_col_ref))
        @test orbits(Gw_col) == orbits(automorphism_group(cg_col_ref))
        @test is_isomorphic(sg, colors, sg_perm, colors_perm)
        q_col = isomorphism(sg, colors, sg_perm, colors_perm)
        @test q_col !== nothing && _relabel_simple(sg, q_col) == sg_perm
        @test colors[q_col] == colors_perm
        q_col_ws = isomorphism!(ws, sg, colors, sg_perm, colors_perm)
        @test q_col_ws !== nothing && _relabel_simple(sg, q_col_ws) == sg_perm
        @test colors[q_col_ws] == colors_perm

        # Negative colored test.
        bad_colors = copy(colors_perm)
        bad_colors[1] += 10
        @test !is_isomorphic(sg, colors, sg_perm, bad_colors)
        @test isomorphism(sg, colors, sg_perm, bad_colors) === nothing
        @test isomorphism!(ws, sg, colors, sg_perm, bad_colors) === nothing

        # Zero-allocation verification after warmup on workspace verbs.
        out = Vector{Int}(undef, n)
        canonicalize!(ws, sg, colors)
        automorphism_group!(ws, sg, colors)
        canonicalize_with_group!(ws, sg, colors)
        canonical_hash128!(ws, sg, colors)
        is_isomorphic!(ws, sg, colors, sg_perm, colors_perm)
        isomorphism!(out, ws, sg, colors, sg_perm, colors_perm)

        canonicalize!(ws, sg)
        automorphism_group!(ws, sg)
        canonicalize_with_group!(ws, sg)
        canonical_hash128!(ws, sg)
        is_isomorphic!(ws, sg, sg_perm)
        isomorphism!(out, ws, sg, sg_perm)

        a_can = @allocated canonicalize!(ws, sg)
        a_aut = @allocated automorphism_group!(ws, sg)
        a_cwg = @allocated canonicalize_with_group!(ws, sg)
        a_hsh = @allocated canonical_hash128!(ws, sg)
        a_iso = @allocated is_isomorphic!(ws, sg, sg_perm)
        a_map = @allocated isomorphism!(out, ws, sg, sg_perm)

        a_can_c = @allocated canonicalize!(ws, sg, colors)
        a_aut_c = @allocated automorphism_group!(ws, sg, colors)
        a_cwg_c = @allocated canonicalize_with_group!(ws, sg, colors)
        a_hsh_c = @allocated canonical_hash128!(ws, sg, colors)
        a_iso_c = @allocated is_isomorphic!(ws, sg, colors, sg_perm, colors_perm)
        a_map_c = @allocated isomorphism!(out, ws, sg, colors, sg_perm, colors_perm)

        if iszero(Base.JLOptions().code_coverage)
            @test a_can == 0
            @test a_aut == 0
            @test a_cwg == 0
            @test a_hsh == 0
            @test a_iso == 0
            @test a_map == 0
            @test a_can_c == 0
            @test a_aut_c == 0
            @test a_cwg_c == 0
            @test a_hsh_c == 0
            @test a_iso_c == 0
            @test a_map_c == 0
        end
    end
end

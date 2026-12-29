using Test
using GraphCombinations
import GraphCombinations as GC

@test !any(pkgid -> pkgid.name == "Graphs", keys(Base.loaded_modules))

using Graphs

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
    @test is_isomorphic(Graphs.SimpleDiGraph(0), Graphs.SimpleDiGraph(0))
    @test is_isomorphic(Graphs.SimpleDiGraph(1), Graphs.SimpleDiGraph(1))
    @test isomorphism(Graphs.SimpleGraph(0), Graphs.SimpleGraph(0)) == (true, Int[])
    @test isomorphism(Graphs.SimpleDiGraph(0), Graphs.SimpleDiGraph(0)) == (true, Int[])
    @test isomorphism(Graphs.SimpleGraph(0), Int[], Graphs.SimpleGraph(0), Int[]) ==
        (true, Int[])
    @test isomorphism(Graphs.SimpleGraph(0), Graphs.SimpleDiGraph(0)) == (false, Int[])
    @test isomorphism(Graphs.SimpleDiGraph(0), Graphs.SimpleGraph(0)) == (false, Int[])
    let ws0 = CanonicalizationWorkspace(), out0 = [9, 8]
        @test isomorphism!(out0, ws0, Graphs.SimpleGraph(0), Graphs.SimpleGraph(0))
        @test isempty(out0)
        out_keep = [7, 6]
        @test !isomorphism!(out_keep, ws0, Graphs.SimpleGraph(0), Graphs.SimpleDiGraph(0))
        @test out_keep == [7, 6]
    end
    @test canonical_form(Graphs.SimpleGraph(0)) == Graphs.SimpleGraph(0)
    @test canonical_form(Graphs.SimpleDiGraph(1)) == Graphs.SimpleDiGraph(1)
    @test_throws ArgumentError ColoredGraph(pet, [1, 2])
    @test_throws ArgumentError ColoredDiGraph(pet, [1, 2])
    @test_throws ArgumentError ColoredDiGraph(dg10, [1, 2])
    @test_throws ArgumentError canonicalize(pet, [1, 2])
    @test_throws ArgumentError is_isomorphic(pet, [1, 2], pet, ones(Int, 10))
    let ws_err = CanonicalizationWorkspace(), cols10 = ones(Int, 10)
        @test_throws MethodError isomorphism!(ws_err, pet, pet)
        @test_throws MethodError isomorphism!(ws_err, pet, cols10, pet, cols10)
        @test_throws MethodError isomorphism!(ws_err, dg10, dg10)
        @test_throws MethodError isomorphism!(ws_err, dg10, cols10, dg10, cols10)
    end

    # Mixed-directedness SimpleGraph vs SimpleDiGraph returns false / (false, Int[]) with 0 B warmed.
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

        @test isomorphism(ug, dg) == (false, Int[])
        @test isomorphism(dg, ug) == (false, Int[])
        @test !isomorphism!(out_mix, ws_mix, ug, dg)
        @test !isomorphism!(out_mix, ws_mix, dg, ug)
        @test isomorphism(ug, c_mix, dg, c_mix) == (false, Int[])
        @test isomorphism(dg, c_mix, ug, c_mix) == (false, Int[])
        @test !isomorphism!(out_mix, ws_mix, ug, c_mix, dg, c_mix)
        @test !isomorphism!(out_mix, ws_mix, dg, c_mix, ug, c_mix)

        if VERSION >= v"1.11" && iszero(Base.JLOptions().code_coverage)
            @test (@allocated is_isomorphic(ug, dg)) == 0
            @test (@allocated is_isomorphic(dg, ug)) == 0
            @test (@allocated is_isomorphic!(ws_mix, ug, dg)) == 0
            @test (@allocated is_isomorphic!(ws_mix, dg, ug)) == 0
            @test (@allocated is_isomorphic!(ws_mix, ug, c_mix, dg, c_mix)) == 0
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
        ok_iso, q = isomorphism(sg, sg_perm)
        @test ok_iso && _relabel_simple(sg, q) == sg_perm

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
        ok_col, q_col = isomorphism(sg, colors, sg_perm, colors_perm)
        @test ok_col && _relabel_simple(sg, q_col) == sg_perm
        @test colors[q_col] == colors_perm

        # Negative colored test.
        bad_colors = copy(colors_perm)
        bad_colors[1] += 10
        @test !is_isomorphic(sg, colors, sg_perm, bad_colors)
        @test isomorphism(sg, colors, sg_perm, bad_colors) == (false, Int[])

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

        if VERSION >= v"1.11" && iszero(Base.JLOptions().code_coverage)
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

struct DummySimpleGraph <: Graphs.AbstractSimpleGraph{Int}
    inner::Graphs.SimpleGraph{Int}
end
Graphs.nv(g::DummySimpleGraph) = Graphs.nv(g.inner)
Graphs.ne(g::DummySimpleGraph) = Graphs.ne(g.inner)
Graphs.edges(g::DummySimpleGraph) = Graphs.edges(g.inner)
Graphs.is_directed(::Type{DummySimpleGraph}) = false

struct DummySimpleDiGraph <: Graphs.AbstractSimpleGraph{Int}
    inner::Graphs.SimpleDiGraph{Int}
end
Graphs.nv(g::DummySimpleDiGraph) = Graphs.nv(g.inner)
Graphs.ne(g::DummySimpleDiGraph) = Graphs.ne(g.inner)
Graphs.edges(g::DummySimpleDiGraph) = Graphs.edges(g.inner)
Graphs.is_directed(::Type{DummySimpleDiGraph}) = true

@testset "Custom Graphs.AbstractSimpleGraph fallback verbs" begin
    sg = Graphs.cycle_graph(5)
    sg_perm = _relabel_simple(sg, [3, 5, 1, 4, 2])
    dg = Graphs.cycle_digraph(5)
    dg_perm = _relabel_simple(dg, [3, 5, 1, 4, 2])
    cols = [1, 1, 2, 2, 1]
    cols_perm = cols[[3, 5, 1, 4, 2]]

    for (raw, raw_perm, wrap) in
        ((sg, sg_perm, DummySimpleGraph), (dg, dg_perm, DummySimpleDiGraph))
        g = wrap(raw)
        h = wrap(raw_perm)

        @test canonical_permutation(canonicalize(g)) ==
            canonical_permutation(canonicalize(raw))
        @test canonical_permutation(canonicalize(g, cols)) ==
            canonical_permutation(canonicalize(raw, cols))
        @test canonical_hash128(g) == canonical_hash128(raw)
        @test canonical_hash128(g, cols) == canonical_hash128(raw, cols)
        @test group_order(automorphism_group(g)) == group_order(automorphism_group(raw))
        @test group_order(automorphism_group(g, cols)) ==
            group_order(automorphism_group(raw, cols))
        cw, Gw = canonicalize_with_group(g)
        @test group_order(cw) == group_order(Gw) == group_order(canonicalize(raw))
        cw_c, Gw_c = canonicalize_with_group(g, cols)
        @test group_order(cw_c) == group_order(Gw_c) == group_order(canonicalize(raw, cols))

        @test is_isomorphic(g, h)
        @test is_isomorphic(g, raw_perm)
        @test is_isomorphic(g, cols, h, cols_perm)
        ok, q = isomorphism(g, h)
        @test ok && _relabel_simple(raw, q) == raw_perm
        ok_c, q_c = isomorphism(g, cols, h, cols_perm)
        @test ok_c && _relabel_simple(raw, q_c) == raw_perm && cols[q_c] == cols_perm

        # Wrong-length colors throw ArgumentError on conversions and custom fallbacks.
        bad_cols = [1, 2]
        if !Graphs.is_directed(g)
            @test_throws ArgumentError ColoredGraph(g, bad_cols)
        end
        @test_throws ArgumentError ColoredDiGraph(g, bad_cols)
        @test_throws ArgumentError canonicalize(g, bad_cols)
        @test_throws ArgumentError canonical_hash128(g, bad_cols)
        @test_throws ArgumentError automorphism_group(g, bad_cols)
        @test_throws ArgumentError canonicalize_with_group(g, bad_cols)
        @test_throws ArgumentError is_isomorphic(g, bad_cols, h, cols_perm)
        @test_throws ArgumentError is_isomorphic(g, cols, h, bad_cols)
        @test_throws ArgumentError isomorphism(g, bad_cols, h, cols_perm)
        @test_throws ArgumentError isomorphism(g, cols, h, bad_cols)
    end

    @test !is_isomorphic(DummySimpleGraph(sg), DummySimpleDiGraph(dg))
    @test isomorphism(DummySimpleGraph(sg), DummySimpleDiGraph(dg)) == (false, Int[])
    @test !is_isomorphic(DummySimpleGraph(sg), cols, DummySimpleDiGraph(dg), cols)
    @test isomorphism(DummySimpleGraph(sg), cols, DummySimpleDiGraph(dg), cols) ==
        (false, Int[])
end

@testset "GraphsExt subgraph embeddings" begin
    tri = Graphs.complete_graph(3)
    k4 = Graphs.complete_graph(4)
    c4 = Graphs.cycle_graph(4)
    @test count_embeddings(tri, k4) == 4
    @test count_embeddings(tri, k4; labeled=true) == 24
    @test has_embedding(tri, k4)
    @test !has_embedding(tri, c4)
    ok, phi = find_embedding(tri, k4; mandatory=[1 => 4])
    @test ok && phi[1] == 4 && length(unique(phi)) == 3
    seen = Vector{Int}[]
    foreach_embedding(m -> push!(seen, copy(m)), tri, k4; max_matches=2)
    @test length(seen) == 2

    # Vertex-colored Graphs.SimpleGraph and Graphs.SimpleDiGraph embeddings.
    @test count_embeddings(tri, [1, 1, 2], k4, [1, 1, 2, 2]) == 2
    @test has_embedding(tri, [1, 1, 2], k4, [1, 1, 2, 2])
    @test !has_embedding(tri, [1, 2, 3], k4, [1, 1, 2, 2])

    dtri = Graphs.SimpleDiGraph(3)
    Graphs.add_edge!(dtri, 1, 2)
    Graphs.add_edge!(dtri, 2, 3)
    Graphs.add_edge!(dtri, 3, 1)
    dk4 = Graphs.complete_digraph(4)
    @test count_embeddings(dtri, dk4; induced=false) == 8
    @test has_embedding(dtri, dk4; induced=false)
    @test_throws ArgumentError count_embeddings(tri, dk4)
    @test_throws ArgumentError has_embedding(tri, dk4)
    @test_throws ArgumentError find_embedding(tri, dk4)
    @test_throws ArgumentError foreach_embedding(_ -> nothing, tri, dk4)
end

struct VertexParityPredicate end
(::VertexParityPredicate)(u, v) = isodd(u) == isodd(v)

struct EdgeSumPredicate
    modulus::Int
end
function (p::EdgeSumPredicate)(e1, e2)
    return mod(Int(Graphs.src(e1)) + Int(Graphs.dst(e1)), p.modulus) ==
           mod(Int(Graphs.src(e2)) + Int(Graphs.dst(e2)), p.modulus)
end

@testset "Graphs.Experimental GraphCombinationsAlg" begin
    using Random: Random

    alg = GraphCombinationsAlg()
    vf2 = Graphs.Experimental.VF2()
    @test alg isa Graphs.Experimental.IsomorphismAlgorithm

    function check_all_nine_against_vf2(
        g1::Graphs.AbstractGraph,
        g2::Graphs.AbstractGraph;
        vertex_relation=nothing,
        edge_relation=nothing,
    )
        kw = (vertex_relation=vertex_relation, edge_relation=edge_relation)
        @test Graphs.Experimental.has_isomorph(g1, g2, alg; kw...) ==
            Graphs.Experimental.has_isomorph(g1, g2, vf2; kw...)
        @test Graphs.Experimental.count_isomorph(g1, g2, alg; kw...) ==
            Graphs.Experimental.count_isomorph(g1, g2, vf2; kw...)
        ch_iso = Graphs.Experimental.all_isomorph(g1, g2, alg; kw...)
        @test ch_iso isa Channel{Vector{Tuple{eltype(g1),eltype(g2)}}}
        got_iso = sort(collect(ch_iso))
        ref_iso = sort(collect(Graphs.Experimental.all_isomorph(g1, g2, vf2; kw...)))
        @test got_iso == ref_iso
        @test length(got_iso) == Graphs.Experimental.count_isomorph(g1, g2, alg; kw...)

        @test Graphs.Experimental.has_induced_subgraphisomorph(g1, g2, alg; kw...) ==
            Graphs.Experimental.has_induced_subgraphisomorph(g1, g2, vf2; kw...)
        @test Graphs.Experimental.count_induced_subgraphisomorph(g1, g2, alg; kw...) ==
            Graphs.Experimental.count_induced_subgraphisomorph(g1, g2, vf2; kw...)
        ch_ind = Graphs.Experimental.all_induced_subgraphisomorph(g1, g2, alg; kw...)
        @test ch_ind isa Channel{Vector{Tuple{eltype(g1),eltype(g2)}}}
        got_ind = sort(collect(ch_ind))
        ref_ind = sort(
            collect(Graphs.Experimental.all_induced_subgraphisomorph(g1, g2, vf2; kw...))
        )
        @test got_ind == ref_ind
        @test length(got_ind) ==
            Graphs.Experimental.count_induced_subgraphisomorph(g1, g2, alg; kw...)

        @test Graphs.Experimental.has_subgraphisomorph(g1, g2, alg; kw...) ==
            Graphs.Experimental.has_subgraphisomorph(g1, g2, vf2; kw...)
        @test Graphs.Experimental.count_subgraphisomorph(g1, g2, alg; kw...) ==
            Graphs.Experimental.count_subgraphisomorph(g1, g2, vf2; kw...)
        ch_sub = Graphs.Experimental.all_subgraphisomorph(g1, g2, alg; kw...)
        @test ch_sub isa Channel{Vector{Tuple{eltype(g1),eltype(g2)}}}
        got_sub = sort(collect(ch_sub))
        ref_sub = sort(
            collect(Graphs.Experimental.all_subgraphisomorph(g1, g2, vf2; kw...))
        )
        @test got_sub == ref_sub
        @test length(got_sub) ==
            Graphs.Experimental.count_subgraphisomorph(g1, g2, alg; kw...)
    end

    # Undirected standard graphs, grids, cubic graphs, disconnected, smaller host.
    @test Graphs.Experimental.has_isomorph(Graphs.grid([2, 3]), Graphs.grid([3, 2]), alg)
    for (g1, g2) in (
        (Graphs.complete_graph(5), Graphs.complete_graph(4)),
        (Graphs.complete_graph(5), Graphs.cycle_graph(4)),
        (Graphs.complete_graph(3), Graphs.complete_graph(4)),
        (Graphs.path_graph(4), Graphs.path_graph(3)),
        (Graphs.path_graph(3), Graphs.SimpleGraph(2)),
        (Graphs.wheel_graph(6), Graphs.cycle_graph(4)),
        (Graphs.star_graph(4), Graphs.star_graph(4)),
        (Graphs.cycle_graph(5), Graphs.cycle_graph(5)),
        (Graphs.SimpleGraph(0), Graphs.SimpleGraph(0)),
        (Graphs.SimpleGraph(3), Graphs.SimpleGraph(0)),
        (Graphs.SimpleGraph(0), Graphs.SimpleGraph(2)),
        (Graphs.SimpleGraph(1), Graphs.SimpleGraph(1)),
    )
        check_all_nine_against_vf2(g1, g2)
    end

    # Directed graphs, empty/singleton digraphs, asymmetric digraphs.
    d_asym = Graphs.SimpleDiGraph(4)
    for (u, v) in ((1, 2), (2, 3), (3, 1), (3, 4), (4, 2))
        Graphs.add_edge!(d_asym, u, v)
    end
    d_pat = Graphs.SimpleDiGraph(3)
    for (u, v) in ((1, 2), (2, 3), (3, 1))
        Graphs.add_edge!(d_pat, u, v)
    end
    d_single = Graphs.SimpleDiGraph(2)
    Graphs.add_edge!(d_single, 2, 1)
    for (g1, g2) in (
        (d_asym, d_pat),
        (d_asym, d_asym),
        (d_pat, d_asym),
        (Graphs.cycle_digraph(4), Graphs.path_digraph(3)),
        (Graphs.path_digraph(4), Graphs.path_digraph(2)),
        (Graphs.complete_digraph(4), Graphs.cycle_digraph(3)),
        (d_single, d_single),
        (Graphs.SimpleDiGraph(0), Graphs.SimpleDiGraph(0)),
        (Graphs.SimpleDiGraph(3), Graphs.SimpleDiGraph(0)),
        (Graphs.SimpleDiGraph(1), Graphs.SimpleDiGraph(1)),
    )
        check_all_nine_against_vf2(g1, g2)
    end

    # Self-loop semantics on undirected and directed graphs.
    u_loop = Graphs.SimpleGraph(2)
    Graphs.add_edge!(u_loop, 1, 1)
    Graphs.add_edge!(u_loop, 1, 2)
    u_loop1 = Graphs.SimpleGraph(1)
    Graphs.add_edge!(u_loop1, 1, 1)
    u_noloop1 = Graphs.SimpleGraph(1)
    for (g1, g2) in (
        (u_loop1, u_loop1),
        (u_loop1, u_noloop1),
        (u_noloop1, u_loop1),
        (u_loop, u_loop1),
        (u_loop, u_noloop1),
        (u_loop, u_loop),
    )
        check_all_nine_against_vf2(g1, g2)
    end

    d_loop = Graphs.SimpleDiGraph(2)
    Graphs.add_edge!(d_loop, 1, 1)
    Graphs.add_edge!(d_loop, 1, 2)
    d_loop1 = Graphs.SimpleDiGraph(1)
    Graphs.add_edge!(d_loop1, 1, 1)
    d_noloop1 = Graphs.SimpleDiGraph(1)
    for (g1, g2) in (
        (d_loop1, d_loop1),
        (d_loop1, d_noloop1),
        (d_noloop1, d_loop1),
        (d_loop, d_loop1),
        (d_loop, d_noloop1),
    )
        check_all_nine_against_vf2(g1, g2)
    end

    # Frucht graph exact mapping order: (u in g1, v in g2) ordered by v = 1..nv(g2).
    rng = Random.Xoshiro(77)
    frucht = Graphs.smallgraph(:frucht)
    perm = Random.randperm(rng, Graphs.nv(frucht))
    frucht_perm = Graphs.SimpleGraph(Graphs.nv(frucht))
    for e in Graphs.edges(frucht)
        Graphs.add_edge!(frucht_perm, perm[Graphs.src(e)], perm[Graphs.dst(e)])
    end
    got_perm = map(first, first(Graphs.Experimental.all_isomorph(frucht_perm, frucht, alg)))
    @test got_perm == perm

    # Custom vertex_relation and edge_relation (functions and callable structs).
    col1 = [1, 1, 2, 1]
    col2 = [1, 2, 1]
    vrel_path(u, v) = col1[u] == col2[v]
    check_all_nine_against_vf2(
        Graphs.path_graph(4), Graphs.path_graph(3); vertex_relation=vrel_path
    )
    check_all_nine_against_vf2(
        Graphs.path_digraph(4), Graphs.path_digraph(3); vertex_relation=vrel_path
    )
    check_all_nine_against_vf2(
        Graphs.cycle_digraph(3),
        Graphs.cycle_digraph(3);
        vertex_relation=(u, v) -> [1, 1, 2][u] == [2, 1, 1][v],
    )
    check_all_nine_against_vf2(
        Graphs.complete_graph(4), Graphs.complete_graph(4); vertex_relation=(u, v) -> false
    )
    check_all_nine_against_vf2(
        Graphs.complete_graph(4), Graphs.complete_graph(3); edge_relation=(e1, e2) -> false
    )

    # Edge-weight predicates on undirected and directed graphs.
    w_host = Dict(
        Graphs.Edge(1, 2) => 2,
        Graphs.Edge(2, 1) => 2,
        Graphs.Edge(2, 3) => 1,
        Graphs.Edge(3, 2) => 1,
        Graphs.Edge(3, 4) => 2,
        Graphs.Edge(4, 3) => 2,
        Graphs.Edge(4, 1) => 1,
        Graphs.Edge(1, 4) => 1,
    )
    w_pat = Dict(
        Graphs.Edge(1, 2) => 2,
        Graphs.Edge(2, 1) => 2,
        Graphs.Edge(2, 3) => 1,
        Graphs.Edge(3, 2) => 1,
    )
    erel_w(e1, e2) = get(w_host, e1, 0) == get(w_pat, e2, -1)
    check_all_nine_against_vf2(
        Graphs.cycle_graph(4), Graphs.path_graph(3); edge_relation=erel_w
    )
    check_all_nine_against_vf2(
        Graphs.cycle_digraph(4), Graphs.path_digraph(3); edge_relation=erel_w
    )
    # Combined vertex_relation + edge_relation.
    check_all_nine_against_vf2(
        Graphs.cycle_graph(4),
        Graphs.path_graph(3);
        vertex_relation=(u, v) -> isodd(u) == isodd(v),
        edge_relation=erel_w,
    )
    # Callable struct predicates (supported without Union{Nothing, Function} restriction).
    @test Graphs.Experimental.count_induced_subgraphisomorph(
        Graphs.cycle_graph(4),
        Graphs.path_graph(3),
        alg;
        vertex_relation=VertexParityPredicate(),
    ) == Graphs.Experimental.count_induced_subgraphisomorph(
        Graphs.cycle_graph(4),
        Graphs.path_graph(3),
        vf2;
        vertex_relation=(u, v) -> isodd(u) == isodd(v),
    )
    @test Graphs.Experimental.count_isomorph(
        Graphs.cycle_graph(4), Graphs.cycle_graph(4), alg; edge_relation=EdgeSumPredicate(2)
    ) == Graphs.Experimental.count_isomorph(
        Graphs.cycle_graph(4),
        Graphs.cycle_graph(4),
        vf2;
        edge_relation=(e1, e2) -> EdgeSumPredicate(2)(e1, e2),
    )

    # Non-Int64 vertex types and heterogeneous vertex eltypes (Int32 host, Int64 pattern).
    g32 = Graphs.SimpleGraph{Int32}(4)
    for (u, v) in ((1, 2), (2, 3), (3, 4), (4, 1))
        Graphs.add_edge!(g32, Int32(u), Int32(v))
    end
    p64 = Graphs.path_graph(3)
    @test Graphs.Experimental.has_isomorph(g32, Graphs.cycle_graph(4), alg)
    @test Graphs.Experimental.count_isomorph(g32, Graphs.cycle_graph(4), alg) == 8
    ch_het = Graphs.Experimental.all_induced_subgraphisomorph(g32, p64, alg)
    @test ch_het isa Channel{Vector{Tuple{Int32,Int64}}}
    @test length(collect(ch_het)) == 8
    @test Graphs.Experimental.has_induced_subgraphisomorph(
        g32,
        p64,
        alg;
        vertex_relation=(u, v) -> (u isa Int32 && v isa Int64 && u == Int32(v)),
        edge_relation=(e1, e2) ->
            (e1 isa Graphs.SimpleEdge{Int32} && e2 isa Graphs.SimpleEdge{Int64}),
    )

    # Fast canonicalization/automorphism path on symmetric and strongly regular graphs.
    k12 = Graphs.complete_graph(12)
    @test Graphs.Experimental.has_isomorph(k12, k12, alg)
    @test Graphs.Experimental.count_isomorph(k12, k12, alg) == factorial(12)

    rook4 = Graphs.SimpleGraph(16)
    shrikhande = Graphs.SimpleGraph(16)
    for r in 0:3, c in 0:3
        u = 4r + c + 1
        for k in 0:3
            k != c && Graphs.add_edge!(rook4, u, 4r + k + 1)
            k != r && Graphs.add_edge!(rook4, u, 4k + c + 1)
        end
        for (dr, dc) in ((0, 1), (0, 3), (1, 0), (3, 0), (1, 1), (3, 3))
            Graphs.add_edge!(shrikhande, u, 4 * mod(r + dr, 4) + mod(c + dc, 4) + 1)
        end
    end
    @test !Graphs.Experimental.has_isomorph(rook4, shrikhande, alg)
    @test Graphs.Experimental.count_isomorph(rook4, shrikhande, alg) == 0
    @test isempty(Graphs.Experimental.all_isomorph(rook4, shrikhande, alg))

    # Mixed directedness behavior.
    @test !Graphs.Experimental.has_isomorph(
        Graphs.cycle_graph(3), Graphs.cycle_digraph(3), alg
    )
    @test Graphs.Experimental.count_isomorph(
        Graphs.cycle_graph(3), Graphs.cycle_digraph(3), alg
    ) == 0
    @test isempty(
        Graphs.Experimental.all_isomorph(
            Graphs.cycle_graph(3), Graphs.cycle_digraph(3), alg
        ),
    )
    @test_throws ArgumentError Graphs.Experimental.has_subgraphisomorph(
        Graphs.cycle_graph(4), Graphs.path_digraph(3), alg
    )
    @test_throws ArgumentError Graphs.Experimental.count_subgraphisomorph(
        Graphs.cycle_graph(4), Graphs.path_digraph(3), alg
    )
    @test_throws ArgumentError Graphs.Experimental.all_subgraphisomorph(
        Graphs.cycle_graph(4), Graphs.path_digraph(3), alg
    )
    @test_throws ArgumentError Graphs.Experimental.has_induced_subgraphisomorph(
        Graphs.cycle_graph(4), Graphs.path_digraph(3), alg
    )
    @test_throws ArgumentError Graphs.Experimental.count_induced_subgraphisomorph(
        Graphs.cycle_graph(4), Graphs.path_digraph(3), alg
    )
    @test_throws ArgumentError Graphs.Experimental.all_induced_subgraphisomorph(
        Graphs.cycle_graph(4), Graphs.path_digraph(3), alg
    )
end

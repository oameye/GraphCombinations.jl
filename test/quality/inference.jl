using Test
using GraphCombinations
using Graphs: Graphs, SimpleGraph, SimpleDiGraph, add_edge!
using Random: Xoshiro, rand!

struct InferDummyGraph <: Graphs.AbstractSimpleGraph{Int}
    inner::SimpleGraph{Int}
end
Graphs.nv(g::InferDummyGraph) = Graphs.nv(g.inner)
Graphs.ne(g::InferDummyGraph) = Graphs.ne(g.inner)
Graphs.edges(g::InferDummyGraph) = Graphs.edges(g.inner)
Graphs.is_directed(::Type{InferDummyGraph}) = false

struct InferDummyDiGraph <: Graphs.AbstractSimpleGraph{Int}
    inner::SimpleDiGraph{Int}
end
Graphs.nv(g::InferDummyDiGraph) = Graphs.nv(g.inner)
Graphs.ne(g::InferDummyDiGraph) = Graphs.ne(g.inner)
Graphs.edges(g::InferDummyDiGraph) = Graphs.edges(g.inner)
Graphs.is_directed(::Type{InferDummyDiGraph}) = true

@testset "Public API inference" begin
    ws = @inferred CanonicalizationWorkspace()
    g = @inferred ColoredGraph(8, [i => mod1(i + 1, 8) for i in 1:8])
    d = @inferred ColoredDiGraph(8, [i => mod1(i + 1, 8) for i in 1:8])

    c_u = @inferred canonicalize!(ws, g)
    c_d = @inferred canonicalize!(ws, d)
    @test (@inferred canonical_form(g, c_u)) isa ColoredGraph
    @test (@inferred canonical_form(d, c_d)) isa ColoredDiGraph
    @test (@inferred automorphism_group!(ws, g)) !== nothing
    @test (@inferred automorphism_group!(ws, d)) !== nothing
    @test (@inferred canonicalize_with_group!(ws, g)) isa Tuple
    @test (@inferred canonicalize_with_group!(ws, d)) isa Tuple
    @test (@inferred canonical_hash128!(ws, g)) isa UInt128
    @test (@inferred canonical_hash128!(ws, d)) isa UInt128
    @test (@inferred is_isomorphic!(ws, g, g)) === true
    @test (@inferred is_isomorphic!(ws, g, d)) === false
    out = zeros(Int, 8)
    @test (@inferred isomorphism!(out, ws, g, g)) === true
    @test (@inferred isomorphism!(out, ws, g, d)) === false

    # GraphBuilder
    b = @inferred GraphBuilder{ColoredGraph}()
    for _ in 1:6
        push_vertex!(b, 1)
    end
    for i in 1:6
        push!(b, (i, mod1(i + 1, 6), 1))
    end
    @test (@inferred canonicalize!(ws, b)) !== nothing
    @test (@inferred automorphism_group!(ws, b)) !== nothing
    @test (@inferred canonicalize_with_group!(ws, b)) isa Tuple
    @test (@inferred canonical_hash128!(ws, b)) isa UInt128
    @test (@inferred canonical_form(b)) isa ColoredGraph

    # GraphsExt (SimpleGraph, SimpleDiGraph, colored overloads, custom AbstractGraph fallbacks)
    sg = SimpleGraph(6)
    sdg = SimpleDiGraph(6)
    for i in 1:6
        add_edge!(sg, i, mod1(i + 1, 6))
        add_edge!(sdg, i, mod1(i + 1, 6))
    end
    cols6 = [1, 2, 1, 2, 1, 2]
    out6 = zeros(Int, 6)
    for g_ext in (sg, sdg)
        @test (@inferred canonicalize!(ws, g_ext)) !== nothing
        @test (@inferred automorphism_group!(ws, g_ext)) !== nothing
        @test (@inferred canonicalize_with_group!(ws, g_ext)) isa Tuple
        @test (@inferred canonical_hash128!(ws, g_ext)) isa UInt128
        @test (@inferred canonical_form(g_ext)) isa typeof(g_ext)
        @test (@inferred is_isomorphic!(ws, g_ext, g_ext)) === true
        @test (@inferred isomorphism!(out6, ws, g_ext, g_ext)) === true

        @test (@inferred canonicalize!(ws, g_ext, cols6)) !== nothing
        @test (@inferred automorphism_group!(ws, g_ext, cols6)) !== nothing
        @test (@inferred canonicalize_with_group!(ws, g_ext, cols6)) isa Tuple
        @test (@inferred canonical_hash128!(ws, g_ext, cols6)) isa UInt128
        @test (@inferred canonical_form(g_ext, cols6)) isa typeof(g_ext)
        @test (@inferred is_isomorphic!(ws, g_ext, cols6, g_ext, cols6)) === true
        @test (@inferred isomorphism!(out6, ws, g_ext, cols6, g_ext, cols6)) === true
    end
    @test (@inferred is_isomorphic!(ws, sg, sdg)) === false
    @test (@inferred is_isomorphic!(ws, sg, cols6, sdg, cols6)) === false
    @test (@inferred isomorphism!(out6, ws, sg, sdg)) === false

    for dg_wrap in (InferDummyGraph(sg), InferDummyDiGraph(sdg))
        @test (@inferred canonicalize(dg_wrap)) !== nothing
        @test (@inferred canonicalize(dg_wrap, cols6)) !== nothing
        @test (@inferred canonical_hash128(dg_wrap)) isa UInt128
        @test (@inferred canonical_hash128(dg_wrap, cols6)) isa UInt128
        @test (@inferred automorphism_group(dg_wrap)) !== nothing
        @test (@inferred automorphism_group(dg_wrap, cols6)) !== nothing
        @test (@inferred canonicalize_with_group(dg_wrap)) isa Tuple
        @test (@inferred canonicalize_with_group(dg_wrap, cols6)) isa Tuple
        @test (@inferred is_isomorphic(dg_wrap, dg_wrap)) === true
        @test (@inferred is_isomorphic(dg_wrap, cols6, dg_wrap, cols6)) === true
        @test (@inferred isomorphism(dg_wrap, dg_wrap)) isa Tuple{Bool,Vector{Int}}
        @test (@inferred isomorphism(dg_wrap, cols6, dg_wrap, cols6)) isa
            Tuple{Bool,Vector{Int}}
    end

    # BSGS, PairSymmetry, double_coset_canonicalize, DynamicCanonicalState, CanonicalCache, Constraints
    B = @inferred bsgs(6, [[2, 1, 3, 4, 5, 6], [2, 3, 4, 5, 6, 1]])
    @test (@inferred group_degree(B)) === 6
    @test (@inferred has_character(B)) === false
    @test (@inferred is_vanishing(B)) === false
    @test (@inferred group_order(B)) == BigInt(720)
    @test (@inferred ([2, 1, 3, 4, 5, 6] in B)) === true
    buf = zeros(Int, 6)
    @test (@inferred rand!(Xoshiro(1), buf, B)) === buf

    D_sym = @inferred PairSymmetry([(1, 2), (3, 4)], SymmetricPair)
    D_asym = @inferred PairSymmetry([(1, 2)], AntisymmetricPair)
    D_ori = @inferred PairSymmetry([(1, 2)], OrientedPair)
    @test (@inferred double_coset_canonicalize(B, D_sym, collect(1:6))) isa
        Tuple{Vector{Int},Int8}
    @test (@inferred double_coset_canonicalize(B, D_asym, collect(1:6))) isa
        Tuple{Vector{Int},Int8}
    @test (@inferred double_coset_canonicalize(B, D_ori, collect(1:6))) isa
        Tuple{Vector{Int},Int8}

    p_ds = @inferred DegreeSequence([2, 2, 2])
    @test (@inferred generate_graphs(p_ds, GraphConstraints())) isa
        Vector{GeneratedGraph{ColoredGraph,BigInt}}

    st = @inferred DynamicCanonicalState(g)
    @test (@inferred canonicalize!(st)) !== nothing
    @test (@inferred canonicalize(st)) !== nothing
    @test (@inferred canonical_form(st)) isa ColoredGraph
    @test (@inferred automorphism_group!(st)) !== nothing
    @test (@inferred automorphism_group(st)) !== nothing
    @test (@inferred canonicalize_with_group!(st)) isa Tuple
    @test (@inferred canonicalize_with_group(st)) isa Tuple
    @test (@inferred current_graph(st)) isa ColoredGraph

    cache = @inferred CanonicalCache{false,Int}()
    cache[g] = 1
    @test (@inferred haskey(cache, g)) === true
    @test (@inferred cache[g]) === 1
    @test (@inferred get(cache, g, 0)) === 1
    @test (@inferred get!(cache, g, 2)) === 1
    @test (@inferred get!(() -> 3, cache, g)) === 1
    @test (@inferred cache_stats(cache)) isa GraphCombinations.CacheStats

    @test (@inferred is_bridge_free(g)) === true
    @test (@inferred is_2edge_connected(g)) === true
    @test (@inferred is_3edge_connected(g)) === false
    @test (@inferred isomorphism(g, g)) isa Tuple{Bool,Vector{Int}}
    @test (@inferred isomorphism(g, d)) == (false, Int[])
end

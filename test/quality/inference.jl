using Test
using GraphCombinations
using Graphs: SimpleGraph, SimpleDiGraph, add_edge!
using Random: Xoshiro, rand!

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

    # GraphsExt
    sg = SimpleGraph(6)
    sdg = SimpleDiGraph(6)
    for i in 1:6
        add_edge!(sg, i, mod1(i + 1, 6))
        add_edge!(sdg, i, mod1(i + 1, 6))
    end
    @test (@inferred canonicalize!(ws, sg)) !== nothing
    @test (@inferred canonical_hash128!(ws, sg)) isa UInt128
    @test (@inferred is_isomorphic!(ws, sg, sg)) === true
    @test (@inferred is_isomorphic!(ws, sg, sdg)) === false

    # BSGS, DynamicCanonicalState, CanonicalCache, Constraints
    B = @inferred bsgs(6, [[2, 1, 3, 4, 5, 6], [2, 3, 4, 5, 6, 1]])
    @test (@inferred group_degree(B)) === 6
    @test (@inferred has_character(B)) === false
    @test (@inferred is_vanishing(B)) === false
    @test (@inferred group_order(B)) == BigInt(720)
    @test (@inferred ([2, 1, 3, 4, 5, 6] in B)) === true
    buf = zeros(Int, 6)
    @test (@inferred rand!(Xoshiro(1), buf, B)) === buf

    st = @inferred DynamicCanonicalState(g)
    @test (@inferred canonicalize!(st)) !== nothing
    @test (@inferred canonicalize(st)) !== nothing
    @test (@inferred automorphism_group!(st)) !== nothing
    @test (@inferred automorphism_group(st)) !== nothing
    @test (@inferred canonicalize_with_group!(st)) isa Tuple
    @test (@inferred canonicalize_with_group(st)) isa Tuple
    @test (@inferred current_graph(st)) isa ColoredGraph

    cache = @inferred CanonicalCache{false,Int}()
    cache[g] = 1
    @test (@inferred haskey(cache, g)) === true
    @test (@inferred get(cache, g, 0)) === 1
    @test (@inferred cache_stats(cache)) isa GraphCombinations.CacheStats

    @test (@inferred is_bridge_free(g)) === true
    @test (@inferred is_2edge_connected(g)) === true
    @test (@inferred is_3edge_connected(g)) === false
    @test (@inferred isomorphism(g, g)) isa Tuple{Bool,Vector{Int}}
    @test (@inferred isomorphism(g, d)) == (false, Int[])
end

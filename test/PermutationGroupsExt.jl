using Test
using GraphCombinations
import GraphCombinations as GC
using Random: Random

@test !any(pkgid -> pkgid.name == "PermutationGroups", keys(Base.loaded_modules))
@test isnothing(Base.get_extension(GraphCombinations, :PermutationGroupsExt))

using PermutationGroups
import PermutationGroups as PG

@test !isnothing(Base.get_extension(GraphCombinations, :PermutationGroupsExt))

function _pgext_petersen_graph()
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

function _pgext_hypercube_graph(d::Int)
    n = 1 << d
    edges = Pair{Int,Int}[]
    for u in 0:(n - 1), bit in 0:(d - 1)
        v = u ⊻ (1 << bit)
        u < v && push!(edges, (u + 1) => (v + 1))
    end
    return ColoredGraph(n, edges)
end

function _check_perm_group_ext(rng, g, expected_order::Integer)
    G = automorphism_group(g)
    @test group_order(G) == expected_order

    gens_before = [copy(p) for p in generators(G)]
    P = PG.PermGroup(G)
    @test P isa PG.PermGroup
    @test generators(G) == gens_before
    @test PG.order(BigInt, P) == group_order(G)
    @test relabel(g, one(P)) == g

    B = bsgs(G)
    P_bsgs = PG.PermGroup(B)
    @test P_bsgs isa PG.PermGroup
    @test PG.order(BigInt, P_bsgs) == group_order(G)
    @test all(gen -> relabel(g, gen) == g, PG.gens(P_bsgs))
    @test relabel(g, one(P_bsgs)) == g

    if expected_order == 1
        elems = collect(P)
        @test length(elems) == 1
        @test relabel(g, only(elems)) == g
    else
        for _ in 1:10
            p = rand(rng, P)
            @test relabel(g, p) == g
            pb = rand(rng, P_bsgs)
            @test relabel(g, pb) == g
        end
    end

    c = canonicalize(g)
    perm_before = copy(canonical_permutation(c))
    cp = PG.Perm(c)
    @test cp isa PG.Perm
    @test canonical_permutation(c) == perm_before
    @test relabel(g, cp) == canonical_form(g, c)

    ws = CanonicalizationWorkspace()
    cv = canonicalize!(ws, g)
    @test relabel(g, PG.Perm(cv)) == canonical_form(g, cv)
    return nothing
end

@testset "PermutationGroups extension" begin
    rng = Random.Xoshiro(42)

    @testset "classic symmetric graphs" begin
        _check_perm_group_ext(rng, _pgext_petersen_graph(), 120)
        k6 = ColoredGraph(6, [i => j for i in 1:6 for j in (i + 1):6])
        _check_perm_group_ext(rng, k6, 720)
        _check_perm_group_ext(rng, _pgext_hypercube_graph(5), 3840)
    end

    @testset "trivial asymmetric graph" begin
        # 7-vertex asymmetric tree (branches of lengths 1, 2, 3 around vertex 3).
        asymmetric = ColoredGraph(7, [1 => 2, 2 => 3, 3 => 4, 4 => 5, 5 => 6, 3 => 7])
        _check_perm_group_ext(rng, asymmetric, 1)
    end

    @testset "disconnected graphs" begin
        two_triangles = ColoredGraph(6, [1 => 2, 2 => 3, 3 => 1, 4 => 5, 5 => 6, 6 => 4])
        _check_perm_group_ext(rng, two_triangles, 72)

        mixed = ColoredGraph([2, 1, 1, 2, 1], [1 => 2, 4 => 5])
        _check_perm_group_ext(rng, mixed, 2)

        trailing_fixed = ColoredGraph(4, [1 => 2])
        _check_perm_group_ext(rng, trailing_fixed, 4)
    end

    @testset "directed graphs" begin
        dc6 = ColoredDiGraph(6, [i => mod1(i + 1, 6) for i in 1:6])
        _check_perm_group_ext(rng, dc6, 6)

        colored_di = ColoredDiGraph([1, 1, 2, 2], [(1, 3, 1), (2, 4, 1), (3, 4, 2)])
        _check_perm_group_ext(rng, colored_di, 1)

        sym_di = ColoredDiGraph([1, 1, 2, 2], [(1, 3, 1), (2, 4, 1), (3, 4, 2), (4, 3, 2)])
        _check_perm_group_ext(rng, sym_di, 2)
    end

    @testset "empty and single-vertex edge cases" begin
        _check_perm_group_ext(rng, ColoredGraph(0, Pair{Int,Int}[]), 1)
        _check_perm_group_ext(rng, ColoredDiGraph(0, Pair{Int,Int}[]), 1)
        _check_perm_group_ext(rng, ColoredGraph(1, Pair{Int,Int}[]), 1)
        _check_perm_group_ext(rng, ColoredDiGraph(1, [1 => 1]), 1)
    end

    @testset "out-of-range permutation throws ArgumentError" begin
        g = ColoredGraph(3, [1 => 2, 2 => 3])
        p = PG.Perm([2, 3, 4, 1])
        @test_throws ArgumentError relabel(g, p)
    end
end

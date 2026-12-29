using Test
using GraphCombinations

@testset "mixed-directedness and empty-graph isomorphism" begin
    ws = CanonicalizationWorkspace()

    # Empty-graph (0-vertex) matrix for isomorphism and isomorphism!.
    g0 = ColoredGraph(0, Pair{Int,Int}[])
    h0 = ColoredGraph(0, Pair{Int,Int}[])
    d0 = ColoredDiGraph(0, Pair{Int,Int}[])
    e0 = ColoredDiGraph(0, Pair{Int,Int}[])
    @test isomorphism(g0, h0) == (true, Int[])
    @test isomorphism(d0, e0) == (true, Int[])
    @test isomorphism(g0, d0) == (false, Int[])
    @test isomorphism(d0, g0) == (false, Int[])

    let out = [1, 2, 3]
        @test isomorphism!(out, ws, g0, h0)
        @test isempty(out)
        out2 = [4, 5]
        @test !isomorphism!(out2, ws, g0, d0)
        @test out2 == [4, 5]
        out_empty = Int[]
        isomorphism!(out_empty, ws, g0, h0)
        if VERSION >= v"1.11" && iszero(Base.JLOptions().code_coverage)
            @test (@allocated isomorphism!(out_empty, ws, g0, h0)) == 0
        end
    end

    pairs = (
        (g0, d0),
        (ColoredGraph([1], [(1, 1)]), ColoredDiGraph([1], [(1, 1)])),
        (
            ColoredGraph(4, [1 => 2, 2 => 3, 3 => 4, 4 => 1]),
            ColoredDiGraph(4, [1 => 2, 2 => 3, 3 => 4, 4 => 1]),
        ),
    )

    for (g, d) in pairs
        out = collect(1:max(num_vertices(g), 1))
        out_orig = copy(out)

        @test !is_isomorphic(g, d)
        @test !is_isomorphic(d, g)
        @test !is_isomorphic!(ws, g, d)
        @test !is_isomorphic!(ws, d, g)

        @test isomorphism(g, d) == (false, Int[])
        @test isomorphism(d, g) == (false, Int[])
        @test !isomorphism!(out, ws, g, d)
        @test out == out_orig
        @test !isomorphism!(out, ws, d, g)
        @test out == out_orig
        @test_throws MethodError isomorphism!(ws, g, d)
        @test_throws MethodError isomorphism!(ws, g, g)

        # Warmed zero-allocation checks for mixed directedness.
        if VERSION >= v"1.11" && iszero(Base.JLOptions().code_coverage)
            @test (@allocated is_isomorphic(g, d)) == 0
            @test (@allocated is_isomorphic(d, g)) == 0
            @test (@allocated is_isomorphic!(ws, g, d)) == 0
            @test (@allocated is_isomorphic!(ws, d, g)) == 0
            @test (@allocated isomorphism!(out, ws, g, d)) == 0
            @test (@allocated isomorphism!(out, ws, d, g)) == 0
        end
    end
end

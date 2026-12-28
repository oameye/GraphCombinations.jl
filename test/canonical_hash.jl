using Test
using GraphCombinations

@testset "mixed-directedness isomorphism" begin
    ws = CanonicalizationWorkspace()

    pairs = (
        (ColoredGraph(0, Pair{Int,Int}[]), ColoredDiGraph(0, Pair{Int,Int}[])),
        (ColoredGraph([1], [(1, 1)]), ColoredDiGraph([1], [(1, 1)])),
        (
            ColoredGraph(4, [1 => 2, 2 => 3, 3 => 4, 4 => 1]),
            ColoredDiGraph(4, [1 => 2, 2 => 3, 3 => 4, 4 => 1]),
        ),
    )

    for (g, d) in pairs
        out = Vector{Int}(undef, num_vertices(g))

        @test !is_isomorphic(g, d)
        @test !is_isomorphic(d, g)
        @test !is_isomorphic!(ws, g, d)
        @test !is_isomorphic!(ws, d, g)

        @test isomorphism(g, d) === nothing
        @test isomorphism(d, g) === nothing
        @test isomorphism!(ws, g, d) === nothing
        @test isomorphism!(ws, d, g) === nothing
        @test !isomorphism!(out, ws, g, d)
        @test !isomorphism!(out, ws, d, g)

        # Warmed zero-allocation checks for mixed directedness.
        if iszero(Base.JLOptions().code_coverage)
            @test (@allocated is_isomorphic(g, d)) == 0
            @test (@allocated is_isomorphic(d, g)) == 0
            @test (@allocated is_isomorphic!(ws, g, d)) == 0
            @test (@allocated is_isomorphic!(ws, d, g)) == 0
            @test (@allocated isomorphism(g, d)) == 0
            @test (@allocated isomorphism(d, g)) == 0
            @test (@allocated isomorphism!(ws, g, d)) == 0
            @test (@allocated isomorphism!(ws, d, g)) == 0
            @test (@allocated isomorphism!(out, ws, g, d)) == 0
            @test (@allocated isomorphism!(out, ws, d, g)) == 0
        end
    end
end

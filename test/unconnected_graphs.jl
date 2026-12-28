using GraphCombinations, Test

@testset "first order ϕ⁴" begin
    p = DegreeHistogram([2, 0, 0, 1])
    topologies = generate_graphs(p; connectivity=AnyConnectivity)
    @test length(topologies) == 2
    @test count(
        r -> satisfies_constraints(r.graph, GraphConstraints(; connectivity=Connected)),
        topologies,
    ) == 1
end

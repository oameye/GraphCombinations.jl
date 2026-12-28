using GraphCombinations, Test

for (order, expected) in ((1, 1), (2, 3), (3, 10), (4, 39))
    p = DegreeHistogram([2, 0, 0, order])
    topologies = generate_graphs(p; connectivity=Connected)
    @test length(topologies) == expected
    @test all(
        r -> satisfies_constraints(r.graph, GraphConstraints(; connectivity=Connected)),
        topologies,
    )
end

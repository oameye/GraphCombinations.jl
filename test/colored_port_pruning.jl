import GraphCombinations as GC

@testset "monotone invariant pruning matches completion filtering" begin
    problem = @inferred GC._PortMatchingProblem(
        fill(1, 3), ones(Int, 3, 1), ones(Int, 3, 1), trues(1, 1)
    )
    no_self_edges(state) = all(edge -> edge.source != edge.target, state.edges)

    unpruned, unpruned_stats = @inferred GC._weighted_port_matchings_pruned_with_stats(
        problem, _ -> true, GC.Multiplicities()
    )
    @test unpruned_stats.pruned_transitions == 0
    @test unpruned_stats.canonicalization_calls == unpruned_stats.transitions + 1

    baseline = filter(
        result -> all(edge -> edge.source != edge.target, first(result)), unpruned
    )
    pruned, stats = @inferred GC._weighted_port_matchings_pruned_with_stats(
        problem, no_self_edges, GC.Multiplicities()
    )

    @test pruned == baseline
    @test stats.pruned_transitions > 0
    @test stats.canonicalization_calls < stats.transitions + 1
end

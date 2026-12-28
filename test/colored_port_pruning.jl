import GraphCombinations as GC

struct _PortDagNoSelfEdges end
GC.keep(::_PortDagNoSelfEdges, _, edge::GC.ColoredPortEdge) = edge.source != edge.target

@testset "monotone invariant pruning matches completion filtering" begin
    problem =
        GC.PortMatching(ones(Int, 3, 1), ones(Int, 3, 1), fill(1, 3), trues(1, 1)).problem

    unpruned, unpruned_stats = @inferred GC.weighted_port_matchings_pruned_with_stats(
        problem, GC.Multiplicities()
    )
    @test unpruned_stats.pruned_transitions == 0
    @test unpruned_stats.canonicalization_calls == unpruned_stats.transitions + 1

    baseline = filter(
        result -> all(edge -> edge.source != edge.target, first(result)), unpruned
    )
    pruned, stats = @inferred GC.weighted_port_matchings_pruned_with_stats(
        problem, GC.PrunedMultiplicities(_PortDagNoSelfEdges())
    )

    @test pruned == baseline
    @test stats.pruned_transitions > 0
    @test stats.canonicalization_calls < stats.transitions + 1
end

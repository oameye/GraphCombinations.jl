using Test
using GraphCombinations
import GraphCombinations as GC
using Random: Xoshiro

# No loops and no parallel edges: depends on the added edge and on the earlier ones.
function simple_child(state, edge)
    edges = GC.port_edges(state)
    last(edges) == edge || return false
    edge.source == edge.target && return false
    return count(e -> e.source == edge.source && e.target == edge.target, edges) == 1
end

struct Simple end
GC.keep(::Simple, state, edge) = simple_child(state, edge)

# The same rule and weight through the general traversal.
struct GeneralSimple <: GC.AbstractTransport{BigInt} end
function GC.transport_weight(::GeneralSimple, parent::BigInt, multiplicity::Int, _, _, _, _)
    return parent * multiplicity
end
GC.keep(::GeneralSimple, state, edge) = simple_child(state, edge)

@testset "pruned multiplicities take the compact traversal" begin
    rng = Xoshiro(17)
    pruned = 0
    for _ in 1:60
        nv = rand(rng, 2:4)
        nc = rand(rng, 1:2)
        sources = rand(rng, 0:2, nv, nc)
        targets = zeros(Int, nv, nc)
        for _ in 1:sum(sources)
            targets[rand(rng, 1:nv), rand(rng, 1:nc)] += 1
        end
        colors = [1; rand(rng, 1:2, nv - 1)]
        k = maximum(colors)
        allowed = rand(rng, Bool, k, nc, k, nc)
        problem = PortMatching(sources, targets, colors, allowed)
        for connectivity in (AnyConnectivity, Connected)
            fast, fast_stats = GC.generation_statistics(
                problem; connectivity, transport=GC.PrunedMultiplicities(Simple())
            )
            general, general_stats = GC.generation_statistics(
                problem; connectivity, transport=GeneralSimple()
            )
            @test [(r.graph, r.weight, r.port_edges) for r in fast] == [(r.graph, r.weight, r.port_edges) for r in general]
            @test fast_stats.layer_states == general_stats.layer_states
            @test fast_stats.transitions == general_stats.transitions
            @test fast_stats.pruned_transitions == general_stats.pruned_transitions
            @test fast_stats.merged_transitions == general_stats.merged_transitions
            pruned += fast_stats.pruned_transitions
        end
    end
    @test pruned > 0
    problem = PortMatching(ones(Int, 3, 1), ones(Int, 3, 1))
    @test only(
        generate_graphs(
            problem;
            connectivity=AnyConnectivity,
            transport=GC.PrunedMultiplicities(Simple()),
        ),
    ).weight == 2
end

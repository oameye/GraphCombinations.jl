using Test
using GraphCombinations

const GCPortActions = GraphCombinations

@testset "compiled colored-port canonical actions" begin
    pm = PortMatching([0 0; 1 2; 1 2], reshape([0, 3, 3], 3, 1), [1, 2, 2], trues(2, 1))
    problem = pm.problem
    state = GCPortActions.PortMatchingState(
        [GCPortActions.ColoredPortEdge(1, 3, 1, 1)],
        [0 0; 1 2; 1 1],
        reshape([0, 2, 3], 3, 1),
    )

    automorphisms = @inferred GCPortActions.port_automorphisms(problem)
    actions = @inferred GCPortActions.port_canonicalization_actions(problem, automorphisms)
    @test length(actions) == length(automorphisms) == 2
    @test actions[1].mapping === automorphisms[1]
    @test actions[2].mapping === automorphisms[2]

    workspace = GCPortActions.PortCanonicalizationWorkspace(state)
    action_key, action_state, action_mapping, action_inverse = @inferred GCPortActions.canonicalize_port_state(
        state, actions, workspace
    )

    keys = [@inferred GCPortActions.mapped_port_key(state, action) for action in actions]
    @test (action_key.edges, action_key.source_ports, action_key.target_ports) ==
        minimum(k -> (k.edges, k.source_ports, k.target_ports), keys)
    @test action_state.edges == action_key.edges
    @test vec(action_state.source_ports) == action_key.source_ports
    @test vec(action_state.target_ports) == action_key.target_ports
    @test action_inverse == invperm(action_mapping)
    @test action_key == GCPortActions.mapped_port_key(
        state, actions[findfirst(a -> a.mapping == action_mapping, actions)]
    )
end

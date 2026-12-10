include("hard_corpus_fixtures.jl")

const HardRecursive = GraphCombinations.DirectedRecursive
const HardLevelwise = GraphCombinations.DirectedLevelwise

function _hard_reversed(graph::DirectedGCGraph)::DirectedGCGraph
    n = graph.num_vertices
    multiplicities = Vector{Int}(undef, n * n)
    for source in 1:n, target in 1:n
        multiplicities[(n - source) * n + (n - target + 1)] = graph.multiplicities[(source - 1) * n + target]
    end
    return DirectedGCGraph(n, multiplicities)
end

function _hard_direct_routes(n::Int)
    general = DirectedCanonicalizationWorkspace(n)
    selected = DirectedSimpleCanonicalizationWorkspace(n)
    levelwise = HardLevelwise.PackedLevelwiseIncrementalWorkspace(n)
    recursive = HardRecursive.PackedRecursiveStabilizerWorkspace(n)
    return (
        (buffer, graph, colors) -> canonicalize_directed!(buffer, general, graph, colors),
        (buffer, graph, colors) ->
            canonicalize_directed_simple!(buffer, selected, graph, colors),
        (buffer, graph, colors) -> HardLevelwise.canonicalize_levelwise_incremental!(
            buffer, levelwise, graph, colors
        ),
        (buffer, graph, colors) -> HardRecursive.canonicalize_recursive_stabilizers!(
            buffer, recursive, graph, colors
        ),
    )
end

function _hard_component_routes(n::Int)
    return Tuple(
        let workspace = DirectedComponentCanonicalizationWorkspace(n, kernel)
            (buffer, graph, colors) ->
                canonicalize_directed_components!(buffer, workspace, graph, colors)
        end for kernel in (Val(:selected), Val(:general), Val(:recursive), Val(:levelwise))
    )
end

@testset "hard corpus: $name" for (name, graph, colors, order) in hard_corpus()
    n = graph.num_vertices
    reversed = _hard_reversed(graph)
    buffer = DirectedCanonicalizationBuffer(n)
    # Kernels may choose different canonical images; each must be relabelling-invariant, and
    # all must agree on the automorphism order.
    expected_order = order
    for routes in (_hard_direct_routes(n), _hard_component_routes(n)), route in routes
        expected_image = nothing
        for input in (graph, reversed)
            route(buffer, input, colors)
            image = canonical_graph(buffer)
            expected_image === nothing && (expected_image = image)
            expected_order === nothing &&
                (expected_order = canonical_automorphism_order(buffer))
            @test image == expected_image
            @test canonical_automorphism_order(buffer) == expected_order
        end
    end
end

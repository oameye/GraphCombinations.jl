"""
GraphCombinations.jl provides exact generation, canonicalization, symmetry reduction, and
combinatorial utilities for undirected multigraph problems.
"""
module GraphCombinations

include("utils.jl")
include("colored_graph.jl")
include("canonical_actions.jl")
include("native_graph.jl")
include("relabeling_group.jl")
include("directed_canonicalization.jl")
include("directed_refinement.jl")
include("directed_workspace.jl")
include("directed_queue_refinement.jl")
include("directed_sparse_graph.jl")
include("directed_input_buffer.jl")
include("directed_packed_workspace.jl")
include("directed_levelwise/DirectedLevelwise.jl")
include("directed_recursive/DirectedRecursive.jl")
include("directed_selector.jl")
include("directed_sparse_canonical.jl")
include("directed_components.jl")
include("directed_relations.jl")
include("directed_relation_packed.jl")
include("partition_canonicalization.jl")
include("matrix_canonicalization.jl")
include("direct_generation.jl")
include("row_state_reduction.jl")
include("colored_port_generation.jl")
include("colored_port_compact.jl")
include("colored_port_pruning.jl")
include("colored_port_api.jl")
include("degree_sequence_problem.jl")
include("typed_multigraph_problem.jl")
include("triangular_canonicalization.jl")
include("typed_row_state_reduction.jl")
include("typed_packed_row_state_reduction.jl")
include("typed_native_multiplicity_reduction.jl")
include("typed_native_dispatch.jl")
include("generation.jl")

export ColoredGraph,
    ColoredDiGraph,
    GraphBuilder,
    push_vertex!,
    set_vertex_color!,
    num_vertices,
    num_edges,
    vertex_color,
    edge_entries,
    expanded_edges,
    multiplicity,
    relabel
export allgraphs,
    combinatoric_factor,
    build_graph,
    total_degree,
    canonical_form,
    GCGraph,
    DirectedGCGraph,
    DirectedGCGraphBuffer,
    DirectedSparseGCGraph,
    DirectedSparseCanonicalizationBuffer,
    DirectedCanonicalizationResult,
    DirectedCanonicalizationWorkspace,
    DirectedCanonicalizationBuffer,
    DirectedComponentCanonicalizationWorkspace,
    DirectedSimpleCanonicalizationWorkspace,
    DirectedRelationGraph,
    DirectedRelationGraphBuffer,
    DirectedRelationCanonicalizationResult,
    DirectedRelationCanonicalizationWorkspace,
    DirectedRelationCanonicalizationBuffer,
    PackedDirectedRelationCanonicalizationWorkspace,
    VertexRelabeling,
    load_directed_graph!,
    load_directed_relations!,
    canonicalize_directed,
    canonicalize_directed!,
    canonicalize_directed_components!,
    canonicalize_directed_simple!,
    canonicalize_directed_relations,
    canonicalize_directed_relations!,
    canonical_graph,
    canonical_automorphism_order,
    canonical_rank,
    original_vertex,
    vertex_mapping
export DegreeSequenceProblem,
    TypedMultigraphProblem,
    generate_multigraphs,
    vertex_degrees,
    vertex_colors,
    edge_admissibility,
    fixed_vertex_count
export ColoredPortEdge,
    ColoredPortProblem,
    ColoredPortState,
    PortRelabeling,
    WeightedPortCompletion,
    PortGenerationStats,
    AcceptAllPortPolicy,
    MultiplicityPortTransport,
    generate_weighted,
    generate_weighted_with_stats,
    generation_statistics,
    canonical_relabeling,
    relabel_port_state,
    port_edges,
    source_port_counts,
    target_port_counts,
    initial_port_weight,
    transport_port_weight

end # module GraphCombinations

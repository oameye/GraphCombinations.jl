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
include("canonicalization.jl")
include("generation_api.jl")

export ColoredGraph,
    ColoredDiGraph,
    GraphBuilder,
    push_vertex!,
    set_vertex_color!,
    num_vertices,
    num_edges,
    vertex_colors,
    vertex_color,
    edge_entries,
    expanded_edges,
    multiplicity,
    relabel
export canonicalize,
    canonicalize!,
    CanonicalizationWorkspace,
    canonical_form,
    canonical_permutation,
    canonical_rank,
    has_trivial_automorphisms,
    group_order,
    is_isomorphic,
    isomorphism,
    automorphism_group,
    AutomorphismGroup,
    orbits,
    generators
export DegreeHistogram,
    DegreeSequence,
    PortMatching,
    generate_graphs,
    GeneratedGraph,
    Connectivity,
    Connected,
    AnyConnectivity,
    AllPairs,
    combinatoric_factor,
    symmetry_factor,
    total_degree,
    vertex_degrees,
    allowed_pairs,
    source_ports,
    target_ports
public Canonicalization, ColoredMultigraph
public ColoredPortState,
    ColoredPortEdge,
    PortRelabeling,
    PortGenerationStats,
    port_edges,
    source_port_counts,
    target_port_counts,
    AbstractTransport,
    Multiplicities,
    initial_weight,
    transport_weight,
    keep,
    generation_statistics

end # module GraphCombinations

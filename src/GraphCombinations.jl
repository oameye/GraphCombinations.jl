"""
    GraphCombinations

Canonical forms, automorphism groups and isomorphism-free generation of colored multigraphs.

Graphs are [`ColoredGraph`](@ref)s and [`ColoredDiGraph`](@ref)s. [`canonicalize`](@ref) labels
them canonically, and [`generate_graphs`](@ref) enumerates the classes of a
[`DegreeHistogram`](@ref), a [`DegreeSequence`](@ref) or a [`PortMatching`](@ref).
"""
module GraphCombinations

include("utils.jl")
include("colored_graph.jl")
include("canonical_actions.jl")
include("native_graph.jl")
include("relabeling_group.jl")
include("directed_canonicalization.jl")
include("directed_workspace.jl")
include("directed_schreier_sims.jl")
include("directed_queue_refinement.jl")
include("directed_packed_bitset.jl")
include("directed_sparse_graph.jl")
include("directed_selector.jl")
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
include("automorphism_group.jl")
include("canonical_structural.jl")
include("canonical_twins.jl")
include("canonical_edge_colors.jl")
include("canonicalization.jl")
include("canonical_hash.jl")
include("generation_api.jl")
include("vertex_augmentation.jl")
include("matching_signs.jl")
include("lattice_clusters.jl")
include("subgraph_embeddings.jl")
include("permutation_bsgs.jl")
include("double_coset.jl")
include("physics_pruning.jl")
include("fermion_loops.jl")
include("canonical_augmentation.jl")
include("diagram_calculus.jl")
include("dynamic_canonical.jl")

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
    canonicalize_with_group,
    canonicalize_with_group!,
    CanonicalizationWorkspace,
    canonical_form,
    canonical_hash128,
    canonical_hash128!,
    canonical_permutation,
    canonical_rank,
    has_trivial_automorphisms,
    group_order,
    is_isomorphic,
    is_isomorphic!,
    isomorphism,
    isomorphism!,
    automorphism_group,
    automorphism_group!,
    AutomorphismGroup,
    SparsePermutation,
    orbits,
    vertex_orbits,
    edge_orbits,
    generators,
    sparse_generators,
    num_generators,
    generator,
    restrict_to
export DegreeHistogram,
    DegreeSequence,
    PortMatching,
    SimpleGraphs,
    BipartiteGraphs,
    Multigraphs,
    generate_graphs,
    foreach_graph,
    canonical_generate,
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
    allowed_loops,
    source_ports,
    target_ports
export PeriodicLattice,
    LatticeCluster,
    square_lattice,
    triangular_lattice,
    honeycomb_lattice,
    kagome_lattice,
    cubic_lattice,
    build_lattice_ball,
    enumerate_clusters,
    count_embeddings,
    nlce_embedding_matrix,
    nlce_subcluster_weights
export PermutationBSGS,
    bsgs,
    base_points,
    orbit,
    stabilizer,
    setwise_pair_stabilizer,
    project_invariant,
    DummySymmetry,
    double_coset_canonicalize
export ParticleIrreducibility,
    AnyReducibility,
    OnePI,
    TwoPI,
    GraphConstraints,
    PruningScratch,
    is_tadpole_free,
    is_1pi,
    is_2pi,
    satisfies_constraints
export FermionLoopTransport, count_fermion_loops
export cut_edges, functional_derivative, amputate, attach_legs, nickel_index
export DynamicCanonicalState,
    current_graph,
    insert_edge!,
    remove_edge!,
    checkpoint!,
    rollback!,
    surviving_automorphisms,
    edge_stabilizer,
    symmetry_factor_ratio,
    equivalent_edge_orbit,
    CanonicalCache,
    cache_stats
public Canonicalization,
    ColoredMultigraph, SparseGeneratorList, support_size, support_domain, support_images
public ColoredPortState,
    ColoredPortEdge,
    PortRelabeling,
    PortGenerationStats,
    port_edges,
    source_port_counts,
    target_port_counts,
    AbstractTransport,
    Multiplicities,
    PrunedMultiplicities,
    MatchingSigns,
    initial_weight,
    transport_weight,
    keep,
    generation_statistics

end # module GraphCombinations

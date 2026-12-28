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
include("subgraph_embeddings.jl")
include("permutation_bsgs.jl")
include("double_coset.jl")
include("graph_constraints.jl")
include("canonical_augmentation.jl")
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
export count_embeddings
export PermutationBSGS,
    bsgs,
    base_points,
    orbit,
    stabilizer,
    setwise_pair_stabilizer,
    project_invariant,
    PairSymmetry,
    double_coset_canonicalize
export GraphConstraints,
    PruningScratch,
    is_bridge_free,
    is_2edge_connected,
    is_3edge_connected,
    satisfies_constraints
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

if ccall(:jl_generating_output, Cint, ()) == 1
    let ws = CanonicalizationWorkspace()
        g_u = ColoredGraph(
            6, [1 => 2, 2 => 3, 3 => 4, 4 => 5, 5 => 6, 6 => 1, 1 => 4, 2 => 5]
        )
        g_d = ColoredDiGraph(
            6, [1 => 2, 2 => 3, 3 => 4, 4 => 5, 5 => 6, 6 => 1, 1 => 4, 2 => 5]
        )
        for g in (g_u, g_d)
            c = canonicalize!(ws, g)
            canonical_form(g, c)
            automorphism_group!(ws, g)
            canonicalize_with_group!(ws, g)
            canonical_hash128!(ws, g)
            is_isomorphic!(ws, g, g)
        end
        b = GraphBuilder{ColoredGraph}()
        for _ in 1:4
            push_vertex!(b, 1)
        end
        push!(b, 1 => 2)
        push!(b, 2 => 3)
        push!(b, 3 => 4)
        push!(b, 4 => 1)
        canonicalize!(ws, b)
        st = DynamicCanonicalState(g_u)
        insert_edge!(st, 1, 3)
        canonicalize!(st)
        remove_edge!(st, 1, 3)
        bsgs(4, [[2, 1, 3, 4], [2, 3, 4, 1]])
        generate_graphs(SimpleGraphs(4))
    end
end

end # module GraphCombinations

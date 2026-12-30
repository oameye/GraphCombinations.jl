"""
    GraphCombinations

Exact canonical forms, automorphism groups, permutation BSGS and double cosets, subgraph
matching, and isomorphism-free generation of colored multigraphs and digraphs.

Graphs are [`ColoredGraph`](@ref)s and [`ColoredDiGraph`](@ref)s (with direct `Graphs.jl`
integration via [`GraphCombinationsAlg`](@ref)). Compute canonical labelings and symmetries
with [`canonicalize`](@ref), [`automorphism_group`](@ref), [`bsgs`](@ref), and
[`double_coset_canonicalize`](@ref); match patterns with [`has_embedding`](@ref),
[`find_embedding`](@ref), and [`count_embeddings`](@ref); and enumerate isomorphism classes
with [`generate_graphs`](@ref) and [`foreach_graph`](@ref) over [`SimpleGraphs`](@ref),
[`BipartiteGraphs`](@ref), [`Multigraphs`](@ref), [`EdgeColoredGraphs`](@ref),
[`SimpleDiGraphs`](@ref), [`OrientedGraphs`](@ref), [`Tournaments`](@ref),
[`DegreeHistogram`](@ref), [`DegreeSequence`](@ref), [`PortMatching`](@ref), and
[`UndirectedPortMatching`](@ref).
"""
module GraphCombinations

include("core/primitives.jl")
include("graphs/colored_multigraph.jl")
include("graphs/constraints.jl")
include("groups/sparse_permutations.jl")
include("canonicalization/kernel/search_workspace.jl")
include("canonicalization/kernel/schreier_sims.jl")
include("canonicalization/kernel/search_engine.jl")
include("canonicalization/kernel/sparse_rows.jl")
include("canonicalization/kernel/queue_scratch.jl")
include("canonicalization/kernel/queue_splitters.jl")
include("canonicalization/kernel/queue_refinement.jl")
include("canonicalization/kernel/dynamic_components.jl")
include("canonicalization/kernel/queue_hooks.jl")
include("canonicalization/kernel/packed_words.jl")
include("canonicalization/kernel/packed_refinement.jl")
include("canonicalization/kernel/packed_verify.jl")
include("canonicalization/kernel/packed_loaders.jl")
include("canonicalization/kernel/selector.jl")
include("canonicalization/automorphism_group.jl")
include("canonicalization/trees_cycles.jl")
include("canonicalization/twocore.jl")
include("canonicalization/twins.jl")
include("canonicalization/edge_bundles.jl")
include("canonicalization/components.jl")
include("canonicalization/singleton_strip.jl")
include("canonicalization/hashing.jl")
include("canonicalization/workspace.jl")
include("canonicalization/solver.jl")
include("canonicalization/frontend.jl")
include("canonicalization/isomorphism.jl")
include("canonicalization/simple_adj_hooks.jl")
include("groups/csr_permutations.jl")
include("groups/bsgs_builder.jl")
include("groups/bsgs_closure.jl")
include("groups/bsgs_rebase.jl")
include("groups/bsgs_queries.jl")
include("groups/bsgs_sampling_projection.jl")
include("groups/bsgs_iteration_orbits.jl")
include("groups/double_coset.jl")
include("embeddings/subgraph_embeddings.jl")
include("embeddings/prepared_embeddings.jl")
include("embeddings/pinned_bitset_embeddings.jl")
include("dynamic/dynamic_state.jl")
include("dynamic/canonical_cache.jl")
include("generation/port_dag/port_types.jl")
include("generation/port_dag/port_dag.jl")
include("generation/problems.jl")
include("generation/vertex_ccp/vertex_problems.jl")
include("generation/vertex_ccp/vertex_ccp_64.jl")
include("generation/vertex_ccp/vertex_ccp_general.jl")
include("generation/vertex_ccp/stabilizer_decoration.jl")
include("generation/vertex_ccp/multigraph_decoration.jl")
include("generation/vertex_ccp/edge_colored.jl")
include("generation/vertex_ccp/digraphs.jl")
include("generation/vertex_ccp/tournament_ccp.jl")
include("generation/vertex_ccp/api.jl")
include("generation/edge_ccp/edge_spec.jl")
include("generation/edge_ccp/edge_workspace.jl")
include("generation/edge_ccp/edge_pruning.jl")
include("generation/matching_signs.jl")
include("generation/edge_ccp/edge_search.jl")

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
    UndirectedPortMatching,
    SimpleGraphs,
    BipartiteGraphs,
    Multigraphs,
    EdgeColoredGraphs,
    SimpleDiGraphs,
    OrientedGraphs,
    Tournaments,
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
    vertex_ports,
    allowed_pairs,
    allowed_loops,
    source_ports,
    target_ports
export count_embeddings,
    count_embeddings!,
    has_embedding,
    has_embedding!,
    find_embedding,
    find_embedding!,
    foreach_embedding,
    foreach_embedding!,
    EmbeddingPattern,
    EmbeddingWorkspace,
    GraphCombinationsAlg
export PermutationBSGS,
    bsgs,
    group_degree,
    is_vanishing,
    has_character,
    base_points,
    orbit,
    stabilizer,
    setwise_pair_stabilizer,
    project_invariant,
    foreach_permutation,
    conjugate,
    foreach_orbit_representative,
    orbit_representatives,
    PairFlip,
    SymmetricPair,
    AntisymmetricPair,
    OrientedPair,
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

@static if VERSION >= v"1.11"
    include("public_api.jl")
end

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

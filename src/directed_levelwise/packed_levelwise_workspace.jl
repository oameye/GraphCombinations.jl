mutable struct PackedLevelwiseWorkspace
    traced::IncrementalRefinementTraceWorkspace
    path_packed::GC.PackedDirectedCanonicalizationWorkspace
    capacity::Int
    frontier_capacity::Int
    current_colors::Vector{Int}
    next_colors::Vector{Int}
    current_multiplicities::Vector{Int}
    next_multiplicities::Vector{Int}
    retained_inverses::Vector{Int}
    retained_hashes::Vector{UInt64}
    scratch_inverse::Vector{Int}
    best_inverse::Vector{Int}
    best_trace::Vector{Int}
    best_trace_length::Int
    cell_counts::Vector{Int}
    levels::Int
    generated_nodes::Int
    retained_nodes::Int
    discarded_by_trace::Int
    leaves::Int
    maximum_frontier::Int
    experimental_paths::Int
    exact_image_matches::Int
    proven_frontier_automorphisms::Int
    quotient_discards::Int
end

function PackedLevelwiseWorkspace(
    capacity::Integer; frontier_capacity::Integer=max(256, 16 * max(Int(capacity), 1))
)
    n = Int(capacity)
    n >= 0 || throw(ArgumentError("capacity must be non-negative"))
    frontier = Int(frontier_capacity)
    frontier >= 1 || throw(ArgumentError("frontier_capacity must be positive"))
    traced = IncrementalRefinementTraceWorkspace(n)
    flat = max(n, 1) * frontier
    return PackedLevelwiseWorkspace(
        traced,
        GC.PackedDirectedCanonicalizationWorkspace(n),
        n,
        frontier,
        zeros(Int, flat),
        zeros(Int, flat),
        zeros(Int, frontier),
        zeros(Int, frontier),
        zeros(Int, flat),
        zeros(UInt64, frontier),
        zeros(Int, max(n, 1)),
        zeros(Int, max(n, 1)),
        zeros(Int, length(traced.trace)),
        0,
        zeros(Int, max(n, 1)),
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
    )
end

@inline function levelwise_slot(
    candidate::PackedLevelwiseWorkspace, node::Int, vertex::Int
)::Int
    return (node - 1) * max(candidate.capacity, 1) + vertex
end

function reset_levelwise_stats!(candidate::PackedLevelwiseWorkspace)::Nothing
    candidate.best_trace_length = 0
    candidate.levels = 0
    candidate.generated_nodes = 0
    candidate.retained_nodes = 0
    candidate.discarded_by_trace = 0
    candidate.leaves = 0
    candidate.maximum_frontier = 0
    candidate.experimental_paths = 0
    candidate.exact_image_matches = 0
    candidate.proven_frontier_automorphisms = 0
    candidate.quotient_discards = 0
    return nothing
end

function levelwise_target_color!(
    candidate::PackedLevelwiseWorkspace, colors::Vector{Int}, node::Int, n::Int
)::Int
    @inbounds for color in 1:n
        candidate.cell_counts[color] = 0
    end
    num_colors = 0
    @inbounds for vertex in 1:n
        color = colors[levelwise_slot(candidate, node, vertex)]
        candidate.cell_counts[color] += 1
        num_colors = max(num_colors, color)
    end

    target_color = 0
    target_size = typemax(Int)
    @inbounds for color in 1:num_colors
        count = candidate.cell_counts[color]
        if 1 < count < target_size
            target_color = color
            target_size = count
        end
    end
    return target_color
end

function levelwise_compare_trace_to_best(candidate::PackedLevelwiseWorkspace)::Int
    traced = candidate.traced
    common = min(traced.trace_length, candidate.best_trace_length)
    @inbounds for index in 1:common
        left = traced.trace[index]
        right = candidate.best_trace[index]
        left == right && continue
        return left < right ? -1 : 1
    end
    traced.trace_length == candidate.best_trace_length && return 0
    return traced.trace_length < candidate.best_trace_length ? -1 : 1
end

function levelwise_copy_best_trace!(candidate::PackedLevelwiseWorkspace)::Nothing
    traced = candidate.traced
    @inbounds for index in 1:traced.trace_length
        candidate.best_trace[index] = traced.trace[index]
    end
    candidate.best_trace_length = traced.trace_length
    return nothing
end

function levelwise_store_traced_child!(
    candidate::PackedLevelwiseWorkspace, node::Int, multiplicity::Int, n::Int
)::Nothing
    node <= candidate.frontier_capacity || error("levelwise frontier capacity exhausted")
    workspace = candidate.traced.packed.workspace
    @inbounds for vertex in 1:n
        candidate.next_colors[levelwise_slot(candidate, node, vertex)] = workspace.color_stack[
            vertex, 1
        ]
    end
    @inbounds candidate.next_multiplicities[node] = multiplicity
    return nothing
end

function levelwise_store_root!(
    candidate::PackedLevelwiseWorkspace, graph::GC.DirectedGCGraph
)::Nothing
    n = graph.num_vertices
    workspace = candidate.traced.packed.workspace
    @inbounds for vertex in 1:n
        candidate.current_colors[levelwise_slot(candidate, 1, vertex)] = workspace.color_stack[
            vertex, 1
        ]
    end
    candidate.current_multiplicities[1] = 1
    return nothing
end

function levelwise_image_hash(
    candidate::PackedLevelwiseWorkspace, graph::GC.DirectedGCGraph
)::UInt64
    n = graph.num_vertices
    value = UInt64(0xcbf29ce484222325)
    @inbounds for canonical_source in 1:n
        old_source = candidate.scratch_inverse[canonical_source]
        for canonical_target in 1:n
            old_target = candidate.scratch_inverse[canonical_target]
            item = graph.multiplicities[GC._directed_slot(old_source, old_target, n)]
            value ⊻= UInt64(item + 1)
            value *= UInt64(0x100000001b3)
        end
    end
    return value
end

function levelwise_same_retained_image(
    candidate::PackedLevelwiseWorkspace, graph::GC.DirectedGCGraph, retained::Int
)::Bool
    n = graph.num_vertices
    @inbounds for canonical_source in 1:n
        retained_source = candidate.retained_inverses[levelwise_slot(
            candidate, retained, canonical_source
        )]
        scratch_source = candidate.scratch_inverse[canonical_source]
        for canonical_target in 1:n
            retained_target = candidate.retained_inverses[levelwise_slot(
                candidate, retained, canonical_target
            )]
            scratch_target = candidate.scratch_inverse[canonical_target]
            graph.multiplicities[GC._directed_slot(retained_source, retained_target, n)] ==
            graph.multiplicities[GC._directed_slot(scratch_source, scratch_target, n)] ||
                return false
        end
    end
    return true
end

function levelwise_partition_transport(
    candidate::PackedLevelwiseWorkspace,
    colors::Vector{Int},
    retained::Int,
    node::Int,
    n::Int,
)::Bool
    # Equal labelled leaf images make the witness-pair permutation an exact
    # graph automorphism.  This check proves that the same automorphism also
    # transports the retained frontier partition onto the candidate partition.
    @inbounds for canonical_vertex in 1:n
        left_vertex = candidate.retained_inverses[levelwise_slot(
            candidate, retained, canonical_vertex
        )]
        right_vertex = candidate.scratch_inverse[canonical_vertex]
        colors[levelwise_slot(candidate, retained, left_vertex)] ==
        colors[levelwise_slot(candidate, node, right_vertex)] || return false
    end
    return true
end

function levelwise_copy_partition!(
    candidate::PackedLevelwiseWorkspace,
    colors::Vector{Int},
    destination::Int,
    source::Int,
    n::Int,
)::Nothing
    destination == source && return nothing
    @inbounds for vertex in 1:n
        colors[levelwise_slot(candidate, destination, vertex)] = colors[levelwise_slot(
            candidate, source, vertex
        )]
    end
    return nothing
end

function levelwise_discrete_inverse!(
    candidate::PackedLevelwiseWorkspace, colors::Vector{Int}, node::Int, n::Int
)::Nothing
    @inbounds for vertex in 1:n
        canonical_vertex = colors[levelwise_slot(candidate, node, vertex)]
        candidate.scratch_inverse[canonical_vertex] = vertex
    end
    return nothing
end

function levelwise_inverse_lex_less(left::Vector{Int}, right::Vector{Int}, n::Int)::Bool
    @inbounds for index in 1:n
        left[index] == right[index] && continue
        return left[index] < right[index]
    end
    return false
end

function levelwise_copy_best_inverse!(candidate::PackedLevelwiseWorkspace, n::Int)::Nothing
    @inbounds for canonical_vertex in 1:n
        candidate.best_inverse[canonical_vertex] = candidate.scratch_inverse[canonical_vertex]
    end
    return nothing
end

function levelwise_finalize!(
    buffer::GC.DirectedCanonicalizationBuffer,
    candidate::PackedLevelwiseWorkspace,
    graph::GC.DirectedGCGraph,
    current_count::Int,
)::GC.DirectedCanonicalizationBuffer
    n = graph.num_vertices
    automorphism_order = 0
    has_best = false
    candidate.leaves = current_count

    @inbounds for node in 1:current_count
        levelwise_discrete_inverse!(candidate, candidate.current_colors, node, n)
        multiplicity = candidate.current_multiplicities[node]
        if !has_best
            levelwise_copy_best_inverse!(candidate, n)
            automorphism_order = multiplicity
            has_best = true
            continue
        end

        comparison = GC._compare_directed_inverse_mappings(
            graph, candidate.scratch_inverse, candidate.best_inverse
        )
        if comparison < 0
            levelwise_copy_best_inverse!(candidate, n)
            automorphism_order = multiplicity
        elseif iszero(comparison)
            automorphism_order = Base.Checked.checked_add(automorphism_order, multiplicity)
            if levelwise_inverse_lex_less(
                candidate.scratch_inverse, candidate.best_inverse, n
            )
                levelwise_copy_best_inverse!(candidate, n)
            end
        end
    end

    has_best || error("levelwise search produced no canonical leaf")
    GC._write_directed_buffer!(buffer, graph, candidate.best_inverse, automorphism_order)
    return buffer
end

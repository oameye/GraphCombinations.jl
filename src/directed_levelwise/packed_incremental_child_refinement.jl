# Equitable refinement of the start-form partition in `packed` with a splitter queue: cells
# whose starts are in `queued` are applied one at a time, lowest start first. A split cell
# queues all its fragments if it was itself queued and all but its first largest fragment
# otherwise, since the partition is already equitable with respect to the whole cell. Every
# choice depends only on the ordered partition, so the result is isomorphism-equivariant.
# `before_step(start)` is called before each splitter is applied and `record` is passed on to
# `_packed_directed_split_step!`.
function packed_refine_queue!(
    before_step::B,
    record::R,
    packed::GC.PackedDirectedCanonicalizationWorkspace,
    graph::GC.DirectedGCGraph,
    queued::UInt64,
)::Nothing where {B,R}
    n = graph.num_vertices
    @inbounds while !iszero(queued)
        start = trailing_zeros(queued) + 1
        queued &= queued - UInt64(1)
        before_step(start)
        before = packed.cell_starts
        split = GC._packed_directed_split_step!(
            record, packed, graph, packed.start_masks[start]
        )
        iszero(split) && continue

        new_starts = packed.cell_starts & ~before
        while !iszero(new_starts)
            first_new = trailing_zeros(new_starts) + 1
            below = before & (GC._packed_directed_vertex_bit(first_new) - UInt64(1))
            cell_start = 64 - leading_zeros(below)
            above = before & ~(GC._packed_directed_vertex_bit(first_new) - UInt64(1))
            cell_end = iszero(above) ? n + 1 : trailing_zeros(above) + 1
            span =
                (GC._packed_directed_vertex_bit(cell_end) - UInt64(1)) &
                ~(GC._packed_directed_vertex_bit(cell_start) - UInt64(1))
            fragments = packed.cell_starts & span
            new_starts &= ~fragments
            if !iszero(queued & GC._packed_directed_vertex_bit(cell_start))
                queued |= fragments
            else
                largest = 0
                largest_size = 0
                remaining = fragments
                while !iszero(remaining)
                    fragment = trailing_zeros(remaining) + 1
                    remaining &= remaining - UInt64(1)
                    size = count_ones(packed.start_masks[fragment])
                    if size > largest_size
                        largest = fragment
                        largest_size = size
                    end
                end
                queued |= fragments & ~GC._packed_directed_vertex_bit(largest)
            end
        end
    end
    return nothing
end

function traced_refine_from_singleton!(
    traced::IncrementalRefinementTraceWorkspace,
    graph::GC.DirectedGCGraph,
    depth::Int,
    singleton_mask::UInt64,
)::Nothing
    packed = traced.packed
    iszero(graph.num_vertices) && return nothing

    GC._packed_directed_cells_from_stack!(packed, graph, depth)
    initial_starts = packed.cell_starts
    singleton_start = packed.vertex_start[trailing_zeros(singleton_mask) + 1]
    before_step =
        start -> begin
            # Tag 2 = splitter application: its rank, size and the current number of cells.
            starts = packed.cell_starts
            trace_event_push!(traced, 2)
            trace_event_push!(traced, GC._packed_directed_rank(starts, start))
            @inbounds trace_event_push!(traced, count_ones(packed.start_masks[start]))
            trace_event_push!(traced, count_ones(starts))
            return nothing
        end
    record =
        (old_rank, count, new_rank, fragments) ->
            trace_record_split!(traced, old_rank, count, new_rank - 1, fragments)
    packed_refine_queue!(
        before_step, record, packed, graph, GC._packed_directed_vertex_bit(singleton_start)
    )

    trace_event_push!(traced, 0)
    trace_event_push!(
        traced, GC._packed_directed_cells_to_stack!(packed, depth, initial_starts)
    )
    return nothing
end

mutable struct PackedLevelwiseIncrementalWorkspace
    orbit::PackedLevelwiseOrbitWorkspace
end

function PackedLevelwiseIncrementalWorkspace(
    capacity::Integer; frontier_capacity::Integer=max(256, 16 * max(Int(capacity), 1))
)
    return PackedLevelwiseIncrementalWorkspace(
        PackedLevelwiseOrbitWorkspace(capacity; frontier_capacity)
    )
end

function incremental_prepare_child_trace!(
    candidate::PackedLevelwiseIncrementalWorkspace,
    graph::GC.DirectedGCGraph,
    parent_colors::Vector{Int},
    parent_node::Int,
    target_color::Int,
    chosen_vertex::Int,
)::Nothing
    base = candidate.orbit.base
    traced = base.traced
    workspace = traced.packed.workspace
    n = graph.num_vertices

    @inbounds for vertex in 1:n
        color = parent_colors[levelwise_slot(base, parent_node, vertex)]
        workspace.color_stack[vertex, 1] = if color < target_color
            color
        elseif color > target_color
            color + 1
        elseif vertex == chosen_vertex
            target_color
        else
            target_color + 1
        end
    end
    traced.packed.active_splitter_steps = 0
    traced.packed.active_cell_splits = 0
    trace_event_reset!(traced)
    traced_refine_from_singleton!(
        traced, graph, 1, GC._packed_directed_vertex_bit(chosen_vertex)
    )
    return nothing
end

function incremental_experimental_inverse!(
    candidate::PackedLevelwiseIncrementalWorkspace,
    graph::GC.DirectedGCGraph,
    colors::Vector{Int},
    node::Int,
)::Nothing
    base = candidate.orbit.base
    packed = base.path_packed
    workspace = packed.workspace
    n = graph.num_vertices

    @inbounds for vertex in 1:n
        workspace.color_stack[vertex, 1] = colors[levelwise_slot(base, node, vertex)]
    end
    GC._packed_directed_cells_from_stack!(packed, graph, 1)

    # Follow the first path in start form: individualize the lowest vertex of the first
    # smallest non-singleton cell and refine, until the partition is discrete.
    @inbounds while true
        target_start = 0
        target_size = typemax(Int)
        starts = packed.cell_starts
        while !iszero(starts)
            start = trailing_zeros(starts) + 1
            starts &= starts - UInt64(1)
            size = (iszero(starts) ? n + 1 : trailing_zeros(starts) + 1) - start
            if 1 < size < target_size
                target_start = start
                target_size = size
            end
        end
        if iszero(target_start)
            for position in 1:n
                base.scratch_inverse[position] =
                    trailing_zeros(packed.start_masks[position]) + 1
            end
            base.experimental_paths += 1
            return nothing
        end

        cell_mask = packed.start_masks[target_start]
        chosen_bit = cell_mask & (~cell_mask + UInt64(1))
        rest = cell_mask & ~chosen_bit
        packed.start_masks[target_start] = chosen_bit
        packed.start_masks[target_start + 1] = rest
        packed.cell_starts |= GC._packed_directed_vertex_bit(target_start + 1)
        members = rest
        while !iszero(members)
            packed.vertex_start[trailing_zeros(members) + 1] = target_start + 1
            members &= members - UInt64(1)
        end
        # Refined exactly as the level search refines a child, so a first child can inherit
        # its parent's path.
        packed_refine_queue!(
            _ -> nothing,
            GC._packed_directed_no_record,
            packed,
            graph,
            GC._packed_directed_vertex_bit(target_start),
        )
    end
end

# Exact twins of a loop-free graph: equal rows outside the pair and symmetric adjacency within it.
@inline function levelwise_exact_twins(
    packed::GC.PackedDirectedCanonicalizationWorkspace, left::Int, right::Int
)::Bool
    left_bit = GC._packed_directed_vertex_bit(left)
    right_bit = GC._packed_directed_vertex_bit(right)
    outside = ~(left_bit | right_bit)
    @inbounds begin
        packed.out_rows[left] & outside == packed.out_rows[right] & outside || return false
        packed.in_rows[left] & outside == packed.in_rows[right] & outside || return false
        return iszero(packed.out_rows[left] & right_bit) ==
               iszero(packed.out_rows[right] & left_bit)
    end
end

@inline function vertex_find!(candidate::PackedLevelwiseOrbitWorkspace, vertex::Int)::Int
    parent = candidate.vertex_parent
    root = vertex
    @inbounds while parent[root] != root
        root = parent[root]
    end
    @inbounds while parent[vertex] != root
        next = parent[vertex]
        parent[vertex] = root
        vertex = next
    end
    return root
end

function incremental_store_slot_path!(
    candidate::PackedLevelwiseIncrementalWorkspace, slot::Int, n::Int
)::Nothing
    orbit = candidate.orbit
    frontier_store_path_inverse!(orbit, slot, n)
    orbit.path_known[slot] = true
    return nothing
end

# Compares the child just stored in `slot` with its live earlier siblings (slots
# `sibling_start` to `slot - 1`, children of `parent_node`) by experimental leaf paths. On an
# exact match the child is merged into the sibling and the sibling's slot is returned. When
# the witnessing automorphism also fixes the parent partition, the parent target cell's
# vertex orbits are joined, so later siblings in those orbits are never refined. Leaf levels
# are left to `levelwise_finalize!`.
function incremental_match_sibling!(
    candidate::PackedLevelwiseIncrementalWorkspace,
    graph::GC.DirectedGCGraph,
    parent_node::Int,
    target_color::Int,
    sibling_start::Int,
    slot::Int,
)::Int
    orbit = candidate.orbit
    base = orbit.base
    n = graph.num_vertices
    iszero(levelwise_target_color!(base, base.next_colors, slot, n)) && return 0

    @inbounds for sibling in sibling_start:(slot - 1)
        orbit.path_known[sibling] && continue
        incremental_experimental_inverse!(candidate, graph, base.next_colors, sibling)
        incremental_store_slot_path!(candidate, sibling, n)
    end
    incremental_experimental_inverse!(candidate, graph, base.next_colors, slot)

    @inbounds for sibling in sibling_start:(slot - 1)
        frontier_leaf_automorphism!(orbit, sibling, n) || continue
        base.exact_image_matches += 1
        levelwise_partition_transport(base, base.next_colors, sibling, slot, n) || continue
        base.next_multiplicities[sibling] = Base.Checked.checked_add(
            base.next_multiplicities[sibling], base.next_multiplicities[slot]
        )
        base.proven_frontier_automorphisms += 1
        permutation = orbit.permutation
        fixes_parent = true
        for vertex in 1:n
            if base.current_colors[levelwise_slot(
                base, parent_node, permutation[vertex]
            )] != base.current_colors[levelwise_slot(base, parent_node, vertex)]
                fixes_parent = false
                break
            end
        end
        if fixes_parent
            orbit.generators += 1
            for vertex in 1:n
                base.current_colors[levelwise_slot(base, parent_node, vertex)] ==
                target_color || continue
                left = vertex_find!(orbit, vertex)
                right = vertex_find!(orbit, permutation[vertex])
                left == right && continue
                orbit.vertex_parent[max(left, right)] = min(left, right)
            end
        end
        return sibling
    end

    incremental_store_slot_path!(candidate, slot, n)
    return 0
end

function incremental_quotient_next_frontier!(
    candidate::PackedLevelwiseIncrementalWorkspace,
    graph::GC.DirectedGCGraph,
    next_count::Int,
)::Int
    orbit = candidate.orbit
    base = orbit.base
    n = graph.num_vertices

    @inbounds for node in 1:next_count
        orbit.parent[node] = node
        orbit.orbit_weight[node] = 0
        orbit.path_ready[node] = false
    end

    @inbounds for node in 1:next_count
        if frontier_find!(orbit, node) != node
            orbit.orbit_path_skips += 1
            continue
        end

        if orbit.path_known[node]
            for canonical_vertex in 1:n
                base.scratch_inverse[canonical_vertex] = base.retained_inverses[levelwise_slot(
                    base, node, canonical_vertex
                )]
            end
        else
            incremental_experimental_inverse!(candidate, graph, base.next_colors, node)
        end
        matched = 0

        for retained in 1:(node - 1)
            orbit.path_ready[retained] || continue
            frontier_leaf_automorphism!(orbit, retained, n) || continue
            base.exact_image_matches += 1
            levelwise_partition_transport(base, base.next_colors, retained, node, n) ||
                continue
            matched = retained
            frontier_apply_generator!(orbit, base.next_colors, next_count, n)
            base.proven_frontier_automorphisms += 1
            break
        end

        iszero(matched) && frontier_store_path_inverse!(orbit, node, n)
    end

    @inbounds for node in 1:next_count
        root = frontier_find!(orbit, node)
        orbit.orbit_weight[root] = Base.Checked.checked_add(
            orbit.orbit_weight[root], base.next_multiplicities[node]
        )
    end

    retained_count = 0
    @inbounds for node in 1:next_count
        frontier_find!(orbit, node) == node || continue
        retained_count += 1
        levelwise_copy_partition!(base, base.next_colors, retained_count, node, n)
        base.next_multiplicities[retained_count] = orbit.orbit_weight[node]
        orbit.parent_path_known[retained_count] = orbit.path_ready[node]
        orbit.path_ready[node] || continue
        for canonical_vertex in 1:n
            orbit.parent_inverses[levelwise_slot(base, retained_count, canonical_vertex)] = base.retained_inverses[levelwise_slot(
                base, node, canonical_vertex
            )]
        end
    end
    base.quotient_discards += next_count - retained_count
    return retained_count
end

# Loops are routed to the general kernel: the levelwise trace does not reproduce the general
# canonical convention on graphs with loops.
function levelwise_prepare_rows!(
    base::PackedLevelwiseWorkspace, graph::GC.DirectedGCGraph
)::Bool
    GC._prepare_packed_directed_rows!(base.traced.packed, graph) || return false
    rows = base.traced.packed.out_rows
    @inbounds for vertex in 1:(graph.num_vertices)
        iszero(rows[vertex] & GC._packed_directed_vertex_bit(vertex)) || return false
    end
    return GC._prepare_packed_directed_rows!(base.path_packed, graph)
end

"""
    canonicalize_levelwise_incremental!(buffer, candidate, graph, vertex_colors)

Exact levelwise canonicalization. Loop-free simple graphs with at most 64 vertices use the
packed one-word kernel; every other graph is routed to the general `canonicalize_directed!`
kernel embedded in the workspace. When a search level outgrows the frontier storage, the
frontier capacity is doubled and the search restarts, so the result never depends on the
initial `frontier_capacity`.
"""
function canonicalize_levelwise_incremental!(
    buffer::GC.DirectedCanonicalizationBuffer,
    candidate::PackedLevelwiseIncrementalWorkspace,
    graph::GC.DirectedGCGraph,
    vertex_colors::AbstractVector{<:Integer},
)::GC.DirectedCanonicalizationBuffer
    base = candidate.orbit.base
    n = graph.num_vertices
    n <= base.capacity ||
        throw(ArgumentError("graph has more vertices than the workspace capacity."))
    length(vertex_colors) == n ||
        throw(ArgumentError("vertex_colors must have one entry per vertex."))
    GC._check_directed_workspace_capacity(buffer, base.traced.packed.workspace, graph)
    if !levelwise_prepare_rows!(base, graph)
        return GC.canonicalize_directed!(
            buffer, base.traced.packed.workspace, graph, vertex_colors
        )
    end
    while !levelwise_incremental_search!(buffer, candidate, graph, vertex_colors)
        candidate.orbit = PackedLevelwiseOrbitWorkspace(
            base.capacity; frontier_capacity=2 * candidate.orbit.base.frontier_capacity
        )
        levelwise_prepare_rows!(candidate.orbit.base, graph)
    end
    return buffer
end

# Returns `false` when a search level exceeds the frontier capacity; rows must be prepared.
function levelwise_incremental_search!(
    buffer::GC.DirectedCanonicalizationBuffer,
    candidate::PackedLevelwiseIncrementalWorkspace,
    graph::GC.DirectedGCGraph,
    vertex_colors::AbstractVector{<:Integer},
)::Bool
    orbit = candidate.orbit
    base = orbit.base
    n = graph.num_vertices

    reset_levelwise_stats!(base)
    orbit.generators = 0
    orbit.generator_unions = 0
    orbit.orbit_path_skips = 0

    # Root input need not be equitable, so retain the full exact root refinement.
    prepare_traced_partition!(base.traced, graph, vertex_colors)
    traced_refine!(base.traced, graph, 1)
    levelwise_store_root!(base, graph)
    orbit.parent_path_known[1] = false
    current_count = 1
    base.retained_nodes = 1

    while true
        base.levels += 1
        base.maximum_frontier = max(base.maximum_frontier, current_count)
        root_target = levelwise_target_color!(base, base.current_colors, 1, n)
        if iszero(root_target)
            levelwise_finalize!(buffer, base, graph, current_count)
            return true
        end

        next_count = 0
        has_best_trace = false
        base.best_trace_length = 0

        epoch = 0
        @inbounds for node in 1:current_count
            target_color = levelwise_target_color!(base, base.current_colors, node, n)
            iszero(target_color) && error("mixed discrete/non-discrete trace frontier")
            multiplicity = base.current_multiplicities[node]
            sibling_start = next_count + 1
            first_in_cell = true
            for vertex in 1:n
                orbit.vertex_parent[vertex] = vertex
            end

            for chosen_vertex in 1:n
                base.current_colors[levelwise_slot(base, node, chosen_vertex)] ==
                target_color || continue
                inherits_path = first_in_cell && orbit.parent_path_known[node]
                first_in_cell = false

                # An automorphism fixing the parent maps an earlier sibling onto this child:
                # the child is that sibling's node, so only its weight is added.
                root = vertex_find!(orbit, chosen_vertex)
                if root == chosen_vertex
                    # Exact twins in the target cell are swapped by a transposition that fixes
                    # the parent, so a twin's child is the earlier twin's child.
                    for earlier in 1:(chosen_vertex - 1)
                        base.current_colors[levelwise_slot(base, node, earlier)] ==
                        target_color || continue
                        vertex_find!(orbit, earlier) == earlier || continue
                        levelwise_exact_twins(base.traced.packed, earlier, chosen_vertex) ||
                            continue
                        orbit.vertex_parent[chosen_vertex] = earlier
                        root = earlier
                        break
                    end
                end
                if root != chosen_vertex
                    slot = orbit.child_slot[root]
                    orbit.child_slot[chosen_vertex] = slot
                    orbit.child_epoch[chosen_vertex] = orbit.child_epoch[root]
                    if !iszero(slot) && orbit.child_epoch[root] == epoch
                        base.next_multiplicities[slot] = Base.Checked.checked_add(
                            base.next_multiplicities[slot], multiplicity
                        )
                    end
                    orbit.orbit_path_skips += 1
                    continue
                end

                incremental_prepare_child_trace!(
                    candidate, graph, base.current_colors, node, target_color, chosen_vertex
                )
                base.generated_nodes += 1
                comparison = has_best_trace ? levelwise_compare_trace_to_best(base) : 1

                if comparison > 0
                    base.discarded_by_trace += next_count
                    next_count = 1
                    epoch += 1
                    sibling_start = 1
                    levelwise_copy_best_trace!(base)
                    has_best_trace = true
                elseif iszero(comparison)
                    next_count += 1
                    next_count <= base.frontier_capacity || return false
                else
                    base.discarded_by_trace += 1
                    orbit.child_slot[chosen_vertex] = 0
                    orbit.child_epoch[chosen_vertex] = epoch
                    continue
                end
                levelwise_store_traced_child!(base, next_count, multiplicity, n)
                orbit.path_known[next_count] = inherits_path
                if inherits_path
                    for canonical_vertex in 1:n
                        base.retained_inverses[levelwise_slot(base, next_count, canonical_vertex)] = orbit.parent_inverses[levelwise_slot(
                            base, node, canonical_vertex
                        )]
                    end
                end
                orbit.child_slot[chosen_vertex] = next_count
                orbit.child_epoch[chosen_vertex] = epoch
                next_count > sibling_start || continue

                matched = incremental_match_sibling!(
                    candidate, graph, node, target_color, sibling_start, next_count
                )
                if !iszero(matched)
                    orbit.child_slot[chosen_vertex] = matched
                    next_count -= 1
                end
            end
        end

        iszero(next_count) &&
            error("incremental levelwise search produced an empty frontier")
        if iszero(levelwise_target_color!(base, base.next_colors, 1, n))
            @inbounds for node in 1:next_count
                orbit.parent_path_known[node] = false
            end
        else
            next_count = incremental_quotient_next_frontier!(candidate, graph, next_count)
        end
        base.retained_nodes += next_count

        colors_tmp = base.current_colors
        base.current_colors = base.next_colors
        base.next_colors = colors_tmp
        multiplicities_tmp = base.current_multiplicities
        base.current_multiplicities = base.next_multiplicities
        base.next_multiplicities = multiplicities_tmp
        current_count = next_count
    end
end

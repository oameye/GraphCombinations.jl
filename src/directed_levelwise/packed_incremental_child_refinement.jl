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
    GC._packed_directed_refine_queue!(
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

# Individualizes `vertex`, a member of the cell starting at `target_start`, in the start-form
# partition in `packed` (the vertex first, the rest of the cell after it) and refines, exactly
# as the level search refines a child.
function path_individualize!(
    packed::GC.PackedDirectedCanonicalizationWorkspace,
    graph::GC.DirectedGCGraph,
    target_start::Int,
    vertex::Int,
)::Nothing
    @inbounds begin
        chosen_bit = GC._packed_directed_vertex_bit(vertex)
        rest = packed.start_masks[target_start] & ~chosen_bit
        packed.start_masks[target_start] = chosen_bit
        packed.start_masks[target_start + 1] = rest
        packed.cell_starts |= GC._packed_directed_vertex_bit(target_start + 1)
        members = rest
        while !iszero(members)
            packed.vertex_start[trailing_zeros(members) + 1] = target_start + 1
            members &= members - UInt64(1)
        end
    end
    GC._packed_directed_refine_queue!(
        _ -> nothing,
        GC._packed_directed_no_record,
        packed,
        graph,
        GC._packed_directed_vertex_bit(target_start),
    )
    return nothing
end

# Target cell start of the start-form partition, matching `levelwise_target_color!`, or 0.
function path_target_start(packed::GC.PackedDirectedCanonicalizationWorkspace, n::Int)::Int
    target_start = 0
    target_size = typemax(Int)
    ns_starts = UInt64(0)
    starts = packed.cell_starts
    while !iszero(starts)
        start = trailing_zeros(starts) + 1
        starts &= starts - UInt64(1)
        size = (iszero(starts) ? n + 1 : trailing_zeros(starts) + 1) - start
        if size > 1
            ns_starts |= UInt64(1) << (start - 1)
            if size < target_size
                target_start = start
                target_size = size
            end
        end
    end
    (n <= 16 || iszero(ns_starts & (ns_starts - UInt64(1)))) && return target_start

    out_rows = packed.out_rows
    start_masks = packed.start_masks
    best = target_start
    best_count = -1
    best_size = typemax(Int)
    rem = ns_starts
    @inbounds while !iszero(rem)
        start = trailing_zeros(rem) + 1
        rem &= rem - UInt64(1)
        smask = start_masks[start]
        sz = count_ones(smask)
        nbrs = out_rows[trailing_zeros(smask) + 1]
        cnt = 0
        other = ns_starts
        while !iszero(other)
            os = trailing_zeros(other) + 1
            other &= other - UInt64(1)
            cmask = start_masks[os]
            h = cmask & nbrs
            cnt += !iszero(h) && h != cmask
        end
        if cnt > best_count || (cnt == best_count && sz < best_size)
            best_count = cnt
            best_size = sz
            best = start
        end
    end
    return best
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

    # Follow the first path: individualize the lowest vertex of the first smallest
    # non-singleton cell and refine, until the partition is discrete.
    while true
        target_start = path_target_start(packed, n)
        iszero(target_start) && break
        @inbounds path_individualize!(
            packed,
            graph,
            target_start,
            trailing_zeros(packed.start_masks[target_start]) + 1,
        )
    end
    @inbounds for position in 1:n
        base.scratch_inverse[position] = trailing_zeros(packed.start_masks[position]) + 1
    end
    base.experimental_paths += 1
    return nothing
end

# Loads the start-form partition saved for first-path `level` into `packed`.
function first_path_restore!(
    orbit::PackedLevelwiseOrbitWorkspace,
    packed::GC.PackedDirectedCanonicalizationWorkspace,
    level::Int,
    n::Int,
)::Nothing
    starts = orbit.path_starts[level]
    packed.cell_starts = starts
    offset = (level - 1) * length(orbit.first_leaf)
    @inbounds while !iszero(starts)
        start = trailing_zeros(starts) + 1
        starts &= starts - UInt64(1)
        mask = orbit.path_masks[offset + start]
        packed.start_masks[start] = mask
        while !iszero(mask)
            packed.vertex_start[trailing_zeros(mask) + 1] = start
            mask &= mask - UInt64(1)
        end
    end
    return nothing
end

# Orbit of the vertices in `seed`, all members of `cell`, under the known generators selected
# by `usable` (bit `i - 1` for generator `i`), which must map `cell` onto itself, closed under
# transpositions of exact twins in `cell`, which fix every partition that has them in one cell.
function cell_orbit(
    orbit::PackedLevelwiseOrbitWorkspace,
    packed::GC.PackedDirectedCanonicalizationWorkspace,
    cell::UInt64,
    seed::UInt64,
    usable::UInt64,
)::UInt64
    word = length(orbit.first_leaf)
    reached = seed
    pending = seed
    @inbounds while true
        while !iszero(pending)
            vertex = trailing_zeros(pending) + 1
            pending &= pending - UInt64(1)
            generators = usable
            while !iszero(generators)
                index = trailing_zeros(generators) + 1
                generators &= generators - UInt64(1)
                image = GC._packed_directed_vertex_bit(
                    orbit.known_generators[(index - 1) * word + vertex]
                )
                iszero(reached & image) || continue
                reached |= image
                pending |= image
            end
        end
        rest = cell & ~reached
        while !iszero(rest)
            candidate = trailing_zeros(rest) + 1
            rest &= rest - UInt64(1)
            members = reached
            while !iszero(members)
                member = trailing_zeros(members) + 1
                members &= members - UInt64(1)
                if levelwise_exact_twins(packed, member, candidate)
                    pending |= GC._packed_directed_vertex_bit(candidate)
                    break
                end
            end
        end
        iszero(pending) && return reached
        reached |= pending
    end
end

# Mask selecting the first `count` known generators.
@inline known_generator_mask(count::Int)::UInt64 =
    count >= 64 ? typemax(UInt64) : (UInt64(1) << count) - UInt64(1)

# Joins the vertex orbits of the members of `cell` under the known generator `index`.
function known_generator_union!(
    orbit::PackedLevelwiseOrbitWorkspace, index::Int, cell::UInt64
)::Nothing
    offset = (index - 1) * length(orbit.first_leaf)
    @inbounds while !iszero(cell)
        vertex = trailing_zeros(cell) + 1
        cell &= cell - UInt64(1)
        left = vertex_find!(orbit, vertex)
        right = vertex_find!(orbit, orbit.known_generators[offset + vertex])
        left == right && continue
        orbit.vertex_parent[max(left, right)] = min(left, right)
        orbit.generator_unions += 1
    end
    return nothing
end

# Stores `orbit.permutation` as a known generator while there is room.
function known_generator_store!(orbit::PackedLevelwiseOrbitWorkspace, n::Int)::Nothing
    word = length(orbit.first_leaf)
    orbit.known_generator_count < word || return nothing
    offset = orbit.known_generator_count * word
    @inbounds for vertex in 1:n
        orbit.known_generators[offset + vertex] = orbit.permutation[vertex]
    end
    orbit.known_generator_count += 1
    return nothing
end

# Collects automorphisms along the root's first path, deepest level first, as nauty does. At
# each level the target cell's vertex orbits are joined under every generator found so far,
# which all fix the partition at that level, and each vertex outside the first vertex's orbit
# is followed down its own first path. When that path keeps the first path's cell shape at
# every level and its leaf maps onto the first leaf by an automorphism, the automorphism is a
# new generator. Pruning by these generators only merges equivalent children, so it changes
# neither the canonical image nor the automorphism order.
function first_path_generators!(
    candidate::PackedLevelwiseIncrementalWorkspace, graph::GC.DirectedGCGraph
)::Nothing
    orbit = candidate.orbit
    base = orbit.base
    packed = base.path_packed
    n = graph.num_vertices
    word = length(orbit.first_leaf)
    orbit.known_generator_count = 0

    @inbounds for vertex in 1:n
        packed.workspace.color_stack[vertex, 1] = base.current_colors[levelwise_slot(
            base, 1, vertex
        )]
    end
    GC._packed_directed_cells_from_stack!(packed, graph, 1)
    levels = 0
    @inbounds while true
        levels += 1
        orbit.path_starts[levels] = packed.cell_starts
        offset = (levels - 1) * word
        for position in 1:n
            orbit.path_masks[offset + position] = packed.start_masks[position]
        end
        target_start = path_target_start(packed, n)
        orbit.path_targets[levels] = target_start
        iszero(target_start) && break
        path_individualize!(
            packed,
            graph,
            target_start,
            trailing_zeros(packed.start_masks[target_start]) + 1,
        )
    end
    @inbounds for position in 1:n
        orbit.first_leaf[position] = trailing_zeros(packed.start_masks[position]) + 1
    end
    base.experimental_paths += 1

    rows = packed.out_rows
    permutation = orbit.permutation
    @inbounds for level in (levels - 1):-1:1
        target_start = orbit.path_targets[level]
        cell = orbit.path_masks[(level - 1) * word + target_start]
        first_vertex = trailing_zeros(cell) + 1
        reached = cell_orbit(
            orbit,
            packed,
            cell,
            GC._packed_directed_vertex_bit(first_vertex),
            known_generator_mask(orbit.known_generator_count),
        )

        tried = reached
        while !iszero(cell & ~tried)
            vertex = trailing_zeros(cell & ~tried) + 1
            tried |= GC._packed_directed_vertex_bit(vertex)

            first_path_restore!(orbit, packed, level, n)
            path_individualize!(packed, graph, target_start, vertex)
            depth = level + 1
            same_shape = packed.cell_starts == orbit.path_starts[depth]
            while same_shape && depth < levels
                start = path_target_start(packed, n)
                path_individualize!(
                    packed, graph, start, trailing_zeros(packed.start_masks[start]) + 1
                )
                depth += 1
                same_shape = packed.cell_starts == orbit.path_starts[depth]
            end
            base.experimental_paths += 1
            same_shape || continue

            fixed_mask = UInt64(0)
            for position in 1:n
                src = orbit.first_leaf[position]
                dst = trailing_zeros(packed.start_masks[position]) + 1
                permutation[src] = dst
                src == dst && (fixed_mask |= GC._packed_directed_vertex_bit(src))
            end
            moved_mask = ~fixed_mask
            in_rows = packed.in_rows
            automorphism = true
            for source in 1:n
                dst = permutation[source]
                source == dst && continue
                row = rows[source]
                dst_row = rows[dst]
                if (row & fixed_mask) != (dst_row & fixed_mask) ||
                    (in_rows[source] & fixed_mask) != (in_rows[dst] & fixed_mask)
                    automorphism = false
                    break
                end
                moved = row & moved_mask
                image = UInt64(0)
                while !iszero(moved)
                    image |= GC._packed_directed_vertex_bit(
                        permutation[trailing_zeros(moved) + 1]
                    )
                    moved &= moved - UInt64(1)
                end
                if image != (dst_row & moved_mask)
                    automorphism = false
                    break
                end
            end
            automorphism || continue
            orbit.generators += 1
            known_generator_store!(orbit, n)
            # The vertex is in the first vertex's orbit; so is everything the generators reach.
            reached = cell_orbit(
                orbit,
                packed,
                cell,
                reached | GC._packed_directed_vertex_bit(vertex),
                known_generator_mask(orbit.known_generator_count),
            )
            tried |= reached
        end
    end
    return nothing
end

# Stores first-path `level` as frontier node 1 of the next level, with the first leaf as its
# experimental path.
function first_path_store_child!(
    orbit::PackedLevelwiseOrbitWorkspace, level::Int, n::Int
)::Nothing
    base = orbit.base
    offset = (level - 1) * length(orbit.first_leaf)
    starts = orbit.path_starts[level]
    rank = 0
    @inbounds while !iszero(starts)
        start = trailing_zeros(starts) + 1
        starts &= starts - UInt64(1)
        rank += 1
        members = orbit.path_masks[offset + start]
        while !iszero(members)
            base.next_colors[levelwise_slot(base, 1, trailing_zeros(members) + 1)] = rank
            members &= members - UInt64(1)
        end
    end
    orbit.path_known[1] = true
    @inbounds for position in 1:n
        base.retained_inverses[levelwise_slot(base, 1, position)] = orbit.first_leaf[position]
    end
    return nothing
end

# Mask of the known generators that map each cell of `node`'s partition onto itself.
function known_generators_fixing(
    orbit::PackedLevelwiseOrbitWorkspace, node::Int, n::Int
)::UInt64
    base = orbit.base
    word = length(orbit.first_leaf)
    usable = UInt64(0)
    @inbounds for index in 1:orbit.known_generator_count
        offset = (index - 1) * word
        fixes = true
        for vertex in 1:n
            if base.current_colors[levelwise_slot(
                base, node, orbit.known_generators[offset + vertex]
            )] != base.current_colors[levelwise_slot(base, node, vertex)]
                fixes = false
                break
            end
        end
        fixes && (usable |= UInt64(1) << (index - 1))
    end
    return usable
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
        known_generator_store!(orbit, n)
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
    levelwise_copy_rows!(base, base.traced.packed, graph.num_vertices)
    return true
end

# Copies the packed rows of a simple loop-free graph from `rows` into the search workspaces.
function levelwise_copy_rows!(
    base::PackedLevelwiseWorkspace, rows::GC.PackedDirectedCanonicalizationWorkspace, n::Int
)::Nothing
    @inbounds for vertex in 1:n
        for packed in (base.traced.packed, base.path_packed)
            packed.out_rows[vertex] = rows.out_rows[vertex]
            packed.in_rows[vertex] = rows.in_rows[vertex]
        end
    end
    return nothing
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
    return levelwise_search_prepared!(buffer, candidate, graph, vertex_colors)
end

# Levelwise search on a simple loop-free graph whose rows are in `candidate` and whose sizes
# the caller has checked. Grows the frontier until the search fits.
function levelwise_search_prepared!(
    buffer::GC.DirectedCanonicalizationBuffer,
    candidate::PackedLevelwiseIncrementalWorkspace,
    graph::GC.DirectedGCGraph,
    vertex_colors::AbstractVector{<:Integer},
)::GC.DirectedCanonicalizationBuffer
    while !levelwise_incremental_search!(buffer, candidate, graph, vertex_colors)
        rows = candidate.orbit.base.traced.packed
        candidate.orbit = PackedLevelwiseOrbitWorkspace(
            candidate.orbit.base.capacity;
            frontier_capacity=2 * candidate.orbit.base.frontier_capacity,
        )
        levelwise_copy_rows!(candidate.orbit.base, rows, graph.num_vertices)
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

    # Root input need not be equitable: refine with every cell queued.
    prepare_traced_partition!(base.traced, graph, vertex_colors)
    GC._packed_directed_refine_root!(base.traced.packed, graph, 1)
    levelwise_store_root!(base, graph)
    orbit.parent_path_known[1] = false
    orbit.known_generator_count = 0
    if !iszero(levelwise_target_color!(base, base.current_colors, 1, n))
        first_path_generators!(candidate, graph)
        # The root's first path is the experimental path its first child inherits.
        orbit.parent_path_known[1] = true
        @inbounds for position in 1:n
            orbit.parent_inverses[levelwise_slot(base, 1, position)] = orbit.first_leaf[position]
        end
    end
    current_count = 1
    base.retained_nodes = 1
    on_first_path = orbit.parent_path_known[1]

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
            cell = UInt64(0)
            for vertex in 1:n
                base.current_colors[levelwise_slot(base, node, vertex)] == target_color &&
                    (cell |= GC._packed_directed_vertex_bit(vertex))
            end
            usable = known_generators_fixing(orbit, node, n)
            # The only node is on the root's first path. When its target cell is one orbit,
            # its only child is the next first-path partition, and with no other child to
            # compare, that child needs no trace.
            on_first_path =
                on_first_path &&
                cell_orbit(
                    orbit,
                    base.traced.packed,
                    cell,
                    GC._packed_directed_vertex_bit(trailing_zeros(cell) + 1),
                    usable,
                ) == cell
            if !on_first_path
                generators = usable
                while !iszero(generators)
                    index = trailing_zeros(generators) + 1
                    generators &= generators - UInt64(1)
                    known_generator_union!(orbit, index, cell)
                end
            end
            if on_first_path
                first_path_store_child!(orbit, base.levels + 1, n)
                base.next_multiplicities[1] = Base.Checked.checked_mul(
                    multiplicity, count_ones(cell)
                )
                base.generated_nodes += 1
                next_count = 1
                break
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

# --- Packed one-word candidate for small simple directed graphs ---

"""
    PackedDirectedCanonicalizationWorkspace(capacity)

Storage for exact directed canonicalization with packed one-word adjacency. It reuses the
`DirectedCanonicalizationWorkspace` search state and adds packed outgoing/incoming adjacency rows,
packed color-cell masks, reusable active-splitter scratch, and root-level automorphism-orbit state.
Graphs with at most 64 vertices and edge multiplicities in `0:1` use the packed `UInt64`
refinement kernel; all other graphs fall back exactly to the existing general directed workspace.
"""
mutable struct PackedDirectedCanonicalizationWorkspace
    workspace::DirectedCanonicalizationWorkspace
    out_rows::Vector{UInt64}
    in_rows::Vector{UInt64}
    cell_masks::Vector{UInt64}
    # Ordered partition during refinement: bit `p` of `cell_starts` marks a cell starting at
    # position `p + 1`; `start_masks[start]` holds its members and `vertex_start[v]` its start.
    # A cell's rank is the number of starts before it plus one.
    cell_starts::UInt64
    start_masks::Vector{UInt64}
    vertex_start::Vector{Int}
    # Fragments of the cell being split, in ascending key order.
    fragment_keys::Vector{Int}
    fragment_masks::Vector{UInt64}
    active_masks::Vector{UInt64}
    next_active_masks::Vector{UInt64}
    splitter_keys::Vector{Int}
    orbit_parent::Vector{Int}
    root_target_mask::UInt64
    root_explored_mask::UInt64
    root_current_vertex::Int
    root_best_vertex::Int
    root_branch_order::Int
    root_best_stabilizer_order::Int
    root_orbit_skips::Int
    root_orbit_merges::Int
    root_automorphisms::Int
    root_orbit_active::Bool
    active_splitter_steps::Int
    active_cell_splits::Int
end

function PackedDirectedCanonicalizationWorkspace(capacity::Integer)
    n = Int(capacity)
    n >= 0 || throw(ArgumentError("capacity must be non-negative."))
    word_capacity = min(n, 64)
    return PackedDirectedCanonicalizationWorkspace(
        DirectedCanonicalizationWorkspace(n),
        zeros(UInt64, word_capacity),
        zeros(UInt64, word_capacity),
        zeros(UInt64, word_capacity),
        UInt64(0),
        zeros(UInt64, word_capacity),
        zeros(Int, word_capacity),
        zeros(Int, word_capacity),
        zeros(UInt64, word_capacity),
        zeros(UInt64, word_capacity),
        zeros(UInt64, word_capacity),
        Vector{Int}(undef, word_capacity),
        Vector{Int}(undef, word_capacity),
        UInt64(0),
        UInt64(0),
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        false,
        0,
        0,
    )
end

# Bit of `vertex` in `1:64`; the masked shift count compiles to a single shift.
@inline _packed_directed_vertex_bit(vertex::Int)::UInt64 = UInt64(1) << ((vertex - 1) & 63)

function _prepare_packed_directed_rows!(
    packed::PackedDirectedCanonicalizationWorkspace, graph::DirectedGCGraph
)::Bool
    n = graph.num_vertices
    n <= 64 || return false
    length(packed.out_rows) >= n || return false

    # Branch-free row scan, then in-rows from the set bits of the out-rows.
    repeated = false
    @inbounds for source in 1:n
        offset = (source - 1) * n
        row = UInt64(0)
        for target in 1:n
            multiplicity = graph.multiplicities[offset + target]
            repeated |= multiplicity > 1
            row |= UInt64(!iszero(multiplicity)) << (target - 1)
        end
        packed.out_rows[source] = row
        packed.in_rows[source] = 0
    end
    repeated && return false
    @inbounds for source in 1:n
        source_bit = _packed_directed_vertex_bit(source)
        remaining = packed.out_rows[source]
        while !iszero(remaining)
            target = trailing_zeros(remaining) + 1
            packed.in_rows[target] |= source_bit
            remaining &= remaining - UInt64(1)
        end
    end
    return true
end

function _packed_directed_workspace_build_cell_masks!(
    packed::PackedDirectedCanonicalizationWorkspace, graph::DirectedGCGraph, depth::Int
)::Int
    workspace = packed.workspace
    n = graph.num_vertices
    num_colors = 0
    @inbounds for vertex in 1:n
        num_colors = max(num_colors, workspace.color_stack[vertex, depth])
    end
    @inbounds for color in 1:num_colors
        packed.cell_masks[color] = 0
    end
    @inbounds for vertex in 1:n
        color = workspace.color_stack[vertex, depth]
        packed.cell_masks[color] |= _packed_directed_vertex_bit(vertex)
    end
    return num_colors
end

@inline function _packed_directed_splitter_key(
    packed::PackedDirectedCanonicalizationWorkspace,
    vertex::Int,
    splitter_mask::UInt64,
    n::Int,
)::Int
    out_count = count_ones(packed.out_rows[vertex] & splitter_mask)
    in_count = count_ones(packed.in_rows[vertex] & splitter_mask)
    return out_count * (n + 1) + in_count
end

@inline function _packed_directed_touched_vertices(
    packed::PackedDirectedCanonicalizationWorkspace, splitter_mask::UInt64
)::UInt64
    touched = UInt64(0)
    remaining = splitter_mask
    @inbounds while !iszero(remaining)
        vertex = trailing_zeros(remaining) + 1
        touched |= packed.in_rows[vertex] | packed.out_rows[vertex]
        remaining &= remaining - UInt64(1)
    end
    return touched
end

@inline function _packed_directed_zero_untouched_keys!(
    packed::PackedDirectedCanonicalizationWorkspace,
    split_members::UInt64,
    touched_vertices::UInt64,
)::Nothing
    remaining = split_members & ~touched_vertices
    @inbounds while !iszero(remaining)
        packed.splitter_keys[trailing_zeros(remaining) + 1] = 0
        remaining &= remaining - UInt64(1)
    end
    return nothing
end

# Members of `cell_mask` in `workspace.order[1:count]`, stably sorted by splitter key.
# Keys of untouched members must already be zero (`_packed_directed_zero_untouched_keys!`).
@inline function _packed_directed_sorted_cell!(
    packed::PackedDirectedCanonicalizationWorkspace, cell_mask::UInt64
)::Int
    order = packed.workspace.order
    keys = packed.splitter_keys
    count = 0
    members = cell_mask
    @inbounds while !iszero(members)
        vertex = trailing_zeros(members) + 1
        key = keys[vertex]
        position = count
        while position >= 1 && key < keys[order[position]]
            order[position + 1] = order[position]
            position -= 1
        end
        order[position + 1] = vertex
        count += 1
        members &= members - UInt64(1)
    end
    return count
end

function _packed_directed_workspace_refine_splitter!(
    packed::PackedDirectedCanonicalizationWorkspace,
    graph::DirectedGCGraph,
    depth::Int,
    splitter_mask::UInt64,
    num_colors::Int,
)::Tuple{UInt64,Int}
    workspace = packed.workspace
    n = graph.num_vertices
    packed.active_splitter_steps += 1

    touched_vertices = _packed_directed_touched_vertices(packed, splitter_mask)
    iszero(touched_vertices) && return UInt64(0), num_colors

    remaining = touched_vertices
    @inbounds while !iszero(remaining)
        vertex = trailing_zeros(remaining) + 1
        packed.splitter_keys[vertex] = _packed_directed_splitter_key(
            packed, vertex, splitter_mask, n
        )
        remaining &= remaining - UInt64(1)
    end

    split_members = UInt64(0)
    @inbounds for color in 1:num_colors
        cell_mask = packed.cell_masks[color]
        touched_cell = cell_mask & touched_vertices
        iszero(touched_cell) && continue

        first_key = if touched_cell == cell_mask
            first_vertex = trailing_zeros(touched_cell) + 1
            packed.splitter_keys[first_vertex]
        else
            0
        end

        differs = false
        members = touched_cell
        while !iszero(members)
            vertex = trailing_zeros(members) + 1
            if packed.splitter_keys[vertex] != first_key
                differs = true
                break
            end
            members &= members - UInt64(1)
        end
        differs || continue

        split_members |= cell_mask
        workspace.signatures[color] = 1
        packed.active_cell_splits += 1
    end
    iszero(split_members) && return UInt64(0), num_colors
    _packed_directed_zero_untouched_keys!(packed, split_members, touched_vertices)

    next_color = 0
    @inbounds for color in 1:num_colors
        cell_mask = packed.cell_masks[color]
        if iszero(cell_mask & split_members)
            next_color += 1
            packed.next_active_masks[next_color] = cell_mask
            members = cell_mask
            while !iszero(members)
                vertex = trailing_zeros(members) + 1
                workspace.refined_colors[vertex] = next_color
                members &= members - UInt64(1)
            end
            continue
        end

        count = _packed_directed_sorted_cell!(packed, cell_mask)

        previous_key = -1
        for index in 1:count
            vertex = workspace.order[index]
            key = packed.splitter_keys[vertex]
            if index == 1 || key != previous_key
                next_color += 1
                packed.next_active_masks[next_color] = 0
                previous_key = key
            end
            workspace.refined_colors[vertex] = next_color
            packed.next_active_masks[next_color] |= _packed_directed_vertex_bit(vertex)
        end
    end

    @inbounds for vertex in 1:n
        workspace.color_stack[vertex, depth] = workspace.refined_colors[vertex]
    end
    @inbounds for color in 1:next_color
        packed.cell_masks[color] = packed.next_active_masks[color]
    end
    return split_members, next_color
end

# Loads the ordered partition in `color_stack[:, depth]` (dense ranks) into start form and
# leaves the rank-indexed cell masks in `cell_masks`. Returns the number of cells.
function _packed_directed_cells_from_stack!(
    packed::PackedDirectedCanonicalizationWorkspace, graph::DirectedGCGraph, depth::Int
)::Int
    num_colors = _packed_directed_workspace_build_cell_masks!(packed, graph, depth)
    starts = UInt64(0)
    start = 1
    @inbounds for color in 1:num_colors
        mask = packed.cell_masks[color]
        starts |= _packed_directed_vertex_bit(start)
        packed.start_masks[start] = mask
        members = mask
        while !iszero(members)
            packed.vertex_start[trailing_zeros(members) + 1] = start
            members &= members - UInt64(1)
        end
        start += count_ones(mask)
    end
    packed.cell_starts = starts
    return num_colors
end

# Writes the start-form partition back as dense ranks to `color_stack[:, depth]` and
# `cell_masks`, which must hold the partition loaded with starts `initial_starts`. Cells
# before the first split cell keep their ranks and are not rewritten. Returns the number of
# cells.
function _packed_directed_cells_to_stack!(
    packed::PackedDirectedCanonicalizationWorkspace, depth::Int, initial_starts::UInt64
)::Int
    starts = packed.cell_starts
    changed = starts & ~initial_starts
    iszero(changed) && return count_ones(starts)
    below_first = _packed_directed_vertex_bit(trailing_zeros(changed) + 1) - UInt64(1)
    first_split = 64 - leading_zeros(initial_starts & below_first)
    kept = _packed_directed_vertex_bit(first_split) - UInt64(1)
    color_stack = packed.workspace.color_stack
    rank = count_ones(starts & kept)
    remaining = starts & ~kept
    @inbounds while !iszero(remaining)
        start = trailing_zeros(remaining) + 1
        remaining &= remaining - UInt64(1)
        rank += 1
        mask = packed.start_masks[start]
        packed.cell_masks[rank] = mask
        members = mask
        while !iszero(members)
            color_stack[trailing_zeros(members) + 1, depth] = rank
            members &= members - UInt64(1)
        end
    end
    return rank
end

# Rank of the cell starting at `start` among the starts in `starts`.
@inline function _packed_directed_rank(starts::UInt64, start::Int)::Int
    return count_ones(starts & (_packed_directed_vertex_bit(start) - UInt64(1))) + 1
end

# Appends the members of `mask` to the fragments after `fragments`, grouped by splitter key in
# ascending key order. Returns the new number of fragments.
function _packed_directed_sorted_fragments!(
    packed::PackedDirectedCanonicalizationWorkspace, mask::UInt64, fragments::Int
)::Int
    order = packed.workspace.order
    count = 0
    @inbounds while !iszero(mask)
        vertex = trailing_zeros(mask) + 1
        mask &= mask - UInt64(1)
        key = packed.splitter_keys[vertex]
        index = count
        while index > 0 && packed.splitter_keys[order[index]] > key
            order[index + 1] = order[index]
            index -= 1
        end
        order[index + 1] = vertex
        count += 1
    end
    previous_key = -1
    @inbounds for index in 1:count
        vertex = order[index]
        key = packed.splitter_keys[vertex]
        if key != previous_key
            fragments += 1
            packed.fragment_keys[fragments] = key
            packed.fragment_masks[fragments] = 0
            previous_key = key
        end
        packed.fragment_masks[fragments] |= _packed_directed_vertex_bit(vertex)
    end
    return fragments
end

# No record of a split, for refinements without a trace.
@inline _packed_directed_no_record(_::Int, _::Int, _::Int, _::Int)::Nothing = nothing

# One splitter application in start form. Cells split by their members' splitter keys, in
# ascending key order, exactly as a rebuild of the whole rank-ordered partition would, but
# only the touched cells are visited. For each split cell, its fragments are left in
# `fragment_keys` and `fragment_masks` and `record(old_rank, size, new_rank, fragments)` is
# called: `old_rank` is the cell's rank before this step and `new_rank` its rank after the
# splits of earlier cells in this step. Returns the union of the split cells' masks.
@inline function _packed_directed_split_step!(
    record::F,
    packed::PackedDirectedCanonicalizationWorkspace,
    graph::DirectedGCGraph,
    splitter_mask::UInt64,
)::UInt64 where {F}
    n = graph.num_vertices
    packed.active_splitter_steps += 1

    touched_vertices = _packed_directed_touched_vertices(packed, splitter_mask)
    iszero(touched_vertices) && return UInt64(0)
    iszero(splitter_mask & (splitter_mask - UInt64(1))) &&
        return _packed_directed_singleton_split_step!(
            record, packed, n, trailing_zeros(splitter_mask) + 1, touched_vertices
        )

    touched_starts = UInt64(0)
    remaining = touched_vertices
    @inbounds while !iszero(remaining)
        vertex = trailing_zeros(remaining) + 1
        packed.splitter_keys[vertex] = _packed_directed_splitter_key(
            packed, vertex, splitter_mask, n
        )
        touched_starts |= _packed_directed_vertex_bit(packed.vertex_start[vertex])
        remaining &= remaining - UInt64(1)
    end

    old_starts = packed.cell_starts
    split_members = UInt64(0)
    @inbounds while !iszero(touched_starts)
        start = trailing_zeros(touched_starts) + 1
        touched_starts &= touched_starts - UInt64(1)
        cell_mask = packed.start_masks[start]
        touched_cell = cell_mask & touched_vertices

        # Untouched members have key 0; the cell splits when its keys are not all equal.
        minimum_key = touched_cell == cell_mask ? typemax(Int) : 0
        maximum_key = 0
        members = touched_cell
        while !iszero(members)
            key = packed.splitter_keys[trailing_zeros(members) + 1]
            minimum_key = min(minimum_key, key)
            maximum_key = max(maximum_key, key)
            members &= members - UInt64(1)
        end
        minimum_key == maximum_key && continue

        split_members |= cell_mask
        packed.active_cell_splits += 1
        _packed_directed_zero_untouched_keys!(packed, cell_mask, touched_vertices)

        # Fragments in ascending key order: the minimum-key fragment, then either the
        # maximum-key rest or, when the rest holds more keys, the rest sorted by key.
        low = UInt64(0)
        two_keys = true
        members = cell_mask
        while !iszero(members)
            vertex = trailing_zeros(members) + 1
            key = packed.splitter_keys[vertex]
            low |= ifelse(
                key == minimum_key, _packed_directed_vertex_bit(vertex), UInt64(0)
            )
            two_keys &= (key == minimum_key) | (key == maximum_key)
            members &= members - UInt64(1)
        end
        packed.fragment_keys[1] = minimum_key
        packed.fragment_masks[1] = low
        fragments = 1
        if two_keys
            fragments = 2
            packed.fragment_keys[2] = maximum_key
            packed.fragment_masks[2] = cell_mask & ~low
        else
            fragments = _packed_directed_sorted_fragments!(
                packed, cell_mask & ~low, fragments
            )
        end
        _packed_directed_apply_fragments!(record, packed, old_starts, start, fragments)
    end
    return split_members
end

# Records the split of the cell starting at `start` into the `fragments` fragments in
# `fragment_masks` and replaces it by them in the start-form partition.
@inline function _packed_directed_apply_fragments!(
    record::F,
    packed::PackedDirectedCanonicalizationWorkspace,
    old_starts::UInt64,
    start::Int,
    fragments::Int,
)::Nothing where {F}
    count = 0
    @inbounds for index in 1:fragments
        count += count_ones(packed.fragment_masks[index])
    end
    record(
        _packed_directed_rank(old_starts, start),
        count,
        _packed_directed_rank(packed.cell_starts, start),
        fragments,
    )
    fragment_start = start
    @inbounds for index in 1:fragments
        fragment = packed.fragment_masks[index]
        index > 1 && (packed.cell_starts |= _packed_directed_vertex_bit(fragment_start))
        packed.start_masks[fragment_start] = fragment
        members = fragment
        while !iszero(members)
            packed.vertex_start[trailing_zeros(members) + 1] = fragment_start
            members &= members - UInt64(1)
        end
        fragment_start += count_ones(fragment)
    end
    return nothing
end

# `_packed_directed_split_step!` for a one-vertex splitter `splitter`: a member's key only
# records whether it has an edge to and from the splitter, so each touched cell splits into at
# most four fragments, found by masks, in the same key order.
@inline function _packed_directed_singleton_split_step!(
    record::F,
    packed::PackedDirectedCanonicalizationWorkspace,
    n::Int,
    splitter::Int,
    touched_vertices::UInt64,
)::UInt64 where {F}
    @inbounds begin
        to_splitter = packed.in_rows[splitter]
        from_splitter = packed.out_rows[splitter]
    end
    touched_starts = UInt64(0)
    remaining = touched_vertices
    @inbounds while !iszero(remaining)
        touched_starts |= _packed_directed_vertex_bit(
            packed.vertex_start[trailing_zeros(remaining) + 1]
        )
        remaining &= remaining - UInt64(1)
    end

    old_starts = packed.cell_starts
    split_members = UInt64(0)
    @inbounds while !iszero(touched_starts)
        start = trailing_zeros(touched_starts) + 1
        touched_starts &= touched_starts - UInt64(1)
        cell_mask = packed.start_masks[start]
        fragments = 0
        for (mask, key) in (
            (cell_mask & ~to_splitter & ~from_splitter, 0),
            (cell_mask & ~to_splitter & from_splitter, 1),
            (cell_mask & to_splitter & ~from_splitter, n + 1),
            (cell_mask & to_splitter & from_splitter, n + 2),
        )
            iszero(mask) && continue
            fragments += 1
            packed.fragment_keys[fragments] = key
            packed.fragment_masks[fragments] = mask
        end
        fragments > 1 || continue
        split_members |= cell_mask
        packed.active_cell_splits += 1
        _packed_directed_apply_fragments!(record, packed, old_starts, start, fragments)
    end
    return split_members
end

function _packed_directed_workspace_refine!(
    packed::PackedDirectedCanonicalizationWorkspace, graph::DirectedGCGraph, depth::Int
)::Nothing
    workspace = packed.workspace
    n = graph.num_vertices
    iszero(n) && return nothing

    num_colors = _packed_directed_workspace_build_cell_masks!(packed, graph, depth)
    active_count = num_colors
    @inbounds for index in 1:active_count
        packed.active_masks[index] = packed.cell_masks[index]
    end

    while active_count > 0
        split_members = UInt64(0)
        @inbounds for index in 1:active_count
            split, num_colors = _packed_directed_workspace_refine_splitter!(
                packed, graph, depth, packed.active_masks[index], num_colors
            )
            split_members |= split
        end
        workspace.refinement_rounds += 1
        iszero(split_members) && break

        next_count = 0
        @inbounds for color in 1:num_colors
            mask = packed.cell_masks[color]
            iszero(mask & split_members) && continue
            next_count += 1
            packed.next_active_masks[next_count] = mask
        end
        active_count = next_count
        @inbounds for index in 1:active_count
            packed.active_masks[index] = packed.next_active_masks[index]
        end
    end
    return nothing
end

@inline function _packed_directed_orbit_find(
    packed::PackedDirectedCanonicalizationWorkspace, vertex::Int
)::Int
    root = vertex
    @inbounds while packed.orbit_parent[root] != root
        root = packed.orbit_parent[root]
    end
    return root
end

function _packed_directed_orbit_union!(
    packed::PackedDirectedCanonicalizationWorkspace, left::Int, right::Int
)::Nothing
    left_root = _packed_directed_orbit_find(packed, left)
    right_root = _packed_directed_orbit_find(packed, right)
    left_root == right_root && return nothing
    @inbounds packed.orbit_parent[right_root] = left_root
    packed.root_orbit_merges += 1
    return nothing
end

function _packed_directed_record_automorphism!(
    packed::PackedDirectedCanonicalizationWorkspace, n::Int
)::Nothing
    workspace = packed.workspace
    @inbounds for canonical_vertex in 1:n
        best_vertex = workspace.best_inverse_mapping[canonical_vertex]
        iszero(packed.root_target_mask & _packed_directed_vertex_bit(best_vertex)) &&
            continue
        candidate_vertex = workspace.inverse_mapping[canonical_vertex]
        _packed_directed_orbit_union!(packed, best_vertex, candidate_vertex)
    end
    packed.root_automorphisms += 1
    return nothing
end

function _record_packed_directed_candidate!(
    packed::PackedDirectedCanonicalizationWorkspace,
    graph::DirectedGCGraph,
    multiplicity::Int,
)::Nothing
    workspace = packed.workspace
    n = graph.num_vertices
    if !workspace.has_best
        iszero(n) ||
            copyto!(workspace.best_inverse_mapping, 1, workspace.inverse_mapping, 1, n)
        workspace.automorphism_order = multiplicity
        workspace.has_best = true
        if packed.root_orbit_active
            packed.root_best_vertex = packed.root_current_vertex
            packed.root_branch_order = multiplicity
        end
        return nothing
    end

    comparison = _compare_directed_inverse_mappings(
        graph, workspace.inverse_mapping, workspace.best_inverse_mapping
    )
    if comparison < 0
        iszero(n) ||
            copyto!(workspace.best_inverse_mapping, 1, workspace.inverse_mapping, 1, n)
        workspace.automorphism_order = multiplicity
        if packed.root_orbit_active
            packed.root_best_vertex = packed.root_current_vertex
            packed.root_branch_order = multiplicity
        end
    elseif iszero(comparison)
        workspace.automorphism_order = Base.Checked.checked_add(
            workspace.automorphism_order, multiplicity
        )
        if packed.root_orbit_active
            packed.root_branch_order = Base.Checked.checked_add(
                packed.root_branch_order, multiplicity
            )
            _packed_directed_record_automorphism!(packed, n)
        end
    end
    return nothing
end

function _record_packed_directed_leaf!(
    packed::PackedDirectedCanonicalizationWorkspace,
    graph::DirectedGCGraph,
    depth::Int,
    multiplicity::Int,
)::Nothing
    workspace = packed.workspace
    n = graph.num_vertices
    @inbounds for vertex in 1:n
        canonical_vertex = workspace.color_stack[vertex, depth]
        workspace.inverse_mapping[canonical_vertex] = vertex
    end
    workspace.search_leaves += 1
    _record_packed_directed_candidate!(packed, graph, multiplicity)
    return nothing
end

function _packed_directed_seed_chosen_root_twins!(
    packed::PackedDirectedCanonicalizationWorkspace,
    graph::DirectedGCGraph,
    chosen_vertex::Int,
    target_mask::UInt64,
)::Nothing
    members = target_mask
    @inbounds while !iszero(members)
        candidate = trailing_zeros(members) + 1
        members &= members - UInt64(1)
        candidate > chosen_vertex || continue
        if _directed_workspace_exact_twins(graph, chosen_vertex, candidate)
            _packed_directed_orbit_union!(packed, chosen_vertex, candidate)
        end
    end
    return nothing
end

function _packed_directed_root_candidate_explored(
    packed::PackedDirectedCanonicalizationWorkspace, chosen_vertex::Int
)::Bool
    chosen_root = _packed_directed_orbit_find(packed, chosen_vertex)
    explored = packed.root_explored_mask
    @inbounds while !iszero(explored)
        earlier = trailing_zeros(explored) + 1
        if _packed_directed_orbit_find(packed, earlier) == chosen_root
            return true
        end
        explored &= explored - UInt64(1)
    end
    return false
end

function _packed_directed_root_orbit_size(
    packed::PackedDirectedCanonicalizationWorkspace, vertex::Int
)::Int
    root = _packed_directed_orbit_find(packed, vertex)
    count = 0
    members = packed.root_target_mask
    @inbounds while !iszero(members)
        candidate = trailing_zeros(members) + 1
        count += _packed_directed_orbit_find(packed, candidate) == root
        members &= members - UInt64(1)
    end
    return count
end

function _search_packed_directed_root_workspace!(
    packed::PackedDirectedCanonicalizationWorkspace,
    graph::DirectedGCGraph,
    target_color::Int,
)::Nothing
    workspace = packed.workspace
    n = graph.num_vertices
    child_depth = 2
    target_mask = UInt64(0)
    @inbounds for vertex in 1:n
        if workspace.color_stack[vertex, 1] == target_color
            target_mask |= _packed_directed_vertex_bit(vertex)
        end
        packed.orbit_parent[vertex] = vertex
    end

    packed.root_target_mask = target_mask
    packed.root_explored_mask = 0
    packed.root_current_vertex = 0
    packed.root_best_vertex = 0
    packed.root_branch_order = 0
    packed.root_best_stabilizer_order = 0
    packed.root_orbit_active = true

    @inbounds for chosen_vertex in 1:n
        iszero(target_mask & _packed_directed_vertex_bit(chosen_vertex)) && continue
        if _packed_directed_root_candidate_explored(packed, chosen_vertex)
            packed.root_orbit_skips += 1
            continue
        end

        _packed_directed_seed_chosen_root_twins!(packed, graph, chosen_vertex, target_mask)
        packed.root_current_vertex = chosen_vertex
        packed.root_branch_order = 0
        packed.root_explored_mask |= _packed_directed_vertex_bit(chosen_vertex)

        for vertex in 1:n
            color = workspace.color_stack[vertex, 1]
            workspace.color_stack[vertex, child_depth] = if color < target_color
                color
            elseif color > target_color
                color + 1
            elseif vertex == chosen_vertex
                target_color
            else
                target_color + 1
            end
        end
        _search_packed_directed_partition_workspace!(packed, graph, child_depth, 1)
        if packed.root_best_vertex == chosen_vertex
            packed.root_best_stabilizer_order = packed.root_branch_order
        end
    end

    packed.root_orbit_active = false
    orbit_size = _packed_directed_root_orbit_size(packed, packed.root_best_vertex)
    workspace.automorphism_order = Base.Checked.checked_mul(
        orbit_size, packed.root_best_stabilizer_order
    )
    return nothing
end

function _search_packed_directed_partition_workspace!(
    packed::PackedDirectedCanonicalizationWorkspace,
    graph::DirectedGCGraph,
    depth::Int,
    multiplicity::Int,
)::Nothing
    workspace = packed.workspace
    workspace.search_nodes += 1
    _packed_directed_workspace_refine!(packed, graph, depth)
    target_color = _directed_workspace_target_color!(workspace, graph, depth)
    if iszero(target_color)
        _record_packed_directed_leaf!(packed, graph, depth, multiplicity)
        return nothing
    end

    if depth == 1
        _search_packed_directed_root_workspace!(packed, graph, target_color)
        return nothing
    end

    n = graph.num_vertices
    child_depth = depth + 1
    @inbounds for chosen_vertex in 1:n
        workspace.color_stack[chosen_vertex, depth] == target_color || continue

        has_earlier_twin = false
        for earlier_vertex in 1:(chosen_vertex - 1)
            workspace.color_stack[earlier_vertex, depth] == target_color || continue
            if _directed_workspace_exact_twins(graph, chosen_vertex, earlier_vertex)
                has_earlier_twin = true
                break
            end
        end
        has_earlier_twin && continue

        twin_class_size = 1
        for later_vertex in (chosen_vertex + 1):n
            workspace.color_stack[later_vertex, depth] == target_color || continue
            if _directed_workspace_exact_twins(graph, chosen_vertex, later_vertex)
                twin_class_size += 1
            end
        end
        child_multiplicity = Base.Checked.checked_mul(multiplicity, twin_class_size)

        for vertex in 1:n
            color = workspace.color_stack[vertex, depth]
            workspace.color_stack[vertex, child_depth] = if color < target_color
                color
            elseif color > target_color
                color + 1
            elseif vertex == chosen_vertex
                target_color
            else
                target_color + 1
            end
        end
        _search_packed_directed_partition_workspace!(
            packed, graph, child_depth, child_multiplicity
        )
    end
    return nothing
end

function _canonicalize_directed_packed_prepared!(
    buffer::DirectedCanonicalizationBuffer,
    packed::PackedDirectedCanonicalizationWorkspace,
    graph::DirectedGCGraph,
    vertex_colors::AbstractVector{<:Integer},
)::DirectedCanonicalizationBuffer
    workspace = packed.workspace
    n = graph.num_vertices
    length(vertex_colors) == n ||
        throw(ArgumentError("vertex_colors must have one entry per vertex."))
    _check_directed_workspace_capacity(buffer, workspace, graph)
    @inbounds for vertex in 1:n
        workspace.colors[vertex] = Int(vertex_colors[vertex])
    end

    _reset_directed_workspace_search!(workspace)
    packed.root_target_mask = 0
    packed.root_explored_mask = 0
    packed.root_current_vertex = 0
    packed.root_best_vertex = 0
    packed.root_branch_order = 0
    packed.root_best_stabilizer_order = 0
    packed.root_orbit_skips = 0
    packed.root_orbit_merges = 0
    packed.root_automorphisms = 0
    packed.root_orbit_active = false
    packed.active_splitter_steps = 0
    packed.active_cell_splits = 0
    _directed_workspace_initialize_colors!(workspace, n)
    _search_packed_directed_partition_workspace!(packed, graph, 1, 1)
    workspace.has_best ||
        error("Internal error: packed directed canonical search produced no candidate.")
    _write_directed_buffer!(
        buffer, graph, workspace.best_inverse_mapping, workspace.automorphism_order
    )
    return buffer
end

"""
    canonicalize_directed_packed!(buffer, workspace, graph, vertex_colors)

Canonicalize with the packed one-word kernel when `graph` is simple and has at most 64 vertices.
Otherwise fall back exactly to `canonicalize_directed!` using the embedded general workspace.
"""
function canonicalize_directed_packed!(
    buffer::DirectedCanonicalizationBuffer,
    packed::PackedDirectedCanonicalizationWorkspace,
    graph::DirectedGCGraph,
    vertex_colors::AbstractVector{<:Integer},
)::DirectedCanonicalizationBuffer
    if _prepare_packed_directed_rows!(packed, graph)
        return _canonicalize_directed_packed_prepared!(buffer, packed, graph, vertex_colors)
    end
    packed.root_target_mask = 0
    packed.root_explored_mask = 0
    packed.root_current_vertex = 0
    packed.root_best_vertex = 0
    packed.root_branch_order = 0
    packed.root_best_stabilizer_order = 0
    packed.root_orbit_skips = 0
    packed.root_orbit_merges = 0
    packed.root_automorphisms = 0
    packed.root_orbit_active = false
    packed.active_splitter_steps = 0
    packed.active_cell_splits = 0
    return canonicalize_directed!(buffer, packed.workspace, graph, vertex_colors)
end

function canonicalize_directed_packed!(
    buffer::DirectedCanonicalizationBuffer,
    packed::PackedDirectedCanonicalizationWorkspace,
    graph::DirectedGCGraphBuffer,
    vertex_colors::AbstractVector{<:Integer},
)::DirectedCanonicalizationBuffer
    n = graph.num_vertices
    length(vertex_colors) >= n ||
        throw(ArgumentError("vertex_colors must cover every active vertex."))
    active_colors = @view vertex_colors[1:n]
    return canonicalize_directed_packed!(
        buffer, packed, _directed_graph_view(graph), active_colors
    )
end

# Equitable refinement of the start-form partition in `packed` with a splitter queue: cells
# whose starts are in `queued` are applied one at a time, lowest start first. A split cell
# queues all its fragments if it was itself queued and all but its first largest fragment
# otherwise, since the partition is already equitable with respect to the whole cell. Every
# choice depends only on the ordered partition, so the result is isomorphism-equivariant.
# `before_step(start)` is called before each splitter is applied and `record` is passed on to
# `_packed_directed_split_step!`.
function _packed_directed_refine_queue!(
    before_step::B,
    record::R,
    packed::PackedDirectedCanonicalizationWorkspace,
    graph::DirectedGCGraph,
    queued::UInt64,
)::Nothing where {B,R}
    n = graph.num_vertices
    # A discrete partition is equitable: the queued splitters cannot split it.
    @inbounds while !iszero(queued) && count_ones(packed.cell_starts) < n
        start = trailing_zeros(queued) + 1
        queued &= queued - UInt64(1)
        before_step(start)
        before = packed.cell_starts
        split = _packed_directed_split_step!(
            record, packed, graph, packed.start_masks[start]
        )
        iszero(split) && continue

        new_starts = packed.cell_starts & ~before
        while !iszero(new_starts)
            first_new = trailing_zeros(new_starts) + 1
            below = before & (_packed_directed_vertex_bit(first_new) - UInt64(1))
            cell_start = 64 - leading_zeros(below)
            above = before & ~(_packed_directed_vertex_bit(first_new) - UInt64(1))
            cell_end = iszero(above) ? n + 1 : trailing_zeros(above) + 1
            below_end = if cell_end > 64
                typemax(UInt64)
            else
                _packed_directed_vertex_bit(cell_end) - UInt64(1)
            end
            span = below_end & ~(_packed_directed_vertex_bit(cell_start) - UInt64(1))
            fragments = packed.cell_starts & span
            new_starts &= ~fragments
            if !iszero(queued & _packed_directed_vertex_bit(cell_start))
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
                queued |= fragments & ~_packed_directed_vertex_bit(largest)
            end
        end
    end
    return nothing
end

# Equitable refinement of the ordered partition in `color_stack[:, depth]` with every cell
# queued, written back as dense ranks. Its cells are those of any equitable refinement
# schedule; their order is this schedule's.
function _packed_directed_refine_root!(
    packed::PackedDirectedCanonicalizationWorkspace, graph::DirectedGCGraph, depth::Int
)::Nothing
    iszero(graph.num_vertices) && return nothing
    _packed_directed_cells_from_stack!(packed, graph, depth)
    initial_starts = packed.cell_starts
    _packed_directed_refine_queue!(
        _ -> nothing, _packed_directed_no_record, packed, graph, initial_starts
    )
    _packed_directed_cells_to_stack!(packed, depth, initial_starts)
    return nothing
end

# `_write_directed_buffer!` for a simple graph whose rows are in `packed`: the canonical image
# is written from the rows, one entry per edge, instead of read from the multiplicity matrix.
function _write_directed_buffer_packed!(
    buffer::DirectedCanonicalizationBuffer,
    packed::PackedDirectedCanonicalizationWorkspace,
    graph::DirectedGCGraph,
    best_inverse_mapping::Vector{Int},
    automorphism_order::Int,
)::Nothing
    n = graph.num_vertices
    iszero(n) || copyto!(buffer.canonical_to_old, 1, best_inverse_mapping, 1, n)
    @inbounds for canonical_vertex in 1:n
        buffer.old_to_canonical[best_inverse_mapping[canonical_vertex]] = canonical_vertex
    end
    multiplicities = buffer.canonical_multiplicities
    if !isempty(multiplicities)
        @inbounds for slot in 1:(n * n)
            multiplicities[slot] = 0
        end
        @inbounds for canonical_source in 1:n
            offset = (canonical_source - 1) * n
            row = packed.out_rows[best_inverse_mapping[canonical_source]]
            while !iszero(row)
                multiplicities[offset + buffer.old_to_canonical[trailing_zeros(row) + 1]] =
                    1
                row &= row - UInt64(1)
            end
        end
    end
    buffer.automorphism_order = automorphism_order
    buffer.num_vertices = n
    return nothing
end

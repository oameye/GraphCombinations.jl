# --- Splitter-queue refinement for the general directed kernel ---

"""
Scratch for `_canonicalize_directed_queue!` on graphs with at most `capacity` vertices: sparse
weighted rows, the ordered partition as positions and cells, splitter keys and the queue.
"""
struct DirectedQueueRefinementScratch
    out_offsets::Vector{Int}
    out_targets::Vector{Int}
    out_weights::Vector{Int}
    in_offsets::Vector{Int}
    in_sources::Vector{Int}
    in_weights::Vector{Int}
    # `lab[position]` is a vertex; the cell starting at `start` ends at `cell_end[start]`.
    lab::Vector{Int}
    vertex_start::Vector{Int}
    cell_end::Vector{Int}
    # Bit `start` is set when the cell starting at `start` is queued.
    queued::Vector{UInt64}
    cursor::Vector{Int}
    splitter::Vector{Int}
    out_keys::Vector{Int}
    in_keys::Vector{Int}
    touched::Vector{Int}
    touched_cells::Vector{Int}
    cell_touched::Vector{Bool}
    sort_scratch::Vector{Int}
    # The in-rows equal the out-rows: in-keys then equal out-keys and are not accumulated.
    symmetric::Base.RefValue{Bool}
end

function DirectedQueueRefinementScratch(capacity::Integer)
    n = Int(capacity)
    n >= 0 || throw(ArgumentError("capacity must be non-negative."))
    return DirectedQueueRefinementScratch(
        zeros(Int, n + 1),
        zeros(Int, n * n),
        zeros(Int, n * n),
        zeros(Int, n + 1),
        zeros(Int, n * n),
        zeros(Int, n * n),
        zeros(Int, n),
        zeros(Int, n),
        zeros(Int, n),
        zeros(UInt64, cld(n, 64)),
        zeros(Int, n),
        zeros(Int, n),
        zeros(Int, n),
        zeros(Int, n),
        zeros(Int, n),
        zeros(Int, n),
        zeros(Bool, n),
        zeros(Int, n),
        Ref(false),
    )
end

# Sparse weighted out- and in-rows of `graph`: one branch-free scan of the multiplicity matrix
# for the out-rows, then the in-rows by counting.
function _directed_queue_prepare!(
    scratch::DirectedQueueRefinementScratch, graph::DirectedGCGraph
)::Nothing
    n = graph.num_vertices
    multiplicities = graph.multiplicities
    @inbounds for vertex in 1:(n + 1)
        scratch.in_offsets[vertex] = 0
    end
    count = 0
    @inbounds for source in 1:n
        scratch.out_offsets[source] = count + 1
        offset = (source - 1) * n
        # A vectorized pass marks the nonzero targets of each block of 64; the set bits are
        # then visited in order.
        for block in 0:64:(n - 1)
            mask = UInt64(0)
            @simd for k in 1:min(64, n - block)
                mask |= UInt64(!iszero(multiplicities[offset + block + k])) << (k - 1)
            end
            while !iszero(mask)
                target = block + trailing_zeros(mask) + 1
                count += 1
                scratch.out_targets[count] = target
                scratch.out_weights[count] = multiplicities[offset + target]
                scratch.in_offsets[target + 1] += 1
                mask &= mask - UInt64(1)
            end
        end
    end
    @inbounds scratch.out_offsets[n + 1] = count + 1
    @inbounds scratch.in_offsets[1] = 1
    @inbounds for vertex in 1:n
        scratch.in_offsets[vertex + 1] += scratch.in_offsets[vertex]
        scratch.cursor[vertex] = scratch.in_offsets[vertex]
    end
    @inbounds for source in 1:n
        for edge in scratch.out_offsets[source]:(scratch.out_offsets[source + 1] - 1)
            target = scratch.out_targets[edge]
            slot = scratch.cursor[target]
            scratch.in_sources[slot] = source
            scratch.in_weights[slot] = scratch.out_weights[edge]
            scratch.cursor[target] = slot + 1
        end
    end
    # Both row sets are sorted, so they are equal exactly when the matrix is symmetric.
    symmetric = true
    @inbounds for index in 1:(n + 1)
        symmetric &= scratch.out_offsets[index] == scratch.in_offsets[index]
    end
    @inbounds for edge in 1:count
        symmetric &=
            scratch.out_targets[edge] == scratch.in_sources[edge] &&
            scratch.out_weights[edge] == scratch.in_weights[edge]
    end
    scratch.symmetric[] = symmetric
    return nothing
end

# `_write_directed_buffer!` from the sparse out-rows: the canonical image is cleared and its
# edges are scattered.
function _directed_queue_write_buffer!(
    buffer::DirectedCanonicalizationBuffer,
    scratch::DirectedQueueRefinementScratch,
    n::Int,
    best_inverse_mapping::Vector{Int},
    automorphism_order::Int,
)::Nothing
    iszero(n) || copyto!(buffer.canonical_to_old, 1, best_inverse_mapping, 1, n)
    @inbounds for canonical_vertex in 1:n
        buffer.old_to_canonical[best_inverse_mapping[canonical_vertex]] = canonical_vertex
    end
    multiplicities = buffer.canonical_multiplicities
    if !isempty(multiplicities)
        fill!(view(multiplicities, 1:(n * n)), 0)
        @inbounds for source in 1:n
            offset = (buffer.old_to_canonical[source] - 1) * n
            for edge in scratch.out_offsets[source]:(scratch.out_offsets[source + 1] - 1)
                canonical_target = buffer.old_to_canonical[scratch.out_targets[edge]]
                multiplicities[offset + canonical_target] = scratch.out_weights[edge]
            end
        end
    end
    buffer.automorphism_order = automorphism_order
    buffer.num_vertices = n
    return nothing
end

@inline function _directed_queue_key_less(
    scratch::DirectedQueueRefinementScratch, left::Int, right::Int
)::Bool
    @inbounds begin
        left_out = scratch.out_keys[left]
        right_out = scratch.out_keys[right]
        left_out == right_out || return left_out < right_out
        return scratch.in_keys[left] < scratch.in_keys[right]
    end
end

@inline function _directed_queue_key_equal(
    scratch::DirectedQueueRefinementScratch, left::Int, right::Int
)::Bool
    @inbounds return scratch.out_keys[left] == scratch.out_keys[right] &&
                     scratch.in_keys[left] == scratch.in_keys[right]
end

@inline function _directed_queue_is_queued(
    scratch::DirectedQueueRefinementScratch, start::Int
)::Bool
    @inbounds return !iszero(
        scratch.queued[((start - 1) >> 6) + 1] & (UInt64(1) << ((start - 1) & 63))
    )
end

@inline function _directed_queue_set_queued!(
    scratch::DirectedQueueRefinementScratch, start::Int, value::Bool
)::Nothing
    word = ((start - 1) >> 6) + 1
    bit = UInt64(1) << ((start - 1) & 63)
    @inbounds scratch.queued[word] =
        value ? scratch.queued[word] | bit : scratch.queued[word] & ~bit
    return nothing
end

# The lowest queued start, or 0.
@inline function _directed_queue_first(scratch::DirectedQueueRefinementScratch, n::Int)::Int
    @inbounds for word in 1:cld(n, 64)
        bits = scratch.queued[word]
        iszero(bits) || return ((word - 1) << 6) + trailing_zeros(bits) + 1
    end
    return 0
end

# Sorts `lab[start:stop]` by key: insertion sort for up to 32 members, else sorted runs of 16
# merged bottom-up through `sort_scratch`.
function _directed_queue_sort_cell!(
    scratch::DirectedQueueRefinementScratch, start::Int, stop::Int
)::Nothing
    lab = scratch.lab
    run = stop - start < 32 ? 32 : 16
    @inbounds for run_start in start:run:stop
        for position in (run_start + 1):min(stop, run_start + run - 1)
            vertex = lab[position]
            previous = position - 1
            while previous >= run_start &&
                  _directed_queue_key_less(scratch, vertex, lab[previous])
                lab[previous + 1] = lab[previous]
                previous -= 1
            end
            lab[previous + 1] = vertex
        end
    end
    buffer = scratch.sort_scratch
    width = run
    @inbounds while width <= stop - start
        left = start
        while left + width <= stop
            middle = left + width - 1
            right_end = min(left + 2 * width - 1, stop)
            for index in left:right_end
                buffer[index] = lab[index]
            end
            i = left
            j = middle + 1
            out = left
            while i <= middle && j <= right_end
                if _directed_queue_key_less(scratch, buffer[j], buffer[i])
                    lab[out] = buffer[j]
                    j += 1
                else
                    lab[out] = buffer[i]
                    i += 1
                end
                out += 1
            end
            while i <= middle
                lab[out] = buffer[i]
                i += 1
                out += 1
            end
            while j <= right_end
                lab[out] = buffer[j]
                j += 1
                out += 1
            end
            left += 2 * width
        end
        width *= 2
    end
    return nothing
end

# Splits every cell that the splitter cell starting at `splitter_start` distinguishes. A
# member's key is its total edge multiplicity to the splitter, then from it; a split cell
# becomes its key classes in ascending key order. A split cell that was queued queues all its
# fragments, any other all but its first largest. Returns the change in the number of cells.
function _directed_queue_split!(
    scratch::DirectedQueueRefinementScratch, splitter_start::Int
)::Int
    splitter_end = @inbounds scratch.cell_end[splitter_start]
    splitter_size = splitter_end - splitter_start + 1
    @inbounds for index in 1:splitter_size
        scratch.splitter[index] = scratch.lab[splitter_start + index - 1]
    end
    touched_count = 0
    symmetric = scratch.symmetric[]
    @inbounds for index in 1:splitter_size
        member = scratch.splitter[index]
        if !symmetric
            for edge in scratch.out_offsets[member]:(scratch.out_offsets[member + 1] - 1)
                target = scratch.out_targets[edge]
                if iszero(scratch.out_keys[target]) && iszero(scratch.in_keys[target])
                    touched_count += 1
                    scratch.touched[touched_count] = target
                end
                scratch.in_keys[target] += scratch.out_weights[edge]
            end
        end
        for edge in scratch.in_offsets[member]:(scratch.in_offsets[member + 1] - 1)
            source = scratch.in_sources[edge]
            if iszero(scratch.out_keys[source]) && iszero(scratch.in_keys[source])
                touched_count += 1
                scratch.touched[touched_count] = source
            end
            scratch.out_keys[source] += scratch.in_weights[edge]
        end
    end

    cell_count = 0
    @inbounds for index in 1:touched_count
        start = scratch.vertex_start[scratch.touched[index]]
        scratch.cell_touched[start] && continue
        scratch.cell_touched[start] = true
        cell_count += 1
        scratch.touched_cells[cell_count] = start
    end

    new_cells = 0
    @inbounds for cell_index in 1:cell_count
        start = scratch.touched_cells[cell_index]
        scratch.cell_touched[start] = false
        stop = scratch.cell_end[start]
        start == stop && continue
        first_vertex = scratch.lab[start]
        uniform = true
        for position in (start + 1):stop
            uniform &= _directed_queue_key_equal(
                scratch, first_vertex, scratch.lab[position]
            )
        end
        uniform && continue

        # Untouched members have the smallest key, zero: they go first, and only the touched
        # members are sorted. The order within a key class is irrelevant.
        touched_start = start
        for position in start:stop
            vertex = scratch.lab[position]
            if iszero(scratch.out_keys[vertex]) && iszero(scratch.in_keys[vertex])
                scratch.lab[position] = scratch.lab[touched_start]
                scratch.lab[touched_start] = vertex
                touched_start += 1
            end
        end
        _directed_queue_sort_cell!(scratch, touched_start, stop)

        was_queued = _directed_queue_is_queued(scratch, start)
        largest_start = start
        largest_size = 0
        fragment_start = start
        for position in start:stop
            vertex = scratch.lab[position]
            if position > start &&
                !_directed_queue_key_equal(scratch, scratch.lab[position - 1], vertex)
                fragment_start = position
                new_cells += 1
            end
            scratch.vertex_start[vertex] = fragment_start
            if position == stop ||
                !_directed_queue_key_equal(scratch, vertex, scratch.lab[position + 1])
                scratch.cell_end[fragment_start] = position
                size = position - fragment_start + 1
                _directed_queue_set_queued!(scratch, fragment_start, true)
                if size > largest_size
                    largest_start = fragment_start
                    largest_size = size
                end
            end
        end
        was_queued || _directed_queue_set_queued!(scratch, largest_start, false)
    end

    @inbounds for index in 1:touched_count
        vertex = scratch.touched[index]
        scratch.out_keys[vertex] = 0
        scratch.in_keys[vertex] = 0
    end
    return new_cells
end

# Refines the dense ordered partition in `workspace.color_stack[:, depth]` to an equitable
# one with a splitter queue, lowest start first. With `singleton_color == 0` every cell is
# queued; otherwise the partition must be the individualization of an equitable partition
# and only that singleton cell is queued.
function _directed_queue_refine!(
    workspace::DirectedCanonicalizationWorkspace,
    scratch::DirectedQueueRefinementScratch,
    n::Int,
    depth::Int,
    singleton_color::Int,
)::Nothing
    iszero(n) && return nothing
    color_stack = workspace.color_stack
    counts = workspace.cell_counts
    @inbounds for color in 1:n
        counts[color] = 0
    end
    num_colors = 0
    @inbounds for vertex in 1:n
        color = color_stack[vertex, depth]
        counts[color] += 1
        num_colors = max(num_colors, color)
    end
    # `splitter` holds each color's cell start, `cursor` the next free position of the cell.
    position = 1
    @inbounds for color in 1:num_colors
        scratch.splitter[color] = position
        scratch.cursor[color] = position
        scratch.cell_end[position] = position + counts[color] - 1
        position += counts[color]
    end
    @inbounds for word in 1:cld(n, 64)
        scratch.queued[word] = UInt64(0)
    end
    @inbounds for color in 1:num_colors
        (iszero(singleton_color) || color == singleton_color) &&
            _directed_queue_set_queued!(scratch, scratch.splitter[color], true)
    end
    @inbounds for vertex in 1:n
        color = color_stack[vertex, depth]
        scratch.vertex_start[vertex] = scratch.splitter[color]
        scratch.lab[scratch.cursor[color]] = vertex
        scratch.cursor[color] += 1
    end

    cells = num_colors
    @inbounds while cells < n
        start = _directed_queue_first(scratch, n)
        iszero(start) && break
        _directed_queue_set_queued!(scratch, start, false)
        cells += _directed_queue_split!(scratch, start)
    end

    rank = 0
    @inbounds for position in 1:n
        vertex = scratch.lab[position]
        scratch.vertex_start[vertex] == position && (rank += 1)
        color_stack[vertex, depth] = rank
    end
    workspace.refinement_rounds += 1
    return nothing
end

struct _DirectedQueueRefine
    scratch::DirectedQueueRefinementScratch
end

@inline function (refine::_DirectedQueueRefine)(
    workspace::DirectedCanonicalizationWorkspace,
    graph::DirectedGCGraph,
    depth::Int,
    singleton_color::Int,
)::Nothing
    _directed_queue_refine!(
        workspace, refine.scratch, graph.num_vertices, depth, singleton_color
    )
    return nothing
end

# Equal images mean that the map from the current leaf to `reference` is an automorphism,
# which the sparse rows test in O(edges); only unequal leaves need the dense comparison.
function _directed_leaf_compare(
    refine::_DirectedQueueRefine,
    workspace::DirectedCanonicalizationWorkspace,
    graph::DirectedGCGraph,
    depth::Int,
    reference::Vector{Int},
)::Int
    scratch = refine.scratch
    n = graph.num_vertices
    color_stack = workspace.color_stack
    multiplicities = graph.multiplicities
    @inbounds for source in 1:n
        offset = (reference[color_stack[source, depth]] - 1) * n
        for edge in scratch.out_offsets[source]:(scratch.out_offsets[source + 1] - 1)
            image = reference[color_stack[scratch.out_targets[edge], depth]]
            multiplicities[offset + image] == scratch.out_weights[edge] ||
                return _compare_directed_inverse_mappings(
                    graph, workspace.inverse_mapping, reference
                )
        end
    end
    return 0
end

"""
Exact canonicalization of any directed multigraph with the general search, refined by a
splitter queue instead of waves. Its canonical images follow their own convention, not that of
`canonicalize_directed!`; witnesses and automorphism orders are exact.
"""
function _canonicalize_directed_queue!(
    buffer::DirectedCanonicalizationBuffer,
    workspace::DirectedCanonicalizationWorkspace,
    scratch::DirectedQueueRefinementScratch,
    graph::DirectedGCGraph,
    vertex_colors::AbstractVector{<:Integer},
)::DirectedCanonicalizationBuffer
    n = graph.num_vertices
    length(vertex_colors) == n ||
        throw(ArgumentError("vertex_colors must have one entry per vertex."))
    _check_directed_workspace_capacity(buffer, workspace, graph)
    length(scratch.lab) >= n ||
        throw(DimensionMismatch("directed queue refinement scratch capacity is too small"))
    @inbounds for vertex in 1:n
        workspace.colors[vertex] = Int(vertex_colors[vertex])
    end
    _start_directed_workspace_search!(workspace, n)
    _directed_workspace_initialize_colors!(workspace, n)
    _directed_queue_prepare!(scratch, graph)
    _search_directed_partition_workspace!(
        _DirectedQueueRefine(scratch), workspace, graph, 1, true, 0
    )
    workspace.has_best ||
        error("Internal error: directed canonical search produced no candidate.")
    _directed_queue_write_buffer!(
        buffer, scratch, n, workspace.best_inverse_mapping, workspace.automorphism_order
    )
    return buffer
end

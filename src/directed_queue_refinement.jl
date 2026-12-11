# --- Splitter-queue refinement for the general directed kernel ---

"""
Sparse weighted rows of a directed multigraph with at most `capacity` vertices and `edge_capacity`
distinct edges: each out-row sorted by target and each in-row sorted by source, with the
multiplicity of every edge.
"""
mutable struct DirectedSparseRows
    num_vertices::Int
    out_offsets::Vector{Int}
    out_targets::Vector{Int}
    out_weights::Vector{Int}
    in_offsets::Vector{Int}
    in_sources::Vector{Int}
    in_weights::Vector{Int}
    # The in-rows equal the out-rows: in-keys then equal out-keys and are not accumulated.
    symmetric::Bool
    # Every vertex has at most `num_vertices / 16` edges in and out: splits then handle only
    # the touched members of a cell.
    low_degree::Bool
    # On a simple graph, `words` words per vertex hold its out- and in-neighbors as bits, and
    # `edges_per_vertex` is the average number of edges into a vertex, rounded up.
    bits::Bool
    words::Int
    edges_per_vertex::Int
    # A refinement key is `out_count * key_scale + in_count`: `key_scale` exceeds every in-count,
    # so keys order as the pairs (out_count, in_count).
    key_scale::Int
    out_bits::Vector{UInt64}
    in_bits::Vector{UInt64}
end

function DirectedSparseRows(capacity::Integer, edge_capacity::Integer)
    n = Int(capacity)
    m = Int(edge_capacity)
    return DirectedSparseRows(
        0,
        ones(Int, n + 1),
        zeros(Int, m),
        zeros(Int, m),
        ones(Int, n + 1),
        zeros(Int, m),
        zeros(Int, m),
        true,
        true,
        false,
        0,
        0,
        1,
        zeros(UInt64, n * cld(n, 64)),
        zeros(UInt64, n * cld(n, 64)),
    )
end

"""
Scratch for `_canonicalize_directed_queue!` on graphs with at most `capacity` vertices: sparse
rows for dense input, the ordered partition as positions and cells, splitter keys and the
queue.
"""
struct DirectedQueueRefinementScratch
    rows::DirectedSparseRows
    # `lab[position]` is a vertex; the cell starting at `start` ends at `cell_end[start]`.
    lab::Vector{Int}
    # The refined `lab` of each depth, `length(lab)` entries per depth.
    lab_stack::Vector{Int}
    position::Vector{Int}
    vertex_start::Vector{Int}
    cell_end::Vector{Int}
    # Bit `start` is set when the cell starting at `start` is queued, and in `queued_singletons`
    # too when that cell is a singleton.
    queued::Vector{UInt64}
    queued_singletons::Vector{UInt64}
    cursor::Vector{Int}
    splitter::Vector{Int}
    keys::Vector{Int}
    touched::Vector{Int}
    touched_cells::Vector{Int}
    # Touched members of a cell, by its start.
    cell_touched::Vector{Int}
    cell_marked::Vector{Bool}
    sort_scratch::Vector{Int}
    splitter_bits::Vector{UInt64}
    # Rows of two leaves' images, zero between uses, and the positions of a reference leaf.
    row_current::Vector{Int}
    row_reference::Vector{Int}
    reference_position::Vector{Int}
    # The target cell of the last refined partition, as `_directed_workspace_target_color!`.
    target::Base.RefValue{Int}
    # The node code of the last refined partition: its cell sizes in order, hashed.
    code::Base.RefValue{Int}
end

function DirectedQueueRefinementScratch(capacity::Integer)
    n = Int(capacity)
    n >= 0 || throw(ArgumentError("capacity must be non-negative."))
    # The rows serve only dense input; their edge storage grows when that first needs it.
    return DirectedQueueRefinementScratch(
        DirectedSparseRows(n, 0),
        zeros(Int, n),
        zeros(Int, n * (n + 1)),
        zeros(Int, n),
        zeros(Int, n),
        zeros(Int, n),
        zeros(UInt64, cld(n, 64)),
        zeros(UInt64, cld(n, 64)),
        zeros(Int, n),
        zeros(Int, n),
        zeros(Int, n),
        zeros(Int, n),
        zeros(Int, n),
        zeros(Int, n),
        zeros(Bool, n),
        zeros(Int, n),
        zeros(UInt64, cld(n, 64)),
        zeros(Int, n),
        zeros(Int, n),
        zeros(Int, n),
        Ref(0),
        Ref(0),
    )
end

# Sparse rows of `graph`: the out-rows from a scan of the multiplicity matrix, then the in-rows.
function _directed_queue_prepare!(
    rows::DirectedSparseRows, cursor::Vector{Int}, graph::DirectedGCGraph
)::Nothing
    n = graph.num_vertices
    multiplicities = graph.multiplicities
    if length(rows.out_targets) < n * n
        for edges in (rows.out_targets, rows.out_weights, rows.in_sources, rows.in_weights)
            resize!(edges, n * n)
        end
    end
    rows.num_vertices = n
    @inbounds for vertex in 1:(n + 1)
        rows.in_offsets[vertex] = 0
    end
    count = 0
    words = cld(n, 64)
    @inbounds for source in 1:n
        rows.out_offsets[source] = count + 1
        offset = (source - 1) * n
        # A vectorized pass marks the nonzero targets of each block of 64; the set bits are
        # then visited in order.
        for block in 0:64:(n - 1)
            mask = UInt64(0)
            @simd for k in 1:min(64, n - block)
                mask |= UInt64(!iszero(multiplicities[offset + block + k])) << (k - 1)
            end
            # The mask is also the block's word of out-neighbor bits.
            rows.out_bits[(source - 1) * words + (block >> 6) + 1] = mask
            while !iszero(mask)
                target = block + trailing_zeros(mask) + 1
                count += 1
                rows.out_targets[count] = target
                rows.out_weights[count] = multiplicities[offset + target]
                rows.in_offsets[target + 1] += 1
                mask &= mask - UInt64(1)
            end
        end
    end
    @inbounds rows.out_offsets[n + 1] = count + 1
    # A symmetric matrix has its out-rows as in-rows: one lookup per edge decides it.
    symmetric = true
    @inbounds for source in 1:n
        for edge in rows.out_offsets[source]:(rows.out_offsets[source + 1] - 1)
            target = rows.out_targets[edge]
            if multiplicities[(target - 1) * n + source] != rows.out_weights[edge]
                symmetric = false
                break
            end
        end
        symmetric || break
    end
    _directed_rows_complete!(rows, cursor, true, symmetric)
    return nothing
end

# The in-rows and the symmetry flag of `rows`, whose out-rows are set and whose
# `in_offsets[target + 1]` hold the in-degrees.
function _directed_rows_complete!(
    rows::DirectedSparseRows,
    cursor::Vector{Int},
    out_bits_ready::Bool,
    known_symmetric::Bool,
)::Nothing
    n = rows.num_vertices
    count = rows.out_offsets[n + 1] - 1
    # Neighbor bits pay off only when a vertex has more edges than words.
    words = cld(n, 64)
    rows.words = words
    rows.edges_per_vertex = iszero(n) ? 0 : cld(count, n)
    want_bits = rows.edges_per_vertex > words
    simple = true
    if known_symmetric
        # The in-rows are the out-rows.
        copyto!(rows.in_offsets, 1, rows.out_offsets, 1, n + 1)
        copyto!(rows.in_sources, 1, rows.out_targets, 1, count)
        copyto!(rows.in_weights, 1, rows.out_weights, 1, count)
        @inbounds for edge in 1:count
            simple &= rows.out_weights[edge] == 1
        end
        rows.symmetric = true
    else
        want_bits && fill!(view(rows.in_bits, 1:(n * words)), UInt64(0))
        @inbounds rows.in_offsets[1] = 1
        @inbounds for vertex in 1:n
            rows.in_offsets[vertex + 1] += rows.in_offsets[vertex]
            cursor[vertex] = rows.in_offsets[vertex]
        end
        @inbounds for source in 1:n
            for edge in rows.out_offsets[source]:(rows.out_offsets[source + 1] - 1)
                target = rows.out_targets[edge]
                slot = cursor[target]
                weight = rows.out_weights[edge]
                rows.in_sources[slot] = source
                rows.in_weights[slot] = weight
                cursor[target] = slot + 1
                simple &= weight == 1
                want_bits && (
                    rows.in_bits[(target - 1) * words + ((source - 1) >> 6) + 1] |=
                        UInt64(1) << ((source - 1) & 63)
                )
            end
        end
        # Both row sets are sorted, so they are equal exactly when the matrix is symmetric.
        symmetric = true
        @inbounds for index in 1:(n + 1)
            symmetric &= rows.out_offsets[index] == rows.in_offsets[index]
        end
        @inbounds for edge in 1:count
            symmetric &=
                rows.out_targets[edge] == rows.in_sources[edge] &&
                rows.out_weights[edge] == rows.in_weights[edge]
        end
        rows.symmetric = symmetric
    end
    max_degree = 0
    max_out_weight = 0
    max_in_weight = 0
    @inbounds for vertex in 1:n
        degree =
            rows.out_offsets[vertex + 1] - rows.out_offsets[vertex] +
            rows.in_offsets[vertex + 1] - rows.in_offsets[vertex]
        max_degree = max(max_degree, degree)
        if simple
            # Every weight is one: weighted degrees are degrees.
            out_weight = rows.out_offsets[vertex + 1] - rows.out_offsets[vertex]
            in_weight = rows.in_offsets[vertex + 1] - rows.in_offsets[vertex]
        else
            out_weight = 0
            for edge in rows.out_offsets[vertex]:(rows.out_offsets[vertex + 1] - 1)
                out_weight = Base.checked_add(out_weight, rows.out_weights[edge])
            end
            in_weight = 0
            for edge in rows.in_offsets[vertex]:(rows.in_offsets[vertex + 1] - 1)
                in_weight = Base.checked_add(in_weight, rows.in_weights[edge])
            end
        end
        max_out_weight = max(max_out_weight, out_weight)
        max_in_weight = max(max_in_weight, in_weight)
    end
    # Symmetric graphs accumulate only out-counts.
    rows.key_scale = rows.symmetric ? 1 : max_in_weight + 1
    Base.checked_add(Base.checked_mul(max_out_weight, rows.key_scale), max_in_weight)
    rows.low_degree = 16 * max_degree <= n
    rows.bits = want_bits && simple
    if rows.bits && !out_bits_ready
        fill!(view(rows.out_bits, 1:(n * words)), UInt64(0))
        @inbounds for source in 1:n
            for edge in rows.out_offsets[source]:(rows.out_offsets[source + 1] - 1)
                target = rows.out_targets[edge]
                rows.out_bits[(source - 1) * words + ((target - 1) >> 6) + 1] |=
                    UInt64(1) << ((target - 1) & 63)
            end
        end
    end
    rows.bits && known_symmetric && copyto!(rows.in_bits, 1, rows.out_bits, 1, n * words)
    return nothing
end

# `_write_directed_buffer!` from the sparse out-rows: the canonical image is cleared and its
# edges are scattered.
function _directed_queue_write_buffer!(
    buffer::DirectedCanonicalizationBuffer,
    rows::DirectedSparseRows,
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
            for edge in rows.out_offsets[source]:(rows.out_offsets[source + 1] - 1)
                canonical_target = buffer.old_to_canonical[rows.out_targets[edge]]
                multiplicities[offset + canonical_target] = rows.out_weights[edge]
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
    @inbounds return scratch.keys[left] < scratch.keys[right]
end

@inline function _directed_queue_key_equal(
    scratch::DirectedQueueRefinementScratch, left::Int, right::Int
)::Bool
    @inbounds return scratch.keys[left] == scratch.keys[right]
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
    @inbounds if value
        scratch.queued[word] |= bit
        scratch.cell_end[start] == start && (scratch.queued_singletons[word] |= bit)
    else
        scratch.queued[word] &= ~bit
        scratch.queued_singletons[word] &= ~bit
    end
    return nothing
end

# The lowest queued start, or 0.
# The first queued singleton, as nauty prefers singleton splitters, else the first queued cell.
@inline function _directed_queue_first(scratch::DirectedQueueRefinementScratch, n::Int)::Int
    @inbounds for word in 1:cld(n, 64)
        bits = scratch.queued_singletons[word]
        iszero(bits) || return ((word - 1) << 6) + trailing_zeros(bits) + 1
    end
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

# Adds every splitter member's edges to the keys of its neighbors and lists the touched
# vertices; returns their number.
@inline function _directed_queue_accumulate!(
    scratch::DirectedQueueRefinementScratch, rows::DirectedSparseRows, splitter_start::Int
)::Int
    splitter_end = @inbounds scratch.cell_end[splitter_start]
    splitter_size = splitter_end - splitter_start + 1
    @inbounds for index in 1:splitter_size
        scratch.splitter[index] = scratch.lab[splitter_start + index - 1]
    end
    touched_count = 0
    symmetric = rows.symmetric
    scale = rows.key_scale
    n = rows.num_vertices
    words = rows.words
    if rows.bits && splitter_size * rows.edges_per_vertex > n * words
        # A large splitter: each vertex outside the singleton cells counts its neighbors in
        # the splitter by bits. The keys are those of the edge loop below.
        splitter_bits = scratch.splitter_bits
        @inbounds for word in 1:words
            splitter_bits[word] = UInt64(0)
        end
        @inbounds for index in 1:splitter_size
            member = scratch.splitter[index]
            splitter_bits[((member - 1) >> 6) + 1] |= UInt64(1) << ((member - 1) & 63)
        end
        @inbounds for vertex in 1:n
            start = scratch.vertex_start[vertex]
            scratch.cell_end[start] == start && continue
            offset = (vertex - 1) * words
            out_key = 0
            for word in 1:words
                out_key += count_ones(rows.out_bits[offset + word] & splitter_bits[word])
            end
            in_key = 0
            if !symmetric
                for word in 1:words
                    in_key += count_ones(rows.in_bits[offset + word] & splitter_bits[word])
                end
            end
            iszero(out_key) && iszero(in_key) && continue
            touched_count += 1
            scratch.touched[touched_count] = vertex
            scratch.keys[vertex] = out_key * scale + in_key
        end
        return touched_count
    end
    # Members of singleton cells cannot split and are skipped.
    @inbounds for index in 1:splitter_size
        member = scratch.splitter[index]
        if !symmetric
            for edge in rows.out_offsets[member]:(rows.out_offsets[member + 1] - 1)
                target = rows.out_targets[edge]
                start = scratch.vertex_start[target]
                scratch.cell_end[start] == start && continue
                if iszero(scratch.keys[target])
                    touched_count += 1
                    scratch.touched[touched_count] = target
                end
                scratch.keys[target] += rows.out_weights[edge]
            end
        end
        for edge in rows.in_offsets[member]:(rows.in_offsets[member + 1] - 1)
            source = rows.in_sources[edge]
            start = scratch.vertex_start[source]
            scratch.cell_end[start] == start && continue
            if iszero(scratch.keys[source])
                touched_count += 1
                scratch.touched[touched_count] = source
            end
            scratch.keys[source] += rows.in_weights[edge] * scale
        end
    end
    return touched_count
end

# The split of the touched cells on a graph of low degree.
function _directed_queue_split_touched!(
    scratch::DirectedQueueRefinementScratch, touched_count::Int
)::Int
    new_cells = 0
    # The touched members of each cell are gathered at its back, so a split sorts only them:
    # the untouched members keep the smallest key, zero, and stay one fragment in front. A
    # cell with few touched members gets them by swaps, any other by one partitioning scan.
    cell_count = 0
    @inbounds for index in 1:touched_count
        start = scratch.vertex_start[scratch.touched[index]]
        if iszero(scratch.cell_touched[start])
            cell_count += 1
            scratch.touched_cells[cell_count] = start
            scratch.cursor[start] = scratch.cell_end[start]
        end
        scratch.cell_touched[start] += 1
    end
    @inbounds for index in 1:touched_count
        vertex = scratch.touched[index]
        start = scratch.vertex_start[vertex]
        2 * scratch.cell_touched[start] < scratch.cell_end[start] - start + 1 || continue
        back = scratch.cursor[start]
        from = scratch.position[vertex]
        other = scratch.lab[back]
        scratch.lab[from] = other
        scratch.position[other] = from
        scratch.lab[back] = vertex
        scratch.position[vertex] = back
        scratch.cursor[start] = back - 1
    end

    @inbounds for cell_index in 1:cell_count
        start = scratch.touched_cells[cell_index]
        touched = scratch.cell_touched[start]
        scratch.cell_touched[start] = 0
        stop = scratch.cell_end[start]
        start == stop && continue
        touched_start = stop - touched + 1
        if touched_start == start
            # A fully touched cell with one key class is not split.
            first_vertex = scratch.lab[start]
            uniform = true
            for position in (start + 1):stop
                uniform &= _directed_queue_key_equal(
                    scratch, first_vertex, scratch.lab[position]
                )
            end
            uniform && continue
        end
        if 2 * touched >= stop - start + 1
            front = start
            for position in start:stop
                vertex = scratch.lab[position]
                if iszero(scratch.keys[vertex])
                    scratch.lab[position] = scratch.lab[front]
                    scratch.lab[front] = vertex
                    front += 1
                end
            end
            for position in start:(touched_start - 1)
                scratch.position[scratch.lab[position]] = position
            end
        end
        # The sort is stable: touched members of one key class keep their order unsorted.
        first_key = scratch.keys[scratch.lab[touched_start]]
        uniform = true
        for position in (touched_start + 1):stop
            uniform &= scratch.keys[scratch.lab[position]] == first_key
        end
        uniform || _directed_queue_sort_cell!(scratch, touched_start, stop)
        for position in touched_start:stop
            scratch.position[scratch.lab[position]] = position
        end

        was_queued = _directed_queue_is_queued(scratch, start)
        largest_start = start
        largest_size = 0
        if touched_start > start
            scratch.cell_end[start] = touched_start - 1
            _directed_queue_set_queued!(scratch, start, true)
            largest_size = touched_start - start
            new_cells += 1
        end
        fragment_start = touched_start
        for position in touched_start:stop
            vertex = scratch.lab[position]
            if position > touched_start &&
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
    return new_cells
end

# The split of the touched cells, each scanned whole: on graphs of higher degree this is
# cheaper than keeping positions.
function _directed_queue_split_whole!(
    scratch::DirectedQueueRefinementScratch, touched_count::Int
)::Int
    new_cells = 0
    cell_count = 0
    @inbounds for index in 1:touched_count
        start = scratch.vertex_start[scratch.touched[index]]
        scratch.cell_marked[start] && continue
        scratch.cell_marked[start] = true
        cell_count += 1
        scratch.touched_cells[cell_count] = start
    end

    @inbounds for cell_index in 1:cell_count
        start = scratch.touched_cells[cell_index]
        scratch.cell_marked[start] = false
        stop = scratch.cell_end[start]
        start == stop && continue
        # One pass moves the untouched members, key zero, to the front and finds the range
        # of the touched keys.
        touched_start = start
        smallest = typemax(Int)
        largest = 0
        for position in start:stop
            vertex = scratch.lab[position]
            key = scratch.keys[vertex]
            if iszero(key)
                scratch.lab[position] = scratch.lab[touched_start]
                scratch.lab[touched_start] = vertex
                touched_start += 1
            else
                smallest = min(smallest, key)
                largest = max(largest, key)
            end
        end
        smallest == largest && touched_start == start && continue
        was_queued = _directed_queue_is_queued(scratch, start)
        if smallest == largest
            # Two fragments: the untouched members and the touched ones.
            for position in touched_start:stop
                scratch.vertex_start[scratch.lab[position]] = touched_start
            end
            scratch.cell_end[start] = touched_start - 1
            scratch.cell_end[touched_start] = stop
            new_cells += 1
            _directed_queue_set_queued!(scratch, touched_start, true)
            _directed_queue_set_queued!(scratch, start, true)
            if !was_queued
                untouched_size = touched_start - start
                _directed_queue_set_queued!(
                    scratch,
                    untouched_size >= stop - touched_start + 1 ? start : touched_start,
                    false,
                )
            end
            continue
        end
        _directed_queue_sort_cell!(scratch, touched_start, stop)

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
    return new_cells
end

# Splits every cell that the splitter cell starting at `splitter_start` distinguishes. A
# member's key is its total edge multiplicity to the splitter, then from it; a split cell
# becomes its key classes in ascending key order. A split cell that was queued queues all its
# fragments, any other all but its first largest. Returns the change in the number of cells.
function _directed_queue_split!(
    scratch::DirectedQueueRefinementScratch, rows::DirectedSparseRows, splitter_start::Int
)::Int
    touched_count = _directed_queue_accumulate!(scratch, rows, splitter_start)
    new_cells = if rows.low_degree
        _directed_queue_split_touched!(scratch, touched_count)
    else
        _directed_queue_split_whole!(scratch, touched_count)
    end
    @inbounds for index in 1:touched_count
        vertex = scratch.touched[index]
        scratch.keys[vertex] = 0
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
    rows::DirectedSparseRows,
    n::Int,
    depth::Int,
    singleton_color::Int,
)::Nothing
    if iszero(n)
        scratch.target[] = 0
        scratch.code[] = 0
        return nothing
    end
    color_stack = workspace.color_stack
    capacity = length(scratch.lab)
    if iszero(singleton_color) || depth == 1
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
            scratch.queued_singletons[word] = UInt64(0)
        end
        @inbounds for color in 1:num_colors
            (iszero(singleton_color) || color == singleton_color) &&
                _directed_queue_set_queued!(scratch, scratch.splitter[color], true)
        end
        @inbounds for vertex in 1:n
            color = color_stack[vertex, depth]
            scratch.vertex_start[vertex] = scratch.splitter[color]
            scratch.lab[scratch.cursor[color]] = vertex
            rows.low_degree && (scratch.position[vertex] = scratch.cursor[color])
            scratch.cursor[color] += 1
        end
        cells = num_colors
    else
        # The parent's refined order with the chosen vertex first in its cell: the child's
        # colors then ascend along it, and one pass finds the cells.
        copyto!(scratch.lab, 1, scratch.lab_stack, (depth - 2) * capacity + 1, n)
        chosen = workspace.current_path[depth - 1]
        target_start = 1
        @inbounds while color_stack[scratch.lab[target_start], depth] < singleton_color
            target_start += 1
        end
        other = target_start
        @inbounds while scratch.lab[other] != chosen
            other += 1
        end
        @inbounds scratch.lab[other] = scratch.lab[target_start]
        @inbounds scratch.lab[target_start] = chosen
        @inbounds for word in 1:cld(n, 64)
            scratch.queued[word] = UInt64(0)
            scratch.queued_singletons[word] = UInt64(0)
        end
        _directed_queue_set_queued!(scratch, target_start, true)
        @inbounds scratch.queued_singletons[((target_start - 1) >> 6) + 1] |=
            UInt64(1) << ((target_start - 1) & 63)
        cells = 0
        start = 1
        previous = 0
        @inbounds for position in 1:n
            vertex = scratch.lab[position]
            color = color_stack[vertex, depth]
            if color != previous
                cells > 0 && (scratch.cell_end[start] = position - 1)
                cells += 1
                start = position
                previous = color
            end
            scratch.vertex_start[vertex] = start
            rows.low_degree && (scratch.position[vertex] = position)
        end
        @inbounds scratch.cell_end[start] = n
    end
    @inbounds while cells < n
        start = _directed_queue_first(scratch, n)
        iszero(start) && break
        _directed_queue_set_queued!(scratch, start, false)
        cells += _directed_queue_split!(scratch, rows, start)
    end

    rank = 0
    target = 0
    target_size = typemax(Int)
    code = UInt64(0xcbf29ce484222325)
    @inbounds for position in 1:n
        vertex = scratch.lab[position]
        if scratch.vertex_start[vertex] == position
            rank += 1
            scratch.splitter[rank] = position
            size = scratch.cell_end[position] - position + 1
            code = (code ⊻ UInt64(size)) * 0x100000001b3
            if 1 < size < target_size
                target = rank
                target_size = size
            end
        end
        color_stack[vertex, depth] = rank
    end
    # nauty's target cell pays only near the root: deeper, it costs more than it prunes.
    if target != 0 && depth <= 2
        target = _directed_queue_best_cell(scratch, rows, color_stack, n, depth)
    end
    scratch.target[] = target
    scratch.code[] = reinterpret(Int, (code ⊻ UInt64(rank)) * 0x100000001b3)
    copyto!(scratch.lab_stack, (depth - 1) * capacity + 1, scratch.lab, 1, n)
    workspace.refinement_rounds += 1
    return nothing
end

# nauty's bestcell: the color of the non-singleton cell whose first member's out-neighbors
# split the most non-singleton cells, the first such cell on ties. `cell_touched` counts the
# hits per cell start and is zero again on return.
function _directed_queue_best_cell(
    scratch::DirectedQueueRefinementScratch,
    rows::DirectedSparseRows,
    color_stack::Matrix{Int},
    n::Int,
    depth::Int,
)::Int
    hits = scratch.cell_touched
    best = 0
    best_count = -1
    @inbounds for start in 1:n
        vertex = scratch.lab[start]
        scratch.vertex_start[vertex] == start || continue
        scratch.cell_end[start] == start && continue
        for edge in rows.out_offsets[vertex]:(rows.out_offsets[vertex + 1] - 1)
            hits[scratch.vertex_start[rows.out_targets[edge]]] += 1
        end
        count = 0
        for edge in rows.out_offsets[vertex]:(rows.out_offsets[vertex + 1] - 1)
            cell = scratch.vertex_start[rows.out_targets[edge]]
            h = hits[cell]
            h == 0 && continue
            0 < h < scratch.cell_end[cell] - cell + 1 && (count += 1)
            hits[cell] = 0
        end
        if count > best_count
            best_count = count
            best = color_stack[vertex, depth]
        end
    end
    return best
end

struct _DirectedQueueRefine
    scratch::DirectedQueueRefinementScratch
    rows::DirectedSparseRows
end

_directed_node_codes(::_DirectedQueueRefine)::Bool = true

# The target cell is a range of the refined order, whose cell starts by color are in
# `splitter`; bits over its members list them in increasing order.
function _directed_target_members!(
    refine::_DirectedQueueRefine,
    workspace::DirectedCanonicalizationWorkspace,
    graph::G,
    depth::Int,
    target_color::Int,
)::Int where {G}
    scratch = refine.scratch
    n = graph.num_vertices
    words = cld(n, 64)
    bits = scratch.splitter_bits
    start = scratch.splitter[target_color]
    stop = scratch.cell_end[start]
    @inbounds for word in 1:words
        bits[word] = UInt64(0)
    end
    @inbounds for position in start:stop
        vertex = scratch.lab[position]
        bits[((vertex - 1) >> 6) + 1] |= UInt64(1) << ((vertex - 1) & 63)
    end
    base = (depth - 1) * length(workspace.colors)
    count = 0
    @inbounds for word in 1:words
        mask = bits[word]
        while !iszero(mask)
            count += 1
            workspace.target_members[base + count] =
                ((word - 1) << 6) + trailing_zeros(mask) + 1
            mask &= mask - UInt64(1)
        end
    end
    return count
end

function _directed_node_code(
    refine::_DirectedQueueRefine, ::DirectedCanonicalizationWorkspace, ::G, ::Int
)::Int where {G}
    return refine.scratch.code[]
end

@inline function (refine::_DirectedQueueRefine)(
    workspace::DirectedCanonicalizationWorkspace, graph::G, depth::Int, singleton_color::Int
)::Nothing where {G}
    _directed_queue_refine!(
        workspace, refine.scratch, refine.rows, graph.num_vertices, depth, singleton_color
    )
    return nothing
end

@inline function _directed_bit(
    bits::Vector{UInt64}, row::Int, words::Int, vertex::Int
)::Bool
    @inbounds return !iszero(
        bits[(row - 1) * words + ((vertex - 1) >> 6) + 1] &
        (UInt64(1) << ((vertex - 1) & 63)),
    )
end

# Exact twins on a graph with neighbor bits: outside `left` and `right` their rows of bits
# agree, and the four entries between them match under the swap.
function _directed_bit_twins(rows::DirectedSparseRows, left::Int, right::Int)::Bool
    words = rows.words
    _directed_bit(rows.out_bits, left, words, left) ==
    _directed_bit(rows.out_bits, right, words, right) || return false
    _directed_bit(rows.out_bits, left, words, right) ==
    _directed_bit(rows.out_bits, right, words, left) || return false
    left_word = ((left - 1) >> 6) + 1
    right_word = ((right - 1) >> 6) + 1
    left_bit = UInt64(1) << ((left - 1) & 63)
    right_bit = UInt64(1) << ((right - 1) & 63)
    left_offset = (left - 1) * words
    right_offset = (right - 1) * words
    @inbounds for word in 1:words
        mask = ~(
            (word == left_word ? left_bit : UInt64(0)) |
            (word == right_word ? right_bit : UInt64(0))
        )
        rows.out_bits[left_offset + word] & mask ==
        rows.out_bits[right_offset + word] & mask || return false
        rows.in_bits[left_offset + word] & mask ==
        rows.in_bits[right_offset + word] & mask || return false
    end
    return true
end

# Whether the map from the current leaf at `depth` to the leaf `reference` is an automorphism,
# on a graph with neighbor bits: one bit per edge.
function _directed_bit_automorphism(
    rows::DirectedSparseRows,
    workspace::DirectedCanonicalizationWorkspace,
    depth::Int,
    reference::Vector{Int},
)::Bool
    color_stack = workspace.color_stack
    words = rows.words
    @inbounds for source in 1:(rows.num_vertices)
        image = reference[color_stack[source, depth]]
        rows.out_offsets[source + 1] - rows.out_offsets[source] ==
        rows.out_offsets[image + 1] - rows.out_offsets[image] || return false
        for edge in rows.out_offsets[source]:(rows.out_offsets[source + 1] - 1)
            target = reference[color_stack[rows.out_targets[edge], depth]]
            _directed_bit(rows.out_bits, image, words, target) || return false
        end
    end
    return true
end

@inline function _directed_target(
    refine::_DirectedQueueRefine, ::DirectedCanonicalizationWorkspace, ::G, ::Int
)::Int where {G}
    return refine.scratch.target[]
end

# On dense input equal images mean that the map from the current leaf to `reference` is an
# automorphism, which the sparse rows test in O(edges); only unequal leaves need the dense
# comparison.
function _directed_leaf_compare(
    refine::_DirectedQueueRefine,
    workspace::DirectedCanonicalizationWorkspace,
    graph::DirectedGCGraph,
    depth::Int,
    reference::Vector{Int},
)::Int
    rows = refine.rows
    n = graph.num_vertices
    color_stack = workspace.color_stack
    multiplicities = graph.multiplicities
    @inbounds for source in 1:n
        offset = (reference[color_stack[source, depth]] - 1) * n
        for edge in rows.out_offsets[source]:(rows.out_offsets[source + 1] - 1)
            image = reference[color_stack[rows.out_targets[edge], depth]]
            multiplicities[offset + image] == rows.out_weights[edge] ||
                return _compare_directed_inverse_mappings(
                    graph, workspace.inverse_mapping, reference
                )
        end
    end
    return 0
end

@inline function _directed_twins(
    refine::_DirectedQueueRefine, graph::DirectedGCGraph, left::Int, right::Int
)::Bool
    refine.rows.bits && return _directed_bit_twins(refine.rows, left, right)
    return _directed_workspace_exact_twins(graph, left, right)
end

# Whether the map from the current leaf at `depth` to the leaf `reference` is an automorphism,
# which holds exactly when their images are equal: each row's image row is scattered and checked.
function _directed_sparse_automorphism(
    refine::_DirectedQueueRefine,
    workspace::DirectedCanonicalizationWorkspace,
    graph::G,
    depth::Int,
    reference::Vector{Int},
)::Bool where {G}
    rows = refine.rows
    rows.bits && return _directed_bit_automorphism(rows, workspace, depth, reference)
    row = refine.scratch.row_current
    color_stack = workspace.color_stack
    automorphism = true
    @inbounds for source in 1:(graph.num_vertices)
        image = reference[color_stack[source, depth]]
        edges = rows.out_offsets[source]:(rows.out_offsets[source + 1] - 1)
        image_edges = rows.out_offsets[image]:(rows.out_offsets[image + 1] - 1)
        length(edges) == length(image_edges) || return false
        for edge in image_edges
            row[rows.out_targets[edge]] = rows.out_weights[edge]
        end
        for edge in edges
            target = reference[color_stack[rows.out_targets[edge], depth]]
            if row[target] != rows.out_weights[edge]
                automorphism = false
                break
            end
        end
        for edge in image_edges
            row[rows.out_targets[edge]] = 0
        end
        automorphism || return false
    end
    return true
end

# `_compare_directed_inverse_mappings` from the sparse rows: canonical row by canonical row,
# both leaves' rows are scattered and the first differing column decides.
function _directed_leaf_compare(
    refine::_DirectedQueueRefine,
    workspace::DirectedCanonicalizationWorkspace,
    graph::G,
    depth::Int,
    reference::Vector{Int},
)::Int where {G}
    _directed_sparse_automorphism(refine, workspace, graph, depth, reference) && return 0
    scratch = refine.scratch
    rows = refine.rows
    n = graph.num_vertices
    color_stack = workspace.color_stack
    current = workspace.inverse_mapping
    row_current = scratch.row_current
    row_reference = scratch.row_reference
    reference_position = scratch.reference_position
    @inbounds for canonical_vertex in 1:n
        reference_position[reference[canonical_vertex]] = canonical_vertex
    end
    @inbounds for canonical_source in 1:n
        current_source = current[canonical_source]
        reference_source = reference[canonical_source]
        current_edges =
            rows.out_offsets[current_source]:(rows.out_offsets[current_source + 1] - 1)
        reference_edges =
            rows.out_offsets[reference_source]:(rows.out_offsets[reference_source + 1] - 1)
        for edge in current_edges
            row_current[color_stack[rows.out_targets[edge], depth]] = rows.out_weights[edge]
        end
        for edge in reference_edges
            row_reference[reference_position[rows.out_targets[edge]]] = rows.out_weights[edge]
        end
        column = n + 1
        for edge in current_edges
            target = color_stack[rows.out_targets[edge], depth]
            row_current[target] == row_reference[target] || (column = min(column, target))
        end
        for edge in reference_edges
            target = reference_position[rows.out_targets[edge]]
            row_current[target] == row_reference[target] || (column = min(column, target))
        end
        comparison = if column > n
            0
        else
            row_current[column] < row_reference[column] ? -1 : 1
        end
        for edge in current_edges
            row_current[color_stack[rows.out_targets[edge], depth]] = 0
        end
        for edge in reference_edges
            row_reference[reference_position[rows.out_targets[edge]]] = 0
        end
        iszero(comparison) || return comparison
    end
    return 0
end

# `_directed_workspace_exact_twins` from the sparse rows: `left` and `right` are exact twins
# exactly when swapping them is an automorphism.
function _directed_twins(
    refine::_DirectedQueueRefine, graph::G, left::Int, right::Int
)::Bool where {G}
    rows = refine.rows
    rows.bits && return _directed_bit_twins(rows, left, right)
    row = refine.scratch.row_current
    left_out = rows.out_offsets[left]:(rows.out_offsets[left + 1] - 1)
    right_out = rows.out_offsets[right]:(rows.out_offsets[right + 1] - 1)
    length(left_out) == length(right_out) || return false
    @inbounds for edge in right_out
        row[rows.out_targets[edge]] = rows.out_weights[edge]
    end
    twins = true
    @inbounds for edge in left_out
        target = rows.out_targets[edge]
        swapped = if target == left
            right
        elseif target == right
            left
        else
            target
        end
        if row[swapped] != rows.out_weights[edge]
            twins = false
            break
        end
    end
    @inbounds for edge in right_out
        row[rows.out_targets[edge]] = 0
    end
    twins || return false
    # Columns from the other vertices: the weights into `left` and into `right` agree.
    left_in = rows.in_offsets[left]:(rows.in_offsets[left + 1] - 1)
    right_in = rows.in_offsets[right]:(rows.in_offsets[right + 1] - 1)
    outside = 0
    @inbounds for edge in right_in
        source = rows.in_sources[edge]
        (source == left || source == right) && continue
        row[source] = rows.in_weights[edge]
        outside += 1
    end
    @inbounds for edge in left_in
        source = rows.in_sources[edge]
        (source == left || source == right) && continue
        if row[source] != rows.in_weights[edge]
            twins = false
            break
        end
        outside -= 1
    end
    @inbounds for edge in right_in
        row[rows.in_sources[edge]] = 0
    end
    return twins && iszero(outside)
end

"""
Exact canonicalization of any directed multigraph with the general search, refined by a
splitter queue instead of waves, on the sparse `rows` of `graph`. Its canonical images follow
their own convention, not that of `canonicalize_directed!`; witnesses and automorphism orders
are exact.
"""
function _canonicalize_directed_queue!(
    buffer::DirectedCanonicalizationBuffer,
    workspace::DirectedCanonicalizationWorkspace,
    scratch::DirectedQueueRefinementScratch,
    rows::DirectedSparseRows,
    graph::G,
    vertex_colors::AbstractVector{<:Integer},
)::DirectedCanonicalizationBuffer where {G}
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
    _search_directed_partition_workspace!(
        _DirectedQueueRefine(scratch, rows), workspace, graph, 1, true, 0
    )
    workspace.has_best ||
        error("Internal error: directed canonical search produced no candidate.")
    _directed_queue_write_buffer!(
        buffer, rows, n, workspace.best_inverse_mapping, _directed_reported_order(workspace)
    )
    return buffer
end

function _canonicalize_directed_queue!(
    buffer::DirectedCanonicalizationBuffer,
    workspace::DirectedCanonicalizationWorkspace,
    scratch::DirectedQueueRefinementScratch,
    graph::DirectedGCGraph,
    vertex_colors::AbstractVector{<:Integer},
)::DirectedCanonicalizationBuffer
    length(scratch.lab) >= graph.num_vertices ||
        throw(DimensionMismatch("directed queue refinement scratch capacity is too small"))
    _directed_queue_prepare!(scratch.rows, scratch.cursor, graph)
    return _canonicalize_directed_queue!(
        buffer, workspace, scratch, scratch.rows, graph, vertex_colors
    )
end

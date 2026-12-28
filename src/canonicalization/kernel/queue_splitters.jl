# --- Splitter-queue neighbor accumulation and cell splitters ---

# Categorical edge-colored neighbor accumulation for `rows.edge_colored == true`.
# Every touched vertex receives a strictly positive key in `1:typemax(Int)` that depends only
# on its multiset of `(direction, bundle_id)` edges to the splitter cell (100% relabeling-
# invariant): exact for singleton splitters and small `L`, and exact/saturated neighbor count
# paired with a 42-bit commutative SplitMix64 multiset sum for large `L`.
function queue_accumulate_colored!(
    scratch::DirectedQueueRefinementScratch, rows::DirectedSparseRows, splitter_start::Int
)::Int
    splitter_end = @inbounds scratch.cell_end[splitter_start]
    splitter_size = splitter_end - splitter_start + 1
    lab = scratch.lab
    vstart = scratch.vertex_start
    touched = scratch.touched
    keys = scratch.keys
    out_offsets = rows.out_offsets
    out_targets = rows.out_targets
    out_weights = rows.out_weights
    symmetric = rows.symmetric
    L = rows.max_label

    if splitter_size == 1 && (symmetric || L <= 1_000_000_000)
        tc = queue_accumulate_edges!(
            touched,
            0,
            keys,
            vstart,
            lab,
            splitter_start,
            splitter_end,
            out_offsets,
            out_targets,
            out_weights,
            QueueUpdateSetWeight(),
        )
        if !symmetric
            tc = queue_accumulate_edges!(
                touched,
                tc,
                keys,
                vstart,
                lab,
                splitter_start,
                splitter_end,
                rows.in_offsets,
                rows.in_sources,
                rows.in_weights,
                QueueUpdateAddScaledWeight(L + 1),
            )
        end
        return tc
    end

    B = splitter_size + 1
    if symmetric
        if L == 2 && B <= 2_000_000_000
            return queue_accumulate_edges!(
                touched,
                0,
                keys,
                vstart,
                lab,
                splitter_start,
                splitter_end,
                out_offsets,
                out_targets,
                out_weights,
                QueueUpdateBin2(1, B),
            )
        elseif L == 3 && B <= 1_600_000
            return queue_accumulate_edges!(
                touched,
                0,
                keys,
                vstart,
                lab,
                splitter_start,
                splitter_end,
                out_offsets,
                out_targets,
                out_weights,
                QueueUpdateBin3(B, B * B),
            )
        elseif L == 4 && B <= 46_000
            B2 = B * B
            return queue_accumulate_edges!(
                touched,
                0,
                keys,
                vstart,
                lab,
                splitter_start,
                splitter_end,
                out_offsets,
                out_targets,
                out_weights,
                QueueUpdateBin4(B, B2, B2 * B),
            )
        end
        return queue_accumulate_edges!(
            touched,
            0,
            keys,
            vstart,
            lab,
            splitter_start,
            splitter_end,
            out_offsets,
            out_targets,
            out_weights,
            QueueUpdateHashOut(),
        )
    end

    in_offsets = rows.in_offsets
    in_sources = rows.in_sources
    in_weights = rows.in_weights
    if L == 2 && B <= 46_000
        B2 = B * B
        tc = queue_accumulate_edges!(
            touched,
            0,
            keys,
            vstart,
            lab,
            splitter_start,
            splitter_end,
            out_offsets,
            out_targets,
            out_weights,
            QueueUpdateBin2(1, B),
        )
        return queue_accumulate_edges!(
            touched,
            tc,
            keys,
            vstart,
            lab,
            splitter_start,
            splitter_end,
            in_offsets,
            in_sources,
            in_weights,
            QueueUpdateBin2(B2, B2 * B),
        )
    end

    tc = queue_accumulate_edges!(
        touched,
        0,
        keys,
        vstart,
        lab,
        splitter_start,
        splitter_end,
        out_offsets,
        out_targets,
        out_weights,
        QueueUpdateHashOut(),
    )
    return queue_accumulate_edges!(
        touched,
        tc,
        keys,
        vstart,
        lab,
        splitter_start,
        splitter_end,
        in_offsets,
        in_sources,
        in_weights,
        QueueUpdateHashIn(),
    )
end

# Adds every splitter member's edges to the keys of its neighbors and lists the touched
# vertices; returns their number. `lab[splitter_start:splitter_end]` is read directly
# because `queue_accumulate!` does not mutate `lab`.
@noinline function queue_accumulate!(
    scratch::DirectedQueueRefinementScratch, rows::DirectedSparseRows, splitter_start::Int
)::Int
    rows.edge_colored && return queue_accumulate_colored!(scratch, rows, splitter_start)
    splitter_end = @inbounds scratch.cell_end[splitter_start]
    splitter_size = splitter_end - splitter_start + 1
    lab = scratch.lab
    vstart = scratch.vertex_start
    touched = scratch.touched
    keys = scratch.keys
    touched_count = 0
    symmetric = rows.symmetric
    scale = rows.key_scale
    n = rows.num_vertices
    if splitter_size == n && rows.simple
        out_offsets = rows.out_offsets
        in_offsets = rows.in_offsets
        @inbounds for vertex in 1:n
            iszero(vstart[vertex]) && continue
            out_key = out_offsets[vertex + 1] - out_offsets[vertex]
            in_key = symmetric ? 0 : in_offsets[vertex + 1] - in_offsets[vertex]
            iszero(out_key) && iszero(in_key) && continue
            touched_count += 1
            touched[touched_count] = vertex
            keys[vertex] = out_key * scale + in_key
        end
        return touched_count
    end
    words = rows.words
    bit_thresh = words <= 8 ? 8 : 6
    if rows.bits && bit_thresh * splitter_size * rows.edges_per_vertex > n * words
        ensure_row_bits!(rows)
        # A large splitter: each vertex outside the singleton cells counts its neighbors in
        # the splitter by bits. The keys are those of the edge loop below.
        splitter_bits = scratch.splitter_bits
        @inbounds for word in 1:words
            splitter_bits[word] = UInt64(0)
        end
        @inbounds for pos in splitter_start:splitter_end
            m0 = lab[pos] - 1
            splitter_bits[(m0 >> 6) + 1] |= UInt64(1) << (m0 & 63)
        end
        out_bits = rows.out_bits
        if symmetric
            if words == 5
                return queue_accumulate_bits_undirected!(
                    touched, keys, vstart, out_bits, splitter_bits, n, Val(5)
                )
            elseif words == 6
                return queue_accumulate_bits_undirected!(
                    touched, keys, vstart, out_bits, splitter_bits, n, Val(6)
                )
            elseif words == 8
                return queue_accumulate_bits_undirected!(
                    touched, keys, vstart, out_bits, splitter_bits, n, Val(8)
                )
            end
            @inbounds for vertex in 1:n
                iszero(vstart[vertex]) && continue
                offset = (vertex - 1) * words
                k1 = 0
                k2 = 0
                k3 = 0
                k4 = 0
                w = 1
                while w + 3 <= words
                    k1 += count_ones(out_bits[offset + w] & splitter_bits[w])
                    k2 += count_ones(out_bits[offset + w + 1] & splitter_bits[w + 1])
                    k3 += count_ones(out_bits[offset + w + 2] & splitter_bits[w + 2])
                    k4 += count_ones(out_bits[offset + w + 3] & splitter_bits[w + 3])
                    w += 4
                end
                out_key = (k1 + k2) + (k3 + k4)
                while w <= words
                    out_key += count_ones(out_bits[offset + w] & splitter_bits[w])
                    w += 1
                end
                iszero(out_key) && continue
                touched_count += 1
                touched[touched_count] = vertex
                keys[vertex] = out_key
            end
        else
            in_bits = rows.in_bits
            @inbounds for vertex in 1:n
                iszero(vstart[vertex]) && continue
                offset = (vertex - 1) * words
                ok1 = 0
                ok2 = 0
                ik1 = 0
                ik2 = 0
                w = 1
                while w + 1 <= words
                    sb1 = splitter_bits[w]
                    sb2 = splitter_bits[w + 1]
                    ok1 += count_ones(out_bits[offset + w] & sb1)
                    ok2 += count_ones(out_bits[offset + w + 1] & sb2)
                    ik1 += count_ones(in_bits[offset + w] & sb1)
                    ik2 += count_ones(in_bits[offset + w + 1] & sb2)
                    w += 2
                end
                out_key = ok1 + ok2
                in_key = ik1 + ik2
                if w <= words
                    sb = splitter_bits[w]
                    out_key += count_ones(out_bits[offset + w] & sb)
                    in_key += count_ones(in_bits[offset + w] & sb)
                end
                iszero(out_key) && iszero(in_key) && continue
                touched_count += 1
                touched[touched_count] = vertex
                keys[vertex] = out_key * scale + in_key
            end
        end
        return touched_count
    end
    # Members of singleton cells (`vstart[u] == 0`) cannot split and are skipped.
    out_offsets = rows.out_offsets
    out_targets = rows.out_targets
    out_weights = rows.out_weights
    if rows.simple
        touched_count = queue_accumulate_edges!(
            touched,
            0,
            keys,
            vstart,
            lab,
            splitter_start,
            splitter_end,
            out_offsets,
            out_targets,
            out_weights,
            QueueUpdateAddConst(1),
        )
        if !symmetric
            touched_count = queue_accumulate_edges!(
                touched,
                touched_count,
                keys,
                vstart,
                lab,
                splitter_start,
                splitter_end,
                rows.in_offsets,
                rows.in_sources,
                rows.in_weights,
                QueueUpdateAddConst(scale),
            )
        end
    else
        touched_count = queue_accumulate_edges!(
            touched,
            0,
            keys,
            vstart,
            lab,
            splitter_start,
            splitter_end,
            out_offsets,
            out_targets,
            out_weights,
            QueueUpdateAddWeight(),
        )
        if !symmetric
            touched_count = queue_accumulate_edges!(
                touched,
                touched_count,
                keys,
                vstart,
                lab,
                splitter_start,
                splitter_end,
                rows.in_offsets,
                rows.in_sources,
                rows.in_weights,
                QueueUpdateAddScaledWeight(scale),
            )
        end
    end
    return touched_count
end

@inline function queue_record_split!(
    scratch::DirectedQueueRefinementScratch, start::Int, mid::Int, stop::Int
)::Nothing
    top = scratch.undo_top[] + 1
    @inbounds scratch.undo_start[top] = start
    @inbounds scratch.undo_mid[top] = mid
    @inbounds scratch.undo_stop[top] = stop
    scratch.undo_top[] = top
    scratch.round_hash[] =
        (
            scratch.round_hash[] ⊻
            (((start % UInt64) << 42) ⊻ ((mid % UInt64) << 21) ⊻ (stop % UInt64))
        ) * 0x100000001b3
    return nothing
end

@inline function queue_gather_small_touched!(
    scratch::DirectedQueueRefinementScratch, touched_count::Int
)::Nothing
    lab = scratch.lab
    pos = scratch.position
    vstart = scratch.vertex_start
    cend = scratch.cell_end
    ctouched = scratch.cell_touched
    cursor = scratch.cursor
    touched_arr = scratch.touched
    @inbounds for i in 1:touched_count
        u = touched_arr[i]
        cstart = vstart[u]
        2 * ctouched[cstart] < cend[cstart] - cstart + 1 || continue
        back = cursor[cstart]
        from = pos[u]
        if from != back
            other = lab[back]
            lab[from] = other
            pos[other] = from
            lab[back] = u
            pos[u] = back
        end
        cursor[cstart] = back - 1
    end
    return nothing
end

@inline function queue_partition_untouched_front!(
    scratch::DirectedQueueRefinementScratch, cstart::Int, cstop::Int, touched_start::Int
)::Nothing
    lab = scratch.lab
    pos = scratch.position
    keys = scratch.keys
    front = cstart
    @inbounds for p in cstart:cstop
        u = lab[p]
        if iszero(keys[u])
            lab[p] = lab[front]
            lab[front] = u
            front += 1
        end
    end
    @inbounds for p in cstart:(touched_start - 1)
        pos[lab[p]] = p
    end
    return nothing
end

@inline function queue_commit_2way!(
    scratch::DirectedQueueRefinementScratch,
    cstart::Int,
    mid::Int,
    cstop::Int,
    is_root::Bool,
)::Nothing
    lab = scratch.lab
    vstart = scratch.vertex_start
    cend = scratch.cell_end
    @inbounds begin
        if mid == cstop
            vstart[lab[cstop]] = 0
        else
            for p in mid:cstop
                vstart[lab[p]] = mid
            end
        end
        mid - 1 == cstart && (vstart[lab[cstart]] = 0)
        was_queued = queue_is_queued(scratch, cstart)
        cend[cstart] = mid - 1
        cend[mid] = cstop
        is_root || queue_record_split!(scratch, cstart, mid, cstop)
        queue_enqueue_2way!(scratch, cstart, mid, cstop, was_queued)
    end
    return nothing
end

@inline function queue_commit_fragment!(
    scratch::DirectedQueueRefinementScratch,
    fs::Int,
    fe::Int,
    update_pos::Bool,
    do_hash::Bool,
    largest_start::Int,
    largest_size::Int,
)::Tuple{Int,Int}
    lab = scratch.lab
    pos = scratch.position
    vstart = scratch.vertex_start
    @inbounds begin
        if fs == fe
            v = lab[fs]
            update_pos && (pos[v] = fs)
            vstart[v] = 0
        else
            for p in fs:fe
                v = lab[p]
                update_pos && (pos[v] = p)
                vstart[v] = fs
            end
        end
        scratch.cell_end[fs] = fe
        if do_hash
            scratch.round_hash[] += splitmix64(((fs % UInt64) << 32) ⊻ (fe % UInt64))
        end
        sz = fe - fs + 1
        if sz > largest_size
            return (fs, sz)
        end
        return (largest_start, largest_size)
    end
end

@inline function queue_commit_sorted_fragments!(
    scratch::DirectedQueueRefinementScratch,
    start::Int,
    stop::Int,
    scan_start::Int,
    is_root::Bool,
    was_queued::Bool,
    largest_start::Int,
    largest_size::Int,
)::Int
    lab = scratch.lab
    pos = scratch.position
    vstart = scratch.vertex_start
    cend = scratch.cell_end
    keys = scratch.keys
    added = 0
    fragment_start = scan_start
    @inbounds for position in scan_start:stop
        vertex = lab[position]
        pos[vertex] = position
        if position > scan_start && keys[lab[position - 1]] != keys[vertex]
            fragment_start = position
            added += 1
        end
        vstart[vertex] = fragment_start
        if position == stop || keys[vertex] != keys[lab[position + 1]]
            cend[fragment_start] = position
            fragment_start == position && (vstart[vertex] = 0)
            sz = position - fragment_start + 1
            if !is_root
                scratch.round_hash[] += splitmix64(
                    ((fragment_start % UInt64) << 32) ⊻ (position % UInt64)
                )
            end
            if sz > largest_size
                largest_start = fragment_start
                largest_size = sz
            end
        end
    end
    queue_enqueue_multi!(scratch, start, stop, was_queued, largest_start)
    is_root || queue_record_split!(scratch, start, @inbounds(cend[start]) + 1, stop)
    return added
end

# Fast 2-way split when every touched vertex has key == 1.
@noinline function queue_split_all_key1!(
    scratch::DirectedQueueRefinementScratch,
    touched_count::Int,
    cell_count::Int,
    is_root::Bool,
)::Int
    lab = scratch.lab
    pos = scratch.position
    vstart = scratch.vertex_start
    cend = scratch.cell_end
    ctouched = scratch.cell_touched
    cursor = scratch.cursor
    tcells = scratch.touched_cells
    touched_arr = scratch.touched
    keys = scratch.keys
    @inbounds for i in 1:touched_count
        u = touched_arr[i]
        keys[u] = 0
        cstart = vstart[u]
        cnt = ctouched[cstart]
        cstop = cend[cstart]
        cnt == cstop - cstart + 1 && continue
        back = cursor[cstart]
        from = pos[u]
        if from != back
            other = lab[back]
            lab[from] = other
            pos[other] = from
            lab[back] = u
            pos[u] = back
        end
        cursor[cstart] = back - 1
    end
    queue_sort_touched_cells!(tcells, cell_count)
    new_cells = 0
    @inbounds for ci in 1:cell_count
        cstart = tcells[ci]
        cnt = ctouched[cstart]
        ctouched[cstart] = 0
        cstop = cend[cstart]
        cnt == cstop - cstart + 1 && continue
        queue_commit_2way!(scratch, cstart, cstop - cnt + 1, cstop, is_root)
        new_cells += 1
    end
    return new_cells
end

# The split of the touched cells on a graph of low degree.
function queue_split_touched!(
    scratch::DirectedQueueRefinementScratch, touched_count::Int, is_root::Bool
)::Int
    new_cells = 0
    # The touched members of each cell are gathered at its back, so a split sorts only them:
    # the untouched members keep the smallest key, zero, and stay one fragment in front. A
    # cell with few touched members gets them by swaps, any other by one partitioning scan.
    lab = scratch.lab
    pos = scratch.position
    vstart = scratch.vertex_start
    cend = scratch.cell_end
    ctouched = scratch.cell_touched
    cursor = scratch.cursor
    tcells = scratch.touched_cells
    keys = scratch.keys
    cell_count = 0
    @inbounds for index in 1:touched_count
        start = vstart[scratch.touched[index]]
        if iszero(ctouched[start])
            cell_count += 1
            tcells[cell_count] = start
            cursor[start] = cend[start]
        end
        ctouched[start] += 1
    end
    queue_gather_small_touched!(scratch, touched_count)

    queue_sort_touched_cells!(tcells, cell_count)
    @inbounds for cell_index in 1:cell_count
        start = tcells[cell_index]
        touched = ctouched[start]
        ctouched[start] = 0
        stop = cend[start]
        start == stop && continue
        size = stop - start + 1
        touched_start = stop - touched + 1
        if touched_start == start
            first_key = keys[lab[start]]
            min_key = first_key
            max_key = first_key
            for position in (start + 1):stop
                k = keys[lab[position]]
                k < min_key && (min_key = k)
                k > max_key && (max_key = k)
            end
            min_key == max_key && continue
        elseif 2 * touched >= size
            front = start
            min_key = typemax(Int)
            max_key = 0
            for position in start:stop
                vertex = lab[position]
                k = keys[vertex]
                if iszero(k)
                    if position != front
                        other = lab[front]
                        lab[position] = other
                        lab[front] = vertex
                    end
                    pos[vertex] = front
                    front += 1
                else
                    k < min_key && (min_key = k)
                    k > max_key && (max_key = k)
                end
            end
        else
            first_key = keys[lab[touched_start]]
            min_key = first_key
            max_key = first_key
            for position in (touched_start + 1):stop
                k = keys[lab[position]]
                k < min_key && (min_key = k)
                k > max_key && (max_key = k)
            end
        end
        if min_key == max_key
            if 2 * touched >= size
                for position in touched_start:stop
                    pos[lab[position]] = position
                end
            end
            queue_commit_2way!(scratch, start, touched_start, stop, is_root)
            new_cells += 1
            continue
        end
        if max_key == min_key + 1
            # Fast inline 2-key partition (common on BFS shells of grids, tori, hypercubes).
            mid2 = touched_start
            for p in touched_start:stop
                v = lab[p]
                if keys[v] == min_key
                    if p != mid2
                        lab[p] = lab[mid2]
                        lab[mid2] = v
                    end
                    mid2 += 1
                end
            end
            was_queued = queue_is_queued(scratch, start)
            has0 = touched_start > start
            do_hash = !is_root && has0
            largest_start = start
            largest_size = 0
            if has0
                fe = touched_start - 1
                cend[start] = fe
                fe == start && (vstart[lab[start]] = 0)
                largest_size = touched_start - start
                if do_hash
                    scratch.round_hash[] += splitmix64(
                        ((start % UInt64) << 32) ⊻ (fe % UInt64)
                    )
                end
            end
            largest_start, largest_size = queue_commit_fragment!(
                scratch, touched_start, mid2 - 1, true, do_hash, largest_start, largest_size
            )
            largest_start, largest_size = queue_commit_fragment!(
                scratch, mid2, stop, true, do_hash, largest_start, largest_size
            )
            new_cells += 1 + Int(has0)
            queue_enqueue_multi!(scratch, start, stop, was_queued, largest_start)
            is_root || queue_record_split!(scratch, start, cend[start] + 1, stop)
            continue
        end
        queue_order_cell!(scratch, touched_start, stop, min_key, max_key)

        was_queued = queue_is_queued(scratch, start)
        largest_start = start
        largest_size = 0
        if touched_start > start
            fe = touched_start - 1
            cend[start] = fe
            fe == start && (vstart[lab[start]] = 0)
            largest_size = touched_start - start
            new_cells += 1
            if !is_root
                scratch.round_hash[] += splitmix64(((start % UInt64) << 32) ⊻ (fe % UInt64))
            end
        end
        new_cells += queue_commit_sorted_fragments!(
            scratch,
            start,
            stop,
            touched_start,
            is_root,
            was_queued,
            largest_start,
            largest_size,
        )
    end
    return new_cells
end

# The split of the touched cells, each scanned whole: on graphs of higher degree this is
# cheaper than keeping positions.
function queue_split_whole!(
    scratch::DirectedQueueRefinementScratch, touched_count::Int, is_root::Bool
)::Int
    lab = scratch.lab
    pos = scratch.position
    vstart = scratch.vertex_start
    cend = scratch.cell_end
    cmarked = scratch.cell_marked
    tcells = scratch.touched_cells
    keys = scratch.keys
    new_cells = 0
    cell_count = 0
    @inbounds for index in 1:touched_count
        start = vstart[scratch.touched[index]]
        cmarked[start] && continue
        cmarked[start] = true
        cell_count += 1
        tcells[cell_count] = start
    end

    queue_sort_touched_cells!(tcells, cell_count)
    @inbounds for cell_index in 1:cell_count
        start = tcells[cell_index]
        cmarked[start] = false
        stop = cend[start]
        start == stop && continue
        # One pass moves the untouched members, key zero, to the front and finds the range
        # of the touched keys.
        touched_start = start
        smallest = typemax(Int)
        largest = 0
        for position in start:stop
            vertex = lab[position]
            key = keys[vertex]
            if iszero(key)
                lab[position] = lab[touched_start]
                lab[touched_start] = vertex
                touched_start += 1
            else
                smallest = min(smallest, key)
                largest = max(largest, key)
            end
        end
        smallest == largest && touched_start == start && continue
        if smallest == largest
            for position in start:stop
                pos[lab[position]] = position
            end
            queue_commit_2way!(scratch, start, touched_start, stop, is_root)
            new_cells += 1
            continue
        end
        queue_order_cell!(scratch, touched_start, stop, smallest, largest)
        was_queued = queue_is_queued(scratch, start)
        new_cells += queue_commit_sorted_fragments!(
            scratch, start, stop, start, is_root, was_queued, start, 0
        )
    end
    return new_cells
end

# Fast singleton splitter for simple directed graphs: every neighbor of `v` has key 1 (out),
# 2 (in), or 3 (both), partitioned in O(hits) via 3-way Dutch National Flag without sorting.
@noinline function queue_split_singleton_directed!(
    scratch::DirectedQueueRefinementScratch,
    rows::DirectedSparseRows,
    splitter_start::Int,
    is_root::Bool,
)::Int
    v = @inbounds scratch.lab[splitter_start]
    lab = scratch.lab
    pos = scratch.position
    vstart = scratch.vertex_start
    cend = scratch.cell_end
    ctouched = scratch.cell_touched
    cursor = scratch.cursor
    tcells = scratch.touched_cells
    touched = scratch.touched
    keys = scratch.keys
    out_targets = rows.out_targets
    in_sources = rows.in_sources
    cell_count = 0
    touched_count = 0
    @inbounds for edge in rows.out_offsets[v]:(rows.out_offsets[v + 1] - 1)
        u = out_targets[edge]
        cstart = vstart[u]
        iszero(cstart) && continue
        keys[u] = 1
        cnt = ctouched[cstart]
        if iszero(cnt)
            cell_count += 1
            tcells[cell_count] = cstart
            cursor[cstart] = cend[cstart]
        end
        ctouched[cstart] = cnt + 1
        touched_count += 1
        touched[touched_count] = u
    end
    has_in = false
    @inbounds for edge in rows.in_offsets[v]:(rows.in_offsets[v + 1] - 1)
        u = in_sources[edge]
        cstart = vstart[u]
        iszero(cstart) && continue
        has_in = true
        k = keys[u]
        if iszero(k)
            keys[u] = 2
            cnt = ctouched[cstart]
            if iszero(cnt)
                cell_count += 1
                tcells[cell_count] = cstart
                cursor[cstart] = cend[cstart]
            end
            ctouched[cstart] = cnt + 1
            touched_count += 1
            touched[touched_count] = u
        else
            keys[u] = 3
        end
    end
    iszero(cell_count) && return 0
    has_in || return queue_split_all_key1!(scratch, touched_count, cell_count, is_root)

    queue_gather_small_touched!(scratch, touched_count)
    queue_sort_touched_cells!(tcells, cell_count)
    new_cells = 0
    @inbounds for ci in 1:cell_count
        cstart = tcells[ci]
        cnt = ctouched[cstart]
        ctouched[cstart] = 0
        cstop = cend[cstart]
        size = cstop - cstart + 1
        touched_start = cstop - cnt + 1
        if 2 * cnt >= size && touched_start > cstart
            queue_partition_untouched_front!(scratch, cstart, cstop, touched_start)
        end
        # 3-way Dutch National Flag partition of `lab[touched_start:cstop]` by key in {1, 2, 3}.
        lo = touched_start
        idx = touched_start
        hi = cstop
        while idx <= hi
            u = lab[idx]
            k = keys[u]
            if k == 1
                if idx != lo
                    lab[idx] = lab[lo]
                    lab[lo] = u
                end
                lo += 1
                idx += 1
            elseif k == 3
                lab[idx] = lab[hi]
                lab[hi] = u
                hi -= 1
            else
                idx += 1
            end
        end
        for p in touched_start:cstop
            pos[lab[p]] = p
        end
        has0 = touched_start > cstart
        has1 = lo > touched_start
        has2 = hi >= lo
        has3 = hi < cstop
        nfrags = Int(has0) + Int(has1) + Int(has2) + Int(has3)
        nfrags <= 1 && continue
        was_queued = queue_is_queued(scratch, cstart)
        do_hash = !is_root && nfrags > 2
        largest_start = cstart
        largest_size = 0
        if has0
            fe = touched_start - 1
            cend[cstart] = fe
            fe == cstart && (vstart[lab[cstart]] = 0)
            largest_size = fe - cstart + 1
            if do_hash
                scratch.round_hash[] += splitmix64(
                    ((cstart % UInt64) << 32) ⊻ (fe % UInt64)
                )
            end
        end
        if has1
            largest_start, largest_size = queue_commit_fragment!(
                scratch, touched_start, lo - 1, false, do_hash, largest_start, largest_size
            )
        end
        if has2
            largest_start, largest_size = queue_commit_fragment!(
                scratch, lo, hi, false, do_hash, largest_start, largest_size
            )
        end
        if has3
            largest_start, largest_size = queue_commit_fragment!(
                scratch, hi + 1, cstop, false, do_hash, largest_start, largest_size
            )
        end
        new_cells += nfrags - 1
        queue_enqueue_multi!(scratch, cstart, cstop, was_queued, largest_start)
        is_root || queue_record_split!(scratch, cstart, cend[cstart] + 1, cstop)
    end
    @inbounds for i in 1:touched_count
        keys[touched[i]] = 0
    end
    return new_cells
end

# Fast pair (size-2) splitter for simple symmetric graphs: every neighbor of `{v1, v2}` has
# key 1 unless both hit the same vertex (key 2). When all hits have key 1, splits in O(hits)
# via `position` without sorting.
@noinline function queue_split_pair_undirected!(
    scratch::DirectedQueueRefinementScratch,
    rows::DirectedSparseRows,
    splitter_start::Int,
    is_root::Bool,
)::Int
    v1 = @inbounds scratch.lab[splitter_start]
    v2 = @inbounds scratch.lab[splitter_start + 1]
    lab = scratch.lab
    pos = scratch.position
    vstart = scratch.vertex_start
    cend = scratch.cell_end
    ctouched = scratch.cell_touched
    cursor = scratch.cursor
    tcells = scratch.touched_cells
    touched_arr = scratch.touched
    keys = scratch.keys
    out_targets = rows.out_targets
    cell_count = 0
    touched_count = 0
    @inbounds for edge in rows.out_offsets[v1]:(rows.out_offsets[v1 + 1] - 1)
        u = out_targets[edge]
        cstart = vstart[u]
        iszero(cstart) && continue
        keys[u] = 1
        cnt = ctouched[cstart]
        if iszero(cnt)
            cell_count += 1
            tcells[cell_count] = cstart
            cursor[cstart] = cend[cstart]
        end
        ctouched[cstart] = cnt + 1
        touched_count += 1
        touched_arr[touched_count] = u
    end
    has_two = false
    @inbounds for edge in rows.out_offsets[v2]:(rows.out_offsets[v2 + 1] - 1)
        u = out_targets[edge]
        cstart = vstart[u]
        iszero(cstart) && continue
        if iszero(keys[u])
            keys[u] = 1
            cnt = ctouched[cstart]
            if iszero(cnt)
                cell_count += 1
                tcells[cell_count] = cstart
                cursor[cstart] = cend[cstart]
            end
            ctouched[cstart] = cnt + 1
            touched_count += 1
            touched_arr[touched_count] = u
        else
            keys[u] = 2
            has_two = true
        end
    end
    iszero(cell_count) && return 0
    has_two || return queue_split_all_key1!(scratch, touched_count, cell_count, is_root)

    # Every touched vertex has key 1 or 2; move touched vertices to back of each cell
    # and partition 1s before 2s directly without clearing or recounting `cell_touched`.
    queue_gather_small_touched!(scratch, touched_count)
    queue_sort_touched_cells!(tcells, cell_count)
    new_cells = 0
    @inbounds for ci in 1:cell_count
        cstart = tcells[ci]
        touched = ctouched[cstart]
        ctouched[cstart] = 0
        cstop = cend[cstart]
        cstart == cstop && continue
        size = cstop - cstart + 1
        touched_start = cstop - touched + 1
        if 2 * touched >= size && touched_start > cstart
            queue_partition_untouched_front!(scratch, cstart, cstop, touched_start)
        end
        # Partition `lab[touched_start:cstop]` into key==1 before key==2.
        mid2 = touched_start
        for p in touched_start:cstop
            u = lab[p]
            if keys[u] == 1
                if p != mid2
                    lab[p] = lab[mid2]
                    lab[mid2] = u
                end
                mid2 += 1
            end
        end
        if touched_start == cstart && (mid2 == cstart || mid2 > cstop)
            continue
        end
        for p in touched_start:cstop
            pos[lab[p]] = p
        end
        has0 = touched_start > cstart
        has1 = mid2 > touched_start
        has2 = mid2 <= cstop
        nfrags = Int(has0) + Int(has1) + Int(has2)
        was_queued = queue_is_queued(scratch, cstart)
        do_hash = !is_root && nfrags > 2
        largest_start = cstart
        largest_size = 0
        if has0
            fe = touched_start - 1
            cend[cstart] = fe
            fe == cstart && (vstart[lab[cstart]] = 0)
            largest_size = touched_start - cstart
            if do_hash
                scratch.round_hash[] += splitmix64(
                    ((cstart % UInt64) << 32) ⊻ (fe % UInt64)
                )
            end
        end
        if has1
            largest_start, largest_size = queue_commit_fragment!(
                scratch,
                touched_start,
                mid2 - 1,
                false,
                do_hash,
                largest_start,
                largest_size,
            )
        end
        if has2
            largest_start, largest_size = queue_commit_fragment!(
                scratch, mid2, cstop, false, do_hash, largest_start, largest_size
            )
        end
        new_cells += nfrags - 1
        queue_enqueue_multi!(scratch, cstart, cstop, was_queued, largest_start)
        is_root || queue_record_split!(scratch, cstart, cend[cstart] + 1, cstop)
    end
    @inbounds for i in 1:touched_count
        keys[touched_arr[i]] = 0
    end
    return new_cells
end

# Splits every cell that the splitter cell starting at `splitter_start` distinguishes. A
# member's key is its total edge multiplicity to the splitter, then from it; a split cell
# becomes its key classes in ascending key order. A split cell that was queued queues all its
# fragments, any other all but its first largest. Returns the change in the number of cells.
@noinline function queue_split_general!(
    scratch::DirectedQueueRefinementScratch,
    rows::DirectedSparseRows,
    splitter_start::Int,
    is_root::Bool,
)::Int
    touched_count = queue_accumulate!(scratch, rows, splitter_start)
    new_cells = if 2 * touched_count <= rows.num_vertices
        queue_split_touched!(scratch, touched_count, is_root)
    else
        queue_split_whole!(scratch, touched_count, is_root)
    end
    @inbounds for index in 1:touched_count
        vertex = scratch.touched[index]
        scratch.keys[vertex] = 0
    end
    return new_cells
end

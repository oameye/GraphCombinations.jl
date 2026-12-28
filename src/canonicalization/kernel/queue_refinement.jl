# --- Splitter-queue refinement drain, blueprint replay, and refine driver ---

const BLUEPRINT_MAX_STEPS = 16384

@inline function blueprint_record!(
    ss::DirectedSchreierSimsScratch, enc::Int, cells::Int
)::Bool
    len = ss.bp_len + 1
    len > BLUEPRINT_MAX_STEPS && return false
    if len > length(ss.bp_splitter)
        new_cap = min(BLUEPRINT_MAX_STEPS, max(len, 256, 2 * length(ss.bp_splitter)))
        resize!(ss.bp_splitter, new_cap)
        resize!(ss.bp_cells_after, new_cap)
    end
    @inbounds ss.bp_splitter[len] = enc
    @inbounds ss.bp_cells_after[len] = cells
    ss.bp_len = len
    return true
end

@noinline function queue_trace_step!(
    cur_trace::Matrix{UInt64},
    first_trace::Matrix{UInt64},
    best_trace::Matrix{UInt64},
    depth::Int,
    cells::Int,
    trace::UInt64,
    step_idx::Int,
    use_trace::Bool,
    first_len::Int,
    eq_first::Bool,
    vs_best::Int,
)::Tuple{Int,Bool,Int,Bool}
    return trace_bfs_step!(
        cur_trace,
        first_trace,
        best_trace,
        depth,
        cells,
        trace,
        step_idx,
        use_trace,
        first_len,
        eq_first,
        vs_best,
    )
end

@inline function ensure_schreier_sims!(
    workspace::DirectedCanonicalizationWorkspace
)::DirectedSchreierSimsScratch
    if isempty(workspace.schreier_sims)
        s = DirectedSchreierSimsScratch()
        push!(workspace.schreier_sims, s)
        return s
    end
    return @inbounds workspace.schreier_sims[1]
end

@inline function queue_gather_undirected_singleton!(
    lab::Vector{Int},
    pos::Vector{Int},
    vstart::Vector{Int},
    cend::Vector{Int},
    ctouched::Vector{Int},
    tcells::Vector{Int},
    out_offsets::Vector{Int},
    out_targets::Vector{Int},
    v::Int,
)::Tuple{Int,Int}
    cell_count = 0
    first_cstart = 0
    @inbounds for edge in out_offsets[v]:(out_offsets[v + 1] - 1)
        u = out_targets[edge]
        cstart = vstart[u]
        iszero(cstart) && continue
        cstop = cend[cstart]
        cnt = ctouched[cstart]
        if iszero(cnt)
            if iszero(cell_count)
                first_cstart = cstart
                cell_count = 1
            else
                cell_count == 1 && (tcells[1] = first_cstart)
                cell_count += 1
                tcells[cell_count] = cstart
            end
        end
        back = cstop - cnt
        from = pos[u]
        if from != back
            other = lab[back]
            lab[from] = other
            pos[other] = from
            lab[back] = u
            pos[u] = back
        end
        ctouched[cstart] = cnt + 1
    end
    return (cell_count, first_cstart)
end

@inline function queue_apply_undirected_cell!(
    lab::Vector{Int},
    vstart::Vector{Int},
    cend::Vector{Int},
    ctouched::Vector{Int},
    ustart::Vector{Int},
    umid::Vector{Int},
    ustop::Vector{Int},
    acts::Vector{Int},
    actc::Vector{Int},
    in_q::Vector{UInt8},
    cstart::Int,
    is_root::Bool,
    utop::Int,
    ns::Int,
    tail::Int,
    rhash::UInt64,
    ::Val{ENQUEUE},
)::Tuple{Bool,Int,Int,Int,UInt64} where {ENQUEUE}
    @inbounds begin
        cnt = ctouched[cstart]
        ctouched[cstart] = 0
        cstop = cend[cstart]
        cnt == cstop - cstart + 1 && return (false, utop, ns, tail, rhash)
        mid = cstop - cnt + 1
        if cnt == 1
            vstart[lab[cstop]] = 0
        else
            for p in mid:cstop
                vstart[lab[p]] = mid
            end
        end
        mid - 1 == cstart && (vstart[lab[cstart]] = 0)
        was_queued = ENQUEUE ? !iszero(in_q[cstart]) : false
        cend[cstart] = mid - 1
        cend[mid] = cstop
        if !is_root
            utop += 1
            ustart[utop] = cstart
            umid[utop] = mid
            ustop[utop] = cstop
            rhash =
                (
                    rhash ⊻ ((cstart % UInt64) << 42) ⊻ ((mid % UInt64) << 21) ⊻
                    (cstop % UInt64)
                ) * 0x100000001b3
        end
        if ENQUEUE
            if was_queued
                if mid - 1 == cstart
                    in_q[cstart] = 0x00
                    ns += 1
                    acts[ns] = cstart
                end
                if mid == cstop
                    ns += 1
                    acts[ns] = mid
                else
                    tail += 1
                    actc[tail] = mid
                    in_q[mid] = 0x01
                end
            elseif mid - cstart < cnt
                if mid - 1 == cstart
                    ns += 1
                    acts[ns] = cstart
                else
                    tail += 1
                    actc[tail] = cstart
                    in_q[cstart] = 0x01
                end
            else
                if mid == cstop
                    ns += 1
                    acts[ns] = mid
                else
                    tail += 1
                    actc[tail] = mid
                    in_q[mid] = 0x01
                end
            end
        end
        return (true, utop, ns, tail, rhash)
    end
end

@inline function queue_individualize!(
    scratch::DirectedQueueRefinementScratch,
    target_start::Int,
    chosen::Int,
    n::Int,
    init_queue::Bool,
)::Nothing
    @inbounds begin
        stop = scratch.cell_end[target_start]
        other = scratch.position[chosen]
        last_v = scratch.lab[stop]
        scratch.lab[other] = last_v
        scratch.lab[stop] = chosen
        scratch.position[last_v] = other
        scratch.position[chosen] = stop
        queue_record_split!(scratch, target_start, stop, stop)
        scratch.cell_end[target_start] = stop - 1
        scratch.cell_end[stop] = stop
        scratch.vertex_start[chosen] = 0
        stop - 1 == target_start && (scratch.vertex_start[scratch.lab[target_start]] = 0)
        if init_queue
            queue_clear!(scratch, n)
            scratch.active_singletons[1] = stop
            scratch.act_sing_top[] = 1
        end
    end
    return nothing
end

# Runs the 2-queue equitable refinement loop with runtime `is_root`, `do_trace`, and `do_bp`
# flags (single specialization for low compile latency). For simple symmetric graphs, the
# singleton splitter is inlined directly into the drain loop so all scratch array pointers
# and stack/undo counters stay in registers.
@noinline function queue_drain_simple_undirected!(
    workspace::DirectedCanonicalizationWorkspace,
    scratch::DirectedQueueRefinementScratch,
    rows::DirectedSparseRows,
    n::Int,
    cells::Int,
    depth::Int,
    is_root::Bool,
    do_trace::Bool,
    do_bp::Bool,
    ss::DirectedSchreierSimsScratch,
    probe_vs_best::Bool,
)::Tuple{Int,UInt64,Int,Bool,Int,Bool,Bool}
    trace = UInt64(0xcbf29ce484222325)
    use_trace = do_trace && (workspace.has_best || probe_vs_best)
    find_canon = do_trace && workspace.find_canonical
    eq_first = use_trace && !probe_vs_best && @inbounds workspace.equal_first[depth - 1]
    vs_best = if probe_vs_best
        0
    elseif use_trace && find_canon
        @inbounds workspace.versus_best[depth - 1]
    else
        1
    end
    tb = workspace.trace_bfs
    first_len = use_trace && !probe_vs_best ? (@inbounds tb.first_trace_len[depth]) : 0
    cur_trace = tb.cur_trace
    first_trace = tb.first_trace
    best_trace = tb.best_trace
    step_idx = 0
    aborted = false
    bp_ok = do_bp
    acts = scratch.active_singletons
    actc = scratch.active_cells
    in_q = scratch.in_queue
    cend = scratch.cell_end
    lab = scratch.lab
    pos = scratch.position
    vstart = scratch.vertex_start
    ctouched = scratch.cell_touched
    tcells = scratch.touched_cells
    out_offsets = rows.out_offsets
    out_targets = rows.out_targets
    ustart = scratch.undo_start
    umid = scratch.undo_mid
    ustop = scratch.undo_stop
    ns = scratch.act_sing_top[]
    tail = scratch.act_cell_tail[]
    head = scratch.act_cell_head[]
    utop = scratch.undo_top[]
    @inbounds while cells < n
        if ns > 0
            start = acts[ns]
            ns -= 1
            cell_count, first_cstart = queue_gather_undirected_singleton!(
                lab,
                pos,
                vstart,
                cend,
                ctouched,
                tcells,
                out_offsets,
                out_targets,
                lab[start],
            )
            iszero(cell_count) && continue
            delta = 0
            rhash = UInt64(0)
            if cell_count == 1
                did, utop, ns, tail, rhash = queue_apply_undirected_cell!(
                    lab,
                    vstart,
                    cend,
                    ctouched,
                    ustart,
                    umid,
                    ustop,
                    acts,
                    actc,
                    in_q,
                    first_cstart,
                    is_root,
                    utop,
                    ns,
                    tail,
                    rhash,
                    Val(true),
                )
                delta = Int(did)
            else
                queue_sort_touched_cells!(tcells, cell_count)
                for ci in 1:cell_count
                    did, utop, ns, tail, rhash = queue_apply_undirected_cell!(
                        lab,
                        vstart,
                        cend,
                        ctouched,
                        ustart,
                        umid,
                        ustop,
                        acts,
                        actc,
                        in_q,
                        tcells[ci],
                        is_root,
                        utop,
                        ns,
                        tail,
                        rhash,
                        Val(true),
                    )
                    delta += Int(did)
                end
            end
            cells += delta
            if !is_root && delta > 0
                trace = (trace ⊻ rhash ⊻ (start % UInt64)) * 0x100000001b3
                if do_bp && bp_ok
                    bp_ok = blueprint_record!(ss, start, cells)
                end
                if do_trace
                    step_idx, eq_first, vs_best, aborted = queue_trace_step!(
                        cur_trace,
                        first_trace,
                        best_trace,
                        depth,
                        cells,
                        trace,
                        step_idx,
                        use_trace,
                        first_len,
                        eq_first,
                        vs_best,
                    )
                    aborted && break
                end
            end
        else
            head > tail && break
            start = actc[head]
            head += 1
            in_q[start] == 0x01 || continue
            in_q[start] = 0x00
            scratch.act_sing_top[] = ns
            scratch.act_cell_head[] = head
            scratch.act_cell_tail[] = tail
            is_root || (scratch.undo_top[]=utop; scratch.round_hash[]=UInt64(0))
            stop = cend[start]
            delta = if stop == start + 1
                queue_split_pair_undirected!(scratch, rows, start, is_root)
            else
                queue_split_general!(scratch, rows, start, is_root)
            end
            ns = scratch.act_sing_top[]
            tail = scratch.act_cell_tail[]
            is_root || (utop = scratch.undo_top[])
            cells += delta
            if !is_root && delta > 0
                trace = (trace ⊻ scratch.round_hash[] ⊻ (start % UInt64)) * 0x100000001b3
                if do_bp && bp_ok
                    bp_ok = blueprint_record!(ss, -start, cells)
                end
                if do_trace
                    step_idx, eq_first, vs_best, aborted = queue_trace_step!(
                        cur_trace,
                        first_trace,
                        best_trace,
                        depth,
                        cells,
                        trace,
                        step_idx,
                        use_trace,
                        first_len,
                        eq_first,
                        vs_best,
                    )
                    aborted && break
                end
            end
        end
    end
    scratch.act_sing_top[] = ns
    scratch.act_cell_head[] = head
    scratch.act_cell_tail[] = tail
    is_root || (scratch.undo_top[] = utop)
    if do_trace && aborted
        queue_clear!(scratch, n)
    end
    return (cells, trace, step_idx, eq_first, vs_best, aborted, bp_ok)
end

@noinline function queue_drain_general!(
    workspace::DirectedCanonicalizationWorkspace,
    scratch::DirectedQueueRefinementScratch,
    rows::DirectedSparseRows,
    n::Int,
    cells::Int,
    depth::Int,
    is_root::Bool,
    do_trace::Bool,
    do_bp::Bool,
    ss::DirectedSchreierSimsScratch,
    probe_vs_best::Bool,
)::Tuple{Int,UInt64,Int,Bool,Int,Bool,Bool}
    trace = UInt64(0xcbf29ce484222325)
    use_trace = do_trace && (workspace.has_best || probe_vs_best)
    find_canon = do_trace && workspace.find_canonical
    eq_first = use_trace && !probe_vs_best && @inbounds workspace.equal_first[depth - 1]
    vs_best = if probe_vs_best
        0
    elseif use_trace && find_canon
        @inbounds workspace.versus_best[depth - 1]
    else
        1
    end
    tb = workspace.trace_bfs
    first_len = use_trace && !probe_vs_best ? (@inbounds tb.first_trace_len[depth]) : 0
    cur_trace = tb.cur_trace
    first_trace = tb.first_trace
    best_trace = tb.best_trace
    step_idx = 0
    aborted = false
    bp_ok = do_bp
    acts = scratch.active_singletons
    actc = scratch.active_cells
    in_q = scratch.in_queue
    simple = rows.simple
    @inbounds while cells < n
        ns = scratch.act_sing_top[]
        if ns > 0
            start = acts[ns]
            scratch.act_sing_top[] = ns - 1
            is_root || (scratch.round_hash[] = UInt64(0))
            delta = if simple
                queue_split_singleton_directed!(scratch, rows, start, is_root)
            else
                queue_split_general!(scratch, rows, start, is_root)
            end
            cells += delta
            if !is_root && delta > 0
                trace = (trace ⊻ scratch.round_hash[] ⊻ (start % UInt64)) * 0x100000001b3
                if do_bp && bp_ok
                    bp_ok = blueprint_record!(ss, start, cells)
                end
                if do_trace
                    step_idx, eq_first, vs_best, aborted = queue_trace_step!(
                        cur_trace,
                        first_trace,
                        best_trace,
                        depth,
                        cells,
                        trace,
                        step_idx,
                        use_trace,
                        first_len,
                        eq_first,
                        vs_best,
                    )
                    aborted && break
                end
            end
        else
            head = scratch.act_cell_head[]
            head > scratch.act_cell_tail[] && break
            start = actc[head]
            scratch.act_cell_head[] = head + 1
            in_q[start] == 0x01 || continue
            in_q[start] = 0x00
            is_root || (scratch.round_hash[] = UInt64(0))
            delta = queue_split_general!(scratch, rows, start, is_root)
            cells += delta
            if !is_root && delta > 0
                trace = (trace ⊻ scratch.round_hash[] ⊻ (start % UInt64)) * 0x100000001b3
                if do_bp && bp_ok
                    bp_ok = blueprint_record!(ss, -start, cells)
                end
                if do_trace
                    step_idx, eq_first, vs_best, aborted = queue_trace_step!(
                        cur_trace,
                        first_trace,
                        best_trace,
                        depth,
                        cells,
                        trace,
                        step_idx,
                        use_trace,
                        first_len,
                        eq_first,
                        vs_best,
                    )
                    aborted && break
                end
            end
        end
    end
    if do_trace && aborted
        queue_clear!(scratch, n)
    end
    return (cells, trace, step_idx, eq_first, vs_best, aborted, bp_ok)
end

function queue_drain!(
    workspace::DirectedCanonicalizationWorkspace,
    scratch::DirectedQueueRefinementScratch,
    rows::DirectedSparseRows,
    n::Int,
    cells::Int,
    depth::Int,
    is_root::Bool,
    do_trace::Bool,
    do_bp::Bool,
    ss::DirectedSchreierSimsScratch,
    probe_vs_best::Bool=false,
)::Tuple{Int,UInt64,Int,Bool,Int,Bool,Bool}
    if rows.simple && rows.symmetric
        return queue_drain_simple_undirected!(
            workspace,
            scratch,
            rows,
            n,
            cells,
            depth,
            is_root,
            do_trace,
            do_bp,
            ss,
            probe_vs_best,
        )
    end
    return queue_drain_general!(
        workspace,
        scratch,
        rows,
        n,
        cells,
        depth,
        is_root,
        do_trace,
        do_bp,
        ss,
        probe_vs_best,
    )
end

# Replays the first-path splitter blueprint for `depth` during a Schreier-Sims walk without
# active-queue push/pop bookkeeping, aborting immediately on any `cells` mismatch.
function queue_replay_blueprint!(
    workspace::DirectedCanonicalizationWorkspace,
    scratch::DirectedQueueRefinementScratch,
    rows::DirectedSparseRows,
    ss::DirectedSchreierSimsScratch,
    n::Int,
    depth::Int,
    target_start::Int,
)::Tuple{Int,Bool}
    @inbounds scratch.undo_mark[depth] = scratch.undo_top[]
    @inbounds scratch.cells_stack[depth] = scratch.num_cells[]
    queue_individualize!(
        scratch, target_start, @inbounds(workspace.current_path[depth - 1]), n, false
    )
    cells = scratch.num_cells[] + 1
    trace = UInt64(0xcbf29ce484222325)
    bp_lo = @inbounds ss.bp_level_off[depth] + 1
    bp_hi = @inbounds ss.bp_level_off[depth + 1]
    bp_splitter = ss.bp_splitter
    bp_cells = ss.bp_cells_after
    lab = scratch.lab
    pos = scratch.position
    vstart = scratch.vertex_start
    cend = scratch.cell_end
    ctouched = scratch.cell_touched
    tcells = scratch.touched_cells
    out_offsets = rows.out_offsets
    out_targets = rows.out_targets
    ustart = scratch.undo_start
    umid = scratch.undo_mid
    ustop = scratch.undo_stop
    acts = scratch.active_singletons
    actc = scratch.active_cells
    in_q = scratch.in_queue
    utop = scratch.undo_top[]
    simple = rows.simple
    symmetric = rows.symmetric
    dirty_queue = false
    mismatch = false

    @inbounds for k in bp_lo:bp_hi
        enc = bp_splitter[k]
        exp_cells = bp_cells[k]
        if enc > 0
            start = enc
            if !iszero(vstart[lab[start]])
                mismatch = true
                break
            end
            if simple && symmetric
                cell_count, first_cstart = queue_gather_undirected_singleton!(
                    lab,
                    pos,
                    vstart,
                    cend,
                    ctouched,
                    tcells,
                    out_offsets,
                    out_targets,
                    lab[start],
                )
                if iszero(cell_count)
                    mismatch = true
                    break
                end
                delta = 0
                rhash = UInt64(0)
                if cell_count == 1
                    did, utop, _, _, rhash = queue_apply_undirected_cell!(
                        lab,
                        vstart,
                        cend,
                        ctouched,
                        ustart,
                        umid,
                        ustop,
                        acts,
                        actc,
                        in_q,
                        first_cstart,
                        false,
                        utop,
                        0,
                        0,
                        rhash,
                        Val(false),
                    )
                    if !did
                        mismatch = true
                        break
                    end
                    delta = 1
                else
                    queue_sort_touched_cells!(tcells, cell_count)
                    for ci in 1:cell_count
                        did, utop, _, _, rhash = queue_apply_undirected_cell!(
                            lab,
                            vstart,
                            cend,
                            ctouched,
                            ustart,
                            umid,
                            ustop,
                            acts,
                            actc,
                            in_q,
                            tcells[ci],
                            false,
                            utop,
                            0,
                            0,
                            rhash,
                            Val(false),
                        )
                        delta += Int(did)
                    end
                end
                cells += delta
                if delta > 0
                    trace = (trace ⊻ rhash ⊻ (start % UInt64)) * 0x100000001b3
                end
            else
                if !dirty_queue
                    queue_clear!(scratch, n)
                    dirty_queue = true
                end
                scratch.undo_top[] = utop
                scratch.round_hash[] = UInt64(0)
                delta = if simple
                    queue_split_singleton_directed!(scratch, rows, start, false)
                else
                    queue_split_general!(scratch, rows, start, false)
                end
                utop = scratch.undo_top[]
                cells += delta
                if delta > 0
                    trace =
                        (trace ⊻ scratch.round_hash[] ⊻ (start % UInt64)) * 0x100000001b3
                end
            end
        else
            start = -enc
            if vstart[lab[start]] != start
                mismatch = true
                break
            end
            if !dirty_queue
                queue_clear!(scratch, n)
                dirty_queue = true
            end
            scratch.undo_top[] = utop
            scratch.round_hash[] = UInt64(0)
            stop_c = cend[start]
            delta = if simple && symmetric && stop_c == start + 1
                queue_split_pair_undirected!(scratch, rows, start, false)
            else
                queue_split_general!(scratch, rows, start, false)
            end
            utop = scratch.undo_top[]
            cells += delta
            if delta > 0
                trace = (trace ⊻ scratch.round_hash[] ⊻ (start % UInt64)) * 0x100000001b3
            end
        end
        if cells != exp_cells
            mismatch = true
            break
        end
    end

    scratch.undo_top[] = utop
    scratch.num_cells[] = cells
    dirty_queue && queue_clear!(scratch, n)
    if mismatch
        return (~(@inbounds workspace.first_codes[depth]), false)
    end
    code_u = pack_node_code(cells, (trace ⊻ (cells % UInt64)) * 0x100000001b3)
    code = reinterpret(Int, code_u)
    scratch.code[] = code
    return (code, cells == n)
end

# Refines the ordered partition in `scratch` in place to an equitable one with a splitter
# queue. At `depth == 1`, initializes from `workspace.root_colors`; at `depth > 1`,
# individualizes `workspace.current_path[depth - 1]` inside the parent's target cell
# starting at `target_start` and logs every split for O(splits) backtracking.
function queue_refine!(
    workspace::DirectedCanonicalizationWorkspace,
    scratch::DirectedQueueRefinementScratch,
    rows::DirectedSparseRows,
    n::Int,
    depth::Int,
    target_start::Int,
    compute_target::Bool=true,
    record_trace::Bool=compute_target,
    probe_vs_best::Bool=false,
)::Nothing
    scratch.comp_count[] = 0
    if iszero(n)
        scratch.target[] = 0
        scratch.code[] = 0
        return nothing
    end
    is_root = depth == 1
    skip_queue = false
    if is_root || iszero(target_start)
        root_colors = workspace.root_colors
        num_colors = 0
        @inbounds for vertex in 1:n
            color = root_colors[vertex]
            color > num_colors && (num_colors = color)
        end
        queue_clear!(scratch, n)
        scratch.undo_top[] = 0
        lab = scratch.lab
        pos = scratch.position
        vstart = scratch.vertex_start
        cend = scratch.cell_end
        if num_colors == 1 && rows.simple && rows.symmetric && n > 1
            out_offsets = rows.out_offsets
            min_deg = @inbounds out_offsets[2] - out_offsets[1]
            max_deg = min_deg
            @inbounds for v in 2:n
                d = out_offsets[v + 1] - out_offsets[v]
                d < min_deg && (min_deg = d)
                d > max_deg && (max_deg = d)
            end
            if min_deg == max_deg
                @inbounds for v in 1:n
                    lab[v] = v
                    pos[v] = v
                    vstart[v] = 1
                end
                @inbounds cend[1] = n
                cells = 1
                skip_queue = true
            else
                # Fused counting sort by vertex degree directly into `lab[1:n]`, omitting
                # degree-0 vertices (no edges) and the largest positive-degree cell.
                span = max_deg - min_deg + 1
                bcounts = scratch.bucket_counts
                @inbounds for b in 1:span
                    bcounts[b] = 0
                end
                @inbounds for v in 1:n
                    bcounts[out_offsets[v + 1] - out_offsets[v] - min_deg + 1] += 1
                end
                cells = 0
                acc = 1
                largest_start = 0
                largest_size = 0
                @inbounds for b in 1:span
                    c = bcounts[b]
                    iszero(c) && continue
                    cells += 1
                    cend[acc] = acc + c - 1
                    bcounts[b] = acc
                    if !(b == 1 && iszero(min_deg)) && c > largest_size
                        largest_start = acc
                        largest_size = c
                    end
                    acc += c
                end
                @inbounds for v in 1:n
                    b = out_offsets[v + 1] - out_offsets[v] - min_deg + 1
                    p = bcounts[b]
                    bcounts[b] = p + 1
                    lab[p] = v
                    pos[v] = p
                end
                p = 1
                skip_zero = iszero(min_deg)
                @inbounds while p <= n
                    stop = cend[p]
                    if p == stop
                        vstart[lab[p]] = 0
                    else
                        for idx in p:stop
                            vstart[lab[idx]] = p
                        end
                    end
                    if !(skip_zero && p == 1) && p != largest_start
                        queue_push!(scratch, p, p == stop)
                    end
                    p = stop + 1
                end
            end
        else
            counts = workspace.cell_counts
            @inbounds for color in 1:num_colors
                counts[color] = 0
            end
            @inbounds for vertex in 1:n
                counts[root_colors[vertex]] += 1
            end
            position = 1
            @inbounds for color in 1:num_colors
                scratch.splitter[color] = position
                scratch.cursor[color] = position
                cend[position] = position + counts[color] - 1
                position += counts[color]
            end
            @inbounds for vertex in 1:n
                color = root_colors[vertex]
                cstart = scratch.splitter[color]
                vstart[vertex] = counts[color] == 1 ? 0 : cstart
                pos_v = scratch.cursor[color]
                lab[pos_v] = vertex
                pos[vertex] = pos_v
                scratch.cursor[color] = pos_v + 1
            end
            cells = num_colors
            if num_colors == 1 && rows.simple && n > 1
                d0_out = @inbounds rows.out_offsets[2] - rows.out_offsets[1]
                d0_in = @inbounds rows.in_offsets[2] - rows.in_offsets[1]
                regular = true
                @inbounds for v in 2:n
                    if rows.out_offsets[v + 1] - rows.out_offsets[v] != d0_out ||
                        rows.in_offsets[v + 1] - rows.in_offsets[v] != d0_in
                        regular = false
                        break
                    end
                end
                skip_queue = regular
            end
            if !skip_queue
                @inbounds for color in 1:num_colors
                    cstart = scratch.splitter[color]
                    queue_push!(scratch, cstart, cend[cstart] == cstart)
                end
            end
        end
    else
        @inbounds scratch.undo_mark[depth] = scratch.undo_top[]
        @inbounds scratch.cells_stack[depth] = scratch.num_cells[]
        queue_individualize!(
            scratch, target_start, @inbounds(workspace.current_path[depth - 1]), n, true
        )
        cells = scratch.num_cells[] + 1
    end
    trace = UInt64(0xcbf29ce484222325)
    do_trace = record_trace && 2 <= depth <= TRACE_MAX_DEPTH && !iszero(target_start)
    do_bp = compute_target && !workspace.has_best && !is_root && !iszero(target_start)
    step_idx = 0
    eq_first =
        do_trace &&
        !probe_vs_best &&
        workspace.has_best &&
        @inbounds workspace.equal_first[depth - 1]
    vs_best = if probe_vs_best
        0
    elseif do_trace && workspace.has_best && workspace.find_canonical
        @inbounds workspace.versus_best[depth - 1]
    else
        1
    end
    aborted = false
    if !skip_queue
        ss = ensure_schreier_sims!(workspace)
        bp_start = 0
        if !is_root && do_bp
            depth == 2 && (ss.bp_len = 0)
            if length(ss.bp_level_off) < depth + 1
                old_len = length(ss.bp_active)
                new_cap = max(depth + 1, 64, 2 * length(ss.bp_level_off))
                resize!(ss.bp_level_off, new_cap)
                resize!(ss.bp_active, new_cap)
                fill!(view(ss.bp_active, (old_len + 1):new_cap), false)
            end
            bp_start = ss.bp_len
            @inbounds ss.bp_level_off[depth] = bp_start
            @inbounds ss.bp_active[depth] = false
        end
        cells, trace, step_idx, eq_first, vs_best, aborted, bp_ok = queue_drain!(
            workspace,
            scratch,
            rows,
            n,
            cells,
            depth,
            is_root,
            !is_root && do_trace,
            !is_root && do_bp,
            ss,
            !is_root && !do_bp && do_trace && probe_vs_best,
        )
        if !is_root && do_bp && bp_ok && ss.bp_len > bp_start
            @inbounds ss.bp_level_off[depth + 1] = ss.bp_len
            @inbounds ss.bp_active[depth] = true
        end
    end
    tb = workspace.trace_bfs
    if aborted
        tb.active = true
        tb.aborted = true
        scratch.target[] = 0
        return nothing
    end
    scratch.num_cells[] = cells
    code_u = pack_node_code(cells, (trace ⊻ (cells % UInt64)) * 0x100000001b3)
    scratch.code[] = reinterpret(Int, code_u)
    if do_trace
        first_len = probe_vs_best ? 0 : (@inbounds tb.first_trace_len[depth])
        if trace_bfs_finalize!(
            tb,
            depth,
            step_idx,
            code_u,
            workspace.has_best || probe_vs_best,
            first_len,
            eq_first,
            vs_best,
        )
            scratch.target[] = 0
            return nothing
        end
    end

    if cells == n || !compute_target
        scratch.target[] = 0
    else
        target = 0
        target_size = typemax(Int)
        ns_count = 0
        pos = 1
        ns_cells = scratch.touched_cells
        cend = scratch.cell_end
        @inbounds while pos <= n
            stop = cend[pos]
            size = stop - pos + 1
            if size > 1
                ns_count += 1
                ns_cells[ns_count] = pos
                if size < target_size
                    target = pos
                    target_size = size
                end
            end
            pos = stop + 1
        end
        if target != 0 &&
            depth <= 100 &&
            ns_count > 1 &&
            (
                rows.simple || (
                    rows.edge_colored &&
                    (rows.symmetric ? rows.max_label <= 4 : rows.max_label <= 2)
                )
            )
            target, num_comps = queue_best_cell_and_components!(
                scratch, rows, ns_cells, ns_count
            )
            if num_comps >= 2
                scratch.comp_count[] = num_comps
                scratch.comp_ns_count[] = ns_count
                copyto!(scratch.comp_ns_cells, 1, ns_cells, 1, ns_count)
            end
        end
        scratch.target[] = target
    end
    return nothing
end

# Queue-refinement functor and twin test (defined before `dynamic_components.jl`).
struct DirectedQueueRefine
    scratch::DirectedQueueRefinementScratch
    rows::DirectedSparseRows
end

@inline function directed_bit(bits::Vector{UInt64}, row::Int, words::Int, vertex::Int)::Bool
    @inbounds return !iszero(
        bits[(row - 1) * words + ((vertex - 1) >> 6) + 1] &
        (UInt64(1) << ((vertex - 1) & 63)),
    )
end

# Exact twins on a graph with neighbor bits: outside `left` and `right` their rows of bits
# agree, and the four entries between them match under the swap.
function directed_bit_twins(rows::DirectedSparseRows, left::Int, right::Int)::Bool
    ensure_row_bits!(rows)
    words = rows.words
    directed_bit(rows.out_bits, left, words, left) ==
    directed_bit(rows.out_bits, right, words, right) || return false
    directed_bit(rows.out_bits, left, words, right) ==
    directed_bit(rows.out_bits, right, words, left) || return false
    left_word = ((left - 1) >> 6) + 1
    right_word = ((right - 1) >> 6) + 1
    left_bit = UInt64(1) << ((left - 1) & 63)
    right_bit = UInt64(1) << ((right - 1) & 63)
    left_offset = (left - 1) * words
    right_offset = (right - 1) * words
    symmetric = rows.symmetric
    @inbounds for word in 1:words
        mask = ~(
            (word == left_word ? left_bit : UInt64(0)) |
            (word == right_word ? right_bit : UInt64(0))
        )
        rows.out_bits[left_offset + word] & mask ==
        rows.out_bits[right_offset + word] & mask || return false
        symmetric ||
            rows.in_bits[left_offset + word] & mask ==
            rows.in_bits[right_offset + word] & mask ||
            return false
    end
    return true
end

function directed_twins(refine::DirectedQueueRefine, left::Int, right::Int)::Bool
    rows = refine.rows
    rows.bits && return directed_bit_twins(rows, left, right)
    row = refine.scratch.row_current
    left_out = rows.out_offsets[left]:(rows.out_offsets[left + 1] - 1)
    right_out = rows.out_offsets[right]:(rows.out_offsets[right + 1] - 1)
    length(left_out) == length(right_out) || return false
    simple = rows.simple
    @inbounds for edge in right_out
        row[rows.out_targets[edge]] = simple ? 1 : rows.out_weights[edge]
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
        if row[swapped] != (simple ? 1 : rows.out_weights[edge])
            twins = false
            break
        end
    end
    @inbounds for edge in right_out
        row[rows.out_targets[edge]] = 0
    end
    twins || return false
    rows.symmetric && return true
    # Columns from the other vertices: the weights into `left` and into `right` agree.
    left_in = rows.in_offsets[left]:(rows.in_offsets[left + 1] - 1)
    right_in = rows.in_offsets[right]:(rows.in_offsets[right + 1] - 1)
    outside = 0
    @inbounds for edge in right_in
        source = rows.in_sources[edge]
        (source == left || source == right) && continue
        row[source] = simple ? 1 : rows.in_weights[edge]
        outside += 1
    end
    @inbounds for edge in left_in
        source = rows.in_sources[edge]
        (source == left || source == right) && continue
        if row[source] != (simple ? 1 : rows.in_weights[edge])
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

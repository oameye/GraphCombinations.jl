# --- Splitter-queue scratch, cell operations, and edge-update functors ---

# Reusable per-nesting-level search frame for recursive dynamic component decomposition
# (all concrete fields, lazily allocated once and reused for 0 B warmed allocations).
mutable struct ComponentSearchFrame
    verts::Vector{Int}
    slots::Vector{Int}
    orig_starts::Vector{Int}
    orig_stops::Vector{Int}
    first_lab::Vector{Int}
    best_lab::Vector{Int}
    cur_lab::Vector{Int}
    first_path::Vector{Int}
    best_path::Vector{Int}
    cur_path::Vector{Int}
    first_codes::Vector{Int}
    best_codes::Vector{Int}
    cur_codes::Vector{Int}
    equal_first::Vector{Bool}
    versus_best::Vector{Int}
    orbit_parent::Vector{Int}
    local_orbits::Vector{Int}
    depth_cap::Int
    local_ready::Vector{Bool}
    node_on_first::Vector{Bool}
    target_members::Vector{Int}
    target_offsets::Vector{Int}
    undo_mark::Vector{Int}
    cells_stack::Vector{Int}
    ns_buf::Vector{Int}
    order_factors::Vector{Int}
    first_leaf_depth::Int
    first_leaf_composite::Bool
    best_leaf_depth::Int
    best_leaf_composite::Bool
    has_best::Bool
    order::Int
    order_overflowed::Bool
end

function ComponentSearchFrame()
    return ComponentSearchFrame(
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Bool[],
        Int[],
        Int[],
        Int[],
        0,
        Bool[],
        Bool[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        0,
        false,
        0,
        false,
        false,
        1,
        false,
    )
end

"""
Scratch for `canonicalize_directed_queue!` on graphs with at most `capacity` vertices: sparse
rows for dense input, the ordered partition as positions and cells, splitter keys and the
queue.
"""
struct DirectedQueueRefinementScratch
    rows::DirectedSparseRows
    # `lab[position]` is a vertex; the cell starting at `start` ends at `cell_end[start]`.
    lab::Vector{Int}
    # Undo log of splits `(undo_start[k], undo_mid[k], undo_stop[k])` along the active DFS path:
    # vertices in `undo_mid[k]:undo_stop[k]` moved out of cell `undo_start[k]`.
    undo_start::Vector{Int}
    undo_mid::Vector{Int}
    undo_stop::Vector{Int}
    undo_mark::Vector{Int}
    cells_stack::Vector{Int}
    undo_top::Base.RefValue{Int}
    num_cells::Base.RefValue{Int}
    position::Vector{Int}
    vertex_start::Vector{Int}
    cell_end::Vector{Int}
    # Compact 2-queue splitter structure: `active_singletons` is a LIFO stack drained before
    # `active_cells`, which is a FIFO queue preserving BFS wave order. `in_queue[start]` is
    # `0x00` (not queued), `0x01` (in `active_cells`), or `0x02` (in `active_singletons`).
    active_singletons::Vector{Int}
    active_cells::Vector{Int}
    in_queue::Vector{UInt8}
    act_sing_top::Base.RefValue{Int}
    act_cell_head::Base.RefValue{Int}
    act_cell_tail::Base.RefValue{Int}
    cursor::Vector{Int}
    splitter::Vector{Int}
    keys::Vector{Int}
    touched::Vector{Int}
    touched_cells::Vector{Int}
    # Touched members of a cell, by its start.
    cell_touched::Vector{Int}
    cell_marked::Vector{Bool}
    sort_scratch::Vector{Int}
    bucket_counts::Vector{Int}
    splitter_bits::Vector{UInt64}
    # Rows of two leaves' images, zero between uses, and the positions of a reference leaf.
    row_current::Vector{Int}
    row_reference::Vector{Int}
    reference_position::Vector{Int}
    # The target cell of the last refined partition, as `_directed_workspace_target_color!`.
    target::Base.RefValue{Int}
    # The node code of the last refined partition: its trace and cell sizes, hashed.
    code::Base.RefValue{Int}
    # Commutative split accumulator for the current splitter round.
    round_hash::Base.RefValue{UInt64}
    # Dynamic component decomposition scratch (0 B warmed).
    comp_count::Base.RefValue{Int}
    comp_ns_count::Base.RefValue{Int}
    comp_ns_cells::Vector{Int}
    comp_parent::Vector{Int}
    comp_vcount::Vector{Int}
    comp_mincell::Vector{Int}
    comp_roots::Vector{Int}
    comp_id_map::Vector{Int}
    comp_cell_stack::Vector{Int}
    comp_off_stack::Vector{Int}
    comp_cnt_stack::Vector{Int}
    comp_v_stack::Vector{Int}
    comp_in::Vector{Int}
    comp_label::Vector{Int}
    comp_same_label::Vector{Bool}
    comp_frames::Vector{ComponentSearchFrame}
end

function DirectedQueueRefinementScratch(capacity::Integer)
    n = Int(capacity)
    n >= 0 || throw(ArgumentError("capacity must be non-negative."))
    words = cld(n, 64)
    # The rows serve only dense input; their edge storage grows when that first needs it.
    return DirectedQueueRefinementScratch(
        DirectedSparseRows(n, 0),
        allocate_zeros(Int, n),
        allocate_zeros(Int, max(n, 1)),
        allocate_zeros(Int, max(n, 1)),
        allocate_zeros(Int, max(n, 1)),
        allocate_zeros(Int, n + 2),
        allocate_zeros(Int, n + 2),
        Ref(0),
        Ref(0),
        allocate_zeros(Int, n),
        allocate_zeros(Int, n),
        allocate_zeros(Int, n),
        allocate_zeros(Int, max(n, 1)),
        allocate_zeros(Int, 2 * max(n, 1)),
        allocate_zeros(UInt8, max(n, 1)),
        Ref(0),
        Ref(1),
        Ref(0),
        allocate_zeros(Int, n),
        allocate_zeros(Int, n),
        allocate_zeros(Int, n),
        allocate_zeros(Int, n),
        allocate_zeros(Int, n),
        allocate_zeros(Int, n),
        allocate_zeros(Bool, n),
        allocate_zeros(Int, n),
        allocate_zeros(Int, max(n + 1, 256)),
        allocate_zeros(UInt64, words),
        allocate_zeros(Int, n),
        allocate_zeros(Int, n),
        allocate_zeros(Int, n),
        Ref(0),
        Ref(0),
        Ref(UInt64(0)),
        Ref(0),
        Ref(0),
        allocate_zeros(Int, n),
        allocate_zeros(Int, n),
        allocate_zeros(Int, n),
        allocate_zeros(Int, n),
        allocate_zeros(Int, n),
        allocate_zeros(Int, n),
        Int[],
        Int[],
        Int[],
        Int[],
        allocate_zeros(Int, n),
        allocate_zeros(Int, n),
        allocate_zeros(Bool, n),
        ComponentSearchFrame[],
    )
end

# `_write_directed_buffer!` from the sparse out-rows: the canonical image is cleared and its
# edges are scattered.
function queue_write_buffer!(
    buffer::DirectedCanonicalizationBuffer,
    rows::DirectedSparseRows,
    n::Int,
    best_inverse_mapping::Vector{Int},
    automorphism_order::Int,
    compute_inverse::Bool=true,
)::Nothing
    iszero(n) || copyto!(buffer.canonical_to_old, 1, best_inverse_mapping, 1, n)
    if compute_inverse
        @inbounds for canonical_vertex in 1:n
            buffer.old_to_canonical[best_inverse_mapping[canonical_vertex]] =
                canonical_vertex
        end
    end
    buffer.automorphism_order = automorphism_order
    buffer.num_vertices = n
    return nothing
end

@inline function queue_is_queued(scratch::DirectedQueueRefinementScratch, start::Int)::Bool
    return !iszero(@inbounds scratch.in_queue[start])
end

@inline function queue_push_singleton!(
    scratch::DirectedQueueRefinementScratch, start::Int
)::Nothing
    top = scratch.act_sing_top[] + 1
    @inbounds scratch.active_singletons[top] = start
    scratch.act_sing_top[] = top
    return nothing
end

@inline function queue_push_cell!(
    scratch::DirectedQueueRefinementScratch, start::Int
)::Nothing
    tail = scratch.act_cell_tail[] + 1
    @inbounds scratch.active_cells[tail] = start
    @inbounds scratch.in_queue[start] = 0x01
    scratch.act_cell_tail[] = tail
    return nothing
end

@inline function queue_push!(
    scratch::DirectedQueueRefinementScratch, start::Int, is_sing::Bool
)::Nothing
    if is_sing
        queue_push_singleton!(scratch, start)
    else
        queue_push_cell!(scratch, start)
    end
    return nothing
end

@inline function queue_clear!(scratch::DirectedQueueRefinementScratch, ::Int)::Nothing
    scratch.act_sing_top[] = 0
    head = scratch.act_cell_head[]
    tail = scratch.act_cell_tail[]
    if head <= tail
        in_q = scratch.in_queue
        actc = scratch.active_cells
        @inbounds for i in head:tail
            in_q[actc[i]] = 0x00
        end
    end
    scratch.act_cell_head[] = 1
    scratch.act_cell_tail[] = 0
    return nothing
end

@noinline function queue_sort_touched_cells_many!(tcells::Vector{Int}, k::Int)::Nothing
    return heapsort_range!(tcells, 1, k)
end

# Sorts `tcells[1:k]` in ascending order so stack pushes are strictly isomorphism-invariant.
@inline function queue_sort_touched_cells!(tcells::Vector{Int}, k::Int)::Nothing
    k <= 1 && return nothing
    if k == 2
        @inbounds begin
            a = tcells[1]
            b = tcells[2]
            if a > b
                tcells[1] = b
                tcells[2] = a
            end
        end
        return nothing
    end
    return queue_sort_touched_cells_many!(tcells, k)
end

@inline function queue_enqueue_2way!(
    scratch::DirectedQueueRefinementScratch,
    cstart::Int,
    mid::Int,
    cstop::Int,
    was_queued::Bool,
)::Nothing
    if was_queued
        if mid - 1 == cstart
            @inbounds scratch.in_queue[cstart] = 0x00
            queue_push_singleton!(scratch, cstart)
        end
        queue_push!(scratch, mid, mid == cstop)
    elseif mid - cstart < cstop - mid + 1
        queue_push!(scratch, cstart, mid - 1 == cstart)
    else
        queue_push!(scratch, mid, mid == cstop)
    end
    return nothing
end

# Enqueues fragments of a split cell `[start .. stop]` after `cell_end` is updated: if the
# cell was already queued, keeps `start` in `active_cells` (promoting to `active_singletons`
# if it became a singleton) and pushes every new fragment; otherwise pushes every fragment
# except `largest_start`.
@noinline function queue_enqueue_multi!(
    scratch::DirectedQueueRefinementScratch,
    start::Int,
    stop::Int,
    was_queued::Bool,
    largest_start::Int,
)::Nothing
    cend = scratch.cell_end
    p = start
    @inbounds while p <= stop
        fe = cend[p]
        if was_queued
            if p == start
                if fe == start
                    scratch.in_queue[start] = 0x00
                    queue_push_singleton!(scratch, start)
                end
            else
                queue_push!(scratch, p, fe == p)
            end
        elseif p != largest_start
            queue_push!(scratch, p, fe == p)
        end
        p = fe + 1
    end
    return nothing
end

struct QueueKeyLess
    keys::Vector{Int}
end
@inline (lt::QueueKeyLess)(a::Int, b::Int)::Bool = @inbounds lt.keys[a] < lt.keys[b]

# Sorts `lab[start:stop]` by `scratch.keys`.
function queue_sort_cell!(
    scratch::DirectedQueueRefinementScratch, start::Int, stop::Int
)::Nothing
    return heapsort_range!(scratch.lab, start, stop, QueueKeyLess(scratch.keys))
end

# Orders `lab[start:stop]` by `scratch.keys`, given `min_key < max_key`: 2-way linear
# partition when `max_key == min_key + 1`, O(k + range) counting sort when `k >= 16` and the
# key span is small, else `queue_sort_cell!`.
function queue_order_cell!(
    scratch::DirectedQueueRefinementScratch,
    start::Int,
    stop::Int,
    min_key::Int,
    max_key::Int,
)::Nothing
    lab = scratch.lab
    keys = scratch.keys
    if max_key == min_key + 1
        front = start
        @inbounds for pos in start:stop
            v = lab[pos]
            if keys[v] == min_key
                lab[pos] = lab[front]
                lab[front] = v
                front += 1
            end
        end
        return nothing
    end
    len = stop - start + 1
    span = max_key - min_key + 1
    if len >= 16 && span <= length(scratch.bucket_counts) && span <= 4 * len
        counts = scratch.bucket_counts
        buf = scratch.sort_scratch
        @inbounds for b in 1:span
            counts[b] = 0
        end
        @inbounds for pos in start:stop
            counts[keys[lab[pos]] - min_key + 1] += 1
        end
        acc = start
        @inbounds for b in 1:span
            c = counts[b]
            counts[b] = acc
            acc += c
        end
        @inbounds for pos in start:stop
            v = lab[pos]
            b = keys[v] - min_key + 1
            dst = counts[b]
            buf[dst] = v
            counts[b] = dst + 1
        end
        @inbounds for pos in start:stop
            lab[pos] = buf[pos]
        end
        return nothing
    end
    return queue_sort_cell!(scratch, start, stop)
end

const EDGE_COLOR_HASH_MASK = (Int(1) << 42) - 1
const EDGE_COLOR_COUNT_INCREMENT = Int(1) << 42
const EDGE_COLOR_COUNT_MAX = Int(0x3ffff) << 42

@inline function edge_color_hash_update(k::Int, h::Int)::Int
    hi = k & ~EDGE_COLOR_HASH_MASK
    new_hi = hi < EDGE_COLOR_COUNT_MAX ? hi + EDGE_COLOR_COUNT_INCREMENT : hi
    return new_hi | ((k + h) & EDGE_COLOR_HASH_MASK)
end

@inline function queue_accumulate_edges!(
    touched::Vector{Int},
    touched_count::Int,
    keys::Vector{Int},
    vstart::Vector{Int},
    lab::Vector{Int},
    splitter_start::Int,
    splitter_end::Int,
    offsets::Vector{Int},
    nbrs::Vector{Int},
    weights::Vector{Int},
    update_fn::F,
)::Int where {F}
    @inbounds for pos in splitter_start:splitter_end
        member = lab[pos]
        for edge in offsets[member]:(offsets[member + 1] - 1)
            u = nbrs[edge]
            iszero(vstart[u]) && continue
            k = keys[u]
            if iszero(k)
                touched_count += 1
                touched[touched_count] = u
            end
            keys[u] = update_fn(k, weights, edge)
        end
    end
    return touched_count
end

@inline queue_popcount_words_recursive(
    out_bits::Vector{UInt64}, o::Int, idx::Int, s::UInt64
)::Int = count_ones(@inbounds(out_bits[o + idx]) & s)
@inline function queue_popcount_words_recursive(
    out_bits::Vector{UInt64}, o::Int, idx::Int, s::UInt64, rest::Vararg{UInt64,M}
)::Int where {M}
    return count_ones(@inbounds(out_bits[o + idx]) & s) +
           queue_popcount_words_recursive(out_bits, o, idx + 1, rest...)
end

@inline function queue_accumulate_bits_undirected!(
    touched::Vector{Int},
    keys::Vector{Int},
    vstart::Vector{Int},
    out_bits::Vector{UInt64},
    splitter_bits::Vector{UInt64},
    n::Int,
    ::Val{W},
)::Int where {W}
    sb = ntuple(i -> @inbounds(splitter_bits[i]), Val(W))
    touched_count = 0
    @inbounds for vertex in 1:n
        iszero(vstart[vertex]) && continue
        out_key = queue_popcount_words_recursive(out_bits, (vertex - 1) * W, 1, sb...)
        iszero(out_key) && continue
        touched_count += 1
        touched[touched_count] = vertex
        keys[vertex] = out_key
    end
    return touched_count
end

struct QueueUpdateSetWeight end
@inline (::QueueUpdateSetWeight)(::Int, ws::Vector{Int}, e::Int)::Int = @inbounds ws[e]

struct QueueUpdateAddWeight end
@inline (::QueueUpdateAddWeight)(k::Int, ws::Vector{Int}, e::Int)::Int = k + @inbounds ws[e]

struct QueueUpdateAddScaledWeight
    s::Int
end
@inline (u::QueueUpdateAddScaledWeight)(k::Int, ws::Vector{Int}, e::Int)::Int =
    k + @inbounds(ws[e]) * u.s

struct QueueUpdateAddConst
    c::Int
end
@inline (u::QueueUpdateAddConst)(k::Int, ::Vector{Int}, ::Int)::Int = k + u.c

struct QueueUpdateBin2
    c1::Int
    c2::Int
end
@inline (u::QueueUpdateBin2)(k::Int, ws::Vector{Int}, e::Int)::Int =
    k + ifelse(@inbounds(ws[e]) == 1, u.c1, u.c2)

struct QueueUpdateBin3
    b::Int
    b2::Int
end
@inline function (u::QueueUpdateBin3)(k::Int, ws::Vector{Int}, e::Int)::Int
    w = @inbounds ws[e]
    return k + (w == 1 ? 1 : (w == 2 ? u.b : u.b2))
end

struct QueueUpdateBin4
    b::Int
    b2::Int
    b3::Int
end
@inline function (u::QueueUpdateBin4)(k::Int, ws::Vector{Int}, e::Int)::Int
    w = @inbounds ws[e]
    return k + (w == 1 ? 1 : (w == 2 ? u.b : (w == 3 ? u.b2 : u.b3)))
end

struct QueueUpdateHashOut end
@inline (::QueueUpdateHashOut)(k::Int, ws::Vector{Int}, e::Int)::Int =
    edge_color_hash_update(
        k,
        Int(
            splitmix64(UInt64(@inbounds(ws[e])) * UInt64(0x9e3779b97f4a7c15)) &
            UInt64(EDGE_COLOR_HASH_MASK),
        ),
    )

struct QueueUpdateHashIn end
@inline (::QueueUpdateHashIn)(k::Int, ws::Vector{Int}, e::Int)::Int =
    edge_color_hash_update(
        k,
        Int(
            splitmix64(
                (UInt64(@inbounds(ws[e])) * UInt64(0xbf58476d1ce4e5b9)) ⊻
                UInt64(0x517cc1b727220a95),
            ) & UInt64(EDGE_COLOR_HASH_MASK),
        ),
    )

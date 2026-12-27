# --- Packed eight-word (NTuple{8,UInt64}) McKay-DFS kernel for simple graphs (257..512) ---

const Bit512 = NTuple{8,UInt64}

@inline _zero512()::Bit512 =
    (UInt64(0), UInt64(0), UInt64(0), UInt64(0), UInt64(0), UInt64(0), UInt64(0), UInt64(0))
@inline _iszero512(a::Bit512)::Bool =
    iszero((a[1] | a[2] | a[3] | a[4]) | (a[5] | a[6] | a[7] | a[8]))
@inline _and512(a::Bit512, b::Bit512)::Bit512 = (
    a[1] & b[1],
    a[2] & b[2],
    a[3] & b[3],
    a[4] & b[4],
    a[5] & b[5],
    a[6] & b[6],
    a[7] & b[7],
    a[8] & b[8],
)
@inline _or512(a::Bit512, b::Bit512)::Bit512 = (
    a[1] | b[1],
    a[2] | b[2],
    a[3] | b[3],
    a[4] | b[4],
    a[5] | b[5],
    a[6] | b[6],
    a[7] | b[7],
    a[8] | b[8],
)
@inline _xor512(a::Bit512, b::Bit512)::Bit512 = (
    a[1] ⊻ b[1],
    a[2] ⊻ b[2],
    a[3] ⊻ b[3],
    a[4] ⊻ b[4],
    a[5] ⊻ b[5],
    a[6] ⊻ b[6],
    a[7] ⊻ b[7],
    a[8] ⊻ b[8],
)
@inline _not512(a::Bit512)::Bit512 =
    (~a[1], ~a[2], ~a[3], ~a[4], ~a[5], ~a[6], ~a[7], ~a[8])
@inline _andnot512(a::Bit512, b::Bit512)::Bit512 = (
    a[1] & ~b[1],
    a[2] & ~b[2],
    a[3] & ~b[3],
    a[4] & ~b[4],
    a[5] & ~b[5],
    a[6] & ~b[6],
    a[7] & ~b[7],
    a[8] & ~b[8],
)
@inline _popcnt512(a::Bit512)::Int =
    (count_ones(a[1]) + count_ones(a[2]) + count_ones(a[3]) + count_ones(a[4])) +
    (count_ones(a[5]) + count_ones(a[6]) + count_ones(a[7]) + count_ones(a[8]))
@inline _issingle512(a::Bit512)::Bool = _popcnt512(a) == 1

@inline function _bit512_0(idx::Int)::Bit512
    w = idx >> 6
    bit = UInt64(1) << (idx & 63)
    return (
        ifelse(w == 0, bit, UInt64(0)),
        ifelse(w == 1, bit, UInt64(0)),
        ifelse(w == 2, bit, UInt64(0)),
        ifelse(w == 3, bit, UInt64(0)),
        ifelse(w == 4, bit, UInt64(0)),
        ifelse(w == 5, bit, UInt64(0)),
        ifelse(w == 6, bit, UInt64(0)),
        ifelse(w == 7, bit, UInt64(0)),
    )
end

@inline _bit512(v::Int)::Bit512 = _bit512_0((v - 1) & 511)

@inline function _first_bit512(m::Bit512)::Int
    !iszero(m[1]) && return trailing_zeros(m[1]) + 1
    !iszero(m[2]) && return trailing_zeros(m[2]) + 65
    !iszero(m[3]) && return trailing_zeros(m[3]) + 129
    !iszero(m[4]) && return trailing_zeros(m[4]) + 193
    !iszero(m[5]) && return trailing_zeros(m[5]) + 257
    !iszero(m[6]) && return trailing_zeros(m[6]) + 321
    !iszero(m[7]) && return trailing_zeros(m[7]) + 385
    return trailing_zeros(m[8]) + 449
end

@inline function _word_mask512(n::Int, lo::Int)::UInt64
    if n >= lo + 64
        return typemax(UInt64)
    elseif n <= lo
        return UInt64(0)
    else
        return (UInt64(1) << (n - lo)) - UInt64(1)
    end
end

@inline function _all_mask512(n::Int)::Bit512
    return (
        _word_mask512(n, 0),
        _word_mask512(n, 64),
        _word_mask512(n, 128),
        _word_mask512(n, 192),
        _word_mask512(n, 256),
        _word_mask512(n, 320),
        _word_mask512(n, 384),
        _word_mask512(n, 448),
    )
end

@inline function _clear_first_bit512(m::Bit512)::Bit512
    !iszero(m[1]) &&
        return (m[1] & (m[1] - UInt64(1)), m[2], m[3], m[4], m[5], m[6], m[7], m[8])
    !iszero(m[2]) &&
        return (m[1], m[2] & (m[2] - UInt64(1)), m[3], m[4], m[5], m[6], m[7], m[8])
    !iszero(m[3]) &&
        return (m[1], m[2], m[3] & (m[3] - UInt64(1)), m[4], m[5], m[6], m[7], m[8])
    !iszero(m[4]) &&
        return (m[1], m[2], m[3], m[4] & (m[4] - UInt64(1)), m[5], m[6], m[7], m[8])
    !iszero(m[5]) &&
        return (m[1], m[2], m[3], m[4], m[5] & (m[5] - UInt64(1)), m[6], m[7], m[8])
    !iszero(m[6]) &&
        return (m[1], m[2], m[3], m[4], m[5], m[6] & (m[6] - UInt64(1)), m[7], m[8])
    !iszero(m[7]) &&
        return (m[1], m[2], m[3], m[4], m[5], m[6], m[7] & (m[7] - UInt64(1)), m[8])
    return (m[1], m[2], m[3], m[4], m[5], m[6], m[7], m[8] & (m[8] - UInt64(1)))
end

mutable struct Packed512RefinementScratch
    out_rows::Vector{Bit512}
    in_rows::Vector{Bit512}
    symmetric::Bool
    max_out_degree::Int
    n::Int
    cap::Int
    stack_depth::Int
    cell_starts::Bit512
    non_singletons::Bit512
    non_singleton_vertices::Bit512
    queued::Bit512
    queued_singletons::Bit512
    start_masks::Vector{Bit512}
    # 0-based cell start (`start - 1` in `0:511`) for each vertex.
    vertex_start::Vector{UInt16}
    # Backtracking stacks indexed by search depth (grown lazily) and split undo log (1..cap).
    cell_starts_stack::Vector{Bit512}
    non_singletons_stack::Vector{Bit512}
    ns_verts_stack::Vector{Bit512}
    cells_stack::Vector{Int}
    undo_mark::Vector{Int}
    vertex_start_stack::Vector{UInt16}
    undo_start::Vector{UInt16}
    undo_mask::Vector{Bit512}
    undo_top::Int
    num_cells::Int
    # Scratch for multi-vertex splitting, touched-start gathering, and leaf comparison.
    keys::Vector{Int}
    order::Vector{Int}
    frag_masks::Vector{Bit512}
    bucket_masks::Vector{Bit512}
    perm::Vector{Int}
    cur_pos::Vector{Int}
    ref_pos::Vector{Int}
    word_buf::Vector{UInt64}
    row_cur::Vector{UInt64}
    row_ref::Vector{UInt64}
    target::Int
    code::Int
end

function Packed512RefinementScratch(capacity::Integer)
    cap = Int(capacity) > 256 ? min(Int(capacity), 512) : 0
    z = _zero512()
    if iszero(cap)
        return Packed512RefinementScratch(
            Bit512[],
            Bit512[],
            true,
            0,
            0,
            0,
            0,
            z,
            z,
            z,
            z,
            z,
            Bit512[],
            UInt16[],
            Bit512[],
            Bit512[],
            Bit512[],
            Int[],
            Int[],
            UInt16[],
            UInt16[],
            Bit512[],
            0,
            0,
            Int[],
            Int[],
            Bit512[],
            Bit512[],
            Int[],
            Int[],
            Int[],
            UInt64[],
            UInt64[],
            UInt64[],
            0,
            0,
        )
    end
    init_depth = min(cap + 2, 16)
    return Packed512RefinementScratch(
        fill(z, cap),
        fill(z, cap),
        true,
        0,
        0,
        cap,
        init_depth,
        z,
        z,
        z,
        z,
        z,
        fill(z, cap),
        zeros(UInt16, cap),
        fill(z, init_depth),
        fill(z, init_depth),
        fill(z, init_depth),
        zeros(Int, init_depth),
        zeros(Int, init_depth),
        zeros(UInt16, cap * init_depth),
        zeros(UInt16, cap),
        fill(z, cap),
        0,
        0,
        zeros(Int, cap),
        zeros(Int, cap),
        fill(z, cap),
        fill(z, cap + 1),
        zeros(Int, cap),
        zeros(Int, cap),
        zeros(Int, cap),
        zeros(UInt64, 8),
        zeros(UInt64, 8),
        zeros(UInt64, 8),
        0,
        0,
    )
end

function _packed512_ensure_depth!(p512::Packed512RefinementScratch, depth::Int)::Nothing
    depth <= p512.stack_depth && return nothing
    new_depth = min(p512.cap + 2, max(depth + 8, p512.stack_depth * 2))
    old = p512.stack_depth
    z = _zero512()
    resize!(p512.cell_starts_stack, new_depth)
    resize!(p512.non_singletons_stack, new_depth)
    resize!(p512.ns_verts_stack, new_depth)
    resize!(p512.cells_stack, new_depth)
    resize!(p512.undo_mark, new_depth)
    resize!(p512.vertex_start_stack, p512.cap * new_depth)
    @inbounds for d in (old + 1):new_depth
        p512.cell_starts_stack[d] = z
        p512.non_singletons_stack[d] = z
        p512.ns_verts_stack[d] = z
        p512.cells_stack[d] = 0
        p512.undo_mark[d] = 0
    end
    p512.stack_depth = new_depth
    return nothing
end

@inline function _packed512_set_vertex_start!(
    vertex_start::Vector{UInt16}, mask::Bit512, start0::UInt16
)::Nothing
    @inbounds for wi in 0:7
        w = mask[wi + 1]
        base = wi * 64 + 1
        while !iszero(w)
            vertex_start[trailing_zeros(w) + base] = start0
            w &= w - UInt64(1)
        end
    end
    return nothing
end

@inline function _packed512_touched_starts(
    vertex_start::Vector{UInt16}, word_buf::Vector{UInt64}, touched::Bit512
)::Bit512
    @inbounds begin
        word_buf[1] = UInt64(0)
        word_buf[2] = UInt64(0)
        word_buf[3] = UInt64(0)
        word_buf[4] = UInt64(0)
        word_buf[5] = UInt64(0)
        word_buf[6] = UInt64(0)
        word_buf[7] = UInt64(0)
        word_buf[8] = UInt64(0)
        for wi in 0:7
            w = touched[wi + 1]
            base = wi * 64 + 1
            while !iszero(w)
                idx = Int(vertex_start[trailing_zeros(w) + base])
                w &= w - UInt64(1)
                word_buf[(idx >> 6) + 1] |= UInt64(1) << (idx & 63)
            end
        end
        return (
            word_buf[1],
            word_buf[2],
            word_buf[3],
            word_buf[4],
            word_buf[5],
            word_buf[6],
            word_buf[7],
            word_buf[8],
        )
    end
end

@inline function _packed512_apply_fragments!(
    p512::Packed512RefinementScratch, start::Int, old_mask::Bit512, fragments::Int
)::Int
    top = p512.undo_top + 1
    @inbounds p512.undo_start[top] = UInt16(start - 1)
    @inbounds p512.undo_mask[top] = old_mask
    p512.undo_top = top

    start_bit = _bit512(start)
    cell_starts = p512.cell_starts
    queued = p512.queued
    queued_singletons = p512.queued_singletons
    was_queued = !_iszero512(_and512(queued, start_bit))
    non_singletons = _andnot512(p512.non_singletons, start_bit)
    ns_verts = p512.non_singleton_vertices
    start_masks = p512.start_masks
    vstart = p512.vertex_start
    frag_masks = p512.frag_masks
    largest_start = start
    largest_size = 0
    frag_start = start
    @inbounds for i in 1:fragments
        m = frag_masks[i]
        sz = _popcnt512(m)
        fbit = _bit512(frag_start)
        i > 1 && (cell_starts = _or512(cell_starts, fbit))
        start_masks[frag_start] = m
        if sz == 1
            ns_verts = _andnot512(ns_verts, m)
            i > 1 && (vstart[_first_bit512(m)] = UInt16(frag_start - 1))
            queued_singletons = _or512(queued_singletons, fbit)
        else
            non_singletons = _or512(non_singletons, fbit)
            if i > 1
                _packed512_set_vertex_start!(vstart, m, UInt16(frag_start - 1))
            end
        end
        queued = _or512(queued, fbit)
        if sz > largest_size
            largest_size = sz
            largest_start = frag_start
        end
        frag_start += sz
    end
    if !was_queued
        lbit = _bit512(largest_start)
        queued = _andnot512(queued, lbit)
        queued_singletons = _andnot512(queued_singletons, lbit)
    end
    p512.cell_starts = cell_starts
    p512.non_singletons = non_singletons
    p512.non_singleton_vertices = ns_verts
    p512.queued = queued
    p512.queued_singletons = queued_singletons
    return fragments - 1
end

@inline function _packed512_apply_2way!(
    p512::Packed512RefinementScratch, start::Int, cell::Bit512, miss::Bit512, hit::Bit512
)::Int
    top = p512.undo_top + 1
    @inbounds p512.undo_start[top] = UInt16(start - 1)
    @inbounds p512.undo_mask[top] = cell
    p512.undo_top = top

    miss_sz = _popcnt512(miss)
    hit_sz = _popcnt512(hit)
    mid = start + miss_sz
    start_bit = _bit512(start)
    mid_bit = _bit512(mid)
    queued = p512.queued
    was_queued = !_iszero512(_and512(queued, start_bit))

    @inbounds p512.start_masks[start] = miss
    @inbounds p512.start_masks[mid] = hit
    p512.cell_starts = _or512(p512.cell_starts, mid_bit)
    if miss_sz == 1
        p512.non_singletons = _andnot512(p512.non_singletons, start_bit)
        p512.non_singleton_vertices = _andnot512(p512.non_singleton_vertices, miss)
    end
    if hit_sz == 1
        p512.non_singleton_vertices = _andnot512(p512.non_singleton_vertices, hit)
        @inbounds p512.vertex_start[_first_bit512(hit)] = UInt16(mid - 1)
    else
        p512.non_singletons = _or512(p512.non_singletons, mid_bit)
        _packed512_set_vertex_start!(p512.vertex_start, hit, UInt16(mid - 1))
    end
    if was_queued
        miss_sz == 1 && (p512.queued_singletons = _or512(p512.queued_singletons, start_bit))
        p512.queued = _or512(queued, mid_bit)
        hit_sz == 1 && (p512.queued_singletons = _or512(p512.queued_singletons, mid_bit))
    elseif miss_sz < hit_sz
        p512.queued = _or512(queued, start_bit)
        miss_sz == 1 && (p512.queued_singletons = _or512(p512.queued_singletons, start_bit))
    else
        p512.queued = _or512(queued, mid_bit)
        hit_sz == 1 && (p512.queued_singletons = _or512(p512.queued_singletons, mid_bit))
    end
    return 1
end

@inline function _packed512_split_cell_sym!(
    p512::Packed512RefinementScratch, start::Int, nbrs::Bit512
)::Int
    cell = @inbounds p512.start_masks[start]
    hit = _and512(cell, nbrs)
    _iszero512(hit) && return 0
    miss = _andnot512(cell, hit)
    _iszero512(miss) && return 0
    return _packed512_apply_2way!(p512, start, cell, miss, hit)
end

function _packed512_split_singleton_sym!(
    p512::Packed512RefinementScratch, splitter_start::Int
)::Int
    v = _first_bit512(@inbounds p512.start_masks[splitter_start])
    nbrs = @inbounds p512.out_rows[v]
    touched = _and512(nbrs, p512.non_singleton_vertices)
    _iszero512(touched) && return 0
    ns = p512.non_singletons
    cand = if _popcnt512(ns) <= _popcnt512(touched)
        ns
    else
        _packed512_touched_starts(p512.vertex_start, p512.word_buf, touched)
    end
    new_cells = 0
    for wi in 0:7
        w = cand[wi + 1]
        base = wi * 64 + 1
        while !iszero(w)
            new_cells += _packed512_split_cell_sym!(p512, trailing_zeros(w) + base, nbrs)
            w &= w - UInt64(1)
        end
    end
    return new_cells
end

@inline function _packed512_split_cell_dir!(
    p512::Packed512RefinementScratch, start::Int, to_v::Bit512, from_v::Bit512
)::Int
    cell = @inbounds p512.start_masks[start]
    h_to = _and512(cell, to_v)
    h_from = _and512(cell, from_v)
    if _iszero512(h_to)
        _iszero512(h_from) && return 0
        miss = _andnot512(cell, h_from)
        _iszero512(miss) && return 0
        return _packed512_apply_2way!(p512, start, cell, miss, h_from)
    elseif _iszero512(h_from)
        miss = _andnot512(cell, h_to)
        _iszero512(miss) && return 0
        return _packed512_apply_2way!(p512, start, cell, miss, h_to)
    end
    m0 = _andnot512(_andnot512(cell, to_v), from_v)
    m1 = _andnot512(h_from, h_to)
    m2 = _andnot512(h_to, h_from)
    m3 = _and512(h_to, h_from)
    fragments = 0
    @inbounds begin
        if !_iszero512(m0)
            fragments += 1
            p512.frag_masks[fragments] = m0
        end
        if !_iszero512(m1)
            fragments += 1
            p512.frag_masks[fragments] = m1
        end
        if !_iszero512(m2)
            fragments += 1
            p512.frag_masks[fragments] = m2
        end
        if !_iszero512(m3)
            fragments += 1
            p512.frag_masks[fragments] = m3
        end
    end
    fragments > 1 || return 0
    return _packed512_apply_fragments!(p512, start, cell, fragments)
end

function _packed512_split_singleton_dir!(
    p512::Packed512RefinementScratch, splitter_start::Int
)::Int
    v = _first_bit512(@inbounds p512.start_masks[splitter_start])
    @inbounds begin
        to_v = p512.in_rows[v]
        from_v = p512.out_rows[v]
    end
    touched = _and512(_or512(to_v, from_v), p512.non_singleton_vertices)
    _iszero512(touched) && return 0
    ns = p512.non_singletons
    cand = if _popcnt512(ns) <= _popcnt512(touched)
        ns
    else
        _packed512_touched_starts(p512.vertex_start, p512.word_buf, touched)
    end
    new_cells = 0
    for wi in 0:7
        w = cand[wi + 1]
        base = wi * 64 + 1
        while !iszero(w)
            new_cells += _packed512_split_cell_dir!(
                p512, trailing_zeros(w) + base, to_v, from_v
            )
            w &= w - UInt64(1)
        end
    end
    return new_cells
end

@inline function _packed512_split_cell_multi!(
    p512::Packed512RefinementScratch, start::Int, splitter::Bit512, touched::Bit512, n::Int
)::Int
    cell = @inbounds p512.start_masks[start]
    touched_cell = _and512(cell, touched)
    _iszero512(touched_cell) && return 0
    untouched = _andnot512(cell, touched_cell)
    out_rows = p512.out_rows

    if p512.symmetric
        buckets = p512.bucket_masks
        buckets_u64 = reinterpret(UInt64, buckets)
        min_k = typemax(Int)
        max_k = 0
        if !_iszero512(untouched)
            @inbounds buckets[1] = untouched
            min_k = 0
        end
        @inbounds for wi in 0:7
            w = touched_cell[wi + 1]
            base = wi * 64 + 1
            while !iszero(w)
                tz = trailing_zeros(w)
                w &= w - UInt64(1)
                k = _popcnt512(_and512(out_rows[tz + base], splitter))
                min_k = min(min_k, k)
                max_k = max(max_k, k)
                buckets_u64[k * 8 + wi + 1] |= UInt64(1) << tz
            end
        end
        if min_k == max_k
            @inbounds buckets[min_k + 1] = _zero512()
            return 0
        end
        fragments = 0
        @inbounds for k in min_k:max_k
            bm = buckets[k + 1]
            _iszero512(bm) && continue
            buckets[k + 1] = _zero512()
            fragments += 1
            p512.frag_masks[fragments] = bm
        end
        return _packed512_apply_fragments!(p512, start, cell, fragments)
    end

    in_rows = p512.in_rows
    keys = p512.keys
    k1 = _iszero512(untouched) ? -1 : 0
    k2 = -1
    more_than_two = false
    min_k = _iszero512(untouched) ? typemax(Int) : 0
    @inbounds for wi in 0:7
        w = touched_cell[wi + 1]
        base = wi * 64 + 1
        while !iszero(w)
            u = trailing_zeros(w) + base
            w &= w - UInt64(1)
            k =
                (_popcnt512(_and512(out_rows[u], splitter)) << 10) |
                _popcnt512(_and512(in_rows[u], splitter))
            keys[u] = k
            min_k = min(min_k, k)
            if k != k1 && k != k2
                if k1 < 0
                    k1 = k
                elseif k2 < 0
                    k2 = k
                else
                    more_than_two = true
                end
            end
        end
    end
    k2 < 0 && return 0

    if !more_than_two
        if !_iszero512(untouched)
            @inbounds p512.frag_masks[1] = untouched
            @inbounds p512.frag_masks[2] = touched_cell
        else
            wb = p512.word_buf
            @inbounds for wi in 0:7
                lw = UInt64(0)
                w = touched_cell[wi + 1]
                base = wi * 64 + 1
                while !iszero(w)
                    tz = trailing_zeros(w)
                    w &= w - UInt64(1)
                    keys[tz + base] == min_k && (lw |= UInt64(1) << tz)
                end
                wb[wi + 1] = lw
            end
            low = @inbounds (wb[1], wb[2], wb[3], wb[4], wb[5], wb[6], wb[7], wb[8])
            @inbounds p512.frag_masks[1] = low
            @inbounds p512.frag_masks[2] = _andnot512(cell, low)
        end
        return _packed512_apply_fragments!(p512, start, cell, 2)
    end

    buckets = p512.bucket_masks
    buckets_u64 = reinterpret(UInt64, buckets)
    min_out = _iszero512(untouched) ? n : 0
    max_out = 0
    @inbounds if !_iszero512(untouched)
        buckets[1] = untouched
    end
    @inbounds for wi in 0:7
        w = touched_cell[wi + 1]
        base = wi * 64 + 1
        while !iszero(w)
            tz = trailing_zeros(w)
            w &= w - UInt64(1)
            ok = keys[tz + base] >> 10
            min_out = min(min_out, ok)
            max_out = max(max_out, ok)
            buckets_u64[ok * 8 + wi + 1] |= UInt64(1) << tz
        end
    end
    order = p512.order
    fragments = 0
    @inbounds for ok in min_out:max_out
        m = buckets[ok + 1]
        _iszero512(m) && continue
        buckets[ok + 1] = _zero512()
        if _issingle512(m)
            fragments += 1
            p512.frag_masks[fragments] = m
            continue
        end
        m_zero = ok == 0 ? _and512(m, untouched) : _zero512()
        if !_iszero512(m_zero)
            fragments += 1
            p512.frag_masks[fragments] = m_zero
            m = _andnot512(m, m_zero)
            _iszero512(m) && continue
            if _issingle512(m)
                fragments += 1
                p512.frag_masks[fragments] = m
                continue
            end
        end
        min_ik = typemax(Int)
        max_ik = 0
        for wi in 0:7
            bw = m[wi + 1]
            base = wi * 64 + 1
            while !iszero(bw)
                u = trailing_zeros(bw) + base
                bw &= bw - UInt64(1)
                ik = keys[u] & 1023
                ik < min_ik && (min_ik = ik)
                ik > max_ik && (max_ik = ik)
            end
        end
        if min_ik == max_ik
            fragments += 1
            p512.frag_masks[fragments] = m
            continue
        end
        ik_span = max_ik - min_ik + 1
        frag_u64 = reinterpret(UInt64, p512.frag_masks)
        if fragments + ik_span <= n
            z = _zero512()
            for slot in (fragments + 1):(fragments + ik_span)
                p512.frag_masks[slot] = z
            end
            for wi in 0:7
                bw = m[wi + 1]
                base = wi * 64 + 1
                while !iszero(bw)
                    tz = trailing_zeros(bw)
                    bw &= bw - UInt64(1)
                    ik = keys[tz + base] & 1023
                    frag_u64[(fragments + ik - min_ik) * 8 + wi + 1] |= UInt64(1) << tz
                end
            end
            dst = fragments
            for slot in (fragments + 1):(fragments + ik_span)
                fm = p512.frag_masks[slot]
                if !_iszero512(fm)
                    dst += 1
                    dst != slot && (p512.frag_masks[dst] = fm)
                end
            end
            fragments = dst
        else
            cnt = 0
            for wi in 0:7
                bw = m[wi + 1]
                base = wi * 64 + 1
                while !iszero(bw)
                    u = trailing_zeros(bw) + base
                    bw &= bw - UInt64(1)
                    ku = keys[u]
                    idx = cnt
                    while idx > 0 && keys[order[idx]] > ku
                        order[idx + 1] = order[idx]
                        idx -= 1
                    end
                    order[idx + 1] = u
                    cnt += 1
                end
            end
            prev_k = -1
            for i in 1:cnt
                u = order[i]
                ku = keys[u]
                if ku != prev_k
                    fragments += 1
                    p512.frag_masks[fragments] = _zero512()
                    prev_k = ku
                end
                u0 = u - 1
                frag_u64[(fragments - 1) * 8 + (u0 >> 6) + 1] |= UInt64(1) << (u0 & 63)
            end
        end
    end
    return _packed512_apply_fragments!(p512, start, cell, fragments)
end

@inline function _packed512_apply_3way_cell!(
    p512::Packed512RefinementScratch, start::Int, u_all::Bit512, cnt1::Bit512, cnt2::Bit512
)::Int
    cell = @inbounds p512.start_masks[start]
    m1 = _and512(cell, cnt1)
    m1 == cell && return 0
    m0 = _andnot512(cell, u_all)
    if _iszero512(m0)
        _iszero512(m1) && return 0
        return _packed512_apply_2way!(p512, start, cell, m1, _andnot512(cell, m1))
    end
    m0 == cell && return 0
    if _iszero512(m1)
        return _packed512_apply_2way!(p512, start, cell, m0, _andnot512(cell, m0))
    end
    m2 = _and512(cell, cnt2)
    if _iszero512(m2)
        return _packed512_apply_2way!(p512, start, cell, m0, m1)
    end
    @inbounds begin
        p512.frag_masks[1] = m0
        p512.frag_masks[2] = m1
        p512.frag_masks[3] = m2
    end
    return _packed512_apply_fragments!(p512, start, cell, 3)
end

@inline function _packed512_apply_4way_cell!(
    p512::Packed512RefinementScratch,
    start::Int,
    u_all::Bit512,
    cnt1::Bit512,
    cnt2::Bit512,
    cnt3::Bit512,
)::Int
    cell = @inbounds p512.start_masks[start]
    m0 = _andnot512(cell, u_all)
    m0 == cell && return 0
    m1 = _and512(cell, cnt1)
    m1 == cell && return 0
    m2 = _and512(cell, cnt2)
    m2 == cell && return 0
    m3 = _and512(cell, cnt3)
    m3 == cell && return 0
    frags = 0
    @inbounds begin
        if !_iszero512(m0)
            frags += 1
            p512.frag_masks[frags] = m0
        end
        if !_iszero512(m1)
            frags += 1
            p512.frag_masks[frags] = m1
        end
        if !_iszero512(m2)
            frags += 1
            p512.frag_masks[frags] = m2
        end
        if !_iszero512(m3)
            frags += 1
            p512.frag_masks[frags] = m3
        end
    end
    if frags == 2
        return @inbounds _packed512_apply_2way!(
            p512, start, cell, p512.frag_masks[1], p512.frag_masks[2]
        )
    end
    return _packed512_apply_fragments!(p512, start, cell, frags)
end

@inline function _packed512_apply_5way_cell!(
    p512::Packed512RefinementScratch,
    start::Int,
    u_all::Bit512,
    cnt1::Bit512,
    cnt2::Bit512,
    cnt3::Bit512,
    cnt4::Bit512,
)::Int
    cell = @inbounds p512.start_masks[start]
    m0 = _andnot512(cell, u_all)
    m0 == cell && return 0
    m1 = _and512(cell, cnt1)
    m1 == cell && return 0
    m2 = _and512(cell, cnt2)
    m2 == cell && return 0
    m3 = _and512(cell, cnt3)
    m3 == cell && return 0
    m4 = _and512(cell, cnt4)
    m4 == cell && return 0
    frags = 0
    @inbounds begin
        if !_iszero512(m0)
            frags += 1
            p512.frag_masks[frags] = m0
        end
        if !_iszero512(m1)
            frags += 1
            p512.frag_masks[frags] = m1
        end
        if !_iszero512(m2)
            frags += 1
            p512.frag_masks[frags] = m2
        end
        if !_iszero512(m3)
            frags += 1
            p512.frag_masks[frags] = m3
        end
        if !_iszero512(m4)
            frags += 1
            p512.frag_masks[frags] = m4
        end
    end
    if frags == 2
        return @inbounds _packed512_apply_2way!(
            p512, start, cell, p512.frag_masks[1], p512.frag_masks[2]
        )
    end
    return _packed512_apply_fragments!(p512, start, cell, frags)
end

function _packed512_split_multi!(
    p512::Packed512RefinementScratch, splitter_start::Int, n::Int
)::Int
    splitter = @inbounds p512.start_masks[splitter_start]
    ns = p512.non_singletons
    sz = _popcnt512(splitter)
    if p512.symmetric && sz <= 4
        out_rows = p512.out_rows
        if sz == 2
            v1 = _first_bit512(splitter)
            v2 = _first_bit512(_clear_first_bit512(splitter))
            @inbounds begin
                a = out_rows[v1]
                b = out_rows[v2]
            end
            u_all = _or512(a, b)
            touched = _and512(u_all, p512.non_singleton_vertices)
            _iszero512(touched) && return 0
            cand = if _popcnt512(ns) <= _popcnt512(touched)
                ns
            else
                _packed512_touched_starts(p512.vertex_start, p512.word_buf, touched)
            end
            cnt1 = _xor512(a, b)
            cnt2 = _and512(a, b)
            new_cells = 0
            for wi in 0:7
                w = cand[wi + 1]
                base = wi * 64 + 1
                while !iszero(w)
                    new_cells += _packed512_apply_3way_cell!(
                        p512, trailing_zeros(w) + base, u_all, cnt1, cnt2
                    )
                    w &= w - UInt64(1)
                end
            end
            return new_cells
        elseif sz == 3
            s = splitter
            v1 = _first_bit512(s)
            s = _clear_first_bit512(s)
            v2 = _first_bit512(s)
            s = _clear_first_bit512(s)
            v3 = _first_bit512(s)
            @inbounds begin
                a = out_rows[v1]
                b = out_rows[v2]
                c = out_rows[v3]
            end
            ab = _xor512(a, b)
            s0 = _xor512(ab, c)
            s1 = _or512(_and512(a, b), _and512(c, ab))
            u_all = _or512(s0, s1)
            touched = _and512(u_all, p512.non_singleton_vertices)
            _iszero512(touched) && return 0
            cand = if _popcnt512(ns) <= _popcnt512(touched)
                ns
            else
                _packed512_touched_starts(p512.vertex_start, p512.word_buf, touched)
            end
            cnt1 = _andnot512(s0, s1)
            cnt2 = _andnot512(s1, s0)
            cnt3 = _and512(s0, s1)
            new_cells = 0
            for wi in 0:7
                w = cand[wi + 1]
                base = wi * 64 + 1
                while !iszero(w)
                    new_cells += _packed512_apply_4way_cell!(
                        p512, trailing_zeros(w) + base, u_all, cnt1, cnt2, cnt3
                    )
                    w &= w - UInt64(1)
                end
            end
            return new_cells
        else
            s = splitter
            v1 = _first_bit512(s)
            s = _clear_first_bit512(s)
            v2 = _first_bit512(s)
            s = _clear_first_bit512(s)
            v3 = _first_bit512(s)
            s = _clear_first_bit512(s)
            v4 = _first_bit512(s)
            @inbounds begin
                a = out_rows[v1]
                b = out_rows[v2]
                c = out_rows[v3]
                d = out_rows[v4]
            end
            x0 = _xor512(a, b)
            c0 = _and512(a, b)
            x1 = _xor512(c, d)
            c1 = _and512(c, d)
            b0 = _xor512(x0, x1)
            t1 = _and512(x0, x1)
            b1 = _xor512(_xor512(c0, c1), t1)
            b2 = _or512(_and512(c0, c1), _and512(t1, _or512(c0, c1)))
            u_all = _or512(_or512(b0, b1), b2)
            touched = _and512(u_all, p512.non_singleton_vertices)
            _iszero512(touched) && return 0
            cand = if _popcnt512(ns) <= _popcnt512(touched)
                ns
            else
                _packed512_touched_starts(p512.vertex_start, p512.word_buf, touched)
            end
            cnt1 = _andnot512(b0, b1)
            cnt2 = _andnot512(b1, b0)
            cnt3 = _and512(b0, b1)
            new_cells = 0
            for wi in 0:7
                w = cand[wi + 1]
                base = wi * 64 + 1
                while !iszero(w)
                    new_cells += _packed512_apply_5way_cell!(
                        p512, trailing_zeros(w) + base, u_all, cnt1, cnt2, cnt3, b2
                    )
                    w &= w - UInt64(1)
                end
            end
            return new_cells
        end
    end

    if sz * p512.max_out_degree <= 2 * n
        nbrs = _zero512()
        symmetric = p512.symmetric
        @inbounds for wi in 0:7
            w = splitter[wi + 1]
            base = wi * 64 + 1
            while !iszero(w)
                v = trailing_zeros(w) + base
                w &= w - UInt64(1)
                nbrs = _or512(
                    nbrs,
                    if symmetric
                        p512.out_rows[v]
                    else
                        _or512(p512.out_rows[v], p512.in_rows[v])
                    end,
                )
            end
        end
        touched = _and512(nbrs, p512.non_singleton_vertices)
        _iszero512(touched) && return 0
        cand = if _popcnt512(ns) <= _popcnt512(touched)
            ns
        else
            _packed512_touched_starts(p512.vertex_start, p512.word_buf, touched)
        end
    else
        touched = p512.non_singleton_vertices
        cand = ns
    end
    new_cells = 0
    for wi in 0:7
        w = cand[wi + 1]
        base = wi * 64 + 1
        while !iszero(w)
            new_cells += _packed512_split_cell_multi!(
                p512, trailing_zeros(w) + base, splitter, touched, n
            )
            w &= w - UInt64(1)
        end
    end
    return new_cells
end

function _packed512_best_cell(p512::Packed512RefinementScratch)::Int
    ns = p512.non_singletons
    ns_count = _popcnt512(ns)
    max_possible = min(ns_count, p512.max_out_degree)
    ns_verts = p512.non_singleton_vertices
    vstart = p512.vertex_start
    word_buf = p512.word_buf
    start_masks = p512.start_masks
    out_rows = p512.out_rows
    best = 0
    best_count = -1
    best_size = typemax(Int)
    @inbounds for wi in 0:7
        w = ns[wi + 1]
        base = wi * 64 + 1
        while !iszero(w)
            start = trailing_zeros(w) + base
            w &= w - UInt64(1)
            smask = start_masks[start]
            sz = _popcnt512(smask)
            v = _first_bit512(smask)
            nbrs = out_rows[v]
            touched = _and512(nbrs, ns_verts)
            t_cnt = _popcnt512(touched)
            t_cnt < best_count + Int(sz >= best_size) && continue
            cand = if ns_count <= t_cnt
                ns
            else
                _packed512_touched_starts(vstart, word_buf, touched)
            end
            cnt = 0
            for ci in 0:7
                cw = cand[ci + 1]
                cbase = ci * 64 + 1
                while !iszero(cw)
                    c = start_masks[trailing_zeros(cw) + cbase]
                    cw &= cw - UInt64(1)
                    h = _and512(c, nbrs)
                    cnt += !_iszero512(h) && h != c
                end
            end
            if cnt > best_count || (cnt == best_count && sz < best_size)
                best_count = cnt
                best_size = sz
                best = start
                best_count >= max_possible && best_size == 2 && return best
            end
        end
    end
    return best
end

function _packed512_refine!(
    workspace::DirectedCanonicalizationWorkspace,
    p512::Packed512RefinementScratch,
    n::Int,
    depth::Int,
    target_start::Int,
    compute_target::Bool=true,
)::Nothing
    if depth == 1 || iszero(target_start)
        color_stack = workspace.color_stack
        num_colors = 0
        @inbounds for v in 1:n
            num_colors = max(num_colors, color_stack[v, depth])
        end
        z = _zero512()
        if num_colors == 1
            @inbounds p512.frag_masks[1] = _all_mask512(n)
        else
            @inbounds for c in 1:num_colors
                p512.frag_masks[c] = z
            end
            frag_u64 = reinterpret(UInt64, p512.frag_masks)
            @inbounds for v in 1:n
                c = color_stack[v, depth]
                v0 = v - 1
                frag_u64[(c - 1) * 8 + (v0 >> 6) + 1] |= UInt64(1) << (v0 & 63)
            end
        end
        cell_starts = z
        non_singletons = z
        ns_verts = z
        queued = z
        queued_singletons = z
        pos = 1
        @inbounds for c in 1:num_colors
            m = p512.frag_masks[c]
            sz = _popcnt512(m)
            sbit = _bit512(pos)
            cell_starts = _or512(cell_starts, sbit)
            queued = _or512(queued, sbit)
            p512.start_masks[pos] = m
            if sz == 1
                queued_singletons = _or512(queued_singletons, sbit)
                p512.vertex_start[_first_bit512(m)] = UInt16(pos - 1)
            else
                non_singletons = _or512(non_singletons, sbit)
                ns_verts = _or512(ns_verts, m)
                _packed512_set_vertex_start!(p512.vertex_start, m, UInt16(pos - 1))
            end
            pos += sz
        end
        p512.cell_starts = cell_starts
        p512.non_singletons = non_singletons
        p512.non_singleton_vertices = ns_verts
        if num_colors == 1 && n > 1
            out_rows = p512.out_rows
            in_rows = p512.in_rows
            sym = p512.symmetric
            d0_out = _popcnt512(@inbounds out_rows[1])
            d0_in = sym ? 0 : _popcnt512(@inbounds in_rows[1])
            regular = true
            @inbounds for v in 2:n
                if _popcnt512(out_rows[v]) != d0_out ||
                    (!sym && _popcnt512(in_rows[v]) != d0_in)
                    regular = false
                    break
                end
            end
            if regular
                queued = z
                queued_singletons = z
            end
        end
        p512.queued = queued
        p512.queued_singletons = queued_singletons
        p512.undo_top = 0
        p512.num_cells = num_colors
    else
        _packed512_ensure_depth!(p512, depth)
        @inbounds begin
            p512.undo_mark[depth] = p512.undo_top
            p512.cell_starts_stack[depth] = p512.cell_starts
            p512.non_singletons_stack[depth] = p512.non_singletons
            p512.ns_verts_stack[depth] = p512.non_singleton_vertices
            p512.cells_stack[depth] = p512.num_cells
            copyto!(
                p512.vertex_start_stack, (depth - 1) * p512.cap + 1, p512.vertex_start, 1, n
            )
            chosen = workspace.current_path[depth - 1]
            old_mask = p512.start_masks[target_start]
            top = p512.undo_top + 1
            p512.undo_start[top] = UInt16(target_start - 1)
            p512.undo_mask[top] = old_mask
            p512.undo_top = top

            v_bit = _bit512(chosen)
            rest = _andnot512(old_mask, v_bit)
            next_start = target_start + 1
            t_bit = _bit512(target_start)
            n_bit = _bit512(next_start)
            p512.start_masks[target_start] = v_bit
            p512.start_masks[next_start] = rest
            p512.cell_starts = _or512(p512.cell_starts, n_bit)
            p512.non_singletons = _andnot512(p512.non_singletons, t_bit)
            p512.non_singleton_vertices = _andnot512(p512.non_singleton_vertices, v_bit)
            if _issingle512(rest)
                p512.non_singleton_vertices = _andnot512(p512.non_singleton_vertices, rest)
                p512.vertex_start[_first_bit512(rest)] = UInt16(next_start - 1)
            else
                p512.non_singletons = _or512(p512.non_singletons, n_bit)
                _packed512_set_vertex_start!(
                    p512.vertex_start, rest, UInt16(next_start - 1)
                )
            end
            p512.queued = t_bit
            p512.queued_singletons = t_bit
            p512.num_cells += 1
        end
    end

    symmetric = p512.symmetric
    trace = UInt64(0xcbf29ce484222325)
    do_trace = compute_target && 2 <= depth <= _TRACE_MAX_DEPTH && !iszero(target_start)
    use_trace = do_trace && workspace.has_best
    find_canon = workspace.find_canonical
    eq_first = use_trace && @inbounds workspace.equal_first[depth - 1]
    vs_best = use_trace && find_canon ? (@inbounds workspace.versus_best[depth - 1]) : 1
    first_len = use_trace ? (@inbounds workspace.first_trace_len[depth]) : 0
    cur_trace = workspace.cur_trace
    first_trace = workspace.first_trace
    best_trace = workspace.best_trace
    step_idx = 0
    aborted = false
    while !_iszero512(p512.non_singletons)
        qs = p512.queued_singletons
        if !_iszero512(qs)
            start = _first_bit512(qs)
            sbit = _bit512(start)
            p512.queued_singletons = _andnot512(qs, sbit)
            p512.queued = _andnot512(p512.queued, sbit)
            delta = if symmetric
                _packed512_split_singleton_sym!(p512, start)
            else
                _packed512_split_singleton_dir!(p512, start)
            end
            p512.num_cells += delta
            if delta > 0
                cs = p512.cell_starts
                trace =
                    (
                        trace ⊻ (start % UInt64) ⊻ (cs[1] ⊻ cs[2] ⊻ cs[3] ⊻ cs[4]) ⊻
                        (cs[5] ⊻ cs[6] ⊻ cs[7] ⊻ cs[8])
                    ) * 0x100000001b3
                if do_trace && step_idx < _TRACE_MAX_STEPS - 1
                    step_idx += 1
                    step_sig =
                        (UInt64(1) << 63) | ((p512.num_cells % UInt64) << 42) |
                        (trace & ((UInt64(1) << 42) - UInt64(1)))
                    @inbounds cur_trace[step_idx, depth] = step_sig
                    if use_trace
                        if eq_first && (
                            step_idx > first_len ||
                            @inbounds(first_trace[step_idx, depth]) != step_sig
                        )
                            eq_first = false
                        end
                        if iszero(vs_best)
                            bt = @inbounds best_trace[step_idx, depth]
                            if step_sig != bt
                                vs_best = step_sig > bt ? -1 : 1
                            end
                        end
                        if !eq_first && vs_best > 0
                            aborted = true
                            break
                        end
                    end
                end
            end
        else
            q = p512.queued
            _iszero512(q) && break
            start = _first_bit512(q)
            p512.queued = _andnot512(q, _bit512(start))
            delta = _packed512_split_multi!(p512, start, n)
            p512.num_cells += delta
            if delta > 0
                cs = p512.cell_starts
                trace =
                    (
                        trace ⊻ (start % UInt64) ⊻ (cs[1] ⊻ cs[2] ⊻ cs[3] ⊻ cs[4]) ⊻
                        (cs[5] ⊻ cs[6] ⊻ cs[7] ⊻ cs[8])
                    ) * 0x100000001b3
                if do_trace && step_idx < _TRACE_MAX_STEPS - 1
                    step_idx += 1
                    step_sig =
                        (UInt64(1) << 63) | ((p512.num_cells % UInt64) << 42) |
                        (trace & ((UInt64(1) << 42) - UInt64(1)))
                    @inbounds cur_trace[step_idx, depth] = step_sig
                    if use_trace
                        if eq_first && (
                            step_idx > first_len ||
                            @inbounds(first_trace[step_idx, depth]) != step_sig
                        )
                            eq_first = false
                        end
                        if iszero(vs_best)
                            bt = @inbounds best_trace[step_idx, depth]
                            if step_sig != bt
                                vs_best = step_sig > bt ? -1 : 1
                            end
                        end
                        if !eq_first && vs_best > 0
                            aborted = true
                            break
                        end
                    end
                end
            end
        end
    end

    if aborted
        workspace.trace_active = true
        workspace.trace_aborted = true
        p512.target = 0
        workspace.refinement_rounds += 1
        return nothing
    end

    ns = p512.non_singletons
    if _iszero512(ns)
        p512.target = 0
        h = (trace ⊻ (n % UInt64)) * 0x100000001b3
        code_u = ((n % UInt64) << 42) | (h & ((UInt64(1) << 42) - UInt64(1)))
        p512.code = reinterpret(Int, code_u)
    else
        cs = p512.cell_starts
        h = (trace ⊻ cs[1]) * 0x100000001b3
        h = (h ⊻ cs[2]) * 0x100000001b3
        h = (h ⊻ cs[3]) * 0x100000001b3
        h = (h ⊻ cs[4]) * 0x100000001b3
        h = (h ⊻ cs[5]) * 0x100000001b3
        h = (h ⊻ cs[6]) * 0x100000001b3
        h = (h ⊻ cs[7]) * 0x100000001b3
        h = (h ⊻ cs[8]) * 0x100000001b3
        h = (h ⊻ (p512.num_cells % UInt64)) * 0x100000001b3
        code_u = ((p512.num_cells % UInt64) << 42) | (h & ((UInt64(1) << 42) - UInt64(1)))
        p512.code = reinterpret(Int, code_u)
    end
    if do_trace
        step_idx += 1
        @inbounds cur_trace[step_idx, depth] = code_u
        @inbounds workspace.cur_trace_len[depth] = step_idx
        if use_trace
            if eq_first &&
                (step_idx != first_len || @inbounds(first_trace[step_idx, depth]) != code_u)
                eq_first = false
            end
            if iszero(vs_best)
                bt = @inbounds best_trace[step_idx, depth]
                if code_u != bt
                    vs_best = code_u > bt ? -1 : 1
                end
            end
            if !eq_first && vs_best > 0
                workspace.trace_active = true
                workspace.trace_aborted = true
                p512.target = 0
                workspace.refinement_rounds += 1
                return nothing
            end
        end
        workspace.trace_active = true
        workspace.trace_aborted = false
        workspace.trace_eq_first = eq_first
        workspace.trace_vs_best = vs_best
    end
    if !_iszero512(ns)
        target = if !compute_target
            0
        elseif depth <= 100 && !_issingle512(ns) && _popcnt512(ns) <= 32
            _packed512_best_cell(p512)
        else
            best = 0
            best_sz = typemax(Int)
            @inbounds for wi in 0:7
                w = ns[wi + 1]
                base = wi * 64 + 1
                while !iszero(w)
                    start = trailing_zeros(w) + base
                    w &= w - UInt64(1)
                    sz = _popcnt512(p512.start_masks[start])
                    if sz < best_sz
                        best = start
                        best_sz = sz
                        sz == 2 && break
                    end
                end
                best_sz == 2 && break
            end
            best
        end
        p512.target = target
    end
    workspace.refinement_rounds += 1
    return nothing
end

struct _DirectedPacked512Refine
    p512::Packed512RefinementScratch
end

_directed_node_codes(::_DirectedPacked512Refine)::Bool = true
@inline _directed_supports_walks(::_DirectedPacked512Refine)::Bool = true

@inline function _directed_walk_step!(
    refine::_DirectedPacked512Refine,
    workspace::DirectedCanonicalizationWorkspace,
    graph::G,
    child_depth::Int,
    target_start::Int,
)::Tuple{Int,Bool} where {G}
    p512 = refine.p512
    _packed512_refine!(
        workspace, p512, graph.num_vertices, child_depth, target_start, false
    )
    return (p512.code, _iszero512(p512.non_singletons))
end

@inline function _directed_walk_cell_size(
    refine::_DirectedPacked512Refine, target_start::Int
)::Int
    p512 = refine.p512
    _iszero512(_and512(p512.cell_starts, _bit512(target_start))) && return 0
    return _popcnt512(@inbounds p512.start_masks[target_start])
end

@inline function _directed_walk_pick_member(
    refine::_DirectedPacked512Refine, target_start::Int, k::Int
)::Int
    m = @inbounds refine.p512.start_masks[target_start]
    rem = k
    for wi in 0:7
        w = m[wi + 1]
        c = count_ones(w)
        if rem <= c
            for _ in 1:(rem - 1)
                w &= w - UInt64(1)
            end
            return trailing_zeros(w) + wi * 64 + 1
        end
        rem -= c
    end
    return _first_bit512(m)
end

@inline function _directed_walk_is_automorphism(
    refine::_DirectedPacked512Refine,
    workspace::DirectedCanonicalizationWorkspace,
    ::G,
    n::Int,
    reference::Vector{Int},
)::Bool where {G}
    return _packed512_is_automorphism(refine.p512, workspace.inverse_mapping, reference, n)
end

@inline function (refine::_DirectedPacked512Refine)(
    workspace::DirectedCanonicalizationWorkspace, graph::G, depth::Int, singleton_color::Int
)::Nothing where {G}
    _packed512_refine!(workspace, refine.p512, graph.num_vertices, depth, singleton_color)
    return nothing
end

@inline function _directed_target(
    refine::_DirectedPacked512Refine, ::DirectedCanonicalizationWorkspace, ::G, ::Int
)::Int where {G}
    return refine.p512.target
end

@inline function _directed_node_code(
    refine::_DirectedPacked512Refine, ::DirectedCanonicalizationWorkspace, ::G, ::Int
)::Int where {G}
    return refine.p512.code
end

@inline function _directed_leaf_inverse!(
    refine::_DirectedPacked512Refine,
    workspace::DirectedCanonicalizationWorkspace,
    n::Int,
    ::Int,
)::Nothing
    masks = refine.p512.start_masks
    inv = workspace.inverse_mapping
    @inbounds for pos in 1:n
        inv[pos] = _first_bit512(masks[pos])
    end
    return nothing
end

@inline function _directed_prepare_child!(
    ::_DirectedPacked512Refine,
    ::DirectedCanonicalizationWorkspace,
    ::Int,
    ::Int,
    ::Int,
    ::Int,
    ::Int,
)::Nothing
    return nothing
end

@inline function _directed_restore_parent!(
    refine::_DirectedPacked512Refine, ::DirectedCanonicalizationWorkspace, child_depth::Int
)::Nothing
    p512 = refine.p512
    @inbounds begin
        mark = p512.undo_mark[child_depth]
        top = p512.undo_top
        while top > mark
            p512.start_masks[Int(p512.undo_start[top]) + 1] = p512.undo_mask[top]
            top -= 1
        end
        p512.undo_top = mark
        p512.cell_starts = p512.cell_starts_stack[child_depth]
        p512.non_singletons = p512.non_singletons_stack[child_depth]
        p512.non_singleton_vertices = p512.ns_verts_stack[child_depth]
        p512.num_cells = p512.cells_stack[child_depth]
        copyto!(
            p512.vertex_start,
            1,
            p512.vertex_start_stack,
            (child_depth - 1) * p512.cap + 1,
            p512.n,
        )
    end
    return nothing
end

function _directed_target_members!(
    refine::_DirectedPacked512Refine,
    workspace::DirectedCanonicalizationWorkspace,
    ::G,
    depth::Int,
    target_start::Int,
)::Int where {G}
    mask = @inbounds refine.p512.start_masks[target_start]
    base = @inbounds workspace.target_offsets[depth]
    total = _popcnt512(mask)
    _ensure_target_capacity!(workspace, base + total)
    count = 0
    @inbounds for wi in 0:7
        w = mask[wi + 1]
        vbase = wi * 64 + 1
        while !iszero(w)
            count += 1
            workspace.target_members[base + count] = trailing_zeros(w) + vbase
            w &= w - UInt64(1)
        end
    end
    @inbounds workspace.target_offsets[depth + 1] = base + count
    return count
end

function _directed_leaf_hash(
    refine::_DirectedPacked512Refine, workspace::DirectedCanonicalizationWorkspace, graph::G
)::UInt64 where {G}
    p512 = refine.p512
    n = graph.num_vertices
    inv = workspace.inverse_mapping
    pos = workspace.refined_colors
    @inbounds for c in 1:n
        pos[inv[c]] = c
    end
    h = UInt64(0xcbf29ce484222325)
    @inbounds for c in 1:n
        row = p512.out_rows[inv[c]]
        s = UInt64(0)
        x = UInt64(0)
        for wi in 0:7
            w = row[wi + 1]
            vbase = wi * 64 + 1
            while !iszero(w)
                v = trailing_zeros(w) + vbase
                w &= w - UInt64(1)
                k = (pos[v] % UInt64) * 0x9e3779b97f4a7c15
                s += k
                x ⊻= k
            end
        end
        h = (h ⊻ s ⊻ (x << 1)) * 0x100000001b3
    end
    return iszero(h) ? UInt64(1) : h
end

@inline function _directed_twins(
    refine::_DirectedPacked512Refine, ::G, left::Int, right::Int
)::Bool where {G}
    left == right && return true
    p512 = refine.p512
    lb = _bit512(left)
    rb = _bit512(right)
    @inbounds begin
        ol = p512.out_rows[left]
        or = p512.out_rows[right]
        _iszero512(_and512(ol, lb)) == _iszero512(_and512(or, rb)) || return false
        _iszero512(_and512(ol, rb)) == _iszero512(_and512(or, lb)) || return false
        mask = _not512(_or512(lb, rb))
        _and512(ol, mask) == _and512(or, mask) || return false
        if !p512.symmetric
            il = p512.in_rows[left]
            ir = p512.in_rows[right]
            _and512(il, mask) == _and512(ir, mask) || return false
        end
    end
    return true
end

function _packed512_is_automorphism(
    p512::Packed512RefinementScratch, current::Vector{Int}, reference::Vector{Int}, n::Int
)::Bool
    perm = p512.perm
    perm_word = p512.cur_pos
    perm_mask = p512.keys
    wb = p512.word_buf
    @inbounds begin
        for wi in 1:8
            wb[wi] = UInt64(0)
        end
        for pos in 1:n
            src = current[pos]
            dst = reference[pos]
            perm[src] = dst
            d0 = dst - 1
            w = (d0 >> 6) + 1
            b = UInt64(1) << (d0 & 63)
            perm_word[src] = w
            perm_mask[src] = reinterpret(Int, b)
            src == dst && (wb[w] |= b)
        end
    end
    fixed_mask = @inbounds (wb[1], wb[2], wb[3], wb[4], wb[5], wb[6], wb[7], wb[8])
    all_mask = _all_mask512(n)
    moved_mask = _andnot512(all_mask, fixed_mask)
    out_rows = p512.out_rows
    if p512.symmetric
        @inbounds for wi in 0:7
            ms = moved_mask[wi + 1]
            sbase = wi * 64 + 1
            while !iszero(ms)
                tz = trailing_zeros(ms)
                source = tz + sbase
                ms &= ms - UInt64(1)
                image = perm[source]
                row_s = out_rows[source]
                row_i = out_rows[image]
                _popcnt512(row_s) == _popcnt512(row_i) || return false
                _and512(row_s, fixed_mask) == _and512(row_i, fixed_mask) || return false
                upper = ~((UInt64(1) << tz) - UInt64(1))
                mw = row_s[wi + 1] & moved_mask[wi + 1] & upper
                while !iszero(mw)
                    t = trailing_zeros(mw) + sbase
                    mw &= mw - UInt64(1)
                    iszero(row_i[perm_word[t]] & reinterpret(UInt64, perm_mask[t])) &&
                        return false
                end
                for ti in (wi + 1):7
                    mw2 = row_s[ti + 1] & moved_mask[ti + 1]
                    tbase = ti * 64 + 1
                    while !iszero(mw2)
                        t = trailing_zeros(mw2) + tbase
                        mw2 &= mw2 - UInt64(1)
                        iszero(row_i[perm_word[t]] & reinterpret(UInt64, perm_mask[t])) &&
                            return false
                    end
                end
            end
        end
    else
        in_rows = p512.in_rows
        @inbounds for wi in 0:7
            ms = moved_mask[wi + 1]
            sbase = wi * 64 + 1
            while !iszero(ms)
                source = trailing_zeros(ms) + sbase
                ms &= ms - UInt64(1)
                image = perm[source]
                row_s = out_rows[source]
                row_i = out_rows[image]
                _popcnt512(row_s) == _popcnt512(row_i) || return false
                _and512(row_s, fixed_mask) == _and512(row_i, fixed_mask) || return false
                _and512(in_rows[source], fixed_mask) ==
                _and512(in_rows[image], fixed_mask) || return false
                for ti in 0:7
                    mw = row_s[ti + 1] & moved_mask[ti + 1]
                    tbase = ti * 64 + 1
                    while !iszero(mw)
                        t = trailing_zeros(mw) + tbase
                        mw &= mw - UInt64(1)
                        iszero(row_i[perm_word[t]] & reinterpret(UInt64, perm_mask[t])) &&
                            return false
                    end
                end
            end
        end
    end
    return true
end

function _directed_leaf_compare(
    refine::_DirectedPacked512Refine,
    workspace::DirectedCanonicalizationWorkspace,
    graph::G,
    ::Int,
    reference::Vector{Int},
)::Int where {G}
    p512 = refine.p512
    n = graph.num_vertices
    current = workspace.inverse_mapping
    _packed512_is_automorphism(p512, current, reference, n) && return 0

    cur_pos = p512.cur_pos
    ref_pos = p512.ref_pos
    @inbounds for pos in 1:n
        cur_pos[current[pos]] = pos
        ref_pos[reference[pos]] = pos
    end
    out_rows = p512.out_rows
    row_cur = p512.row_cur
    row_ref = p512.row_ref
    @inbounds for i in 1:n
        rc = out_rows[current[i]]
        rr = out_rows[reference[i]]
        for wi in 1:8
            row_cur[wi] = UInt64(0)
            row_ref[wi] = UInt64(0)
        end
        for wi in 0:7
            w = rc[wi + 1]
            vbase = wi * 64 + 1
            while !iszero(w)
                c0 = cur_pos[trailing_zeros(w) + vbase] - 1
                w &= w - UInt64(1)
                row_cur[(c0 >> 6) + 1] |= UInt64(1) << (c0 & 63)
            end
        end
        for wi in 0:7
            w = rr[wi + 1]
            vbase = wi * 64 + 1
            while !iszero(w)
                c0 = ref_pos[trailing_zeros(w) + vbase] - 1
                w &= w - UInt64(1)
                row_ref[(c0 >> 6) + 1] |= UInt64(1) << (c0 & 63)
            end
        end
        for wi in 1:8
            d = row_cur[wi] ⊻ row_ref[wi]
            if !iszero(d)
                return iszero(row_cur[wi] & (UInt64(1) << trailing_zeros(d))) ? -1 : 1
            end
        end
    end
    return 0
end

# --- Direct ColoredMultigraph loader and driver for Packed512 ---

function _packed512_load_multigraph!(
    p512::Packed512RefinementScratch, g::ColoredMultigraph{D}, n::Int
)::Int where {D}
    (_uniform_edge_colors(g) && _all_unit_multiplicities(g.multiplicities)) || return -1
    out_rows = p512.out_rows
    in_rows = p512.in_rows
    out_u64 = reinterpret(UInt64, out_rows)
    in_u64 = reinterpret(UInt64, in_rows)
    fill!(view(out_u64, 1:(8 * n)), UInt64(0))
    D && fill!(view(in_u64, 1:(8 * n)), UInt64(0))
    offsets = g.offsets
    targets = g.targets

    if !D
        @inbounds for u in 1:n
            u0 = u - 1
            u_base = u0 * 8
            u_word = (u0 >> 6) + 1
            u_mask = UInt64(1) << (u0 & 63)
            for idx in offsets[u]:(offsets[u + 1] - 1)
                v0 = targets[idx] - 1
                out_u64[u_base + (v0 >> 6) + 1] |= UInt64(1) << (v0 & 63)
                u0 != v0 && (out_u64[v0 * 8 + u_word] |= u_mask)
            end
        end
    else
        @inbounds for u in 1:n
            u0 = u - 1
            u_base = u0 * 8
            u_word = (u0 >> 6) + 1
            u_mask = UInt64(1) << (u0 & 63)
            for idx in offsets[u]:(offsets[u + 1] - 1)
                v0 = targets[idx] - 1
                out_u64[u_base + (v0 >> 6) + 1] |= UInt64(1) << (v0 & 63)
                in_u64[v0 * 8 + u_word] |= u_mask
            end
        end
    end

    all_mask = _all_mask512(n)
    z = _zero512()
    visited = (
        UInt64(1),
        UInt64(0),
        UInt64(0),
        UInt64(0),
        UInt64(0),
        UInt64(0),
        UInt64(0),
        UInt64(0),
    )
    frontier = visited
    @inbounds while !_iszero512(frontier)
        next = z
        for wi in 0:7
            fw = frontier[wi + 1]
            vbase = wi * 64 + 1
            while !iszero(fw)
                v = trailing_zeros(fw) + vbase
                fw &= fw - UInt64(1)
                next = _or512(next, D ? _or512(out_rows[v], in_rows[v]) : out_rows[v])
            end
        end
        frontier = _andnot512(next, visited)
        visited = _or512(visited, frontier)
        visited == all_mask && break
    end
    visited == all_mask || return 0

    max_deg = 0
    sym = true
    if D
        @inbounds for v in 1:n
            d = offsets[v + 1] - offsets[v]
            d > max_deg && (max_deg = d)
            if sym && out_rows[v] != in_rows[v]
                sym = false
            end
        end
    else
        @inbounds for v in 1:n
            d = _popcnt512(out_rows[v])
            d > max_deg && (max_deg = d)
        end
    end
    p512.symmetric = !D || sym
    p512.max_out_degree = max_deg
    p512.n = n
    return 1
end

function _canonicalize_directed_packed512!(
    buffer::DirectedCanonicalizationBuffer,
    workspace::DirectedCanonicalizationWorkspace,
    p512::Packed512RefinementScratch,
    n::Int,
    vertex_colors::AbstractVector{<:Integer},
)::DirectedCanonicalizationBuffer
    @inbounds for v in 1:n
        workspace.colors[v] = Int(vertex_colors[v])
    end
    _start_directed_workspace_search!(workspace, n)
    _directed_workspace_initialize_colors!(workspace, n)
    _search_directed_partition_workspace!(
        _DirectedPacked512Refine(p512), workspace, _PackedGraphRef(n), 1, true, 0
    )
    workspace.has_best ||
        error("Internal error: directed canonical search produced no candidate.")
    return _write_directed_buffer_packed128!(
        buffer, n, workspace.best_inverse_mapping, _directed_reported_order(workspace)
    )
end

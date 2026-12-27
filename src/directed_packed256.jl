# --- Packed four-word (NTuple{4,UInt64}) McKay-DFS kernel for simple graphs (129..256) ---

const Bit256 = NTuple{4,UInt64}

@inline _zero256()::Bit256 = (UInt64(0), UInt64(0), UInt64(0), UInt64(0))
@inline _iszero256(a::Bit256)::Bool = iszero(a[1] | a[2] | a[3] | a[4])
@inline _and256(a::Bit256, b::Bit256)::Bit256 =
    (a[1] & b[1], a[2] & b[2], a[3] & b[3], a[4] & b[4])
@inline _or256(a::Bit256, b::Bit256)::Bit256 =
    (a[1] | b[1], a[2] | b[2], a[3] | b[3], a[4] | b[4])
@inline _xor256(a::Bit256, b::Bit256)::Bit256 =
    (a[1] ⊻ b[1], a[2] ⊻ b[2], a[3] ⊻ b[3], a[4] ⊻ b[4])
@inline _not256(a::Bit256)::Bit256 = (~a[1], ~a[2], ~a[3], ~a[4])
@inline _andnot256(a::Bit256, b::Bit256)::Bit256 =
    (a[1] & ~b[1], a[2] & ~b[2], a[3] & ~b[3], a[4] & ~b[4])
@inline _popcnt256(a::Bit256)::Int =
    count_ones(a[1]) + count_ones(a[2]) + count_ones(a[3]) + count_ones(a[4])
@inline _issingle256(a::Bit256)::Bool = _popcnt256(a) == 1

@inline function _bit256_0(idx::Int)::Bit256
    w = idx >> 6
    bit = UInt64(1) << (idx & 63)
    return (
        ifelse(w == 0, bit, UInt64(0)),
        ifelse(w == 1, bit, UInt64(0)),
        ifelse(w == 2, bit, UInt64(0)),
        ifelse(w == 3, bit, UInt64(0)),
    )
end

@inline _bit256(v::Int)::Bit256 = _bit256_0((v - 1) & 255)

@inline function _first_bit256(m::Bit256)::Int
    !iszero(m[1]) && return trailing_zeros(m[1]) + 1
    !iszero(m[2]) && return trailing_zeros(m[2]) + 65
    !iszero(m[3]) && return trailing_zeros(m[3]) + 129
    return trailing_zeros(m[4]) + 193
end

@inline function _all_mask256(n::Int)::Bit256
    w1 = n >= 64 ? typemax(UInt64) : (UInt64(1) << n) - UInt64(1)
    w2 = if n >= 128
        typemax(UInt64)
    elseif n <= 64
        UInt64(0)
    else
        (UInt64(1) << (n - 64)) - UInt64(1)
    end
    w3 = if n >= 192
        typemax(UInt64)
    elseif n <= 128
        UInt64(0)
    else
        (UInt64(1) << (n - 128)) - UInt64(1)
    end
    w4 = if n >= 256
        typemax(UInt64)
    elseif n <= 192
        UInt64(0)
    else
        (UInt64(1) << (n - 192)) - UInt64(1)
    end
    return (w1, w2, w3, w4)
end

@inline function _clear_first_bit256(m::Bit256)::Bit256
    !iszero(m[1]) && return (m[1] & (m[1] - UInt64(1)), m[2], m[3], m[4])
    !iszero(m[2]) && return (m[1], m[2] & (m[2] - UInt64(1)), m[3], m[4])
    !iszero(m[3]) && return (m[1], m[2], m[3] & (m[3] - UInt64(1)), m[4])
    return (m[1], m[2], m[3], m[4] & (m[4] - UInt64(1)))
end

mutable struct Packed256RefinementScratch
    out_rows::Vector{Bit256}
    in_rows::Vector{Bit256}
    symmetric::Bool
    max_out_degree::Int
    n::Int
    cell_starts::Bit256
    non_singletons::Bit256
    non_singleton_vertices::Bit256
    queued::Bit256
    queued_singletons::Bit256
    start_masks::Vector{Bit256}
    # 0-based cell start (`start - 1` in `0:255`) for each vertex.
    vertex_start::Vector{UInt8}
    # Backtracking stacks indexed by search depth (1..258) and split undo log (1..256).
    cell_starts_stack::Vector{Bit256}
    non_singletons_stack::Vector{Bit256}
    ns_verts_stack::Vector{Bit256}
    cells_stack::Vector{Int}
    undo_mark::Vector{Int}
    vertex_start_stack::Matrix{UInt8}
    # 0-based start (`start - 1` in `0:255`) so `start == 256` fits in `UInt8`.
    undo_start::Vector{UInt8}
    undo_mask::Vector{Bit256}
    undo_top::Int
    num_cells::Int
    # Scratch for multi-vertex splitting and leaf comparison.
    keys::Vector{Int}
    order::Vector{Int}
    frag_masks::Vector{Bit256}
    bucket_masks::Vector{Bit256}
    perm::Vector{Int}
    cur_pos::Vector{Int}
    ref_pos::Vector{Int}
    target::Int
    code::Int
end

function Packed256RefinementScratch(capacity::Integer)
    cap = Int(capacity) > 128 ? min(Int(capacity), 256) : 0
    z = _zero256()
    if iszero(cap)
        return Packed256RefinementScratch(
            Bit256[],
            Bit256[],
            true,
            0,
            0,
            z,
            z,
            z,
            z,
            z,
            Bit256[],
            UInt8[],
            Bit256[],
            Bit256[],
            Bit256[],
            Int[],
            Int[],
            Matrix{UInt8}(undef, 0, 0),
            UInt8[],
            Bit256[],
            0,
            0,
            Int[],
            Int[],
            Bit256[],
            Bit256[],
            Int[],
            Int[],
            Int[],
            0,
            0,
        )
    end
    return Packed256RefinementScratch(
        fill(z, cap),
        fill(z, cap),
        true,
        0,
        0,
        z,
        z,
        z,
        z,
        z,
        fill(z, cap),
        zeros(UInt8, cap),
        fill(z, cap + 2),
        fill(z, cap + 2),
        fill(z, cap + 2),
        zeros(Int, cap + 2),
        zeros(Int, cap + 2),
        Matrix{UInt8}(undef, cap, cap + 2),
        zeros(UInt8, cap),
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
        0,
        0,
    )
end

@inline function _packed256_set_vertex_start!(
    vertex_start::Vector{UInt8}, mask::Bit256, start0::UInt8
)::Nothing
    w1, w2, w3, w4 = mask
    @inbounds while !iszero(w1)
        vertex_start[trailing_zeros(w1) + 1] = start0
        w1 &= w1 - UInt64(1)
    end
    @inbounds while !iszero(w2)
        vertex_start[trailing_zeros(w2) + 65] = start0
        w2 &= w2 - UInt64(1)
    end
    @inbounds while !iszero(w3)
        vertex_start[trailing_zeros(w3) + 129] = start0
        w3 &= w3 - UInt64(1)
    end
    @inbounds while !iszero(w4)
        vertex_start[trailing_zeros(w4) + 193] = start0
        w4 &= w4 - UInt64(1)
    end
    return nothing
end

@inline function _packed256_touched_starts(
    vertex_start::Vector{UInt8}, touched::Bit256
)::Bit256
    s1 = UInt64(0)
    s2 = UInt64(0)
    s3 = UInt64(0)
    s4 = UInt64(0)
    w1, w2, w3, w4 = touched
    @inbounds while !iszero(w1)
        idx = Int(vertex_start[trailing_zeros(w1) + 1])
        w1 &= w1 - UInt64(1)
        b = UInt64(1) << (idx & 63)
        q = idx >> 6
        s1 |= ifelse(q == 0, b, UInt64(0))
        s2 |= ifelse(q == 1, b, UInt64(0))
        s3 |= ifelse(q == 2, b, UInt64(0))
        s4 |= ifelse(q == 3, b, UInt64(0))
    end
    @inbounds while !iszero(w2)
        idx = Int(vertex_start[trailing_zeros(w2) + 65])
        w2 &= w2 - UInt64(1)
        b = UInt64(1) << (idx & 63)
        q = idx >> 6
        s1 |= ifelse(q == 0, b, UInt64(0))
        s2 |= ifelse(q == 1, b, UInt64(0))
        s3 |= ifelse(q == 2, b, UInt64(0))
        s4 |= ifelse(q == 3, b, UInt64(0))
    end
    @inbounds while !iszero(w3)
        idx = Int(vertex_start[trailing_zeros(w3) + 129])
        w3 &= w3 - UInt64(1)
        b = UInt64(1) << (idx & 63)
        q = idx >> 6
        s1 |= ifelse(q == 0, b, UInt64(0))
        s2 |= ifelse(q == 1, b, UInt64(0))
        s3 |= ifelse(q == 2, b, UInt64(0))
        s4 |= ifelse(q == 3, b, UInt64(0))
    end
    @inbounds while !iszero(w4)
        idx = Int(vertex_start[trailing_zeros(w4) + 193])
        w4 &= w4 - UInt64(1)
        b = UInt64(1) << (idx & 63)
        q = idx >> 6
        s1 |= ifelse(q == 0, b, UInt64(0))
        s2 |= ifelse(q == 1, b, UInt64(0))
        s3 |= ifelse(q == 2, b, UInt64(0))
        s4 |= ifelse(q == 3, b, UInt64(0))
    end
    return (s1, s2, s3, s4)
end

@inline function _packed256_apply_fragments!(
    p256::Packed256RefinementScratch, start::Int, old_mask::Bit256, fragments::Int
)::Int
    top = p256.undo_top + 1
    @inbounds p256.undo_start[top] = UInt8(start - 1)
    @inbounds p256.undo_mask[top] = old_mask
    p256.undo_top = top

    start_bit = _bit256(start)
    cell_starts = p256.cell_starts
    queued = p256.queued
    queued_singletons = p256.queued_singletons
    was_queued = !_iszero256(_and256(queued, start_bit))
    non_singletons = _andnot256(p256.non_singletons, start_bit)
    ns_verts = p256.non_singleton_vertices
    start_masks = p256.start_masks
    vstart = p256.vertex_start
    frag_masks = p256.frag_masks
    largest_start = start
    largest_size = 0
    frag_start = start
    @inbounds for i in 1:fragments
        m = frag_masks[i]
        sz = _popcnt256(m)
        fbit = _bit256(frag_start)
        i > 1 && (cell_starts = _or256(cell_starts, fbit))
        start_masks[frag_start] = m
        if sz == 1
            ns_verts = _andnot256(ns_verts, m)
            i > 1 && (vstart[_first_bit256(m)] = UInt8(frag_start - 1))
            queued_singletons = _or256(queued_singletons, fbit)
        else
            non_singletons = _or256(non_singletons, fbit)
            if i > 1
                _packed256_set_vertex_start!(vstart, m, UInt8(frag_start - 1))
            end
        end
        queued = _or256(queued, fbit)
        if sz > largest_size
            largest_size = sz
            largest_start = frag_start
        end
        frag_start += sz
    end
    if !was_queued
        lbit = _bit256(largest_start)
        queued = _andnot256(queued, lbit)
        queued_singletons = _andnot256(queued_singletons, lbit)
    end
    p256.cell_starts = cell_starts
    p256.non_singletons = non_singletons
    p256.non_singleton_vertices = ns_verts
    p256.queued = queued
    p256.queued_singletons = queued_singletons
    return fragments - 1
end

@inline function _packed256_apply_2way!(
    p256::Packed256RefinementScratch, start::Int, cell::Bit256, miss::Bit256, hit::Bit256
)::Int
    top = p256.undo_top + 1
    @inbounds p256.undo_start[top] = UInt8(start - 1)
    @inbounds p256.undo_mask[top] = cell
    p256.undo_top = top

    miss_sz = _popcnt256(miss)
    hit_sz = _popcnt256(hit)
    mid = start + miss_sz
    start_bit = _bit256(start)
    mid_bit = _bit256(mid)
    queued = p256.queued
    was_queued = !_iszero256(_and256(queued, start_bit))

    @inbounds p256.start_masks[start] = miss
    @inbounds p256.start_masks[mid] = hit
    p256.cell_starts = _or256(p256.cell_starts, mid_bit)
    if miss_sz == 1
        p256.non_singletons = _andnot256(p256.non_singletons, start_bit)
        p256.non_singleton_vertices = _andnot256(p256.non_singleton_vertices, miss)
    end
    if hit_sz == 1
        p256.non_singleton_vertices = _andnot256(p256.non_singleton_vertices, hit)
        @inbounds p256.vertex_start[_first_bit256(hit)] = UInt8(mid - 1)
    else
        p256.non_singletons = _or256(p256.non_singletons, mid_bit)
        _packed256_set_vertex_start!(p256.vertex_start, hit, UInt8(mid - 1))
    end
    if was_queued
        miss_sz == 1 && (p256.queued_singletons = _or256(p256.queued_singletons, start_bit))
        p256.queued = _or256(queued, mid_bit)
        hit_sz == 1 && (p256.queued_singletons = _or256(p256.queued_singletons, mid_bit))
    elseif miss_sz < hit_sz
        p256.queued = _or256(queued, start_bit)
        miss_sz == 1 && (p256.queued_singletons = _or256(p256.queued_singletons, start_bit))
    else
        p256.queued = _or256(queued, mid_bit)
        hit_sz == 1 && (p256.queued_singletons = _or256(p256.queued_singletons, mid_bit))
    end
    return 1
end

@inline function _packed256_split_cell_sym!(
    p256::Packed256RefinementScratch, start::Int, nbrs::Bit256
)::Int
    cell = @inbounds p256.start_masks[start]
    hit = _and256(cell, nbrs)
    _iszero256(hit) && return 0
    miss = _andnot256(cell, hit)
    _iszero256(miss) && return 0
    return _packed256_apply_2way!(p256, start, cell, miss, hit)
end

function _packed256_split_singleton_sym!(
    p256::Packed256RefinementScratch, splitter_start::Int
)::Int
    v = _first_bit256(@inbounds p256.start_masks[splitter_start])
    nbrs = @inbounds p256.out_rows[v]
    touched = _and256(nbrs, p256.non_singleton_vertices)
    _iszero256(touched) && return 0
    ns = p256.non_singletons
    cand = if _popcnt256(ns) <= _popcnt256(touched)
        ns
    else
        _packed256_touched_starts(p256.vertex_start, touched)
    end
    new_cells = 0
    w1, w2, w3, w4 = cand
    while !iszero(w1)
        new_cells += _packed256_split_cell_sym!(p256, trailing_zeros(w1) + 1, nbrs)
        w1 &= w1 - UInt64(1)
    end
    while !iszero(w2)
        new_cells += _packed256_split_cell_sym!(p256, trailing_zeros(w2) + 65, nbrs)
        w2 &= w2 - UInt64(1)
    end
    while !iszero(w3)
        new_cells += _packed256_split_cell_sym!(p256, trailing_zeros(w3) + 129, nbrs)
        w3 &= w3 - UInt64(1)
    end
    while !iszero(w4)
        new_cells += _packed256_split_cell_sym!(p256, trailing_zeros(w4) + 193, nbrs)
        w4 &= w4 - UInt64(1)
    end
    return new_cells
end

@inline function _packed256_split_cell_dir!(
    p256::Packed256RefinementScratch, start::Int, to_v::Bit256, from_v::Bit256
)::Int
    cell = @inbounds p256.start_masks[start]
    h_to = _and256(cell, to_v)
    h_from = _and256(cell, from_v)
    if _iszero256(h_to)
        _iszero256(h_from) && return 0
        miss = _andnot256(cell, h_from)
        _iszero256(miss) && return 0
        return _packed256_apply_2way!(p256, start, cell, miss, h_from)
    elseif _iszero256(h_from)
        miss = _andnot256(cell, h_to)
        _iszero256(miss) && return 0
        return _packed256_apply_2way!(p256, start, cell, miss, h_to)
    end
    m0 = _andnot256(_andnot256(cell, to_v), from_v)
    m1 = _andnot256(h_from, h_to)
    m2 = _andnot256(h_to, h_from)
    m3 = _and256(h_to, h_from)
    fragments = 0
    @inbounds begin
        if !_iszero256(m0)
            fragments += 1
            p256.frag_masks[fragments] = m0
        end
        if !_iszero256(m1)
            fragments += 1
            p256.frag_masks[fragments] = m1
        end
        if !_iszero256(m2)
            fragments += 1
            p256.frag_masks[fragments] = m2
        end
        if !_iszero256(m3)
            fragments += 1
            p256.frag_masks[fragments] = m3
        end
    end
    fragments > 1 || return 0
    return _packed256_apply_fragments!(p256, start, cell, fragments)
end

function _packed256_split_singleton_dir!(
    p256::Packed256RefinementScratch, splitter_start::Int
)::Int
    v = _first_bit256(@inbounds p256.start_masks[splitter_start])
    @inbounds begin
        to_v = p256.in_rows[v]
        from_v = p256.out_rows[v]
    end
    touched = _and256(_or256(to_v, from_v), p256.non_singleton_vertices)
    _iszero256(touched) && return 0
    ns = p256.non_singletons
    cand = if _popcnt256(ns) <= _popcnt256(touched)
        ns
    else
        _packed256_touched_starts(p256.vertex_start, touched)
    end
    new_cells = 0
    w1, w2, w3, w4 = cand
    while !iszero(w1)
        new_cells += _packed256_split_cell_dir!(p256, trailing_zeros(w1) + 1, to_v, from_v)
        w1 &= w1 - UInt64(1)
    end
    while !iszero(w2)
        new_cells += _packed256_split_cell_dir!(p256, trailing_zeros(w2) + 65, to_v, from_v)
        w2 &= w2 - UInt64(1)
    end
    while !iszero(w3)
        new_cells += _packed256_split_cell_dir!(
            p256, trailing_zeros(w3) + 129, to_v, from_v
        )
        w3 &= w3 - UInt64(1)
    end
    while !iszero(w4)
        new_cells += _packed256_split_cell_dir!(
            p256, trailing_zeros(w4) + 193, to_v, from_v
        )
        w4 &= w4 - UInt64(1)
    end
    return new_cells
end

@inline function _packed256_split_cell_multi!(
    p256::Packed256RefinementScratch, start::Int, splitter::Bit256, touched::Bit256, n::Int
)::Int
    cell = @inbounds p256.start_masks[start]
    touched_cell = _and256(cell, touched)
    _iszero256(touched_cell) && return 0
    untouched = _andnot256(cell, touched_cell)
    out_rows = p256.out_rows

    if p256.symmetric
        buckets = p256.bucket_masks
        buckets_u64 = reinterpret(UInt64, buckets)
        min_k = typemax(Int)
        max_k = 0
        if !_iszero256(untouched)
            @inbounds buckets[1] = untouched
            min_k = 0
        end
        w1, w2, w3, w4 = touched_cell
        @inbounds while !iszero(w1)
            tz = trailing_zeros(w1)
            w1 &= w1 - UInt64(1)
            k = _popcnt256(_and256(out_rows[tz + 1], splitter))
            min_k = min(min_k, k)
            max_k = max(max_k, k)
            buckets_u64[k * 4 + 1] |= UInt64(1) << tz
        end
        @inbounds while !iszero(w2)
            tz = trailing_zeros(w2)
            w2 &= w2 - UInt64(1)
            k = _popcnt256(_and256(out_rows[tz + 65], splitter))
            min_k = min(min_k, k)
            max_k = max(max_k, k)
            buckets_u64[k * 4 + 2] |= UInt64(1) << tz
        end
        @inbounds while !iszero(w3)
            tz = trailing_zeros(w3)
            w3 &= w3 - UInt64(1)
            k = _popcnt256(_and256(out_rows[tz + 129], splitter))
            min_k = min(min_k, k)
            max_k = max(max_k, k)
            buckets_u64[k * 4 + 3] |= UInt64(1) << tz
        end
        @inbounds while !iszero(w4)
            tz = trailing_zeros(w4)
            w4 &= w4 - UInt64(1)
            k = _popcnt256(_and256(out_rows[tz + 193], splitter))
            min_k = min(min_k, k)
            max_k = max(max_k, k)
            buckets_u64[k * 4 + 4] |= UInt64(1) << tz
        end
        if min_k == max_k
            @inbounds buckets[min_k + 1] = _zero256()
            return 0
        end
        fragments = 0
        @inbounds for k in min_k:max_k
            bm = buckets[k + 1]
            _iszero256(bm) && continue
            buckets[k + 1] = _zero256()
            fragments += 1
            p256.frag_masks[fragments] = bm
        end
        return _packed256_apply_fragments!(p256, start, cell, fragments)
    end

    in_rows = p256.in_rows
    keys = p256.keys
    k1 = _iszero256(untouched) ? -1 : 0
    k2 = -1
    more_than_two = false
    min_k = _iszero256(untouched) ? typemax(Int) : 0
    @inbounds for wi in 0:3
        w = touched_cell[wi + 1]
        base = wi * 64 + 1
        while !iszero(w)
            u = trailing_zeros(w) + base
            w &= w - UInt64(1)
            k =
                (_popcnt256(_and256(out_rows[u], splitter)) << 9) |
                _popcnt256(_and256(in_rows[u], splitter))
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
        if !_iszero256(untouched)
            @inbounds p256.frag_masks[1] = untouched
            @inbounds p256.frag_masks[2] = touched_cell
        else
            l1 = UInt64(0)
            l2 = UInt64(0)
            l3 = UInt64(0)
            l4 = UInt64(0)
            w1, w2, w3, w4 = touched_cell
            @inbounds while !iszero(w1)
                tz = trailing_zeros(w1)
                w1 &= w1 - UInt64(1)
                keys[tz + 1] == min_k && (l1 |= UInt64(1) << tz)
            end
            @inbounds while !iszero(w2)
                tz = trailing_zeros(w2)
                w2 &= w2 - UInt64(1)
                keys[tz + 65] == min_k && (l2 |= UInt64(1) << tz)
            end
            @inbounds while !iszero(w3)
                tz = trailing_zeros(w3)
                w3 &= w3 - UInt64(1)
                keys[tz + 129] == min_k && (l3 |= UInt64(1) << tz)
            end
            @inbounds while !iszero(w4)
                tz = trailing_zeros(w4)
                w4 &= w4 - UInt64(1)
                keys[tz + 193] == min_k && (l4 |= UInt64(1) << tz)
            end
            low = (l1, l2, l3, l4)
            @inbounds p256.frag_masks[1] = low
            @inbounds p256.frag_masks[2] = _andnot256(cell, low)
        end
        return _packed256_apply_fragments!(p256, start, cell, 2)
    end

    buckets = p256.bucket_masks
    buckets_u64 = reinterpret(UInt64, buckets)
    min_out = _iszero256(untouched) ? n : 0
    max_out = 0
    @inbounds if !_iszero256(untouched)
        buckets[1] = untouched
    end
    @inbounds for wi in 0:3
        w = touched_cell[wi + 1]
        base = wi * 64 + 1
        while !iszero(w)
            tz = trailing_zeros(w)
            w &= w - UInt64(1)
            ok = keys[tz + base] >> 9
            min_out = min(min_out, ok)
            max_out = max(max_out, ok)
            buckets_u64[ok * 4 + wi + 1] |= UInt64(1) << tz
        end
    end
    order = p256.order
    fragments = 0
    @inbounds for ok in min_out:max_out
        m = buckets[ok + 1]
        _iszero256(m) && continue
        buckets[ok + 1] = _zero256()
        if _issingle256(m)
            fragments += 1
            p256.frag_masks[fragments] = m
            continue
        end
        m_zero = ok == 0 ? _and256(m, untouched) : _zero256()
        if !_iszero256(m_zero)
            fragments += 1
            p256.frag_masks[fragments] = m_zero
            m = _andnot256(m, m_zero)
            _iszero256(m) && continue
            if _issingle256(m)
                fragments += 1
                p256.frag_masks[fragments] = m
                continue
            end
        end
        min_ik = typemax(Int)
        max_ik = 0
        for wi in 0:3
            bw = m[wi + 1]
            base = wi * 64 + 1
            while !iszero(bw)
                u = trailing_zeros(bw) + base
                bw &= bw - UInt64(1)
                ik = keys[u] & 511
                ik < min_ik && (min_ik = ik)
                ik > max_ik && (max_ik = ik)
            end
        end
        if min_ik == max_ik
            fragments += 1
            p256.frag_masks[fragments] = m
            continue
        end
        ik_span = max_ik - min_ik + 1
        frag_u64 = reinterpret(UInt64, p256.frag_masks)
        if fragments + ik_span <= n
            z = _zero256()
            for slot in (fragments + 1):(fragments + ik_span)
                p256.frag_masks[slot] = z
            end
            for wi in 0:3
                bw = m[wi + 1]
                base = wi * 64 + 1
                while !iszero(bw)
                    tz = trailing_zeros(bw)
                    bw &= bw - UInt64(1)
                    ik = keys[tz + base] & 511
                    frag_u64[(fragments + ik - min_ik) * 4 + wi + 1] |= UInt64(1) << tz
                end
            end
            dst = fragments
            for slot in (fragments + 1):(fragments + ik_span)
                fm = p256.frag_masks[slot]
                if !_iszero256(fm)
                    dst += 1
                    dst != slot && (p256.frag_masks[dst] = fm)
                end
            end
            fragments = dst
        else
            cnt = 0
            for wi in 0:3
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
                    p256.frag_masks[fragments] = _zero256()
                    prev_k = ku
                end
                u0 = u - 1
                frag_u64[(fragments - 1) * 4 + (u0 >> 6) + 1] |= UInt64(1) << (u0 & 63)
            end
        end
    end
    return _packed256_apply_fragments!(p256, start, cell, fragments)
end

@inline function _packed256_apply_3way_cell!(
    p256::Packed256RefinementScratch, start::Int, u_all::Bit256, cnt1::Bit256, cnt2::Bit256
)::Int
    cell = @inbounds p256.start_masks[start]
    m1 = _and256(cell, cnt1)
    m1 == cell && return 0
    m0 = _andnot256(cell, u_all)
    if _iszero256(m0)
        _iszero256(m1) && return 0
        return _packed256_apply_2way!(p256, start, cell, m1, _andnot256(cell, m1))
    end
    m0 == cell && return 0
    if _iszero256(m1)
        return _packed256_apply_2way!(p256, start, cell, m0, _andnot256(cell, m0))
    end
    m2 = _and256(cell, cnt2)
    if _iszero256(m2)
        return _packed256_apply_2way!(p256, start, cell, m0, m1)
    end
    @inbounds begin
        p256.frag_masks[1] = m0
        p256.frag_masks[2] = m1
        p256.frag_masks[3] = m2
    end
    return _packed256_apply_fragments!(p256, start, cell, 3)
end

@inline function _packed256_apply_4way_cell!(
    p256::Packed256RefinementScratch,
    start::Int,
    u_all::Bit256,
    cnt1::Bit256,
    cnt2::Bit256,
    cnt3::Bit256,
)::Int
    cell = @inbounds p256.start_masks[start]
    m0 = _andnot256(cell, u_all)
    m0 == cell && return 0
    m1 = _and256(cell, cnt1)
    m1 == cell && return 0
    m2 = _and256(cell, cnt2)
    m2 == cell && return 0
    m3 = _and256(cell, cnt3)
    m3 == cell && return 0
    frags = 0
    @inbounds begin
        if !_iszero256(m0)
            frags += 1
            p256.frag_masks[frags] = m0
        end
        if !_iszero256(m1)
            frags += 1
            p256.frag_masks[frags] = m1
        end
        if !_iszero256(m2)
            frags += 1
            p256.frag_masks[frags] = m2
        end
        if !_iszero256(m3)
            frags += 1
            p256.frag_masks[frags] = m3
        end
    end
    if frags == 2
        return @inbounds _packed256_apply_2way!(
            p256, start, cell, p256.frag_masks[1], p256.frag_masks[2]
        )
    end
    return _packed256_apply_fragments!(p256, start, cell, frags)
end

@inline function _packed256_apply_5way_cell!(
    p256::Packed256RefinementScratch,
    start::Int,
    u_all::Bit256,
    cnt1::Bit256,
    cnt2::Bit256,
    cnt3::Bit256,
    cnt4::Bit256,
)::Int
    cell = @inbounds p256.start_masks[start]
    m0 = _andnot256(cell, u_all)
    m0 == cell && return 0
    m1 = _and256(cell, cnt1)
    m1 == cell && return 0
    m2 = _and256(cell, cnt2)
    m2 == cell && return 0
    m3 = _and256(cell, cnt3)
    m3 == cell && return 0
    m4 = _and256(cell, cnt4)
    m4 == cell && return 0
    frags = 0
    @inbounds begin
        if !_iszero256(m0)
            frags += 1
            p256.frag_masks[frags] = m0
        end
        if !_iszero256(m1)
            frags += 1
            p256.frag_masks[frags] = m1
        end
        if !_iszero256(m2)
            frags += 1
            p256.frag_masks[frags] = m2
        end
        if !_iszero256(m3)
            frags += 1
            p256.frag_masks[frags] = m3
        end
        if !_iszero256(m4)
            frags += 1
            p256.frag_masks[frags] = m4
        end
    end
    if frags == 2
        return @inbounds _packed256_apply_2way!(
            p256, start, cell, p256.frag_masks[1], p256.frag_masks[2]
        )
    end
    return _packed256_apply_fragments!(p256, start, cell, frags)
end

function _packed256_split_multi!(
    p256::Packed256RefinementScratch, splitter_start::Int, n::Int
)::Int
    splitter = @inbounds p256.start_masks[splitter_start]
    ns = p256.non_singletons
    sz = _popcnt256(splitter)
    if p256.symmetric && sz <= 4
        out_rows = p256.out_rows
        if sz == 2
            v1 = _first_bit256(splitter)
            v2 = _first_bit256(_clear_first_bit256(splitter))
            @inbounds begin
                a = out_rows[v1]
                b = out_rows[v2]
            end
            u_all = _or256(a, b)
            touched = _and256(u_all, p256.non_singleton_vertices)
            _iszero256(touched) && return 0
            cand = if _popcnt256(ns) <= _popcnt256(touched)
                ns
            else
                _packed256_touched_starts(p256.vertex_start, touched)
            end
            cnt1 = _xor256(a, b)
            cnt2 = _and256(a, b)
            new_cells = 0
            for wi in 0:3
                w = cand[wi + 1]
                base = wi * 64 + 1
                while !iszero(w)
                    new_cells += _packed256_apply_3way_cell!(
                        p256, trailing_zeros(w) + base, u_all, cnt1, cnt2
                    )
                    w &= w - UInt64(1)
                end
            end
            return new_cells
        elseif sz == 3
            s = splitter
            v1 = _first_bit256(s)
            s = _clear_first_bit256(s)
            v2 = _first_bit256(s)
            s = _clear_first_bit256(s)
            v3 = _first_bit256(s)
            @inbounds begin
                a = out_rows[v1]
                b = out_rows[v2]
                c = out_rows[v3]
            end
            ab = _xor256(a, b)
            s0 = _xor256(ab, c)
            s1 = _or256(_and256(a, b), _and256(c, ab))
            u_all = _or256(s0, s1)
            touched = _and256(u_all, p256.non_singleton_vertices)
            _iszero256(touched) && return 0
            cand = if _popcnt256(ns) <= _popcnt256(touched)
                ns
            else
                _packed256_touched_starts(p256.vertex_start, touched)
            end
            cnt1 = _andnot256(s0, s1)
            cnt2 = _andnot256(s1, s0)
            cnt3 = _and256(s0, s1)
            new_cells = 0
            for wi in 0:3
                w = cand[wi + 1]
                base = wi * 64 + 1
                while !iszero(w)
                    new_cells += _packed256_apply_4way_cell!(
                        p256, trailing_zeros(w) + base, u_all, cnt1, cnt2, cnt3
                    )
                    w &= w - UInt64(1)
                end
            end
            return new_cells
        else
            s = splitter
            v1 = _first_bit256(s)
            s = _clear_first_bit256(s)
            v2 = _first_bit256(s)
            s = _clear_first_bit256(s)
            v3 = _first_bit256(s)
            s = _clear_first_bit256(s)
            v4 = _first_bit256(s)
            @inbounds begin
                a = out_rows[v1]
                b = out_rows[v2]
                c = out_rows[v3]
                d = out_rows[v4]
            end
            x0 = _xor256(a, b)
            c0 = _and256(a, b)
            x1 = _xor256(c, d)
            c1 = _and256(c, d)
            b0 = _xor256(x0, x1)
            t1 = _and256(x0, x1)
            b1 = _xor256(_xor256(c0, c1), t1)
            b2 = _or256(_and256(c0, c1), _and256(t1, _or256(c0, c1)))
            u_all = _or256(_or256(b0, b1), b2)
            touched = _and256(u_all, p256.non_singleton_vertices)
            _iszero256(touched) && return 0
            cand = if _popcnt256(ns) <= _popcnt256(touched)
                ns
            else
                _packed256_touched_starts(p256.vertex_start, touched)
            end
            cnt1 = _andnot256(b0, b1)
            cnt2 = _andnot256(b1, b0)
            cnt3 = _and256(b0, b1)
            new_cells = 0
            for wi in 0:3
                w = cand[wi + 1]
                base = wi * 64 + 1
                while !iszero(w)
                    new_cells += _packed256_apply_5way_cell!(
                        p256, trailing_zeros(w) + base, u_all, cnt1, cnt2, cnt3, b2
                    )
                    w &= w - UInt64(1)
                end
            end
            return new_cells
        end
    end

    if sz * p256.max_out_degree <= 2 * n
        nbrs = _zero256()
        symmetric = p256.symmetric
        @inbounds for wi in 0:3
            w = splitter[wi + 1]
            base = wi * 64 + 1
            while !iszero(w)
                v = trailing_zeros(w) + base
                w &= w - UInt64(1)
                nbrs = _or256(
                    nbrs,
                    if symmetric
                        p256.out_rows[v]
                    else
                        _or256(p256.out_rows[v], p256.in_rows[v])
                    end,
                )
            end
        end
        touched = _and256(nbrs, p256.non_singleton_vertices)
        _iszero256(touched) && return 0
        cand = if _popcnt256(ns) <= _popcnt256(touched)
            ns
        else
            _packed256_touched_starts(p256.vertex_start, touched)
        end
    else
        touched = p256.non_singleton_vertices
        cand = ns
    end
    new_cells = 0
    for wi in 0:3
        w = cand[wi + 1]
        base = wi * 64 + 1
        while !iszero(w)
            new_cells += _packed256_split_cell_multi!(
                p256, trailing_zeros(w) + base, splitter, touched, n
            )
            w &= w - UInt64(1)
        end
    end
    return new_cells
end

function _packed256_best_cell(p256::Packed256RefinementScratch)::Int
    ns = p256.non_singletons
    ns_count = _popcnt256(ns)
    max_possible = min(ns_count, p256.max_out_degree)
    ns_verts = p256.non_singleton_vertices
    vstart = p256.vertex_start
    start_masks = p256.start_masks
    out_rows = p256.out_rows
    best = 0
    best_count = -1
    best_size = typemax(Int)
    @inbounds for wi in 0:3
        w = ns[wi + 1]
        base = wi * 64 + 1
        while !iszero(w)
            start = trailing_zeros(w) + base
            w &= w - UInt64(1)
            smask = start_masks[start]
            sz = _popcnt256(smask)
            v = _first_bit256(smask)
            nbrs = out_rows[v]
            touched = _and256(nbrs, ns_verts)
            t_cnt = _popcnt256(touched)
            t_cnt < best_count + Int(sz >= best_size) && continue
            cand = ns_count <= t_cnt ? ns : _packed256_touched_starts(vstart, touched)
            cnt = 0
            for ci in 0:3
                cw = cand[ci + 1]
                cbase = ci * 64 + 1
                while !iszero(cw)
                    c = start_masks[trailing_zeros(cw) + cbase]
                    cw &= cw - UInt64(1)
                    h = _and256(c, nbrs)
                    cnt += !_iszero256(h) && h != c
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

function _packed256_refine!(
    workspace::DirectedCanonicalizationWorkspace,
    p256::Packed256RefinementScratch,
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
        z = _zero256()
        if num_colors == 1
            @inbounds p256.frag_masks[1] = _all_mask256(n)
        else
            @inbounds for c in 1:num_colors
                p256.frag_masks[c] = z
            end
            frag_u64 = reinterpret(UInt64, p256.frag_masks)
            @inbounds for v in 1:n
                c = color_stack[v, depth]
                v0 = v - 1
                frag_u64[(c - 1) * 4 + (v0 >> 6) + 1] |= UInt64(1) << (v0 & 63)
            end
        end
        cell_starts = z
        non_singletons = z
        ns_verts = z
        queued = z
        queued_singletons = z
        pos = 1
        @inbounds for c in 1:num_colors
            m = p256.frag_masks[c]
            sz = _popcnt256(m)
            sbit = _bit256(pos)
            cell_starts = _or256(cell_starts, sbit)
            queued = _or256(queued, sbit)
            p256.start_masks[pos] = m
            if sz == 1
                queued_singletons = _or256(queued_singletons, sbit)
                p256.vertex_start[_first_bit256(m)] = UInt8(pos - 1)
            else
                non_singletons = _or256(non_singletons, sbit)
                ns_verts = _or256(ns_verts, m)
                _packed256_set_vertex_start!(p256.vertex_start, m, UInt8(pos - 1))
            end
            pos += sz
        end
        p256.cell_starts = cell_starts
        p256.non_singletons = non_singletons
        p256.non_singleton_vertices = ns_verts
        if num_colors == 1 && n > 1
            out_rows = p256.out_rows
            in_rows = p256.in_rows
            sym = p256.symmetric
            d0_out = _popcnt256(@inbounds out_rows[1])
            d0_in = sym ? 0 : _popcnt256(@inbounds in_rows[1])
            regular = true
            @inbounds for v in 2:n
                if _popcnt256(out_rows[v]) != d0_out ||
                    (!sym && _popcnt256(in_rows[v]) != d0_in)
                    regular = false
                    break
                end
            end
            if regular
                queued = z
                queued_singletons = z
            end
        end
        p256.queued = queued
        p256.queued_singletons = queued_singletons
        p256.undo_top = 0
        p256.num_cells = num_colors
    else
        @inbounds begin
            p256.undo_mark[depth] = p256.undo_top
            p256.cell_starts_stack[depth] = p256.cell_starts
            p256.non_singletons_stack[depth] = p256.non_singletons
            p256.ns_verts_stack[depth] = p256.non_singleton_vertices
            p256.cells_stack[depth] = p256.num_cells
            copyto!(
                p256.vertex_start_stack,
                (depth - 1) * size(p256.vertex_start_stack, 1) + 1,
                p256.vertex_start,
                1,
                n,
            )
            chosen = workspace.current_path[depth - 1]
            old_mask = p256.start_masks[target_start]
            top = p256.undo_top + 1
            p256.undo_start[top] = UInt8(target_start - 1)
            p256.undo_mask[top] = old_mask
            p256.undo_top = top

            v_bit = _bit256(chosen)
            rest = _andnot256(old_mask, v_bit)
            next_start = target_start + 1
            t_bit = _bit256(target_start)
            n_bit = _bit256(next_start)
            p256.start_masks[target_start] = v_bit
            p256.start_masks[next_start] = rest
            p256.cell_starts = _or256(p256.cell_starts, n_bit)
            p256.non_singletons = _andnot256(p256.non_singletons, t_bit)
            p256.non_singleton_vertices = _andnot256(p256.non_singleton_vertices, v_bit)
            if _issingle256(rest)
                p256.non_singleton_vertices = _andnot256(p256.non_singleton_vertices, rest)
                p256.vertex_start[_first_bit256(rest)] = UInt8(next_start - 1)
            else
                p256.non_singletons = _or256(p256.non_singletons, n_bit)
                _packed256_set_vertex_start!(p256.vertex_start, rest, UInt8(next_start - 1))
            end
            p256.queued = t_bit
            p256.queued_singletons = t_bit
            p256.num_cells += 1
        end
    end

    symmetric = p256.symmetric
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
    while !_iszero256(p256.non_singletons)
        qs = p256.queued_singletons
        if !_iszero256(qs)
            start = _first_bit256(qs)
            sbit = _bit256(start)
            p256.queued_singletons = _andnot256(qs, sbit)
            p256.queued = _andnot256(p256.queued, sbit)
            delta = if symmetric
                _packed256_split_singleton_sym!(p256, start)
            else
                _packed256_split_singleton_dir!(p256, start)
            end
            p256.num_cells += delta
            if delta > 0
                cs = p256.cell_starts
                trace =
                    (trace ⊻ (start % UInt64) ⊻ cs[1] ⊻ cs[2] ⊻ cs[3] ⊻ cs[4]) *
                    0x100000001b3
                if do_trace && step_idx < _TRACE_MAX_STEPS - 1
                    step_idx += 1
                    step_sig =
                        (UInt64(1) << 63) | ((p256.num_cells % UInt64) << 42) |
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
            q = p256.queued
            _iszero256(q) && break
            start = _first_bit256(q)
            p256.queued = _andnot256(q, _bit256(start))
            delta = _packed256_split_multi!(p256, start, n)
            p256.num_cells += delta
            if delta > 0
                cs = p256.cell_starts
                trace =
                    (trace ⊻ (start % UInt64) ⊻ cs[1] ⊻ cs[2] ⊻ cs[3] ⊻ cs[4]) *
                    0x100000001b3
                if do_trace && step_idx < _TRACE_MAX_STEPS - 1
                    step_idx += 1
                    step_sig =
                        (UInt64(1) << 63) | ((p256.num_cells % UInt64) << 42) |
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
        p256.target = 0
        workspace.refinement_rounds += 1
        return nothing
    end

    ns = p256.non_singletons
    if _iszero256(ns)
        p256.target = 0
        h = (trace ⊻ (n % UInt64)) * 0x100000001b3
        code_u = ((n % UInt64) << 42) | (h & ((UInt64(1) << 42) - UInt64(1)))
        p256.code = reinterpret(Int, code_u)
    else
        cs = p256.cell_starts
        h = (trace ⊻ cs[1]) * 0x100000001b3
        h = (h ⊻ cs[2]) * 0x100000001b3
        h = (h ⊻ cs[3]) * 0x100000001b3
        h = (h ⊻ cs[4]) * 0x100000001b3
        h = (h ⊻ (p256.num_cells % UInt64)) * 0x100000001b3
        code_u = ((p256.num_cells % UInt64) << 42) | (h & ((UInt64(1) << 42) - UInt64(1)))
        p256.code = reinterpret(Int, code_u)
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
                p256.target = 0
                workspace.refinement_rounds += 1
                return nothing
            end
        end
        workspace.trace_active = true
        workspace.trace_aborted = false
        workspace.trace_eq_first = eq_first
        workspace.trace_vs_best = vs_best
    end
    if !_iszero256(ns)
        target = if !compute_target
            0
        elseif depth <= 100 && !_issingle256(ns) && _popcnt256(ns) <= 32
            _packed256_best_cell(p256)
        else
            best = 0
            best_sz = typemax(Int)
            @inbounds for wi in 0:3
                w = ns[wi + 1]
                base = wi * 64 + 1
                while !iszero(w)
                    start = trailing_zeros(w) + base
                    w &= w - UInt64(1)
                    sz = _popcnt256(p256.start_masks[start])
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
        p256.target = target
    end
    workspace.refinement_rounds += 1
    return nothing
end

struct _DirectedPacked256Refine
    p256::Packed256RefinementScratch
end

_directed_node_codes(::_DirectedPacked256Refine)::Bool = true
@inline _directed_supports_walks(::_DirectedPacked256Refine)::Bool = true

@inline function _directed_walk_step!(
    refine::_DirectedPacked256Refine,
    workspace::DirectedCanonicalizationWorkspace,
    graph::G,
    child_depth::Int,
    target_start::Int,
)::Tuple{Int,Bool} where {G}
    p256 = refine.p256
    _packed256_refine!(
        workspace, p256, graph.num_vertices, child_depth, target_start, false
    )
    return (p256.code, _iszero256(p256.non_singletons))
end

@inline function _directed_walk_cell_size(
    refine::_DirectedPacked256Refine, target_start::Int
)::Int
    p256 = refine.p256
    _iszero256(_and256(p256.cell_starts, _bit256(target_start))) && return 0
    return _popcnt256(@inbounds p256.start_masks[target_start])
end

@inline function _directed_walk_pick_member(
    refine::_DirectedPacked256Refine, target_start::Int, k::Int
)::Int
    m = @inbounds refine.p256.start_masks[target_start]
    rem = k
    for wi in 0:3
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
    return _first_bit256(m)
end

@inline function _directed_walk_is_automorphism(
    refine::_DirectedPacked256Refine,
    workspace::DirectedCanonicalizationWorkspace,
    ::G,
    n::Int,
    reference::Vector{Int},
)::Bool where {G}
    return _packed256_is_automorphism(refine.p256, workspace.inverse_mapping, reference, n)
end

@inline function (refine::_DirectedPacked256Refine)(
    workspace::DirectedCanonicalizationWorkspace, graph::G, depth::Int, singleton_color::Int
)::Nothing where {G}
    _packed256_refine!(workspace, refine.p256, graph.num_vertices, depth, singleton_color)
    return nothing
end

@inline function _directed_target(
    refine::_DirectedPacked256Refine, ::DirectedCanonicalizationWorkspace, ::G, ::Int
)::Int where {G}
    return refine.p256.target
end

@inline function _directed_node_code(
    refine::_DirectedPacked256Refine, ::DirectedCanonicalizationWorkspace, ::G, ::Int
)::Int where {G}
    return refine.p256.code
end

@inline function _directed_leaf_inverse!(
    refine::_DirectedPacked256Refine,
    workspace::DirectedCanonicalizationWorkspace,
    n::Int,
    ::Int,
)::Nothing
    masks = refine.p256.start_masks
    inv = workspace.inverse_mapping
    @inbounds for pos in 1:n
        inv[pos] = _first_bit256(masks[pos])
    end
    return nothing
end

@inline function _directed_prepare_child!(
    ::_DirectedPacked256Refine,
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
    refine::_DirectedPacked256Refine, ::DirectedCanonicalizationWorkspace, child_depth::Int
)::Nothing
    p256 = refine.p256
    @inbounds begin
        mark = p256.undo_mark[child_depth]
        top = p256.undo_top
        while top > mark
            p256.start_masks[Int(p256.undo_start[top]) + 1] = p256.undo_mask[top]
            top -= 1
        end
        p256.undo_top = mark
        p256.cell_starts = p256.cell_starts_stack[child_depth]
        p256.non_singletons = p256.non_singletons_stack[child_depth]
        p256.non_singleton_vertices = p256.ns_verts_stack[child_depth]
        p256.num_cells = p256.cells_stack[child_depth]
        cap = size(p256.vertex_start_stack, 1)
        copyto!(
            p256.vertex_start,
            1,
            p256.vertex_start_stack,
            (child_depth - 1) * cap + 1,
            p256.n,
        )
    end
    return nothing
end

function _directed_target_members!(
    refine::_DirectedPacked256Refine,
    workspace::DirectedCanonicalizationWorkspace,
    ::G,
    depth::Int,
    target_start::Int,
)::Int where {G}
    mask = @inbounds refine.p256.start_masks[target_start]
    base = @inbounds workspace.target_offsets[depth]
    total = _popcnt256(mask)
    _ensure_target_capacity!(workspace, base + total)
    count = 0
    @inbounds for wi in 0:3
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
    refine::_DirectedPacked256Refine, workspace::DirectedCanonicalizationWorkspace, graph::G
)::UInt64 where {G}
    p256 = refine.p256
    n = graph.num_vertices
    inv = workspace.inverse_mapping
    pos = workspace.refined_colors
    @inbounds for c in 1:n
        pos[inv[c]] = c
    end
    h = UInt64(0xcbf29ce484222325)
    @inbounds for c in 1:n
        row = p256.out_rows[inv[c]]
        s = UInt64(0)
        x = UInt64(0)
        for wi in 0:3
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
    refine::_DirectedPacked256Refine, ::G, left::Int, right::Int
)::Bool where {G}
    left == right && return true
    p256 = refine.p256
    lb = _bit256(left)
    rb = _bit256(right)
    @inbounds begin
        ol = p256.out_rows[left]
        or = p256.out_rows[right]
        _iszero256(_and256(ol, lb)) == _iszero256(_and256(or, rb)) || return false
        _iszero256(_and256(ol, rb)) == _iszero256(_and256(or, lb)) || return false
        mask = _not256(_or256(lb, rb))
        _and256(ol, mask) == _and256(or, mask) || return false
        if !p256.symmetric
            il = p256.in_rows[left]
            ir = p256.in_rows[right]
            _and256(il, mask) == _and256(ir, mask) || return false
        end
    end
    return true
end

function _packed256_is_automorphism(
    p256::Packed256RefinementScratch, current::Vector{Int}, reference::Vector{Int}, n::Int
)::Bool
    perm = p256.perm
    perm_word = p256.cur_pos
    perm_bit_u64 = p256.bucket_masks
    # Store each moved target's word index (1..4) in `cur_pos` and single-word bit in `keys`
    # for fast O(1) lookup against `row_i[w]`.
    perm_mask = p256.keys
    f1 = UInt64(0)
    f2 = UInt64(0)
    f3 = UInt64(0)
    f4 = UInt64(0)
    @inbounds for pos in 1:n
        src = current[pos]
        dst = reference[pos]
        perm[src] = dst
        d0 = dst - 1
        w = (d0 >> 6) + 1
        b = UInt64(1) << (d0 & 63)
        perm_word[src] = w
        perm_mask[src] = reinterpret(Int, b)
        if src == dst
            f1 |= ifelse(w == 1, b, UInt64(0))
            f2 |= ifelse(w == 2, b, UInt64(0))
            f3 |= ifelse(w == 3, b, UInt64(0))
            f4 |= ifelse(w == 4, b, UInt64(0))
        end
    end
    fixed_mask = (f1, f2, f3, f4)
    all_mask = _all_mask256(n)
    moved_mask = _andnot256(all_mask, fixed_mask)
    out_rows = p256.out_rows
    if p256.symmetric
        @inbounds for wi in 0:3
            ms = moved_mask[wi + 1]
            sbase = wi * 64 + 1
            while !iszero(ms)
                tz = trailing_zeros(ms)
                source = tz + sbase
                ms &= ms - UInt64(1)
                image = perm[source]
                row_s = out_rows[source]
                row_i = out_rows[image]
                _popcnt256(row_s) == _popcnt256(row_i) || return false
                _and256(row_s, fixed_mask) == _and256(row_i, fixed_mask) || return false
                # Check targets in word `wi` with `t >= source`, then words `(wi+1):3`.
                upper = ~((UInt64(1) << tz) - UInt64(1))
                mw = row_s[wi + 1] & moved_mask[wi + 1] & upper
                while !iszero(mw)
                    t = trailing_zeros(mw) + sbase
                    mw &= mw - UInt64(1)
                    iszero(row_i[perm_word[t]] & reinterpret(UInt64, perm_mask[t])) &&
                        return false
                end
                for ti in (wi + 1):3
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
        in_rows = p256.in_rows
        @inbounds for wi in 0:3
            ms = moved_mask[wi + 1]
            sbase = wi * 64 + 1
            while !iszero(ms)
                source = trailing_zeros(ms) + sbase
                ms &= ms - UInt64(1)
                image = perm[source]
                row_s = out_rows[source]
                row_i = out_rows[image]
                _popcnt256(row_s) == _popcnt256(row_i) || return false
                _and256(row_s, fixed_mask) == _and256(row_i, fixed_mask) || return false
                _and256(in_rows[source], fixed_mask) ==
                _and256(in_rows[image], fixed_mask) || return false
                for ti in 0:3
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
    refine::_DirectedPacked256Refine,
    workspace::DirectedCanonicalizationWorkspace,
    graph::G,
    ::Int,
    reference::Vector{Int},
)::Int where {G}
    p256 = refine.p256
    n = graph.num_vertices
    current = workspace.inverse_mapping
    _packed256_is_automorphism(p256, current, reference, n) && return 0

    cur_pos = p256.cur_pos
    ref_pos = p256.ref_pos
    @inbounds for pos in 1:n
        cur_pos[current[pos]] = pos
        ref_pos[reference[pos]] = pos
    end
    out_rows = p256.out_rows
    @inbounds for i in 1:n
        rc = out_rows[current[i]]
        rr = out_rows[reference[i]]
        cm1 = UInt64(0)
        cm2 = UInt64(0)
        cm3 = UInt64(0)
        cm4 = UInt64(0)
        for wi in 0:3
            w = rc[wi + 1]
            vbase = wi * 64 + 1
            while !iszero(w)
                c0 = cur_pos[trailing_zeros(w) + vbase] - 1
                w &= w - UInt64(1)
                b = UInt64(1) << (c0 & 63)
                q = c0 >> 6
                cm1 |= ifelse(q == 0, b, UInt64(0))
                cm2 |= ifelse(q == 1, b, UInt64(0))
                cm3 |= ifelse(q == 2, b, UInt64(0))
                cm4 |= ifelse(q == 3, b, UInt64(0))
            end
        end
        rm1 = UInt64(0)
        rm2 = UInt64(0)
        rm3 = UInt64(0)
        rm4 = UInt64(0)
        for wi in 0:3
            w = rr[wi + 1]
            vbase = wi * 64 + 1
            while !iszero(w)
                c0 = ref_pos[trailing_zeros(w) + vbase] - 1
                w &= w - UInt64(1)
                b = UInt64(1) << (c0 & 63)
                q = c0 >> 6
                rm1 |= ifelse(q == 0, b, UInt64(0))
                rm2 |= ifelse(q == 1, b, UInt64(0))
                rm3 |= ifelse(q == 2, b, UInt64(0))
                rm4 |= ifelse(q == 3, b, UInt64(0))
            end
        end
        d1 = cm1 ⊻ rm1
        if !iszero(d1)
            return iszero(cm1 & (UInt64(1) << trailing_zeros(d1))) ? -1 : 1
        end
        d2 = cm2 ⊻ rm2
        if !iszero(d2)
            return iszero(cm2 & (UInt64(1) << trailing_zeros(d2))) ? -1 : 1
        end
        d3 = cm3 ⊻ rm3
        if !iszero(d3)
            return iszero(cm3 & (UInt64(1) << trailing_zeros(d3))) ? -1 : 1
        end
        d4 = cm4 ⊻ rm4
        if !iszero(d4)
            return iszero(cm4 & (UInt64(1) << trailing_zeros(d4))) ? -1 : 1
        end
    end
    return 0
end

# --- Direct ColoredMultigraph loader, sparse-rows converter, and driver for Packed256 ---

function _packed256_load_multigraph!(
    p256::Packed256RefinementScratch, g::ColoredMultigraph{D}, n::Int
)::Int where {D}
    (_uniform_edge_colors(g) && _all_unit_multiplicities(g.multiplicities)) || return -1
    out_rows = p256.out_rows
    in_rows = p256.in_rows
    z = _zero256()
    if D
        @inbounds for v in 1:n
            in_rows[v] = z
        end
    else
        @inbounds for v in 1:n
            out_rows[v] = z
        end
    end
    out_u64 = reinterpret(UInt64, out_rows)
    in_u64 = reinterpret(UInt64, in_rows)
    offsets = g.offsets
    targets = g.targets

    if !D
        @inbounds for u in 1:n
            u0 = u - 1
            u_word = (u0 >> 6) + 1
            u_mask = UInt64(1) << (u0 & 63)
            idx = offsets[u]
            hi = offsets[u + 1] - 1
            r1 = UInt64(0)
            while idx <= hi
                v = targets[idx]
                v > 64 && break
                r1 |= UInt64(1) << (v - 1)
                u != v && (out_u64[(v - 1) * 4 + u_word] |= u_mask)
                idx += 1
            end
            r2 = UInt64(0)
            while idx <= hi
                v = targets[idx]
                v > 128 && break
                r2 |= UInt64(1) << (v - 65)
                u != v && (out_u64[(v - 1) * 4 + u_word] |= u_mask)
                idx += 1
            end
            r3 = UInt64(0)
            while idx <= hi
                v = targets[idx]
                v > 192 && break
                r3 |= UInt64(1) << (v - 129)
                u != v && (out_u64[(v - 1) * 4 + u_word] |= u_mask)
                idx += 1
            end
            r4 = UInt64(0)
            while idx <= hi
                v = targets[idx]
                r4 |= UInt64(1) << (v - 193)
                u != v && (out_u64[(v - 1) * 4 + u_word] |= u_mask)
                idx += 1
            end
            old = out_rows[u]
            out_rows[u] = (old[1] | r1, old[2] | r2, old[3] | r3, old[4] | r4)
        end
    else
        @inbounds for u in 1:n
            u0 = u - 1
            u_word = (u0 >> 6) + 1
            u_mask = UInt64(1) << (u0 & 63)
            idx = offsets[u]
            hi = offsets[u + 1] - 1
            r1 = UInt64(0)
            while idx <= hi
                v = targets[idx]
                v > 64 && break
                r1 |= UInt64(1) << (v - 1)
                in_u64[(v - 1) * 4 + u_word] |= u_mask
                idx += 1
            end
            r2 = UInt64(0)
            while idx <= hi
                v = targets[idx]
                v > 128 && break
                r2 |= UInt64(1) << (v - 65)
                in_u64[(v - 1) * 4 + u_word] |= u_mask
                idx += 1
            end
            r3 = UInt64(0)
            while idx <= hi
                v = targets[idx]
                v > 192 && break
                r3 |= UInt64(1) << (v - 129)
                in_u64[(v - 1) * 4 + u_word] |= u_mask
                idx += 1
            end
            r4 = UInt64(0)
            while idx <= hi
                v = targets[idx]
                r4 |= UInt64(1) << (v - 193)
                in_u64[(v - 1) * 4 + u_word] |= u_mask
                idx += 1
            end
            out_rows[u] = (r1, r2, r3, r4)
        end
    end

    all_mask = _all_mask256(n)
    visited = (UInt64(1), UInt64(0), UInt64(0), UInt64(0))
    frontier = visited
    @inbounds while !_iszero256(frontier)
        next = z
        for wi in 0:3
            fw = frontier[wi + 1]
            vbase = wi * 64 + 1
            while !iszero(fw)
                v = trailing_zeros(fw) + vbase
                fw &= fw - UInt64(1)
                next = _or256(next, D ? _or256(out_rows[v], in_rows[v]) : out_rows[v])
            end
        end
        frontier = _andnot256(next, visited)
        visited = _or256(visited, frontier)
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
            d = _popcnt256(out_rows[v])
            d > max_deg && (max_deg = d)
        end
    end
    p256.symmetric = !D || sym
    p256.max_out_degree = max_deg
    p256.n = n
    return 1
end

function _canonicalize_directed_packed256!(
    buffer::DirectedCanonicalizationBuffer,
    workspace::DirectedCanonicalizationWorkspace,
    p256::Packed256RefinementScratch,
    n::Int,
    vertex_colors::AbstractVector{<:Integer},
)::DirectedCanonicalizationBuffer
    @inbounds for v in 1:n
        workspace.colors[v] = Int(vertex_colors[v])
    end
    _start_directed_workspace_search!(workspace, n)
    _directed_workspace_initialize_colors!(workspace, n)
    _search_directed_partition_workspace!(
        _DirectedPacked256Refine(p256), workspace, _PackedGraphRef(n), 1, true, 0
    )
    workspace.has_best ||
        error("Internal error: directed canonical search produced no candidate.")
    return _write_directed_buffer_packed128!(
        buffer, n, workspace.best_inverse_mapping, _directed_reported_order(workspace)
    )
end

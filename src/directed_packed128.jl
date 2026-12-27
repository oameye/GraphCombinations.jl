# --- Packed two-word (UInt128) refinement kernel for simple graphs with 65 <= n <= 128 ---

mutable struct Packed128RefinementScratch
    out_rows::Vector{UInt128}
    in_rows::Vector{UInt128}
    symmetric::Bool
    max_out_degree::Int
    n::Int
    # Ordered partition: bit `start - 1` of `cell_starts` marks a cell starting at `start`;
    # `start_masks[start]` holds its members; `non_singletons` marks cells of size >= 2;
    # `non_singleton_vertices` is the union of all non-singleton cells.
    cell_starts::UInt128
    non_singletons::UInt128
    non_singleton_vertices::UInt128
    queued::UInt128
    queued_singletons::UInt128
    start_masks::Vector{UInt128}
    # 0-based cell start (`start - 1`) for each vertex.
    vertex_start::Vector{UInt8}
    # Backtracking stacks indexed by search depth (1..130) and split undo log (1..128).
    cell_starts_stack::Vector{UInt128}
    non_singletons_stack::Vector{UInt128}
    ns_verts_stack::Vector{UInt128}
    cells_stack::Vector{Int}
    undo_mark::Vector{Int}
    vertex_start_stack::Matrix{UInt8}
    undo_start::Vector{UInt8}
    undo_mask::Vector{UInt128}
    undo_top::Int
    num_cells::Int
    # Scratch for multi-vertex splitting and leaf comparison.
    keys::Vector{Int}
    order::Vector{Int}
    frag_masks::Vector{UInt128}
    bucket_masks::Vector{UInt128}
    perm::Vector{Int}
    cur_pos::Vector{Int}
    ref_pos::Vector{Int}
    target::Int
    code::Int
end

function Packed128RefinementScratch(capacity::Integer)
    cap = Int(capacity) > 64 ? min(Int(capacity), 128) : 0
    if iszero(cap)
        return Packed128RefinementScratch(
            UInt128[],
            UInt128[],
            true,
            0,
            0,
            UInt128(0),
            UInt128(0),
            UInt128(0),
            UInt128(0),
            UInt128(0),
            UInt128[],
            UInt8[],
            UInt128[],
            UInt128[],
            UInt128[],
            Int[],
            Int[],
            Matrix{UInt8}(undef, 0, 0),
            UInt8[],
            UInt128[],
            0,
            0,
            Int[],
            Int[],
            UInt128[],
            UInt128[],
            Int[],
            Int[],
            Int[],
            0,
            0,
        )
    end
    return Packed128RefinementScratch(
        zeros(UInt128, cap),
        zeros(UInt128, cap),
        true,
        0,
        0,
        UInt128(0),
        UInt128(0),
        UInt128(0),
        UInt128(0),
        UInt128(0),
        zeros(UInt128, cap),
        zeros(UInt8, cap),
        zeros(UInt128, cap + 2),
        zeros(UInt128, cap + 2),
        zeros(UInt128, cap + 2),
        zeros(Int, cap + 2),
        zeros(Int, cap + 2),
        Matrix{UInt8}(undef, cap, cap + 2),
        zeros(UInt8, cap),
        zeros(UInt128, cap),
        0,
        0,
        zeros(Int, cap),
        zeros(Int, cap),
        zeros(UInt128, cap),
        zeros(UInt128, cap + 1),
        zeros(Int, cap),
        zeros(Int, cap),
        zeros(Int, cap),
        0,
        0,
    )
end

# Branch-free 128-bit single-vertex mask for 0-based `idx in 0:127`.
@inline function _bit128_0(idx::Int)::UInt128
    bit = UInt64(1) << (idx & 63)
    lo = ifelse(idx < 64, bit, UInt64(0))
    hi = ifelse(idx < 64, UInt64(0), bit)
    return (UInt128(hi) << 64) | UInt128(lo)
end

# Branch-free 128-bit single-vertex mask for 1-based `v in 1:128`.
@inline _bit128(v::Int)::UInt128 = _bit128_0((v - 1) & 127)

# Lowest set bit index in `1:128` of a nonzero `UInt128` using native 64-bit tzcnt.
@inline function _first_bit128(m::UInt128)::Int
    lo = m % UInt64
    return iszero(lo) ? trailing_zeros((m >> 64) % UInt64) + 65 : trailing_zeros(lo) + 1
end

@inline function _packed128_set_vertex_start!(
    vertex_start::Vector{UInt8}, mask::UInt128, start0::UInt8
)::Nothing
    lo = mask % UInt64
    @inbounds while !iszero(lo)
        vertex_start[trailing_zeros(lo) + 1] = start0
        lo &= lo - UInt64(1)
    end
    hi = (mask >> 64) % UInt64
    @inbounds while !iszero(hi)
        vertex_start[trailing_zeros(hi) + 65] = start0
        hi &= hi - UInt64(1)
    end
    return nothing
end

@inline function _packed128_touched_starts(
    vertex_start::Vector{UInt8}, touched::UInt128
)::UInt128
    starts = UInt128(0)
    lo = touched % UInt64
    @inbounds while !iszero(lo)
        starts |= _bit128_0(Int(vertex_start[trailing_zeros(lo) + 1]))
        lo &= lo - UInt64(1)
    end
    hi = (touched >> 64) % UInt64
    @inbounds while !iszero(hi)
        starts |= _bit128_0(Int(vertex_start[trailing_zeros(hi) + 65]))
        hi &= hi - UInt64(1)
    end
    return starts
end

# Splits cell `start` (original mask `old_mask`) into `fragments >= 2` fragments stored in
# `p128.frag_masks[1:fragments]`, logging the split for undo and updating the splitter queue.
@inline function _packed128_apply_fragments!(
    p128::Packed128RefinementScratch, start::Int, old_mask::UInt128, fragments::Int
)::Int
    top = p128.undo_top + 1
    @inbounds p128.undo_start[top] = UInt8(start)
    @inbounds p128.undo_mask[top] = old_mask
    p128.undo_top = top

    start_bit = _bit128(start)
    was_queued = !iszero(p128.queued & start_bit)
    p128.non_singletons &= ~start_bit
    largest_start = start
    largest_size = 0
    frag_start = start
    @inbounds for i in 1:fragments
        m = p128.frag_masks[i]
        sz = count_ones(m)
        fbit = _bit128(frag_start)
        i > 1 && (p128.cell_starts |= fbit)
        p128.start_masks[frag_start] = m
        if sz == 1
            p128.non_singleton_vertices &= ~m
            i > 1 && (p128.vertex_start[_first_bit128(m)] = UInt8(frag_start - 1))
        else
            p128.non_singletons |= fbit
            if i > 1
                _packed128_set_vertex_start!(p128.vertex_start, m, UInt8(frag_start - 1))
            end
        end
        p128.queued |= fbit
        sz == 1 && (p128.queued_singletons |= fbit)
        if sz > largest_size
            largest_size = sz
            largest_start = frag_start
        end
        frag_start += sz
    end
    if !was_queued
        lbit = _bit128(largest_start)
        p128.queued &= ~lbit
        p128.queued_singletons &= ~lbit
    end
    return fragments - 1
end

# Fast two-way split for a symmetric singleton splitter cell `start`.
@inline function _packed128_split_cell_sym!(
    p128::Packed128RefinementScratch, start::Int, nbrs::UInt128
)::Int
    cell = @inbounds p128.start_masks[start]
    hit = cell & nbrs
    iszero(hit) && return 0
    miss = cell & ~hit
    iszero(miss) && return 0

    top = p128.undo_top + 1
    @inbounds p128.undo_start[top] = UInt8(start)
    @inbounds p128.undo_mask[top] = cell
    p128.undo_top = top

    miss_sz = count_ones(miss)
    hit_sz = count_ones(hit)
    mid = start + miss_sz
    start_bit = _bit128(start)
    mid_bit = _bit128(mid)
    was_queued = !iszero(p128.queued & start_bit)

    @inbounds p128.start_masks[start] = miss
    @inbounds p128.start_masks[mid] = hit
    p128.cell_starts |= mid_bit
    if miss_sz == 1
        p128.non_singletons &= ~start_bit
        p128.non_singleton_vertices &= ~miss
    end
    if hit_sz == 1
        p128.non_singleton_vertices &= ~hit
        @inbounds p128.vertex_start[_first_bit128(hit)] = UInt8(mid - 1)
    else
        p128.non_singletons |= mid_bit
        _packed128_set_vertex_start!(p128.vertex_start, hit, UInt8(mid - 1))
    end
    if was_queued
        miss_sz == 1 && (p128.queued_singletons |= start_bit)
        p128.queued |= mid_bit
        hit_sz == 1 && (p128.queued_singletons |= mid_bit)
    elseif miss_sz < hit_sz
        p128.queued |= start_bit
        miss_sz == 1 && (p128.queued_singletons |= start_bit)
    else
        p128.queued |= mid_bit
        hit_sz == 1 && (p128.queued_singletons |= mid_bit)
    end
    return 1
end

function _packed128_split_singleton_sym!(
    p128::Packed128RefinementScratch, splitter_start::Int
)::Int
    v = _first_bit128(@inbounds p128.start_masks[splitter_start])
    nbrs = @inbounds p128.out_rows[v]
    touched = nbrs & p128.non_singleton_vertices
    iszero(touched) && return 0
    ns = p128.non_singletons
    cand = if count_ones(ns) <= count_ones(touched)
        ns
    else
        _packed128_touched_starts(p128.vertex_start, touched)
    end
    new_cells = 0
    lo = cand % UInt64
    while !iszero(lo)
        new_cells += _packed128_split_cell_sym!(p128, trailing_zeros(lo) + 1, nbrs)
        lo &= lo - UInt64(1)
    end
    hi = (cand >> 64) % UInt64
    while !iszero(hi)
        new_cells += _packed128_split_cell_sym!(p128, trailing_zeros(hi) + 65, nbrs)
        hi &= hi - UInt64(1)
    end
    return new_cells
end

@inline function _packed128_split_cell_dir!(
    p128::Packed128RefinementScratch, start::Int, to_v::UInt128, from_v::UInt128
)::Int
    cell = @inbounds p128.start_masks[start]
    h_to = cell & to_v
    h_from = cell & from_v
    if iszero(h_to)
        iszero(h_from) && return 0
        return _packed128_split_cell_sym!(p128, start, from_v)
    elseif iszero(h_from)
        return _packed128_split_cell_sym!(p128, start, to_v)
    end
    m0 = cell & ~to_v & ~from_v
    m1 = h_from & ~h_to
    m2 = h_to & ~h_from
    m3 = h_to & h_from
    fragments = 0
    @inbounds begin
        if !iszero(m0)
            fragments += 1
            p128.frag_masks[fragments] = m0
        end
        if !iszero(m1)
            fragments += 1
            p128.frag_masks[fragments] = m1
        end
        if !iszero(m2)
            fragments += 1
            p128.frag_masks[fragments] = m2
        end
        if !iszero(m3)
            fragments += 1
            p128.frag_masks[fragments] = m3
        end
    end
    fragments > 1 || return 0
    return _packed128_apply_fragments!(p128, start, cell, fragments)
end

function _packed128_split_singleton_dir!(
    p128::Packed128RefinementScratch, splitter_start::Int
)::Int
    v = _first_bit128(@inbounds p128.start_masks[splitter_start])
    @inbounds begin
        to_v = p128.in_rows[v]
        from_v = p128.out_rows[v]
    end
    touched = (to_v | from_v) & p128.non_singleton_vertices
    iszero(touched) && return 0
    ns = p128.non_singletons
    cand = if count_ones(ns) <= count_ones(touched)
        ns
    else
        _packed128_touched_starts(p128.vertex_start, touched)
    end
    new_cells = 0
    lo = cand % UInt64
    while !iszero(lo)
        new_cells += _packed128_split_cell_dir!(p128, trailing_zeros(lo) + 1, to_v, from_v)
        lo &= lo - UInt64(1)
    end
    hi = (cand >> 64) % UInt64
    while !iszero(hi)
        new_cells += _packed128_split_cell_dir!(p128, trailing_zeros(hi) + 65, to_v, from_v)
        hi &= hi - UInt64(1)
    end
    return new_cells
end

@inline function _packed128_split_cell_multi!(
    p128::Packed128RefinementScratch,
    start::Int,
    splitter::UInt128,
    touched::UInt128,
    n::Int,
)::Int
    cell = @inbounds p128.start_masks[start]
    touched_cell = cell & touched
    iszero(touched_cell) && return 0
    untouched = cell & ~touched_cell
    out_rows = p128.out_rows

    if p128.symmetric
        buckets = p128.bucket_masks
        min_k = typemax(Int)
        max_k = 0
        if !iszero(untouched)
            @inbounds buckets[1] = untouched
            min_k = 0
        end
        lo = touched_cell % UInt64
        @inbounds while !iszero(lo)
            tz = trailing_zeros(lo)
            lo &= lo - UInt64(1)
            k = count_ones(out_rows[tz + 1] & splitter)
            min_k = min(min_k, k)
            max_k = max(max_k, k)
            buckets[k + 1] |= UInt128(UInt64(1) << tz)
        end
        hi = (touched_cell >> 64) % UInt64
        @inbounds while !iszero(hi)
            tz = trailing_zeros(hi)
            hi &= hi - UInt64(1)
            k = count_ones(out_rows[tz + 65] & splitter)
            min_k = min(min_k, k)
            max_k = max(max_k, k)
            buckets[k + 1] |= UInt128(UInt64(1) << tz) << 64
        end
        if min_k == max_k
            @inbounds buckets[min_k + 1] = UInt128(0)
            return 0
        end
        fragments = 0
        @inbounds for k in min_k:max_k
            bm = buckets[k + 1]
            iszero(bm) && continue
            buckets[k + 1] = UInt128(0)
            fragments += 1
            p128.frag_masks[fragments] = bm
        end
        return _packed128_apply_fragments!(p128, start, cell, fragments)
    end

    in_rows = p128.in_rows
    keys = p128.keys
    k1 = iszero(untouched) ? -1 : 0
    k2 = -1
    more_than_two = false
    min_k = iszero(untouched) ? typemax(Int) : 0

    lo = touched_cell % UInt64
    @inbounds while !iszero(lo)
        u = trailing_zeros(lo) + 1
        lo &= lo - UInt64(1)
        k = (count_ones(out_rows[u] & splitter) << 8) | count_ones(in_rows[u] & splitter)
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
    hi = (touched_cell >> 64) % UInt64
    @inbounds while !iszero(hi)
        u = trailing_zeros(hi) + 65
        hi &= hi - UInt64(1)
        k = (count_ones(out_rows[u] & splitter) << 8) | count_ones(in_rows[u] & splitter)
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

    k2 < 0 && return 0

    if !more_than_two
        if !iszero(untouched)
            @inbounds p128.frag_masks[1] = untouched
            @inbounds p128.frag_masks[2] = touched_cell
        else
            low = UInt128(0)
            lo2 = touched_cell % UInt64
            @inbounds while !iszero(lo2)
                tz = trailing_zeros(lo2)
                lo2 &= lo2 - UInt64(1)
                keys[tz + 1] == min_k && (low |= UInt128(UInt64(1) << tz))
            end
            hi2 = (touched_cell >> 64) % UInt64
            @inbounds while !iszero(hi2)
                tz = trailing_zeros(hi2)
                hi2 &= hi2 - UInt64(1)
                keys[tz + 65] == min_k && (low |= UInt128(UInt64(1) << tz) << 64)
            end
            @inbounds p128.frag_masks[1] = low
            @inbounds p128.frag_masks[2] = cell & ~low
        end
        return _packed128_apply_fragments!(p128, start, cell, 2)
    end

    buckets = p128.bucket_masks
    min_out = iszero(untouched) ? n : 0
    max_out = 0
    @inbounds if !iszero(untouched)
        buckets[1] = untouched
    end
    lo2 = touched_cell % UInt64
    @inbounds while !iszero(lo2)
        tz = trailing_zeros(lo2)
        lo2 &= lo2 - UInt64(1)
        ok = keys[tz + 1] >> 8
        min_out = min(min_out, ok)
        max_out = max(max_out, ok)
        buckets[ok + 1] |= UInt128(UInt64(1) << tz)
    end
    hi2 = (touched_cell >> 64) % UInt64
    @inbounds while !iszero(hi2)
        tz = trailing_zeros(hi2)
        hi2 &= hi2 - UInt64(1)
        ok = keys[tz + 65] >> 8
        min_out = min(min_out, ok)
        max_out = max(max_out, ok)
        buckets[ok + 1] |= UInt128(UInt64(1) << tz) << 64
    end
    order = p128.order
    fragments = 0
    @inbounds for ok in min_out:max_out
        m = buckets[ok + 1]
        iszero(m) && continue
        buckets[ok + 1] = UInt128(0)
        if iszero(m & (m - UInt128(1)))
            fragments += 1
            p128.frag_masks[fragments] = m
            continue
        end
        m_zero = ok == 0 ? (m & untouched) : UInt128(0)
        if !iszero(m_zero)
            fragments += 1
            p128.frag_masks[fragments] = m_zero
            m &= ~m_zero
            iszero(m) && continue
            if iszero(m & (m - UInt128(1)))
                fragments += 1
                p128.frag_masks[fragments] = m
                continue
            end
        end
        cnt = 0
        blo = m % UInt64
        while !iszero(blo)
            u = trailing_zeros(blo) + 1
            blo &= blo - UInt64(1)
            ku = keys[u]
            idx = cnt
            while idx > 0 && keys[order[idx]] > ku
                order[idx + 1] = order[idx]
                idx -= 1
            end
            order[idx + 1] = u
            cnt += 1
        end
        bhi = (m >> 64) % UInt64
        while !iszero(bhi)
            u = trailing_zeros(bhi) + 65
            bhi &= bhi - UInt64(1)
            ku = keys[u]
            idx = cnt
            while idx > 0 && keys[order[idx]] > ku
                order[idx + 1] = order[idx]
                idx -= 1
            end
            order[idx + 1] = u
            cnt += 1
        end
        prev_k = -1
        for i in 1:cnt
            u = order[i]
            ku = keys[u]
            if ku != prev_k
                fragments += 1
                p128.frag_masks[fragments] = UInt128(0)
                prev_k = ku
            end
            p128.frag_masks[fragments] |= _bit128(u)
        end
    end
    return _packed128_apply_fragments!(p128, start, cell, fragments)
end

@inline function _packed128_apply_3way!(
    p128::Packed128RefinementScratch,
    cand::UInt128,
    u_all::UInt128,
    cnt1::UInt128,
    cnt2::UInt128,
)::Int
    new_cells = 0
    lo = cand % UInt64
    while !iszero(lo)
        start = trailing_zeros(lo) + 1
        lo &= lo - UInt64(1)
        cell = @inbounds p128.start_masks[start]
        m0 = cell & ~u_all
        m1 = cell & cnt1
        m2 = cell & cnt2
        frags = 0
        @inbounds begin
            !iszero(m0) && (frags += 1; p128.frag_masks[frags]=m0)
            !iszero(m1) && (frags += 1; p128.frag_masks[frags]=m1)
            !iszero(m2) && (frags += 1; p128.frag_masks[frags]=m2)
        end
        frags > 1 && (new_cells += _packed128_apply_fragments!(p128, start, cell, frags))
    end
    hi = (cand >> 64) % UInt64
    while !iszero(hi)
        start = trailing_zeros(hi) + 65
        hi &= hi - UInt64(1)
        cell = @inbounds p128.start_masks[start]
        m0 = cell & ~u_all
        m1 = cell & cnt1
        m2 = cell & cnt2
        frags = 0
        @inbounds begin
            !iszero(m0) && (frags += 1; p128.frag_masks[frags]=m0)
            !iszero(m1) && (frags += 1; p128.frag_masks[frags]=m1)
            !iszero(m2) && (frags += 1; p128.frag_masks[frags]=m2)
        end
        frags > 1 && (new_cells += _packed128_apply_fragments!(p128, start, cell, frags))
    end
    return new_cells
end

@inline function _packed128_apply_4way!(
    p128::Packed128RefinementScratch,
    cand::UInt128,
    u_all::UInt128,
    cnt1::UInt128,
    cnt2::UInt128,
    cnt3::UInt128,
)::Int
    new_cells = 0
    lo = cand % UInt64
    while !iszero(lo)
        start = trailing_zeros(lo) + 1
        lo &= lo - UInt64(1)
        cell = @inbounds p128.start_masks[start]
        m0 = cell & ~u_all
        m1 = cell & cnt1
        m2 = cell & cnt2
        m3 = cell & cnt3
        frags = 0
        @inbounds begin
            !iszero(m0) && (frags += 1; p128.frag_masks[frags]=m0)
            !iszero(m1) && (frags += 1; p128.frag_masks[frags]=m1)
            !iszero(m2) && (frags += 1; p128.frag_masks[frags]=m2)
            !iszero(m3) && (frags += 1; p128.frag_masks[frags]=m3)
        end
        frags > 1 && (new_cells += _packed128_apply_fragments!(p128, start, cell, frags))
    end
    hi = (cand >> 64) % UInt64
    while !iszero(hi)
        start = trailing_zeros(hi) + 65
        hi &= hi - UInt64(1)
        cell = @inbounds p128.start_masks[start]
        m0 = cell & ~u_all
        m1 = cell & cnt1
        m2 = cell & cnt2
        m3 = cell & cnt3
        frags = 0
        @inbounds begin
            !iszero(m0) && (frags += 1; p128.frag_masks[frags]=m0)
            !iszero(m1) && (frags += 1; p128.frag_masks[frags]=m1)
            !iszero(m2) && (frags += 1; p128.frag_masks[frags]=m2)
            !iszero(m3) && (frags += 1; p128.frag_masks[frags]=m3)
        end
        frags > 1 && (new_cells += _packed128_apply_fragments!(p128, start, cell, frags))
    end
    return new_cells
end

@inline function _packed128_apply_5way!(
    p128::Packed128RefinementScratch,
    cand::UInt128,
    u_all::UInt128,
    cnt1::UInt128,
    cnt2::UInt128,
    cnt3::UInt128,
    cnt4::UInt128,
)::Int
    new_cells = 0
    lo = cand % UInt64
    while !iszero(lo)
        start = trailing_zeros(lo) + 1
        lo &= lo - UInt64(1)
        cell = @inbounds p128.start_masks[start]
        m0 = cell & ~u_all
        m1 = cell & cnt1
        m2 = cell & cnt2
        m3 = cell & cnt3
        m4 = cell & cnt4
        frags = 0
        @inbounds begin
            !iszero(m0) && (frags += 1; p128.frag_masks[frags]=m0)
            !iszero(m1) && (frags += 1; p128.frag_masks[frags]=m1)
            !iszero(m2) && (frags += 1; p128.frag_masks[frags]=m2)
            !iszero(m3) && (frags += 1; p128.frag_masks[frags]=m3)
            !iszero(m4) && (frags += 1; p128.frag_masks[frags]=m4)
        end
        frags > 1 && (new_cells += _packed128_apply_fragments!(p128, start, cell, frags))
    end
    hi = (cand >> 64) % UInt64
    while !iszero(hi)
        start = trailing_zeros(hi) + 65
        hi &= hi - UInt64(1)
        cell = @inbounds p128.start_masks[start]
        m0 = cell & ~u_all
        m1 = cell & cnt1
        m2 = cell & cnt2
        m3 = cell & cnt3
        m4 = cell & cnt4
        frags = 0
        @inbounds begin
            !iszero(m0) && (frags += 1; p128.frag_masks[frags]=m0)
            !iszero(m1) && (frags += 1; p128.frag_masks[frags]=m1)
            !iszero(m2) && (frags += 1; p128.frag_masks[frags]=m2)
            !iszero(m3) && (frags += 1; p128.frag_masks[frags]=m3)
            !iszero(m4) && (frags += 1; p128.frag_masks[frags]=m4)
        end
        frags > 1 && (new_cells += _packed128_apply_fragments!(p128, start, cell, frags))
    end
    return new_cells
end

function _packed128_split_multi!(
    p128::Packed128RefinementScratch, splitter_start::Int, n::Int
)::Int
    splitter = @inbounds p128.start_masks[splitter_start]
    ns = p128.non_singletons
    sz = count_ones(splitter)
    if p128.symmetric && sz <= 4
        out_rows = p128.out_rows
        if sz == 2
            v1 = _first_bit128(splitter)
            v2 = _first_bit128(splitter & (splitter - UInt128(1)))
            @inbounds begin
                a = out_rows[v1]
                b = out_rows[v2]
            end
            u_all = a | b
            touched = u_all & p128.non_singleton_vertices
            iszero(touched) && return 0
            cand = if count_ones(ns) <= count_ones(touched)
                ns
            else
                _packed128_touched_starts(p128.vertex_start, touched)
            end
            return _packed128_apply_3way!(p128, cand, u_all, a ⊻ b, a & b)
        elseif sz == 3
            s = splitter
            v1 = _first_bit128(s)
            s &= s - UInt128(1)
            v2 = _first_bit128(s)
            s &= s - UInt128(1)
            v3 = _first_bit128(s)
            @inbounds begin
                a = out_rows[v1]
                b = out_rows[v2]
                c = out_rows[v3]
            end
            ab = a ⊻ b
            s0 = ab ⊻ c
            s1 = (a & b) | (c & ab)
            u_all = s0 | s1
            touched = u_all & p128.non_singleton_vertices
            iszero(touched) && return 0
            cand = if count_ones(ns) <= count_ones(touched)
                ns
            else
                _packed128_touched_starts(p128.vertex_start, touched)
            end
            return _packed128_apply_4way!(p128, cand, u_all, s0 & ~s1, ~s0 & s1, s0 & s1)
        else
            s = splitter
            v1 = _first_bit128(s)
            s &= s - UInt128(1)
            v2 = _first_bit128(s)
            s &= s - UInt128(1)
            v3 = _first_bit128(s)
            s &= s - UInt128(1)
            v4 = _first_bit128(s)
            @inbounds begin
                a = out_rows[v1]
                b = out_rows[v2]
                c = out_rows[v3]
                d = out_rows[v4]
            end
            x0 = a ⊻ b
            c0 = a & b
            x1 = c ⊻ d
            c1 = c & d
            b0 = x0 ⊻ x1
            t1 = x0 & x1
            b1 = c0 ⊻ c1 ⊻ t1
            b2 = (c0 & c1) | (t1 & (c0 | c1))
            u_all = b0 | b1 | b2
            touched = u_all & p128.non_singleton_vertices
            iszero(touched) && return 0
            cand = if count_ones(ns) <= count_ones(touched)
                ns
            else
                _packed128_touched_starts(p128.vertex_start, touched)
            end
            return _packed128_apply_5way!(
                p128, cand, u_all, b0 & ~b1, ~b0 & b1, b0 & b1, b2
            )
        end
    end

    if sz * p128.max_out_degree <= 2 * n
        nbrs = UInt128(0)
        symmetric = p128.symmetric
        lo = splitter % UInt64
        @inbounds while !iszero(lo)
            v = trailing_zeros(lo) + 1
            lo &= lo - UInt64(1)
            nbrs |= symmetric ? p128.out_rows[v] : (p128.out_rows[v] | p128.in_rows[v])
        end
        hi = (splitter >> 64) % UInt64
        @inbounds while !iszero(hi)
            v = trailing_zeros(hi) + 65
            hi &= hi - UInt64(1)
            nbrs |= symmetric ? p128.out_rows[v] : (p128.out_rows[v] | p128.in_rows[v])
        end
        touched = nbrs & p128.non_singleton_vertices
        iszero(touched) && return 0
        cand = if count_ones(ns) <= count_ones(touched)
            ns
        else
            _packed128_touched_starts(p128.vertex_start, touched)
        end
    else
        touched = p128.non_singleton_vertices
        cand = ns
    end
    new_cells = 0
    lo = cand % UInt64
    while !iszero(lo)
        new_cells += _packed128_split_cell_multi!(
            p128, trailing_zeros(lo) + 1, splitter, touched, n
        )
        lo &= lo - UInt64(1)
    end
    hi = (cand >> 64) % UInt64
    while !iszero(hi)
        new_cells += _packed128_split_cell_multi!(
            p128, trailing_zeros(hi) + 65, splitter, touched, n
        )
        hi &= hi - UInt64(1)
    end
    return new_cells
end

# nauty's bestcell on packed 128-bit cells: the non-singleton cell whose first member's
# out-neighbors split the most non-singleton cells, breaking ties by smaller cell size and
# then first cell.
function _packed128_best_cell(p128::Packed128RefinementScratch)::Int
    ns = p128.non_singletons
    ns_count = count_ones(ns)
    max_possible = min(ns_count, p128.max_out_degree)
    ns_verts = p128.non_singleton_vertices
    vstart = p128.vertex_start
    start_masks = p128.start_masks
    out_rows = p128.out_rows
    best = 0
    best_count = -1
    best_size = typemax(Int)
    lo = ns % UInt64
    @inbounds while !iszero(lo)
        start = trailing_zeros(lo) + 1
        lo &= lo - UInt64(1)
        smask = start_masks[start]
        sz = count_ones(smask)
        v = _first_bit128(smask)
        nbrs = out_rows[v]
        touched = nbrs & ns_verts
        t_cnt = count_ones(touched)
        t_cnt < best_count + Int(sz >= best_size) && continue
        cand = ns_count <= t_cnt ? ns : _packed128_touched_starts(vstart, touched)
        cnt = 0
        clo = cand % UInt64
        while !iszero(clo)
            c = start_masks[trailing_zeros(clo) + 1]
            clo &= clo - UInt64(1)
            h = c & nbrs
            cnt += !iszero(h) && h != c
        end
        chi = (cand >> 64) % UInt64
        while !iszero(chi)
            c = start_masks[trailing_zeros(chi) + 65]
            chi &= chi - UInt64(1)
            h = c & nbrs
            cnt += !iszero(h) && h != c
        end
        if cnt > best_count || (cnt == best_count && sz < best_size)
            best_count = cnt
            best_size = sz
            best = start
            best_count >= max_possible && best_size == 2 && return best
        end
    end
    hi = (ns >> 64) % UInt64
    @inbounds while !iszero(hi)
        start = trailing_zeros(hi) + 65
        hi &= hi - UInt64(1)
        smask = start_masks[start]
        sz = count_ones(smask)
        v = _first_bit128(smask)
        nbrs = out_rows[v]
        touched = nbrs & ns_verts
        t_cnt = count_ones(touched)
        t_cnt < best_count + Int(sz >= best_size) && continue
        cand = ns_count <= t_cnt ? ns : _packed128_touched_starts(vstart, touched)
        cnt = 0
        clo = cand % UInt64
        while !iszero(clo)
            c = start_masks[trailing_zeros(clo) + 1]
            clo &= clo - UInt64(1)
            h = c & nbrs
            cnt += !iszero(h) && h != c
        end
        chi = (cand >> 64) % UInt64
        while !iszero(chi)
            c = start_masks[trailing_zeros(chi) + 65]
            chi &= chi - UInt64(1)
            h = c & nbrs
            cnt += !iszero(h) && h != c
        end
        if cnt > best_count || (cnt == best_count && sz < best_size)
            best_count = cnt
            best_size = sz
            best = start
            best_count >= max_possible && best_size == 2 && return best
        end
    end
    return best
end

function _packed128_refine!(
    workspace::DirectedCanonicalizationWorkspace,
    p128::Packed128RefinementScratch,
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
        @inbounds for c in 1:num_colors
            p128.frag_masks[c] = UInt128(0)
        end
        @inbounds for v in 1:n
            p128.frag_masks[color_stack[v, depth]] |= _bit128(v)
        end
        cell_starts = UInt128(0)
        non_singletons = UInt128(0)
        ns_verts = UInt128(0)
        queued = UInt128(0)
        queued_singletons = UInt128(0)
        pos = 1
        @inbounds for c in 1:num_colors
            m = p128.frag_masks[c]
            sz = count_ones(m)
            sbit = _bit128(pos)
            cell_starts |= sbit
            queued |= sbit
            p128.start_masks[pos] = m
            if sz == 1
                queued_singletons |= sbit
                p128.vertex_start[_first_bit128(m)] = UInt8(pos - 1)
            else
                non_singletons |= sbit
                ns_verts |= m
                _packed128_set_vertex_start!(p128.vertex_start, m, UInt8(pos - 1))
            end
            pos += sz
        end
        p128.cell_starts = cell_starts
        p128.non_singletons = non_singletons
        p128.non_singleton_vertices = ns_verts
        if num_colors == 1 && n > 1
            out_rows = p128.out_rows
            in_rows = p128.in_rows
            sym = p128.symmetric
            d0_out = count_ones(@inbounds out_rows[1])
            d0_in = sym ? 0 : count_ones(@inbounds in_rows[1])
            regular = true
            @inbounds for v in 2:n
                if count_ones(out_rows[v]) != d0_out ||
                    (!sym && count_ones(in_rows[v]) != d0_in)
                    regular = false
                    break
                end
            end
            if regular
                queued = UInt128(0)
                queued_singletons = UInt128(0)
            end
        end
        p128.queued = queued
        p128.queued_singletons = queued_singletons
        p128.undo_top = 0
        p128.num_cells = num_colors
    else
        @inbounds begin
            p128.undo_mark[depth] = p128.undo_top
            p128.cell_starts_stack[depth] = p128.cell_starts
            p128.non_singletons_stack[depth] = p128.non_singletons
            p128.ns_verts_stack[depth] = p128.non_singleton_vertices
            p128.cells_stack[depth] = p128.num_cells
            copyto!(
                p128.vertex_start_stack,
                (depth - 1) * size(p128.vertex_start_stack, 1) + 1,
                p128.vertex_start,
                1,
                n,
            )
            chosen = workspace.current_path[depth - 1]
            old_mask = p128.start_masks[target_start]
            top = p128.undo_top + 1
            p128.undo_start[top] = UInt8(target_start)
            p128.undo_mask[top] = old_mask
            p128.undo_top = top

            v_bit = _bit128(chosen)
            rest = old_mask & ~v_bit
            next_start = target_start + 1
            t_bit = _bit128(target_start)
            n_bit = _bit128(next_start)
            p128.start_masks[target_start] = v_bit
            p128.start_masks[next_start] = rest
            p128.cell_starts |= n_bit
            p128.non_singletons &= ~t_bit
            p128.non_singleton_vertices &= ~v_bit
            if iszero(rest & (rest - UInt128(1)))
                p128.non_singleton_vertices &= ~rest
                p128.vertex_start[_first_bit128(rest)] = UInt8(next_start - 1)
            else
                p128.non_singletons |= n_bit
                _packed128_set_vertex_start!(p128.vertex_start, rest, UInt8(next_start - 1))
            end
            p128.queued = t_bit
            p128.queued_singletons = t_bit
            p128.num_cells += 1
        end
    end

    symmetric = p128.symmetric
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
    while !iszero(p128.non_singletons)
        qs = p128.queued_singletons
        if !iszero(qs)
            start = _first_bit128(qs)
            sbit = _bit128(start)
            p128.queued_singletons = qs & ~sbit
            p128.queued &= ~sbit
            delta = if symmetric
                _packed128_split_singleton_sym!(p128, start)
            else
                _packed128_split_singleton_dir!(p128, start)
            end
            p128.num_cells += delta
            if delta > 0
                cs_now = p128.cell_starts
                trace =
                    (
                        trace ⊻ (start % UInt64) ⊻ (cs_now % UInt64) ⊻
                        ((cs_now >> 64) % UInt64)
                    ) * 0x100000001b3
                if do_trace && step_idx < _TRACE_MAX_STEPS - 1
                    step_idx += 1
                    step_sig =
                        (UInt64(1) << 63) | ((p128.num_cells % UInt64) << 42) |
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
            q = p128.queued
            iszero(q) && break
            start = _first_bit128(q)
            p128.queued = q & ~_bit128(start)
            delta = _packed128_split_multi!(p128, start, n)
            p128.num_cells += delta
            if delta > 0
                cs_now = p128.cell_starts
                trace =
                    (
                        trace ⊻ (start % UInt64) ⊻ (cs_now % UInt64) ⊻
                        ((cs_now >> 64) % UInt64)
                    ) * 0x100000001b3
                if do_trace && step_idx < _TRACE_MAX_STEPS - 1
                    step_idx += 1
                    step_sig =
                        (UInt64(1) << 63) | ((p128.num_cells % UInt64) << 42) |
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
        p128.target = 0
        workspace.refinement_rounds += 1
        return nothing
    end

    ns = p128.non_singletons
    if iszero(ns)
        p128.target = 0
        h = (trace ⊻ (n % UInt64)) * 0x100000001b3
        code_u = ((n % UInt64) << 42) | (h & ((UInt64(1) << 42) - UInt64(1)))
        p128.code = reinterpret(Int, code_u)
    else
        cs = p128.cell_starts
        h = (trace ⊻ (cs % UInt64)) * 0x100000001b3
        h = (h ⊻ ((cs >> 64) % UInt64)) * 0x100000001b3
        h = (h ⊻ (p128.num_cells % UInt64)) * 0x100000001b3
        code_u = ((p128.num_cells % UInt64) << 42) | (h & ((UInt64(1) << 42) - UInt64(1)))
        p128.code = reinterpret(Int, code_u)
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
                p128.target = 0
                workspace.refinement_rounds += 1
                return nothing
            end
        end
        workspace.trace_active = true
        workspace.trace_aborted = false
        workspace.trace_eq_first = eq_first
        workspace.trace_vs_best = vs_best
    end
    if !iszero(ns)
        target = 0
        if compute_target
            if depth <= 100 && !iszero(ns & (ns - UInt128(1)))
                target = _packed128_best_cell(p128)
            else
                target_size = typemax(Int)
                lo = ns % UInt64
                @inbounds while !iszero(lo)
                    start = trailing_zeros(lo) + 1
                    lo &= lo - UInt64(1)
                    sz = count_ones(p128.start_masks[start])
                    if sz < target_size
                        target = start
                        target_size = sz
                        sz == 2 && break
                    end
                end
                if target_size > 2
                    hi = (ns >> 64) % UInt64
                    @inbounds while !iszero(hi)
                        start = trailing_zeros(hi) + 65
                        hi &= hi - UInt64(1)
                        sz = count_ones(p128.start_masks[start])
                        if sz < target_size
                            target = start
                            target_size = sz
                            sz == 2 && break
                        end
                    end
                end
            end
        end
        p128.target = target
    end
    workspace.refinement_rounds += 1
    return nothing
end

struct _DirectedPacked128Refine
    p128::Packed128RefinementScratch
end

_directed_node_codes(::_DirectedPacked128Refine)::Bool = true
@inline _directed_supports_walks(::_DirectedPacked128Refine)::Bool = true

@inline function _directed_walk_step!(
    refine::_DirectedPacked128Refine,
    workspace::DirectedCanonicalizationWorkspace,
    graph::G,
    child_depth::Int,
    target_start::Int,
)::Tuple{Int,Bool} where {G}
    p128 = refine.p128
    _packed128_refine!(
        workspace, p128, graph.num_vertices, child_depth, target_start, false
    )
    return (p128.code, iszero(p128.non_singletons))
end

@inline function _directed_walk_cell_size(
    refine::_DirectedPacked128Refine, target_start::Int
)::Int
    p128 = refine.p128
    iszero(p128.cell_starts & _bit128(target_start)) && return 0
    return count_ones(@inbounds p128.start_masks[target_start])
end

@inline function _directed_walk_pick_member(
    refine::_DirectedPacked128Refine, target_start::Int, k::Int
)::Int
    m = @inbounds refine.p128.start_masks[target_start]
    lo = m % UInt64
    c_lo = count_ones(lo)
    if k <= c_lo
        for _ in 1:(k - 1)
            lo &= lo - UInt64(1)
        end
        return trailing_zeros(lo) + 1
    end
    hi = (m >> 64) % UInt64
    for _ in 1:(k - c_lo - 1)
        hi &= hi - UInt64(1)
    end
    return trailing_zeros(hi) + 65
end

@inline function _directed_walk_is_automorphism(
    refine::_DirectedPacked128Refine,
    workspace::DirectedCanonicalizationWorkspace,
    ::G,
    n::Int,
    reference::Vector{Int},
)::Bool where {G}
    return _packed128_is_automorphism(refine.p128, workspace.inverse_mapping, reference, n)
end

@inline function (refine::_DirectedPacked128Refine)(
    workspace::DirectedCanonicalizationWorkspace, graph::G, depth::Int, singleton_color::Int
)::Nothing where {G}
    _packed128_refine!(workspace, refine.p128, graph.num_vertices, depth, singleton_color)
    return nothing
end

@inline function _directed_target(
    refine::_DirectedPacked128Refine, ::DirectedCanonicalizationWorkspace, ::G, ::Int
)::Int where {G}
    return refine.p128.target
end

@inline function _directed_node_code(
    refine::_DirectedPacked128Refine, ::DirectedCanonicalizationWorkspace, ::G, ::Int
)::Int where {G}
    return refine.p128.code
end

@inline function _directed_leaf_inverse!(
    refine::_DirectedPacked128Refine,
    workspace::DirectedCanonicalizationWorkspace,
    n::Int,
    ::Int,
)::Nothing
    masks = refine.p128.start_masks
    inv = workspace.inverse_mapping
    @inbounds for pos in 1:n
        inv[pos] = _first_bit128(masks[pos])
    end
    return nothing
end

@inline function _directed_prepare_child!(
    ::_DirectedPacked128Refine,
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
    refine::_DirectedPacked128Refine, ::DirectedCanonicalizationWorkspace, child_depth::Int
)::Nothing
    p128 = refine.p128
    @inbounds begin
        mark = p128.undo_mark[child_depth]
        top = p128.undo_top
        while top > mark
            p128.start_masks[Int(p128.undo_start[top])] = p128.undo_mask[top]
            top -= 1
        end
        p128.undo_top = mark
        p128.cell_starts = p128.cell_starts_stack[child_depth]
        p128.non_singletons = p128.non_singletons_stack[child_depth]
        p128.non_singleton_vertices = p128.ns_verts_stack[child_depth]
        p128.num_cells = p128.cells_stack[child_depth]
        cap = size(p128.vertex_start_stack, 1)
        copyto!(
            p128.vertex_start,
            1,
            p128.vertex_start_stack,
            (child_depth - 1) * cap + 1,
            p128.n,
        )
    end
    return nothing
end

function _directed_target_members!(
    refine::_DirectedPacked128Refine,
    workspace::DirectedCanonicalizationWorkspace,
    ::G,
    depth::Int,
    target_start::Int,
)::Int where {G}
    mask = @inbounds refine.p128.start_masks[target_start]
    base = @inbounds workspace.target_offsets[depth]
    total = count_ones(mask)
    _ensure_target_capacity!(workspace, base + total)
    count = 0
    lo = mask % UInt64
    @inbounds while !iszero(lo)
        count += 1
        workspace.target_members[base + count] = trailing_zeros(lo) + 1
        lo &= lo - UInt64(1)
    end
    hi = (mask >> 64) % UInt64
    @inbounds while !iszero(hi)
        count += 1
        workspace.target_members[base + count] = trailing_zeros(hi) + 65
        hi &= hi - UInt64(1)
    end
    @inbounds workspace.target_offsets[depth + 1] = base + count
    return count
end

function _directed_leaf_hash(
    refine::_DirectedPacked128Refine, workspace::DirectedCanonicalizationWorkspace, graph::G
)::UInt64 where {G}
    p128 = refine.p128
    n = graph.num_vertices
    inv = workspace.inverse_mapping
    pos = workspace.refined_colors
    @inbounds for c in 1:n
        pos[inv[c]] = c
    end
    h = UInt64(0xcbf29ce484222325)
    @inbounds for c in 1:n
        row = p128.out_rows[inv[c]]
        s = UInt64(0)
        x = UInt64(0)
        lo = row % UInt64
        while !iszero(lo)
            v = trailing_zeros(lo) + 1
            lo &= lo - UInt64(1)
            k = (pos[v] % UInt64) * 0x9e3779b97f4a7c15
            s += k
            x ⊻= k
        end
        hi = (row >> 64) % UInt64
        while !iszero(hi)
            v = trailing_zeros(hi) + 65
            hi &= hi - UInt64(1)
            k = (pos[v] % UInt64) * 0x9e3779b97f4a7c15
            s += k
            x ⊻= k
        end
        h = (h ⊻ s ⊻ (x << 1)) * 0x100000001b3
    end
    return iszero(h) ? UInt64(1) : h
end

@inline function _directed_twins(
    refine::_DirectedPacked128Refine, ::G, left::Int, right::Int
)::Bool where {G}
    left == right && return true
    p128 = refine.p128
    lb = _bit128(left)
    rb = _bit128(right)
    @inbounds begin
        ol = p128.out_rows[left]
        or = p128.out_rows[right]
        iszero(ol & lb) == iszero(or & rb) || return false
        iszero(ol & rb) == iszero(or & lb) || return false
        mask = ~(lb | rb)
        (ol & mask) == (or & mask) || return false
        if !p128.symmetric
            il = p128.in_rows[left]
            ir = p128.in_rows[right]
            (il & mask) == (ir & mask) || return false
        end
    end
    return true
end

function _packed128_is_automorphism(
    p128::Packed128RefinementScratch, current::Vector{Int}, reference::Vector{Int}, n::Int
)::Bool
    perm = p128.perm
    perm_bit = p128.frag_masks
    fixed_mask = UInt128(0)
    @inbounds for pos in 1:n
        src = current[pos]
        dst = reference[pos]
        perm[src] = dst
        dbit = _bit128(dst)
        perm_bit[src] = dbit
        src == dst && (fixed_mask |= dbit)
    end
    all_mask = n == 128 ? typemax(UInt128) : (UInt128(1) << n) - UInt128(1)
    moved_mask = all_mask & ~fixed_mask
    moved_lo_mask = moved_mask % UInt64
    moved_hi_mask = (moved_mask >> 64) % UInt64
    out_rows = p128.out_rows
    if p128.symmetric
        ms_lo = moved_lo_mask
        @inbounds while !iszero(ms_lo)
            tz = trailing_zeros(ms_lo)
            source = tz + 1
            ms_lo &= ms_lo - UInt64(1)
            image = perm[source]
            row_s = out_rows[source]
            row_i = out_rows[image]
            count_ones(row_s) == count_ones(row_i) || return false
            (row_s & fixed_mask) == (row_i & fixed_mask) || return false
            upper_lo = ~((UInt64(1) << tz) - UInt64(1))
            lo = (row_s % UInt64) & moved_lo_mask & upper_lo
            while !iszero(lo)
                t = trailing_zeros(lo) + 1
                lo &= lo - UInt64(1)
                iszero(row_i & perm_bit[t]) && return false
            end
            hi = ((row_s >> 64) % UInt64) & moved_hi_mask
            while !iszero(hi)
                t = trailing_zeros(hi) + 65
                hi &= hi - UInt64(1)
                iszero(row_i & perm_bit[t]) && return false
            end
        end
        ms_hi = moved_hi_mask
        @inbounds while !iszero(ms_hi)
            tz = trailing_zeros(ms_hi)
            source = tz + 65
            ms_hi &= ms_hi - UInt64(1)
            image = perm[source]
            row_s = out_rows[source]
            row_i = out_rows[image]
            count_ones(row_s) == count_ones(row_i) || return false
            (row_s & fixed_mask) == (row_i & fixed_mask) || return false
            upper_hi = ~((UInt64(1) << tz) - UInt64(1))
            hi = ((row_s >> 64) % UInt64) & moved_hi_mask & upper_hi
            while !iszero(hi)
                t = trailing_zeros(hi) + 65
                hi &= hi - UInt64(1)
                iszero(row_i & perm_bit[t]) && return false
            end
        end
    else
        in_rows = p128.in_rows
        ms_lo = moved_lo_mask
        @inbounds while !iszero(ms_lo)
            source = trailing_zeros(ms_lo) + 1
            ms_lo &= ms_lo - UInt64(1)
            image = perm[source]
            row_s = out_rows[source]
            row_i = out_rows[image]
            count_ones(row_s) == count_ones(row_i) || return false
            (row_s & fixed_mask) == (row_i & fixed_mask) || return false
            (in_rows[source] & fixed_mask) == (in_rows[image] & fixed_mask) || return false
            lo = (row_s % UInt64) & moved_lo_mask
            while !iszero(lo)
                t = trailing_zeros(lo) + 1
                lo &= lo - UInt64(1)
                iszero(row_i & perm_bit[t]) && return false
            end
            hi = ((row_s >> 64) % UInt64) & moved_hi_mask
            while !iszero(hi)
                t = trailing_zeros(hi) + 65
                hi &= hi - UInt64(1)
                iszero(row_i & perm_bit[t]) && return false
            end
        end
        ms_hi = moved_hi_mask
        @inbounds while !iszero(ms_hi)
            source = trailing_zeros(ms_hi) + 65
            ms_hi &= ms_hi - UInt64(1)
            image = perm[source]
            row_s = out_rows[source]
            row_i = out_rows[image]
            count_ones(row_s) == count_ones(row_i) || return false
            (row_s & fixed_mask) == (row_i & fixed_mask) || return false
            (in_rows[source] & fixed_mask) == (in_rows[image] & fixed_mask) || return false
            lo = (row_s % UInt64) & moved_lo_mask
            while !iszero(lo)
                t = trailing_zeros(lo) + 1
                lo &= lo - UInt64(1)
                iszero(row_i & perm_bit[t]) && return false
            end
            hi = ((row_s >> 64) % UInt64) & moved_hi_mask
            while !iszero(hi)
                t = trailing_zeros(hi) + 65
                hi &= hi - UInt64(1)
                iszero(row_i & perm_bit[t]) && return false
            end
        end
    end
    return true
end

function _directed_leaf_compare(
    refine::_DirectedPacked128Refine,
    workspace::DirectedCanonicalizationWorkspace,
    graph::G,
    ::Int,
    reference::Vector{Int},
)::Int where {G}
    p128 = refine.p128
    n = graph.num_vertices
    current = workspace.inverse_mapping
    _packed128_is_automorphism(p128, current, reference, n) && return 0

    cur_pos = p128.cur_pos
    ref_pos = p128.ref_pos
    @inbounds for pos in 1:n
        cur_pos[current[pos]] = pos
        ref_pos[reference[pos]] = pos
    end
    out_rows = p128.out_rows
    @inbounds for i in 1:n
        rc = out_rows[current[i]]
        rr = out_rows[reference[i]]
        cm = UInt128(0)
        lo = rc % UInt64
        while !iszero(lo)
            cm |= _bit128(cur_pos[trailing_zeros(lo) + 1])
            lo &= lo - UInt64(1)
        end
        hi = (rc >> 64) % UInt64
        while !iszero(hi)
            cm |= _bit128(cur_pos[trailing_zeros(hi) + 65])
            hi &= hi - UInt64(1)
        end
        rm = UInt128(0)
        lo2 = rr % UInt64
        while !iszero(lo2)
            rm |= _bit128(ref_pos[trailing_zeros(lo2) + 1])
            lo2 &= lo2 - UInt64(1)
        end
        hi2 = (rr >> 64) % UInt64
        while !iszero(hi2)
            rm |= _bit128(ref_pos[trailing_zeros(hi2) + 65])
            hi2 &= hi2 - UInt64(1)
        end
        diff = cm ⊻ rm
        iszero(diff) && continue
        col = _first_bit128(diff)
        return iszero(cm & _bit128(col)) ? -1 : 1
    end
    return 0
end

# --- Direct ColoredMultigraph loader and driver for Packed128 ---

# Directly loads a ColoredMultigraph with `65 <= n <= 128` into `p128` using sorted-target
# half-word accumulation and checks connectivity via O(diam) 128-bit BFS.
# Returns: 1 = connected simple uniform loaded; 0 = disconnected simple uniform;
# -1 = non-uniform edge colors or multi-edges.
function _packed128_load_multigraph!(
    p128::Packed128RefinementScratch, g::ColoredMultigraph{D}, n::Int
)::Int where {D}
    (_uniform_edge_colors(g) && _all_unit_multiplicities(g.multiplicities)) || return -1
    out_rows = p128.out_rows
    in_rows = p128.in_rows
    if D
        @inbounds for v in 1:n
            in_rows[v] = UInt128(0)
        end
    else
        @inbounds for v in 1:n
            out_rows[v] = UInt128(0)
        end
    end
    offsets = g.offsets
    targets = g.targets
    if !D
        @inbounds for u in 1:64
            u_bit = UInt128(UInt64(1) << (u - 1))
            idx = offsets[u]
            hi = offsets[u + 1] - 1
            row_lo = UInt64(0)
            while idx <= hi
                v = targets[idx]
                v > 64 && break
                row_lo |= UInt64(1) << (v - 1)
                u != v && (out_rows[v] |= u_bit)
                idx += 1
            end
            row_hi = UInt64(0)
            while idx <= hi
                v = targets[idx]
                row_hi |= UInt64(1) << (v - 65)
                out_rows[v] |= u_bit
                idx += 1
            end
            out_rows[u] |= UInt128(row_lo) | (UInt128(row_hi) << 64)
        end
        @inbounds for u in 65:n
            u_bit = UInt128(UInt64(1) << (u - 65)) << 64
            row_hi = UInt64(0)
            for idx in offsets[u]:(offsets[u + 1] - 1)
                v = targets[idx]
                row_hi |= UInt64(1) << (v - 65)
                u != v && (out_rows[v] |= u_bit)
            end
            out_rows[u] |= UInt128(row_hi) << 64
        end
    else
        @inbounds for u in 1:n
            u_bit = _bit128(u)
            idx = offsets[u]
            hi = offsets[u + 1] - 1
            row_lo = UInt64(0)
            while idx <= hi
                v = targets[idx]
                v > 64 && break
                row_lo |= UInt64(1) << (v - 1)
                in_rows[v] |= u_bit
                idx += 1
            end
            row_hi = UInt64(0)
            while idx <= hi
                v = targets[idx]
                row_hi |= UInt64(1) << (v - 65)
                in_rows[v] |= u_bit
                idx += 1
            end
            out_rows[u] = UInt128(row_lo) | (UInt128(row_hi) << 64)
        end
    end

    all_mask = n == 128 ? typemax(UInt128) : (UInt128(1) << n) - UInt128(1)
    visited = UInt128(1)
    frontier = UInt128(1)
    @inbounds while !iszero(frontier)
        next = UInt128(0)
        flo = frontier % UInt64
        while !iszero(flo)
            v = trailing_zeros(flo) + 1
            flo &= flo - UInt64(1)
            next |= D ? (out_rows[v] | in_rows[v]) : out_rows[v]
        end
        fhi = (frontier >> 64) % UInt64
        while !iszero(fhi)
            v = trailing_zeros(fhi) + 65
            fhi &= fhi - UInt64(1)
            next |= D ? (out_rows[v] | in_rows[v]) : out_rows[v]
        end
        frontier = next & ~visited
        visited |= frontier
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
            d = count_ones(out_rows[v])
            d > max_deg && (max_deg = d)
        end
    end
    p128.symmetric = !D || sym
    p128.max_out_degree = max_deg
    p128.n = n
    return 1
end

function _write_directed_buffer_packed128!(
    buffer::DirectedCanonicalizationBuffer,
    n::Int,
    inverse_mapping::Vector{Int},
    automorphism_order::Int,
)::DirectedCanonicalizationBuffer
    @inbounds for rank in 1:n
        old_v = inverse_mapping[rank]
        buffer.canonical_to_old[rank] = old_v
        buffer.old_to_canonical[old_v] = rank
    end
    buffer.automorphism_order = automorphism_order
    buffer.num_vertices = n
    return buffer
end

function _canonicalize_directed_packed128!(
    buffer::DirectedCanonicalizationBuffer,
    workspace::DirectedCanonicalizationWorkspace,
    p128::Packed128RefinementScratch,
    n::Int,
    vertex_colors::AbstractVector{<:Integer},
)::DirectedCanonicalizationBuffer
    @inbounds for v in 1:n
        workspace.colors[v] = Int(vertex_colors[v])
    end
    _start_directed_workspace_search!(workspace, n)
    _directed_workspace_initialize_colors!(workspace, n)
    _search_directed_partition_workspace!(
        _DirectedPacked128Refine(p128), workspace, _PackedGraphRef(n), 1, true, 0
    )
    workspace.has_best ||
        error("Internal error: directed canonical search produced no candidate.")
    return _write_directed_buffer_packed128!(
        buffer, n, workspace.best_inverse_mapping, _directed_reported_order(workspace)
    )
end

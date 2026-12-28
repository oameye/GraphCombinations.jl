# --- Parametric partition splitting and refinement ---

@inline function packed_apply_fragments!(
    p::PackedRefinementScratch{N,W,I}, start::Int, old_mask::W, fragments::Int
)::Int where {N,W,I<:Unsigned}
    top = p.undo_top + 1
    @inbounds p.undo_start[top] = I(start - 1)
    @inbounds p.undo_mask[top] = old_mask
    p.undo_top = top

    start_bit = packed_bit(W, start)
    cell_starts = p.cell_starts
    queued = p.queued
    queued_singletons = p.queued_singletons
    was_queued = !packed_is_zero(packed_and(queued, start_bit))
    non_singletons = packed_andnot(p.non_singletons, start_bit)
    ns_verts = p.non_singleton_vertices
    start_masks = p.start_masks
    vstart = p.vertex_start
    frag_masks = p.frag_masks
    largest_start = start
    largest_size = 0
    frag_start = start
    @inbounds for i in 1:fragments
        m = frag_masks[i]
        sz = packed_popcount(m)
        fbit = packed_bit(W, frag_start)
        i > 1 && (cell_starts = packed_or(cell_starts, fbit))
        start_masks[frag_start] = m
        if sz == 1
            ns_verts = packed_andnot(ns_verts, m)
            i > 1 && (vstart[packed_first_bit(m)] = I(frag_start - 1))
            queued_singletons = packed_or(queued_singletons, fbit)
        else
            non_singletons = packed_or(non_singletons, fbit)
            if i > 1
                packed_set_vertex_start!(vstart, m, I(frag_start - 1))
            end
        end
        queued = packed_or(queued, fbit)
        if sz > largest_size
            largest_size = sz
            largest_start = frag_start
        end
        frag_start += sz
    end
    if !was_queued
        lbit = packed_bit(W, largest_start)
        queued = packed_andnot(queued, lbit)
        queued_singletons = packed_andnot(queued_singletons, lbit)
    end
    p.cell_starts = cell_starts
    p.non_singletons = non_singletons
    p.non_singleton_vertices = ns_verts
    p.queued = queued
    p.queued_singletons = queued_singletons
    return fragments - 1
end

@inline function packed_apply_2way!(
    p::PackedRefinementScratch{N,W,I}, start::Int, cell::W, miss::W, hit::W
)::Int where {N,W,I<:Unsigned}
    top = p.undo_top + 1
    @inbounds p.undo_start[top] = I(start - 1)
    @inbounds p.undo_mask[top] = cell
    p.undo_top = top

    miss_sz = packed_popcount(miss)
    hit_sz = packed_popcount(hit)
    mid = start + miss_sz
    start_bit = packed_bit(W, start)
    mid_bit = packed_bit(W, mid)
    queued = p.queued
    was_queued = !packed_is_zero(packed_and(queued, start_bit))

    @inbounds p.start_masks[start] = miss
    @inbounds p.start_masks[mid] = hit
    p.cell_starts = packed_or(p.cell_starts, mid_bit)
    if miss_sz == 1
        p.non_singletons = packed_andnot(p.non_singletons, start_bit)
        p.non_singleton_vertices = packed_andnot(p.non_singleton_vertices, miss)
    end
    if hit_sz == 1
        p.non_singleton_vertices = packed_andnot(p.non_singleton_vertices, hit)
        @inbounds p.vertex_start[packed_first_bit(hit)] = I(mid - 1)
    else
        p.non_singletons = packed_or(p.non_singletons, mid_bit)
        packed_set_vertex_start!(p.vertex_start, hit, I(mid - 1))
    end
    if was_queued
        miss_sz == 1 && (p.queued_singletons = packed_or(p.queued_singletons, start_bit))
        p.queued = packed_or(queued, mid_bit)
        hit_sz == 1 && (p.queued_singletons = packed_or(p.queued_singletons, mid_bit))
    elseif miss_sz < hit_sz
        p.queued = packed_or(queued, start_bit)
        miss_sz == 1 && (p.queued_singletons = packed_or(p.queued_singletons, start_bit))
    else
        p.queued = packed_or(queued, mid_bit)
        hit_sz == 1 && (p.queued_singletons = packed_or(p.queued_singletons, mid_bit))
    end
    return 1
end

@inline function packed_split_cell_undirected!(
    p::PackedRefinementScratch{N,W,I}, start::Int, nbrs::W
)::Int where {N,W,I<:Unsigned}
    cell = @inbounds p.start_masks[start]
    hit = packed_and(cell, nbrs)
    packed_is_zero(hit) && return 0
    miss = packed_andnot(cell, hit)
    packed_is_zero(miss) && return 0
    return packed_apply_2way!(p, start, cell, miss, hit)
end

function packed_split_singleton_undirected!(
    p::PackedRefinementScratch{N,W,I}, splitter_start::Int
)::Int where {N,W,I<:Unsigned}
    v = packed_first_bit(@inbounds p.start_masks[splitter_start])
    nbrs = @inbounds p.out_rows[v]
    touched = packed_and(nbrs, p.non_singleton_vertices)
    packed_is_zero(touched) && return 0
    ns = p.non_singletons
    cand = if packed_popcount(ns) <= packed_popcount(touched)
        ns
    else
        packed_touched_starts(p, touched)
    end
    new_cells = 0
    for wi in 0:(N - 1)
        w = packed_word(cand, wi)
        base = wi * 64 + 1
        while !iszero(w)
            new_cells += packed_split_cell_undirected!(p, trailing_zeros(w) + base, nbrs)
            w &= w - UInt64(1)
        end
    end
    return new_cells
end

@noinline function packed_split_cell_directed!(
    p::PackedRefinementScratch{N,W,I}, start::Int, to_v::W, from_v::W
)::Int where {N,W,I<:Unsigned}
    cell = @inbounds p.start_masks[start]
    h_to = packed_and(cell, to_v)
    h_from = packed_and(cell, from_v)
    if packed_is_zero(h_to)
        packed_is_zero(h_from) && return 0
        miss = packed_andnot(cell, h_from)
        packed_is_zero(miss) && return 0
        return packed_apply_2way!(p, start, cell, miss, h_from)
    elseif packed_is_zero(h_from)
        miss = packed_andnot(cell, h_to)
        packed_is_zero(miss) && return 0
        return packed_apply_2way!(p, start, cell, miss, h_to)
    end
    m0 = packed_andnot(packed_andnot(cell, to_v), from_v)
    m1 = packed_andnot(h_from, h_to)
    m2 = packed_andnot(h_to, h_from)
    m3 = packed_and(h_to, h_from)
    fragments = 0
    @inbounds begin
        if !packed_is_zero(m0)
            fragments += 1
            p.frag_masks[fragments] = m0
        end
        if !packed_is_zero(m1)
            fragments += 1
            p.frag_masks[fragments] = m1
        end
        if !packed_is_zero(m2)
            fragments += 1
            p.frag_masks[fragments] = m2
        end
        if !packed_is_zero(m3)
            fragments += 1
            p.frag_masks[fragments] = m3
        end
    end
    fragments > 1 || return 0
    if fragments == 2
        return @inbounds packed_apply_2way!(
            p, start, cell, p.frag_masks[1], p.frag_masks[2]
        )
    end
    return packed_apply_fragments!(p, start, cell, fragments)
end

function packed_split_singleton_directed!(
    p::PackedRefinementScratch{N,W,I}, splitter_start::Int
)::Int where {N,W,I<:Unsigned}
    v = packed_first_bit(@inbounds p.start_masks[splitter_start])
    @inbounds begin
        to_v = p.in_rows[v]
        from_v = p.out_rows[v]
    end
    touched = packed_and(packed_or(to_v, from_v), p.non_singleton_vertices)
    packed_is_zero(touched) && return 0
    ns = p.non_singletons
    cand = if packed_popcount(ns) <= packed_popcount(touched)
        ns
    else
        packed_touched_starts(p, touched)
    end
    new_cells = 0
    for wi in 0:(N - 1)
        w = packed_word(cand, wi)
        base = wi * 64 + 1
        while !iszero(w)
            new_cells += packed_split_cell_directed!(
                p, trailing_zeros(w) + base, to_v, from_v
            )
            w &= w - UInt64(1)
        end
    end
    return new_cells
end

@noinline function packed_split_cell_multi_directed!(
    p::PackedRefinementScratch{N,W,I},
    start::Int,
    cell::W,
    touched_cell::W,
    untouched::W,
    splitter::W,
    n::Int,
)::Int where {N,W,I<:Unsigned}
    out_rows = p.out_rows
    in_rows = p.in_rows
    z = packed_zero(W)
    keys = p.keys
    k1 = packed_is_zero(untouched) ? -1 : 0
    k2 = -1
    more_than_two = false
    min_k = packed_is_zero(untouched) ? typemax(Int) : 0
    @inbounds for wi in 0:(N - 1)
        w = packed_word(touched_cell, wi)
        base = wi * 64 + 1
        while !iszero(w)
            u = trailing_zeros(w) + base
            w &= w - UInt64(1)
            k =
                (packed_popcount(packed_and(out_rows[u], splitter)) << 10) |
                packed_popcount(packed_and(in_rows[u], splitter))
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
        if !packed_is_zero(untouched)
            return packed_apply_2way!(p, start, cell, untouched, touched_cell)
        else
            low = packed_filter_key(p, touched_cell, min_k)
            return packed_apply_2way!(p, start, cell, low, packed_andnot(cell, low))
        end
    end

    buckets = p.bucket_masks
    buckets_view = packed_word_view(buckets)
    min_out = packed_is_zero(untouched) ? n : 0
    max_out = 0
    @inbounds if !packed_is_zero(untouched)
        buckets[1] = untouched
    end
    @inbounds for wi in 0:(N - 1)
        w = packed_word(touched_cell, wi)
        base = wi * 64 + 1
        while !iszero(w)
            tz = trailing_zeros(w)
            w &= w - UInt64(1)
            ok = keys[tz + base] >> 10
            min_out = min(min_out, ok)
            max_out = max(max_out, ok)
            packed_or_word_bit!(buckets_view, ok + 1, wi, tz, Val(N))
        end
    end
    order = p.order
    frag_masks = p.frag_masks
    frag_view = packed_word_view(frag_masks)
    fragments = 0
    @inbounds for ok in min_out:max_out
        m = buckets[ok + 1]
        packed_is_zero(m) && continue
        buckets[ok + 1] = z
        if packed_is_single_nonzero(m)
            fragments += 1
            frag_masks[fragments] = m
            continue
        end
        m_zero = ok == 0 ? packed_and(m, untouched) : z
        if !packed_is_zero(m_zero)
            fragments += 1
            frag_masks[fragments] = m_zero
            m = packed_andnot(m, m_zero)
            packed_is_zero(m) && continue
            if packed_is_single_nonzero(m)
                fragments += 1
                frag_masks[fragments] = m
                continue
            end
        end
        min_ik = typemax(Int)
        max_ik = 0
        for wi in 0:(N - 1)
            bw = packed_word(m, wi)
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
            frag_masks[fragments] = m
            continue
        end
        ik_span = max_ik - min_ik + 1
        if fragments + ik_span <= n
            for slot in (fragments + 1):(fragments + ik_span)
                frag_masks[slot] = z
            end
            for wi in 0:(N - 1)
                bw = packed_word(m, wi)
                base = wi * 64 + 1
                while !iszero(bw)
                    tz = trailing_zeros(bw)
                    bw &= bw - UInt64(1)
                    ik = keys[tz + base] & 1023
                    packed_or_word_bit!(
                        frag_view, fragments + ik - min_ik + 1, wi, tz, Val(N)
                    )
                end
            end
            dst = fragments
            for slot in (fragments + 1):(fragments + ik_span)
                fm = frag_masks[slot]
                if !packed_is_zero(fm)
                    dst += 1
                    dst != slot && (frag_masks[dst] = fm)
                end
            end
            fragments = dst
        else
            cnt = 0
            for wi in 0:(N - 1)
                bw = packed_word(m, wi)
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
                    frag_masks[fragments] = z
                    prev_k = ku
                end
                u0 = u - 1
                packed_or_word_bit!(frag_view, fragments, u0 >> 6, u0 & 63, Val(N))
            end
        end
    end
    return packed_apply_fragments!(p, start, cell, fragments)
end

@inline function packed_split_cell_multi!(
    p::PackedRefinementScratch{N,W,I}, start::Int, splitter::W, touched::W, n::Int
)::Int where {N,W,I<:Unsigned}
    cell = @inbounds p.start_masks[start]
    touched_cell = packed_and(cell, touched)
    packed_is_zero(touched_cell) && return 0
    untouched = packed_andnot(cell, touched_cell)
    if !p.symmetric
        return packed_split_cell_multi_directed!(
            p, start, cell, touched_cell, untouched, splitter, n
        )
    end
    out_rows = p.out_rows
    z = packed_zero(W)
    buckets = p.bucket_masks
    buckets_view = packed_word_view(buckets)
    min_k = typemax(Int)
    max_k = 0
    if !packed_is_zero(untouched)
        @inbounds buckets[1] = untouched
        min_k = 0
    end
    @inbounds for wi in 0:(N - 1)
        w = packed_word(touched_cell, wi)
        base = wi * 64 + 1
        while !iszero(w)
            tz = trailing_zeros(w)
            w &= w - UInt64(1)
            k = packed_popcount(packed_and(out_rows[tz + base], splitter))
            min_k = min(min_k, k)
            max_k = max(max_k, k)
            packed_or_word_bit!(buckets_view, k + 1, wi, tz, Val(N))
        end
    end
    if min_k == max_k
        @inbounds buckets[min_k + 1] = z
        return 0
    end
    fragments = 0
    @inbounds for k in min_k:max_k
        bm = buckets[k + 1]
        packed_is_zero(bm) && continue
        buckets[k + 1] = z
        fragments += 1
        p.frag_masks[fragments] = bm
    end
    if fragments == 2
        return @inbounds packed_apply_2way!(
            p, start, cell, p.frag_masks[1], p.frag_masks[2]
        )
    end
    return packed_apply_fragments!(p, start, cell, fragments)
end

@inline function packed_apply_kway_cell!(
    p::PackedRefinementScratch{N,W,I}, start::Int, u_all::W, cnts::Vararg{W,K}
)::Int where {N,W,I<:Unsigned,K}
    cell = @inbounds p.start_masks[start]
    m0 = packed_andnot(cell, u_all)
    m0 == cell && return 0
    frags = 0
    @inbounds begin
        if !packed_is_zero(m0)
            frags += 1
            p.frag_masks[frags] = m0
        end
        for ci in cnts
            mi = packed_and(cell, ci)
            mi == cell && return 0
            if !packed_is_zero(mi)
                frags += 1
                p.frag_masks[frags] = mi
            end
        end
    end
    frags <= 1 && return 0
    if frags == 2
        return @inbounds packed_apply_2way!(
            p, start, cell, p.frag_masks[1], p.frag_masks[2]
        )
    end
    return packed_apply_fragments!(p, start, cell, frags)
end

@inline function packed_split_undirected_k!(
    p::PackedRefinementScratch{N,W,I}, u_all::W, cnts::Vararg{W,K}
)::Int where {N,W,I<:Unsigned,K}
    touched = packed_and(u_all, p.non_singleton_vertices)
    packed_is_zero(touched) && return 0
    ns = p.non_singletons
    cand = if packed_popcount(ns) <= packed_popcount(touched)
        ns
    else
        packed_touched_starts(p, touched)
    end
    new_cells = 0
    for wi in 0:(N - 1)
        w = packed_word(cand, wi)
        base = wi * 64 + 1
        while !iszero(w)
            new_cells += packed_apply_kway_cell!(
                p, trailing_zeros(w) + base, u_all, cnts...
            )
            w &= w - UInt64(1)
        end
    end
    return new_cells
end

function packed_split_undirected2!(
    p::PackedRefinementScratch{N,W,I}, splitter_start::Int
)::Int where {N,W,I<:Unsigned}
    splitter = @inbounds p.start_masks[splitter_start]
    out_rows = p.out_rows
    v1 = packed_first_bit(splitter)
    v2 = packed_first_bit(packed_clear_first_bit(splitter))
    @inbounds begin
        a = out_rows[v1]
        b = out_rows[v2]
    end
    return packed_split_undirected_k!(
        p, packed_or(a, b), packed_xor(a, b), packed_and(a, b)
    )
end

function packed_split_undirected3!(
    p::PackedRefinementScratch{N,W,I}, splitter_start::Int
)::Int where {N,W,I<:Unsigned}
    s = @inbounds p.start_masks[splitter_start]
    out_rows = p.out_rows
    v1 = packed_first_bit(s)
    s = packed_clear_first_bit(s)
    v2 = packed_first_bit(s)
    s = packed_clear_first_bit(s)
    v3 = packed_first_bit(s)
    @inbounds begin
        a = out_rows[v1]
        b = out_rows[v2]
        c = out_rows[v3]
    end
    ab = packed_xor(a, b)
    s0 = packed_xor(ab, c)
    s1 = packed_or(packed_and(a, b), packed_and(c, ab))
    return packed_split_undirected_k!(
        p,
        packed_or(s0, s1),
        packed_andnot(s0, s1),
        packed_andnot(s1, s0),
        packed_and(s0, s1),
    )
end

function packed_split_undirected4!(
    p::PackedRefinementScratch{N,W,I}, splitter_start::Int
)::Int where {N,W,I<:Unsigned}
    s = @inbounds p.start_masks[splitter_start]
    out_rows = p.out_rows
    v1 = packed_first_bit(s)
    s = packed_clear_first_bit(s)
    v2 = packed_first_bit(s)
    s = packed_clear_first_bit(s)
    v3 = packed_first_bit(s)
    s = packed_clear_first_bit(s)
    v4 = packed_first_bit(s)
    @inbounds begin
        a = out_rows[v1]
        b = out_rows[v2]
        c = out_rows[v3]
        d = out_rows[v4]
    end
    x0 = packed_xor(a, b)
    c0 = packed_and(a, b)
    x1 = packed_xor(c, d)
    c1 = packed_and(c, d)
    b0 = packed_xor(x0, x1)
    t1 = packed_and(x0, x1)
    b1 = packed_xor(packed_xor(c0, c1), t1)
    b2 = packed_or(packed_and(c0, c1), packed_and(t1, packed_or(c0, c1)))
    return packed_split_undirected_k!(
        p,
        packed_or(packed_or(b0, b1), b2),
        packed_andnot(b0, b1),
        packed_andnot(b1, b0),
        packed_and(b0, b1),
        b2,
    )
end

function packed_split_multi!(
    p::PackedRefinementScratch{N,W,I}, splitter_start::Int, n::Int
)::Int where {N,W,I<:Unsigned}
    splitter = @inbounds p.start_masks[splitter_start]
    sz = packed_popcount(splitter)
    if p.symmetric && sz <= 4
        if sz == 2
            return packed_split_undirected2!(p, splitter_start)
        elseif sz == 3
            return packed_split_undirected3!(p, splitter_start)
        else
            return packed_split_undirected4!(p, splitter_start)
        end
    end
    ns = p.non_singletons
    if sz * p.max_out_degree <= 2 * n
        nbrs = packed_zero(W)
        symmetric = p.symmetric
        @inbounds for wi in 0:(N - 1)
            w = packed_word(splitter, wi)
            base = wi * 64 + 1
            while !iszero(w)
                v = trailing_zeros(w) + base
                w &= w - UInt64(1)
                nbrs = packed_or(
                    nbrs, symmetric ? p.out_rows[v] : packed_or(p.out_rows[v], p.in_rows[v])
                )
            end
        end
        touched = packed_and(nbrs, p.non_singleton_vertices)
        packed_is_zero(touched) && return 0
        cand = if packed_popcount(ns) <= packed_popcount(touched)
            ns
        else
            packed_touched_starts(p, touched)
        end
    else
        touched = p.non_singleton_vertices
        cand = ns
    end
    new_cells = 0
    for wi in 0:(N - 1)
        w = packed_word(cand, wi)
        base = wi * 64 + 1
        while !iszero(w)
            new_cells += packed_split_cell_multi!(
                p, trailing_zeros(w) + base, splitter, touched, n
            )
            w &= w - UInt64(1)
        end
    end
    return new_cells
end

function packed_best_cell(p::PackedRefinementScratch{N,W,I})::Int where {N,W,I<:Unsigned}
    ns = p.non_singletons
    ns_count = packed_popcount(ns)
    max_possible = min(ns_count, p.max_out_degree)
    ns_verts = p.non_singleton_vertices
    start_masks = p.start_masks
    out_rows = p.out_rows
    best = 0
    best_count = -1
    best_size = typemax(Int)
    @inbounds for wi in 0:(N - 1)
        w = packed_word(ns, wi)
        base = wi * 64 + 1
        while !iszero(w)
            start = trailing_zeros(w) + base
            w &= w - UInt64(1)
            smask = start_masks[start]
            sz = packed_popcount(smask)
            v = packed_first_bit(smask)
            nbrs = out_rows[v]
            touched = packed_and(nbrs, ns_verts)
            t_cnt = packed_popcount(touched)
            t_cnt < best_count + Int(sz >= best_size) && continue
            cand = ns_count <= t_cnt ? ns : packed_touched_starts(p, touched)
            cnt = 0
            for ci in 0:(N - 1)
                cw = packed_word(cand, ci)
                cbase = ci * 64 + 1
                while !iszero(cw)
                    c = start_masks[trailing_zeros(cw) + cbase]
                    cw &= cw - UInt64(1)
                    h = packed_and(c, nbrs)
                    cnt += !packed_is_zero(h) && h != c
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

@noinline function packed_refine_init!(
    workspace::DirectedCanonicalizationWorkspace,
    p::PackedRefinementScratch{N,W,I},
    n::Int,
    depth::Int,
)::Nothing where {N,W,I<:Unsigned}
    z = packed_zero(W)
    root_colors = workspace.root_colors
    num_colors = 0
    @inbounds for v in 1:n
        num_colors = max(num_colors, root_colors[v])
    end
    if num_colors == 1
        @inbounds p.frag_masks[1] = packed_all_mask(W, n)
    else
        @inbounds for c in 1:num_colors
            p.frag_masks[c] = z
        end
        frag_view = packed_word_view(p.frag_masks)
        @inbounds for v in 1:n
            c = root_colors[v]
            v0 = v - 1
            packed_or_word_bit!(frag_view, c, v0 >> 6, v0 & 63, Val(N))
        end
    end
    cell_starts = z
    non_singletons = z
    ns_verts = z
    queued = z
    queued_singletons = z
    pos = 1
    @inbounds for c in 1:num_colors
        m = p.frag_masks[c]
        sz = packed_popcount(m)
        sbit = packed_bit(W, pos)
        cell_starts = packed_or(cell_starts, sbit)
        queued = packed_or(queued, sbit)
        p.start_masks[pos] = m
        if sz == 1
            queued_singletons = packed_or(queued_singletons, sbit)
            p.vertex_start[packed_first_bit(m)] = I(pos - 1)
        else
            non_singletons = packed_or(non_singletons, sbit)
            ns_verts = packed_or(ns_verts, m)
            packed_set_vertex_start!(p.vertex_start, m, I(pos - 1))
        end
        pos += sz
    end
    p.cell_starts = cell_starts
    p.non_singletons = non_singletons
    p.non_singleton_vertices = ns_verts
    if num_colors == 1 && n > 1
        out_rows = p.out_rows
        in_rows = p.in_rows
        sym = p.symmetric
        d0_out = packed_popcount(@inbounds out_rows[1])
        d0_in = sym ? 0 : packed_popcount(@inbounds in_rows[1])
        regular = true
        @inbounds for v in 2:n
            if packed_popcount(out_rows[v]) != d0_out ||
                (!sym && packed_popcount(in_rows[v]) != d0_in)
                regular = false
                break
            end
        end
        if regular
            queued = z
            queued_singletons = z
        end
    end
    p.queued = queued
    p.queued_singletons = queued_singletons
    p.undo_top = 0
    p.num_cells = num_colors
    return nothing
end

function packed_refine!(
    workspace::DirectedCanonicalizationWorkspace,
    p::PackedRefinementScratch{N,W,I},
    n::Int,
    depth::Int,
    target_start::Int,
    compute_target::Bool=true,
    record_trace::Bool=compute_target,
    probe_vs_best::Bool=false,
)::Nothing where {N,W,I<:Unsigned}
    if depth == 1 || iszero(target_start)
        packed_refine_init!(workspace, p, n, depth)
    else
        packed_ensure_depth!(p, depth)
        @inbounds begin
            p.undo_mark[depth] = p.undo_top
            p.cell_starts_stack[depth] = p.cell_starts
            p.non_singletons_stack[depth] = p.non_singletons
            p.ns_verts_stack[depth] = p.non_singleton_vertices
            p.cells_stack[depth] = p.num_cells
            copyto!(p.vertex_start_stack, (depth - 1) * p.cap + 1, p.vertex_start, 1, n)
            chosen = workspace.current_path[depth - 1]
            old_mask = p.start_masks[target_start]
            top = p.undo_top + 1
            p.undo_start[top] = I(target_start - 1)
            p.undo_mask[top] = old_mask
            p.undo_top = top

            v_bit = packed_bit(W, chosen)
            rest = packed_andnot(old_mask, v_bit)
            next_start = target_start + 1
            t_bit = packed_bit(W, target_start)
            n_bit = packed_bit(W, next_start)
            p.start_masks[target_start] = v_bit
            p.start_masks[next_start] = rest
            p.cell_starts = packed_or(p.cell_starts, n_bit)
            p.non_singletons = packed_andnot(p.non_singletons, t_bit)
            p.non_singleton_vertices = packed_andnot(p.non_singleton_vertices, v_bit)
            if packed_is_single_nonzero(rest)
                p.non_singleton_vertices = packed_andnot(p.non_singleton_vertices, rest)
                p.vertex_start[packed_first_bit(rest)] = I(next_start - 1)
            else
                p.non_singletons = packed_or(p.non_singletons, n_bit)
                packed_set_vertex_start!(p.vertex_start, rest, I(next_start - 1))
            end
            p.queued = t_bit
            p.queued_singletons = t_bit
            p.num_cells += 1
        end
    end

    symmetric = p.symmetric
    trace = UInt64(0xcbf29ce484222325)
    do_trace = record_trace && 2 <= depth <= TRACE_MAX_DEPTH && !iszero(target_start)
    use_trace = do_trace && (workspace.has_best || probe_vs_best)
    find_canon = workspace.find_canonical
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
    while !packed_is_zero(p.non_singletons)
        qs = p.queued_singletons
        if !packed_is_zero(qs)
            start = packed_first_bit(qs)
            sbit = packed_bit(W, start)
            p.queued_singletons = packed_andnot(qs, sbit)
            p.queued = packed_andnot(p.queued, sbit)
            delta = if symmetric
                packed_split_singleton_undirected!(p, start)
            else
                packed_split_singleton_directed!(p, start)
            end
        else
            q = p.queued
            packed_is_zero(q) && break
            start = packed_first_bit(q)
            p.queued = packed_andnot(q, packed_bit(W, start))
            delta = packed_split_multi!(p, start, n)
        end
        p.num_cells += delta
        if delta > 0
            trace =
                (trace ⊻ (start % UInt64) ⊻ packed_xor_words(p.cell_starts)) * 0x100000001b3
            if do_trace && step_idx < TRACE_MAX_STEPS - 1
                step_idx += 1
                step_sig =
                    (UInt64(1) << 63) | ((p.num_cells % UInt64) << 42) |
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

    if aborted
        tb.active = true
        tb.aborted = true
        p.target = 0
        workspace.refinement_rounds += 1
        return nothing
    end

    ns = p.non_singletons
    if packed_is_zero(ns)
        p.target = 0
        h = (trace ⊻ (n % UInt64)) * 0x100000001b3
        code_u = ((n % UInt64) << 42) | (h & ((UInt64(1) << 42) - UInt64(1)))
        p.code = reinterpret(Int, code_u)
    else
        h = packed_hash_words(trace, p.cell_starts)
        h = (h ⊻ (p.num_cells % UInt64)) * 0x100000001b3
        code_u = ((p.num_cells % UInt64) << 42) | (h & ((UInt64(1) << 42) - UInt64(1)))
        p.code = reinterpret(Int, code_u)
    end
    if do_trace
        step_idx += 1
        @inbounds cur_trace[step_idx, depth] = code_u
        @inbounds tb.cur_trace_len[depth] = step_idx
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
                tb.active = true
                tb.aborted = true
                p.target = 0
                workspace.refinement_rounds += 1
                return nothing
            end
        end
        tb.active = true
        tb.aborted = false
        tb.eq_first = eq_first
        tb.vs_best = vs_best
    end
    if !packed_is_zero(ns)
        target = if !compute_target
            0
        elseif depth <= 100 &&
            !packed_is_single_nonzero(ns) &&
            packed_popcount(ns) <= packed_best_cell_limit(Val(N))
            packed_best_cell(p)
        else
            best = 0
            best_sz = typemax(Int)
            @inbounds for wi in 0:(N - 1)
                w = packed_word(ns, wi)
                base = wi * 64 + 1
                while !iszero(w)
                    start = trailing_zeros(w) + base
                    w &= w - UInt64(1)
                    sz = packed_popcount(p.start_masks[start])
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
        p.target = target
    end
    workspace.refinement_rounds += 1
    return nothing
end

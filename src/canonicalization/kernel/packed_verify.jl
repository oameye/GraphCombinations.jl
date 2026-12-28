# --- Width-specialized automorphism verification and leaf comparison ---

function packed_is_automorphism(
    p::PackedRefinementScratch{N,W,I}, current::Vector{Int}, reference::Vector{Int}, n::Int
)::Bool where {N,W<:Unsigned,I<:Unsigned}
    perm = p.perm
    perm_bit = p.frag_masks
    fixed_mask = packed_zero(W)
    @inbounds for pos in 1:n
        src = current[pos]
        dst = reference[pos]
        perm[src] = dst
        dbit = packed_bit(W, dst)
        perm_bit[src] = dbit
        src == dst && (fixed_mask |= dbit)
    end
    all_mask = packed_all_mask(W, n)
    moved_mask = all_mask & ~fixed_mask
    out_rows = p.out_rows
    if p.symmetric
        @inbounds for wi in 0:(N - 1)
            ms = packed_word(moved_mask, wi)
            sbase = wi * 64 + 1
            while !iszero(ms)
                tz = trailing_zeros(ms)
                source = tz + sbase
                ms &= ms - UInt64(1)
                image = perm[source]
                row_s = out_rows[source]
                row_i = out_rows[image]
                count_ones(row_s) == count_ones(row_i) || return false
                (row_s & fixed_mask) == (row_i & fixed_mask) || return false
                upper = ~((UInt64(1) << tz) - UInt64(1))
                mw = packed_word(row_s, wi) & packed_word(moved_mask, wi) & upper
                while !iszero(mw)
                    t = trailing_zeros(mw) + sbase
                    mw &= mw - UInt64(1)
                    iszero(row_i & perm_bit[t]) && return false
                end
                for ti in (wi + 1):(N - 1)
                    mw2 = packed_word(row_s, ti) & packed_word(moved_mask, ti)
                    tbase = ti * 64 + 1
                    while !iszero(mw2)
                        t = trailing_zeros(mw2) + tbase
                        mw2 &= mw2 - UInt64(1)
                        iszero(row_i & perm_bit[t]) && return false
                    end
                end
            end
        end
    else
        in_rows = p.in_rows
        @inbounds for wi in 0:(N - 1)
            ms = packed_word(moved_mask, wi)
            sbase = wi * 64 + 1
            while !iszero(ms)
                source = trailing_zeros(ms) + sbase
                ms &= ms - UInt64(1)
                image = perm[source]
                row_s = out_rows[source]
                row_i = out_rows[image]
                count_ones(row_s) == count_ones(row_i) || return false
                (row_s & fixed_mask) == (row_i & fixed_mask) || return false
                (in_rows[source] & fixed_mask) == (in_rows[image] & fixed_mask) ||
                    return false
                for ti in 0:(N - 1)
                    mw = packed_word(row_s, ti) & packed_word(moved_mask, ti)
                    tbase = ti * 64 + 1
                    while !iszero(mw)
                        t = trailing_zeros(mw) + tbase
                        mw &= mw - UInt64(1)
                        iszero(row_i & perm_bit[t]) && return false
                    end
                end
            end
        end
    end
    return true
end

@inline function packed_build_permutation_fixed!(
    p::PackedRefinementScratch{N,NTuple{N,UInt64},I},
    current::Vector{Int},
    reference::Vector{Int},
    n::Int,
)::NTuple{N,UInt64} where {N,I<:Unsigned}
    perm = p.perm
    perm_word = p.cur_pos
    perm_mask = p.keys
    wb = p.word_buf
    @inbounds begin
        for wi in 1:N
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
        return ntuple(i -> @inbounds(wb[i]), Val(N))
    end
end

@inline function packed_is_automorphism_words(
    p::PackedRefinementScratch{N,W,I}, fixed_mask::W, all_mask::W
)::Bool where {N,W,I<:Unsigned}
    perm = p.perm
    perm_word = p.cur_pos
    perm_mask = p.keys
    moved_mask = packed_andnot(all_mask, fixed_mask)
    out_rows = p.out_rows
    if p.symmetric
        @inbounds for wi in 0:(N - 1)
            ms = moved_mask[wi + 1]
            sbase = wi * 64 + 1
            while !iszero(ms)
                tz = trailing_zeros(ms)
                source = tz + sbase
                ms &= ms - UInt64(1)
                image = perm[source]
                row_s = out_rows[source]
                row_i = out_rows[image]
                packed_popcount(row_s) == packed_popcount(row_i) || return false
                packed_and(row_s, fixed_mask) == packed_and(row_i, fixed_mask) ||
                    return false
                upper = ~((UInt64(1) << tz) - UInt64(1))
                mw = row_s[wi + 1] & moved_mask[wi + 1] & upper
                while !iszero(mw)
                    t = trailing_zeros(mw) + sbase
                    mw &= mw - UInt64(1)
                    iszero(row_i[perm_word[t]] & reinterpret(UInt64, perm_mask[t])) &&
                        return false
                end
                for ti in (wi + 1):(N - 1)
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
        in_rows = p.in_rows
        @inbounds for wi in 0:(N - 1)
            ms = moved_mask[wi + 1]
            sbase = wi * 64 + 1
            while !iszero(ms)
                source = trailing_zeros(ms) + sbase
                ms &= ms - UInt64(1)
                image = perm[source]
                row_s = out_rows[source]
                row_i = out_rows[image]
                packed_popcount(row_s) == packed_popcount(row_i) || return false
                packed_and(row_s, fixed_mask) == packed_and(row_i, fixed_mask) ||
                    return false
                packed_and(in_rows[source], fixed_mask) ==
                packed_and(in_rows[image], fixed_mask) || return false
                for ti in 0:(N - 1)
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

function packed_is_automorphism(
    p::PackedRefinementScratch{N,NTuple{N,UInt64},I},
    current::Vector{Int},
    reference::Vector{Int},
    n::Int,
)::Bool where {N,I<:Unsigned}
    fixed_mask = packed_build_permutation_fixed!(p, current, reference, n)
    return packed_is_automorphism_words(p, fixed_mask, packed_all_mask(NTuple{N,UInt64}, n))
end

function packed_leaf_compare(
    p::PackedRefinementScratch{N,W,I}, current::Vector{Int}, reference::Vector{Int}, n::Int
)::Int where {N,W<:Unsigned,I<:Unsigned}
    cur_pos = p.cur_pos
    ref_pos = p.ref_pos
    @inbounds for pos in 1:n
        cur_pos[current[pos]] = pos
        ref_pos[reference[pos]] = pos
    end
    out_rows = p.out_rows
    @inbounds for i in 1:n
        rc = out_rows[current[i]]
        rr = out_rows[reference[i]]
        cm = packed_zero(W)
        for wi in 0:(N - 1)
            w = packed_word(rc, wi)
            vbase = wi * 64 + 1
            while !iszero(w)
                cm |= packed_bit(W, cur_pos[trailing_zeros(w) + vbase])
                w &= w - UInt64(1)
            end
        end
        rm = packed_zero(W)
        for wi in 0:(N - 1)
            w = packed_word(rr, wi)
            vbase = wi * 64 + 1
            while !iszero(w)
                rm |= packed_bit(W, ref_pos[trailing_zeros(w) + vbase])
                w &= w - UInt64(1)
            end
        end
        diff = cm ⊻ rm
        iszero(diff) && continue
        col = packed_first_bit(diff)
        return iszero(cm & packed_bit(W, col)) ? -1 : 1
    end
    return 0
end

function packed_leaf_compare(
    p::PackedRefinementScratch{N,NTuple{N,UInt64},I},
    current::Vector{Int},
    reference::Vector{Int},
    n::Int,
)::Int where {N,I<:Unsigned}
    cur_pos = p.cur_pos
    ref_pos = p.ref_pos
    @inbounds for pos in 1:n
        cur_pos[current[pos]] = pos
        ref_pos[reference[pos]] = pos
    end
    out_rows = p.out_rows
    row_cur = p.row_cur
    row_ref = p.row_ref
    @inbounds for i in 1:n
        rc = out_rows[current[i]]
        rr = out_rows[reference[i]]
        for wi in 1:N
            row_cur[wi] = UInt64(0)
            row_ref[wi] = UInt64(0)
        end
        for wi in 0:(N - 1)
            w = rc[wi + 1]
            vbase = wi * 64 + 1
            while !iszero(w)
                c0 = cur_pos[trailing_zeros(w) + vbase] - 1
                w &= w - UInt64(1)
                row_cur[(c0 >> 6) + 1] |= UInt64(1) << (c0 & 63)
            end
        end
        for wi in 0:(N - 1)
            w = rr[wi + 1]
            vbase = wi * 64 + 1
            while !iszero(w)
                c0 = ref_pos[trailing_zeros(w) + vbase] - 1
                w &= w - UInt64(1)
                row_ref[(c0 >> 6) + 1] |= UInt64(1) << (c0 & 63)
            end
        end
        for wi in 1:N
            d = row_cur[wi] ⊻ row_ref[wi]
            if !iszero(d)
                return iszero(row_cur[wi] & (UInt64(1) << trailing_zeros(d))) ? -1 : 1
            end
        end
    end
    return 0
end

# --- Search engine hooks for `DirectedPackedRefine` ---

directed_node_codes(::DirectedPackedRefine)::Bool = true
@inline directed_supports_walks(::DirectedPackedRefine)::Bool = true

@inline function directed_walk_step!(
    refine::DirectedPackedRefine{N,W,I},
    workspace::DirectedCanonicalizationWorkspace,
    graph::G,
    child_depth::Int,
    target_start::Int,
)::Tuple{Int,Bool} where {N,W,I<:Unsigned,G}
    p = refine.p
    packed_refine!(
        workspace, p, graph.num_vertices, child_depth, target_start, false, false
    )
    return (p.code, packed_is_zero(p.non_singletons))
end

@inline function directed_probe_trace!(
    refine::DirectedPackedRefine{N,W,I},
    workspace::DirectedCanonicalizationWorkspace,
    graph::G,
    child_depth::Int,
    target_start::Int,
    abort_vs_best::Bool,
)::Nothing where {N,W,I<:Unsigned,G}
    packed_refine!(
        workspace,
        refine.p,
        graph.num_vertices,
        child_depth,
        target_start,
        false,
        true,
        abort_vs_best,
    )
    return nothing
end

@inline function directed_walk_cell_size(
    refine::DirectedPackedRefine{N,W,I}, target_start::Int
)::Int where {N,W,I<:Unsigned}
    p = refine.p
    packed_is_zero(packed_and(p.cell_starts, packed_bit(W, target_start))) && return 0
    return packed_popcount(@inbounds p.start_masks[target_start])
end

@inline function directed_walk_pick_member(
    refine::DirectedPackedRefine{N,W,I}, target_start::Int, k::Int
)::Int where {N,W,I<:Unsigned}
    m = @inbounds refine.p.start_masks[target_start]
    rem = k
    for wi in 0:(N - 1)
        w = packed_word(m, wi)
        c = count_ones(w)
        if rem <= c
            for _ in 1:(rem - 1)
                w &= w - UInt64(1)
            end
            return trailing_zeros(w) + wi * 64 + 1
        end
        rem -= c
    end
    return packed_first_bit(m)
end

@inline function directed_walk_is_automorphism(
    refine::DirectedPackedRefine{N,W,I},
    workspace::DirectedCanonicalizationWorkspace,
    ::G,
    n::Int,
    reference::Vector{Int},
)::Bool where {N,W,I<:Unsigned,G}
    return packed_is_automorphism(refine.p, workspace.inverse_mapping, reference, n)
end

@inline function (refine::DirectedPackedRefine{N,W,I})(
    workspace::DirectedCanonicalizationWorkspace, graph::G, depth::Int, singleton_color::Int
)::Nothing where {N,W,I<:Unsigned,G}
    packed_refine!(workspace, refine.p, graph.num_vertices, depth, singleton_color)
    return nothing
end

@inline function directed_target(
    refine::DirectedPackedRefine, ::DirectedCanonicalizationWorkspace, ::G, ::Int
)::Int where {G}
    return refine.p.target
end

@inline function directed_node_code(
    refine::DirectedPackedRefine, ::DirectedCanonicalizationWorkspace, ::G, ::Int
)::Int where {G}
    return refine.p.code
end

@inline function directed_leaf_inverse!(
    refine::DirectedPackedRefine,
    workspace::DirectedCanonicalizationWorkspace,
    n::Int,
    ::Int,
)::Nothing
    masks = refine.p.start_masks
    inv = workspace.inverse_mapping
    @inbounds for pos in 1:n
        inv[pos] = packed_first_bit(masks[pos])
    end
    return nothing
end

@inline function directed_prepare_child!(
    ::DirectedPackedRefine,
    ::DirectedCanonicalizationWorkspace,
    ::Int,
    ::Int,
    ::Int,
    ::Int,
    ::Int,
)::Nothing
    return nothing
end

@inline function directed_restore_parent!(
    refine::DirectedPackedRefine, ::DirectedCanonicalizationWorkspace, child_depth::Int
)::Nothing
    p = refine.p
    @inbounds begin
        mark = p.undo_mark[child_depth]
        top = p.undo_top
        while top > mark
            p.start_masks[Int(p.undo_start[top]) + 1] = p.undo_mask[top]
            top -= 1
        end
        p.undo_top = mark
        p.cell_starts = p.cell_starts_stack[child_depth]
        p.non_singletons = p.non_singletons_stack[child_depth]
        p.non_singleton_vertices = p.ns_verts_stack[child_depth]
        p.num_cells = p.cells_stack[child_depth]
        copyto!(p.vertex_start, 1, p.vertex_start_stack, (child_depth - 1) * p.cap + 1, p.n)
    end
    return nothing
end

function directed_target_members!(
    refine::DirectedPackedRefine{N,W,I},
    workspace::DirectedCanonicalizationWorkspace,
    ::G,
    depth::Int,
    target_start::Int,
)::Int where {N,W,I<:Unsigned,G}
    mask = @inbounds refine.p.start_masks[target_start]
    base = @inbounds workspace.target_offsets[depth]
    total = packed_popcount(mask)
    ensure_target_capacity!(workspace, base + total)
    count = 0
    @inbounds for wi in 0:(N - 1)
        w = packed_word(mask, wi)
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

function directed_leaf_hash(
    refine::DirectedPackedRefine{N,W,I},
    workspace::DirectedCanonicalizationWorkspace,
    graph::G,
)::UInt64 where {N,W,I<:Unsigned,G}
    p = refine.p
    n = graph.num_vertices
    inv = workspace.inverse_mapping
    pos = workspace.refined_colors
    @inbounds for c in 1:n
        pos[inv[c]] = c
    end
    h = UInt64(0xcbf29ce484222325)
    @inbounds for c in 1:n
        row = p.out_rows[inv[c]]
        s = UInt64(0)
        x = UInt64(0)
        for wi in 0:(N - 1)
            w = packed_word(row, wi)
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

@inline function directed_twins(
    refine::DirectedPackedRefine{N,W,I}, ::G, left::Int, right::Int
)::Bool where {N,W,I<:Unsigned,G}
    left == right && return true
    p = refine.p
    lb = packed_bit(W, left)
    rb = packed_bit(W, right)
    @inbounds begin
        out_l = p.out_rows[left]
        out_r = p.out_rows[right]
        packed_is_zero(packed_and(out_l, lb)) == packed_is_zero(packed_and(out_r, rb)) ||
            return false
        packed_is_zero(packed_and(out_l, rb)) == packed_is_zero(packed_and(out_r, lb)) ||
            return false
        mask = packed_not(packed_or(lb, rb))
        packed_and(out_l, mask) == packed_and(out_r, mask) || return false
        if !p.symmetric
            in_l = p.in_rows[left]
            in_r = p.in_rows[right]
            packed_and(in_l, mask) == packed_and(in_r, mask) || return false
        end
    end
    return true
end

function directed_leaf_compare(
    refine::DirectedPackedRefine,
    workspace::DirectedCanonicalizationWorkspace,
    graph::G,
    ::Int,
    reference::Vector{Int},
)::Int where {G}
    p = refine.p
    n = graph.num_vertices
    current = workspace.inverse_mapping
    packed_is_automorphism(p, current, reference, n) && return 0
    return packed_leaf_compare(p, current, reference, n)
end

# --- Exact O(n + m) true/false twin module quotienting for simple uniform graphs ---

# Reusable per-recursion-level snapshot for lifting twin-quotient automorphism groups
# without allocating on warmed calls.
struct TwinLevel
    class_offsets::Vector{Int}
    class_members::Vector{Int}
    class_size::Vector{Int}
    q_gen_offsets::Vector{Int}
    q_gen_domain::Vector{Int32}
    q_gen_images::Vector{Int32}
    q_orbits::Vector{Int}
    q_factors::Vector{Int}
end

function TwinLevel()
    return TwinLevel(Int[], Int[], Int[], Int[1], Int32[], Int32[], Int[], Int[])
end

mutable struct TwinScratch
    has_loop::Vector{UInt8}
    out_xor::Vector{UInt64}
    in_xor::Vector{UInt64}
    vhash::Vector{UInt64}
    ht_head::Vector{Int}
    ht_next::Vector{Int}
    # Full adjacency lists (built lazily only when a twin hash collision occurs).
    adj_out_offsets::Vector{Int}
    adj_out_targets::Vector{Int}
    adj_in_offsets::Vector{Int}
    adj_in_targets::Vector{Int}
    adj_cursor::Vector{Int}
    stamp::Vector{Int}
    stamp_val::Int
    # Twin class partition.
    v_class::Vector{Int}
    class_rep::Vector{Int}
    class_size::Vector{Int}
    class_type::Vector{UInt8} # 0 = singleton, 1 = false twin, 2 = true twin
    class_color::Vector{Int}
    class_loop::Vector{UInt8}
    class_offsets::Vector{Int}
    class_members::Vector{Int}
    class_order::Vector{Int}
    # Quotient graph storage (reused across calls for zero warmed allocations).
    q_colors::Vector{Int}
    q_offsets::Vector{Int}
    q_targets::Vector{Int}
    q_edge_colors::Vector{Int}
    q_mults::Vector{Int}
    # Output buffers for lifted canonicalization and zero-alloc automorphism lifting.
    perm::Vector{Int}
    rank::Vector{Int}
    factors::Vector{Int}
    orbit_min::Vector{Int}
    levels::Vector{TwinLevel}
end

@inline function ensure_twin_level!(tw::TwinScratch, depth::Int)::TwinLevel
    while length(tw.levels) < depth
        push!(tw.levels, TwinLevel())
    end
    return @inbounds tw.levels[depth]
end

# Exact isomorphism-invariant pre-filter (zero warmed allocations): returns true iff the
# simple graph has at most 4 distinct vertex degrees (out-degrees for directed graphs).
# Twin-rich graphs (wreaths, complete multipartite graphs, Miyazaki gadgets) have 1..3
# distinct degrees, whereas random sparse graphs have many distinct degrees and skip twin
# hashing and quotient construction completely.
function has_low_degree_diversity!(
    tw::TwinScratch, g::ColoredMultigraph{D}, n::Int
)::Bool where {D}
    offsets = g.offsets
    deg = tw.class_size
    if !D
        length(deg) < n && resize!(deg, n)
        @inbounds for v in 1:n
            deg[v] = 0
        end
        targets = g.targets
        @inbounds for u in 1:n
            lo = offsets[u]
            hi = offsets[u + 1] - 1
            deg[u] += hi - lo + 1
            for idx in lo:hi
                v = targets[idx]
                v != u && (deg[v] += 1)
            end
        end
    end
    d1 = -1
    d2 = -1
    d3 = -1
    d4 = -1
    @inbounds for v in 1:n
        d = D ? (offsets[v + 1] - offsets[v]) : deg[v]
        if d == d1 || d == d2 || d == d3 || d == d4
            continue
        elseif d1 == -1
            d1 = d
        elseif d2 == -1
            d2 = d
        elseif d3 == -1
            d3 = d
        elseif d4 == -1
            d4 = d
        else
            return false
        end
    end
    return true
end

function TwinScratch()
    return TwinScratch(
        UInt8[],
        UInt64[],
        UInt64[],
        UInt64[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        0,
        Int[],
        Int[],
        Int[],
        UInt8[],
        Int[],
        UInt8[],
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
        TwinLevel[],
    )
end

struct TwinClassLess
    color::Vector{Int}
    size::Vector{Int}
    kind::Vector{UInt8}
    loop::Vector{UInt8}
end

@inline function (lt::TwinClassLess)(a::Int, b::Int)::Bool
    @inbounds begin
        ca, cb = lt.color[a], lt.color[b]
        ca != cb && return ca < cb
        sa, sb = lt.size[a], lt.size[b]
        sa != sb && return sa < sb
        ka, kb = lt.kind[a], lt.kind[b]
        ka != kb && return ka < kb
        return lt.loop[a] < lt.loop[b]
    end
end

@inline function twin_signature_hash(
    colors::Vector{Int},
    has_loop::Vector{UInt8},
    out_xor::Vector{UInt64},
    in_xor::Vector{UInt64},
    vhash::Vector{UInt64},
    u::Int,
    directed::Bool,
    ::Val{IS_TRUE},
)::UInt64 where {IS_TRUE}
    @inbounds begin
        ku = IS_TRUE ? vhash[u] : UInt64(0)
        h = splitmix64(
            (out_xor[u] ⊻ ku) ⊻ (reinterpret(UInt64, colors[u]) * 0x9e3779b97f4a7c15) ⊻
            (UInt64(has_loop[u]) << 63),
        )
        if directed
            h ⊻= splitmix64((in_xor[u] ⊻ ku) ⊻ 0xbf58476d1ce4e5b9)
        end
        return h
    end
end

function twin_build_full_adjacency!(
    tw::TwinScratch, offsets::Vector{Int}, targets::Vector{Int}, n::Int, directed::Bool
)::Nothing
    out_off = tw.adj_out_offsets
    cursor = tw.adj_cursor
    resize!(out_off, n + 1)
    resize!(cursor, n)
    fill!(view(out_off, 1:(n + 1)), 0)
    if !directed
        @inbounds for u in 1:n
            for idx in offsets[u]:(offsets[u + 1] - 1)
                v = targets[idx]
                u == v && continue
                out_off[u + 1] += 1
                out_off[v + 1] += 1
            end
        end
        total = 0
        @inbounds for u in 1:n
            c = out_off[u + 1]
            out_off[u] = total + 1
            cursor[u] = total + 1
            total += c
        end
        @inbounds out_off[n + 1] = total + 1
        out_t = tw.adj_out_targets
        resize!(out_t, total)
        @inbounds for u in 1:n
            for idx in offsets[u]:(offsets[u + 1] - 1)
                v = targets[idx]
                u == v && continue
                pu = cursor[u]
                out_t[pu] = v
                cursor[u] = pu + 1
                pv = cursor[v]
                out_t[pv] = u
                cursor[v] = pv + 1
            end
        end
    else
        in_off = tw.adj_in_offsets
        resize!(in_off, n + 1)
        fill!(view(in_off, 1:(n + 1)), 0)
        @inbounds for u in 1:n
            for idx in offsets[u]:(offsets[u + 1] - 1)
                v = targets[idx]
                u == v && continue
                out_off[u + 1] += 1
                in_off[v + 1] += 1
            end
        end
        total = 0
        @inbounds for u in 1:n
            c = out_off[u + 1]
            out_off[u] = total + 1
            cursor[u] = total + 1
            total += c
        end
        @inbounds out_off[n + 1] = total + 1
        out_t = tw.adj_out_targets
        resize!(out_t, total)
        @inbounds for u in 1:n
            for idx in offsets[u]:(offsets[u + 1] - 1)
                v = targets[idx]
                u == v && continue
                pu = cursor[u]
                out_t[pu] = v
                cursor[u] = pu + 1
            end
        end
        total_in = 0
        @inbounds for u in 1:n
            c = in_off[u + 1]
            in_off[u] = total_in + 1
            cursor[u] = total_in + 1
            total_in += c
        end
        @inbounds in_off[n + 1] = total_in + 1
        in_t = tw.adj_in_targets
        resize!(in_t, total_in)
        @inbounds for u in 1:n
            for idx in offsets[u]:(offsets[u + 1] - 1)
                v = targets[idx]
                u == v && continue
                pv = cursor[v]
                in_t[pv] = u
                cursor[v] = pv + 1
            end
        end
    end
    return nothing
end

@inline function twin_next_stamp_block!(tw::TwinScratch, n::Int, count::Int)::Int
    s = tw.stamp_val + 1
    if s <= 0 || s > typemax(Int) - count - 8
        fill!(tw.stamp, 0)
        s = 1
    end
    tw.stamp_val = s + count - 1
    return s
end

@inline function twin_next_stamp!(tw::TwinScratch, n::Int)::Int
    return twin_next_stamp_block!(tw, n, 1)
end

@inline function twin_verify_adjacency_list(
    adj_off::Vector{Int},
    adj_t::Vector{Int},
    stamp::Vector{Int},
    u::Int,
    v::Int,
    deg_u::Int,
    s_match::Int,
    s_both::Int,
    directed::Bool,
    ::Val{IS_TRUE},
)::Bool where {IS_TRUE}
    @inbounds begin
        lo = adj_off[v]
        hi = adj_off[v + 1] - 1
        (hi - lo + 1) == deg_u || return false
        if IS_TRUE
            saw_u = false
            for idx in lo:hi
                x = adj_t[idx]
                if x == u
                    saw_u = true
                else
                    sx = stamp[x]
                    if directed
                        (sx == s_match || sx == s_both) || return false
                    else
                        sx == s_match || return false
                    end
                end
            end
            return saw_u
        else
            for idx in lo:hi
                sx = stamp[adj_t[idx]]
                if directed
                    (sx == s_match || sx == s_both) || return false
                else
                    sx == s_match || return false
                end
            end
            return true
        end
    end
end

@noinline function verify_twin(
    tw::TwinScratch,
    u::Int,
    v::Int,
    deg_u_out::Int,
    deg_u_in::Int,
    s_out::Int,
    s_in::Int,
    s_both::Int,
    directed::Bool,
    ::Val{IS_TRUE},
)::Bool where {IS_TRUE}
    stamp = tw.stamp
    @inbounds sv = stamp[v]
    if IS_TRUE
        (directed ? sv == s_both : sv == s_out) || return false
    else
        if directed
            (sv == s_out || sv == s_in || sv == s_both) && return false
        else
            sv == s_out && return false
        end
    end
    twin_verify_adjacency_list(
        tw.adj_out_offsets,
        tw.adj_out_targets,
        stamp,
        u,
        v,
        deg_u_out,
        s_out,
        s_both,
        directed,
        Val(IS_TRUE),
    ) || return false
    if directed
        twin_verify_adjacency_list(
            tw.adj_in_offsets,
            tw.adj_in_targets,
            stamp,
            u,
            v,
            deg_u_in,
            s_in,
            s_both,
            true,
            Val(IS_TRUE),
        ) || return false
    end
    return true
end

function detect_twins_pass!(
    tw::TwinScratch,
    colors::Vector{Int},
    offsets::Vector{Int},
    targets::Vector{Int},
    n::Int,
    directed::Bool,
    ht_size::Int,
    ht_mask::UInt64,
    adj_built::Bool,
    q::Int,
    ::Val{IS_TRUE},
)::Tuple{Bool,Int} where {IS_TRUE}
    has_loop = tw.has_loop
    out_xor = tw.out_xor
    in_xor = tw.in_xor
    vhash = tw.vhash
    ht_head = tw.ht_head
    ht_next = tw.ht_next
    v_class = tw.v_class
    fill!(view(ht_head, 1:ht_size), 0)

    has_cand = false
    @inbounds for u in 1:n
        (IS_TRUE && adj_built && !iszero(v_class[u])) && continue
        h = twin_signature_hash(
            colors, has_loop, out_xor, in_xor, vhash, u, directed, Val(IS_TRUE)
        )
        slot = Int(h & ht_mask) + 1
        head = ht_head[slot]
        if !iszero(head) && !has_cand
            cu = colors[u]
            lu = has_loop[u]
            ku = IS_TRUE ? vhash[u] : UInt64(0)
            oxu = out_xor[u] ⊻ ku
            ixu = directed ? (in_xor[u] ⊻ ku) : UInt64(0)
            w = head
            while !iszero(w)
                kw = IS_TRUE ? vhash[w] : UInt64(0)
                if colors[w] == cu &&
                    has_loop[w] == lu &&
                    (out_xor[w] ⊻ kw) == oxu &&
                    (!directed || (in_xor[w] ⊻ kw) == ixu)
                    has_cand = true
                    break
                end
                w = ht_next[w]
            end
        end
        ht_next[u] = head
        ht_head[slot] = u
    end

    has_cand || return (adj_built, q)

    if !adj_built
        twin_build_full_adjacency!(tw, offsets, targets, n, directed)
        adj_built = true
        resize!(v_class, n)
        fill!(view(v_class, 1:n), 0)
        if length(tw.stamp) < n
            resize!(tw.stamp, n)
            fill!(tw.stamp, 0)
            tw.stamp_val = 0
        end
        empty!(tw.class_rep)
        empty!(tw.class_type)
    end
    out_off = tw.adj_out_offsets
    out_t = tw.adj_out_targets
    in_off = tw.adj_in_offsets
    in_t = tw.adj_in_targets
    stamp = tw.stamp
    class_tag = IS_TRUE ? UInt8(2) : UInt8(1)

    @inbounds for slot in 1:ht_size
        u = ht_head[slot]
        iszero(u) && continue
        iszero(ht_next[u]) && continue
        while !iszero(u)
            if iszero(v_class[u])
                cu = colors[u]
                lu = has_loop[u]
                ku = IS_TRUE ? vhash[u] : UInt64(0)
                oxu = out_xor[u] ⊻ ku
                ixu = directed ? (in_xor[u] ⊻ ku) : UInt64(0)
                w = ht_next[u]
                any_match = false
                while !iszero(w)
                    kw = IS_TRUE ? vhash[w] : UInt64(0)
                    if iszero(v_class[w]) &&
                        colors[w] == cu &&
                        has_loop[w] == lu &&
                        (out_xor[w] ⊻ kw) == oxu &&
                        (!directed || (in_xor[w] ⊻ kw) == ixu)
                        any_match = true
                        break
                    end
                    w = ht_next[w]
                end
                if any_match
                    s_out = twin_next_stamp_block!(tw, n, directed ? 3 : 1)
                    lo = out_off[u]
                    hi = out_off[u + 1] - 1
                    deg_u_out = hi - lo + 1
                    for idx in lo:hi
                        stamp[out_t[idx]] = s_out
                    end
                    s_in = 0
                    s_both = 0
                    deg_u_in = 0
                    if directed
                        s_in = s_out + 1
                        s_both = s_out + 2
                        ilo = in_off[u]
                        ihi = in_off[u + 1] - 1
                        deg_u_in = ihi - ilo + 1
                        for idx in ilo:ihi
                            x = in_t[idx]
                            stamp[x] = stamp[x] == s_out ? s_both : s_in
                        end
                    end
                    cid = 0
                    while !iszero(w)
                        kw = IS_TRUE ? vhash[w] : UInt64(0)
                        if iszero(v_class[w]) &&
                            colors[w] == cu &&
                            has_loop[w] == lu &&
                            (out_xor[w] ⊻ kw) == oxu &&
                            (!directed || (in_xor[w] ⊻ kw) == ixu) &&
                            verify_twin(
                                tw,
                                u,
                                w,
                                deg_u_out,
                                deg_u_in,
                                s_out,
                                s_in,
                                s_both,
                                directed,
                                Val(IS_TRUE),
                            )
                            if iszero(cid)
                                q += 1
                                cid = q
                                v_class[u] = cid
                                push!(tw.class_rep, u)
                                push!(tw.class_type, class_tag)
                            end
                            v_class[w] = cid
                        end
                        w = ht_next[w]
                    end
                end
            end
            u = ht_next[u]
        end
    end
    return (adj_built, q)
end

# Detects exact true/false twin equivalence classes in O(n + m).
# Returns `q` (`1 <= q <= n`). When `q == n`, no non-trivial twin classes exist.
@inline function detect_twins!(
    tw::TwinScratch, g::ColoredMultigraph{D}, n::Int
)::Int where {D}
    return detect_twins!(tw, g.colors, g.offsets, g.targets, n, D)
end

@noinline function detect_twins!(
    tw::TwinScratch,
    colors::Vector{Int},
    offsets::Vector{Int},
    targets::Vector{Int},
    n::Int,
    directed::Bool,
)::Int
    has_loop = tw.has_loop
    out_xor = tw.out_xor
    in_xor = tw.in_xor
    vhash = tw.vhash
    resize!(has_loop, n)
    resize!(out_xor, n)
    resize!(vhash, n)
    fill!(view(has_loop, 1:n), UInt8(0))
    fill!(view(out_xor, 1:n), UInt64(0))
    if directed
        resize!(in_xor, n)
        fill!(view(in_xor, 1:n), UInt64(0))
    end
    @inbounds for u in 1:n
        vhash[u] = splitmix64(UInt64(u))
    end

    if !directed
        @inbounds for u in 1:n
            ku = vhash[u]
            lo = offsets[u]
            hi = offsets[u + 1] - 1
            xu = out_xor[u]
            for idx in lo:hi
                v = targets[idx]
                if u == v
                    has_loop[u] = UInt8(1)
                else
                    xu ⊻= vhash[v]
                    out_xor[v] ⊻= ku
                end
            end
            out_xor[u] = xu
        end
    else
        @inbounds for u in 1:n
            ku = vhash[u]
            lo = offsets[u]
            hi = offsets[u + 1] - 1
            xu = UInt64(0)
            for idx in lo:hi
                v = targets[idx]
                if u == v
                    has_loop[u] = UInt8(1)
                else
                    xu ⊻= vhash[v]
                    in_xor[v] ⊻= ku
                end
            end
            out_xor[u] = xu
        end
    end

    ht_size = 1 << (64 - leading_zeros(max(2 * n - 1, 1)))
    ht_mask = UInt64(ht_size - 1)
    resize!(tw.ht_head, ht_size)
    resize!(tw.ht_next, n)

    adj_built, q = detect_twins_pass!(
        tw, colors, offsets, targets, n, directed, ht_size, ht_mask, false, 0, Val(false)
    )
    adj_built, q = detect_twins_pass!(
        tw, colors, offsets, targets, n, directed, ht_size, ht_mask, adj_built, q, Val(true)
    )

    iszero(q) && return n
    v_class = tw.v_class

    @inbounds for u in 1:n
        if iszero(v_class[u])
            q += 1
            v_class[u] = q
            push!(tw.class_rep, u)
            push!(tw.class_type, UInt8(0))
        end
    end

    # Group original vertices into contiguous class ranges.
    csize = tw.class_size
    coff = tw.class_offsets
    cmem = tw.class_members
    ccol = tw.class_color
    cloop = tw.class_loop
    resize!(csize, q)
    resize!(coff, q + 1)
    resize!(cmem, n)
    resize!(ccol, q)
    resize!(cloop, q)
    fill!(view(csize, 1:q), 0)
    @inbounds for u in 1:n
        csize[v_class[u]] += 1
    end
    pos = 1
    @inbounds for c in 1:q
        coff[c] = pos
        u = tw.class_rep[c]
        ccol[c] = colors[u]
        cloop[c] = has_loop[u]
        pos += csize[c]
    end
    @inbounds coff[q + 1] = pos
    cursor = tw.adj_cursor
    resize!(cursor, q)
    @inbounds for c in 1:q
        cursor[c] = coff[c]
    end
    @inbounds for u in 1:n
        c = v_class[u]
        p = cursor[c]
        cmem[p] = u
        cursor[c] = p + 1
    end
    return q
end

function build_twin_quotient!(
    tw::TwinScratch, ::Val{D}, q::Int
)::ColoredMultigraph{D} where {D}
    order = tw.class_order
    resize!(order, q)
    @inbounds for c in 1:q
        order[c] = c
    end
    lt = TwinClassLess(tw.class_color, tw.class_size, tw.class_type, tw.class_loop)
    heapsort_range!(order, 1, q, lt)

    q_colors = tw.q_colors
    resize!(q_colors, q)
    rank = 1
    @inbounds begin
        prev = order[1]
        q_colors[prev] = 1
        for i in 2:q
            cur = order[i]
            if lt(prev, cur)
                rank += 1
            end
            q_colors[cur] = rank
            prev = cur
        end
    end

    q_offsets = tw.q_offsets
    q_targets = tw.q_targets
    resize!(q_offsets, q + 1)
    empty!(q_targets)

    v_class = tw.v_class
    out_off = tw.adj_out_offsets
    out_t = tw.adj_out_targets
    stamp = tw.stamp
    @inbounds for c in 1:q
        q_offsets[c] = length(q_targets) + 1
        u = tw.class_rep[c]
        s = twin_next_stamp!(tw, q)
        stamp[c] = s
        row_start = length(q_targets) + 1
        for idx in out_off[u]:(out_off[u + 1] - 1)
            c2 = v_class[out_t[idx]]
            (!D && c2 < c) && continue
            stamp[c2] == s && continue
            stamp[c2] = s
            push!(q_targets, c2)
        end
        row_end = length(q_targets)
        row_end > row_start && heapsort_range!(q_targets, row_start, row_end)
    end
    q_m = length(q_targets)
    @inbounds q_offsets[q + 1] = q_m + 1
    resize!(tw.q_edge_colors, q_m)
    resize!(tw.q_mults, q_m)
    fill!(view(tw.q_edge_colors, 1:q_m), 1)
    fill!(view(tw.q_mults, 1:q_m), 1)
    return ColoredMultigraph{D}(
        q_colors, q_offsets, q_targets, tw.q_edge_colors, tw.q_mults, q_m
    )
end

# --- Packed-row twin detection and twin-quotient automorphism lifting ---

@inline packed_row_hash(x::UInt64)::UInt64 = splitmix64(x)
@inline packed_row_hash(x::UInt128)::UInt64 =
    splitmix64((x % UInt64) ⊻ splitmix64((x >> 64) % UInt64))
@inline packed_row_hash_recursive(w::UInt64)::UInt64 = splitmix64(w)
@inline function packed_row_hash_recursive(
    w::UInt64, rest::Vararg{UInt64,M}
)::UInt64 where {M}
    return splitmix64(w ⊻ packed_row_hash_recursive(rest...))
end
@inline packed_row_hash(x::NTuple{N,UInt64}) where {N} = packed_row_hash_recursive(x...)

@inline function packed_has_twins_pass!(
    tw::TwinScratch,
    p::PackedRefinementScratch{N,W,I},
    colors::Vector{Int},
    n::Int,
    ht_size::Int,
    ht_mask::UInt64,
    ::Val{DIR},
    ::Val{IS_TRUE},
)::Bool where {N,W,I<:Unsigned,DIR,IS_TRUE}
    out_rows = p.out_rows
    in_rows = p.in_rows
    ht_head = tw.ht_head
    ht_next = tw.ht_next
    @inbounds for s in 1:ht_size
        ht_head[s] = 0
    end
    @inbounds for u in 1:n
        bit_u = packed_bit0(W, u - 1)
        ru = out_rows[u]
        lu = !packed_is_zero(packed_and(ru, bit_u))
        ou = IS_TRUE ? packed_or(ru, bit_u) : packed_andnot(ru, bit_u)
        iu = if DIR
            (IS_TRUE ? packed_or(in_rows[u], bit_u) : packed_andnot(in_rows[u], bit_u))
        else
            packed_zero(W)
        end
        cu = colors[u]
        h = splitmix64(
            packed_row_hash(ou) ⊻ (reinterpret(UInt64, cu) * 0x9e3779b97f4a7c15) ⊻
            (lu ? (UInt64(1) << 63) : UInt64(0)),
        )
        DIR && (h ⊻= splitmix64(packed_row_hash(iu) ⊻ 0xbf58476d1ce4e5b9))
        slot = Int(h & ht_mask) + 1
        w = ht_head[slot]
        while !iszero(w)
            if colors[w] == cu
                bit_w = packed_bit0(W, w - 1)
                rw = out_rows[w]
                if (!packed_is_zero(packed_and(rw, bit_w))) == lu &&
                    (IS_TRUE ? packed_or(rw, bit_w) : packed_andnot(rw, bit_w)) == ou &&
                    (!DIR || (
                        if IS_TRUE
                            packed_or(in_rows[w], bit_w)
                        else
                            packed_andnot(in_rows[w], bit_w)
                        end
                    ) == iu)
                    return true
                end
            end
            w = ht_next[w]
        end
        ht_next[u] = ht_head[slot]
        ht_head[slot] = u
    end
    return false
end

# Exact O(n * W) twin existence check directly on loaded packed rows (zero warmed allocations).
# Returns `true` iff `p` has at least one pair of true or false twins matching vertex colors
# and self-loop bits; returns `false` iff the graph is strictly twin-free.
function packed_has_twins!(
    tw::TwinScratch,
    p::PackedRefinementScratch{N,W,I},
    colors::Vector{Int},
    n::Int,
    directed::Bool,
)::Bool where {N,W,I<:Unsigned}
    ht_size = 1 << (64 - leading_zeros(max(2 * n - 1, 1)))
    ht_mask = UInt64(ht_size - 1)
    length(tw.ht_head) < ht_size && resize!(tw.ht_head, ht_size)
    length(tw.ht_next) < n && resize!(tw.ht_next, n)
    if directed
        return packed_has_twins_pass!(
            tw, p, colors, n, ht_size, ht_mask, Val(true), Val(false)
        ) || packed_has_twins_pass!(
            tw, p, colors, n, ht_size, ht_mask, Val(true), Val(true)
        )
    end
    return packed_has_twins_pass!(
        tw, p, colors, n, ht_size, ht_mask, Val(false), Val(false)
    ) || packed_has_twins_pass!(tw, p, colors, n, ht_size, ht_mask, Val(false), Val(true))
end

function twin_save_partition!(level::TwinLevel, tw::TwinScratch, n::Int, q::Int)::Nothing
    resize!(level.class_offsets, q + 1)
    copyto!(level.class_offsets, 1, tw.class_offsets, 1, q + 1)
    resize!(level.class_members, n)
    copyto!(level.class_members, 1, tw.class_members, 1, n)
    resize!(level.class_size, q)
    copyto!(level.class_size, 1, tw.class_size, 1, q)
    return nothing
end

# Lifts the quotient AutomorphismGroup currently in `aut` (on `1:q`) back to `1:n` using
# the saved partition in `level`, writing the lifted CSR generators, orbits, and factors
# directly into `aut` without allocating on warmed calls.
function twin_lift_automorphisms!(
    aut::AutomorphismScratch,
    tw::TwinScratch,
    n::Int,
    q::Int,
    level::TwinLevel,
    Gq_order::Int,
)::Int
    # Snapshot quotient CSR buffers into `level`.
    ngo = length(aut.gen_offsets)
    ngd = length(aut.gen_domain)
    resize!(level.q_gen_offsets, ngo)
    copyto!(level.q_gen_offsets, 1, aut.gen_offsets, 1, ngo)
    resize!(level.q_gen_domain, ngd)
    ngd > 0 && copyto!(level.q_gen_domain, 1, aut.gen_domain, 1, ngd)
    resize!(level.q_gen_images, ngd)
    ngd > 0 && copyto!(level.q_gen_images, 1, aut.gen_images, 1, ngd)
    resize!(level.q_orbits, q)
    copyto!(level.q_orbits, 1, aut.orbits, 1, q)
    nqf = length(aut.factors)
    resize!(level.q_factors, nqf)
    nqf > 0 && copyto!(level.q_factors, 1, aut.factors, 1, nqf)

    automorphism_reset!(aut, n)
    coff = level.class_offsets
    cmem = level.class_members
    csize = level.class_size
    q_off = level.q_gen_offsets
    q_dom = level.q_gen_domain
    q_img = level.q_gen_images
    q_orbits = level.q_orbits
    ng = ngo - 1

    # Lift quotient generators block-wise over moved classes only.
    @inbounds for k in 1:ng
        lo = q_off[k]
        hi = q_off[k + 1] - 1
        total_s = 0
        for j in lo:hi
            total_s += csize[Int(q_dom[j])]
        end
        if length(aut.tmp_dom) < total_s
            resize!(aut.tmp_dom, total_s)
            resize!(aut.tmp_img, total_s)
        end
        pos = 0
        for j in lo:hi
            c = Int(q_dom[j])
            c2 = Int(q_img[j])
            o1 = coff[c]
            o2 = coff[c2]
            sz = csize[c]
            for r in 0:(sz - 1)
                pos += 1
                aut.tmp_dom[pos] = Int32(cmem[o1 + r])
                aut.tmp_img[pos] = Int32(cmem[o2 + r])
            end
        end
        automorphism_push_unsorted_generator!(aut, total_s)
    end

    # Emit internal S_k generators (support 2 and sz) for one representative class per orbit.
    @inbounds for c in 1:q
        q_orbits[c] == c || continue
        sz = csize[c]
        sz >= 2 || continue
        o = coff[c]
        automorphism_push_transposition!(aut, cmem[o], cmem[o + 1])
        if sz >= 3
            if length(aut.tmp_dom) < sz
                resize!(aut.tmp_dom, sz)
                resize!(aut.tmp_img, sz)
            end
            for r in 0:(sz - 2)
                aut.tmp_dom[r + 1] = Int32(cmem[o + r])
                aut.tmp_img[r + 1] = Int32(cmem[o + r + 1])
            end
            aut.tmp_dom[sz] = Int32(cmem[o + sz - 1])
            aut.tmp_img[sz] = Int32(cmem[o])
            automorphism_push_unsorted_generator!(aut, sz)
        end
    end

    # Compute exact orbits directly from Gq-orbits and class memberships in O(n).
    orbit_min = tw.orbit_min
    resize!(orbit_min, q)
    @inbounds for c in 1:q
        orbit_min[c] = typemax(Int)
    end
    @inbounds for c in 1:q
        rc = q_orbits[c]
        mv = orbit_min[rc]
        for idx in coff[c]:(coff[c + 1] - 1)
            v = cmem[idx]
            v < mv && (mv = v)
        end
        orbit_min[rc] = mv
    end
    orbs = aut.orbits
    @inbounds for c in 1:q
        mv = orbit_min[q_orbits[c]]
        for idx in coff[c]:(coff[c + 1] - 1)
            orbs[cmem[idx]] = mv
        end
    end

    order = Gq_order
    if iszero(order)
        @inbounds for f in level.q_factors
            f > 1 && push!(aut.factors, f)
        end
    elseif order > 1
        push!(aut.factors, order)
    end
    @inbounds for c in 1:q
        sz = csize[c]
        sz >= 2 || continue
        for k in 2:sz
            push!(aut.factors, k)
            if !iszero(order)
                order, overflowed = Base.mul_with_overflow(order, k)
                overflowed && (order = 0)
            end
        end
    end
    iszero(order) || empty!(aut.factors)
    return order
end

function twin_fill_symmetric_group!(aut::AutomorphismScratch, n::Int)::Int
    automorphism_reset!(aut, n)
    automorphism_push_transposition!(aut, 1, 2)
    if n >= 3
        if length(aut.tmp_dom) < n
            resize!(aut.tmp_dom, n)
            resize!(aut.tmp_img, n)
        end
        @inbounds for v in 1:(n - 1)
            aut.tmp_dom[v] = Int32(v)
            aut.tmp_img[v] = Int32(v + 1)
        end
        @inbounds aut.tmp_dom[n] = Int32(n)
        @inbounds aut.tmp_img[n] = Int32(1)
        automorphism_push_sorted_generator!(aut, n)
    end
    @inbounds for v in 1:n
        aut.orbits[v] = 1
    end
    order = 1
    for k in 2:n
        push!(aut.factors, k)
        if !iszero(order)
            order, overflowed = Base.mul_with_overflow(order, k)
            overflowed && (order = 0)
        end
    end
    iszero(order) || empty!(aut.factors)
    return order
end

"""
    automorphism_group!(ws, g)

Compute the automorphism group of `g` using the reusable workspace `ws` and return an
[`AutomorphismGroup`](@ref) viewing `ws`.

The result equals that of [`automorphism_group`](@ref) and is valid until the next call on
`ws`; `copy` detaches it. After warmup, repeated calls allocate zero bytes across connected,
structural, twin-rich, disconnected, directed, multi-edge-color and large graphs.

See also [`CanonicalizationWorkspace`](@ref), [`automorphism_group`](@ref),
[`canonicalize_with_group!`](@ref).
"""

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

@inline function _ensure_twin_level!(tw::TwinScratch, depth::Int)::TwinLevel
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
function _has_low_degree_diversity!(
    tw::TwinScratch, g::ColoredMultigraph{D}, n::Int
)::Bool where {D}
    offsets = g.offsets
    d1 = -1
    d2 = -1
    d3 = -1
    d4 = -1
    if D
        @inbounds for v in 1:n
            d = offsets[v + 1] - offsets[v]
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
    deg = tw.class_size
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
    @inbounds for v in 1:n
        d = deg[v]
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

struct _TwinClassLess
    color::Vector{Int}
    size::Vector{Int}
    kind::Vector{UInt8}
    loop::Vector{UInt8}
end

@inline function (lt::_TwinClassLess)(a::Int, b::Int)::Bool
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

@inline function _twin_false_hash(
    colors::Vector{Int},
    has_loop::Vector{UInt8},
    out_xor::Vector{UInt64},
    in_xor::Vector{UInt64},
    u::Int,
    directed::Bool,
)::UInt64
    @inbounds begin
        h = _splitmix64(
            out_xor[u] ⊻ (reinterpret(UInt64, colors[u]) * 0x9e3779b97f4a7c15) ⊻
            (UInt64(has_loop[u]) << 63),
        )
        if directed
            h ⊻= _splitmix64(in_xor[u] ⊻ 0xbf58476d1ce4e5b9)
        end
        return h
    end
end

@inline function _twin_true_hash(
    colors::Vector{Int},
    has_loop::Vector{UInt8},
    out_xor::Vector{UInt64},
    in_xor::Vector{UInt64},
    vhash::Vector{UInt64},
    u::Int,
    directed::Bool,
)::UInt64
    @inbounds begin
        ku = vhash[u]
        h = _splitmix64(
            (out_xor[u] ⊻ ku) ⊻ (reinterpret(UInt64, colors[u]) * 0x9e3779b97f4a7c15) ⊻
            (UInt64(has_loop[u]) << 63),
        )
        if directed
            h ⊻= _splitmix64((in_xor[u] ⊻ ku) ⊻ 0xbf58476d1ce4e5b9)
        end
        return h
    end
end

function _twin_build_full_adj!(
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

@inline function _twin_next_stamp_block!(tw::TwinScratch, n::Int, count::Int)::Int
    s = tw.stamp_val + 1
    if s <= 0 || s > typemax(Int) - count - 8
        fill!(tw.stamp, 0)
        s = 1
    end
    tw.stamp_val = s + count - 1
    return s
end

@inline function _twin_next_stamp!(tw::TwinScratch, n::Int)::Int
    return _twin_next_stamp_block!(tw, n, 1)
end

@noinline function _verify_false_twin(
    tw::TwinScratch,
    u::Int,
    v::Int,
    deg_u_out::Int,
    deg_u_in::Int,
    s_out::Int,
    s_in::Int,
    s_both::Int,
    directed::Bool,
)::Bool
    out_off = tw.adj_out_offsets
    out_t = tw.adj_out_targets
    stamp = tw.stamp
    @inbounds begin
        lo = out_off[v]
        hi = out_off[v + 1] - 1
        (hi - lo + 1) == deg_u_out || return false
        sv = stamp[v]
        if directed
            (sv == s_out || sv == s_both) && return false
            for idx in lo:hi
                sx = stamp[out_t[idx]]
                (sx == s_out || sx == s_both) || return false
            end
            in_off = tw.adj_in_offsets
            in_t = tw.adj_in_targets
            ilo = in_off[v]
            ihi = in_off[v + 1] - 1
            (ihi - ilo + 1) == deg_u_in || return false
            (sv == s_in || sv == s_both) && return false
            for idx in ilo:ihi
                sx = stamp[in_t[idx]]
                (sx == s_in || sx == s_both) || return false
            end
        else
            sv == s_out && return false
            for idx in lo:hi
                stamp[out_t[idx]] == s_out || return false
            end
        end
    end
    return true
end

@noinline function _verify_true_twin(
    tw::TwinScratch,
    u::Int,
    v::Int,
    deg_u_out::Int,
    deg_u_in::Int,
    s_out::Int,
    s_in::Int,
    s_both::Int,
    directed::Bool,
)::Bool
    out_off = tw.adj_out_offsets
    out_t = tw.adj_out_targets
    stamp = tw.stamp
    @inbounds begin
        lo = out_off[v]
        hi = out_off[v + 1] - 1
        (hi - lo + 1) == deg_u_out || return false
        if directed
            stamp[v] == s_both || return false
            saw_u = false
            for idx in lo:hi
                x = out_t[idx]
                if x == u
                    saw_u = true
                else
                    sx = stamp[x]
                    (sx == s_out || sx == s_both) || return false
                end
            end
            saw_u || return false
            in_off = tw.adj_in_offsets
            in_t = tw.adj_in_targets
            ilo = in_off[v]
            ihi = in_off[v + 1] - 1
            (ihi - ilo + 1) == deg_u_in || return false
            saw_u_in = false
            for idx in ilo:ihi
                x = in_t[idx]
                if x == u
                    saw_u_in = true
                else
                    sx = stamp[x]
                    (sx == s_in || sx == s_both) || return false
                end
            end
            saw_u_in || return false
        else
            stamp[v] == s_out || return false
            saw_u = false
            for idx in lo:hi
                x = out_t[idx]
                if x == u
                    saw_u = true
                elseif stamp[x] != s_out
                    return false
                end
            end
            saw_u || return false
        end
    end
    return true
end

# Detects exact true/false twin equivalence classes in O(n + m).
# Returns `q` (`1 <= q <= n`). When `q == n`, no non-trivial twin classes exist.
@inline function _detect_twins!(
    tw::TwinScratch, g::ColoredMultigraph{D}, n::Int
)::Int where {D}
    return _detect_twins!(tw, g.colors, g.offsets, g.targets, n, D)
end

@noinline function _detect_twins!(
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
        vhash[u] = _splitmix64(UInt64(u))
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
    ht_head = tw.ht_head
    ht_next = tw.ht_next
    resize!(ht_head, ht_size)
    resize!(ht_next, n)
    fill!(view(ht_head, 1:ht_size), 0)

    has_false_cand = false
    @inbounds for u in 1:n
        h = _twin_false_hash(colors, has_loop, out_xor, in_xor, u, directed)
        slot = Int(h & ht_mask) + 1
        head = ht_head[slot]
        if !iszero(head) && !has_false_cand
            cu = colors[u]
            lu = has_loop[u]
            oxu = out_xor[u]
            ixu = directed ? in_xor[u] : UInt64(0)
            w = head
            while !iszero(w)
                if colors[w] == cu &&
                    has_loop[w] == lu &&
                    out_xor[w] == oxu &&
                    (!directed || in_xor[w] == ixu)
                    has_false_cand = true
                    break
                end
                w = ht_next[w]
            end
        end
        ht_next[u] = head
        ht_head[slot] = u
    end

    adj_built = false
    v_class = tw.v_class
    q = 0

    if has_false_cand
        _twin_build_full_adj!(tw, offsets, targets, n, directed)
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
        out_off = tw.adj_out_offsets
        out_t = tw.adj_out_targets
        in_off = tw.adj_in_offsets
        in_t = tw.adj_in_targets
        stamp = tw.stamp

        @inbounds for slot in 1:ht_size
            u = ht_head[slot]
            iszero(u) && continue
            iszero(ht_next[u]) && continue
            while !iszero(u)
                if iszero(v_class[u])
                    cu = colors[u]
                    lu = has_loop[u]
                    oxu = out_xor[u]
                    ixu = directed ? in_xor[u] : UInt64(0)
                    # Check whether any later vertex in the chain shares the exact XOR signature.
                    w = ht_next[u]
                    any_match = false
                    while !iszero(w)
                        if iszero(v_class[w]) &&
                            colors[w] == cu &&
                            has_loop[w] == lu &&
                            out_xor[w] == oxu &&
                            (!directed || in_xor[w] == ixu)
                            any_match = true
                            break
                        end
                        w = ht_next[w]
                    end
                    if any_match
                        s_out = _twin_next_stamp_block!(tw, n, directed ? 3 : 1)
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
                            if iszero(v_class[w]) &&
                                colors[w] == cu &&
                                has_loop[w] == lu &&
                                out_xor[w] == oxu &&
                                (!directed || in_xor[w] == ixu) &&
                                _verify_false_twin(
                                    tw,
                                    u,
                                    w,
                                    deg_u_out,
                                    deg_u_in,
                                    s_out,
                                    s_in,
                                    s_both,
                                    directed,
                                )
                                if iszero(cid)
                                    q += 1
                                    cid = q
                                    v_class[u] = cid
                                    push!(tw.class_rep, u)
                                    push!(tw.class_type, UInt8(1))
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
    end

    # True-twin pass over all vertices not already in a non-trivial false-twin class.
    fill!(view(ht_head, 1:ht_size), 0)
    has_true_cand = false
    @inbounds for u in 1:n
        (adj_built && !iszero(v_class[u])) && continue
        h = _twin_true_hash(colors, has_loop, out_xor, in_xor, vhash, u, directed)
        slot = Int(h & ht_mask) + 1
        head = ht_head[slot]
        if !iszero(head) && !has_true_cand
            cu = colors[u]
            lu = has_loop[u]
            cxu = out_xor[u] ⊻ vhash[u]
            cixu = directed ? (in_xor[u] ⊻ vhash[u]) : UInt64(0)
            w = head
            while !iszero(w)
                if colors[w] == cu &&
                    has_loop[w] == lu &&
                    (out_xor[w] ⊻ vhash[w]) == cxu &&
                    (!directed || (in_xor[w] ⊻ vhash[w]) == cixu)
                    has_true_cand = true
                    break
                end
                w = ht_next[w]
            end
        end
        ht_next[u] = head
        ht_head[slot] = u
    end

    if has_true_cand
        if !adj_built
            _twin_build_full_adj!(tw, offsets, targets, n, directed)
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

        @inbounds for slot in 1:ht_size
            u = ht_head[slot]
            iszero(u) && continue
            iszero(ht_next[u]) && continue
            while !iszero(u)
                if iszero(v_class[u])
                    cu = colors[u]
                    lu = has_loop[u]
                    cxu = out_xor[u] ⊻ vhash[u]
                    cixu = directed ? (in_xor[u] ⊻ vhash[u]) : UInt64(0)
                    w = ht_next[u]
                    any_match = false
                    while !iszero(w)
                        if iszero(v_class[w]) &&
                            colors[w] == cu &&
                            has_loop[w] == lu &&
                            (out_xor[w] ⊻ vhash[w]) == cxu &&
                            (!directed || (in_xor[w] ⊻ vhash[w]) == cixu)
                            any_match = true
                            break
                        end
                        w = ht_next[w]
                    end
                    if any_match
                        s_out = _twin_next_stamp_block!(tw, n, directed ? 3 : 1)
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
                            if iszero(v_class[w]) &&
                                colors[w] == cu &&
                                has_loop[w] == lu &&
                                (out_xor[w] ⊻ vhash[w]) == cxu &&
                                (!directed || (in_xor[w] ⊻ vhash[w]) == cixu) &&
                                _verify_true_twin(
                                    tw,
                                    u,
                                    w,
                                    deg_u_out,
                                    deg_u_in,
                                    s_out,
                                    s_in,
                                    s_both,
                                    directed,
                                )
                                if iszero(cid)
                                    q += 1
                                    cid = q
                                    v_class[u] = cid
                                    push!(tw.class_rep, u)
                                    push!(tw.class_type, UInt8(2))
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
    end

    iszero(q) && return n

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

function _build_twin_quotient!(
    tw::TwinScratch, ::Val{D}, q::Int
)::ColoredMultigraph{D} where {D}
    order = tw.class_order
    resize!(order, q)
    @inbounds for c in 1:q
        order[c] = c
    end
    lt = _TwinClassLess(tw.class_color, tw.class_size, tw.class_type, tw.class_loop)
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
        s = _twin_next_stamp!(tw, q)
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

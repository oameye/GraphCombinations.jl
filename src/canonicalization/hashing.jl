# --- Zero-allocation 128-bit canonical hashing and 5-stage isomorphism testing ---

mutable struct HashScratch
    row_keys::Vector{UInt64}
    row_offsets::Vector{Int}
    row_cursor::Vector{Int}
    row_targets::Vector{Int}
    row_ecolors::Vector{Int}
    row_mults::Vector{Int}
    perm_g::Vector{Int}
    rank_g::Vector{Int}
    colors_a::Vector{Int}
    colors_b::Vector{Int}
    deg_a::Vector{UInt64}
    deg_b::Vector{UInt64}
    row_mark::Vector{Int}
    row_val::Vector{Int}
end

function HashScratch()
    return HashScratch(
        UInt64[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        UInt64[],
        UInt64[],
        Int[],
        Int[],
    )
end

@inline function hash_fold(h1::UInt64, h2::UInt64, x::UInt64)::Tuple{UInt64,UInt64}
    h1 = splitmix64((h1 * 0x9e3779b97f4a7c15) ⊻ x)
    h2 = splitmix64((h2 * 0xbf58476d1ce4e5b9) ⊻ (x + 0x94d049bb133111eb))
    return (h1, h2)
end

@inline function hash_finalize(h1::UInt64, h2::UInt64)::UInt128
    f1 = splitmix64(h1 ⊻ bitrotate(h2, 27) ⊻ 0x9e3779b97f4a7c15)
    f2 = splitmix64(h2 ⊻ bitrotate(f1, 31) ⊻ 0xbf58476d1ce4e5b9)
    return (UInt128(f1) << 64) | UInt128(f2)
end

# Zero-allocation in-place sort of parallel `(targets, ecolors, mults)` on `lo:hi`
# ordered by `(target, ecolor)`.
@inline function sort_edge_slice!(
    targets::Vector{Int}, ecolors::Vector{Int}, mults::Vector{Int}, lo::Int, hi::Int
)::Nothing
    return heapsort_range!(TripleSlice(targets, ecolors, mults), lo, hi, pair_key_less)
end

struct ColorIndexLess
    colors::Vector{Int}
end

@inline function (lt::ColorIndexLess)(a::Int, b::Int)::Bool
    @inbounds return lt.colors[a] < lt.colors[b]
end

function canonical_hash128_core!(
    hs::HashScratch,
    g::ColoredMultigraph{D},
    perm::AbstractVector{Int},
    rank::AbstractVector{Int},
)::UInt128 where {D}
    n = num_vertices(g)
    if length(perm) != n || length(rank) != n
        throw(ArgumentError("Canonicalization length must match the graph vertex count."))
    end
    m_distinct = length(g.targets)

    h1 = UInt64(0x243f6a8885a308d3)
    h2 = UInt64(0x13198a2e03707344)
    h1, h2 = hash_fold(h1, h2, D ? UInt64(1) : UInt64(0))
    h1, h2 = hash_fold(h1, h2, UInt64(n))
    h1, h2 = hash_fold(h1, h2, UInt64(g.num_edges))
    h1, h2 = hash_fold(h1, h2, UInt64(m_distinct))

    gcolors = g.colors
    @inbounds for cu in 1:n
        h1, h2 = hash_fold(h1, h2, reinterpret(UInt64, gcolors[perm[cu]]))
    end

    m_distinct == 0 && return hash_finalize(h1, h2)

    goff = g.offsets
    gtgt = g.targets
    gec = g.edge_colors
    gmult = g.multiplicities

    if D
        row_t = hs.row_targets
        row_ec = hs.row_ecolors
        row_m = hs.row_mults
        @inbounds for cu in 1:n
            u = perm[cu]
            lo = goff[u]
            hi = goff[u + 1] - 1
            deg = hi - lo + 1
            h1, h2 = hash_fold(h1, h2, UInt64(deg))
            if deg == 1
                h1, h2 = hash_fold(h1, h2, UInt64(rank[gtgt[lo]]))
                h1, h2 = hash_fold(h1, h2, reinterpret(UInt64, gec[lo]))
                h1, h2 = hash_fold(h1, h2, UInt64(gmult[lo]))
            elseif deg > 1
                if length(row_t) < deg
                    resize!(row_t, deg)
                    resize!(row_ec, deg)
                    resize!(row_m, deg)
                end
                for k in 1:deg
                    idx = lo + k - 1
                    row_t[k] = rank[gtgt[idx]]
                    row_ec[k] = gec[idx]
                    row_m[k] = gmult[idx]
                end
                sort_edge_slice!(row_t, row_ec, row_m, 1, deg)
                for k in 1:deg
                    h1, h2 = hash_fold(h1, h2, UInt64(row_t[k]))
                    h1, h2 = hash_fold(h1, h2, reinterpret(UInt64, row_ec[k]))
                    h1, h2 = hash_fold(h1, h2, UInt64(row_m[k]))
                end
            end
        end
    else
        row_off = hs.row_offsets
        row_cur = hs.row_cursor
        row_t = hs.row_targets
        row_ec = hs.row_ecolors
        row_m = hs.row_mults
        length(row_off) < n + 1 && resize!(row_off, n + 1)
        length(row_cur) < n && resize!(row_cur, n)
        fill!(view(row_off, 1:(n + 1)), 0)

        @inbounds for u in 1:n
            ru = rank[u]
            for idx in goff[u]:(goff[u + 1] - 1)
                rv = rank[gtgt[idx]]
                a = ru <= rv ? ru : rv
                row_off[a + 1] += 1
            end
        end
        @inbounds begin
            row_off[1] = 1
            for cu in 1:n
                row_cur[cu] = row_off[cu]
                row_off[cu + 1] += row_off[cu]
            end
        end

        if length(row_t) < m_distinct
            resize!(row_t, m_distinct)
            resize!(row_ec, m_distinct)
            resize!(row_m, m_distinct)
        end

        @inbounds for u in 1:n
            ru = rank[u]
            for idx in goff[u]:(goff[u + 1] - 1)
                rv = rank[gtgt[idx]]
                if ru <= rv
                    a = ru
                    b = rv
                else
                    a = rv
                    b = ru
                end
                pos = row_cur[a]
                row_t[pos] = b
                row_ec[pos] = gec[idx]
                row_m[pos] = gmult[idx]
                row_cur[a] = pos + 1
            end
        end

        @inbounds for cu in 1:n
            lo = row_off[cu]
            hi = row_off[cu + 1] - 1
            deg = hi - lo + 1
            h1, h2 = hash_fold(h1, h2, UInt64(deg))
            deg > 1 && sort_edge_slice!(row_t, row_ec, row_m, lo, hi)
            for p in lo:hi
                h1, h2 = hash_fold(h1, h2, UInt64(row_t[p]))
                h1, h2 = hash_fold(h1, h2, reinterpret(UInt64, row_ec[p]))
                h1, h2 = hash_fold(h1, h2, UInt64(row_m[p]))
            end
        end
    end

    return hash_finalize(h1, h2)
end

# --- 5-stage zero-allocation graph isomorphism helpers ---

@inline function signature_multiset_equal(
    a::Vector{UInt64}, b::Vector{UInt64}, n::Int
)::Bool
    sa = UInt64(0)
    xa = UInt64(0)
    sb = UInt64(0)
    xb = UInt64(0)
    @inbounds for i in 1:n
        va = a[i]
        vb = b[i]
        sa += va
        xa ⊻= splitmix64(va ⊻ 0x9e3779b97f4a7c15)
        sb += vb
        xb ⊻= splitmix64(vb ⊻ 0x9e3779b97f4a7c15)
    end
    return sa == sb && xa == xb
end

function stage1_signatures!(
    sigs::Vector{UInt64},
    out_deg::Vector{Int},
    in_deg::Vector{Int},
    loop_m::Vector{Int},
    dist_deg::Vector{Int},
    g::ColoredMultigraph{D},
    n::Int,
)::Tuple{UInt64,UInt64} where {D}
    @inbounds for u in 1:n
        sigs[u] = UInt64(0)
        out_deg[u] = 0
        in_deg[u] = 0
        loop_m[u] = 0
        dist_deg[u] = 0
    end
    esum = UInt64(0)
    exor = UInt64(0)
    goff = g.offsets
    gtgt = g.targets
    gec = g.edge_colors
    gmult = g.multiplicities
    @inbounds for u in 1:n
        for idx in goff[u]:(goff[u + 1] - 1)
            v = gtgt[idx]
            ec = gec[idx]
            m = gmult[idx]
            ek = splitmix64(
                (reinterpret(UInt64, ec) * 0x9e3779b97f4a7c15) ⊻ splitmix64(UInt64(m))
            )
            esum += ek
            exor ⊻= splitmix64(ek ⊻ 0xbf58476d1ce4e5b9)
            if u == v
                loop_m[u] += m
                dist_deg[u] += 1
                sigs[u] += splitmix64(ek ⊻ 0x517cc1b727220a95)
            elseif D
                out_deg[u] += m
                in_deg[v] += m
                dist_deg[v] += 1
                sigs[u] += ek
                sigs[v] += splitmix64(ek ⊻ 0x94d049bb133111eb)
            else
                out_deg[u] += m
                out_deg[v] += m
                in_deg[u] += 1
                in_deg[v] += 1
                sigs[u] += ek
                sigs[v] += ek
            end
        end
    end
    gcolors = g.colors
    @inbounds for u in 1:n
        x = splitmix64(reinterpret(UInt64, gcolors[u]) ⊻ 0x243f6a8885a308d3)
        x = splitmix64(x ⊻ (UInt64(loop_m[u]) * 0x9e3779b97f4a7c15))
        x = splitmix64(x ⊻ (UInt64(out_deg[u]) * 0xbf58476d1ce4e5b9))
        x = splitmix64(x ⊻ (UInt64(in_deg[u]) * 0x94d049bb133111eb))
        d_extra = D ? (goff[u + 1] - goff[u]) : dist_deg[u]
        x = splitmix64(x ⊻ (UInt64(dist_deg[u]) * 0x517cc1b727220a95))
        x = splitmix64(x ⊻ (UInt64(d_extra) * 0x2545f4914f6cdd1d))
        sigs[u] = splitmix64(x ⊻ sigs[u])
    end
    return (esum, exor)
end

function wl_round!(
    sigs::Vector{UInt64}, acc::Vector{UInt64}, g::ColoredMultigraph{D}, n::Int
)::Nothing where {D}
    @inbounds for u in 1:n
        acc[u] = UInt64(0)
    end
    goff = g.offsets
    gtgt = g.targets
    gec = g.edge_colors
    gmult = g.multiplicities
    @inbounds for u in 1:n
        su = sigs[u]
        for idx in goff[u]:(goff[u + 1] - 1)
            v = gtgt[idx]
            ec = gec[idx]
            m = gmult[idx]
            et = splitmix64((reinterpret(UInt64, ec) * 0x9e3779b97f4a7c15) ⊻ UInt64(m))
            if u == v
                acc[u] += splitmix64(su ⊻ et ⊻ 0x517cc1b727220a95)
            elseif D
                acc[u] += splitmix64(sigs[v] ⊻ et ⊻ 0x9e3779b97f4a7c15)
                acc[v] += splitmix64(su ⊻ et ⊻ 0xbf58476d1ce4e5b9)
            else
                acc[u] += splitmix64(sigs[v] ⊻ et)
                acc[v] += splitmix64(su ⊻ et)
            end
        end
    end
    @inbounds for u in 1:n
        sigs[u] = splitmix64(sigs[u] ⊻ splitmix64(acc[u] ⊻ 0x94d049bb133111eb))
    end
    return nothing
end

# Runs Stages 0-2 (structural, color multiset, degree/loop signatures, 2-round 1-WL)
# using `hs` with zero warmed allocations.
# Returns:
# - `Int8(-1)`: definitely non-isomorphic
# - `Int8(1)`: definitely isomorphic (with `hs.colors_a[1:n]` populated when `need_map`)
# - `Int8(0)`: inconclusive, proceed to Stage 3 canonicalization
function verify_isomorphic_prefilter!(
    hs::HashScratch, g::ColoredMultigraph{D}, h::ColoredMultigraph{D}, need_map::Bool
)::Int8 where {D}
    # Stage 0: O(1) structural invariants and trivial sizes.
    n = num_vertices(g)
    num_vertices(h) == n || return Int8(-1)
    g.num_edges == h.num_edges || return Int8(-1)
    m_distinct = length(g.targets)
    length(h.targets) == m_distinct || return Int8(-1)

    if n == 0
        return Int8(1)
    elseif g === h
        if need_map
            length(hs.colors_a) < n && resize!(hs.colors_a, n)
            @inbounds for u in 1:n
                hs.colors_a[u] = u
            end
        end
        return Int8(1)
    elseif n == 1
        @inbounds g.colors[1] == h.colors[1] || return Int8(-1)
        @inbounds for idx in 1:m_distinct
            if g.edge_colors[idx] != h.edge_colors[idx] ||
                g.multiplicities[idx] != h.multiplicities[idx]
                return Int8(-1)
            end
        end
        if need_map
            length(hs.colors_a) < 1 && resize!(hs.colors_a, 1)
            @inbounds hs.colors_a[1] = 1
        end
        return Int8(1)
    end

    # Stage 1: O(n + m) vertex-color multiset, degree/loop signatures, edge histogram.
    ca = hs.colors_a
    cb = hs.colors_b
    length(ca) < n && resize!(ca, n)
    length(cb) < n && resize!(cb, n)
    @inbounds for u in 1:n
        ca[u] = g.colors[u]
        cb[u] = h.colors[u]
    end
    heapsort_range!(ca, 1, n)
    heapsort_range!(cb, 1, n)
    @inbounds for u in 1:n
        ca[u] == cb[u] || return Int8(-1)
    end

    if m_distinct == 0
        if need_map
            pg = hs.perm_g
            ph = hs.rank_g
            length(pg) < n && resize!(pg, n)
            length(ph) < n && resize!(ph, n)
            @inbounds for u in 1:n
                pg[u] = u
                ph[u] = u
            end
            heapsort_range!(pg, 1, n, ColorIndexLess(g.colors))
            heapsort_range!(ph, 1, n, ColorIndexLess(h.colors))
            @inbounds for i in 1:n
                ca[pg[i]] = ph[i]
            end
        end
        return Int8(1)
    end

    da = hs.deg_a
    db = hs.deg_b
    length(da) < n && resize!(da, n)
    length(db) < n && resize!(db, n)
    length(hs.row_offsets) < n && resize!(hs.row_offsets, n)
    length(hs.row_cursor) < n && resize!(hs.row_cursor, n)
    length(hs.row_mark) < n && resize!(hs.row_mark, n)
    length(hs.row_val) < n && resize!(hs.row_val, n)

    esum_g, exor_g = stage1_signatures!(
        da, hs.row_offsets, hs.row_cursor, hs.row_mark, hs.row_val, g, n
    )
    esum_h, exor_h = stage1_signatures!(
        db, hs.row_offsets, hs.row_cursor, hs.row_mark, hs.row_val, h, n
    )
    (esum_g == esum_h && exor_g == exor_h) || return Int8(-1)
    signature_multiset_equal(da, db, n) || return Int8(-1)

    # Stage 2: O(n + m) 2-round lightweight 1-WL signature short-circuit.
    length(hs.row_keys) < n && resize!(hs.row_keys, n)
    wl_round!(da, hs.row_keys, g, n)
    wl_round!(db, hs.row_keys, h, n)
    signature_multiset_equal(da, db, n) || return Int8(-1)

    wl_round!(da, hs.row_keys, g, n)
    wl_round!(db, hs.row_keys, h, n)
    signature_multiset_equal(da, db, n) || return Int8(-1)

    return Int8(0)
end

# Stage 4: O(n + m log d) zero-allocation edge verification of candidate bijection `phi`.
function verify_isomorphic_candidate!(
    hs::HashScratch,
    g::ColoredMultigraph{D},
    h::ColoredMultigraph{D},
    cperm_h::AbstractVector{Int},
)::Bool where {D}
    n = num_vertices(g)
    phi = hs.colors_a
    rank_g = hs.rank_g
    @inbounds for u in 1:n
        phi[u] = cperm_h[rank_g[u]]
    end

    gcolors = g.colors
    hcolors = h.colors
    @inbounds for u in 1:n
        gcolors[u] == hcolors[phi[u]] || return false
    end

    goff = g.offsets
    gtgt = g.targets
    gec = g.edge_colors
    gmult = g.multiplicities
    hoff = h.offsets
    htgt = h.targets
    hec = h.edge_colors
    hmult = h.multiplicities

    @inbounds for u in 1:n
        pu = phi[u]
        for idx in goff[u]:(goff[u + 1] - 1)
            pv = phi[gtgt[idx]]
            if D
                a = pu
                b = pv
            elseif pu <= pv
                a = pu
                b = pv
            else
                a = pv
                b = pu
            end
            ec = gec[idx]
            lo = hoff[a]
            hi = hoff[a + 1] - 1
            found = 0
            while lo <= hi
                mid = (lo + hi) >>> 1
                tm = htgt[mid]
                if tm < b
                    lo = mid + 1
                elseif tm > b
                    hi = mid - 1
                else
                    cm = hec[mid]
                    if cm < ec
                        lo = mid + 1
                    elseif cm > ec
                        hi = mid - 1
                    else
                        found = mid
                        break
                    end
                end
            end
            (found == 0 || hmult[found] != gmult[idx]) && return false
        end
    end

    return true
end

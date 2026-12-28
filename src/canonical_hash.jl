# --- Zero-allocation 128-bit canonical hashing and 5-stage isomorphism testing ---

@inline function _hash_fold(h1::UInt64, h2::UInt64, x::UInt64)::Tuple{UInt64,UInt64}
    h1 = _splitmix64((h1 * 0x9e3779b97f4a7c15) ⊻ x)
    h2 = _splitmix64((h2 * 0xbf58476d1ce4e5b9) ⊻ (x + 0x94d049bb133111eb))
    return (h1, h2)
end

@inline function _hash_finalize(h1::UInt64, h2::UInt64)::UInt128
    f1 = _splitmix64(h1 ⊻ bitrotate(h2, 27) ⊻ 0x9e3779b97f4a7c15)
    f2 = _splitmix64(h2 ⊻ bitrotate(f1, 31) ⊻ 0xbf58476d1ce4e5b9)
    return (UInt128(f1) << 64) | UInt128(f2)
end

@inline function _edge_key_less(t1::Int, c1::Int, t2::Int, c2::Int)::Bool
    return t1 < t2 || (t1 == t2 && c1 < c2)
end

# Zero-allocation in-place sort of `v[lo:hi]` (insertion sort for <= 16, heapsort otherwise).
function _sort_slice_ints!(v::Vector{Int}, lo::Int, hi::Int)::Nothing
    len = hi - lo + 1
    len <= 1 && return nothing
    if len <= 16
        @inbounds for i in (lo + 1):hi
            key = v[i]
            j = i - 1
            while j >= lo && v[j] > key
                v[j + 1] = v[j]
                j -= 1
            end
            v[j + 1] = key
        end
        return nothing
    end
    base = lo - 1
    @inbounds for start in (len >> 1):-1:1
        root = start
        val = v[base + root]
        while true
            child = root << 1
            child > len && break
            if child < len && v[base + child] < v[base + child + 1]
                child += 1
            end
            if val < v[base + child]
                v[base + root] = v[base + child]
                root = child
            else
                break
            end
        end
        v[base + root] = val
    end
    @inbounds for last in len:-1:2
        val = v[base + last]
        v[base + last] = v[base + 1]
        root = 1
        lim = last - 1
        while true
            child = root << 1
            child > lim && break
            if child < lim && v[base + child] < v[base + child + 1]
                child += 1
            end
            if val < v[base + child]
                v[base + root] = v[base + child]
                root = child
            else
                break
            end
        end
        v[base + root] = val
    end
    return nothing
end

# Zero-allocation in-place sort of parallel `(targets, ecolors, mults)` on `lo:hi`
# ordered by `(target, ecolor)`.
function _sort_edge_slice!(
    targets::Vector{Int}, ecolors::Vector{Int}, mults::Vector{Int}, lo::Int, hi::Int
)::Nothing
    len = hi - lo + 1
    len <= 1 && return nothing
    if len <= 16
        @inbounds for i in (lo + 1):hi
            kt = targets[i]
            kc = ecolors[i]
            km = mults[i]
            j = i - 1
            while j >= lo && _edge_key_less(kt, kc, targets[j], ecolors[j])
                targets[j + 1] = targets[j]
                ecolors[j + 1] = ecolors[j]
                mults[j + 1] = mults[j]
                j -= 1
            end
            targets[j + 1] = kt
            ecolors[j + 1] = kc
            mults[j + 1] = km
        end
        return nothing
    end
    base = lo - 1
    @inbounds for start in (len >> 1):-1:1
        root = start
        vt = targets[base + root]
        vc = ecolors[base + root]
        vm = mults[base + root]
        while true
            child = root << 1
            child > len && break
            if child < len && _edge_key_less(
                targets[base + child],
                ecolors[base + child],
                targets[base + child + 1],
                ecolors[base + child + 1],
            )
                child += 1
            end
            if _edge_key_less(vt, vc, targets[base + child], ecolors[base + child])
                targets[base + root] = targets[base + child]
                ecolors[base + root] = ecolors[base + child]
                mults[base + root] = mults[base + child]
                root = child
            else
                break
            end
        end
        targets[base + root] = vt
        ecolors[base + root] = vc
        mults[base + root] = vm
    end
    @inbounds for last in len:-1:2
        vt = targets[base + last]
        vc = ecolors[base + last]
        vm = mults[base + last]
        targets[base + last] = targets[base + 1]
        ecolors[base + last] = ecolors[base + 1]
        mults[base + last] = mults[base + 1]
        root = 1
        lim = last - 1
        while true
            child = root << 1
            child > lim && break
            if child < lim && _edge_key_less(
                targets[base + child],
                ecolors[base + child],
                targets[base + child + 1],
                ecolors[base + child + 1],
            )
                child += 1
            end
            if _edge_key_less(vt, vc, targets[base + child], ecolors[base + child])
                targets[base + root] = targets[base + child]
                ecolors[base + root] = ecolors[base + child]
                mults[base + root] = mults[base + child]
                root = child
            else
                break
            end
        end
        targets[base + root] = vt
        ecolors[base + root] = vc
        mults[base + root] = vm
    end
    return nothing
end

struct _ColorIndexLess
    colors::Vector{Int}
end

@inline function (lt::_ColorIndexLess)(a::Int, b::Int)::Bool
    @inbounds return lt.colors[a] < lt.colors[b]
end

"""
    canonical_hash128!(ws, g) -> UInt128
    canonical_hash128!(ws, g, c) -> UInt128

Compute a 128-bit isomorphism-invariant hash of `g` using the reusable workspace `ws`, without
materializing [`canonical_form`](@ref).

When a [`Canonicalization`](@ref) `c` of `g` is already available, passing `c` hashes the
canonical edge stream directly without a second search. Isomorphic graphs always produce the
same `UInt128` digest. After warmup, repeated calls allocate zero bytes.

See also [`canonical_hash128`](@ref), [`CanonicalizationWorkspace`](@ref).
"""
function canonical_hash128!(
    ws::CanonicalizationWorkspace, g::ColoredMultigraph{D}, c::Canonicalization
)::UInt128 where {D}
    n = num_vertices(g)
    perm = canonical_permutation(c)
    rank = c.rank
    if length(perm) != n || length(rank) != n
        throw(ArgumentError("Canonicalization length must match the graph vertex count."))
    end
    m_distinct = length(g.targets)

    h1 = UInt64(0x243f6a8885a308d3)
    h2 = UInt64(0x13198a2e03707344)
    h1, h2 = _hash_fold(h1, h2, D ? UInt64(1) : UInt64(0))
    h1, h2 = _hash_fold(h1, h2, UInt64(n))
    h1, h2 = _hash_fold(h1, h2, UInt64(g.num_edges))
    h1, h2 = _hash_fold(h1, h2, UInt64(m_distinct))

    gcolors = g.colors
    @inbounds for cu in 1:n
        h1, h2 = _hash_fold(h1, h2, reinterpret(UInt64, gcolors[perm[cu]]))
    end

    m_distinct == 0 && return _hash_finalize(h1, h2)

    hs = ws.hash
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
            h1, h2 = _hash_fold(h1, h2, UInt64(deg))
            if deg == 1
                h1, h2 = _hash_fold(h1, h2, UInt64(rank[gtgt[lo]]))
                h1, h2 = _hash_fold(h1, h2, reinterpret(UInt64, gec[lo]))
                h1, h2 = _hash_fold(h1, h2, UInt64(gmult[lo]))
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
                _sort_edge_slice!(row_t, row_ec, row_m, 1, deg)
                for k in 1:deg
                    h1, h2 = _hash_fold(h1, h2, UInt64(row_t[k]))
                    h1, h2 = _hash_fold(h1, h2, reinterpret(UInt64, row_ec[k]))
                    h1, h2 = _hash_fold(h1, h2, UInt64(row_m[k]))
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
            h1, h2 = _hash_fold(h1, h2, UInt64(deg))
            deg > 1 && _sort_edge_slice!(row_t, row_ec, row_m, lo, hi)
            for p in lo:hi
                h1, h2 = _hash_fold(h1, h2, UInt64(row_t[p]))
                h1, h2 = _hash_fold(h1, h2, reinterpret(UInt64, row_ec[p]))
                h1, h2 = _hash_fold(h1, h2, UInt64(row_m[p]))
            end
        end
    end

    return _hash_finalize(h1, h2)
end

function canonical_hash128!(
    ws::CanonicalizationWorkspace, g::ColoredMultigraph{D}
)::UInt128 where {D}
    c = canonicalize!(ws, g)
    return canonical_hash128!(ws, g, c)
end

function canonical_hash128!(
    ws::CanonicalizationWorkspace,
    b::GraphBuilder{ColoredMultigraph{D}},
    c::Canonicalization,
)::UInt128 where {D}
    g_view = _materialize_builder_csr!(ws.builder, b)
    return canonical_hash128!(ws, g_view, c)
end

function canonical_hash128!(
    ws::CanonicalizationWorkspace, b::GraphBuilder{ColoredMultigraph{D}}
)::UInt128 where {D}
    g_view = _materialize_builder_csr!(ws.builder, b)
    return canonical_hash128!(ws, g_view)
end

"""
    canonical_hash128(g) -> UInt128

Return a 128-bit isomorphism-invariant hash of `g`, where `g` is a [`ColoredMultigraph`](@ref)
or a [`GraphBuilder`](@ref).

Two isomorphic graphs always receive the same `UInt128` digest without materializing
[`canonical_form`](@ref). Loops use [`canonical_hash128!`](@ref) with a reusable
[`CanonicalizationWorkspace`](@ref).

# Examples
```jldoctest
julia> g = ColoredGraph(6, [i => mod1(i + 1, 6) for i in 1:6]);

julia> canonical_hash128(g) == canonical_hash128(relabel(g, [4, 1, 6, 3, 5, 2]))
true
```

See also [`canonical_hash128!`](@ref), [`canonical_form`](@ref).
"""
function canonical_hash128(g::Union{ColoredMultigraph,GraphBuilder})::UInt128
    return canonical_hash128!(CanonicalizationWorkspace(), g)
end

# --- 5-stage zero-allocation graph isomorphism ---

@inline function _sig_multiset_equal(a::Vector{UInt64}, b::Vector{UInt64}, n::Int)::Bool
    sa = UInt64(0)
    xa = UInt64(0)
    sb = UInt64(0)
    xb = UInt64(0)
    @inbounds for i in 1:n
        va = a[i]
        vb = b[i]
        sa += va
        xa ⊻= _splitmix64(va ⊻ 0x9e3779b97f4a7c15)
        sb += vb
        xb ⊻= _splitmix64(vb ⊻ 0x9e3779b97f4a7c15)
    end
    return sa == sb && xa == xb
end

function _stage1_signatures!(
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
            ek = _splitmix64(
                (reinterpret(UInt64, ec) * 0x9e3779b97f4a7c15) ⊻ _splitmix64(UInt64(m))
            )
            esum += ek
            exor ⊻= _splitmix64(ek ⊻ 0xbf58476d1ce4e5b9)
            if u == v
                loop_m[u] += m
                dist_deg[u] += 1
                sigs[u] += _splitmix64(ek ⊻ 0x517cc1b727220a95)
            elseif D
                out_deg[u] += m
                in_deg[v] += m
                dist_deg[v] += 1
                sigs[u] += ek
                sigs[v] += _splitmix64(ek ⊻ 0x94d049bb133111eb)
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
        x = _splitmix64(reinterpret(UInt64, gcolors[u]) ⊻ 0x243f6a8885a308d3)
        x = _splitmix64(x ⊻ (UInt64(loop_m[u]) * 0x9e3779b97f4a7c15))
        x = _splitmix64(x ⊻ (UInt64(out_deg[u]) * 0xbf58476d1ce4e5b9))
        x = _splitmix64(x ⊻ (UInt64(in_deg[u]) * 0x94d049bb133111eb))
        d_extra = D ? (goff[u + 1] - goff[u]) : dist_deg[u]
        x = _splitmix64(x ⊻ (UInt64(dist_deg[u]) * 0x517cc1b727220a95))
        x = _splitmix64(x ⊻ (UInt64(d_extra) * 0x2545f4914f6cdd1d))
        sigs[u] = _splitmix64(x ⊻ sigs[u])
    end
    return (esum, exor)
end

function _wl_round!(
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
            et = _splitmix64((reinterpret(UInt64, ec) * 0x9e3779b97f4a7c15) ⊻ UInt64(m))
            if u == v
                acc[u] += _splitmix64(su ⊻ et ⊻ 0x517cc1b727220a95)
            elseif D
                acc[u] += _splitmix64(sigs[v] ⊻ et ⊻ 0x9e3779b97f4a7c15)
                acc[v] += _splitmix64(su ⊻ et ⊻ 0xbf58476d1ce4e5b9)
            else
                acc[u] += _splitmix64(sigs[v] ⊻ et)
                acc[v] += _splitmix64(su ⊻ et)
            end
        end
    end
    @inbounds for u in 1:n
        sigs[u] = _splitmix64(sigs[u] ⊻ _splitmix64(acc[u] ⊻ 0x94d049bb133111eb))
    end
    return nothing
end

# Runs the 5-stage isomorphism pipeline using `ws` with zero warmed allocations.
# When returning `true` with `need_map = true`, `ws.hash.colors_a[1:n]` holds `phi`
# where `phi[u]` is the vertex in `h` corresponding to vertex `u` in `g`.
function _verify_isomorphic!(
    ws::CanonicalizationWorkspace,
    g::ColoredMultigraph{D},
    h::ColoredMultigraph{D},
    need_map::Bool,
)::Bool where {D}
    # Stage 0: O(1) structural invariants and trivial sizes.
    n = num_vertices(g)
    num_vertices(h) == n || return false
    g.num_edges == h.num_edges || return false
    m_distinct = length(g.targets)
    length(h.targets) == m_distinct || return false
    hs = ws.hash

    if n == 0
        return true
    elseif g === h
        if need_map
            length(hs.colors_a) < n && resize!(hs.colors_a, n)
            @inbounds for u in 1:n
                hs.colors_a[u] = u
            end
        end
        return true
    elseif n == 1
        @inbounds g.colors[1] == h.colors[1] || return false
        @inbounds for idx in 1:m_distinct
            if g.edge_colors[idx] != h.edge_colors[idx] ||
                g.multiplicities[idx] != h.multiplicities[idx]
                return false
            end
        end
        if need_map
            length(hs.colors_a) < 1 && resize!(hs.colors_a, 1)
            @inbounds hs.colors_a[1] = 1
        end
        return true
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
    _sort_slice_ints!(ca, 1, n)
    _sort_slice_ints!(cb, 1, n)
    @inbounds for u in 1:n
        ca[u] == cb[u] || return false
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
            _heapsort!(pg, n, _ColorIndexLess(g.colors))
            _heapsort!(ph, n, _ColorIndexLess(h.colors))
            @inbounds for i in 1:n
                ca[pg[i]] = ph[i]
            end
        end
        return true
    end

    da = hs.deg_a
    db = hs.deg_b
    length(da) < n && resize!(da, n)
    length(db) < n && resize!(db, n)
    length(hs.row_offsets) < n && resize!(hs.row_offsets, n)
    length(hs.row_cursor) < n && resize!(hs.row_cursor, n)
    length(hs.row_mark) < n && resize!(hs.row_mark, n)
    length(hs.row_val) < n && resize!(hs.row_val, n)

    esum_g, exor_g = _stage1_signatures!(
        da, hs.row_offsets, hs.row_cursor, hs.row_mark, hs.row_val, g, n
    )
    esum_h, exor_h = _stage1_signatures!(
        db, hs.row_offsets, hs.row_cursor, hs.row_mark, hs.row_val, h, n
    )
    (esum_g == esum_h && exor_g == exor_h) || return false
    _sig_multiset_equal(da, db, n) || return false

    # Stage 2: O(n + m) 2-round lightweight 1-WL signature short-circuit.
    length(hs.row_keys) < n && resize!(hs.row_keys, n)
    _wl_round!(da, hs.row_keys, g, n)
    _wl_round!(db, hs.row_keys, h, n)
    _sig_multiset_equal(da, db, n) || return false

    _wl_round!(da, hs.row_keys, g, n)
    _wl_round!(db, hs.row_keys, h, n)
    _sig_multiset_equal(da, db, n) || return false

    # Stage 3: Single-workspace canonicalization and group-order match.
    cg = canonicalize!(ws, g)
    order_g = cg.order
    rank_g = hs.rank_g
    length(rank_g) < n && resize!(rank_g, n)
    crank_g = cg.rank
    @inbounds for u in 1:n
        rank_g[u] = crank_g[u]
    end

    ch = canonicalize!(ws, h)
    order_g == ch.order || return false

    # Stage 4: O(n + m log d) zero-allocation edge verification of candidate bijection `phi`.
    phi = hs.colors_a
    cperm_h = ch.permutation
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

"""
    is_isomorphic!(ws, g, h) -> Bool

Test whether `g` and `h` are isomorphic using the reusable workspace `ws`, preserving vertex
and edge colors.

Fast structural, degree-multiset, and 1-WL invariant filters reject most non-isomorphic pairs
in linear time before canonicalization; matching candidates are verified directly against the
adjacency lists without calling [`relabel`](@ref). After warmup, repeated calls allocate zero
bytes.

See also [`is_isomorphic`](@ref), [`isomorphism!`](@ref), [`CanonicalizationWorkspace`](@ref).
"""
function is_isomorphic!(
    ws::CanonicalizationWorkspace, g::ColoredMultigraph{D}, h::ColoredMultigraph{D}
)::Bool where {D}
    return _verify_isomorphic!(ws, g, h, false)
end

function is_isomorphic!(
    ::CanonicalizationWorkspace, ::ColoredMultigraph, ::ColoredMultigraph
)::Bool
    return false
end

"""
    is_isomorphic(g, h) -> Bool

Return whether the graphs `g` and `h` are isomorphic, preserving vertex and edge colors.

Loops use [`is_isomorphic!`](@ref) with a reusable [`CanonicalizationWorkspace`](@ref).

See also [`is_isomorphic!`](@ref), [`isomorphism`](@ref).
"""
function is_isomorphic(g::ColoredMultigraph{D}, h::ColoredMultigraph{D})::Bool where {D}
    return is_isomorphic!(CanonicalizationWorkspace(), g, h)
end

is_isomorphic(::ColoredMultigraph, ::ColoredMultigraph)::Bool = false

"""
    isomorphism!(out::Vector{Int}, ws, g, h) -> Bool
    isomorphism!(ws, g, h) -> Union{Nothing,Vector{Int}}

Find an isomorphism `p` with `relabel(g, p) == h` using the reusable workspace `ws`.

The four-argument form writes `p` into `out` and returns `true` when `g` and `h` are
isomorphic, or returns `false` otherwise; after warmup with `length(out) == num_vertices(g)`,
it allocates zero bytes. The three-argument form allocates and returns `p` on a match, or
returns `nothing`.

See also [`isomorphism`](@ref), [`is_isomorphic!`](@ref), [`relabel`](@ref).
"""
function isomorphism!(
    out::Vector{Int},
    ws::CanonicalizationWorkspace,
    g::ColoredMultigraph{D},
    h::ColoredMultigraph{D},
)::Bool where {D}
    _verify_isomorphic!(ws, g, h, true) || return false
    n = num_vertices(g)
    length(out) != n && resize!(out, n)
    phi = ws.hash.colors_a
    @inbounds for u in 1:n
        out[phi[u]] = u
    end
    return true
end

function isomorphism!(
    ::Vector{Int}, ::CanonicalizationWorkspace, ::ColoredMultigraph, ::ColoredMultigraph
)::Bool
    return false
end

function isomorphism!(
    ws::CanonicalizationWorkspace, g::ColoredMultigraph{D}, h::ColoredMultigraph{D}
)::Union{Nothing,Vector{Int}} where {D}
    _verify_isomorphic!(ws, g, h, true) || return nothing
    n = num_vertices(g)
    out = Vector{Int}(undef, n)
    phi = ws.hash.colors_a
    @inbounds for u in 1:n
        out[phi[u]] = u
    end
    return out
end

function isomorphism!(
    ::CanonicalizationWorkspace, ::ColoredMultigraph, ::ColoredMultigraph
)::Nothing
    return nothing
end

"""
    isomorphism(g, h) -> Union{Nothing,Vector{Int}}

Return a permutation `p` with `relabel(g, p) == h`, or `nothing` if the graphs `g` and `h` are
not isomorphic.

Isomorphisms preserve vertex and edge colors. Loops use [`isomorphism!`](@ref) with a reusable
[`CanonicalizationWorkspace`](@ref).

# Examples
```jldoctest
julia> g, h = ColoredGraph([1, 2], [1 => 2]), ColoredGraph([2, 1], [1 => 2]);

julia> isomorphism(g, h)
2-element Vector{Int64}:
 2
 1
```

See also [`isomorphism!`](@ref), [`is_isomorphic`](@ref), [`relabel`](@ref).
"""
function isomorphism(
    g::ColoredMultigraph{D}, h::ColoredMultigraph{D}
)::Union{Nothing,Vector{Int}} where {D}
    return isomorphism!(CanonicalizationWorkspace(), g, h)
end

isomorphism(::ColoredMultigraph, ::ColoredMultigraph)::Nothing = nothing

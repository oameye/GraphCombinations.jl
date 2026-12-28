# --- Native multi-edge-color bundle compression and zero-alloc GraphBuilder CSR ---

# In-place O(n log n) worst-case, zero-allocation heapsort for a slice `v[lo:hi]`.
function _heapsort_range!(v::Vector{Int}, lo::Int, hi::Int)::Nothing
    n = hi - lo + 1
    n <= 1 && return nothing
    base = lo - 1
    @inbounds for start in (n >> 1):-1:1
        root = start
        val = v[base + root]
        while true
            child = root << 1
            child > n && break
            if child < n && v[base + child] < v[base + child + 1]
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
    @inbounds for last in n:-1:2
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

# In-place O(n log n) worst-case, zero-allocation heapsort for permutation indices.
function _heapsort!(v::Vector{T}, n::Int, lt::F)::Nothing where {T,F}
    n <= 1 && return nothing
    @inbounds for start in (n >> 1):-1:1
        root = start
        val = v[root]
        while true
            child = root << 1
            child > n && break
            if child < n && lt(v[child], v[child + 1])
                child += 1
            end
            if lt(val, v[child])
                v[root] = v[child]
                root = child
            else
                break
            end
        end
        v[root] = val
    end
    @inbounds for last in n:-1:2
        val = v[last]
        v[last] = v[1]
        root = 1
        lim = last - 1
        while true
            child = root << 1
            child > lim && break
            if child < lim && lt(v[child], v[child + 1])
                child += 1
            end
            if lt(val, v[child])
                v[root] = v[child]
                root = child
            else
                break
            end
        end
        v[root] = val
    end
    return nothing
end

# Reusable open-addressed table interning contiguous sorted `(edge_color, multiplicity)`
# runs and ranking all distinct signatures in canonical lexicographic order `1:count`.
mutable struct _SigTable
    offsets::Vector{Int}
    colors::Vector{Int}
    mults::Vector{Int}
    ht_slots::Vector{Int}
    ht_hashes::Vector{UInt64}
    ht_used::Vector{Int}
    ht_mask::UInt64
    ht_active::Bool
    count::Int
    order::Vector{Int}
    raw_to_canon::Vector{Int}
end

function _SigTable()
    return _SigTable(
        Int[1], Int[], Int[], Int[], UInt64[], Int[], UInt64(0), false, 0, Int[], Int[]
    )
end

@inline function _sig_reset!(t::_SigTable)::Nothing
    iszero(t.count) && return nothing
    empty!(t.offsets)
    push!(t.offsets, 1)
    empty!(t.colors)
    empty!(t.mults)
    if t.ht_active
        slots = t.ht_slots
        @inbounds for slot in t.ht_used
            slots[slot] = 0
        end
        empty!(t.ht_used)
        t.ht_active = false
    end
    t.count = 0
    return nothing
end

@inline function _sig_hash(ec::Vector{Int}, mult::Vector{Int}, lo::Int, hi::Int)::UInt64
    h = UInt64(0xcbf29ce484222325) ⊻ UInt64(hi - lo + 1)
    @inbounds for k in lo:hi
        h = (h ⊻ reinterpret(UInt64, ec[k])) * UInt64(0x100000001b3)
        h = (h ⊻ reinterpret(UInt64, mult[k])) * UInt64(0x100000001b3)
    end
    return _splitmix64(h)
end

function _sig_rehash!(t::_SigTable)::Nothing
    new_cap = max(2 * length(t.ht_slots), 64)
    mask = UInt64(new_cap - 1)
    resize!(t.ht_slots, new_cap)
    resize!(t.ht_hashes, new_cap)
    fill!(t.ht_slots, 0)
    empty!(t.ht_used)
    t.ht_mask = mask
    t.ht_active = true
    offsets = t.offsets
    colors = t.colors
    mults = t.mults
    slots = t.ht_slots
    hashes = t.ht_hashes
    used = t.ht_used
    @inbounds for id in 1:(t.count)
        lo = offsets[id]
        hi = offsets[id + 1] - 1
        h = _sig_hash(colors, mults, lo, hi)
        slot = Int(h & mask) + 1
        while !iszero(slots[slot])
            slot = (slot & Int(mask)) + 1
        end
        slots[slot] = id
        hashes[slot] = h
        push!(used, slot)
    end
    return nothing
end

function _sig_activate_ht!(t::_SigTable)::Nothing
    if isempty(t.ht_slots)
        resize!(t.ht_slots, 64)
        resize!(t.ht_hashes, 64)
        fill!(t.ht_slots, 0)
        t.ht_mask = UInt64(63)
    end
    t.ht_active = true
    mask = t.ht_mask
    offsets = t.offsets
    colors = t.colors
    mults = t.mults
    slots = t.ht_slots
    hashes = t.ht_hashes
    used = t.ht_used
    @inbounds for id in 1:(t.count)
        lo = offsets[id]
        hi = offsets[id + 1] - 1
        h = _sig_hash(colors, mults, lo, hi)
        slot = Int(h & mask) + 1
        while !iszero(slots[slot])
            slot = (slot & Int(mask)) + 1
        end
        slots[slot] = id
        hashes[slot] = h
        push!(used, slot)
    end
    return nothing
end

function _sig_intern!(
    t::_SigTable, g_ec::Vector{Int}, g_mult::Vector{Int}, lo::Int, hi::Int
)::Int
    len = hi - lo + 1
    offsets = t.offsets
    colors = t.colors
    mults = t.mults
    if !t.ht_active
        cnt = t.count
        if len == 1
            c0 = @inbounds g_ec[lo]
            m0 = @inbounds g_mult[lo]
            @inbounds for id in 1:cnt
                slo = offsets[id]
                if offsets[id + 1] - slo == 1 && colors[slo] == c0 && mults[slo] == m0
                    return id
                end
            end
        else
            @inbounds for id in 1:cnt
                slo = offsets[id]
                offsets[id + 1] - slo == len || continue
                same = true
                for k in 0:(len - 1)
                    if colors[slo + k] != g_ec[lo + k] || mults[slo + k] != g_mult[lo + k]
                        same = false
                        break
                    end
                end
                same && return id
            end
        end
        old_len = length(colors)
        resize!(colors, old_len + len)
        resize!(mults, old_len + len)
        @inbounds for k in 0:(len - 1)
            colors[old_len + 1 + k] = g_ec[lo + k]
            mults[old_len + 1 + k] = g_mult[lo + k]
        end
        push!(offsets, old_len + len + 1)
        id = cnt + 1
        t.count = id
        id == 8 && _sig_activate_ht!(t)
        return id
    end
    h = _sig_hash(g_ec, g_mult, lo, hi)
    mask = t.ht_mask
    slots = t.ht_slots
    hashes = t.ht_hashes
    slot = Int(h & mask) + 1
    @inbounds while true
        id = slots[slot]
        iszero(id) && break
        if hashes[slot] == h
            slo = offsets[id]
            shi = offsets[id + 1] - 1
            if shi - slo + 1 == len
                same = true
                for k in 0:(len - 1)
                    if colors[slo + k] != g_ec[lo + k] || mults[slo + k] != g_mult[lo + k]
                        same = false
                        break
                    end
                end
                same && return id
            end
        end
        slot = (slot & Int(mask)) + 1
    end
    old_len = length(colors)
    resize!(colors, old_len + len)
    resize!(mults, old_len + len)
    @inbounds for k in 0:(len - 1)
        colors[old_len + 1 + k] = g_ec[lo + k]
        mults[old_len + 1 + k] = g_mult[lo + k]
    end
    push!(offsets, old_len + len + 1)
    id = t.count + 1
    t.count = id
    @inbounds slots[slot] = id
    @inbounds hashes[slot] = h
    push!(t.ht_used, slot)
    if 2 * id >= length(slots)
        _sig_rehash!(t)
    end
    return id
end

struct _SigLess
    offsets::Vector{Int}
    colors::Vector{Int}
    mults::Vector{Int}
end

@inline function (lt::_SigLess)(a::Int, b::Int)::Bool
    @inbounds begin
        oa = lt.offsets[a]
        ob = lt.offsets[b]
        la = lt.offsets[a + 1] - oa
        lb = lt.offsets[b + 1] - ob
        la != lb && return la < lb
        for k in 0:(la - 1)
            ca = lt.colors[oa + k]
            cb = lt.colors[ob + k]
            ca != cb && return ca < cb
            ma = lt.mults[oa + k]
            mb = lt.mults[ob + k]
            ma != mb && return ma < mb
        end
        return false
    end
end

function _sig_canonicalize!(t::_SigTable)::Int
    L = t.count
    L == 0 && return 0
    resize!(t.order, L)
    resize!(t.raw_to_canon, L)
    if L == 1
        @inbounds t.order[1] = 1
        @inbounds t.raw_to_canon[1] = 1
        return 1
    end
    order = t.order
    @inbounds for i in 1:L
        order[i] = i
    end
    _heapsort!(order, L, _SigLess(t.offsets, t.colors, t.mults))
    raw_to_canon = t.raw_to_canon
    @inbounds for rank in 1:L
        raw_to_canon[order[rank]] = rank
    end
    return L
end

struct _VColorLoopLess
    vcolors::Vector{Int}
    loops::Vector{Int}
end

@inline function (lt::_VColorLoopLess)(a::Int, b::Int)::Bool
    @inbounds begin
        ca = lt.vcolors[a]
        cb = lt.vcolors[b]
        return ca != cb ? ca < cb : lt.loops[a] < lt.loops[b]
    end
end

# Zero-allocation scratch that compresses a ColoredMultigraph (or one weak component) into:
# - overflow-safe effective vertex colors `eff_colors[1:n] in 1:num_vcolors` (absorbing all
#   self-loop `(edge_color, multiplicity)` multisets while preserving original `g.colors`
#   ordering), and
# - canonical non-loop edge bundle IDs `edge_id[1:num_edges] in 1:num_bundles`, sorted by
#   `(edge_src, edge_dst)` with strictly unique pairs (and `edge_src < edge_dst` when `!D`).
mutable struct EdgeBundleScratch
    edge_sigs::_SigTable
    loop_sigs::_SigTable
    edge_src::Vector{Int}
    edge_dst::Vector{Int}
    edge_id::Vector{Int}
    vcolors::Vector{Int}
    v_loop::Vector{Int}
    v_order::Vector{Int}
    eff_colors::Vector{Int}
    layered_colors::Vector{Int}
    num_vertices::Int
    num_edges::Int
    num_bundles::Int
    num_vcolors::Int
end

function EdgeBundleScratch()
    return EdgeBundleScratch(
        _SigTable(),
        _SigTable(),
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        0,
        0,
        0,
        0,
    )
end

function _bundle_finalize!(eb::EdgeBundleScratch, n::Int)::Nothing
    L = _sig_canonicalize!(eb.edge_sigs)
    ne = length(eb.edge_id)
    if L > 1
        raw_to_canon = eb.edge_sigs.raw_to_canon
        eid = eb.edge_id
        @inbounds for e in 1:ne
            eid[e] = raw_to_canon[eid[e]]
        end
    end
    L_loop = _sig_canonicalize!(eb.loop_sigs)
    v_loop = eb.v_loop
    if L_loop > 0
        lmap = eb.loop_sigs.raw_to_canon
        @inbounds for i in 1:n
            r = v_loop[i]
            !iszero(r) && (v_loop[i] = lmap[r])
        end
    end

    resize!(eb.eff_colors, n)
    vcolors = eb.vcolors
    eff = eb.eff_colors
    uniform_vc = true
    if n > 0
        c0 = @inbounds vcolors[1]
        @inbounds for i in 2:n
            if vcolors[i] != c0
                uniform_vc = false
                break
            end
        end
    end
    if uniform_vc && L_loop == 0
        @inbounds for i in 1:n
            eff[i] = 1
        end
        eb.num_vcolors = n > 0 ? 1 : 0
    else
        resize!(eb.v_order, n)
        v_order = eb.v_order
        @inbounds for i in 1:n
            v_order[i] = i
        end
        _heapsort!(v_order, n, _VColorLoopLess(vcolors, v_loop))
        rank = 0
        prev_c = 0
        prev_l = -1
        @inbounds for idx in 1:n
            v = v_order[idx]
            cv = vcolors[v]
            lv = v_loop[v]
            if idx == 1 || cv != prev_c || lv != prev_l
                rank += 1
                prev_c = cv
                prev_l = lv
            end
            eff[v] = rank
        end
        eb.num_vcolors = rank
    end
    eb.num_vertices = n
    eb.num_edges = ne
    eb.num_bundles = L
    return nothing
end

function _bundle_load_graph!(
    eb::EdgeBundleScratch, g::ColoredMultigraph{D}, n::Int
)::Nothing where {D}
    _sig_reset!(eb.edge_sigs)
    _sig_reset!(eb.loop_sigs)
    empty!(eb.edge_src)
    empty!(eb.edge_dst)
    empty!(eb.edge_id)
    resize!(eb.vcolors, n)
    resize!(eb.v_loop, n)
    gcolors = g.colors
    offsets = g.offsets
    targets = g.targets
    ec = g.edge_colors
    mults = g.multiplicities
    vcolors = eb.vcolors
    v_loop = eb.v_loop
    esrc = eb.edge_src
    edst = eb.edge_dst
    eid = eb.edge_id
    @inbounds for u in 1:n
        vcolors[u] = gcolors[u]
        v_loop[u] = 0
        lo = offsets[u]
        hi = offsets[u + 1] - 1
        idx = lo
        while idx <= hi
            v = targets[idx]
            run_hi = idx
            while run_hi < hi && targets[run_hi + 1] == v
                run_hi += 1
            end
            if v == u
                v_loop[u] = _sig_intern!(eb.loop_sigs, ec, mults, idx, run_hi)
            else
                raw_id = _sig_intern!(eb.edge_sigs, ec, mults, idx, run_hi)
                push!(esrc, u)
                push!(edst, v)
                push!(eid, raw_id)
            end
            idx = run_hi + 1
        end
    end
    _bundle_finalize!(eb, n)
    return nothing
end

function _bundle_load_component!(
    eb::EdgeBundleScratch,
    g::ColoredMultigraph{D},
    verts::Vector{Int},
    first_v::Int,
    sz::Int,
    local_index::Vector{Int},
)::Nothing where {D}
    _sig_reset!(eb.edge_sigs)
    _sig_reset!(eb.loop_sigs)
    empty!(eb.edge_src)
    empty!(eb.edge_dst)
    empty!(eb.edge_id)
    resize!(eb.vcolors, sz)
    resize!(eb.v_loop, sz)
    gcolors = g.colors
    offsets = g.offsets
    targets = g.targets
    ec = g.edge_colors
    mults = g.multiplicities
    vcolors = eb.vcolors
    v_loop = eb.v_loop
    esrc = eb.edge_src
    edst = eb.edge_dst
    eid = eb.edge_id
    @inbounds for i in 1:sz
        u = verts[first_v + i - 1]
        vcolors[i] = gcolors[u]
        v_loop[i] = 0
        lo = offsets[u]
        hi = offsets[u + 1] - 1
        idx = lo
        while idx <= hi
            v = targets[idx]
            run_hi = idx
            while run_hi < hi && targets[run_hi + 1] == v
                run_hi += 1
            end
            lv = local_index[v]
            if lv == i
                v_loop[i] = _sig_intern!(eb.loop_sigs, ec, mults, idx, run_hi)
            else
                raw_id = _sig_intern!(eb.edge_sigs, ec, mults, idx, run_hi)
                push!(esrc, i)
                push!(edst, lv)
                push!(eid, raw_id)
            end
            idx = run_hi + 1
        end
    end
    _bundle_finalize!(eb, sz)
    return nothing
end

# Tier 1: Direct McKay-Piperno `b = ceil(log2(L + 1))` bit-layering from `EdgeBundleScratch`
# into `PackedRefinementScratch{N,W,I}` with 0 B warmed allocations and overflow-safe colors.
function _pb_load_layered!(
    p::PackedRefinementScratch{N,W,I}, eb::EdgeBundleScratch, directed::Bool, n::Int, b::Int
)::Nothing where {N,W,I<:Unsigned}
    N_layered = b * n
    out_rows = p.out_rows
    in_rows = p.in_rows
    z = _pb_zero(W)
    @inbounds for x in 1:N_layered
        out_rows[x] = z
    end
    if directed
        @inbounds for x in 1:N_layered
            in_rows[x] = z
        end
    end
    out_v = _pb_word_view(out_rows)
    in_v = _pb_word_view(in_rows)

    # Vertical cliques coupling all `b` layer copies of each original vertex `v in 1:n`.
    if b >= 2
        @inbounds for v in 1:n
            for j1 in 0:(b - 2)
                u1 = j1 * n + v
                u1_0 = u1 - 1
                u1_w = u1_0 >> 6
                u1_t = u1_0 & 63
                for j2 in (j1 + 1):(b - 1)
                    u2 = j2 * n + v
                    u2_0 = u2 - 1
                    u2_w = u2_0 >> 6
                    u2_t = u2_0 & 63
                    _pb_or_word_bit!(out_v, u1, u2_w, u2_t, Val(N))
                    _pb_or_word_bit!(out_v, u2, u1_w, u1_t, Val(N))
                    if directed
                        _pb_or_word_bit!(in_v, u1, u2_w, u2_t, Val(N))
                        _pb_or_word_bit!(in_v, u2, u1_w, u1_t, Val(N))
                    end
                end
            end
        end
    end

    # Bit-layer edges: bundle ID `cid in 1:L` sets layer `j` iff bit `j` of `cid` is 1.
    ne = eb.num_edges
    esrc = eb.edge_src
    edst = eb.edge_dst
    eid = eb.edge_id
    @inbounds for e in 1:ne
        u = esrc[e]
        v = edst[e]
        bits = UInt64(eid[e])
        while !iszero(bits)
            j = trailing_zeros(bits)
            bits &= bits - UInt64(1)
            ju = j * n + u
            jv = j * n + v
            jv0 = jv - 1
            _pb_or_word_bit!(out_v, ju, jv0 >> 6, jv0 & 63, Val(N))
            ju0 = ju - 1
            if !directed
                _pb_or_word_bit!(out_v, jv, ju0 >> 6, ju0 & 63, Val(N))
            else
                _pb_or_word_bit!(in_v, jv, ju0 >> 6, ju0 & 63, Val(N))
            end
        end
    end

    max_deg = 0
    sym = true
    @inbounds for x in 1:N_layered
        d = _pb_popcnt(out_rows[x])
        d > max_deg && (max_deg = d)
        if directed && sym && out_rows[x] != in_rows[x]
            sym = false
        end
    end
    p.symmetric = !directed || sym
    p.max_out_degree = max_deg
    p.n = N_layered

    # Overflow-safe layered vertex colors in `1:(b * C_v)`: layer 0 occupies `1:C_v`,
    # strictly smaller than layers `1:(b-1)`, so layer 0 always maps to canonical positions `1:n`.
    resize!(eb.layered_colors, N_layered)
    lcol = eb.layered_colors
    eff = eb.eff_colors
    C_v = eb.num_vcolors
    @inbounds for j in 0:(b - 1)
        base_v = j * n
        base_c = j * C_v
        for v in 1:n
            lcol[base_v + v] = base_c + eff[v]
        end
    end
    return nothing
end

# Tier 2: Loads `DirectedSparseRows` directly from `EdgeBundleScratch` with zero vertex blowup.
function _directed_rows_from_bundles!(
    rows::DirectedSparseRows,
    cursor::Vector{Int},
    eb::EdgeBundleScratch,
    directed::Bool,
    n::Int,
)::Nothing
    rows.num_vertices = n
    ne = eb.num_edges
    L = eb.num_bundles
    esrc = eb.edge_src
    edst = eb.edge_dst
    eid = eb.edge_id
    if !directed
        out_offsets = rows.out_offsets
        @inbounds for v in 1:(n + 1)
            out_offsets[v] = 0
        end
        @inbounds for e in 1:ne
            out_offsets[esrc[e] + 1] += 1
            out_offsets[edst[e] + 1] += 1
        end
        @inbounds out_offsets[1] = 1
        @inbounds for v in 1:n
            out_offsets[v + 1] += out_offsets[v]
            cursor[v] = out_offsets[v]
        end
        total = @inbounds out_offsets[n + 1] - 1
        length(rows.out_targets) < total && resize!(rows.out_targets, total)
        out_targets = rows.out_targets
        if L <= 1
            @inbounds for e in 1:ne
                u = esrc[e]
                v = edst[e]
                su = cursor[u]
                out_targets[su] = v
                cursor[u] = su + 1
                sv = cursor[v]
                out_targets[sv] = u
                cursor[v] = sv + 1
            end
            _directed_rows_complete!(
                rows, cursor, false, true; copy_in=false, known_simple=true
            )
        else
            length(rows.out_weights) < total && resize!(rows.out_weights, total)
            out_weights = rows.out_weights
            @inbounds for e in 1:ne
                u = esrc[e]
                v = edst[e]
                w = eid[e]
                su = cursor[u]
                out_targets[su] = v
                out_weights[su] = w
                cursor[u] = su + 1
                sv = cursor[v]
                out_targets[sv] = u
                out_weights[sv] = w
                cursor[v] = sv + 1
            end
            _directed_rows_complete_colored!(rows, cursor, true, L)
        end
    else
        length(rows.out_targets) < ne && resize!(rows.out_targets, ne)
        length(rows.in_sources) < ne && resize!(rows.in_sources, ne)
        if L >= 2
            length(rows.out_weights) < ne && resize!(rows.out_weights, ne)
            length(rows.in_weights) < ne && resize!(rows.in_weights, ne)
        end
        @inbounds for v in 1:(n + 1)
            rows.in_offsets[v] = 0
        end
        out_offsets = rows.out_offsets
        out_targets = rows.out_targets
        out_weights = rows.out_weights
        in_offsets = rows.in_offsets
        @inbounds out_offsets[1] = 1
        pos_u = 1
        @inbounds for e in 1:ne
            u = esrc[e]
            while pos_u < u
                pos_u += 1
                out_offsets[pos_u] = e
            end
            v = edst[e]
            out_targets[e] = v
            L >= 2 && (out_weights[e] = eid[e])
            in_offsets[v + 1] += 1
        end
        @inbounds while pos_u <= n
            pos_u += 1
            out_offsets[pos_u] = ne + 1
        end
        if L <= 1
            _directed_rows_complete!(rows, cursor, false, false; known_simple=true)
        else
            _directed_rows_complete_colored!(rows, cursor, false, L)
        end
    end
    return nothing
end

# --- Zero-allocation GraphBuilder CSR materialization scratch ---

struct BuilderScratch
    offsets::Vector{Int}
    targets::Vector{Int}
    edge_colors::Vector{Int}
    multiplicities::Vector{Int}
    cursor::Vector{Int}
    tmp_targets::Vector{Int}
    tmp_edge_colors::Vector{Int}
end

function BuilderScratch()
    return BuilderScratch(Int[], Int[], Int[], Int[], Int[], Int[], Int[])
end

# In-place zero-allocation paired introsort of `(targets[lo:hi], ec[lo:hi])` ascending
# lexicographically by `(target, edge_color)`.
function _sort_dst_ec_pairs!(
    targets::Vector{Int}, ec::Vector{Int}, lo::Int, hi::Int
)::Nothing
    @inbounds while hi - lo > 16
        mid = lo + ((hi - lo) >> 1)
        if targets[mid] < targets[lo] || (targets[mid] == targets[lo] && ec[mid] < ec[lo])
            targets[lo], targets[mid] = targets[mid], targets[lo]
            ec[lo], ec[mid] = ec[mid], ec[lo]
        end
        if targets[hi] < targets[lo] || (targets[hi] == targets[lo] && ec[hi] < ec[lo])
            targets[lo], targets[hi] = targets[hi], targets[lo]
            ec[lo], ec[hi] = ec[hi], ec[lo]
        end
        if targets[hi] < targets[mid] || (targets[hi] == targets[mid] && ec[hi] < ec[mid])
            targets[mid], targets[hi] = targets[hi], targets[mid]
            ec[mid], ec[hi] = ec[hi], ec[mid]
        end
        pt = targets[mid]
        pc = ec[mid]
        i = lo
        j = hi
        while i <= j
            while targets[i] < pt || (targets[i] == pt && ec[i] < pc)
                i += 1
            end
            while targets[j] > pt || (targets[j] == pt && ec[j] > pc)
                j -= 1
            end
            if i <= j
                targets[i], targets[j] = targets[j], targets[i]
                ec[i], ec[j] = ec[j], ec[i]
                i += 1
                j -= 1
            end
        end
        if j - lo < hi - i
            lo < j && _sort_dst_ec_pairs!(targets, ec, lo, j)
            lo = i
        else
            i < hi && _sort_dst_ec_pairs!(targets, ec, i, hi)
            hi = j
        end
    end
    @inbounds for i in (lo + 1):hi
        dt = targets[i]
        dc = ec[i]
        j = i - 1
        while j >= lo && (targets[j] > dt || (targets[j] == dt && ec[j] > dc))
            targets[j + 1] = targets[j]
            ec[j + 1] = ec[j]
            j -= 1
        end
        targets[j + 1] = dt
        ec[j + 1] = dc
    end
    return nothing
end

# Materializes `b::GraphBuilder{ColoredMultigraph{D}}` into a canonical CSR view backed by
# `bs` with 0 B warmed allocations. The returned `ColoredMultigraph{D}` is bit-for-bit
# identical to `ColoredMultigraph{D}(b)`.
function _materialize_builder_csr!(
    bs::BuilderScratch, b::GraphBuilder{ColoredMultigraph{D}}
)::ColoredMultigraph{D} where {D}
    n = length(b.colors)
    m = length(b.sources)
    offsets = bs.offsets
    resize!(offsets, n + 1)
    if iszero(m)
        @inbounds for i in 1:(n + 1)
            offsets[i] = 1
        end
        empty!(bs.targets)
        empty!(bs.edge_colors)
        empty!(bs.multiplicities)
        return ColoredMultigraph{D}(
            b.colors, offsets, bs.targets, bs.edge_colors, bs.multiplicities, 0
        )
    end
    @inbounds for i in 1:(n + 1)
        offsets[i] = 0
    end
    bsrc = b.sources
    bdst = b.targets
    bec = b.edge_colors
    @inbounds for k in 1:m
        u = bsrc[k]
        v = bdst[k]
        src = (!D && u > v) ? v : u
        offsets[src + 1] += 1
    end
    cursor = bs.cursor
    resize!(cursor, n)
    @inbounds offsets[1] = 1
    @inbounds for u in 1:n
        offsets[u + 1] += offsets[u]
        cursor[u] = offsets[u]
    end
    tmp_t = bs.tmp_targets
    tmp_c = bs.tmp_edge_colors
    resize!(tmp_t, m)
    resize!(tmp_c, m)
    @inbounds for k in 1:m
        u = bsrc[k]
        v = bdst[k]
        src, dst = (!D && u > v) ? (v, u) : (u, v)
        p = cursor[src]
        cursor[src] = p + 1
        tmp_t[p] = dst
        tmp_c[p] = bec[k]
    end
    out_t = bs.targets
    out_c = bs.edge_colors
    out_m = bs.multiplicities
    resize!(out_t, m)
    resize!(out_c, m)
    resize!(out_m, m)
    out_pos = 0
    @inbounds for u in 1:n
        lo = offsets[u]
        hi = offsets[u + 1] - 1
        offsets[u] = out_pos + 1
        lo > hi && continue
        if hi == lo + 1
            if tmp_t[hi] < tmp_t[lo] || (tmp_t[hi] == tmp_t[lo] && tmp_c[hi] < tmp_c[lo])
                tmp_t[lo], tmp_t[hi] = tmp_t[hi], tmp_t[lo]
                tmp_c[lo], tmp_c[hi] = tmp_c[hi], tmp_c[lo]
            end
        elseif hi > lo + 1
            _sort_dst_ec_pairs!(tmp_t, tmp_c, lo, hi)
        end
        last_t = tmp_t[lo]
        last_c = tmp_c[lo]
        out_pos += 1
        out_t[out_pos] = last_t
        out_c[out_pos] = last_c
        out_m[out_pos] = 1
        for k in (lo + 1):hi
            t = tmp_t[k]
            c = tmp_c[k]
            if t == last_t && c == last_c
                out_m[out_pos] += 1
            else
                out_pos += 1
                out_t[out_pos] = t
                out_c[out_pos] = c
                out_m[out_pos] = 1
                last_t = t
                last_c = c
            end
        end
    end
    @inbounds offsets[n + 1] = out_pos + 1
    resize!(out_t, out_pos)
    resize!(out_c, out_pos)
    resize!(out_m, out_pos)
    return ColoredMultigraph{D}(b.colors, offsets, out_t, out_c, out_m, m)
end

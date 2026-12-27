module GraphCombinationsCABI

using GraphCombinations:
    AutomorphismGroup,
    Canonicalization,
    CanonicalizationWorkspace,
    ColoredMultigraph,
    automorphism_group!,
    canonical_permutation,
    canonical_rank,
    canonicalize!,
    num_generators

const GC_OK = Int32(0)
const GC_ERR_NULL = Int32(1)
const GC_ERR_INVALID_ARG = Int32(2)
const GC_ERR_BUFFER_TOO_SMALL = Int32(3)
const GC_ERR_OVERFLOW = Int32(4)
const GC_ERR_INTERNAL = Int32(5)

mutable struct CSRStaging
    colors::Vector{Int}
    offsets::Vector{Int}
    targets::Vector{Int}
    edge_colors::Vector{Int}
    multiplicities::Vector{Int}
    tmp_src::Vector{Int}
    tmp_dst::Vector{Int}
    tmp_ec::Vector{Int}
    tmp_mult::Vector{Int}
    tmp_ord::Vector{Int}
end

function CSRStaging(cap::Int)
    st = CSRStaging(Int[], Int[], Int[], Int[], Int[], Int[], Int[], Int[], Int[], Int[])
    if cap > 0
        sizehint!(st.colors, cap)
        sizehint!(st.offsets, cap + 1)
    end
    return st
end

mutable struct CanonEdgeTable
    vcolors::Vector{Int}
    src::Vector{Int}
    dst::Vector{Int}
    ec::Vector{Int}
    mult::Vector{Int}
    ord::Vector{Int}
end

function CanonEdgeTable(cap::Int)
    tbl = CanonEdgeTable(Int[], Int[], Int[], Int[], Int[], Int[])
    if cap > 0
        sizehint!(tbl.vcolors, cap)
    end
    return tbl
end

mutable struct CWorkspaceHandle
    ws::CanonicalizationWorkspace
    stage1::CSRStaging
    stage2::CSRStaging
    canon1::CanonEdgeTable
    canon2::CanonEdgeTable
    iso_perm1::Vector{Int}
    iso_rank1::Vector{Int}
    color_tmp1::Vector{Int}
    color_tmp2::Vector{Int}
    cached_gen_offsets::Vector{Int32}
    cached_gen_domain::Vector{Int32}
    cached_gen_images::Vector{Int32}
    cached_num_gens::Int
    cached_total_support::Int
    has_cached_gens::Bool
end

function CWorkspaceHandle(initial_capacity::Int)
    cap = max(initial_capacity, 0)
    h = CWorkspaceHandle(
        CanonicalizationWorkspace(),
        CSRStaging(cap),
        CSRStaging(cap),
        CanonEdgeTable(cap),
        CanonEdgeTable(cap),
        Int[],
        Int[],
        Int[],
        Int[],
        Int32[],
        Int32[],
        Int32[],
        0,
        0,
        false,
    )
    if cap > 0
        sizehint!(h.iso_perm1, cap)
        sizehint!(h.iso_rank1, cap)
    end
    return h
end

const _ROOT_LOCK = ReentrantLock()
const _ROOTS = IdDict{Ptr{Cvoid},CWorkspaceHandle}()

@inline function _lookup_workspace(ptr::Ptr{Cvoid})::Union{CWorkspaceHandle,Nothing}
    lock(_ROOT_LOCK)
    try
        return get(_ROOTS, ptr, nothing)
    finally
        unlock(_ROOT_LOCK)
    end
end

# --- Zero-allocation in-place heapsorts ---

@inline function _edge_triple_less(
    src::Vector{Int}, dst::Vector{Int}, ec::Vector{Int}, a::Int, b::Int
)::Bool
    @inbounds begin
        sa, sb = src[a], src[b]
        sa != sb && return sa < sb
        da, db = dst[a], dst[b]
        da != db && return da < db
        return ec[a] < ec[b]
    end
end

function _heapsort_edge_indices!(
    ord::Vector{Int}, src::Vector{Int}, dst::Vector{Int}, ec::Vector{Int}, count::Int
)::Nothing
    count <= 1 && return nothing
    @inbounds for start in (count >> 1):-1:1
        root = start
        val = ord[root]
        while true
            child = root << 1
            child > count && break
            if child < count && _edge_triple_less(src, dst, ec, ord[child], ord[child + 1])
                child += 1
            end
            if _edge_triple_less(src, dst, ec, val, ord[child])
                ord[root] = ord[child]
                root = child
            else
                break
            end
        end
        ord[root] = val
    end
    @inbounds for last in count:-1:2
        val = ord[last]
        ord[last] = ord[1]
        root = 1
        lim = last - 1
        while true
            child = root << 1
            child > lim && break
            if child < lim && _edge_triple_less(src, dst, ec, ord[child], ord[child + 1])
                child += 1
            end
            if _edge_triple_less(src, dst, ec, val, ord[child])
                ord[root] = ord[child]
                root = child
            else
                break
            end
        end
        ord[root] = val
    end
    return nothing
end

function _heapsort_ints!(arr::Vector{Int}, count::Int)::Nothing
    count <= 1 && return nothing
    @inbounds for start in (count >> 1):-1:1
        root = start
        val = arr[root]
        while true
            child = root << 1
            child > count && break
            if child < count && arr[child] < arr[child + 1]
                child += 1
            end
            if val < arr[child]
                arr[root] = arr[child]
                root = child
            else
                break
            end
        end
        arr[root] = val
    end
    @inbounds for last in count:-1:2
        val = arr[last]
        arr[last] = arr[1]
        root = 1
        lim = last - 1
        while true
            child = root << 1
            child > lim && break
            if child < lim && arr[child] < arr[child + 1]
                child += 1
            end
            if val < arr[child]
                arr[root] = arr[child]
                root = child
            else
                break
            end
        end
        arr[root] = val
    end
    return nothing
end

# --- CSR validation and zero-alloc staging into ColoredMultigraph{D} ---

function _stage_csr!(
    st::CSRStaging,
    ::Val{D},
    n_in::Int32,
    c_offsets::Ptr{Int32},
    c_targets::Ptr{Int32},
    c_vcolors::Ptr{Int32},
    c_ecolors::Ptr{Int32},
    c_mults::Ptr{Int32},
)::Tuple{Int32,Int} where {D}
    n = Int(n_in)
    n < 0 && return (GC_ERR_INVALID_ARG, 0)
    if n == 0
        if c_offsets != C_NULL
            unsafe_load(c_offsets, 1) == Int32(0) || return (GC_ERR_INVALID_ARG, 0)
        end
        resize!(st.colors, 0)
        resize!(st.offsets, 1)
        @inbounds st.offsets[1] = 1
        resize!(st.targets, 0)
        resize!(st.edge_colors, 0)
        resize!(st.multiplicities, 0)
        return (GC_OK, 0)
    end

    c_offsets == C_NULL && return (GC_ERR_NULL, 0)
    unsafe_load(c_offsets, 1) == Int32(0) || return (GC_ERR_INVALID_ARG, 0)

    prev_off = Int32(0)
    for u in 1:n
        cur_off = unsafe_load(c_offsets, u + 1)
        cur_off < prev_off && return (GC_ERR_INVALID_ARG, 0)
        prev_off = cur_off
    end
    m = Int(prev_off)
    m < 0 && return (GC_ERR_INVALID_ARG, 0)
    m > 0 && c_targets == C_NULL && return (GC_ERR_NULL, 0)

    # Load vertex colors.
    colors = st.colors
    resize!(colors, n)
    if c_vcolors == C_NULL
        @inbounds for i in 1:n
            colors[i] = 1
        end
    else
        @inbounds for i in 1:n
            colors[i] = Int(unsafe_load(c_vcolors, i))
        end
    end

    offsets = st.offsets
    targets = st.targets
    ecolors = st.edge_colors
    mults = st.multiplicities
    resize!(offsets, n + 1)
    resize!(targets, m)
    resize!(ecolors, m)
    resize!(mults, m)

    # Single-pass load and validation; also detects if already canonical CSR.
    fast = true
    total_edges = 0
    @inbounds offsets[1] = 1
    for u in 1:n
        lo = Int(unsafe_load(c_offsets, u))
        hi = Int(unsafe_load(c_offsets, u + 1))
        @inbounds offsets[u + 1] = hi + 1
        prev_v = 0
        prev_ec = 0
        for idx in (lo + 1):hi
            v0 = Int(unsafe_load(c_targets, idx))
            (0 <= v0 < n) || return (GC_ERR_INVALID_ARG, 0)
            v = v0 + 1
            ec = c_ecolors == C_NULL ? 1 : Int(unsafe_load(c_ecolors, idx))
            ml = c_mults == C_NULL ? 1 : Int(unsafe_load(c_mults, idx))
            ml < 0 && return (GC_ERR_INVALID_ARG, 0)

            total_edges, ov = Base.add_with_overflow(total_edges, ml)
            ov && return (GC_ERR_OVERFLOW, 0)

            if fast
                if (!D && u > v) || ml == 0
                    fast = false
                elseif idx > lo + 1 && (v < prev_v || (v == prev_v && ec <= prev_ec))
                    fast = false
                else
                    @inbounds targets[idx] = v
                    @inbounds ecolors[idx] = ec
                    @inbounds mults[idx] = ml
                    prev_v = v
                    prev_ec = ec
                end
            end
        end
    end

    fast && return (GC_OK, total_edges)

    # General normalization path: orient undirected edges, skip mult == 0, sort, merge duplicates.
    tmp_src = st.tmp_src
    tmp_dst = st.tmp_dst
    tmp_ec = st.tmp_ec
    tmp_mult = st.tmp_mult
    tmp_ord = st.tmp_ord
    resize!(tmp_src, m)
    resize!(tmp_dst, m)
    resize!(tmp_ec, m)
    resize!(tmp_mult, m)
    resize!(tmp_ord, m)

    kept = 0
    for u in 1:n
        lo = Int(unsafe_load(c_offsets, u))
        hi = Int(unsafe_load(c_offsets, u + 1))
        for idx in (lo + 1):hi
            ml = c_mults == C_NULL ? 1 : Int(unsafe_load(c_mults, idx))
            ml == 0 && continue
            v = Int(unsafe_load(c_targets, idx)) + 1
            ec = c_ecolors == C_NULL ? 1 : Int(unsafe_load(c_ecolors, idx))
            src_v, dst_v = (!D && u > v) ? (v, u) : (u, v)
            kept += 1
            @inbounds begin
                tmp_src[kept] = src_v
                tmp_dst[kept] = dst_v
                tmp_ec[kept] = ec
                tmp_mult[kept] = ml
                tmp_ord[kept] = kept
            end
        end
    end

    _heapsort_edge_indices!(tmp_ord, tmp_src, tmp_dst, tmp_ec, kept)

    @inbounds for i in 1:(n + 1)
        offsets[i] = 0
    end
    out_len = 0
    last_src = 0
    last_dst = 0
    last_ec = 0
    @inbounds for i in 1:kept
        pos = tmp_ord[i]
        s = tmp_src[pos]
        d = tmp_dst[pos]
        c = tmp_ec[pos]
        ml = tmp_mult[pos]
        if out_len > 0 && s == last_src && d == last_dst && c == last_ec
            summed, ov = Base.add_with_overflow(mults[out_len], ml)
            ov && return (GC_ERR_OVERFLOW, 0)
            mults[out_len] = summed
        else
            out_len += 1
            targets[out_len] = d
            ecolors[out_len] = c
            mults[out_len] = ml
            offsets[s + 1] += 1
            last_src = s
            last_dst = d
            last_ec = c
        end
    end
    resize!(targets, out_len)
    resize!(ecolors, out_len)
    resize!(mults, out_len)
    @inbounds offsets[1] = 1
    @inbounds for u in 1:n
        offsets[u + 1] += offsets[u]
    end
    return (GC_OK, total_edges)
end

@inline function _staged_graph(
    st::CSRStaging, ::Val{D}, total_edges::Int
)::ColoredMultigraph{D} where {D}
    return ColoredMultigraph{D}(
        st.colors, st.offsets, st.targets, st.edge_colors, st.multiplicities, total_edges
    )
end

# --- Order computation without BigInt ---

function _compute_order_stats(
    order::Int, factors::AbstractVector{Int}
)::Tuple{UInt64,Float64,Int}
    if order > 0
        u64 = UInt64(order)
        lg10 = log10(Float64(order))
        nf = order == 1 ? 0 : 1
        return (u64, lg10, nf)
    end
    u64 = UInt64(1)
    overflowed = false
    lg10 = 0.0
    nf = 0
    @inbounds for i in eachindex(factors)
        f = factors[i]
        f > 1 || continue
        nf += 1
        lg10 += log10(Float64(f))
        if !overflowed
            u64, ov = Base.mul_with_overflow(u64, UInt64(f))
            if ov
                overflowed = true
                u64 = UInt64(0)
            end
        end
    end
    return (u64, lg10, nf)
end

function _write_factors!(
    factors_out::Ptr{UInt64}, order::Int, factors::AbstractVector{Int}
)::Nothing
    if order > 1
        unsafe_store!(factors_out, UInt64(order), 1)
    elseif order == 0
        pos = 0
        @inbounds for i in eachindex(factors)
            f = factors[i]
            f > 1 || continue
            pos += 1
            unsafe_store!(factors_out, UInt64(f), pos)
        end
    end
    return nothing
end

# --- Canonical edge table builder (no ColoredGraph allocation) ---

function _build_canon_table!(
    tbl::CanonEdgeTable,
    g::ColoredMultigraph{D},
    perm::AbstractVector{Int},
    rank::AbstractVector{Int},
)::Int where {D}
    n = length(g.colors)
    vcolors = tbl.vcolors
    resize!(vcolors, n)
    @inbounds for i in 1:n
        vcolors[i] = g.colors[perm[i]]
    end

    k_edges = length(g.targets)
    src = tbl.src
    dst = tbl.dst
    ec = tbl.ec
    mult = tbl.mult
    ord = tbl.ord
    resize!(src, k_edges)
    resize!(dst, k_edges)
    resize!(ec, k_edges)
    resize!(mult, k_edges)
    resize!(ord, k_edges)

    pos = 0
    @inbounds for u in 1:n
        cu = rank[u]
        for idx in g.offsets[u]:(g.offsets[u + 1] - 1)
            cv = rank[g.targets[idx]]
            s_v, d_v = (!D && cu > cv) ? (cv, cu) : (cu, cv)
            pos += 1
            src[pos] = s_v
            dst[pos] = d_v
            ec[pos] = g.edge_colors[idx]
            mult[pos] = g.multiplicities[idx]
            ord[pos] = pos
        end
    end
    _heapsort_edge_indices!(ord, src, dst, ec, pos)
    return pos
end

# --- Deterministic 128-bit canonical hash ---

@inline function _mix64(x::UInt64)::UInt64
    x = (x ⊻ (x >> 30)) * 0xbf58476d1ce4e5b9
    x = (x ⊻ (x >> 27)) * 0x94d049bb133111eb
    return x ⊻ (x >> 31)
end

@inline function _absorb128(lo::UInt64, hi::UInt64, val::UInt64)::Tuple{UInt64,UInt64}
    m = _mix64(val)
    lo = _mix64(lo ⊻ m) + hi
    hi = _mix64(hi ⊻ (m * 0x9e3779b97f4a7c15)) + lo
    return (lo, hi)
end

function _hash_canon_table(
    tbl::CanonEdgeTable, directed::Bool, n::Int, total_edges::Int, k_edges::Int
)::Tuple{UInt64,UInt64}
    lo = 0x243f6a8885a308d3
    hi = 0x13198a2e03707344

    lo, hi = _absorb128(lo, hi, directed ? UInt64(1) : UInt64(0))
    lo, hi = _absorb128(lo, hi, UInt64(n))
    lo, hi = _absorb128(lo, hi, UInt64(total_edges))
    lo, hi = _absorb128(lo, hi, UInt64(k_edges))

    vcolors = tbl.vcolors
    @inbounds for i in 1:n
        lo, hi = _absorb128(lo, hi, reinterpret(UInt64, Int64(vcolors[i])))
    end

    lo, hi = _absorb128(lo, hi, 0xa0761d6478bd642f)

    src = tbl.src
    dst = tbl.dst
    ec = tbl.ec
    mult = tbl.mult
    ord = tbl.ord
    @inbounds for i in 1:k_edges
        idx = ord[i]
        lo, hi = _absorb128(lo, hi, UInt64(src[idx]))
        lo, hi = _absorb128(lo, hi, UInt64(dst[idx]))
        lo, hi = _absorb128(lo, hi, reinterpret(UInt64, Int64(ec[idx])))
        lo, hi = _absorb128(lo, hi, UInt64(mult[idx]))
    end

    lo, hi = _absorb128(lo, hi, 0xe7037ed1a0b428db)
    lo, hi = _absorb128(lo, hi, 0x8ebc6af09c88c6e3)
    return (lo, hi)
end

# --- Monomorphic typed implementations ---

function _canonicalize_typed!(
    h::CWorkspaceHandle,
    ::Val{D},
    n::Int32,
    offsets::Ptr{Int32},
    targets::Ptr{Int32},
    vcolors::Ptr{Int32},
    ecolors::Ptr{Int32},
    mults::Ptr{Int32},
    perm_out::Ptr{Int32},
    rank_out::Ptr{Int32},
    order_u64_out::Ptr{UInt64},
    order_log10_out::Ptr{Float64},
    factors_out::Ptr{UInt64},
    factors_cap::Int32,
    factors_len_out::Ptr{Int32},
)::Int32 where {D}
    n_int = Int(n)
    n_int < 0 && return GC_ERR_INVALID_ARG
    n_int > 0 && perm_out == C_NULL && return GC_ERR_NULL
    factors_out != C_NULL && factors_cap < Int32(0) && return GC_ERR_INVALID_ARG

    status, total_edges = _stage_csr!(
        h.stage1, Val(D), n, offsets, targets, vcolors, ecolors, mults
    )
    status == GC_OK || return status

    g = _staged_graph(h.stage1, Val(D), total_edges)
    c = canonicalize!(h.ws, g)
    perm = canonical_permutation(c)

    @inbounds for i in 1:n_int
        unsafe_store!(perm_out, Int32(perm[i] - 1), i)
    end
    if rank_out != C_NULL
        @inbounds for v in 1:n_int
            unsafe_store!(rank_out, Int32(canonical_rank(c, v) - 1), v)
        end
    end

    order_u64, order_log10, num_factors = _compute_order_stats(c.order, c.factors)
    if order_u64_out != C_NULL
        unsafe_store!(order_u64_out, order_u64, 1)
    end
    if order_log10_out != C_NULL
        unsafe_store!(order_log10_out, order_log10, 1)
    end
    if factors_len_out != C_NULL
        unsafe_store!(factors_len_out, Int32(num_factors), 1)
    end
    if factors_out != C_NULL
        Int(factors_cap) < num_factors && return GC_ERR_BUFFER_TOO_SMALL
        _write_factors!(factors_out, c.order, c.factors)
    end
    return GC_OK
end

function _canonical_hash128_typed!(
    h::CWorkspaceHandle,
    ::Val{D},
    n::Int32,
    offsets::Ptr{Int32},
    targets::Ptr{Int32},
    vcolors::Ptr{Int32},
    ecolors::Ptr{Int32},
    mults::Ptr{Int32},
    hash_lo_out::Ptr{UInt64},
    hash_hi_out::Ptr{UInt64},
)::Int32 where {D}
    status, total_edges = _stage_csr!(
        h.stage1, Val(D), n, offsets, targets, vcolors, ecolors, mults
    )
    status == GC_OK || return status

    g = _staged_graph(h.stage1, Val(D), total_edges)
    c = canonicalize!(h.ws, g)
    k_edges = _build_canon_table!(h.canon1, g, canonical_permutation(c), c.rank)
    lo, hi = _hash_canon_table(h.canon1, D, Int(n), total_edges, k_edges)
    unsafe_store!(hash_lo_out, lo, 1)
    unsafe_store!(hash_hi_out, hi, 1)
    return GC_OK
end

function _copy_cached_gens_to_c(
    h::CWorkspaceHandle,
    gen_offsets_out::Ptr{Int32},
    gen_offsets_cap::Int32,
    gen_domain_out::Ptr{Int32},
    gen_images_out::Ptr{Int32},
    gen_support_cap::Int32,
)::Int32
    gen_offsets_cap < Int32(0) && return GC_ERR_INVALID_ARG
    gen_support_cap < Int32(0) && return GC_ERR_INVALID_ARG

    ng = h.cached_num_gens
    total_supp = h.cached_total_support

    (Int(gen_offsets_cap) < ng + 1 || Int(gen_support_cap) < total_supp) &&
        return GC_ERR_BUFFER_TOO_SMALL
    total_supp > 0 &&
        (gen_domain_out == C_NULL || gen_images_out == C_NULL) &&
        return GC_ERR_NULL

    coff = h.cached_gen_offsets
    cdom = h.cached_gen_domain
    cimg = h.cached_gen_images
    @inbounds for i in 1:(ng + 1)
        unsafe_store!(gen_offsets_out, coff[i], i)
    end
    @inbounds for j in 1:total_supp
        unsafe_store!(gen_domain_out, cdom[j], j)
        unsafe_store!(gen_images_out, cimg[j], j)
    end
    return GC_OK
end

function _automorphism_group_typed!(
    h::CWorkspaceHandle,
    ::Val{D},
    n::Int32,
    offsets::Ptr{Int32},
    targets::Ptr{Int32},
    vcolors::Ptr{Int32},
    ecolors::Ptr{Int32},
    mults::Ptr{Int32},
    orbits_out::Ptr{Int32},
    order_u64_out::Ptr{UInt64},
    order_log10_out::Ptr{Float64},
    num_gens_out::Ptr{Int32},
    total_support_out::Ptr{Int32},
    gen_offsets_out::Ptr{Int32},
    gen_offsets_cap::Int32,
    gen_domain_out::Ptr{Int32},
    gen_images_out::Ptr{Int32},
    gen_support_cap::Int32,
)::Int32 where {D}
    status, total_edges = _stage_csr!(
        h.stage1, Val(D), n, offsets, targets, vcolors, ecolors, mults
    )
    status == GC_OK || return status

    g = _staged_graph(h.stage1, Val(D), total_edges)
    G = automorphism_group!(h.ws, g)

    n_int = Int(n)
    ng = num_generators(G)
    total_supp = length(G.gen_domain)

    # Cache 0-based sparse generator CSR in workspace handle.
    coff = h.cached_gen_offsets
    cdom = h.cached_gen_domain
    cimg = h.cached_gen_images
    resize!(coff, ng + 1)
    @inbounds for i in 1:(ng + 1)
        coff[i] = Int32(G.gen_offsets[i] - 1)
    end
    resize!(cdom, total_supp)
    resize!(cimg, total_supp)
    @inbounds for j in 1:total_supp
        cdom[j] = Int32(G.gen_domain[j] - 1)
        cimg[j] = Int32(G.gen_images[j] - 1)
    end
    h.cached_num_gens = ng
    h.cached_total_support = total_supp
    h.has_cached_gens = true

    if orbits_out != C_NULL
        orbs = G.orbits
        @inbounds for v in 1:n_int
            unsafe_store!(orbits_out, Int32(orbs[v] - 1), v)
        end
    end

    order_u64, order_log10, _ = _compute_order_stats(G.order, G.factors)
    if order_u64_out != C_NULL
        unsafe_store!(order_u64_out, order_u64, 1)
    end
    if order_log10_out != C_NULL
        unsafe_store!(order_log10_out, order_log10, 1)
    end
    if num_gens_out != C_NULL
        unsafe_store!(num_gens_out, Int32(ng), 1)
    end
    if total_support_out != C_NULL
        unsafe_store!(total_support_out, Int32(total_supp), 1)
    end

    if gen_offsets_out == C_NULL
        return GC_OK
    end
    return _copy_cached_gens_to_c(
        h, gen_offsets_out, gen_offsets_cap, gen_domain_out, gen_images_out, gen_support_cap
    )
end

function _is_isomorphic_typed!(
    h::CWorkspaceHandle,
    ::Val{D},
    n::Int32,
    offsets1::Ptr{Int32},
    targets1::Ptr{Int32},
    vcolors1::Ptr{Int32},
    ecolors1::Ptr{Int32},
    mults1::Ptr{Int32},
    offsets2::Ptr{Int32},
    targets2::Ptr{Int32},
    vcolors2::Ptr{Int32},
    ecolors2::Ptr{Int32},
    mults2::Ptr{Int32},
    isomorphic_out::Ptr{UInt8},
    iso_out::Ptr{Int32},
)::Int32 where {D}
    s1, total1 = _stage_csr!(
        h.stage1, Val(D), n, offsets1, targets1, vcolors1, ecolors1, mults1
    )
    s1 == GC_OK || return s1
    s2, total2 = _stage_csr!(
        h.stage2, Val(D), n, offsets2, targets2, vcolors2, ecolors2, mults2
    )
    s2 == GC_OK || return s2

    g1 = _staged_graph(h.stage1, Val(D), total1)
    g2 = _staged_graph(h.stage2, Val(D), total2)

    if total1 != total2 || length(g1.targets) != length(g2.targets)
        unsafe_store!(isomorphic_out, UInt8(0), 1)
        return GC_OK
    end

    n_int = Int(n)
    if n_int == 0
        unsafe_store!(isomorphic_out, UInt8(1), 1)
        return GC_OK
    end

    # Quick vertex color multiset check.
    ct1 = h.color_tmp1
    ct2 = h.color_tmp2
    resize!(ct1, n_int)
    resize!(ct2, n_int)
    @inbounds for i in 1:n_int
        ct1[i] = g1.colors[i]
        ct2[i] = g2.colors[i]
    end
    _heapsort_ints!(ct1, n_int)
    _heapsort_ints!(ct2, n_int)
    @inbounds for i in 1:n_int
        if ct1[i] != ct2[i]
            unsafe_store!(isomorphic_out, UInt8(0), 1)
            return GC_OK
        end
    end

    # Canonicalize g1 and snapshot perm1 + canonical table 1.
    c1 = canonicalize!(h.ws, g1)
    perm1 = canonical_permutation(c1)
    ip1 = h.iso_perm1
    ir1 = h.iso_rank1
    resize!(ip1, n_int)
    resize!(ir1, n_int)
    @inbounds for i in 1:n_int
        ip1[i] = perm1[i]
        ir1[i] = canonical_rank(c1, i)
    end
    k1 = _build_canon_table!(h.canon1, g1, ip1, ir1)

    # Canonicalize g2 and compare canonical vertex colors + sorted canonical edges.
    c2 = canonicalize!(h.ws, g2)
    perm2 = canonical_permutation(c2)
    k2 = _build_canon_table!(h.canon2, g2, perm2, c2.rank)

    if k1 != k2
        unsafe_store!(isomorphic_out, UInt8(0), 1)
        return GC_OK
    end

    vc1 = h.canon1.vcolors
    vc2 = h.canon2.vcolors
    @inbounds for i in 1:n_int
        if vc1[i] != vc2[i]
            unsafe_store!(isomorphic_out, UInt8(0), 1)
            return GC_OK
        end
    end

    t1 = h.canon1
    t2 = h.canon2
    @inbounds for i in 1:k1
        i1 = t1.ord[i]
        i2 = t2.ord[i]
        if t1.src[i1] != t2.src[i2] ||
            t1.dst[i1] != t2.dst[i2] ||
            t1.ec[i1] != t2.ec[i2] ||
            t1.mult[i1] != t2.mult[i2]
            unsafe_store!(isomorphic_out, UInt8(0), 1)
            return GC_OK
        end
    end

    unsafe_store!(isomorphic_out, UInt8(1), 1)
    if iso_out != C_NULL
        @inbounds for v2 in 1:n_int
            v1 = ip1[canonical_rank(c2, v2)]
            unsafe_store!(iso_out, Int32(v1 - 1), v2)
        end
    end
    return GC_OK
end

# --- C-callable exported entrypoints ---

Base.@ccallable function gc_workspace_create(initial_capacity::Int32)::Ptr{Cvoid}
    try
        initial_capacity < Int32(0) && return C_NULL
        h = CWorkspaceHandle(Int(initial_capacity))
        ptr = pointer_from_objref(h)
        lock(_ROOT_LOCK)
        try
            _ROOTS[ptr] = h
        finally
            unlock(_ROOT_LOCK)
        end
        return ptr
    catch
        return C_NULL
    end
end

Base.@ccallable function gc_workspace_destroy(ws::Ptr{Cvoid})::Cvoid
    ws == C_NULL && return nothing
    try
        lock(_ROOT_LOCK)
        try
            delete!(_ROOTS, ws)
        finally
            unlock(_ROOT_LOCK)
        end
    catch
    end
    return nothing
end

Base.@ccallable function gc_canonicalize_csr(
    ws::Ptr{Cvoid},
    n::Int32,
    directed::UInt8,
    offsets::Ptr{Int32},
    targets::Ptr{Int32},
    vcolors::Ptr{Int32},
    ecolors::Ptr{Int32},
    mults::Ptr{Int32},
    perm_out::Ptr{Int32},
    rank_out::Ptr{Int32},
    order_u64_out::Ptr{UInt64},
    order_log10_out::Ptr{Float64},
    factors_out::Ptr{UInt64},
    factors_cap::Int32,
    factors_len_out::Ptr{Int32},
)::Int32
    try
        ws == C_NULL && return GC_ERR_NULL
        h = _lookup_workspace(ws)
        h === nothing && return GC_ERR_INVALID_ARG
        if directed != UInt8(0)
            return _canonicalize_typed!(
                h,
                Val(true),
                n,
                offsets,
                targets,
                vcolors,
                ecolors,
                mults,
                perm_out,
                rank_out,
                order_u64_out,
                order_log10_out,
                factors_out,
                factors_cap,
                factors_len_out,
            )
        else
            return _canonicalize_typed!(
                h,
                Val(false),
                n,
                offsets,
                targets,
                vcolors,
                ecolors,
                mults,
                perm_out,
                rank_out,
                order_u64_out,
                order_log10_out,
                factors_out,
                factors_cap,
                factors_len_out,
            )
        end
    catch
        return GC_ERR_INTERNAL
    end
end

Base.@ccallable function gc_canonical_hash128_csr(
    ws::Ptr{Cvoid},
    n::Int32,
    directed::UInt8,
    offsets::Ptr{Int32},
    targets::Ptr{Int32},
    vcolors::Ptr{Int32},
    ecolors::Ptr{Int32},
    mults::Ptr{Int32},
    hash_lo_out::Ptr{UInt64},
    hash_hi_out::Ptr{UInt64},
)::Int32
    try
        (ws == C_NULL || hash_lo_out == C_NULL || hash_hi_out == C_NULL) &&
            return GC_ERR_NULL
        h = _lookup_workspace(ws)
        h === nothing && return GC_ERR_INVALID_ARG
        if directed != UInt8(0)
            return _canonical_hash128_typed!(
                h,
                Val(true),
                n,
                offsets,
                targets,
                vcolors,
                ecolors,
                mults,
                hash_lo_out,
                hash_hi_out,
            )
        else
            return _canonical_hash128_typed!(
                h,
                Val(false),
                n,
                offsets,
                targets,
                vcolors,
                ecolors,
                mults,
                hash_lo_out,
                hash_hi_out,
            )
        end
    catch
        return GC_ERR_INTERNAL
    end
end

Base.@ccallable function gc_automorphism_group_csr(
    ws::Ptr{Cvoid},
    n::Int32,
    directed::UInt8,
    offsets::Ptr{Int32},
    targets::Ptr{Int32},
    vcolors::Ptr{Int32},
    ecolors::Ptr{Int32},
    mults::Ptr{Int32},
    orbits_out::Ptr{Int32},
    order_u64_out::Ptr{UInt64},
    order_log10_out::Ptr{Float64},
    num_gens_out::Ptr{Int32},
    total_support_out::Ptr{Int32},
    gen_offsets_out::Ptr{Int32},
    gen_offsets_cap::Int32,
    gen_domain_out::Ptr{Int32},
    gen_images_out::Ptr{Int32},
    gen_support_cap::Int32,
)::Int32
    try
        ws == C_NULL && return GC_ERR_NULL
        h = _lookup_workspace(ws)
        h === nothing && return GC_ERR_INVALID_ARG
        if directed != UInt8(0)
            return _automorphism_group_typed!(
                h,
                Val(true),
                n,
                offsets,
                targets,
                vcolors,
                ecolors,
                mults,
                orbits_out,
                order_u64_out,
                order_log10_out,
                num_gens_out,
                total_support_out,
                gen_offsets_out,
                gen_offsets_cap,
                gen_domain_out,
                gen_images_out,
                gen_support_cap,
            )
        else
            return _automorphism_group_typed!(
                h,
                Val(false),
                n,
                offsets,
                targets,
                vcolors,
                ecolors,
                mults,
                orbits_out,
                order_u64_out,
                order_log10_out,
                num_gens_out,
                total_support_out,
                gen_offsets_out,
                gen_offsets_cap,
                gen_domain_out,
                gen_images_out,
                gen_support_cap,
            )
        end
    catch
        return GC_ERR_INTERNAL
    end
end

Base.@ccallable function gc_workspace_copy_last_generators(
    ws::Ptr{Cvoid},
    gen_offsets_out::Ptr{Int32},
    gen_offsets_cap::Int32,
    gen_domain_out::Ptr{Int32},
    gen_images_out::Ptr{Int32},
    gen_support_cap::Int32,
    num_gens_out::Ptr{Int32},
    total_support_out::Ptr{Int32},
)::Int32
    try
        ws == C_NULL && return GC_ERR_NULL
        h = _lookup_workspace(ws)
        h === nothing && return GC_ERR_INVALID_ARG
        h.has_cached_gens || return GC_ERR_INVALID_ARG

        if num_gens_out != C_NULL
            unsafe_store!(num_gens_out, Int32(h.cached_num_gens), 1)
        end
        if total_support_out != C_NULL
            unsafe_store!(total_support_out, Int32(h.cached_total_support), 1)
        end
        gen_offsets_out == C_NULL && return GC_ERR_NULL

        return _copy_cached_gens_to_c(
            h,
            gen_offsets_out,
            gen_offsets_cap,
            gen_domain_out,
            gen_images_out,
            gen_support_cap,
        )
    catch
        return GC_ERR_INTERNAL
    end
end

Base.@ccallable function gc_is_isomorphic_csr(
    ws::Ptr{Cvoid},
    n1::Int32,
    directed1::UInt8,
    offsets1::Ptr{Int32},
    targets1::Ptr{Int32},
    vcolors1::Ptr{Int32},
    ecolors1::Ptr{Int32},
    mults1::Ptr{Int32},
    n2::Int32,
    directed2::UInt8,
    offsets2::Ptr{Int32},
    targets2::Ptr{Int32},
    vcolors2::Ptr{Int32},
    ecolors2::Ptr{Int32},
    mults2::Ptr{Int32},
    isomorphic_out::Ptr{UInt8},
    iso_out::Ptr{Int32},
)::Int32
    try
        (ws == C_NULL || isomorphic_out == C_NULL) && return GC_ERR_NULL
        h = _lookup_workspace(ws)
        h === nothing && return GC_ERR_INVALID_ARG

        d1 = directed1 != UInt8(0)
        d2 = directed2 != UInt8(0)
        if d1 != d2 || n1 != n2
            # Still validate both inputs so malformed calls report errors consistently.
            s1, _ = if d1
                _stage_csr!(
                    h.stage1,
                    Val(true),
                    n1,
                    offsets1,
                    targets1,
                    vcolors1,
                    ecolors1,
                    mults1,
                )
            else
                _stage_csr!(
                    h.stage1,
                    Val(false),
                    n1,
                    offsets1,
                    targets1,
                    vcolors1,
                    ecolors1,
                    mults1,
                )
            end
            s1 == GC_OK || return s1
            s2, _ = if d2
                _stage_csr!(
                    h.stage2,
                    Val(true),
                    n2,
                    offsets2,
                    targets2,
                    vcolors2,
                    ecolors2,
                    mults2,
                )
            else
                _stage_csr!(
                    h.stage2,
                    Val(false),
                    n2,
                    offsets2,
                    targets2,
                    vcolors2,
                    ecolors2,
                    mults2,
                )
            end
            s2 == GC_OK || return s2
            unsafe_store!(isomorphic_out, UInt8(0), 1)
            return GC_OK
        end

        if d1
            return _is_isomorphic_typed!(
                h,
                Val(true),
                n1,
                offsets1,
                targets1,
                vcolors1,
                ecolors1,
                mults1,
                offsets2,
                targets2,
                vcolors2,
                ecolors2,
                mults2,
                isomorphic_out,
                iso_out,
            )
        else
            return _is_isomorphic_typed!(
                h,
                Val(false),
                n1,
                offsets1,
                targets1,
                vcolors1,
                ecolors1,
                mults1,
                offsets2,
                targets2,
                vcolors2,
                ecolors2,
                mults2,
                isomorphic_out,
                iso_out,
            )
        end
    catch
        return GC_ERR_INTERNAL
    end
end

end # module GraphCombinationsCABI

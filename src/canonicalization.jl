# --- Canonicalization of colored multigraphs ---

# Scratch for canonicalizing the weak components of a disconnected graph separately.
struct ComponentScratch
    parent::Vector{Int}         # union-find over vertices
    component::Vector{Int}      # component of each vertex
    vertex_offsets::Vector{Int} # vertices of component c: vertices[vertex_offsets[c]:...]
    vertices::Vector{Int}
    local_index::Vector{Int}    # position of a vertex within its component
    colors::Vector{Int}         # one component's vertex colors
    canonical::Vector{Int}      # each component's vertices in canonical order
    certificate_offsets::Vector{Int}
    certificates::Vector{Int}
    order::Vector{Int}          # components sorted by certificate
    factors::Vector{Int}
    permutation::Vector{Int}
    rank::Vector{Int}
    position::Vector{Int}
    size_counts::Vector{Int}
    # Scratch for sorting canonical edge triples of multi-edge-color components.
    cert_codes::Vector{Int}
    cert_ec::Vector{Int}
    cert_mult::Vector{Int}
    cert_idx::Vector{Int}
    # Reusable hash table for deduplicating component certificates without allocating.
    cert_ht_head::Vector{Int}
    cert_ht_next::Vector{Int}
    cert_ht_hash::Vector{UInt64}
    cert_ht_used::Vector{Int}
end

function ComponentScratch()
    return ComponentScratch((Int[] for _ in 1:19)..., Int[], Int[], UInt64[], Int[])
end

function certificate_hash_table_reset!(cs::ComponentScratch, count::Int)::UInt64
    ht_size = 1 << (64 - leading_zeros(max(2 * count - 1, 15)))
    head = cs.cert_ht_head
    if length(head) < ht_size
        resize!(head, ht_size)
        fill!(head, 0)
    else
        @inbounds for slot in cs.cert_ht_used
            head[slot] = 0
        end
    end
    empty!(cs.cert_ht_used)
    length(cs.cert_ht_next) < count && resize!(cs.cert_ht_next, count)
    length(cs.cert_ht_hash) < count && resize!(cs.cert_ht_hash, count)
    return UInt64(length(head) - 1)
end

function certificate_hash_table_insert_new!(
    cs::ComponentScratch, c::Int, h::UInt64, mask::UInt64
)::Bool
    slot = Int(h & mask) + 1
    head = @inbounds cs.cert_ht_head[slot]
    c0 = head
    @inbounds while !iszero(c0)
        if cs.cert_ht_hash[c0] == h && certificate_equal_sized(cs, c0, c)
            return false
        end
        c0 = cs.cert_ht_next[c0]
    end
    iszero(head) && push!(cs.cert_ht_used, slot)
    @inbounds begin
        cs.cert_ht_next[c] = head
        cs.cert_ht_head[slot] = c
        cs.cert_ht_hash[c] = h
    end
    return true
end

# Scratch for zero-allocation 128-bit canonical hashing and 5-stage isomorphism testing.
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

# Reusable flat CSR buffers for zero-allocation simple adjacency-list views (e.g. Graphs.jl).
struct SimpleAdjScratch
    colors::Vector{Int}
    offsets::Vector{Int}
    targets::Vector{Int}
    edge_colors::Vector{Int}
    multiplicities::Vector{Int}
end

SimpleAdjScratch() = SimpleAdjScratch(Int[], Int[], Int[], Int[], Int[])

# Reusable flat CSR and lifting buffers for root 1-WL singleton-cell stripping (0 B warmed).
mutable struct SingletonStripScratch
    r_verts::Vector{Int}
    r_idx::Vector{Int}
    r_slots::Vector{Int}
    r_colors::Vector{Int}
    r_offsets::Vector{Int}
    r_targets::Vector{Int}
    r_edge_colors::Vector{Int}
    r_mults::Vector{Int}
    perm::Vector{Int}
    rank::Vector{Int}
    factors::Vector{Int}
    tmp_orbits::Vector{Int}
end

function SingletonStripScratch()
    return SingletonStripScratch(
        Int[], Int[], Int[], Int[], Int[], Int[], Int[], Int[], Int[], Int[], Int[], Int[]
    )
end

@inline function strip_count_nonsingletons(
    queue::DirectedQueueRefinementScratch, n::Int
)::Int
    cend = queue.cell_end
    n_R = 0
    pos = 1
    @inbounds while pos <= n
        stop = cend[pos]
        stop > pos && (n_R += stop - pos + 1)
        pos = stop + 1
    end
    return n_R
end

function strip_extract_subgraph!(
    st::SingletonStripScratch,
    queue::DirectedQueueRefinementScratch,
    g::ColoredMultigraph{D},
    n::Int,
    n_R::Int;
    save_canon::Bool,
)::ColoredMultigraph{D} where {D}
    vstart = queue.vertex_start
    r_verts = st.r_verts
    r_idx = st.r_idx
    r_colors = st.r_colors
    resize!(r_verts, n_R)
    resize!(r_idx, n)
    resize!(r_colors, n_R)
    ri = 0
    @inbounds for v in 1:n
        cs = vstart[v]
        if iszero(cs)
            r_idx[v] = 0
        else
            ri += 1
            r_verts[ri] = v
            r_idx[v] = ri
            r_colors[ri] = cs
        end
    end

    if save_canon
        perm = st.perm
        r_slots = st.r_slots
        resize!(perm, n)
        resize!(r_slots, n_R)
        lab = queue.lab
        cend = queue.cell_end
        slot_k = 0
        pos = 1
        @inbounds while pos <= n
            stop = cend[pos]
            if pos == stop
                perm[pos] = lab[pos]
            else
                for p in pos:stop
                    slot_k += 1
                    r_slots[slot_k] = p
                end
            end
            pos = stop + 1
        end
    end

    r_offsets = st.r_offsets
    r_targets = st.r_targets
    resize!(r_offsets, n_R + 1)
    empty!(r_targets)
    g_offsets = g.offsets
    g_targets = g.targets
    @inbounds for i in 1:n_R
        r_offsets[i] = length(r_targets) + 1
        u = r_verts[i]
        for idx in g_offsets[u]:(g_offsets[u + 1] - 1)
            j = r_idx[g_targets[idx]]
            iszero(j) || push!(r_targets, j)
        end
    end
    r_m = length(r_targets)
    @inbounds r_offsets[n_R + 1] = r_m + 1
    old_ec = length(st.r_edge_colors)
    if old_ec != r_m
        resize!(st.r_edge_colors, r_m)
        resize!(st.r_mults, r_m)
        if r_m > old_ec
            @inbounds for idx in (old_ec + 1):r_m
                st.r_edge_colors[idx] = 1
                st.r_mults[idx] = 1
            end
        end
    end
    return ColoredMultigraph{D}(
        r_colors, r_offsets, r_targets, st.r_edge_colors, st.r_mults, r_m
    )
end

function strip_lift_canonicalization!(
    st::SingletonStripScratch,
    n::Int,
    n_R::Int,
    cR_perm::AbstractVector{Int},
    cR_order::Int,
    cR_factors::AbstractVector{Int},
)::Int
    perm = st.perm
    rank = st.rank
    r_verts = st.r_verts
    r_slots = st.r_slots
    resize!(rank, n)
    @inbounds for k in 1:n_R
        perm[r_slots[k]] = r_verts[cR_perm[k]]
    end
    @inbounds for p in 1:n
        rank[perm[p]] = p
    end
    factors = st.factors
    empty!(factors)
    if iszero(cR_order)
        @inbounds for f in cR_factors
            f > 1 && push!(factors, f)
        end
    end
    return cR_order
end

function strip_lift_automorphisms!(
    st::SingletonStripScratch, aut::AutomorphismScratch, n::Int, n_R::Int
)::Nothing
    r_verts = st.r_verts
    dom = aut.gen_domain
    img = aut.gen_images
    @inbounds for k in eachindex(dom)
        dom[k] = Int32(r_verts[Int(dom[k])])
        img[k] = Int32(r_verts[Int(img[k])])
    end
    tmp = st.tmp_orbits
    resize!(tmp, n_R)
    copyto!(tmp, 1, aut.orbits, 1, n_R)
    orbs = aut.orbits
    resize!(orbs, n)
    @inbounds for v in 1:n
        orbs[v] = v
    end
    @inbounds for i in 1:n_R
        orbs[r_verts[i]] = r_verts[tmp[i]]
    end
    return nothing
end

mutable struct GraphFrame
    colors::Vector{Int}
    offsets::Vector{Int}
    targets::Vector{Int}
    edge_colors::Vector{Int}
    multiplicities::Vector{Int}
    num_edges::Int
    n::Int
    aux::Int
    flags::UInt8
end

function GraphFrame()
    return GraphFrame(Int[], Int[], Int[], Int[], Int[], 0, 0, 0, UInt8(0))
end

const SLOT_EMPTY = UInt8(0)
const SLOT_BUFFER = UInt8(1)
const SLOT_STRUCTURAL = UInt8(2)
const SLOT_COMPONENTS = UInt8(3)
const SLOT_TWINS = UInt8(4)
const SLOT_TWOCORE = UInt8(5)
const SLOT_STRIP = UInt8(6)

"""
    CanonicalizationWorkspace()

Create reusable search storage for [`canonicalize!`](@ref), [`automorphism_group!`](@ref),
[`canonicalize_with_group!`](@ref), [`canonical_hash128!`](@ref), [`is_isomorphic!`](@ref)
and [`isomorphism!`](@ref).

Creation is cheap: the kernels are built on first use and grow with the largest graph seen. One
workspace serves directed and undirected graphs, with or without edge colors and multi-edges. A
workspace, and every [`Canonicalization`](@ref) or [`AutomorphismGroup`](@ref) it returns,
belongs to one task.
"""
mutable struct CanonicalizationWorkspace
    capacity::Int
    # Empty until first use, then the kernels for graphs with at most `capacity` vertices.
    kernels::Vector{DirectedSimpleCanonicalizationWorkspace}
    buffers::Vector{DirectedCanonicalizationBuffer}
    empty_vec::Vector{Int}
    components::ComponentScratch
    structural::StructuralScratch
    twocore::TwoCoreScratch
    strip::SingletonStripScratch
    twins::TwinScratch
    aut::AutomorphismScratch
    hash::HashScratch
    adj_a::SimpleAdjScratch
    adj_b::SimpleAdjScratch
    bundles::EdgeBundleScratch
    builder::BuilderScratch
    frames::Vector{GraphFrame}
    res_slot::UInt8
    res_order::Int
    res_fac_len::Int
end

function CanonicalizationWorkspace()
    return CanonicalizationWorkspace(
        0,
        DirectedSimpleCanonicalizationWorkspace[],
        DirectedCanonicalizationBuffer[],
        Int[],
        ComponentScratch(),
        StructuralScratch(),
        TwoCoreScratch(),
        SingletonStripScratch(),
        TwinScratch(),
        AutomorphismScratch(),
        HashScratch(),
        SimpleAdjScratch(),
        SimpleAdjScratch(),
        EdgeBundleScratch(),
        BuilderScratch(),
        [GraphFrame(), GraphFrame(), GraphFrame(), GraphFrame()],
        SLOT_EMPTY,
        1,
        0,
    )
end

@inline function load_frame!(
    ws::CanonicalizationWorkspace, depth::Int, g::ColoredMultigraph{D}, n::Int, flags::UInt8
)::GraphFrame where {D}
    frames = ws.frames
    while length(frames) < depth
        push!(frames, GraphFrame())
    end
    @inbounds f = frames[depth]
    f.colors = g.colors
    f.offsets = g.offsets
    f.targets = g.targets
    f.edge_colors = g.edge_colors
    f.multiplicities = g.multiplicities
    f.num_edges = g.num_edges
    f.n = n
    f.aux = 0
    f.flags = flags
    return f
end

@inline function frame_graph(f::GraphFrame, ::Val{D})::ColoredMultigraph{D} where {D}
    return ColoredMultigraph{D}(
        f.colors, f.offsets, f.targets, f.edge_colors, f.multiplicities, f.num_edges
    )
end

@inline function set_result!(
    ws::CanonicalizationWorkspace, slot::UInt8, order::Int, fac_len::Int
)
    ws.res_slot = slot
    ws.res_order = order
    ws.res_fac_len = fac_len
    return nothing
end

@inline function result_permutation_vector(ws::CanonicalizationWorkspace)::Vector{Int}
    s = ws.res_slot
    s == SLOT_BUFFER && return ws.buffers[1].canonical_to_old
    s == SLOT_STRUCTURAL && return ws.structural.ord
    s == SLOT_COMPONENTS && return ws.components.permutation
    s == SLOT_TWINS && return ws.twins.perm
    s == SLOT_TWOCORE && return ws.twocore.perm
    s == SLOT_STRIP && return ws.strip.perm
    return ws.empty_vec
end

@inline function result_rank_vector(ws::CanonicalizationWorkspace)::Vector{Int}
    s = ws.res_slot
    s == SLOT_BUFFER && return ws.buffers[1].old_to_canonical
    s == SLOT_STRUCTURAL && return ws.structural.rank
    s == SLOT_COMPONENTS && return ws.components.rank
    s == SLOT_TWINS && return ws.twins.rank
    s == SLOT_TWOCORE && return ws.twocore.rank
    s == SLOT_STRIP && return ws.strip.rank
    return ws.empty_vec
end

@inline function result_factors_vector(ws::CanonicalizationWorkspace)::Vector{Int}
    s = ws.res_slot
    s == SLOT_BUFFER && return ws.kernels[1].general.order_factors
    s == SLOT_STRUCTURAL && return ws.structural.factors
    s == SLOT_COMPONENTS && return ws.components.factors
    s == SLOT_TWINS && return ws.twins.factors
    s == SLOT_TWOCORE && return ws.twocore.factors
    s == SLOT_STRIP && return ws.strip.factors
    return ws.empty_vec
end

@inline function result_canonical_view(ws::CanonicalizationWorkspace, n::Int)::CanonicalView
    return Canonicalization(
        view(result_permutation_vector(ws), 1:n),
        view(result_rank_vector(ws), 1:n),
        ws.res_order,
        view(result_factors_vector(ws), 1:ws.res_fac_len),
    )
end

function reserve!(ws::CanonicalizationWorkspace, n::Int)
    if isempty(ws.kernels) || n > ws.capacity
        capacity = max(n, 2 * ws.capacity, 8)
        empty!(ws.kernels)
        empty!(ws.buffers)
        push!(ws.kernels, DirectedSimpleCanonicalizationWorkspace(capacity))
        push!(ws.buffers, DirectedCanonicalizationBuffer(capacity))
        ws.capacity = capacity
    end
    return nothing
end

"""
    Canonicalization

Result of [`canonicalize`](@ref) and [`canonicalize!`](@ref): a canonical labeling of a graph and
the order of its automorphism group.

Read it with [`canonical_permutation`](@ref), [`canonical_rank`](@ref), [`group_order`](@ref) and
[`has_trivial_automorphisms`](@ref). A result of `canonicalize!` views its workspace and is valid
until the next call on it; `copy` detaches it.
"""
struct Canonicalization{V<:AbstractVector{Int}}
    permutation::V
    rank::V
    # The group order, or 0 when it exceeds `typemax(Int)`; the order is then `prod(factors)`.
    order::Int
    factors::V
end

const CanonicalView = Canonicalization{
    SubArray{Int,1,Vector{Int},Tuple{UnitRange{Int}},true}
}

function Base.copy(c::Canonicalization)
    factors = iszero(c.order) ? collect(c.factors) : Int[]
    return Canonicalization(collect(c.permutation), collect(c.rank), c.order, factors)
end

"""
    canonical_permutation(c)

Return the original vertex at each canonical position of the [`Canonicalization`](@ref) `c`.

`relabel(g, canonical_permutation(c))` is the canonical form of the canonicalized graph `g`.
Canonical positions are grouped by increasing vertex color.

See also [`canonical_rank`](@ref), [`relabel`](@ref).
"""
canonical_permutation(c::Canonicalization) = c.permutation

"""
    canonical_rank(c, v)

Return the canonical position of original vertex `v` under the [`Canonicalization`](@ref) `c`.

It inverts [`canonical_permutation`](@ref): `canonical_permutation(c)[canonical_rank(c, v)] == v`.
"""
canonical_rank(c::Canonicalization, v::Integer)::Int = c.rank[v]

"""
    group_order(x)
    group_order(Int, x)

Return the order of the automorphism group recorded in `x`, as a `BigInt` or as an `Int`.

`x` is a [`Canonicalization`](@ref) or an [`AutomorphismGroup`](@ref). The order is exact for every
graph; `group_order(Int, x)` raises `OverflowError` when it exceeds `typemax(Int)`.

# Examples
```jldoctest
julia> K6 = ColoredGraph(6, [i => j for i in 1:6 for j in (i + 1):6]);

julia> group_order(canonicalize(K6))
720
```
"""
function group_order(c::Canonicalization)::BigInt
    return iszero(c.order) ? prod(BigInt, c.factors) : BigInt(c.order)
end
function group_order(::Type{Int}, c::Canonicalization)::Int
    iszero(c.order) &&
        throw(OverflowError("the automorphism group order does not fit in an Int"))
    return c.order
end

"""
    has_trivial_automorphisms(x)

Return whether the identity is the only automorphism recorded in `x`, a
[`Canonicalization`](@ref) or an [`AutomorphismGroup`](@ref).
"""
has_trivial_automorphisms(c::Canonicalization)::Bool = isone(c.order)

# --- Native two-tier solver for edge-colored / multigraph connected graphs ---

# Solves the connected graph currently compressed in `ws.bundles` (on `1:n`, with self-loops
# absorbed into `eff_colors` and canonical non-loop bundle IDs `1:L`).
# - Tier 1 (`b * n <= 512`, `b = ceil(log2(L + 1))`): McKay-Piperno bit-layering directly
#   into `Packed64/128/256/512` with overflow-safe vertex colors.
# - Tier 2 (`b * n > 512`): native edge-colored sparse queue refinement on `n` vertices.
# Returns the vertex count passed to the kernel (`b * n` for Tier 1, `n` for Tier 2).
function solve_bundles!(
    ws::CanonicalizationWorkspace,
    directed::Bool,
    n::Int;
    record::Bool=false,
    find_canonical::Bool=true,
    twin_free::Bool=false,
)::Int
    eb = ws.bundles
    L = eb.num_bundles
    b = L <= 1 ? 1 : 64 - leading_zeros(UInt64(L))
    N_layered = b * n
    if N_layered <= 512
        reserve!(ws, N_layered)
        kernel = ws.kernels[1]
        buffer = ws.buffers[1]
        general = kernel.general
        if record
            general.recording = true
            general.find_canonical = find_canonical
            clear_recorded!(general)
        end
        general.known_twin_free = twin_free && b == 1
        try
            if N_layered <= 64
                p64 = ensure_packed64!(kernel)
                packed_load_layered!(p64, eb, directed, n, b)
                canonicalize_directed_packed!(
                    buffer, general, p64, N_layered, eb.layered_colors
                )
            elseif N_layered <= 128
                p128 = ensure_packed128!(kernel)
                packed_load_layered!(p128, eb, directed, n, b)
                canonicalize_directed_packed!(
                    buffer, general, p128, N_layered, eb.layered_colors
                )
            elseif N_layered <= 256
                p256 = ensure_packed256!(kernel)
                packed_load_layered!(p256, eb, directed, n, b)
                canonicalize_directed_packed!(
                    buffer, general, p256, N_layered, eb.layered_colors
                )
            else
                p512 = ensure_packed512!(kernel)
                packed_load_layered!(p512, eb, directed, n, b)
                canonicalize_directed_packed!(
                    buffer, general, p512, N_layered, eb.layered_colors
                )
            end
        finally
            if record
                general.recording = false
                general.find_canonical = true
            end
            general.known_twin_free = false
        end
        return N_layered
    else
        reserve!(ws, n)
        kernel = ws.kernels[1]
        buffer = ws.buffers[1]
        general = kernel.general
        queue = ensure_queue!(kernel)
        directed_rows_from_bundles!(queue.rows, queue.cursor, eb, directed, n)
        if record
            general.recording = true
            general.find_canonical = find_canonical
            clear_recorded!(general)
        end
        general.known_twin_free = twin_free
        try
            canonicalize_directed_queue!(
                buffer, kernel, queue.rows, eb.eff_colors; compute_inverse=find_canonical
            )
        finally
            if record
                general.recording = false
                general.find_canonical = true
            end
            general.known_twin_free = false
        end
        return n
    end
end

# --- Disconnected graphs ---

# Groups `items` by the component `key(item)` into `flat`, with the items of component `c`
# at `flat[offsets[c]:(offsets[c + 1] - 1)]` in increasing order.
function group_by_component!(offsets, flat, items, key::F, count::Int) where {F}
    resize!(offsets, count + 1)
    fill!(offsets, 0)
    @inbounds for item in items
        offsets[key(item) + 1] += 1
    end
    @inbounds offsets[1] = 1
    @inbounds for c in 1:count
        offsets[c + 1] += offsets[c]
    end
    resize!(flat, length(items))
    @inbounds for item in items
        c = key(item)
        p = offsets[c]
        flat[p] = item
        offsets[c] = p + 1
    end
    @inbounds for c in count:-1:1
        offsets[c + 1] = offsets[c]
    end
    @inbounds offsets[1] = 1
    return nothing
end

struct ColorPositionLess
    colors::Vector{Int}
    position::Vector{Int}
end

@inline function (lt::ColorPositionLess)(a::Int, b::Int)::Bool
    @inbounds begin
        ca, cb = lt.colors[a], lt.colors[b]
        return ca != cb ? ca < cb : lt.position[a] < lt.position[b]
    end
end

struct CertificateEdgeLess
    codes::Vector{Int}
    ec::Vector{Int}
end

@inline function (lt::CertificateEdgeLess)(a::Int, b::Int)::Bool
    @inbounds begin
        ca, cb = lt.codes[a], lt.codes[b]
        return ca != cb ? ca < cb : lt.ec[a] < lt.ec[b]
    end
end

struct CertificateOrderLess
    cs::ComponentScratch
end

@inline (lt::CertificateOrderLess)(a::Int, b::Int)::Bool =
    certificate_less_sized(lt.cs, a, b)

function certificate_range(cs::ComponentScratch, c::Int)
    return cs.certificate_offsets[c]:(cs.certificate_offsets[c + 1] - 1)
end

function certificate_less_sized(cs::ComponentScratch, a::Int, b::Int)::Bool
    ra, rb = certificate_range(cs, a), certificate_range(cs, b)
    sa = @inbounds cs.certificates[first(ra)]
    sb = @inbounds cs.certificates[first(rb)]
    sa == sb || return sa < sb
    length(ra) == length(rb) || return length(ra) < length(rb)
    @inbounds for (i, j) in zip(ra, rb)
        x, y = cs.certificates[i], cs.certificates[j]
        x == y || return x < y
    end
    return false
end

function certificate_equal_sized(cs::ComponentScratch, a::Int, b::Int)::Bool
    return !certificate_less_sized(cs, a, b) && !certificate_less_sized(cs, b, a)
end

@inline function uniform_edge_colors(g::ColoredMultigraph)::Bool
    ec = g.edge_colors
    m = length(ec)
    m <= 1 && return true
    first_c = @inbounds ec[1]
    acc = 0
    @inbounds @simd for i in 2:m
        acc |= ec[i] ⊻ first_c
    end
    return iszero(acc)
end

function weak_components_multigraph!(cs::ComponentScratch, g::ColoredMultigraph)::Int
    n = length(g.colors)
    n <= 1 && return n
    parent = cs.parent
    resize!(parent, n)
    @inbounds for v in 1:n
        parent[v] = v
    end
    unions = 0
    offsets = g.offsets
    targets = g.targets
    @inbounds for u in 1:n
        lo = offsets[u]
        hi = offsets[u + 1] - 1
        lo > hi && continue
        a = find_root(parent, u)
        for idx in lo:hi
            v = targets[idx]
            pv = parent[v]
            pv == a && continue
            if pv == v && a < v
                parent[v] = a
                (unions += 1) == n - 1 && return 1
                continue
            end
            b = find_root(parent, pv)
            a == b && continue
            if a < b
                parent[b] = a
            else
                parent[a] = b
                a = b
            end
            (unions += 1) == n - 1 && return 1
        end
    end
    count = 0
    component = cs.component
    resize!(component, n)
    # Every union sets `parent[larger] = smaller`, so `parent[v] <= v` holds for all `v`.
    # Scanning `1:n` in order therefore labels every component in one lookup with no traversal.
    @inbounds for v in 1:n
        p = parent[v]
        component[v] = p == v ? (count += 1) : component[p]
    end
    return count
end

# Checks whether component `c` has uniform edge colors and all unit multiplicities, and
# returns `(is_simple_uniform, edge_entry_count)`.
function component_is_simple_uniform(
    g::ColoredMultigraph, verts::Vector{Int}, first_v::Int, sz::Int
)::Tuple{Bool,Int}
    offsets = g.offsets
    ec = g.edge_colors
    mults = g.multiplicities
    have_ec = false
    first_c = 0
    simple_uniform = true
    edge_count = 0
    @inbounds for i in 1:sz
        u = verts[first_v + i - 1]
        lo = offsets[u]
        hi = offsets[u + 1] - 1
        edge_count += hi - lo + 1
        simple_uniform || continue
        for idx in lo:hi
            if mults[idx] != 1
                simple_uniform = false
                break
            end
            c = ec[idx]
            if !have_ec
                first_c = c
                have_ec = true
            elseif c != first_c
                simple_uniform = false
                break
            end
        end
    end
    return (simple_uniform, edge_count)
end

@noinline function components_finalize_order_and_permutation!(
    cs::ComponentScratch,
    aut::AutomorphismScratch,
    gcolors::Vector{Int},
    n::Int,
    count::Int,
    compute_canon::Bool,
    compute_aut::Bool,
)::Int
    @inbounds cs.certificate_offsets[count + 1] = length(cs.certificates) + 1
    resize!(cs.order, count)
    @inbounds for c in 1:count
        cs.order[c] = c
    end
    heapsort_range!(cs.order, 1, count, CertificateOrderLess(cs))

    if compute_aut
        ord = cs.order
        voff = cs.vertex_offsets
        canon = cs.canonical
        i1 = 1
        @inbounds while i1 <= count
            c1 = ord[i1]
            i2 = i1
            while i2 < count && certificate_equal_sized(cs, ord[i2], ord[i2 + 1])
                i2 += 1
            end
            m = i2 - i1 + 1
            if m >= 2
                for k in 2:m
                    push!(cs.factors, k)
                end
                sz = voff[c1 + 1] - voff[c1]
                c2 = ord[i1 + 1]
                off1 = voff[c1]
                off2 = voff[c2]
                if sz == 1
                    automorphism_push_transposition!(aut, canon[off1], canon[off2])
                else
                    need = 2 * sz
                    if length(aut.tmp_dom) < need
                        resize!(aut.tmp_dom, need)
                        resize!(aut.tmp_img, need)
                    end
                    pos = 0
                    for r in 0:(sz - 1)
                        a = Int32(canon[off1 + r])
                        b = Int32(canon[off2 + r])
                        pos += 1
                        aut.tmp_dom[pos] = a
                        aut.tmp_img[pos] = b
                        pos += 1
                        aut.tmp_dom[pos] = b
                        aut.tmp_img[pos] = a
                    end
                    automorphism_push_unsorted_generator!(aut, need)
                end
                if m >= 3
                    need_c = m * sz
                    if length(aut.tmp_dom) < need_c
                        resize!(aut.tmp_dom, need_c)
                        resize!(aut.tmp_img, need_c)
                    end
                    pos = 0
                    for j in 0:(m - 1)
                        ca = ord[i1 + j]
                        cb = ord[i1 + (j + 1 == m ? 0 : j + 1)]
                        oa = voff[ca]
                        ob = voff[cb]
                        for r in 0:(sz - 1)
                            pos += 1
                            aut.tmp_dom[pos] = Int32(canon[oa + r])
                            aut.tmp_img[pos] = Int32(canon[ob + r])
                        end
                    end
                    automorphism_push_unsorted_generator!(aut, need_c)
                end
            end
            i1 = i2 + 1
        end
    else
        run = 1
        for i in 2:count
            run = certificate_equal_sized(cs, cs.order[i - 1], cs.order[i]) ? run + 1 : 1
            run > 1 && push!(cs.factors, run)
        end
    end

    order = 1
    for factor in cs.factors
        order, overflowed = Base.mul_with_overflow(order, factor)
        overflowed && (order=0; break)
    end

    if compute_aut
        if iszero(order)
            @inbounds for f in cs.factors
                f > 1 && push!(aut.factors, f)
            end
        end
        automorphism_compute_orbits!(aut, n)
    end

    if compute_canon
        resize!(cs.permutation, n)
        resize!(cs.rank, n)
        uniform_colors = true
        first_c = @inbounds gcolors[1]
        @inbounds for v in 2:n
            if gcolors[v] != first_c
                uniform_colors = false
                break
            end
        end
        if uniform_colors
            k = 0
            @inbounds for c in cs.order
                for i in cs.vertex_offsets[c]:(cs.vertex_offsets[c + 1] - 1)
                    k += 1
                    v = cs.canonical[i]
                    cs.permutation[k] = v
                    cs.rank[v] = k
                end
            end
        else
            resize!(cs.position, n)
            k = 0
            @inbounds for c in cs.order
                for i in cs.vertex_offsets[c]:(cs.vertex_offsets[c + 1] - 1)
                    k += 1
                    v = cs.canonical[i]
                    cs.permutation[k] = v
                    cs.position[v] = k
                end
            end
            heapsort_range!(cs.permutation, 1, n, ColorPositionLess(gcolors, cs.position))
            @inbounds for i in 1:n
                cs.rank[cs.permutation[i]] = i
            end
        end
    end
    return order
end

@noinline function components_emit_certificate_and_automorphisms!(
    ws::CanonicalizationWorkspace,
    cs::ComponentScratch,
    gcolors::Vector{Int},
    offsets::Vector{Int},
    targets::Vector{Int},
    g_ec::Vector{Int},
    mults::Vector{Int},
    c::Int,
    first_v::Int,
    sz::Int,
    is_uniform_g::Bool,
    is_simple_g::Bool,
    is_unique_size::Bool,
    compute_aut::Bool,
    was_structural::Bool,
    struct_order::Int,
    cert_mask::UInt64,
    directed::Bool,
)::Nothing
    verts = cs.vertices
    lidx = cs.local_index
    certificates = cs.certificates
    cert_start = length(certificates) + 1
    @inbounds cs.certificate_offsets[c] = cert_start
    push!(certificates, sz)
    if !is_unique_size
        if is_uniform_g && is_simple_g
            if sz == 1
                u = @inbounds cs.canonical[first_v]
                push!(certificates, @inbounds gcolors[u])
                lo = @inbounds offsets[u]
                hi = @inbounds offsets[u + 1] - 1
                if lo > hi
                    push!(certificates, 0)
                else
                    cnt = 0
                    @inbounds for idx in lo:hi
                        cnt += mults[idx]
                    end
                    push!(certificates, cnt)
                    for _ in 1:cnt
                        push!(certificates, 1)
                    end
                end
            else
                @inbounds for i in 1:sz
                    push!(certificates, gcolors[cs.canonical[first_v + i - 1]])
                end
                @inbounds for i in 1:sz
                    lidx[cs.canonical[first_v + i - 1]] = i
                end
                count_slot = length(certificates) + 1
                push!(certificates, 0)
                first_edge = length(certificates) + 1
                @inbounds for i in 1:sz
                    u = verts[first_v + i - 1]
                    cu = lidx[u]
                    for idx in offsets[u]:(offsets[u + 1] - 1)
                        v = targets[idx]
                        cv = lidx[v]
                        m = mults[idx]
                        code1 = (cu - 1) * sz + cv
                        code2 = (cv - 1) * sz + cu
                        for _ in 1:m
                            push!(certificates, code1)
                            (!directed && u != v) && push!(certificates, code2)
                        end
                    end
                end
                @inbounds certificates[count_slot] = length(certificates) - first_edge + 1
                heapsort_range!(certificates, first_edge, length(certificates))
            end
        else
            if sz == 1
                u = @inbounds cs.canonical[first_v]
                push!(certificates, @inbounds gcolors[u])
                lo = @inbounds offsets[u]
                hi = @inbounds offsets[u + 1] - 1
                push!(certificates, hi - lo + 1)
                @inbounds for idx in lo:hi
                    push!(certificates, g_ec[idx])
                    push!(certificates, mults[idx])
                end
            else
                @inbounds for i in 1:sz
                    push!(certificates, gcolors[cs.canonical[first_v + i - 1]])
                end
                @inbounds for i in 1:sz
                    lidx[cs.canonical[first_v + i - 1]] = i
                end
                ccodes = cs.cert_codes
                cec = cs.cert_ec
                cmult = cs.cert_mult
                empty!(ccodes)
                empty!(cec)
                empty!(cmult)
                @inbounds for i in 1:sz
                    u = verts[first_v + i - 1]
                    cu = lidx[u]
                    for idx in offsets[u]:(offsets[u + 1] - 1)
                        cv = lidx[targets[idx]]
                        code = if directed || cu <= cv
                            (cu - 1) * sz + cv
                        else
                            (cv - 1) * sz + cu
                        end
                        push!(ccodes, code)
                        push!(cec, g_ec[idx])
                        push!(cmult, mults[idx])
                    end
                end
                ne = length(ccodes)
                cidx = cs.cert_idx
                resize!(cidx, ne)
                @inbounds for k in 1:ne
                    cidx[k] = k
                end
                heapsort_range!(cidx, 1, ne, CertificateEdgeLess(ccodes, cec))
                push!(certificates, ne)
                @inbounds for k in 1:ne
                    j = cidx[k]
                    push!(certificates, ccodes[j])
                    push!(certificates, cec[j])
                    push!(certificates, cmult[j])
                end
            end
        end
    end
    cert_end = length(certificates)
    @inbounds cs.certificate_offsets[c + 1] = cert_end + 1

    if compute_aut && sz >= 2
        need_gens = true
        if !is_unique_size
            h = UInt64(0xcbf29ce484222325)
            @inbounds for idx in cert_start:cert_end
                h = (h ⊻ reinterpret(UInt64, certificates[idx])) * UInt64(0x100000001b3)
            end
            need_gens = certificate_hash_table_insert_new!(cs, c, h, cert_mask)
        end
        if need_gens
            if was_structural
                if struct_order != 1
                    emit_structural_component_automorphisms!(
                        ws.structural, ws.aut, verts, first_v
                    )
                end
            else
                automorphism_push_lifted_recorded!(
                    ws.aut, ws.kernels[1].general, verts, first_v, sz
                )
            end
        end
    end
    return nothing
end

# Unified component decomposition for arbitrary ColoredMultigraph{D} (uniform or multi-edge-
# color, simple or multigraph, with or without self-loops). Emits exact canonical certificates
# carrying original `(edge_color, multiplicity)` values whenever the graph has multiple edge
# colors, computes wreath swaps and deduplicated component generators when `compute_aut=true`,
# and runs in 0 B warmed allocations.
function components_core!(
    ws::CanonicalizationWorkspace,
    g::ColoredMultigraph{D},
    n::Int,
    count::Int;
    compute_canon::Bool=true,
    compute_aut::Bool=false,
    twin_free::Bool=false,
)::Int where {D}
    reserve!(ws, n)
    cs = ws.components
    component = cs.component
    gcolors = g.colors
    is_uniform_g = uniform_edge_colors(g)
    is_simple_g = all_unit_multiplicities(g.multiplicities)
    group_by_component!(cs.vertex_offsets, cs.vertices, 1:n, v -> component[v], count)
    resize!(cs.local_index, n)
    @inbounds for c in 1:count
        first_v = cs.vertex_offsets[c]
        last_v = cs.vertex_offsets[c + 1] - 1
        for i in first_v:last_v
            cs.local_index[cs.vertices[i]] = i - first_v + 1
        end
    end
    # Count how many components share each size; unique-size components need no edge sort.
    size_counts = cs.size_counts
    resize!(size_counts, n)
    fill!(size_counts, 0)
    @inbounds for c in 1:count
        sz = cs.vertex_offsets[c + 1] - cs.vertex_offsets[c]
        size_counts[sz] += 1
    end

    resize!(cs.canonical, n)
    resize!(cs.certificate_offsets, count + 1)
    empty!(cs.certificates)
    empty!(cs.factors)
    cert_mask = UInt64(0)
    if compute_aut
        automorphism_reset!(ws.aut, n)
        cert_mask = certificate_hash_table_reset!(cs, count)
    end
    offsets = g.offsets
    targets = g.targets
    g_ec = g.edge_colors
    mults = g.multiplicities
    verts = cs.vertices
    lidx = cs.local_index

    for c in 1:count
        first_v = @inbounds cs.vertex_offsets[c]
        sz = @inbounds cs.vertex_offsets[c + 1] - first_v
        is_unique_size = @inbounds size_counts[sz] == 1
        need_comp_canon = compute_canon || !is_unique_size
        was_structural = false
        struct_order = -1
        total_c = sz
        if sz == 1
            @inbounds cs.canonical[first_v] = verts[first_v]
        else
            comp_simple_uniform, comp_edges = if is_uniform_g && is_simple_g
                ec_cnt = 0
                @inbounds for i in 1:sz
                    u = verts[first_v + i - 1]
                    ec_cnt += offsets[u + 1] - offsets[u]
                end
                (true, ec_cnt)
            else
                component_is_simple_uniform(g, verts, first_v, sz)
            end

            if comp_simple_uniform
                resize!(cs.colors, sz)
                @inbounds for i in 1:sz
                    cs.colors[i] = gcolors[verts[first_v + i - 1]]
                end
                kernel = ws.kernels[1]
                buffer = ws.buffers[1]
                general = kernel.general
                struct_order = try_canonicalize_structural_component!(
                    ws.structural,
                    buffer,
                    general.order_factors,
                    g,
                    verts,
                    first_v,
                    sz,
                    lidx,
                    cs.colors;
                    need_canon=need_comp_canon,
                    save_aut=compute_aut,
                )
                if struct_order >= 0
                    was_structural = true
                else
                    if compute_aut
                        general.recording = true
                        general.find_canonical = need_comp_canon
                        general.known_twin_free = twin_free
                        clear_recorded!(general)
                    end
                    try
                        if sz <= 128 ||
                            (sz <= 256 && (D || 2 * comp_edges > 4 * sz)) ||
                            (
                                sz <= 512 &&
                                (D ? comp_edges > 8 * sz : 2 * comp_edges > 12 * sz)
                            )
                            if sz <= 64
                                p64 = ensure_packed64!(kernel)
                                packed_load_component!(p64, g, verts, first_v, sz, lidx)
                                canonicalize_directed_packed!(
                                    buffer, general, p64, sz, cs.colors
                                )
                            elseif sz <= 128
                                p128 = ensure_packed128!(kernel)
                                packed_load_component!(p128, g, verts, first_v, sz, lidx)
                                canonicalize_directed_packed!(
                                    buffer, general, p128, sz, cs.colors
                                )
                            elseif sz <= 256
                                p256 = ensure_packed256!(kernel)
                                packed_load_component!(p256, g, verts, first_v, sz, lidx)
                                canonicalize_directed_packed!(
                                    buffer, general, p256, sz, cs.colors
                                )
                            else
                                p512 = ensure_packed512!(kernel)
                                packed_load_component!(p512, g, verts, first_v, sz, lidx)
                                canonicalize_directed_packed!(
                                    buffer, general, p512, sz, cs.colors
                                )
                            end
                        else
                            queue = ensure_queue!(kernel)
                            directed_rows_from_component!(
                                queue.rows, queue.cursor, g, verts, first_v, sz, lidx
                            )
                            canonicalize_directed_queue!(
                                buffer, kernel, queue.rows, cs.colors; compute_inverse=false
                            )
                        end
                    finally
                        if compute_aut
                            general.recording = false
                            general.find_canonical = true
                            general.known_twin_free = false
                        end
                    end
                end
            else
                bundle_load_component!(ws.bundles, g, verts, first_v, sz, lidx)
                total_c = solve_bundles!(
                    ws, D, sz; record=compute_aut, find_canonical=need_comp_canon
                )
            end

            buffer = ws.buffers[1]
            general = ws.kernels[1].general
            if need_comp_canon
                @inbounds for i in 1:sz
                    cs.canonical[first_v + i - 1] = verts[first_v + buffer.canonical_to_old[i] - 1]
                end
            end
            if iszero(buffer.automorphism_order)
                append!(cs.factors, view(general.order_factors, 1:(total_c + 1)))
            else
                push!(cs.factors, buffer.automorphism_order)
            end
        end

        components_emit_certificate_and_automorphisms!(
            ws,
            cs,
            gcolors,
            offsets,
            targets,
            g_ec,
            mults,
            c,
            first_v,
            sz,
            is_uniform_g,
            is_simple_g,
            is_unique_size,
            compute_aut,
            was_structural,
            struct_order,
            cert_mask,
            D,
        )
    end
    return components_finalize_order_and_permutation!(
        cs, ws.aut, gcolors, n, count, compute_canon, compute_aut
    )
end

const FLAG_TWIN_FREE = UInt8(1)
const FLAG_ALLOW_TWINS = UInt8(2)
const FLAG_ALLOW_PEEL = UInt8(4)
const FLAG_ALLOW_STRIP = UInt8(8)
const FLAG_ALL_PREPROCESSING = FLAG_ALLOW_TWINS | FLAG_ALLOW_PEEL | FLAG_ALLOW_STRIP

@inline function should_use_packed(n::Int, num_edges::Int, ::Val{D})::Bool where {D}
    return n <= 128 ||
           (n <= 256 && (D || 2 * num_edges > 4 * n)) ||
           (n <= 512 && (D ? num_edges > 8 * n : 2 * num_edges > 12 * n))
end

function solve_twocore!(
    ws::CanonicalizationWorkspace,
    frame::GraphFrame,
    depth::Int,
    ::Val{NEED_CANON},
    ::Val{NEED_AUT},
)::Nothing where {NEED_CANON,NEED_AUT}
    tc = ws.twocore
    n = frame.n
    n_core = frame.aux
    kgraph = twocore_graph(tc)
    subframe = load_frame!(
        ws, depth + 1, kgraph, n_core, frame.flags & ~(FLAG_TWIN_FREE | FLAG_ALLOW_PEEL)
    )
    solve_dispatch!(ws, subframe, depth + 1, Val(false), Val(NEED_CANON), Val(NEED_AUT))
    if NEED_CANON && NEED_AUT
        twocore_lift_canonicalization!(
            tc,
            frame.colors,
            n,
            n_core,
            view(result_permutation_vector(ws), 1:n_core),
            ws.res_order,
            view(ws.aut.factors, 1:length(ws.aut.factors)),
        )
        order = twocore_lift_automorphisms!(tc, ws.aut, n, n_core, ws.res_order)
        set_result!(ws, SLOT_TWOCORE, order, length(ws.aut.factors))
    elseif NEED_AUT
        ws.res_order = twocore_lift_automorphisms!(tc, ws.aut, n, n_core, ws.res_order)
    else
        order = twocore_lift_canonicalization!(
            tc,
            frame.colors,
            n,
            n_core,
            view(result_permutation_vector(ws), 1:n_core),
            ws.res_order,
            view(result_factors_vector(ws), 1:ws.res_fac_len),
        )
        set_result!(ws, SLOT_TWOCORE, order, length(tc.factors))
    end
    return nothing
end

@noinline function solve_connected_simple_uniform!(
    ws::CanonicalizationWorkspace,
    frame::GraphFrame,
    depth::Int,
    ::Val{D},
    ::Val{NEED_CANON},
    ::Val{NEED_AUT},
)::Nothing where {D,NEED_CANON,NEED_AUT}
    g = frame_graph(frame, Val(D))
    n = frame.n
    flags = frame.flags
    if NEED_CANON
        ss = ws.structural
        struct_order = try_canonicalize_structural_connected!(
            ss, g, n; need_canon=true, save_aut=NEED_AUT
        )
        if struct_order >= 0
            if NEED_AUT
                automorphism_from_structural!(ws, n, struct_order)
                set_result!(ws, SLOT_STRUCTURAL, struct_order, length(ws.aut.factors))
            else
                set_result!(ws, SLOT_STRUCTURAL, struct_order, length(ss.factors))
            end
            return nothing
        end
    end
    if !D && !iszero(flags & FLAG_ALLOW_PEEL) && n >= 19 && g.num_edges >= n
        n_core = try_peel_twocore!(ws.twocore, g, n)
        if n_core > 0
            frame.aux = n_core
            return solve_twocore!(ws, frame, depth, Val(NEED_CANON), Val(NEED_AUT))
        end
    end
    reserve!(ws, n)
    kernel, buffer = ws.kernels[1], ws.buffers[1]
    general = kernel.general
    queue = ensure_queue!(kernel)
    directed_rows_from_multigraph!(queue.rows, queue.cursor, g)
    root_ready = false
    if !iszero(flags & FLAG_ALLOW_STRIP) && n > 512
        @inbounds for v in 1:n
            general.colors[v] = g.colors[v]
        end
        start_directed_workspace_search!(general, n)
        directed_workspace_initialize_colors!(general, n)
        queue_refine!(general, queue, queue.rows, n, 1, 0, true, false)
        n_R = strip_count_nonsingletons(queue, n)
        if iszero(n_R)
            if NEED_CANON
                copyto!(buffer.canonical_to_old, 1, queue.lab, 1, n)
                @inbounds for p in 1:n
                    buffer.old_to_canonical[queue.lab[p]] = p
                end
                buffer.automorphism_order = 1
                buffer.num_vertices = n
            end
            if NEED_AUT
                automorphism_reset!(ws.aut, n)
                @inbounds for v in 1:n
                    ws.aut.orbits[v] = v
                end
            end
            if NEED_CANON
                set_result!(ws, SLOT_BUFFER, 1, 0)
            else
                ws.res_order = 1
            end
            return nothing
        end
        n_S = n - n_R
        if n_S > 0 && (n_R <= 512 || n_S >= max(32, n >> 2))
            st = ws.strip
            gR = strip_extract_subgraph!(st, queue, g, n, n_R; save_canon=NEED_CANON)
            subframe = load_frame!(
                ws, depth + 1, gR, n_R, flags & ~(FLAG_TWIN_FREE | FLAG_ALLOW_STRIP)
            )
            solve_dispatch!(ws, subframe, depth + 1, Val(D), Val(NEED_CANON), Val(NEED_AUT))
            if NEED_CANON && NEED_AUT
                strip_lift_canonicalization!(
                    st,
                    n,
                    n_R,
                    view(result_permutation_vector(ws), 1:n_R),
                    ws.res_order,
                    view(ws.aut.factors, 1:length(ws.aut.factors)),
                )
                strip_lift_automorphisms!(st, ws.aut, n, n_R)
                set_result!(ws, SLOT_STRIP, ws.res_order, length(ws.aut.factors))
            elseif NEED_AUT
                strip_lift_automorphisms!(st, ws.aut, n, n_R)
            else
                order = strip_lift_canonicalization!(
                    st,
                    n,
                    n_R,
                    view(result_permutation_vector(ws), 1:n_R),
                    ws.res_order,
                    view(result_factors_vector(ws), 1:ws.res_fac_len),
                )
                set_result!(ws, SLOT_STRIP, order, length(st.factors))
            end
            return nothing
        end
        root_ready = true
    end
    if NEED_AUT
        general.recording = true
        general.find_canonical = NEED_CANON
        clear_recorded!(general)
        if root_ready
            @inbounds for level in 1:(n + 1)
                general.order_factors[level] = 1
            end
            @inbounds for vertex in 1:n
                general.orbit_parent[vertex] = vertex
            end
        end
    end
    general.known_twin_free = !iszero(flags & FLAG_TWIN_FREE)
    try
        canonicalize_directed_queue!(
            buffer,
            kernel,
            queue.rows,
            g.colors;
            compute_inverse=NEED_CANON,
            root_ready=root_ready,
        )
    finally
        if NEED_AUT
            general.recording = false
            general.find_canonical = true
        end
        general.known_twin_free = false
    end
    if NEED_AUT
        order = automorphism_from_general!(ws.aut, general, n, n)
        if NEED_CANON
            set_result!(ws, SLOT_BUFFER, order, length(ws.aut.factors))
        else
            ws.res_order = order
        end
    else
        set_result!(ws, SLOT_BUFFER, buffer.automorphism_order, n + 1)
    end
    return nothing
end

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

@inline function frame_uniform_simple(f::GraphFrame)::Bool
    ec = f.edge_colors
    m = length(ec)
    if m > 1
        c0 = @inbounds ec[1]
        @inbounds for i in 2:m
            ec[i] == c0 || return false
        end
    end
    return all_unit_multiplicities(f.multiplicities)
end

@inline function run_packed!(
    ws::CanonicalizationWorkspace,
    p::PackedRefinementScratch{N,W,I},
    frame::GraphFrame,
    n::Int,
    flags::UInt8,
    directed::Bool,
    record::Bool,
    find_canonical::Bool,
)::Nothing where {N,W,I<:Unsigned}
    if find_canonical && !directed && (frame.num_edges == n - 1 || frame.num_edges == n)
        ss = ws.structural
        g_u = frame_graph(frame, Val(false))
        struct_order = try_canonicalize_structural_connected!(
            ss, g_u, n; need_canon=true, save_aut=record
        )
        if struct_order >= 0
            if record
                automorphism_from_structural!(ws, n, struct_order)
                set_result!(ws, SLOT_STRUCTURAL, struct_order, length(ws.aut.factors))
            else
                set_result!(ws, SLOT_STRUCTURAL, struct_order, length(ss.factors))
            end
            return nothing
        end
    end
    general = ws.kernels[1].general
    buffer = ws.buffers[1]
    if record
        general.recording = true
        general.find_canonical = find_canonical
        clear_recorded!(general)
    end
    general.known_twin_free = !iszero(flags & FLAG_TWIN_FREE)
    try
        canonicalize_directed_packed!(buffer, general, p, n, frame.colors)
    finally
        if record
            general.recording = false
            general.find_canonical = true
        end
        general.known_twin_free = false
    end
    if record
        order = automorphism_from_general!(ws.aut, general, n, n)
        if find_canonical
            set_result!(ws, SLOT_BUFFER, order, length(ws.aut.factors))
        else
            ws.res_order = order
        end
    else
        set_result!(ws, SLOT_BUFFER, buffer.automorphism_order, n + 1)
    end
    return nothing
end

# Packed-dispatch status codes returned by `dispatch_packed!` so the parametric
# packed helper never participates in polymorphic recursion across `{N,W,I}` widths.
const PACKED_UNHANDLED = 0
const PACKED_SOLVED = 1
const PACKED_DISCONNECTED = 2
const PACKED_TWINS = 3
const PACKED_TWOCORE = 4

@noinline function dispatch_packed!(
    ws::CanonicalizationWorkspace,
    frame::GraphFrame,
    p::PackedRefinementScratch{N,W,I},
    directed::Bool,
    record::Bool,
    find_canonical::Bool,
    check_twins::Bool,
)::Int where {N,W,I<:Unsigned}
    n = frame.n
    flags = frame.flags
    can_peel =
        !directed && !iszero(flags & FLAG_ALLOW_PEEL) && n >= 19 && frame.num_edges >= n
    frame_uniform_simple(frame) || return PACKED_UNHANDLED
    packed_load_rows!(p, frame.offsets, frame.targets, n, directed)
    packed_finalize_connected!(p, n, directed) || return PACKED_DISCONNECTED
    if check_twins &&
        N > 1 &&
        !iszero(flags & FLAG_ALLOW_TWINS) &&
        iszero(flags & FLAG_TWIN_FREE)
        if packed_has_twins!(ws.twins, p, frame.colors, n, directed)
            q = detect_twins!(
                ws.twins, frame.colors, frame.offsets, frame.targets, n, directed
            )
            if n - q >= max(16, n >> 4)
                frame.aux = q
                return PACKED_TWINS
            end
        else
            flags |= FLAG_TWIN_FREE
        end
    end
    if can_peel && packed_has_degree1(p, n)
        n_core = try_peel_twocore!(ws.twocore, frame_graph(frame, Val(false)), n)
        if n_core > 0
            frame.aux = n_core
            return PACKED_TWOCORE
        end
    end
    run_packed!(ws, p, frame, n, flags, directed, record, find_canonical)
    return PACKED_SOLVED
end

function solve_no_twins!(
    ws::CanonicalizationWorkspace,
    frame::GraphFrame,
    depth::Int,
    ::Val{D},
    ::Val{NEED_CANON},
    ::Val{NEED_AUT},
)::Nothing where {D,NEED_CANON,NEED_AUT}
    g = frame_graph(frame, Val(D))
    n = frame.n
    flags = frame.flags
    twin_free = !iszero(flags & FLAG_TWIN_FREE)
    if !NEED_CANON && uniform_edge_colors(g) && all_unit_multiplicities(g.multiplicities)
        if (!D && (g.num_edges == n - 1 || g.num_edges == n)) || (D && g.num_edges == n)
            order = try_canonicalize_structural_connected!(
                ws.structural, g, n; need_canon=false, save_aut=true
            )
            if order >= 0
                automorphism_from_structural!(ws, n, order)
                ws.res_order = order
                return nothing
            end
        end
    end
    if should_use_packed(n, g.num_edges, Val(D))
        reserve!(ws, n)
        kernel = ws.kernels[1]
        outcome = if n <= 64
            dispatch_packed!(
                ws, frame, ensure_packed64!(kernel), D, NEED_AUT, NEED_CANON, NEED_CANON
            )
        elseif n <= 128
            dispatch_packed!(
                ws,
                frame,
                ensure_packed128!(kernel),
                D,
                NEED_AUT,
                NEED_CANON,
                NEED_CANON,
            )
        elseif n <= 256
            dispatch_packed!(
                ws,
                frame,
                ensure_packed256!(kernel),
                D,
                NEED_AUT,
                NEED_CANON,
                NEED_CANON,
            )
        else
            dispatch_packed!(
                ws,
                frame,
                ensure_packed512!(kernel),
                D,
                NEED_AUT,
                NEED_CANON,
                NEED_CANON,
            )
        end
        if outcome == PACKED_SOLVED
            return nothing
        elseif NEED_CANON && outcome == PACKED_TWINS
            return solve_twin_quotient!(
                ws, frame, depth, 1, Val(D), Val(NEED_CANON), Val(NEED_AUT)
            )
        elseif outcome == PACKED_TWOCORE
            return solve_twocore!(ws, frame, depth, Val(NEED_CANON), Val(NEED_AUT))
        elseif outcome == PACKED_DISCONNECTED
            count = weak_components_multigraph!(ws.components, g)
            order = components_core!(
                ws,
                g,
                n,
                count;
                compute_canon=NEED_CANON,
                compute_aut=NEED_AUT,
                twin_free=twin_free,
            )
            if NEED_CANON
                fac_len = NEED_AUT ? length(ws.aut.factors) : length(ws.components.factors)
                set_result!(ws, SLOT_COMPONENTS, order, fac_len)
            else
                ws.res_order = order
            end
            return nothing
        end
    end
    count = weak_components_multigraph!(ws.components, g)
    if count > 1
        order = components_core!(
            ws,
            g,
            n,
            count;
            compute_canon=NEED_CANON,
            compute_aut=NEED_AUT,
            twin_free=twin_free,
        )
        if NEED_CANON
            fac_len = NEED_AUT ? length(ws.aut.factors) : length(ws.components.factors)
            set_result!(ws, SLOT_COMPONENTS, order, fac_len)
        else
            ws.res_order = order
        end
        return nothing
    end
    if uniform_edge_colors(g) && all_unit_multiplicities(g.multiplicities)
        return solve_connected_simple_uniform!(
            ws, frame, depth, Val(D), Val(NEED_CANON), Val(NEED_AUT)
        )
    end
    bundle_load_graph!(ws.bundles, g, n)
    total = solve_bundles!(ws, D, n; record=NEED_AUT, find_canonical=NEED_CANON)
    if NEED_AUT
        order = automorphism_from_general!(ws.aut, ws.kernels[1].general, n, total)
        if NEED_CANON
            set_result!(ws, SLOT_BUFFER, order, length(ws.aut.factors))
        else
            ws.res_order = order
        end
    else
        set_result!(ws, SLOT_BUFFER, ws.buffers[1].automorphism_order, total + 1)
    end
    return nothing
end

function solve_twin_quotient!(
    ws::CanonicalizationWorkspace,
    frame::GraphFrame,
    depth::Int,
    tw_depth::Int,
    ::Val{D},
    ::Val{NEED_CANON},
    ::Val{NEED_AUT},
)::Nothing where {D,NEED_CANON,NEED_AUT}
    n = frame.n
    q = frame.aux
    tw = ws.twins
    if NEED_CANON
        perm = tw.perm
        rank = tw.rank
        resize!(perm, n)
        resize!(rank, n)
    end
    if q == 1
        if NEED_CANON
            @inbounds for v in 1:n
                tw.perm[v] = v
                tw.rank[v] = v
            end
        end
        if NEED_AUT
            order = twin_fill_symmetric_group!(ws.aut, n)
            if NEED_CANON
                set_result!(ws, SLOT_TWINS, order, length(ws.aut.factors))
            else
                ws.res_order = order
            end
        else
            factors = tw.factors
            empty!(factors)
            order = 1
            for k in 2:n
                push!(factors, k)
                if !iszero(order)
                    order, overflowed = Base.mul_with_overflow(order, k)
                    overflowed && (order = 0)
                end
            end
            set_result!(ws, SLOT_TWINS, order, length(factors))
        end
        return nothing
    end

    level = NEED_AUT ? ensure_twin_level!(tw, tw_depth) : ensure_twin_level!(tw, 1)
    NEED_AUT && twin_save_partition!(level, tw, n, q)
    qgraph = build_twin_quotient!(tw, Val(D), q)
    sub_flags = frame.flags & ~(FLAG_TWIN_FREE | FLAG_ALLOW_TWINS)
    if !NEED_CANON && NEED_AUT && q >= 65
        q2 = detect_twins!(tw, qgraph, q)
        if q2 < q
            subframe = load_frame!(ws, depth + 1, qgraph, q, frame.flags)
            subframe.aux = q2
            solve_twin_quotient!(
                ws, subframe, depth + 1, tw_depth + 1, Val(D), Val(false), Val(true)
            )
        else
            subframe = load_frame!(ws, depth + 1, qgraph, q, sub_flags | FLAG_TWIN_FREE)
            solve_no_twins!(ws, subframe, depth + 1, Val(D), Val(false), Val(true))
        end
    else
        subframe = load_frame!(ws, depth + 1, qgraph, q, sub_flags)
        solve_no_twins!(ws, subframe, depth + 1, Val(D), Val(NEED_CANON), Val(NEED_AUT))
    end

    if NEED_CANON
        q_perm = result_permutation_vector(ws)
        coff = NEED_AUT ? level.class_offsets : tw.class_offsets
        cmem = NEED_AUT ? level.class_members : tw.class_members
        pos = 0
        @inbounds for qp in 1:q
            c = q_perm[qp]
            for idx in coff[c]:(coff[c + 1] - 1)
                v = cmem[idx]
                pos += 1
                tw.perm[pos] = v
                tw.rank[v] = pos
            end
        end
    end

    if NEED_AUT
        order = twin_lift_automorphisms!(ws, n, q, level, ws.res_order)
        if NEED_CANON
            set_result!(ws, SLOT_TWINS, order, length(ws.aut.factors))
        else
            ws.res_order = order
        end
    else
        factors = tw.factors
        empty!(factors)
        order = ws.res_order
        if iszero(order)
            q_facs = result_factors_vector(ws)
            @inbounds for i in 1:ws.res_fac_len
                f = q_facs[i]
                f > 1 && push!(factors, f)
            end
        elseif order > 1
            push!(factors, order)
        end
        csize = tw.class_size
        @inbounds for c in 1:q
            sz = csize[c]
            sz >= 2 || continue
            for k in 2:sz
                push!(factors, k)
                if !iszero(order)
                    order, overflowed = Base.mul_with_overflow(order, k)
                    overflowed && (order = 0)
                end
            end
        end
        set_result!(ws, SLOT_TWINS, order, length(factors))
    end
    return nothing
end

# --- Verbs ---

function solve_dispatch!(
    ws::CanonicalizationWorkspace,
    frame::GraphFrame,
    depth::Int,
    ::Val{D},
    ::Val{NEED_CANON},
    ::Val{NEED_AUT},
)::Nothing where {D,NEED_CANON,NEED_AUT}
    n = frame.n
    if n == 0
        NEED_AUT && automorphism_reset!(ws.aut, 0)
        if NEED_CANON
            set_result!(ws, SLOT_EMPTY, 1, 0)
        else
            ws.res_order = 1
        end
        return nothing
    elseif n == 1
        if NEED_CANON
            ss = ws.structural
            resize!(ss.ord, 1)
            resize!(ss.rank, 1)
            @inbounds ss.ord[1] = 1
            @inbounds ss.rank[1] = 1
            empty!(ss.factors)
        end
        if NEED_AUT
            automorphism_reset!(ws.aut, 1)
            @inbounds ws.aut.orbits[1] = 1
        end
        if NEED_CANON
            set_result!(ws, SLOT_STRUCTURAL, 1, 0)
        else
            ws.res_order = 1
        end
        return nothing
    end
    g = frame_graph(frame, Val(D))
    flags = frame.flags
    if !NEED_CANON
        if uniform_edge_colors(g) && all_unit_multiplicities(g.multiplicities)
            if (!D && (g.num_edges == n - 1 || g.num_edges == n)) || (D && g.num_edges == n)
                order = try_canonicalize_structural_connected!(
                    ws.structural, g, n; need_canon=false, save_aut=true
                )
                if order >= 0
                    automorphism_from_structural!(ws, n, order)
                    ws.res_order = order
                    return nothing
                end
            end
            if !iszero(flags & FLAG_ALLOW_TWINS) && n >= 65
                q = detect_twins!(ws.twins, g, n)
                if n - q >= max(16, n >> 4)
                    frame.aux = q
                    return solve_twin_quotient!(
                        ws, frame, depth, 1, Val(D), Val(false), Val(true)
                    )
                end
                frame.flags = q == n ? (flags | FLAG_TWIN_FREE) : (flags & ~FLAG_TWIN_FREE)
                return solve_no_twins!(ws, frame, depth, Val(D), Val(false), Val(true))
            end
        end
    else
        enters_packed = should_use_packed(n, g.num_edges, Val(D))
        if !iszero(flags & FLAG_ALLOW_TWINS) &&
            !enters_packed &&
            129 <= n <= 8192 &&
            uniform_edge_colors(g) &&
            all_unit_multiplicities(g.multiplicities)
            if !D && (g.num_edges == n - 1 || g.num_edges == n)
                ss = ws.structural
                struct_order = try_canonicalize_structural_connected!(
                    ss, g, n; need_canon=true, save_aut=NEED_AUT
                )
                if struct_order >= 0
                    if NEED_AUT
                        automorphism_from_structural!(ws, n, struct_order)
                        set_result!(
                            ws, SLOT_STRUCTURAL, struct_order, length(ws.aut.factors)
                        )
                    else
                        set_result!(ws, SLOT_STRUCTURAL, struct_order, length(ss.factors))
                    end
                    return nothing
                end
            end
            if has_low_degree_diversity!(ws.twins, g, n)
                q = detect_twins!(ws.twins, g, n)
                if n - q >= max(16, n >> 4)
                    frame.aux = q
                    return solve_twin_quotient!(
                        ws, frame, depth, 1, Val(D), Val(true), Val(NEED_AUT)
                    )
                end
                if q == n
                    frame.flags = flags | FLAG_TWIN_FREE
                    return solve_no_twins!(
                        ws, frame, depth, Val(D), Val(true), Val(NEED_AUT)
                    )
                end
            end
        end
    end
    frame.flags = flags & ~FLAG_TWIN_FREE
    return solve_no_twins!(ws, frame, depth, Val(D), Val(NEED_CANON), Val(NEED_AUT))
end

"""
    canonicalize!(ws, g)

Canonicalize `g` with the workspace `ws` and return a [`Canonicalization`](@ref) that views `ws`.

`g` is a [`ColoredMultigraph`](@ref) or a [`GraphBuilder`](@ref); a builder is not mutated. The
result equals that of [`canonicalize`](@ref) and is valid until the next call on `ws`. After
warmup, repeated calls allocate zero bytes across graphs and builders, with or without multiple
edge colors, multi-edges, self-loops or disconnected components.

See also [`CanonicalizationWorkspace`](@ref).
"""
function canonicalize!(ws::CanonicalizationWorkspace, g::ColoredMultigraph{D}) where {D}
    n = num_vertices(g)
    frame = load_frame!(ws, 1, g, n, FLAG_ALL_PREPROCESSING)
    solve_dispatch!(ws, frame, 1, Val(D), Val(true), Val(false))
    return result_canonical_view(ws, n)
end

@inline function try_packed_builder!(
    ws::CanonicalizationWorkspace,
    p::PackedRefinementScratch{N,W,I},
    b::GraphBuilder{ColoredMultigraph{D}},
    n::Int,
    can_peel::Bool,
)::Bool where {N,W,I<:Unsigned,D}
    packed_load_builder!(p, b, n) == 1 && !(can_peel && packed_has_degree1(p, n)) ||
        return false
    buffer = ws.buffers[1]
    general = ws.kernels[1].general
    canonicalize_directed_packed!(buffer, general, p, n, b.colors)
    return true
end

function canonicalize!(
    ws::CanonicalizationWorkspace, b::GraphBuilder{ColoredMultigraph{D}}
) where {D}
    n = length(b.colors)
    if n == 0
        empty = view(ws.empty_vec, 1:0)
        return Canonicalization(empty, empty, 1, empty)
    elseif n == 1
        ss = ws.structural
        resize!(ss.ord, 1)
        resize!(ss.rank, 1)
        @inbounds ss.ord[1] = 1
        @inbounds ss.rank[1] = 1
        empty!(ss.factors)
        return Canonicalization(
            view(ss.ord, 1:1), view(ss.rank, 1:1), 1, view(ss.factors, 1:0)
        )
    end
    m = length(b.sources)
    if n <= 128 && m >= n - 1 && (D || (m != n - 1 && m != n))
        reserve!(ws, n)
        kernel = ws.kernels[1]
        can_peel = !D && n >= 19 && m >= n
        solved = if n <= 64
            try_packed_builder!(ws, ensure_packed64!(kernel), b, n, can_peel)
        else
            try_packed_builder!(ws, ensure_packed128!(kernel), b, n, can_peel)
        end
        if solved
            buffer = ws.buffers[1]
            return Canonicalization(
                view(buffer.canonical_to_old, 1:n),
                view(buffer.old_to_canonical, 1:n),
                buffer.automorphism_order,
                view(kernel.general.order_factors, 1:(n + 1)),
            )
        end
    end
    g_view = materialize_builder_csr!(ws.builder, b)
    return canonicalize!(ws, g_view)
end

"""
    canonicalize(g)

Return the canonical labeling of the graph `g` and the order of its automorphism group, as a
[`Canonicalization`](@ref).

Isomorphisms preserve vertex colors and edge colors, and edges count with multiplicity. The kernel
is chosen from isomorphism invariants of `g`, so isomorphic graphs get the same
[`canonical_form`](@ref). A disconnected graph is canonicalized component by component, with
canonical positions still grouped by vertex color. Each call allocates its storage; loops use
[`canonicalize!`](@ref).

# Examples
```jldoctest
julia> g = ColoredGraph([1, 1, 2], [1 => 3, 2 => 3]);

julia> group_order(canonicalize(g))
2
```
"""
function canonicalize(g::Union{ColoredMultigraph,GraphBuilder})
    return copy(canonicalize!(CanonicalizationWorkspace(), g))
end

"""
    canonical_form(g)
    canonical_form(g, c)

Return the canonical image of the graph `g`, a graph of the same type.

Two graphs are isomorphic exactly when their canonical forms are equal. With a
[`Canonicalization`](@ref) `c` of `g`, the image is built without a second search; `g` may then
also be a [`GraphBuilder`](@ref).
"""
canonical_form(g::ColoredMultigraph) = canonical_form(g, canonicalize(g))
function canonical_form(g::ColoredMultigraph, c::Canonicalization)
    return relabel(g, canonical_permutation(c))
end
function canonical_form(b::GraphBuilder{G}, c::Canonicalization) where {G}
    return relabel(G(b), canonical_permutation(c))
end
canonical_form(b::GraphBuilder{G}) where {G} = canonical_form(G(b))

# --- Automorphism groups and single-pass canonicalize_with_group ---

function automorphism_from_structural!(ws::CanonicalizationWorkspace, n::Int, order::Int)
    aut = ws.aut
    ss = ws.structural
    automorphism_reset!(aut, n)
    order != 1 && emit_structural_automorphisms!(ss, aut)
    if iszero(order)
        @inbounds for f in ss.factors
            f > 1 && push!(aut.factors, f)
        end
    end
    automorphism_compute_orbits!(aut, n)
    return automorphism_view(aut, n, order)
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

# Lifts the quotient AutomorphismGroup currently in `ws.aut` (on `1:q`) back to `1:n` using
# the saved partition in `level`, writing the lifted CSR generators, orbits, and factors
# directly into `ws.aut` without allocating on warmed calls.
function twin_lift_automorphisms!(
    ws::CanonicalizationWorkspace, n::Int, q::Int, level::TwinLevel, Gq_order::Int
)::Int
    aut = ws.aut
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
    orbit_min = ws.twins.orbit_min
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
function automorphism_group!(
    ws::CanonicalizationWorkspace, g::ColoredMultigraph{D}
) where {D}
    n = num_vertices(g)
    frame = load_frame!(ws, 1, g, n, FLAG_ALL_PREPROCESSING)
    solve_dispatch!(ws, frame, 1, Val(D), Val(false), Val(true))
    return automorphism_view(ws.aut, n, ws.res_order)
end

function automorphism_group!(
    ws::CanonicalizationWorkspace, b::GraphBuilder{ColoredMultigraph{D}}
) where {D}
    g_view = materialize_builder_csr!(ws.builder, b)
    return automorphism_group!(ws, g_view)
end

"""
    automorphism_group(g)

Return the automorphism group of the graph `g` as an [`AutomorphismGroup`](@ref).

`g` is a [`ColoredMultigraph`](@ref) or a [`GraphBuilder`](@ref); a builder is not mutated.
Automorphisms preserve vertex and edge colors. The group holds its exact order, the orbits of the
vertices and a sparse-support generating set. Loops use [`automorphism_group!`](@ref) with a
reusable [`CanonicalizationWorkspace`](@ref).

# Examples
```jldoctest
julia> G = automorphism_group(ColoredGraph(4, [1 => 2, 2 => 3, 3 => 4, 4 => 1]));

julia> group_order(G), orbits(G)
(8, [1, 1, 1, 1])
```
"""
function automorphism_group(g::Union{ColoredMultigraph,GraphBuilder})
    n = g isa ColoredMultigraph ? num_vertices(g) : length(g.colors)
    n == 0 && return AutomorphismGroup(0, 1, Int[], Int[], Int[1], Int32[], Int32[])
    n == 1 && return AutomorphismGroup(1, 1, Int[], Int[1], Int[1], Int32[], Int32[])
    return copy(automorphism_group!(CanonicalizationWorkspace(), g))
end

# --- Single-pass canonicalize_with_group! ---

"""
    canonicalize_with_group!(ws, g) -> Tuple{Canonicalization, AutomorphismGroup}

Compute both the canonical labeling and the full automorphism group of `g` in a single pass
using the reusable workspace `ws`.

Both returned objects view `ws` and are valid until the next call on `ws`; `copy` detaches
either one. After warmup, repeated calls allocate zero bytes.

See also [`canonicalize_with_group`](@ref), [`canonicalize!`](@ref),
[`automorphism_group!`](@ref).
"""
function canonicalize_with_group!(
    ws::CanonicalizationWorkspace, g::ColoredMultigraph{D}
) where {D}
    n = num_vertices(g)
    frame = load_frame!(ws, 1, g, n, FLAG_ALL_PREPROCESSING)
    solve_dispatch!(ws, frame, 1, Val(D), Val(true), Val(true))
    G = automorphism_view(ws.aut, n, ws.res_order)
    c = Canonicalization(
        view(result_permutation_vector(ws), 1:n),
        view(result_rank_vector(ws), 1:n),
        ws.res_order,
        view(ws.aut.factors, 1:length(ws.aut.factors)),
    )
    return (c, G)
end

function canonicalize_with_group!(
    ws::CanonicalizationWorkspace, b::GraphBuilder{ColoredMultigraph{D}}
) where {D}
    g_view = materialize_builder_csr!(ws.builder, b)
    return canonicalize_with_group!(ws, g_view)
end

"""
    canonicalize_with_group(g) -> Tuple{Canonicalization, AutomorphismGroup}

Return `(c, G)`, the canonical labeling and the automorphism group of `g`, computed in a
single search pass.

`g` is a [`ColoredMultigraph`](@ref) or a [`GraphBuilder`](@ref); a builder is not mutated.
Each call allocates its own workspace and returns detached copies; loops use
[`canonicalize_with_group!`](@ref).

# Examples
```jldoctest
julia> g = ColoredGraph(4, [1 => 2, 2 => 3, 3 => 4, 4 => 1]);

julia> c, G = canonicalize_with_group(g);

julia> group_order(c) == group_order(G) == 8
true
```
"""
function canonicalize_with_group(g::Union{ColoredMultigraph,GraphBuilder})
    c, G = canonicalize_with_group!(CanonicalizationWorkspace(), g)
    return (copy(c), copy(G))
end

# --- Zero-allocation simple adjacency-list hooks (used by GraphsExt) ---

struct UniformColors end

@inline function fill_simple_colors!(scolors::Vector{Int}, n::Int, ::UniformColors)::Nothing
    length(scolors) != n && resize!(scolors, n)
    fill!(scolors, 1)
    return nothing
end

@inline function fill_simple_colors!(
    scolors::Vector{Int}, n::Int, colors::AbstractVector{<:Integer}
)::Nothing
    length(colors) == n || throw(ArgumentError("There must be one color per vertex."))
    length(scolors) != n && resize!(scolors, n)
    @inbounds for i in 1:n
        scolors[i] = Int(colors[i])
    end
    return nothing
end

@inline check_simple_color_length(::UniformColors, ::Int)::Nothing = nothing

@inline function check_simple_color_length(
    colors::AbstractVector{<:Integer}, n::Int
)::Nothing
    length(colors) == n || throw(ArgumentError("There must be one color per vertex."))
    return nothing
end

function load_simple_adjacency_list!(
    sa::SimpleAdjScratch, fadjlist::F, n::Int, num_edges::Int, colors::C, ::Val{D}
)::ColoredMultigraph{D} where {F<:AbstractVector{<:AbstractVector{<:Integer}},C,D}
    scolors = sa.colors
    fill_simple_colors!(scolors, n, colors)

    offsets = sa.offsets
    length(offsets) != n + 1 && resize!(offsets, n + 1)
    targets = sa.targets
    length(targets) < num_edges && resize!(targets, num_edges)

    pos = 0
    @inbounds for u in 1:n
        row_start = pos + 1
        offsets[u] = row_start
        nbrs = fadjlist[u]
        prev_v = 0
        unsorted = false
        for j in eachindex(nbrs)
            v = Int(nbrs[j])
            if D || v >= u
                pos += 1
                if pos > length(targets)
                    resize!(targets, max(pos, 2 * length(targets)))
                end
                targets[pos] = v
                if v < prev_v
                    unsorted = true
                end
                prev_v = v
            end
        end
        unsorted && heapsort_range!(targets, row_start, pos)
    end
    @inbounds offsets[n + 1] = pos + 1
    length(targets) != pos && resize!(targets, pos)

    ec = sa.edge_colors
    mults = sa.multiplicities
    old_ec = length(ec)
    if old_ec != pos
        resize!(ec, pos)
        resize!(mults, pos)
        if pos > old_ec
            @inbounds for i in (old_ec + 1):pos
                ec[i] = 1
                mults[i] = 1
            end
        end
    end

    return ColoredMultigraph{D}(scolors, offsets, targets, ec, mults, pos)
end

@inline function run_simple_adjacency_list!(
    verb::V,
    ws::CanonicalizationWorkspace,
    fadjlist::F,
    n::Int,
    num_edges::Int,
    colors::C,
    directed::Val{D},
) where {V,F<:AbstractVector{<:AbstractVector{<:Integer}},C,D}
    g_view = load_simple_adjacency_list!(ws.adj_a, fadjlist, n, num_edges, colors, directed)
    return verb(ws, g_view)
end

@inline function run_pair_simple_adjacency_list!(
    verb::V,
    ws::CanonicalizationWorkspace,
    fadj1::F1,
    n1::Int,
    m1::Int,
    c1::C1,
    fadj2::F2,
    n2::Int,
    m2::Int,
    c2::C2,
    directed::Val{D},
)::Bool where {
    V,
    F1<:AbstractVector{<:AbstractVector{<:Integer}},
    C1,
    F2<:AbstractVector{<:AbstractVector{<:Integer}},
    C2,
    D,
}
    check_simple_color_length(c1, n1)
    check_simple_color_length(c2, n2)
    (n1 == n2 && m1 == m2) || return false
    g_view = load_simple_adjacency_list!(ws.adj_a, fadj1, n1, m1, c1, directed)
    h_view = load_simple_adjacency_list!(ws.adj_b, fadj2, n2, m2, c2, directed)
    return verb(ws, g_view, h_view)
end

function extract_isomorphism(ws::CanonicalizationWorkspace, n::Int)::Vector{Int}
    out = Vector{Int}(undef, n)
    phi = ws.hash.colors_a
    @inbounds for u in 1:n
        out[phi[u]] = u
    end
    return out
end

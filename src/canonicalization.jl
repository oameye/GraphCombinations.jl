# --- Canonicalization of colored multigraphs ---

# Scratch for canonicalizing the weak components of a disconnected graph separately.
struct ComponentScratch
    parent::Vector{Int}         # union-find over vertices
    component::Vector{Int}      # component of each vertex
    vertex_offsets::Vector{Int} # vertices of component c: vertices[vertex_offsets[c]:...]
    vertices::Vector{Int}
    local_index::Vector{Int}    # position of a vertex within its component
    edge_offsets::Vector{Int}
    edges::Vector{Int}
    colors::Vector{Int}         # one component's kernel input
    sources::Vector{Int}
    targets::Vector{Int}
    canonical::Vector{Int}      # each component's vertices in canonical order
    certificate_offsets::Vector{Int}
    certificates::Vector{Int}
    order::Vector{Int}          # components sorted by certificate
    factors::Vector{Int}
    permutation::Vector{Int}
    rank::Vector{Int}
    position::Vector{Int}
    # Reusable hash table for deduplicating component certificates without allocating.
    cert_ht_head::Vector{Int}
    cert_ht_next::Vector{Int}
    cert_ht_hash::Vector{UInt64}
    cert_ht_used::Vector{Int}
end

function ComponentScratch()
    return ComponentScratch((Int[] for _ in 1:18)..., Int[], Int[], UInt64[], Int[])
end

function _cert_ht_reset!(cs::ComponentScratch, count::Int)::UInt64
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

function _cert_ht_insert_new!(
    cs::ComponentScratch, c::Int, h::UInt64, mask::UInt64, sized::Bool
)::Bool
    slot = Int(h & mask) + 1
    head = @inbounds cs.cert_ht_head[slot]
    c0 = head
    @inbounds while !iszero(c0)
        if cs.cert_ht_hash[c0] == h &&
            (sized ? _certificate_equal_sized(cs, c0, c) : _certificate_equal(cs, c0, c))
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
    mark_val::Int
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
        0,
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
    dense::Vector{Int}
    colors::Vector{Int}
    sources::Vector{Int}
    targets::Vector{Int}
    edge_starts::Vector{Int}
    edge_by_target::Vector{Int}
    edge_order::Vector{Int}
    components::ComponentScratch
    structural::StructuralScratch
    twins::TwinScratch
    aut::AutomorphismScratch
    hash::HashScratch
    adj_a::SimpleAdjScratch
    adj_b::SimpleAdjScratch
end

function CanonicalizationWorkspace()
    return CanonicalizationWorkspace(
        0,
        DirectedSimpleCanonicalizationWorkspace[],
        DirectedCanonicalizationBuffer[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        ComponentScratch(),
        StructuralScratch(),
        TwinScratch(),
        AutomorphismScratch(),
        HashScratch(),
        SimpleAdjScratch(),
        SimpleAdjScratch(),
    )
end

function _reserve!(ws::CanonicalizationWorkspace, n::Int)
    if isempty(ws.kernels) || n > ws.capacity
        capacity = max(n, 2 * ws.capacity, 8)
        empty!(ws.kernels)
        empty!(ws.buffers)
        push!(ws.kernels, DirectedSimpleCanonicalizationWorkspace(capacity))
        push!(
            ws.buffers,
            DirectedCanonicalizationBuffer(capacity; materialize_canonical=false),
        )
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

# --- Loading a graph into the kernels' input ---

# Writes the edges of `g` into the workspace as kernel input. Edges of more than one color are
# subdivided: an edge of color `c` other than the smallest edge color `c₀` becomes a new vertex of
# color `maximum(vertex colors) + c - c₀` joined to both ends with the edge's multiplicity, so
# original vertices keep the first canonical positions. Undirected edges are written both ways.
function _load_entries!(ws::CanonicalizationWorkspace, g::ColoredMultigraph{D}) where {D}
    colors, sources, targets = ws.colors, ws.sources, ws.targets
    n = num_vertices(g)
    resize!(colors, n)
    copyto!(colors, g.colors)
    empty!(sources)
    empty!(targets)
    isempty(g.edge_colors) && return n
    base, top = minimum(g.edge_colors), n == 0 ? 0 : maximum(g.colors)
    for u in 1:n, index in g.offsets[u]:(g.offsets[u + 1] - 1)
        v, c, m = g.targets[index], g.edge_colors[index], g.multiplicities[index]
        if c == base
            _push_edge!(sources, targets, u, v, m, D)
        else
            push!(colors, top + c - base)
            w = length(colors)
            _push_edge!(sources, targets, u, w, m, true)
            _push_edge!(sources, targets, w, v, m, true)
            D || _push_edge!(sources, targets, w, u, m, true)
            D || _push_edge!(sources, targets, v, w, m, true)
        end
    end
    return n
end

function _push_edge!(sources, targets, u::Int, v::Int, m::Int, directed::Bool)
    for _ in 1:m
        push!(sources, u)
        push!(targets, v)
        if !directed && u != v
            push!(sources, v)
            push!(targets, u)
        end
    end
    return nothing
end

function _load_builder!(
    ws::CanonicalizationWorkspace, b::GraphBuilder{ColoredMultigraph{D}}
) where {D}
    colors, sources, targets = ws.colors, ws.sources, ws.targets
    resize!(colors, length(b.colors))
    copyto!(colors, b.colors)
    empty!(sources)
    empty!(targets)
    for index in eachindex(b.sources)
        _push_edge!(sources, targets, b.sources[index], b.targets[index], 1, D)
    end
    return length(b.colors)
end

# Runs the selected kernel on a directed multigraph given by edge lists into the buffer. The
# fast kernels keep the group order in one `Int`. Their intermediate counts are orders of
# subgroups of the automorphism group, or partial sums of its positive leaf counts, so they
# overflow exactly when the group order exceeds `typemax(Int)`: an isomorphism invariant. Such
# graphs take the general route, which keeps the order as factors.
function _kernel!(
    ws::CanonicalizationWorkspace,
    colors::Vector{Int},
    sources::Vector{Int},
    targets::Vector{Int},
    total::Int;
    record::Bool=false,
    find_canonical::Bool=true,
)
    kernel, buffer = ws.kernels[1], ws.buffers[1]
    general = kernel.general
    if record
        general.recording = true
        general.find_canonical = find_canonical
        _clear_recorded!(general)
    end
    try
        if total <= 64
            dense = ws.dense
            length(dense) < total * total && resize!(dense, min(ws.capacity, 64)^2)
            fill!(view(dense, 1:(total * total)), 0)
            @inbounds for index in eachindex(sources)
                dense[_directed_slot(sources[index], targets[index], total)] += 1
            end
            graph = DirectedGCGraph(total, dense)
            try
                canonicalize_directed_simple!(buffer, kernel, graph, colors)
            catch error
                error isa OverflowError || rethrow()
                record && _clear_recorded!(general)
                _canonicalize_directed_queue!(buffer, kernel, graph, colors)
            end
        else
            queue = _ensure_queue!(kernel)
            _directed_rows_from_edgelist!(
                queue.rows,
                queue.cursor,
                ws.edge_starts,
                ws.edge_by_target,
                ws.edge_order,
                sources,
                targets,
                total,
            )
            graph = DirectedSparseGCGraph(total, queue.rows)
            _canonicalize_directed_queue!(
                buffer, kernel, queue.rows, graph, colors; compute_inverse=find_canonical
            )
        end
    finally
        if record
            general.recording = false
            general.find_canonical = true
        end
    end
    return nothing
end

function _run_kernel!(ws::CanonicalizationWorkspace, n::Int)
    total = length(ws.colors)
    if total == 0
        empty = view(ws.colors, 1:0)
        return Canonicalization(empty, empty, 1, empty)
    end
    _reserve!(ws, total)
    _weak_components!(ws.components, ws.sources, ws.targets, total) == 1 ||
        return _canonicalize_components!(ws, n, total)
    _kernel!(ws, ws.colors, ws.sources, ws.targets, total)
    buffer = ws.buffers[1]
    general = ws.kernels[1].general
    return Canonicalization(
        view(buffer.canonical_to_old, 1:n),
        view(buffer.old_to_canonical, 1:n),
        buffer.automorphism_order,
        view(general.order_factors, 1:(total + 1)),
    )
end

# --- Disconnected graphs ---

function _find_root(parent::Vector{Int}, v::Int)
    @inbounds while parent[v] != v
        parent[v] = parent[parent[v]]
        v = parent[v]
    end
    return v
end

# Labels the weak components (numbered by smallest vertex) and returns their number.
function _weak_components!(cs::ComponentScratch, sources, targets, total::Int)::Int
    parent, component = cs.parent, cs.component
    resize!(parent, total)
    @inbounds for v in 1:total
        parent[v] = v
    end
    # A connected graph is known after `total - 1` successful unions; the labels are then unused.
    unions = 0
    @inbounds for index in eachindex(sources)
        a, b = _find_root(parent, sources[index]), _find_root(parent, targets[index])
        a == b && continue
        parent[max(a, b)] = min(a, b)
        (unions += 1) == total - 1 && return 1
    end
    total == 1 && return 1
    count = 0
    resize!(component, total)
    @inbounds for v in 1:total
        root = _find_root(parent, v)
        component[v] = root == v ? (count += 1) : component[root]
    end
    return count
end

# Groups `items` (vertices or edge indices) by the component `key(item)` into `flat`, with the
# items of component `c` at `flat[offsets[c]:(offsets[c + 1] - 1)]` in increasing order.
function _group_by_component!(offsets, flat, items, key::F, count::Int) where {F}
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

# Canonicalizes each weak component on its own and orders the components by exact certificates
# (size, colors in canonical order, sorted canonical edges). Canonical positions are then
# assigned color by color and, within one color, by component order, so principle 6 holds and
# isomorphic graphs get the same image. A run of `k` identical components contributes the
# factors `2, ..., k` to the group order.
# In-place O(n log n) worst-case, zero-allocation heapsort for permutation indices.
function _heapsort!(v::Vector{Int}, n::Int, lt::F)::Nothing where {F}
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

struct _ColorPosLess
    colors::Vector{Int}
    position::Vector{Int}
end

@inline function (lt::_ColorPosLess)(a::Int, b::Int)::Bool
    @inbounds begin
        ca, cb = lt.colors[a], lt.colors[b]
        return ca != cb ? ca < cb : lt.position[a] < lt.position[b]
    end
end

function _components_general_core!(
    ws::CanonicalizationWorkspace,
    n::Int,
    total::Int;
    compute_canon::Bool=true,
    compute_aut::Bool=false,
)::Int
    cs = ws.components
    component, colors = cs.component, ws.colors
    count = maximum(component)
    _group_by_component!(cs.vertex_offsets, cs.vertices, 1:total, v -> component[v], count)
    _group_by_component!(
        cs.edge_offsets,
        cs.edges,
        eachindex(ws.sources),
        e -> component[ws.sources[e]],
        count,
    )
    resize!(cs.local_index, total)
    @inbounds for c in 1:count, i in cs.vertex_offsets[c]:(cs.vertex_offsets[c + 1] - 1)
        cs.local_index[cs.vertices[i]] = i - cs.vertex_offsets[c] + 1
    end
    resize!(cs.canonical, total)
    resize!(cs.certificate_offsets, count + 1)
    empty!(cs.certificates)
    empty!(cs.factors)
    cert_mask = UInt64(0)
    if compute_aut
        _aut_reset!(ws.aut, n)
        cert_mask = _cert_ht_reset!(cs, count)
    end
    buffer = ws.buffers[1]
    general = ws.kernels[1].general
    for c in 1:count
        first_vertex = @inbounds cs.vertex_offsets[c]
        size = @inbounds cs.vertex_offsets[c + 1] - first_vertex
        edge_range = @inbounds cs.edge_offsets[c]:(cs.edge_offsets[c + 1] - 1)
        if size == 1
            @inbounds cs.canonical[first_vertex] = cs.vertices[first_vertex]
        else
            resize!(cs.colors, size)
            @inbounds for i in 1:size
                cs.colors[i] = colors[cs.vertices[first_vertex + i - 1]]
            end
            resize!(cs.sources, length(edge_range))
            resize!(cs.targets, length(edge_range))
            @inbounds for (k, e) in enumerate(edge_range)
                cs.sources[k] = cs.local_index[ws.sources[cs.edges[e]]]
                cs.targets[k] = cs.local_index[ws.targets[cs.edges[e]]]
            end
            _kernel!(
                ws,
                cs.colors,
                cs.sources,
                cs.targets,
                size;
                record=compute_aut,
                find_canonical=true,
            )
            @inbounds for i in 1:size
                cs.canonical[first_vertex + i - 1] = cs.vertices[first_vertex + buffer.canonical_to_old[i] - 1]
            end
            if iszero(buffer.automorphism_order)
                append!(cs.factors, view(general.order_factors, 1:(size + 1)))
            else
                push!(cs.factors, buffer.automorphism_order)
            end
        end
        # The certificate: size, colors in canonical order, sorted canonical edge codes.
        certificates = cs.certificates
        cert_start = length(certificates) + 1
        @inbounds cs.certificate_offsets[c] = cert_start
        push!(certificates, size)
        @inbounds for i in 1:size
            push!(certificates, colors[cs.canonical[first_vertex + i - 1]])
        end
        @inbounds for i in 1:size
            cs.local_index[cs.canonical[first_vertex + i - 1]] = i
        end
        push!(certificates, length(edge_range))
        first_edge = length(certificates) + 1
        @inbounds for e in edge_range
            source = cs.local_index[ws.sources[cs.edges[e]]]
            target = cs.local_index[ws.targets[cs.edges[e]]]
            push!(certificates, (source - 1) * size + target)
        end
        sort!(view(certificates, first_edge:length(certificates)); alg=QuickSort)
        cert_end = length(certificates)
        @inbounds cs.certificate_offsets[c + 1] = cert_end + 1

        if compute_aut && size >= 2
            h = UInt64(0xcbf29ce484222325)
            @inbounds for idx in cert_start:cert_end
                h = (h ⊻ UInt64(certificates[idx])) * UInt64(0x100000001b3)
            end
            if _cert_ht_insert_new!(cs, c, h, cert_mask, false)
                _aut_push_lifted_recorded!(ws.aut, general, cs.vertices, first_vertex, n)
            end
        end
    end
    @inbounds cs.certificate_offsets[count + 1] = length(cs.certificates) + 1
    resize!(cs.order, count)
    @inbounds for c in 1:count
        cs.order[c] = c
    end
    sort!(cs.order; alg=QuickSort, lt=(a, b) -> _certificate_less(cs, a, b))

    if compute_aut
        ord = cs.order
        voff = cs.vertex_offsets
        canon = cs.canonical
        aut = ws.aut
        i1 = 1
        @inbounds while i1 <= count
            c1 = ord[i1]
            i2 = i1
            while i2 < count && _certificate_equal(cs, ord[i2], ord[i2 + 1])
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
                need = 2 * sz
                if length(aut.tmp_dom) < need
                    resize!(aut.tmp_dom, need)
                    resize!(aut.tmp_img, need)
                end
                s = 0
                for r in 0:(sz - 1)
                    a = canon[off1 + r]
                    a <= n || continue
                    b = canon[off2 + r]
                    s += 1
                    aut.tmp_dom[s] = Int32(a)
                    aut.tmp_img[s] = Int32(b)
                    s += 1
                    aut.tmp_dom[s] = Int32(b)
                    aut.tmp_img[s] = Int32(a)
                end
                s > 0 && _aut_push_unsorted_gen!(aut, s)
                if m >= 3
                    need_c = m * sz
                    if length(aut.tmp_dom) < need_c
                        resize!(aut.tmp_dom, need_c)
                        resize!(aut.tmp_img, need_c)
                    end
                    sc = 0
                    for j in 0:(m - 1)
                        ca = ord[i1 + j]
                        cb = ord[i1 + (j + 1 == m ? 0 : j + 1)]
                        oa = voff[ca]
                        ob = voff[cb]
                        for r in 0:(sz - 1)
                            a = canon[oa + r]
                            a <= n || continue
                            sc += 1
                            aut.tmp_dom[sc] = Int32(a)
                            aut.tmp_img[sc] = Int32(canon[ob + r])
                        end
                    end
                    sc > 0 && _aut_push_unsorted_gen!(aut, sc)
                end
            end
            i1 = i2 + 1
        end
    else
        run = 1
        for i in 2:count
            run = _certificate_equal(cs, cs.order[i - 1], cs.order[i]) ? run + 1 : 1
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
                f > 1 && push!(ws.aut.factors, f)
            end
        end
        _aut_compute_orbits!(ws.aut, n)
    end

    if compute_canon
        # Concatenate the components in order, then sort stably by color.
        resize!(cs.permutation, total)
        resize!(cs.position, total)
        resize!(cs.rank, total)
        k = 0
        @inbounds for c in cs.order,
            i in cs.vertex_offsets[c]:(cs.vertex_offsets[c + 1] - 1)

            k += 1
            cs.permutation[k] = cs.canonical[i]
            cs.position[cs.canonical[i]] = k
        end
        _heapsort!(cs.permutation, total, _ColorPosLess(colors, cs.position))
        @inbounds for i in 1:total
            cs.rank[cs.permutation[i]] = i
        end
    end
    return order
end

function _canonicalize_components!(ws::CanonicalizationWorkspace, n::Int, total::Int)
    order = _components_general_core!(ws, n, total; compute_canon=true, compute_aut=false)
    cs = ws.components
    return Canonicalization(
        view(cs.permutation, 1:n),
        view(cs.rank, 1:n),
        order,
        view(cs.factors, 1:length(cs.factors)),
    )
end

function _certificate_range(cs::ComponentScratch, c::Int)
    return cs.certificate_offsets[c]:(cs.certificate_offsets[c + 1] - 1)
end

function _certificate_less(cs::ComponentScratch, a::Int, b::Int)::Bool
    ra, rb = _certificate_range(cs, a), _certificate_range(cs, b)
    length(ra) == length(rb) || return length(ra) < length(rb)
    for (i, j) in zip(ra, rb)
        x, y = cs.certificates[i], cs.certificates[j]
        x == y || return x < y
    end
    return false
end

function _certificate_equal(cs::ComponentScratch, a::Int, b::Int)::Bool
    return !_certificate_less(cs, a, b) && !_certificate_less(cs, b, a)
end

@inline function _uniform_edge_colors(g::ColoredMultigraph)::Bool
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

function _weak_components_multigraph!(cs::ComponentScratch, g::ColoredMultigraph)::Int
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
        a = _find_root(parent, u)
        for idx in lo:hi
            v = targets[idx]
            pv = parent[v]
            pv == a && continue
            if pv == v && a < v
                parent[v] = a
                (unions += 1) == n - 1 && return 1
                continue
            end
            b = _find_root(parent, pv)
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

function _components_uniform_core!(
    ws::CanonicalizationWorkspace,
    g::ColoredMultigraph{D},
    n::Int,
    count::Int;
    compute_canon::Bool=true,
    compute_aut::Bool=false,
    twin_free::Bool=false,
)::Int where {D}
    _reserve!(ws, n)
    cs = ws.components
    component = cs.component
    gcolors = g.colors
    _group_by_component!(cs.vertex_offsets, cs.vertices, 1:n, v -> component[v], count)
    resize!(cs.local_index, n)
    @inbounds for c in 1:count
        first_v = cs.vertex_offsets[c]
        last_v = cs.vertex_offsets[c + 1] - 1
        for i in first_v:last_v
            cs.local_index[cs.vertices[i]] = i - first_v + 1
        end
    end
    # Count how many components share each size; unique-size components need no edge sort.
    size_counts = ws.edge_starts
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
        _aut_reset!(ws.aut, n)
        cert_mask = _cert_ht_reset!(cs, count)
    end
    kernel, buffer = ws.kernels[1], ws.buffers[1]
    general = kernel.general
    offsets = g.offsets
    targets = g.targets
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
        if sz == 1
            @inbounds cs.canonical[first_v] = verts[first_v]
        else
            resize!(cs.colors, sz)
            @inbounds for i in 1:sz
                cs.colors[i] = gcolors[verts[first_v + i - 1]]
            end
            struct_order = _try_canonicalize_structural_component!(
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
                    _clear_recorded!(general)
                end
                try
                    if sz <= 64
                        empty!(cs.sources)
                        empty!(cs.targets)
                        @inbounds for i in 1:sz
                            u = verts[first_v + i - 1]
                            for idx in offsets[u]:(offsets[u + 1] - 1)
                                lv = lidx[targets[idx]]
                                _push_edge!(cs.sources, cs.targets, i, lv, mults[idx], D)
                            end
                        end
                        dense = ws.dense
                        length(dense) < sz * sz && resize!(dense, min(ws.capacity, 64)^2)
                        fill!(view(dense, 1:(sz * sz)), 0)
                        @inbounds for index in eachindex(cs.sources)
                            dense[_directed_slot(
                                cs.sources[index], cs.targets[index], sz
                            )] += 1
                        end
                        graph = DirectedGCGraph(sz, dense)
                        if compute_aut && !need_comp_canon
                            _canonicalize_directed_queue!(buffer, kernel, graph, cs.colors)
                        else
                            try
                                canonicalize_directed_simple!(
                                    buffer, kernel, graph, cs.colors
                                )
                            catch error
                                error isa OverflowError || rethrow()
                                compute_aut && _clear_recorded!(general)
                                _canonicalize_directed_queue!(
                                    buffer, kernel, graph, cs.colors
                                )
                            end
                        end
                    else
                        queue = _ensure_queue!(kernel)
                        _directed_rows_from_component!(
                            queue.rows, queue.cursor, g, verts, first_v, sz, lidx
                        )
                        sparse = DirectedSparseGCGraph(sz, queue.rows)
                        _canonicalize_directed_queue!(
                            buffer,
                            kernel,
                            queue.rows,
                            sparse,
                            cs.colors;
                            compute_inverse=false,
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
            if need_comp_canon
                @inbounds for i in 1:sz
                    cs.canonical[first_v + i - 1] = verts[first_v + buffer.canonical_to_old[i] - 1]
                end
            end
            if iszero(buffer.automorphism_order)
                append!(cs.factors, view(general.order_factors, 1:(sz + 1)))
            else
                push!(cs.factors, buffer.automorphism_order)
            end
        end
        certificates = cs.certificates
        cert_start = length(certificates) + 1
        @inbounds cs.certificate_offsets[c] = cert_start
        push!(certificates, sz)
        if !is_unique_size
            if sz == 1
                u = @inbounds cs.canonical[first_v]
                push!(certificates, @inbounds gcolors[u])
                # Self-loops on a 1-vertex component (if any).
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
                            (!D && u != v) && push!(certificates, code2)
                        end
                    end
                end
                @inbounds certificates[count_slot] = length(certificates) - first_edge + 1
                sort!(view(certificates, first_edge:length(certificates)); alg=QuickSort)
            end
        end
        cert_end = length(certificates)
        @inbounds cs.certificate_offsets[c + 1] = cert_end + 1

        if compute_aut && sz >= 2
            need_gens = true
            if !is_unique_size
                h = UInt64(0xcbf29ce484222325)
                @inbounds for idx in cert_start:cert_end
                    h = (h ⊻ UInt64(certificates[idx])) * UInt64(0x100000001b3)
                end
                need_gens = _cert_ht_insert_new!(cs, c, h, cert_mask, true)
            end
            if need_gens
                if was_structural
                    if struct_order != 1
                        _emit_structural_component_aut!(
                            ws.structural, ws.aut, verts, first_v
                        )
                    end
                else
                    _aut_push_lifted_recorded!(ws.aut, general, verts, first_v, n)
                end
            end
        end
    end
    @inbounds cs.certificate_offsets[count + 1] = length(cs.certificates) + 1
    resize!(cs.order, count)
    @inbounds for c in 1:count
        cs.order[c] = c
    end
    sort!(cs.order; alg=QuickSort, lt=(a, b) -> _certificate_less_sized(cs, a, b))

    if compute_aut
        ord = cs.order
        voff = cs.vertex_offsets
        canon = cs.canonical
        aut = ws.aut
        i1 = 1
        @inbounds while i1 <= count
            c1 = ord[i1]
            i2 = i1
            while i2 < count && _certificate_equal_sized(cs, ord[i2], ord[i2 + 1])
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
                    _aut_push_transposition!(aut, canon[off1], canon[off2])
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
                    _aut_push_unsorted_gen!(aut, need)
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
                    _aut_push_unsorted_gen!(aut, need_c)
                end
            end
            i1 = i2 + 1
        end
    else
        run = 1
        for i in 2:count
            run = _certificate_equal_sized(cs, cs.order[i - 1], cs.order[i]) ? run + 1 : 1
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
                f > 1 && push!(ws.aut.factors, f)
            end
        end
        _aut_compute_orbits!(ws.aut, n)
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
            _heapsort!(cs.permutation, n, _ColorPosLess(gcolors, cs.position))
            @inbounds for i in 1:n
                cs.rank[cs.permutation[i]] = i
            end
        end
    end
    return order
end

function _canonicalize_components_uniform!(
    ws::CanonicalizationWorkspace, g::ColoredMultigraph{D}, n::Int, count::Int
) where {D}
    order = _components_uniform_core!(
        ws, g, n, count; compute_canon=true, compute_aut=false
    )
    cs = ws.components
    return Canonicalization(
        view(cs.permutation, 1:n),
        view(cs.rank, 1:n),
        order,
        view(cs.factors, 1:length(cs.factors)),
    )
end

function _certificate_less_sized(cs::ComponentScratch, a::Int, b::Int)::Bool
    ra, rb = _certificate_range(cs, a), _certificate_range(cs, b)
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

function _certificate_equal_sized(cs::ComponentScratch, a::Int, b::Int)::Bool
    return !_certificate_less_sized(cs, a, b) && !_certificate_less_sized(cs, b, a)
end

function _fill_dense_from_multigraph!(
    dense::Vector{Int}, g::ColoredMultigraph{D}, n::Int
)::Nothing where {D}
    fill!(view(dense, 1:(n * n)), 0)
    offsets = g.offsets
    targets = g.targets
    mults = g.multiplicities
    @inbounds for u in 1:n
        for idx in offsets[u]:(offsets[u + 1] - 1)
            v = targets[idx]
            m = mults[idx]
            dense[_directed_slot(u, v, n)] = m
            if !D && u != v
                dense[_directed_slot(v, u, n)] = m
            end
        end
    end
    return nothing
end

function _canonicalize_connected_uniform!(
    ws::CanonicalizationWorkspace, g::ColoredMultigraph{D}, n::Int; twin_free::Bool=false
) where {D}
    if n == 1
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
    ss = ws.structural
    struct_order = _try_canonicalize_structural_connected!(ss, g, n)
    if struct_order >= 0
        return Canonicalization(
            view(ss.ord, 1:n),
            view(ss.rank, 1:n),
            struct_order,
            view(ss.factors, 1:length(ss.factors)),
        )
    end
    _reserve!(ws, n)
    kernel, buffer = ws.kernels[1], ws.buffers[1]
    general = kernel.general
    if n <= 64
        return _run_kernel!(ws, _load_entries!(ws, g))
    else
        queue = _ensure_queue!(kernel)
        _directed_rows_from_multigraph!(queue.rows, queue.cursor, g)
        sparse = DirectedSparseGCGraph(n, queue.rows)
        general.known_twin_free = twin_free
        try
            _canonicalize_directed_queue!(buffer, kernel, queue.rows, sparse, g.colors)
        finally
            general.known_twin_free = false
        end
        return Canonicalization(
            view(buffer.canonical_to_old, 1:n),
            view(buffer.old_to_canonical, 1:n),
            buffer.automorphism_order,
            view(general.order_factors, 1:(n + 1)),
        )
    end
end

function _run_packed_canonical!(
    ws::CanonicalizationWorkspace,
    kernel::DirectedSimpleCanonicalizationWorkspace,
    buffer::DirectedCanonicalizationBuffer,
    p::PackedRefinementScratch{N,W,I},
    g::ColoredMultigraph{D},
    n::Int,
    twin_free::Bool,
) where {N,W,I<:Unsigned,D}
    if !D && (g.num_edges == n - 1 || g.num_edges == n)
        ss = ws.structural
        struct_order = _try_canonicalize_structural_connected!(ss, g, n)
        if struct_order >= 0
            return Canonicalization(
                view(ss.ord, 1:n),
                view(ss.rank, 1:n),
                struct_order,
                view(ss.factors, 1:length(ss.factors)),
            )
        end
    end
    general = kernel.general
    general.known_twin_free = twin_free
    try
        _canonicalize_directed_packed!(buffer, general, p, n, g.colors)
    finally
        general.known_twin_free = false
    end
    return Canonicalization(
        view(buffer.canonical_to_old, 1:n),
        view(buffer.old_to_canonical, 1:n),
        buffer.automorphism_order,
        view(general.order_factors, 1:(n + 1)),
    )
end

function _canonicalize_uniform_no_twins!(
    ws::CanonicalizationWorkspace, g::ColoredMultigraph{D}, n::Int; twin_free::Bool=false
) where {D}
    if n <= 128 ||
        (n <= 256 && (D || 2 * g.num_edges > 4 * n)) ||
        (n <= 512 && (D ? g.num_edges > 8 * n : 2 * g.num_edges > 12 * n))
        _reserve!(ws, n)
        kernel, buffer = ws.kernels[1], ws.buffers[1]
        if n <= 64
            p64 = _ensure_packed64!(kernel)
            status = _pb_load_multigraph!(p64, g, n)
            if status == 1
                return _run_packed_canonical!(ws, kernel, buffer, p64, g, n, twin_free)
            elseif status == 0
                count = _weak_components_multigraph!(ws.components, g)
                return _canonicalize_components_uniform!(ws, g, n, count)
            end
        elseif n <= 128
            p128 = _ensure_packed128!(kernel)
            status = _pb_load_multigraph!(p128, g, n)
            if status == 1
                return _run_packed_canonical!(ws, kernel, buffer, p128, g, n, twin_free)
            elseif status == 0
                count = _weak_components_multigraph!(ws.components, g)
                return _canonicalize_components_uniform!(ws, g, n, count)
            end
        elseif n <= 256
            p256 = _ensure_packed256!(kernel)
            status = _pb_load_multigraph!(p256, g, n)
            if status == 1
                return _run_packed_canonical!(ws, kernel, buffer, p256, g, n, twin_free)
            elseif status == 0
                count = _weak_components_multigraph!(ws.components, g)
                return _canonicalize_components_uniform!(ws, g, n, count)
            end
        else
            p512 = _ensure_packed512!(kernel)
            status = _pb_load_multigraph!(p512, g, n)
            if status == 1
                return _run_packed_canonical!(ws, kernel, buffer, p512, g, n, twin_free)
            elseif status == 0
                count = _weak_components_multigraph!(ws.components, g)
                return _canonicalize_components_uniform!(ws, g, n, count)
            end
        end
    end
    if _uniform_edge_colors(g)
        count = _weak_components_multigraph!(ws.components, g)
        if count == 1
            return _canonicalize_connected_uniform!(ws, g, n; twin_free=twin_free)
        else
            return _canonicalize_components_uniform!(ws, g, n, count)
        end
    end
    return _run_kernel!(ws, _load_entries!(ws, g))
end

function _canonicalize_twin_quotient!(
    ws::CanonicalizationWorkspace, ::ColoredMultigraph{D}, n::Int, q::Int
) where {D}
    tw = ws.twins
    perm = tw.perm
    rank = tw.rank
    factors = tw.factors
    resize!(perm, n)
    resize!(rank, n)
    empty!(factors)

    if q == 1
        @inbounds for v in 1:n
            perm[v] = v
            rank[v] = v
        end
        order = 1
        for k in 2:n
            push!(factors, k)
            if !iszero(order)
                order, overflowed = Base.mul_with_overflow(order, k)
                overflowed && (order = 0)
            end
        end
        return Canonicalization(
            view(perm, 1:n), view(rank, 1:n), order, view(factors, 1:length(factors))
        )
    end

    qgraph = _build_twin_quotient!(tw, Val(D), q)
    cQ = _canonicalize_uniform_no_twins!(ws, qgraph, q)
    q_perm = canonical_permutation(cQ)

    pos = 0
    coff = tw.class_offsets
    cmem = tw.class_members
    @inbounds for qp in 1:q
        c = q_perm[qp]
        for idx in coff[c]:(coff[c + 1] - 1)
            v = cmem[idx]
            pos += 1
            perm[pos] = v
            rank[v] = pos
        end
    end

    order = cQ.order
    if iszero(order)
        for f in cQ.factors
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
    return Canonicalization(
        view(perm, 1:n), view(rank, 1:n), order, view(factors, 1:length(factors))
    )
end

# --- Verbs ---

"""
    canonicalize!(ws, g)

Canonicalize `g` with the workspace `ws` and return a [`Canonicalization`](@ref) that views `ws`.

`g` is a [`ColoredMultigraph`](@ref) or a [`GraphBuilder`](@ref); a builder is not mutated. The
result equals that of [`canonicalize`](@ref) and is valid until the next call on `ws`. A warmed
workspace canonicalizes a builder of one edge color without allocating; a builder with several
edge colors is first converted to a graph.

See also [`CanonicalizationWorkspace`](@ref).
"""
function canonicalize!(ws::CanonicalizationWorkspace, g::ColoredMultigraph{D}) where {D}
    n = num_vertices(g)
    if n == 0
        empty = view(ws.colors, 1:0)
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
    if 129 <= n <= 8192 &&
        (D ? g.num_edges <= 36 * n : 2 * g.num_edges <= 72 * n) &&
        _uniform_edge_colors(g) &&
        _all_unit_multiplicities(g.multiplicities)
        if !D && (g.num_edges == n - 1 || g.num_edges == n)
            ss = ws.structural
            struct_order = _try_canonicalize_structural_connected!(ss, g, n)
            if struct_order >= 0
                return Canonicalization(
                    view(ss.ord, 1:n),
                    view(ss.rank, 1:n),
                    struct_order,
                    view(ss.factors, 1:length(ss.factors)),
                )
            end
        end
        if _has_low_degree_diversity!(ws.twins, g, n)
            q = _detect_twins!(ws.twins, g, n)
            n - q >= max(16, n >> 4) && return _canonicalize_twin_quotient!(ws, g, n, q)
            q == n && return _canonicalize_uniform_no_twins!(ws, g, n; twin_free=true)
        end
    end
    return _canonicalize_uniform_no_twins!(ws, g, n; twin_free=false)
end

function canonicalize!(ws::CanonicalizationWorkspace, b::GraphBuilder{G}) where {G}
    isempty(b.edge_colors) ||
        all(==(first(b.edge_colors)), b.edge_colors) ||
        return canonicalize!(ws, G(b))
    return _run_kernel!(ws, _load_builder!(ws, b))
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

function _aut_from_structural!(ws::CanonicalizationWorkspace, n::Int, order::Int)
    aut = ws.aut
    ss = ws.structural
    _aut_reset!(aut, n)
    order != 1 && _emit_structural_aut!(ss, aut)
    if iszero(order)
        @inbounds for f in ss.factors
            f > 1 && push!(aut.factors, f)
        end
    end
    _aut_compute_orbits!(aut, n)
    return _aut_view(aut, n, order)
end

function _twin_save_partition!(level::TwinLevel, tw::TwinScratch, n::Int, q::Int)::Nothing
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
function _twin_lift_aut!(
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

    _aut_reset!(aut, n)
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
        _aut_push_unsorted_gen!(aut, total_s)
    end

    # Emit internal S_k generators (support 2 and sz) for one representative class per orbit.
    @inbounds for c in 1:q
        q_orbits[c] == c || continue
        sz = csize[c]
        sz >= 2 || continue
        o = coff[c]
        _aut_push_transposition!(aut, cmem[o], cmem[o + 1])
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
            _aut_push_unsorted_gen!(aut, sz)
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

function _twin_fill_symmetric_group!(aut::AutomorphismScratch, n::Int)::Int
    _aut_reset!(aut, n)
    _aut_push_transposition!(aut, 1, 2)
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
        _aut_push_sorted_gen!(aut, n)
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

function _automorphism_group_components_uniform!(
    ws::CanonicalizationWorkspace,
    g::ColoredMultigraph{D},
    n::Int,
    count::Int;
    twin_free::Bool=false,
) where {D}
    order = _components_uniform_core!(
        ws, g, n, count; compute_canon=false, compute_aut=true, twin_free=twin_free
    )
    return _aut_view(ws.aut, n, order)
end

function _run_packed_automorphism_group!(
    ws::CanonicalizationWorkspace,
    general::DirectedCanonicalizationWorkspace,
    buffer::DirectedCanonicalizationBuffer,
    p::PackedRefinementScratch{N,W,I},
    g::ColoredMultigraph{D},
    n::Int,
    twin_free::Bool,
) where {N,W,I<:Unsigned,D}
    general.recording = true
    general.find_canonical = false
    general.known_twin_free = twin_free
    _clear_recorded!(general)
    try
        _canonicalize_directed_packed!(buffer, general, p, n, g.colors)
    finally
        general.recording = false
        general.find_canonical = true
        general.known_twin_free = false
    end
    order = _aut_from_general!(ws.aut, general, n, n)
    return _aut_view(ws.aut, n, order)
end

function _automorphism_group_uniform_no_twins!(
    ws::CanonicalizationWorkspace, g::ColoredMultigraph{D}, n::Int; twin_free::Bool=false
) where {D}
    if (!D && (g.num_edges == n - 1 || g.num_edges == n)) || (D && g.num_edges == n)
        order = _try_canonicalize_structural_connected!(
            ws.structural, g, n; need_canon=false, save_aut=true
        )
        if order >= 0
            return _aut_from_structural!(ws, n, order)
        end
    end
    if n <= 128 ||
        (n <= 256 && (D || 2 * g.num_edges > 4 * n)) ||
        (n <= 512 && (D ? g.num_edges > 8 * n : 2 * g.num_edges > 12 * n))
        _reserve!(ws, n)
        kernel, buffer = ws.kernels[1], ws.buffers[1]
        general = kernel.general
        if n <= 64
            p64 = _ensure_packed64!(kernel)
            status = _pb_load_multigraph!(p64, g, n)
            if status == 1
                return _run_packed_automorphism_group!(
                    ws, general, buffer, p64, g, n, twin_free
                )
            elseif status == 0
                count = _weak_components_multigraph!(ws.components, g)
                return _automorphism_group_components_uniform!(
                    ws, g, n, count; twin_free=twin_free
                )
            end
        elseif n <= 128
            p128 = _ensure_packed128!(kernel)
            status = _pb_load_multigraph!(p128, g, n)
            if status == 1
                return _run_packed_automorphism_group!(
                    ws, general, buffer, p128, g, n, twin_free
                )
            elseif status == 0
                count = _weak_components_multigraph!(ws.components, g)
                return _automorphism_group_components_uniform!(
                    ws, g, n, count; twin_free=twin_free
                )
            end
        elseif n <= 256
            p256 = _ensure_packed256!(kernel)
            status = _pb_load_multigraph!(p256, g, n)
            if status == 1
                return _run_packed_automorphism_group!(
                    ws, general, buffer, p256, g, n, twin_free
                )
            elseif status == 0
                count = _weak_components_multigraph!(ws.components, g)
                return _automorphism_group_components_uniform!(
                    ws, g, n, count; twin_free=twin_free
                )
            end
        else
            p512 = _ensure_packed512!(kernel)
            status = _pb_load_multigraph!(p512, g, n)
            if status == 1
                return _run_packed_automorphism_group!(
                    ws, general, buffer, p512, g, n, twin_free
                )
            elseif status == 0
                count = _weak_components_multigraph!(ws.components, g)
                return _automorphism_group_components_uniform!(
                    ws, g, n, count; twin_free=twin_free
                )
            end
        end
    end

    count = _weak_components_multigraph!(ws.components, g)
    if count > 1
        return _automorphism_group_components_uniform!(ws, g, n, count; twin_free=twin_free)
    end
    _reserve!(ws, n)
    kernel, buffer = ws.kernels[1], ws.buffers[1]
    general = kernel.general
    queue = _ensure_queue!(kernel)
    _directed_rows_from_multigraph!(queue.rows, queue.cursor, g)
    sparse = DirectedSparseGCGraph(n, queue.rows)
    general.recording = true
    general.find_canonical = false
    general.known_twin_free = twin_free
    _clear_recorded!(general)
    try
        _canonicalize_directed_queue!(
            buffer, kernel, queue.rows, sparse, g.colors; compute_inverse=false
        )
    finally
        general.recording = false
        general.find_canonical = true
        general.known_twin_free = false
    end
    order = _aut_from_general!(ws.aut, general, n, n)
    return _aut_view(ws.aut, n, order)
end

function _automorphism_group_twin_quotient!(
    ws::CanonicalizationWorkspace, ::ColoredMultigraph{D}, n::Int, q::Int, depth::Int
) where {D}
    tw = ws.twins
    if q == 1
        order = _twin_fill_symmetric_group!(ws.aut, n)
        return _aut_view(ws.aut, n, order)
    end
    level = _ensure_twin_level!(tw, depth)
    _twin_save_partition!(level, tw, n, q)
    qgraph = _build_twin_quotient!(tw, Val(D), q)
    Gq = if q >= 65
        q2 = _detect_twins!(tw, qgraph, q)
        if q2 < q
            _automorphism_group_twin_quotient!(ws, qgraph, q, q2, depth + 1)
        else
            _automorphism_group_uniform_no_twins!(ws, qgraph, q; twin_free=true)
        end
    else
        _automorphism_group_uniform_no_twins!(ws, qgraph, q; twin_free=false)
    end
    order = _twin_lift_aut!(ws, n, q, level, Gq.order)
    return _aut_view(ws.aut, n, order)
end

"""
    automorphism_group!(ws, g)

Compute the automorphism group of `g` using the reusable workspace `ws` and return an
[`AutomorphismGroup`](@ref) viewing `ws`.

The result equals that of [`automorphism_group`](@ref) and is valid until the next call on
`ws`; `copy` detaches it. After warmup, repeated calls allocate zero bytes across connected,
structural, twin-rich, disconnected, directed and large graphs.

See also [`CanonicalizationWorkspace`](@ref), [`automorphism_group`](@ref),
[`canonicalize_with_group!`](@ref).
"""
function automorphism_group!(
    ws::CanonicalizationWorkspace, g::ColoredMultigraph{D}
) where {D}
    n = num_vertices(g)
    if n == 0
        _aut_reset!(ws.aut, 0)
        return _aut_view(ws.aut, 0, 1)
    elseif n == 1
        _aut_reset!(ws.aut, 1)
        @inbounds ws.aut.orbits[1] = 1
        return _aut_view(ws.aut, 1, 1)
    end
    if _uniform_edge_colors(g)
        if _all_unit_multiplicities(g.multiplicities)
            if (!D && (g.num_edges == n - 1 || g.num_edges == n)) || (D && g.num_edges == n)
                order = _try_canonicalize_structural_connected!(
                    ws.structural, g, n; need_canon=false, save_aut=true
                )
                if order >= 0
                    return _aut_from_structural!(ws, n, order)
                end
            end
            if n >= 65
                q = _detect_twins!(ws.twins, g, n)
                n - q >= max(16, n >> 4) &&
                    return _automorphism_group_twin_quotient!(ws, g, n, q, 1)
                return _automorphism_group_uniform_no_twins!(ws, g, n; twin_free=(q == n))
            end
        end
        return _automorphism_group_uniform_no_twins!(ws, g, n; twin_free=false)
    end
    n_orig = _load_entries!(ws, g)
    total = length(ws.colors)
    _reserve!(ws, total)
    if _weak_components!(ws.components, ws.sources, ws.targets, total) > 1
        order = _components_general_core!(
            ws, n_orig, total; compute_canon=false, compute_aut=true
        )
        return _aut_view(ws.aut, n_orig, order)
    end
    _kernel!(
        ws, ws.colors, ws.sources, ws.targets, total; record=true, find_canonical=false
    )
    order = _aut_from_general!(ws.aut, ws.kernels[1].general, n_orig, total)
    return _aut_view(ws.aut, n_orig, order)
end

"""
    automorphism_group(g)

Return the automorphism group of the graph `g` as an [`AutomorphismGroup`](@ref).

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
function automorphism_group(g::ColoredMultigraph)
    n = num_vertices(g)
    n == 0 && return AutomorphismGroup(0, 1, Int[], Int[], Int[1], Int32[], Int32[])
    n == 1 && return AutomorphismGroup(1, 1, Int[], Int[1], Int[1], Int32[], Int32[])
    return copy(automorphism_group!(CanonicalizationWorkspace(), g))
end

# --- Single-pass canonicalize_with_group! ---

function _run_packed_with_group!(
    ws::CanonicalizationWorkspace,
    kernel::DirectedSimpleCanonicalizationWorkspace,
    buffer::DirectedCanonicalizationBuffer,
    p::PackedRefinementScratch{N,W,I},
    g::ColoredMultigraph{D},
    n::Int,
    twin_free::Bool,
) where {N,W,I<:Unsigned,D}
    if !D && (g.num_edges == n - 1 || g.num_edges == n)
        ss = ws.structural
        struct_order = _try_canonicalize_structural_connected!(
            ss, g, n; need_canon=true, save_aut=true
        )
        if struct_order >= 0
            G = _aut_from_structural!(ws, n, struct_order)
            c = Canonicalization(
                view(ss.ord, 1:n),
                view(ss.rank, 1:n),
                struct_order,
                view(ws.aut.factors, 1:length(ws.aut.factors)),
            )
            return (c, G)
        end
    end
    general = kernel.general
    general.recording = true
    general.find_canonical = true
    general.known_twin_free = twin_free
    _clear_recorded!(general)
    try
        _canonicalize_directed_packed!(buffer, general, p, n, g.colors)
    finally
        general.recording = false
        general.find_canonical = true
        general.known_twin_free = false
    end
    order = _aut_from_general!(ws.aut, general, n, n)
    G = _aut_view(ws.aut, n, order)
    c = Canonicalization(
        view(buffer.canonical_to_old, 1:n),
        view(buffer.old_to_canonical, 1:n),
        order,
        view(ws.aut.factors, 1:length(ws.aut.factors)),
    )
    return (c, G)
end

function _canonicalize_with_group_components_uniform!(
    ws::CanonicalizationWorkspace,
    g::ColoredMultigraph{D},
    n::Int,
    count::Int;
    twin_free::Bool=false,
) where {D}
    order = _components_uniform_core!(
        ws, g, n, count; compute_canon=true, compute_aut=true, twin_free=twin_free
    )
    cs = ws.components
    G = _aut_view(ws.aut, n, order)
    c = Canonicalization(
        view(cs.permutation, 1:n),
        view(cs.rank, 1:n),
        order,
        view(ws.aut.factors, 1:length(ws.aut.factors)),
    )
    return (c, G)
end

function _canonicalize_with_group_connected_uniform!(
    ws::CanonicalizationWorkspace, g::ColoredMultigraph{D}, n::Int; twin_free::Bool=false
) where {D}
    ss = ws.structural
    struct_order = _try_canonicalize_structural_connected!(
        ss, g, n; need_canon=true, save_aut=true
    )
    if struct_order >= 0
        G = _aut_from_structural!(ws, n, struct_order)
        c = Canonicalization(
            view(ss.ord, 1:n),
            view(ss.rank, 1:n),
            struct_order,
            view(ws.aut.factors, 1:length(ws.aut.factors)),
        )
        return (c, G)
    end
    _reserve!(ws, n)
    kernel, buffer = ws.kernels[1], ws.buffers[1]
    general = kernel.general
    if n <= 64
        _load_entries!(ws, g)
        _kernel!(ws, ws.colors, ws.sources, ws.targets, n; record=true, find_canonical=true)
    else
        queue = _ensure_queue!(kernel)
        _directed_rows_from_multigraph!(queue.rows, queue.cursor, g)
        sparse = DirectedSparseGCGraph(n, queue.rows)
        general.recording = true
        general.find_canonical = true
        general.known_twin_free = twin_free
        _clear_recorded!(general)
        try
            _canonicalize_directed_queue!(buffer, kernel, queue.rows, sparse, g.colors)
        finally
            general.recording = false
            general.find_canonical = true
            general.known_twin_free = false
        end
    end
    order = _aut_from_general!(ws.aut, general, n, n)
    G = _aut_view(ws.aut, n, order)
    c = Canonicalization(
        view(buffer.canonical_to_old, 1:n),
        view(buffer.old_to_canonical, 1:n),
        order,
        view(ws.aut.factors, 1:length(ws.aut.factors)),
    )
    return (c, G)
end

function _canonicalize_with_group_uniform_no_twins!(
    ws::CanonicalizationWorkspace, g::ColoredMultigraph{D}, n::Int; twin_free::Bool=false
) where {D}
    if n <= 128 ||
        (n <= 256 && (D || 2 * g.num_edges > 4 * n)) ||
        (n <= 512 && (D ? g.num_edges > 8 * n : 2 * g.num_edges > 12 * n))
        _reserve!(ws, n)
        kernel, buffer = ws.kernels[1], ws.buffers[1]
        if n <= 64
            p64 = _ensure_packed64!(kernel)
            status = _pb_load_multigraph!(p64, g, n)
            if status == 1
                return _run_packed_with_group!(ws, kernel, buffer, p64, g, n, twin_free)
            elseif status == 0
                count = _weak_components_multigraph!(ws.components, g)
                return _canonicalize_with_group_components_uniform!(
                    ws, g, n, count; twin_free=twin_free
                )
            end
        elseif n <= 128
            p128 = _ensure_packed128!(kernel)
            status = _pb_load_multigraph!(p128, g, n)
            if status == 1
                return _run_packed_with_group!(ws, kernel, buffer, p128, g, n, twin_free)
            elseif status == 0
                count = _weak_components_multigraph!(ws.components, g)
                return _canonicalize_with_group_components_uniform!(
                    ws, g, n, count; twin_free=twin_free
                )
            end
        elseif n <= 256
            p256 = _ensure_packed256!(kernel)
            status = _pb_load_multigraph!(p256, g, n)
            if status == 1
                return _run_packed_with_group!(ws, kernel, buffer, p256, g, n, twin_free)
            elseif status == 0
                count = _weak_components_multigraph!(ws.components, g)
                return _canonicalize_with_group_components_uniform!(
                    ws, g, n, count; twin_free=twin_free
                )
            end
        else
            p512 = _ensure_packed512!(kernel)
            status = _pb_load_multigraph!(p512, g, n)
            if status == 1
                return _run_packed_with_group!(ws, kernel, buffer, p512, g, n, twin_free)
            elseif status == 0
                count = _weak_components_multigraph!(ws.components, g)
                return _canonicalize_with_group_components_uniform!(
                    ws, g, n, count; twin_free=twin_free
                )
            end
        end
    end
    if _uniform_edge_colors(g)
        count = _weak_components_multigraph!(ws.components, g)
        if count == 1
            return _canonicalize_with_group_connected_uniform!(
                ws, g, n; twin_free=twin_free
            )
        else
            return _canonicalize_with_group_components_uniform!(
                ws, g, n, count; twin_free=twin_free
            )
        end
    end
    n_orig = _load_entries!(ws, g)
    total = length(ws.colors)
    _reserve!(ws, total)
    if _weak_components!(ws.components, ws.sources, ws.targets, total) > 1
        order = _components_general_core!(
            ws, n_orig, total; compute_canon=true, compute_aut=true
        )
        cs = ws.components
        G = _aut_view(ws.aut, n_orig, order)
        c = Canonicalization(
            view(cs.permutation, 1:n_orig),
            view(cs.rank, 1:n_orig),
            order,
            view(ws.aut.factors, 1:length(ws.aut.factors)),
        )
        return (c, G)
    end
    _kernel!(ws, ws.colors, ws.sources, ws.targets, total; record=true, find_canonical=true)
    order = _aut_from_general!(ws.aut, ws.kernels[1].general, n_orig, total)
    buffer = ws.buffers[1]
    G = _aut_view(ws.aut, n_orig, order)
    c = Canonicalization(
        view(buffer.canonical_to_old, 1:n_orig),
        view(buffer.old_to_canonical, 1:n_orig),
        order,
        view(ws.aut.factors, 1:length(ws.aut.factors)),
    )
    return (c, G)
end

function _canonicalize_with_group_twin_quotient!(
    ws::CanonicalizationWorkspace, ::ColoredMultigraph{D}, n::Int, q::Int
) where {D}
    tw = ws.twins
    perm = tw.perm
    rank = tw.rank
    resize!(perm, n)
    resize!(rank, n)
    if q == 1
        @inbounds for v in 1:n
            perm[v] = v
            rank[v] = v
        end
        order = _twin_fill_symmetric_group!(ws.aut, n)
        G = _aut_view(ws.aut, n, order)
        c = Canonicalization(
            view(perm, 1:n),
            view(rank, 1:n),
            order,
            view(ws.aut.factors, 1:length(ws.aut.factors)),
        )
        return (c, G)
    end
    level = _ensure_twin_level!(tw, 1)
    _twin_save_partition!(level, tw, n, q)
    qgraph = _build_twin_quotient!(tw, Val(D), q)
    cQ, Gq = _canonicalize_with_group_uniform_no_twins!(ws, qgraph, q)
    q_perm = canonical_permutation(cQ)
    coff = level.class_offsets
    cmem = level.class_members
    pos = 0
    @inbounds for qp in 1:q
        c_id = q_perm[qp]
        for idx in coff[c_id]:(coff[c_id + 1] - 1)
            v = cmem[idx]
            pos += 1
            perm[pos] = v
            rank[v] = pos
        end
    end
    order = _twin_lift_aut!(ws, n, q, level, Gq.order)
    G = _aut_view(ws.aut, n, order)
    c = Canonicalization(
        view(perm, 1:n),
        view(rank, 1:n),
        order,
        view(ws.aut.factors, 1:length(ws.aut.factors)),
    )
    return (c, G)
end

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
    if n == 0
        empty_i = view(ws.colors, 1:0)
        _aut_reset!(ws.aut, 0)
        return (Canonicalization(empty_i, empty_i, 1, empty_i), _aut_view(ws.aut, 0, 1))
    elseif n == 1
        ss = ws.structural
        resize!(ss.ord, 1)
        resize!(ss.rank, 1)
        @inbounds ss.ord[1] = 1
        @inbounds ss.rank[1] = 1
        _aut_reset!(ws.aut, 1)
        @inbounds ws.aut.orbits[1] = 1
        return (
            Canonicalization(
                view(ss.ord, 1:1), view(ss.rank, 1:1), 1, view(ws.aut.factors, 1:0)
            ),
            _aut_view(ws.aut, 1, 1),
        )
    end
    if 129 <= n <= 8192 &&
        (D ? g.num_edges <= 36 * n : 2 * g.num_edges <= 72 * n) &&
        _uniform_edge_colors(g) &&
        _all_unit_multiplicities(g.multiplicities)
        if !D && (g.num_edges == n - 1 || g.num_edges == n)
            ss = ws.structural
            struct_order = _try_canonicalize_structural_connected!(
                ss, g, n; need_canon=true, save_aut=true
            )
            if struct_order >= 0
                G = _aut_from_structural!(ws, n, struct_order)
                c = Canonicalization(
                    view(ss.ord, 1:n),
                    view(ss.rank, 1:n),
                    struct_order,
                    view(ws.aut.factors, 1:length(ws.aut.factors)),
                )
                return (c, G)
            end
        end
        if _has_low_degree_diversity!(ws.twins, g, n)
            q = _detect_twins!(ws.twins, g, n)
            n - q >= max(16, n >> 4) &&
                return _canonicalize_with_group_twin_quotient!(ws, g, n, q)
            q == n &&
                return _canonicalize_with_group_uniform_no_twins!(ws, g, n; twin_free=true)
        end
    end
    return _canonicalize_with_group_uniform_no_twins!(ws, g, n; twin_free=false)
end

"""
    canonicalize_with_group(g) -> Tuple{Canonicalization, AutomorphismGroup}

Return `(c, G)`, the canonical labeling and the automorphism group of `g`, computed in a
single search pass.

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
function canonicalize_with_group(g::ColoredMultigraph)
    c, G = canonicalize_with_group!(CanonicalizationWorkspace(), g)
    return (copy(c), copy(G))
end

# --- Zero-allocation simple adjacency-list hooks (used by GraphsExt) ---

function _load_simple_adjlist!(
    sa::SimpleAdjScratch, fadjlist::F, n::Int, num_edges::Int, colors::C, ::Val{D}
)::ColoredMultigraph{
    D
} where {
    F<:AbstractVector{<:AbstractVector{<:Integer}},
    C<:Union{Nothing,AbstractVector{<:Integer}},
    D,
}
    scolors = sa.colors
    if colors === nothing
        length(scolors) != n && resize!(scolors, n)
        fill!(scolors, 1)
    else
        length(colors) == n || throw(ArgumentError("There must be one color per vertex."))
        length(scolors) != n && resize!(scolors, n)
        @inbounds for i in 1:n
            scolors[i] = Int(colors[i])
        end
    end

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
        unsorted && _sort_slice_ints!(targets, row_start, pos)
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

function _canonicalize_simple_adjlist!(
    ws::CanonicalizationWorkspace,
    fadjlist::F,
    n::Int,
    num_edges::Int,
    colors::C,
    directed::Val{D},
) where {
    F<:AbstractVector{<:AbstractVector{<:Integer}},
    C<:Union{Nothing,AbstractVector{<:Integer}},
    D,
}
    g_view = _load_simple_adjlist!(ws.adj_a, fadjlist, n, num_edges, colors, directed)
    return canonicalize!(ws, g_view)
end

function _automorphism_group_simple_adjlist!(
    ws::CanonicalizationWorkspace,
    fadjlist::F,
    n::Int,
    num_edges::Int,
    colors::C,
    directed::Val{D},
) where {
    F<:AbstractVector{<:AbstractVector{<:Integer}},
    C<:Union{Nothing,AbstractVector{<:Integer}},
    D,
}
    g_view = _load_simple_adjlist!(ws.adj_a, fadjlist, n, num_edges, colors, directed)
    return automorphism_group!(ws, g_view)
end

function _canonicalize_with_group_simple_adjlist!(
    ws::CanonicalizationWorkspace,
    fadjlist::F,
    n::Int,
    num_edges::Int,
    colors::C,
    directed::Val{D},
) where {
    F<:AbstractVector{<:AbstractVector{<:Integer}},
    C<:Union{Nothing,AbstractVector{<:Integer}},
    D,
}
    g_view = _load_simple_adjlist!(ws.adj_a, fadjlist, n, num_edges, colors, directed)
    return canonicalize_with_group!(ws, g_view)
end

function _canonical_hash128_simple_adjlist!(
    ws::CanonicalizationWorkspace,
    fadjlist::F,
    n::Int,
    num_edges::Int,
    colors::C,
    directed::Val{D},
)::UInt128 where {
    F<:AbstractVector{<:AbstractVector{<:Integer}},
    C<:Union{Nothing,AbstractVector{<:Integer}},
    D,
}
    g_view = _load_simple_adjlist!(ws.adj_a, fadjlist, n, num_edges, colors, directed)
    return canonical_hash128!(ws, g_view)
end

function _is_isomorphic_simple_adjlist!(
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
    F1<:AbstractVector{<:AbstractVector{<:Integer}},
    C1<:Union{Nothing,AbstractVector{<:Integer}},
    F2<:AbstractVector{<:AbstractVector{<:Integer}},
    C2<:Union{Nothing,AbstractVector{<:Integer}},
    D,
}
    if c1 !== nothing && length(c1) != n1
        throw(ArgumentError("There must be one color per vertex."))
    end
    if c2 !== nothing && length(c2) != n2
        throw(ArgumentError("There must be one color per vertex."))
    end
    (n1 == n2 && m1 == m2) || return false
    g_view = _load_simple_adjlist!(ws.adj_a, fadj1, n1, m1, c1, directed)
    h_view = _load_simple_adjlist!(ws.adj_b, fadj2, n2, m2, c2, directed)
    return is_isomorphic!(ws, g_view, h_view)
end

function _isomorphism_simple_adjlist!(
    out::Vector{Int},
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
    F1<:AbstractVector{<:AbstractVector{<:Integer}},
    C1<:Union{Nothing,AbstractVector{<:Integer}},
    F2<:AbstractVector{<:AbstractVector{<:Integer}},
    C2<:Union{Nothing,AbstractVector{<:Integer}},
    D,
}
    if c1 !== nothing && length(c1) != n1
        throw(ArgumentError("There must be one color per vertex."))
    end
    if c2 !== nothing && length(c2) != n2
        throw(ArgumentError("There must be one color per vertex."))
    end
    (n1 == n2 && m1 == m2) || return false
    g_view = _load_simple_adjlist!(ws.adj_a, fadj1, n1, m1, c1, directed)
    h_view = _load_simple_adjlist!(ws.adj_b, fadj2, n2, m2, c2, directed)
    return isomorphism!(out, ws, g_view, h_view)
end

function _verify_isomorphic_simple_adjlist!(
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
    need_map::Bool,
)::Bool where {
    F1<:AbstractVector{<:AbstractVector{<:Integer}},
    C1<:Union{Nothing,AbstractVector{<:Integer}},
    F2<:AbstractVector{<:AbstractVector{<:Integer}},
    C2<:Union{Nothing,AbstractVector{<:Integer}},
    D,
}
    if c1 !== nothing && length(c1) != n1
        throw(ArgumentError("There must be one color per vertex."))
    end
    if c2 !== nothing && length(c2) != n2
        throw(ArgumentError("There must be one color per vertex."))
    end
    (n1 == n2 && m1 == m2) || return false
    g_view = _load_simple_adjlist!(ws.adj_a, fadj1, n1, m1, c1, directed)
    h_view = _load_simple_adjlist!(ws.adj_b, fadj2, n2, m2, c2, directed)
    return _verify_isomorphic!(ws, g_view, h_view, need_map)
end

function _extract_isomorphism(ws::CanonicalizationWorkspace, n::Int)::Vector{Int}
    out = Vector{Int}(undef, n)
    phi = ws.hash.colors_a
    @inbounds for u in 1:n
        out[phi[u]] = u
    end
    return out
end

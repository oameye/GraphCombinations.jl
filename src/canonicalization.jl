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
end

ComponentScratch() = ComponentScratch((Int[] for _ in 1:18)...)

"""
    CanonicalizationWorkspace()

Create reusable search storage for [`canonicalize!`](@ref).

Creation is cheap: the kernels are built on first use and grow with the largest graph seen. One
workspace serves directed and undirected graphs, with or without edge colors and multi-edges. A
workspace, and every [`Canonicalization`](@ref) it returns, belongs to one task.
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
    total::Int,
)
    kernel, buffer = ws.kernels[1], ws.buffers[1]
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
            general = kernel.recursive.packed.workspace
            _canonicalize_directed_queue!(
                buffer, general, _ensure_queue!(kernel), graph, colors
            )
        end
    else
        general = kernel.recursive.packed.workspace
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
        _canonicalize_directed_queue!(buffer, general, queue, queue.rows, graph, colors)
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
    general = ws.kernels[1].recursive.packed.workspace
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

function _canonicalize_components!(ws::CanonicalizationWorkspace, n::Int, total::Int)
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
    for c in 1:count, i in cs.vertex_offsets[c]:(cs.vertex_offsets[c + 1] - 1)
        cs.local_index[cs.vertices[i]] = i - cs.vertex_offsets[c] + 1
    end
    resize!(cs.canonical, total)
    resize!(cs.certificate_offsets, count + 1)
    empty!(cs.certificates)
    empty!(cs.factors)
    buffer = ws.buffers[1]
    general = ws.kernels[1].recursive.packed.workspace
    for c in 1:count
        first_vertex = cs.vertex_offsets[c]
        size = cs.vertex_offsets[c + 1] - first_vertex
        edge_range = cs.edge_offsets[c]:(cs.edge_offsets[c + 1] - 1)
        if size == 1
            cs.canonical[first_vertex] = cs.vertices[first_vertex]
        else
            resize!(cs.colors, size)
            for i in 1:size
                cs.colors[i] = colors[cs.vertices[first_vertex + i - 1]]
            end
            resize!(cs.sources, length(edge_range))
            resize!(cs.targets, length(edge_range))
            for (k, e) in enumerate(edge_range)
                cs.sources[k] = cs.local_index[ws.sources[cs.edges[e]]]
                cs.targets[k] = cs.local_index[ws.targets[cs.edges[e]]]
            end
            _kernel!(ws, cs.colors, cs.sources, cs.targets, size)
            for i in 1:size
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
        cs.certificate_offsets[c] = length(certificates) + 1
        push!(certificates, size)
        for i in 1:size
            push!(certificates, colors[cs.canonical[first_vertex + i - 1]])
        end
        for i in 1:size
            cs.local_index[cs.canonical[first_vertex + i - 1]] = i
        end
        push!(certificates, length(edge_range))
        first_edge = length(certificates) + 1
        for e in edge_range
            source = cs.local_index[ws.sources[cs.edges[e]]]
            target = cs.local_index[ws.targets[cs.edges[e]]]
            push!(certificates, (source - 1) * size + target)
        end
        sort!(view(certificates, first_edge:length(certificates)); alg=QuickSort)
    end
    cs.certificate_offsets[count + 1] = length(cs.certificates) + 1
    resize!(cs.order, count)
    for c in 1:count
        cs.order[c] = c
    end
    sort!(cs.order; alg=QuickSort, lt=(a, b) -> _certificate_less(cs, a, b))
    run = 1
    for i in 2:count
        run = _certificate_equal(cs, cs.order[i - 1], cs.order[i]) ? run + 1 : 1
        run > 1 && push!(cs.factors, run)
    end
    order = 1
    for factor in cs.factors
        order, overflowed = Base.mul_with_overflow(order, factor)
        overflowed && (order=0; break)
    end
    # Concatenate the components in order, then sort stably by color.
    resize!(cs.permutation, total)
    resize!(cs.position, total)
    resize!(cs.rank, total)
    k = 0
    for c in cs.order, i in cs.vertex_offsets[c]:(cs.vertex_offsets[c + 1] - 1)
        k += 1
        cs.permutation[k] = cs.canonical[i]
        cs.position[cs.canonical[i]] = k
    end
    _heapsort!(cs.permutation, total, _ColorPosLess(colors, cs.position))
    for i in 1:total
        cs.rank[cs.permutation[i]] = i
    end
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

function _canonicalize_components_uniform!(
    ws::CanonicalizationWorkspace, g::ColoredMultigraph{D}, n::Int, count::Int
) where {D}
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
    kernel, buffer = ws.kernels[1], ws.buffers[1]
    general = kernel.recursive.packed.workspace
    offsets = g.offsets
    targets = g.targets
    mults = g.multiplicities

    for c in 1:count
        first_v = cs.vertex_offsets[c]
        sz = cs.vertex_offsets[c + 1] - first_v
        if sz == 1
            @inbounds cs.canonical[first_v] = cs.vertices[first_v]
        else
            resize!(cs.colors, sz)
            @inbounds for i in 1:sz
                cs.colors[i] = gcolors[cs.vertices[first_v + i - 1]]
            end
            struct_order = _try_canonicalize_structural_component!(
                ws.structural,
                buffer,
                general.order_factors,
                g,
                cs.vertices,
                first_v,
                sz,
                cs.local_index,
                cs.colors,
            )
            if struct_order < 0
                if sz <= 64
                    empty!(cs.sources)
                    empty!(cs.targets)
                    @inbounds for i in 1:sz
                        u = cs.vertices[first_v + i - 1]
                        for idx in offsets[u]:(offsets[u + 1] - 1)
                            lv = cs.local_index[targets[idx]]
                            _push_edge!(cs.sources, cs.targets, i, lv, mults[idx], D)
                        end
                    end
                    _kernel!(ws, cs.colors, cs.sources, cs.targets, sz)
                else
                    queue = _ensure_queue!(kernel)
                    _directed_rows_from_component!(
                        queue.rows,
                        queue.cursor,
                        g,
                        cs.vertices,
                        first_v,
                        sz,
                        cs.local_index,
                    )
                    sparse = DirectedSparseGCGraph(sz, queue.rows)
                    _canonicalize_directed_queue!(
                        buffer,
                        general,
                        queue,
                        queue.rows,
                        sparse,
                        cs.colors;
                        compute_inverse=false,
                    )
                end
            end
            @inbounds for i in 1:sz
                cs.canonical[first_v + i - 1] = cs.vertices[first_v + buffer.canonical_to_old[i] - 1]
            end
            if iszero(buffer.automorphism_order)
                append!(cs.factors, view(general.order_factors, 1:(sz + 1)))
            else
                push!(cs.factors, buffer.automorphism_order)
            end
        end
        certificates = cs.certificates
        cs.certificate_offsets[c] = length(certificates) + 1
        push!(certificates, sz)
        if @inbounds size_counts[sz] > 1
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
                    cs.local_index[cs.canonical[first_v + i - 1]] = i
                end
                count_slot = length(certificates) + 1
                push!(certificates, 0)
                first_edge = length(certificates) + 1
                @inbounds for i in 1:sz
                    u = cs.vertices[first_v + i - 1]
                    cu = cs.local_index[u]
                    for idx in offsets[u]:(offsets[u + 1] - 1)
                        v = targets[idx]
                        cv = cs.local_index[v]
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
    end
    cs.certificate_offsets[count + 1] = length(cs.certificates) + 1
    resize!(cs.order, count)
    @inbounds for c in 1:count
        cs.order[c] = c
    end
    sort!(cs.order; alg=QuickSort, lt=(a, b) -> _certificate_less_sized(cs, a, b))
    run = 1
    for i in 2:count
        run = _certificate_equal_sized(cs, cs.order[i - 1], cs.order[i]) ? run + 1 : 1
        run > 1 && push!(cs.factors, run)
    end
    order = 1
    for factor in cs.factors
        order, overflowed = Base.mul_with_overflow(order, factor)
        overflowed && (order=0; break)
    end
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
    general = kernel.recursive.packed.workspace
    if n <= 64
        return _run_kernel!(ws, _load_entries!(ws, g))
    else
        queue = _ensure_queue!(kernel)
        _directed_rows_from_multigraph!(queue.rows, queue.cursor, g)
        sparse = DirectedSparseGCGraph(n, queue.rows)
        general.known_twin_free = twin_free
        try
            _canonicalize_directed_queue!(
                buffer, general, queue, queue.rows, sparse, g.colors
            )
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
            status = _packed64_load_multigraph!(p64, g, n)
            if status == 1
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
                general = kernel.recursive.packed.workspace
                general.known_twin_free = twin_free
                try
                    _canonicalize_directed_packed64!(buffer, general, p64, n, g.colors)
                finally
                    general.known_twin_free = false
                end
                return Canonicalization(
                    view(buffer.canonical_to_old, 1:n),
                    view(buffer.old_to_canonical, 1:n),
                    buffer.automorphism_order,
                    view(general.order_factors, 1:(n + 1)),
                )
            elseif status == 0
                count = _weak_components_multigraph!(ws.components, g)
                return _canonicalize_components_uniform!(ws, g, n, count)
            end
        elseif n <= 128
            p128 = _ensure_packed128!(kernel)
            status = _packed128_load_multigraph!(p128, g, n)
            if status == 1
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
                general = kernel.recursive.packed.workspace
                general.known_twin_free = twin_free
                try
                    _canonicalize_directed_packed128!(buffer, general, p128, n, g.colors)
                finally
                    general.known_twin_free = false
                end
                return Canonicalization(
                    view(buffer.canonical_to_old, 1:n),
                    view(buffer.old_to_canonical, 1:n),
                    buffer.automorphism_order,
                    view(general.order_factors, 1:(n + 1)),
                )
            elseif status == 0
                count = _weak_components_multigraph!(ws.components, g)
                return _canonicalize_components_uniform!(ws, g, n, count)
            end
        elseif n <= 256
            p256 = _ensure_packed256!(kernel)
            status = _packed256_load_multigraph!(p256, g, n)
            if status == 1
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
                general = kernel.recursive.packed.workspace
                general.known_twin_free = twin_free
                try
                    _canonicalize_directed_packed256!(buffer, general, p256, n, g.colors)
                finally
                    general.known_twin_free = false
                end
                return Canonicalization(
                    view(buffer.canonical_to_old, 1:n),
                    view(buffer.old_to_canonical, 1:n),
                    buffer.automorphism_order,
                    view(general.order_factors, 1:(n + 1)),
                )
            elseif status == 0
                count = _weak_components_multigraph!(ws.components, g)
                return _canonicalize_components_uniform!(ws, g, n, count)
            end
        else
            p512 = _ensure_packed512!(kernel)
            status = _packed512_load_multigraph!(p512, g, n)
            if status == 1
                general = kernel.recursive.packed.workspace
                general.known_twin_free = twin_free
                try
                    _canonicalize_directed_packed512!(buffer, general, p512, n, g.colors)
                finally
                    general.known_twin_free = false
                end
                return Canonicalization(
                    view(buffer.canonical_to_old, 1:n),
                    view(buffer.old_to_canonical, 1:n),
                    buffer.automorphism_order,
                    view(general.order_factors, 1:(n + 1)),
                )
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

"""
    is_isomorphic(g, h)

Return whether the graphs `g` and `h` are isomorphic, preserving vertex and edge colors.

See also [`isomorphism`](@ref).
"""
function is_isomorphic(g::ColoredMultigraph{D}, h::ColoredMultigraph{D})::Bool where {D}
    num_vertices(g) == num_vertices(h) && num_edges(g) == num_edges(h) || return false
    sort(g.colors) == sort(h.colors) || return false
    return canonical_form(g) == canonical_form(h)
end

"""
    isomorphism(g, h)

Return a permutation `p` with `relabel(g, p) == h`, or `nothing` if the graphs `g` and `h` are not
isomorphic.

Isomorphisms preserve vertex and edge colors.

# Examples
```jldoctest
julia> g, h = ColoredGraph([1, 2], [1 => 2]), ColoredGraph([2, 1], [1 => 2]);

julia> isomorphism(g, h)
2-element Vector{Int64}:
 2
 1
```

See also [`is_isomorphic`](@ref), [`relabel`](@ref).
"""
function isomorphism(g::ColoredMultigraph{D}, h::ColoredMultigraph{D}) where {D}
    num_vertices(g) == num_vertices(h) || return nothing
    cg, ch = canonicalize(g), canonicalize(h)
    canonical_form(g, cg) == canonical_form(h, ch) || return nothing
    return canonical_permutation(cg)[invperm(canonical_permutation(ch))]
end

# --- Automorphism groups ---

"""
    AutomorphismGroup

Result of [`automorphism_group`](@ref): the automorphism group of a graph.

Read it with [`group_order`](@ref), [`has_trivial_automorphisms`](@ref), [`orbits`](@ref) and
[`generators`](@ref).
"""
struct AutomorphismGroup
    order::Int
    factors::Vector{Int}
    orbits::Vector{Int}
    generators::Vector{Vector{Int}}
end

function _orbits_from_generators(n::Int, gens::Vector{Vector{Int}})::Vector{Int}
    parent = Vector{Int}(undef, n)
    @inbounds for v in 1:n
        parent[v] = v
    end
    @inbounds for g in gens
        for v in 1:n
            u = g[v]
            u == v && continue
            a = _find_root(parent, v)
            b = _find_root(parent, u)
            if a < b
                parent[b] = a
            elseif b < a
                parent[a] = b
            end
        end
    end
    @inbounds for v in 1:n
        parent[v] = parent[parent[v]]
    end
    return parent
end

function _extract_recorded_generators(
    recorded::Vector{Int}, n::Int, total::Int
)::Vector{Vector{Int}}
    gens = Vector{Vector{Int}}()
    seen = Set{UInt64}()
    len = length(recorded)
    @inbounds for offset in 0:total:(len - 1)
        is_id = true
        h = UInt64(0xcbf29ce484222325)
        for v in 1:n
            img = recorded[offset + v]
            img != v && (is_id = false)
            h = (h ⊻ (img % UInt64)) * 0x100000001b3
        end
        is_id && continue
        dup = false
        if h in seen
            for existing in gens
                same = true
                for v in 1:n
                    if existing[v] != recorded[offset + v]
                        same = false
                        break
                    end
                end
                if same
                    dup = true
                    break
                end
            end
        end
        dup && continue
        push!(seen, h)
        image = Vector{Int}(undef, n)
        for v in 1:n
            image[v] = recorded[offset + v]
        end
        push!(gens, image)
    end
    return gens
end

function _extract_component_graph(
    g::ColoredMultigraph{D},
    comp_vertices::Vector{Int},
    first_v::Int,
    sz::Int,
    local_index::Vector{Int},
)::ColoredMultigraph{D} where {D}
    gcolors = g.colors
    sub_colors = Vector{Int}(undef, sz)
    @inbounds for i in 1:sz
        sub_colors[i] = gcolors[comp_vertices[first_v + i - 1]]
    end
    sub_offsets = Vector{Int}(undef, sz + 1)
    sub_targets = Int[]
    sub_ec = Int[]
    sub_mults = Int[]
    offsets = g.offsets
    targets = g.targets
    ec = g.edge_colors
    mults = g.multiplicities
    total_edges = 0
    if !D
        # Re-normalize undirected edges to `lu <= lv` and sort per row.
        deg = zeros(Int, sz)
        @inbounds for i in 1:sz
            u = comp_vertices[first_v + i - 1]
            for idx in offsets[u]:(offsets[u + 1] - 1)
                lv = local_index[targets[idx]]
                lu = min(i, lv)
                deg[lu] += 1
            end
        end
        @inbounds sub_offsets[1] = 1
        @inbounds for i in 1:sz
            sub_offsets[i + 1] = sub_offsets[i] + deg[i]
        end
        m_distinct = @inbounds sub_offsets[sz + 1] - 1
        resize!(sub_targets, m_distinct)
        resize!(sub_ec, m_distinct)
        resize!(sub_mults, m_distinct)
        cursor = copy(view(sub_offsets, 1:sz))
        @inbounds for i in 1:sz
            u = comp_vertices[first_v + i - 1]
            for idx in offsets[u]:(offsets[u + 1] - 1)
                lv = local_index[targets[idx]]
                lu = i <= lv ? i : lv
                rv = i <= lv ? lv : i
                pos = cursor[lu]
                sub_targets[pos] = rv
                sub_ec[pos] = ec[idx]
                sub_mults[pos] = mults[idx]
                cursor[lu] = pos + 1
                total_edges += mults[idx]
            end
        end
        @inbounds for i in 1:sz
            lo = sub_offsets[i]
            hi = sub_offsets[i + 1] - 1
            for a in (lo + 1):hi
                ta = sub_targets[a]
                ea = sub_ec[a]
                ma = sub_mults[a]
                b = a - 1
                while b >= lo && sub_targets[b] > ta
                    sub_targets[b + 1] = sub_targets[b]
                    sub_ec[b + 1] = sub_ec[b]
                    sub_mults[b + 1] = sub_mults[b]
                    b -= 1
                end
                sub_targets[b + 1] = ta
                sub_ec[b + 1] = ea
                sub_mults[b + 1] = ma
            end
        end
    else
        @inbounds for i in 1:sz
            sub_offsets[i] = length(sub_targets) + 1
            u = comp_vertices[first_v + i - 1]
            row_start = length(sub_targets) + 1
            for idx in offsets[u]:(offsets[u + 1] - 1)
                lv = local_index[targets[idx]]
                push!(sub_targets, lv)
                push!(sub_ec, ec[idx])
                push!(sub_mults, mults[idx])
                total_edges += mults[idx]
            end
            row_end = length(sub_targets)
            for a in (row_start + 1):row_end
                ta = sub_targets[a]
                ea = sub_ec[a]
                ma = sub_mults[a]
                b = a - 1
                while b >= row_start && sub_targets[b] > ta
                    sub_targets[b + 1] = sub_targets[b]
                    sub_ec[b + 1] = sub_ec[b]
                    sub_mults[b + 1] = sub_mults[b]
                    b -= 1
                end
                sub_targets[b + 1] = ta
                sub_ec[b + 1] = ea
                sub_mults[b + 1] = ma
            end
        end
        @inbounds sub_offsets[sz + 1] = length(sub_targets) + 1
    end
    return ColoredMultigraph{D}(
        sub_colors, sub_offsets, sub_targets, sub_ec, sub_mults, total_edges
    )
end

function _lift_recorded_component_generators!(
    gens::Vector{Vector{Int}},
    recorded::Vector{Int},
    n::Int,
    verts::Vector{Int},
    first_v::Int,
    sz::Int,
)::Nothing
    len = length(recorded)
    len == 0 && return nothing
    seen = Set{UInt64}()
    base_len = length(gens)
    @inbounds for offset in 0:sz:(len - 1)
        h = UInt64(0xcbf29ce484222325)
        is_id = true
        for r in 1:sz
            img = recorded[offset + r]
            img != r && (is_id = false)
            h = (h ⊻ UInt64(img)) * UInt64(0x100000001b3)
        end
        is_id && continue
        if h in seen
            dup = false
            for idx in (base_len + 1):length(gens)
                existing = gens[idx]
                same = true
                for r in 1:sz
                    if existing[verts[first_v + r - 1]] !=
                        verts[first_v + recorded[offset + r] - 1]
                        same = false
                        break
                    end
                end
                if same
                    dup = true
                    break
                end
            end
            dup && continue
        end
        push!(seen, h)
        p = collect(1:n)
        for r in 1:sz
            p[verts[first_v + r - 1]] = verts[first_v + recorded[offset + r] - 1]
        end
        push!(gens, p)
    end
    return nothing
end

function _automorphism_group_components_uniform(
    ws::CanonicalizationWorkspace,
    g::ColoredMultigraph{D},
    n::Int,
    count::Int;
    twin_free::Bool=false,
)::AutomorphismGroup where {D}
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
    kernel, buffer = ws.kernels[1], ws.buffers[1]
    general = kernel.recursive.packed.workspace
    offsets = g.offsets
    targets = g.targets
    mults = g.multiplicities

    gens = Vector{Vector{Int}}()
    seen_certs = Dict{UInt64,Vector{Int}}()
    verts = cs.vertices
    lidx = cs.local_index

    for c in 1:count
        first_v = @inbounds cs.vertex_offsets[c]
        sz = @inbounds cs.vertex_offsets[c + 1] - first_v
        is_unique_size = @inbounds size_counts[sz] == 1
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
                cs.colors,
            )
            if struct_order >= 0
                was_structural = true
            else
                general.recording = true
                general.find_canonical = !is_unique_size
                general.known_twin_free = twin_free
                empty!(general.recorded)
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
                        _canonicalize_directed_queue!(
                            buffer, general, _ensure_queue!(kernel), graph, cs.colors
                        )
                    else
                        queue = _ensure_queue!(kernel)
                        _directed_rows_from_component!(
                            queue.rows, queue.cursor, g, verts, first_v, sz, lidx
                        )
                        sparse = DirectedSparseGCGraph(sz, queue.rows)
                        _canonicalize_directed_queue!(
                            buffer,
                            general,
                            queue,
                            queue.rows,
                            sparse,
                            cs.colors;
                            compute_inverse=false,
                        )
                    end
                finally
                    general.recording = false
                    general.find_canonical = true
                    general.known_twin_free = false
                end
            end
            if !is_unique_size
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

        if sz >= 2
            need_gens = true
            if !is_unique_size
                h = UInt64(0xcbf29ce484222325)
                @inbounds for idx in cert_start:cert_end
                    h = (h ⊻ UInt64(certificates[idx])) * UInt64(0x100000001b3)
                end
                bucket = get(seen_certs, h, nothing)
                if bucket !== nothing
                    for c0 in bucket
                        if _certificate_equal_sized(cs, c0, c)
                            need_gens = false
                            break
                        end
                    end
                    need_gens && push!(bucket, c)
                else
                    seen_certs[h] = Int[c]
                end
            end
            if need_gens
                if was_structural
                    if struct_order != 1
                        @inbounds for r in 1:sz
                            lidx[verts[first_v + r - 1]] = r
                        end
                        sub_g = _extract_component_graph(g, verts, first_v, sz, lidx)
                        sub_gens = Vector{Vector{Int}}()
                        sub_order = _try_automorphism_group_structural!(
                            ws.structural, sub_gens, sub_g, sz
                        )
                        if sub_order >= 0
                            for p_sub in sub_gens
                                p = collect(1:n)
                                @inbounds for r in 1:sz
                                    p[verts[first_v + r - 1]] = verts[first_v + p_sub[r] - 1]
                                end
                                push!(gens, p)
                            end
                        end
                    end
                else
                    _lift_recorded_component_generators!(
                        gens, general.recorded, n, verts, first_v, sz
                    )
                end
            end
        end
    end

    resize!(cs.order, count)
    @inbounds for c in 1:count
        cs.order[c] = c
    end
    sort!(cs.order; alg=QuickSort, lt=(a, b) -> _certificate_less_sized(cs, a, b))
    ord = cs.order
    voff = cs.vertex_offsets
    canon = cs.canonical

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
            p = collect(1:n)
            for r in 0:(sz - 1)
                a = canon[off1 + r]
                b = canon[off2 + r]
                p[a] = b
                p[b] = a
            end
            push!(gens, p)
            if m >= 3
                pc = collect(1:n)
                for j in 0:(m - 1)
                    ca = ord[i1 + j]
                    cb = ord[i1 + (j + 1 == m ? 0 : j + 1)]
                    oa = voff[ca]
                    ob = voff[cb]
                    for r in 0:(sz - 1)
                        pc[canon[oa + r]] = canon[ob + r]
                    end
                end
                push!(gens, pc)
            end
        end
        i1 = i2 + 1
    end

    order = 1
    for factor in cs.factors
        order, overflowed = Base.mul_with_overflow(order, factor)
        overflowed && (order=0; break)
    end
    orbits = _orbits_from_generators(n, gens)
    return AutomorphismGroup(order, collect(cs.factors), orbits, gens)
end

function _automorphism_group_twin_quotient(
    ws::CanonicalizationWorkspace, ::ColoredMultigraph{D}, n::Int, q::Int
)::AutomorphismGroup where {D}
    tw = ws.twins
    if q == 1
        gens = Vector{Vector{Int}}()
        p_swap = collect(1:n)
        @inbounds p_swap[1], p_swap[2] = 2, 1
        push!(gens, p_swap)
        if n >= 3
            p_cyc = Vector{Int}(undef, n)
            @inbounds for v in 1:(n - 1)
                p_cyc[v] = v + 1
            end
            @inbounds p_cyc[n] = 1
            push!(gens, p_cyc)
        end
        factors = collect(2:n)
        order = 1
        for k in 2:n
            order, overflowed = Base.mul_with_overflow(order, k)
            overflowed && (order=0; break)
        end
        return AutomorphismGroup(order, factors, ones(Int, n), gens)
    end

    qgraph = _build_twin_quotient!(tw, Val(D), q)
    if q >= 65
        coff = copy(tw.class_offsets)
        cmem = copy(tw.class_members)
        csize = copy(tw.class_size)
        q2 = _detect_twins!(tw, qgraph, q)
        Gq = if q2 < q
            _automorphism_group_twin_quotient(ws, qgraph, q, q2)
        else
            _automorphism_group_uniform_no_twins(ws, qgraph, q; twin_free=true)
        end
    else
        coff = tw.class_offsets
        cmem = tw.class_members
        csize = tw.class_size
        Gq = _automorphism_group_uniform_no_twins(ws, qgraph, q; twin_free=false)
    end

    gens = Vector{Vector{Int}}()
    # Lift quotient generators block-wise to original vertices.
    for pq in Gq.generators
        p = Vector{Int}(undef, n)
        @inbounds for c in 1:q
            c2 = pq[c]
            o1 = coff[c]
            o2 = coff[c2]
            sz = csize[c]
            for r in 0:(sz - 1)
                p[cmem[o1 + r]] = cmem[o2 + r]
            end
        end
        push!(gens, p)
    end
    # Emit internal S_k generators for one representative class per Gq-orbit.
    q_orbits = Gq.orbits
    @inbounds for c in 1:q
        q_orbits[c] == c || continue
        sz = csize[c]
        sz >= 2 || continue
        o = coff[c]
        p_swap = collect(1:n)
        a = cmem[o]
        b = cmem[o + 1]
        p_swap[a] = b
        p_swap[b] = a
        push!(gens, p_swap)
        if sz >= 3
            p_cyc = collect(1:n)
            for r in 0:(sz - 2)
                p_cyc[cmem[o + r]] = cmem[o + r + 1]
            end
            p_cyc[cmem[o + sz - 1]] = cmem[o]
            push!(gens, p_cyc)
        end
    end

    # Compute exact orbits directly from Gq-orbits and class memberships in O(n).
    orbit_min = fill(typemax(Int), q)
    @inbounds for c in 1:q
        rc = q_orbits[c]
        o = coff[c]
        mv = orbit_min[rc]
        for idx in o:(coff[c + 1] - 1)
            v = cmem[idx]
            v < mv && (mv = v)
        end
        orbit_min[rc] = mv
    end
    orbits = Vector{Int}(undef, n)
    @inbounds for c in 1:q
        mv = orbit_min[q_orbits[c]]
        for idx in coff[c]:(coff[c + 1] - 1)
            orbits[cmem[idx]] = mv
        end
    end

    factors = Int[]
    order = Gq.order
    if iszero(order)
        for f in Gq.factors
            f > 1 && push!(factors, f)
        end
    elseif order > 1
        push!(factors, order)
    end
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
    return AutomorphismGroup(order, factors, orbits, gens)
end

function _automorphism_group_from_general(
    general::DirectedCanonicalizationWorkspace, n::Int, total::Int
)::AutomorphismGroup
    gens = _extract_recorded_generators(general.recorded, n, total)
    orbits = Int[_directed_orbit_root(general, v) for v in 1:n]
    factors = collect(view(general.order_factors, 1:(total + 1)))
    return AutomorphismGroup(_directed_reported_order(general), factors, orbits, gens)
end

function _automorphism_group_uniform_no_twins(
    ws::CanonicalizationWorkspace, g::ColoredMultigraph{D}, n::Int; twin_free::Bool=false
)::AutomorphismGroup where {D}
    if (!D && (g.num_edges == n - 1 || g.num_edges == n)) || (D && g.num_edges == n)
        gens = Vector{Vector{Int}}()
        order = _try_automorphism_group_structural!(ws.structural, gens, g, n)
        if order >= 0
            return AutomorphismGroup(
                order,
                collect(ws.structural.factors),
                _orbits_from_generators(n, gens),
                gens,
            )
        end
    end
    if n <= 128 ||
        (n <= 256 && (D || 2 * g.num_edges > 4 * n)) ||
        (n <= 512 && (D ? g.num_edges > 8 * n : 2 * g.num_edges > 12 * n))
        _reserve!(ws, n)
        kernel, buffer = ws.kernels[1], ws.buffers[1]
        general = kernel.recursive.packed.workspace
        if n <= 64
            p64 = _ensure_packed64!(kernel)
            status = _packed64_load_multigraph!(p64, g, n)
            if status == 1
                general.recording = true
                general.find_canonical = false
                general.known_twin_free = twin_free
                empty!(general.recorded)
                try
                    _canonicalize_directed_packed64!(buffer, general, p64, n, g.colors)
                finally
                    general.recording = false
                    general.find_canonical = true
                    general.known_twin_free = false
                end
                return _automorphism_group_from_general(general, n, n)
            elseif status == 0
                count = _weak_components_multigraph!(ws.components, g)
                return _automorphism_group_components_uniform(
                    ws, g, n, count; twin_free=twin_free
                )
            end
        elseif n <= 128
            p128 = _ensure_packed128!(kernel)
            status = _packed128_load_multigraph!(p128, g, n)
            if status == 1
                general.recording = true
                general.find_canonical = false
                general.known_twin_free = twin_free
                empty!(general.recorded)
                try
                    _canonicalize_directed_packed128!(buffer, general, p128, n, g.colors)
                finally
                    general.recording = false
                    general.find_canonical = true
                    general.known_twin_free = false
                end
                return _automorphism_group_from_general(general, n, n)
            elseif status == 0
                count = _weak_components_multigraph!(ws.components, g)
                return _automorphism_group_components_uniform(
                    ws, g, n, count; twin_free=twin_free
                )
            end
        elseif n <= 256
            p256 = _ensure_packed256!(kernel)
            status = _packed256_load_multigraph!(p256, g, n)
            if status == 1
                general.recording = true
                general.find_canonical = false
                general.known_twin_free = twin_free
                empty!(general.recorded)
                try
                    _canonicalize_directed_packed256!(buffer, general, p256, n, g.colors)
                finally
                    general.recording = false
                    general.find_canonical = true
                    general.known_twin_free = false
                end
                return _automorphism_group_from_general(general, n, n)
            elseif status == 0
                count = _weak_components_multigraph!(ws.components, g)
                return _automorphism_group_components_uniform(
                    ws, g, n, count; twin_free=twin_free
                )
            end
        else
            p512 = _ensure_packed512!(kernel)
            status = _packed512_load_multigraph!(p512, g, n)
            if status == 1
                general.recording = true
                general.find_canonical = false
                general.known_twin_free = twin_free
                empty!(general.recorded)
                try
                    _canonicalize_directed_packed512!(buffer, general, p512, n, g.colors)
                finally
                    general.recording = false
                    general.find_canonical = true
                    general.known_twin_free = false
                end
                return _automorphism_group_from_general(general, n, n)
            elseif status == 0
                count = _weak_components_multigraph!(ws.components, g)
                return _automorphism_group_components_uniform(
                    ws, g, n, count; twin_free=twin_free
                )
            end
        end
    end

    count = _weak_components_multigraph!(ws.components, g)
    if count > 1
        return _automorphism_group_components_uniform(ws, g, n, count; twin_free=twin_free)
    end
    _reserve!(ws, n)
    kernel, buffer = ws.kernels[1], ws.buffers[1]
    general = kernel.recursive.packed.workspace
    queue = _ensure_queue!(kernel)
    _directed_rows_from_multigraph!(queue.rows, queue.cursor, g)
    sparse = DirectedSparseGCGraph(n, queue.rows)
    general.recording = true
    general.find_canonical = false
    general.known_twin_free = twin_free
    empty!(general.recorded)
    try
        _canonicalize_directed_queue!(
            buffer, general, queue, queue.rows, sparse, g.colors; compute_inverse=false
        )
    finally
        general.recording = false
        general.find_canonical = true
        general.known_twin_free = false
    end
    return _automorphism_group_from_general(general, n, n)
end

"""
    automorphism_group(g)

Return the automorphism group of the graph `g` as an [`AutomorphismGroup`](@ref).

Automorphisms preserve vertex and edge colors. The group holds its exact order, the orbits of the
vertices and a generating set.

# Examples
```jldoctest
julia> G = automorphism_group(ColoredGraph(4, [1 => 2, 2 => 3, 3 => 4, 4 => 1]));

julia> group_order(G), orbits(G)
(8, [1, 1, 1, 1])
```
"""
function automorphism_group(g::ColoredMultigraph{D}) where {D}
    n = num_vertices(g)
    n == 0 && return AutomorphismGroup(1, Int[], Int[], Vector{Int}[])
    n == 1 && return AutomorphismGroup(1, Int[], [1], Vector{Int}[])
    ws = CanonicalizationWorkspace()
    if _uniform_edge_colors(g)
        if _all_unit_multiplicities(g.multiplicities)
            if (!D && (g.num_edges == n - 1 || g.num_edges == n)) || (D && g.num_edges == n)
                gens = Vector{Vector{Int}}()
                order = _try_automorphism_group_structural!(ws.structural, gens, g, n)
                if order >= 0
                    return AutomorphismGroup(
                        order,
                        collect(ws.structural.factors),
                        _orbits_from_generators(n, gens),
                        gens,
                    )
                end
            end
            if n >= 65
                q = _detect_twins!(ws.twins, g, n)
                n - q >= max(16, n >> 4) &&
                    return _automorphism_group_twin_quotient(ws, g, n, q)
                return _automorphism_group_uniform_no_twins(ws, g, n; twin_free=(q == n))
            end
        end
        return _automorphism_group_uniform_no_twins(ws, g, n; twin_free=false)
    end
    n_orig = _load_entries!(ws, g)
    total = length(ws.colors)
    _reserve!(ws, total)
    kernel, buffer = ws.kernels[1], ws.buffers[1]
    general = kernel.recursive.packed.workspace
    general.recording = true
    general.find_canonical = false
    empty!(general.recorded)
    try
        if total <= 64
            dense = ws.dense
            length(dense) < total * total && resize!(dense, min(ws.capacity, 64)^2)
            fill!(view(dense, 1:(total * total)), 0)
            for index in eachindex(ws.sources)
                dense[_directed_slot(ws.sources[index], ws.targets[index], total)] += 1
            end
            graph = DirectedGCGraph(total, dense)
            _canonicalize_directed_queue!(
                buffer, general, _ensure_queue!(kernel), graph, ws.colors
            )
        else
            queue = _ensure_queue!(kernel)
            _directed_rows_from_edgelist!(
                queue.rows,
                queue.cursor,
                ws.edge_starts,
                ws.edge_by_target,
                ws.edge_order,
                ws.sources,
                ws.targets,
                total,
            )
            sparse = DirectedSparseGCGraph(total, queue.rows)
            _canonicalize_directed_queue!(
                buffer, general, queue, queue.rows, sparse, ws.colors; compute_inverse=false
            )
        end
    finally
        general.recording = false
        general.find_canonical = true
    end
    return _automorphism_group_from_general(general, n_orig, total)
end

function group_order(G::AutomorphismGroup)::BigInt
    return iszero(G.order) ? prod(BigInt, G.factors) : BigInt(G.order)
end
function group_order(::Type{Int}, G::AutomorphismGroup)::Int
    iszero(G.order) &&
        throw(OverflowError("the automorphism group order does not fit in an Int"))
    return G.order
end
has_trivial_automorphisms(G::AutomorphismGroup)::Bool = isone(G.order)

"""
    orbits(G)

Return, for each vertex, the smallest vertex of its orbit under the automorphism group `G`.
"""
orbits(G::AutomorphismGroup) = G.orbits

"""
    generators(G)

Return permutations that generate the automorphism group `G`.

Each permutation lists images: `p[v]` is the image of vertex `v`. The identity group has no
generators.
"""
generators(G::AutomorphismGroup) = G.generators

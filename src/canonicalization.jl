# --- Canonicalization of colored multigraphs ---

"""
    CanonicalizationWorkspace()

Reusable search storage for [`canonicalize!`](@ref). It is cheap to create: the kernels are built
on first use and grow with the largest graph seen. One workspace serves directed and undirected
graphs, with or without edge colors and multi-edges. A workspace, and every `Canonicalization` it
returns, belongs to one task.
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
        resize!(ws.dense, min(capacity, 64)^2)
        ws.capacity = capacity
    end
    return nothing
end

"""
    Canonicalization

Result of [`canonicalize`](@ref): a canonical labeling and the automorphism group order. Read it
with [`canonical_permutation`](@ref), [`canonical_rank`](@ref), [`group_order`](@ref) and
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

`p[i]` is the original vertex at canonical position `i`, so `relabel(g, p)` is the canonical
form. Canonical positions are grouped by increasing vertex color.
"""
canonical_permutation(c::Canonicalization) = c.permutation

"""
    canonical_rank(c, v)

The canonical position of original vertex `v`; the inverse of [`canonical_permutation`](@ref).
"""
canonical_rank(c::Canonicalization, v::Integer)::Int = c.rank[v]

"""
    group_order(c)
    group_order(Int, c)

Order of the automorphism group of the canonicalized graph, as a `BigInt`, or as an `Int`
(`OverflowError` if it does not fit). The order is exact for every graph.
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
    has_trivial_automorphisms(c)

Whether the identity is the only automorphism of the canonicalized graph.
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

function _run_kernel!(ws::CanonicalizationWorkspace, n::Int)
    total = length(ws.colors)
    if total == 0
        empty = view(ws.colors, 1:0)
        return Canonicalization(empty, empty, 1, empty)
    end
    _reserve!(ws, total)
    kernel, buffer = ws.kernels[1], ws.buffers[1]
    general = kernel.recursive.packed.workspace
    # The fast kernels keep the group order in one `Int`. Their intermediate counts are orders
    # of subgroups of the automorphism group, or partial sums of its positive leaf counts, so
    # they overflow exactly when the group order exceeds `typemax(Int)`: an isomorphism
    # invariant. Such graphs take the general route, which keeps the order as factors.
    if total <= 64
        dense = ws.dense
        fill!(view(dense, 1:(total * total)), 0)
        @inbounds for index in eachindex(ws.sources)
            dense[_directed_slot(ws.sources[index], ws.targets[index], total)] += 1
        end
        graph = DirectedGCGraph(total, dense)
        try
            canonicalize_directed_simple!(buffer, kernel, graph, ws.colors)
        catch error
            error isa OverflowError || rethrow()
            _canonicalize_directed_queue!(buffer, general, kernel.queue, graph, ws.colors)
        end
    else
        graph = DirectedSparseGCGraph(Pair{Int,Int}.(ws.sources, ws.targets), total)
        canonicalize_directed_simple!(buffer, kernel, graph, ws.colors)
    end
    return Canonicalization(
        view(buffer.canonical_to_old, 1:n),
        view(buffer.old_to_canonical, 1:n),
        buffer.automorphism_order,
        view(general.order_factors, 1:(total + 1)),
    )
end

# --- Verbs ---

"""
    canonicalize!(ws, g)

Canonicalize `g` (a [`ColoredMultigraph`](@ref) or a [`GraphBuilder`](@ref)) with the workspace
`ws`. The result views `ws` and is valid until the next call on it. The builder is not mutated.
"""
function canonicalize!(ws::CanonicalizationWorkspace, g::ColoredMultigraph)
    return _run_kernel!(ws, _load_entries!(ws, g))
end

function canonicalize!(ws::CanonicalizationWorkspace, b::GraphBuilder{G}) where {G}
    isempty(b.edge_colors) ||
        all(==(first(b.edge_colors)), b.edge_colors) ||
        return canonicalize!(ws, G(b))
    return _run_kernel!(ws, _load_builder!(ws, b))
end

"""
    canonicalize(g)

Canonical labeling and automorphism group order of `g`, as a [`Canonicalization`](@ref). The
kernel is chosen from isomorphism invariants of `g`, so the result is canonical.
"""
function canonicalize(g::Union{ColoredMultigraph,GraphBuilder})
    return copy(canonicalize!(CanonicalizationWorkspace(), g))
end

"""
    canonical_form(g)
    canonical_form(g, c)

The canonical image of `g`, a `ColoredGraph` or `ColoredDiGraph`. With a `Canonicalization` `c`
of `g`, the image is built without a second search.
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

Whether `g` and `h` are isomorphic, preserving vertex and edge colors.
"""
function is_isomorphic(g::ColoredMultigraph{D}, h::ColoredMultigraph{D})::Bool where {D}
    num_vertices(g) == num_vertices(h) && num_edges(g) == num_edges(h) || return false
    sort(g.colors) == sort(h.colors) || return false
    return canonical_form(g) == canonical_form(h)
end

"""
    isomorphism(g, h)

A permutation `p` with `relabel(g, p) == h`, or `nothing` if `g` and `h` are not isomorphic.
"""
function isomorphism(g::ColoredMultigraph{D}, h::ColoredMultigraph{D}) where {D}
    num_vertices(g) == num_vertices(h) || return nothing
    cg, ch = canonicalize(g), canonicalize(h)
    canonical_form(g, cg) == canonical_form(h, ch) || return nothing
    return canonical_permutation(cg)[invperm(canonical_permutation(ch))]
end

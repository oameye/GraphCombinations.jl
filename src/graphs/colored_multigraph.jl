# --- Colored multigraph values and their builder ---

"""
    ColoredMultigraph{Directed}(colors, edges)
    ColoredMultigraph{Directed}(n, edges)
    ColoredMultigraph{Directed}(A[, colors])
    ColoredMultigraph{Directed}(b::GraphBuilder)

Immutable multigraph with integer vertex colors and integer edge colors.

Use the aliases [`ColoredGraph`](@ref) (`Directed = false`) and [`ColoredDiGraph`](@ref)
(`Directed = true`). `edges` holds `u => v`, `(u, v)` or `(u, v, edge_color)`; the edge color
defaults to 1, and a repeated `(u, v, edge_color)` adds to its multiplicity. With `n`, every vertex
has color 1. A matrix entry `A[u, v]` is the multiplicity of `u -> v` with edge color 1; for an
undirected graph `A` must be symmetric and `A[v, v]` counts the loops at `v`. A
[`GraphBuilder`](@ref) gives a snapshot of its contents. Invalid input raises `ArgumentError`.

In an undirected graph `(u, v, c)` and `(v, u, c)` are the same edge, and a loop adds 2 to the
degree of its vertex and 1 to [`num_edges`](@ref). `==` and `hash` compare the vertex colors and
the edge multiset: labeled equality, not isomorphism. `isless` orders graphs by vertex count, then
vertex colors, then the sorted [`edge_entries`](@ref).

`ColoredGraph(p, edges)` for a [`DegreeSequence`](@ref) or [`DegreeHistogram`](@ref) `p`, and
`ColoredDiGraph(p, port_edges)` for a [`PortMatching`](@ref) `p`, build the graph of one labeled
matching of `p` and check it against `p`. With Graphs.jl loaded, `ColoredGraph(g[, colors])`
converts an undirected `Graphs.AbstractGraph` (a directed one raises `ArgumentError`),
`ColoredDiGraph(g[, colors])` converts any graph, an undirected edge giving both directions, and
`Graphs.SimpleGraph` and `Graphs.SimpleDiGraph` convert back a graph without multi-edges whose
edges all have color 1.

# Examples

```jldoctest
julia> g = ColoredGraph([1, 1, 2], [1 => 3, 2 => 3, (3, 3, 2)]);

julia> num_edges(g), multiplicity(g, 3, 3)
(3, 1)
```

See also [`ColoredGraph`](@ref), [`ColoredDiGraph`](@ref), [`GraphBuilder`](@ref),
[`relabel`](@ref).
"""
struct ColoredMultigraph{Directed}
    colors::Vector{Int}
    # Distinct edges sorted by (source, target, edge color); undirected edges have source <= target.
    offsets::Vector{Int}
    targets::Vector{Int}
    edge_colors::Vector{Int}
    multiplicities::Vector{Int}
    num_edges::Int
end

"""
    ColoredGraph

Undirected [`ColoredMultigraph`](@ref), the alias of `ColoredMultigraph{false}`.

See also [`ColoredDiGraph`](@ref).
"""
const ColoredGraph = ColoredMultigraph{false}

"""
    ColoredDiGraph

Directed [`ColoredMultigraph`](@ref), the alias of `ColoredMultigraph{true}`.

See also [`ColoredGraph`](@ref).
"""
const ColoredDiGraph = ColoredMultigraph{true}

@inline is_directed_graph(::ColoredMultigraph{D}) where {D} = D

edge_triple(edge::Pair{<:Integer,<:Integer}) = (Int(first(edge)), Int(last(edge)), 1)
edge_triple(edge::Tuple{Integer,Integer}) = (Int(edge[1]), Int(edge[2]), 1)
function edge_triple(edge::Tuple{Integer,Integer,Integer})
    return (Int(edge[1]), Int(edge[2]), Int(edge[3]))
end
function edge_triple(edge)
    return throw(
        ArgumentError("An edge is u => v, (u, v) or (u, v, edge_color); got $(repr(edge)).")
    )
end

function colored_multigraph(
    ::Val{D},
    colors::Vector{Int},
    sources::Vector{Int},
    targets::Vector{Int},
    edge_colors::Vector{Int},
    counts::Vector{Int},
) where {D}
    n = length(colors)
    m = length(sources)
    for index in 1:m
        u, v = sources[index], targets[index]
        1 <= u <= n || throw(ArgumentError("Vertex $u is outside 1:$n."))
        1 <= v <= n || throw(ArgumentError("Vertex $v is outside 1:$n."))
        counts[index] >= 0 ||
            throw(ArgumentError("Edge multiplicities must be non-negative."))
        if !D && u > v
            sources[index], targets[index] = v, u
        end
    end
    order = sortperm(collect(zip(sources, targets, edge_colors)))
    offsets = zeros(Int, n + 1)
    out_targets = Int[]
    out_colors = Int[]
    out_counts = Int[]
    last_key = (0, 0, 0)
    num_edges = 0
    for index in order
        counts[index] == 0 && continue
        key = (sources[index], targets[index], edge_colors[index])
        if key == last_key
            out_counts[end] += counts[index]
        else
            push!(out_targets, key[2])
            push!(out_colors, key[3])
            push!(out_counts, counts[index])
            offsets[key[1] + 1] += 1
            last_key = key
        end
        num_edges += counts[index]
    end
    offsets[1] = 1
    for vertex in 1:n
        offsets[vertex + 1] += offsets[vertex]
    end
    return ColoredMultigraph{D}(
        colors, offsets, out_targets, out_colors, out_counts, num_edges
    )
end

function ColoredMultigraph{D}(
    colors::AbstractVector{<:Integer}, edges::AbstractVector
) where {D}
    triples = [edge_triple(edge) for edge in edges]
    return colored_multigraph(
        Val(D),
        Int[c for c in colors],
        Int[t[1] for t in triples],
        Int[t[2] for t in triples],
        Int[t[3] for t in triples],
        ones(Int, length(triples)),
    )
end

function ColoredMultigraph{D}(n::Integer, edges::AbstractVector) where {D}
    n >= 0 || throw(ArgumentError("The vertex count must be non-negative; got $n."))
    return ColoredMultigraph{D}(ones(Int, n), edges)
end

function ColoredMultigraph{D}(
    A::AbstractMatrix{<:Integer}, colors::AbstractVector{<:Integer}=ones(Int, size(A, 1))
) where {D}
    n = size(A, 1)
    size(A, 2) == n || throw(ArgumentError("The adjacency matrix must be square."))
    length(colors) == n || throw(ArgumentError("There must be one color per vertex."))
    D ||
        A == transpose(A) ||
        throw(
            ArgumentError("The adjacency matrix of an undirected graph must be symmetric.")
        )
    sources, targets, counts = Int[], Int[], Int[]
    for u in 1:n, v in (D ? 1 : u):n
        iszero(A[u, v]) && continue
        push!(sources, u)
        push!(targets, v)
        push!(counts, Int(A[u, v]))
    end
    return colored_multigraph(
        Val(D), Int[c for c in colors], sources, targets, ones(Int, length(sources)), counts
    )
end

# --- Accessors ---

"""
    num_vertices(g)

Return the number of vertices of `g`, a [`ColoredMultigraph`](@ref), [`GraphBuilder`](@ref),
or [`DynamicCanonicalState`](@ref).
"""
num_vertices(g::ColoredMultigraph)::Int = length(g.colors)

"""
    num_edges(g)

Return the number of edges of `g`, counted with multiplicity.

Accepts a [`ColoredMultigraph`](@ref), [`GraphBuilder`](@ref), or
[`DynamicCanonicalState`](@ref). A loop counts once.
"""
num_edges(g::ColoredMultigraph)::Int = g.num_edges

"""
    vertex_colors(g)

Return the vertex colors of `g`, a [`ColoredMultigraph`](@ref), [`GraphBuilder`](@ref), or
[`DynamicCanonicalState`](@ref).

For a [`ColoredMultigraph`](@ref) or [`GraphBuilder`](@ref), the returned vector aliases
internal storage and must not be mutated. For a [`DynamicCanonicalState`](@ref), it returns a
detached copy.
"""
vertex_colors(g::ColoredMultigraph)::Vector{Int} = g.colors

"""
    vertex_color(g, v)

Return the color of vertex `v` of `g`, a [`ColoredMultigraph`](@ref), [`GraphBuilder`](@ref),
or [`DynamicCanonicalState`](@ref).
"""
vertex_color(g::ColoredMultigraph, v::Integer)::Int = g.colors[v]

const EdgeEntry = @NamedTuple{src::Int, dst::Int, color::Int, multiplicity::Int}

"""
    edge_entries(g)

Return each distinct edge of the graph `g` once, as `(; src, dst, color, multiplicity)`.

The entries are sorted by `(src, dst, color)`. In a [`ColoredGraph`](@ref), `src <= dst`.

# Examples
```jldoctest
julia> edge_entries(ColoredGraph(2, [2 => 1, 1 => 2]))
1-element Vector{@NamedTuple{src::Int64, dst::Int64, color::Int64, multiplicity::Int64}}:
 (src = 1, dst = 2, color = 1, multiplicity = 2)
```

See also [`expanded_edges`](@ref).
"""
function edge_entries(g::ColoredMultigraph)::Vector{EdgeEntry}
    entries = Vector{EdgeEntry}(undef, length(g.targets))
    for src in 1:num_vertices(g), index in g.offsets[src]:(g.offsets[src + 1] - 1)
        entries[index] = (;
            src,
            dst=g.targets[index],
            color=g.edge_colors[index],
            multiplicity=g.multiplicities[index],
        )
    end
    return entries
end

"""
    expanded_edges(g)

Return the edges of the graph `g` as `(src, dst, edge_color)` tuples, each repeated by its
multiplicity.

The order is that of [`edge_entries`](@ref).
"""
function expanded_edges(g::ColoredMultigraph)::Vector{NTuple{3,Int}}
    edges = Vector{NTuple{3,Int}}(undef, num_edges(g))
    pos = 0
    offsets = g.offsets
    targets = g.targets
    ecolors = g.edge_colors
    mults = g.multiplicities
    @inbounds for src in 1:num_vertices(g)
        for idx in offsets[src]:(offsets[src + 1] - 1)
            t = (src, targets[idx], ecolors[idx])
            for _ in 1:mults[idx]
                pos += 1
                edges[pos] = t
            end
        end
    end
    return edges
end

@inline function find_edge_entry_index(
    g::ColoredMultigraph, src::Int, dst::Int, ec::Int
)::Int
    lo = @inbounds g.offsets[src]
    hi = @inbounds g.offsets[src + 1] - 1
    targets = g.targets
    ecs = g.edge_colors
    @inbounds while lo <= hi
        mid = (lo + hi) >>> 1
        t = targets[mid]
        if t < dst
            lo = mid + 1
        elseif t > dst
            hi = mid - 1
        else
            c = ecs[mid]
            if c == ec
                return mid
            elseif c < ec
                lo = mid + 1
            else
                hi = mid - 1
            end
        end
    end
    return 0
end

"""
    multiplicity(g, u, v[, edge_color])

Return the number of edges from `u` to `v` in the graph `g`, of one edge color or of all.

In a [`ColoredGraph`](@ref) the order of `u` and `v` does not matter.
"""
function multiplicity(g::ColoredMultigraph, u::Integer, v::Integer)::Int
    n = num_vertices(g)
    src, dst = is_directed_graph(g) || u <= v ? (Int(u), Int(v)) : (Int(v), Int(u))
    1 <= src <= n || throw(BoundsError(1:n, src))
    1 <= dst <= n || throw(BoundsError(1:n, dst))
    lo = @inbounds g.offsets[src]
    hi = @inbounds g.offsets[src + 1] - 1
    lo > hi && return 0
    targets = g.targets
    l = lo
    r = hi + 1
    @inbounds while l < r
        mid = (l + r) >>> 1
        if targets[mid] < dst
            l = mid + 1
        else
            r = mid
        end
    end
    total = 0
    mults = g.multiplicities
    @inbounds while l <= hi && targets[l] == dst
        total += mults[l]
        l += 1
    end
    return total
end

function multiplicity(
    g::ColoredMultigraph, u::Integer, v::Integer, edge_color::Integer
)::Int
    n = num_vertices(g)
    src, dst = is_directed_graph(g) || u <= v ? (Int(u), Int(v)) : (Int(v), Int(u))
    1 <= src <= n || throw(BoundsError(1:n, src))
    1 <= dst <= n || throw(BoundsError(1:n, dst))
    idx = find_edge_entry_index(g, src, dst, Int(edge_color))
    return iszero(idx) ? 0 : @inbounds(g.multiplicities[idx])
end

"""
    relabel(g, p)

Return the graph `g` with old vertex `p[i]` at position `i`.

This is `g[p]` in Graphs.jl: colors and edges move with their vertices. `p` is a permutation of the
vertices; a wrong length raises `ArgumentError`.

# Examples

```jldoctest
julia> g = ColoredGraph([1, 2], [1 => 2]);

julia> vertex_colors(relabel(g, [2, 1]))
2-element Vector{Int64}:
 2
 1
```

See also [`ColoredMultigraph`](@ref), [`canonical_form`](@ref), [`isomorphism`](@ref).
"""
function relabel(g::ColoredMultigraph{D}, p::AbstractVector{<:Integer}) where {D}
    n = num_vertices(g)
    length(p) == n || throw(ArgumentError("The permutation must have length $n."))
    rank = invperm(p)
    new_colors = Vector{Int}(undef, n)
    gcolors = g.colors
    @inbounds for i in 1:n
        new_colors[i] = gcolors[p[i]]
    end
    m = length(g.targets)
    offsets = zeros(Int, n + 1)
    out_targets = Vector{Int}(undef, m)
    out_colors = Vector{Int}(undef, m)
    out_counts = Vector{Int}(undef, m)
    if iszero(m)
        fill!(offsets, 1)
        return ColoredMultigraph{D}(
            new_colors, offsets, out_targets, out_colors, out_counts, 0
        )
    end
    goff = g.offsets
    gtgt = g.targets
    gec = g.edge_colors
    gmult = g.multiplicities
    if D
        @inbounds for u in 1:n
            offsets[rank[u] + 1] = goff[u + 1] - goff[u]
        end
        @inbounds offsets[1] = 1
        @inbounds for v in 1:n
            offsets[v + 1] += offsets[v]
        end
        @inbounds for u in 1:n
            lo_g = goff[u]
            hi_g = goff[u + 1] - 1
            lo_g > hi_g && continue
            dest = offsets[rank[u]]
            for idx in lo_g:hi_g
                out_targets[dest] = rank[gtgt[idx]]
                out_colors[dest] = gec[idx]
                out_counts[dest] = gmult[idx]
                dest += 1
            end
            lo_out = offsets[rank[u]]
            hi_out = dest - 1
            if hi_out > lo_out
                heapsort_range!(
                    TripleSlice(out_targets, out_colors, out_counts),
                    lo_out,
                    hi_out,
                    pair_key_less,
                )
            end
        end
    else
        @inbounds for u in 1:n
            ru = rank[u]
            for idx in goff[u]:(goff[u + 1] - 1)
                rv = rank[gtgt[idx]]
                a = ru <= rv ? ru : rv
                offsets[a + 1] += 1
            end
        end
        cursor = Vector{Int}(undef, n)
        @inbounds offsets[1] = 1
        @inbounds for v in 1:n
            cursor[v] = offsets[v]
            offsets[v + 1] += offsets[v]
        end
        @inbounds for u in 1:n
            ru = rank[u]
            for idx in goff[u]:(goff[u + 1] - 1)
                rv = rank[gtgt[idx]]
                a, b = ru <= rv ? (ru, rv) : (rv, ru)
                pos = cursor[a]
                out_targets[pos] = b
                out_colors[pos] = gec[idx]
                out_counts[pos] = gmult[idx]
                cursor[a] = pos + 1
            end
        end
        @inbounds for u in 1:n
            lo = offsets[u]
            hi = offsets[u + 1] - 1
            if hi > lo
                heapsort_range!(
                    TripleSlice(out_targets, out_colors, out_counts), lo, hi, pair_key_less
                )
            end
        end
    end
    return ColoredMultigraph{D}(
        new_colors, offsets, out_targets, out_colors, out_counts, g.num_edges
    )
end

# --- Value semantics ---

function Base.:(==)(a::ColoredMultigraph{D}, b::ColoredMultigraph{D}) where {D}
    return a.colors == b.colors &&
           a.offsets == b.offsets &&
           a.targets == b.targets &&
           a.edge_colors == b.edge_colors &&
           a.multiplicities == b.multiplicities
end
Base.isequal(a::ColoredMultigraph{D}, b::ColoredMultigraph{D}) where {D} = a == b

function Base.hash(g::ColoredMultigraph{D}, h::UInt) where {D}
    h = hash(ColoredMultigraph{D}, h)
    h = hash(g.colors, h)
    h = hash(g.offsets, h)
    h = hash(g.targets, h)
    h = hash(g.edge_colors, h)
    return hash(g.multiplicities, h)
end

function Base.isless(a::ColoredMultigraph{D}, b::ColoredMultigraph{D}) where {D}
    na, nb = num_vertices(a), num_vertices(b)
    na == nb || return na < nb
    a.colors == b.colors || return isless(a.colors, b.colors)
    a_off, b_off = a.offsets, b.offsets
    a_tgt, b_tgt = a.targets, b.targets
    a_ec, b_ec = a.edge_colors, b.edge_colors
    a_m, b_m = a.multiplicities, b.multiplicities
    ma, mb = length(a_tgt), length(b_tgt)
    @inbounds for u in 1:na
        lo_a = a_off[u]
        hi_a = a_off[u + 1] - 1
        lo_b = b_off[u]
        hi_b = b_off[u + 1] - 1
        len_a = hi_a - lo_a + 1
        len_b = hi_b - lo_b + 1
        shared = min(len_a, len_b)
        for k in 0:(shared - 1)
            ia = lo_a + k
            ib = lo_b + k
            ta, tb = a_tgt[ia], b_tgt[ib]
            ta == tb || return ta < tb
            ca, cb = a_ec[ia], b_ec[ib]
            ca == cb || return ca < cb
            xa, xb = a_m[ia], b_m[ib]
            xa == xb || return xa < xb
        end
        if len_a != len_b
            return len_a > len_b ? (hi_b < mb) : (hi_a == ma)
        end
    end
    return false
end

format_count(n::Int, word::String) = string(n, " ", word, isone(n) ? "" : "s")

function Base.show(io::IO, g::ColoredMultigraph{D}) where {D}
    print(
        io,
        D ? "ColoredDiGraph" : "ColoredGraph",
        "(",
        num_vertices(g),
        isone(num_vertices(g)) ? " vertex, " : " vertices, ",
        format_count(num_edges(g), "edge"),
        ", ",
        format_count(length(unique(g.colors)), "color"),
        ")",
    )
    return nothing
end

function Base.show(io::IO, ::MIME"text/plain", g::ColoredMultigraph{D}) where {D}
    show(io, g)
    arrow = D ? " -> " : " -- "
    print(io, "\n  vertex colors: [", join(g.colors, ", "), "]")
    for e in edge_entries(g)
        print(io, "\n  ", e.src, arrow, e.dst)
        e.color == 1 || print(io, " (edge color ", e.color, ")")
        e.multiplicity == 1 || print(io, " ×", e.multiplicity)
    end
    return nothing
end

# --- Builder ---

"""
    GraphBuilder{G}()

Create an empty mutable graph input, where `G` is [`ColoredGraph`](@ref) or
[`ColoredDiGraph`](@ref).

A builder serves hot loops: its storage grows and is kept across `empty!`, and
[`canonicalize!`](@ref) reads it without building a graph. Add vertices with
[`push_vertex!`](@ref) and edges with `push!(b, edge)`, where `edge` is `u => v`, `(u, v)` or
`(u, v, edge_color)`; an edge that names a vertex not yet pushed raises `ArgumentError`. Change a
color with [`set_vertex_color!`](@ref). `G(b)` takes a snapshot as an immutable graph.

# Examples
```jldoctest
julia> b = GraphBuilder{ColoredGraph}();

julia> push_vertex!(b), push_vertex!(b, 2)
(1, 2)

julia> push!(b, 1 => 2);

julia> ColoredGraph(b) == ColoredGraph([1, 2], [1 => 2])
true
```
"""
struct GraphBuilder{G<:ColoredMultigraph}
    colors::Vector{Int}
    sources::Vector{Int}
    targets::Vector{Int}
    edge_colors::Vector{Int}
end

GraphBuilder{G}() where {G<:ColoredMultigraph} = GraphBuilder{G}(Int[], Int[], Int[], Int[])

num_vertices(b::GraphBuilder)::Int = length(b.colors)
num_edges(b::GraphBuilder)::Int = length(b.sources)
vertex_colors(b::GraphBuilder)::Vector{Int} = b.colors
vertex_color(b::GraphBuilder, v::Integer)::Int = b.colors[v]

function Base.empty!(b::GraphBuilder)
    empty!(b.colors)
    empty!(b.sources)
    empty!(b.targets)
    empty!(b.edge_colors)
    return b
end

"""
    push_vertex!(b, color = 1)

Add a vertex of color `color` to the builder `b` and return its index.
"""
function push_vertex!(b::GraphBuilder, color::Integer=1)::Int
    push!(b.colors, color)
    return length(b.colors)
end

"""
    set_vertex_color!(b::GraphBuilder, v, color)
    set_vertex_color!(st::DynamicCanonicalState, v, color)

Set the color of vertex `v` in a [`GraphBuilder`](@ref) or [`DynamicCanonicalState`](@ref).

On a [`DynamicCanonicalState`](@ref), changing a color records an edit and invalidates cached
canonicalization and automorphism data.

See also [`vertex_color`](@ref), [`vertex_colors`](@ref).
"""
function set_vertex_color!(b::GraphBuilder, v::Integer, color::Integer)
    b.colors[v] = color
    return b
end

function Base.push!(b::GraphBuilder, edge::Union{Pair,Tuple})
    u, v, c = edge_triple(edge)
    n = length(b.colors)
    1 <= u <= n || throw(ArgumentError("Vertex $u has not been pushed (1:$n)."))
    1 <= v <= n || throw(ArgumentError("Vertex $v has not been pushed (1:$n)."))
    push!(b.sources, u)
    push!(b.targets, v)
    push!(b.edge_colors, c)
    return b
end

function ColoredMultigraph{D}(b::GraphBuilder{ColoredMultigraph{D}}) where {D}
    return colored_multigraph(
        Val(D),
        copy(b.colors),
        copy(b.sources),
        copy(b.targets),
        copy(b.edge_colors),
        ones(Int, length(b.sources)),
    )
end

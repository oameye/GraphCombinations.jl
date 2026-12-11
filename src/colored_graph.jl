# --- Colored multigraph values and their builder ---

"""
    ColoredMultigraph{Directed}

Immutable multigraph with integer vertex colors and integer edge colors. Use the aliases
[`ColoredGraph`](@ref) and [`ColoredDiGraph`](@ref).

    ColoredMultigraph{D}(colors::AbstractVector{<:Integer}, edges)
    ColoredMultigraph{D}(n::Integer, edges)
    ColoredMultigraph{D}(A::AbstractMatrix{<:Integer}[, colors])
    ColoredMultigraph{D}(b::GraphBuilder)

`edges` holds `u => v`, `(u, v)` or `(u, v, edge_color)`; the edge color defaults to 1. A repeated
`(u, v, edge_color)` is a multiplicity. With `n`, every vertex has color 1. A matrix entry `A[u, v]`
is the multiplicity of `u -> v` (edge color 1); for an undirected graph `A` must be symmetric and
`A[v, v]` is the number of loops at `v`.

In an undirected graph `(u, v, c)` and `(v, u, c)` are the same edge, and a loop adds 2 to the
degree of its vertex and 1 to `num_edges`. `==` and `hash` compare the vertex colors and the edge
multiset (labeled equality, not isomorphism). `isless` orders graphs by vertex count, then vertex
colors, then the sorted [`edge_entries`](@ref).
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

Undirected [`ColoredMultigraph`](@ref).
"""
const ColoredGraph = ColoredMultigraph{false}

"""
    ColoredDiGraph

Directed [`ColoredMultigraph`](@ref).
"""
const ColoredDiGraph = ColoredMultigraph{true}

@inline _is_directed(::ColoredMultigraph{D}) where {D} = D

_edge_triple(edge::Pair{<:Integer,<:Integer}) = (Int(first(edge)), Int(last(edge)), 1)
_edge_triple(edge::Tuple{Integer,Integer}) = (Int(edge[1]), Int(edge[2]), 1)
function _edge_triple(edge::Tuple{Integer,Integer,Integer})
    return (Int(edge[1]), Int(edge[2]), Int(edge[3]))
end
function _edge_triple(edge)
    return throw(
        ArgumentError("An edge is u => v, (u, v) or (u, v, edge_color); got $(repr(edge)).")
    )
end

function _colored_multigraph(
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
    triples = [_edge_triple(edge) for edge in edges]
    return _colored_multigraph(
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
    return _colored_multigraph(
        Val(D), Int[c for c in colors], sources, targets, ones(Int, length(sources)), counts
    )
end

# --- Accessors ---

"""
    num_vertices(g)

Number of vertices.
"""
num_vertices(g::ColoredMultigraph)::Int = length(g.colors)

"""
    num_edges(g)

Number of edges, counted with multiplicity.
"""
num_edges(g::ColoredMultigraph)::Int = g.num_edges

"""
    vertex_colors(g)

The vertex colors. The vector aliases the graph's storage and must not be mutated.
"""
vertex_colors(g::ColoredMultigraph)::Vector{Int} = g.colors

"""
    vertex_color(g, v)

The color of vertex `v`.
"""
vertex_color(g::ColoredMultigraph, v::Integer)::Int = g.colors[v]

const EdgeEntry = @NamedTuple{src::Int, dst::Int, color::Int, multiplicity::Int}

"""
    edge_entries(g)

Each distinct edge once, as `(; src, dst, color, multiplicity)`, sorted by `(src, dst, color)`. In
a `ColoredGraph`, `src <= dst`.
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

`(src, dst, edge_color)` tuples, each repeated by its multiplicity.
"""
function expanded_edges(g::ColoredMultigraph)::Vector{NTuple{3,Int}}
    edges = NTuple{3,Int}[]
    sizehint!(edges, num_edges(g))
    for entry in edge_entries(g), _ in 1:entry.multiplicity
        push!(edges, (entry.src, entry.dst, entry.color))
    end
    return edges
end

"""
    multiplicity(g, u, v[, edge_color])

Number of edges from `u` to `v`, of one edge color or of all.
"""
function multiplicity(g::ColoredMultigraph, u::Integer, v::Integer)::Int
    src, dst = _is_directed(g) || u <= v ? (Int(u), Int(v)) : (Int(v), Int(u))
    total = 0
    for index in g.offsets[src]:(g.offsets[src + 1] - 1)
        g.targets[index] == dst && (total += g.multiplicities[index])
    end
    return total
end

function multiplicity(
    g::ColoredMultigraph, u::Integer, v::Integer, edge_color::Integer
)::Int
    src, dst = _is_directed(g) || u <= v ? (Int(u), Int(v)) : (Int(v), Int(u))
    for index in g.offsets[src]:(g.offsets[src + 1] - 1)
        g.targets[index] == dst &&
            g.edge_colors[index] == edge_color &&
            return g.multiplicities[index]
    end
    return 0
end

"""
    relabel(g, p)

The graph with old vertex `p[i]` at position `i`, as `g[p]` in Graphs.jl.
"""
function relabel(g::ColoredMultigraph{D}, p::AbstractVector{<:Integer}) where {D}
    n = num_vertices(g)
    length(p) == n || throw(ArgumentError("The permutation must have length $n."))
    rank = invperm(p)
    entries = edge_entries(g)
    return _colored_multigraph(
        Val(D),
        g.colors[p],
        Int[rank[e.src] for e in entries],
        Int[rank[e.dst] for e in entries],
        Int[e.color for e in entries],
        Int[e.multiplicity for e in entries],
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
    num_vertices(a) == num_vertices(b) || return num_vertices(a) < num_vertices(b)
    a.colors == b.colors || return isless(a.colors, b.colors)
    entries_a, entries_b = edge_entries(a), edge_entries(b)
    for index in 1:min(length(entries_a), length(entries_b))
        x, y = Tuple(entries_a[index]), Tuple(entries_b[index])
        x == y || return isless(x, y)
    end
    return length(entries_a) < length(entries_b)
end

function Base.show(io::IO, g::ColoredMultigraph{D}) where {D}
    print(
        io,
        D ? "ColoredDiGraph" : "ColoredGraph",
        "(",
        num_vertices(g),
        " vertices, ",
        num_edges(g),
        " edges, ",
        length(unique(g.colors)),
        " colors)",
    )
    return nothing
end

function Base.show(io::IO, ::MIME"text/plain", g::ColoredMultigraph{D}) where {D}
    show(io, g)
    arrow = D ? " -> " : " -- "
    print(io, "\n  vertex colors: ", g.colors)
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

Mutable input for hot loops, with `G` either `ColoredGraph` or `ColoredDiGraph`. Storage grows and
is kept across `empty!`. Add vertices with [`push_vertex!`](@ref), edges with `push!` (`u => v`,
`(u, v)` or `(u, v, edge_color)`; an edge naming a vertex not yet pushed raises `ArgumentError`),
and change a color with [`set_vertex_color!`](@ref). `G(b)` takes a snapshot as a value.
"""
struct GraphBuilder{G<:ColoredMultigraph}
    colors::Vector{Int}
    sources::Vector{Int}
    targets::Vector{Int}
    edge_colors::Vector{Int}
end

GraphBuilder{G}() where {G<:ColoredMultigraph} = GraphBuilder{G}(Int[], Int[], Int[], Int[])

function Base.empty!(b::GraphBuilder)
    empty!(b.colors)
    empty!(b.sources)
    empty!(b.targets)
    empty!(b.edge_colors)
    return b
end

"""
    push_vertex!(b, color = 1)

Add a vertex of the given color to the builder `b` and return it.
"""
function push_vertex!(b::GraphBuilder, color::Integer=1)::Int
    push!(b.colors, color)
    return length(b.colors)
end

"""
    set_vertex_color!(b, v, color)

Set the color of vertex `v` in the builder `b`.
"""
function set_vertex_color!(b::GraphBuilder, v::Integer, color::Integer)
    b.colors[v] = color
    return b
end

function Base.push!(b::GraphBuilder, edge::Union{Pair,Tuple})
    u, v, c = _edge_triple(edge)
    n = length(b.colors)
    1 <= u <= n || throw(ArgumentError("Vertex $u has not been pushed (1:$n)."))
    1 <= v <= n || throw(ArgumentError("Vertex $v has not been pushed (1:$n)."))
    push!(b.sources, u)
    push!(b.targets, v)
    push!(b.edge_colors, c)
    return b
end

function ColoredMultigraph{D}(b::GraphBuilder{ColoredMultigraph{D}}) where {D}
    return _colored_multigraph(
        Val(D),
        copy(b.colors),
        copy(b.sources),
        copy(b.targets),
        copy(b.edge_colors),
        ones(Int, length(b.sources)),
    )
end

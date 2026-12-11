# --- Generation: problems, transports and generate_graphs ---

"""
    AllPairs()

Admissibility that allows every pair of colors; the default `allowed` of a problem.
"""
struct AllPairs end

"""
    Connectivity

`Connected` keeps only weakly connected graphs; `AnyConnectivity` keeps every graph. The 0-vertex
graph counts as connected.
"""
@enum Connectivity Connected AnyConnectivity

function _check_problem_colors(colors::Vector{Int}, n::Int)::Int
    length(colors) == n || throw(ArgumentError("There must be one color per vertex."))
    isempty(colors) && return 0
    num_colors = maximum(colors)
    sort!(unique(colors)) == 1:num_colors || throw(
        ArgumentError("Problem colors must be 1:C with every value used; got $colors.")
    )
    return num_colors
end

"""
    DegreeSequence(degrees[, colors[, allowed]])

All undirected multigraphs, with loops, in which vertex `v` has degree `degrees[v]` (a loop adds
2). `colors` are `1:C` with every value used (default all 1); a vertex with a color of its own is
fixed. `allowed` is `AllPairs()` or a symmetric `C × C` matrix: an edge `u -- v` needs
`allowed[colors[u], colors[v]]`.
"""
struct DegreeSequence
    degrees::Vector{Int}
    colors::Vector{Int}
    allowed::BitMatrix
end

function DegreeSequence(
    degrees::AbstractVector{<:Integer},
    colors::AbstractVector{<:Integer}=ones(Int, length(degrees)),
    allowed::Union{AllPairs,AbstractMatrix{Bool}}=AllPairs(),
)
    d = collect(Int, degrees)
    any(<(0), d) && throw(ArgumentError("Vertex degrees must be non-negative."))
    c = collect(Int, colors)
    num_colors = _check_problem_colors(c, length(d))
    matrix = allowed isa AllPairs ? trues(num_colors, num_colors) : BitMatrix(allowed)
    size(matrix) == (num_colors, num_colors) ||
        throw(ArgumentError("allowed must be a $num_colors × $num_colors color matrix."))
    matrix == transpose(matrix) || throw(ArgumentError("allowed must be symmetric."))
    return DegreeSequence(d, c, matrix)
end

"""
    DegreeHistogram(counts)

All undirected multigraphs with `counts[k]` vertices of degree `k`, the degree-1 (external)
vertices fixed, as `allgraphs` generates. Vertices are sorted by degree; the `k` externals have the
colors `1, ..., k` and every other vertex has color `k + 1`.
"""
struct DegreeHistogram
    counts::Vector{Int}
end

function DegreeHistogram(counts::AbstractVector{<:Integer})
    c = collect(Int, counts)
    any(<(0), c) && throw(ArgumentError("Vertex counts must be non-negative."))
    return DegreeHistogram(c)
end

function _sequence(p::DegreeHistogram)::DegreeSequence
    degrees = Int[k for k in eachindex(p.counts) for _ in 1:p.counts[k]]
    k = isempty(p.counts) ? 0 : p.counts[1]
    colors = Int[v <= k ? v : k + 1 for v in eachindex(degrees)]
    return DegreeSequence(degrees, colors)
end

"""
    PortMatching(source_ports, target_ports[, colors[, allowed]])

All directed multigraphs that match every source port to one target port. `source_ports[v, s]`
and `target_ports[v, t]` count the ports of port colors `s` and `t` at vertex `v`. `colors` are the
vertex colors (`1:C`, default all 1); a vertex with a color of its own is fixed. `allowed` is
`AllPairs()`, a port-color matrix `allowed[s, t]`, or an array
`allowed[source_vertex_color, s, target_vertex_color, t]`. In a generated graph the edge of port
colors `(s, t)` has edge color `LinearIndices((size(source_ports, 2), size(target_ports, 2)))[s, t]`.
"""
struct PortMatching
    problem::_PortMatchingProblem
    colors::Vector{Int}
    allowed::BitArray{4}
end

function PortMatching(
    source_ports::AbstractMatrix{<:Integer},
    target_ports::AbstractMatrix{<:Integer},
    colors::AbstractVector{<:Integer}=ones(Int, size(source_ports, 1)),
    allowed::Union{AllPairs,AbstractArray{Bool}}=AllPairs(),
)
    n = size(source_ports, 1)
    size(target_ports, 1) == n ||
        throw(ArgumentError("source_ports and target_ports need one row per vertex."))
    c = collect(Int, colors)
    num_colors = _check_problem_colors(c, n)
    s, t = size(source_ports, 2), size(target_ports, 2)
    by_color = if allowed isa AllPairs
        trues(num_colors, s, num_colors, t)
    elseif ndims(allowed) == 2
        size(allowed) == (s, t) ||
            throw(ArgumentError("A port-color allowed matrix must be $s × $t."))
        BitArray(
            allowed[sc, tc] for _ in 1:num_colors, sc in 1:s, _ in 1:num_colors, tc in 1:t
        )
    elseif ndims(allowed) == 4
        size(allowed) == (num_colors, s, num_colors, t) || throw(
            ArgumentError("allowed must be indexed by (vertex color, port color) twice."),
        )
        BitArray(allowed)
    else
        throw(ArgumentError("allowed must be AllPairs(), a matrix or a rank-4 array."))
    end
    by_vertex = BitArray(
        by_color[c[u], sc, c[v], tc] for u in 1:n, sc in 1:s, v in 1:n, tc in 1:t
    )
    # A vertex of a color of its own is fixed by every color-preserving relabeling.
    problem = _PortMatchingProblem(c, source_ports, target_ports, by_vertex, 0)
    return PortMatching(problem, c, by_color)
end

# --- Accessors ---

"""
    vertex_colors(p)

The color of each vertex of a generation problem.
"""
vertex_colors(p::DegreeSequence)::Vector{Int} = copy(p.colors)
vertex_colors(p::DegreeHistogram)::Vector{Int} = _sequence(p).colors
vertex_colors(p::PortMatching)::Vector{Int} = copy(p.colors)

"""
    vertex_degrees(p)

The degree of each vertex of an undirected generation problem.
"""
vertex_degrees(p::DegreeSequence)::Vector{Int} = copy(p.degrees)
vertex_degrees(p::DegreeHistogram)::Vector{Int} = _sequence(p).degrees

"""
    total_degree(p)

The sum of the vertex degrees of an undirected generation problem, twice its number of edges.
"""
total_degree(p::DegreeSequence)::Int = sum(p.degrees; init=0)
total_degree(p::DegreeHistogram)::Int = total_degree(_sequence(p))

"""
    allowed_pairs(p)

The admissibility of a problem, indexed by colors: a `C × C` matrix for undirected problems, an
array `[source_vertex_color, source_port_color, target_vertex_color, target_port_color]` for
`PortMatching`.
"""
allowed_pairs(p::DegreeSequence)::BitMatrix = copy(p.allowed)
allowed_pairs(p::DegreeHistogram)::BitMatrix = _sequence(p).allowed
allowed_pairs(p::PortMatching)::BitArray{4} = copy(p.allowed)

"""
    source_ports(p::PortMatching)

Source port counts, one row per vertex and one column per source port color.
"""
source_ports(p::PortMatching)::Matrix{Int} = copy(p.problem.source_ports)

"""
    target_ports(p::PortMatching)

Target port counts, one row per vertex and one column per target port color.
"""
target_ports(p::PortMatching)::Matrix{Int} = copy(p.problem.target_ports)

"""
    combinatoric_factor(p)

`|G_problem| · ∏ᵥ dᵥ!` for an undirected problem, where `G_problem` is the group of relabelings
that preserve colors and degrees. A generated graph of symmetry factor `S` has weight
`combinatoric_factor(p) / S`.
"""
function combinatoric_factor(p::DegreeSequence)::BigInt
    classes = Dict{Tuple{Int,Int},Int}()
    for v in eachindex(p.degrees)
        key = (p.colors[v], p.degrees[v])
        classes[key] = get(classes, key, 0) + 1
    end
    factor = prod((factorial(big(size)) for size in values(classes)); init=big(1))
    return prod((factorial(big(d)) for d in p.degrees); init=factor)
end
combinatoric_factor(p::DegreeHistogram)::BigInt = combinatoric_factor(_sequence(p))

# --- Graphs of a problem ---

function _check_degrees(p::DegreeSequence, g::ColoredGraph)
    degrees = zeros(Int, num_vertices(g))
    for e in edge_entries(g)
        degrees[e.src] += e.multiplicity
        degrees[e.dst] += e.multiplicity
        p.allowed[p.colors[e.src], p.colors[e.dst]] ||
            throw(ArgumentError("The edge $(e.src) -- $(e.dst) is not allowed."))
    end
    degrees == p.degrees ||
        throw(ArgumentError("The degrees $degrees do not match $(p.degrees)."))
    return g
end

function ColoredGraph(p::DegreeSequence, edges::AbstractVector)
    return _check_degrees(p, ColoredGraph(p.colors, edges))
end
ColoredGraph(p::DegreeHistogram, edges::AbstractVector) = ColoredGraph(_sequence(p), edges)

function _port_graph(p::PortMatching, edges::AbstractVector{ColoredPortEdge})
    sources, targets = p.problem.source_ports, p.problem.target_ports
    colors = LinearIndices((size(sources, 2), size(targets, 2)))
    return ColoredDiGraph(
        p.colors,
        [(e.source, e.target, colors[e.source_color, e.target_color]) for e in edges],
    )
end

function ColoredDiGraph(p::PortMatching, edges::AbstractVector{ColoredPortEdge})
    sources, targets = zero(p.problem.source_ports), zero(p.problem.target_ports)
    for e in edges
        1 <= e.source <= size(sources, 1) && 1 <= e.target <= size(targets, 1) ||
            throw(ArgumentError("The edge $e names a vertex outside the problem."))
        sources[e.source, e.source_color] += 1
        targets[e.target, e.target_color] += 1
        p.problem.compatibility[e.source, e.source_color, e.target, e.target_color] ||
            throw(ArgumentError("The edge $e is not allowed."))
    end
    sources == p.problem.source_ports && targets == p.problem.target_ports ||
        throw(ArgumentError("The edges do not use every port exactly once."))
    return _port_graph(p, edges)
end

# --- Results ---

"""
    GeneratedGraph

One class of a generation problem: `graph` is its `canonical_form`, `weight` the number of labeled
half-edge matchings in the class (or a transport's weight), and for `PortMatching` `port_edges`
lists the generator's representative, to which transport weights refer (`nothing` otherwise).
Destructures as `(graph, weight)`.
"""
struct GeneratedGraph{G<:ColoredMultigraph,W,R<:Union{Nothing,Vector{ColoredPortEdge}}}
    graph::G
    weight::W
    port_edges::R
end

@inline function Base.indexed_iterate(r::GeneratedGraph, i::Int, state::Int=1)
    return (i == 1 ? r.graph : r.weight, i + 1)
end

"""
    symmetry_factor(p, r)

The symmetry factor `S = combinatoric_factor(p) / r.weight` of a generated undirected graph.
"""
function symmetry_factor(
    p::Union{DegreeSequence,DegreeHistogram}, r::GeneratedGraph
)::BigInt
    return div(combinatoric_factor(p), r.weight)
end

function _weakly_connected(g::ColoredMultigraph)::Bool
    n = num_vertices(g)
    n <= 1 && return true
    parent = collect(1:n)
    root(v) = (
        while parent[v] != v
            parent[v] = parent[parent[v]]
            v = parent[v]
        end;
        v
    )
    for e in edge_entries(g)
        parent[root(e.src)] = root(e.dst)
    end
    return all(v -> root(v) == root(1), 1:n)
end

# A problem without half-edges has one graph, all vertices isolated.
function _edgeless(p::DegreeSequence, connectivity::Connectivity)
    g = ColoredGraph(p.colors, Tuple{Int,Int}[])
    keep = connectivity == AnyConnectivity || _weakly_connected(g)
    return if keep
        [GeneratedGraph(canonical_form(g), big(1), nothing)]
    else
        GeneratedGraph{ColoredGraph,BigInt,Nothing}[]
    end
end

function _undirected_results(p, colors::Vector{Int}, raw)
    factor = combinatoric_factor(p)
    results = GeneratedGraph{ColoredGraph,BigInt,Nothing}[]
    for (edges, S) in raw
        weight, remainder = divrem(factor, S)
        iszero(remainder) ||
            error("Internal error: S does not divide the combinatoric factor.")
        push!(
            results,
            GeneratedGraph(canonical_form(ColoredGraph(colors, edges)), weight, nothing),
        )
    end
    return sort!(results; by=r -> r.graph)
end

"""
    generate_graphs(problem, connectivity[, transport])

One representative of every class of `problem` (`DegreeHistogram`, `DegreeSequence` or
`PortMatching`), as a `Vector{GeneratedGraph}` sorted by `graph`. `connectivity` is `Connected` or
`AnyConnectivity`. A `PortMatching` takes an `AbstractTransport` for custom weights and pruning
(default `Multiplicities()`).
"""
function generate_graphs(p::DegreeSequence, connectivity::Connectivity)
    total_degree(p) == 0 && return _edgeless(p, connectivity)
    isodd(total_degree(p)) && return GeneratedGraph{ColoredGraph,BigInt,Nothing}[]
    # Vertices of a color of their own are fixed: they go first, as the typed problem expects.
    counts = zeros(Int, isempty(p.colors) ? 0 : maximum(p.colors))
    foreach(c -> counts[c] += 1, p.colors)
    order = sortperm(eachindex(p.colors); by=v -> counts[p.colors[v]] != 1)
    colors = p.colors[order]
    num_fixed = count(v -> counts[colors[v]] == 1, eachindex(colors))
    n = length(colors)
    allowed = BitMatrix(p.allowed[colors[u], colors[v]] for u in 1:n, v in 1:n)
    typed = TypedMultigraphProblem(p.degrees[order], colors; num_fixed, allowed)
    raw = generate_multigraphs(typed; connected=connectivity == Connected)
    return _undirected_results(p, vertex_colors(typed), raw)
end

function generate_graphs(p::DegreeHistogram, connectivity::Connectivity)
    sequence = _sequence(p)
    total_degree(sequence) == 0 && return _edgeless(sequence, connectivity)
    raw = allgraphs(p.counts; connected=connectivity == Connected)
    return _undirected_results(sequence, sequence.colors, raw)
end

# --- Transports ---

"""
    AbstractTransport{W}

A custom weight, of type `W`, carried through `PortMatching` generation, with an optional pruning
rule. A subtype defines [`transport_weight`](@ref) and may define [`initial_weight`](@ref) (default
`one(W)`) and [`keep`](@ref) (default `true`). `transport_weight` must be additive in the parent
weight: GC sums the weights of transitions into one canonical state and drops states whose sum is
zero. Fixed-width integer weights accumulate with overflow checks.
"""
abstract type AbstractTransport{W} end

_port_weight_type(::Type{<:AbstractTransport{W}}) where {W} = W

"""
    Multiplicities()

The default transport: the weight is the number of labeled half-edge matchings in the class.
"""
struct Multiplicities <: AbstractTransport{BigInt} end

"""
    initial_weight(t, raw, canonical, witness)

Weight of the empty state, called once; `one(W)` by default.
"""
initial_weight(::AbstractTransport{W}, raw, canonical, witness) where {W} = one(W)

"""
    transport_weight(t, parent_weight, target_multiplicity, added_edge, raw_child, canonical_child, witness)

Weight contributed to `canonical_child` by one transition. `parent_weight` refers to the canonical
parent's labeling, `target_multiplicity` is the number of free target ports the edge could have
used, and `witness::PortRelabeling` maps `raw_child` to `canonical_child`.
"""
function transport_weight end

function transport_weight(
    ::Multiplicities, parent_weight::BigInt, target_multiplicity::Int, _, _, _, _
)::BigInt
    return parent_weight * target_multiplicity
end

"""
    keep(t, state, added_edge)

Whether to keep a raw child state; `true` by default. It must be invariant under the problem's
relabelings and monotone: a rejected state has no kept extension.
"""
keep(::AbstractTransport, state, added_edge) = true

@inline function _initial_port_weight(
    transport::AbstractTransport{W},
    raw::_PortMatchingState,
    canonical::_PortMatchingState,
    mapping::Vector{Int},
    inverse::Vector{Int},
)::W where {W}
    return initial_weight(
        transport,
        ColoredPortState(raw),
        ColoredPortState(canonical),
        _port_relabeling_view(mapping, inverse),
    )
end

@inline function _transport_port_weight(
    transport::AbstractTransport{W},
    parent_weight::W,
    multiplicity::Int,
    raw_child::_PortMatchingState,
    canonical_child::_PortMatchingState,
    mapping::Vector{Int},
    inverse::Vector{Int},
)::W where {W}
    return transport_weight(
        transport,
        parent_weight,
        multiplicity,
        last(raw_child.edges),
        ColoredPortState(raw_child),
        ColoredPortState(canonical_child),
        _port_relabeling_view(mapping, inverse),
    )
end

# The old API's `_transport_port_weight(transport, ::BigInt, ...)` would make a `BigInt`
# transport ambiguous between the two methods.
@inline function _transport_port_weight(
    transport::AbstractTransport{BigInt},
    parent_weight::BigInt,
    multiplicity::Int,
    raw_child::_PortMatchingState,
    canonical_child::_PortMatchingState,
    mapping::Vector{Int},
    inverse::Vector{Int},
)::BigInt
    return transport_weight(
        transport,
        parent_weight,
        multiplicity,
        last(raw_child.edges),
        ColoredPortState(raw_child),
        ColoredPortState(canonical_child),
        _port_relabeling_view(mapping, inverse),
    )
end

struct _TransportKeep{T<:AbstractTransport}
    transport::T
end

@inline function (k::_TransportKeep)(state::_PortMatchingState)::Bool
    return keep(k.transport, ColoredPortState(state), last(state.edges))
end

"""
    canonical_rank(witness::PortRelabeling, v)

The canonical label of original vertex `v` under a port-state relabeling.
"""
canonical_rank(w::PortRelabeling, v::Integer)::Int = w.vertex_map[v]

"""
    canonical_permutation(witness::PortRelabeling)

The original vertex at each canonical label; the inverse of `canonical_rank`.
"""
canonical_permutation(w::PortRelabeling) = w.inverse

function _port_matchings(p::PortMatching, ::Multiplicities)
    return _weighted_port_matchings_compact_with_stats(p.problem)
end

function _port_matchings(p::PortMatching, t::AbstractTransport)
    return _weighted_port_matchings_pruned_with_stats(p.problem, _TransportKeep(t), t)
end

function _port_results(
    p::PortMatching,
    connectivity::Connectivity,
    raw::Vector{Tuple{Vector{ColoredPortEdge},W}},
) where {W}
    results = GeneratedGraph{ColoredDiGraph,W,Vector{ColoredPortEdge}}[]
    for (edges, weight) in raw
        iszero(weight) && continue
        g = _port_graph(p, edges)
        connectivity == Connected && !_weakly_connected(g) && continue
        push!(results, GeneratedGraph(canonical_form(g), weight, edges))
    end
    return sort!(results; by=r -> r.graph)
end

function generate_graphs(
    p::PortMatching,
    connectivity::Connectivity,
    transport::AbstractTransport=Multiplicities(),
)
    raw, _ = _port_matchings(p, transport)
    return _port_results(p, connectivity, raw)
end

"""
    generation_statistics(p::PortMatching, connectivity[, transport])

`(results, statistics)`: the results of `generate_graphs` and the traversal's `PortGenerationStats`.
"""
function generation_statistics(
    p::PortMatching,
    connectivity::Connectivity,
    transport::AbstractTransport=Multiplicities(),
)
    raw, stats = _port_matchings(p, transport)
    return _port_results(p, connectivity, raw), PortGenerationStats(stats)
end

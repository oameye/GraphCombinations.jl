# --- Generation: problems, transports and generate_graphs ---

"""
    AllPairs()

Admissibility that allows an edge between every pair of colors.

It is the default `allowed` of [`DegreeSequence`](@ref) and [`PortMatching`](@ref).
"""
struct AllPairs end

"""
    Connectivity

Which graphs [`generate_graphs`](@ref) keeps: `Connected` or `AnyConnectivity`.

`Connected` keeps the weakly connected graphs and `AnyConnectivity` every graph. The graph without
vertices counts as connected.
"""
@enum Connectivity Connected AnyConnectivity

function _check_problem_colors(colors::Vector{Int}, n::Int)::Int
    length(colors) == n || throw(ArgumentError("There must be one color per vertex."))
    isempty(colors) && return 0
    num_colors = maximum(colors)
    sort!(unique(colors)) == 1:num_colors || throw(
        ArgumentError(
            "Problem colors must be 1:C with every value used; got [$(join(colors, ", "))].",
        ),
    )
    return num_colors
end

"""
    DegreeSequence(degrees[, colors[, allowed]])

Generation problem of all undirected multigraphs, loops included, in which vertex `v` has degree
`degrees[v]`.

A loop adds 2 to the degree of its vertex. `colors` are the vertex colors, `1:C` with every value
used (default all 1); relabelings preserve colors, so a vertex with a color of its own is fixed.
`allowed` is [`AllPairs`](@ref)`()` or a symmetric `C × C` matrix: an edge `u -- v` needs
`allowed[colors[u], colors[v]]`. Invalid input raises `ArgumentError`.

# Examples
```jldoctest
julia> p = DegreeSequence([1, 1, 4, 4], [1, 2, 3, 3]);

julia> length(generate_graphs(p, Connected))
3
```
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

Generation problem of all undirected multigraphs with `counts[k]` vertices of degree `k`, the
degree-1 (external) vertices fixed.

It is the [`DegreeSequence`](@ref) with the vertices sorted by degree, in which the `k` externals
have the colors `1, ..., k` and every other vertex has color `k + 1`. Negative counts raise
`ArgumentError`.

# Examples
```jldoctest
julia> p = DegreeHistogram([2, 0, 0, 2]);

julia> vertex_degrees(p), vertex_colors(p)
([1, 1, 4, 4], [1, 2, 3, 3])
```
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

Generation problem of all directed multigraphs that match every source port to one target port.

`source_ports[v, s]` and `target_ports[v, t]` count the ports of port colors `s` and `t` at vertex
`v`. `colors` are the vertex colors, `1:C` with every value used (default all 1); relabelings
preserve colors, so a vertex with a color of its own is fixed. `allowed` is
[`AllPairs`](@ref)`()`, a port-color matrix `allowed[s, t]`, or an array
`allowed[source_vertex_color, s, target_vertex_color, t]`. `loops` says which ports of one vertex
may be matched to each other: a port-color matrix `loops[s, t]` or an array
`loops[vertex_color, s, t]`, by default what `allowed` gives for two vertices of that color. In a
generated graph the edge of port colors `(s, t)` has edge color
`LinearIndices((size(source_ports, 2), size(target_ports, 2)))[s, t]`. Invalid input raises
`ArgumentError`.
"""
struct PortMatching
    problem::_PortMatchingProblem
    colors::Vector{Int}
    allowed::BitArray{4}
    loops::BitArray{3}
end

function PortMatching(
    source_ports::AbstractMatrix{<:Integer},
    target_ports::AbstractMatrix{<:Integer},
    colors::AbstractVector{<:Integer}=ones(Int, size(source_ports, 1)),
    allowed::Union{AllPairs,AbstractArray{Bool}}=AllPairs(),
    loops::Union{Nothing,AbstractArray{Bool}}=nothing,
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
    loops_by_color = if isnothing(loops)
        BitArray(by_color[k, sc, k, tc] for k in 1:num_colors, sc in 1:s, tc in 1:t)
    elseif ndims(loops) == 2
        size(loops) == (s, t) ||
            throw(ArgumentError("A port-color loops matrix must be $s × $t."))
        BitArray(loops[sc, tc] for _ in 1:num_colors, sc in 1:s, tc in 1:t)
    elseif ndims(loops) == 3
        size(loops) == (num_colors, s, t) || throw(
            ArgumentError("loops must be indexed by vertex color and the two port colors."),
        )
        BitArray(loops)
    else
        throw(ArgumentError("loops must be a matrix or a rank-3 array."))
    end
    by_vertex = BitArray(
        u == v ? loops_by_color[c[u], sc, tc] : by_color[c[u], sc, c[v], tc] for
        u in 1:n, sc in 1:s, v in 1:n, tc in 1:t
    )
    # A vertex of a color of its own is fixed by every color-preserving relabeling.
    problem = _PortMatchingProblem(c, source_ports, target_ports, by_vertex, 0)
    return PortMatching(problem, c, by_color, loops_by_color)
end

# --- Accessors ---

"""
    vertex_colors(p)

Return the color of each vertex of the generation problem `p`.
"""
vertex_colors(p::DegreeSequence)::Vector{Int} = copy(p.colors)
vertex_colors(p::DegreeHistogram)::Vector{Int} = _sequence(p).colors
vertex_colors(p::PortMatching)::Vector{Int} = copy(p.colors)

"""
    vertex_degrees(p)

Return the degree of each vertex of the undirected generation problem `p`.
"""
vertex_degrees(p::DegreeSequence)::Vector{Int} = copy(p.degrees)
vertex_degrees(p::DegreeHistogram)::Vector{Int} = _sequence(p).degrees

"""
    total_degree(p)

Return the sum of the vertex degrees of the undirected generation problem `p`.

It is twice the number of edges of every graph of `p`, so an odd total gives no graphs.
"""
total_degree(p::DegreeSequence)::Int = sum(p.degrees; init=0)
total_degree(p::DegreeHistogram)::Int = total_degree(_sequence(p))

"""
    allowed_pairs(p)

Return the admissibility of the generation problem `p`, indexed by colors.

It is a `C × C` matrix for an undirected problem and an array
`[source_vertex_color, source_port_color, target_vertex_color, target_port_color]` for a
[`PortMatching`](@ref), where it holds for two different vertices; [`allowed_loops`](@ref) gives
the ports of one vertex.
"""
allowed_pairs(p::DegreeSequence)::BitMatrix = copy(p.allowed)
allowed_pairs(p::DegreeHistogram)::BitMatrix = _sequence(p).allowed
allowed_pairs(p::PortMatching)::BitArray{4} = copy(p.allowed)

"""
    allowed_loops(p::PortMatching)

Return which ports of one vertex of `p` may be matched to each other, indexed
`[vertex_color, source_port_color, target_port_color]`.
"""
allowed_loops(p::PortMatching)::BitArray{3} = copy(p.loops)

"""
    source_ports(p::PortMatching)

Return the source port counts of `p`, one row per vertex and one column per source port color.
"""
source_ports(p::PortMatching)::Matrix{Int} = copy(p.problem.source_ports)

"""
    target_ports(p::PortMatching)

Return the target port counts of `p`, one row per vertex and one column per target port color.
"""
target_ports(p::PortMatching)::Matrix{Int} = copy(p.problem.target_ports)

"""
    combinatoric_factor(p)

Return the combinatoric prefactor of the generation problem `p`, as a `BigInt`.

For an undirected problem ([`DegreeSequence`](@ref) or [`DegreeHistogram`](@ref)), this is
`|G| ∏ᵥ dᵥ!`, where `G` is the group of relabelings preserving colors and degrees, and `dᵥ` is the
degree of vertex `v`.

For a [`PortMatching`](@ref), this is `|G| (∏_{v,a} s_{v,a}!) (∏_{v,b} t_{v,b}!)`, where `G`
permutes vertices sharing the same `(color, source_ports[v, :], target_ports[v, :])`.

In both cases, a generated graph of symmetry factor `S` has multiplicity weight
`combinatoric_factor(p) / S`.

See also [`symmetry_factor`](@ref).
"""
function combinatoric_factor(p::DegreeSequence)::BigInt
    classes = Dict{Tuple{Int,Int},Int}()
    for v in eachindex(p.degrees)
        key = (p.colors[v], p.degrees[v])
        classes[key] = get(classes, key, 0) + 1
    end
    factor = big(1)
    for sz in values(classes)
        sz > 1 && (factor *= factorial(big(sz)))
    end
    for d in p.degrees
        d > 1 && (factor *= factorial(big(d)))
    end
    return factor
end
combinatoric_factor(p::DegreeHistogram)::BigInt = combinatoric_factor(_sequence(p))

function combinatoric_factor(p::PortMatching)::BigInt
    sources = p.problem.source_ports
    targets = p.problem.target_ports
    n = length(p.colors)
    ns = size(sources, 2)
    nt = size(targets, 2)
    classes = Dict{Tuple{Int,Vector{Int},Vector{Int}},Int}()
    for v in 1:n
        srow = Int[sources[v, a] for a in 1:ns]
        trow = Int[targets[v, b] for b in 1:nt]
        key = (p.colors[v], srow, trow)
        classes[key] = get(classes, key, 0) + 1
    end
    factor = big(1)
    for sz in values(classes)
        sz > 1 && (factor *= factorial(big(sz)))
    end
    for val in sources
        val > 1 && (factor *= factorial(big(val)))
    end
    for val in targets
        val > 1 && (factor *= factorial(big(val)))
    end
    return factor
end

# --- Graphs of a problem ---

function _check_degrees(p::DegreeSequence, g::ColoredGraph)
    degrees = zeros(Int, num_vertices(g))
    for e in edge_entries(g)
        degrees[e.src] += e.multiplicity
        degrees[e.dst] += e.multiplicity
        p.allowed[p.colors[e.src], p.colors[e.dst]] ||
            throw(ArgumentError("The edge $(e.src) -- $(e.dst) is not allowed."))
    end
    degrees == p.degrees || throw(
        ArgumentError(
            "The degrees [$(join(degrees, ", "))] do not match [$(join(p.degrees, ", "))].",
        ),
    )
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
        [
            (e.source, e.target, colors[e.source_port_color, e.target_port_color]) for
            e in edges
        ],
    )
end

function ColoredDiGraph(p::PortMatching, edges::AbstractVector{ColoredPortEdge})
    sources, targets = zero(p.problem.source_ports), zero(p.problem.target_ports)
    for e in edges
        1 <= e.source <= size(sources, 1) && 1 <= e.target <= size(targets, 1) || throw(
            ArgumentError(
                "The edge $(e.source) -> $(e.target) names a vertex outside the problem.",
            ),
        )
        sources[e.source, e.source_port_color] += 1
        targets[e.target, e.target_port_color] += 1
        p.problem.compatibility[
            e.source, e.source_port_color, e.target, e.target_port_color
        ] || throw(ArgumentError("The edge $(e.source) -> $(e.target) is not allowed."))
    end
    sources == p.problem.source_ports && targets == p.problem.target_ports ||
        throw(ArgumentError("The edges do not use every port exactly once."))
    return _port_graph(p, edges)
end

# --- Results ---

"""
    GeneratedGraph

One class of a generation problem, as returned by [`generate_graphs`](@ref).

`graph` is the class's [`canonical_form`](@ref). `weight` is the number of labeled half-edge
matchings in the class, or the weight of a custom transport. For a [`PortMatching`](@ref),
`port_edges` lists the generator's representative, to which transport weights refer; otherwise it
is `nothing`. A result destructures as `(graph, weight)`.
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
    symmetry_factor(g::ColoredMultigraph)
    symmetry_factor(p, r)

Return the exact Feynman symmetry factor as a `BigInt`.

For an undirected [`ColoredGraph`](@ref) `g`, this is
`|Aut(g)| ∏_e (m_e! * (u == v ? 2^m_e : 1))` over distinct edge entries. For a directed
[`ColoredDiGraph`](@ref) `g`, this is `|Aut(g)| ∏_e m_e!` (no `2^m_e` factor on directed
self-loops).

For a generated result `r` of problem `p`, `symmetry_factor(p, r) * r.weight == combinatoric_factor(p)`
under the default [`Multiplicities`](@ref) transport.

# Examples
```jldoctest
julia> p = DegreeHistogram([2, 0, 0, 1]);

julia> symmetry_factor(p, only(generate_graphs(p, Connected)))
2
```
"""
function symmetry_factor(g::ColoredMultigraph{D})::BigInt where {D}
    factor = group_order(canonicalize(g))
    for e in edge_entries(g)
        m = e.multiplicity
        m > 1 && (factor *= factorial(big(m)))
        if !D && e.src == e.dst
            factor <<= m
        end
    end
    return factor
end

function symmetry_factor(
    p::Union{DegreeSequence,DegreeHistogram}, r::GeneratedGraph
)::BigInt
    return div(combinatoric_factor(p), r.weight)
end

function symmetry_factor(::PortMatching, r::GeneratedGraph)::BigInt
    return symmetry_factor(r.graph)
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
    ws = CanonicalizationWorkspace()
    for (edges, S) in raw
        weight, remainder = divrem(factor, S)
        iszero(remainder) ||
            error("Internal error: S does not divide the combinatoric factor.")
        g = ColoredGraph(colors, edges)
        push!(
            results,
            GeneratedGraph(canonical_form(g, canonicalize!(ws, g)), weight, nothing),
        )
    end
    return sort!(results; by=r -> r.graph)
end

"""
    generate_graphs(problem, connectivity[, transport])

Return one representative of every isomorphism class of graphs of `problem`, as a `Vector` of
[`GeneratedGraph`](@ref)s sorted by `graph`.

`problem` is a [`DegreeHistogram`](@ref), a [`DegreeSequence`](@ref) or a [`PortMatching`](@ref),
and `connectivity` a [`Connectivity`](@ref). Isomorphisms preserve vertex colors. Representatives,
their order and their weights are deterministic and exact. A `PortMatching` takes an
[`AbstractTransport`](@ref) for custom weights and pruning, by default
[`Multiplicities`](@ref)`()`.

# Examples
```jldoctest
julia> length(generate_graphs(DegreeHistogram([2, 0, 0, 2]), Connected))
3
```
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

Supertype of custom weights of type `W` carried through [`PortMatching`](@ref) generation, with an
optional pruning rule.

A subtype defines [`transport_weight`](@ref) and may define [`initial_weight`](@ref) (default
`one(W)`) and [`keep`](@ref) (default `true`). `transport_weight` must be additive in the parent
weight: the generator sums the weights of all transitions into one canonical state and drops
states whose sum is zero. Fixed-width integer weights accumulate with overflow checks.
"""
abstract type AbstractTransport{W} end

_port_weight_type(::Type{<:AbstractTransport{W}}) where {W} = W

"""
    Multiplicities()

The default transport: the weight of a class is its number of labeled half-edge matchings.

Its weight type is `BigInt`, and it takes a faster traversal than a custom transport. A pruning
rule keeps that traversal through [`PrunedMultiplicities`](@ref).
"""
struct Multiplicities <: AbstractTransport{BigInt} end

"""
    PrunedMultiplicities(rule)

The weights of [`Multiplicities`](@ref) with the pruning rule `rule`, on the same faster
traversal.

The type of `rule` defines [`keep`](@ref)`(rule, state, added_edge)`. The state that `keep` sees is
reused for the next child, so `keep` must not store it. A transport with other weights subtypes
[`AbstractTransport`](@ref) instead.
"""
struct PrunedMultiplicities{R} <: AbstractTransport{BigInt}
    rule::R
end

"""
    initial_weight(t, raw, canonical, witness)

Return the weight of the empty state for the transport `t`; `one(W)` by default.

It is called once, with the raw and canonical empty [`ColoredPortState`](@ref)s and the
[`PortRelabeling`](@ref) `witness` between them.
"""
initial_weight(::AbstractTransport{W}, raw, canonical, witness) where {W} = one(W)

"""
    transport_weight(t, parent_weight, target_multiplicity, added_edge, raw_child, canonical_child, witness)

Return the weight that one transition contributes to `canonical_child` for the transport `t`.

`parent_weight` refers to the labeling of the canonical parent. `added_edge` is the
[`ColoredPortEdge`](@ref) the transition adds, and `target_multiplicity` the number of free target
ports it could have used. `raw_child` and `canonical_child` are [`ColoredPortState`](@ref)s, and
the [`PortRelabeling`](@ref) `witness` maps the first to the second. The result must be additive
in `parent_weight`.
"""
function transport_weight end

function transport_weight(
    ::Union{Multiplicities,PrunedMultiplicities},
    parent_weight::BigInt,
    target_multiplicity::Int,
    _,
    _,
    _,
    _,
)::BigInt
    return parent_weight * target_multiplicity
end

"""
    keep(t, state, added_edge)

Return whether the transport `t` keeps the raw child `state`, reached by adding `added_edge`;
`true` by default. `t` may also be the rule of a [`PrunedMultiplicities`](@ref), which has no
default.

The rule must be invariant under the problem's relabelings and monotone: a rejected state has no
kept extension. Rejected states are not canonicalized.
"""
keep(::AbstractTransport, state, added_edge) = true
keep(t::PrunedMultiplicities, state, added_edge) = keep(t.rule, state, added_edge)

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

Return the canonical label of original vertex `v` under the port relabeling `witness`.
"""
canonical_rank(w::PortRelabeling, v::Integer)::Int = w.vertex_map[v]

"""
    canonical_permutation(witness::PortRelabeling)

Return the original vertex at each canonical label of the port relabeling `witness`.

It inverts `canonical_rank(witness, v)` and allocates nothing.
"""
canonical_permutation(w::PortRelabeling) = w.inverse

function _port_matchings(p::PortMatching, ::Multiplicities)
    return _weighted_port_matchings_compact_with_stats(p.problem)
end

function _port_matchings(p::PortMatching, t::PrunedMultiplicities)
    keep_child = _CompactKeep(_TransportKeep(t), p.problem)
    return _weighted_port_matchings_compact_with_stats(p.problem, keep_child)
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
    ws = CanonicalizationWorkspace()
    for (edges, weight) in raw
        iszero(weight) && continue
        g = _port_graph(p, edges)
        connectivity == Connected && !_weakly_connected(g) && continue
        push!(
            results, GeneratedGraph(canonical_form(g, canonicalize!(ws, g)), weight, edges)
        )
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

Return `(results, statistics)`: the results of [`generate_graphs`](@ref) and the traversal's
[`PortGenerationStats`](@ref).
"""
function generation_statistics(
    p::PortMatching,
    connectivity::Connectivity,
    transport::AbstractTransport=Multiplicities(),
)
    raw, stats = _port_matchings(p, transport)
    return _port_results(p, connectivity, raw), PortGenerationStats(stats)
end

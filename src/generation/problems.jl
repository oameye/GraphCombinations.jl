# --- Generation: problems, transports and generate_graphs ---

"""
    AllPairs()

Admissibility that allows an edge between every pair of colors.

It is the default `allowed` of [`DegreeSequence`](@ref) and [`PortMatching`](@ref).
"""
struct AllPairs end

function check_problem_colors(colors::Vector{Int}, n::Int)::Int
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
    AbstractDegreeProblem

Abstract supertype of undirected degree-based generation problems ([`DegreeSequence`](@ref)
and [`DegreeHistogram`](@ref)).
"""
abstract type AbstractDegreeProblem end

"""
    DegreeSequence(degrees[, colors[, allowed]])

Generation problem of all undirected multigraphs, loops included, in which vertex `v` has degree
`degrees[v]`.

A loop adds 2 to the degree of its vertex. `colors` are the vertex colors, `1:C` with every value
used (default all 1); relabelings preserve colors, so a vertex with a color of its own is fixed.
`allowed` is [`AllPairs`](@ref)`()` or a symmetric ``C \\times C`` matrix: an edge `u -- v` needs
`allowed[colors[u], colors[v]]`. Invalid input raises `ArgumentError`.

# Examples
```jldoctest
julia> p = DegreeSequence([1, 1, 4, 4], [1, 2, 3, 3]);

julia> length(generate_graphs(p))
3
```
"""
struct DegreeSequence <: AbstractDegreeProblem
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
    num_colors = check_problem_colors(c, length(d))
    matrix = allowed isa AllPairs ? trues(num_colors, num_colors) : BitMatrix(allowed)
    size(matrix) == (num_colors, num_colors) ||
        throw(ArgumentError("allowed must be a $num_colors × $num_colors color matrix."))
    matrix == transpose(matrix) || throw(ArgumentError("allowed must be symmetric."))
    return DegreeSequence(d, c, matrix)
end

"""
    DegreeHistogram(counts)

Generation problem of all undirected multigraphs with `counts[k]` vertices of degree `k`, the
degree-1 vertices fixed.

It is the [`DegreeSequence`](@ref) with the vertices sorted by degree, in which the `k` degree-1
vertices have the colors `1, ..., k` and every other vertex has color `k + 1`. Negative counts
raise `ArgumentError`.

# Examples
```jldoctest
julia> p = DegreeHistogram([2, 0, 0, 2]);

julia> vertex_degrees(p), vertex_colors(p)
([1, 1, 4, 4], [1, 2, 3, 3])
```
"""
struct DegreeHistogram <: AbstractDegreeProblem
    counts::Vector{Int}
end

function DegreeHistogram(counts::AbstractVector{<:Integer})
    c = collect(Int, counts)
    any(<(0), c) && throw(ArgumentError("Vertex counts must be non-negative."))
    return DegreeHistogram(c)
end

to_degree_sequence(p::DegreeSequence)::DegreeSequence = p

function to_degree_sequence(p::DegreeHistogram)::DegreeSequence
    degrees = Int[k for k in eachindex(p.counts) for _ in 1:p.counts[k]]
    k = isempty(p.counts) ? 0 : p.counts[1]
    colors = Int[v <= k ? v : k + 1 for v in eachindex(degrees)]
    return DegreeSequence(degrees, colors)
end

"""
    PortMatching(source_ports, target_ports[, colors[, allowed[, loops]]])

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

# Examples

```jldoctest
julia> p = PortMatching(ones(Int, 2, 1), ones(Int, 2, 1));

julia> length(generate_graphs(p)), length(generate_graphs(p; connectivity=AnyConnectivity))
(1, 2)
```

See also [`generate_graphs`](@ref), [`foreach_graph`](@ref), [`source_ports`](@ref),
[`target_ports`](@ref), [`allowed_pairs`](@ref), [`allowed_loops`](@ref).
"""
struct PortMatching
    problem::PortMatchingProblem
    colors::Vector{Int}
    allowed::BitArray{4}
    loops::BitArray{3}
end

function prepare_port_matching_allowed(
    source_ports::AbstractMatrix{<:Integer},
    target_ports::AbstractMatrix{<:Integer},
    colors::AbstractVector{<:Integer},
    allowed::Union{AllPairs,AbstractArray{Bool}},
)
    n = size(source_ports, 1)
    size(target_ports, 1) == n ||
        throw(ArgumentError("source_ports and target_ports need one row per vertex."))
    c = collect(Int, colors)
    num_colors = check_problem_colors(c, n)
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
    return c, by_color
end

function finish_port_matching(
    source_ports::AbstractMatrix{<:Integer},
    target_ports::AbstractMatrix{<:Integer},
    c::Vector{Int},
    by_color::BitArray{4},
    loops_by_color::BitArray{3},
)
    n = size(source_ports, 1)
    s, t = size(source_ports, 2), size(target_ports, 2)
    by_vertex = BitArray(
        u == v ? loops_by_color[c[u], sc, tc] : by_color[c[u], sc, c[v], tc] for
        u in 1:n, sc in 1:s, v in 1:n, tc in 1:t
    )
    # A vertex of a color of its own is fixed by every color-preserving relabeling.
    problem = PortMatchingProblem(c, source_ports, target_ports, by_vertex)
    return PortMatching(problem, c, by_color, loops_by_color)
end

function PortMatching(
    source_ports::AbstractMatrix{<:Integer},
    target_ports::AbstractMatrix{<:Integer},
    colors::AbstractVector{<:Integer}=ones(Int, size(source_ports, 1)),
    allowed::Union{AllPairs,AbstractArray{Bool}}=AllPairs(),
)
    c, by_color = prepare_port_matching_allowed(source_ports, target_ports, colors, allowed)
    num_colors, s, _, t = size(by_color)
    loops_by_color = BitArray(
        by_color[k, sc, k, tc] for k in 1:num_colors, sc in 1:s, tc in 1:t
    )
    return finish_port_matching(source_ports, target_ports, c, by_color, loops_by_color)
end

function PortMatching(
    source_ports::AbstractMatrix{<:Integer},
    target_ports::AbstractMatrix{<:Integer},
    colors::AbstractVector{<:Integer},
    allowed::Union{AllPairs,AbstractArray{Bool}},
    loops::AbstractArray{Bool},
)
    c, by_color = prepare_port_matching_allowed(source_ports, target_ports, colors, allowed)
    num_colors, s, _, t = size(by_color)
    loops_by_color = if ndims(loops) == 2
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
    return finish_port_matching(source_ports, target_ports, c, by_color, loops_by_color)
end

"""
    UndirectedPortMatching(ports[, colors[, allowed[, loops]]])

Generation problem of all multigraphs that match every colored half-edge port of `ports` in pairs.

`ports[v, p]` counts the half-edge ports of port color `p` at vertex `v`. `colors` are the vertex
colors, `1:C` with every value used (default all 1); relabelings preserve colors, so a vertex with
a color of its own is fixed. `allowed` is [`AllPairs`](@ref)`()`, a symmetric `P × P` port-color
matrix `allowed[p1, p2]`, or a symmetric `C × P × C × P` array `allowed[c1, p1, c2, p2]`. `loops`
says which ports of one vertex may be matched to each other: a symmetric `P × P` matrix
`loops[p1, p2]` or a symmetric `C × P × P` array `loops[c, p1, p2]`, by default what `allowed`
gives for two vertices of color `c`.

Each matched pair of ports `(u, p1)` and `(v, p2)` is stored with canonical port ordering
`p1 <= p2`:
- When `p1 == p2`, the edge is symmetric (undirected) between `u` and `v` (`u <= v`), encoded in
  the canonical [`ColoredDiGraph`](@ref) as a symmetric pair of arcs `u -> v` and `v -> u` (or a
  single self-loop `u -> u` when `u == v`, contributing a `2^m` self-loop symmetry factor).
- When `p1 < p2`, the edge is oriented from the `p1`-endpoint `u` to the `p2`-endpoint `v` with no
  self-loop factor `2`.

Invalid or asymmetric inputs raise `ArgumentError`.
"""
struct UndirectedPortMatching
    ports::Matrix{Int}
    colors::Vector{Int}
    allowed::BitArray{4}
    loops::BitArray{3}
end

function prepare_undirected_port_allowed(
    ports::AbstractMatrix{<:Integer},
    colors::AbstractVector{<:Integer},
    allowed::Union{AllPairs,AbstractArray{Bool}},
)
    n, np = size(ports)
    pm = Matrix{Int}(ports)
    any(<(0), pm) && throw(ArgumentError("Port counts must be non-negative."))
    c = collect(Int, colors)
    num_colors = check_problem_colors(c, n)
    by_color = if allowed isa AllPairs
        trues(num_colors, np, num_colors, np)
    elseif ndims(allowed) == 2
        size(allowed) == (np, np) ||
            throw(ArgumentError("A port-color allowed matrix must be $np × $np."))
        allowed == transpose(allowed) || throw(
            ArgumentError("allowed must be symmetric for UndirectedPortMatching.")
        )
        BitArray(
            allowed[p1, p2] for
            _ in 1:num_colors, p1 in 1:np, _ in 1:num_colors, p2 in 1:np
        )
    elseif ndims(allowed) == 4
        size(allowed) == (num_colors, np, num_colors, np) || throw(
            ArgumentError("allowed must be indexed by (vertex color, port color) twice."),
        )
        for c1 in 1:num_colors, p1 in 1:np, c2 in 1:num_colors, p2 in 1:np
            allowed[c1, p1, c2, p2] == allowed[c2, p2, c1, p1] || throw(
                ArgumentError("allowed must be symmetric under (c1, p1) <-> (c2, p2)."),
            )
        end
        BitArray(allowed)
    else
        throw(ArgumentError("allowed must be AllPairs(), a matrix or a rank-4 array."))
    end
    return pm, c, by_color
end

function UndirectedPortMatching(
    ports::AbstractMatrix{<:Integer},
    colors::AbstractVector{<:Integer}=ones(Int, size(ports, 1)),
    allowed::Union{AllPairs,AbstractArray{Bool}}=AllPairs(),
)
    pm, c, by_color = prepare_undirected_port_allowed(ports, colors, allowed)
    num_colors, np, _, _ = size(by_color)
    loops_by_color = BitArray(
        by_color[k, p1, k, p2] for k in 1:num_colors, p1 in 1:np, p2 in 1:np
    )
    return UndirectedPortMatching(pm, c, by_color, loops_by_color)
end

function UndirectedPortMatching(
    ports::AbstractMatrix{<:Integer},
    colors::AbstractVector{<:Integer},
    allowed::Union{AllPairs,AbstractArray{Bool}},
    loops::AbstractArray{Bool},
)
    pm, c, by_color = prepare_undirected_port_allowed(ports, colors, allowed)
    num_colors, np, _, _ = size(by_color)
    loops_by_color = if ndims(loops) == 2
        size(loops) == (np, np) ||
            throw(ArgumentError("A port-color loops matrix must be $np × $np."))
        loops == transpose(loops) ||
            throw(ArgumentError("loops must be symmetric for UndirectedPortMatching."))
        BitArray(loops[p1, p2] for _ in 1:num_colors, p1 in 1:np, p2 in 1:np)
    elseif ndims(loops) == 3
        size(loops) == (num_colors, np, np) || throw(
            ArgumentError("loops must be indexed by vertex color and the two port colors."),
        )
        for k in 1:num_colors, p1 in 1:np, p2 in 1:np
            loops[k, p1, p2] == loops[k, p2, p1] ||
                throw(ArgumentError("loops must be symmetric in its two port colors."))
        end
        BitArray(loops)
    else
        throw(ArgumentError("loops must be a matrix or a rank-3 array."))
    end
    return UndirectedPortMatching(pm, c, by_color, loops_by_color)
end

# --- Accessors ---

"""
    vertex_colors(p)

Return the color of each vertex of the generation problem `p`.
"""
vertex_colors(p::DegreeSequence)::Vector{Int} = copy(p.colors)
vertex_colors(p::DegreeHistogram)::Vector{Int} = to_degree_sequence(p).colors
vertex_colors(p::PortMatching)::Vector{Int} = copy(p.colors)
vertex_colors(p::UndirectedPortMatching)::Vector{Int} = copy(p.colors)

"""
    vertex_ports(p::UndirectedPortMatching)

Return the port counts of `p`, one row per vertex and one column per port color.
"""
vertex_ports(p::UndirectedPortMatching)::Matrix{Int} = copy(p.ports)

"""
    vertex_degrees(p)

Return the degree of each vertex of the undirected generation problem `p`.
"""
vertex_degrees(p::DegreeSequence)::Vector{Int} = copy(p.degrees)
vertex_degrees(p::DegreeHistogram)::Vector{Int} = to_degree_sequence(p).degrees

"""
    total_degree(p)

Return the sum of the vertex degrees of the undirected generation problem `p`.

It is twice the number of edges of every graph of `p`, so an odd total gives no graphs.
"""
total_degree(p::DegreeSequence)::Int = sum(p.degrees; init=0)
total_degree(p::DegreeHistogram)::Int = total_degree(to_degree_sequence(p))

"""
    allowed_pairs(p)

Return the admissibility of the generation problem `p`, indexed by colors.

It is a ``C \\times C`` matrix for an undirected problem and an array
`[source_vertex_color, source_port_color, target_vertex_color, target_port_color]` for a
[`PortMatching`](@ref), where it holds for two different vertices; [`allowed_loops`](@ref) gives
the ports of one vertex.
"""
allowed_pairs(p::DegreeSequence)::BitMatrix = copy(p.allowed)
allowed_pairs(p::DegreeHistogram)::BitMatrix = to_degree_sequence(p).allowed
allowed_pairs(p::PortMatching)::BitArray{4} = copy(p.allowed)
allowed_pairs(p::UndirectedPortMatching)::BitArray{4} = copy(p.allowed)

"""
    allowed_loops(p::PortMatching)
    allowed_loops(p::UndirectedPortMatching)

Return which ports of one vertex of `p` may be matched to each other, indexed
`[vertex_color, port_color_1, port_color_2]`.
"""
allowed_loops(p::PortMatching)::BitArray{3} = copy(p.loops)
allowed_loops(p::UndirectedPortMatching)::BitArray{3} = copy(p.loops)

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
``|G| \\prod_v d_v!``, where ``G`` is the group of relabelings preserving colors and degrees,
and ``d_v`` is the degree of vertex ``v``.

For a [`PortMatching`](@ref), this is
``|G| \\left(\\prod_{v,a} s_{v,a}!\\right) \\left(\\prod_{v,b} t_{v,b}!\\right)``, where ``G``
permutes vertices sharing the same `(color, source_ports[v, :], target_ports[v, :])`.

In both cases, a generated graph of symmetry factor ``S`` has multiplicity weight
`combinatoric_factor(p) / S`.

# Examples

```jldoctest
julia> combinatoric_factor(DegreeHistogram([2, 0, 0, 2]))
1152
```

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
combinatoric_factor(p::DegreeHistogram)::BigInt = combinatoric_factor(to_degree_sequence(p))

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

function combinatoric_factor(p::UndirectedPortMatching)::BigInt
    ports = p.ports
    n, np = size(ports)
    classes = Dict{Tuple{Int,Vector{Int}},Int}()
    for v in 1:n
        row = Int[ports[v, a] for a in 1:np]
        key = (p.colors[v], row)
        classes[key] = get(classes, key, 0) + 1
    end
    factor = big(1)
    for sz in values(classes)
        sz > 1 && (factor *= factorial(big(sz)))
    end
    for val in ports
        val > 1 && (factor *= factorial(big(val)))
    end
    return factor
end

# --- Graphs of a problem ---

function check_degrees(p::DegreeSequence, g::ColoredGraph)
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
    return check_degrees(p, ColoredGraph(p.colors, edges))
end
function ColoredGraph(p::DegreeHistogram, edges::AbstractVector)
    return ColoredGraph(to_degree_sequence(p), edges)
end

function port_graph(p::PortMatching, edges::AbstractVector{ColoredPortEdge})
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
    return port_graph(p, edges)
end

@inline function undirected_port_pair_color(np::Int, p1::Int, p2::Int)::Int
    a, b = p1 <= p2 ? (p1, p2) : (p2, p1)
    # Triangular index over 1 <= a <= b <= np.
    return (a - 1) * np - div((a - 1) * (a - 2), 2) + (b - a) + 1
end

function ColoredDiGraph(p::UndirectedPortMatching, edges::AbstractVector{ColoredPortEdge})
    n, np = size(p.ports)
    used = zero(p.ports)
    di_edges = NTuple{3,Int}[]
    sizehint!(di_edges, 2 * length(edges))
    for e in edges
        1 <= e.source <= n && 1 <= e.target <= n || throw(
            ArgumentError(
                "The edge $(e.source) -- $(e.target) names a vertex outside the problem.",
            ),
        )
        1 <= e.source_port_color <= np && 1 <= e.target_port_color <= np || throw(
            ArgumentError(
                "The edge $(e.source) -- $(e.target) names a port color outside 1:$np."
            ),
        )
        u, v, p1, p2 = if e.source_port_color <= e.target_port_color
            (e.source, e.target, e.source_port_color, e.target_port_color)
        else
            (e.target, e.source, e.target_port_color, e.source_port_color)
        end
        used[u, p1] += 1
        used[v, p2] += 1
        ok = if u == v
            p.loops[p.colors[u], p1, p2]
        else
            p.allowed[p.colors[u], p1, p.colors[v], p2]
        end
        ok || throw(ArgumentError("The edge $(e.source) -- $(e.target) is not allowed."))
        gamma = undirected_port_pair_color(np, p1, p2)
        if p1 == p2 && u != v
            push!(di_edges, (u, v, gamma))
            push!(di_edges, (v, u, gamma))
        else
            push!(di_edges, (u, v, gamma))
        end
    end
    used == p.ports || throw(ArgumentError("The edges do not use every port exactly once."))
    return ColoredDiGraph(p.colors, di_edges)
end

# --- Results ---

"""
    GeneratedGraph

One class of a generation problem, as returned by [`generate_graphs`](@ref).

`graph` is the class's [`canonical_form`](@ref). `weight` is the number of labeled half-edge
matchings in the class, or the weight of a custom transport. For a [`PortMatching`](@ref),
`port_edges` lists the generator's representative, to which transport weights refer; otherwise it
is empty (`ColoredPortEdge[]`). A result destructures as `(graph, weight)`.
"""
struct GeneratedGraph{G<:ColoredMultigraph,W}
    graph::G
    weight::W
    port_edges::Vector{ColoredPortEdge}
end

@inline function Base.indexed_iterate(r::GeneratedGraph, i::Int, state::Int=1)
    return (i == 1 ? r.graph : r.weight, i + 1)
end

function Base.:(==)(a::GeneratedGraph, b::GeneratedGraph)
    return a.graph == b.graph && a.weight == b.weight && a.port_edges == b.port_edges
end

function Base.isequal(a::GeneratedGraph, b::GeneratedGraph)
    return isequal(a.graph, b.graph) &&
           isequal(a.weight, b.weight) &&
           isequal(a.port_edges, b.port_edges)
end

function Base.hash(r::GeneratedGraph, h::UInt)
    h = hash(GeneratedGraph, h)
    h = hash(r.graph, h)
    h = hash(r.weight, h)
    return hash(r.port_edges, h)
end

function symmetry_factor_from_canonicalization(
    g::ColoredMultigraph{D}, c::Canonicalization
)::BigInt where {D}
    factor = group_order(c)
    offsets = g.offsets
    targets = g.targets
    mults = g.multiplicities
    @inbounds for u in 1:num_vertices(g)
        for idx in offsets[u]:(offsets[u + 1] - 1)
            m = mults[idx]
            m > 1 && (factor *= factorial(big(m)))
            if !D && targets[idx] == u
                factor <<= m
            end
        end
    end
    return factor
end

"""
    symmetry_factor(g::ColoredMultigraph)
    symmetry_factor(p, r)

Return the exact multigraph symmetry factor as a `BigInt`.

For an undirected [`ColoredGraph`](@ref) `g`, this is ``|\\operatorname{Aut}(g)| \\prod_e m_e!``
times ``2^{m_e}`` for each self-loop edge entry ``e`` of multiplicity ``m_e``. For a directed
[`ColoredDiGraph`](@ref) `g`, this is ``|\\operatorname{Aut}(g)| \\prod_e m_e!`` (no ``2^{m_e}``
factor on directed self-loops).

For a generated result `r` of problem `p`, `symmetry_factor(p, r) * r.weight == combinatoric_factor(p)`
under the default [`Multiplicities`](@ref) transport.

# Examples

```jldoctest
julia> p = DegreeHistogram([2, 0, 0, 1]);

julia> symmetry_factor(p, only(generate_graphs(p)))
2
```

See also [`combinatoric_factor`](@ref), [`symmetry_factor_ratio`](@ref).
"""
function symmetry_factor(g::ColoredMultigraph{D})::BigInt where {D}
    return symmetry_factor_from_canonicalization(g, canonicalize(g))
end

function symmetry_factor(p::AbstractDegreeProblem, r::GeneratedGraph)::BigInt
    return div(combinatoric_factor(p), r.weight)
end

function symmetry_factor(::PortMatching, r::GeneratedGraph)::BigInt
    return symmetry_factor(r.graph)
end

function symmetry_factor(p::UndirectedPortMatching, r::GeneratedGraph)::BigInt
    factor = group_order(canonicalize(r.graph))
    counts = Dict{NTuple{4,Int},Int}()
    for e in r.port_edges
        u, v, p1, p2 = if e.source_port_color <= e.target_port_color
            (e.source, e.target, e.source_port_color, e.target_port_color)
        else
            (e.target, e.source, e.target_port_color, e.source_port_color)
        end
        if p1 == p2 && u > v
            u, v = v, u
        end
        key = (u, v, p1, p2)
        counts[key] = get(counts, key, 0) + 1
    end
    for ((u, v, p1, p2), m) in counts
        m > 1 && (factor *= factorial(big(m)))
        if p1 == p2 && u == v
            factor <<= m
        end
    end
    return factor
end

function weakly_connected(g::ColoredMultigraph)::Bool
    n = num_vertices(g)
    n <= 1 && return true
    parent = collect(1:n)
    offsets = g.offsets
    targets = g.targets
    @inbounds for u in 1:n
        ru = find_root(parent, u)
        for idx in offsets[u]:(offsets[u + 1] - 1)
            rv = find_root(parent, targets[idx])
            ru != rv && (parent[rv] = ru)
        end
    end
    r1 = find_root(parent, 1)
    @inbounds for v in 2:n
        find_root(parent, v) == r1 || return false
    end
    return true
end

function validate_shard(shard::Tuple{Integer,Integer})::Tuple{Bool,Int,Int}
    res = Int(shard[1])
    modulus = Int(shard[2])
    modulus >= 1 || throw(ArgumentError("shard modulus must be at least 1; got $modulus."))
    0 <= res < modulus || throw(
        ArgumentError("shard residue must satisfy 0 <= res < mod; got ($res, $modulus)."),
    )
    return (modulus > 1, res, modulus)
end

function parse_shard(shard::Tuple{Integer,Integer})::Tuple{Int,Int}
    has_shard, res, modulus = validate_shard(shard)
    return has_shard ? (res, modulus) : (0, 0)
end

# `generate_graphs` methods are defined in `vertex_ccp/api.jl` and `edge_ccp/edge_search.jl`.

# --- Transports ---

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

The type of `rule` defines [`keep`](@ref)`(rule, state, added_edge)`. For sound canonical
pruning, `keep` must be hereditary (monotone under edge deletion: any rejected partial state
has no kept extension), insertion-order-independent, and isomorphism-invariant under the
problem's vertex symmetries. The state that `keep` sees is reused for the next child, so
`keep` must not store it. A transport with other weights subtypes [`AbstractTransport`](@ref)
instead.
"""
struct PrunedMultiplicities{R} <: AbstractTransport{BigInt}
    rule::R
end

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

keep(t::PrunedMultiplicities, state, added_edge) = keep(t.rule, state, added_edge)

function port_results(
    p::PortMatching,
    connectivity::Connectivity,
    raw::Vector{Tuple{Vector{ColoredPortEdge},W}},
) where {W}
    results = GeneratedGraph{ColoredDiGraph,W}[]
    ws = CanonicalizationWorkspace()
    for (edges, weight) in raw
        iszero(weight) && continue
        g = port_graph(p, edges)
        connectivity == Connected && !weakly_connected(g) && continue
        push!(
            results, GeneratedGraph(canonical_form(g, canonicalize!(ws, g)), weight, edges)
        )
    end
    return sort!(results; by=r -> r.graph)
end

"""
    generation_statistics(p::PortMatching; connectivity=Connected, transport=Multiplicities())

Return `(results, statistics)`: the results of [`generate_graphs`](@ref) and the traversal's
[`PortGenerationStats`](@ref).
"""
function generation_statistics(
    p::PortMatching;
    connectivity::Connectivity=Connected,
    transport::AbstractTransport=Multiplicities(),
)
    raw, stats = weighted_port_matchings_pruned_with_stats(p.problem, transport)
    return port_results(p, connectivity, raw), stats
end

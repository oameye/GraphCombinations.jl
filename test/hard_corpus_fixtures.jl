# Hard canonicalization corpus (provenance: #197, #203). Each fixture is
# `(name, graph, colors, order)`, where `order` is the closed-form automorphism group order or
# `nothing` when no closed form is used.

using GraphCombinations: DirectedGCGraph

function _hard_bidirected(n::Int, edges::Vector{Pair{Int,Int}})::DirectedGCGraph
    directed = Pair{Int,Int}[]
    for (source, target) in edges
        push!(directed, source => target)
        source == target || push!(directed, target => source)
    end
    return DirectedGCGraph(directed, n)
end

function _hard_complete(n::Int)
    edges = [left => right for left in 1:n for right in (left + 1):n]
    return _hard_bidirected(n, edges), factorial(n)
end

function _hard_complete_bipartite(left_size::Int, right_size::Int)
    n = left_size + right_size
    edges = [left => right for left in 1:left_size for right in (left_size + 1):n]
    order = factorial(left_size) * factorial(right_size) * (left_size == right_size ? 2 : 1)
    return _hard_bidirected(n, edges), order
end

function _hard_cycle(n::Int)
    return _hard_bidirected(n, [vertex => mod1(vertex + 1, n) for vertex in 1:n]), 2n
end

function _hard_petersen()
    edges = Pair{Int,Int}[]
    for vertex in 1:5
        push!(edges, vertex => mod1(vertex + 1, 5))
        push!(edges, vertex => 5 + vertex)
        push!(edges, (5 + vertex) => (5 + mod1(vertex + 2, 5)))
    end
    return _hard_bidirected(10, edges), 120
end

function _hard_triangular(base::Int)
    pairs = [(left, right) for left in 1:base for right in (left + 1):base]
    edges = Pair{Int,Int}[]
    for i in eachindex(pairs), j in (i + 1):length(pairs)
        isempty(intersect(pairs[i], pairs[j])) || push!(edges, i => j)
    end
    return _hard_bidirected(length(pairs), edges), factorial(base)
end

function _hard_rook(side::Int)
    vertex(row, column) = (row - 1) * side + column
    edges = Pair{Int,Int}[]
    for row in 1:side, column in 1:side
        for other in (column + 1):side
            push!(edges, vertex(row, column) => vertex(row, other))
        end
        for other in (row + 1):side
            push!(edges, vertex(row, column) => vertex(other, column))
        end
    end
    return _hard_bidirected(side * side, edges), 2 * factorial(side)^2
end

function _hard_hypercube(dimension::Int)
    n = 1 << dimension
    edges = Pair{Int,Int}[]
    for vertex in 0:(n - 1), bit in 0:(dimension - 1)
        neighbor = vertex ⊻ (1 << bit)
        vertex < neighbor && push!(edges, (vertex + 1) => (neighbor + 1))
    end
    return _hard_bidirected(n, edges), n * factorial(dimension)
end

function _hard_paley13()
    residues = (1, 3, 4, 9, 10, 12)
    edges = [
        (left + 1) => (right + 1) for left in 0:12 for
        right in (left + 1):12 if mod(right - left, 13) in residues
    ]
    return _hard_bidirected(13, edges), 78
end

function _hard_shrikhande()
    vertex(x, y) = mod(x, 4) * 4 + mod(y, 4) + 1
    edges = Pair{Int,Int}[]
    for x in 0:3, y in 0:3, (dx, dy) in ((1, 0), (0, 1), (1, 1))
        push!(edges, vertex(x, y) => vertex(x + dx, y + dy))
    end
    return _hard_bidirected(16, edges), 192
end

function _hard_repeated_directed_cycles(count::Int, size::Int)
    edges = [
        (offset + vertex) => (offset + mod1(vertex + 1, size)) for
        offset in 0:size:((count - 1) * size) for vertex in 1:size
    ]
    return DirectedGCGraph(edges, count * size), size^count * factorial(count)
end

function _hard_asymmetric(n::Int)
    edges = [
        source => target for source in 1:n for target in 1:n if source != target &&
            mod(37source + 53target + 7source * target + 11source^2 + 3target^2, 97) < 18
    ]
    return DirectedGCGraph(edges, n), nothing
end

function hard_corpus()
    fixtures = (
        ("complete-9", _hard_complete(9)...),
        ("empty-9", DirectedGCGraph(Pair{Int,Int}[], 9), factorial(9)),
        ("k6-6", _hard_complete_bipartite(6, 6)...),
        ("cycle-31", _hard_cycle(31)...),
        ("petersen", _hard_petersen()...),
        ("triangular-6", _hard_triangular(6)...),
        ("rook-4", _hard_rook(4)...),
        ("hypercube-5", _hard_hypercube(5)...),
        ("paley-13", _hard_paley13()...),
        ("shrikhande", _hard_shrikhande()...),
        ("directed-c7x4", _hard_repeated_directed_cycles(4, 7)...),
        ("asymmetric-24", _hard_asymmetric(24)...),
    )
    return [
        (name, graph, ones(Int, graph.num_vertices), order) for
        (name, graph, order) in fixtures
    ]
end

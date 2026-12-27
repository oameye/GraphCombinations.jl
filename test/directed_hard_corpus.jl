isdefined(@__MODULE__, :hard_corpus) || include("hard_corpus_fixtures.jl")

function _hard_to_colored_digraph(
    graph::DirectedGCGraph, colors::Vector{Int}
)::ColoredDiGraph
    n = graph.num_vertices
    edges = Pair{Int,Int}[]
    for source in 1:n, target in 1:n
        mult = graph.multiplicities[(source - 1) * n + target]
        for _ in 1:mult
            push!(edges, source => target)
        end
    end
    return ColoredDiGraph(colors, edges)
end

function _hard_is_symmetric(graph::DirectedGCGraph)::Bool
    n = graph.num_vertices
    for source in 1:n, target in (source + 1):n
        graph.multiplicities[(source - 1) * n + target] ==
            graph.multiplicities[(target - 1) * n + source] || return false
    end
    return true
end

function _hard_to_colored_graph(graph::DirectedGCGraph, colors::Vector{Int})::ColoredGraph
    n = graph.num_vertices
    edges = Pair{Int,Int}[]
    for source in 1:n, target in source:n
        mult = graph.multiplicities[(source - 1) * n + target]
        for _ in 1:mult
            push!(edges, source => target)
        end
    end
    return ColoredGraph(colors, edges)
end

function _check_hard_public(g, expected_order)
    n = num_vertices(g)
    reversed = relabel(g, collect(n:-1:1))
    ws = CanonicalizationWorkspace()

    c = canonicalize(g)
    form = canonical_form(g, c)
    @test relabel(g, canonical_permutation(c)) == form
    expected = expected_order === nothing ? group_order(c) : expected_order
    @test group_order(c) == expected

    cw = canonicalize!(ws, g)
    @test canonical_form(g, cw) == form
    @test group_order(cw) == expected

    cr = canonicalize(reversed)
    @test canonical_form(reversed, cr) == form
    @test group_order(cr) == expected

    crw = canonicalize!(ws, reversed)
    @test canonical_form(reversed, crw) == form
    @test group_order(crw) == expected

    aut = automorphism_group(g)
    @test group_order(aut) == expected
    @test all(gen -> relabel(g, gen) == g, generators(aut))
    return expected
end

@testset "hard corpus: $name" for (name, graph, colors, order) in hard_corpus()
    digraph = _hard_to_colored_digraph(graph, colors)
    expected = _check_hard_public(digraph, order)

    if _hard_is_symmetric(graph)
        undirected = _hard_to_colored_graph(graph, colors)
        _check_hard_public(undirected, expected)
    end

    # Cross-check group order against the selecting kernel directly.
    n = graph.num_vertices
    buffer = DirectedCanonicalizationBuffer(n)
    selected = DirectedSimpleCanonicalizationWorkspace(n)
    canonicalize_directed_simple!(buffer, selected, graph, colors)
    @test canonical_automorphism_order(buffer) == expected
end

isdefined(@__MODULE__, :hard_corpus) || include("hard_corpus_fixtures.jl")

function _hard_is_symmetric(graph::ColoredDiGraph)::Bool
    for e in edge_entries(graph)
        multiplicity(graph, e.src, e.dst, e.color) ==
        multiplicity(graph, e.dst, e.src, e.color) || return false
    end
    return true
end

function _hard_to_colored_graph(graph::ColoredDiGraph)::ColoredGraph
    edges = Tuple{Int,Int,Int}[]
    for e in edge_entries(graph)
        e.src <= e.dst || continue
        for _ in 1:e.multiplicity
            push!(edges, (e.src, e.dst, e.color))
        end
    end
    return ColoredGraph(collect(vertex_colors(graph)), edges)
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
    @test group_order(bsgs(aut)) == expected
    return expected
end

@testset "hard corpus: $name" for (name, digraph, order) in hard_corpus()
    expected = _check_hard_public(digraph, order)

    if _hard_is_symmetric(digraph)
        undirected = _hard_to_colored_graph(digraph)
        _check_hard_public(undirected, expected)
    end
end

function kc_fixture_graphs()::Vector{Tuple{ColoredDiGraph,DirectedGCGraph,Vector{Int}}}
    graphs = Tuple{ColoredDiGraph,DirectedGCGraph,Vector{Int}}[]
    for line in eachline(joinpath(@__DIR__, "fixtures", "kc_graphs.txt"))
        (isempty(line) || startswith(line, "#")) && continue
        vertex_field, color_field, edge_field = split(line, '|')
        n = parse(Int, vertex_field)
        colors = parse.(Int, split(color_field, ','))
        multiplicities = zeros(Int, n * n)
        edges = Pair{Int,Int}[]
        for edge in split(edge_field)
            pair, multiplicity_str = occursin('*', edge) ? split(edge, '*') : (edge, "1")
            source, target = parse.(Int, split(pair, '>'))
            mult = parse(Int, multiplicity_str)
            multiplicities[(source - 1) * n + target] = mult
            for _ in 1:mult
                push!(edges, source => target)
            end
        end
        push!(
            graphs,
            (ColoredDiGraph(colors, edges), DirectedGCGraph(n, multiplicities), colors),
        )
    end
    return graphs
end

@testset "public canonicalize and automorphism_group on KeldyshContraction graphs" begin
    graphs = kc_fixture_graphs()
    @test length(graphs) == 175
    ws = CanonicalizationWorkspace()

    for (digraph, dense, colors) in graphs
        n = num_vertices(digraph)
        reference = DirectedCanonicalizationBuffer(n)
        canonicalize_directed!(
            reference, DirectedCanonicalizationWorkspace(n), dense, colors
        )
        expected_order = canonical_automorphism_order(reference)

        c = canonicalize(digraph)
        form = canonical_form(digraph, c)
        @test group_order(c) == expected_order
        @test relabel(digraph, canonical_permutation(c)) == form

        cw = canonicalize!(ws, digraph)
        @test group_order(cw) == expected_order
        @test canonical_form(digraph, cw) == form

        aut = automorphism_group(digraph)
        @test group_order(aut) == expected_order
        @test all(gen -> relabel(digraph, gen) == digraph, generators(aut))

        stride = first(a for a in 2:(n + 1) if gcd(a, n) == 1)
        mapping = [mod(stride * (vertex - 1), n) + 1 for vertex in 1:n]
        relabeled = relabel(digraph, mapping)
        cr = canonicalize!(ws, relabeled)
        @test canonical_form(relabeled, cr) == form
        @test group_order(cr) == expected_order
        @test is_isomorphic(digraph, relabeled)
    end
end

using Random: Xoshiro, randperm

function kc_fixture_graphs()::Vector{ColoredDiGraph}
    graphs = ColoredDiGraph[]
    for line in eachline(joinpath(@__DIR__, "fixtures", "kc_graphs.txt"))
        (isempty(line) || startswith(line, "#")) && continue
        vertex_field, color_field, edge_field = split(line, '|')
        _ = parse(Int, vertex_field)
        colors = parse.(Int, split(color_field, ','))
        edges = Pair{Int,Int}[]
        for edge in split(edge_field)
            pair, multiplicity_str = occursin('*', edge) ? split(edge, '*') : (edge, "1")
            source, target = parse.(Int, split(pair, '>'))
            mult = parse(Int, multiplicity_str)
            for _ in 1:mult
                push!(edges, source => target)
            end
        end
        push!(graphs, ColoredDiGraph(colors, edges))
    end
    return graphs
end

@testset "public canonicalize and automorphism_group on KeldyshContraction graphs" begin
    graphs = kc_fixture_graphs()
    @test length(graphs) == 175
    ws = CanonicalizationWorkspace()
    rng = Xoshiro(2026)

    for digraph in graphs
        n = num_vertices(digraph)
        c = canonicalize(digraph)
        form = canonical_form(digraph, c)
        expected_order = group_order(c)
        @test relabel(digraph, canonical_permutation(c)) == form

        cw = canonicalize!(ws, digraph)
        @test group_order(cw) == expected_order
        @test canonical_form(digraph, cw) == form

        aut = automorphism_group(digraph)
        @test group_order(aut) == expected_order
        @test all(gen -> relabel(digraph, gen) == digraph, generators(aut))
        @test group_order(bsgs(aut)) == expected_order

        stride = first(a for a in 2:(n + 1) if gcd(a, n) == 1)
        mapping = [mod(stride * (vertex - 1), n) + 1 for vertex in 1:n]
        for perm in (mapping, randperm(rng, n))
            relabeled = relabel(digraph, perm)
            cr = canonicalize!(ws, relabeled)
            @test canonical_form(relabeled, cr) == form
            @test group_order(cr) == expected_order
            @test is_isomorphic(digraph, relabeled)
            @test canonical_hash128!(ws, digraph) == canonical_hash128!(ws, relabeled)
        end
    end
end

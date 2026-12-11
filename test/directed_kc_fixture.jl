function kc_fixture_graphs()::Vector{Tuple{DirectedGCGraph,Vector{Int}}}
    graphs = Tuple{DirectedGCGraph,Vector{Int}}[]
    for line in eachline(joinpath(@__DIR__, "fixtures", "kc_graphs.txt"))
        (isempty(line) || startswith(line, "#")) && continue
        vertex_field, color_field, edge_field = split(line, '|')
        n = parse(Int, vertex_field)
        multiplicities = zeros(Int, n * n)
        for edge in split(edge_field)
            pair, multiplicity = occursin('*', edge) ? split(edge, '*') : (edge, "1")
            source, target = parse.(Int, split(pair, '>'))
            multiplicities[(source - 1) * n + target] = parse(Int, multiplicity)
        end
        push!(
            graphs,
            (DirectedGCGraph(n, multiplicities), parse.(Int, split(color_field, ','))),
        )
    end
    return graphs
end

function kc_fixture_relabel(graph::DirectedGCGraph, mapping::Vector{Int})::DirectedGCGraph
    n = graph.num_vertices
    multiplicities = zeros(Int, n * n)
    for source in 1:n, target in 1:n
        multiplicities[(mapping[source] - 1) * n + mapping[target]] = graph.multiplicities[(source - 1) * n + target]
    end
    return DirectedGCGraph(n, multiplicities)
end

@testset "$label is exact on the KeldyshContraction graphs" for (
    label, workspace_of, canonicalize!
) in (
    (
        "selecting simple entry",
        DirectedSimpleCanonicalizationWorkspace,
        canonicalize_directed_simple!,
    ),
    ("general kernel", DirectedCanonicalizationWorkspace, canonicalize_directed!),
)
    graphs = kc_fixture_graphs()
    @test length(graphs) == 175
    for (graph, colors) in graphs
        n = graph.num_vertices
        general = DirectedCanonicalizationBuffer(n)
        canonicalize_directed!(general, DirectedCanonicalizationWorkspace(n), graph, colors)

        result = DirectedCanonicalizationBuffer(n)
        canonicalize!(result, workspace_of(n), graph, colors)
        @test canonical_automorphism_order(result) == canonical_automorphism_order(general)
        ranks = [canonical_rank(result, vertex) for vertex in 1:n]
        @test kc_fixture_relabel(graph, ranks) == canonical_graph(result)

        stride = first(a for a in 2:(n + 1) if gcd(a, n) == 1)
        mapping = [mod(stride * (vertex - 1), n) + 1 for vertex in 1:n]
        relabeled_colors = similar(colors)
        relabeled_colors[mapping] = colors
        image = DirectedCanonicalizationBuffer(n)
        canonicalize!(
            image, workspace_of(n), kc_fixture_relabel(graph, mapping), relabeled_colors
        )
        @test canonical_graph(image) == canonical_graph(result)
    end
end

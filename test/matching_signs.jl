using Test
using GraphCombinations
import GraphCombinations as GC
using Combinatorics: permutations

function permutation_sign(p)
    return if iseven(count(p[i] > p[j] for i in eachindex(p) for j in (i + 1):lastindex(p)))
        1
    else
        -1
    end
end

function port_counts(cells, num_vertices, num_colors)
    counts = zeros(Int, num_vertices, num_colors)
    foreach(cell -> counts[cell...] += 1, cells)
    return counts
end

# Sum the sign of every labeled matching into the class of its graph.
function brute_matching_signs(problem, sources, targets)
    weights = Dict{ColoredDiGraph,BigInt}()
    for p in permutations(eachindex(sources))
        edges = GC.ColoredPortEdge[
            GC.ColoredPortEdge(
                sources[k][1], targets[p[k]][1], sources[k][2], targets[p[k]][2]
            ) for k in eachindex(sources)
        ]
        all(
            e -> problem.problem.compatibility[
                e.source, e.source_port_color, e.target, e.target_port_color
            ],
            edges,
        ) || continue
        key = canonical_form(ColoredDiGraph(problem, edges))
        weights[key] = get(weights, key, big(0)) + permutation_sign(p)
    end
    return filter!(pair -> !iszero(last(pair)), weights)
end

function generated_matching_signs(problem, sources, targets)
    results = generate_graphs(
        problem; connectivity=AnyConnectivity, transport=GC.MatchingSigns(sources, targets)
    )
    return Dict(r.graph => r.weight for r in results)
end

@testset "matching signs against every labeled matching" begin
    checked = 0
    for (num_colors, sizes) in ((1, 1:3), (2, 1:2))
        cells = [(v, c) for v in 1:2 for c in 1:num_colors]
        for E in sizes
            lists = collect(Iterators.product(ntuple(_ -> cells, E)...))
            for sources in lists, targets in lists
                sources, targets = collect(sources), collect(targets)
                problem = PortMatching(
                    port_counts(sources, 2, num_colors), port_counts(targets, 2, num_colors)
                )
                @test generated_matching_signs(problem, sources, targets) ==
                    brute_matching_signs(problem, sources, targets)
                checked += 1
            end
        end
    end
    @test checked == 356
end

@testset "matching signs with fixed vertices and restricted pairs" begin
    # Vertex 1 has a color of its own; loops are forbidden on the others.
    sources = [(3, 1), (1, 1), (2, 2), (4, 1), (2, 1), (4, 2)]
    targets = [(2, 1), (4, 2), (1, 2), (3, 1), (3, 2), (2, 2)]
    colors = [1, 2, 2, 2]
    loops = cat(trues(2, 2), falses(2, 2); dims=3)
    problem = PortMatching(
        port_counts(sources, 4, 2),
        port_counts(targets, 4, 2),
        colors,
        AllPairs(),
        permutedims(loops, (3, 1, 2)),
    )
    @test generated_matching_signs(problem, sources, targets) ==
        brute_matching_signs(problem, sources, targets)
    @test !isempty(generated_matching_signs(problem, sources, targets))
end

@testset "the default order and its cancellations" begin
    problem = PortMatching([1 1; 1 0; 0 1], [1 0; 0 1; 1 1])
    transport = GC.MatchingSigns(problem)
    @test generated_matching_signs(problem, transport.sources, transport.targets) ==
        brute_matching_signs(problem, transport.sources, transport.targets)
    # Two interchangeable target ports cancel every matching.
    twins = PortMatching(reshape([1, 1], 2, 1), reshape([2, 0], 2, 1))
    @test isempty(
        generate_graphs(
            twins; connectivity=AnyConnectivity, transport=GC.MatchingSigns(twins)
        ),
    )
    @test_throws ArgumentError generate_graphs(
        problem;
        connectivity=AnyConnectivity,
        transport=GC.MatchingSigns([(1, 1)], [(1, 1)]),
    )
end

@testset "loops restrict the ports of one vertex" begin
    ports = reshape([1, 1], 2, 1)
    @test length(
        generate_graphs(PortMatching(ports, ports); connectivity=AnyConnectivity)
    ) == 2
    no_loops = PortMatching(ports, ports, [1, 1], AllPairs(), falses(1, 1))
    results = generate_graphs(no_loops; connectivity=AnyConnectivity)
    @test length(results) == 1
    @test all(e -> e.source != e.target, only(results).port_edges)
    @test GC.allowed_loops(no_loops) == falses(1, 1, 1)
    @test GC.allowed_loops(PortMatching(ports, ports)) == trues(1, 1, 1)
    # Only loops: the pairs of two different vertices are forbidden.
    only_loops = PortMatching(ports, ports, [1, 1], falses(1, 1), trues(1, 1))
    @test all(
        e -> e.source == e.target,
        only(generate_graphs(only_loops; connectivity=AnyConnectivity)).port_edges,
    )
    @test_throws ArgumentError PortMatching(ports, ports, [1, 1], AllPairs(), trues(2, 2))
    @test_throws ArgumentError ColoredDiGraph(
        no_loops, [GC.ColoredPortEdge(1, 1, 1, 1), GC.ColoredPortEdge(2, 2, 1, 1)]
    )
end

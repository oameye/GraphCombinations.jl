using Test
using GraphCombinations
import GraphCombinations as GC

double_factorial(n) = n <= 0 ? big(1) : prod(big, n:-2:1)

# Number of perfect matchings of the labeled half-edges whose pairs are all allowed.
function admissible_matchings(degrees, colors, allowed)
    half_edges = [v for v in eachindex(degrees) for _ in 1:degrees[v]]
    count_from(free) =
        if isempty(free)
            big(1)
        else
            first_end = half_edges[free[1]]
            sum(
                count_from(deleteat!(copy(free), [1, j])) for j in 2:length(free) if
                allowed[colors[first_end], colors[half_edges[free[j]]]];
                init=big(0),
            )
        end
    return count_from(collect(eachindex(half_edges)))
end

@testset "DegreeHistogram reproduces Wick reference" begin
    for counts in ([2, 0, 0, 2], [0, 0, 0, 2], [2, 1, 2], [4, 0, 0, 1], [0, 0, 2, 1])
        p = DegreeHistogram(counts)
        for connectivity in (Connected, AnyConnectivity)
            results = generate_graphs(p; connectivity)
            legacy = ReferenceGC.allgraphs_wick_reference(
                counts; connected=connectivity == Connected
            )
            colors = vertex_colors(p)
            expected = sort([
                (canonical_form(ColoredGraph(colors, edges)), combinatoric_factor(p) ÷ S)
                for (edges, S) in legacy
            ])
            @test [(r.graph, r.weight) for r in results] == expected
            @test issorted(results; by=r -> r.graph)
            @test all(r -> isempty(r.port_edges), results)
            @test [symmetry_factor(p, r) for r in results] == [combinatoric_factor(p) ÷ r.weight for r in results]
        end
    end
    weights = [w for (_, w) in generate_graphs(DegreeHistogram([2, 0, 0, 2]))]
    @test sort(weights) == [192, 288, 288]
    @test combinatoric_factor(DegreeHistogram([2, 0, 0, 2])) ==
        factorial(big(2)) * factorial(big(4))^2
end

@testset "weights count labeled matchings" begin
    for counts in ([2, 0, 0, 2], [0, 0, 0, 3], [2, 2, 0, 1])
        p = DegreeHistogram(counts)
        total = sum(r.weight for r in generate_graphs(p; connectivity=AnyConnectivity))
        @test total == double_factorial(total_degree(p) - 1)
    end
    for (degrees, colors, allowed) in (
        ([2, 2, 2], [1, 1, 1], AllPairs()),
        ([2, 2, 2], [1, 1, 2], [false true; true true]),
        ([3, 1, 2, 2], [1, 2, 3, 3], [true true false; true false true; false true true]),
        ([1, 1, 2, 2], [1, 1, 2, 2], [false true; true true]),
    )
        p = DegreeSequence(degrees, colors, allowed)
        matrix = allowed isa AllPairs ? trues(maximum(colors), maximum(colors)) : allowed
        total = sum(
            r.weight for r in generate_graphs(p; connectivity=AnyConnectivity); init=big(0)
        )
        @test total == admissible_matchings(degrees, colors, matrix)
    end
end

@testset "a vertex of its own color is fixed" begin
    for (degrees, k) in (([1, 1, 3, 3], 2), ([1, 2, 2, 3], 1), ([2, 2, 2, 2], 2))
        colors = [v <= k ? v : k + 1 for v in eachindex(degrees)]
        p = DegreeSequence(degrees, colors)
        any_res = generate_graphs(p; connectivity=AnyConnectivity)
        conn_res = generate_graphs(p; connectivity=Connected)
        @test sum(r.weight for r in any_res) == double_factorial(sum(degrees) - 1)
        @test conn_res == filter(
            r -> satisfies_constraints(r.graph, GraphConstraints(; connectivity=Connected)),
            any_res,
        )
        for r in any_res
            @test symmetry_factor(p, r) * r.weight == combinatoric_factor(p)
            aut = automorphism_group(r.graph)
            # Every unique-color vertex must be fixed by every automorphism.
            vcols = vertex_colors(r.graph)
            for gen in generators(aut)
                for v in eachindex(vcols)
                    count(==(vcols[v]), vcols) == 1 && @test gen[v] == v
                end
            end
        end
    end
end

@testset "edgeless problems and graphs of a problem" begin
    @test isempty(generate_graphs(DegreeSequence([0, 0]); connectivity=Connected))
    only_graph = only(generate_graphs(DegreeSequence([0, 0]); connectivity=AnyConnectivity))
    @test only_graph.weight == 1 && num_edges(only_graph.graph) == 0
    @test only(generate_graphs(DegreeSequence(Int[]); connectivity=Connected)).weight == 1
    @test isempty(generate_graphs(DegreeSequence([1, 2]); connectivity=AnyConnectivity))

    p = DegreeHistogram([2, 0, 0, 2])
    weights = Dict(r.graph => r.weight for r in generate_graphs(p))
    h = ColoredGraph(p, [1 => 3, 2 => 4, 3 => 4, 3 => 4, 3 => 4])
    @test weights[canonical_form(h)] == 192
    @test_throws ArgumentError ColoredGraph(p, [1 => 3, 2 => 3, 3 => 4, 4 => 4])
    @test_throws ArgumentError DegreeSequence([1, 1], [1, 3])
    @test_throws ArgumentError DegreeSequence([1, 1], [1, 2], [true true; false true])
    q = DegreeSequence([1, 1], [1, 2], [true false; false true])
    @test_throws ArgumentError ColoredGraph(q, [1 => 2])
end

@testset "PortMatching" begin
    # Unrestricted ports: the weights count the bijections from sources to targets.
    for (sources, targets, colors) in (
        (reshape([1, 2, 0], 3, 1), reshape([0, 0, 3], 3, 1), [1, 1, 2]),
        ([1 0; 1 1; 0 1], [0 1; 1 0; 1 1], [1, 1, 1]),
        (reshape([2, 1], 2, 1), reshape([1, 2], 2, 1), [1, 2]),
    )
        p = PortMatching(sources, targets, colors)
        results = generate_graphs(p; connectivity=AnyConnectivity)
        @test sum(r.weight for r in results) == factorial(big(sum(sources)))
        for r in results
            # Representatives keep every vertex's port counts (#242).
            out_degrees = zeros(Int, size(sources, 1))
            foreach(e -> out_degrees[e.source] += 1, r.port_edges)
            @test out_degrees == vec(sum(sources; dims=2))
            @test canonical_form(ColoredDiGraph(p, r.port_edges)) == r.graph
        end
        @test issorted(results; by=r -> r.graph)
    end
    p = PortMatching(reshape([1, 1], 2, 1), reshape([1, 1], 2, 1))
    @test length(generate_graphs(p; connectivity=AnyConnectivity)) == 2   # two loops, or a 2-cycle
    @test length(generate_graphs(p; connectivity=Connected)) == 1
    results, statistics = GC.generation_statistics(p; connectivity=AnyConnectivity)
    @test length(results) == 2 && statistics.transitions > 0
    results_default, stats_default = GC.generation_statistics(p)
    @test length(results_default) == 1 && stats_default.transitions > 0
    @test_throws MethodError GC.generation_statistics(p, Connected)
    @test source_ports(p) == reshape([1, 1], 2, 1) &&
        target_ports(p) == reshape([1, 1], 2, 1)
    @test_throws ArgumentError ColoredDiGraph(p, [GC.ColoredPortEdge(1, 1, 1, 1)])
end

struct SignedNoLoops <: GC.AbstractTransport{Int} end
function GC.transport_weight(::SignedNoLoops, parent::Int, multiplicity::Int, _, _, _, _)
    return -parent * multiplicity
end
GC.keep(::SignedNoLoops, _, edge) = edge.source != edge.target

@testset "custom transport with pruning" begin
    p = PortMatching([1 1; 1 0; 0 1], [1 0; 0 1; 1 1])
    plain = generate_graphs(p; connectivity=AnyConnectivity)
    signed = generate_graphs(p; connectivity=AnyConnectivity, transport=SignedNoLoops())
    loop_free = [r for r in plain if all(e -> e.source != e.target, r.port_edges)]
    E = sum(source_ports(p))
    @test [(r.graph, r.weight) for r in signed] == [(r.graph, (-1)^E * Int(r.weight)) for r in loop_free]
    @test eltype(signed) <: GeneratedGraph{ColoredDiGraph,Int}
end

@testset "port relabeling witness and read-only callback state" begin
    edge = GC.ColoredPortEdge(2, 2, 1, 1)
    state = @inferred GC.ColoredPortState(
        [edge], reshape([1, 0], 2, 1), reshape([1, 0], 2, 1)
    )
    edges = @inferred GC.port_edges(state)
    sources = @inferred GC.source_port_counts(state)
    targets = @inferred GC.target_port_counts(state)
    @test collect(edges) == [edge]
    @test collect(sources) == reshape([1, 0], 2, 1)
    @test collect(targets) == reshape([1, 0], 2, 1)
    @test_throws Base.CanonicalIndexError setindex!(edges, edge, 1)
    @test_throws Base.CanonicalIndexError setindex!(sources, 0, 1, 1)
    @test_throws Base.CanonicalIndexError setindex!(targets, 0, 2, 1)

    original_mapping = [2, 1]
    witness = @inferred GC.PortRelabeling(original_mapping)
    original_mapping[1] = 1
    @test collect(witness.vertex_map) == [2, 1]
    @test_throws Base.CanonicalIndexError setindex!(witness.vertex_map, 1, 1)
    p = canonical_permutation(witness)
    @test sort(p) == 1:2
    @test all(v -> p[canonical_rank(witness, v)] == v, 1:2)
end

# Checks inside the traversal that the witness's permutation inverts its ranks without
# allocating, then counts like `Multiplicities`.
struct CheckedWitness <: GC.AbstractTransport{Int} end
function GC.transport_weight(::CheckedWitness, parent::Int, multiplicity::Int, _, _, _, w)
    p = canonical_permutation(w)
    all(v -> p[canonical_rank(w, v)] == v, eachindex(p)) || error("not an inverse")
    iszero(@allocated canonical_permutation(w)) || error("canonical_permutation allocates")
    return parent * multiplicity
end

@testset "witness permutation inside a transport" begin
    p = PortMatching([1 1; 1 0; 0 1], [1 0; 0 1; 1 1])
    plain = generate_graphs(p; connectivity=AnyConnectivity)
    checked = generate_graphs(p; connectivity=AnyConnectivity, transport=CheckedWitness())
    @test [(r.graph, r.weight) for r in checked] == [(r.graph, Int(r.weight)) for r in plain]
end

@testset "GeneratedGraph equality/hash, GraphConstraints grammar, and boundary_vertices validation" begin
    @test DegreeSequence <: GC.AbstractDegreeProblem
    @test DegreeHistogram <: GC.AbstractDegreeProblem

    # GeneratedGraph ==, isequal, hash
    p_u = DegreeHistogram([2, 0, 0, 2])
    res_u1 = generate_graphs(p_u)
    res_u2 = generate_graphs(p_u; connectivity=Connected)
    @test res_u1 == res_u2
    for (r1, r2) in zip(res_u1, res_u2)
        @test r1 == r2
        @test isequal(r1, r2)
        @test hash(r1) == hash(r2)
    end
    @test length(unique(res_u1)) == length(res_u1)
    @test Set(res_u1) == Set(res_u2)

    p_d = PortMatching([1 1; 1 0; 0 1], [1 0; 0 1; 1 1])
    res_d1 = generate_graphs(p_d; connectivity=AnyConnectivity)
    res_d2 = generate_graphs(p_d, GraphConstraints(; connectivity=AnyConnectivity))
    @test res_d1 == res_d2
    for (r1, r2) in zip(res_d1, res_d2)
        @test r1 == r2
        @test isequal(r1, r2)
        @test hash(r1) == hash(r2)
    end

    # Positional GraphConstraints(; connectivity=AnyConnectivity) returns disconnected graphs verbatim!
    ds_disc = DegreeSequence([2, 2, 2, 2])
    c_any = GraphConstraints(; connectivity=AnyConnectivity)
    c_noloop = GraphConstraints(; allow_loops=false)
    @test c_noloop.connectivity == AnyConnectivity
    any_via_bundle = generate_graphs(ds_disc, c_any)
    any_via_kw = generate_graphs(ds_disc; connectivity=AnyConnectivity)
    conn_via_kw = generate_graphs(ds_disc; connectivity=Connected)
    @test any_via_bundle == any_via_kw
    @test length(any_via_bundle) > length(conn_via_kw)
    any_noloop = generate_graphs(ds_disc, c_noloop)
    conn_noloop = generate_graphs(ds_disc, GraphConstraints(Connected; allow_loops=false))
    @test length(any_noloop) > length(conn_noloop)
    disc_g = ColoredGraph(4, [1 => 2, 1 => 2, 3 => 4, 3 => 4])
    @test satisfies_constraints(disc_g, c_noloop)
    @test !satisfies_constraints(disc_g, GraphConstraints(; connectivity=Connected))

    # Disjoint forms: mixing positional GraphConstraints with flat constraint kwargs throws MethodError.
    @test_throws MethodError generate_graphs(ds_disc, c_noloop; allow_loops=true)
    @test_throws MethodError generate_graphs(ds_disc, c_noloop; connectivity=Connected)
    @test_throws MethodError generate_graphs(p_u, c_noloop; min_edge_connectivity=2)
    @test_throws MethodError generate_graphs(p_d, c_noloop; allow_loops=true)
    @test_throws MethodError foreach_graph(
        _ -> nothing, ds_disc, c_noloop; allow_loops=true
    )
    @test_throws MethodError foreach_graph(_ -> nothing, p_d, c_noloop; min_girth=3)
    @test_throws MethodError generate_graphs(ds_disc; constraints=c_noloop)
    @test_throws MethodError generate_graphs(ds_disc, Connected)
    @test_throws ArgumentError generate_graphs(
        ds_disc; connectivity=AnyConnectivity, min_edge_connectivity=2
    )
    @test_throws ArgumentError generate_graphs(
        p_d; connectivity=AnyConnectivity, min_edge_connectivity=2
    )

    # Custom AbstractTransport validates boundary_vertices even without extra constraints.
    p_sym = PortMatching(ones(Int, 2, 1), ones(Int, 2, 1))
    @test_throws ArgumentError generate_graphs(
        p_sym;
        connectivity=AnyConnectivity,
        transport=CheckedWitness(),
        boundary_vertices=[99],
    )
    @test_throws ArgumentError generate_graphs(
        p_sym;
        connectivity=AnyConnectivity,
        transport=CheckedWitness(),
        boundary_vertices=[1],
    )
end

function _test_same_directed_witness(
    full::DirectedCanonicalizationBuffer, witness::DirectedCanonicalizationBuffer, n::Int
)::Nothing
    @test canonical_automorphism_order(witness) == canonical_automorphism_order(full)
    @test witness.old_to_canonical[1:n] == full.old_to_canonical[1:n]
    @test witness.canonical_to_old[1:n] == full.canonical_to_old[1:n]
    @inbounds for old_vertex in 1:n
        rank = canonical_rank(witness, old_vertex)
        @test rank == canonical_rank(full, old_vertex)
        @test original_vertex(witness, rank) == old_vertex
    end
    return nothing
end

@testset "directed witness-only result mode" begin
    edges = [1 => 1, 1 => 3, 2 => 4, 3 => 2, 4 => 1, 4 => 3]
    graph = DirectedGCGraph(edges, 4)
    colors = Int[1, 1, 2, 3]
    workspace = DirectedCanonicalizationWorkspace(8)
    full = DirectedCanonicalizationBuffer(8)
    witness = DirectedCanonicalizationBuffer(8; materialize_canonical=false)

    @test isempty(witness.canonical_multiplicities)
    canonicalize_directed!(full, workspace, graph, colors)
    @test @inferred(canonicalize_directed!(witness, workspace, graph, colors)) === witness
    _test_same_directed_witness(full, witness, 4)
    @test_throws ArgumentError canonical_graph(witness)

    allocated = @allocated canonicalize_directed!(witness, workspace, graph, colors)
    @test !iszero(Base.JLOptions().code_coverage) || allocated == 0

    public_graph = ColoredDiGraph(colors, edges)
    c = canonicalize(public_graph)
    @test group_order(c) == canonical_automorphism_order(witness)
    @test relabel(public_graph, canonical_permutation(c)) == canonical_form(public_graph, c)
    @test group_order(automorphism_group(public_graph)) == group_order(c)
end

@testset "selecting witness-only result mode" begin
    edges = vcat(
        [vertex => mod1(vertex + 1, 12) for vertex in 1:12],
        [mod1(vertex + 1, 12) => vertex for vertex in 1:12],
    )
    graph = DirectedGCGraph(edges, 12)
    colors = ones(Int, 12)
    workspace = DirectedSimpleCanonicalizationWorkspace(16)
    full = DirectedCanonicalizationBuffer(16)
    witness = DirectedCanonicalizationBuffer(16; materialize_canonical=false)

    canonicalize_directed_simple!(full, workspace, graph, colors)
    @test @inferred(canonicalize_directed_simple!(witness, workspace, graph, colors)) ===
        witness
    _test_same_directed_witness(full, witness, 12)

    allocated = @allocated canonicalize_directed_simple!(witness, workspace, graph, colors)
    @test !iszero(Base.JLOptions().code_coverage) || allocated == 0

    cycle = ColoredGraph(12, [vertex => mod1(vertex + 1, 12) for vertex in 1:12])
    c = canonicalize(cycle)
    @test group_order(c) == canonical_automorphism_order(witness) == 24
    @test group_order(automorphism_group(cycle)) == 24
end

@testset "public workspace and builder survive changing active sizes" begin
    ws = CanonicalizationWorkspace()
    builder = GraphBuilder{ColoredDiGraph}()

    fixtures = (
        ([1 => 2, 2 => 3, 3 => 1], 3, 3),
        ([1 => 2, 2 => 1, 3 => 4, 4 => 3, 5 => 6, 6 => 5], 6, 48),
        ([1 => 2, 2 => 3, 3 => 4, 4 => 1], 4, 4),
        (
            [
                1 => 2,
                2 => 3,
                3 => 4,
                4 => 5,
                5 => 1,
                1 => 3,
                2 => 4,
                3 => 5,
                4 => 1,
                5 => 2,
            ],
            5,
            5,
        ),
    )

    for (edges, n, expected_order) in fixtures
        g = ColoredDiGraph(n, edges)
        empty!(builder)
        foreach(_ -> push_vertex!(builder), 1:n)
        foreach(e -> push!(builder, e), edges)
        c = canonicalize!(ws, builder)
        @test group_order(c) == expected_order
        @test canonical_form(builder, c) == canonical_form(g)
        @test relabel(g, canonical_permutation(c)) == canonical_form(g, c)
        @test group_order(automorphism_group(g)) == expected_order
    end

    # Warmed repeated calls on the builder are allocation-free.
    canonicalize!(ws, builder)
    allocated = @allocated canonicalize!(ws, builder)
    @test !iszero(Base.JLOptions().code_coverage) || allocated == 0
end

@testset "empty witness-only canonicalization" begin
    graph = DirectedGCGraph(Pair{Int,Int}[], 0)
    workspace = DirectedCanonicalizationWorkspace(4)
    witness = DirectedCanonicalizationBuffer(4; materialize_canonical=false)
    canonicalize_directed!(witness, workspace, graph, Int[])
    @test canonical_automorphism_order(witness) == 1
    @test canonical_graph(witness) == graph

    empty_public = ColoredDiGraph(0, Pair{Int,Int}[])
    c = canonicalize(empty_public)
    @test group_order(c) == 1
    @test isempty(canonical_permutation(c))
    @test group_order(automorphism_group(empty_public)) == 1
end

const LevelwiseKernel = GraphCombinations.DirectedLevelwise

# The levelwise kernel itself, and the public entry that selects between the one-word kernels.
const LEVELWISE_ENTRIES = (
    (
        "levelwise kernel",
        (n; kwargs...) -> LevelwiseKernel.PackedLevelwiseIncrementalWorkspace(n; kwargs...),
        LevelwiseKernel.canonicalize_levelwise_incremental!,
    ),
    (
        "selecting simple entry",
        (n; kwargs...) -> DirectedSimpleCanonicalizationWorkspace(n; kwargs...),
        canonicalize_directed_simple!,
    ),
)

function levelwise_edges_from_mask(n::Int, mask::Int; loops::Bool=true)
    edges = Pair{Int,Int}[]
    bit = 0
    for source in 1:n, target in 1:n
        (loops || source != target) || continue
        isodd(mask >> bit) && push!(edges, source => target)
        bit += 1
    end
    return edges
end

levelwise_relabel(edges, mapping) = [mapping[first(e)] => mapping[last(e)] for e in edges]

function levelwise_relabel_colors(colors, mapping)
    result = similar(colors)
    for vertex in eachindex(colors)
        result[mapping[vertex]] = colors[vertex]
    end
    return result
end

function levelwise_bidirected(n::Int, edges)
    return DirectedGCGraph(vcat(edges, [last(e) => first(e) for e in edges]), n)
end

function levelwise_paley(p::Int)
    residues = Set(mod(x^2, p) for x in 1:(p - 1))
    return DirectedGCGraph(
        [i => j for i in 1:p for j in 1:p if i != j && mod(j - i, p) in residues], p
    )
end

function levelwise_rook(m::Int)
    vertex(a, b) = (a - 1) * m + b
    edges = [
        vertex(a, b) => vertex(c, d) for a in 1:m for b in 1:m for c in 1:m for
        d in 1:m if (a == c) ⊻ (b == d)
    ]
    return DirectedGCGraph(edges, m * m)
end

function levelwise_hypercube(dimension::Int)
    n = 2^dimension
    edges = [u + 1 => xor(u, 1 << bit) + 1 for u in 0:(n - 1) for bit in 0:(dimension - 1)]
    return DirectedGCGraph(edges, n)
end

# The simple kernel must reproduce the general kernel exactly: same image, witness and order.
function levelwise_agrees(simple, general, n::Int)::Bool
    return canonical_graph(simple) == canonical_graph(general) &&
           canonical_automorphism_order(simple) == canonical_automorphism_order(general) &&
           all(canonical_rank(simple, v) == canonical_rank(general, v) for v in 1:n)
end

function levelwise_witness_reconstructs(buffer, edges, n::Int)::Bool
    ranks = [canonical_rank(buffer, v) for v in 1:n]
    all(original_vertex(buffer, ranks[v]) == v for v in 1:n) || return false
    return DirectedGCGraph(levelwise_relabel(edges, ranks), n) == canonical_graph(buffer)
end

@testset "$label agrees exhaustively with the general kernel" for (label, make, run!) in
                                                                  LEVELWISE_ENTRIES

    n = 3
    simple_workspace = make(n)
    general_workspace = DirectedCanonicalizationWorkspace(n)
    simple = DirectedCanonicalizationBuffer(n)
    relabeled = DirectedCanonicalizationBuffer(n)
    general = DirectedCanonicalizationBuffer(n)
    colorings = ([1, 1, 1], [1, 1, 2], [1, 2, 1], [1, 2, 2], [1, 2, 3])
    permutations = ([1, 2, 3], [1, 3, 2], [2, 1, 3], [2, 3, 1], [3, 1, 2], [3, 2, 1])
    mismatches = 0
    relabeling_failures = 0

    # All 512 graphs on three vertices, including loops.
    for mask in 0:(2 ^ 9 - 1), colors in colorings
        edges = levelwise_edges_from_mask(n, mask)
        graph = DirectedGCGraph(edges, n)
        canonicalize_directed!(general, general_workspace, graph, colors)
        run!(simple, simple_workspace, graph, colors)
        levelwise_agrees(simple, general, n) || (mismatches += 1)
        levelwise_witness_reconstructs(simple, edges, n) || (mismatches += 1)

        for mapping in permutations
            relabeled_edges = levelwise_relabel(edges, mapping)
            run!(
                relabeled,
                simple_workspace,
                DirectedGCGraph(relabeled_edges, n),
                levelwise_relabel_colors(colors, mapping),
            )
            ok =
                canonical_graph(relabeled) == canonical_graph(simple) &&
                canonical_automorphism_order(relabeled) ==
                canonical_automorphism_order(simple) &&
                levelwise_witness_reconstructs(relabeled, relabeled_edges, n)
            ok || (relabeling_failures += 1)
        end
    end
    @test mismatches == 0
    @test relabeling_failures == 0

    # All 4096 loop-free graphs on four vertices.
    n = 4
    simple_workspace = make(n)
    general_workspace = DirectedCanonicalizationWorkspace(n)
    simple = DirectedCanonicalizationBuffer(n)
    general = DirectedCanonicalizationBuffer(n)
    mismatches = 0
    for mask in 0:(2 ^ 12 - 1), colors in ([1, 1, 1, 1], [1, 1, 2, 2])
        graph = DirectedGCGraph(levelwise_edges_from_mask(n, mask; loops=false), n)
        canonicalize_directed!(general, general_workspace, graph, colors)
        run!(simple, simple_workspace, graph, colors)
        levelwise_agrees(simple, general, n) || (mismatches += 1)
    end
    @test mismatches == 0
end

@testset "$label on symmetric fixtures grows its frontier" for (label, make, run!) in
                                                               LEVELWISE_ENTRIES

    petersen_edges = vcat(
        [v => mod1(v + 1, 5) for v in 1:5],
        [v => v + 5 for v in 1:5],
        [5 + v => 5 + mod1(v + 2, 5) for v in 1:5],
    )
    fixtures = (
        (
            "bidirected cycle",
            levelwise_bidirected(15, [v => mod1(v + 1, 15) for v in 1:15]),
            30,
        ),
        ("Petersen", levelwise_bidirected(10, petersen_edges), 120),
        ("Paley 13", levelwise_paley(13), 78),
        ("Paley tournament 11", levelwise_paley(11), 55),
        ("rook 4x4", levelwise_rook(4), 1152),
        ("hypercube Q4", levelwise_hypercube(4), 384),
    )
    for (name, graph, order) in fixtures
        n = graph.num_vertices
        colors = ones(Int, n)
        general = DirectedCanonicalizationBuffer(n)
        canonicalize_directed!(general, DirectedCanonicalizationWorkspace(n), graph, colors)
        for frontier_capacity in (1, 256)
            workspace = make(n; frontier_capacity)
            simple = DirectedCanonicalizationBuffer(n)
            run!(simple, workspace, graph, colors)
            @test levelwise_agrees(simple, general, n)
            @test canonical_automorphism_order(simple) == order
        end
    end
end

@testset "simple entry routes unsupported graphs to the general kernel" begin
    capacity = 70
    workspace = DirectedSimpleCanonicalizationWorkspace(capacity)
    general_workspace = DirectedCanonicalizationWorkspace(capacity)
    simple = DirectedCanonicalizationBuffer(capacity)
    general = DirectedCanonicalizationBuffer(capacity)
    cases = (
        DirectedGCGraph([v => mod1(v + 1, 70) for v in 1:70], 70),
        DirectedGCGraph([1 => 2, 1 => 2, 2 => 3], 3),
        DirectedGCGraph([1 => 1, 1 => 2, 2 => 3, 3 => 1], 3),
        levelwise_paley(13),
        DirectedGCGraph([v => mod1(v + 1, 65) for v in 1:65], 65),
    )
    # One workspace serves packed and routed graphs alternately.
    for _ in 1:2, graph in cases
        n = graph.num_vertices
        colors = ones(Int, n)
        canonicalize_directed!(general, general_workspace, graph, colors)
        @test canonicalize_directed_simple!(simple, workspace, graph, colors) === simple
        @test levelwise_agrees(simple, general, n)
    end
    @test canonical_automorphism_order(simple) == 65

    @test_throws ArgumentError canonicalize_directed_simple!(
        DirectedCanonicalizationBuffer(80),
        DirectedSimpleCanonicalizationWorkspace(4),
        DirectedGCGraph(Pair{Int,Int}[], 5),
        ones(Int, 5),
    )
    @test_throws ArgumentError canonicalize_directed_simple!(
        simple, workspace, DirectedGCGraph(Pair{Int,Int}[], 3), ones(Int, 2)
    )
end

@testset "simple entry reuses graph buffers across active sizes" begin
    workspace = DirectedSimpleCanonicalizationWorkspace(12)
    buffer = DirectedCanonicalizationBuffer(12)
    graph = DirectedGCGraphBuffer(12)
    colors = fill(1, 12)
    petersen_like = [(v, mod1(v + 1, 10)) for v in 1:10]
    small = [(1, 2), (2, 3), (3, 1)]
    expected_large = canonicalize_directed(
        DirectedGCGraph([a => b for (a, b) in petersen_like], 10), ones(Int, 10)
    )
    expected_small = canonicalize_directed(
        DirectedGCGraph([a => b for (a, b) in small], 3), ones(Int, 3)
    )

    for (edges, n, expected) in (
        (petersen_like, 10, expected_large),
        (small, 3, expected_small),
        (petersen_like, 10, expected_large),
    )
        load_directed_graph!(graph, edges, n)
        @test @inferred(canonicalize_directed_simple!(buffer, workspace, graph, colors)) ===
            buffer
        @test canonical_graph(buffer) == canonical_graph(expected)
        @test canonical_automorphism_order(buffer) == canonical_automorphism_order(expected)
    end

    allocated = @allocated begin
        load_directed_graph!(graph, small, 3)
        canonicalize_directed_simple!(buffer, workspace, graph, colors)
        load_directed_graph!(graph, petersen_like, 10)
        canonicalize_directed_simple!(buffer, workspace, graph, colors)
    end
    @test !iszero(Base.JLOptions().code_coverage) || allocated == 0
end

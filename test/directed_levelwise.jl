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

@testset "$label is exhaustively canonical" for (label, make, run!) in LEVELWISE_ENTRIES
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
        if label == "levelwise kernel"
            levelwise_agrees(simple, general, n) || (mismatches += 1)
        else
            canonical_automorphism_order(simple) == canonical_automorphism_order(general) ||
                (mismatches += 1)
        end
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

    # All 4096 loop-free graphs on four vertices. Invariance under a transposition and a
    # 4-cycle on every graph is invariance under every relabelling.
    n = 4
    simple_workspace = make(n)
    general_workspace = DirectedCanonicalizationWorkspace(n)
    simple = DirectedCanonicalizationBuffer(n)
    relabeled = DirectedCanonicalizationBuffer(n)
    general = DirectedCanonicalizationBuffer(n)
    mismatches = 0
    for mask in 0:(2 ^ 12 - 1), colors in ([1, 1, 1, 1], [1, 1, 2, 2])
        edges = levelwise_edges_from_mask(n, mask; loops=false)
        graph = DirectedGCGraph(edges, n)
        canonicalize_directed!(general, general_workspace, graph, colors)
        run!(simple, simple_workspace, graph, colors)
        canonical_automorphism_order(simple) == canonical_automorphism_order(general) ||
            (mismatches += 1)
        levelwise_witness_reconstructs(simple, edges, n) || (mismatches += 1)
        for mapping in ([2, 1, 3, 4], [2, 3, 4, 1])
            run!(
                relabeled,
                simple_workspace,
                DirectedGCGraph(levelwise_relabel(edges, mapping), n),
                levelwise_relabel_colors(colors, mapping),
            )
            canonical_graph(relabeled) == canonical_graph(simple) || (mismatches += 1)
        end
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
        edges = [
            s => t for s in 1:n for t in 1:n if graph.multiplicities[(s - 1) * n + t] > 0
        ]
        stride = first(a for a in 2:n if gcd(a, n) == 1)
        mapping = [mod(stride * (v - 1), n) + 1 for v in 1:n]
        relabeled = DirectedGCGraph(levelwise_relabel(edges, mapping), n)
        for frontier_capacity in (1, 256)
            workspace = make(n; frontier_capacity)
            simple = DirectedCanonicalizationBuffer(n)
            run!(simple, workspace, graph, colors)
            image = DirectedCanonicalizationBuffer(n)
            run!(image, workspace, relabeled, colors)
            @test canonical_graph(simple) == canonical_graph(image)
            @test canonical_automorphism_order(simple) == order
            @test canonical_automorphism_order(general) == order
            @test levelwise_witness_reconstructs(simple, edges, n)
        end
    end
end

# Unions of `copies` circulants on `m` vertices, optionally linked copy-to-copy by a shift and
# made bidirected. Their symmetry exercises sibling merges, orbit pruning, the cross-node
# quotient and trace discards at once.
function levelwise_circulant_union(copies::Int, m::Int, steps, shift, bidirected::Bool)
    vertex(c, v) = c * m + mod(v, m) + 1
    edges = [
        vertex(c, v) => vertex(c, v + s) for c in 0:(copies - 1) for v in 0:(m - 1) for
        s in steps
    ]
    if shift !== nothing
        append!(
            edges,
            [
                vertex(c, v) => vertex(mod(c + 1, copies), v + shift) for
                c in 0:(copies - 1) for v in 0:(m - 1)
            ],
        )
    end
    bidirected && append!(edges, [last(e) => first(e) for e in edges])
    return unique(filter(e -> first(e) != last(e), edges))
end

@testset "$label is canonical on symmetric circulant unions" for (
        label, workspace_of, canonicalize!
    ) in LEVELWISE_ENTRIES

    cases = 0
    for copies in 2:4,
        m in 3:6,
        steps in ((1,), (1, 2), (m ÷ 2,)),
        shift in (nothing, 0, 1),
        bidirected in (false, true),
        colored in (false, true)

        edges = levelwise_circulant_union(copies, m, steps, shift, bidirected)
        n = copies * m
        colors = colored ? [isodd(v ÷ m) ? 2 : 1 for v in 0:(n - 1)] : ones(Int, n)
        stride = first(a for a in 2:n if gcd(a, n) == 1)
        mapping = [mod(stride * (v - 1), n) + 1 for v in 1:n]
        graph = DirectedGCGraph(edges, n)
        relabeled = DirectedGCGraph(levelwise_relabel(edges, mapping), n)
        relabeled_colors = levelwise_relabel_colors(colors, mapping)

        workspace = workspace_of(n)
        result = DirectedCanonicalizationBuffer(n)
        canonicalize!(result, workspace, graph, colors)
        image = DirectedCanonicalizationBuffer(n)
        canonicalize!(image, workspace, relabeled, relabeled_colors)
        components = DirectedCanonicalizationBuffer(n)
        canonicalize_directed_components!(
            components,
            DirectedComponentCanonicalizationWorkspace(n, Val(:general)),
            graph,
            colors,
        )

        @test canonical_graph(result) == canonical_graph(image)
        @test canonical_automorphism_order(result) ==
            canonical_automorphism_order(components)
        @test levelwise_witness_reconstructs(result, edges, n)
        cases += 1
    end
    @test cases == 3 * 4 * 3 * 3 * 2 * 2
end

# Graphs of two non-group Latin squares of order 5: cells adjacent when they share a row, a
# column or a symbol. The levelwise kernel picks a different canonical leaf than the general
# kernel here, and its equal-trace siblings reach the unmatched-sibling, cross-node quotient and
# trace-discard paths of the search.
const LEVELWISE_LATIN_SQUARES = (
    [4 2 3 5 1; 3 4 1 2 5; 5 3 2 1 4; 2 1 5 4 3; 1 5 4 3 2],
    [5 2 1 3 4; 2 3 5 4 1; 4 5 3 1 2; 1 4 2 5 3; 3 1 4 2 5],
)

function levelwise_latin_square_edges(square)
    m = size(square, 1)
    vertex(r, c) = (r - 1) * m + c
    return [
        vertex(r, c) => vertex(s, d) for r in 1:m for c in 1:m for s in 1:m for
        d in 1:m if (r, c) != (s, d) && (r == s || c == d || square[r, c] == square[s, d])
    ]
end

@testset "$label is canonical on Latin square graphs" for (
        label, workspace_of, canonicalize!
    ) in LEVELWISE_ENTRIES

    for square in LEVELWISE_LATIN_SQUARES, colored in (false, true)
        edges = levelwise_latin_square_edges(square)
        n = length(square)
        colors = colored ? [v <= size(square, 1) ? 2 : 1 for v in 1:n] : ones(Int, n)
        graph = DirectedGCGraph(edges, n)
        result = DirectedCanonicalizationBuffer(n)
        canonicalize!(result, workspace_of(n), graph, colors)
        general = DirectedCanonicalizationBuffer(n)
        canonicalize_directed!(general, DirectedCanonicalizationWorkspace(n), graph, colors)
        @test canonical_automorphism_order(result) == canonical_automorphism_order(general)
        @test levelwise_witness_reconstructs(result, edges, n)

        for stride in (2, 7, 11)
            mapping = [mod(stride * (v - 1), n) + 1 for v in 1:n]
            image = DirectedCanonicalizationBuffer(n)
            canonicalize!(
                image,
                workspace_of(n),
                DirectedGCGraph(levelwise_relabel(edges, mapping), n),
                levelwise_relabel_colors(colors, mapping),
            )
            @test canonical_graph(image) == canonical_graph(result)
        end
    end
end

@testset "simple entry routes unsupported graphs to the general search" begin
    capacity = 70
    workspace = DirectedSimpleCanonicalizationWorkspace(capacity)
    general_workspace = DirectedCanonicalizationWorkspace(capacity)
    simple = DirectedCanonicalizationBuffer(capacity)
    relabeled = DirectedCanonicalizationBuffer(capacity)
    general = DirectedCanonicalizationBuffer(capacity)
    # Edge lists and vertex counts: over 64 vertices, repeated edges, a loop, Paley 13.
    cases = (
        ([v => mod1(v + 1, 70) for v in 1:70], 70),
        ([1 => 2, 1 => 2, 2 => 3], 3),
        ([1 => 1, 1 => 2, 2 => 3, 3 => 1], 3),
        (
            [
                i => j for i in 1:13 for
                j in 1:13 if i != j && mod(j - i, 13) in (1, 3, 4, 9, 10, 12)
            ],
            13,
        ),
        ([v => mod1(v + 1, 65) for v in 1:65], 65),
    )
    # One workspace serves packed and routed graphs alternately.
    for _ in 1:2, (edges, n) in cases
        graph = DirectedGCGraph(edges, n)
        colors = ones(Int, n)
        canonicalize_directed!(general, general_workspace, graph, colors)
        @test canonicalize_directed_simple!(simple, workspace, graph, colors) === simple
        @test canonical_automorphism_order(simple) == canonical_automorphism_order(general)
        @test levelwise_witness_reconstructs(simple, edges, n)
        mapping = [mod1(v * 7 + 3, n) for v in 1:n]
        isperm(mapping) || (mapping = reverse(1:n))
        canonicalize_directed_simple!(
            relabeled,
            workspace,
            DirectedGCGraph(levelwise_relabel(edges, mapping), n),
            colors,
        )
        @test canonical_graph(relabeled) == canonical_graph(simple)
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
    function fresh(edges, n)
        expected = DirectedCanonicalizationBuffer(n)
        canonicalize_directed_simple!(
            expected,
            DirectedSimpleCanonicalizationWorkspace(n),
            DirectedGCGraph([a => b for (a, b) in edges], n),
            ones(Int, n),
        )
        return expected
    end
    expected_large = fresh(petersen_like, 10)
    expected_small = fresh(small, 3)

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

@testset "sparse input canonicalizes as the dense graph" begin
    cases = (
        ([1 => 2, 2 => 3, 3 => 1, 1 => 2], 3, [1, 1, 1]),
        ([(1, 2), (2, 1), (2, 2), (3, 1)], 4, [1, 2, 1, 1]),
        (
            vcat(
                [i => mod1(i + 1, 70) for i in 1:70], [mod1(i + 1, 70) => i for i in 1:70]
            ),
            70,
            ones(Int, 70),
        ),
        ([i => mod1(3i, 67) for i in 1:67], 67, vcat([2], ones(Int, 66))),
        (vcat([i => mod1(i + 1, 66) for i in 1:66], [1 => 2]), 66, ones(Int, 66)),
        (Pair{Int,Int}[], 0, Int[]),
    )
    for (edges, n, colors) in cases
        dense = DirectedCanonicalizationBuffer(n)
        sparse = DirectedCanonicalizationBuffer(n)
        workspace = DirectedSimpleCanonicalizationWorkspace(n)
        canonicalize_directed_simple!(
            dense,
            workspace,
            DirectedGCGraph([first(e) => last(e) for e in edges], n),
            colors,
        )
        canonicalize_directed_simple!(
            sparse, workspace, DirectedSparseGCGraph(edges, n), colors
        )
        @test canonical_graph(sparse) == canonical_graph(dense)
        @test sparse.old_to_canonical[1:n] == dense.old_to_canonical[1:n]
        @test canonical_automorphism_order(sparse) == canonical_automorphism_order(dense)
    end
    @test_throws ArgumentError DirectedSparseGCGraph([1 => 3], 2)
    # Refinement keys combine weighted out- and in-degrees and must fit in an Int.
    huge = zeros(Int, 9)
    huge[2] = huge[3] = huge[4] = typemax(Int) >> 1
    @test_throws OverflowError canonicalize_directed_simple!(
        DirectedCanonicalizationBuffer(3),
        DirectedSimpleCanonicalizationWorkspace(3),
        DirectedGCGraph(3, huge),
        ones(Int, 3),
    )
end

function _sparse_test_matrix(edges, n)
    multiplicities = zeros(Int, n * n)
    for (source, target) in edges
        multiplicities[(source - 1) * n + target] += 1
    end
    return multiplicities
end

@testset "sparse canonical image" begin
    capacity = 70
    workspace = DirectedSimpleCanonicalizationWorkspace(capacity)
    sparse_buffer = DirectedSparseCanonicalizationBuffer(capacity, capacity^2)
    dense_buffer = DirectedCanonicalizationBuffer(capacity)
    cases = (
        (Pair{Int,Int}[], 0, Int[]),
        ([1 => 1, 1 => 2, 1 => 2, 3 => 1], 3, [1, 1, 2]),
        ([i => mod1(i + 1, 12) for i in 1:12], 12, ones(Int, 12)),
        (
            vcat(
                [i => mod1(i + 1, 67) for i in 1:67], [mod1(i + 1, 67) => i for i in 1:67]
            ),
            67,
            ones(Int, 67),
        ),
        ([i => mod1(i + 1, 70) for i in 1:70], 70, [isodd(i) ? 1 : 2 for i in 1:70]),
        # Directed cycles of several lengths and two loops: the root cell holds orbits that
        # are not equivalent, which node invariants and stored automorphisms prune (#240).
        ([i => mod1(3i, 70) for i in 1:70], 70, [isodd(i) ? 1 : 2 for i in 1:70]),
    )
    for (edges, n, colors) in cases, mapping in (collect(1:n), reverse(collect(1:n)))
        relabeled = [mapping[source] => mapping[target] for (source, target) in edges]
        relabeled_colors = zeros(Int, n)
        for vertex in 1:n
            relabeled_colors[mapping[vertex]] = colors[vertex]
        end
        canonicalize_directed_simple!(
            sparse_buffer, workspace, DirectedSparseGCGraph(relabeled, n), relabeled_colors
        )
        canonicalize_directed_simple!(
            dense_buffer,
            workspace,
            DirectedGCGraph(n, _sparse_test_matrix(relabeled, n)),
            relabeled_colors,
        )
        image = canonical_graph(sparse_buffer)
        dense_image = canonical_graph(dense_buffer)
        @test _sparse_test_matrix(
            [
                source => target for source in 1:n for edge in
                image.rows.out_offsets[source]:(image.rows.out_offsets[source + 1] - 1) for
                target in fill(image.rows.out_targets[edge], image.rows.out_weights[edge])
            ],
            n,
        ) == dense_image.multiplicities
        @test canonical_automorphism_order(sparse_buffer) ==
            canonical_automorphism_order(dense_buffer)
        @test all(
            original_vertex(sparse_buffer, canonical_rank(sparse_buffer, vertex)) == vertex
            for vertex in 1:n
        )
        reference = canonicalize_directed_simple!(
            DirectedSparseCanonicalizationBuffer(n, max(length(edges), 1)),
            DirectedSimpleCanonicalizationWorkspace(max(n, 1)),
            DirectedSparseGCGraph(edges, n),
            colors,
        )
        @test canonical_graph(reference) == image
        @test hash(canonical_graph(reference)) == hash(image)
    end
    graph = DirectedSparseGCGraph([1 => 2, 2 => 3, 3 => 1], 3)
    colors = ones(Int, 3)
    canonicalize_directed_simple!(sparse_buffer, workspace, graph, colors)
    allocated = @allocated canonicalize_directed_simple!(
        sparse_buffer, workspace, graph, colors
    )
    @test !iszero(Base.JLOptions().code_coverage) || allocated == 0
    @test_throws ArgumentError canonicalize_directed_simple!(
        DirectedSparseCanonicalizationBuffer(3, 2), workspace, graph, colors
    )
    @test_throws ArgumentError canonicalize_directed_simple!(
        DirectedSparseCanonicalizationBuffer(2, 9), workspace, graph, colors
    )
end

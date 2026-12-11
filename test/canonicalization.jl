using Test
using GraphCombinations
using Random: Random
using StrictModeTest: @test_allocated_zero

function _random_graph(rng, ::Type{G}, n, m, num_colors, num_edge_colors) where {G}
    colors = rand(rng, 1:num_colors, n)
    edges = [(rand(rng, 1:n), rand(rng, 1:n), rand(rng, 1:num_edge_colors)) for _ in 1:m]
    return G(colors, edges)
end

# Canonical form, group order and the witness are invariant under relabeling.
function _check_canonical(rng, g)
    c = canonicalize(g)
    form = canonical_form(g, c)
    @test form == canonical_form(g)
    @test issorted(vertex_colors(form))
    @test canonical_permutation(c)[canonical_rank(c, 1)] == 1
    for _ in 1:3
        p = Random.randperm(rng, num_vertices(g))
        h = relabel(g, p)
        ch = canonicalize(h)
        @test canonical_form(h, ch) == form
        @test group_order(ch) == group_order(c)
        q = isomorphism(g, h)
        @test q !== nothing && relabel(g, q) == h
        @test is_isomorphic(g, h)
    end
    return c
end

@testset "invariance on random graphs" begin
    rng = Random.Xoshiro(7)
    for G in (ColoredGraph, ColoredDiGraph),
        (n, m) in ((1, 0), (5, 6), (12, 20), (30, 45), (70, 90))

        for (num_colors, num_edge_colors) in ((1, 1), (3, 1), (2, 3))
            _check_canonical(rng, _random_graph(rng, G, n, m, num_colors, num_edge_colors))
        end
    end
end

@testset "known group orders" begin
    cycle(n) = ColoredGraph(n, [i => mod1(i + 1, n) for i in 1:n])
    @test group_order(canonicalize(cycle(6))) == 12
    @test group_order(
        canonicalize(ColoredDiGraph(6, [i => mod1(i + 1, 6) for i in 1:6]))
    ) == 6
    complete = ColoredGraph(6, [i => j for i in 1:6 for j in (i + 1):6])
    @test group_order(canonicalize(complete)) == 720
    @test group_order(Int, canonicalize(ColoredGraph([1, 1, 2, 2, 2], []))) == 12
    petersen = ColoredGraph(
        10,
        [
            1 => 2,
            2 => 3,
            3 => 4,
            4 => 5,
            5 => 1,
            1 => 6,
            2 => 7,
            3 => 8,
            4 => 9,
            5 => 10,
            6 => 8,
            8 => 10,
            10 => 7,
            7 => 9,
            9 => 6,
        ],
    )
    @test group_order(canonicalize(petersen)) == 120
    # Edge colors and multiplicities restrict the group.
    @test group_order(canonicalize(ColoredGraph(3, [(1, 2, 1), (2, 3, 2)]))) == 1
    @test group_order(canonicalize(ColoredGraph(3, [(1, 2, 2), (2, 3, 2)]))) == 2
    @test group_order(canonicalize(ColoredGraph(3, [1 => 2, 1 => 2, 2 => 3]))) == 1
    @test has_trivial_automorphisms(canonicalize(ColoredGraph(3, [1 => 2, 1 => 2, 2 => 3])))
    e = canonicalize(ColoredGraph(0, []))
    @test isempty(canonical_permutation(e)) && group_order(e) == 1
end

@testset "non-isomorphic graphs" begin
    c6 = ColoredGraph(6, [i => mod1(i + 1, 6) for i in 1:6])
    two_triangles = ColoredGraph(6, [1 => 2, 2 => 3, 3 => 1, 4 => 5, 5 => 6, 6 => 4])
    @test !is_isomorphic(c6, two_triangles)
    @test isomorphism(c6, two_triangles) === nothing
    @test canonical_form(c6) != canonical_form(two_triangles)
    # Swapping edge colors, or vertex colors, gives a different class.
    @test !is_isomorphic(
        ColoredGraph([1, 2, 1], [(1, 2, 1), (2, 3, 2)]),
        ColoredGraph([2, 1, 1], [(1, 2, 1), (2, 3, 2)]),
    )
    @test !is_isomorphic(ColoredDiGraph(2, [(1, 2, 1)]), ColoredDiGraph(2, [(1, 2, 2)]))
    @test !is_isomorphic(ColoredGraph(2, [1 => 1]), ColoredGraph(2, [1 => 2]))
end

@testset "builder agrees with the graph and does not allocate" begin
    rng = Random.Xoshiro(3)
    ws = CanonicalizationWorkspace()
    b = GraphBuilder{ColoredDiGraph}()
    for _ in 1:20
        g = _random_graph(rng, ColoredDiGraph, 9, 14, 2, 1)
        empty!(b)
        foreach(c -> push_vertex!(b, c), vertex_colors(g))
        foreach(e -> push!(b, e), expanded_edges(g))
        c = canonicalize!(ws, b)
        @test canonical_form(b, c) == canonical_form(g)
        @test group_order(c) == group_order(canonicalize(g))
    end
    colored = GraphBuilder{ColoredGraph}()
    foreach(_ -> push_vertex!(colored), 1:3)
    push!(colored, (1, 2, 1))
    push!(colored, (2, 3, 2))
    @test group_order(canonicalize(colored)) == 1
    canonicalize!(ws, b)
    @test_allocated_zero canonicalize!(ws, b)
end

@testset "group orders beyond Int" begin
    big(n) = factorial(BigInt(n))
    empty21 = ColoredGraph(21, [])
    @test group_order(canonicalize(empty21)) == big(21)
    @test_throws OverflowError group_order(Int, canonicalize(empty21))
    @test !has_trivial_automorphisms(canonicalize(empty21))
    matching = ColoredGraph(42, [2i - 1 => 2i for i in 1:21])
    @test group_order(canonicalize(matching)) == BigInt(2)^21 * big(21)
    complete = ColoredDiGraph(25, [i => j for i in 1:25 for j in 1:25 if i != j])
    @test group_order(canonicalize(complete)) == big(25)
    large = ColoredGraph(80, [])
    @test group_order(canonicalize(large)) == big(80)
    @test group_order(copy(canonicalize!(CanonicalizationWorkspace(), empty21))) == big(21)
    # The rerouted form is still canonical.
    rng = Random.Xoshiro(11)
    form = canonical_form(matching)
    for _ in 1:3
        @test canonical_form(relabel(matching, Random.randperm(rng, 42))) == form
    end
end

@testset "disconnected graphs go by components" begin
    triangle_pair = ColoredGraph(6, [1 => 2, 2 => 3, 3 => 1, 4 => 5, 5 => 6, 6 => 4])
    @test group_order(canonicalize(triangle_pair)) == 72
    mixed = ColoredGraph([2, 1, 1, 2, 1], [1 => 2, 4 => 5])
    form = canonical_form(mixed)
    @test vertex_colors(form) == [1, 1, 1, 2, 2]
    @test group_order(canonicalize(mixed)) == 2
    rng = Random.Xoshiro(5)
    for _ in 1:20
        g = _random_graph(rng, ColoredDiGraph, 15, 6, 2, 2)
        _check_canonical(rng, g)
    end
    # Many identical components and isolated vertices.
    stars = ColoredGraph(40, [(5k + 1) => (5k + j) for k in 0:7 for j in 2:5])
    @test group_order(canonicalize(stars)) == factorial(big(4))^8 * factorial(big(8))
    ws = CanonicalizationWorkspace()
    b = GraphBuilder{ColoredGraph}()
    foreach(c -> push_vertex!(b, c), [1, 2, 1, 2, 3])
    push!(b, 1 => 2)
    push!(b, 3 => 4)
    canonicalize!(ws, b)
    @test group_order(Int, canonicalize!(ws, b)) == 2
    @test_allocated_zero canonicalize!(ws, b)
end

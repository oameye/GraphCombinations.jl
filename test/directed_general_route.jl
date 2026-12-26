using Random: Xoshiro, randperm

# The general route of `canonicalize_directed_simple!`: graphs with more than 64 vertices or
# with repeated edges. Each case checks that the image is invariant under relabeling, that the
# witness maps the graph onto the image, that sparse and dense input agree, and the
# automorphism order.

function _general_route_image(edges, n, colors; sparse=false)
    graph = sparse ? DirectedSparseGCGraph(edges, n) : DirectedGCGraph(edges, n)
    buffer = DirectedCanonicalizationBuffer(n)
    workspace = DirectedSimpleCanonicalizationWorkspace(n)
    canonicalize_directed_simple!(buffer, workspace, graph, colors)
    return buffer
end

function _general_route_check(edges, n, colors, order)
    buffer = _general_route_image(edges, n, colors)
    image = canonical_graph(buffer)
    @test canonical_automorphism_order(buffer) == order
    # The witness relabels the graph onto its image.
    relabeled = DirectedGCGraph(
        [canonical_rank(buffer, s) => canonical_rank(buffer, t) for (s, t) in edges], n
    )
    @test relabeled == image
    @test canonical_graph(_general_route_image(edges, n, colors; sparse=true)) == image
    rng = Xoshiro(n)
    for _ in 1:2
        permutation = randperm(rng, n)
        moved = [permutation[s] => permutation[t] for (s, t) in edges]
        moved_colors = similar(colors)
        moved_colors[permutation] = colors
        other = _general_route_image(moved, n, moved_colors)
        @test canonical_graph(other) == image
        @test canonical_automorphism_order(other) == order
    end
    return nothing
end

bidirected(edges) = vcat(edges, [t => s for (s, t) in edges])

@testset "dense random digraph: large splitters counted by bits" begin
    rng = Xoshiro(70)
    edges = [s => t for s in 1:70 for t in 1:70 if s != t && rand(rng) < 0.3]
    _general_route_check(edges, 70, ones(Int, 70), 1)
end

@testset "rook graph 9x9: bit twins and bit automorphisms" begin
    vertex(a, b) = (a - 1) * 9 + b
    edges = vec([
        vertex(a, b) => vertex(c, d) for
        a in 1:9, b in 1:9, c in 1:9, d in 1:9 if (a == c) ⊻ (b == d)
    ])
    _general_route_check(edges, 81, ones(Int, 81), 2 * factorial(9)^2)
end

@testset "Paley graph 73" begin
    residues = Set(mod(x^2, 73) for x in 1:72)
    edges = [i => j for i in 1:73 for j in 1:73 if i != j && mod(j - i, 73) in residues]
    _general_route_check(edges, 73, ones(Int, 73), 73 * 36)
end

@testset "Paley graph 73 with doubled edges: sparse leaf comparison" begin
    residues = Set(mod(x^2, 73) for x in 1:72)
    edges = [i => j for i in 1:73 for j in 1:73 if i != j && mod(j - i, 73) in residues]
    _general_route_check(repeat(edges, 2), 73, ones(Int, 73), 73 * 36)
end

@testset "union of directed cycles with parity colors (#240)" begin
    edges = [i => mod1(3i, 70) for i in 1:70]
    colors = [isodd(i) ? 1 : 2 for i in 1:70]
    _general_route_check(edges, 70, colors, 47775744)
end

@testset "repeated edges: 4x4 rook graph next to the Shrikhande graph" begin
    # Both strongly regular with parameters (16, 6, 2, 2): their leaves agree on every
    # refinement invariant and differ only when compared.
    cayley(steps, offset) = [
        offset + 4a + b + 1 => offset + 4mod(a + x, 4) + mod(b + y, 4) + 1 for a in 0:3
        for b in 0:3 for (x, y) in steps
    ]
    rook = cayley([(x, 0) for x in 1:3] ∪ [(0, y) for y in 1:3], 0)
    shrikhande = cayley([(1, 0), (3, 0), (0, 1), (0, 3), (1, 1), (3, 3)], 16)
    _general_route_check(repeat(vcat(rook, shrikhande), 2), 32, ones(Int, 32), 1152 * 192)
end

@testset "repeated edges on a union of directed cycles" begin
    # Every edge doubled: rows without bits.
    edges = repeat([i => mod1(3i, 70) for i in 1:70], 2)
    colors = [isodd(i) ? 1 : 2 for i in 1:70]
    _general_route_check(edges, 70, colors, 47775744)
end

@testset "repeated edges: directed twins tested by rows" begin
    # Ten exact twins between a source and a sink, joined by doubled edges, and a directed
    # 5-cycle entered from the sink, which fixes it.
    edges = Pair{Int,Int}[]
    for twin in 2:11
        append!(edges, [1 => twin, 1 => twin, twin => 12])
    end
    append!(edges, [12 => 13, 13 => 14, 14 => 15, 15 => 16, 16 => 17, 17 => 13])
    _general_route_check(edges, 17, ones(Int, 17), factorial(10))
end

@testset "agreement with the reference kernel" begin
    rng = Xoshiro(66)
    for trial in 1:6
        n = 65 + trial
        edges = [s => t for s in 1:n for t in 1:n if s != t && rand(rng) < 0.08]
        trial > 3 && append!(edges, edges[1:5])
        colors = rand(rng, 1:2, n)
        buffer = _general_route_image(edges, n, colors)
        reference = DirectedCanonicalizationBuffer(n)
        canonicalize_directed!(
            reference,
            DirectedCanonicalizationWorkspace(n),
            DirectedGCGraph(edges, n),
            colors,
        )
        @test canonical_automorphism_order(buffer) ==
            canonical_automorphism_order(reference)
    end
end

@testset "packed 128-vertex boundary: loops, twins, and leaf comparison" begin
    rng = Xoshiro(128)
    sym_edges = bidirected([
        s => t for s in 1:128 for t in (s + 1):128 if rand(rng) < 0.08
    ])
    append!(sym_edges, [v => v for v in 1:5:128])
    _general_route_check(sym_edges, 128, [mod1(v, 4) for v in 1:128], 1)

    dir_edges = [s => t for s in 1:96 for t in 1:96 if s != t && rand(rng) < 0.12]
    append!(dir_edges, [v => v for v in 1:4:96])
    _general_route_check(dir_edges, 96, [mod1(v, 3) for v in 1:96], 1)

    # Directed graph with 6 exact twins in the upper 64-bit word (vertices 65..70).
    twin_edges = [i => mod1(i + 1, 64) for i in 1:64]
    for twin in 65:70
        push!(twin_edges, 1 => twin)
        push!(twin_edges, twin => 2)
    end
    _general_route_check(twin_edges, 70, ones(Int, 70), factorial(6))

    # Strongly regular rook-4 + Shrikhande shifted to 68 vertices (forces unequal leaf compare).
    cayley(steps, offset) = [
        offset + 4a + b + 1 => offset + 4mod(a + x, 4) + mod(b + y, 4) + 1 for a in 0:3
        for b in 0:3 for (x, y) in steps
    ]
    rook = cayley([(x, 0) for x in 1:3] ∪ [(0, y) for y in 1:3], 0)
    shrikhande = cayley([(1, 0), (3, 0), (0, 1), (0, 3), (1, 1), (3, 3)], 16)
    tail = [i => i + 1 for i in 33:67]
    _general_route_check(vcat(rook, shrikhande, tail), 68, ones(Int, 68), 1152 * 192)
end

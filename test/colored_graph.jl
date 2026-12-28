using Test
using GraphCombinations
using Graphs: Graphs

@testset "normalization and equality" begin
    g = ColoredDiGraph([1, 1, 2], [(1, 2), 1 => 2, (1, 2, 2), (2, 3, 1)])
    @test num_vertices(g) == 3
    @test num_edges(g) == 4
    @test multiplicity(g, 1, 2) == 3
    @test multiplicity(g, 1, 2, 1) == 2
    @test multiplicity(g, 1, 2, 2) == 1
    @test multiplicity(g, 2, 1) == 0
    @test edge_entries(g) == [
        (src=1, dst=2, color=1, multiplicity=2),
        (src=1, dst=2, color=2, multiplicity=1),
        (src=2, dst=3, color=1, multiplicity=1),
    ]
    @test expanded_edges(g) == [(1, 2, 1), (1, 2, 1), (1, 2, 2), (2, 3, 1)]
    h = ColoredDiGraph([1, 1, 2], [(2, 3, 1), (1, 2, 2), 1 => 2, 1 => 2])
    @test g == h && hash(g) == hash(h)
    @test g != ColoredDiGraph([1, 2, 2], expanded_edges(g))
    @test Dict(g => 1)[h] == 1

    u = ColoredGraph(3, [2 => 1, 1 => 2, 3 => 3])
    @test multiplicity(u, 1, 2) == multiplicity(u, 2, 1) == 2
    @test multiplicity(u, 3, 3) == 1
    @test num_edges(u) == 3
    @test all(e -> e.src <= e.dst, edge_entries(u))
    @test vertex_colors(u) == [1, 1, 1]
    @test vertex_color(g, 3) == 2
end

@testset "matrix constructor" begin
    A = [0 2 0; 2 1 1; 0 1 0]
    u = ColoredGraph(A, [1, 2, 1])
    @test multiplicity(u, 1, 2) == 2
    @test multiplicity(u, 2, 2) == 1
    @test num_edges(u) == 4
    @test u == ColoredGraph([1, 2, 1], [1 => 2, 2 => 1, 2 => 2, 3 => 2])
    @test_throws ArgumentError ColoredGraph([0 1; 0 0])
    d = ColoredDiGraph([0 1; 0 0])
    @test multiplicity(d, 1, 2) == 1 && multiplicity(d, 2, 1) == 0
end

@testset "relabel, isless, empty graph" begin
    g = ColoredDiGraph([1, 2, 3], [(1, 2), (2, 3, 2)])
    h = relabel(g, [3, 1, 2])
    @test vertex_colors(h) == [3, 1, 2]
    @test multiplicity(h, 2, 3) == 1
    @test multiplicity(h, 3, 1, 2) == 1
    @test relabel(h, invperm([3, 1, 2])) == g
    @test_throws ArgumentError relabel(g, [1, 1, 2])
    @test ColoredGraph(2, []) < ColoredGraph(3, [])
    @test ColoredGraph(2, [1 => 2]) < ColoredGraph(2, [1 => 2, 1 => 2])
    @test sort([ColoredGraph(2, [1 => 1]), ColoredGraph(2, [1 => 2])]) ==
        [ColoredGraph(2, [1 => 1]), ColoredGraph(2, [1 => 2])]
    e = ColoredGraph(0, [])
    @test num_vertices(e) == 0 && num_edges(e) == 0 && isempty(edge_entries(e))
    @test_throws ArgumentError ColoredGraph(2, [1 => 3])
    @test_throws ArgumentError ColoredGraph(2, ["a"])
end

@testset "builder" begin
    b = GraphBuilder{ColoredDiGraph}()
    @test num_vertices(b) == 0 && num_edges(b) == 0 && isempty(vertex_colors(b))
    @test push_vertex!(b) == 1
    @test push_vertex!(b, 2) == 2
    push!(b, 1 => 2)
    push!(b, (2, 1, 3))
    @test num_vertices(b) == 2
    @test num_edges(b) == 2
    @test vertex_colors(b) == [1, 2]
    @test vertex_color(b, 1) == 1 && vertex_color(b, 2) == 2
    @test_throws ArgumentError push!(b, 1 => 3)
    set_vertex_color!(b, 1, 5)
    @test vertex_color(b, 1) == 5 && vertex_colors(b) == [5, 2]
    g = ColoredDiGraph(b)
    @test g == ColoredDiGraph([5, 2], [1 => 2, (2, 1, 3)])
    empty!(b)
    @test num_vertices(b) == 0 && num_edges(b) == 0
    push_vertex!(b)
    @test ColoredDiGraph(b) == ColoredDiGraph(1, [])
    @test g == ColoredDiGraph([5, 2], [1 => 2, (2, 1, 3)])  # the snapshot is independent
end

@testset "show" begin
    g = ColoredDiGraph([1, 2], [(1, 2), (1, 2), (2, 1, 2)])
    @test sprint(show, g) == "ColoredDiGraph(2 vertices, 3 edges, 2 colors)"
    @test sprint(show, ColoredGraph(1, Pair{Int,Int}[])) ==
        "ColoredGraph(1 vertex, 0 edges, 1 color)"
    @test occursin("1 -> 2 ×2", sprint(show, MIME"text/plain"(), g))
    @test occursin("(edge color 2)", sprint(show, MIME"text/plain"(), g))
end

@testset "Graphs.jl conversions" begin
    s = Graphs.cycle_graph(4)
    u = ColoredGraph(s, [1, 2, 1, 2])
    @test num_edges(u) == 4 && vertex_colors(u) == [1, 2, 1, 2]
    @test Graphs.SimpleGraph(u) == s
    @test_throws ArgumentError ColoredGraph(Graphs.cycle_digraph(3))
    d = ColoredDiGraph(Graphs.cycle_digraph(3))
    @test Graphs.SimpleDiGraph(d) == Graphs.cycle_digraph(3)
    @test num_edges(ColoredDiGraph(s)) == 8
    @test_throws ArgumentError Graphs.SimpleGraph(ColoredGraph(2, [1 => 2, 1 => 2]))
    @test_throws ArgumentError Graphs.SimpleGraph(ColoredGraph(2, [(1, 2, 2)]))
end

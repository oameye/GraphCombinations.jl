```@meta
CurrentModule = GraphCombinations
CollapsedDocStrings = true
```

# Graphs and builders

A graph in this package has vertices and edges, and both can have colors. Two vertices can only be
exchanged by a symmetry if they have the same color, and the same holds for edges. What a color
means is up to you: a chemical element, the type of a bond, or a point that has to stay fixed.

## Colored graphs and digraphs

We make a graph with three vertices of different colors. Two edges may join the same vertices, and
an edge may start and end at the same vertex:

```@example graphs
using GraphCombinations

g = ColoredGraph([1, 2, 3], [1 => 3, 1 => 3, 2 => 3, 3 => 3])
```

[`ColoredDiGraph`](@ref) does the same for edges with a direction. An edge gets a color if you
write it as `(from, to, color)`.

```@docs
ColoredMultigraph
ColoredGraph
ColoredDiGraph
```

## Reading a graph

A graph cannot be changed after it is made, but you can ask for its parts. The double edge counts
as two edges:

```@example graphs
num_edges(g)
```

[`edge_entries`](@ref) lists every edge once and tells how often it appears:

```@example graphs
edge_entries(g)
```

```@docs
num_vertices
num_edges
vertex_colors(::ColoredMultigraph)
vertex_color
edge_entries
expanded_edges
multiplicity
```

## Relabeling

[`relabel`](@ref) changes the numbers of the vertices. The list says which old vertex comes first,
which one second, and so on:

```@example graphs
relabel(g, [3, 1, 2])
```

```@docs
relabel
```

## Builders

If you need very many graphs one after the other, making a new one each time is slow. A
[`GraphBuilder`](@ref) can be emptied and filled again, and it keeps its memory:

```@example graphs
builder = GraphBuilder{ColoredGraph}()
for color in [1, 2, 3]
    push_vertex!(builder, color)
end
for edge in [1 => 3, 1 => 3, 2 => 3, 3 => 3]
    push!(builder, edge)
end
ColoredGraph(builder) == g
```

[Workspaces and performance](@ref) shows how to use it in a loop.

```@docs
GraphBuilder
push_vertex!
set_vertex_color!
```

## Graphs from `Graphs.jl`

You can also use the graphs of `Graphs.jl` directly:

```@example graphs
using Graphs

is_isomorphic(path_graph(4), SimpleGraph(ColoredGraph(4, [2 => 1, 1 => 3, 3 => 4])))
```

`ColoredGraph(g)` and `ColoredDiGraph(g)` convert any [`Graphs.AbstractGraph`](@extref), and
[`Graphs.SimpleGraph`](@extref Graphs.SimpleGraphs.SimpleGraph) and
[`Graphs.SimpleDiGraph`](@extref Graphs.SimpleGraphs.SimpleDiGraph) convert back. If you want colors
too, pass them as a second argument.

`Graphs.jl` has its own functions to compare graphs, in `Graphs.Experimental`. They let you choose
the algorithm, and [`GraphCombinationsAlg`](@ref) selects this package:

```@example graphs
wide, tall = grid([2, 3]), grid([3, 2])
Graphs.Experimental.has_isomorph(wide, tall, GraphCombinationsAlg())
```

```@docs
GraphCombinationsAlg
```

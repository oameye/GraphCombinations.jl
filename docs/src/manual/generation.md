```@meta
CurrentModule = GraphCombinations
CollapsedDocStrings = true
```

# Generating graphs

How many different graphs are there with five vertices? If you write down all of them and remove the
duplicates, you soon have far too many. This package builds the graphs step by step and
drops duplicates along the way, a method called canonical augmentation [McKay1998](@cite). You get one
graph from each isomorphism class.

## Simple, bipartite, and multigraph generation

You first describe the graphs you want, and then generate them. There are 21 connected graphs with
five vertices:

```@example gen
using GraphCombinations

length(generate_graphs(SimpleGraphs(5)))
```

You can restrict them further. With `min_girth=4` there are no triangles:

```@example gen
length(generate_graphs(SimpleGraphs(5; min_girth=4)))
```

With `forbidden` you can exclude any other pattern, for example squares:

```@example gen
square = ColoredGraph(4, [1 => 2, 2 => 3, 3 => 4, 4 => 1])
no_square = EmbeddingPattern(square; induced=false)
length(generate_graphs(SimpleGraphs(5; forbidden=[no_square])))
```

Only connected graphs are generated, unless you pass `connectivity=AnyConnectivity`.

If there are too many graphs to keep in memory, use [`foreach_graph`](@ref). It hands you one graph
at a time.

```@docs
generate_graphs
foreach_graph
GeneratedGraph
Connectivity
SimpleGraphs
BipartiteGraphs
Multigraphs
```

## Edge colors and directions

There are similar problems for graphs with colored edges and for directed graphs. A tournament, for
example, has one arrow between every two vertices, like a competition where everybody plays everybody
once. With four players there are four possible outcomes:

```@example gen
length(generate_graphs(Tournaments(4)))
```

```@docs
EdgeColoredGraphs
SimpleDiGraphs
OrientedGraphs
Tournaments
```

## Degree histograms

You can also prescribe how many edges meet at each vertex, the degree. This is what you need for
Feynman diagrams. A [`DegreeHistogram`](@ref) says how many vertices there are of degree 1, 2, 3 and
so on. Here we ask for two vertices of degree 1 and two of degree 4:

```@example gen
problem = DegreeHistogram([2, 0, 0, 2])
length(generate_graphs(problem))
```

The vertices of degree 1 are the external points of a diagram. Each of them has a color of its own,
so they are never exchanged. [Feynman diagrams of ``\phi^4`` theory](../examples/phi_four_topologies.md)
draws these graphs.

```@docs
DegreeHistogram
```

## Degree sequences

With a [`DegreeSequence`](@ref) you choose the degree and the color of each vertex yourself. The
histogram above is the same as this:

```@example gen
sequence = DegreeSequence([1, 1, 4, 4], [1, 2, 3, 3])
length(generate_graphs(sequence))
```

You can also say which colors may be joined by an edge. If the vertices of color 3 may not be
joined to each other or to themselves, there is nothing left, because eight ends of edges have only
two partners:

```@example gen
allowed = [true true true; true true true; true true false]
length(generate_graphs(DegreeSequence([1, 1, 4, 4], [1, 2, 3, 3], allowed)))
```

```@docs
AbstractDegreeProblem
DegreeSequence
AllPairs
vertex_colors(::DegreeSequence)
vertex_degrees(::DegreeSequence)
total_degree(::DegreeSequence)
allowed_pairs
allowed_loops
```

## Port matchings

For directed graphs, a [`PortMatching`](@ref) says how many arrows start and end at each vertex. The
places where they start and end are called ports. We take three vertices, with one arrow starting and
one ending at each:

```@example gen
ports = PortMatching(ones(Int, 3, 1), ones(Int, 3, 1))
results = generate_graphs(ports; connectivity=AnyConnectivity)
length(results)
```

The three graphs are a ring of three, a ring of two with a loop, and three loops. Each
result has a weight, the number of ways to connect the ports that lead to this graph:

```@example gen
[r.weight for r in results]
```

Together these are all ``3! = 6`` ways. [Weights and transports](@ref) continues from here.

```@docs
PortMatching
source_ports
target_ports
UndirectedPortMatching
vertex_ports
```

## Structural constraints and edge connectivity

Often you only want graphs that do not fall apart when you cut an edge. We take four vertices of
degree 4:

```@example gen
vacuum = DegreeHistogram([0, 0, 0, 4])
length(generate_graphs(vacuum))
```

Only two of them are 3-edge-connected, so that they stay in one piece if you cut any two edges:

```@example gen
length(generate_graphs(vacuum; min_edge_connectivity=3))
```

You can collect such conditions in a [`GraphConstraints`](@ref) and use them for several problems.
The functions below also test graphs that you already have.

```@docs
GraphConstraints
AutoBoundary
PruningScratch
is_bridge_free
is_2edge_connected
is_3edge_connected
satisfies_constraints
```

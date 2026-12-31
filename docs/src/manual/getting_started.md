```@meta
CurrentModule = GraphCombinations
CollapsedDocStrings = true
```

# Getting started

The same graph can be written down in many ways, because the numbering of its vertices is
arbitrary. This package answers four questions about graphs that do not depend on the
numbering:

1. Are two graphs the same?
2. Which symmetries does a graph have?
3. Does a graph contain a smaller one?
4. Which graphs are there of a given kind?

This page goes through them with one small example.

## Are two graphs the same?

We take a graph that looks like a house. The first list has the colors of the vertices: the roof
has color 2 and the other vertices have color 1. The second list has the edges.

```@example start
using GraphCombinations

house = ColoredGraph([2, 1, 1, 1, 1], [1 => 2, 1 => 3, 2 => 3, 2 => 4, 3 => 5, 4 => 5])
```

[`relabel`](@ref) gives the vertices other numbers:

```@example start
renumbered = relabel(house, [3, 5, 1, 4, 2])
```

The list of edges is different now, but it is still the same house. To see this, we bring both
graphs into a standard numbering, the canonical form. Two graphs are the same, or
isomorphic, exactly when their canonical forms are equal:

```@example start
canonical_form(house) == canonical_form(renumbered)
```

## Which symmetries does it have?

The symmetries of a graph form its automorphism group. The house looks the same in a mirror.
Together with the identity, this makes two symmetries:

```@example start
symmetries = automorphism_group(house)
group_order(symmetries)
```

The mirror exchanges vertices 2 and 3, and vertices 4 and 5. The roof stays where it is. Vertices
that can be exchanged form an orbit:

```@example start
vertex_orbits(symmetries)
```

## Does it contain a smaller graph?

We look for a triangle that has the roof as one of its corners:

```@example start
triangle = ColoredGraph([2, 1, 1], [1 => 2, 2 => 3, 3 => 1])
found, vertices = find_embedding(triangle, renumbered)
```

There is one. Its corners are the vertices 3, 1 and 5 of the renumbered house.

## Which graphs are there?

[`generate_graphs`](@ref) lists all graphs of a given kind, each of them once. For example, there
are six connected graphs with four vertices:

```@example start
graphs = sort(generate_graphs(SimpleGraphs(4)); by=num_edges)
length(graphs)
```

We draw them with a small helper function from the examples:

```@example start
include(joinpath(pkgdir(GraphCombinations), "examples", "utils", "draw_graphs.jl"))

draw_graphs(
    graphs;
    titles=["$(num_edges(g)) edges" for g in graphs],
    positions=fill(on_circle(4), 6),
    columns=3,
)
```

## Where to go next

Each of the four questions has its own page: [Canonical forms and isomorphism](@ref),
[Automorphism groups](@ref), [Subgraph matching](@ref) and [Generating graphs](@ref). How to build
graphs is explained in [Graphs and builders](@ref). If you have millions of graphs, have a look at
[Workspaces and performance](@ref).

```@docs
GraphCombinations
```

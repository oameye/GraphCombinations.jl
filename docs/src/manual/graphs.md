```@meta
CurrentModule = GraphCombinations
```

# Graphs and builders

Every graph in the package is a value: a list of vertex colors and a multiset of colored edges. A color is a label that symmetries must respect. In a Feynman diagram, external legs get colors of their own so that no relabeling exchanges them, and edge colors can carry propagator types. Parallel edges and loops are ordinary edges of multiplicity larger than one.

```@docs
ColoredMultigraph
ColoredGraph
ColoredDiGraph
```

We build the ``\phi^4`` tadpole of [Getting started](@ref) by hand: two legs of distinct colors attached to one vertex that carries a loop.

```@example graphs
using GraphCombinations

g = ColoredGraph([1, 2, 3], [1 => 3, 2 => 3, 3 => 3])
```

## Reading a graph

The accessors read the graph back without exposing its storage layout. Distinct edges come once with their multiplicity, which is the natural form for counting, and expanded edges repeat them, which is the natural form for drawing.

```@docs
num_vertices
num_edges
vertex_colors(::ColoredMultigraph)
vertex_color
edge_entries
expanded_edges
multiplicity
```

```@example graphs
num_edges(g), multiplicity(g, 3, 3), edge_entries(g)
```

## Relabeling

Symmetries act on graphs by moving vertices. [`relabel`](@ref) is that action, and the canonical forms and automorphisms of the next pages are all stated in terms of it.

```@docs
relabel
```

```@example graphs
relabel(g, [3, 1, 2])
```

## Builders

A graph value is immutable, which suits results and keys of dictionaries. Code that canonicalizes millions of small graphs needs the opposite: one buffer, refilled for every graph. A [`GraphBuilder`](@ref) is that buffer, and [Workspaces and performance](@ref) uses it.

```@docs
GraphBuilder
push_vertex!
set_vertex_color!
```

```@example graphs
b = GraphBuilder{ColoredGraph}()
foreach(color -> push_vertex!(b, color), [1, 2, 3])
foreach(edge -> push!(b, edge), [1 => 3, 2 => 3, 3 => 3])
ColoredGraph(b) == g
```

## Interoperability with Graphs.jl

When `Graphs.jl` is loaded, `ColoredGraph(g[, colors])` and `ColoredDiGraph(g[, colors])`
convert from `Graphs.AbstractGraph`, and `Graphs.SimpleGraph(g)` / `Graphs.SimpleDiGraph(g)`
convert simple graphs back. The canonicalization and symmetry verbs (`canonicalize`,
`canonicalize!`, `canonical_form`, `canonical_hash128`, `canonical_hash128!`, `is_isomorphic`,
`is_isomorphic!`, `isomorphism`, `isomorphism!`, `automorphism_group`, `automorphism_group!`,
`canonicalize_with_group`, and `canonicalize_with_group!`) accept `Graphs.SimpleGraph` and
`Graphs.SimpleDiGraph` directly (with optional vertex color vectors), loading their adjacency
lists into a [`CanonicalizationWorkspace`](@ref) without allocating on warmed calls.
`canonical_form` is specialized for `Graphs.SimpleGraph` and `Graphs.SimpleDiGraph`, while the
other non-mutating verbs (including [`count_embeddings`](@ref), [`has_embedding`](@ref),
[`find_embedding`](@ref), and [`foreach_embedding`](@ref)) also provide fallback methods on
any `Graphs.AbstractGraph` subtype via automatic conversion to `ColoredGraph`/`ColoredDiGraph`.

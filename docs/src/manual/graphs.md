```@meta
CurrentModule = GraphCombinations
```

# Graphs and builders

Every graph in `GraphCombinations.jl` is an immutable value consisting of a list of vertex
colors and a multiset of colored edges. Vertex and edge colors specify which elements a
symmetry may exchange: chemical elements, qubit roles, boundary ports, or bond types.
Parallel edges and self-loops are first-class edges with multiplicity greater than one.

```@contents
Pages = ["graphs.md"]
Depth = 2:3
```

## Colored graphs and digraphs

We construct a small colored multigraph with three vertices (colors `1`, `2`, and `3`), a
parallel edge between vertices `1` and `3`, and a self-loop on vertex `3`:

```@example graphs
using GraphCombinations

g = ColoredGraph([1, 2, 3], [1 => 3, 1 => 3, 2 => 3, 3 => 3])
```

```@docs
ColoredMultigraph
ColoredGraph
ColoredDiGraph
```

## Reading a graph

Accessors inspect vertices, colors, and edges without exposing internal CSR storage.
[`edge_entries`](@ref) lists each distinct `(u, v, color)` once with its multiplicity, while
[`expanded_edges`](@ref) repeats parallel edges for iteration or plotting:

```@example graphs
num_edges(g), multiplicity(g, 1, 3), edge_entries(g)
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

Permutations act on graphs by moving vertex labels via [`relabel`](@ref). Canonical forms
and automorphisms on the following pages are defined directly in terms of this action, and
`relabel` applies the same pullback action to [`AutomorphismGroup`](@ref) and
[`PermutationBSGS`](@ref) values (see [Automorphism groups](@ref)):

```@example graphs
relabel(g, [3, 1, 2])
```

```@docs
relabel
```

## Builders

Immutable graph values suit dictionary keys and return values, whereas hot loops that
canonicalize millions of small graphs benefit from refilling a single mutable
[`GraphBuilder`](@ref) (see [Workspaces and performance](@ref)):

```@example graphs
b = GraphBuilder{ColoredGraph}()
foreach(color -> push_vertex!(b, color), [1, 2, 3])
foreach(edge -> push!(b, edge), [1 => 3, 1 => 3, 2 => 3, 3 => 3])
ColoredGraph(b) == g
```

```@docs
GraphBuilder
push_vertex!
set_vertex_color!
```

## Interoperability with `Graphs.jl`

When `Graphs.jl` is loaded, [`ColoredGraph`](@ref) and [`ColoredDiGraph`](@ref) convert
directly from any [`Graphs.AbstractGraph`](@extref) (with optional vertex colors), and
[`Graphs.SimpleGraph`](@extref Graphs.SimpleGraphs.SimpleGraph) / [`Graphs.SimpleDiGraph`](@extref Graphs.SimpleGraphs.SimpleDiGraph) convert simple graphs
back.

All canonicalization, hashing, isomorphism, and automorphism verbs accept
[`Graphs.SimpleGraph`](@extref Graphs.SimpleGraphs.SimpleGraph) and [`Graphs.SimpleDiGraph`](@extref Graphs.SimpleGraphs.SimpleDiGraph) directly (with optional
vertex color vectors). The mutating `!` workspace verbs ([`canonicalize!`](@ref),
[`canonical_hash128!`](@ref), [`is_isomorphic!`](@ref), [`isomorphism!`](@ref),
[`automorphism_group!`](@ref), and [`canonicalize_with_group!`](@ref)) load adjacency lists
directly into a [`CanonicalizationWorkspace`](@ref) with `0 B` warmed allocations, while the
non-mutating convenience verbs and [`canonical_form`](@ref) allocate fresh return values.
All non-mutating verbs, including the [Subgraph matching](@ref) API ([`has_embedding`](@ref),
[`find_embedding`](@ref), [`count_embeddings`](@ref), and [`foreach_embedding`](@ref)), also
work on arbitrary [`Graphs.AbstractGraph`](@extref) subtypes:

```@example graphs
using Graphs

sg = path_graph(4)
ws = CanonicalizationWorkspace()
canonical_hash128!(ws, sg) == canonical_hash128(ColoredGraph(sg)),
has_embedding(path_graph(3), sg)
```

For drop-in use with `Graphs.Experimental`, pass [`GraphCombinationsAlg`](@ref) as the
algorithm argument to any of the nine `Graphs.Experimental` isomorphism and
subgraph-isomorphism functions:

```@example graphs
alg = GraphCombinationsAlg()
(
    iso=Graphs.Experimental.has_isomorph(grid([2, 3]), grid([3, 2]), alg),
    aut_count=Graphs.Experimental.count_isomorph(complete_graph(12), complete_graph(12), alg),
    sub=Graphs.Experimental.has_subgraphisomorph(complete_graph(5), cycle_graph(4), alg),
    ind=Graphs.Experimental.has_induced_subgraphisomorph(complete_graph(5), cycle_graph(4), alg),
)
```

```@docs
GraphCombinationsAlg
```

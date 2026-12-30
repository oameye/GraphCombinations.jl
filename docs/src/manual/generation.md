```@meta
CurrentModule = GraphCombinations
CollapsedDocStrings = true
```

# Generating graphs

`GraphCombinations.jl` enumerates non-isomorphic graphs directly without generating all
labeled graphs and deduplicating afterward. Two families of problem descriptions cover
global structural bounds (vertex-augmentation canonical construction paths
[McKay1998](@cite) via [`SimpleGraphs`](@ref), [`BipartiteGraphs`](@ref),
[`Multigraphs`](@ref), [`EdgeColoredGraphs`](@ref), [`SimpleDiGraphs`](@ref),
[`OrientedGraphs`](@ref), and [`Tournaments`](@ref)) and
prescribed vertex degrees or typed ports (edge-by-edge canonical generation via
[`DegreeHistogram`](@ref), [`DegreeSequence`](@ref), [`PortMatching`](@ref), and
[`UndirectedPortMatching`](@ref)).

```@contents
Pages = ["generation.md"]
Depth = 2:3
```

## Simple, bipartite, and multigraph generation

When only vertex counts, degree or edge bounds, girth, color admissibility, or hereditary
forbidden subgraphs are prescribed, [`SimpleGraphs`](@ref), [`BipartiteGraphs`](@ref), and
[`Multigraphs`](@ref) stream isomorphism classes in ``O(\text{depth})`` memory via
[`foreach_graph`](@ref) or collect them with [`generate_graphs`](@ref), with optional
multithreading and sharding. Passing `forbidden` (either [`ColoredGraph`](@ref)s for
induced exclusion or [`EmbeddingPattern`](@ref)s for induced or monomorphic exclusion)
prunes forbidden patterns in-flight as vertices are added:

```@example gen
using GraphCombinations

c4 = ColoredGraph(4, [1 => 2, 2 => 3, 3 => 4, 4 => 1])
length(generate_graphs(SimpleGraphs(5; min_girth=4))),
length(generate_graphs(SimpleGraphs(8; connectivity=AnyConnectivity, forbidden=[EmbeddingPattern(c4; induced=false)]))),
length(generate_graphs(BipartiteGraphs(3, 3; edges=5:7)))
```

```@docs
generate_graphs
foreach_graph
GeneratedGraph
Connectivity
SimpleGraphs
BipartiteGraphs
Multigraphs
```

## Edge-colored graphs, directed graphs, and tournaments

[`EdgeColoredGraphs`](@ref) decorates simple graphs with edge colors in `1:num_edge_colors`
modulo the graph's automorphism group, with optional `edge_color_symmetry=true` to quotient
out permutations of the edge colors as well. For simple loopless directed graphs,
[`SimpleDiGraphs`](@ref) allows arbitrary arc pairs, [`OrientedGraphs`](@ref) forbids
antiparallel 2-cycles, and [`Tournaments`](@ref) enumerates complete orientations via
dedicated vertex-by-vertex canonical augmentation:

```@example gen
(
    colored_k5=length(generate_graphs(EdgeColoredGraphs(5, 2; edges=10, connectivity=AnyConnectivity))),
    colorblind_k5=length(generate_graphs(EdgeColoredGraphs(5, 2; edges=10, connectivity=AnyConnectivity, edge_color_symmetry=true))),
    digraphs_4=length(generate_graphs(SimpleDiGraphs(4; connectivity=AnyConnectivity))),
    oriented_5=length(generate_graphs(OrientedGraphs(5; connectivity=AnyConnectivity))),
    tournaments_6=length(generate_graphs(Tournaments(6))),
)
```

```@docs
EdgeColoredGraphs
SimpleDiGraphs
OrientedGraphs
Tournaments
```

## Degree histograms

A [`DegreeHistogram`](@ref) prescribes the count of vertices of each degree, keeping every
degree-1 boundary vertex distinguishable by assigning it a unique vertex color. With two
degree-1 vertices and two degree-4 vertices, there are three connected multigraph
topologies; dropping connectivity adds the disconnected ones:

```@example gen
p = DegreeHistogram([2, 0, 0, 2])
length(generate_graphs(p)), length(generate_graphs(p; connectivity=AnyConnectivity))
```

```@docs
DegreeHistogram
```

## Degree sequences

When vertices of the same degree must remain distinguishable, [`DegreeSequence`](@ref) pairs
each vertex's degree with an explicit color and an optional admissibility matrix governing
which colors may connect. A histogram is a degree sequence with a fixed coloring, so the
two yield identical classes, while forbidding edges between colors `1` and `2` removes the
disconnected topologies where those boundary vertices join directly:

```@example gen
q = DegreeSequence(vertex_degrees(p), vertex_colors(p))
same_as_hist = [r.graph for r in generate_graphs(q)] == [r.graph for r in generate_graphs(p)]

allowed = trues(3, 3)
allowed[1, 2] = allowed[2, 1] = false
filtered = length(
    generate_graphs(
        DegreeSequence([1, 1, 4, 4], [1, 2, 3, 3], allowed);
        connectivity=AnyConnectivity,
    ),
)
same_as_hist, filtered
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

A [`PortMatching`](@ref) describes each vertex by its typed source and target ports and
generates the directed multigraphs matching every source port to one target port. Three
vertices with one source and one target port each yield three classes (a 3-cycle, a 2-cycle
plus a loop, and three loops) whose weights sum to ``3! = 6``:

```@example gen
m = PortMatching(ones(Int, 3, 1), ones(Int, 3, 1))
[r.weight for r in generate_graphs(m; connectivity=AnyConnectivity)]
```

[Weights and transports](@ref) explains what these weights count and how to customize them.

```@docs
PortMatching
source_ports
target_ports
UndirectedPortMatching
vertex_ports
```

## Structural constraints and edge connectivity

Generation problems accept structural constraints either as keyword arguments or bundled
into a reusable [`GraphConstraints`](@ref) value (with [`AutoBoundary`](@ref) inferring
degree-1 boundary vertices automatically). The same predicates can test existing graphs in
linear time, reusing a [`PruningScratch`](@ref) buffer across repeated calls:

```@example gen
vac4 = DegreeHistogram([0, 0, 0, 4])
length(generate_graphs(vac4)), length(generate_graphs(vac4; min_edge_connectivity=3))
```

```@docs
GraphConstraints
AutoBoundary
PruningScratch
is_bridge_free
is_2edge_connected
is_3edge_connected
satisfies_constraints
```

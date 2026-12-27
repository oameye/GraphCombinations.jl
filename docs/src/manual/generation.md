```@meta
CurrentModule = GraphCombinations
```

# Generating graphs

A generation problem fixes the vertices and how many edge ends each one carries. Its graphs are all ways of joining those ends, taken up to relabelings that preserve colors. The package never builds all pairings and sorts them afterwards; it grows graphs edge by edge and merges partial graphs that are already equivalent, so the work follows the number of classes rather than the number of pairings.

```@docs
generate_graphs
foreach_graph
canonical_generate
GeneratedGraph
Connectivity
```

## Simple, bipartite, and multigraph generation

When only vertex counts, degree or edge bounds, girth, or color admissibility are prescribed, [`SimpleGraphs`](@ref), [`BipartiteGraphs`](@ref), and [`Multigraphs`](@ref) enumerate isomorphism classes by vertex-augmentation canonical construction paths in `O(depth)` memory via [`foreach_graph`](@ref), with optional sharding and multithreading.

```@docs
SimpleGraphs
BipartiteGraphs
Multigraphs
```

## Degree histograms

A degree histogram prescribes only the count of vertices of each degree, keeping every degree-1 boundary vertex distinguishable by assigning it a unique vertex color.

```@docs
DegreeHistogram
```

With two degree-1 vertices and two degree-4 vertices, there are three connected multigraph topologies. Dropping the connectivity requirement adds the disconnected ones:

```@example gen
using GraphCombinations

p = DegreeHistogram([2, 0, 0, 2])
length(generate_graphs(p, Connected)), length(generate_graphs(p, AnyConnectivity))
```

## Degree sequences

When vertices of the same degree must stay apart, we give every vertex its degree and a color. Colors decide which vertices may be exchanged, and an admissibility matrix decides which colors may be joined.

```@docs
DegreeSequence
AllPairs
vertex_colors(::DegreeSequence)
vertex_degrees(::DegreeSequence)
total_degree(::DegreeSequence)
allowed_pairs
allowed_loops
```

A histogram is a degree sequence with a fixed coloring, so the two give the same graphs:

```@example gen
q = DegreeSequence(vertex_degrees(p), vertex_colors(p))
[r.graph for r in generate_graphs(q, Connected)] == [r.graph for r in generate_graphs(p, Connected)]
```

Forbidding an edge between the two degree-1 vertices, colors 1 and 2, removes the multigraphs in which they join directly. All of them are disconnected:

```@example gen
allowed = trues(3, 3)
allowed[1, 2] = allowed[2, 1] = false
length(generate_graphs(DegreeSequence([1, 1, 4, 4], [1, 2, 3, 3], allowed), AnyConnectivity))
```

## Port matchings

A [`PortMatching`](@ref) describes each vertex by its typed source and target ports and generates the directed multigraphs that match every source port to one target port.

```@docs
PortMatching
source_ports
target_ports
```

Three vertices, each with one source and one target port, give the directed graphs in which every vertex has one edge out and one edge in: a 3-cycle, a 2-cycle beside a loop, or three loops.

```@example gen
m = PortMatching(ones(Int, 3, 1), ones(Int, 3, 1))
[r.weight for r in generate_graphs(m, AnyConnectivity)]
```

The weights add up to ``3! = 6``, the number of labeled matchings. [Weights and transports](@ref) explains what the weights count and how to replace them.

## Periodic lattice clusters and subgraph embeddings

For lattice-animal enumeration, motif counting, and subgraph-poset Mobius inversion on periodic or finite colored graphs, enumerate connected clusters with exact unit-cell multiplicities and compute BSGS symmetry-broken subgraph embedding counts:

```@docs
PeriodicLattice
square_lattice
triangular_lattice
honeycomb_lattice
kagome_lattice
cubic_lattice
build_lattice_ball
LatticeCluster
enumerate_clusters
count_embeddings
embedding_matrix
mobius_weights
```

## Structural constraints and edge connectivity

Generated multigraphs can be constrained in-flight or checked in linear time by edge connectivity (1-, 2-, or 3-edge-connected interior subgraphs), bridge absence, girth, multiplicity, and degree bounds using a reusable [`PruningScratch`](@ref).

```@docs
GraphConstraints
PruningScratch
is_bridge_free
is_2edge_connected
is_3edge_connected
satisfies_constraints
```

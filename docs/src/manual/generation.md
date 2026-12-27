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

The Feynman-diagram setting needs only a count of vertices per degree. Legs are the vertices of degree one, and they stay distinguishable, as the fields at fixed external points do.

```@docs
DegreeHistogram
```

At second order in ``\phi^4`` theory we find three connected propagator diagrams. Dropping the connectivity requirement adds the disconnected ones, in which a vacuum bubble floats beside a free propagator:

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

Forbidding an edge between the two legs, colors 1 and 2, removes the diagrams in which the legs join directly. All of them are disconnected:

```@example gen
allowed = trues(3, 3)
allowed[1, 2] = allowed[2, 1] = false
length(generate_graphs(DegreeSequence([1, 1, 4, 4], [1, 2, 3, 3], allowed), AnyConnectivity))
```

## Port matchings

Diagram engines such as KeldyshContraction.jl need more structure than a degree. A propagator joins an outgoing field to an incoming one, and both ends have types. A [`PortMatching`](@ref) describes each vertex by its typed source and target ports and generates the directed graphs that match every source to a target.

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

## Lattice clusters and subgraph embeddings

For numerical linked-cluster expansions (NLCE) and motif counting on periodic or finite colored lattices, enumerate connected clusters with exact lattice constants and compute BSGS symmetry-broken subcluster embeddings:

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
nlce_embedding_matrix
nlce_subcluster_weights
```

## Physics pruning and irreducibility

Generated diagrams can be filtered by topological irreducibility (1PI and 2PI), tadpole absence, girth, multiplicity, and degree bounds in linear time using a reusable [`PruningScratch`](@ref).

```@docs
ParticleIrreducibility
GraphConstraints
PruningScratch
is_tadpole_free
is_1pi
is_2pi
satisfies_constraints
```

## Diagram calculus and Nickel indices

Functional differentiation with respect to a propagator cuts one edge per automorphism orbit and attaches labeled external leg stubs, composing directly from vacuum functionals to self-energies and 2PI four-point kernels.

```@docs
cut_edges
functional_derivative
amputate
attach_legs
nickel_index
```

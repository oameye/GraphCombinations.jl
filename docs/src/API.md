```@meta
CollapsedDocStrings = true
```

# API

```@contents
Pages = ["API.md"]
Depth = 2:3
```

```@docs
GraphCombinations
```

## Colored graphs

```@docs
GraphCombinations.ColoredMultigraph
ColoredGraph
ColoredDiGraph
GraphBuilder
push_vertex!
set_vertex_color!
num_vertices
num_edges
vertex_color
edge_entries
expanded_edges
multiplicity
relabel
```

## Canonicalization

```@docs
canonicalize
canonicalize!
CanonicalizationWorkspace
GraphCombinations.Canonicalization
canonical_permutation
group_order
has_trivial_automorphisms
is_isomorphic
isomorphism
automorphism_group
AutomorphismGroup
orbits
generators
```

## Scalar graph generation

```@docs
allgraphs
DegreeSequenceProblem
TypedMultigraphProblem
generate_multigraphs
vertex_degrees
vertex_colors
edge_admissibility
fixed_vertex_count
GraphCombinations.GCGraph
combinatoric_factor
total_degree
canonical_form
```

### Optional Graphs.jl interoperability

`Graphs.jl` is an optional weak dependency. Loading both `GraphCombinations` and `Graphs`
activates `GraphsExt`, which provides the `build_graph` interoperability path and a
`Graphs.AbstractGraph`-compatible adapter for GC-owned multigraph values. Core generation,
canonicalization, and connectivity do not require `Graphs.jl`.

## Directed canonicalization

Exact canonical labeling of colored directed multigraphs. `canonicalize_directed` allocates its
result; the workspace and buffer types support repeated warmed calls without allocation.
`canonicalize_directed_simple!` is the fast entry point: for simple graphs with at most 64
vertices it chooses between the one-word recursive and levelwise kernels from isomorphism-invariant
properties of the graph and routes every other graph to the general kernel. Its result is
canonical with the same automorphism order as `canonicalize_directed!`, but the levelwise kernel
may pick a different canonical image, so images from the two entries must not be mixed. `canonicalize_directed_components!` canonicalizes each weak component
separately and combines the results; a buffer built with `materialize_canonical=false` keeps only
the witness and automorphism order.

### Graphs and storage

```@docs
DirectedGCGraph
DirectedGCGraphBuffer
DirectedSparseGCGraph
load_directed_graph!
DirectedCanonicalizationWorkspace
DirectedSimpleCanonicalizationWorkspace
DirectedComponentCanonicalizationWorkspace
DirectedCanonicalizationBuffer
DirectedSparseCanonicalizationBuffer
```

### Canonicalization and results

```@docs
canonicalize_directed
canonicalize_directed!
canonicalize_directed_simple!
canonicalize_directed_components!
DirectedCanonicalizationResult
canonical_graph
canonical_automorphism_order
canonical_rank
original_vertex
VertexRelabeling
vertex_mapping
```

### Native directed relations

Graphs with a fixed set of opaque relation labels, `M[relation, source, target]`, canonicalized
under vertex relabelings only. The general workspace accepts any multiplicities; the packed
workspace uses a word-sized kernel for simple relation graphs with at most 64 vertices and routes
all others to the general kernel. Both give the same result.

```@docs
DirectedRelationGraph
DirectedRelationGraphBuffer
load_directed_relations!
DirectedRelationCanonicalizationWorkspace
PackedDirectedRelationCanonicalizationWorkspace
DirectedRelationCanonicalizationBuffer
canonicalize_directed_relations
canonicalize_directed_relations!
DirectedRelationCanonicalizationResult
```

## Generation

```@docs
DegreeHistogram
DegreeSequence
PortMatching
AllPairs
Connectivity
generate_graphs
GeneratedGraph
symmetry_factor
allowed_pairs
source_ports
target_ports
GraphCombinations.AbstractTransport
GraphCombinations.Multiplicities
GraphCombinations.initial_weight
GraphCombinations.transport_weight
GraphCombinations.keep
canonical_rank(::PortRelabeling, ::Integer)
canonical_permutation(::PortRelabeling)
```

## Weighted colored-port generation

### Types

```@docs
ColoredPortEdge
ColoredPortProblem
ColoredPortState
PortRelabeling
WeightedPortCompletion
PortGenerationStats
AcceptAllPortPolicy
MultiplicityPortTransport
```

### Generation and state inspection

```@docs
generate_weighted
generate_weighted_with_stats
generation_statistics
canonical_relabeling
relabel_port_state
port_edges
source_port_counts
target_port_counts
```

### Custom weight transport

```@docs
initial_port_weight
transport_port_weight
```

## Private

### Functions

```@docs
GraphCombinations.sort_graph_edges
```

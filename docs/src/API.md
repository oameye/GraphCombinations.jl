```@meta
CurrentModule = GraphCombinations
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
ColoredMultigraph
ColoredGraph
ColoredDiGraph
GraphBuilder
push_vertex!
set_vertex_color!
num_vertices
num_edges
vertex_colors(::ColoredMultigraph)
vertex_color
edge_entries
expanded_edges
multiplicity
relabel
```

### Optional Graphs.jl interoperability

`Graphs.jl` is an optional weak dependency. Loading both `GraphCombinations` and `Graphs`
activates `GraphsExt`, which converts a Graphs.jl graph to a `ColoredGraph` or `ColoredDiGraph`
(optionally with vertex colors), and a simple graph of one edge color back with
`Graphs.SimpleGraph` or `Graphs.SimpleDiGraph`. Generation and canonicalization do not require
`Graphs.jl`.

## Canonicalization

```@docs
canonicalize
canonicalize!
CanonicalizationWorkspace
Canonicalization
canonical_form(::ColoredMultigraph)
canonical_permutation(::Canonicalization)
canonical_rank(::Canonicalization, ::Integer)
group_order
has_trivial_automorphisms
is_isomorphic
isomorphism
automorphism_group
AutomorphismGroup
orbits
generators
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
combinatoric_factor(::DegreeSequence)
total_degree(::DegreeSequence)
vertex_degrees(::DegreeSequence)
vertex_colors(::DegreeSequence)
allowed_pairs
source_ports
target_ports
```

### Custom weights and pruning for `PortMatching`

These names are public but not exported.

```@docs
AbstractTransport
Multiplicities
initial_weight
transport_weight
keep
ColoredPortEdge
ColoredPortState
port_edges
source_port_counts
target_port_counts
PortRelabeling
canonical_rank(::PortRelabeling, ::Integer)
canonical_permutation(::PortRelabeling)
generation_statistics(::PortMatching, ::Connectivity)
PortGenerationStats
```

## Private

### Functions

```@docs
GraphCombinations.sort_graph_edges
```

### Methods of the previous API

These methods of exported names act on unexported types of the previous API.

```@docs
canonical_form(::Vector{Pair{Int,Int}}, ::UnitRange{Int})
canonical_rank(::DirectedCanonicalizationBuffer, ::Integer)
combinatoric_factor(::AbstractVector{<:Integer})
total_degree(::AbstractVector{<:Integer})
vertex_colors(::TypedMultigraphProblem)
vertex_degrees(::DegreeSequenceProblem)
```

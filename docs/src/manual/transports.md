```@meta
CurrentModule = GraphCombinations
```

# Weights and transports

Every generated class carries a weight. By default it is the number of labeled pairings of edge ends that produce the class, which is exactly what Wick's theorem sums. A diagram engine usually wants more: a sign from fermion loops, a factor from vertex types, or the removal of diagrams it knows to vanish. Transports let it attach such a weight to the generation itself.

## Symmetry factors

For the undirected problems the weight turns into the symmetry factor of a diagram. Dividing the number of all labeled pairings, counted with the problem's relabelings, by the pairings in one class leaves the order of its symmetries, edge exchanges included.

```@docs
combinatoric_factor(::DegreeSequence)
symmetry_factor
```

The three second-order propagator diagrams of ``\phi^4`` theory have the textbook symmetry factors:

```@example weights
using GraphCombinations

p = DegreeHistogram([2, 0, 0, 2])
[symmetry_factor(p, r) for r in generate_graphs(p, Connected)]
```

## Transports

Port matchings accept a transport, a type that says how a weight moves along the generation. Each step adds one edge, and the transport maps the weight of the parent state to a contribution to the child. Because many raw children land on one canonical state, the generator sums their contributions; a transport whose weights cancel removes the state.

```@docs
AbstractTransport
Multiplicities
transport_weight
initial_weight
keep
```

We give every edge a factor ``-1`` and forbid loops. Of the three classes of the three-vertex matching in [Generating graphs](@ref), only the 3-cycle has no loop. It survives with its two labeled matchings and one sign for each of its three edges:

```@example weights
import GraphCombinations as GC

struct SignedNoLoops <: GC.AbstractTransport{Int} end
GC.transport_weight(::SignedNoLoops, parent::Int, multiplicity::Int, _, _, _, _) = -parent * multiplicity
GC.keep(::SignedNoLoops, _, edge) = edge.source != edge.target

m = PortMatching(ones(Int, 3, 1), ones(Int, 3, 1))
[(r.weight, r.graph) for r in generate_graphs(m, AnyConnectivity, SignedNoLoops())]
```

A transport sees the partial matchings through read-only views, and the relabeling that took a raw state to its canonical one.

```@docs
ColoredPortEdge
ColoredPortState
port_edges
source_port_counts
target_port_counts
PortRelabeling
canonical_rank(::PortRelabeling, ::Integer)
canonical_permutation(::PortRelabeling)
```

## Inspecting the traversal

When a transport prunes, it helps to see how much of the search it removed.

```@docs
generation_statistics(::PortMatching, ::Connectivity)
PortGenerationStats
```

```@example weights
_, plain = GC.generation_statistics(m, AnyConnectivity)
_, pruned = GC.generation_statistics(m, AnyConnectivity, SignedNoLoops())
plain.canonicalization_calls, pruned.canonicalization_calls, pruned.pruned_transitions
```

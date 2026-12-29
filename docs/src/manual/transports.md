```@meta
CurrentModule = GraphCombinations
```

# Weights and transports

Every generated class carries a weight. By default it is the number of labeled pairings of edge ends that produce the class. Custom transports let callers attach algebraic weights, signs, or monotone online pruning rules directly to the generation traversal.

## Symmetry factors

For undirected problems the multiplicity weight turns into the multigraph symmetry factor. Dividing the total labeled pairing count of the problem by the pairings in one class leaves the order of its symmetries, edge and loop-end exchanges included.

```@docs
combinatoric_factor(::DegreeSequence)
symmetry_factor
```

The three connected multigraphs of `DegreeHistogram([2, 0, 0, 2])` have symmetry factors:

```@example weights
using GraphCombinations

p = DegreeHistogram([2, 0, 0, 2])
[symmetry_factor(p, r) for r in generate_graphs(p)]
```

## Transports

Port matchings accept a transport, a type that says how a weight moves along the generation. Each step adds one edge, and the transport maps the weight of the parent state to a contribution to the child. Because many raw children land on one canonical state, the generator sums their contributions; a transport whose weights cancel removes the state.

```@docs
AbstractTransport
Multiplicities
PrunedMultiplicities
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
[(r.weight, r.graph) for r in generate_graphs(m; connectivity=AnyConnectivity, transport=SignedNoLoops())]
```

A rule that only prunes keeps the faster traversal of `Multiplicities` through `PrunedMultiplicities`. The 3-cycle is again the only class without a loop, now with its two labeled matchings:

```@example weights
struct NoLoops end
GC.keep(::NoLoops, _, edge) = edge.source != edge.target

[(r.weight, r.graph) for r in generate_graphs(m; connectivity=AnyConnectivity, transport=GC.PrunedMultiplicities(NoLoops()))]
```

## Signed matchings

`MatchingSigns` weights every labeled bijection between ordered source and target ports by its permutation parity ``\operatorname{sign}(\sigma)``, so the weight of a class is the signed count of its labeled matchings and classes whose signs cancel disappear.

```@docs
MatchingSigns
PrunedMatchingSigns
PfaffianSigns
PrunedPfaffianSigns
```

The 2-cycle on two vertices and the pair of loops each consist of one labeled matching, of opposite signs:

```@example weights
c = PortMatching(reshape([1, 1], 2, 1), reshape([1, 1], 2, 1))
[(r.weight, r.graph) for r in generate_graphs(c; connectivity=AnyConnectivity, transport=GC.MatchingSigns(c))]
```

## Writing a transport

A transport sees the partial matchings through read-only views, and the relabeling that took a raw state to its canonical one.

```@docs
ColoredPortEdge
ColoredPortState
UndirectedPortState
port_edges
source_port_counts
target_port_counts
port_counts
PortRelabeling
canonical_rank(::PortRelabeling, ::Integer)
canonical_permutation(::PortRelabeling)
```

## Inspecting the traversal

When a transport prunes, it helps to see how much of the search it removed.

```@docs
generation_statistics(::PortMatching)
PortGenerationStats
```

```@example weights
_, plain = GC.generation_statistics(m; connectivity=AnyConnectivity)
_, pruned = GC.generation_statistics(m; connectivity=AnyConnectivity, transport=SignedNoLoops())
plain.canonicalization_calls, pruned.canonicalization_calls, pruned.pruned_transitions
```

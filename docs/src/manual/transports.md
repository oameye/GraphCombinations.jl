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
[(r.weight, r.graph) for r in generate_graphs(m, AnyConnectivity, SignedNoLoops())]
```

A rule that only prunes keeps the faster traversal of `Multiplicities` through `PrunedMultiplicities`. The 3-cycle is again the only class without a loop, now with its two labeled matchings:

```@example weights
struct NoLoops end
GC.keep(::NoLoops, _, edge) = edge.source != edge.target

[(r.weight, r.graph) for r in generate_graphs(m, AnyConnectivity, GC.PrunedMultiplicities(NoLoops()))]
```

## Signs of anticommuting fields

Wick's theorem for anticommuting fields gives every pairing the sign of the permutation that brings the paired fields next to each other. `MatchingSigns` carries that sign through the generation, so the weight of a class is the signed number of its labeled matchings and classes that cancel disappear.

```@docs
MatchingSigns
```

## Fermion loops

When fermion lines have at most one incoming and one outgoing port per vertex and flavor, [`FermionLoopTransport`](@ref) tracks closed directed cycles incrementally during generation and weights each diagram by ``(-N_f)^L`` for any numeric or algebraic weight type.

```@docs
FermionLoopTransport
count_fermion_loops
```

The 2-cycle on two vertices and the pair of loops each consist of one labeled matching, of opposite signs:

```@example weights
c = PortMatching(reshape([1, 1], 2, 1), reshape([1, 1], 2, 1))
[(r.weight, r.graph) for r in generate_graphs(c, AnyConnectivity, GC.MatchingSigns(c))]
```

## Writing a transport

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

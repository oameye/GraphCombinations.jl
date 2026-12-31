```@meta
CurrentModule = GraphCombinations
CollapsedDocStrings = true
```

# Weights and transports

When you generate graphs with given degrees or ports, every result has a weight. It counts in how
many ways you can connect the ends of the edges to get this graph. In physics these are the Wick
contractions. You can also replace the count by a weight of your own, which is what a transport is
for.

## Symmetry factors

The weight and the symmetry factor of a graph carry the same information. Their product is the number
of all ways to connect the ends, [`combinatoric_factor`](@ref). We take the graphs with two external
points and two vertices of degree 4:

```@example weights
using GraphCombinations

problem = DegreeHistogram([2, 0, 0, 2])
[symmetry_factor(problem, r) for r in generate_graphs(problem)]
```

```@docs
combinatoric_factor(::DegreeSequence)
symmetry_factor
```

## Leaving graphs out

We continue with the three vertices from [Generating graphs](@ref), with one arrow starting and one
ending at each. Suppose that we do not want loops. We write a rule that looks at every new edge
and says whether to keep it:

```@example weights
using GraphCombinations: PrunedMultiplicities

struct NoLoops end
GraphCombinations.keep(::NoLoops, state, edge) = edge.source != edge.target

ports = PortMatching(ones(Int, 3, 1), ones(Int, 3, 1))
results = generate_graphs(
    ports; connectivity=AnyConnectivity, transport=PrunedMultiplicities(NoLoops())
)
[(r.weight, r.graph) for r in results]
```

Only the ring is left. The graphs with loops were never built, which saves time compared to removing
them at the end. This only works for rules where a rejected graph stays bad when more edges are added.

## Your own weights

To change the weight itself, define a subtype of [`AbstractTransport`](@ref) and a method of
[`transport_weight`](@ref). It is called for each new edge, with the weight so far and the number of
ports the edge could have gone to. The ordinary weight is their product. Here every edge gives an
extra minus sign:

```@example weights
using GraphCombinations: AbstractTransport

struct MinusPerEdge <: AbstractTransport{Int} end
function GraphCombinations.transport_weight(
    ::MinusPerEdge, weight, choices, edge, raw_child, canonical_child, witness
)
    return -weight * choices
end

results = generate_graphs(ports; connectivity=AnyConnectivity, transport=MinusPerEdge())
[r.weight for r in results]
```

If the weights of a graph add up to zero, it is left out.

```@docs
AbstractTransport
Multiplicities
PrunedMultiplicities
transport_weight
initial_weight
keep
```

## Signed matchings

For fermions, exchanging two of them gives a minus sign. [`MatchingSigns`](@ref) counts each way to
connect the ports with the sign of its permutation. For two vertices, the two loops get a plus and
the ring gets a minus:

```@example weights
using GraphCombinations: MatchingSigns

two = PortMatching(ones(Int, 2, 1), ones(Int, 2, 1))
results = generate_graphs(two; connectivity=AnyConnectivity, transport=MatchingSigns(two))
[(r.weight, r.graph) for r in results]
```

[Fermions on the Keldysh contour](../examples/keldysh_fermionic_diagrams.md) uses these signs.

```@docs
MatchingSigns
PrunedMatchingSigns
PfaffianSigns
PrunedPfaffianSigns
```

## What a transport can see

The rules above only looked at the new edge. A transport can also look at the graph built so far and
at the way its vertices were renumbered. You need this if your weight depends on the order of the
ports. The types and functions for it are:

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

[`generation_statistics`](@ref) shows how much work a rule saves:

```@example weights
using GraphCombinations: generation_statistics

_, all_graphs = generation_statistics(ports; connectivity=AnyConnectivity)
_, without_loops = generation_statistics(
    ports; connectivity=AnyConnectivity, transport=PrunedMultiplicities(NoLoops())
)
all_graphs.canonicalization_calls, without_loops.canonicalization_calls
```

```@docs
generation_statistics(::PortMatching)
PortGenerationStats
```

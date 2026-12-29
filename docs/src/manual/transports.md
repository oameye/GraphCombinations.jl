```@meta
CurrentModule = GraphCombinations
CollapsedDocStrings = true
```

# Weights and transports

Every generated class carries a weight, by default the number of labeled pairings of edge
ends that produce it. Custom transports attach algebraic weights, signs, or monotone online
pruning rules directly to the generation traversal.

```@contents
Pages = ["transports.md"]
Depth = 2:3
```

## Symmetry factors

For undirected degree problems, dividing the total labeled pairing count
([`combinatoric_factor`](@ref)) by a class weight gives its multigraph
[`symmetry_factor`](@ref), accounting for vertex automorphisms, parallel edges, and
undirected loop ends:

```@example weights
using GraphCombinations

p = DegreeHistogram([2, 0, 0, 2])
[symmetry_factor(p, r) for r in generate_graphs(p)]
```

```@docs
combinatoric_factor(::DegreeSequence)
symmetry_factor
```

## Transports

A [`PortMatching`](@ref) accepts a transport subtype of [`AbstractTransport`](@ref) that
maps a parent weight to each child contribution as edges are added. Contributions landing on
the same canonical state are summed, and states whose weights cancel are discarded.

Giving every edge a factor ``-1`` and forbidding self-loops leaves only the 3-cycle among
the three classes of the three-vertex matching in [Generating graphs](@ref):

```@example weights
using GraphCombinations:
    AbstractTransport,
    PrunedMultiplicities,
    MatchingSigns,
    transport_weight,
    keep,
    generation_statistics

struct SignedNoLoops <: AbstractTransport{Int} end
GraphCombinations.transport_weight(
    ::SignedNoLoops, parent::Int, multiplicity::Int, _, _, _, _
) = -parent * multiplicity
GraphCombinations.keep(::SignedNoLoops, _, edge) = edge.source != edge.target

m = PortMatching(ones(Int, 3, 1), ones(Int, 3, 1))
[
    (r.weight, r.graph) for
    r in generate_graphs(m; connectivity=AnyConnectivity, transport=SignedNoLoops())
]
```

When a rule only prunes edges without changing weights, wrapping it in
[`PrunedMultiplicities`](@ref) keeps the fast multiplicity traversal:

```@example weights
struct NoLoops end
GraphCombinations.keep(::NoLoops, _, edge) = edge.source != edge.target

[
    (r.weight, r.graph) for r in generate_graphs(
        m; connectivity=AnyConnectivity, transport=PrunedMultiplicities(NoLoops())
    )
]
```

```@docs
AbstractTransport
Multiplicities
PrunedMultiplicities
transport_weight
initial_weight
keep
```

## Signed matchings

[`MatchingSigns`](@ref) weights every labeled bijection between ordered source and target
ports by its permutation parity ``\operatorname{sgn}(\sigma)``, canceling classes whose
signed matchings sum to zero. On two vertices with one source and one target port each, the
2-cycle and the pair of loops carry opposite signs:

```@example weights
c = PortMatching(reshape([1, 1], 2, 1), reshape([1, 1], 2, 1))
[
    (r.weight, r.graph) for
    r in generate_graphs(c; connectivity=AnyConnectivity, transport=MatchingSigns(c))
]
```

```@docs
MatchingSigns
PrunedMatchingSigns
PfaffianSigns
PrunedPfaffianSigns
```

## Writing a transport

A custom transport receives read-only views of the partial matching
([`ColoredPortState`](@ref) and [`ColoredPortEdge`](@ref)) along with the
[`PortRelabeling`](@ref) mapping the raw child state to its canonical representative. Every
generated result also exposes its canonical [`ColoredPortEdge`](@ref) list via
`r.port_edges`:

```@example weights
first(generate_graphs(m; connectivity=AnyConnectivity)).port_edges
```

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

Use [`generation_statistics`](@ref) to measure how many canonicalization calls and transitions a
pruning transport eliminated:

```@example weights
_, plain = generation_statistics(m; connectivity=AnyConnectivity)
_, pruned = generation_statistics(m; connectivity=AnyConnectivity, transport=SignedNoLoops())
plain.canonicalization_calls, pruned.canonicalization_calls, pruned.pruned_transitions
```

```@docs
generation_statistics(::PortMatching)
PortGenerationStats
```

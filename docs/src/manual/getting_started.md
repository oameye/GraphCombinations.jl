```@meta
CurrentModule = GraphCombinations
```

# Getting started

```@docs
GraphCombinations
```

We follow one question through the package: which Feynman diagrams contribute to the propagator of ``\phi^4`` theory at first order in the coupling? Wick's theorem pairs the fields of ``\langle \phi(1) \phi(2) \mathcal{L}_\mathrm{int} \rangle_0`` in every possible way. Each pairing is a graph with two external legs of degree one and one interaction vertex of degree four. Many pairings give the same graph, and we want each graph once, together with the number of pairings it collects.

The vertices and their degrees form a generation problem. A [`DegreeHistogram`](@ref) counts the vertices of each degree, here two of degree one and one of degree four:

```@example start
using GraphCombinations

p = DegreeHistogram([2, 0, 0, 1])
```

[`generate_graphs`](@ref) returns one representative of every class. Connected diagrams are the default (`connectivity=Connected`):

```@example start
results = generate_graphs(p)
```

There is a single topology: both legs attach to the vertex, which closes a loop on itself. Its result carries the graph and the weight:

```@example start
r = only(results)
r.graph
```

The weight counts the Wick pairings that produce this graph. Dividing the pairing count of the whole problem by it gives the symmetry factor of the diagram:

```@example start
r.weight, combinatoric_factor(p), symmetry_factor(p, r)
```

The graph is in canonical form, so any relabeling of the same diagram leads back to it. We can check this with an explicit labeling of the tadpole, in which the loop sits on vertex 3:

```@example start
tadpole = ColoredGraph(vertex_colors(r.graph), [1 => 3, 2 => 3, 3 => 3])
canonical_form(tadpole) == r.graph
```

The rest of the manual takes these steps apart. [Graphs and builders](@ref) introduces the graph values, [Canonical forms and isomorphism](@ref) and [Automorphism groups](automorphisms.md) the symmetry machinery, [Subgraph matching](@ref) induced and monomorphic pattern search, and [Generating graphs](@ref) and [Weights and transports](@ref) the enumeration. [Workspaces and performance](@ref) shows how to use all of it in a hot loop.

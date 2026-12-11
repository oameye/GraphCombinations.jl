```@raw html
---
layout: home

hero:
  name: GraphCombinations.jl
  text: Canonical forms and generation of colored multigraphs
  tagline: Canonicalize colored graphs and digraphs with exact automorphism groups, and enumerate every Feynman-diagram topology once, with its exact weight.
  actions:
    - theme: brand
      text: Get started
      link: manual/getting_started/
    - theme: alt
      text: Examples
      link: examples/phi_four_topologies/
    - theme: alt
      text: View on GitHub
      link: https://github.com/oameye/GraphCombinations.jl

features:
  - icon: "≅"
    title: One canonicalization verb
    details: canonicalize handles directed and undirected graphs with vertex colors, edge colors, parallel edges and loops, and picks the kernel itself.
  - icon: "|Aut|"
    title: Exact automorphism groups
    details: Group orders are exact for every graph, beyond Int when needed, and automorphism_group returns orbits and a generating set.
  - icon: "ϕ⁴"
    title: Feynman-diagram generation
    details: generate_graphs enumerates the topologies of a degree histogram, a degree sequence or a colored port matching, with exact weights and custom transports.
  - icon: "⚡"
    title: Faster than nauty on small graphs
    details: On the graphs of KeldyshContraction.jl the median time is 0.03 times that of the fastest natively built nauty routine. See the comparison page.
  - icon: "0 B"
    title: Allocation-free reuse
    details: A CanonicalizationWorkspace and a GraphBuilder canonicalize graph after graph in hot loops without allocating.
---
```

```@meta
CurrentModule = GraphCombinations
```

GraphCombinations.jl started as a Julia port of a Mathematica approach to generating Feynman diagrams, described in [this Mathematica StackExchange post](https://mathematica.stackexchange.com/questions/170268/how-to-generate-all-feynman-diagrams-with-mathematica) by AccidentalFourierTransform. Generating each topology once requires deciding when two graphs are the same, so the package grew its own canonical labeling of colored multigraphs, in the individualization-refinement tradition of nauty [McKay1981, McKay2014](@cite). It is the graph engine of [KeldyshContraction.jl](https://github.com/oameye/KeldyshContraction.jl).

## Quick start

Install the package with Julia's package manager:

```julia-repl
pkg> add GraphCombinations
```

The connected topologies of ``\phi^4`` theory at second order have two external legs and two interaction vertices of degree four:

```@example home
using GraphCombinations

p = DegreeHistogram([2, 0, 0, 2])
[(r.weight, symmetry_factor(p, r)) for r in generate_graphs(p, Connected)]
```

Each topology comes with its exact number of Wick contractions and its symmetry factor. The same canonical labeling is available for any colored graph:

```@example home
g = ColoredGraph([1, 1, 2], [1 => 3, 2 => 3])
group_order(canonicalize(g))
```

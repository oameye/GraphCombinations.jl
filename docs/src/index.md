```@raw html
---
layout: home

hero:
  name: GraphCombinations.jl
  text: Canonical forms, symmetries, subgraph matching, and graph generation
  tagline: Test graphs for isomorphism, compute their automorphism groups, search for patterns, and list all graphs of a given kind. Fast, and written entirely in Julia.
  actions:
    - theme: brand
      text: Get started
      link: manual/getting_started/
    - theme: alt
      text: Examples
      link: examples/phi_four_topologies/
    - theme: alt
      text: Benchmarks
      link: comparison/
    - theme: alt
      text: View on GitHub
      link: https://github.com/oameye/GraphCombinations.jl
  image:
    src: assets/logo.svg
    alt: GraphCombinations.jl logo

features:
  - icon: "≅"
    title: Canonical forms and hashing
    details: Bring graphs into a canonical form, or hash them, to find out which ones are isomorphic.
  - icon: "↻"
    title: Automorphism groups
    details: Compute the symmetries of a graph, with orbits, stabilizers, and a base and strong generating set.
  - icon: "⬡"
    title: Subgraph matching
    details: Find or count the copies of a small graph inside a larger one, induced or not, with custom predicates.
  - icon: "G"
    title: Isomorphism-free generation
    details: List all graphs with given vertices, degrees, or colors, each of them once.
  - icon: "×"
    title: Colored multigraphs
    details: Vertices and edges can have colors, and edges can be directed, repeated, or loops.
  - icon: "⚡"
    title: Pure Julia and trimmable
    details: No dependencies and no C code, yet competitive with nauty, Traces, bliss, and dejavu. Compiles with `--trim=safe` into standalone binaries.
---
```

```@meta
CurrentModule = GraphCombinations
```

`GraphCombinations.jl` started as a tool to generate Feynman diagrams, and it is the graph engine of
[KeldyshContraction.jl](https://github.com/oameye/KeldyshContraction.jl). The methods are those of
nauty, Traces, bliss and dejavu
[McKay1981, McKay1998, McKay2014, Junttila2007, Anders2021](@cite).

## Quick start

Install the package with Julia's package manager:

```julia-repl
pkg> add GraphCombinations
```

Here is a small graph, and the same graph with other vertex numbers. The first list has the colors of
the vertices, the second one the edges:

```@example home
using GraphCombinations

g = ColoredGraph([2, 1, 1, 1, 1], [1 => 2, 1 => 3, 2 => 3, 2 => 4, 3 => 5, 4 => 5])
h = relabel(g, [3, 5, 1, 4, 2])
is_isomorphic(g, h)
```

It has two symmetries:

```@example home
group_order(automorphism_group(g))
```

It contains one triangle:

```@example home
triangle = ColoredGraph([2, 1, 1], [1 => 2, 2 => 3, 3 => 1])
count_embeddings(triangle, g)
```

And it is one of many graphs with five vertices. If we ignore the colors, there are 21 connected ones:

```@example home
length(generate_graphs(SimpleGraphs(5)))
```

[Getting started](manual/getting_started.md) explains these steps. The examples in the sidebar show
what you can do with them, and the [comparison](comparison.md) has timings against other programs.

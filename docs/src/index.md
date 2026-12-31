```@raw html
---
layout: home

hero:
  name: GraphCombinations.jl
  text: Canonical forms, symmetries, subgraph matching, and generation of colored multigraphs
  tagline: Pure-Julia graph canonicalization, exact permutation BSGS and double cosets, VF2-superset subgraph matching, and isomorphism-free generation with zero-allocation hot paths.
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
    title: Zero-allocation canonicalization & hashing
    details: Canonical forms, 128-bit digests, and isomorphism witnesses for colored multigraphs, digraphs, and Graphs.jl graphs.
  - icon: "↻"
    title: Exact automorphism groups & BSGS
    details: Arbitrary-precision group orders, orbits, stabilizers, conjugation, k-subset and k-tuple orbit representatives, orbit projection, and signed double-coset canonicalization.
  - icon: "⬡"
    title: Exact subgraph matching
    details: Induced and edge-monomorphic matching with Grochow–Kellis symmetry breaking, custom vertex and edge predicates, and vertex pins.
  - icon: "G"
    title: Isomorphism-free generation
    details: Canonical construction paths for simple, bipartite, edge-colored, directed, oriented, tournament, degree-constrained, and port-matched graphs with forbidden subgraphs, in-flight constraints, and custom transports.
  - icon: "⚡"
    title: Pure Julia & trimmable
    details: No dependencies and no C code, yet competitive with the C/C++ solvers nauty, Traces, bliss, and dejavu. Compiles with --trim=safe into standalone binaries and a C-ABI library.
---
```

```@meta
CurrentModule = GraphCombinations
```

`GraphCombinations.jl` is a zero-dependency Julia package for exact graph canonicalization,
automorphism groups, subgraph matching, and isomorphism-free generation in the
individualization-refinement and canonical-augmentation traditions of nauty, Traces, bliss,
and dejavu [McKay1981, McKay1998, McKay2014, Junttila2007, Anders2021](@cite). It also serves
as the graph engine of [KeldyshContraction.jl](https://github.com/oameye/KeldyshContraction.jl).

## Quick start

Install the package with Julia's package manager:

```julia-repl
pkg> add GraphCombinations
```

Build a colored graph and a scrambled copy of it, compare their canonical forms, inspect
their symmetries, and search for a smaller pattern inside it:

```@example home
using GraphCombinations

g = ColoredGraph([2, 1, 1, 1, 1], [1 => 2, 1 => 3, 2 => 3, 2 => 4, 3 => 5, 4 => 5])
h = relabel(g, [3, 5, 1, 4, 2])

canonical_form(g) == canonical_form(h)
```

```@example home
G = automorphism_group(g)
group_order(G), vertex_orbits(G)
```

```@example home
tri = ColoredGraph([2, 1, 1], [1 => 2, 2 => 3, 3 => 1])
find_embedding(tri, h)
```

Explore the [Manual](manual/getting_started.md) for visual walkthroughs and API guides, the
worked examples in the sidebar for applications across physics, chemistry, quantum codes,
optimization, and combinatorics, and [Benchmarks & solver comparison](comparison.md) for
head-to-head timings against native C/C++ solvers.

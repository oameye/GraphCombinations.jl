```@raw html
---
layout: home

hero:
  name: GraphCombinations.jl
  text: Canonical forms, automorphism groups, and generation of colored multigraphs
  tagline: Pure-Julia canonical labeling and exact automorphism groups faster than native nauty, Traces, bliss, and dejavu, plus isomorphism-free multigraph generation with exact weights.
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

features:
  - icon: "≅"
    title: One canonicalization verb
    details: canonicalize handles directed and undirected graphs with vertex colors, edge colors, parallel edges, and loops, dispatching automatically across structural, bitset, twin-quotient, and sparse kernels.
  - icon: "|Aut|"
    title: Exact automorphism groups
    details: Group orders are exact for every graph, beyond Int when needed, and automorphism_group returns orbits and a generating set.
  - icon: "ϕ⁴"
    title: Isomorphism-free generation
    details: generate_graphs enumerates the topologies of a degree histogram, a degree sequence, or a colored port matching, with exact weights and custom transports.
  - icon: "⚡"
    title: Faster than native C/C++ solvers
    details: 0.53x geometric mean vs the fastest of nauty, Traces, and bliss on the 65-graph core suite and 0.41x on the 44-graph extreme frontier (up to 50,000 vertices).
  - icon: "0 B"
    title: Allocation-free reuse
    details: A warmed CanonicalizationWorkspace and GraphBuilder canonicalize graph after graph in hot loops with 0 B allocations.
---
```

```@meta
CurrentModule = GraphCombinations
```

GraphCombinations.jl started as a Julia port of a Mathematica approach to generating Feynman diagrams, described in [this Mathematica StackExchange post](https://mathematica.stackexchange.com/questions/170268/how-to-generate-all-feynman-diagrams-with-mathematica) by AccidentalFourierTransform. Generating each topology once requires deciding when two graphs are isomorphic, so the package grew a full multi-kernel canonical labeling and automorphism-group engine in the individualization-refinement tradition of nauty, Traces, bliss, and dejavu [McKay1981, McKay2014, Junttila2007, Anders2021](@cite). It is the graph engine of [KeldyshContraction.jl](https://github.com/oameye/KeldyshContraction.jl).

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

## Domain showcase

The worked examples demonstrate `GraphCombinations.jl` across physics, quantum computing, optimization, chemistry, and combinatorics:

- [Feynman diagrams](examples/phi_four_topologies.md): scalar ``\phi^4`` propagator topologies, exact Wick weights, and symmetry factors from first through fourth order.
- [2PI vacuum and Keldysh fermions](examples/keldysh_fermionic_diagrams.md): 2-to-5-loop Luttinger-Ward vacuum topologies, Grassmann parity cancellation with [`MatchingSigns`](@ref), and online causal pruning via [`AbstractTransport`](@ref).
- [Quantum LDPC code automorphisms](examples/qldpc_code_automorphisms.md): CSS and ZX-duality symmetries of Steane, Reed-Muller, Bring's, IBM Bivariate Bicycle, and Gross codes, with ``\mathbb{F}_2`` logical Clifford extraction.
- [Symmetry reduction in optimization](examples/symmetry_reduction_optimization.md): 2-orbit SDP reduction for Lovász ``\vartheta``, spurious-symmetry-free SAT CNF graphs with `BreakID`-style lex-leader clauses, and reflection-symmetry MIP detection.
- [Molecular isomers and symmetry](examples/molecular_isomers_symmetry.md): alkane, alcohol/ether, and unsaturated hydrocarbon enumeration, symmetry numbers, and reaction-network deduplication.
- [Breaking 1-WL on SRGs](examples/breaking_1wl_srg.md): pure-Julia 1-WL color refinement contrasted with exact canonicalization on strongly regular graphs.
- [Symbolic tensor canonicalization](examples/butler_portugal_tensors.md): colored Riemann symmetry gadgets, ``\mathbb{Z}_2`` parity-character zero-tensor detection, and cubic curvature invariants.

See [Benchmarks & solver comparison](comparison.md) for head-to-head timings against natively compiled `densenauty`, `sparsenauty`, `Traces`, `bliss`, and `dejavu`.

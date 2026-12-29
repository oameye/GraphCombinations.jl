```@raw html
---
layout: home

hero:
  name: GraphCombinations.jl
  text: Canonical forms, automorphism groups, and isomorphism-free generation of colored multigraphs
  tagline: Pure-Julia canonical labeling, exact BSGS permutation groups and signed double cosets, exact subgraph embeddings, and isomorphism-free multigraph generation with 0 B warmed allocations.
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
    title: Zero-alloc canonicalization & hashing
    details: canonicalize!, canonical_hash128!, is_isomorphic!, and isomorphism! handle colored multigraphs and direct Graphs.SimpleGraph/SimpleDiGraph inputs with 0 B warmed allocations across O(n), twin-quotient, 64..512-bit packed, and sparse kernels.
  - icon: "|Aut|"
    title: Exact groups, BSGS & double cosets
    details: automorphism_group returns exact arbitrary-precision group orders, orbits, and sparse generators; PermutationBSGS powers stabilizers, orbit projection, and Butler-Portugal signed double-coset canonicalization with PairSymmetry.
  - icon: "G"
    title: Isomorphism-free multigraph generation
    details: McKay edge- and vertex-augmentation canonical construction paths enumerate degree sequences, port matchings, and simple/bipartite graphs with in-flight edge-connectivity and girth pruning, custom AbstractTransport weights, threading, and sharding.
  - icon: "⬡"
    title: Exact subgraph matching
    details: has_embedding, find_embedding, foreach_embedding, and count_embeddings solve induced and monomorphic matching on colored multigraphs and digraphs with Grochow-Kellis symmetry breaking, custom vertex/edge predicates, mandatory/forbidden pins, and bitset intersection.
  - icon: "⚡"
    title: Faster than native C/C++ solvers
    details: 0.60x geometric mean vs the fastest of nauty, Traces, and bliss on the 195-run core suite and 0.48x on the 44-graph extreme frontier (up to 50,000 vertices), plus a standalone --trim=safe C-ABI library in cabi/.
  - icon: "↺"
    title: Dynamic edits & lazy caching
    details: DynamicCanonicalState provides nested checkpoint!/rollback!, surviving automorphisms, edge stabilizers, and exact symmetry-factor ratios, paired with a 1-WL-indexed CanonicalCache.
---
```

```@meta
CurrentModule = GraphCombinations
```

GraphCombinations.jl started as a Julia port of a Mathematica approach to generating Feynman diagrams, described in [this Mathematica StackExchange post](https://mathematica.stackexchange.com/questions/170268/how-to-generate-all-feynman-diagrams-with-mathematica) by AccidentalFourierTransform. Generating each topology once requires deciding when two graphs are isomorphic, so the package grew a full multi-kernel canonical labeling, certified permutation-group, and isomorphism-free generation engine in the individualization-refinement and canonical-augmentation traditions of nauty, Traces, bliss, and dejavu [McKay1981, McKay1998, McKay2014, Junttila2007, Anders2021](@cite). It is the graph engine of [KeldyshContraction.jl](https://github.com/oameye/KeldyshContraction.jl).

## Quick start

Install the package with Julia's package manager:

```julia-repl
pkg> add GraphCombinations
```

The connected topologies of ``\phi^4`` theory at second order have two external legs and two interaction vertices of degree four:

```@example home
using GraphCombinations

p = DegreeHistogram([2, 0, 0, 2])
[(r.weight, symmetry_factor(p, r)) for r in generate_graphs(p)]
```

Each topology comes with its exact number of Wick contractions and its symmetry factor. The same canonical labeling is available for any colored graph:

```@example home
g = ColoredGraph([1, 1, 2], [1 => 3, 2 => 3])
group_order(canonicalize(g))
```

## Domain showcase

Nine executable worked examples demonstrate `GraphCombinations.jl` across quantum field theory, statistical mechanics, quantum computing, optimization, chemistry, combinatorics, symbolic tensors, and high-throughput graph mining:

### Quantum physics and statistical mechanics

- [Feynman diagrams](examples/phi_four_topologies.md): scalar ``\phi^4`` propagator topologies, exact Wick weights, and symmetry factors from first through fourth order.
- [2PI vacuum and Keldysh fermions](examples/keldysh_fermionic_diagrams.md): native in-flight 3-edge-connected (2PI) Luttinger-Ward vacuum topologies through 7 loops (`L = 2..7`) via `min_edge_connectivity=3`, orbit-cutting functional derivatives (``\Phi[G] \to \Sigma[G]``) using [`edge_orbits`](@ref), Grassmann [`MatchingSigns`](@ref), and online causal pruning.
- [NLCE on 2D and Kitaev lattices](examples/nlce_frustrated_lattice.md): exact 2D square site clusters (OEIS A001168) and isotropic vs. 3-color Kitaev honeycomb cluster splitting built with [`canonicalize!`](@ref), Grochow-Kellis [`count_embeddings`](@ref), poset Mobius inversion, and exact 2D Ising NLCE convergence onto Onsager's solution.

### Quantum information, optimization, and chemistry

- [Quantum LDPC code automorphisms](examples/qldpc_code_automorphisms.md): CSS and ZX-duality symmetries of Steane, Reed-Muller, IBM Bivariate Bicycle, and Gross codes, with ``\mathbb{F}_2`` logical Clifford extraction.
- [Symmetry reduction in optimization](examples/symmetry_reduction_optimization.md): 2-orbit SDP reduction for Lovász ``\vartheta`` via [`project_invariant`](@ref) and [`edge_orbits`](@ref), plus unified literal-incidence symmetry detection for SAT and MIP.
- [Molecular isomers and symmetry](examples/molecular_isomers_symmetry.md): alkane and unsaturated hydrocarbon enumeration via [`SimpleGraphs`](@ref) and [`Multigraphs`](@ref), graph automorphism orders vs. 3D symmetry numbers, and reaction-network deduplication.

### Combinatorics, tensors, and graph computing

- [Breaking 1-WL on SRGs](examples/breaking_1wl_srg.md): pure-Julia 1-WL color refinement contrasted with exact canonicalization on strongly regular graphs.
- [Symbolic tensor canonicalization](examples/butler_portugal_tensors.md): certified [`PermutationBSGS`](@ref), [`PairSymmetry`](@ref), and Butler-Portugal [`double_coset_canonicalize`](@ref) with exact zero-tensor certificates, Niehoff rank-12 symmetric-block collapse, and cubic Riemann scalar invariants.
- [High-throughput ego-net hashing](examples/high_throughput_hashing.md): `0 B` direct `Graphs.SimpleGraph` hashing on 20,000 local ego-nets, task-local multithreaded deduplication, exact zero-collision certification via [`is_isomorphic!`](@ref), and motif ranking.

See [Benchmarks & solver comparison](comparison.md) for head-to-head timings against natively compiled `densenauty`, `sparsenauty`, `Traces`, `bliss`, and `dejavu`, and `cabi/` for the standalone `--trim=safe` shared library.

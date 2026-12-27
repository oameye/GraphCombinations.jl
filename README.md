# GraphCombinations.jl

[![docs](https://img.shields.io/badge/docs-online-blue.svg)](https://oameye.github.io/GraphCombinations.jl/)
[![codecov](https://codecov.io/gh/oameye/GraphCombinations.jl/branch/main/graph/badge.svg)](https://app.codecov.io/gh/oameye/GraphCombinations.jl)
[![Benchmarks](https://github.com/oameye/GraphCombinations.jl/actions/workflows/Benchmarks.yaml/badge.svg?branch=main)](https://oameye.github.io/GraphCombinations.jl/benchmarks/)

[![Code Style: Blue](https://img.shields.io/badge/blue%20style%20-%20blue-4495d1.svg)](https://github.com/JuliaDiff/BlueStyle)
[![Aqua QA](https://raw.githubusercontent.com/JuliaTesting/Aqua.jl/master/badge.svg)](https://github.com/JuliaTesting/Aqua.jl)
[![jet](https://img.shields.io/badge/%F0%9F%9B%A9%EF%B8%8F_tested_with_JET.jl-233f9a)](https://github.com/aviatesk/JET.jl)
[![StrictMode](https://img.shields.io/badge/tested_with-StrictMode.jl-blue)](https://github.com/el-oso/StrictMode.jl)

GraphCombinations.jl is a pure-Julia engine for exact canonical labeling, automorphism groups, and isomorphism-free multigraph generation on colored graphs and digraphs.

Across native `-O3` C/C++ builds of `densenauty`, `sparsenauty`, `Traces`, `bliss`, and `dejavu`, `canonicalize!` achieves a **0.53x** geometric-mean runtime ratio against the fastest reference canonicalizer on the 65-graph core suite (`n = 10..10000`) and **0.41x** on the 44-graph extreme frontier suite (`n = 70..50000`), with **0 B** warmed allocations and exact `group_order` agreement across all solvers.

## Canonicalization and automorphism groups

```julia
using GraphCombinations

g = ColoredGraph([1, 1, 2], [1 => 3, 2 => 3])
c = canonicalize(g)
group_order(c)       # 2
canonical_form(g, c) # the canonical image
```

`canonicalize` handles directed and undirected graphs with vertex colors, edge colors, parallel edges, and self-loops, selecting automatically among `O(n)` structural tree/cycle kernels, exact twin-module quotienting, 64/128/256/512-bit packed bitset kernels, and a 2-queue sparse individualization-refinement solver with incremental Schreier-Sims pruning. `canonicalize!(ws, g)` reuses a `CanonicalizationWorkspace` with `0 B` warmed allocations. `is_isomorphic`, `isomorphism`, and `automorphism_group` build on the same engine.

## Isomorphism-free multigraph generation

A `DegreeHistogram` `n` uses `n[k]` for the number of degree-`k` vertices. Degree-1 vertices are fixed external legs; internal vertices are quotient-labeled under degree-preserving relabelings. Parallel edges and self-loops/tadpoles are supported.

```julia
p = DegreeHistogram([2, 0, 0, 2])
graphs = generate_graphs(p, Connected)
```

Each result `r` holds `r.graph`, the class's `canonical_form` as a `ColoredGraph`, and `r.weight`, the exact number of labeled half-edge matchings in the class. The symmetry factor of the topology is `symmetry_factor(p, r)`. Pass `AnyConnectivity` instead of `Connected` to keep disconnected graphs.

The generator enumerates degree-constrained multigraphs directly rather than constructing all Wick pairings first, combining direct canonicalization on small sectors with multiplicity-row state reduction on larger ones. Representatives, ordering, and weights are deterministic and exact.

### Explicit degree sequences

`DegreeSequence` specifies explicit vertex degrees and colors directly, with an optional symmetric color-pair admissibility matrix:

```julia
p = DegreeSequence([1, 1, 4, 4], [1, 2, 3, 3])
graphs = generate_graphs(p, Connected)
```

### Colored-port matching and transports

For directed, typed half-edge matchings, `PortMatching` generates canonical classes of directed colored multigraphs. Signed or pruned consumers pass an `AbstractTransport{W}` (including the built-in `MatchingSigns` for anticommuting fields or `PrunedMultiplicities` for online pruning):

```julia
p = PortMatching(ones(Int, 3, 1), ones(Int, 3, 1))
graphs = generate_graphs(p, AnyConnectivity)
```

## Domain showcase

Worked, self-contained examples in `examples/` cover seven application areas:

- **Feynman diagrams (`examples/phi_four_topologies.jl`)**: scalar $\phi^4$ propagator topologies, Wick weights, and symmetry factors through fourth order.
- **2PI vacuum and Keldysh fermions (`examples/keldysh_fermionic_diagrams.jl`)**: 2-to-5-loop 2PI Luttinger-Ward vacuum topologies ($\Phi[G]$), `MatchingSigns` parity cancellation, and online causal pruning with `AbstractTransport{BigInt}`.
- **Quantum LDPC codes (`examples/qldpc_code_automorphisms.jl`)**: exact CSS and ZX-duality automorphism groups for Steane `[[7,1,3]]`, Reed-Muller `[[15,1,3]]`, Bring's `[[30,8,3]]`, IBM Bivariate Bicycle `[[72,12,6]]`, and Gross `[[144,12,12]]`, with $\mathbb{F}_2$ extraction of transversal logical Clifford gates.
- **Optimization symmetry reduction (`examples/symmetry_reduction_optimization.jl`)**: exact 2-orbit SDP reduction for Lovasz $\vartheta$, spurious-symmetry-free SAT CNF graphs with `BreakID`-style lex-leader clauses, and reflection-symmetry MIP detection graphs.
- **Molecular isomers and symmetry (`examples/molecular_isomers_symmetry.jl`)**: alkane ($\mathrm{C}_k\mathrm{H}_{2k+2}$), $\mathrm{C}_4\mathrm{H}_{10}\mathrm{O}$, and $\mathrm{C}_4\mathrm{H}_6$ constitutional isomers, statistical-mechanics symmetry numbers, and ethanol reaction-network deduplication.
- **Breaking 1-WL on SRGs (`examples/breaking_1wl_srg.jl`)**: 15-line 1-WL color refinement contrasted with exact canonicalization on $\mathrm{Rook}(4)$ vs. $\mathrm{Shrikhande}$, cyclic vs. broken $L_{12}$, and $\mathrm{STS}(15)$.
- **Symbolic tensor canonicalization (`examples/butler_portugal_tensors.jl`)**: colored Riemann $R_{abcd}$ ($D_4$) symmetry gadgets, $\mathbb{Z}_2$ character zero-tensor detection, and cubic Riemann scalar invariants.

The package started as a Julia port of [this Mathematica StackExchange post](https://mathematica.stackexchange.com/questions/170268/how-to-generate-all-feynman-diagrams-with-mathematica) by AccidentalFourierTransform, and serves as the graph engine of [KeldyshContraction.jl](https://github.com/oameye/KeldyshContraction.jl).

# GraphCombinations.jl

[![docs](https://img.shields.io/badge/docs-online-blue.svg)](https://oameye.github.io/GraphCombinations.jl/)
[![codecov](https://codecov.io/gh/oameye/GraphCombinations.jl/branch/main/graph/badge.svg)](https://app.codecov.io/gh/oameye/GraphCombinations.jl)
[![Benchmarks](https://github.com/oameye/GraphCombinations.jl/actions/workflows/Benchmarks.yaml/badge.svg?branch=main)](https://oameye.github.io/GraphCombinations.jl/benchmarks/)

[![Code Style: Blue](https://img.shields.io/badge/blue%20style%20-%20blue-4495d1.svg)](https://github.com/JuliaDiff/BlueStyle)
[![Aqua QA](https://raw.githubusercontent.com/JuliaTesting/Aqua.jl/master/badge.svg)](https://github.com/JuliaTesting/Aqua.jl)
[![jet](https://img.shields.io/badge/%F0%9F%9B%A9%EF%B8%8F_tested_with_JET.jl-233f9a)](https://github.com/aviatesk/JET.jl)
[![StrictMode](https://img.shields.io/badge/tested_with-StrictMode.jl-blue)](https://github.com/el-oso/StrictMode.jl)

GraphCombinations.jl is a pure-Julia, zero-dependency engine for exact canonical labeling, automorphism groups, certified permutation BSGS and signed double-coset canonicalization, exact subgraph embedding counting, and isomorphism-free multigraph generation on colored graphs and digraphs.

Across native `-O3 -march=native` C/C++ builds of `densenauty`, `sparsenauty`, `Traces`, `bliss`, `dejavu`, `sassy+Traces`, `sassy+nauty`, and `sassy+bliss` (single-threaded on exclusive Intel Xeon E5-2680 v3 nodes, Julia 1.13.5), `canonicalize!` achieves a **0.60x** geometric-mean runtime ratio against the fastest reference canonicalizer on the 65-graph core suite (195 runs across 3 random relabelings, `n = 10..10000`, 69.7% fastest overall), **0.48x** on the 44-graph extreme frontier suite (`n = 70..50000`, 75.0% fastest overall), **0.67x** on augmented Miyazaki (`mz_aug`, 3/3 wins), and **0.39x** on multi-edge-colored graphs (`edge_colored`, 18/18 wins). Both `canonicalize!` and `automorphism_group!` allocate **0 B** after warmup with exact `log10(|Aut|)` agreement across all solvers.

## Canonicalization, hashing, and isomorphism

```julia
using GraphCombinations

g = ColoredGraph([1, 1, 2], [1 => 3, 2 => 3])
c = canonicalize(g)
group_order(c)       # 2
canonical_form(g, c) # the canonical image
```

`canonicalize` handles directed and undirected graphs with vertex colors, native multi-edge colors, parallel edges, and self-loops, selecting automatically among `O(n)` structural tree/cycle kernels, canonical-safe sparse preprocessing (exact twin-module quotienting, iterative 2-core tree appendage peeling, and root 1-WL singleton-cell stripping), unified parametric `Packed64`/`128`/`256`/`512` bitset kernels with Traces-style mid-refinement trace aborts and shallow-BFS SRG lookahead, and a 2-queue sparse individualization-refinement solver with dynamic component recursion and Schreier-Sims targeted walks.

Workspace-reusing verbs (`canonicalize!`, `automorphism_group!`, `canonicalize_with_group!`, `canonical_hash128!`, `is_isomorphic!`, `isomorphism!`) allocate **0 B** after warmup on both `ColoredGraph`/`ColoredDiGraph` and direct `Graphs.SimpleGraph`/`Graphs.SimpleDiGraph` inputs. For incremental graph edits and local search, `DynamicCanonicalState` provides nested `checkpoint!`/`rollback!`, surviving automorphisms, edge stabilizers, and exact multigraph symmetry-factor ratios alongside a 1-WL-indexed `CanonicalCache`.

## Certified BSGS and signed double-coset canonicalization

Convert any `AutomorphismGroup` or signed generator set into a certified base and strong generating set (`PermutationBSGS` via `bsgs`) for membership testing, point and pair stabilizers, uniform sampling, and invariant projection (`project_invariant`). Combined with `PairSymmetry` (symmetric, antisymmetric, or oriented paired-slot symmetry groups $C_2 \wr S_m$ and $S_m$), `double_coset_canonicalize` performs Butler-Portugal signed double-coset canonicalization with exact `sign == 0` vanishing certificates and Niehoff polynomial-time symmetric-block collapse.

## Isomorphism-free multigraph generation and structural constraints

`generate_graphs` and streaming `foreach_graph` enumerate isomorphism classes via McKay edge-augmentation and vertex-augmentation canonical construction paths (`DegreeHistogram`, `DegreeSequence`, `PortMatching`, `SimpleGraphs`, `BipartiteGraphs`, `Multigraphs`) with optional multithreading (`threads=true`) and disjoint sharding (`shard=(res, mod)`):

```julia
p = DegreeHistogram([2, 0, 0, 2])
graphs = generate_graphs(p, Connected)
```

Each result `r` holds `r.graph`, the class's `canonical_form`, and `r.weight`, the exact number of labeled half-edge matchings in the class (`symmetry_factor(p, r)` returns the multigraph symmetry factor). Pass `min_edge_connectivity=2` or `3`, `bridge_free=true`, `min_girth`, `allow_loops=false`, or `GraphConstraints` for sound monotone in-flight pruning (`is_bridge_free`, `is_2edge_connected`, `is_3edge_connected`, `satisfies_constraints`), `MatchingSigns` for permutation-parity signed matchings, or any custom `AbstractTransport{W}` for algebraic weights and online pruning.

## Exact subgraph embedding counting

`count_embeddings` counts exact unlabeled induced (`induced=true`) and edge-monomorphic (`induced=false`) subgraph embeddings across vertex-colored and edge-colored multigraphs and digraphs using Grochow-Kellis BSGS symmetry-breaking, RI connectivity-first matching order, and bitset intersection.

## Formal verification, standalone C-ABI, and 8-solver benchmark harness

- **`verification/lean/`:** machine-checked Lean `4.37.1` formal verification suite covering the core mathematical invariants and soundness theorems across canonicalization, 1-WL singleton stripping, 2-core leaf peeling, twin-module quotienting, monotone constraint pruning, BSGS sifting, Butler-Portugal double-coset canonicalization, McKay CCP enumeration, and dynamic symmetry-factor ratios (57 audited theorems, `0 sorry`, zero external dependencies, verified in CI via `.github/workflows/Lean.yml`).
- **`cabi/`:** compiles a standalone `--trim=safe` shared library (`libgraphcombinations.so`, `make cabi`) with 0-based CSR entrypoints and per-thread workspaces for C, C++, Python (`ctypes`), and Rust callers.
- **`benchmarks/solver_suite/`:** reproducible benchmark and cross-verification harness against pinned native `-O3` builds of `densenauty`, `sparsenauty`, `Traces`, `bliss`, `dejavu`, `sassy+Traces`, `sassy+nauty`, and `sassy+bliss` across core, frontier, and DIMACS corpora.

## Domain showcase

Nine executable, self-contained `Literate.jl` examples in `examples/` cover quantum physics, statistical mechanics, quantum computing, optimization, chemistry, combinatorics, symbolic tensors, and graph mining:

- **Feynman diagrams (`examples/phi_four_topologies.jl`):** scalar $\phi^4$ propagator topologies, Wick weights, and symmetry factors through fourth order.
- **2PI vacuum and Keldysh fermions (`examples/keldysh_fermionic_diagrams.jl`):** native in-flight 3-edge-connected (2PI) Luttinger-Ward topologies through 7 loops (`L = 2..7`, `min_edge_connectivity=3`), orbit-cutting functional derivatives ($\Phi[G] \to \Sigma[G] \to \Gamma_{\text{2PI}}^{(4)}[G]$) built on `edge_orbits`, custom $(-N_f)^L$ `AbstractTransport` weighting, `MatchingSigns` cancellation, and online causal pruning.
- **NLCE on frustrated lattices (`examples/nlce_frustrated_lattice.jl`):** self-contained Redelmeier lattice-cluster enumeration deduplicated via `canonicalize!`, exact 2D square site clusters (OEIS A001168), isotropic vs. 3-color Kitaev honeycomb cluster splitting with exact multiplicity conservation, Grochow-Kellis `count_embeddings`, upper-triangular Mobius inversion, and exact 2D Ising NLCE convergence onto Onsager's solution.
- **Quantum LDPC codes (`examples/qldpc_code_automorphisms.jl`):** exact CSS and ZX-duality automorphism groups for Steane `[[7,1,3]]`, Reed-Muller `[[15,1,3]]`, Bring's `[[30,8,3]]`, IBM Bivariate Bicycle `[[72,12,6]]`, and Gross `[[144,12,12]]`, with $\mathbb{F}_2$ extraction of transversal logical Clifford gates.
- **Optimization symmetry reduction (`examples/symmetry_reduction_optimization.jl`):** exact 2-orbit SDP reduction for Lovasz $\vartheta$, spurious-symmetry-free SAT CNF graphs with `BreakID`-style lex-leader clauses, and reflection-symmetry MIP detection graphs.
- **Molecular isomers and symmetry (`examples/molecular_isomers_symmetry.jl`):** alkane ($\mathrm{C}_k\mathrm{H}_{2k+2}$), $\mathrm{C}_4\mathrm{H}_{10}\mathrm{O}$, and $\mathrm{C}_4\mathrm{H}_6$ constitutional isomers, statistical-mechanics symmetry numbers, and ethanol reaction-network deduplication.
- **Breaking 1-WL on SRGs (`examples/breaking_1wl_srg.jl`):** 15-line 1-WL color refinement contrasted with exact canonicalization on $\mathrm{Rook}(4)$ vs. $\mathrm{Shrikhande}$, cyclic vs. broken $L_{12}$, and $\mathrm{STS}(15)$.
- **Symbolic tensor canonicalization (`examples/butler_portugal_tensors.jl`):** certified `PermutationBSGS`, `PairSymmetry`, and Butler-Portugal `double_coset_canonicalize` with exact zero-tensor certificates, Niehoff rank-12 symmetric-block collapse, and cubic Riemann scalar invariants.
- **High-throughput ego-net hashing (`examples/high_throughput_hashing.jl`):** `0 B` direct `Graphs.SimpleGraph` hashing of 20,000 induced ego-nets, task-local multithreaded deduplication, exact zero-collision certification via `is_isomorphic!`, and top-6 motif ranking.

The package started as a Julia port of [this Mathematica StackExchange post](https://mathematica.stackexchange.com/questions/170268/how-to-generate-all-feynman-diagrams-with-mathematica) by AccidentalFourierTransform, and serves as the graph engine of [KeldyshContraction.jl](https://github.com/oameye/KeldyshContraction.jl).

<p align="center">
  <img src="assets/logo.svg" alt="GraphCombinations.jl logo" width="160"/>
</p>

# GraphCombinations.jl

[![Docs Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://oameye.github.io/GraphCombinations.jl/stable/)
[![Docs Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://oameye.github.io/GraphCombinations.jl/dev/)
[![codecov](https://codecov.io/gh/oameye/GraphCombinations.jl/branch/main/graph/badge.svg)](https://app.codecov.io/gh/oameye/GraphCombinations.jl)
[![Benchmarks](https://github.com/oameye/GraphCombinations.jl/actions/workflows/BenchmarkTracking.yml/badge.svg?branch=main)](https://oameye.github.io/GraphCombinations.jl/benchmarks/)
[![Code Style: Blue](https://img.shields.io/badge/code%20style-blue-4495d1.svg)](https://github.com/JuliaDiff/BlueStyle)
[![Aqua QA](https://raw.githubusercontent.com/JuliaTesting/Aqua.jl/master/badge.svg)](https://github.com/JuliaTesting/Aqua.jl)
[![JET](https://img.shields.io/badge/tested%20with-JET.jl-233f9a)](https://github.com/aviatesk/JET.jl)
[![StrictMode](https://img.shields.io/badge/tested%20with-StrictMode.jl-blue)](https://github.com/el-oso/StrictMode.jl)

**GraphCombinations.jl** is a pure-Julia, zero-dependency package for exact graph canonicalization, automorphism groups, certified permutation BSGS and signed double-coset canonicalization, VF2-superset subgraph matching, and isomorphism-free multigraph generation.

It supports vertex-colored, edge-colored, directed, and undirected multigraphs with self-loops, allocates **0 B** after warmup on workspace-reusing `!` verbs, compiles cleanly under Julia's `--trim=safe`, and outperforms native `-O3` C/C++ builds of `nauty`, `Traces`, `bliss`, and `dejavu` across core and frontier benchmark suites (see the [solver comparison](https://oameye.github.io/GraphCombinations.jl/stable/comparison/)).

## Installation

Requires Julia `>= 1.10`. GraphCombinations.jl has zero hard dependencies; optional integrations load automatically as package extensions.

```julia-repl
pkg> add GraphCombinations
```

## Quick start

### Canonicalization, hashing, and isomorphism

```julia
using GraphCombinations

g = ColoredGraph([2, 1, 1, 1, 1], [1 => 2, 1 => 3, 2 => 3, 2 => 4, 3 => 5, 4 => 5])
h = relabel(g, [3, 5, 1, 4, 2])

c = canonicalize(g)
group_order(c)         # 2
canonical_form(g, c) == canonical_form(h)   # true

is_isomorphic(g, h)    # true
found, perm = isomorphism(g, h)
```

In hot loops, reuse a `CanonicalizationWorkspace` with `canonicalize!`, `automorphism_group!`, `canonicalize_with_group!`, `canonical_hash128!`, `is_isomorphic!`, or `isomorphism!` for **0 B** warmed allocations.

### Exact subgraph matching

Search for induced or edge-monomorphic embeddings with Grochow–Kellis symmetry breaking, custom `vertex_relation`/`edge_relation` predicates, `mandatory`/`forbidden` pins, `max_matches`, and `timeout`:

```julia
tri = ColoredGraph([2, 1, 1], [1 => 2, 2 => 3, 3 => 1])
has_embedding(tri, h)                # true
ok, phi = find_embedding(tri, h)     # (true, [...])
count_embeddings(tri, h)             # 1 (unlabeled modulo Aut(tri))
```

### Automorphism groups, BSGS, and double cosets

```julia
G = automorphism_group(g)
vertex_orbits(G)       # [[1], [2, 3], [4, 5]]

B = bsgs(G)            # certified base and strong generating set
group_order(B)         # 2

# Butler-Portugal signed double-coset canonicalization
S = bsgs(4, [[2, 1, 3, 4], [3, 4, 1, 2]]; signs=Int8[-1, 1])
D = PairSymmetry([(1, 2), (3, 4)], AntisymmetricPair)
canon, sign = double_coset_canonicalize(S, D, [1, 2, 3, 4])
```

### Isomorphism-free graph generation

Enumerate non-isomorphic simple, bipartite, degree-constrained, or port-matched multigraphs directly in canonical form, with optional in-flight connectivity, girth, or multiplicity constraints:

```julia
# All 6 non-isomorphic connected simple graphs on 4 vertices
connected4 = generate_graphs(SimpleGraphs(4))

# Stream 2-edge-connected loopless multigraphs with multithreading
p = DegreeHistogram([2, 0, 0, 2])
foreach_graph(p; allow_loops=false, min_edge_connectivity=2, threads=true) do r
    # process canonical representative r.graph and weight r.weight
end
```

## Highlights

- **Canonicalization, hashing, and dynamic edits:** exact canonical forms, 128-bit canonical hashes, and isomorphism witnesses for colored multigraphs and digraphs; `DynamicCanonicalState` for incremental edits with `checkpoint!`/`rollback!`, edge stabilizers, and exact symmetry-factor ratios; 1-WL-indexed `CanonicalCache`.
- **Certified permutation groups:** arbitrary-precision `AutomorphismGroup`, `PermutationBSGS` (`orbit`, `stabilizer`, `setwise_pair_stabilizer`, `project_invariant`, `conjugate`, `relabel`, `foreach_permutation`, `orbit_representatives`, uniform sampling), and Butler–Portugal `double_coset_canonicalize` with `PairSymmetry` (`SymmetricPair`, `AntisymmetricPair`, `OrientedPair`).
- **VF2-superset subgraph matching:** `has_embedding`, `find_embedding`, `foreach_embedding`, and `count_embeddings` for induced and edge-monomorphic matching with Grochow–Kellis symmetry breaking, non-transitive `vertex_relation`/`edge_relation` predicates, `mandatory`/`forbidden` pins, `max_matches`, and `timeout`.
- **Isomorphism-free generation:** McKay canonical construction paths over `SimpleGraphs` and `BipartiteGraphs` (with hereditary `forbidden` subgraph pruning), `Multigraphs`, `EdgeColoredGraphs` (fixed-palette and `edge_color_symmetry=true`), `SimpleDiGraphs`, `OrientedGraphs`, `Tournaments`, `DegreeHistogram`, `DegreeSequence`, `PortMatching`, and `UndirectedPortMatching`, with `GraphConstraints` (`is_bridge_free`, `is_2edge_connected`, `is_3edge_connected`), `MatchingSigns`, custom `AbstractTransport` weights, multithreading (`threads=true`), and disjoint sharding (`shard=(res, mod)`).
- **Zero-dependency extensions:** automatic weak-dependency integration with `Graphs.jl` (0 B `!` verbs on `SimpleGraph`/`SimpleDiGraph` plus `AbstractGraph` fallbacks), `PermutationGroups.jl`, `Random`, and `ChainRulesCore.jl`.
- **Standalone C-ABI and formal proofs:**
  - `cabi/`: builds a standalone `--trim=safe` shared library (`make cabi`) for C, C++, Python, and Rust callers.
  - `verification/lean/`: 57 machine-checked Lean 4 theorems (`0 sorry`, zero external dependencies, `make lean`) verifying the core algebraic and pruning invariants.
  - `benchmarks/solver_suite/`: reproducible cross-verification and timing harness against native `nauty`, `Traces`, `bliss`, `dejavu`, and `sassy`.

## Documentation and examples

- [**Manual & API reference**](https://oameye.github.io/GraphCombinations.jl/stable/manual/getting_started/): getting started, graphs, canonical forms, automorphisms and BSGS, subgraph matching, generation, custom transports, and performance.
- [**Worked examples**](https://oameye.github.io/GraphCombinations.jl/stable/examples/phi_four_topologies/): 9 executable `Literate.jl` examples in `examples/` spanning Feynman and 2PI Keldysh diagrams, NLCE on 2D and Kitaev lattices, quantum LDPC codes, optimization symmetry reduction, molecular isomers, strongly regular graphs, symbolic Riemann tensors, and high-throughput ego-net hashing.
- [**Benchmarks & solver comparison**](https://oameye.github.io/GraphCombinations.jl/stable/comparison/): head-to-head benchmarks against `densenauty`, `sparsenauty`, `Traces`, `bliss`, `dejavu`, and `sassy`, plus continuous regression tracking.

## Acknowledgments

GraphCombinations.jl started as a Julia port of [this Mathematica StackExchange post](https://mathematica.stackexchange.com/questions/170268/how-to-generate-all-feynman-diagrams-with-mathematica) by AccidentalFourierTransform and serves as the graph engine of [KeldyshContraction.jl](https://github.com/oameye/KeldyshContraction.jl).

# Changelog

All notable changes to `GraphCombinations.jl` are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and this
project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [v0.9.4]

### Changed

- **Worked examples:** more pages draw their graphs: the lattice clusters, the isomers of C4H6, the
  Steane code, the Petersen graph, and the diagrams on the Keldysh contour.

## [v0.9.3]

### Changed

- **Manual:** the home page and all manual pages are rewritten in plainer language, with one small
  step per code block.

## [v0.9.2]

### Changed

- **Worked examples:** all pages are rewritten in plainer language, with clearer tables and shorter
  code. Two-particle irreducible diagrams now have a page of their own.

## [v0.9.1]

### Changed

- **Comparison with nauty, Traces, bliss, dejavu, and sassy:** measured again with one reproducible
  suite (`benchmarks/solver_suite/compare.jl`) on graphs from the nauty and Traces library and on
  small random graphs, and lists where other solvers are faster.

## [v0.9.0]

### Added

- **In-flight hereditary `forbidden` subgraph pruning on `SimpleGraphs` and `BipartiteGraphs`:**
  accepts `ColoredGraph` or `EmbeddingPattern` patterns via the `forbidden` keyword and prunes
  forbidden induced or monomorphic subgraphs during McKay vertex-augmentation using
  zero-allocation pinned bitset checks directly on the search adjacency masks (with automatic
  `min_girth = 4` upgrade for monochrome triangles).
- **`EdgeColoredGraphs`, `SimpleDiGraphs`, `OrientedGraphs`, and `Tournaments` generation:**
  exported `EdgeColoredGraphs` (fixed-palette and `edge_color_symmetry = true` colorblind
  modes), `SimpleDiGraphs`, `OrientedGraphs`, and `Tournaments`, backed by a stabilizer-chain
  canonical edge-decoration engine (also accelerating `Multigraphs`) and a dedicated
  vertex-by-vertex McKay canonical augmentation kernel for tournaments.
- **`PermutationBSGS` and `AutomorphismGroup` completeness:** added `relabel` (pullback,
  matching `relabel(g, p)`) and exported `conjugate` (pushforward `p G p^{-1}`) on both
  `AutomorphismGroup` and `PermutationBSGS`, deterministic iteration (`Base.iterate`,
  `Base.isempty`) and zero-allocation streaming (`foreach_permutation`), and symmetry-aware
  orbit representatives for unordered `k`-subsets and ordered `k`-tuples
  (`orbit_representatives`, `foreach_orbit_representative`).

## [v0.8.3]

### Added

- **Reusable compiled subgraph patterns & zero-allocation hot loops:** exported
  `EmbeddingPattern`, `EmbeddingWorkspace`, `has_embedding!`, `find_embedding!`,
  `count_embeddings!`, and `foreach_embedding!` (alongside non-mutating overloads on
  `EmbeddingPattern`). Precomputes pattern CSR, RI matching order, back-edge tables, and
  Grochow-Kellis BSGS symmetry constraints once per pattern, with a direct zero-allocation
  `UInt64`/`UInt128` bitset host loader for simple single-edge-color hosts up to 128
  vertices.

### Changed

- **Faster one-shot `has_embedding`:** switched `has_embedding` to a zero-allocation
  decision sink and added a domain-union early rejection before BSGS construction.

## [v0.8.2]

### Added

- **Undirected port matching & pruned/Pfaffian signs:** exported `UndirectedPortMatching`
  and `vertex_ports` alongside public `UndirectedPortState`, `port_counts`,
  `PrunedMatchingSigns`, `PfaffianSigns`, and `PrunedPfaffianSigns` on the canonical
  edge-augmentation engine ([#353]).
- **`Graphs.Experimental` algorithm backend:** exported `GraphCombinationsAlg()` in
  `GraphsExt`, implementing `Graphs.Experimental.IsomorphismAlgorithm` across all nine
  `Graphs.Experimental` isomorphism and subgraph-isomorphism functions (`has_isomorph`,
  `count_isomorph`, `all_isomorph`, `has_subgraphisomorph`, `count_subgraphisomorph`,
  `all_subgraphisomorph`, `has_induced_subgraphisomorph`,
  `count_induced_subgraphisomorph`, `all_induced_subgraphisomorph`) with `vertex_relation`
  and `edge_relation` support ([#355]).

### Changed

- **Julia 1.10 LTS support:** lowered minimum supported Julia version to `1.10` LTS while
  keeping zero hard dependencies by gating `public` declarations on `VERSION >= v"1.11"`
  ([#354]).

## [v0.8.1]

### Added

- **VF2-superset subgraph matching:** exported `has_embedding`, `find_embedding`, and
  `foreach_embedding` alongside extended `count_embeddings`, with public sentinel policies
  `DefaultVertexRelation` and `DefaultEdgeRelation`. Supports induced (`induced=true`) and
  edge-monomorphic (`induced=false`) matching, unlabeled (`labeled=false`) vs. labeled
  (`labeled=true`) enumeration, custom `vertex_relation` and `edge_relation` predicates,
  `mandatory` and `forbidden` vertex pins, `max_matches`, and `timeout`, across colored
  multigraphs, digraphs, and `Graphs.AbstractGraph` inputs ([#349]).

### Changed

- **Documentation & docstrings:** added a dedicated Subgraph matching manual page, a visual
  colored-graph Getting Started guide, a geometric SVG logo and favicon, 24 new runnable
  `jldoctest` examples across primary exported APIs, root `Changelog.md` with `Changelog.jl`,
  and parallel isolated Literate example builds ([#350]).

## [v0.8.0]

`v0.8.0` turns `GraphCombinations.jl` into a full multi-kernel canonical labeling, exact
permutation-group, subgraph-embedding, and isomorphism-free generation engine that outperforms
native `nauty`, `Traces`, `bliss`, and `dejavu` across core and frontier benchmarks with `0 B`
warmed allocations.

### Changed

- **`isomorphism` and `isomorphism!` (breaking):** `isomorphism(g, h)` now returns
  `(true, perm)` on match (including `(true, Int[])` on 0-vertex graphs) and `(false, Int[])`
  on mismatch. `isomorphism!(out, ws, g, h)` is the single `0 B` workspace-reusing form
  (allocating 3- and 5-arg overloads removed).
- **Generation signatures (breaking):** `generate_graphs` and `foreach_graph` use disjoint
  keyword-only and positional `GraphConstraints` forms (`constraints=` keyword removed;
  `connectivity` and `transport` are keywords; `min_edge_connectivity >= 1` with
  `AnyConnectivity` is rejected). `DegreeSequence` and `DegreeHistogram` share
  `AbstractDegreeProblem`, `GeneratedGraph.port_edges` is always concrete
  `Vector{ColoredPortEdge}`, and `shard` defaults to `(0, 1)`.
- **Concrete return and policy types (breaking):** `PairSymmetry` takes the `PairFlip` enum
  (`SymmetricPair`, `AntisymmetricPair`, `OrientedPair`); `cache_stats` returns a concrete
  `CacheStats` struct; `DynamicCanonicalState` exposes symmetric mutating (`!`) and detached
  non-`!` verbs; `group_degree` works on both `AutomorphismGroup` and `PermutationBSGS`, and
  `PermutationBSGS` also exposes `has_character`, `is_vanishing`, `generators`,
  `sparse_generators`, `num_generators`, `generator`, and `vertex_orbits`.
- **Sealed extension boundary:** `GraphsExt` provides `Graphs.AbstractGraph` fallbacks on
  non-`!` verbs alongside direct `0 B` `SimpleGraph`/`SimpleDiGraph` methods, and all package
  extensions use only exported or `public` symbols.

### Added

- **Canonical hashing and direct `Graphs.jl` fast paths:** `0 B` `canonical_hash128!` (and
  `canonical_hash128`), 5-stage `is_isomorphic!` / `isomorphism!`, native multi-edge-color
  canonicalization without subdivision, and `0 B` `GraphBuilder` and `GraphsExt` paths.
- **Sparse automorphism groups, BSGS, and tensor canonicalization:** sparse-support
  `AutomorphismGroup`, `0 B` `automorphism_group!` and `canonicalize_with_group!`,
  `vertex_orbits`, `edge_orbits`, `restrict_to`, certified `PermutationBSGS` (`bsgs`, `orbit`,
  `stabilizer`, `setwise_pair_stabilizer`, `project_invariant`), `PairSymmetry`, and signed
  Butler–Portugal `double_coset_canonicalize` with exact zero-tensor certificates.
- **Isomorphism-free generation and constraints:** McKay vertex- and edge-augmentation
  generators for `SimpleGraphs`, `BipartiteGraphs`, `Multigraphs`, and degree problems;
  streaming `foreach_graph`, multithreading (`threads=true`), and sharding (`shard=(r, m)`);
  `GraphConstraints` with in-flight connectivity, bridge, girth, loop, and multiplicity pruning.
- **Exact subgraph embeddings:** `count_embeddings` for induced and non-induced unlabeled
  embeddings on colored multigraphs and digraphs using Grochow–Kellis BSGS symmetry breaking.
- **Dynamic canonical states and caching:** `DynamicCanonicalState` (`checkpoint!`, `rollback!`,
  `insert_edge!`, `remove_edge!`, `surviving_automorphisms`, `edge_stabilizer`,
  `symmetry_factor_ratio`, `equivalent_edge_orbit`) and 1-WL-indexed `CanonicalCache`.
- **Extensions, C-ABI, formal proofs, and examples:** `PermutationGroupsExt`, `RandomExt`, and
  `ChainRulesCoreExt`; standalone `--trim=safe` C-ABI library in `cabi/` (`make cabi`); Lean 4
  proof suite in `verification/lean/` (`make lean`); reproducible 8-solver benchmark suite in
  `benchmarks/solver_suite/`; and nine domain examples in `examples/`.

### Performance

- **Multi-kernel canonicalization:** `O(n)` tree/cycle kernels, `O(n + m)` twin-module
  quotienting, 2-core leaf peeling, `Packed64`/`128`/`256`/`512` bitset kernels, 2-queue sparse
  refinement, Traces-style early trace aborts, and incremental Schreier–Sims reach `0.60x`
  geomean on the 195-run core suite and `0.48x` on the 44-graph extreme frontier vs. the fastest
  native C/C++ canonicalizer (`0 B` warmed allocations).
- **Automorphism groups and BSGS:** automorphism-only search (`automorphism_group`) reaches
  `0.60x` geomean vs. native `dejavu`, and hybrid random/Sims-Verify BSGS speeds up large wreath
  products by `> 1,500x`.
- **Memory and startup latency:** dynamic `O(n + m)` workspaces cut cold memory by `> 100x` at
  `n = 2000`, with `~32 ms` package load and `< 50 ms` first `canonicalize!`.

## [v0.7.1]

- Added a two-word `UInt128` bitset refinement kernel (`65 <= n <= 128`) and faster sparse
  splitter-queue refinement, bringing canonicalization above 64 vertices to parity with or
  faster than native `nauty` and `Traces`.
- Made sub-workspaces lazy and removed allocations from warmed `canonicalize!` calls above 64
  vertices.
- Replaced the 50,000-element test closure cap with exact Schreier–Sims verification.

## [v0.7.0]

### Changed

- Replaced `AbstractMultiplicities` with `PrunedMultiplicities(rule)` (breaking) so pruning
  rules define `keep(rule, state, added_edge)` without subtyping a fixed-weight transport.
- `generate_graphs` and `generation_statistics` reuse a single canonicalization workspace
  across results (~80% fewer allocations on fourth-order Wick contractions).

## [v0.6.1]

- Added `MatchingSigns` for signed anticommuting `PortMatching` Wick contractions (canceling
  zero-weight classes).
- Added a fifth `loops` admissibility argument to `PortMatching` (`allowed_loops`).
- Added `AbstractMultiplicities` for fast multiplicity-weighted pruning rules (superseded by
  `PrunedMultiplicities` in `v0.7.0`).

## [v0.6.0]

`v0.6.0` replaced the public API and raised the minimum Julia version to 1.12. Canonical forms
stored with `v0.5.0` must be recomputed.

### Changed

- Replaced the legacy graph types, generators, and canonicalization entry points (`allgraphs`,
  `GCGraph`, `DirectedGCGraph`, `canonicalize_directed!`, `generate_weighted`, etc.) with
  unified `ColoredGraph`, `ColoredDiGraph`, `GraphBuilder`, `CanonicalizationWorkspace`,
  `canonicalize`/`canonicalize!`, `canonical_form`, `is_isomorphic`, `isomorphism`,
  `automorphism_group`, and `generate_graphs` over `DegreeHistogram`, `DegreeSequence`, and
  `PortMatching` (breaking).
- Dropped the `DispatchDoctor` dependency in favor of `StrictModeTest` in `test/Project.toml`.

### Added

- Exact arbitrary-precision `group_order`, weak-component canonicalization for disconnected
  graphs, `automorphism_group` orbits and generators, and custom `AbstractTransport{W}` weights.
- Major simple-graph, sparse-input, and general-route search speedups with automorphism pruning,
  node invariants, and a full Documenter manual and benchmark comparison.

### Fixed

- Fixed colored-port relabelings so they preserve every vertex's source and target port counts
  ([#242]).

## [v0.5.0]

- Added reusable capacity-sized workspaces (`DirectedGCGraphBuffer`,
  `DirectedCanonicalizationWorkspace`, `DirectedCanonicalizationBuffer`) and
  `materialize_canonical=false` witness-only mode.
- Added fast `UInt64` simple-graph kernels (`<= 64` vertices), weak-component canonicalization,
  native multi-relation directed graphs (`DirectedRelationGraph`), and a 3x-5x faster default
  weighted colored-port traversal.

## [v0.4.0]

- Added exact colored directed multigraph canonical labeling (`DirectedGCGraph`,
  `canonicalize_directed`, and zero-allocation warmed `canonicalize_directed!`) with loops,
  parallel edges, and bidirectional relabeling witnesses.

## [v0.3.0]

- Added the weighted colored-port matching backend (`ColoredPortProblem`, `generate_weighted`,
  `PortRelabeling`, monotone pruning policies, and custom weight transports).

## [v0.2.0]

- Rewrote degree-constrained multigraph generation to enumerate residual degrees directly rather
  than materializing all Wick pairings first.
- Switched symmetry denominators from `Float64` to exact `BigInt`, made `allgraphs`
  non-mutating, and preserved sparse labels, loops, and parallel multiplicities in `build_graph`.


<!-- Links generated by Changelog.jl -->

[v0.2.0]: https://github.com/oameye/GraphCombinations.jl/releases/tag/v0.2.0
[v0.3.0]: https://github.com/oameye/GraphCombinations.jl/releases/tag/v0.3.0
[v0.4.0]: https://github.com/oameye/GraphCombinations.jl/releases/tag/v0.4.0
[v0.5.0]: https://github.com/oameye/GraphCombinations.jl/releases/tag/v0.5.0
[v0.6.0]: https://github.com/oameye/GraphCombinations.jl/releases/tag/v0.6.0
[v0.6.1]: https://github.com/oameye/GraphCombinations.jl/releases/tag/v0.6.1
[v0.7.0]: https://github.com/oameye/GraphCombinations.jl/releases/tag/v0.7.0
[v0.7.1]: https://github.com/oameye/GraphCombinations.jl/releases/tag/v0.7.1
[v0.8.0]: https://github.com/oameye/GraphCombinations.jl/releases/tag/v0.8.0
[v0.8.1]: https://github.com/oameye/GraphCombinations.jl/releases/tag/v0.8.1
[v0.8.2]: https://github.com/oameye/GraphCombinations.jl/releases/tag/v0.8.2
[v0.8.3]: https://github.com/oameye/GraphCombinations.jl/releases/tag/v0.8.3
[v0.9.0]: https://github.com/oameye/GraphCombinations.jl/releases/tag/v0.9.0
[v0.9.1]: https://github.com/oameye/GraphCombinations.jl/releases/tag/v0.9.1
[v0.9.2]: https://github.com/oameye/GraphCombinations.jl/releases/tag/v0.9.2
[v0.9.3]: https://github.com/oameye/GraphCombinations.jl/releases/tag/v0.9.3
[v0.9.4]: https://github.com/oameye/GraphCombinations.jl/releases/tag/v0.9.4
[#242]: https://github.com/oameye/GraphCombinations.jl/issues/242
[#349]: https://github.com/oameye/GraphCombinations.jl/issues/349
[#350]: https://github.com/oameye/GraphCombinations.jl/issues/350
[#353]: https://github.com/oameye/GraphCombinations.jl/issues/353
[#354]: https://github.com/oameye/GraphCombinations.jl/issues/354
[#355]: https://github.com/oameye/GraphCombinations.jl/issues/355

# Release notes

## v0.8.0

### Added

- **Sparse-support `AutomorphismGroup` and `0 B` `automorphism_group!` (#305):** added
  sparse-support permutation representations (`SparsePermutation`, `SparseGeneratorList`,
  `sparse_generators`, `num_generators`, `generator`, `support_size`, `support_domain`,
  `support_images`), workspace-reusing `automorphism_group!(ws, g)` and
  `canonicalize_with_group!(ws, g)` (both `0 B` warmed), `canonicalize_with_group`,
  `vertex_orbits`, `edge_orbits`, and `restrict_to`.
- **Native multi-edge-color canonicalization and `0 B` `GraphBuilder` fast paths (#315):**
  added first-class multi-edge-color support directly inside the `Packed64`/`128`/`256`/`512`
  and sparse queue refinement kernels without vertex subdivision, together with `0 B` warmed
  `GraphBuilder` loading paths.
- **`0 B` `canonical_hash128!`, 5-stage isomorphism tests, and direct `GraphsExt` verbs (#314):**
  added `canonical_hash128` and `canonical_hash128!` for allocation-free 128-bit canonical
  digests, 5-stage `is_isomorphic!` and `isomorphism!` with fast degree-multiset and 1-WL
  filters, and direct `0 B` warmed `Graphs.SimpleGraph` / `Graphs.SimpleDiGraph` methods in
  `GraphsExt`.
- **Certified `PermutationBSGS`, `PairSymmetry`, and Butler-Portugal double-coset
  canonicalization (#303):** added deterministic Schreier-Sims base and strong generating sets
  (`PermutationBSGS`, `bsgs`, `base_points`, `orbit`, `stabilizer`, `setwise_pair_stabilizer`,
  `project_invariant`), paired-slot symmetry groups (`PairSymmetry`), and signed double-coset
  canonicalization (`double_coset_canonicalize`) with exact `sign == 0` vanishing certificates
  and Niehoff symmetric-block collapse.
- **McKay edge- and vertex-augmentation CCP, streaming `foreach_graph`, and parallel sharding
  (#307, #313):** added `SimpleGraphs`, `BipartiteGraphs`, and `Multigraphs` problems using
  McKay vertex-augmentation canonical construction paths, McKay edge-augmentation CCP for
  degree-constrained multigraphs, unified streaming `foreach_graph`, multithreaded execution
  (`threads=true`), and disjoint sharding (`shard=(res, mod)`).
- **Structural constraints and sound in-flight pruning (#304, #313):** added `GraphConstraints`
  and exact predicates (`is_bridge_free`, `is_2edge_connected`, `is_3edge_connected`,
  `satisfies_constraints`) together with monotone in-flight pruning (`min_edge_connectivity`,
  `bridge_free`, `min_girth`, `allow_loops`, `max_multiplicity`).
- **Exact subgraph embedding counting (#301):** added `count_embeddings` for exact unlabeled
  induced and edge-monomorphic subgraph embeddings on vertex- and edge-colored multigraphs and
  digraphs using Grochow-Kellis BSGS symmetry-breaking, RI matching order, and bitset
  intersection.
- **Incremental `DynamicCanonicalState` and two-tier `CanonicalCache` (#310):** added editable
  canonical states with nested `checkpoint!`/`rollback!`, `current_graph`, `insert_edge!`,
  `remove_edge!`, `surviving_automorphisms`, `edge_stabilizer`, `symmetry_factor_ratio`, and
  `equivalent_edge_orbit`, alongside a 1-WL-indexed `CanonicalCache` and `cache_stats`.
- **Package extensions (`PermutationGroupsExt`, `RandomExt`, `ChainRulesCoreExt`) (#298, #303,
  #310):** added `PermGroup(G)`, `Perm(c)`, and `relabel(g, p::AbstractPermutation)` for
  `PermutationGroups.jl`, uniform group sampling `rand`/`rand!` on `PermutationBSGS` for
  `Random`, and `@non_differentiable` rules for discrete queries in `ChainRulesCore.jl`.
- **Machine-checked Lean `4.37.1` formal verification suite (`verification/lean/`) (#326):** added a
  zero-dependency Lean 4 proof suite formalizing 57 audited theorems (`0 sorry`) across
  canonicalization, 1-WL singleton stripping, 2-core leaf peeling, twin-module quotienting,
  monotone constraint pruning, BSGS sifting, Butler-Portugal double-coset canonicalization,
  McKay CCP enumeration, and dynamic symmetry-factor identities (runnable via `make lean`).
- **Standalone `--trim=safe` C-ABI library in `cabi/` (#311):** added `make cabi` to compile a
  standalone `libgraphcombinations.so` bundle with 0-based CSR entrypoints and per-thread
  workspaces for C, C++, Python, and Rust callers.
- **Reproducible 8-solver benchmark harness in `benchmarks/solver_suite/` (#297):** added a
  native build and cross-verification harness comparing against pinned builds of `densenauty`,
  `sparsenauty`, `Traces`, `bliss`, `dejavu`, `sassy+Traces`, `sassy+nauty`, and `sassy+bliss`
  across core, frontier, Miyazaki-augmented, multi-edge-color, and DIMACS corpora.
- **Nine visual domain examples (#302, #317, #318):** added executable `Literate.jl` examples
  in `examples/` spanning Feynman diagrams, 2PI vacuum and Keldysh fermions, NLCE on frustrated
  lattices, quantum LDPC codes, optimization symmetry reduction, molecular isomers, breaking
  1-WL on SRGs, symbolic tensor canonicalization, and high-throughput ego-net hashing.

### Changed

- **Pre-0.8 architectural cleanup and API harmonization:** reorganized `src/` into acyclic
  domain subdirectories (`core/`, `graphs/`, `canonicalization/`, `groups/`, `embeddings/`,
  `dynamic/`, `generation/`) with decomposed scratch structs (`LeafPoolScratch`,
  `TraceBfsScratch`, `CanonicalCacheState`), removed the unreachable legacy generation and
  directed graph stacks, eliminated all `Union{Nothing, ...}` patterns and leading-underscore
  internal definitions/fields across `src/`, `ext/`, and `cabi/`, and added a permanent
  `hygiene` quality gate in `test/quality/hygiene.jl`.
- **Concrete API seams and sealed extensions in `v0.8.0`:** `isomorphism(g, h)` returns
  `(true, p)` on match (including `(true, Int[])` on isomorphic 0-vertex graphs) and
  `(false, Int[])` on mismatch, while `isomorphism!(out, ws, g, h)` is the single `0 B`
  workspace-reusing form (allocating 3-arg/5-arg `isomorphism!` methods removed);
  `generate_graphs` and `foreach_graph` use disjoint keyword-only vs positional
  `GraphConstraints` forms (removing the `constraints=` keyword, moving `connectivity` and
  `transport` to keywords, adding `GraphConstraints(connectivity; kwargs...)`, unifying
  `DegreeSequence` and `DegreeHistogram` under `AbstractDegreeProblem`, forbidding contradictory
  `min_edge_connectivity >= 1` with `AnyConnectivity`, and taking `connectivity` and `transport`
  as keywords in `generation_statistics`); `PairSymmetry` uses the `PairFlip` enum
  (`SymmetricPair`, `AntisymmetricPair`, `OrientedPair`); `cache_stats` returns a concrete
  `CacheStats` struct; `DynamicCanonicalState` exposes full symmetric `!` vs detached non-`!`
  methods (`canonicalize`, `canonicalize!`, `automorphism_group`, `automorphism_group!`,
  `canonicalize_with_group`, `canonicalize_with_group!`, with detached `vertex_colors(st)`);
  `group_degree` is exposed on both `AutomorphismGroup` and `PermutationBSGS`, while
  `PermutationBSGS` also exposes `has_character` and `is_vanishing` alongside `generators`,
  `sparse_generators`, `num_generators`, `generator`, and `vertex_orbits`;
  `GeneratedGraph.port_edges` is always a concrete `Vector{ColoredPortEdge}`; `shard` defaults
  to `(0, 1)`; `GraphsExt` specializes `canonical_form` for `SimpleGraph` / `SimpleDiGraph`
  while providing `Graphs.AbstractGraph` fallbacks on the other non-`!` verbs; newly `public`
  sentinels (`NoKnownOrder`, `NoSigns`) and extension hooks (`run_simple_adjacency_list!`,
  `run_pair_simple_adjacency_list!`, `sample_permutation!`) seal the extension boundary so all
  package extensions (`ext/*.jl`) use only exported or `public` symbols (enforced by
  `test/quality/hygiene.jl`).
- **Canonical-safe sparse preprocessing and dynamic component recursion (#321):** added
  allocation-free iterative 2-core degree-1 tree appendage peeling (via exact AHU subtree
  signatures), root 1-WL singleton-cell stripping, and recursive dynamic component
  decomposition inside the 2-queue sparse solver (delivering `0.67x` geomean vs the fastest
  canonicalizer on `mz-aug-20/30/50` with `0 B` warmed allocations).
- **BSGS scaling, cold TTFX, dense twins, and `0 B` dynamic canonicalization (#329):** added
  sparse random Schreier-Sims warm-start and hybrid Sims Verify deterministic closure
  (`S_5 wr S_40` at `n = 200` in ~180 ms, `> 1,500x` speedup), collapsed sparse-queue `Val`
  specialization bloat with `@noinline` packed dispatch barriers and a zero-dependency
  precompile workload (`using GraphCombinations` ~32 ms, first `canonicalize!` `< 50 ms`),
  lifted dense twin-quotienting density caps via `O(n * W)` packed-row twin detection
  (`K_128`/`K_256`/`K_512`/`K_{64,64}` `24x-56x` faster at `0 B`), added `0 B` `GraphBuilder`
  `automorphism_group!`/`canonicalize_with_group!`, and eliminated warmed allocations in dirty
  `DynamicCanonicalState` updates and promoted `CanonicalCache` lookups (`0 B`).
- **Audit correctness, C-ABI, coverage, and API hardening (#327, #328):** hardened core
  correctness, C-ABI, and test coverage, added `0 B` mixed-directedness
  `is_isomorphic`/`isomorphism` fallbacks on `ColoredMultigraph` and `GraphsExt`, wired
  `CheckConcreteStructs` concrete-field verification into `test/quality/`, removed unused
  internal struct fields and legacy files, and documented `PrunedMultiplicities`
  hereditary/invariance preconditions.
- **Package-wide audit fixes across core kernels, C-ABI, extensions, and benchmarks (#319,
  #320):** gated sparse queue `bestcell` selection away from weighted multigraphs, enforced
  pairwise girth checks on mandatory neighbors in `SimpleGraphs` (`n > 64`), fixed directed
  twin mutual-neighbor stamping, widened `DynamicEdit` vertex fields to `Int`, added compact
  certificates for disconnected uniform-color multigraphs, unified `cabi/` hashing and
  isomorphism with core `canonical_hash128!`/`is_isomorphic!`/`isomorphism!`, added `0 B`
  `canonical_hash128!(ws, ::GraphBuilder)`, `0 B` `rand!(rng, out, ::PermutationBSGS)`,
  `PermGroup(::PermutationBSGS)`, and full `ChainRulesCoreExt` rules.
- **Unified parametric `PackedRefinementScratch{N,W,I}` and dead-kernel cleanup (#299, #300):**
  consolidated the 64-, 128-, 256-, and 512-bit packed refinement workspaces into a single
  parametric `PackedRefinementScratch{N,W,I}` kernel and removed obsolete legacy directed
  kernels.
- **Frontier search kernels (#308):** added sparse queue refinement trace aborts,
  birthday-paradox walk leaf hashing, blueprint replay, and shallow-BFS strongly regular graph
  lookahead.

- **Fast `automorphism_group` with automorphism-only search and structural/twin fast paths (#294):**
  added automorphism-only search (`find_canonical = false`) that aborts immediately when a branch
  diverges from the first-leaf refinement trace, `O(n)` minimal wreath generator extraction for
  simple trees and cycles (`bintree-16383` in `1.7 ms` with 13 generators), iterated twin module
  quotienting, single-pass component decomposition, direct `Packed64`/`128`/`256`/`512`/`Queue`
  dispatch, `known_twin_free` pruning of quadratic target-cell twin scans, and non-redundant
  Schreier-Sims generator recording. Across a 44-graph frontier suite (`n = 70..50000`) on a
  single Xeon E5-2680 v3 node, one-shot `automorphism_group` achieves `0.66x` geometric mean vs
  the fastest canonicalizer (`getcanon = 0`) and `0.60x` vs native `dejavu` (30 / 43 wins).
- **Traces-style step-by-step mid-refinement early trace abort (#293):** added shallow step-by-step
  refinement trace recording and mid-refinement early exit to `Packed128`, `Packed256`, and
  `Packed512`, together with register-only unsplit fast exits and direct 2-way dispatch in the
  3/4/5-way splitters. This yields 4x to 20x speedups on 1-WL-blind strongly regular graphs
  (broken Latin squares `latin-brk-12/16` at `0.32x..0.38x`, Steiner triple systems
  `sts-21/27/33/39` at `0.16x..0.45x` vs the fastest native solver).
- **Exact `O(n + m)` twin module quotienting and unbounded Schreier-Sims (#292):** added zero-alloc
  exact true/false twin module quotienting guarded by an isomorphism-invariant degree-diversity
  filter (delivering 100x speedups over native canonicalizers and 12x to 16x over `dejavu` on
  wreath products), replaced the fixed 512-permutation Schreier-Sims cap with dynamic
  `max(4096, 8n)` scaling and a `1024`-step word materialization threshold, and replaced worst-case
  `O(n^2)` component permutation `QuickSort` with in-place heapsort.
- **8-word `Packed512` kernel and unrolled dense bitset accumulation (#291):** added an 8-word
  (`512`-bit) bitset refinement kernel with `UInt16` vertex/undo indices and direct CSR loading for
  dense `257..512`-vertex simple graphs (`paley-509`, `hadamard-84/128`, `johnson-13/14/15-3`,
  `rook-20`, `latin-cyc-20`), plus 4-way unrolled bitset accumulation for dense graphs above 512
  vertices (`paley-733` at `0.88x` vs fastest canonicalizer, `0.93x` vs all five solvers). Across
  the 44-graph frontier suite (`n = 70..50000`), `canonicalize!` achieves `0.41x` geometric mean
  (42 / 44 wins) vs the fastest native canonicalizer and `0.55x` (35 / 44 wins) vs all five solvers
  with `0 B` warmed allocations.
- **Dedicated `Packed64` kernel and direct CSR bitset loading (#285):** added a single-word
  `UInt64` bitset refinement kernel for simple graphs up to 64 vertices and fused CSR loading with
  word-level BFS connectivity directly into the 64-bit and 128-bit kernels, bypassing intermediate
  dense multiplicity matrices.
- **4-word `Packed256` kernel and fast bitset automorphism verification (#286):** added a
  4-word (`256`-bit) bitset refinement kernel for `129..256`-vertex simple graphs (`rook-12`,
  `rook-16`, `johnson-11-3`, `paley-197`, `Q_8`, `hadamard-64`, `random-di-200`) and specialized
  bitwise automorphism verification for sparse bitmatrix graphs.
- **Incremental Schreier-Sims BSGS and targeted experimental walks (#287):** added an
  allocation-free incremental Schreier-Sims stabilizer chain driven by targeted experimental walks
  at the first leaf across all four refinement kernels, saturating deep symmetric bases (`rook`,
  `johnson`, `hadamard`, `hypercube`, `pg2`, `cfi`, `miyazaki`) without exploring redundant
  first-path subtrees.
- **Compact 2-queue sparse refinement, monotone tie-breaking, and lazy Schreier-Sims (#288):**
  replaced the sparse splitter queue with a LIFO singleton stack plus `2n` FIFO cell queue,
  inlined simple-symmetric singleton splitting with `vertex_start[v] = 0` sentinel and `Val{ROOT}`
  specialization, packed `num_cells` into the upper bits of node invariants for monotone
  tie-breaking, added O(n) single-pass component labeling and unrolled bitmatrix accumulation, and
  raised Schreier-Sims word materialization thresholds with adjacent-inverse cancellation. Across a
  65-graph benchmark suite on a single Intel Xeon E5-2680 v3 node (`n = 10..10000`), `canonicalize!`
  now outperforms all five native C/C++ solvers (`densenauty`, `sparsenauty`, `Traces`, `bliss`,
  `dejavu`) on 65 / 65 graphs (`0.51x` geometric mean vs fastest canonicalizer, `0.52x` vs all
  five, `0 B` warmed allocations).
- **Dynamic `O(n + m)` workspaces and direct CSR loading (#277):** replaced upfront `O(n^2)`
  depth and generator tables above 64 vertices with dynamically grown depth storage, lazy dense
  scratch, and direct CSR loading for single-edge-color graphs (both connected and disconnected),
  cutting cold workspace memory at `n = 2000` by over 100x (`165 MB` to `1.4 MB`).
- **Exact `O(n)` canonicalization for simple trees and cycles (#278):** added linear-time
  isomorphism-invariant canonicalization for undirected trees (iterative center finding + AHU
  bottom-up subtree IDs with exact sibling factorial orders) and simple directed or undirected
  cycles (Booth minimal rotation + KMP exact period), yielding 300x to 4,000x speedups on binary
  trees and 10x to 16x speedups on long cycles while matching or beating native `Traces` and
  `dejavu`.
- **`tc_level = 100` `bestcell`, refinement-trace node invariants, and lazy leaf hash pool
  (#280):** extended `bestcell` target-cell selection with size tie-breaking across the 64-bit,
  128-bit, and sparse queue kernels, folded order-invariant split traces into node codes, and
  added a lazy 32-slot leaf hash pool to discover automorphisms between equivalent non-best
  leaves. This eliminates search blowups on projective planes (`pg2-7` >6,000x faster, `pg2-11`
  from timeout to 0.28 ms) and Miyazaki graphs (`mz-10` >70x faster, linear in `k`).
- **High-throughput sparse queue refinement and packed kernel polish (#281, #282, #283):**
  always maintain vertex positions so all simple symmetric graphs use the fused single-pass
  `O(deg)` singleton and pair splitters, added linear-time two-way partitioning and counting sort
  for small key spans, deferred neighbor bitset construction lazily, skipped unit-weight writes on
  simple graphs, moved individualization to the back of the target cell for `O(1)` `vertex_start`
  updates and restores, and added support-only / fixed-mask automorphism checks across all three
  search kernels.

## v0.7.1

GraphCombinations v0.7.1 brings the general-graph canonicalization engine above 64 vertices to
parity with (and faster than) natively built nauty and Traces on hard symmetric and structured
graphs, removes allocations from warmed `canonicalize!` calls above 64 vertices, and cuts one-shot
workspace allocation on small graphs.

### Changed

- **Two-word bitset kernel (`65 <= n <= 128`):** simple graphs with 65 to 128 vertices now run on a
  packed `UInt128` (split-64) refinement kernel inside the general search, cutting runtime by 2x to
  6x on `rook-9`, `Paley-73`, `Q_7`, `3i70`, `3i70-parity`, and `C12x2+C6x9` (reaching 0.54x to
  0.93x of the fastest native nauty / Traces configuration on the hard structured benchmarks).
- **Faster sparse splitter-queue refinement:** in-place partition backtracking with an O(n) undo
  log, two-level summary queue bitmaps, fast root degree counting, ping-pong merge sort, and
  dedicated singleton and size-2 low-degree symmetric splitters bring long cycles (`cycle-80`,
  `cycle-300`, `cycle-1000`) to 1.00x to 1.17x parity with native `sparsenauty`.
- **Lazy sub-workspaces and zero-allocation `canonicalize!` above 64 vertices:**
  `DirectedSimpleCanonicalizationWorkspace` allocates its levelwise, queue, and dense scratch
  lazily on first use, and `canonicalize!(ws, g)` builds sparse rows in place for `n > 64`.
- **Exact Schreier-Sims generator verification:** the test suite now verifies the exact group order
  generated by `generators(automorphism_group(g))` via Schreier-Sims across the hard corpus and all
  175 KeldyshContraction fixture graphs, removing the 50,000-element closure cap.

## v0.7.0

GraphCombinations v0.7.0 replaces `AbstractMultiplicities` with `PrunedMultiplicities(rule)`, so a
pruning rule no longer subtypes a transport whose weights are fixed. Generation also allocates far
less: the canonical forms of the results share one workspace.

### Breaking

- `AbstractMultiplicities` is replaced by `PrunedMultiplicities(rule)`. A pruning rule is now its
  own type that defines `keep(rule, state, added_edge)`, so a weight-fixed transport is never
  subtyped and a user-defined `transport_weight` can no longer be silently ignored.

### Changed

- `generate_graphs` and `generation_statistics` reuse one canonicalization workspace for all
  results instead of allocating one per graph. In KeldyshContraction's fourth-order Wick
  contractions this removes about 80% of the allocation.

## v0.6.1

GraphCombinations v0.6.1 adds what a diagram engine needs to generate Wick contractions without
copying matching logic: the signs of anticommuting fields, separate admissibility for the ports of
one vertex, and pruning rules on the fast traversal.

### Added

- `MatchingSigns`, a transport that weights every class of a `PortMatching` by the signed number of
  its labeled matchings. It is the sign of Wick's theorem for anticommuting fields, and classes
  whose signs cancel are dropped.
- `AbstractMultiplicities`, the supertype of transports that weight by multiplicity and only add
  a `keep` rule. They take the faster traversal of `Multiplicities` instead of the general one.
- `PortMatching` takes a fifth argument `loops` that says which ports of one vertex may be matched
  to each other, separately from the pairs of two vertices. `allowed_loops` returns it.

## v0.6.0

GraphCombinations v0.6.0 replaces the public API. Graphs are values of one type, `ColoredGraph` or
`ColoredDiGraph`, with vertex and edge colors and multi-edges. One verb, `canonicalize`, gives
canonical forms, isomorphisms and exact automorphism group orders, and `automorphism_group`
returns orbits and generators. `generate_graphs` enumerates graphs with given degrees, such as
Feynman-diagram topologies, and weights them through transports. The previous API is no longer
exported; the migration table below maps every old name to the new one. Canonical forms stored
with v0.5.0 must be recomputed. The package now requires Julia 1.12.

### Removed: the previous API

Only the new API is exported. The previous graph types, generators and canonicalization entry
points are no longer exported or documented; they remain as internals for now and will be
removed. The port extension names (`ColoredPortEdge`, `ColoredPortState`, `PortRelabeling`,
`PortGenerationStats`, `port_edges`, `source_port_counts`, `target_port_counts`,
`AbstractTransport`, `Multiplicities`, `initial_weight`, `transport_weight`, `keep` and
`generation_statistics`) are public but not exported, so they are written with the
`GraphCombinations.` prefix. Migration:

| previous | new |
|---|---|
| `allgraphs(n)` | `generate_graphs(DegreeHistogram(n), Connected)`; the second component is now the weight, and the previous `S` is `symmetry_factor(p, r)`; the graph is a `ColoredGraph` whose internal vertex labels differ from the previous edge lists |
| `combinatoric_factor(n)`, `total_degree(n)` | `combinatoric_factor(p)`, `total_degree(p)` with `p = DegreeHistogram(n)` |
| `canonical_form(rep, range)` | `canonical_form(g)` with each vertex outside `range` given a color of its own; the image is no longer the lexicographically minimal edge list |
| `GCGraph`, edge lists | `ColoredGraph` |
| `build_graph(rep)` | `Graphs.SimpleGraph(g)` for simple graphs; `expanded_edges(g)` to draw multigraphs |
| `generate_multigraphs(p)` | `generate_graphs(p, Connected)`; weight instead of `S`, as for `allgraphs` |
| `vertex_degrees`, `vertex_colors` | same names on the new problems |
| `num_fixed`, `fixed_vertex_count` | give each fixed vertex a color of its own, and extend a color-pair `allowed` by one row and column per new color |
| `DegreeSequenceProblem(d; num_fixed = k)` | `DegreeSequence(d, colors)` with the first `k` vertices given colors of their own |
| `TypedMultigraphProblem(d, colors; num_fixed, allowed)` | `DegreeSequence(d, colors′, color_allowed)` |
| `edge_admissibility`, vertex-pair `allowed` | `allowed_pairs`, a color-pair matrix; give a vertex its own color to restrict it alone |
| `DirectedGCGraph`, `DirectedSparseGCGraph` | `ColoredDiGraph` |
| `DirectedRelationGraph(edges, n, r)` with `(rel, u, v)` | `ColoredDiGraph(n, [(u, v, rel) for (rel, u, v) in edges])`; the tuple order changes and unused relation indices are not represented |
| `DirectedGCGraphBuffer`, `load_directed_graph!` | `GraphBuilder`, `empty!`, `push!` |
| `canonicalize_directed(g, colors)` | `canonicalize(g)`; different images, and polynomial on twins |
| `canonicalize_directed!`, `canonicalize_directed_simple!`, `canonicalize_directed_relations!` | `canonicalize!(ws, g)`; images change for `canonicalize_directed!` callers |
| `DirectedCanonicalizationWorkspace`, `DirectedSimpleCanonicalizationWorkspace`, `DirectedComponentCanonicalizationWorkspace`, `DirectedRelationCanonicalizationWorkspace`, `PackedDirectedRelationCanonicalizationWorkspace` | `CanonicalizationWorkspace()` |
| `DirectedCanonicalizationResult`, `DirectedRelationCanonicalizationResult`, `DirectedCanonicalizationBuffer`, `DirectedRelationCanonicalizationBuffer` | `Canonicalization` |
| `DirectedRelationGraphBuffer`, `load_directed_relations!` | `GraphBuilder` |
| `canonicalize_directed_relations` | `canonicalize` |
| `canonicalize_directed_components!` | `canonicalize!(ws, g)`; disconnected graphs always go by components |
| `materialize_canonical = false`, `DirectedSparseCanonicalizationBuffer` | `canonicalize` never builds the image; `canonical_form(g, c)` builds it |
| `canonical_graph(buf)` | `canonical_form(g, c)` |
| `canonical_rank(buf, v)`, `original_vertex(buf, r)` | `canonical_rank(c, v)`, `canonical_permutation(c)[r]` |
| `canonical_automorphism_order(buf)` | `group_order(c)`, `group_order(Int, c)`, `has_trivial_automorphisms(c)` |
| `VertexRelabeling`, `vertex_mapping(r)[v]` | `canonical_rank(c, v)`; the whole vector is `invperm(canonical_permutation(c))` |
| `PortRelabeling.vertex_map[v]` | `canonical_rank(witness, v)` |
| `ColoredPortProblem(colors, sources, targets, allowed, k)` | `PortMatching(sources, targets, colors, allowed)`, the first `k` vertices with colors of their own |
| `generate_weighted(p; policy, transport)` | `generate_graphs(p, AnyConnectivity, transport)`; the policy becomes a `keep` method of the transport and also receives the added edge |
| `WeightedPortCompletion` | `GeneratedGraph`; `r.port_edges`, `r.weight` |
| `edge.source_color`, `edge.target_color` of a port edge | `edge.source_port_color`, `edge.target_port_color` of a `ColoredPortEdge` |
| `AcceptAllPortPolicy()`, `MultiplicityPortTransport()` | `Multiplicities()` |
| `PortGenerationStats` | the second value of `generation_statistics` |
| `generation_statistics(p; policy, transport)` | `last(GraphCombinations.generation_statistics(p, AnyConnectivity, transport))`; the field `automorphisms` becomes `relabeling_count` |
| `canonical_relabeling(problem, state)`, `relabel_port_state` | the witness passed to the transport replaces them |
| `generate_weighted_with_stats` | `GraphCombinations.generation_statistics(p, AnyConnectivity, transport)` |
| `initial_port_weight`, `transport_port_weight` | `initial_weight`, `transport_weight`; the weight type is the parameter of `AbstractTransport{W}` |

### Julia 1.12 and StrictMode

GraphCombinations requires Julia 1.12. DispatchDoctor is no longer a dependency: the test suite
now proves every method it compiles type-stable with StrictModeTest, and the test dependencies
live in `test/Project.toml`.

### Colored graph values

`ColoredGraph` and `ColoredDiGraph` are immutable multigraphs with integer vertex and edge colors,
compared and hashed by value. `GraphBuilder` fills one in a hot loop without reallocating, and the
Graphs.jl extension converts both ways. They are the first part of the API redesign in
`docs/design/api.md`.

### One canonicalization verb

`canonicalize(g)` and `canonicalize!(ws, g)` canonicalize any colored graph, directed or not, with
multi-edges, loops and edge colors, and choose the kernel themselves. `canonical_form`,
`is_isomorphic` and `isomorphism` build on them. One `CanonicalizationWorkspace()` serves every
graph: it builds its kernels on first use and grows with the graphs it sees. A warmed
`canonicalize!` on a `GraphBuilder` allocates nothing. Edges of several colors are encoded by
subdivision for now.

### Exact group orders beyond `Int`

`group_order(c)` is exact for every graph. The general route keeps the order as one orbit size per
level of the first path; a graph whose order exceeds `typemax(Int)` (such as the empty graph on 21
vertices) takes that route, which is an isomorphism invariant, so the canonical form stays well
defined. `group_order(Int, c)` raises `OverflowError` for such graphs, as before.

### Disconnected graphs by components

`canonicalize` canonicalizes the weak components of a disconnected graph separately, orders them
by exact certificates, and assigns canonical positions color by color, so external legs and other
low-colored vertices keep the first positions. Identical components contribute `2, ..., k` to the
group order. Connectivity is an isomorphism invariant, so the choice of route keeps the form
canonical.

### Automorphism groups

`automorphism_group(g)` returns the exact order, the orbits (smallest vertex of each) and a
generating set. It runs the general search in a recording mode that keeps every leaf automorphism
and the exact-twin transpositions of the first path, which together generate the group.

### One generation verb

`generate_graphs(problem, connectivity[, transport])` generates the classes of a
`DegreeHistogram`, `DegreeSequence` or `PortMatching` problem. Each result holds the class's
`canonical_form`, its weight (the number of labeled half-edge matchings in the class) and, for
port problems, the generator's representative edges. Problem colors are `1:C` and admissibility
is indexed by colors; a vertex with a color of its own is fixed. A `PortMatching` takes an
`AbstractTransport{W}` that carries both a custom weight of type `W` and a pruning rule `keep`.

### Documentation

The documentation has a landing page, a manual of seven pages that embeds the docstrings in the
text, a comparison with natively built nauty and Traces, and a developer manual. Every public
docstring follows one style, and the docstring examples run as doctests.

### Port relabelings keep the port counts

The relabeling group of a colored-port problem now preserves every vertex's source and target
port counts. Before, a representative could give a vertex more edges than it has ports
([#242](https://github.com/oameye/GraphCombinations.jl/issues/242)).

### Faster simple-graph canonicalization

The levelwise kernel keeps its partitions as cell-start bit masks, so a splitter step visits only
the cells it touches, and it refines children and experimental paths with a splitter queue that
leaves out the largest fragment of each split cell. Before the level search it collects
automorphisms along the root's first path, deepest level first as nauty does, and prunes each
parent's children by every known automorphism that fixes the parent. While the search stays on
the first path and a target cell is a single orbit, it takes the next first-path partition
without refining again. The root of `canonicalize_directed_simple!` is refined with the same
queue in cell-start form, the packed rows are built once per call in one vectorized scan, and
the canonical image is written from them.

On the hard corpus `canonicalize_directed_simple!` is 2.7 to 8.6 times faster than v0.5.0 on
hypercube Q5, the cycle, directed-cycle unions, and the rook, Shrikhande, Paley, Petersen, and
triangular graphs, 3.1 times on the asymmetric graph, 1.8 times on K6,6, and unchanged on
complete and empty graphs. It is now faster than prepared `densenauty` from nauty_jll (a generic
build, run in digraph mode) on every graph of the hard corpus, 0.63 to 0.91 times its time on the
graphs where v0.5.0 was 2.1 to 5.5 times slower. Against the fastest of a natively built
densenauty, sparsenauty and Traces it takes 0.36 to 1.9 times their time, and 0.03 times in the
median on the KeldyshContraction graphs (`benchmarks/nauty`).

### Sparse input

`DirectedSparseGCGraph(edges, num_vertices)` stores a directed multigraph as sparse weighted
rows. `canonicalize_directed_simple!` gives it the same result as the dense `DirectedGCGraph` of
the same edges. On graphs that leave the one-word kernels it never stores or scans the
`num_vertices^2` multiplicity matrix: on a random graph with 100 vertices it takes 0.86 times the
time of prepared nauty_jll `densenauty`, and 0.58 times with `materialize_canonical=false`, where
dense input takes 1.55 times. `DirectedSparseCanonicalizationBuffer(capacity, edge_capacity)` receives the canonical image of
sparse input as sorted sparse rows, written in time and memory linear in the number of edges;
`canonical_graph` returns it as a `DirectedSparseGCGraph`, which compares and hashes by value.
On a random graph with 1000 vertices and 5000 edges it takes 93 µs and a 109 KiB buffer, where
the dense image takes 167 µs and 7.8 MiB.

### Faster general route

The general search of `canonicalize_directed!` now prunes by automorphisms as nauty does: leaves
equivalent to the first or the best leaf end their subtree, children on the first path are
pruned by orbits, and the automorphism order is the product of the first path's orbit sizes. Its
images and automorphism orders are unchanged, and its search sizes equal nauty's on the hard
corpus: hypercube Q5 takes 21 nodes instead of 6593, and the 8-edge matching is 2500 times
faster. For graphs with repeated edges or more than 64 vertices, `canonicalize_directed_simple!`
runs the same search with splitter-queue refinement over sparse rows and tests leaf equality as
an automorphism; it splits only touched cells on graphs of low degree, counts large splitters
and tests twins by neighbor bits on simple graphs, and derives each child's partition from its
parent's. Above 64 vertices it now takes 0.26 to 0.94 times the time of prepared nauty_jll
`densenauty` on cycles of 80 and 100 vertices, the 7-cube, rook 9x9 and Paley 73, where it was up
to 3400 times slower; natively built sparsenauty and Traces remain 1.8 to 2.9 times faster. Edge
multiplicities whose weighted degrees overflow `Int` in its refinement keys raise an
`OverflowError`. As nauty, it takes singleton splitters first and, at the first two
levels, the target cell whose neighbors split the most cells; canonical images of graphs on this
route therefore differ from v0.5.0, while automorphism orders are unchanged. Also as nauty, it orders
leaves by node invariants (the cell sizes of each refined partition) before their images,
prunes nodes whose invariants rule out both an automorphism and a better leaf, and stores up to
64 automorphisms whose fixed points and cycle minima prune children off the first path. Unions
of directed cycles of several lengths, which took minutes, now take well under a millisecond.
The search of `canonicalize_directed!` prunes by the stored automorphisms too; it keeps ordering
leaves by image alone, so its images and witnesses are unchanged, and on those unions it takes
half a second instead of minutes. A splitter no longer counts neighbors in singleton cells:
a random digraph with 100 vertices takes 0.83 times its previous time, rook 9x9 0.89 times.

`DirectedSimpleCanonicalizationWorkspace(1000)` takes 52 MiB instead of 892 MiB: its levelwise
storage is capped at 64 vertices, the only graphs that kernel runs on, and storage for dense
input grows on its first use. Sparse input with at most 64 vertices builds the packed rows
directly instead of passing through the workspace matrix.

The general kernel of `canonicalize_directed_relations!` prunes the same way (Q5 in one relation:
114 ms to 0.35 ms), and the recursive stabilizer kernel shares every automorphism it finds with
all ancestor nodes (perfect matching of 7 edges: 5.1 ms to 92 µs). Images and automorphism
orders of both are unchanged.

The canonical images of `canonicalize_directed_simple!` change on some graphs. They remain
canonical, and witnesses and automorphism orders are exact; do not compare images across
versions.

## v0.5.0

GraphCombinations v0.5.0 makes exact directed canonicalization fast enough for production
workloads and widens what it accepts. It adds reusable capacity-sized storage, word-sized kernels
with a deterministic selector, weak-component decomposition, witness-only results, native
relation graphs, and a faster default weighted colored-port traversal. The release is additive.
Canonical images, witnesses, and automorphism orders of the existing entry points are unchanged
with respect to v0.4.0.

### Reusable capacity API

- `DirectedGCGraphBuffer(capacity)` owns mutable directed-multiplicity input storage.
- `load_directed_graph!` reloads `Pair` or `(source, target)` edge vectors at any active size up
  to capacity.
- `DirectedCanonicalizationWorkspace(capacity)` and `DirectedCanonicalizationBuffer(capacity)`
  accept active graphs smaller than their capacity.
- `canonicalize_directed!` consumes the input buffer directly, so downstream packages need neither
  `DirectedGCGraph` internals nor per-size workspace caches.
- `DirectedCanonicalizationBuffer(capacity; materialize_canonical=false)` keeps only the witness,
  its inverse, and the automorphism order, for callers that never read the canonical image.

### Fast exact kernels

`canonicalize_directed_simple!` with a `DirectedSimpleCanonicalizationWorkspace` is the fast entry
point. For simple graphs with at most 64 vertices it stores adjacency rows and color cells in
`UInt64` words and chooses a kernel from isomorphism-invariant properties of the graph:

- a discrete refined root is returned directly, without search;
- graphs with loops, and graphs whose refined cells are all classes of mutual exact twins (such
  as complete and empty graphs), use a recursive stabilizer kernel that seeds twin orbits
  directly;
- all other graphs use a levelwise kernel. It expands one search level at a time, compares exact
  refinement traces, prunes sibling branches by automorphisms that fix their parent, and merges
  frontier nodes related by proven automorphisms.

Graphs with repeated edges or more than 64 vertices are routed to the general kernel, so every
input is handled. Every route returns a canonical image, its witness, and the exact automorphism
order, and warmed calls do not allocate. The levelwise kernel picks its leaf by refinement trace,
so on some graphs, such as strongly regular ones, its image differs from that of
`canonicalize_directed!`; do not mix images from the two entry points. The general search itself now
individualizes the smallest non-singleton cell and visits one branch per class of exact twins.

### Weak components

`DirectedComponentCanonicalizationWorkspace` and `canonicalize_directed_components!` canonicalize
each weak component separately (with the selecting kernel by default, or `Val(:general)`) and
combine the results. Images are canonical and automorphism orders are exact, but on disconnected
graphs the image convention differs from `canonicalize_directed!`; do not mix images from the
two entry points.

### Native directed relations

`DirectedRelationGraph` and `DirectedRelationGraphBuffer` hold multiplicities
`M[relation, source, target]` over a fixed set of opaque relation labels, canonicalized under
vertex relabelings only. `canonicalize_directed_relations` and
`canonicalize_directed_relations!` use either `DirectedRelationCanonicalizationWorkspace` or the
word-sized `PackedDirectedRelationCanonicalizationWorkspace`, which routes graphs outside its
range to the general kernel. Both give the same result.

### Weighted colored-port matchings

The default accept-all multiplicity route now uses a compact traversal: sorted edge indices,
compiled per-action edge tables, and a comparison that stops at the first difference. It is 3 to
5 times faster and allocates 84 to 88 percent less on the benchmark problems, with identical
results.

### Performance

On the hard canonicalization corpus, the best route is 1.7 to 3.4 times faster than Nauty on
complete, empty, complete bipartite, and disconnected graphs. Hard vertex-transitive graphs
remain slower than Nauty: hypercube Q5 by 5.5 times, the triangular graph T6 by 3.8 times, and
the rook, Shrikhande, and Paley graphs by about 3 times. The comparison
harness lives in `benchmarks/nauty`, with its own environment.

### Certification

- The word-sized kernels are checked against the general kernel on all 512 directed graphs on
  three vertices (loops, five colorings, all relabelings) and all 4096 loop-free graphs on four
  vertices.
- A permanent hard corpus (complete, empty, complete bipartite, cycle, Petersen, triangular,
  rook, hypercube, Paley, Shrikhande, directed-cycle unions, and an asymmetric graph) checks every
  route against closed-form automorphism orders.
- Allocation contracts run in a Julia 1.13 lane without coverage instrumentation.

### Compatibility

Consumers of the new API should depend on `GraphCombinations = "0.5"`.

## v0.4.0

GraphCombinations v0.4.0 adds exact colored directed multigraph canonical labeling with a reusable allocation-free production workspace. The API is additive; existing scalar and weighted colored-port interfaces are unchanged.

### Directed canonicalization API

The release adds:

- `DirectedGCGraph` for exact directed multigraphs with loops and repeated-edge multiplicity;
- `canonicalize_directed` for allocating exact canonicalization;
- `DirectedCanonicalizationWorkspace` and `DirectedCanonicalizationBuffer` together with `canonicalize_directed!` for repeated warmed canonicalization;
- `canonical_graph` and `canonical_automorphism_order` for the canonical image and exact color-preserving automorphism order;
- `canonical_rank` and `original_vertex` for both directions of the canonical relabeling witness.

Vertex colors are opaque labels. Canonical vertex numbers are combinatorial coordinates rather than consumer semantics; downstream packages must transport their own meaning through the returned witness.

### Exactness and production architecture

The production kernel uses deterministic exact individualization/refinement with flat reusable workspace storage and direct canonical-image comparison. It supports direction, self-loops, repeated directed edges, fixed vertices through unique colors, repeated color cells, and disconnected graphs.

The optimized workspace implementation is checked exhaustively against the independent allocating/reference canonicalizer over all 512 simple directed graphs on three vertices and multiple color partitions, including exact witness and automorphism-order agreement. Public hot entry points remain inferred and covered by the package DispatchDoctor/JET gates.

### Performance and downstream acceptance

Prepared workspaces permit zero warmed heap allocations on the certified production path. Permanent benchmark coverage includes tiny colored graphs, directed and bidirectional cycles, almost-discrete colorings, fixed vertices, loops and multiplicity, disconnected graphs, subdivision-style graphs, repeated-color cells, high-symmetry graphs, and scaling series.

The first external acceptance corpus is KeldyshContraction.jl. On its certified loop-canonicalization workloads, the final v0.4.0 candidate measured approximately 16.65 μs versus 275.89 μs for Nauty at two loops, and 93.9 μs versus 523.9 μs at four loops, with the GC workspace at zero warmed allocations. The same downstream gate verifies all 384 signed four-loop coordinate spellings and representative bosonic and fermionic collision semantics.

The migration decision is intentionally selective: workloads that do not meet the strict parity-or-better performance rule remain on their existing backend.

### Compatibility

v0.4.0 is an additive minor release. Existing users should not need code changes. Consumers requiring the new directed canonicalization workspace should depend on `GraphCombinations = "0.4"`.

## v0.3.0

GraphCombinations v0.3.0 adds the production weighted colored-port backend and freezes a public downstream integration boundary for diagram engines that require directed, typed half-edge matching. The existing scalar `allgraphs` API and its exact graph semantics remain unchanged.

### Weighted colored-port API

The release adds the following public building blocks:

- `ColoredPortProblem` for concrete directed colored-port matching problems;
- `generate_weighted` and `generate_weighted_with_stats` for exact canonical weighted completions;
- `PortGenerationStats` and `generation_statistics` for traversal diagnostics;
- `ColoredPortState` plus state accessors for consumer policies;
- deterministic `PortRelabeling` witnesses together with `canonical_relabeling` and `relabel_port_state`;
- `AcceptAllPortPolicy` and a concrete policy interface for generic monotone pruning;
- `MultiplicityPortTransport`, `initial_port_weight`, and `transport_port_weight` as the weight-transport extension point for signed or graded consumers.

The API is additive. No v0.2 scalar public interface is removed or reinterpreted.

### Exact search architecture

Weighted generation uses residual source/target port counts to remove ordering redundancy of indistinguishable port occurrences. When the pair-local admissibility relation has a nontrivial admissibility-preserving vertex automorphism group, partial states are additionally quotiented under that group. Fixed external vertices remain fixed, and exact labelled multiplicities are accumulated as `BigInt`.

A consumer pruning policy may reject a child before canonicalization only when rejection is invariant under the same admissibility-preserving relabelings and monotone under extension. The default `AcceptAllPortPolicy` selects the ordinary unpruned traversal exactly.

### Relabeling and signed consumers

`PortRelabeling` is a domain-neutral witness from a raw state to its canonical representative. Custom weight transport runs after canonicalization but before orbit-equivalent contributions are accumulated. This allows a downstream package to transform its own signed or graded representation and permits exact cancellation of contributions without moving sign semantics into GraphCombinations itself.

GraphCombinations does not define fermionic, Wick, Keldysh, causal, or other domain-specific rules. Those remain the responsibility of consuming packages.

### Validation and performance evidence

The weighted backend is tested against fully labelled brute-force matching oracles on small problems, including repeated ports, fixed external vertices, asymmetric pair-local admissibility, exact continuation-state merging, relabeling witnesses, pruning identity, and exact multiplicity conservation.

A KeldyshContraction research adapter using only the public GC boundary reproduces the existing bosonic canonical-weight oracle for `γ`, `g²`, `γ²`, mixed `gγ`, `g³`, and `g⁴`. Representative warmed matcher measurements from that integration gave about 2.89x speedup at `g³` and 7.01x at `g⁴`, with allocation reductions of about 2.19x and 5.42x respectively. These downstream measurements are validation evidence, not performance guarantees for the public API.

The public weighted path has dedicated benchmark coverage, and the release gate retains Julia LTS/current tests, documentation, formatting, spell checking, coverage, and benchmark tracking.

### Compatibility

v0.3.0 is an additive minor release. Existing users of scalar graph generation should not need code changes. Downstream consumers that require the new weighted colored-port API should depend on `GraphCombinations = "0.3"` rather than an unreleased `main` revision.

## v0.2.0

GraphCombinations v0.2.0 is a substantial rewrite of the graph-generation and canonicalization core while preserving the compact `allgraphs(n)` interface and deterministic public graph representatives.

### User-visible changes

- `allgraphs` no longer mutates its input vertex specification.
- Symmetry denominators are returned exactly as `BigInt` values instead of `Float64` values.
- `build_graph` preserves sparse vertex labels, parallel-edge multiplicities, and self-loops exactly and validates explicit vertex bounds.
- Edge representations use `Pair{Int,Int}` with canonical endpoints `a <= b`; self-loops are represented as `a => a`.
- Output topology ordering remains deterministic after canonical reduction.

The `Float64` to `BigInt` symmetry-denominator change is the main API compatibility boundary in this release. Code that explicitly requires floating-point symmetry factors should convert at the use site.

### Generation and canonicalization

Production graph generation now enumerates degree-constrained multigraphs directly through residual degrees and edge multiplicities rather than materializing every Wick pairing first. The former Wick implementation is retained internally as a small-system correctness oracle.

Generation uses a hybrid exact reduction strategy. Low-redundancy inputs use completed-graph reduction directly. Once the degree-preserving internal relabeling factor is large enough to amortize the reduction cost, production quotients isomorphic partial states at completed multiplicity-row boundaries. The state key includes fixed external labels, target degree information, and the closed/open row frontier, so only partial graphs with equivalent continuation spaces are merged.

Partition-canonical keys are internal equality keys, not a new public labeling convention. Surviving row-reduced graphs are converted to the established public canonical `GraphRep` by traversing the same exact internal-label permutation orbit and comparing mapped edge multiplicities directly. This avoids rebuilding and sorting an edge vector for every permutation while preserving byte-for-byte public representatives. Public `canonical_form` and the direct generator retain the independent in-place edge-list implementation as a reference path.

The package supports parallel edges, self-loops/tadpoles, fixed degree-1 external vertices, connected or disconnected generation, and quotienting over degree-preserving internal vertex relabelings.

### Performance

Representative certified Julia LTS benchmarks for scalar `phi^4` two-point topologies on the final v0.2.0 release candidate are approximately:

| interaction order | production `allgraphs` time |
| ---: | ---: |
| 2 | 13 us |
| 3 | 112 us |
| 4 | 1.56 ms |
| 5 | 12.85 ms |

At order 5, the row-reduced production path uses about 24.6 MB and 299k allocations. Before the generation/canonicalization optimization series, the same workload was roughly 1.67 s, 3.50 GB, and 25.6 million allocations. The direct degree-constrained generator also avoids constructing the 13,749,310,575 Wick pairings associated with this case.

The final canonical-label conversion itself is about 6.2x faster at five internal vertices than the retained in-place edge-list implementation (about 2.84 us versus 17.47 us on the release benchmark runner).

These figures are benchmark references rather than API guarantees. Exact isomorphism reduction remains combinatorial at sufficiently high order; profiling at orders 6-7 is retained as guidance for future optimization work rather than as a supported performance bound.

### Validation

The v0.2.0 implementation is covered by an independent Wick reference oracle over a systematic small-degree domain. Tests verify exact topology classes, public canonical representatives, symmetry denominators, automorphism-based identities, connected/disconnected sectors, loops, parallel edges, fixed external labels, and reconstruction of the full Wick pairing count. Julia LTS and the current Julia test lane, documentation, formatting, spell checking, and benchmark tracking form the release gate.

```@meta
CurrentModule = GraphCombinations
```

# Workspaces and performance

A graph-generation or graph-mining loop canonicalizes millions of small or medium graphs. At
that rate, allocating search storage and intermediate graph objects dominates the search
itself. The package separates storage from computation: a [`CanonicalizationWorkspace`](@ref)
holds every reusable search buffer, and a [`GraphBuilder`](@ref) (or a `Graphs.SimpleGraph`
/ `Graphs.SimpleDiGraph` passed directly) supplies the input graph.

```@docs
CanonicalizationWorkspace
canonicalize!
```

We refill one builder with a small multigraph and canonicalize it with one workspace. After the
first call sizes the buffers, subsequent calls allocate nothing:

```@example perf
using GraphCombinations

ws = CanonicalizationWorkspace()
b = GraphBuilder{ColoredGraph}()

function load!(b)
    empty!(b)
    foreach(color -> push_vertex!(b, color), (1, 2, 3, 3))
    foreach(edge -> push!(b, edge), (1 => 3, 2 => 4, 3 => 4, 3 => 4, 3 => 4))
    return b
end

allocations(ws, b) = @allocated canonicalize!(ws, load!(b))
allocations(ws, b)
allocations(ws, b)
```

The result of `canonicalize!` aliases workspace buffers, so read what you need before the
next mutating call:

```@example perf
c = canonicalize!(ws, load!(b))
group_order(Int, c), canonical_form(b, c) == canonical_form(ColoredGraph(b))
```

## Zero-allocation workspace verbs

Every in-place workspace entrypoint reuses the same [`CanonicalizationWorkspace`](@ref) with
`0 B` warmed allocations across both [`ColoredGraph`](@ref)/[`ColoredDiGraph`](@ref) and
direct `Graphs.SimpleGraph`/`Graphs.SimpleDiGraph` inputs:

- [`canonicalize!`](@ref), [`automorphism_group!`](@ref), and
  [`canonicalize_with_group!`](@ref) for canonical labelings, orbits, and sparse generators;
- [`canonical_hash128!`](@ref) for 128-bit canonical digests without materializing
  [`canonical_form`](@ref);
- [`is_isomorphic!`](@ref) and [`isomorphism!`](@ref) for 5-stage filtered isomorphism
  testing and witness extraction.

Because a `CanonicalizationWorkspace` is single-threaded and cheap to construct, parallel
workloads allocate one workspace per task (see
[High-throughput ego-net hashing](../examples/high_throughput_hashing.md)).

## Multi-kernel solver architecture

[`canonicalize`](@ref), [`canonicalize!`](@ref), and [`automorphism_group`](@ref) dispatch
automatically based solely on isomorphism invariants (size, directedness, degree profile,
multiplicity, and component structure), so kernel selection never affects canonicity:

1. **Connected-component decomposition.** Disconnected graphs split into components first,
   keeping symmetric copies of identical components inexpensive.
2. **Linear-time structural kernels.** Simple trees and simple directed or undirected cycles
   are canonicalized directly in `O(n)` time via exact AHU subtree hashing [Aho1974](@cite)
   and Booth minimal rotation [Booth1980](@cite), with `O(n)` minimal wreath generator
   extraction for `automorphism_group`.
3. **Canonical-safe sparse preprocessing (twin quotienting, 2-core peeling, and singleton
   stripping).** Twin-rich simple graphs (`129..8192` vertices with low degree diversity)
   undergo exact `O(n + m)` true/false twin quotienting before search, collapsing wreath
   products and blowups prior to individualization-refinement [Anders2023](@cite). Sparse
   graphs with dangling tree appendages undergo iterative 2-core degree-1 peeling via exact
   AHU subtree signatures, and graphs whose root 1-WL equitable partition isolates large
   singleton regions strip those singletons and encode their adjacency into non-singleton
   vertex colors before recursing on the reduced core.
4. **Parametric packed bitset kernels (`PackedRefinementScratch{N,W,I}`).** Dense and small
   simple or multi-edge-colored graphs up to 512 vertices run on a unified parametric bitset
   refinement engine instantiated at 64-bit (`Packed64`, `n <= 64`), 128-bit (`Packed128`,
   `65..128`), 256-bit (`Packed256`, `129..256`), and 512-bit (`Packed512`, `257..512`) word
   widths, loaded directly from CSR adjacency. All multi-word kernels support Traces-style
   step-by-step mid-refinement trace aborts and shallow-BFS strongly-regular-graph (SRG)
   lookahead to prune 1-WL-blind search trees early [McKay2014](@cite).
5. **Compact 2-queue sparse solver with dynamic component recursion.** Larger, sparse, or
   multi-edged graphs use a 2-queue sparse individualization-refinement engine with 4-way
   unrolled neighbor bitset accumulation, `bestcell` target selection, monotone
   partition-count tie-breaking, recursive in-search dynamic component decomposition when
   individualization splits the remaining non-singleton vertices into independent components,
   and dynamic Schreier-Sims targeted walks with birthday-paradox leaf hashing and blueprint
   replay for high-symmetry search trees [McKay2014, Junttila2007, Anders2021](@cite).
   [`automorphism_group!`](@ref) runs in automorphism-only mode (`find_canonical = false`),
   pruning branches as soon as their refinement trace diverges from the first leaf.

Search workspaces scale with actual search depth (`O(n + m)` initial allocation instead of
`O(n^2)`), and sub-workspaces are allocated lazily on first use.

## Standalone C-ABI (`--trim=safe`) and benchmark suite

The repository ships two companion infrastructure directories alongside the core Julia
package:

- **`cabi/` (standalone C-ABI shared library):** compiles `libgraphcombinations.so` (or
  `.dylib`/`.dll`) via `JuliaC` with `--trim=safe` (`make cabi`), exposing zero-based CSR
  entrypoints (`gc_canonicalize_csr`, `gc_canonical_hash128_csr`,
  `gc_automorphism_group_csr`, `gc_is_isomorphic_csr`) with reusable per-thread workspaces
  for C, C++, Python (`ctypes`), and Rust callers.
- **`benchmarks/solver_suite/` (8-solver benchmark harness):** compiles pinned native `-O3`
  builds of `densenauty`, `sparsenauty`, `Traces`, `bliss`, `dejavu`, `sassy+Traces`,
  `sassy+nauty`, and `sassy+bliss`, cross-verifies exact `log10(|Aut|)` agreement and `0 B`
  allocations across core, extreme-frontier, and external DIMACS corpora, and generates
  Dolan-More performance profiles. See [Comparison with nauty, Traces, bliss, dejavu, and sassy](@ref).

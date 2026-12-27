```@meta
CurrentModule = GraphCombinations
```

# Workspaces and performance

A diagram engine canonicalizes the same few shapes of graph again and again, often millions of times. At that rate the cost of allocating search storage and graph values dominates the search itself. The package therefore separates the storage from the call: a workspace holds every buffer of the search, and a [`GraphBuilder`](@ref) holds the input graph.

```@docs
CanonicalizationWorkspace
canonicalize!
```

We refill one builder with a small diagram and canonicalize it with one workspace. After the first call has sized the buffers, further calls allocate nothing:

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

The result of `canonicalize!` lives in the workspace, so we read what we need before the next call:

```@example perf
c = canonicalize!(ws, load!(b))
group_order(Int, c), canonical_form(b, c) == canonical_form(ColoredGraph(b))
```

## Choosing a kernel

`canonicalize`, `canonicalize!`, and [`automorphism_group`](@ref) choose among several search kernels. Simple connected trees and simple directed or undirected cycles (including individual components of forests and cycle unions) are canonicalized directly in `O(n)` time via exact AHU subtree hashing and Booth minimal rotation, with `O(n)` minimal wreath generator extraction for `automorphism_group`. Twin-rich simple graphs (`129..8192` vertices with low degree diversity) pass through exact `O(n + m)` true/false twin module quotienting before search. General simple graphs up to 64 vertices run on a single-word (`UInt64`) bitset kernel loaded directly from CSR; simple graphs of 65 to 128 vertices use a two-word (`UInt128`) bitset kernel; dense or directed simple graphs of 129 to 256 vertices use a four-word (`256`-bit) bitset kernel; dense simple graphs of 257 to 512 vertices use an eight-word (`512`-bit) bitset kernel; all three multi-word bitset kernels support Traces-style step-by-step mid-refinement trace aborts for 1-WL-blind graphs. Larger, sparse, or multi-edged graphs take a compact 2-queue sparse individualization-refinement search with 4-way unrolled neighbor bitset accumulation, `bestcell` target selection, monotone partition-count tie-breaking, and unbounded incremental Schreier-Sims targeted walks for high-symmetry search trees, building on the individualization-refinement framework of nauty and Traces [McKay2014](@cite). `automorphism_group` runs in automorphism-only mode (`find_canonical = false`), pruning branches as soon as their refinement trace diverges from the first leaf. The choice depends only on isomorphism invariants of the graph, such as its size, degree distribution, and whether it has repeated edges, so it never breaks canonicity. Search workspaces scale dynamically with actual search depth (`O(n + m)` initial allocation instead of `O(n^2)`), sub-workspaces are allocated lazily on first use, and a warmed [`CanonicalizationWorkspace`](@ref) canonicalizes both small and large graphs without allocating. A disconnected graph is split into its components first, which keeps symmetric copies of one component cheap. [Comparison with nauty, Traces, bliss, and dejavu](@ref) reports how these kernels compare with native C/C++ solvers.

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

`canonicalize` and `canonicalize!` choose among several search kernels. Simple connected trees and simple directed or undirected cycles (including individual components of forests and cycle unions) are canonicalized directly in `O(n)` time via exact AHU subtree hashing and Booth minimal rotation. General simple graphs of up to 64 vertices run on kernels that keep a partition cell or an adjacency row in one machine word (`UInt64`); simple graphs of 65 to 128 vertices use a two-word (`UInt128`) bitset refinement kernel; larger or multi-edged graphs take a sparse splitter-queue individualization-refinement search with `bestcell` target selection, refinement-trace node invariants, lazy neighbor bitsets, and automorphism pruning, as nauty and Traces do [McKay2014](@cite). The choice depends only on isomorphism invariants of the graph, such as its size, degree structure, and whether it has repeated edges, so it never breaks canonicity. Search workspaces scale dynamically with actual search depth (`O(n + m)` initial allocation instead of `O(n^2)`), sub-workspaces are allocated lazily on first use, and a warmed [`CanonicalizationWorkspace`](@ref) canonicalizes both small and large graphs without allocating. A disconnected graph is split into its components first, which keeps symmetric copies of one component cheap. [Comparison with nauty, Traces, bliss, and dejavu](@ref) reports how these kernels compare with native C/C++ solvers.

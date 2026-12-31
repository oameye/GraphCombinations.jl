```@meta
CurrentModule = GraphCombinations
```

# Workspaces and performance

Graph-generation and graph-mining loops canonicalize millions of small or medium graphs,
where allocating search buffers and intermediate graphs dominates runtime. The package
separates reusable storage ([`CanonicalizationWorkspace`](@ref)) from graph input
([`GraphBuilder`](@ref), [`ColoredGraph`](@ref), or direct [`Graphs.SimpleGraph`](@extref Graphs.SimpleGraphs.SimpleGraph) /
[`Graphs.SimpleDiGraph`](@extref Graphs.SimpleGraphs.SimpleDiGraph) inputs).

```@contents
Pages = ["performance.md"]
Depth = 2:3
```

## Zero-allocation workspace loops

Refilling one [`GraphBuilder`](@ref) and reusing one [`CanonicalizationWorkspace`](@ref)
sizes the internal buffers on the first call and allocates nothing afterward:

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

The returned [`Canonicalization`](@ref) aliases workspace storage, so extract any data you
need before the next mutating call:

```@example perf
c = canonicalize!(ws, load!(b))
group_order(Int, c), canonical_form(b, c) == canonical_form(ColoredGraph(b))
```

All six `!` workspace verbs ([`canonicalize!`](@ref), [`automorphism_group!`](@ref),
[`canonicalize_with_group!`](@ref), [`canonical_hash128!`](@ref), [`is_isomorphic!`](@ref),
and [`isomorphism!`](@ref)) achieve `0 B` warmed allocations across both colored multigraphs
and direct [`Graphs.SimpleGraph`](@extref Graphs.SimpleGraphs.SimpleGraph) / [`Graphs.SimpleDiGraph`](@extref Graphs.SimpleGraphs.SimpleDiGraph) inputs.
Workspaces are single-threaded and inexpensive to create, so parallel loops allocate one
workspace per task (see
[Common patterns in a large network](../examples/high_throughput_hashing.md)).

```@docs
CanonicalizationWorkspace
canonicalize!
```

## Automatic solver dispatch

Canonicalization and automorphism queries dispatch automatically using only isomorphism
invariants (connected components, tree/cycle structure, twin modules, degree profile,
multiplicity, and graph size), so kernel choice never affects canonicity:

- Disconnected graphs split into connected components first.
- Simple trees and cycles use ``O(n)`` exact structural kernels [Aho1974, Booth1980](@cite).
- Sparse graphs apply exact canonical-safe preprocessing (twin-module quotienting
  [Anders2023](@cite), 2-core leaf peeling, and singleton stripping) before search.
- Dense and moderate graphs run on packed bitset refinement kernels, while larger or
  multi-edged graphs use a sparse individualization-refinement engine with component
  recursion and dynamic Schreier–Sims pruning
  [McKay2014, Junttila2007, Junttila2011, Anders2021, Seress2003](@cite).

Workspace memory scales as ``O(n + m)`` with actual search depth rather than ``O(n^2)``,
with sub-workspaces allocated lazily on first use.

## C-ABI and native solver benchmarks

The repository also ships a standalone `--trim=safe` C-ABI shared library (`cabi/`, built
with `make cabi`) for C, C++, Python, and Rust callers, and a reproducible 8-solver
benchmark harness (`benchmarks/solver_suite/`) generating Dolan–Moré profiles against
natively compiled `nauty`, `Traces`, `bliss`, `dejavu`, and `sassy`. See
[Comparison with nauty, Traces, bliss, dejavu, and sassy](@ref).

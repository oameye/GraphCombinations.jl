```@meta
CurrentModule = GraphCombinations
CollapsedDocStrings = true
```

# Workspaces and performance

For a few graphs you can skip this page. If you have millions of small graphs, asking for new
memory each time makes your program slow, and you can avoid that.

## Zero-allocation loops

A [`CanonicalizationWorkspace`](@ref) holds the memory of the search, and a [`GraphBuilder`](@ref)
holds the graph. You make both once and use them for all graphs:

```@example perf
using GraphCombinations

workspace = CanonicalizationWorkspace()
builder = GraphBuilder{ColoredGraph}()

function canonicalize_ring!(workspace, builder, n)
    empty!(builder)
    for _ in 1:n
        push_vertex!(builder)
    end
    for i in 1:n
        push!(builder, i => mod1(i + 1, n))
    end
    return canonicalize!(workspace, builder)
end

group_order(canonicalize_ring!(workspace, builder, 6))
```

The first call sets up the memory. After that, no new memory is needed:

```@example perf
count_bytes(workspace, builder) = @allocated canonicalize_ring!(workspace, builder, 6)
count_bytes(workspace, builder)
count_bytes(workspace, builder)
```

There are two things to know:

- The result lives in the workspace, and the next call overwrites it. Take out what you need first.
- A workspace belongs to one task. If you run in parallel, make one for each task, as in
  [Common patterns in a large network](../examples/high_throughput_hashing.md).

The other functions that use this workspace also end in `!` and work in the same way, for example
[`canonical_hash128!`](@ref) and [`is_isomorphic!`](@ref). They also accept a
[`Graphs.SimpleGraph`](@extref Graphs.SimpleGraphs.SimpleGraph) or
[`Graphs.SimpleDiGraph`](@extref Graphs.SimpleGraphs.SimpleDiGraph).

```@docs
CanonicalizationWorkspace
canonicalize!
```

## Choosing the algorithm

You do not have to choose an algorithm. The package looks at the graph and picks one:

- A graph with several separate parts is split, and each part is solved on its own.
- Trees and rings have fast methods of their own [Aho1974, Booth1980](@cite).
- Large sparse graphs are made smaller first, for example by reducing them to their 2-core and merging
  twins, vertices with the same neighbors [Anders2023](@cite).
- What is left goes to an individualization-refinement search, which uses the symmetries it finds to
  skip equivalent branches [McKay2014, Junttila2007, Junttila2011, Anders2021](@cite).

The choice depends only on the graph and not on its numbering, so it never changes the
result. For timings, see
[Comparison with nauty, Traces, bliss, dejavu, and sassy](@ref).

## Standalone binaries and other languages

The package is trimmable: `juliac` can compile a program that uses it with `--trim=safe`, which leaves
out all code that is not needed. The tests check this for the public functions whenever the code changes.

In the same way you can build a shared library and call it from C, C++, Python or Rust. The folder
`cabi/` in the repository contains the code, and `make cabi` builds it.

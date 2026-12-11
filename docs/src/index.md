# GraphCombinations.jl

[![docs](https://img.shields.io/badge/docs-online-blue.svg)](https://oameye.github.io/GraphCombinations.jl/)
[![codecov](https://codecov.io/gh/oameye/GraphCombinations.jl/branch/main/graph/badge.svg)](https://app.codecov.io/gh/oameye/GraphCombinations.jl)
[![Benchmarks](https://github.com/oameye/GraphCombinations.jl/actions/workflows/Benchmarks.yaml/badge.svg?branch=main)](https://oameye.github.io/GraphCombinations.jl/benchmarks/)

[![Code Style: Blue](https://img.shields.io/badge/blue%20style%20-%20blue-4495d1.svg)](https://github.com/JuliaDiff/BlueStyle)
[![Aqua QA](https://raw.githubusercontent.com/JuliaTesting/Aqua.jl/master/badge.svg)](https://github.com/JuliaTesting/Aqua.jl)
[![jet](https://img.shields.io/badge/%F0%9F%9B%A9%EF%B8%8F_tested_with_JET.jl-233f9a)](https://github.com/aviatesk/JET.jl)
[![StrictMode](https://img.shields.io/badge/tested_with-StrictMode.jl-blue)](https://github.com/el-oso/StrictMode.jl)

GraphCombinations.jl generates non-isomorphic multigraph topologies for a prescribed set of vertex degrees, with Feynman-diagram generation as the primary use case, and canonicalizes colored graphs and digraphs.

A degree histogram `n` uses `n[k]` for the number of degree-`k` vertices. Degree-1 vertices are fixed external vertices; internal vertices are quotient-labeled under degree-preserving relabelings. Parallel edges and self-loops/tadpoles are supported.

```julia
using GraphCombinations

p = DegreeHistogram([2, 0, 0, 2])
graphs = generate_graphs(p, Connected)
```

Each result `r` holds `r.graph`, the class's `canonical_form` as a `ColoredGraph`, and `r.weight`, the exact number of labeled half-edge matchings in the class. The symmetry factor of the topology is `symmetry_factor(p, r)`. Pass `AnyConnectivity` instead of `Connected` to keep disconnected graphs.

The generator enumerates degree-constrained multigraphs directly instead of first constructing all Wick pairings. It uses a hybrid exact reduction strategy: low-redundancy inputs canonicalize completed graphs directly, while larger internal relabeling sectors quotient isomorphic partial states at completed multiplicity-row boundaries. Representatives, result ordering, and weights remain deterministic and exact. A brute-force Wick implementation is retained internally as a small-system correctness oracle.

## Explicit degree sequences

`DegreeSequence` is the lower-level interface when the vertices already exist explicitly rather than being specified through a degree histogram.

```julia
p = DegreeSequence([1, 1, 4, 4], [1, 2, 3, 3])
graphs = generate_graphs(p, Connected)
```

Here `degrees[v]` is the prescribed degree of vertex `v` and `colors[v]` its color. Relabelings preserve colors, so a vertex with a color of its own keeps its label. An optional color-pair matrix restricts which colors may be joined by an edge.

## Colored-port matching

For downstream diagram engines that need directed, typed half-edge matching rather than scalar degree sequences, `PortMatching` generates the classes of colored-port matchings.

```julia
p = PortMatching(ones(Int, 3, 1), ones(Int, 3, 1))
graphs = generate_graphs(p, AnyConnectivity)
```

Rows of the source/target count matrices are vertices and columns are opaque port colors. Optional vertex colors and an admissibility array indexed by vertex and port colors restrict the matching. Each result also holds `r.port_edges`, the generator's representative. Signed or graded consumers pass their own `AbstractTransport{W}`, which carries the weight of each class and an optional pruning rule; GraphCombinations remains agnostic about the physical or algebraic meaning of any resulting sign.

## Canonicalization

```julia
g = ColoredGraph([1, 1, 2], [1 => 3, 2 => 3])
c = canonicalize(g)
group_order(c)       # 2
canonical_form(g, c) # the canonical image
```

`canonicalize` handles directed and undirected graphs with vertex colors, edge colors, parallel edges and loops, and picks the kernel itself. `canonicalize!(ws, g)` reuses a `CanonicalizationWorkspace` and does not allocate when warmed. `is_isomorphic`, `isomorphism` and `automorphism_group` build on it.

The package is heavily inspired by [this Mathematica StackExchange post](https://mathematica.stackexchange.com/questions/170268/how-to-generate-all-feynman-diagrams-with-mathematica) by AccidentalFourierTransform. A Mathematica notebook based on that approach is available in the [examples folder](https://github.com/oameye/GraphCombinations.jl/tree/main/examples).

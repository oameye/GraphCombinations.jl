```@meta
CurrentModule = GraphCombinations
```

# Canonical forms and isomorphism

Two labelings of the same graph are different values, yet we want to recognize them as one isomorphism class. The package does this by canonical labeling. It assigns every vertex a canonical position that depends only on the graph and not on its labels, so relabeling a graph into its canonical positions sends all labelings of one graph to the same value. Comparing graphs then reduces to comparing values, and a canonical form can serve as a dictionary key.

```@docs
canonicalize
Canonicalization
canonical_form(::ColoredMultigraph)
canonical_form(::ColoredMultigraph, ::Canonicalization)
canonical_permutation(::Canonicalization)
canonical_rank(::Canonicalization, ::Integer)
```

We take the 6-cycle and a scrambled copy of it. Both canonicalize to the same graph:

```@example canon
using GraphCombinations

cycle = ColoredGraph(6, [i => mod1(i + 1, 6) for i in 1:6])
scrambled = relabel(cycle, [4, 1, 6, 3, 5, 2])
canonical_form(cycle) == canonical_form(scrambled)
```

Reusing the canonical permutation avoids a second search:

```@example canon
c = canonicalize(scrambled)
relabel(scrambled, canonical_permutation(c)) == canonical_form(scrambled, c)
```

## Symmetry as a by-product

The search that finds the canonical positions also finds the symmetries of the graph, the relabelings that leave it unchanged. Their number comes with every canonicalization at no extra cost. It counts vertex relabelings only. A multigraph [`symmetry_factor`](@ref) also counts exchanges of parallel edges and of the two ends of an undirected loop.

```@docs
group_order
has_trivial_automorphisms
```

The 6-cycle has its six rotations and six reflections. Coloring one vertex differently leaves only the reflection through it:

```@example canon
colored = ColoredGraph([2, 1, 1, 1, 1, 1], [i => mod1(i + 1, 6) for i in 1:6])
group_order(c), group_order(canonicalize(colored))
```

## Canonical hashing

When graphs are deduplicated in large tables or streamed through a loop, building a relabeled
canonical graph allocates a new value on every call. [`canonical_hash128`](@ref) and
[`canonical_hash128!`](@ref) hash the canonical vertex colors and sorted canonical edges
directly into a `UInt128` digest without materializing [`canonical_form`](@ref). Both
accept `Graphs.SimpleGraph` and `Graphs.SimpleDiGraph` directly with `0 B` warmed
allocations (see [Graphs and builders](@ref) and
[High-throughput ego-net hashing](../examples/high_throughput_hashing.md)).

```@docs
canonical_hash128
canonical_hash128!
```

```@example canon
canonical_hash128(cycle) == canonical_hash128(scrambled)
```

## Isomorphism

Isomorphism tests filter non-isomorphic pairs through fast degree-multiset and 1-WL checks
before canonicalizing, and verify candidate bijections directly against the adjacency lists.
Loops reuse a [`CanonicalizationWorkspace`](@ref) via [`is_isomorphic!`](@ref) and
[`isomorphism!`](@ref).

```@docs
is_isomorphic
is_isomorphic!
isomorphism
isomorphism!
```

```@example canon
ok, p = isomorphism(cycle, scrambled)
is_isomorphic(cycle, colored), ok && relabel(cycle, p) == scrambled
```

## Subgraph embeddings

[`count_embeddings`](@ref), [`has_embedding`](@ref), [`find_embedding`](@ref), and
[`foreach_embedding`](@ref) solve exact induced and edge-monomorphic subgraph matching on
colored multigraphs, digraphs, and `Graphs.AbstractGraph` inputs. Grochow-Kellis
symmetry-breaking constraints derived from [`automorphism_group`](@ref) give an exact
`|Aut(pattern)|` speedup for unlabeled counting and unsatisfiable decision queries, while
optional `vertex_relation`, `edge_relation`, `mandatory`, `forbidden`, `labeled`,
`max_matches`, and `timeout` keywords provide full VF2-style pattern matching.

```@docs
count_embeddings
has_embedding
find_embedding
foreach_embedding
DefaultVertexRelation
DefaultEdgeRelation
```

```@example canon
tri = ColoredGraph(3, [1 => 2, 2 => 3, 3 => 1])
k4 = ColoredGraph(4, [i => j for i in 1:4 for j in (i + 1):4])
count_embeddings(tri, k4; induced=true), find_embedding(tri, k4; mandatory=[1 => 4])
```

## Dynamic canonicalization and incremental edits

For local search, branch-and-bound, and Markov-chain graph updates, [`DynamicCanonicalState`](@ref) tracks an editable graph with nested [`checkpoint!`](@ref) and [`rollback!`](@ref), `O(1)` restoration of cached canonical states, surviving-automorphism filtering, exact single-edge stabilizers, orbit-reduced edge proposals, and exact multigraph symmetry-factor ratios:

```@docs
DynamicCanonicalState
current_graph
insert_edge!
remove_edge!
checkpoint!
rollback!
canonical_form(::DynamicCanonicalState)
surviving_automorphisms
edge_stabilizer
symmetry_factor_ratio
equivalent_edge_orbit
```

```@example canon
st = DynamicCanonicalState(cycle)
ratio = symmetry_factor_ratio(st, 1, 4)
mark = checkpoint!(st)
insert_edge!(st, 1, 4)
after_order = group_order(canonicalize!(st))
rollback!(st, mark)
ratio, after_order, group_order(canonicalize!(st))
```

## Two-tier lazy canonical cache

[`CanonicalCache`](@ref) acts as an isomorphism-invariant transposition table keyed first by an `O(n + m)` 1-WL color-refinement signature, deferring exact canonicalization until a second graph hits the same 1-WL bucket:

```@docs
CanonicalCache
CacheStats
cache_stats
```

```@example canon
cache = CanonicalCache(ColoredGraph, String)
cache[cycle] = "C6"
cache[colored] = "colored C6"
cache[scrambled], cache_stats(cache)
```

## Automatic differentiation (`ChainRulesCore.jl`)

When `ChainRulesCore.jl` is loaded, the `ChainRulesCoreExt` extension marks discrete combinatorial queries (`canonicalize`, `canonicalize!`, `canonical_form`, `canonical_permutation`, `canonical_rank`, `automorphism_group`, `group_order`, `is_isomorphic`, `isomorphism`, `generate_graphs`, `bsgs`, `count_embeddings`, `is_bridge_free`, `is_2edge_connected`, and `is_3edge_connected`) with `ChainRulesCore.@non_differentiable`. Reverse-mode automatic differentiation backends therefore treat graph symmetries, canonical labelings, and enumerated topologies as fixed discrete structure without differentiating through search internals.

Continuous calculations built on top of those discrete results remain end-to-end differentiable: [`project_invariant`](@ref) averages array entries over group orbits using standard differentiable indexing and arithmetic, and custom [`AbstractTransport`](@ref) implementations with generic numeric weights propagate gradients through accumulated diagram weights.

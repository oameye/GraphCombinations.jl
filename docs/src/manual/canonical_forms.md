```@meta
CurrentModule = GraphCombinations
CollapsedDocStrings = true
```

# Canonical forms and isomorphism

Two labelings of the same graph are distinct values, yet represent the same isomorphism
class. Canonical labeling assigns every vertex a canonical position that depends only on the
graph structure and colors, sending every relabeling of a graph to the same
[`canonical_form`](@ref). Comparing graphs then reduces to value equality, and canonical
forms serve directly as dictionary keys.

```@contents
Pages = ["canonical_forms.md"]
Depth = 2:3
```

## Canonical labeling

Take the 6-cycle and a scrambled copy of it. Both canonicalize to the same graph, and
reusing the [`Canonicalization`](@ref) result avoids a second search:

```@example canon
using GraphCombinations

cycle = ColoredGraph(6, [i => mod1(i + 1, 6) for i in 1:6])
scrambled = relabel(cycle, [4, 1, 6, 3, 5, 2])

c = canonicalize(scrambled)
canonical_form(cycle) == canonical_form(scrambled, c),
relabel(scrambled, canonical_permutation(c)) == canonical_form(scrambled, c)
```

```@docs
canonicalize
Canonicalization
canonical_form(::ColoredMultigraph)
canonical_form(::ColoredMultigraph, ::Canonicalization)
canonical_permutation(::Canonicalization)
canonical_rank(::Canonicalization, ::Integer)
```

## Symmetry as a by-product

The canonicalization search discovers the vertex automorphism group order at no extra cost.
It counts vertex relabelings only; a multigraph [`symmetry_factor`](@ref) also accounts for
parallel edges and undirected self-loop ends. Coloring one vertex of the 6-cycle breaks its
12 symmetries down to the single reflection through that vertex:

```@example canon
colored = ColoredGraph([2, 1, 1, 1, 1, 1], [i => mod1(i + 1, 6) for i in 1:6])
group_order(c), group_order(canonicalize(colored))
```

```@docs
group_order
has_trivial_automorphisms
```

## Canonical hashing

When deduplicating graphs in large hash tables or streaming loops, materializing a relabeled
[`canonical_form`](@ref) allocates a new graph on every call. [`canonical_hash128`](@ref)
and [`canonical_hash128!`](@ref) hash the canonical representation directly into a `UInt128`
digest without building a new graph. Both accept [`Graphs.SimpleGraph`](@extref Graphs.SimpleGraphs.SimpleGraph) and
[`Graphs.SimpleDiGraph`](@extref Graphs.SimpleGraphs.SimpleDiGraph) directly, and [`canonical_hash128!`](@ref) allocates `0 B`
on warmed calls (see [Common patterns in a large network](../examples/high_throughput_hashing.md)):

```@example canon
canonical_hash128(cycle) == canonical_hash128(scrambled)
```

```@docs
canonical_hash128
canonical_hash128!
```

## Isomorphism

Use [`is_isomorphic`](@ref) for a boolean equivalence check and [`isomorphism`](@ref) when
you also need an explicit witness permutation; use their `!` workspace counterparts in hot
loops. For embedding a smaller pattern inside a larger host graph, see
[Subgraph matching](@ref).

```@example canon
ok, p = isomorphism(cycle, scrambled)
is_isomorphic(cycle, colored), ok && relabel(cycle, p) == scrambled
```

```@docs
is_isomorphic
is_isomorphic!
isomorphism
isomorphism!
```

## Dynamic canonicalization and incremental edits

When a local search, branch-and-bound solver, or Markov-chain sampler modifies a graph one
edge or color at a time, [`DynamicCanonicalState`](@ref) maintains canonical state
incrementally with ``O(1)`` rollback via [`checkpoint!`](@ref) and [`rollback!`](@ref),
surviving automorphisms, edge stabilizers, orbit-reduced proposals, and exact multigraph
symmetry-factor ratios:

```@example canon
st = DynamicCanonicalState(cycle)
ratio = symmetry_factor_ratio(st, 1, 4)
mark = checkpoint!(st)
insert_edge!(st, 1, 4)
after_order = group_order(canonicalize!(st))
rollback!(st, mark)
ratio, after_order, group_order(canonicalize!(st))
```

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

## Two-tier lazy canonical cache

When most graphs in a workload are distinct, [`CanonicalCache`](@ref) avoids running exact
canonicalization on every lookup by indexing entries first with an ``O(n + m)`` 1-WL
color-refinement signature and canonicalizing lazily on bucket collisions:

```@example canon
cache = CanonicalCache(ColoredGraph, String)
cache[cycle] = "C6"
cache[colored] = "colored C6"
cache[scrambled], cache_stats(cache)
```

```@docs
CanonicalCache
CacheStats
cache_stats
```

## Automatic differentiation (`ChainRulesCore.jl`)

When `ChainRulesCore.jl` is loaded, all discrete canonicalization, isomorphism,
automorphism, BSGS, double-coset, subgraph-matching, generation, constraint, and
dynamic-state queries are marked with `ChainRulesCore.@non_differentiable`. Reverse-mode
automatic differentiation backends therefore treat discrete graph structure as constant
without differentiating through search internals, while continuous operations built on top
(such as [`project_invariant`](@ref) and numeric [`AbstractTransport`](@ref) weights) remain
end-to-end differentiable.

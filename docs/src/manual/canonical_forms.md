```@meta
CurrentModule = GraphCombinations
CollapsedDocStrings = true
```

# Canonical forms and isomorphism

Two graphs are isomorphic if they only differ in the numbering of their vertices. Comparing all
numberings would take forever. Instead, we give every graph a standard numbering that does not
depend on the one it came with. The result is its canonical form, and two graphs are isomorphic
exactly when their canonical forms are equal.

## Canonical labeling

We take a ring of six vertices, and the same ring with other numbers:

```@example canon
using GraphCombinations

ring = ColoredGraph(6, [i => mod1(i + 1, 6) for i in 1:6])
renumbered = relabel(ring, [4, 1, 6, 3, 5, 2])
canonical_form(ring) == canonical_form(renumbered)
```

[`canonicalize`](@ref) does the actual work. Its result also knows the new numbering, so you can
apply it yourself:

```@example canon
c = canonicalize(renumbered)
relabel(renumbered, canonical_permutation(c)) == canonical_form(ring)
```

```@docs
canonicalize
Canonicalization
canonical_form(::ColoredMultigraph)
canonical_form(::ColoredMultigraph, ::Canonicalization)
canonical_permutation(::Canonicalization)
canonical_rank(::Canonicalization, ::Integer)
```

## The number of symmetries

The search for the standard numbering also gives the order of the automorphism group, the number of
symmetries. The ring
has six rotations, and six more with a reflection:

```@example canon
group_order(c)
```

If one vertex gets its own color, only the reflection through this vertex is left, besides the
identity:

```@example canon
marked = ColoredGraph([2, 1, 1, 1, 1, 1], [i => mod1(i + 1, 6) for i in 1:6])
group_order(canonicalize(marked))
```

[Automorphism groups](@ref) shows how to get the symmetries themselves.

```@docs
group_order
has_trivial_automorphisms
```

## Canonical hashing

To find duplicates among many graphs you do not have to store the canonical forms. A hash of 128
bits is enough in practice, and it is faster because no new graph is made:

```@example canon
canonical_hash128(ring) == canonical_hash128(renumbered)
```

[Common patterns in a large network](../examples/high_throughput_hashing.md) uses this to sort many
small graphs.

```@docs
canonical_hash128
canonical_hash128!
```

## Isomorphism

If you only want to compare two graphs, use [`is_isomorphic`](@ref):

```@example canon
is_isomorphic(ring, marked)
```

[`isomorphism`](@ref) also tells you how to renumber the first graph to get the second one:

```@example canon
same, numbering = isomorphism(ring, renumbered)
relabel(ring, numbering) == renumbered
```

```@docs
is_isomorphic
is_isomorphic!
isomorphism
isomorphism!
```

## Dynamic canonicalization

In a simulation or a search you often add an edge, look at the result, and go back. A
[`DynamicCanonicalState`](@ref) remembers what it already knows, so going back is immediate. We add
a bond across the ring:

```@example canon
state = DynamicCanonicalState(ring)
group_order(canonicalize!(state))
```

```@example canon
before = checkpoint!(state)
insert_edge!(state, 1, 4)
group_order(canonicalize!(state))
```

```@example canon
rollback!(state, before)
group_order(canonicalize!(state))
```

[`symmetry_factor_ratio`](@ref) tells how the symmetry factor would change, without changing the
graph:

```@example canon
symmetry_factor_ratio(state, 1, 4)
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

## Canonical cache

A [`CanonicalCache`](@ref) is a dictionary in which isomorphic graphs are the same key:

```@example canon
cache = CanonicalCache(ColoredGraph, String)
cache[ring] = "ring"
cache[marked] = "ring with a marked vertex"
cache[renumbered]
```

It compares graphs by color refinement (1-WL) first, which is fast, and only computes the canonical
form if this cannot tell them apart. This pays off if most of your graphs are different.

```@docs
CanonicalCache
CacheStats
cache_stats
```

## Automatic differentiation

A canonical form has no derivative. If you load `ChainRulesCore.jl`, the functions that compare,
search or generate graphs are marked as not differentiable, so automatic differentiation treats
their results as constants. [`project_invariant`](@ref) and your own numeric weights can still be
differentiated.

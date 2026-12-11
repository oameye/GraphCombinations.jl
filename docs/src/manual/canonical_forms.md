```@meta
CurrentModule = GraphCombinations
```

# Canonical forms and isomorphism

Two labelings of the same diagram are different values, yet we want to recognize them as one graph. The package does this by canonical labeling. It assigns every vertex a canonical position that depends only on the graph and not on its labels, so relabeling a graph into its canonical positions sends all labelings of one graph to the same value. Comparing graphs then reduces to comparing values, and a canonical form can serve as a dictionary key.

```@docs
canonicalize
Canonicalization
canonical_form(::ColoredMultigraph)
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

The canonical permutation is the relabeling that produces the form, so reusing it avoids a second search:

```@example canon
c = canonicalize(scrambled)
relabel(scrambled, canonical_permutation(c)) == canonical_form(scrambled, c)
```

## Symmetry as a by-product

The search that finds the canonical positions also finds the symmetries of the graph, the relabelings that leave it unchanged. Their number comes with every canonicalization at no extra cost. It counts vertex relabelings only. A Feynman symmetry factor also counts exchanges of parallel edges and of the two ends of a loop, which is why generation computes it from weights instead.

```@docs
group_order
has_trivial_automorphisms
```

The 6-cycle has its six rotations and six reflections. Coloring one vertex differently leaves only the reflection through it:

```@example canon
colored = ColoredGraph([2, 1, 1, 1, 1, 1], [i => mod1(i + 1, 6) for i in 1:6])
group_order(c), group_order(canonicalize(colored))
```

## Isomorphism

Isomorphism tests are canonical forms compared. When we also need the map between two graphs, we compose one canonical permutation with the inverse of the other.

```@docs
is_isomorphic
isomorphism
```

```@example canon
p = isomorphism(cycle, scrambled)
is_isomorphic(cycle, colored), relabel(cycle, p) == scrambled
```

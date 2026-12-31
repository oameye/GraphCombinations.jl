```@meta
CurrentModule = GraphCombinations
CollapsedDocStrings = true
```

# Automorphism groups

A symmetry of a graph is a way to exchange its vertices such that all edges and colors stay the
same. All symmetries together form the automorphism group of the graph.

## Computing groups and orbits

As an example we take the Petersen graph. It has an outer ring, an inner star, and five edges that
join them:

```@example aut
using GraphCombinations

outer = [i => mod1(i + 1, 5) for i in 1:5]
spokes = [i => i + 5 for i in 1:5]
inner = [i + 5 => mod1(i + 2, 5) + 5 for i in 1:5]
petersen = ColoredGraph(10, [outer; spokes; inner])

G = automorphism_group(petersen)
group_order(G)
```

In a drawing you see only 10 of these 120 symmetries, the rotations and reflections. With the
others, every vertex can take the place of every other one. All vertices are in one orbit:

```@example aut
vertex_orbits(G)
```

The group does not store all 120 symmetries. It stores a few of them, the generators, and you get
the others by combining these:

```@example aut
length(generators(G))
```

If you also need the canonical form, [`canonicalize_with_group`](@ref) computes both at once.

```@docs
automorphism_group
automorphism_group!
canonicalize_with_group
canonicalize_with_group!
AutomorphismGroup
orbits
vertex_orbits
edge_orbits
```

## Sparse generators

In a large graph a generator often moves only a few vertices. [`sparse_generators`](@ref) gives the
generators in a form that stores only those. Here are two separate edges with 100 more vertices that
all have different colors:

```@example aut
using GraphCombinations: support_domain, support_images

colors = [1; 1; 2; 2; 3:102]
large = automorphism_group(ColoredGraph(colors, [1 => 2, 3 => 4]))
moved(s) = collect(support_domain(s)) => collect(support_images(s))
moved.(sparse_generators(large))
```

One generator exchanges vertices 1 and 2, the other one exchanges 3 and 4.

```@docs
SparsePermutation
SparseGeneratorList
generators
sparse_generators
num_generators
generator
support_size
support_domain
support_images
restrict_to
```

## Base and strong generating set

For more detailed questions, turn the group into a [`PermutationBSGS`](@ref). It stores a base
and strong generating set (BSGS), computed with the Schreier–Sims algorithm [Seress2003](@cite). For
example, you can ask for the stabilizer of vertex 1, the symmetries that leave it in place:

```@example aut
B = bsgs(G)
group_order(stabilizer(B, 1))
```

You can test if a permutation belongs to the group. Exchanging only the first two vertices is not a
symmetry:

```@example aut
[2, 1, 3, 4, 5, 6, 7, 8, 9, 10] in B
```

After `using Random`, `rand(B)` gives you a random symmetry, and [`foreach_permutation`](@ref) goes through all of
them.

Another common question is how many different ways there are to choose a few vertices. For two
vertices of the Petersen graph there are two, because they are either neighbors or not:

```@example aut
orbit_representatives(B, 2)
```

If you renumber a graph, its group changes too. [`relabel`](@ref) works on groups with the same
convention as on graphs, so you do not have to compute the group again.

```@docs
PermutationBSGS
bsgs
NoKnownOrder
NoSigns
group_degree
has_character
is_vanishing
base_points
orbit
stabilizer
setwise_pair_stabilizer
project_invariant
conjugate
foreach_permutation
foreach_orbit_representative
orbit_representatives
```

## Signed double cosets

Some symmetries come with a minus sign. For example, a tensor can change its sign when two of its
indices are exchanged. [`double_coset_canonicalize`](@ref) brings such an object into a standard
form [Portugal1998, Manssur2002](@cite). It takes the symmetries of the tensor and those of the
names of its indices, and finds the smallest element of the double coset:

```@example aut
tensor = bsgs(4, [[2, 1, 3, 4], [3, 4, 1, 2]]; signs=[-1, 1])
names = PairSymmetry([(1, 2), (3, 4)])
double_coset_canonicalize(tensor, names, [3, 1, 2, 4])
```

The result is the standard form and the sign. A sign of 0 means that the expression is zero.
[Simplifying products of tensors](../examples/butler_portugal_tensors.md) explains this step by
step.

```@docs
PairFlip
PairSymmetry
double_coset_canonicalize
```

## `PermutationGroups.jl`

If you load `PermutationGroups.jl`, `PermGroup(G)` converts a group and `Perm(c)` converts the
numbering found by [`canonicalize`](@ref). You can also pass its permutations to
[`relabel`](@ref).

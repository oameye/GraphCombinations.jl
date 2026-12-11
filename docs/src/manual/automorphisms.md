```@meta
CurrentModule = GraphCombinations
```

# Automorphism groups

The order of the automorphism group answers how many symmetries a graph has. Some questions need the symmetries themselves: which vertices are equivalent, or how to average a quantity over the group. [`automorphism_group`](@ref) returns the group in a form that answers both, as orbits and as a set of generators.

```@docs
automorphism_group
AutomorphismGroup
orbits
generators
```

The Petersen graph is the standard test: every vertex is equivalent to every other, and its 120 symmetries follow from a handful of generators.

```@example aut
using GraphCombinations

outer = [i => mod1(i + 1, 5) for i in 1:5]
spokes = [i => i + 5 for i in 1:5]
inner = [(5 + i) => (5 + mod1(i + 2, 5)) for i in 1:5]
petersen = ColoredGraph(10, vcat(outer, spokes, inner))
G = automorphism_group(petersen)
group_order(G), orbits(G), length(generators(G))
```

Every generator is a symmetry, so relabeling the graph by it changes nothing:

```@example aut
all(p -> relabel(petersen, p) == petersen, generators(G))
```

Colors split orbits. In a path of three vertices whose ends share a color, the two ends form one orbit and the middle vertex another:

```@example aut
orbits(automorphism_group(ColoredGraph([1, 2, 1], [1 => 2, 2 => 3])))
```

The group order is exact however large it is. The empty graph on 25 vertices has ``25!`` symmetries, more than an `Int` holds:

```@example aut
group_order(automorphism_group(ColoredGraph(25, Pair{Int,Int}[]))) == factorial(big(25))
```

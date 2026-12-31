```@meta
CurrentModule = GraphCombinations
CollapsedDocStrings = true
```

# Subgraph matching

Here we look for a small graph, the pattern, inside a larger one, the host.

## Finding a pattern

Our host is a ring of six vertices with one extra edge across it, from 2 to 5. This edge splits the
ring into two squares, so we look for squares:

```@example submatch
using GraphCombinations

ring = [1 => 2, 2 => 3, 3 => 4, 4 => 5, 5 => 6, 6 => 1]
host = ColoredGraph(6, [ring; 2 => 5])
square = ColoredGraph(4, [1 => 2, 2 => 3, 3 => 4, 4 => 1])

count_embeddings(square, host)
```

[`find_embedding`](@ref) gives you one of them, as the list of host vertices that the vertices of
the pattern are placed on:

```@example submatch
found, vertices = find_embedding(square, host)
```

If you only want to know whether there is one, use [`has_embedding`](@ref). To go through all of
them, use [`foreach_embedding`](@ref). It uses the same list each time, so make a copy if you want
to keep it:

```@example submatch
squares = Vector{Int}[]
foreach_embedding(vertices -> push!(squares, copy(vertices)), square, host)
squares
```

These functions also accept graphs from `Graphs.jl`.

```@docs
has_embedding
find_embedding
count_embeddings
foreach_embedding
```

## Induced and non-induced matching

Does the host contain a ring of six vertices? It has all the edges of the ring, but there is also
the edge across it. By default the match has to be induced, which means that
such extra edges are not allowed:

```@example submatch
hexagon = ColoredGraph(6, ring)
count_embeddings(hexagon, host)
```

With `induced=false`, the host may have more edges than the pattern (a monomorphism):

```@example submatch
count_embeddings(hexagon, host; induced=false)
```

## Labeled and unlabeled counting

You can place a square on another square in eight ways, by rotating and reflecting it. By default
these count as one copy. With `labeled=true` they are counted separately, so we get 16 instead of
2:

```@example submatch
count_embeddings(square, host; labeled=true)
```

Skipping the equivalent placements is called symmetry breaking [Grochow2007](@cite). It also makes the
search faster.

## Custom predicates

Normally, a vertex of the pattern is only placed on a host vertex with the same color. You can
replace this by a rule of your own. As an example, we give vertex 1 of the host the color 2, and
look for squares that contain it:

```@example submatch
colored_host = ColoredGraph([2, 1, 1, 1, 1, 1], [ring; 2 => 5])
corner_has_color_2(u, h) = u != 1 || vertex_color(colored_host, h) == 2

count_embeddings(square, colored_host; vertex_relation=corner_has_color_2, labeled=true)
```

Vertex 1 of the square has to sit on the colored vertex, and the other vertices can be anywhere.
There are two placements, one for each direction around the square. If you use your own rule for
counting, pass `labeled=true`, because the symmetries of the pattern may not respect the rule.

`edge_relation` does the same for edges. With `mandatory` and `forbidden` you say where single
vertices must or must not go, and `max_matches` and `timeout` stop the search early.

```@docs
DefaultVertexRelation
DefaultEdgeRelation
```

## Reusable patterns

If you look for the same pattern in many graphs, prepare it first. The workspace keeps the memory of
the search, so that it can be used again:

```@example submatch
pattern = EmbeddingPattern(square)
workspace = EmbeddingWorkspace()
count(g -> has_embedding!(workspace, pattern, g), generate_graphs(SimpleGraphs(6)))
```

So 49 of the 112 connected graphs with six vertices contain a square without extra edges. Use one
workspace per task if you run this in parallel.

```@docs
EmbeddingPattern
EmbeddingWorkspace
has_embedding!
find_embedding!
count_embeddings!
foreach_embedding!
```

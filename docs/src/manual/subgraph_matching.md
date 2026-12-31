```@meta
CurrentModule = GraphCombinations
CollapsedDocStrings = true
```

# Subgraph matching

Isomorphism compares two graphs of the same size; subgraph matching searches for copies of a
smaller pattern graph inside a larger host graph. Both induced subgraph isomorphism and
edge-monomorphic substructure matching are supported on colored multigraphs, directed graphs,
and [`Graphs.AbstractGraph`](@extref) inputs.

```@contents
Pages = ["subgraph_matching.md"]
Depth = 2:3
```

We follow one running host graph through the page: a 6-ring with an internal chord `(2, 5)`,
two vertex colors (color `2` at vertex `1` and color `1` elsewhere), and two edge colors
(alternating double bonds of color `2` on `(1, 2)`, `(3, 4)`, `(5, 6)`, and single bonds of
color `1` elsewhere):

```@example submatch
using GraphCombinations

host = ColoredGraph(
    [2, 1, 1, 1, 1, 1],
    [
        (1, 2, 2),
        (2, 3, 1),
        (3, 4, 2),
        (4, 5, 1),
        (5, 6, 2),
        (6, 1, 1),
        (2, 5, 1),
    ],
)
skeleton = ColoredGraph(6, [(e.src, e.dst) for e in edge_entries(host)])
c4 = ColoredGraph(4, [1 => 2, 2 => 3, 3 => 4, 4 => 1])
```

## Decision, witnesses, counting, and streaming

Pick the verb matching the output you need: [`has_embedding`](@ref) for existence,
[`find_embedding`](@ref) for one witness mapping, [`count_embeddings`](@ref) for exact
counts without building match vectors, and [`foreach_embedding`](@ref) for streaming every
match into a callback.

On the monochrome `skeleton`, `c4` embeds into both 4-cycles separated by the chord `(2, 5)`:

```@example submatch
ok, phi = find_embedding(c4, skeleton)
matches = Vector{Int}[]
foreach_embedding(m -> push!(matches, copy(m)), c4, skeleton)

has_embedding(c4, skeleton), ok, phi, count_embeddings(c4, skeleton), matches
```

```@docs
has_embedding
find_embedding
count_embeddings
foreach_embedding
```

## Reusable patterns and zero-allocation hot loops

When matching the same pattern against many host graphs (for example, filtering a stream
of generated graphs for forbidden induced subgraphs), precompile the pattern once with
[`EmbeddingPattern`](@ref) and pass a task-owned [`EmbeddingWorkspace`](@ref) to
[`has_embedding!`](@ref), [`find_embedding!`](@ref), [`count_embeddings!`](@ref), or
[`foreach_embedding!`](@ref). On simple single-edge-color hosts up to 128 vertices,
repeated calls after warmup allocate zero bytes for `has_embedding!`, `find_embedding!`,
and `foreach_embedding!` (and only the returned `BigInt` for `count_embeddings!`):

```@example submatch
pat = EmbeddingPattern(c4; induced=true)
ews = EmbeddingWorkspace()
has_embedding!(ews, pat, skeleton), count_embeddings!(ews, pat, skeleton)
```

```@docs
EmbeddingPattern
EmbeddingWorkspace
has_embedding!
find_embedding!
count_embeddings!
foreach_embedding!
```

## Induced vs. edge-monomorphic matching

Induced matching (`induced=true`, default) forbids extra host edges between matched vertices;
edge-monomorphic matching (`induced=false`, matching VF2 substructure queries) permits extra
chords. Because of the chord `(2, 5)`, a 6-cycle embeds in `skeleton` monomorphically but
not as an induced subgraph:

```@example submatch
c6 = ColoredGraph(6, [1 => 2, 2 => 3, 3 => 4, 4 => 5, 5 => 6, 6 => 1])
(
    induced=count_embeddings(c6, skeleton; induced=true),
    monomorphic=count_embeddings(c6, skeleton; induced=false),
)
```

## Unlabeled symmetry breaking vs. labeled embeddings

With `labeled=false` (default), Grochow–Kellis BSGS symmetry breaking [Grochow2007](@cite)
from [`automorphism_group`](@ref) visits each unlabeled copy once, giving an exact
``|\mathrm{Aut}(\text{pattern})|`` speedup on counting and unsatisfiable decision queries
(see [From small clusters to an infinite lattice](../examples/nlce_frustrated_lattice.md)). Setting
`labeled=true` enumerates all injective mappings:

```@example submatch
unlabeled = count_embeddings(c4, skeleton; labeled=false)
labeled = count_embeddings(c4, skeleton; labeled=true)
aut_order = Int(group_order(automorphism_group(c4)))
unlabeled, labeled, labeled == aut_order * unlabeled
```

## Custom predicates, pins, and search limits

When exact color equality is too rigid (for instance, non-transitive SMARTS-style wildcards
like "color `1` or color `2`" or bond-order predicates), pass custom `vertex_relation(u, h)`
and `edge_relation(u, v, hu, hv)` callbacks alongside optional `mandatory`, `forbidden`,
`max_matches`, and `timeout` constraints.

Here we match `c6` monomorphically into `host` so that vertex `1` accepts color `1` or `2`,
vertices `2:6` require color `1`, alternating edges `(1, 2)`, `(3, 4)`, `(5, 6)` require
bond color `2`, and vertex `1` is pinned to host vertex `1`:

```@example submatch
vcols = vertex_colors(host)
bond_orders = zeros(Int, num_vertices(host), num_vertices(host))
for e in edge_entries(host)
    bond_orders[e.src, e.dst] = e.color
    bond_orders[e.dst, e.src] = e.color
end

want_double(u, v) =
    (u == 1 && v == 2) || (u == 2 && v == 1) ||
    (u == 3 && v == 4) || (u == 4 && v == 3) ||
    (u == 5 && v == 6) || (u == 6 && v == 5)

vrel(u, h) = u == 1 ? (vcols[h] == 1 || vcols[h] == 2) : (vcols[h] == 1)
erel(u, v, hu, hv) = bond_orders[hu, hv] == (want_double(u, v) ? 2 : 1)

(
    all_hits=count_embeddings(
        c6, host; induced=false, labeled=true, vertex_relation=vrel, edge_relation=erel
    ),
    pinned=find_embedding(
        c6,
        host;
        induced=false,
        vertex_relation=vrel,
        edge_relation=erel,
        mandatory=[1 => 1],
        forbidden=[2 => 6],
    ),
    capped=count_embeddings(
        c6,
        host;
        induced=false,
        labeled=true,
        vertex_relation=vrel,
        edge_relation=erel,
        max_matches=2,
        timeout=5.0,
    ),
)
```

```@docs
DefaultVertexRelation
DefaultEdgeRelation
```

## Working with `Graphs.jl` inputs

All four verbs accept [`Graphs.AbstractGraph`](@extref) pairs (with optional vertex color
vectors) when `Graphs.jl` is loaded, and [`GraphCombinationsAlg`](@ref) plugs directly into
all nine `Graphs.Experimental` isomorphism and subgraph-isomorphism functions; see
[Graphs and builders](@ref):

```@example submatch
using Graphs

count_embeddings(cycle_graph(3), complete_graph(5)),
has_embedding(path_graph(4), wheel_graph(6); induced=false),
Graphs.Experimental.has_subgraphisomorph(
    wheel_graph(6), path_graph(4), GraphCombinationsAlg()
)
```

```@meta
CurrentModule = GraphCombinations
```

# Subgraph matching

Graph isomorphism compares two graphs of the same size; subgraph matching searches for copies
of a smaller pattern graph inside a larger host graph. Both induced subgraph isomorphism and
edge-monomorphic substructure matching are supported on colored multigraphs, directed graphs,
and `Graphs.AbstractGraph` inputs.

To follow all four matching modes on one example, consider a fused 6-ring host graph with
two vertex colors (color `1` for carbon-like sites, color `2` for a heteroatom at vertex `1`)
and a double-bond edge color `2` on `(1, 2)`, `(3, 4)`, and `(5, 6)`, plus an internal chord
`(2, 5)`:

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
c4 = ColoredGraph(4, [1 => 2, 2 => 3, 3 => 4, 4 => 1])
```

## Decision, witnesses, counting, and streaming

Choose the verb that matches what you need from the search:

- [`has_embedding`](@ref) stops at the first match and returns a `Bool`.
- [`find_embedding`](@ref) stops at the first match and returns `(found, mapping)` as a
  concrete `Tuple{Bool,Vector{Int}}` (`(false, Int[])` when no match exists).
- [`count_embeddings`](@ref) counts matches without constructing per-match vectors, using a
  popcount fast path on small hosts.
- [`foreach_embedding`](@ref) streams each match into a callback using a single reused buffer
  (copy `mapping` if you store it).

```@docs
has_embedding
find_embedding
count_embeddings
foreach_embedding
```

On the monochrome skeleton of `host` (ignoring atom and bond colors), `c4` embeds into both
4-cycles formed by the chord `(2, 5)`:

```@example submatch
skeleton = ColoredGraph(6, [1 => 2, 2 => 3, 3 => 4, 4 => 5, 5 => 6, 6 => 1, 2 => 5])
ok, phi = find_embedding(c4, skeleton)
matches = Vector{Int}[]
foreach_embedding(m -> push!(matches, copy(m)), c4, skeleton)
has_embedding(c4, skeleton), ok, phi, count_embeddings(c4, skeleton), matches
```

## Induced vs. edge-monomorphic matching

By default (`induced=true`), matched host vertices must carry no extra edges beyond those in
the pattern. Setting `induced=false` switches to edge-monomorphic matching (the convention
used by VF2 substructure search in cheminformatics), where extra chords between matched host
vertices are permitted.

A 6-cycle does not occur as an induced subgraph of `skeleton` because of the chord `(2, 5)`,
but it does occur as a monomorphic subgraph:

```@example submatch
c6 = ColoredGraph(6, [1 => 2, 2 => 3, 3 => 4, 4 => 5, 5 => 6, 6 => 1])
(
    induced=count_embeddings(c6, skeleton; induced=true),
    monomorphic=count_embeddings(c6, skeleton; induced=false),
)
```

## Unlabeled symmetry breaking vs. labeled embeddings

With `labeled=false` (the default), [`count_embeddings`](@ref) and
[`foreach_embedding`](@ref) count or visit each distinct unlabeled copy of `pattern` once.
Internally, the engine extracts [`automorphism_group`](@ref)`(pattern)` and adds
Grochow-Kellis BSGS symmetry-breaking constraints [Grochow2007](@cite), giving an exact
``|\mathrm{Aut}(\text{pattern})|`` reduction on both counting and unsatisfiable decision
queries. Setting `labeled=true` disables symmetry breaking and enumerates every injective
mapping ``\phi: V(\text{pattern}) \to V(\text{host})``:

```@example submatch
unlabeled = count_embeddings(c4, skeleton; labeled=false)
labeled = count_embeddings(c4, skeleton; labeled=true)
aut_order = Int(group_order(automorphism_group(c4)))
unlabeled, labeled, labeled == aut_order * unlabeled
```

## Custom predicates, pins, and search limits

Vertex and edge colors encode exact equivalence classes. Queries that need non-transitive
matching rules (such as SMARTS-style wildcards "carbon or nitrogen", degree bounds, or
custom bond-order predicates) pass `vertex_relation(u, h)` and `edge_relation(u, v, hu, hv)`
instead of relying on the default color matchers:

```@docs
DefaultVertexRelation
DefaultEdgeRelation
```

Because custom predicates, `mandatory` vertex pins, and `forbidden` exclusions need not be
invariant under ``\mathrm{Aut}(\text{pattern})``, symmetry breaking would silently drop valid
matches. Consequently:

- [`count_embeddings`](@ref) and [`foreach_embedding`](@ref) require `labeled=true` whenever
  a custom `vertex_relation`, `edge_relation`, `mandatory`, or `forbidden` constraint is set.
- [`has_embedding`](@ref) and [`find_embedding`](@ref) accept custom constraints directly and
  turn off symmetry breaking automatically.

Here we search `host` for an edge-monomorphic 6-ring where pattern vertex `1` matches either
color `1` or color `2`, pattern vertices `2:6` match color `1`, pattern edges `(1, 2)`,
`(3, 4)`, and `(5, 6)` require host bond color `2`, and vertex `1` is pinned to host vertex
`1`:

```@example submatch
vcols = vertex_colors(host)
bond_orders = zeros(Int, 6, 6)
for (u, v, ord) in [
    (1, 2, 2), (2, 3, 1), (3, 4, 2), (4, 5, 1), (5, 6, 2), (6, 1, 1), (2, 5, 1)
]
    bond_orders[u, v] = ord
    bond_orders[v, u] = ord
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

## `Graphs.jl` inputs and solver paths

All four verbs accept `Graphs.AbstractGraph` pairs (with optional vertex color vectors) when
`Graphs.jl` is loaded; see [Graphs and builders](@ref). Internally, hosts with at most 128
vertices use packed `UInt64` or `UInt128` bitset candidate masks (precomputing custom
`vertex_relation`, `mandatory`, and `forbidden` filters into the domain masks before search),
and larger hosts fall back to a CSR adjacency engine with RI-style greatest-connectivity
matching order.

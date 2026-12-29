```@meta
CurrentModule = GraphCombinations
```

# Getting started

We follow one small colored graph through the four main tasks in `GraphCombinations.jl`:
canonical labeling, automorphism groups, subgraph matching, and isomorphism-free generation.

## A colored graph and its relabelings

Consider a five-vertex "house" graph whose roof vertex has color `2` and whose four base
vertices have color `1`. Permuting the vertex labels changes the adjacency list, yet the
underlying colored graph is unchanged. [`canonical_form`](@ref) maps every relabeling to the
exact same canonical representative:

```@example start
using GraphCombinations, Graphs, CairoMakie, GraphMakie

g = ColoredGraph([2, 1, 1, 1, 1], [1 => 2, 1 => 3, 2 => 3, 2 => 4, 3 => 5, 4 => 5])
h = relabel(g, [3, 5, 1, 4, 2])
c = canonical_form(g)

c == canonical_form(h)
```

Plotting the original graph, the scrambled copy, and their shared canonical form makes the
vertex relabeling immediately visible:

```@example start
palette = ["#4063D8", "#CB3C33"]

function draw_colored!(ax, graph, title; layout_pts, lims)
    sg = SimpleGraph(graph)
    cols = [palette[c] for c in vertex_colors(graph)]
    graphplot!(
        ax,
        sg;
        layout=_ -> layout_pts,
        node_color=cols,
        node_size=34,
        edge_width=2.5,
        edge_color="#555555",
        nlabels=string.(1:num_vertices(graph)),
        nlabels_align=(:center, :center),
        nlabels_color=:white,
        nlabels_fontsize=15,
    )
    limits!(ax, lims...)
    hidedecorations!(ax)
    hidespines!(ax)
    ax.title = title
end

pts_g = Point2f[(0.0, 1.8), (-0.9, 0.9), (0.9, 0.9), (-0.9, 0.0), (0.9, 0.0)]
perm_gh = [3, 5, 1, 4, 2]
pts_h = [pts_g[perm_gh[v]] for v in 1:5]
perm_gc = canonical_permutation(canonicalize(g))
pts_c = [pts_g[perm_gc[v]] for v in 1:5]
house_lims = (-1.35, 1.35, -0.4, 2.25)

fig = Figure(; size=(780, 270))
draw_colored!(
    Axis(fig[1, 1]; aspect=DataAspect()),
    g,
    "Original g";
    layout_pts=pts_g,
    lims=house_lims,
)
draw_colored!(
    Axis(fig[1, 2]; aspect=DataAspect()),
    h,
    "Relabeled h";
    layout_pts=pts_h,
    lims=house_lims,
)
draw_colored!(
    Axis(fig[1, 3]; aspect=DataAspect()),
    c,
    "Canonical form";
    layout_pts=pts_c,
    lims=house_lims,
)
fig
```

Every vertex stays in the same geometric position across the three panels; only its integer
label changes, and both `g` and `h` land on the same canonical labeling on the right.

## Symmetries and orbits

[`automorphism_group`](@ref) returns the color-preserving symmetries of `g`. Reflecting the
house left to right fixes the roof vertex `1`, swaps vertices `2` and `3`, and swaps vertices
`4` and `5`:

```@example start
G = automorphism_group(g)
group_order(G), vertex_orbits(G), edge_orbits(g, G)
```

## Finding subgraphs

To test whether a smaller pattern embeds inside `g`, count its occurrences, or extract an
explicit vertex mapping, use [`has_embedding`](@ref), [`count_embeddings`](@ref), and
[`find_embedding`](@ref):

```@example start
tri = ColoredGraph([2, 1, 1], [1 => 2, 2 => 3, 3 => 1])
square = ColoredGraph(4, [1 => 2, 2 => 3, 3 => 4, 4 => 1])

(
    triangle_in_g=find_embedding(tri, g),
    squares_in_g=count_embeddings(square, g),
)
```

## Isomorphism-free generation

Instead of generating all labeled graphs and filtering duplicates afterward,
[`generate_graphs`](@ref) enumerates each isomorphism class once directly in canonical form.
For example, there are six connected simple graphs on four vertices:

```@example start
connected4 = sort(
    generate_graphs(SimpleGraphs(4));
    by=graph -> (num_edges(graph), group_order(canonicalize(graph))),
)
length(connected4)
```

```@example start
fig_gen = Figure(; size=(760, 440))
sq_pts = Point2f[(-1, 1), (1, 1), (1, -1), (-1, -1)]
sq_lims = (-1.45, 1.45, -1.45, 1.45)
for (idx, graph) in enumerate(connected4)
    row, col = divrem(idx - 1, 3) .+ 1
    ax = Axis(fig_gen[row, col]; aspect=DataAspect())
    draw_colored!(
        ax,
        graph,
        "|E|=$(num_edges(graph)), |Aut|=$(group_order(canonicalize(graph)))";
        layout_pts=sq_pts,
        lims=sq_lims,
    )
end
fig_gen
```

## Where to go next

- [Graphs and builders](@ref): colored multigraphs, digraphs, reusable builders, and `Graphs.jl` interoperability.
- [Canonical forms and isomorphism](@ref): canonical labeling, 128-bit hashing, isomorphism tests, incremental edits, and caching.
- [Automorphism groups](@ref): orbits, sparse generators, certified BSGS, and signed double-coset canonicalization.
- [Subgraph matching](@ref): induced and monomorphic embeddings, symmetry breaking, custom predicates, and pins.
- [Generating graphs](@ref) and [Weights and transports](@ref): isomorphism-free generation, structural constraints, and custom weights.
- [Workspaces and performance](@ref): zero-allocation workspace loops and solver overview.

```@docs
GraphCombinations
```

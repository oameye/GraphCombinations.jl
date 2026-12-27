```@meta
EditURL = "../../../examples/breaking_1wl_srg.jl"
```

# Breaking the 1-WL Barrier on Strongly Regular Graphs

The 1-dimensional Weisfeiler-Leman (1-WL) color refinement algorithm is the core message-passing
step of standard graph neural networks, yet it fails completely on every pair of non-isomorphic
regular graphs with the same vertex count and degree. Strongly regular graphs
$\mathrm{SRG}(n, k, \lambda, \mu)$ are even harder: every pair of adjacent vertices shares
$\lambda$ common neighbors and every pair of non-adjacent vertices shares $\mu$ common
neighbors, defeating local neighborhood invariants as well.

This example implements 1-WL color refinement in 15 lines of Julia and contrasts it against
exact individualization-refinement canonicalization in `GraphCombinations.jl` on three classic
1-WL-blind families: $\mathrm{Rook}(4)$ vs. $\mathrm{Shrikhande}$ ($n = 16$), cyclic vs. broken
Latin squares $L_{12}$ ($n = 144$), and non-isomorphic Steiner Triple Systems $\mathrm{STS}(15)$
($n = 35$).

````@example breaking_1wl_srg
using GraphCombinations, Graphs, GraphMakie, CairoMakie
import GraphMakie.NetworkLayout as NL
````

## 15-Line Pure-Julia 1-WL Color Refinement

At each iteration, every vertex replaces its color with the rank of the pair
`(current_color, sorted_multiset_of_neighbor_colors)`. Refinement stops as soon as the
number of distinct color classes stabilizes.

````@example breaking_1wl_srg
function wl1_histogram(g::ColoredGraph)
    n = num_vertices(g)
    adj = [Int[] for _ in 1:n]
    for e in edge_entries(g)
        push!(adj[e.src], e.dst)
        e.src != e.dst && push!(adj[e.dst], e.src)
    end
    colors = copy(vertex_colors(g))
    while true
        sigs = [(colors[v], sort!([colors[u] for u in adj[v]])) for v in 1:n]
        uniq = sort!(unique(sigs))
        lookup = Dict(s => i for (i, s) in enumerate(uniq))
        next_colors = [lookup[s] for s in sigs]
        length(uniq) == length(unique(colors)) &&
            return sort!([count(==(c), colors) for c in unique(colors)])
        colors = next_colors
    end
end
````

## $\mathrm{Rook}(4)$ vs. $\mathrm{Shrikhande}$: Same $\mathrm{SRG}(16, 6, 2, 2)$

Both the $4 \times 4$ rook's graph $K_4 \square K_4$ and the Shrikhande graph (Cayley graph
of $\mathbb{Z}_4 \times \mathbb{Z}_4$ with generators $\{\pm(1,0), \pm(0,1), \pm(1,1)\}$)
are $\mathrm{SRG}(16, 6, 2, 2)$. 1-WL stops immediately with a single color class of size 16
on both graphs, whereas `is_isomorphic` and `automorphism_group` separate them immediately
($|\mathrm{Aut}(\mathrm{Rook}(4))| = 1152$ vs. $|\mathrm{Aut}(\mathrm{Shrikhande})| = 192$).

````@example breaking_1wl_srg
function rook_graph(side::Int)
    v(r, c) = (r - 1) * side + c
    edges = Pair{Int,Int}[]
    for r in 1:side, c in 1:side
        for c2 in (c + 1):side
            push!(edges, v(r, c) => v(r, c2))
        end
        for r2 in (r + 1):side
            push!(edges, v(r, c) => v(r2, c))
        end
    end
    return ColoredGraph(side * side, edges)
end

function shrikhande_graph()
    v(x, y) = mod(x, 4) * 4 + mod(y, 4) + 1
    edges = Set{Tuple{Int,Int}}()
    for x in 0:3, y in 0:3, (dx, dy) in ((1, 0), (0, 1), (1, 1))
        a, b = v(x, y), v(x + dx, y + dy)
        push!(edges, a < b ? (a, b) : (b, a))
    end
    return ColoredGraph(16, [a => b for (a, b) in sort!(collect(edges))])
end

rook4 = rook_graph(4)
shrikhande = shrikhande_graph()

@assert wl1_histogram(rook4) == [16] == wl1_histogram(shrikhande)
@assert !is_isomorphic(rook4, shrikhande)
@assert canonical_form(rook4) != canonical_form(shrikhande)
@assert group_order(automorphism_group(rook4)) == 1152
@assert group_order(automorphism_group(shrikhande)) == 192
````

Geometrically, the difference appears in the induced subgraph on the open neighborhood
$N(v)$ of any vertex $v$: in $\mathrm{Rook}(4)$, the 6 neighbors split into two disjoint
triangles $2 K_3$ (3 row neighbors and 3 column neighbors), while in $\mathrm{Shrikhande}$
the 6 neighbors form a single 6-cycle $C_6$.

````@example breaking_1wl_srg
function induced_neighborhood(g::ColoredGraph, v::Int)
    nbs = Int[]
    for e in edge_entries(g)
        e.src == v && push!(nbs, e.dst)
        e.dst == v && push!(nbs, e.src)
    end
    sort!(unique!(nbs))
    idx = Dict(u => i for (i, u) in enumerate(nbs))
    sg = SimpleGraph(length(nbs))
    for e in edge_entries(g)
        if haskey(idx, e.src) && haskey(idx, e.dst)
            add_edge!(sg, idx[e.src], idx[e.dst])
        end
    end
    return sg
end

nb_rook = induced_neighborhood(rook4, 1)
nb_shrik = induced_neighborhood(shrikhande, 1)

# Lay out Rook(4)'s two disjoint triangles side by side and Shrikhande's 6-cycle as a
# clean regular hexagon (walking neighbors in cycle order so no edges cross).
rook_comps = Graphs.connected_components(nb_rook)
rook_pos = Vector{Point2f}(undef, 6)
for (ci, comp) in enumerate(rook_comps)
    cx = ci == 1 ? -1.15f0 : 1.15f0
    for (k, v) in enumerate(comp)
        theta = pi / 2 + 2pi * (k - 1) / 3
        rook_pos[v] = Point2f(cx + 0.72f0 * cos(theta), 0.72f0 * sin(theta))
    end
end

cycle_order = Int[1]
while length(cycle_order) < 6
    cur = cycle_order[end]
    nxt = first(filter(u -> !(u in cycle_order), Graphs.neighbors(nb_shrik, cur)))
    push!(cycle_order, nxt)
end
shrik_pos = Vector{Point2f}(undef, 6)
for (k, v) in enumerate(cycle_order)
    theta = pi / 2 + 2pi * (k - 1) / 6
    shrik_pos[v] = Point2f(1.05f0 * cos(theta), 1.05f0 * sin(theta))
end

fig = Figure(; size=(740, 360))
Label(
    fig[0, 1:2],
    "Local Open Neighborhoods N(v) Separate Two 1-WL-Indistinguishable SRG(16, 6, 2, 2) Graphs";
    fontsize=13,
    font=:bold,
)
ax1 = Axis(fig[1, 1]; title="Rook(4): N(v) ≅ 2K₃ (|Aut| = 1152)", titlesize=12)
graphplot!(
    ax1,
    nb_rook;
    layout=Returns(rook_pos),
    node_size=18,
    node_color=RGBf(0.0, 0.45, 0.70),
    edge_color=RGBf(0.22, 0.24, 0.28),
    edge_width=2.2,
)
hidedecorations!(ax1)
hidespines!(ax1)
ax1.aspect = DataAspect()
xlims!(ax1, -2.2, 2.2)
ylims!(ax1, -1.2, 1.2)

ax2 = Axis(fig[1, 2]; title="Shrikhande: N(v) ≅ C₆ (|Aut| = 192)", titlesize=12)
graphplot!(
    ax2,
    nb_shrik;
    layout=Returns(shrik_pos),
    node_size=18,
    node_color=RGBf(0.84, 0.37, 0.0),
    edge_color=RGBf(0.22, 0.24, 0.28),
    edge_width=2.2,
)
hidedecorations!(ax2)
hidespines!(ax2)
ax2.aspect = DataAspect()
xlims!(ax2, -1.5, 1.5)
ylims!(ax2, -1.5, 1.5)
colgap!(fig.layout, 18)
fig
````

## Cyclic vs. Broken Latin Square $L_{12}$ ($n = 144$)

Every $s \times s$ Latin square defines an $\mathrm{SRG}(s^2, 3(s-1), s, 6)$ whose vertices
are the $s^2$ cells, adjacent when they share a row, a column, or a symbol. Taking the
cyclic addition table of $\mathbb{Z}_{12}$ ($L_{12}^{\mathrm{cyc}}$) and swapping a single
$2 \times 2$ intercalate subsquare at rows $\{0, 6\}$, columns $\{0, 6\}$ produces a valid
non-isomorphic Latin square $L_{12}^{\mathrm{brk}}$ with identical $\mathrm{SRG}(144, 33, 10, 6)$
parameters. Both look identical to 1-WL (one color class of size 144), while
`GraphCombinations.jl` separates them cleanly and computes exact automorphism group orders.

````@example breaking_1wl_srg
function latin_square_graph(L::Matrix{Int})
    s = size(L, 1)
    v(r, c) = (r - 1) * s + c
    edges = Pair{Int,Int}[]
    for r1 in 1:s, c1 in 1:s
        u = v(r1, c1)
        for r2 in r1:s, c2 in 1:s
            w = v(r2, c2)
            w <= u && continue
            if r1 == r2 || c1 == c2 || L[r1, c1] == L[r2, c2]
                push!(edges, u => w)
            end
        end
    end
    return ColoredGraph(s * s, edges)
end

L12_cyc = [mod(r + c - 2, 12) for r in 1:12, c in 1:12]
L12_brk = copy(L12_cyc)
````

Swap the 2x2 intercalate at rows (1, 7) and columns (1, 7): entries are {0, 6}.

````@example breaking_1wl_srg
L12_brk[1, 1], L12_brk[1, 7] = L12_brk[1, 7], L12_brk[1, 1]
L12_brk[7, 1], L12_brk[7, 7] = L12_brk[7, 7], L12_brk[7, 1]

g_l12_cyc = latin_square_graph(L12_cyc)
g_l12_brk = latin_square_graph(L12_brk)

@assert wl1_histogram(g_l12_cyc) == [144] == wl1_histogram(g_l12_brk)
@assert !is_isomorphic(g_l12_cyc, g_l12_brk)
aut_l12_cyc = group_order(automorphism_group(g_l12_cyc))
aut_l12_brk = group_order(automorphism_group(g_l12_brk))
@assert aut_l12_cyc > aut_l12_brk
````

## Steiner Triple Systems $\mathrm{STS}(15)$ ($n = 35$)

Every Steiner Triple System $\mathrm{STS}(15)$ has 35 triples on 15 points, and its
block-intersection graph (two triples adjacent iff they share a point) is an
$\mathrm{SRG}(35, 18, 9, 9)$. The projective geometry $\mathrm{PG}(3, 2)$ gives the
unique maximally symmetric $\mathrm{STS}(15)$: by the Klein correspondence between the 35
lines of $\mathrm{PG}(3, 2)$ and the 35 partitions of an 8-element set into two 4-subsets,
its block-intersection graph has automorphism group $S_8$ of order $8! = 40320$ (twice
$|\mathrm{GL}(4, 2)| = 20160$, incorporating point-hyperplane duality). Switching a single
4-triple Pasch configuration $\{a, b, c\}, \{a, d, e\}, \{f, b, d\}, \{f, c, e\}$ to
$\{a, b, d\}, \{a, c, e\}, \{f, b, c\}, \{f, d, e\}$ yields a non-isomorphic $\mathrm{STS}(15)$
with $|\mathrm{Aut}| = 192$ that 1-WL cannot distinguish from $\mathrm{PG}(3, 2)$.

````@example breaking_1wl_srg
function sts15_pg32()
    triples = NTuple{3,Int}[]
    for a in 1:15, b in (a + 1):15
        c = a ⊻ b
        c > b && push!(triples, (a, b, c))
    end
    return triples
end

function block_intersection_graph(triples::Vector{NTuple{3,Int}})
    m = length(triples)
    edges = Pair{Int,Int}[]
    for i in 1:m, j in (i + 1):m
        a, b, c = triples[i]
        d, e, f = triples[j]
        if a == d ||
            a == e ||
            a == f ||
            b == d ||
            b == e ||
            b == f ||
            c == d ||
            c == e ||
            c == f
            push!(edges, i => j)
        end
    end
    return ColoredGraph(m, edges)
end

triples_pg = sts15_pg32()
````

Pasch configuration inside PG(3, 2) on points {1, 2, 3, 4, 5, 6, 7}:
triples (1,2,3), (1,4,5), (6,2,4)->(2,4,6), (6,3,5)->(3,5,6)

````@example breaking_1wl_srg
old_pasch = Set([(1, 2, 3), (1, 4, 5), (2, 4, 6), (3, 5, 6)])
new_pasch = [(1, 2, 4), (1, 3, 5), (2, 3, 6), (4, 5, 6)]
triples_switched = vcat(filter(t -> !(t in old_pasch), triples_pg), new_pasch)

g_sts_pg = block_intersection_graph(triples_pg)
g_sts_sw = block_intersection_graph(triples_switched)

@assert wl1_histogram(g_sts_pg) == [35] == wl1_histogram(g_sts_sw)
@assert !is_isomorphic(g_sts_pg, g_sts_sw)
aut_sts_pg = group_order(automorphism_group(g_sts_pg))
aut_sts_sw = group_order(automorphism_group(g_sts_sw))
@assert aut_sts_pg == 40320
@assert aut_sts_sw == 192

[
    (;
        family="SRG(16, 6, 2, 2)",
        pair="Rook(4) vs Shrikhande",
        wl1_distinguishes=false,
        gc_isomorphic=is_isomorphic(rook4, shrikhande),
        aut_orders=(
            group_order(automorphism_group(rook4)),
            group_order(automorphism_group(shrikhande)),
        ),
    ),
    (;
        family="SRG(144, 33, 10, 6)",
        pair="L12 cyclic vs broken",
        wl1_distinguishes=false,
        gc_isomorphic=is_isomorphic(g_l12_cyc, g_l12_brk),
        aut_orders=(aut_l12_cyc, aut_l12_brk),
    ),
    (;
        family="SRG(35, 18, 9, 9)",
        pair="STS(15) PG(3,2) vs Pasch-switched",
        wl1_distinguishes=false,
        gc_isomorphic=is_isomorphic(g_sts_pg, g_sts_sw),
        aut_orders=(aut_sts_pg, aut_sts_sw),
    ),
]
````

---

*This page was generated using [Literate.jl](https://github.com/fredrikekre/Literate.jl).*


```@meta
EditURL = "../../../examples/breaking_1wl_srg.jl"
```

# Breaking the 1-WL Barrier on Strongly Regular Graphs

The 1-dimensional Weisfeiler-Leman (1-WL) color refinement algorithm drives standard
message-passing graph neural networks, yet it fails on every pair of regular graphs with
the same vertex count and degree. Strongly regular graphs
$\mathrm{SRG}(n, k, \lambda, \mu)$ are even harder because every adjacent pair shares
$\lambda$ common neighbors and every non-adjacent pair shares $\mu$. Exact
individualization-refinement in `GraphCombinations.jl` [McKay1981, McKay2014](@cite)
separates them via [`ColoredGraph`](@ref), [`is_isomorphic`](@ref), and
[`canonicalize_with_group`](@ref).

````@example breaking_1wl_srg
using GraphCombinations, Graphs, GraphMakie, CairoMakie

# Rook(4) (K_4 Cartesian K_4) and Shrikhande (Cayley graph on Z_4 x Z_4): SRG(16, 6, 2, 2).
rook4 = ColoredGraph(
    16,
    [
        ((r - 1) * 4 + c) => ((r2 - 1) * 4 + c2) for
        r in 1:4, c in 1:4, r2 in 1:4, c2 in 1:4 if
        (r == r2 && c < c2) || (c == c2 && r < r2)
    ],
)
shrik_edges = unique([
    minmax(mod(x, 4) * 4 + mod(y, 4) + 1, mod(x + dx, 4) * 4 + mod(y + dy, 4) + 1) for
    x in 0:3 for y in 0:3 for (dx, dy) in ((1, 0), (0, 1), (1, 1))
])
shrikhande = ColoredGraph(16, shrik_edges)
is_isomorphic(rook4, shrikhande)
````

## 15-Line 1-WL Color Refinement vs. Exact Canonicalization

Each 1-WL iteration relabels every vertex by the rank of
`(current_color, sorted_neighbor_colors)` until the partition stabilizes. One helper
compares `wl1_distinguishes` dynamically against [`is_isomorphic`](@ref) and
[`canonicalize_with_group`](@ref), reporting [`group_order`](@ref) and
[`num_generators`](@ref).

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
        length(uniq) == length(unique(colors)) &&
            return sort!([count(==(c), colors) for c in unique(colors)])
        colors = [searchsortedfirst(uniq, s) for s in sigs]
    end
end

function wl1_distinguishes(g1::ColoredGraph, g2::ColoredGraph)
    return wl1_histogram(g1) != wl1_histogram(g2)
end

function compare_srg_pair(family::String, pair::String, g1::ColoredGraph, g2::ColoredGraph)
    _, G1 = canonicalize_with_group(g1)
    _, G2 = canonicalize_with_group(g2)
    return (;
        family,
        pair,
        wl1_distinguishes=wl1_distinguishes(g1, g2),
        is_isomorphic=is_isomorphic(g1, g2),
        aut_orders=(group_order(G1), group_order(G2)),
        generators=(num_generators(G1), num_generators(G2)),
    )
end
````

## Latin Squares $L_{12}$ and Steiner Triple Systems $\mathrm{STS}(15)$

- **Latin squares $L_{12}$ ($\mathrm{SRG}(144, 33, 12, 6)$):** Any $s \times s$ Latin
  square defines an $\mathrm{SRG}(s^2, 3(s-1), s, 6)$ with cells adjacent when sharing a
  row, column, or symbol. Swapping one $2 \times 2$ intercalate in the cyclic addition
  table of $\mathbb{Z}_{12}$ gives a non-isomorphic Latin square with the same parameters.
- **Steiner Triple Systems $\mathrm{STS}(15)$ ($\mathrm{SRG}(35, 18, 9, 9)$):** The 35
  lines of $\mathrm{PG}(3, 2)$ have automorphism group $S_8$ ($|\mathrm{Aut}| = 40320$).
  Switching a single 6-point, 4-triple Pasch configuration yields a non-isomorphic
  $\mathrm{STS}(15)$ with $|\mathrm{Aut}| = 192$.

````@example breaking_1wl_srg
function latin_square_graph(L::Matrix{Int})
    s = size(L, 1)
    idx(r, c) = (r - 1) * s + c
    edges = [
        idx(r1, c1) => idx(r2, c2) for r1 in 1:s for c1 in 1:s for r2 in r1:s for
        c2 in 1:s if
        idx(r2, c2) > idx(r1, c1) && (r1 == r2 || c1 == c2 || L[r1, c1] == L[r2, c2])
    ]
    return ColoredGraph(s * s, edges)
end

function block_intersection_graph(triples::Vector{NTuple{3,Int}})
    m = length(triples)
    return ColoredGraph(
        m, [i => j for i in 1:m for j in (i + 1):m if any(in(triples[j]), triples[i])]
    )
end

# Cyclic Z_12 Latin square vs. single 2x2 intercalate swap at rows/columns (1, 7).
L12_cyc = [mod(r + c - 2, 12) for r in 1:12, c in 1:12]
L12_brk = copy(L12_cyc)
L12_brk[1, 1], L12_brk[1, 7] = L12_brk[1, 7], L12_brk[1, 1]
L12_brk[7, 1], L12_brk[7, 7] = L12_brk[7, 7], L12_brk[7, 1]
g_l12_cyc = latin_square_graph(L12_cyc)
g_l12_brk = latin_square_graph(L12_brk)

# PG(3, 2) STS(15) vs. switching a 6-point, 4-triple Pasch configuration on {1..6}.
triples_pg = [(a, b, a ⊻ b) for a in 1:15 for b in (a + 1):15 if (a ⊻ b) > b]
old_pasch = Set([(1, 2, 3), (1, 4, 5), (2, 4, 6), (3, 5, 6)])
new_pasch = [(1, 2, 4), (1, 3, 5), (2, 3, 6), (4, 5, 6)]
triples_sw = vcat(filter(t -> !(t in old_pasch), triples_pg), new_pasch)
g_sts_pg = block_intersection_graph(triples_pg)
g_sts_sw = block_intersection_graph(triples_sw)

[
    compare_srg_pair("SRG(16, 6, 2, 2)", "Rook(4) vs Shrikhande", rook4, shrikhande),
    compare_srg_pair("SRG(144, 33, 12, 6)", "L12 cyclic vs broken", g_l12_cyc, g_l12_brk),
    compare_srg_pair(
        "SRG(35, 18, 9, 9)", "STS(15) PG(3,2) vs Pasch-switched", g_sts_pg, g_sts_sw
    ),
]
````

## Geometric Separation in the Induced Open Neighborhood $N(v)$

In $\mathrm{Rook}(4)$, the 6 neighbors of any vertex induce two disjoint triangles
$2 K_3$, whereas in $\mathrm{Shrikhande}$ they induce a single 6-cycle $C_6$.

````@example breaking_1wl_srg
function induced_neighborhood(g::ColoredGraph, v::Int)
    sg = Graphs.SimpleGraph(g)
    return first(Graphs.induced_subgraph(sg, collect(Graphs.neighbors(sg, v))))
end

nb_rook, nb_shrik = induced_neighborhood(rook4, 1), induced_neighborhood(shrikhande, 1)
rook_pos, shrik_pos = Vector{Point2f}(undef, 6), Vector{Point2f}(undef, 6)
for (ci, comp) in enumerate(Graphs.connected_components(nb_rook)), (k, v) in enumerate(comp)
    t = pi / 2 + 2pi * (k - 1) / 3
    rook_pos[v] = Point2f((ci == 1 ? -1.1f0 : 1.1f0) + 0.7f0 * cos(t), 0.7f0 * sin(t))
end
cycle = Int[1]
while length(cycle) < 6
    push!(cycle, first(filter(!in(cycle), Graphs.neighbors(nb_shrik, cycle[end]))))
end
for (k, v) in enumerate(cycle)
    t = pi / 2 + 2pi * (k - 1) / 6
    shrik_pos[v] = Point2f(cos(t), sin(t))
end

fig = Figure(; size=(720, 310))
panels = [
    ("Rook(4): N(v) ≅ 2K₃ (|Aut|=1152)", nb_rook, rook_pos, RGBf(0.0, 0.45, 0.70), 2.1),
    ("Shrikhande: N(v) ≅ C₆ (|Aut|=192)", nb_shrik, shrik_pos, RGBf(0.84, 0.37, 0.0), 1.4),
]
for (col, (title, sg, pos, color, lim)) in enumerate(panels)
    ax = Axis(fig[1, col]; title, titlesize=12, aspect=DataAspect())
    graphplot!(ax, sg; layout=Returns(pos), node_size=18, node_color=color, edge_width=2.2)
    hidedecorations!(ax)
    hidespines!(ax)
    xlims!(ax, -lim, lim)
    ylims!(ax, -1.35, 1.35)
end
fig
````

---

*This page was generated using [Literate.jl](https://github.com/fredrikekre/Literate.jl).*


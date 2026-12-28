```@meta
EditURL = "../../../examples/phi_four_topologies.jl"
```

# $\phi^4$ Feynman Diagram Topologies

In perturbative quantum field theory, the two-point correlation function at order $k$ in
an interaction Lagrangian $\mathcal{L}_{\mathrm{int}}$ is given by the free-theory
expectation value $\langle \phi(1)\,\bar{\phi}(2)\,\mathcal{L}_{\mathrm{int}}^k \rangle_0$.
Wick's theorem expands this correlator as a sum over all pairings of field operators,
represented graphically as Feynman diagrams whose external legs correspond to the incoming
and outgoing particles and whose internal vertices represent interactions.

For scalar $\phi^4$ theory, $\mathcal{L}_{\mathrm{int}} = \frac{\lambda}{4!}\phi^4$, each
order-$k$ propagator diagram has $2$ vertices of degree $1$ (the fixed external legs) and
$k$ vertices of degree $4$ (the interchangeable quartic interaction vertices). This example
enumerates all non-isomorphic connected topologies from order $k = 1$ through $k = 4$ with
[`DegreeHistogram`](@ref) and [`generate_graphs`](@ref), computes their exact Wick weights
$w_r$ and symmetry factors $S_r = \mathrm{combinatoric\_factor}(p) / w_r$, and visualizes
orders $k = 1, 2, 3$ with `GraphMakie`.

````@example phi_four_topologies
using GraphCombinations, Graphs, GraphMakie, CairoMakie
import GraphMakie.NetworkLayout as NL
````

## Multigraph Drawing Helper

[`generate_graphs`](@ref) returns each topology as a [`ColoredGraph`](@ref) that may
contain parallel propagators and self-loops. Because `GraphMakie` renders any
`Graphs.AbstractGraph`, we wrap the expanded edge multiset, curve parallel edges apart, and
color external legs (vermilion) distinctly from internal quartic vertices (steelblue).

````@example phi_four_topologies
struct Drawable <: Graphs.AbstractGraph{Int}
    n::Int
    edges::Vector{Graphs.SimpleEdge{Int}}
end

function Drawable(graph)
    edges = [
        Graphs.SimpleEdge(e.src, e.dst) for e in edge_entries(graph) for
        _ in 1:(e.multiplicity)
    ]
    return Drawable(num_vertices(graph), edges)
end

Graphs.nv(g::Drawable) = g.n
Graphs.ne(g::Drawable) = length(g.edges)
Graphs.vertices(g::Drawable) = Base.OneTo(g.n)
Graphs.edges(g::Drawable) = g.edges
Graphs.edgetype(::Drawable) = Graphs.SimpleEdge{Int}
Graphs.is_directed(::Type{Drawable}) = false
Graphs.has_vertex(g::Drawable, v::Integer) = 1 <= v <= g.n

function Graphs.has_edge(g::Drawable, u::Integer, v::Integer)
    return any(e -> (e.src, e.dst) in ((u, v), (v, u)), g.edges)
end

function Graphs.outneighbors(g::Drawable, v::Integer)
    return unique!([e.src == v ? e.dst : e.src for e in g.edges if v in (e.src, e.dst)])
end

Graphs.inneighbors(g::Drawable, v::Integer) = Graphs.outneighbors(g, v)

function curve_distances(graph; inc=0.25)
    distances = Float64[]
    for e in edge_entries(graph)
        if e.src == e.dst || e.multiplicity == 1
            append!(distances, zeros(Float64, e.multiplicity))
        else
            m = e.multiplicity ÷ 2
            append!(distances, range(-m * inc, m * inc; length=e.multiplicity))
        end
    end
    return distances
end

function draw!(ax, graph; title_str::String="")
    deg = zeros(Int, num_vertices(graph))
    for (u, v, _) in expanded_edges(graph)
        deg[u] += 1
        deg[v] += 1
    end
    ncolors = [d == 1 ? RGBf(0.84, 0.37, 0.0) : RGBf(0.0, 0.45, 0.70) for d in deg]
    nsizes = [d == 1 ? 10 : 14 for d in deg]
    dg = Drawable(graph)
    pts = Point2f.(NL.Align(NL.Spring(; seed=42))(dg))
    graphplot!(
        ax,
        dg;
        layout=Returns(pts),
        node_color=ncolors,
        node_size=nsizes,
        edge_color=RGBf(0.22, 0.24, 0.28),
        edge_width=2.0,
        curve_distance=curve_distances(graph),
        curve_distance_usage=true,
        selfedge_size=0.45,
    )
    xs = first.(pts)
    ys = last.(pts)
    has_loop = any(e -> e.src == e.dst, edge_entries(graph))
    dx = max(maximum(xs) - minimum(xs), 1.4)
    dy = max(maximum(ys) - minimum(ys), has_loop ? 1.1 : 0.8)
    xm = 0.5 * (minimum(xs) + maximum(xs))
    ym = 0.5 * (minimum(ys) + maximum(ys))
    xlims!(ax, xm - 0.68 * dx, xm + 0.68 * dx)
    ylims!(ax, ym - (has_loop ? 0.85 : 0.68) * dy, ym + (has_loop ? 0.85 : 0.68) * dy)
    if !isempty(title_str)
        ax.title = title_str
        ax.titlesize = 11.5
    end
    hidedecorations!(ax)
    hidespines!(ax)
    ax.aspect = DataAspect()
    return ax
end
````

## First Order ($k = 1$)

At first order, each propagator diagram has $2$ external legs (degree $1$) and $1$
interaction vertex (degree $4$). Only a single connected topology exists: the tadpole,
with Wick weight $w_1 = 12$ and symmetry factor $S_1 = \mathrm{combinatoric\_factor}(p_1) / w_1 = 2$.

````@example phi_four_topologies
p1 = DegreeHistogram([2, 0, 0, 1])
topologies_order1 = generate_graphs(p1, Connected)
r1 = only(topologies_order1)
s1 = symmetry_factor(p1, r1)
@assert s1 == 2

fig1 = Figure(; size=(340, 280))
draw!(Axis(fig1[1, 1]), r1.graph; title_str="Order 1 Tadpole (w = $(r1.weight), S = $s1)")
fig1
````

## Second Order ($k = 2$)

At second order, $2$ external legs and $2$ quartic vertices produce exactly three connected
topologies: the double tadpole, the cactus, and the sunset diagram.

````@example phi_four_topologies
p2 = DegreeHistogram([2, 0, 0, 2])
topologies_order2 = generate_graphs(p2, Connected)
@assert length(topologies_order2) == 3

fig2 = Figure(; size=(780, 270))
Label(
    fig2[0, 1:3],
    "Order 2 Connected φ⁴ Propagator Topologies (External Legs in Vermilion)";
    fontsize=13.5,
    font=:bold,
)
for (i, r) in enumerate(topologies_order2)
    s = symmetry_factor(p2, r)
    draw!(Axis(fig2[1, i]), r.graph; title_str="w = $(r.weight), S = $s")
end
colgap!(fig2.layout, 12)
fig2
````

## Third Order ($k = 3$)

At third order, the number of connected topologies jumps to $10$, illustrating why manual
diagram enumeration in $\phi^4$ perturbation theory quickly becomes error-prone past two loops.

````@example phi_four_topologies
p3 = DegreeHistogram([2, 0, 0, 3])
topologies_order3 = generate_graphs(p3, Connected)
@assert length(topologies_order3) == 10

fig3 = Figure(; size=(940, 420))
Label(
    fig3[0, 1:5],
    "All 10 Order 3 Connected φ⁴ Propagator Topologies";
    fontsize=13.5,
    font=:bold,
)
for (i, r) in enumerate(topologies_order3)
    row, col = divrem(i - 1, 5) .+ 1
    s = symmetry_factor(p3, r)
    draw!(Axis(fig3[row, col]), r.graph; title_str="w = $(r.weight), S = $s")
end
colgap!(fig3.layout, 10)
rowgap!(fig3.layout, 10)
fig3
````

## Exact Wick-Theorem Verification Through Fourth Order ($k = 1 \dots 4$)

By Wick's theorem, summing `r.weight` over all (`AnyConnectivity`) diagrams of order $k$
must equal the exact number of pairings of $4k + 2$ half-edges, $(4k + 1)!!$. Likewise,
for the connected subset, the sum of reciprocal symmetry factors $\sum_r 1/S_r$ must equal
$\left(\sum_r w_r\right) / \mathrm{combinatoric\_factor}(p)$ in exact rational arithmetic.

````@example phi_four_topologies
double_factorial(n::Int) = prod(big(1):2:big(n))

summary_rows = NamedTuple[]
for order in 1:4
    p = DegreeHistogram([2, 0, 0, order])
    conn = generate_graphs(p, Connected)
    all_topos = generate_graphs(p, AnyConnectivity)
    cf = combinatoric_factor(p)
    wick_total = double_factorial(4 * order + 1)
    weight_sum_ok = sum(r.weight for r in all_topos) == wick_total
    inv_sym_sum = sum(1 // symmetry_factor(p, r) for r in conn)
    inv_sym_ok = inv_sym_sum == sum(r.weight for r in conn) // cf
    @assert weight_sum_ok && inv_sym_ok
    push!(
        summary_rows,
        (;
            order,
            connected=length(conn),
            all_topologies=length(all_topos),
            combinatoric_factor=cf,
            weight_sum_ok,
            inv_sym_ok,
        ),
    )
end
summary_rows
````

---

*This page was generated using [Literate.jl](https://github.com/fredrikekre/Literate.jl).*


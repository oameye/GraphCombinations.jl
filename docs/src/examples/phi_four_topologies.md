```@meta
EditURL = "../../../examples/phi_four_topologies.jl"
```

# $\phi^4$ Feynman Diagram Topologies

This example computes the unique connected Feynman diagram topologies for scalar $\phi^4$
theory using `GraphCombinations.jl`, verifies their exact Wick weights and symmetry factors
from first through fourth order, and draws the resulting diagrams with `GraphMakie`.

In perturbative quantum field theory, the two-point correlation function at $k$-th order in an
interaction Lagrangian $\mathcal{L}_\mathrm{int}$ is given by the free-theory expectation value
$\langle \phi(1)\,\bar{\phi}(2)\,\mathcal{L}_\mathrm{int}^k \rangle_0$, where the subscript
$0$ denotes averaging with respect to the quadratic (non-interacting) action. Here
$\bar{\phi}(2)$ creates an excitation at position $2$ and $\phi(1)$ annihilates an excitation
at position $1$, while the internal interaction vertices are determined by
$\mathcal{L}_\mathrm{int}$.

Wick's theorem rewrites the $k$-th order correlator as a sum of products of two-point
propagators, represented by Feynman diagrams whose external legs correspond to the incoming and
outgoing particles and whose internal vertices represent interactions.

For scalar $\phi^4$ theory, $\mathcal{L}_\mathrm{int} = \frac{\lambda}{4!}\phi^4$, each
$k$-th order propagator diagram consists of $2$ vertices of degree $1$ (the fixed external
legs) and $k$ vertices of degree $4$ (the interchangeable interaction vertices). We enumerate
all non-isomorphic topologies for the lowest orders of perturbation theory.

````@example phi_four_topologies
using GraphCombinations, Graphs, GraphMakie, CairoMakie
import GraphMakie.NetworkLayout as NL
````

`generate_graphs` returns each topology as a `ColoredGraph`, which may contain parallel edges
and self-loops. `GraphMakie` draws any `Graphs.AbstractGraph`, so we wrap the expanded edge
multiset and curve parallel edges apart for readability.

````@example phi_four_topologies
struct Drawable <: Graphs.AbstractGraph{Int}
    n::Int
    edges::Vector{Graphs.SimpleEdge{Int}}
end

function Drawable(graph)
    edges = [
        Graphs.SimpleEdge(e.src, e.dst) for e in edge_entries(graph) for
        _ in 1:e.multiplicity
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
````

Parallel edges receive curvatures spaced symmetrically around zero.

````@example phi_four_topologies
function curve_distances(graph; inc=0.25)
    distances = Float64[]
    for e in edge_entries(graph)
        m = e.multiplicity ÷ 2
        append!(
            distances,
            e.multiplicity == 1 ? [0.0] : range(-m * inc, m * inc, e.multiplicity),
        )
    end
    return distances
end

function draw!(ax, graph)
    graphplot!(
        ax,
        Drawable(graph);
        layout=NL.Align(NL.Spring()),
        curve_distance=curve_distances(graph),
        curve_distance_usage=true,
    )
    hidedecorations!(ax)
    hidespines!(ax)
    ax.aspect = DataAspect()
    return ax
end
````

## First Order

At first order, each diagram has $2$ external legs (degree $1$) and $1$ interaction vertex
(degree $4$).

````@example phi_four_topologies
p1 = DegreeHistogram([2, 0, 0, 1])
topologies_order1 = generate_graphs(p1, Connected)
````

Only a single connected topology exists at first order (the tadpole). Each result holds the
canonical graph and its exact Wick weight `r.weight`, from which the symmetry factor
$S = \mathrm{combinatoric\_factor}(p) / w$ follows directly.

````@example phi_four_topologies
r = only(topologies_order1)
symmetry_factor(p1, r)
````

````@example phi_four_topologies
f = Figure(; size=(300, 300))
draw!(Axis(f[1, 1]), r.graph)
f
````

## Second Order

At second order, the diagrams have $2$ external legs (degree $1$) and $2$ interaction vertices
of degree $4$.

````@example phi_four_topologies
p2 = DegreeHistogram([2, 0, 0, 2])
topologies_order2 = generate_graphs(p2, Connected)
````

There are three connected topologies at second order (the double tadpole, the cactus, and the
sunset diagram).

````@example phi_four_topologies
f = Figure(; size=(500, 500))
axs = map(i -> Axis(f[i, 1]), 1:3)
for (i, ax) in pairs(axs)
    draw!(ax, topologies_order2[i].graph)
end
f
````

## Third Order

````@example phi_four_topologies
p3 = DegreeHistogram([2, 0, 0, 3])
topologies_order3 = generate_graphs(p3, Connected)
````

At third order, there are $10$ connected topologies, which explains why hand calculations in
$\phi^4$ perturbation theory rarely go past two loops.

````@example phi_four_topologies
f = Figure(; size=(500, 500))
axs_idx = [(1, 1), (1, 2), (1, 3), (2, 1), (2, 2), (2, 3), (3, 1), (3, 2), (3, 3), (4, 1)]
axs = map(i -> Axis(f[i...]), axs_idx)
for (i, ax) in pairs(axs)
    draw!(ax, topologies_order3[i].graph)
end
f
````

## First Through Fourth Order Verification

By Wick's theorem, summing `r.weight` over all (`AnyConnectivity`) diagrams of order $k$ must
equal the exact number of pairings of $4k + 2$ half-edges, $(4k + 1)!!$, and for every subset
of topologies the sum of reciprocal symmetry factors $\sum_r 1/S_r$ must match
$\left(\sum_r w_r\right) / \mathrm{combinatoric\_factor}(p)$ exactly in rational arithmetic.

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


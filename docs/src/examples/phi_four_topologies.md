```@meta
EditURL = "../../../examples/phi_four_topologies.jl"
```

# $ϕ^4$ Feynman Diagram Topologies

This example demonstrates how to compute the unique, connected Feynman diagram topologies
for a scalar phi-four theory using the `GraphCombinations.jl` package.

In field theory one often want to compute the correlation function of some interaction lagrangian $\mathcal{L}_\mathrm{int}$. To do this one computes the average to k-th order in $\mathcal{L}_\mathrm{int}$: $\langle \phi(1) \bar{\phi}(2) \mathcal{L}_\mathrm{int}^k \rangle_0$, where the zero underscipt indicates that the correlator is dressed by the linear part of the system. $\bar{\phi}(2)$ indicates that a excitation in the field $\phi$ is created at position 2 and $\bar{\phi}(1)$ a excitation being destroyed at position 1. The internal interaction processes are determined by $\mathcal{L}_\mathrm{int}$.

Wick theorem allows us to represent in terms of the Feynman diagrams, by rewriting the average at k-th order in terms of two-point correlators. The Feynman diagrams are represented by a graph where the external legs correspond to the incoming and outgoing particle and the internal edges correspond to the interaction vertices.

In this example we will compute the topologies for the $\phi^4$ theory, i.e., $\mathcal{L}_\mathrm{int} = \frac{\lambda}{4!} \bar{\phi}^2 \phi^2$. Hence, the graphs/diagram ar made of 2 vertices of degree 1 (external legs) and k vertices of degree 4 (interaction vertices).

We will compute al possible feynman diagram topologies for the first orders of the theory.

````@example phi_four_topologies
using GraphCombinations, GraphMakie, CairoMakie
import GraphMakie.NetworkLayout as NL
import GraphMakie.Graphs
````

`generate_graphs` returns each topology as a `ColoredGraph`, a multigraph. GraphMakie draws any
Graphs.jl graph, so we wrap the edge list, each edge repeated by its multiplicity, and bend
parallel edges apart.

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

Parallel edges get curvatures spread evenly around zero.

````@example phi_four_topologies
function curve_distances(graph; inc=0.25)
    return [
        d for e in edge_entries(graph) for d in (
            if e.multiplicity == 1
                (0.0,)
            else
                range(
                -(e.multiplicity ÷ 2) * inc,
                (e.multiplicity ÷ 2) * inc;
                length=e.multiplicity,
            )
            end
        )
    ]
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
As discussed above the diagrams to first order will have 2 external legs (degree 1) and 1 interaction vertex with degree 4.

````@example phi_four_topologies
p1 = DegreeHistogram([2, 0, 0, 1])
topologies_order1 = generate_graphs(p1, Connected)
````

Only one topology is possible for the first order.

Each result holds the canonical graph and its weight, the number of Wick contractions that
give this topology. The symmetry factor follows from the weight.

````@example phi_four_topologies
r = first(topologies_order1)
symmetry_factor(p1, r)
````

````@example phi_four_topologies
f = Figure(; size=(300, 300))
draw!(Axis(f[1, 1]), r.graph)
f
````

## Second Order

In second order the graphs will have to 2 external legs (degree 1) and 2 interaction vertices of degree 4.

````@example phi_four_topologies
p2 = DegreeHistogram([2, 0, 0, 2])
topologies_order2 = generate_graphs(p2, Connected)
````

Hence, if we need to draw all diagrams to second order, we need to consider all three topologies.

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

For third order, we find 10 diagrams and that is why you will not easy find third order calculation in field theory :p .

````@example phi_four_topologies
f = Figure(; size=(500, 500))
axs_idx = [(1, 1), (1, 2), (1, 3), (2, 1), (2, 2), (2, 3), (3, 1), (3, 2), (3, 3), (4, 1)]
axs = map(i -> Axis(f[i...]), axs_idx)
for (i, ax) in pairs(axs)
    draw!(ax, topologies_order3[i].graph)
end
f
````

---

*This page was generated using [Literate.jl](https://github.com/fredrikekre/Literate.jl).*


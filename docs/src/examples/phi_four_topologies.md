```@meta
EditURL = "../../../examples/phi_four_topologies.jl"
```

# $\phi^4$ Feynman Diagram Topologies

In perturbative quantum field theory, the two-point correlation function of real scalar
$\phi^4$ theory at order $k$ in $\mathcal{L}_{\mathrm{int}} = \frac{\lambda}{4!}\phi^4$
is the free-theory expectation value
$\langle \phi(1)\,\phi(2)\,\mathcal{L}_{\mathrm{int}}^k \rangle_0$. Wick's theorem
expands this correlator as multigraphs with $2$ fixed external legs (degree $1$) and $k$
interchangeable quartic interaction vertices (degree $4$).

[`DegreeHistogram`](@ref) encodes this degree profile (`counts[d]` vertices of degree `d`,
with degree-1 vertices assigned distinct fixed colors), and [`generate_graphs`](@ref)
enumerates every non-isomorphic connected topology with its exact Wick weight $w_r$.

````@example phi_four_topologies
using GraphCombinations, CairoMakie

p2 = DegreeHistogram([2, 0, 0, 2])
topos2 = generate_graphs(p2)
cf2 = combinatoric_factor(p2)

[
    (;
        edges=num_edges(r.graph),
        weight=r.weight,
        S_graph=symmetry_factor(r.graph),
        S_ratio=div(cf2, r.weight),
    ) for r in topos2
]
````

At second order ($k = 2$), three connected topologies appear: the double tadpole, cactus,
and sunset diagrams. Each multigraph's [`symmetry_factor`](@ref) computed directly from
`r.graph` matches the Wick-weight ratio $\mathrm{combinatoric\_factor}(p) / w_r$ from
[`combinatoric_factor`](@ref).

## Wick-Theorem Verification Through Fourth Order ($k = 1 \dots 4$)

Summing `r.weight` over all (`AnyConnectivity`) diagrams of order $k$ must equal the total
number of pairings of $4k + 2$ half-edges, $(4k + 1)!!$. On the connected subset, we also
verify `symmetry_factor(r.graph) == div(combinatoric_factor(p), r.weight)` on every
topology and exact rational conservation $\sum_r 1 / S_r = (\sum_r w_r) / \mathrm{combinatoric\_factor}(p)$.

````@example phi_four_topologies
double_factorial(n::Int) = prod(big(1):2:big(n))

summary_rows = map(1:4) do order
    p = DegreeHistogram([2, 0, 0, order])
    conn = generate_graphs(p)
    all_topos = generate_graphs(p; connectivity=AnyConnectivity)
    cf = combinatoric_factor(p)
    return (;
        order,
        connected=length(conn),
        all_topologies=length(all_topos),
        combinatoric_factor=cf,
        wick_ok=sum(r.weight for r in all_topos) == double_factorial(4 * order + 1),
        sym_ok=all(symmetry_factor(r.graph) == div(cf, r.weight) for r in conn),
        inv_sym_ok=sum(1 // symmetry_factor(r.graph) for r in conn) ==
                   sum(r.weight for r in conn) // cf,
    )
end
summary_rows
````

## Visualizing the Order-2 Topologies

Each topology is a [`ColoredGraph`](@ref) whose parallel propagators and self-loops live
in [`edge_entries`](@ref). Drawing directly from those entries renders all three order-2
propagator topologies (external legs in vermilion, internal quartic vertices in blue).

````@example phi_four_topologies
function draw_order2!(ax, g::ColoredGraph, title_str::String)
    deg = zeros(Int, num_vertices(g))
    for e in edge_entries(g)
        deg[e.src] += e.multiplicity
        deg[e.dst] += e.multiplicity
    end
    ext, int = findall(==(1), deg), findall(==(4), deg)
    nbr(v) =
        only(e.src == v ? e.dst : e.src for e in edge_entries(g) if v in (e.src, e.dst))
    pos = Vector{Point2f}(undef, num_vertices(g))
    if nbr(ext[1]) == nbr(ext[2])
        i1 = nbr(ext[1])
        i2 = only(setdiff(int, (i1,)))
        pos[ext[1]], pos[ext[2]] = Point2f(-1.3, -0.45), Point2f(1.3, -0.45)
        pos[i1], pos[i2] = Point2f(0.0, -0.45), Point2f(0.0, 0.35)
    else
        i1, i2 = nbr(ext[1]), nbr(ext[2])
        pos[ext[1]], pos[i1] = Point2f(-1.6, 0), Point2f(-0.6, 0)
        pos[i2], pos[ext[2]] = Point2f(0.6, 0), Point2f(1.6, 0)
    end
    t = range(0.0f0, 1.0f0; length=40)
    for e in edge_entries(g)
        if e.src == e.dst
            for m in 1:(e.multiplicity)
                r = 0.28f0 + 0.10f0 * (m - 1)
                arc!(
                    ax,
                    pos[e.src] + Point2f(0.0f0, r),
                    r,
                    -Float32(pi) / 2,
                    3.0f0 * Float32(pi) / 2;
                    color=:gray25,
                    linewidth=2.0,
                )
            end
        else
            p1, p2 = pos[e.src], pos[e.dst]
            d = p2 - p1
            perp = Point2f(-d[2], d[1]) / max(hypot(d[1], d[2]), 1.0f-6)
            offs = if e.multiplicity == 1
                (0.0f0,)
            else
                range(-0.55f0, 0.55f0; length=e.multiplicity)
            end
            for off in offs
                ctrl = 0.5f0 * (p1 + p2) + off * perp
                pts = [
                    (1.0f0 - s)^2 * p1 + 2.0f0 * (1.0f0 - s) * s * ctrl + s^2 * p2 for
                    s in t
                ]
                lines!(ax, pts; color=:gray25, linewidth=2.0)
            end
        end
    end
    colors = [d == 1 ? RGBf(0.84, 0.37, 0.0) : RGBf(0.0, 0.45, 0.70) for d in deg]
    scatter!(ax, pos; color=colors, markersize=[d == 1 ? 10 : 13 for d in deg])
    xlims!(ax, -1.9, 1.9)
    ylims!(ax, -0.95, 1.15)
    ax.title = title_str
    ax.titlesize = 11.5
    ax.aspect = DataAspect()
    hidedecorations!(ax)
    return hidespines!(ax)
end

fig = Figure(; size=(840, 260))
for (col, r) in enumerate(topos2)
    s = symmetry_factor(r.graph)
    draw_order2!(Axis(fig[1, col]), r.graph, "w = $(r.weight), S = $s")
end
fig
````

---

*This page was generated using [Literate.jl](https://github.com/fredrikekre/Literate.jl).*


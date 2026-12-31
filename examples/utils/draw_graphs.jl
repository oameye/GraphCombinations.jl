# Drawing function shared by the example pages.

using CairoMakie
using GraphCombinations: ColoredGraph, edge_entries, num_vertices
using GraphMakie.NetworkLayout: Stress
using Graphs:
    SimpleGraph, add_edge!, connected_components, dst, edges, induced_subgraph, nv, src

number_of_vertices(g::ColoredGraph) = num_vertices(g)
number_of_vertices(g::SimpleGraph) = nv(g)

# Lines as `(from, to, multiplicity)`.
drawn_lines(g::ColoredGraph) = [(e.src, e.dst, e.multiplicity) for e in edge_entries(g)]
drawn_lines(g::SimpleGraph) = [(src(e), dst(e), 1) for e in edges(g)]

on_circle(n) = n == 1 ? [Point2f(0)] : [Point2f(cospi(2i / n), sinpi(2i / n)) for i in 1:n]

"Find positions for the vertices, with the connected parts of the graph side by side."
function find_positions(g)
    simple = SimpleGraph(number_of_vertices(g))
    for (a, b, _) in drawn_lines(g)
        a == b || add_edge!(simple, a, b)
    end
    positions = zeros(Point2f, nv(simple))
    left = 0.0f0
    for part in connected_components(simple)
        points = Point2f.(Stress()(first(induced_subgraph(simple, part))))
        xs, ys = first.(points), last.(points)
        corner = Point2f(minimum(xs) - left, (minimum(ys) + maximum(ys)) / 2)
        positions[part] = points .- corner
        left += maximum(xs) - minimum(xs) + 1
    end
    return positions
end

function draw_line!(ax, a, b, multiplicity)
    style = (; color=:gray25, linewidth=2)
    for i in 1:multiplicity
        if a == b
            ## The first loop is drawn above the vertex and the second one below it.
            arc!(ax, a + Point2f(0, isodd(i) ? 0.3 : -0.3), 0.3, 0, 2pi; style...)
        else
            bend = 0.3 * (i - (multiplicity + 1) / 2)
            normal = Point2f(a[2] - b[2], b[1] - a[1])
            curve = [a + s * (b - a) + 4s * (1 - s) * bend * normal for s in 0:0.02:1]
            lines!(ax, Point2f.(curve); style...)
        end
    end
end

"""
Draw graphs next to each other. The first `external` vertices of each graph are drawn in
orange.
"""
function draw_graphs(
    graphs; titles, positions=find_positions.(graphs), external=0, columns=length(graphs)
)
    rows = cld(length(graphs), columns)
    fig = Figure(; size=(800, 190 * rows))
    for (i, g) in enumerate(graphs)
        ax = Axis(
            fig[fldmod1(i, columns)...];
            title=titles[i],
            titlefont=:regular,
            autolimitaspect=1,
            xautolimitmargin=(0.15, 0.15),
            yautolimitmargin=(0.15, 0.15),
        )
        for (a, b, multiplicity) in drawn_lines(g)
            draw_line!(ax, positions[i][a], positions[i][b], multiplicity)
        end
        colors = [v <= external ? :orangered : :steelblue for v in eachindex(positions[i])]
        scatter!(ax, positions[i]; color=colors, markersize=13)
        hidedecorations!(ax)
        hidespines!(ax)
    end
    return fig
end

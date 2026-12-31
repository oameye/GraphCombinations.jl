# Drawing function shared by the example pages.

using CairoMakie
using GraphCombinations: ColoredDiGraph, ColoredGraph, expanded_edges, num_vertices
using GraphMakie.NetworkLayout: Stress
using Graphs:
    SimpleGraph,
    add_edge!,
    connected_components,
    dst,
    edges,
    floyd_warshall_shortest_paths,
    induced_subgraph,
    nv,
    src
using LinearAlgebra: dot, norm

number_of_vertices(g) = num_vertices(g)
number_of_vertices(g::SimpleGraph) = nv(g)

# Lines as `(from, to)`, repeated if there are several between the same vertices.
drawn_lines(g) = [(from, to) for (from, to, _) in expanded_edges(g)]
drawn_lines(g::SimpleGraph) = [(src(e), dst(e)) for e in edges(g)]

has_arrows(g) = g isa ColoredDiGraph

on_circle(n) = n == 1 ? [Point2f(0)] : [Point2f(cospi(2i / n), sinpi(2i / n)) for i in 1:n]

"How much the distances in a drawing differ from the distances in the graph."
function distortion(g, points)
    distances = floyd_warshall_shortest_paths(g).dists
    n = length(points)
    return sum(
        (norm(points[i] - points[j]) / distances[i, j] - 1)^2 for i in 1:n for
        j in 1:(i - 1);
        init=0.0,
    )
end

"Rotate a drawing such that its longest direction is horizontal."
function lay_flat(points)
    x, y = first.(points), last.(points)
    x, y = x .- sum(x) / length(x), y .- sum(y) / length(y)
    angle = atan(2 * dot(x, y), dot(x, x) - dot(y, y)) / 2
    return [
        Point2f(a * cos(angle) + b * sin(angle), b * cos(angle) - a * sin(angle)) for
        (a, b) in zip(x, y)
    ]
end

"Try a few layouts of a connected graph and take the best one."
function best_layout(g)
    layouts = [Point2f.(Stress(; seed)(g)) for seed in 1:10]
    return lay_flat(argmin(points -> distortion(g, points), layouts))
end

"Find positions for the vertices, with the connected parts of the graph side by side."
function find_positions(g)
    simple = SimpleGraph(number_of_vertices(g))
    for (a, b) in drawn_lines(g)
        a == b || add_edge!(simple, a, b)
    end
    positions = zeros(Point2f, nv(simple))
    left = 0.0f0
    for part in connected_components(simple)
        points = best_layout(first(induced_subgraph(simple, part)))
        xs, ys = first.(points), last.(points)
        corner = Point2f(minimum(xs) - left, (minimum(ys) + maximum(ys)) / 2)
        positions[part] = points .- corner
        left += maximum(xs) - minimum(xs) + 1
    end
    return positions
end

function draw_arrow!(ax, position, direction)
    rotation = atan(direction[2], direction[1]) - pi / 2
    return scatter!(ax, position; marker=:utriangle, rotation, color=:gray25, markersize=11)
end

"The direction from a vertex that points away from its neighbors."
function free_direction(v, lines, positions)
    neighbors = [a == v ? b : a for (a, b) in lines if a != b && v in (a, b)]
    away = sum((positions[v] - positions[w] for w in neighbors); init=Point2f(0))
    return norm(away) < 0.1 ? Point2f(0, 1) : Point2f(away / norm(away))
end

"Draw all lines of a graph. Lines between the same two vertices are bent apart."
function draw_lines!(ax, lines, positions; arrows)
    style = (; color=:gray25, linewidth=2)
    for ends in unique(minmax(line...) for line in lines)
        parallel = [line for line in lines if minmax(line...) == ends]
        a, b = positions[ends[1]], positions[ends[2]]
        for (i, (from, _)) in enumerate(parallel)
            if a == b
                ## The second loop is drawn opposite to the first one.
                outward = (isodd(i) ? 1 : -1) * free_direction(from, lines, positions)
                arc!(ax, a + 0.3f0 * outward, 0.3, 0, 2pi; style...)
                sideways = Point2f(outward[2], -outward[1])
                arrows && draw_arrow!(ax, a + 0.6f0 * outward, sideways)
            else
                bend = 0.3 * (i - (length(parallel) + 1) / 2)
                normal = Point2f(a[2] - b[2], b[1] - a[1])
                curve = [a + s * (b - a) + 4s * (1 - s) * bend * normal for s in 0:0.02:1]
                lines!(ax, Point2f.(curve); style...)
                direction = from == ends[1] ? b - a : a - b
                arrows && draw_arrow!(ax, Point2f(curve[26]), direction)
            end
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
        points = Point2f.(positions[i])
        draw_lines!(ax, drawn_lines(g), points; arrows=has_arrows(g))
        colors = [v <= external ? :orangered : :steelblue for v in eachindex(points)]
        scatter!(ax, points; color=colors, markersize=13)
        hidedecorations!(ax)
        hidespines!(ax)
    end
    return fig
end

# # Telling similar graphs apart
#
# When are two graphs really the same, and when do they only look the same?
#
# A quick way to compare two graphs is to compare simple properties, such as the number of
# neighbors of each vertex. If these differ, the graphs are different. If they agree, we do not
# know yet. This page shows two graphs for which the quick way fails.
#
# ## Two graphs on a grid
#
# Both graphs have the 16 cells of a ``4 \times 4`` grid as vertices. In the rook's graph two
# cells are connected if they are in the same row or in the same column, like the moves of a
# rook in chess. In the Shrikhande graph every cell is connected to the next cell to the right,
# to the next cell above, and to the next cell along the diagonal. The grid is periodic, so
# leaving it on one side means entering it on the other side.

using GraphCombinations, Graphs, DataFrames

cells = [(x, y) for x in 0:3 for y in 0:3]

function grid_graph(is_connected)
    g = SimpleGraph(16)
    for i in 1:16, j in 1:16
        dx, dy = mod.(cells[i] .- cells[j], 4)
        is_connected(dx, dy) && add_edge!(g, i, j)
    end
    return g
end

rook = grid_graph((dx, dy) -> (dx == 0) != (dy == 0))
shrikhande = grid_graph((dx, dy) -> (dx, dy) in ((1, 0), (0, 1), (1, 1)))

graphs = [rook, shrikhande]
pairs = [(i, j) for i in 1:16 for j in (i + 1):16]

function numbers_in_common(g; connected)
    chosen = [(i, j) for (i, j) in pairs if has_edge(g, i, j) == connected]
    return unique(length(common_neighbors(g, i, j)) for (i, j) in chosen)
end

DataFrame(;
    graph=["rook", "Shrikhande"],
    neighbors=only.(unique.(degree.(graphs))),
    common_if_connected=[only(numbers_in_common(g; connected=true)) for g in graphs],
    common_if_not_connected=[only(numbers_in_common(g; connected=false)) for g in graphs],
)

# In both graphs every vertex has six neighbors. Any two vertices have two neighbors in common,
# whether they are connected or not. Graphs with such a regular structure are called strongly
# regular.
#
# ## Comparing neighborhoods is not enough
#
# A better quick test is color refinement, also known as the Weisfeiler-Leman test. All vertices
# start with the same color. In each step, two vertices keep the same color only if they have
# the same color already and their neighbors have the same colors too. We repeat this until
# nothing changes.

function refine_colors(g)
    colors = ones(Int, nv(g))
    while true
        views = [(colors[v], sort(colors[neighbors(g, v)])) for v in vertices(g)]
        refined = [findfirst(==(view), sort(unique(views))) for view in views]
        refined == colors && return colors
        colors = refined
    end
end

println(refine_colors(path_graph(5)))

# On a path of five vertices this works well: the end points, their neighbors and the middle
# each get a color of their own. On our two graphs it does nothing at all:

refine_colors(rook) == refine_colors(shrikhande) == ones(Int, 16)

# Every vertex has six neighbors of the same color, so there is never a reason to give two
# vertices different colors.
#
# ## The exact answer
#
# [`is_isomorphic`](@ref) does not stop there. When color refinement gets stuck, it gives one
# vertex a color of its own and continues from there, and it tries the other choices as far as
# needed [McKay2014](@cite).

is_isomorphic(rook, shrikhande)

# The graphs are different. They also have a different number of symmetries:

DataFrame(;
    graph=["rook", "Shrikhande"],
    symmetries=[group_order(automorphism_group(g)) for g in graphs],
)

# We can see the difference if we look at the six neighbors of one vertex, and at how they are
# connected to each other. In the rook's graph they form two separate triangles, one from the
# row and one from the column. In the Shrikhande graph they form a ring.

include(joinpath(pkgdir(GraphCombinations), "examples", "utils", "draw_graphs.jl"))

around_vertex_1 = [first(induced_subgraph(g, neighbors(g, 1))) for g in graphs]
draw_graphs(around_vertex_1; titles=["rook", "Shrikhande"])

# # Feynman diagrams of ``\phi^4`` theory
#
# Which Feynman diagrams contribute to the propagator of ``\phi^4`` theory at a given order,
# and what is the symmetry factor of each one?
#
# At order ``k`` a diagram has two external points, each with one line attached, and ``k``
# interaction vertices, each with four lines attached. Wick's theorem tells us to connect the
# ends of these lines in pairs, in every possible way. Many of these pairings give the same
# diagram. What we want is a list of the different diagrams, and for each of them the number
# of pairings that lead to it.
#
# ## Second order
#
# We describe the problem with [`DegreeHistogram`](@ref). Its entry `d` is the number of
# vertices with `d` lines attached. At second order we have two vertices with one line and two
# vertices with four lines, so we write `[2, 0, 0, 2]`. The vertices with one line are the
# external points, and they are kept distinct from each other.

using GraphCombinations, DataFrames

p2 = DegreeHistogram([2, 0, 0, 2])
diagrams = generate_graphs(p2)
length(diagrams)

# There are three connected diagrams. Each result has a field `graph`, the diagram itself, and
# a field `weight`, the number of pairings that lead to it.
#
# There are two ways to get the symmetry factor. The first is to count the symmetries of the
# diagram, which is what [`symmetry_factor`](@ref) does. The second is to use the
# number of pairings. Expanding the exponential of ``\frac{\lambda}{4!}\phi^4`` to order ``k``
# gives a factor ``1/\left(k!\,(4!)^k\right)``. The number ``k!\,(4!)^k`` is what
# [`combinatoric_factor`](@ref) returns, and dividing it by the number of pairings gives the
# symmetry factor again.

DataFrame(;
    pairings=[r.weight for r in diagrams],
    S_from_symmetries=[symmetry_factor(r.graph) for r in diagrams],
    S_from_pairings=[div(combinatoric_factor(p2), r.weight) for r in diagrams],
)

# Both ways agree. To see which diagram is which, we draw them in the same order. The function
# `draw_graphs` is a small helper for these pages. We choose the positions of the vertices
# ourselves, starting with the two external points.

include(joinpath(pkgdir(GraphCombinations), "examples", "utils", "draw_graphs.jl"))

in_a_row = Point2f[(-1.5, 0), (1.5, 0), (0.5, 0), (-0.5, 0)]
on_top = Point2f[(-1.5, 0), (1.5, 0), (0, 0), (0, 0.8)]

draw_graphs(
    [r.graph for r in diagrams];
    titles=["$(r.weight) pairings, S = $(symmetry_factor(r.graph))" for r in diagrams],
    positions=[on_top, in_a_row, in_a_row],
    external=2,
)

# The external points are orange and the interaction vertices are blue.
#
# ## Higher orders
#
# For higher orders we only change the number of interaction vertices. We can also check that
# no diagram is missing. At order ``k`` there are ``4k + 2`` line ends, and these can be paired
# in ``(4k + 1)!! = 1 \cdot 3 \cdot 5 \cdots (4k + 1)`` ways. If we include the disconnected
# diagrams, the pairings of all diagrams together must give exactly this number.

rows = map(1:4) do k
    p = DegreeHistogram([2, 0, 0, k])
    all_diagrams = generate_graphs(p; connectivity=AnyConnectivity)
    return (;
        order=k,
        connected=length(generate_graphs(p)),
        with_disconnected=length(all_diagrams),
        pairings=sum(r.weight for r in all_diagrams),
        expected=prod(1:2:(4k + 1)),
    )
end
DataFrame(rows)

# The last two columns are equal at every order, so no diagram is missing and none is counted
# twice.

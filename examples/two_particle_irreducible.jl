# # Two-particle irreducible diagrams
#
# How many diagrams are left if we only draw those that cannot be built from simpler ones?
#
# The number of Feynman diagrams grows quickly with the order. One way to deal with this is to
# work with the full propagator ``G`` instead of the free one. All corrections to a single line
# are then already contained in ``G``, and we only need diagrams without such corrections. These
# are the two-particle irreducible (2PI) diagrams: they stay connected if we cut any two lines.
# Their sum is the Luttinger-Ward functional ``\Phi[G]`` [Luttinger1960, Cornwall1974](@cite).
#
# ## Vacuum diagrams
#
# We take ``\phi^4`` theory, as on the page [Feynman diagrams](phi_four_topologies.md). The
# diagrams of ``\Phi[G]`` have no external points, so all their vertices have four lines. If a
# diagram stays connected after cutting any two lines, at least three cuts are needed to split
# it. We ask for this with `min_edge_connectivity=3`.

using GraphCombinations, DataFrames

vacuum(k) = DegreeHistogram([0, 0, 0, k])
irreducible = [generate_graphs(vacuum(k); min_edge_connectivity=3) for k in 1:6]

DataFrame(;
    vertices=1:6,
    connected=[length(generate_graphs(vacuum(k))) for k in 1:6],
    irreducible=length.(irreducible),
)

# With six vertices only 11 of the 97 connected diagrams are left. These are the irreducible
# diagrams with up to four vertices, drawn with a small helper for these pages:

include(joinpath(pkgdir(GraphCombinations), "examples", "utils", "draw_graphs.jl"))

small = [r.graph for diagrams in irreducible[1:4] for r in diagrams]
draw_graphs(
    small;
    titles=["S = $(symmetry_factor(g))" for g in small],
    positions=[on_circle(num_vertices(g)) for g in small],
)

# ``S`` is the symmetry factor of the diagram.
#
# ## Self-energy diagrams
#
# The self-energy follows from ``\Phi[G]`` by taking the derivative with respect to ``G``. For the
# diagrams this means that we cut one line, and the two loose ends become the external points.
#
# Many lines of a diagram are equivalent, and cutting equivalent lines gives the same result.
# [`edge_orbits`](@ref) collects the equivalent lines in groups, so we only cut the first line
# of each group. We give the two loose ends the colors 2 and 3, because they are distinct.

function cut_line(g::ColoredGraph, (u, v))
    lines = [a => b for (a, b) in expanded_edges(g)]
    deleteat!(lines, findfirst(==(u => v), lines))
    n = num_vertices(g)
    colors = [fill(1, n); 2; 3]
    return canonical_form(ColoredGraph(colors, [lines; u => n + 1; v => n + 2]))
end

self_energy = map(1:4) do k
    return unique(
        cut_line(r.graph, first(group)) for r in irreducible[k] for
        group in edge_orbits(r.graph)
    )
end

DataFrame(;
    vertices=1:4,
    diagrams=length.(self_energy),
    symmetry_factors=[Int.(symmetry_factor.(diagrams)) for diagrams in self_energy],
)

# The first two rows are the well-known tadpole diagram, with ``S = 2``, and the sunset diagram,
# with ``S = 6``.

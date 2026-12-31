# # Using symmetry to simplify optimization problems
#
# If a problem is symmetric, how much smaller can we make it?
#
# Many optimization problems do not change when we exchange some of their variables. A solver that
# does not know this does the same work several times. To find the symmetries we write the problem
# as a graph and compute its automorphism group. This page shows two examples.
#
# ## A matrix problem with one unknown
#
# The Lovász number ``\vartheta`` of a graph is an upper bound for its largest independent set, that
# is, for the number of vertices we can choose such that no two of them are connected. It is the
# solution of an optimization problem over ``n \times n`` matrices ``X``,
#
# ```math
# \vartheta = \max_X \sum_{ij} X_{ij} ,
# ```
#
# where ``X`` has no negative eigenvalues, its trace is 1, and ``X_{ij} = 0`` if ``i`` and ``j`` are
# connected.
#
# We look at two graphs, a ring of five vertices and the Petersen graph.

using GraphCombinations, Graphs, DataFrames, LinearAlgebra, Random

include(joinpath(pkgdir(GraphCombinations), "examples", "utils", "draw_graphs.jl"))

graphs = [cycle_graph(5), smallgraph(:petersen)]
draw_graphs(
    graphs;
    titles=["ring of 5", "Petersen"],
    positions=[on_circle(5), [on_circle(5); 0.5 * on_circle(5)]],
)

# If the graph is symmetric, we can average any solution over all symmetries and get a solution
# that is just as good [Gatermann2004](@cite). So it is enough to look at matrices that do not
# change under the symmetries. [`project_invariant`](@ref) computes this average. We apply it to a
# matrix with random entries, and count how many different values are left.

function average_over_symmetries(g)
    random_matrix = rand(Xoshiro(1), 1:1000, nv(g), nv(g))
    return project_invariant(automorphism_group(g), Rational.(random_matrix))
end

DataFrame(;
    graph=["ring of 5", "Petersen"],
    entries=[nv(g)^2 for g in graphs],
    different_values=[length(unique(average_over_symmetries(g))) for g in graphs],
)

# Only three values are left. They belong to the diagonal, to the connected pairs, and to the
# pairs that are not connected. The conditions fix two of them: the diagonal entries are ``1/n``
# because the trace is 1, and the entries of connected pairs are 0. The only unknown is the value
# ``x`` for the pairs that are not connected,
#
# ```math
# X = \frac{1}{n} I + x N ,
# ```
#
# where ``I`` is the identity matrix, and ``N_{ij} = 1`` for these pairs and 0 otherwise. The sum of all entries grows with ``x``, so
# we take the largest ``x`` for which no eigenvalue of ``X`` is negative. If ``\lambda`` is the lowest
# eigenvalue of ``N``, this is ``x = -1 / (n \lambda)``.

function lovasz_number(g)
    n = nv(g)
    N = Matrix(adjacency_matrix(complement(g)))
    x = -1 / (n * eigmin(N))
    return 1 + x * sum(N)
end

DataFrame(;
    graph=["ring of 5", "Petersen"], lovasz_number=[lovasz_number(g) for g in graphs]
)

# These are the known values ``\sqrt{5}`` and 4. An optimization over a matrix has become a single
# eigenvalue. Note that the function `lovasz_number` is only valid for graphs with three
# different values, as in the table above.
#
# ## A logic problem
#
# The second example is a puzzle for a computer: can we put four pigeons into three holes, with at
# most one pigeon in each hole? The answer is clearly no. A solver that does not see that all
# pigeons are the same has to try them one by one.
#
# We write the problem as a list of conditions on variables that are true or false. The variable
# ``x_{ph}`` says that pigeon ``p`` sits in hole ``h``. A positive number in a condition stands for a
# variable, and a negative number for its negation. In each condition, at least one entry must be
# true.

variable(p, h) = 3 * (p - 1) + h

has_a_hole = [[variable(p, h) for h in 1:3] for p in 1:4]
no_sharing = [
    [-variable(p1, h), -variable(p2, h)] for h in 1:3 for p1 in 1:4 for p2 in (p1 + 1):4
]
conditions = [has_a_hole; no_sharing]
length(conditions)

# In the graph of this problem each variable has two vertices, one for the variable and one for
# its negation, with an edge between them. Each condition is also a vertex, connected to its
# entries. We give the two kinds of edges different colors, so that they cannot be confused
# [Devriendt2016](@cite).

function condition_graph(variables, conditions)
    entry_vertex(entry) = entry > 0 ? entry : variables - entry
    colors = [fill(1, 2 * variables); fill(2, length(conditions))]
    edges = [(v, variables + v, 1) for v in 1:variables]
    for (i, condition) in enumerate(conditions), entry in condition
        push!(edges, (entry_vertex(entry), 2 * variables + i, 2))
    end
    return ColoredGraph(colors, edges)
end

symmetries = automorphism_group(condition_graph(12, conditions))
group_order(symmetries)

# This is what we expect: the four pigeons can be exchanged in ``4! = 24`` ways and the three holes
# in ``3! = 6`` ways, which gives ``24 \cdot 6 = 144``.
#
# A solver does not need all 144 symmetries. A few [`generators`](@ref) are enough to build all the
# others, and for each of them the solver can add a condition that rules out equivalent
# solutions.

num_generators(symmetries)

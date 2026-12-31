# # Symmetries of quantum error-correcting codes
#
# In how many ways can we rearrange the qubits of a code without changing the code?
#
# A quantum error-correcting code stores a few logical qubits in many physical qubits. Errors are
# found by measuring checks, each of which involves a few of the qubits. If we permute the qubits
# and get the same checks back, the code is unchanged. Such a permutation can still act on the
# logical qubits, and then it is a logical gate that needs nothing but relabeling the qubits
# [Breuckmann2024](@cite).
#
# ## A code as a graph
#
# We look at codes with two types of checks, called ``X`` and ``Z``. Each type is given by a matrix
# with one row per check and one column per qubit. An entry is 1 if the check involves the
# qubit.
#
# We turn this into a graph with one vertex per qubit and one vertex per check, and connect each
# check to its qubits. The colors make sure that a qubit is never exchanged with a check, or an
# ``X`` check with a ``Z`` check. The symmetries of the code are then the automorphisms of this
# graph.

using GraphCombinations, DataFrames

function check_graph(HX, HZ)
    H = [HX; HZ]
    checks, n = size(H)
    colors = [fill(1, n); fill(2, size(HX, 1)); fill(3, size(HZ, 1))]
    edges = [q => n + c for c in 1:checks for q in 1:n if H[c, q] == 1]
    return ColoredGraph(colors, edges)
end

symmetries(HX, HZ) = group_order(automorphism_group(check_graph(HX, HZ)))
nothing #hide

# ## The Steane code
#
# The Steane code has 7 qubits and stores one logical qubit. It has three checks of each type,
# and both types have the same matrix.

H = [
    0 0 0 1 1 1 1
    0 1 1 0 0 1 1
    1 0 1 0 1 0 1
]

include(joinpath(pkgdir(GraphCombinations), "examples", "utils", "draw_graphs.jl"))

in_a_row(n, height) = [Point2f(i - (n + 1) / 2, height) for i in 1:n]
draw_graphs(
    [check_graph(H, H)];
    titles=["Steane code"],
    positions=[[in_a_row(7, 0); 2 * in_a_row(3, 0.8); 2 * in_a_row(3, -0.8)]],
    external=7,
)

# The qubits are drawn in orange. The ``X`` checks are above them and the ``Z`` checks below. How
# many symmetries does this graph have?

symmetries(H, H)

# We find only 6 symmetries, but the Steane code is known to have 168. The reason is that the
# three checks are a choice. The product of two checks is also a check, and we could have picked
# other ones to describe the same code. A permutation that turns our three checks into three
# other valid ones is not seen by the graph.
#
# To fix this we include all products of the checks. In terms of the matrix, these are all sums
# of rows modulo 2.

row_sums = [
    mod.(a * H[1, :] + b * H[2, :] + c * H[3, :], 2) for a in 0:1, b in 0:1, c in 0:1
]
H_all = stack(filter(!iszero, vec(row_sums)); dims=1)
symmetries(H_all, H_all)

# Now we find all 168 symmetries.
#
# ## Bivariate bicycle codes
#
# Larger codes have far too many products to include all of them. We can still find the
# symmetries of a given set of checks. This is useful if the checks are the ones that are
# measured in practice.
#
# As an example we take two of the bivariate bicycle codes [Bravyi2024](@cite). Their qubits are
# arranged on two periodic grids of size ``l \times m``. Each check involves three qubits of each
# grid, at fixed distances from the position of the check.

function shifts(l, m, distances)
    M = zeros(Int, l * m, l * m)
    site(x, y) = mod(x, l) * m + mod(y, m) + 1
    for x in 0:(l - 1), y in 0:(m - 1), (dx, dy) in distances
        M[site(x, y), site(x + dx, y + dy)] = 1
    end
    return M
end

function bicycle_code(l, m)
    A = shifts(l, m, [(3, 0), (0, 1), (0, 2)])
    B = shifts(l, m, [(0, 3), (1, 0), (2, 0)])
    return [A B], [B' A']
end

codes = [(6, 6), (12, 6)]
DataFrame(;
    grid=["$l x $m" for (l, m) in codes],
    qubits=[2 * l * m for (l, m) in codes],
    shifts=[l * m for (l, m) in codes],
    symmetries=[symmetries(bicycle_code(l, m)...) for (l, m) in codes],
)

# We know some of these symmetries in advance: we can shift the whole grid, in ``l \cdot m`` ways.
# The code with 144 qubits, known as the gross code, has twice as many symmetries as shifts.
# The smaller code has twelve times as many.
#
# ## Exchanging the two types of checks
#
# Some codes also allow us to exchange the ``X`` checks with the ``Z`` checks. Together with a
# Hadamard gate on every qubit this again gives a logical gate.
#
# To find these symmetries we give both types the same color. The types must still not mix, so we
# add two more vertices. One is connected to all ``X`` checks and the other one to all ``Z``
# checks. Now the types can only be exchanged as a whole.

function check_graph_with_exchange(HX, HZ)
    H = [HX; HZ]
    checks, n = size(H)
    colors = [fill(1, n); fill(2, checks); 3; 3]
    edges = [q => n + c for c in 1:checks for q in 1:n if H[c, q] == 1]
    types = [n + c => n + checks + (c <= size(HX, 1) ? 1 : 2) for c in 1:checks]
    return ColoredGraph(colors, [edges; types])
end

function symmetries_with_exchange(HX, HZ)
    return group_order(automorphism_group(check_graph_with_exchange(HX, HZ)))
end

all_codes = [(H_all, H_all), bicycle_code(6, 6), bicycle_code(12, 6)]
DataFrame(;
    code=["Steane", "bicycle, 72 qubits", "bicycle, 144 qubits"],
    without_exchange=[symmetries(HX, HZ) for (HX, HZ) in all_codes],
    with_exchange=[symmetries_with_exchange(HX, HZ) for (HX, HZ) in all_codes],
)

# The number doubles for all three codes, so each of them allows the exchange.
#
# The permutations themselves are available as [`generators`](@ref) of the automorphism group.
# The first ``n`` entries of a generator tell where each qubit goes.

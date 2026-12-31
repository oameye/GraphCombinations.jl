# # Fermions on the Keldysh contour
#
# Which diagrams of a fermionic theory vanish, and what is the sign of the others?
#
# Fermionic diagrams differ from those of a real scalar field in two ways. Their lines have a
# direction, which we draw from ``\psi`` to ``\bar\psi``, and exchanging two fermions changes the
# sign. Out of equilibrium there is a third point: some diagrams vanish because of causality.
#
# ## Signs
#
# We start with two vertices that each have one ``\psi`` and one ``\bar\psi``. In
# [`PortMatching`](@ref) we give a matrix with the number of ``\psi`` at each vertex, and another
# one with the number of ``\bar\psi``. There is one row per vertex, and one column per kind of
# field. The transport [`MatchingSigns`](@ref GraphCombinations.MatchingSigns) gives each diagram its sign.

using GraphCombinations, DataFrames
using GraphCombinations: MatchingSigns, PrunedMatchingSigns, port_edges

density = PortMatching([1; 1;;], [1; 1;;])
diagrams = generate_graphs(
    density; connectivity=AnyConnectivity, transport=MatchingSigns(density)
)

include(joinpath(pkgdir(GraphCombinations), "examples", "utils", "draw_graphs.jl"))

draw_graphs([r.graph for r in diagrams]; titles=["weight $(r.weight)" for r in diagrams])

# In one diagram each vertex is connected to itself, which gives two closed loops. In the other
# one the lines go from vertex 1 to vertex 2 and back, which is a single loop. The two diagrams
# differ by the exchange of two fermions, so they have opposite signs.
#
# Now take one vertex with two identical ``\psi`` and two identical ``\bar\psi``. Without signs
# there is one diagram. With signs it cancels, because we can exchange the two identical fields:

pair = PortMatching([2;;], [2;;])

(;
    without_signs=length(generate_graphs(pair)),
    with_signs=length(generate_graphs(pair; transport=MatchingSigns(pair))),
)

# This is the Pauli principle.
#
# ## Fields on the Keldysh contour
#
# On the Keldysh contour every field has two components, called classical (``c``) and quantum
# (``q``). There are three propagators between them. The Keldysh propagator ``G^K`` connects
# ``\psi_c`` to ``\bar\psi_c``, the retarded propagator ``G^R`` connects ``\psi_c`` to
# ``\bar\psi_q``, and the advanced propagator ``G^A`` connects ``\psi_q`` to ``\bar\psi_c``. There is
# no propagator between two quantum fields.
#
# As an example we take the Hubbard interaction, where fermions with spin up interact with
# fermions with spin down. It has several terms on the Keldysh contour. We compute the
# contribution to ``G^R_\uparrow`` in which the term
# ``\bar\psi_{q\uparrow} \psi_{c\uparrow} \bar\psi_{c\downarrow} \psi_{c\downarrow}`` appears twice and the
# term ``\bar\psi_{c\uparrow} \psi_{c\uparrow} \bar\psi_{q\downarrow} \psi_{c\downarrow}`` appears once.
#
# The first two vertices are the external points. The other three are the interactions. The two
# equal interactions get the same color, so that they can be exchanged.
# The columns of `psi` are ``\psi_{c\uparrow}`` and ``\psi_{c\downarrow}``. The columns of `psi_bar` are
# ``\bar\psi_{c\uparrow}``, ``\bar\psi_{q\uparrow}``, ``\bar\psi_{c\downarrow}`` and ``\bar\psi_{q\downarrow}``.

psi = [
    1 0
    0 0
    1 1
    1 1
    1 1
]
psi_bar = [
    0 0 0 0
    0 1 0 0
    0 1 1 0
    0 1 1 0
    1 0 0 1
]
colors = [1, 2, 3, 3, 4]
nothing #hide

# A line cannot change the spin. The matrix `allowed` says which ``\psi`` may be connected to
# which ``\bar\psi``, with the same order of the fields as above.

allowed = Bool[
    1 1 0 0
    0 0 1 1
]
hubbard = PortMatching(psi, psi_bar, colors, allowed)
all_diagrams = generate_graphs(hubbard; transport=MatchingSigns(hubbard))
length(all_diagrams)

# ## Causality
#
# The retarded propagator from ``\psi`` at time ``t`` to ``\bar\psi`` at time ``t'`` is only nonzero if
# ``t`` is later than ``t'``. If the retarded lines of a diagram form a closed loop, each time
# would have to be later than the one before it, all the way around. This is impossible, so the
# diagram vanishes.
#
# We could generate all diagrams and remove these afterwards. It is faster to stop as soon as
# such a loop appears, because every diagram with more lines still contains the loop. For this we
# define a rule with the function [`keep`](@ref GraphCombinations.keep). It gets the lines so far and the new line, and
# returns whether we should continue. The new line closes a loop if we can already go from its
# end back to its start.

struct Causal end

is_retarded(line) = line.target_port_color in (2, 4)

function reaches(lines, from, to)
    from == to && return true
    return any(lines) do line
        return is_retarded(line) && line.source == from && reaches(lines, line.target, to)
    end
end

function GraphCombinations.keep(::Causal, state, line)
    is_retarded(line) || return true
    earlier = [l for l in port_edges(state) if l != line]
    return !reaches(earlier, line.target, line.source)
end

transport = PrunedMatchingSigns(hubbard, Causal())
causal_diagrams = generate_graphs(hubbard; transport)
(; all_diagrams=length(all_diagrams), causal_diagrams=length(causal_diagrams))

# Only 12 of the 39 diagrams are left. Each of them has a weight of ``2`` or ``-2``. The factor 2
# comes from exchanging the two equal interactions. The external points are drawn in orange:

draw_graphs(
    [r.graph for r in causal_diagrams];
    titles=["weight $(r.weight)" for r in causal_diagrams],
    external=2,
    columns=4,
)

# The drawings do not show the spin and the kind of each line, so some diagrams look the same. For
# the first diagram these are:

propagator(line) = is_retarded(line) ? "retarded" : "Keldysh"

DataFrame([
    (;
        from=line.source,
        to=line.target,
        spin=line.source_port_color == 1 ? "up" : "down",
        propagator=propagator(line),
    ) for line in first(causal_diagrams).port_edges
])

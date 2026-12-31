# # Isomers and symmetry of molecules
#
# How many different molecules can you build from a given number of carbon and hydrogen atoms?
#
# A molecule can be seen as a graph, with the atoms as vertices and the bonds as edges.
# Molecules with the same atoms but different bonds are called constitutional isomers. Counting
# them means counting graphs, where isomorphic graphs are the same molecule.
#
# A carbon atom always has four bonds and a hydrogen atom has one. It is therefore enough to
# generate the graphs of the carbon atoms, the carbon skeletons, because the hydrogen atoms
# fill up the bonds that are left.

using GraphCombinations, DataFrames

# ## Counting isomers
#
# We start with the alkanes, ``\mathrm{C}_k\mathrm{H}_{2k+2}``. They have only single bonds and
# no rings, so the skeleton is a connected graph with ``k`` vertices and ``k - 1`` edges. No
# carbon atom can have more than four neighbors.

alkanes = [generate_graphs(SimpleGraphs(k; edges=k - 1, max_degree=4)) for k in 1:9]
DataFrame(; formula=["CH4"; ["C$(k)H$(2k + 2)" for k in 2:9]], isomers=length.(alkanes))

# These are the known numbers of alkanes, listed as [A000602](https://oeis.org/A000602) in the
# On-Line Encyclopedia of Integer Sequences.
#
# Other molecules also have double and triple bonds. We treat a double bond as two edges between
# the same two atoms, so we need [`Multigraphs`](@ref) instead of [`SimpleGraphs`](@ref). As an
# example we take ``\mathrm{C}_4\mathrm{H}_6``. Its four carbon atoms have ``4 \cdot 4 = 16`` bond
# ends. Six of them go to hydrogen, and the other ten form five bonds between carbon atoms.

c4h6 = generate_graphs(
    Multigraphs(4; edges=5, max_multiplicity=3, allow_loops=false, max_degree=4)
)
rows = [
    (;
        rings=length(edge_entries(g)) - num_vertices(g) + 1,
        double_bonds=count(e -> e.multiplicity == 2, edge_entries(g)),
        triple_bonds=count(e -> e.multiplicity == 3, edge_entries(g)),
    ) for g in c4h6
]
sort!(DataFrame(rows))

# There are nine isomers. The first four have no ring: the two butynes with a triple bond, and
# the two butadienes with two double bonds. Four others have one ring and one double bond. The
# last one is bicyclobutane, with two rings and only single bonds.
#
# Back to the alkanes. We draw the five skeletons of hexane, ``\mathrm{C}_6\mathrm{H}_{14}``.
# Above each one we write its number of symmetries, which is the number of ways to exchange
# atoms without changing which atoms are bonded. Leaving every atom in place also counts as one.

include(joinpath(pkgdir(GraphCombinations), "examples", "utils", "draw_graphs.jl"))

draw_graphs(
    alkanes[6];
    titles=["$(group_order(automorphism_group(g))) symmetries" for g in alkanes[6]],
)

# ## Symmetries of the full molecule
#
# To get the full molecule we add the hydrogen atoms to the skeleton. Vertices can have a color,
# and only vertices of the same color can be exchanged. We give carbon the color 1 and hydrogen
# the color 2.

function add_hydrogens(g::ColoredGraph)
    n = num_vertices(g)
    deg = zeros(Int, n)
    edges = Pair{Int,Int}[]
    for e in edge_entries(g)
        deg[e.src] += e.multiplicity
        deg[e.dst] += e.multiplicity
        push!(edges, e.src => e.dst)
    end
    colors = fill(1, n)
    for c in 1:n, _ in 1:(4 - deg[c])
        push!(colors, 2)
        push!(edges, c => length(colors))
    end
    return ColoredGraph(colors, edges)
end

methane = add_hydrogens(only(alkanes[1]))
ethane = add_hydrogens(only(alkanes[2]))

DataFrame(;
    molecule=["methane", "ethane"],
    symmetries=[group_order(automorphism_group(g)) for g in (methane, ethane)],
)

# The number for methane is ``4! = 24``, because its four hydrogen atoms can be exchanged in any
# way. For ethane it is ``2 \cdot 3! \cdot 3! = 72``: we can exchange the two carbon atoms, and
# the three hydrogen atoms on each of them.
#
# Note that this is not the symmetry number ``\sigma`` from thermodynamics. That one only counts
# rotations of the molecule in space, which gives 12 for methane and 6 for ethane. The graph
# only knows which atoms are bonded. It also counts mirror images, and exchanges of the
# hydrogen atoms on one carbon atom that no rotation of the whole molecule can do.

# ## Removing a hydrogen atom
#
# When a molecule reacts, it can lose one of its hydrogen atoms. How many different products are
# there? Pentane, ``\mathrm{C}_5\mathrm{H}_{12}``, has twelve hydrogen atoms, but removing one or
# another often gives the same product.
#
# We remove each hydrogen atom in turn and bring the result into its canonical form. Two graphs
# have the same canonical form exactly when they are isomorphic, so we can use it as the key of
# a dictionary and count how often each product appears.

function remove_vertex(g::ColoredGraph, drop::Int)
    cols = vertex_colors(g)
    keep = [v for v in 1:num_vertices(g) if v != drop]
    remap = Dict(old => new for (new, old) in enumerate(keep))
    es = [
        remap[e.src] => remap[e.dst] for
        e in edge_entries(g) if e.src != drop && e.dst != drop
    ]
    return ColoredGraph(cols[keep], es)
end

function count_products(molecule::ColoredGraph)
    counts = Dict{ColoredGraph,Int}()
    for hydrogen in findall(==(2), vertex_colors(molecule))
        product = canonical_form(remove_vertex(molecule, hydrogen))
        counts[product] = get(counts, product, 0) + 1
    end
    return sort!(collect(values(counts)))
end

## From the least to the most symmetric.
pentanes = sort(add_hydrogens.(alkanes[5]); by=g -> group_order(automorphism_group(g)))
DataFrame(;
    molecule=["n-pentane", "isopentane", "neopentane"],
    hydrogens_per_product=count_products.(pentanes),
)

# The straight chain, n-pentane, has three different products, which come from 2, 4 and 6 of its
# hydrogen atoms. In neopentane all twelve hydrogen atoms are equivalent, so there is only one.
#
# ## Searching for a substructure
#
# We can also ask which molecules contain a certain pattern. Among the 35 isomers of nonane,
# ``\mathrm{C}_9\mathrm{H}_{20}``, we look for those with a carbon atom that is bonded to four
# other carbon atoms, and for those with a chain of at least six carbon atoms.

four_neighbors = ColoredGraph(5, [1 => 2, 1 => 3, 1 => 4, 1 => 5])
chain = ColoredGraph(6, [1 => 2, 2 => 3, 3 => 4, 4 => 5, 5 => 6])

(;
    isomers=length(alkanes[9]),
    with_four_neighbors=count(g -> has_embedding(four_neighbors, g), alkanes[9]),
    with_chain=count(g -> has_embedding(chain, g), alkanes[9]),
)

# So 17 of the 35 isomers have such a carbon atom, and 27 have such a chain.
#
# [`has_embedding`](@ref) stops at the first match. To count all matches, use
# [`count_embeddings`](@ref). The section [Subgraph matching](@ref) has more about both.

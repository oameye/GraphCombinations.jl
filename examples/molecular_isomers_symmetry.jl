# # Molecular Isomer Enumeration, Graph Symmetry, and Reaction Deduplication
#
# Constitutional isomers are non-isomorphic colored multigraphs with element-prescribed
# valencies (carbon degree ``\le 4``, hydrogen degree ``1``). This example enumerates hydrocarbon
# isomers natively with [`SimpleGraphs`](@ref), [`Multigraphs`](@ref), and
# [`generate_graphs`](@ref), then carries them into exact automorphism counts via
# [`canonicalize`](@ref) and reaction-network deduplication via [`CanonicalizationWorkspace`](@ref).

using GraphCombinations, Graphs, GraphMakie, CairoMakie
import GraphMakie.NetworkLayout as NL

# ## 1. Alkane (``\mathrm{C}_k\mathrm{H}_{2k+2}``) and Unsaturated (``\mathrm{C}_4\mathrm{H}_6``) Isomers
#
# An alkane carbon skeleton is a connected tree on ``k`` vertices with ``k - 1`` edges and maximum
# degree 4 (remaining valencies attach uniquely to hydrogens). Calling [`SimpleGraphs`](@ref)
# directly reproduces OEIS A000602 (``1, 1, 1, 2, 3, 5, 9, 18, 35``) for ``k = 1, \dots, 9``.

alkanes = [generate_graphs(SimpleGraphs(k; edges=k - 1, max_degree=4)) for k in 1:9]
[(; formula="C$(k)H$(2k + 2)", isomers=length(alkanes[k])) for k in 1:9]

# For ``\mathrm{C}_4\mathrm{H}_6`` (degree of unsaturation 2, so 5 total C-C bonds across rings,
# double bonds, and triple bonds), [`Multigraphs`](@ref) enforces tetravalent carbons, bond
# multiplicity ``\le 3``, and no self-loops in one call, returning all 9 constitutional isomers.

c4h6 = generate_graphs(
    Multigraphs(4; edges=5, max_multiplicity=3, allow_loops=false, max_degree=4)
)
[
    (;
        rings=length(edge_entries(g)) - num_vertices(g) + 1,
        double_bonds=count(e -> e.multiplicity == 2, edge_entries(g)),
        triple_bonds=count(e -> e.multiplicity == 3, edge_entries(g)),
        skeleton_aut=group_order(canonicalize(g)),
    ) for g in c4h6
]

# Plotting the 5 enumerated hexane (``\mathrm{C}_6\mathrm{H}_{14}``) skeletons from `alkanes[6]`
# alongside their exact skeleton automorphism orders ``|\mathrm{Aut}(G)|``:

fig = Figure(; size=(860, 220))
for (idx, g) in enumerate(alkanes[6])
    sg = Graphs.SimpleGraph{Int}(num_vertices(g))
    for e in edge_entries(g)
        Graphs.add_edge!(sg, e.src, e.dst)
    end
    pts = NL.Stress()(sg)
    xs, ys = [p[1] for p in pts], [p[2] for p in pts]
    half = max(maximum(xs) - minimum(xs), maximum(ys) - minimum(ys), 1.0) * 0.65
    cx, cy = (minimum(xs) + maximum(xs)) / 2, (minimum(ys) + maximum(ys)) / 2
    ax = Axis(
        fig[1, idx];
        title="|Aut| = $(group_order(canonicalize(g)))",
        titlesize=12,
        aspect=DataAspect(),
    )
    graphplot!(
        ax,
        sg;
        layout=_ -> pts,
        node_size=14,
        node_color=RGBf(0.0, 0.45, 0.70),
        edge_color=RGBf(0.25, 0.28, 0.32),
        edge_width=2.2,
    )
    limits!(ax, cx - half, cx + half, cy - half, cy + half)
    hidedecorations!(ax)
    hidespines!(ax)
end
Label(fig[0, 1:5], "All 5 Hexane (C₆H₁₄) Carbon Skeletons and |Aut(G)|"; fontsize=13)
fig

# ## 2. Graph Automorphism Order vs. 3D Rotational Symmetry Number
#
# Attaching ``4 - d_v`` hydrogen vertices (color 2) to each carbon (color 1) converts any
# enumerated skeleton into its full molecular graph. The graph automorphism order
# ``|\mathrm{Aut}(G)|`` from [`group_order`](@ref) is strictly larger than the 3D rigid-rotor
# rotational symmetry number ``\sigma`` used in statistical mechanics because ``|\mathrm{Aut}(G)|``
# also counts improper reflections and independent internal methyl-hydrogen permutations (e.g.,
# methane ``|\mathrm{Aut}| = 4! = 24`` vs. ``\sigma = 12``; ethane ``|\mathrm{Aut}| = 2 \cdot (3!)^2
# = 72`` vs. staggered ``\sigma = 6``; neopentane ``|\mathrm{Aut}| = 4! \cdot (3!)^4 = 31{,}104``
# vs. rigid ``\sigma = 12``).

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

## Sort the three enumerated pentanes by full |Aut(G)|: n-pentane, isopentane, neopentane
pentane_mols = sort(add_hydrogens.(alkanes[5]); by=g -> group_order(canonicalize(g)))
[
    (;
        molecule=name,
        atoms=num_vertices(mol),
        aut_order=group_order(canonicalize(mol)),
        rotational_sigma=sigma,
    ) for (name, mol, sigma) in (
        ("CH4 (methane)", add_hydrogens(alkanes[1][1]), 12),
        ("C2H6 (ethane)", add_hydrogens(alkanes[2][1]), 6),
        ("C(CH3)4 (neopentane)", pentane_mols[3], 12),
    )
]

# ## 3. Reaction-Network H-Abstraction Deduplication
#
# Reusing a single [`CanonicalizationWorkspace`](@ref) with [`canonicalize!`](@ref) and
# [`canonical_form`](@ref), we abstract each of the 12 hydrogens (color 2) from all three
# enumerated pentanes in `pentane_mols` to recover their distinct radical counts and exact
# reaction-path degeneracies (`[2, 4, 6]` for n-pentane, `[1, 2, 3, 6]` for isopentane, and
# `[12]` for neopentane).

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

ws = CanonicalizationWorkspace()
[
    let counts = Dict{ColoredGraph,Int}()
        ## Hydrogens carry vertex color 2 from add_hydrogens
        for h in findall(==(2), vertex_colors(mol))
            rad = remove_vertex(mol, h)
            canon = canonical_form(rad, canonicalize!(ws, rad))
            counts[canon] = get(counts, canon, 0) + 1
        end
        (;
            parent=name,
            parent_aut=group_order(canonicalize!(ws, mol)),
            unique_radicals=length(counts),
            path_degeneracies=sort!(collect(values(counts))),
        )
    end for (name, mol) in zip(("n-pentane", "isopentane", "neopentane"), pentane_mols)
]

# ## 4. Substructure Screening Across Enumerated Isomers
#
# Exact subgraph matching (see [Subgraph matching](@ref)) screens all 35 nonane
# (``\mathrm{C}_9\mathrm{H}_{20}``) carbon skeletons in `alkanes[9]` for branching motifs
# such as a quaternary carbon center (star ``K_{1,4}``) or a 6-carbon backbone chain using
# [`has_embedding`](@ref) and [`count_embeddings`](@ref) with `induced=false`:

quat = ColoredGraph(5, [1 => 2, 1 => 3, 1 => 4, 1 => 5])
chain6 = ColoredGraph(6, [1 => 2, 2 => 3, 3 => 4, 4 => 5, 5 => 6])

(
    nonane_isomers=length(alkanes[9]),
    with_quaternary_carbon=count(g -> has_embedding(quat, g; induced=false), alkanes[9]),
    total_quaternary_centers=sum(g -> count_embeddings(quat, g; induced=false), alkanes[9]),
    with_six_carbon_chain=count(g -> has_embedding(chain6, g; induced=false), alkanes[9]),
)

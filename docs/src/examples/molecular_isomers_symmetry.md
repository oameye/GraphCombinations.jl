```@meta
EditURL = "../../../examples/molecular_isomers_symmetry.jl"
```

# Molecular Isomer Enumeration, Symmetry Numbers, and Reaction Deduplication

Constitutional isomers of a molecular formula are non-isomorphic colored multigraphs with
element-prescribed valencies (carbon degree 4, oxygen degree 2, hydrogen degree 1). This
example uses [`DegreeSequence`](@ref), [`generate_graphs`](@ref), and [`canonicalize`](@ref)
to enumerate alkane, alcohol/ether, and unsaturated hydrocarbon isomers, compute
statistical-mechanics symmetry numbers, and deduplicate a reaction network.

````@example molecular_isomers_symmetry
using GraphCombinations, Graphs, GraphMakie, CairoMakie
import GraphMakie.NetworkLayout as NL
````

## 1. Alkane Constitutional Isomers $\mathrm{C}_k\mathrm{H}_{2k+2}$ (OEIS A000602)

In a saturated acyclic hydrocarbon $\mathrm{C}_k\mathrm{H}_{2k+2}$, the $k$ carbon atoms
form a connected simple tree with $k - 1$ C-C bonds and vertex degrees $d_v \in \{1, 2, 3, 4\}$
satisfying $\sum_{v=1}^k d_v = 2(k - 1)$ (each carbon's remaining $4 - d_v$ valencies attach
uniquely to hydrogen atoms). Enumerating all non-increasing carbon degree sequences with
`DegreeSequence` reproduces OEIS A000602 ($1, 1, 1, 2, 3, 5, 9$ for $k = 1, \dots, 7$).

````@example molecular_isomers_symmetry
function is_simple(g::ColoredGraph)
    return all(e -> e.src != e.dst && e.multiplicity == 1, edge_entries(g))
end

function degree_partitions(n::Int, target_sum::Int, max_deg::Int)
    seqs = Vector{Int}[]
    cur = Int[]
    function backtrack(rem_v::Int, rem_s::Int, cap::Int)
        if rem_v == 0
            rem_s == 0 && push!(seqs, copy(cur))
            return nothing
        end
        lo = max(1, rem_s - (rem_v - 1) * cap)
        hi = min(cap, rem_s - (rem_v - 1))
        for d in lo:hi
            push!(cur, d)
            backtrack(rem_v - 1, rem_s - d, d)
            pop!(cur)
        end
    end
    backtrack(n, target_sum, max_deg)
    return seqs
end

function alkane_isomers(k::Int)
    k == 1 && return [ColoredGraph(1, Pair{Int,Int}[])]
    isomers = ColoredGraph[]
    for d in degree_partitions(k, 2 * (k - 1), 4)
        for r in generate_graphs(DegreeSequence(d), Connected)
            is_simple(r.graph) && push!(isomers, r.graph)
        end
    end
    return isomers
end

alkane_counts = [length(alkane_isomers(k)) for k in 1:7]
@assert alkane_counts == [1, 1, 1, 2, 3, 5, 9]
[(; formula="C$(k)H$(2k + 2)", isomers=alkane_counts[k]) for k in 1:7]
````

## 2. Heteroatom Isomers: $\mathrm{C}_4\mathrm{H}_{10}\mathrm{O}$

Adding a divalent oxygen atom (color 2, heavy-atom degree $d_{\mathrm{O}} \in \{1, 2\}$)
alongside 4 carbons (color 1, $d_{\mathrm{C}} \in \{1, \dots, 4\}$) with total heavy-atom
degree sum $2(5 - 1) = 8$ yields all 7 constitutional isomers of $\mathrm{C}_4\mathrm{H}_{10}\mathrm{O}$:
4 butanols ($d_{\mathrm{O}} = 1$, an -OH hydroxyl group) and 3 ethers ($d_{\mathrm{O}} = 2$,
a C-O-C bridge).

````@example molecular_isomers_symmetry
c4h10o_isomers = NamedTuple[]
for dO in 1:2
    for dC in degree_partitions(4, 8 - dO, 4)
        p = DegreeSequence(vcat(dC, [dO]), [1, 1, 1, 1, 2])
        for r in generate_graphs(p, Connected)
            is_simple(r.graph) || continue
            kind = dO == 1 ? :alcohol : :ether
            push!(c4h10o_isomers, (; kind, graph=r.graph))
        end
    end
end
@assert length(c4h10o_isomers) == 7
@assert count(x -> x.kind == :alcohol, c4h10o_isomers) == 4
@assert count(x -> x.kind == :ether, c4h10o_isomers) == 3

(;
    total=length(c4h10o_isomers),
    alcohols=count(x -> x.kind == :alcohol, c4h10o_isomers),
    ethers=count(x -> x.kind == :ether, c4h10o_isomers),
)
````

## 3. Unsaturated Isomers with Multiple Bonds: $\mathrm{C}_4\mathrm{H}_6$

$\mathrm{C}_4\mathrm{H}_6$ has degree of unsaturation $2$, meaning its 4
carbons share 5 carbon-carbon bonds (heavy-atom degree sum $10$) distributed among rings,
double bonds (edge multiplicity 2), and triple bonds (edge multiplicity 3). Because
`DegreeSequence` enumerates multigraphs natively, we simply filter out self-loops and
quadruple bonds (`multiplicity > 3`) to obtain all 9 constitutional isomers of
$\mathrm{C}_4\mathrm{H}_6$.

````@example molecular_isomers_symmetry
c4h6_isomers = NamedTuple[]
for dC in degree_partitions(4, 10, 4)
    for r in generate_graphs(DegreeSequence(dC), Connected)
        entries = edge_entries(r.graph)
        any(e -> e.src == e.dst || e.multiplicity > 3, entries) && continue
        n_double = count(e -> e.multiplicity == 2, entries)
        n_triple = count(e -> e.multiplicity == 3, entries)
        n_simple_edges = length(entries)
        n_rings = n_simple_edges - num_vertices(r.graph) + 1
        push!(
            c4h6_isomers,
            (; rings=n_rings, double_bonds=n_double, triple_bonds=n_triple, graph=r.graph),
        )
    end
end
@assert length(c4h6_isomers) == 9
````

We plot all 9 carbon skeletons of $\mathrm{C}_4\mathrm{H}_6$ with `GraphMakie`, curving
double and triple bonds apart.

````@example molecular_isomers_symmetry
struct MolDrawable <: Graphs.AbstractGraph{Int}
    n::Int
    edges::Vector{Graphs.SimpleEdge{Int}}
end
function MolDrawable(g::ColoredGraph)
    es = [
        Graphs.SimpleEdge(e.src, e.dst) for e in edge_entries(g) for _ in 1:e.multiplicity
    ]
    return MolDrawable(num_vertices(g), es)
end
Graphs.nv(g::MolDrawable) = g.n
Graphs.ne(g::MolDrawable) = length(g.edges)
Graphs.vertices(g::MolDrawable) = Base.OneTo(g.n)
Graphs.edges(g::MolDrawable) = g.edges
Graphs.edgetype(::MolDrawable) = Graphs.SimpleEdge{Int}
Graphs.is_directed(::Type{MolDrawable}) = false
Graphs.has_vertex(g::MolDrawable, v::Integer) = 1 <= v <= g.n
function Graphs.has_edge(g::MolDrawable, u::Integer, v::Integer)
    return any(e -> (e.src, e.dst) in ((u, v), (v, u)), g.edges)
end
function Graphs.outneighbors(g::MolDrawable, v::Integer)
    return unique!([e.src == v ? e.dst : e.src for e in g.edges if v in (e.src, e.dst)])
end
Graphs.inneighbors(g::MolDrawable, v::Integer) = Graphs.outneighbors(g, v)

function bond_curves(g::ColoredGraph; inc=0.18)
    d = Float64[]
    for e in edge_entries(g)
        if e.multiplicity == 1
            push!(d, 0.0)
        else
            append!(
                d,
                range(
                    -inc * (e.multiplicity - 1) / 2,
                    inc * (e.multiplicity - 1) / 2;
                    length=e.multiplicity,
                ),
            )
        end
    end
    return d
end

fig = Figure(; size=(780, 760))
Label(
    fig[0, 1:3],
    "All 9 Constitutional Carbon Skeletons of C₄H₆ (Rings, Double & Triple Bonds)";
    fontsize=14,
    font=:bold,
)
for (idx, item) in enumerate(c4h6_isomers)
    row, col = divrem(idx - 1, 3) .+ 1
    title = "R=$(item.rings), DB=$(item.double_bonds), TB=$(item.triple_bonds)"
    ax = Axis(fig[row, col]; title=title, titlesize=12.5)
    dg = MolDrawable(item.graph)
    pts = Point2f.(NL.Stress()(dg))
    graphplot!(
        ax,
        dg;
        layout=Returns(pts),
        curve_distance=bond_curves(item.graph),
        curve_distance_usage=true,
        node_size=14,
        node_color=RGBf(0.0, 0.45, 0.70),
        edge_color=RGBf(0.22, 0.24, 0.28),
        edge_width=2.0,
    )
    xs = first.(pts)
    ys = last.(pts)
    span = max(maximum(xs) - minimum(xs), maximum(ys) - minimum(ys), 1.0)
    xm = 0.5 * (minimum(xs) + maximum(xs))
    ym = 0.5 * (minimum(ys) + maximum(ys))
    xlims!(ax, xm - 0.70 * span, xm + 0.70 * span)
    ylims!(ax, ym - 0.70 * span, ym + 0.70 * span)
    hidedecorations!(ax)
    hidespines!(ax)
    ax.aspect = DataAspect()
end
colgap!(fig.layout, 12)
rowgap!(fig.layout, 12)
fig
````

## 4. Statistical-Mechanics Symmetry Numbers

In statistical mechanics, the rotational partition function $q_{\mathrm{rot}}$ is inversely
proportional to the symmetry number $\sigma$, and exact molecular-graph automorphism group
orders `group_order(canonicalize(g))` encode both rigid rotational symmetries and internal
methyl/hydrogen permutation symmetries. Below we evaluate exact graph automorphism orders
for methane ($\mathrm{CH}_4$), ethane ($\mathrm{C}_2\mathrm{H}_6$), benzene
($\mathrm{C}_6\mathrm{H}_6$), and neopentane ($\mathrm{C}(\mathrm{CH}_3)_4$), using colors
`1 = C`, `2 = H`.

Methane: 1 C + 4 H -> |Aut| = 4! = 24 (full T_d + reflections; rotational sigma = 12)

````@example molecular_isomers_symmetry
methane = ColoredGraph([1, 2, 2, 2, 2], [1 => 2, 1 => 3, 1 => 4, 1 => 5])
````

Ethane: 2 C + 6 H -> |Aut| = 2 * (3!)^2 = 72

````@example molecular_isomers_symmetry
ethane = ColoredGraph(
    [1, 1, 2, 2, 2, 2, 2, 2], [1 => 2, 1 => 3, 1 => 4, 1 => 5, 2 => 6, 2 => 7, 2 => 8]
)
````

Benzene: 6 C ring + 6 H -> |Aut| = |D_6| = 12 (rotational sigma = 12)

````@example molecular_isomers_symmetry
benzene = ColoredGraph(
    vcat(fill(1, 6), fill(2, 6)),
    vcat([i => mod1(i + 1, 6) for i in 1:6], [i => 6 + i for i in 1:6]),
)
````

Neopentane C(CH_3)_4: 1 central C + 4 methyl C + 12 H -> |Aut| = 4! * (3!)^4 = 31104

````@example molecular_isomers_symmetry
neo_edges = Pair{Int,Int}[]
for m in 1:4
    push!(neo_edges, 1 => 1 + m)
    for h in 1:3
        push!(neo_edges, (1 + m) => (5 + 3 * (m - 1) + h))
    end
end
neopentane = ColoredGraph(vcat(fill(1, 5), fill(2, 12)), neo_edges)

sym_numbers = [
    (; molecule="CH4", aut_order=group_order(canonicalize(methane))),
    (; molecule="C2H6", aut_order=group_order(canonicalize(ethane))),
    (; molecule="C6H6", aut_order=group_order(canonicalize(benzene))),
    (; molecule="C(CH3)4", aut_order=group_order(canonicalize(neopentane))),
]
@assert [x.aut_order for x in sym_numbers] == BigInt[24, 72, 12, 31104]
sym_numbers
````

## 5. Ethanol Reaction-Network Deduplication

Automated reaction-network generators enumerate elementary bond-breaking steps across every
atom and then deduplicate chemically identical intermediates. Using a single reusable
[`CanonicalizationWorkspace`](@ref), we abstract each of the 6 hydrogen atoms of ethanol
($\mathrm{CH}_3\mathrm{CH}_2\mathrm{OH}$, colors `1 = C`, `2 = O`, `3 = H`) and group the
resulting radical graphs by [`canonical_form`](@ref).

````@example molecular_isomers_symmetry
ethanol_colors = [1, 1, 2, 3, 3, 3, 3, 3, 3]
````

Atoms: 1=C(methyl), 2=C(methylene), 3=O, 4..6=H on C1, 7..8=H on C2, 9=H on O

````@example molecular_isomers_symmetry
ethanol_edges = [1 => 2, 2 => 3, 1 => 4, 1 => 5, 1 => 6, 2 => 7, 2 => 8, 3 => 9]

function remove_atom(colors::Vector{Int}, edges::Vector{Pair{Int,Int}}, drop::Int)
    keep_idx = [i for i in eachindex(colors) if i != drop]
    remap = Dict(old => new for (new, old) in enumerate(keep_idx))
    new_edges = [remap[u] => remap[v] for (u, v) in edges if u != drop && v != drop]
    return ColoredGraph(colors[keep_idx], new_edges)
end

ws = CanonicalizationWorkspace()
radical_counts = Dict{ColoredGraph,Int}()
for h_atom in 4:9
    rad = remove_atom(ethanol_colors, ethanol_edges, h_atom)
    canon = canonical_form(rad, canonicalize!(ws, rad))
    radical_counts[canon] = get(radical_counts, canon, 0) + 1
end
````

The 6 H-abstraction pathways collapse to exactly 3 distinct radical species with exact
path degeneracies $(1, 2, 3)$ corresponding to $\mathrm{CH}_3\mathrm{CH}_2\mathrm{O}^\bullet$
(1), $\mathrm{CH}_3\dot{\mathrm{C}}\mathrm{HOH}$ (2), and
$\dot{\mathrm{C}}\mathrm{H}_2\mathrm{CH}_2\mathrm{OH}$ (3).

````@example molecular_isomers_symmetry
degeneracies = sort!(collect(values(radical_counts)))
@assert length(radical_counts) == 3
@assert degeneracies == [1, 2, 3]
(;
    pathways_enumerated=6,
    unique_radicals=length(radical_counts),
    path_degeneracies=degeneracies,
)
````

---

*This page was generated using [Literate.jl](https://github.com/fredrikekre/Literate.jl).*


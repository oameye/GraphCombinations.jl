```@meta
EditURL = "../../../examples/keldysh_fermionic_diagrams.jl"
```

# 2PI Vacuum Diagrams and Causal Keldysh Fermions

Perturbative many-body quantum field theory tames the factorial growth of Wick
contractions by collapsing vacuum graphs into two-particle-irreducible (2PI) skeletons
for the Luttinger-Ward functional $\Phi[G]$ [Luttinger1960, Cornwall1974](@cite), and by
enforcing Grassmann antisymmetry and real-time causality on directed fermionic diagrams.

## 1. 2PI Luttinger-Ward Topologies and Self-Energy Cuts

A $\phi^4$ vacuum diagram with $k$ quartic vertices has $2k$ propagators and $L = k + 1$
loops. Passing `min_edge_connectivity=3` to [`generate_graphs`](@ref) activates McKay's
canonical construction path [McKay1998](@cite) with monotone 3-edge-connectivity pruning.
Because every vertex has even degree $4$, connected and 1PI counts coincide; imposing 2PI
connectivity collapses $187$ total ($97$ connected) topologies at $7$ loops to $11$ skeletons.

````@example keldysh_fermionic_diagrams
using GraphCombinations, CairoMakie
import GraphCombinations as GC

phi_terms = Tuple{ColoredGraph,Rational{BigInt}}[]
lw_table = map(1:6) do k
    p = DegreeHistogram([0, 0, 0, k])
    all_vac = generate_graphs(p; connectivity=AnyConnectivity)
    conn = generate_graphs(p; connectivity=Connected)
    two_pi = generate_graphs(p; min_edge_connectivity=3)
    k <= 4 && append!(phi_terms, [(r.graph, 1 // symmetry_factor(r.graph)) for r in two_pi])
    return (;
        loops=k + 1,
        vertices=k,
        all_vacuum=length(all_vac),
        connected_1pi=length(conn),
        two_pi=length(two_pi),
    )
end
lw_table
````

Differentiating $\Phi[G]$ with respect to $G$ cuts one line per edge orbit, producing the
skeleton self-energy $\Sigma[G] = 2\,\delta\Phi/\delta G$. Using [`edge_orbits`](@ref),
[`canonical_form`](@ref), and [`symmetry_factor`](@ref), we generate every self-energy
topology through $L = 5$ ($k = 1 \dots 4$). Across the five 2PI vacuum diagrams, cutting
orbits yields all six unique 1PI ([`is_2edge_connected`](@ref)) self-energy topologies.

````@example keldysh_fermionic_diagrams
function cut_edge_orbits(g::ColoredGraph)
    n, cols = num_vertices(g), vcat(vertex_colors(g), [2, 3])
    merged = Dict{ColoredGraph,Int}()
    for orb in edge_orbits(g)
        u, v, ec = first(orb)
        mult_orb = sum(multiplicity(g, a, b, c) for (a, b, c) in orb)
        base = collect(expanded_edges(g))
        deleteat!(base, findfirst(==((u, v, ec)), base))
        orients = u == v ? ((u, u, 2 * mult_orb),) : ((u, v, mult_orb), (v, u, mult_orb))
        for (a, b, m) in orients
            cut_g = canonical_form(
                ColoredGraph(cols, vcat(base, [(a, n + 1, ec), (b, n + 2, ec)]))
            )
            merged[cut_g] = get(merged, cut_g, 0) + m
        end
    end
    return merged
end

sigma_accum = Dict{ColoredGraph,Rational{BigInt}}()
for (g, inv_S) in phi_terms, (g_cut, mult_orb) in cut_edge_orbits(g)
    sigma_accum[g_cut] = get(sigma_accum, g_cut, 0 // 1) + inv_S * mult_orb
end

scratch = PruningScratch()
sigma_terms = sort!(collect(sigma_accum); by=p -> (num_vertices(p[1]), -p[2]))
[
    (;
        vertices=num_vertices(g) - 2,
        edges=num_edges(g),
        weight=w,
        S_cut=symmetry_factor(g),
        is_1pi=is_2edge_connected(
            scratch, g; boundary_vertices=findall(>(1), vertex_colors(g))
        ),
    ) for (g, w) in sigma_terms
]
````

## 2. Directed Keldysh Fermions, Pauli Cancellation, and Causal Pruning

Directed fermionic diagrams match creation and annihilation ports with [`PortMatching`](@ref),
where [`GraphCombinations.MatchingSigns`](@ref) tracks Grassmann exchange signs. When a
spinless vertex carries two identical ports ($\bar{\psi}_c \bar{\psi}_c \psi_c \psi_q$),
bosonic counting retains $15$ topologies while `MatchingSigns` cancels all $15$ to zero:

````@example keldysh_fermionic_diagrams
p_pauli = PortMatching(
    [1 0; 0 0; 2 0; 1 1], [0 0; 0 1; 1 1; 1 1], [1, 2, 3, 4], Bool[true true; true false]
)
(;
    bosonic_classes=length(generate_graphs(p_pauli)),
    fermionic_classes=length(generate_graphs(p_pauli; transport=GC.MatchingSigns(p_pauli))),
)
````

For a spin-$\frac{1}{2}$ Hubbard interaction on the Keldysh contour in the $(c, q)$ basis
(port colors $1: c_\uparrow$, $2: q_\uparrow$, $3: c_\downarrow$, $4: q_\downarrow$),
spin conservation and causality allow $G^K = (c \to c)$, $G^R = (c \to q)$, and
$G^A = (q \to c)$ while forbidding $(q \to q)$. Below we build the third-order retarded
propagator $G^R_\uparrow(1, 2)$ from two $V_{R,\uparrow}$ vertices and one $V_{R,\downarrow}$
vertex. Any closed cycle of retarded ($u \to v$) and advanced ($v \to u$) causal arrows
integrates to zero; a custom [`GraphCombinations.AbstractTransport`](@ref) prunes acausal
transitions online in [`GraphCombinations.keep`](@ref) while delegating signs to `MatchingSigns`.

````@example keldysh_fermionic_diagrams
allowed_keldysh = Bool[
    1 1 0 0
    1 0 0 0
    0 0 1 1
    0 0 1 0
]

p_hubbard = PortMatching(
    [1 0 0 0; 0 0 0 0; 1 0 1 0; 1 0 1 0; 1 0 1 0],
    [0 0 0 0; 0 1 0 0; 0 1 1 0; 0 1 1 0; 1 0 0 1],
    [1, 2, 3, 3, 4],
    allowed_keldysh,
)

struct CausalFermionTransport <: GC.AbstractTransport{BigInt}
    signs::GC.MatchingSigns
end

function GC.initial_weight(t::CausalFermionTransport, raw, canon, w)
    return GC.initial_weight(t.signs, raw, canon, w)
end
function GC.transport_weight(t::CausalFermionTransport, pw, m, added, raw, canon, w)
    return GC.transport_weight(t.signs, pw, m, added, raw, canon, w)
end

function causal_arrow(e::GC.ColoredPortEdge)
    sc, tc = e.source_port_color, e.target_port_color
    return if isodd(sc) && tc == sc + 1
        (e.source, e.target)
    elseif iseven(sc) && tc == sc - 1
        (e.target, e.source)
    else
        (0, 0)
    end
end

function has_causal_cycle(edges, n::Int, added::GC.ColoredPortEdge)
    u, v = causal_arrow(added)
    u == 0 && return false
    u == v && return true
    seen, stack = falses(n), Int[v]
    seen[v] = true
    while !isempty(stack)
        cur = pop!(stack)
        for e in edges
            a, b = causal_arrow(e)
            a == cur || continue
            b == u && return true
            seen[b] && continue
            seen[b] = true
            push!(stack, b)
        end
    end
    return false
end

function GC.keep(
    ::CausalFermionTransport, state::GC.ColoredPortState, added::GC.ColoredPortEdge
)
    return !has_causal_cycle(
        GC.port_edges(state), size(GC.source_port_counts(state), 1), added
    )
end
````

Comparing [`GraphCombinations.generation_statistics`](@ref) with and without online causal
pruning confirms a >2.5x reduction in canonicalization calls while retaining the exact
$12$ physical causal diagrams and their signed fermionic weights.

````@example keldysh_fermionic_diagrams
unpruned, stats_u = GC.generation_statistics(
    p_hubbard; connectivity=Connected, transport=GC.MatchingSigns(p_hubbard)
)
causal, stats_c = GC.generation_statistics(
    p_hubbard;
    connectivity=Connected,
    transport=CausalFermionTransport(GC.MatchingSigns(p_hubbard)),
)

(;
    unpruned_diagrams=length(unpruned),
    causal_diagrams=length(causal),
    unpruned_canon_calls=stats_u.canonicalization_calls,
    causal_canon_calls=stats_c.canonicalization_calls,
    call_reduction=round(
        stats_u.canonicalization_calls / stats_c.canonicalization_calls; digits=2
    ),
    causal_weights=[r.weight for r in causal],
)
````

## Summary: 2PI Skeleton Collapse and Online Causal Pruning

````@example keldysh_fermionic_diagrams
fig = Figure(; size=(840, 340))
loops = [r.loops for r in lw_table]
c_all, c_conn, c_2pi = RGBf(0.45, 0.45, 0.48), RGBf(0.0, 0.45, 0.70), RGBf(0.84, 0.37, 0.0)
ax1 = Axis(
    fig[1, 1];
    xlabel="Loop order L = k + 1",
    ylabel="Vacuum topologies",
    title="φ⁴ Vacuum Collapse",
    yscale=log10,
    xticks=loops,
)
scatterlines!(
    ax1,
    loops,
    [r.all_vacuum for r in lw_table];
    label="All vacuum",
    color=c_all,
    linestyle=:dot,
)
scatterlines!(
    ax1, loops, [r.connected_1pi for r in lw_table]; label="Connected (= 1PI)", color=c_conn
)
scatterlines!(
    ax1, loops, [r.two_pi for r in lw_table]; label="2PI Luttinger-Ward", color=c_2pi
)
ylims!(ax1, 0.6, 300)
axislegend(ax1; position=:lt, labelsize=10)

ax2 = Axis(
    fig[1, 2];
    ylabel="Percent of unpruned (%)",
    title="Keldysh Online Causal Pruning",
    xticks=([1, 2], ["Diagrams", "Canonicalization calls"]),
)
u_vals = [length(unpruned), stats_u.canonicalization_calls]
c_vals = [length(causal), stats_c.canonicalization_calls]
c_pcts = 100.0 .* c_vals ./ u_vals
barplot!(ax2, [0.82, 1.82], [100.0, 100.0]; width=0.32, color=c_conn, label="Unpruned")
barplot!(ax2, [1.18, 2.18], c_pcts; width=0.32, color=c_2pi, label="Online causal pruning")
text!(
    ax2,
    [0.82, 1.82],
    [103.0, 103.0];
    text=string.(u_vals),
    align=(:center, :bottom),
    fontsize=10,
)
text!(
    ax2,
    [1.18, 2.18],
    c_pcts .+ 3.0;
    text=string.(c_vals),
    align=(:center, :bottom),
    fontsize=10,
    color=c_2pi,
)
ylims!(ax2, 0, 140)
axislegend(ax2; position=:ct, orientation=:horizontal, labelsize=10)
fig
````

---

*This page was generated using [Literate.jl](https://github.com/fredrikekre/Literate.jl).*


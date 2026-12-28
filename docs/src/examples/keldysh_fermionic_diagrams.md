```@meta
EditURL = "../../../examples/keldysh_fermionic_diagrams.jl"
```

# 2PI Vacuum Diagrams, Diagram Calculus, and Causal Keldysh Fermions

Perturbative expansions in many-body quantum field theory suffer from a factorial explosion
of Wick contractions: a scalar $\phi^4$ vacuum diagram of order $k$ (with $k$ quartic
vertices and $L = k + 1$ loops) admits $(4k - 1)!!$ raw pairings. Making high-order
calculations tractable requires collapsing these contractions through successive layers of
graph-theoretic structure: two-particle-irreducible (2PI) skeleton resummation, exact
orbit-guided functional differentiation, signed fermion-loop transport, and real-time
causal pruning.

This example builds that full workflow step by step on top of `GraphCombinations.jl`'s
domain-agnostic graph core:

1. **Combinatorial collapse into $\Phi[G]$:** Enumerating connected, 1PI
   (`min_edge_connectivity=2`), and 2PI (`min_edge_connectivity=3`) vacuum topologies for
   the Luttinger-Ward functional $\Phi[G]$ [Luttinger1960, Cornwall1974](@cite) across loops
   $L = 2 \dots 7$ via [`generate_graphs`](@ref) and [`GraphConstraints`](@ref), serialized
   with a compact Nickel-index helper [Batkovich2014](@cite).
2. **Symbolic diagram calculus ($\Phi[G] \to \Sigma[G] \to \Gamma_{\mathrm{2PI}}^{(4)}[G]$):**
   Differentiating $\Phi[G]$ with respect to the full propagator $G$ directly from
   [`edge_orbits`](@ref) and [`symmetry_factor`](@ref), then visualizing the 2PI vacuum
   diagrams alongside their self-energy cuts.
3. **Fermion loops and Grassmann signs:** Switching from undirected bosonic multigraphs to
   directed fermionic [`PortMatching`](@ref) problems with $(-N_f)^L$ weighting via a custom
   [`GraphCombinations.AbstractTransport`](@ref) and exact Pauli cancellation via
   [`GraphCombinations.MatchingSigns`](@ref).
4. **Online Keldysh causal pruning:** Eliminating acausal retarded/advanced cycles inside
   [`GraphCombinations.keep`](@ref) before canonicalization.

````@example keldysh_fermionic_diagrams
using GraphCombinations, Graphs, GraphMakie, CairoMakie
import GraphCombinations as GC
import GraphMakie.NetworkLayout as NL
````

## 1. Combinatorial Collapse into the 2PI Luttinger-Ward Functional $\Phi[G]$

A $\phi^4$ vacuum diagram with $k$ quartic vertices has $2k$ propagators and
$L = 2k - k + 1 = k + 1$ loops. It contributes to the 2PI Luttinger-Ward functional
$\Phi[G]$ [Luttinger1960, Cornwall1974](@cite) if it is connected and cannot be
disconnected by cutting any one or two propagators (3-edge-connected; on $k = 1$ vertex,
the 2-loop figure-eight double tadpole is vacuously 3-edge-connected).

Passing `min_edge_connectivity=3` to [`generate_graphs`](@ref) activates McKay's
canonical construction path [McKay1998](@cite) with monotone in-flight 3-edge-connectivity
pruning. We serialize each canonical topology using a compact Nickel-index helper
[Batkovich2014](@cite) over [`canonical_form`](@ref), verify exact agreement against
post-hoc [`satisfies_constraints`](@ref) filtering through 5 loops ($k = 1 \dots 4$), and
compare all vacuum, connected, 1PI (`min_edge_connectivity=2`), and 2PI
(`min_edge_connectivity=3`) counts through 7 loops ($k = 6$).

````@example keldysh_fermionic_diagrams
function nickel_index(g::GC.ColoredMultigraph)
    canon = canonical_form(g)
    io = IOBuffer()
    g isa ColoredDiGraph && print(io, "d:")
    adj = [Int[] for _ in 1:num_vertices(canon)]
    for (u, v, _) in expanded_edges(canon)
        push!(adj[u], v - 1)
    end
    for nbrs in adj
        for v in nbrs
            print(io, v < 10 ? Char('0' + v) : Char('A' + v - 10))
        end
        print(io, '|')
    end
    return String(take!(io))
end

two_pi_constraints = GraphConstraints(; connectivity=Connected, min_edge_connectivity=3)
scratch = PruningScratch()

lw_table = NamedTuple[]
phi_terms_to_5loop = Tuple{ColoredGraph,Rational{BigInt}}[]

for k in 1:6
    p = DegreeHistogram([0, 0, 0, k])
    all_vac = generate_graphs(p; connectivity=AnyConnectivity)
    conn = generate_graphs(p; connectivity=Connected)
    one_pi = generate_graphs(p; min_edge_connectivity=2)
    two_pi = generate_graphs(p; min_edge_connectivity=3)

    # Every connected 4-regular multigraph has even degree at every vertex, so by Euler's
    # handshaking lemma it cannot contain a bridge: connected and 1PI counts coincide.
    @assert length(one_pi) == length(conn)

    if k <= 4
        two_pi_post_filtered = filter(
            r -> satisfies_constraints(scratch, r.graph, two_pi_constraints), conn
        )
        @assert [(r.graph, r.weight) for r in two_pi] == [(r.graph, r.weight) for r in two_pi_post_filtered]
        for r in two_pi
            push!(phi_terms_to_5loop, (r.graph, 1 // symmetry_factor(p, r)))
        end
    end

    sym_factors = sort!([symmetry_factor(p, r) for r in two_pi])
    nickels = [nickel_index(r.graph) for r in two_pi]
    push!(
        lw_table,
        (;
            loops=k + 1,
            vertices=k,
            all_vacuum=length(all_vac),
            connected=length(conn),
            one_pi=length(one_pi),
            two_pi=length(two_pi),
            symmetry_factors=sym_factors,
            nickel_indices=nickels,
        ),
    )
end

@assert [row.all_vacuum for row in lw_table] == [1, 3, 7, 20, 56, 187]
@assert [row.connected for row in lw_table] == [1, 2, 4, 10, 28, 97]
@assert [row.one_pi for row in lw_table] == [1, 2, 4, 10, 28, 97]
@assert [row.two_pi for row in lw_table] == [1, 1, 1, 2, 4, 11]
@assert [row.symmetry_factors for row in lw_table[1:5]] == [BigInt[8], BigInt[48], BigInt[48], BigInt[32, 128], BigInt[16, 32, 120, 320]]
@assert lw_table[1].nickel_indices == ["00|"]
@assert lw_table[2].nickel_indices == ["1111||"]

[(; r.loops, r.vertices, r.all_vacuum, r.connected, r.one_pi, r.two_pi) for r in lw_table]
````

Plotting the vacuum diagram counts on a logarithmic scale makes the combinatorial collapse
immediately visible. Because every vertex of a $\phi^4$ vacuum graph has even degree 4, no
connected vacuum graph can possess a single-edge bridge, so the connected and 1PI
(`min_edge_connectivity=2`) curves coincide identically. Imposing 2PI 3-edge-connectivity
(`min_edge_connectivity=3`), however, collapses 187 total (97 connected/1PI) topologies at
7 loops down to just 11 skeleton diagrams.

````@example keldysh_fermionic_diagrams
loops_vec = [row.loops for row in lw_table]
all_counts = [row.all_vacuum for row in lw_table]
conn_counts = [row.connected for row in lw_table]
one_pi_counts = [row.one_pi for row in lw_table]
two_pi_counts = [row.two_pi for row in lw_table]

fig_collapse = Figure(; size=(760, 420))
ax_c = Axis(
    fig_collapse[1, 1];
    xlabel="Loop order L = k + 1",
    ylabel="Vacuum diagram topologies (log scale)",
    title="Combinatorial Collapse of φ⁴ Vacuum Diagrams",
    yscale=log10,
    xticks=loops_vec,
    yticks=(
        [1, 2, 5, 10, 20, 50, 100, 200], ["1", "2", "5", "10", "20", "50", "100", "200"]
    ),
)

c_all = RGBf(0.45, 0.45, 0.48)
c_conn = RGBf(0.0, 0.45, 0.70)
c_1pi = RGBf(0.90, 0.62, 0.0)
c_2pi = RGBf(0.84, 0.37, 0.0)

scatterlines!(
    ax_c,
    loops_vec,
    all_counts;
    label="All vacuum (AnyConnectivity)",
    color=c_all,
    linewidth=2.2,
    linestyle=:dot,
    marker=:diamond,
    markersize=9,
)
scatterlines!(
    ax_c,
    loops_vec,
    conn_counts;
    label="Connected",
    color=c_conn,
    linewidth=2.8,
    marker=:circle,
    markersize=10,
)
scatterlines!(
    ax_c,
    loops_vec,
    one_pi_counts;
    label="1PI (min_edge_connectivity=2, = Connected)",
    color=c_1pi,
    linewidth=2.0,
    linestyle=:dash,
    marker=:xcross,
    markersize=10,
)
scatterlines!(
    ax_c,
    loops_vec,
    two_pi_counts;
    label="2PI Luttinger-Ward (min_edge_connectivity=3)",
    color=c_2pi,
    linewidth=2.8,
    marker=:rect,
    markersize=9,
)

for i in eachindex(loops_vec)
    L = loops_vec[i]
    text!(
        ax_c,
        L,
        all_counts[i] * 1.18;
        text=string(all_counts[i]),
        align=(:center, :bottom),
        fontsize=10,
        color=c_all,
    )
    if i >= 2
        text!(
            ax_c,
            L + 0.08,
            conn_counts[i] * 0.80;
            text=string(conn_counts[i]),
            align=(:left, :top),
            fontsize=10,
            color=c_conn,
        )
    end
    text!(
        ax_c,
        L,
        two_pi_counts[i] * 0.76;
        text=string(two_pi_counts[i]),
        align=(:center, :top),
        fontsize=10,
        font=:bold,
        color=c_2pi,
    )
end

ylims!(ax_c, 0.50, 360)
xlims!(ax_c, 1.6, 7.5)
axislegend(ax_c; position=:lt, framevisible=true, labelsize=11)
fig_collapse
````

## 2. Symbolic Diagram Calculus: $\Phi[G] \to \Sigma[G] \to \Gamma_{\mathrm{2PI}}^{(4)}[G]$

Differentiating the 2PI vacuum functional $\Phi[G]$ with respect to the full propagator $G$
cuts one internal line per edge orbit, producing the exact skeleton self-energy
$\Sigma[G] = 2 \delta\Phi/\delta G$. Applying the same operator a second time produces the
2PI four-point Bethe-Salpeter kernel $\Gamma_{\mathrm{2PI}}^{(4)}[G] = \delta\Sigma/\delta G$.

Using [`edge_orbits`](@ref), [`canonical_form`](@ref), and [`symmetry_factor`](@ref), we
implement this orbit-cutting functional derivative in 35 lines of user code:

````@example keldysh_fermionic_diagrams
function external_stubs(g::ColoredGraph)
    deg = zeros(Int, num_vertices(g))
    for (u, v, _) in expanded_edges(g)
        deg[u] += 1
        deg[v] += 1
    end
    cols = vertex_colors(g)
    return [v for v in 1:num_vertices(g) if deg[v] == 1 && count(==(cols[v]), cols) == 1]
end

function cut_one_edge_per_orbit(g::ColoredGraph; skip_vertices::Vector{Int}=Int[])
    n = num_vertices(g)
    skip = Set(skip_vertices)
    cmax = maximum(vertex_colors(g); init=0)
    new_cols = vcat(vertex_colors(g), [cmax + 1, cmax + 2])
    merged = Dict{ColoredGraph,Int}()
    for orb in edge_orbits(g)
        u, v, ec = first(orb)
        (u in skip || v in skip) && continue
        mult_orb = sum(multiplicity(g, a, b, c) for (a, b, c) in orb)
        base_edges = collect(expanded_edges(g))
        deleteat!(base_edges, findfirst(==((u, v, ec)), base_edges))
        orientations =
            u == v ? ((u, u, 2 * mult_orb),) : ((u, v, mult_orb), (v, u, mult_orb))
        for (a, b, m) in orientations
            cut_g = canonical_form(
                ColoredGraph(new_cols, vcat(base_edges, [(a, n + 1, ec), (b, n + 2, ec)]))
            )
            merged[cut_g] = get(merged, cut_g, 0) + m
        end
    end
    return sort!(collect(merged); by=first)
end

function functional_derivative(diagrams; factor::Rational{BigInt}=1 // 1)
    accum = Dict{ColoredGraph,Rational{BigInt}}()
    for (g, w) in diagrams
        for (g_cut, mult_orbit) in
            cut_one_edge_per_orbit(g; skip_vertices=external_stubs(g))
            accum[g_cut] = get(accum, g_cut, 0 // 1) + factor * w * (mult_orbit // 2)
        end
    end
    return sort!(collect(accum); by=first)
end
````

Cutting one representative edge from an orbit of size $M_{\mathrm{orbit}}$ obeys the exact
symmetry-factor identity $M_{\mathrm{orbit}} / S(g) = 1 / S(g_{\mathrm{cut}})$. We verify
this identity on every 2PI vacuum diagram up to 5 loops, then compute $\Sigma[G]$ and
$\Gamma_{\mathrm{2PI}}^{(4)}[G]$. Every self-energy cut of a 3-edge-connected vacuum graph
is guaranteed to be 1PI ([`is_2edge_connected`](@ref)), and loop-free cuts are also
[`is_bridge_free`](@ref).

````@example keldysh_fermionic_diagrams
for (g, inv_S) in phi_terms_to_5loop
    for (g_cut, mult_orbit) in cut_one_edge_per_orbit(g)
        @assert mult_orbit * inv_S == 1 // symmetry_factor(g_cut)
    end
end

sigma_terms = functional_derivative(phi_terms_to_5loop; factor=big(2) // 1)
@assert all(
    is_2edge_connected(scratch, g; boundary_vertices=external_stubs(g)) for
    (g, _) in sigma_terms
)
@assert is_bridge_free(
    scratch, sigma_terms[2][1]; boundary_vertices=external_stubs(sigma_terms[2][1])
)

sigma_by_vertices = Dict{Int,Vector{Rational{BigInt}}}()
for (g, w) in sigma_terms
    n_int = num_vertices(g) - 2
    push!(get!(Vector{Rational{BigInt}}, sigma_by_vertices, n_int), w)
end
@assert sort!(sigma_by_vertices[1]) == Rational{BigInt}[1 // 2]
@assert sort!(sigma_by_vertices[2]) == Rational{BigInt}[1 // 6]
@assert sort!(sigma_by_vertices[3]) == Rational{BigInt}[1 // 4]

sigma_low = filter(pair -> num_vertices(pair[1]) <= 5, sigma_terms)
gamma4_terms = functional_derivative(sigma_low; factor=big(1) // 1)

(;
    phi_vacuum_diagrams=length(phi_terms_to_5loop),
    sigma_skeleton_diagrams=length(sigma_terms),
    sigma_weights_by_order=sort!(collect(pairs(sigma_by_vertices)); by=first),
    gamma4_2pi_diagrams=length(gamma4_terms),
    gamma4_weights=sort!([w for (_, w) in gamma4_terms]),
)
````

To inspect the geometry of $\Phi[G]$ and its functional derivative $\Sigma[G]$ side by
side, we wrap each `ColoredGraph` multigraph for `GraphMakie` (curving parallel propagators
apart and spacing double self-loops symmetrically) and plot all five 2PI vacuum diagrams
($L = 2 \dots 5$) directly above the resulting skeleton self-energy cuts (with external
propagator stubs highlighted in vermilion).

````@example keldysh_fermionic_diagrams
struct DiagramDrawable <: Graphs.AbstractGraph{Int}
    n::Int
    edges::Vector{Graphs.SimpleEdge{Int}}
end

function DiagramDrawable(g::ColoredGraph)
    es = [
        Graphs.SimpleEdge(e.src, e.dst) for e in edge_entries(g) for _ in 1:(e.multiplicity)
    ]
    return DiagramDrawable(num_vertices(g), es)
end

Graphs.nv(g::DiagramDrawable) = g.n
Graphs.ne(g::DiagramDrawable) = length(g.edges)
Graphs.vertices(g::DiagramDrawable) = Base.OneTo(g.n)
Graphs.edges(g::DiagramDrawable) = g.edges
Graphs.edgetype(::DiagramDrawable) = Graphs.SimpleEdge{Int}
Graphs.is_directed(::Type{DiagramDrawable}) = false
Graphs.has_vertex(g::DiagramDrawable, v::Integer) = 1 <= v <= g.n
function Graphs.has_edge(g::DiagramDrawable, u::Integer, v::Integer)
    return any(e -> (e.src, e.dst) in ((u, v), (v, u)), g.edges)
end
function Graphs.outneighbors(g::DiagramDrawable, v::Integer)
    return unique!([e.src == v ? e.dst : e.src for e in g.edges if v in (e.src, e.dst)])
end
Graphs.inneighbors(g::DiagramDrawable, v::Integer) = Graphs.outneighbors(g, v)

function diagram_curves(g::ColoredGraph; inc::Float64=0.28)
    d = Float64[]
    for e in edge_entries(g)
        if e.src == e.dst || e.multiplicity == 1
            append!(d, zeros(Float64, e.multiplicity))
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

function diagram_points(dg::DiagramDrawable, g::ColoredGraph)
    n = num_vertices(g)
    n == 1 && return Point2f[Point2f(0.0, 0.0)]
    n == 2 && return Point2f[Point2f(-0.75, 0.0), Point2f(0.75, 0.0)]
    return Point2f.(NL.Align(NL.Spring(; seed=7))(dg))
end

function draw_feynman_diagram!(
    ax, g::ColoredGraph, title_str::String; stubs::Vector{Int}=Int[]
)
    stub_set = Set(stubs)
    n = num_vertices(g)
    ncolors = [v in stub_set ? RGBf(0.84, 0.37, 0.0) : RGBf(0.0, 0.45, 0.70) for v in 1:n]
    nsizes = [v in stub_set ? 9 : 13 for v in 1:n]
    dg = DiagramDrawable(g)
    pts = diagram_points(dg, g)
    self_dirs = [
        n == 1 ? (i == 1 ? Point2f(-1.0, 0.0) : Point2f(1.0, 0.0)) : Point2f(0.0, 1.0) for
        i in 1:Graphs.ne(dg)
    ]
    graphplot!(
        ax,
        dg;
        layout=Returns(pts),
        node_color=ncolors,
        node_size=nsizes,
        edge_color=RGBf(0.22, 0.24, 0.28),
        edge_width=2.0,
        curve_distance=diagram_curves(g),
        curve_distance_usage=true,
        selfedge_size=0.55,
        selfedge_direction=self_dirs,
    )
    xs = first.(pts)
    ys = last.(pts)
    has_loop = any(e -> e.src == e.dst, edge_entries(g))
    dx = max(maximum(xs) - minimum(xs), 1.4)
    dy = max(maximum(ys) - minimum(ys), has_loop ? 1.2 : 0.9)
    xm = 0.5 * (minimum(xs) + maximum(xs))
    ym = 0.5 * (minimum(ys) + maximum(ys))
    xlims!(ax, xm - 0.72 * dx, xm + 0.72 * dx)
    ylims!(ax, ym - 0.72 * dy, ym + (has_loop ? 0.85 : 0.72) * dy)
    ax.title = title_str
    ax.titlesize = 11
    hidedecorations!(ax)
    hidespines!(ax)
    ax.aspect = DataAspect()
    return ax
end

sigma_ordered = sort(sigma_terms; by=p -> (num_vertices(p[1]), -p[2]))
fig_diagrams = Figure(; size=(960, 470))
Label(
    fig_diagrams[0, 1:5],
    "2PI Luttinger-Ward Vacuum Functional Φ[G] (top) and Skeleton Self-Energy Cuts Σ[G] (bottom)";
    fontsize=14,
    font=:bold,
)

for (idx, (g, inv_S)) in enumerate(phi_terms_to_5loop)
    L = num_vertices(g) + 1
    S_val = denominator(inv_S)
    n_orbs = length(edge_orbits(g))
    title_str = "Φ: L=$L, S=$S_val, |orbits|=$n_orbs"
    draw_feynman_diagram!(Axis(fig_diagrams[1, idx]), g, title_str)
end

for (idx, (g_sig, w_sig)) in enumerate(sigma_ordered[1:min(5, length(sigma_ordered))])
    k_int = num_vertices(g_sig) - 2
    title_str = "Σ: k=$k_int, w=$(numerator(w_sig))/$(denominator(w_sig))"
    draw_feynman_diagram!(
        Axis(fig_diagrams[2, idx]), g_sig, title_str; stubs=external_stubs(g_sig)
    )
end

colgap!(fig_diagrams.layout, 10)
rowgap!(fig_diagrams.layout, 12)
fig_diagrams
````

## 3. Directed Fermion Loops via `AbstractTransport` and Pauli Cancellation

Scalar $\phi^4$ diagrams are undirected multigraphs. Fermionic many-body diagrams instead
connect directed creation ($\bar{\psi}$) and annihilation ($\psi$) ports, and every closed
fermion loop multiplies the diagram weight by $-N_f$ (where $N_f$ counts spin or flavor
species). By subtyping [`GraphCombinations.AbstractTransport`](@ref), we attach exact
$(-N_f)^L$ weights directly during [`PortMatching`](@ref) generation: whenever a newly
added directed edge closes a cycle in the partial matching, `transport_weight` multiplies
the accumulated weight by $-N_f$.

````@example keldysh_fermionic_diagrams
struct FermionLoopTransport <: GC.AbstractTransport{BigInt}
    nf::BigInt
end

function closes_directed_cycle(edges, added::GC.ColoredPortEdge)
    added.source == added.target && return true
    cur = added.target
    for _ in 1:(length(edges) - 1)
        idx = findfirst(e -> e.source == cur, view(edges, 1:(length(edges) - 1)))
        idx === nothing && return false
        cur = edges[idx].target
        cur == added.source && return true
    end
    return false
end

function GC.transport_weight(
    t::FermionLoopTransport, parent_weight::BigInt, mult::Int, added, raw_child, _, _
)
    w = parent_weight * mult
    return closes_directed_cycle(GC.port_edges(raw_child), added) ? (-t.nf) * w : w
end

function count_directed_cycles(g::ColoredDiGraph)
    next_v = zeros(Int, num_vertices(g))
    for (u, v, _) in expanded_edges(g)
        next_v[u] = v
    end
    seen = zeros(Int, num_vertices(g))
    loops = 0
    for s in 1:num_vertices(g)
        (seen[s] != 0 || next_v[s] == 0) && continue
        cur = s
        while cur != 0 && seen[cur] == 0
            seen[cur] = s
            cur = next_v[cur]
        end
        cur != 0 && seen[cur] == s && (loops += 1)
    end
    return loops
end
````

On a 3-vertex vacuum problem where every vertex has one outgoing and one incoming fermion
port ($N_f = 2$ for spin-$\frac{1}{2}$), comparing `FermionLoopTransport(BigInt(2))`
against [`GraphCombinations.Multiplicities`](@ref) confirms exact $(-N_f)^L$ weighting on
all three topologies:

````@example keldysh_fermionic_diagrams
p_loops = PortMatching(ones(Int, 3, 1), ones(Int, 3, 1))
nf = BigInt(2)
loop_plain = generate_graphs(p_loops; connectivity=AnyConnectivity)
loop_weighted = generate_graphs(
    p_loops; connectivity=AnyConnectivity, transport=FermionLoopTransport(nf)
)

plain_by_graph = Dict(r.graph => r.weight for r in loop_plain)
loop_rows = NamedTuple[]
for r in loop_weighted
    L = count_directed_cycles(r.graph)
    expected = (-nf)^L * plain_by_graph[r.graph]
    @assert r.weight == expected
    push!(
        loop_rows,
        (;
            nickel=nickel_index(r.graph),
            fermion_loops=L,
            multiplicity=plain_by_graph[r.graph],
            weighted=r.weight,
        ),
    )
end
@assert length(loop_rows) == 3
loop_rows
````

Next, we move to the real-time Keldysh formalism in the classical/quantum $(c, q)$ basis.
A spin-$\frac{1}{2}$ fermion carries four port colors:

- `1`: $c_\uparrow$ (classical, spin up),
- `2`: $q_\uparrow$ (quantum, spin up),
- `3`: $c_\downarrow$ (classical, spin down),
- `4`: $q_\downarrow$ (quantum, spin down).

Spin conservation and causality leave three non-vanishing Keldysh Green's functions per
spin species: $G^K = (c \to c)$, $G^R = (c \to q)$, and $G^A = (q \to c)$. The purely
quantum contraction $(q \to q)$ vanishes identically and is forbidden in `allowed_keldysh`.

````@example keldysh_fermionic_diagrams
allowed_keldysh = falses(4, 4)
for offset in (0, 2)
    allowed_keldysh[offset + 1, offset + 1] = true  # G^K
    allowed_keldysh[offset + 1, offset + 2] = true  # G^R
    allowed_keldysh[offset + 2, offset + 1] = true  # G^A
end
````

When a vertex carries two interchangeable fermionic ports of the same color (as in a
spinless interaction $\bar{\psi}_c \bar{\psi}_c \psi_c \psi_q$), bosonic
`Multiplicities()` retains 15 connected topologies, whereas
[`GraphCombinations.MatchingSigns`](@ref) cancels every single class to zero by Grassmann
antisymmetry (Pauli exclusion):

````@example keldysh_fermionic_diagrams
src_pauli = [1 0; 0 0; 2 0; 1 1]
tgt_pauli = [0 0; 0 1; 1 1; 1 1]
allowed_spinless = Bool[true true; true false]
p_pauli = PortMatching(src_pauli, tgt_pauli, [1, 2, 3, 4], allowed_spinless)

pauli_bosonic = generate_graphs(p_pauli)
pauli_fermionic = generate_graphs(p_pauli; transport=GC.MatchingSigns(p_pauli))
@assert length(pauli_bosonic) == 15
@assert isempty(pauli_fermionic)
(;
    bosonic_classes=length(pauli_bosonic),
    fermionic_after_cancellation=length(pauli_fermionic),
)
````

## 4. Online Causal Pruning on the Keldysh Contour

In a physical spin-$\frac{1}{2}$ Hubbard interaction on the Keldysh contour, every
interaction vertex carries one quantum field and three classical fields, and all four
spin-Keldysh ports have distinct colors. Consider the third-order contribution to the
retarded spin-up propagator
$G^R_\uparrow(1, 2) = -i\langle \psi_{c,\uparrow}(1)\,\bar{\psi}_{q,\uparrow}(2)\rangle$
built from two $V_{R,\uparrow}$ vertices (color 3) and one $V_{R,\downarrow}$ vertex
(color 4):

````@example keldysh_fermionic_diagrams
src_hubbard = [
    1 0 0 0  # external leg 1: c_up source
    0 0 0 0  # external leg 2: q_up target
    1 0 1 0  # V_{R,up}
    1 0 1 0  # V_{R,up}
    1 0 1 0  # V_{R,dn}
]
tgt_hubbard = [
    0 0 0 0  # external leg 1
    0 1 0 0  # external leg 2
    0 1 1 0  # V_{R,up}: one q_up target
    0 1 1 0  # V_{R,up}: one q_up target
    1 0 0 1  # V_{R,dn}: one q_dn target
]
vertex_cols = [1, 2, 3, 3, 4]
p_hubbard = PortMatching(src_hubbard, tgt_hubbard, vertex_cols, allowed_keldysh)
````

Each retarded propagator $G^R(u, v)$ enforces $t_u > t_v$ (causal arrow $u \to v$) and
each advanced propagator $G^A(u, v)$ enforces $t_v > t_u$ (causal arrow $v \to u$), whereas
$G^K$ imposes no time ordering. Any closed directed cycle of causal arrows (including
equal-time retarded or advanced self-loops) integrates to zero by causality. Because
containing a causal cycle is both automorphism-invariant and monotone under edge addition,
we prune it online inside [`GraphCombinations.keep`](@ref) while delegating Grassmann signs
to [`GraphCombinations.MatchingSigns`](@ref).

````@example keldysh_fermionic_diagrams
struct CausalFermionTransport <: GC.AbstractTransport{BigInt}
    signs::GC.MatchingSigns
end

function GC.initial_weight(t::CausalFermionTransport, raw, canon, witness)
    return GC.initial_weight(t.signs, raw, canon, witness)
end

function GC.transport_weight(
    t::CausalFermionTransport, parent_weight, mult, added, raw, canon, witness
)
    return GC.transport_weight(t.signs, parent_weight, mult, added, raw, canon, witness)
end

function causal_arrow(e::GC.ColoredPortEdge)
    if (e.source_port_color == 1 && e.target_port_color == 2) ||
        (e.source_port_color == 3 && e.target_port_color == 4)
        return (e.source, e.target)
    elseif (e.source_port_color == 2 && e.target_port_color == 1) ||
        (e.source_port_color == 4 && e.target_port_color == 3)
        return (e.target, e.source)
    end
    return (0, 0)
end

function has_causal_cycle(edges, n::Int, added::GC.ColoredPortEdge)
    u, v = causal_arrow(added)
    u == 0 && return false
    u == v && return true
    visited = falses(n)
    stack = Int[v]
    visited[v] = true
    while !isempty(stack)
        cur = pop!(stack)
        for e in edges
            a, b = causal_arrow(e)
            a == cur || continue
            b == u && return true
            if !visited[b]
                visited[b] = true
                push!(stack, b)
            end
        end
    end
    return false
end

function GC.keep(
    ::CausalFermionTransport, state::GC.ColoredPortState, added::GC.ColoredPortEdge
)
    n = size(GC.source_port_counts(state), 1)
    return !has_causal_cycle(GC.port_edges(state), n, added)
end
````

Comparing [`GraphCombinations.generation_statistics`](@ref) for unpruned `MatchingSigns`
versus `CausalFermionTransport` confirms that online pruning rejects acausal transitions
before canonicalization, cutting canonicalization calls by more than 2.5x while retaining
the exact 12 physical causal diagrams and their signed fermionic weights.

````@example keldysh_fermionic_diagrams
unpruned, stats_unpruned = GC.generation_statistics(
    p_hubbard; connectivity=Connected, transport=GC.MatchingSigns(p_hubbard)
)
causal, stats_causal = GC.generation_statistics(
    p_hubbard;
    connectivity=Connected,
    transport=CausalFermionTransport(GC.MatchingSigns(p_hubbard)),
)

function is_causally_acyclic(edges, n::Int)
    for (idx, e) in enumerate(edges)
        has_causal_cycle(view(edges, 1:idx), n, e) && return false
    end
    return true
end

post_filtered = filter(r -> is_causally_acyclic(r.port_edges, 5), unpruned)
@assert [(r.graph, r.weight) for r in causal] == [(r.graph, r.weight) for r in post_filtered]
@assert length(unpruned) == 39
@assert length(causal) == 12
@assert stats_causal.canonicalization_calls < stats_unpruned.canonicalization_calls

(;
    unpruned_diagrams=length(unpruned),
    causal_diagrams=length(causal),
    unpruned_canon_calls=stats_unpruned.canonicalization_calls,
    causal_canon_calls=stats_causal.canonicalization_calls,
    pruned_transitions=stats_causal.pruned_transitions,
    call_reduction_factor=round(
        stats_unpruned.canonicalization_calls / stats_causal.canonicalization_calls;
        digits=2,
    ),
    causal_weights=[r.weight for r in causal],
)
````

---

*This page was generated using [Literate.jl](https://github.com/fredrikekre/Literate.jl).*


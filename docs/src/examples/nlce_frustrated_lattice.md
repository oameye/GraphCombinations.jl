```@meta
EditURL = "../../../examples/nlce_frustrated_lattice.jl"
```

# Numerical Linked-Cluster Expansions on Frustrated Lattices

Numerical linked-cluster expansions (NLCE) compute thermodynamic-limit observables of
lattice models directly from exact finite-cluster calculations [Rigol2006, Tang2013](@cite).
Every extensive observable per unit cell expands as a sum over topological equivalence
classes of connected clusters $C$,

$$O_{\text{lattice}} = \sum_C L(C)\, W_O(C), \qquad W_O(C) = O(C) - \sum_{S \subsetneq C} M(S, C)\, W_O(S),$$

where $L(C)$ is the lattice constant (distinct embeddings of $C$ per unit cell) and
$M(S, C)$ counts embeddings of subcluster $S$ inside $C$. Solving the unit upper-triangular
linear system $M W_{\text{top}} = L$ yields the topological cluster weights
$W_{\text{top}}(C)$ once per lattice, so any observable evaluates in one inner product
$O_{\text{lattice}} = \sum_C W_{\text{top}}(C)\, O(C)$.

This example uses [`square_lattice`](@ref), [`honeycomb_lattice`](@ref),
[`enumerate_clusters`](@ref), [`count_embeddings`](@ref), [`embedding_matrix`](@ref),
and [`mobius_weights`](@ref) to:

1. Reproduce exact 2D square site-cluster counts (OEIS A001168) [Redelmeier1981, Tang2013](@cite)
   and verify the embedding matrix and Mobius inversion weights.
2. Quantify bond-anisotropy cluster splitting on the Kitaev honeycomb lattice [Kitaev2006](@cite)
   with exact multiplicity conservation $\sum_{C' \mapsto C} L_{\text{Kitaev}}(C') = L_{\text{iso}}(C)$.
3. Run an exact 2D classical Ising NLCE up to order 6 and verify convergence onto Onsager's
   exact thermodynamic-limit solution [Onsager1944](@cite).

````@example nlce_frustrated_lattice
using GraphCombinations, Graphs, GraphMakie, CairoMakie
import GraphMakie.NetworkLayout as NL
````

## 1. 2D Square Lattice Site Clusters (OEIS A001168)

[`enumerate_clusters`](@ref) runs Redelmeier's connected-cluster algorithm [Redelmeier1981](@cite)
on an exact boundary-free lattice ball, deduplicating clusters on the fly into sorted
[`LatticeCluster`](@ref) entries carrying the canonical graph, exact lattice constant
$L(C)$, and automorphism order $|\operatorname{Aut}(C)|$.

````@example nlce_frustrated_lattice
sq_lat = square_lattice()
sq_clusters = enumerate_clusters(sq_lat, 6)

sq_summary = NamedTuple[]
for k in 1:6
    sub = filter(c -> num_vertices(c.graph) == k, sq_clusters)
    push!(
        sq_summary,
        (;
            sites=k,
            topological_classes=length(sub),
            fixed_animals_L=sum(c.lattice_constant for c in sub),
        ),
    )
end

# Exact OEIS A001168 fixed polyomino counts and distinct topological cluster counts:
@assert [row.topological_classes for row in sq_summary] == [1, 1, 1, 3, 4, 10]
@assert [row.fixed_animals_L for row in sq_summary] == BigInt[1, 2, 6, 19, 63, 216]
sq_summary
````

Next we build the exact induced subcluster embedding matrix $M_{ij} = M(C_i, C_j)$ using
Grochow-Kellis BSGS symmetry-breaking ([`count_embeddings`](@ref)) [Grochow2007](@cite) and
solve for the topological NLCE weights $W_{\text{top}} = M^{-1} L$ via poset Mobius
inversion ([`mobius_weights`](@ref)).

````@example nlce_frustrated_lattice
M_sq = embedding_matrix(sq_clusters)
L_sq = [c.lattice_constant for c in sq_clusters]
W_sq = mobius_weights(sq_clusters)

# Verify unit upper-triangular structure and exact Mobius inversion M * W_top == L:
m_sq = length(sq_clusters)
@assert all(M_sq[i, i] == 1 for i in 1:m_sq)
@assert all(iszero(M_sq[i, j]) for i in 1:m_sq for j in 1:(i - 1))
@assert M_sq * W_sq == L_sq
@assert W_sq == mobius_weights(M_sq, L_sq)

# Spot-check: the 2-site dimer embeds 4 times into the 4-site square plaquette:
dimer_idx = findfirst(c -> num_vertices(c.graph) == 2, sq_clusters)
plaquette_idx = findfirst(
    c -> num_vertices(c.graph) == 4 && num_edges(c.graph) == 4, sq_clusters
)
@assert count_embeddings(sq_clusters[dimer_idx].graph, sq_clusters[plaquette_idx].graph) ==
    4

(;
    total_classes=m_sq,
    dimers_in_plaquette=M_sq[dimer_idx, plaquette_idx],
    topological_weights_order4=mobius_weights(
        filter(c -> num_vertices(c.graph) <= 4, sq_clusters)
    ),
)
````

## 2. Isotropic vs. Kitaev Honeycomb Cluster Splitting

In the Kitaev honeycomb model [Kitaev2006](@cite), the three nearest-neighbor bond
directions carry distinct spin interactions $J_x, J_y, J_z$. Passing `edge_colored=true`
to [`honeycomb_lattice`](@ref) assigns native edge colors `1`, `2`, `3` to the three
geometric edge orientations of the hexagonal lattice, modeling the $J_x, J_y, J_z$ bonds.
Because edge colors break the $C_3$ rotational symmetry of the honeycomb lattice, each
isotropic cluster $C$ splits into several colored Kitaev clusters $C'$ while conserving
total embeddings per unit cell:

$$\sum_{C' \mapsto C} L_{\text{Kitaev}}(C') = L_{\text{iso}}(C).$$

````@example nlce_frustrated_lattice
hc_iso = enumerate_clusters(honeycomb_lattice(), 5)
hc_kit = enumerate_clusters(honeycomb_lattice(; edge_colored=true), 5)

function strip_edge_colors(g::ColoredGraph)
    uncolored_edges = [(u, v, 1) for (u, v, _) in expanded_edges(g)]
    return canonical_form(ColoredGraph(vertex_colors(g), uncolored_edges))
end

kit_sum_by_iso = Dict{ColoredGraph,BigInt}()
for c in hc_kit
    base = strip_edge_colors(c.graph)
    kit_sum_by_iso[base] = get(kit_sum_by_iso, base, BigInt(0)) + c.lattice_constant
end

# Exact multiplicity conservation for every isotropic honeycomb cluster up to 5 sites:
@assert length(kit_sum_by_iso) == length(hc_iso)
for c in hc_iso
    @assert kit_sum_by_iso[c.graph] == c.lattice_constant
end

# Verify Kitaev embedding matrix and Mobius inversion as well:
M_kit = embedding_matrix(hc_kit)
L_kit = [c.lattice_constant for c in hc_kit]
W_kit = mobius_weights(hc_kit)
@assert M_kit * W_kit == L_kit

hc_comparison = NamedTuple[]
for k in 1:5
    si = filter(c -> num_vertices(c.graph) == k, hc_iso)
    sk = filter(c -> num_vertices(c.graph) == k, hc_kit)
    push!(
        hc_comparison,
        (;
            sites=k,
            iso_classes=length(si),
            kitaev_classes=length(sk),
            embeddings_per_unit_cell=sum(c.lattice_constant for c in si),
            conservation_ok=(
                sum(c.lattice_constant for c in sk) == sum(c.lattice_constant for c in si)
            ),
        ),
    )
end
@assert [row.iso_classes for row in hc_comparison] == [1, 1, 1, 2, 2]
@assert [row.kitaev_classes for row in hc_comparison] == [1, 3, 3, 10, 18]
hc_comparison
````

We visualize a selection of the edge-colored Kitaev honeycomb clusters of sizes 2 through 4
(all 3 colored dimers, all 3 colored 3-site wedges, the unique $J_x J_y J_z$ Y-star, and 5
representative 4-site chains), coloring $J_x, J_y, J_z$ bonds in blue, vermilion, and green.

````@example nlce_frustrated_lattice
function draw_kitaev_cluster!(ax, cluster::LatticeCluster)
    g = cluster.graph
    n = num_vertices(g)
    sg = Graphs.SimpleGraph(n)
    palette = (
        RGBf(0.12, 0.47, 0.71),  # J_x (color 1)
        RGBf(0.84, 0.15, 0.16),  # J_y (color 2)
        RGBf(0.17, 0.63, 0.17),  # J_z (color 3)
    )
    edge_color_map = Dict{Tuple{Int,Int},RGBf}()
    for e in edge_entries(g)
        Graphs.add_edge!(sg, e.src, e.dst)
        edge_color_map[(min(e.src, e.dst), max(e.src, e.dst))] = palette[e.color]
    end
    ecolors = [
        edge_color_map[(
            min(Graphs.src(e), Graphs.dst(e)), max(Graphs.src(e), Graphs.dst(e))
        )] for e in Graphs.edges(sg)
    ]
    graphplot!(
        ax,
        sg;
        layout=NL.Align(NL.Spring()),
        edge_color=ecolors,
        edge_width=3.0,
        node_size=12,
        node_color=:black,
    )
    ax.title = "N=$(n), L=$(cluster.lattice_constant), |Aut|=$(cluster.automorphism_order)"
    ax.titlesize = 11
    hidedecorations!(ax)
    hidespines!(ax)
    ax.aspect = DataAspect()
    return ax
end

kitaev_showcase = vcat(
    filter(c -> num_vertices(c.graph) in (2, 3), hc_kit),
    filter(c -> num_vertices(c.graph) == 4, hc_kit)[1:6],
)
fig_kit = Figure(; size=(780, 560))
Label(
    fig_kit[0, 1:4],
    "Kitaev Honeycomb Colored Clusters (blue = Jx, red = Jy, green = Jz)";
    fontsize=15,
    font=:bold,
)
for (idx, cl) in enumerate(kitaev_showcase)
    row = div(idx - 1, 4) + 1
    col = mod1(idx, 4)
    draw_kitaev_cluster!(Axis(fig_kit[row, col]), cl)
end
fig_kit
````

## 3. 2D Square Ising Model NLCE vs. Exact Onsager Solution

To verify the full NLCE pipeline end-to-end, we compute the free energy per site
$-\beta f(\beta) = \lim_{N \to \infty} \frac{1}{N} \ln Z_N(\beta)$ and internal energy per
site $u(\beta) = \lim_{N \to \infty} \frac{1}{N} \langle H \rangle$ of the ferromagnetic
2D square classical Ising model $H = -J \sum_{\langle u, v \rangle} s_u s_v$ ($J = 1$,
$s_v \in \{-1, +1\}$).

Because every cluster up to order 6 has at most $2^6 = 64$ spin configurations, its exact
partition function $Z(C, \beta)$ and average energy $E(C, \beta)$ evaluate in microseconds.

````@example nlce_frustrated_lattice
function ising_cluster_observables(g::ColoredGraph, beta::Float64)
    n = num_vertices(g)
    edges = [(e.src, e.dst) for e in edge_entries(g)]
    nstates = 1 << n
    energies = Vector{Float64}(undef, nstates)
    emin = Inf
    for mask in 0:(nstates - 1)
        E = 0.0
        for (u, v) in edges
            su = ((mask >> (u - 1)) & 1) == 1 ? 1.0 : -1.0
            sv = ((mask >> (v - 1)) & 1) == 1 ? 1.0 : -1.0
            E -= su * sv
        end
        energies[mask + 1] = E
        E < emin && (emin = E)
    end
    Z_shifted = 0.0
    E_num = 0.0
    for E in energies
        w = exp(-beta * (E - emin))
        Z_shifted += w
        E_num += E * w
    end
    lnZ = -beta * emin + log(Z_shifted)
    E_avg = E_num / Z_shifted
    return lnZ, E_avg
end
````

Onsager's exact 2D square Ising free energy per site [Onsager1944](@cite) follows from a
single smooth 1D integral over $\theta \in [0, \pi]$:

````@example nlce_frustrated_lattice
function onsager_neg_beta_f(beta::Float64; npts::Int=200)
    k = 2.0 * sinh(2.0 * beta) / cosh(2.0 * beta)^2
    k2 = min(k * k, 1.0)
    h = pi / npts
    acc = 0.0
    for i in 1:npts
        theta = (i - 0.5) * h
        s = sin(theta)
        acc += log(0.5 * (1.0 + sqrt(max(0.0, 1.0 - k2 * s * s))))
    end
    return log(2.0 * cosh(2.0 * beta)) + acc * (h / (2.0 * pi))
end

function onsager_energy(beta::Float64)
    delta = 1e-6
    return -(onsager_neg_beta_f(beta + delta) - onsager_neg_beta_f(beta - delta)) /
           (2.0 * delta)
end
````

Precompute exact topological weights $W_{\text{top}}^{(n_{\max})}$ for each NLCE truncation
order $n_{\max} \in \{2, 3, 4, 5, 6\}$ using the precomputed `M_sq` submatrices:

````@example nlce_frustrated_lattice
orders = [2, 3, 4, 5, 6]
order_indices = [findall(c -> num_vertices(c.graph) <= ord, sq_clusters) for ord in orders]
order_weights = [
    Float64.(mobius_weights(M_sq[idxs, idxs], L_sq[idxs])) for idxs in order_indices
]

betas = collect(range(0.05, 0.42; length=38))
nlce_neg_beta_f = Dict(ord => zeros(length(betas)) for ord in orders)
nlce_energy = Dict(ord => zeros(length(betas)) for ord in orders)

for (bidx, beta) in enumerate(betas)
    lnZ_all = Vector{Float64}(undef, m_sq)
    E_all = Vector{Float64}(undef, m_sq)
    for cid in 1:m_sq
        lnZ_all[cid], E_all[cid] = ising_cluster_observables(sq_clusters[cid].graph, beta)
    end
    for (ord, idxs, W) in zip(orders, order_indices, order_weights)
        f_val = 0.0
        u_val = 0.0
        for (k, cid) in enumerate(idxs)
            wk = W[k]
            f_val += wk * lnZ_all[cid]
            u_val += wk * E_all[cid]
        end
        nlce_neg_beta_f[ord][bidx] = f_val
        nlce_energy[ord][bidx] = u_val
    end
end

exact_neg_beta_f = [onsager_neg_beta_f(b) for b in betas]
exact_energy = [onsager_energy(b) for b in betas]

# Verify systematic order-by-order convergence at beta = 0.25 and beta = 0.35.
# In zero magnetic field, ln Z of any tree cluster is strictly additive in sites and bonds,
# so orders 3 and 5 add no correction beyond orders 2 and 4; convergence jumps at even
# orders as the 4-site plaquette (order 4) and 6-site double plaquette (order 6) enter:
idx_025 = findfirst(b -> isapprox(b, 0.25; atol=1e-6), betas)
idx_035 = findfirst(b -> isapprox(b, 0.35; atol=1e-6), betas)
err_025 = [abs(nlce_neg_beta_f[ord][idx_025] - exact_neg_beta_f[idx_025]) for ord in orders]
err_035 = [abs(nlce_neg_beta_f[ord][idx_035] - exact_neg_beta_f[idx_035]) for ord in orders]
@assert isapprox(err_025[1], err_025[2]; atol=1e-12)
@assert isapprox(err_025[3], err_025[4]; atol=1e-12)
@assert err_025[end] < 2e-4
@assert err_035[end] < 2e-3
@assert err_025[end] < err_025[3] < err_025[1]

convergence_table = [
    (;
        order=ord,
        clusters=length(idxs),
        err_beta_025=round(e25; sigdigits=3),
        err_beta_035=round(e35; sigdigits=3),
    ) for (ord, idxs, e25, e35) in zip(orders, order_indices, err_025, err_035)
]
convergence_table
````

Finally, we plot the NLCE convergence of the 2D square Ising internal energy per site
$u(\beta)$ and the log-scale free-energy error against Onsager's exact solution.

````@example nlce_frustrated_lattice
beta_c = 0.5 * log(1.0 + sqrt(2.0))
fig_nlce = Figure(; size=(840, 380))

ax1 = Axis(
    fig_nlce[1, 1];
    xlabel="Inverse temperature βJ",
    ylabel="Internal energy per site u(β)",
    title="2D Square Ising NLCE Convergence",
)
for ord in orders
    lines!(ax1, betas, nlce_energy[ord]; label="NLCE order $ord", linewidth=1.8)
end
lines!(
    ax1,
    betas,
    exact_energy;
    label="Exact (Onsager)",
    color=:black,
    linestyle=:dash,
    linewidth=2.2,
)
vlines!(ax1, [beta_c]; color=:gray50, linestyle=:dot, label="βc ≈ 0.441")
axislegend(ax1; position=:lb, labelsize=10)

ax2 = Axis(
    fig_nlce[1, 2];
    xlabel="Inverse temperature βJ",
    ylabel="log10 |Δ(-βf)|",
    title="Free-Energy Error vs. Exact Onsager",
)
for ord in orders
    errs = [
        log10(max(abs(nlce_neg_beta_f[ord][i] - exact_neg_beta_f[i]), 1e-15)) for
        i in eachindex(betas)
    ]
    lines!(ax2, betas, errs; label="Order $ord", linewidth=1.8)
end
axislegend(ax2; position=:rb, labelsize=10)

fig_nlce
````

---

*This page was generated using [Literate.jl](https://github.com/fredrikekre/Literate.jl).*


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

This example builds a self-contained NLCE pipeline on top of `GraphCombinations.jl`'s core
primitives ([`CanonicalizationWorkspace`](@ref), [`GraphBuilder`](@ref),
[`canonicalize!`](@ref), and [`count_embeddings`](@ref)) to:

1. Implement a compact 2D lattice builder, Redelmeier connected-cluster enumerator with
   `0 B` workspace deduplication, and upper-triangular Mobius inclusion-exclusion solver.
2. Reproduce exact 2D square site-cluster counts (OEIS A001168) [Redelmeier1981, Tang2013](@cite)
   and verify the embedding matrix and Mobius inversion weights.
3. Quantify bond-anisotropy cluster splitting on the Kitaev honeycomb lattice [Kitaev2006](@cite)
   with exact multiplicity conservation $\sum_{C' \mapsto C} L_{\text{Kitaev}}(C') = L_{\text{iso}}(C)$.
4. Run an exact 2D classical Ising NLCE up to order 6 and verify convergence onto Onsager's
   exact thermodynamic-limit solution [Onsager1944](@cite).

````@example nlce_frustrated_lattice
using GraphCombinations, Graphs, GraphMakie, CairoMakie
import GraphMakie.NetworkLayout as NL
````

## 1. Self-Contained Lattice Builder, Redelmeier Enumeration, and Mobius Inversion

A translation-invariant 2D lattice is defined by the number of sublattice sites per unit
cell and a list of undirected bonds `(src_sub, dst_sub, (dx, dy), edge_color)`. Expanding
a finite ball of graph radius `max_size - 1` around the origin unit cell and ordering sites
lexicographically by `(x, y, sub)` guarantees that every translational equivalence class of
connected clusters has a unique representative whose minimum vertex lies in the origin cell.

````@example nlce_frustrated_lattice
struct PeriodicLattice2D
    num_sublattices::Int
    bonds::Vector{Tuple{Int,Int,Tuple{Int,Int},Int}}
end

square_lattice() = PeriodicLattice2D(1, [(1, 1, (1, 0), 1), (1, 1, (0, 1), 1)])

function honeycomb_lattice(; edge_colored::Bool=false)
    c2 = edge_colored ? 2 : 1
    c3 = edge_colored ? 3 : 1
    return PeriodicLattice2D(2, [(1, 2, (0, 0), 1), (1, 2, (1, 0), c2), (1, 2, (0, 1), c3)])
end

function build_lattice_ball(lat::PeriodicLattice2D, radius::Int)
    steps = [Tuple{Tuple{Int,Int},Int,Int}[] for _ in 1:(lat.num_sublattices)]
    for (s1, s2, delta, col) in lat.bonds
        push!(steps[s1], (delta, s2, col))
        push!(steps[s2], ((-delta[1], -delta[2]), s1, col))
    end

    seen = Set{Tuple{Int,Int,Int}}()
    sites = Tuple{Int,Int,Int}[]
    dists = Int[]
    for sub in 1:(lat.num_sublattices)
        key = (0, 0, sub)
        push!(seen, key)
        push!(sites, key)
        push!(dists, 0)
    end

    head = 1
    while head <= length(sites)
        x, y, sub = sites[head]
        dist = dists[head]
        head += 1
        dist == radius && continue
        for ((dx, dy), target_sub, _) in steps[sub]
            nxt = (x + dx, y + dy, target_sub)
            if !(nxt in seen)
                push!(seen, nxt)
                push!(sites, nxt)
                push!(dists, dist + 1)
            end
        end
    end

    sort!(sites)
    idx_of = Dict{Tuple{Int,Int,Int},Int}(site => i for (i, site) in enumerate(sites))
    n = length(sites)
    adj = [Tuple{Int,Int}[] for _ in 1:n]
    for (u, (x, y, sub)) in enumerate(sites)
        for ((dx, dy), target_sub, col) in steps[sub]
            v = get(idx_of, (x + dx, y + dy, target_sub), 0)
            v > 0 && push!(adj[u], (v, col))
        end
        sort!(adj[u])
    end
    roots = [idx_of[(0, 0, sub)] for sub in 1:(lat.num_sublattices)]
    return adj, roots
end

struct LatticeCluster
    graph::ColoredGraph
    lattice_constant::BigInt
    automorphism_order::BigInt
end
````

Redelmeier's algorithm [Redelmeier1981](@cite) visits each rooted connected subgraph once.
To deduplicate isomorphic clusters without allocating on hits, we reuse a single
[`CanonicalizationWorkspace`](@ref) and [`GraphBuilder`](@ref), hash the canonical edge
list from [`canonicalize!`](@ref), and materialize [`canonical_form`](@ref) only when a
new topological class is first discovered.

````@example nlce_frustrated_lattice
function _matches_canon(
    g::ColoredGraph, nv::Int, ne::Int, canon_edges::Vector{NTuple{3,Int}}
)
    num_vertices(g) == nv && num_edges(g) == ne || return false
    pos = 1
    for e in edge_entries(g)
        for _ in 1:(e.multiplicity)
            pos <= ne || return false
            canon_edges[pos] == (e.src, e.dst, e.color) || return false
            pos += 1
        end
    end
    return pos == ne + 1
end

function enumerate_clusters(lat::PeriodicLattice2D, max_size::Int)
    adj, roots = build_lattice_ball(lat, max(0, max_size - 1))
    n = length(adj)

    ws = CanonicalizationWorkspace()
    builder = GraphBuilder{ColoredGraph}()
    canon_edges = NTuple{3,Int}[]
    graphs = ColoredGraph[]
    counts = BigInt[]
    aut_orders = BigInt[]
    buckets = Dict{UInt64,Vector{Int}}()

    local_id = zeros(Int, n)
    selected = Int[]

    function record_selected!()
        empty!(builder)
        k = length(selected)
        for _ in 1:k
            push_vertex!(builder, 1)
        end
        for i in 1:k
            u = selected[i]
            for (v, col) in adj[u]
                j = local_id[v]
                j > i && push!(builder, (i, j, col))
            end
        end

        c = canonicalize!(ws, builder)
        ne = length(builder.sources)
        resize!(canon_edges, ne)
        for idx in 1:ne
            ru = canonical_rank(c, builder.sources[idx])
            rv = canonical_rank(c, builder.targets[idx])
            u, v = ru <= rv ? (ru, rv) : (rv, ru)
            canon_edges[idx] = (u, v, builder.edge_colors[idx])
        end
        ne > 1 && sort!(canon_edges)

        h = UInt64(0xcbf29ce484222325)
        mix(x, v) = (x ⊻ reinterpret(UInt64, Int64(v))) * UInt64(0x100000001b3)
        h = mix(mix(h, k), ne)
        for (eu, ev, ec) in canon_edges
            h = mix(mix(mix(h, eu), ev), ec)
        end

        bucket = get(buckets, h, nothing)
        if bucket !== nothing
            for cid in bucket
                if _matches_canon(graphs[cid], k, ne, canon_edges)
                    counts[cid] += 1
                    return nothing
                end
            end
            push!(graphs, canonical_form(builder, c))
            push!(counts, BigInt(1))
            push!(aut_orders, group_order(c))
            push!(bucket, length(graphs))
        else
            push!(graphs, canonical_form(builder, c))
            push!(counts, BigInt(1))
            push!(aut_orders, group_order(c))
            buckets[h] = Int[length(graphs)]
        end
        return nothing
    end

    seen = falses(n)
    untried = Int[]
    popped = Int[]

    function redelmeier_dfs!(root::Int)
        popped_mark = length(popped)
        while !isempty(untried)
            v = pop!(untried)
            push!(popped, v)
            push!(selected, v)
            local_id[v] = length(selected)

            record_selected!()

            if length(selected) < max_size
                untried_mark = length(untried)
                for (w, _) in adj[v]
                    if w > root && !seen[w]
                        seen[w] = true
                        push!(untried, w)
                    end
                end
                redelmeier_dfs!(root)
                while length(untried) > untried_mark
                    w = pop!(untried)
                    seen[w] = false
                end
            end

            pop!(selected)
            local_id[v] = 0
        end
        while length(popped) > popped_mark
            push!(untried, pop!(popped))
        end
        return nothing
    end

    for root in roots
        fill!(seen, false)
        empty!(untried)
        empty!(popped)
        empty!(selected)
        seen[root] = true
        push!(selected, root)
        local_id[root] = 1
        record_selected!()
        if max_size > 1
            for (w, _) in adj[root]
                if w > root && !seen[w]
                    seen[w] = true
                    push!(untried, w)
                end
            end
            redelmeier_dfs!(root)
        end
        local_id[root] = 0
    end

    clusters = [
        LatticeCluster(graphs[i], counts[i], aut_orders[i]) for i in eachindex(graphs)
    ]
    sort!(clusters; by=c -> (num_vertices(c.graph), num_edges(c.graph), c.graph))
    return clusters
end
````

Subcluster embedding counts use [`count_embeddings`](@ref) (Grochow-Kellis BSGS
symmetry-breaking [Grochow2007](@cite)), and the topological NLCE weights solve the unit
upper-triangular Mobius inclusion-exclusion system $M W_{\text{top}} = L$ by
back-substitution:

````@example nlce_frustrated_lattice
function embedding_matrix(clusters::AbstractVector{LatticeCluster})
    m = length(clusters)
    M = zeros(BigInt, m, m)
    for i in 1:m
        M[i, i] = BigInt(1)
    end
    for j in 1:m
        nv_j = num_vertices(clusters[j].graph)
        ne_j = num_edges(clusters[j].graph)
        for i in 1:(j - 1)
            nv_i = num_vertices(clusters[i].graph)
            ne_i = num_edges(clusters[i].graph)
            if nv_i < nv_j && ne_i <= ne_j
                M[i, j] = count_embeddings(
                    clusters[i].graph, clusters[j].graph; induced=true
                )
            end
        end
    end
    return M
end

function mobius_weights(M::AbstractMatrix, L::AbstractVector)
    m = length(L)
    T = promote_type(eltype(M), eltype(L))
    W = Vector{T}(undef, m)
    for i in m:-1:1
        acc = convert(T, L[i])
        for j in (i + 1):m
            iszero(M[i, j]) || (acc -= M[i, j] * W[j])
        end
        W[i] = acc
    end
    return W
end
````

## 2. 2D Square Lattice Site Clusters (OEIS A001168)

Running `enumerate_clusters` on the 2D square lattice through order 6 reproduces the exact
fixed polyomino counts (OEIS A001168) and distinct topological cluster counts.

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
[`count_embeddings`](@ref) and solve for the topological NLCE weights
$W_{\text{top}} = M^{-1} L$.

````@example nlce_frustrated_lattice
M_sq = embedding_matrix(sq_clusters)
L_sq = [c.lattice_constant for c in sq_clusters]
W_sq = mobius_weights(M_sq, L_sq)

# Verify unit upper-triangular structure and exact Mobius inversion M * W_top == L:
m_sq = length(sq_clusters)
@assert all(M_sq[i, i] == 1 for i in 1:m_sq)
@assert all(iszero(M_sq[i, j]) for i in 1:m_sq for j in 1:(i - 1))
@assert M_sq * W_sq == L_sq

# Spot-check: the 2-site dimer embeds 4 times into the 4-site square plaquette:
dimer_idx = findfirst(c -> num_vertices(c.graph) == 2, sq_clusters)
plaquette_idx = findfirst(
    c -> num_vertices(c.graph) == 4 && num_edges(c.graph) == 4, sq_clusters
)
@assert count_embeddings(sq_clusters[dimer_idx].graph, sq_clusters[plaquette_idx].graph) ==
    4

ord4_idxs = findall(c -> num_vertices(c.graph) <= 4, sq_clusters)
(;
    total_classes=m_sq,
    dimers_in_plaquette=M_sq[dimer_idx, plaquette_idx],
    topological_weights_order4=mobius_weights(M_sq[ord4_idxs, ord4_idxs], L_sq[ord4_idxs]),
)
````

## 3. Isotropic vs. Kitaev Honeycomb Cluster Splitting

In the Kitaev honeycomb model [Kitaev2006](@cite), the three nearest-neighbor bond
directions carry distinct spin interactions $J_x, J_y, J_z$. Passing `edge_colored=true`
to `honeycomb_lattice` assigns native edge colors `1`, `2`, `3` to the three geometric edge
orientations of the hexagonal lattice, modeling the $J_x, J_y, J_z$ bonds. Because edge
colors break the $C_3$ rotational symmetry of the honeycomb lattice, each isotropic cluster
$C$ splits into several colored Kitaev clusters $C'$ while conserving total embeddings per
unit cell:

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
W_kit = mobius_weights(M_kit, L_kit)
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
function kitaev_honeycomb_positions(g::ColoredGraph)
    n = num_vertices(g)
    adj = [Tuple{Int,Int}[] for _ in 1:n]
    for e in edge_entries(g)
        push!(adj[e.src], (e.dst, e.color))
        push!(adj[e.dst], (e.src, e.color))
    end
    # Three honeycomb bond directions separated by 120° (flipped on sublattice B):
    bond_dirs = (
        Point2f(0.0, 1.0), Point2f(sqrt(3.0) / 2, -0.5), Point2f(-sqrt(3.0) / 2, -0.5)
    )
    pos = fill(Point2f(0.0, 0.0), n)
    parity = zeros(Int, n)
    parity[1] = 1
    queue = Int[1]
    head = 1
    while head <= length(queue)
        u = queue[head]
        head += 1
        for (v, col) in adj[u]
            if parity[v] == 0
                parity[v] = -parity[u]
                pos[v] = pos[u] + Float32(parity[u]) * bond_dirs[col]
                push!(queue, v)
            end
        end
    end
    return pos
end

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
    pts = kitaev_honeycomb_positions(g)
    graphplot!(
        ax,
        sg;
        layout=Returns(pts),
        edge_color=ecolors,
        edge_width=3.2,
        node_size=12,
        node_color=RGBf(0.15, 0.17, 0.20),
    )
    xs = first.(pts)
    ys = last.(pts)
    span = max(maximum(xs) - minimum(xs), maximum(ys) - minimum(ys), 1.4)
    xm = 0.5 * (minimum(xs) + maximum(xs))
    ym = 0.5 * (minimum(ys) + maximum(ys))
    xlims!(ax, xm - 0.75 * span, xm + 0.75 * span)
    ylims!(ax, ym - 0.75 * span, ym + 0.75 * span)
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

## 4. 2D Square Ising Model NLCE vs. Exact Onsager Solution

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


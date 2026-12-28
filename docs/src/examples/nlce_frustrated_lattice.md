```@meta
EditURL = "../../../examples/nlce_frustrated_lattice.jl"
```

# Numerical Linked-Cluster Expansions on 2D and Kitaev Lattices

Numerical linked-cluster expansions (NLCE) compute thermodynamic-limit lattice observables
from exact finite-cluster calculations [Rigol2006, Tang2013](@cite). Any extensive
observable per unit cell expands over connected cluster topologies $C$,

$$O_{\text{lattice}} = \sum_C L(C)\, W_O(C), \qquad W_O(C) = O(C) - \sum_{S \subsetneq C} M(S, C)\, W_O(S),$$

where $L(C)$ counts embeddings of $C$ per unit cell and $M(S, C)$ counts induced embeddings
of $S$ in $C$. Solving $M W_{\text{top}} = L$ yields the topological weights once per
lattice so that $O_{\text{lattice}} = \sum_C W_{\text{top}}(C)\, O(C)$.

[`count_embeddings`](@ref) computes exact induced subcluster multiplicities via
Grochow-Kellis BSGS symmetry-breaking [Grochow2007](@cite); for example, a dimer embeds
four ways into a square plaquette:

````@example nlce_frustrated_lattice
using GraphCombinations, CairoMakie

dimer = ColoredGraph(2, [1 => 2])
plaquette = ColoredGraph(4, [1 => 2, 2 => 3, 3 => 4, 4 => 1])
count_embeddings(dimer, plaquette; induced=true)
````

## 1. Workspace Deduplication, Redelmeier Enumeration, and Mobius Inversion

During Redelmeier cluster enumeration [Redelmeier1981](@cite), `record_cluster!` reuses a
single [`CanonicalizationWorkspace`](@ref) and [`GraphBuilder`](@ref):
[`canonical_hash128!`](@ref) deduplicates hits without allocation, and [`canonicalize!`](@ref)
materializes a canonical [`ColoredGraph`](@ref) only when a new class is discovered.

````@example nlce_frustrated_lattice
function record_cluster!(ws, builder, adj, selected, local_id, graphs, counts, class_of)
    empty!(builder)
    foreach(_ -> push_vertex!(builder, 1), selected)
    for (i, u) in enumerate(selected), (v, col) in adj[u]
        local_id[v] > i && push!(builder, (i, local_id[v], col))
    end
    h = canonical_hash128!(ws, builder)
    cid = get(class_of, h, 0)
    if cid != 0
        counts[cid] += 1
    else
        push!(graphs, canonical_form(builder, canonicalize!(ws, builder)))
        push!(counts, 1)
        class_of[h] = length(graphs)
    end
end

function embedding_matrix(graphs::Vector{ColoredGraph})
    m = length(graphs)
    M = [i == j ? 1 : 0 for i in 1:m, j in 1:m]
    for j in 1:m, i in 1:(j - 1)
        if num_vertices(graphs[i]) < num_vertices(graphs[j]) &&
            num_edges(graphs[i]) <= num_edges(graphs[j])
            M[i, j] = Int(count_embeddings(graphs[i], graphs[j]; induced=true))
        end
    end
    return M
end

function mobius_weights(M::Matrix{Int}, L::Vector{Int})
    W = copy(L)
    for i in (length(L) - 1):-1:1, j in (i + 1):length(L)
        W[i] -= M[i, j] * W[j]
    end
    return W
end

function build_lattice_ball(num_sub::Int, bonds, radius::Int)
    steps = [NTuple{4,Int}[] for _ in 1:num_sub]
    for (s1, s2, dx, dy, col) in bonds
        push!(steps[s1], (dx, dy, s2, col))
        push!(steps[s2], (-dx, -dy, s1, col))
    end
    dists = Dict((0, 0, s) => 0 for s in 1:num_sub)
    sites, head = [(0, 0, s) for s in 1:num_sub], 1
    while head <= length(sites)
        x, y, sub = sites[head]
        d = dists[sites[head]]
        head += 1
        d == radius && continue
        for (dx, dy, ts, _) in steps[sub]
            nxt = (x + dx, y + dy, ts)
            haskey(dists, nxt) && continue
            dists[nxt] = d + 1
            push!(sites, nxt)
        end
    end
    sort!(sites)
    idx = Dict(s => i for (i, s) in enumerate(sites))
    adj = [
        sort!([
            (idx[(x + dx, y + dy, ts)], c) for
            (dx, dy, ts, c) in steps[sub] if haskey(idx, (x + dx, y + dy, ts))
        ]) for (x, y, sub) in sites
    ]
    return adj, [idx[(0, 0, s)] for s in 1:num_sub]
end

function enumerate_clusters(num_sub::Int, bonds, max_size::Int)
    adj, roots = build_lattice_ball(num_sub, bonds, max(0, max_size - 1))
    ws, builder = CanonicalizationWorkspace(), GraphBuilder{ColoredGraph}()
    graphs, counts, class_of = ColoredGraph[], Int[], Dict{UInt128,Int}()
    local_id = zeros(Int, length(adj))
    function dfs!(root, seen, selected, untried, popped)
        popped_mark = length(popped)
        while !isempty(untried)
            v = pop!(untried)
            push!(popped, v)
            push!(selected, v)
            local_id[v] = length(selected)
            record_cluster!(ws, builder, adj, selected, local_id, graphs, counts, class_of)
            if length(selected) < max_size
                untried_mark = length(untried)
                for (w, _) in adj[v]
                    if w > root && !seen[w]
                        seen[w] = true
                        push!(untried, w)
                    end
                end
                dfs!(root, seen, selected, untried, popped)
                while length(untried) > untried_mark
                    seen[pop!(untried)] = false
                end
            end
            local_id[pop!(selected)] = 0
        end
        while length(popped) > popped_mark
            push!(untried, pop!(popped))
        end
    end
    for root in roots
        seen = falses(length(adj))
        seen[root] = true
        dfs!(root, seen, Int[], Int[root], Int[])
    end
    perm = sortperm(graphs; by=g -> (num_vertices(g), num_edges(g), g))
    return graphs[perm], counts[perm]
end
````

## 2. 2D Square Ising NLCE vs. Onsager's Exact Solution

Connected square-lattice clusters through order $6$ reproduce OEIS A001168
[Redelmeier1981, Tang2013](@cite). Evaluating the classical ferromagnetic Ising model
$H = -\sum_{\langle u, v \rangle} s_u s_v$ on each cluster yields the NLCE free energy
$-\beta f(\beta)$ and internal energy $u(\beta)$, converging onto Onsager's exact
solution [Onsager1944](@cite) as the $4$-site plaquette and $6$-site double plaquette enter.

````@example nlce_frustrated_lattice
sq_graphs, L_sq = enumerate_clusters(1, [(1, 1, 1, 0, 1), (1, 1, 0, 1, 1)], 6)
M_sq = embedding_matrix(sq_graphs)
W_sq = mobius_weights(M_sq, L_sq)
[
    (;
        sites=k,
        classes=count(g -> num_vertices(g) == k, sq_graphs),
        fixed_animals_L=sum(
            L_sq[i] for i in eachindex(sq_graphs) if num_vertices(sq_graphs[i]) == k
        ),
        mobius_exact=(M_sq * W_sq == L_sq),
    ) for k in 1:6
]

function ising_observables(g::ColoredGraph, beta::Float64)
    edges = [(e.src, e.dst) for e in edge_entries(g)]
    E = [
        -sum(
            (((m >> (u - 1)) & 1) == ((m >> (v - 1)) & 1) ? 1.0 : -1.0) for (u, v) in edges;
            init=0.0,
        ) for m in 0:((1 << num_vertices(g)) - 1)
    ]
    emin = minimum(E)
    w = exp.(-beta .* (E .- emin))
    Z = sum(w)
    return -beta * emin + log(Z), sum(E .* w) / Z
end

function onsager_neg_beta_f(beta::Float64; npts::Int=200)
    k2 = min((2.0 * sinh(2.0 * beta) / cosh(2.0 * beta)^2)^2, 1.0)
    h = pi / npts
    acc = sum(
        log(0.5 * (1.0 + sqrt(max(0.0, 1.0 - k2 * sin((i - 0.5) * h)^2)))) for i in 1:npts
    )
    return log(2.0 * cosh(2.0 * beta)) + acc * (h / (2.0 * pi))
end
function onsager_energy(b::Float64)
    return -(onsager_neg_beta_f(b + 1e-6) - onsager_neg_beta_f(b - 1e-6)) / 2e-6
end

betas = collect(range(0.05, 0.42; length=38))
obs = [ising_observables(g, b) for g in sq_graphs, b in betas]
exact_f, exact_u = onsager_neg_beta_f.(betas), onsager_energy.(betas)

fig = Figure(; size=(840, 350))
ax1 = Axis(
    fig[1, 1];
    xlabel="Inverse temperature βJ",
    ylabel="Internal energy u(β)",
    title="2D Square Ising NLCE Convergence",
)
ax2 = Axis(
    fig[1, 2];
    xlabel="Inverse temperature βJ",
    ylabel="|Δ(-βf)|",
    title="Free-Energy Error vs. Onsager",
    yscale=log10,
)
for ord in (2, 4, 6)
    idxs = findall(g -> num_vertices(g) <= ord, sq_graphs)
    W = mobius_weights(M_sq[idxs, idxs], L_sq[idxs])
    f_vec = [
        sum(W[k] * obs[i, bi][1] for (k, i) in enumerate(idxs)) for bi in eachindex(betas)
    ]
    u_vec = [
        sum(W[k] * obs[i, bi][2] for (k, i) in enumerate(idxs)) for bi in eachindex(betas)
    ]
    lines!(ax1, betas, u_vec; label="NLCE order $ord", linewidth=2.0)
    lines!(
        ax2, betas, max.(abs.(f_vec .- exact_f), 1e-15); label="Order $ord", linewidth=2.0
    )
end
lines!(
    ax1,
    betas,
    exact_u;
    label="Exact (Onsager)",
    color=:black,
    linestyle=:dash,
    linewidth=2.2,
)
vlines!(
    ax1, [0.5 * log(1.0 + sqrt(2.0))]; color=:gray50, linestyle=:dot, label="βc ≈ 0.441"
)
axislegend(ax1; position=:lb, labelsize=10)
axislegend(ax2; position=:rb, labelsize=10)
fig
````

## 3. Kitaev Honeycomb 3-Color Cluster Splitting

In the Kitaev honeycomb model [Kitaev2006](@cite), anisotropic couplings $J_x, J_y, J_z$
map to native `ColoredGraph` edge colors `1`, `2`, `3`. Breaking $C_3$ rotational
symmetry splits each isotropic cluster $C$ into colored classes $C'$ while conserving
total embeddings per unit cell, $\sum_{C' \mapsto C} L_{\text{Kitaev}}(C') = L_{\text{iso}}(C)$.

````@example nlce_frustrated_lattice
hc_bonds(c::Bool) = [(1, 2, 0, 0, 1), (1, 2, 1, 0, c ? 2 : 1), (1, 2, 0, 1, c ? 3 : 1)]
iso_graphs, L_iso = enumerate_clusters(2, hc_bonds(false), 5)
kit_graphs, L_kit = enumerate_clusters(2, hc_bonds(true), 5)

kit_by_iso = Dict{ColoredGraph,Int}()
for (g, mult) in zip(kit_graphs, L_kit)
    base = canonical_form(
        ColoredGraph(vertex_colors(g), [(u, v, 1) for (u, v, _) in expanded_edges(g)])
    )
    kit_by_iso[base] = get(kit_by_iso, base, 0) + mult
end
exact_split = all(kit_by_iso[g] == mult for (g, mult) in zip(iso_graphs, L_iso))
M_kit = embedding_matrix(kit_graphs)
W_kit = mobius_weights(M_kit, L_kit)

[
    (;
        sites=k,
        iso_classes=count(g -> num_vertices(g) == k, iso_graphs),
        kitaev_classes=count(g -> num_vertices(g) == k, kit_graphs),
        embeddings=sum(
            L_iso[i] for i in eachindex(iso_graphs) if num_vertices(iso_graphs[i]) == k
        ),
        conservation_ok=exact_split,
        mobius_exact=(M_kit * W_kit == L_kit),
    ) for k in 1:5
]
````

---

*This page was generated using [Literate.jl](https://github.com/fredrikekre/Literate.jl).*


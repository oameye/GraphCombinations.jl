```@meta
EditURL = "../../../examples/symmetry_reduction_optimization.jl"
```

# Symmetry Reduction in Semidefinite, SAT, and Mixed-Integer Optimization

Across continuous and discrete optimization, one graph-theoretic mechanism shrinks problem
size: encode an instance as a colored graph, compute $\Gamma = \operatorname{Aut}(G)$ via
[`automorphism_group`](@ref), and collapse redundant matrix entries or isomorphic search
branches using [`edge_orbits`](@ref) and [`project_invariant`](@ref).

````@example symmetry_reduction_optimization
using GraphCombinations, CairoMakie, LinearAlgebra
````

## 1. Lovász $\vartheta$ SDP 2-Orbit Reduction via Reynolds Projection

For an $n$-vertex graph $G = (V, E)$, the Lovász theta number solves the primal-dual SDP

$$\vartheta(G) = \max \{ \langle J, X \rangle : X \in \mathcal{S}^n_+,\; \operatorname{tr}(X) = 1,\; X_{ij} = 0 \text{ for } \{i, j\} \in E \},$$
$$\vartheta(G) = \min \{ \lambda_{\max}(Z) : Z \in \mathcal{S}^n,\; Z_{ij} = 1 \text{ whenever } i = j \text{ or } \{i, j\} \notin E \}.$$

By Reynolds averaging over $\Gamma = \operatorname{Aut}(G)$ [Gatermann2004](@cite), an
optimal matrix exists in the $\Gamma$-invariant 2-orbit subspace returned by
[`project_invariant`](@ref). We build the 5-cycle $C_5$ and the 10-vertex Petersen graph
$K(5, 2)$ and compute their automorphism groups.

````@example symmetry_reduction_optimization
g_c5 = ColoredGraph(5, [i => mod1(i + 1, 5) for i in 1:5])
G_c5 = automorphism_group(g_c5)

pairs5 = [(i, j) for i in 1:5 for j in (i + 1):5]
g_pet = ColoredGraph(
    10, [a => b for a in 1:10 for b in (a + 1):10 if isdisjoint(pairs5[a], pairs5[b])]
)
G_pet = automorphism_group(g_pet)
(; c5_order=group_order(G_c5), petersen_order=group_order(G_pet))
````

Both graphs are distance-transitive of diameter 2, so [`edge_orbits`](@ref)`(g, G)` finds 1
edge orbit, and [`project_invariant`](@ref)`(G, M)` collapses all $n^2$ entries of any
$n \times n$ matrix $M$ onto just **3** constant 2-orbit classes (diagonal $I$, edges $A$,
and non-edges $J - I - A$). Because $X_{ij} = 0$ on edges and $\operatorname{tr}(X) = 1$,
the primal reduces to 1 scalar variable ($X = \frac{1}{n} I + c(J - I - A)$) and the dual to
1 scalar variable ($Z = J + y A$).

````@example symmetry_reduction_optimization
function adjacency_from_orbits(g::ColoredGraph, G::AutomorphismGroup)
    n = num_vertices(g)
    A = zeros(Float64, n, n)
    for orb in edge_orbits(g, G), (u, v, _) in orb
        A[u, v] = 1.0
        A[v, u] = 1.0
    end
    return A
end

function asymmetric_probe(n::Int)
    return [
        (i == j ? 1.0 : 0.0) + 0.12 * abs(i - j) + 0.06 * (i - j) for i in 1:n, j in 1:n
    ]
end

function lovasz_summary(
    name::String, g::ColoredGraph, G::AutomorphismGroup, c::Float64, y::Float64
)
    n = num_vertices(g)
    A = adjacency_from_orbits(g, G)
    J, Id = ones(Float64, n, n), Matrix{Float64}(I, n, n)
    X_star, Z_star = Id / n + c * (J - Id - A), J + y * A
    P_asym = project_invariant(G, asymmetric_probe(n))
    return (;
        graph=name,
        aut_order=group_order(G),
        matrix_entries=n^2,
        edge_orbits=length(edge_orbits(g, G)),
        two_orbit_dim=length(unique(round.(vec(P_asym); digits=10))),
        primal_theta=round(sum(X_star); digits=10),
        dual_theta=round(maximum(eigen(Symmetric(Z_star)).values); digits=10),
        reynolds_residual=round(norm(project_invariant(G, X_star) - X_star); sigdigits=2),
    )
end

[
    lovasz_summary("C5", g_c5, G_c5, (sqrt(5) - 1) / 10, -(5 - sqrt(5)) / 2),
    lovasz_summary("Petersen", g_pet, G_pet, 1 / 20, -2.0),
]
````

Plotting an asymmetric $10 \times 10$ matrix $M$ alongside `project_invariant(G_pet, M)`
visualizes the collapse from 100 entries to 3 block-constant 2-orbits:

````@example symmetry_reduction_optimization
M_pet = asymmetric_probe(10)
P_pet = project_invariant(G_pet, M_pet)
crange = (min(minimum(M_pet), minimum(P_pet)), max(maximum(M_pet), maximum(P_pet)))

fig = Figure(; size=(780, 330))
ax1 = Axis(
    fig[1, 1];
    title="Asymmetric M (100 entries)",
    xlabel="j",
    ylabel="i",
    yreversed=true,
    aspect=DataAspect(),
)
ax2 = Axis(
    fig[1, 2];
    title="project_invariant(G_pet, M) (3 two-orbits)",
    xlabel="j",
    yreversed=true,
    aspect=DataAspect(),
)
hm = heatmap!(ax1, 1:10, 1:10, M_pet'; colormap=:viridis, colorrange=crange)
heatmap!(ax2, 1:10, 1:10, P_pet'; colormap=:viridis, colorrange=crange)
Colorbar(fig[1, 3], hm; label="Entry value")
fig
````

## 2. Unified SAT and MIP Symmetry Detection

In both Boolean satisfiability (SAT) and binary mixed-integer programming (MIP), a formula
or constraint system on variables $x_1, \dots, x_N$ maps to one edge-colored literal
incidence graph: each variable $x_i$ has positive and negated literal vertices joined by a
negation/reflection edge (edge color 2), and each clause/constraint vertex (vertex color 2)
connects to its literals by incidence edges (edge color 1). Distinct edge colors prevent
binary clauses from masquerading as negation edges, eliminating spurious automorphisms
[Devriendt2016](@cite). Setting `allow_reflection=false` assigns separate vertex colors to
positive and negated literals so only pure variable permutations survive.

````@example symmetry_reduction_optimization
function literal_incidence_graph(
    nvars::Int, clauses::Vector{Vector{Int}}; allow_reflection::Bool=true
)
    lit_vertex(l::Int) = l > 0 ? l : nvars - l
    colors = if allow_reflection
        vcat(fill(1, 2 * nvars), fill(2, length(clauses)))
    else
        vcat(fill(1, nvars), fill(3, nvars), fill(2, length(clauses)))
    end
    edges = Tuple{Int,Int,Int}[(v, nvars + v, 2) for v in 1:nvars]
    for (ci, cl) in enumerate(clauses)
        cnode = 2 * nvars + ci
        for l in cl
            push!(edges, (cnode, lit_vertex(l), 1))
        end
    end
    return ColoredGraph(colors, edges)
end
````

On the Pigeonhole Principle $\mathrm{PHP}(4, 3)$ (4 pigeons, 3 holes; 12 Boolean variables,
22 clauses), `literal_incidence_graph` recovers the exact symmetry group $S_4 \times S_3$ of
order $4! \cdot 3! = 144$.

````@example symmetry_reduction_optimization
function php_cnf(m::Int)
    holes = m - 1
    var(p, h) = (p - 1) * holes + h
    clauses = [[var(p, h) for h in 1:holes] for p in 1:m]
    for h in 1:holes, p1 in 1:m, p2 in (p1 + 1):m
        push!(clauses, [-var(p1, h), -var(p2, h)])
    end
    return m * holes, clauses
end

nvars_php, clauses_php = php_cnf(4)
G_php = automorphism_group(literal_incidence_graph(nvars_php, clauses_php))
(; order=group_order(G_php), generators=num_generators(G_php))
````

Applying the same helper to a balanced 4-variable binary MIP with 8 parity-pair inequalities
($x_i + x_j \le 1$ and $(1 - x_i) + (1 - x_j) \le 1$ along the 4-cycle 1-2-4-3) compares
permutation-only symmetry ($D_4$, order 8) against reflection symmetry ($x_i \mapsto 1 - x_i$,
order 16). Any generator mapping a positive literal `i in 1:nvars` to a negated literal
`p[i] > nvars` witnesses a reflection symmetry; [`group_order`](@ref) and
[`num_generators`](@ref) report the group size and sparse generating set count.

````@example symmetry_reduction_optimization
mip_constraints = [[1, 2], [-1, -2], [3, 4], [-3, -4], [1, 3], [-1, -3], [2, 4], [-2, -4]]
G_mip_perm = automorphism_group(
    literal_incidence_graph(4, mip_constraints; allow_reflection=false)
)
G_mip_refl = automorphism_group(
    literal_incidence_graph(4, mip_constraints; allow_reflection=true)
)

function has_reflection(G::AutomorphismGroup, nvars::Int)
    return any(p -> any(i -> p[i] > nvars, 1:nvars), generators(G))
end

[
    (;
        instance=name,
        aut_order=group_order(G),
        gens=num_generators(G),
        reflection=has_reflection(G, nv),
    ) for (name, G, nv) in (
        ("SAT PHP(4, 3)", G_php, nvars_php),
        ("MIP (permutations only)", G_mip_perm, 4),
        ("MIP (with reflections)", G_mip_refl, 4),
    )
]
````

---

*This page was generated using [Literate.jl](https://github.com/fredrikekre/Literate.jl).*


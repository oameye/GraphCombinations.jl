```@meta
EditURL = "../../../examples/symmetry_reduction_optimization.jl"
```

# Symmetry Reduction in Semidefinite, SAT, and Mixed-Integer Optimization

Many mathematical optimization problems exhibit large combinatorial symmetry groups.
Discovering those symmetries via [`automorphism_group`](@ref) shrinks semidefinite programs
into invariant matrix subspaces [Gatermann2004](@cite), eliminates isomorphic branches in
SAT solvers through static symmetry-breaking clauses [Devriendt2016](@cite), and detects
both permutation and reflection symmetries in mixed-integer programs (MIPs).

````@example symmetry_reduction_optimization
using GraphCombinations
using LinearAlgebra
````

## 1. Exact 2-Orbit SDP Reduction for Lovász $\vartheta$

For an $n$-vertex graph $G = (V, E)$, the Lovász theta number is the optimal value of the
semidefinite program (SDP)

$$\vartheta(G) = \max \left\{ \langle J, X \rangle : X \in \mathcal{S}^n_+,\; \operatorname{tr}(X) = 1,\; X_{ij} = 0 \text{ for } \{i, j\} \in E \right\},$$

with dual

$$\vartheta(G) = \min \left\{ \lambda_{\max}(Z) : Z \in \mathcal{S}^n,\; Z_{ij} = 1 \text{ whenever } i = j \text{ or } \{i, j\} \notin E \right\}.$$

By Reynolds averaging over $\Gamma = \operatorname{Aut}(G)$ [Gatermann2004](@cite), an
optimal matrix $X^*$ exists that is constant on every 2-orbit (orbit of unordered pairs
$\{u, v\}$ with $u \le v$ under $\Gamma$).

Consider the strong product $C_5 \boxtimes C_5$ ($n = 25$, whose independence number and
Lovász number both equal $5$, establishing the Shannon capacity $\Theta(C_5) = \sqrt{5}$),
alongside the Cartesian product $C_5 \square C_5$ (which shares the same 200-element
automorphism group and has $\vartheta(C_5 \square C_5) = 5\sqrt{5}$). Without symmetry
reduction, $X \in \mathcal{S}^{25}$ has $25 \cdot 26 / 2 = 325$ scalar decision variables.

````@example symmetry_reduction_optimization
function c5_product(strong::Bool)
    idx(i, j) = i * 5 + j + 1
    edges = Set{Tuple{Int,Int}}()
    steps = strong ? ((1, 0), (0, 1), (1, 1), (1, 4)) : ((1, 0), (0, 1))
    for i in 0:4, j in 0:4
        u = idx(i, j)
        for (di, dj) in steps
            v = idx(mod(i + di, 5), mod(j + dj, 5))
            push!(edges, u < v ? (u, v) : (v, u))
        end
    end
    return ColoredGraph(25, [a => b for (a, b) in sort!(collect(edges))])
end

function symmetric_two_orbits(g::ColoredGraph)
    n = num_vertices(g)
    G = automorphism_group(g)
    gens = generators(G)
    parent = Dict((u, v) => (u, v) for u in 1:n for v in u:n)
    function root(x)
        while parent[x] != x
            parent[x] = parent[parent[x]]
            x = parent[x]
        end
        return x
    end
    for p in gens, u in 1:n, v in u:n
        a, b = p[u], p[v]
        a > b && ((a, b) = (b, a))
        ra, rb = root((u, v)), root((a, b))
        ra != rb && (parent[ra] = rb)
    end
    orbs = Dict{Tuple{Int,Int},Vector{Tuple{Int,Int}}}()
    for u in 1:n, v in u:n
        push!(get!(orbs, root((u, v)), Tuple{Int,Int}[]), (u, v))
    end
    return G, sort!(collect(values(orbs)); by=first)
end

function orbit_basis_matrix(n::Int, pairs::Vector{Tuple{Int,Int}})
    B = zeros(Float64, n, n)
    for (u, v) in pairs
        B[u, v] = 1.0
        B[v, u] = 1.0
    end
    return B
end

g_strong = c5_product(true)
G_strong, orbs_strong = symmetric_two_orbits(g_strong)
edges_strong = Set((e.src, e.dst) for e in edge_entries(g_strong))

diag_orbs = filter(o -> o[1][1] == o[1][2], orbs_strong)
edge_orbs = filter(o -> o[1][1] != o[1][2] && (o[1] in edges_strong), orbs_strong)
nonedge_orbs = filter(o -> o[1][1] != o[1][2] && !(o[1] in edges_strong), orbs_strong)
````

For $C_5 \boxtimes C_5$, the 325 entries of $X$ collapse into 6 total 2-orbits: 2 edge
orbits fixed to zero, and only 4 nonzero orbit variables (1 diagonal orbit fixed by
$\operatorname{tr}(X) = 1$, plus 3 free non-edge orbits).

````@example symmetry_reduction_optimization
@assert group_order(G_strong) == 200
@assert length(orbs_strong) == 6
@assert length(diag_orbs) + length(nonedge_orbs) == 4
````

The exact primal optimum is the Kronecker product $X^* = X_{C_5} \otimes X_{C_5}$, where
$X_{C_5}$ has $1/5$ on the diagonal and $(\sqrt{5} - 1) / 10$ on non-edges. Projecting onto
the 4 nonzero 2-orbit basis matrices recovers $X^*$ in just 4 scalar coordinates, while the
dual matrix $Z^* = J + y_1 B_{e,1} + y_2 B_{e,2}$ uses only the 2 edge-orbit basis matrices.

````@example symmetry_reduction_optimization
c = (sqrt(5) - 1) / 10
X_c5 = [i == j ? 0.2 : (mod(i - j, 5) in (2, 3) ? c : 0.0) for i in 0:4, j in 0:4]
X_star = kron(X_c5, X_c5)
````

Verify X_star lies exactly in the 4-dimensional nonzero 2-orbit subspace.

````@example symmetry_reduction_optimization
nonzero_orbs = vcat(diag_orbs, nonedge_orbs)
orbit_coeffs = [X_star[o[1][1], o[1][2]] for o in nonzero_orbs]
X_reconstructed = sum(
    orbit_coeffs[r] * orbit_basis_matrix(25, nonzero_orbs[r]) for
    r in eachindex(nonzero_orbs)
)
@assert norm(X_reconstructed - X_star) < 1e-14
````

Verify primal feasibility and optimality via `LinearAlgebra.eigen`.

````@example symmetry_reduction_optimization
eigs_X = eigen(Symmetric(X_reconstructed)).values
primal_val = sum(X_reconstructed)
@assert abs(tr(X_reconstructed) - 1.0) < 1e-14
@assert minimum(eigs_X) > -1e-14
@assert abs(primal_val - 5.0) < 1e-13
````

Dual certificate $Z^* = J + y_1 B_{\mathrm{box}} + y_2 B_{\mathrm{diag}}$ using only the
2 edge-orbit basis matrices (where $B_{\mathrm{box}}$ collects the axial edges $\{0, 1\}$
and $B_{\mathrm{diag}}$ collects the diagonal edges $\{1, 1\}$). Evaluating the 2D Fourier
eigenvalues of $Z^*$ shows that $y_1 = \frac{5}{2}(1 - \sqrt{5})$ and
$y_2 = \frac{5}{2}(\sqrt{5} - 3)$ achieve $\lambda_{\max}(Z^*) = 5$ exactly.

````@example symmetry_reduction_optimization
y_box_strong = 5 * (1 - sqrt(5)) / 2
y_diag_strong = 5 * (sqrt(5) - 3) / 2
````

Identify axial ({0,1}) vs diagonal ({1,1}) edge orbit by checking the first pair (1, v)

````@example symmetry_reduction_optimization
is_axial_orbit(o) = (o[1][2] - 1) in (1, 4, 5, 20)
B_axial = orbit_basis_matrix(25, only(filter(is_axial_orbit, edge_orbs)))
B_diag = orbit_basis_matrix(25, only(filter(!is_axial_orbit, edge_orbs)))
Z_star = ones(25, 25) + y_box_strong * B_axial + y_diag_strong * B_diag
dual_val = maximum(eigen(Symmetric(Z_star)).values)
@assert abs(dual_val - 5.0) < 1e-13
````

On the Cartesian product $C_5 \square C_5$, the same 200-element group leaves 1 edge orbit
and 4 free non-edge 2-orbits, so the dual SDP collapses to a single scalar variable $y$:
$Z(y) = J + y A$ achieves $\lambda_{\max}(Z) = 5\sqrt{5}$ at $y = -25 / (5 + \sqrt{5})$.

````@example symmetry_reduction_optimization
g_box = c5_product(false)
G_box, orbs_box = symmetric_two_orbits(g_box)
edges_box = Set((e.src, e.dst) for e in edge_entries(g_box))
edge_orb_box = only(filter(o -> o[1][1] != o[1][2] && (o[1] in edges_box), orbs_box))
free_nonedge_box = count(o -> o[1][1] != o[1][2] && !(o[1] in edges_box), orbs_box)
@assert free_nonedge_box == 4
y_box = -25.0 / (5.0 + sqrt(5))
Z_box = ones(25, 25) + y_box * orbit_basis_matrix(25, edge_orb_box)
theta_box = maximum(eigen(Symmetric(Z_box)).values)
@assert abs(theta_box - 5 * sqrt(5)) < 1e-12

(;
    strong_product=(;
        matrix_vars=325,
        nonzero_orbit_vars=length(nonzero_orbs),
        primal_theta=round(primal_val; digits=12),
        dual_theta=round(dual_val; digits=12),
        min_eig_X=round(minimum(eigs_X); digits=15),
    ),
    cartesian_product=(;
        matrix_vars=325,
        free_nonedge_orbits=free_nonedge_box,
        dual_theta=round(theta_box; digits=12),
    ),
)
````

## 2. Spurious-Symmetry-Free SAT CNF Graph and Lex-Leader Clauses

A CNF formula on $N$ Boolean variables $x_1, \dots, x_N$ is converted into an edge-colored
incidence graph by creating two color-1 literal vertices $+x_i, -x_i$ for each variable,
linked by a Boolean-consistency edge of **edge color 2**, and one color-2 vertex per clause
linked to its literals by incidence edges of **edge color 1**. Distinct edge colors prevent
binary clauses from masquerading as literal-negation edges, guaranteeing zero spurious
automorphisms [Devriendt2016](@cite).

We test this encoding on the Pigeonhole Principle $\mathrm{PHP}(m, m-1)$ for $m = 4$
pigeons and $3$ holes: variables $x_{p, h}$ state that pigeon $p$ occupies hole $h$. Its
true symmetry group is $S_4 \times S_3$ of order $4! \cdot 3! = 144$.

````@example symmetry_reduction_optimization
function php_cnf(m::Int)
    holes = m - 1
    var(p, h) = (p - 1) * holes + h
    clauses = Vector{Int}[]
    # Every pigeon enters at least one hole
    for p in 1:m
        push!(clauses, [var(p, h) for h in 1:holes])
    end
    # At most one pigeon per hole
    for h in 1:holes, p1 in 1:m, p2 in (p1 + 1):m
        push!(clauses, [-var(p1, h), -var(p2, h)])
    end
    return m * holes, clauses
end

function cnf_symmetry_graph(nvars::Int, clauses::Vector{Vector{Int}})
    # Vertices 1:nvars = positive literals, (nvars+1):(2*nvars) = negative literals,
    # (2*nvars+1):(2*nvars+length(clauses)) = clauses.
    lit_vertex(lit::Int) = lit > 0 ? lit : nvars + (-lit)
    colors = vcat(fill(1, 2 * nvars), fill(2, length(clauses)))
    edges = Tuple{Int,Int,Int}[]
    for v in 1:nvars
        push!(edges, (v, nvars + v, 2))  # negation edge (edge color 2)
    end
    for (ci, cl) in enumerate(clauses)
        cnode = 2 * nvars + ci
        for lit in cl
            push!(edges, (cnode, lit_vertex(lit), 1))  # incidence edge (edge color 1)
        end
    end
    return ColoredGraph(colors, edges)
end

nvars_php, clauses_php = php_cnf(4)
g_php = cnf_symmetry_graph(nvars_php, clauses_php)
G_php = automorphism_group(g_php)
@assert group_order(G_php) == factorial(4) * factorial(3)
````

From each generator $\sigma$ of $\operatorname{Aut}(g_{\text{PHP}})$, we emit
`BreakID`-style lex-leader symmetry-breaking clauses [Devriendt2016](@cite) enforcing
$x \le_{\mathrm{lex}} \sigma(x)$ along the non-fixed support of $\sigma$, using auxiliary
prefix-equality variables $y_j$ ($j = 1, \dots, s - 1$).

````@example symmetry_reduction_optimization
function lex_leader_clauses(perm::AbstractVector{<:Integer}, nvars::Int, next_aux::Int)
    # Extract variable support (literals moved by perm, skipping pure fixed points)
    support = [v for v in 1:nvars if perm[v] != v]
    isempty(support) && return Vector{Int}[], next_aux
    # Map image vertex back to signed literal
    img_lit(v::Int) = perm[v] <= nvars ? perm[v] : -(perm[v] - nvars)
    # Break along support up to the last element whose image is not already constrained
    sb_clauses = Vector{Int}[]
    s = min(length(support), 6)  # compact prefix chain per generator
    v1, w1 = support[1], img_lit(support[1])
    # x_1 <= w_1  <=>  (~x_1 v w_1)
    push!(sb_clauses, [-v1, w1])
    prev_y = 0
    for k in 1:(s - 1)
        vk, wk = support[k], img_lit(support[k])
        vnext, wnext = support[k + 1], img_lit(support[k + 1])
        yk = next_aux
        next_aux += 1
        # y_k => (prefix up to k is equal)
        if k == 1
            push!(sb_clauses, [-yk, -vk, wk])
            push!(sb_clauses, [-yk, vk, -wk])
            push!(sb_clauses, [yk, -vk, -wk])
            push!(sb_clauses, [yk, vk, wk])
        else
            push!(sb_clauses, [-yk, prev_y])
            push!(sb_clauses, [-yk, -vk, wk])
            push!(sb_clauses, [-yk, vk, -wk])
            push!(sb_clauses, [yk, -prev_y, -vk, -wk])
            push!(sb_clauses, [yk, -prev_y, vk, wk])
        end
        # y_k => (v_{k+1} <= w_{k+1})
        push!(sb_clauses, [-yk, -vnext, wnext])
        prev_y = yk
    end
    return sb_clauses, next_aux
end

function emit_breakid_clauses(G::AutomorphismGroup, nvars::Int)
    sb_clauses = Vector{Int}[]
    next_var = nvars + 1
    for p in generators(G)
        cls, next_var = lex_leader_clauses(p, nvars, next_var)
        append!(sb_clauses, cls)
    end
    return sb_clauses, next_var - nvars - 1
end

sb_clauses, num_aux_vars = emit_breakid_clauses(G_php, nvars_php)
@assert !isempty(sb_clauses)

(;
    php_vars=nvars_php,
    php_clauses=length(clauses_php),
    php_aut_order=group_order(G_php),
    php_generators=length(generators(G_php)),
    breakid_clauses_emitted=length(sb_clauses),
    auxiliary_vars_added=num_aux_vars,
)
````

## 3. Reflection-Symmetry MIP Symmetry Detection Graph (SDG)

In binary mixed-integer programming, a problem can be invariant not only under permuting
variables $x_i \mapsto x_{\pi(i)}$, but also under **reflection** $x_i \mapsto 1 - x_i$.
Consider the binary linear system on $x \in \{0, 1\}^4$ with symmetric objective
$\sum_{i=1}^4 c_i x_i$ ($c_i = 0$) and balanced parity-pair constraints

$$x_1 + x_2 \le 1, \quad (1 - x_1) + (1 - x_2) \le 1, \quad x_3 + x_4 \le 1, \quad (1 - x_3) + (1 - x_4) \le 1,$$
$$x_1 + x_3 \le 1, \quad (1 - x_1) + (1 - x_3) \le 1, \quad x_2 + x_4 \le 1, \quad (1 - x_2) + (1 - x_4) \le 1.$$

Following Hojny's reflection-symmetry detection graph (SDG), each binary variable $x_i$ is
represented by a pair of literal nodes $(x_i, \bar{x}_i)$ linked by an edge of color 2, and
each constraint $\sum_i a_i \ell_i \le b$ is represented by a constraint vertex colored by
its right-hand side $b$, with incidence edges of color 1 to each participating literal
$\ell_i \in \{x_i, \bar{x}_i\}$.

````@example symmetry_reduction_optimization
function mip_reflection_sdg(nvars::Int, constraints::Vector{Vector{Int}})
    lit_node(l::Int) = l > 0 ? l : nvars + (-l)
    colors = vcat(fill(1, 2 * nvars), fill(2, length(constraints)))
    edges = Tuple{Int,Int,Int}[]
    for i in 1:nvars
        push!(edges, (i, nvars + i, 2))
    end
    for (ci, literals) in enumerate(constraints)
        cnode = 2 * nvars + ci
        for l in literals
            push!(edges, (cnode, lit_node(l), 1))
        end
    end
    return ColoredGraph(colors, edges)
end

mip_constraints = [[1, 2], [-1, -2], [3, 4], [-3, -4], [1, 3], [-1, -3], [2, 4], [-2, -4]]
````

Without reflections (fixing the polarity of positive vs. negative literals by coloring them
separately), only variable permutations that preserve the 4-cycle $(1-2-4-3)$ survive ($D_4$,
order 8). Allowing literal swaps via the SDG uncovers the global reflection involution
$x_i \mapsto 1 - x_i$ as well, doubling the symmetry group to order 16.

````@example symmetry_reduction_optimization
g_sdg_reflect = mip_reflection_sdg(4, mip_constraints)
G_sdg_reflect = automorphism_group(g_sdg_reflect)
````

Permutation-only SDG (distinguish positive literals = color 1 from negative literals = color 3)

````@example symmetry_reduction_optimization
edges_perm_only = [(e.src, e.dst, e.color) for e in edge_entries(g_sdg_reflect)]
g_sdg_perm_only = ColoredGraph(
    vcat(fill(1, 4), fill(3, 4), fill(2, length(mip_constraints))), edges_perm_only
)
G_sdg_perm_only = automorphism_group(g_sdg_perm_only)

has_reflection = any(p -> any(i -> p[i] == i + 4, 1:4), generators(G_sdg_reflect))
@assert group_order(G_sdg_perm_only) == 8
@assert group_order(G_sdg_reflect) == 16
@assert has_reflection

(;
    permutation_only_aut=group_order(G_sdg_perm_only),
    with_reflection_aut=group_order(G_sdg_reflect),
    reflection_generator_detected=has_reflection,
)
````

---

*This page was generated using [Literate.jl](https://github.com/fredrikekre/Literate.jl).*


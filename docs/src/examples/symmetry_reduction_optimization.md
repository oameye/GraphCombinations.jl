```@meta
EditURL = "../../../examples/symmetry_reduction_optimization.jl"
```

# Symmetry Reduction in Semidefinite, SAT, and Mixed-Integer Optimization

Across continuous and discrete optimization, one unifying graph-theoretic principle slashes
problem size: encode an optimization instance as a colored graph without spurious
symmetries, compute its exact automorphism group $\Gamma = \operatorname{Aut}(G)$ via
[`automorphism_group`](@ref), and collapse redundant decision variables or isomorphic search
branches.

This example applies that single mechanism to three classic optimization domains:

1. **Semidefinite programming (SDP):** Collapsing the $325$ matrix variables of Lovász
   $\vartheta(C_5 \boxtimes C_5) = 5$ and $\vartheta(C_5 \square C_5) = 5\sqrt{5}$ onto
   their symmetric 2-orbits and visualizing both the 2-orbit collapse and exact
   block-diagonalization in the common eigenbasis [Gatermann2004](@cite).
2. **Boolean satisfiability (SAT):** Encoding a CNF formula with distinct edge colors for
   negation and incidence to extract $S_4 \times S_3$ on $\mathrm{PHP}(4, 3)$ and emit
   `BreakID`-style lex-leader symmetry-breaking clauses [Devriendt2016](@cite).
3. **Mixed-integer programming (MIP):** Building Hojny's reflection-symmetry detection graph
   to uncover both variable permutations and global reflections $x_i \mapsto 1 - x_i$, and
   visualizing the resulting literal-constraint graph.

````@example symmetry_reduction_optimization
using GraphCombinations, Graphs, GraphMakie, CairoMakie, LinearAlgebra
````

## 1. Exact 2-Orbit SDP Reduction and Block-Diagonalization for Lovász $\vartheta$

For an $n$-vertex graph $G = (V, E)$, the Lovász theta number is the optimal value of the
primal-dual semidefinite program

$$\vartheta(G) = \max \left\{ \langle J, X \rangle : X \in \mathcal{S}^n_+,\; \operatorname{tr}(X) = 1,\; X_{ij} = 0 \text{ for } \{i, j\} \in E \right\},$$

$$\vartheta(G) = \min \left\{ \lambda_{\max}(Z) : Z \in \mathcal{S}^n,\; Z_{ij} = 1 \text{ whenever } i = j \text{ or } \{i, j\} \notin E \right\}.$$

By Reynolds averaging over $\Gamma = \operatorname{Aut}(G)$ [Gatermann2004](@cite), an
optimal matrix $X^*$ exists that is constant on every symmetric 2-orbit (orbit of unordered
pairs $\{u, v\}$ with $u \le v$ under $\Gamma$).

Consider the strong product $C_5 \boxtimes C_5$ ($n = 25$, where
$\alpha(C_5 \boxtimes C_5) = \vartheta(C_5 \boxtimes C_5) = 5$, proving Shannon's capacity
$\Theta(C_5) = \sqrt{5}$) alongside the Cartesian product $C_5 \square C_5$ (which shares
the exact same 200-element automorphism group and has $\vartheta(C_5 \square C_5) = 5\sqrt{5}$).
Without symmetry reduction, $X \in \mathcal{S}^{25}$ carries $25 \cdot 26 / 2 = 325$ scalar
decision variables.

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

Under $|\Gamma| = 200$, the 325 upper-triangular variables of $X$ collapse into just 6
symmetric 2-orbits: 2 edge orbits fixed to zero, and only **4 nonzero orbit variables** (1
diagonal orbit fixed by $\operatorname{tr}(X) = 1$, plus 3 free non-edge orbits).

````@example symmetry_reduction_optimization
@assert group_order(G_strong) == 200
@assert length(orbs_strong) == 6
@assert length(diag_orbs) + length(nonedge_orbs) == 4
````

The exact primal optimum is the Kronecker product $X^* = X_{C_5} \otimes X_{C_5}$, where
$X_{C_5}$ has $1/5$ on the diagonal and $(\sqrt{5} - 1) / 10$ on non-edges. Reconstructing
$X^*$ from the 4 nonzero 2-orbit basis matrices matches $X^*$ to machine precision, and the
dual matrix $Z^* = J + y_1 B_{\mathrm{axial}} + y_2 B_{\mathrm{diag}}$ certifies
$\lambda_{\max}(Z^*) = 5 = \langle J, X^* \rangle$ in just 2 dual variables.

````@example symmetry_reduction_optimization
c = (sqrt(5) - 1) / 10
X_c5 = [i == j ? 0.2 : (mod(i - j, 5) in (2, 3) ? c : 0.0) for i in 0:4, j in 0:4]
X_star = kron(X_c5, X_c5)

nonzero_orbs = vcat(diag_orbs, nonedge_orbs)
orbit_coeffs = [X_star[o[1][1], o[1][2]] for o in nonzero_orbs]
X_reconstructed = sum(
    orbit_coeffs[r] * orbit_basis_matrix(25, nonzero_orbs[r]) for
    r in eachindex(nonzero_orbs)
)
@assert norm(X_reconstructed - X_star) < 1e-14

eigs_X = eigen(Symmetric(X_reconstructed)).values
primal_val = sum(X_reconstructed)
@assert abs(tr(X_reconstructed) - 1.0) < 1e-14
@assert minimum(eigs_X) > -1e-14
@assert abs(primal_val - 5.0) < 1e-13

y_box_strong = 5 * (1 - sqrt(5)) / 2
y_diag_strong = 5 * (sqrt(5) - 3) / 2
is_axial_orbit(o) = (o[1][2] - 1) in (1, 4, 5, 20)
B_axial = orbit_basis_matrix(25, only(filter(is_axial_orbit, edge_orbs)))
B_diag = orbit_basis_matrix(25, only(filter(!is_axial_orbit, edge_orbs)))
Z_star = ones(25, 25) + y_box_strong * B_axial + y_diag_strong * B_diag
dual_val = maximum(eigen(Symmetric(Z_star)).values)
@assert abs(dual_val - 5.0) < 1e-13
````

Because $\mathbb{Z}_5 \times \mathbb{Z}_5 \le \Gamma$ acts regularly on the 25 vertices,
every $\Gamma$-invariant matrix is simultaneously diagonalized by the 2D real orthogonal
discrete Fourier matrix $U = F_5 \otimes F_5$. Transforming $X^*$ into this common
eigenbasis collapses the $25 \times 25$ positive-semidefinite constraint $X \succeq 0$ into
independent scalar eigenvalue inequalities.

````@example symmetry_reduction_optimization
function real_dft_5()
    F = zeros(Float64, 5, 5)
    F[:, 1] .= 1.0 / sqrt(5)
    for j in 0:4
        theta1 = 2 * pi * j / 5
        theta2 = 4 * pi * j / 5
        F[j + 1, 2] = sqrt(2 / 5) * cos(theta1)
        F[j + 1, 3] = sqrt(2 / 5) * sin(theta1)
        F[j + 1, 4] = sqrt(2 / 5) * cos(theta2)
        F[j + 1, 5] = sqrt(2 / 5) * sin(theta2)
    end
    return F
end

U_fourier = kron(real_dft_5(), real_dft_5())
X_diag = U_fourier' * X_reconstructed * U_fourier
@assert norm(U_fourier' * U_fourier - I) < 1e-14
@assert maximum(abs, X_diag - Diagonal(diag(X_diag))) < 1e-13
````

The side-by-side heatmaps below show both stages of the SDP reduction: on the left, the
$25 \times 25$ matrix colored by its 4 nonzero symmetric 2-orbits (with the 2 zeroed edge
orbits shown in pale gray); on the right, the transformed matrix $|U^T X^* U|$ in the
common 2D Fourier eigenbasis, where every off-diagonal entry vanishes to machine precision.

````@example symmetry_reduction_optimization
orbit_label_mat = zeros(Int, 25, 25)
for (r, orb) in enumerate(nonzero_orbs)
    for (u, v) in orb
        orbit_label_mat[u, v] = r
        orbit_label_mat[v, u] = r
    end
end

orbit_cmap = cgrad(
    [
        RGBf(0.92, 0.93, 0.95),  # 0: fixed zero (edges)
        RGBf(0.0, 0.45, 0.70),   # 1: diagonal orbit
        RGBf(0.90, 0.62, 0.0),   # 2: non-edge orbit A
        RGBf(0.0, 0.62, 0.45),   # 3: non-edge orbit B
        RGBf(0.84, 0.37, 0.0),   # 4: non-edge orbit C
    ],
    5;
    categorical=true,
)

fig_sdp = Figure(; size=(960, 440))
ax_orb = Axis(
    fig_sdp[1, 1];
    title="2-Orbit Structure of X\n(325 vars → 4 nonzero orbits)",
    titlesize=12.5,
    xlabel="Vertex index j",
    ylabel="Vertex index i",
    yreversed=true,
    aspect=DataAspect(),
)
hm_orb = heatmap!(
    ax_orb, 1:25, 1:25, orbit_label_mat'; colormap=orbit_cmap, colorrange=(-0.5, 4.5)
)
Colorbar(
    fig_sdp[1, 2],
    hm_orb;
    ticks=(0:4, ["0 (edge)", "Diag", "NE-1", "NE-2", "NE-3"]),
    label="2-orbit class",
)

ax_eig = Axis(
    fig_sdp[1, 3];
    title="Common Eigenbasis |Uᵀ X* U|\n(Exact Diagonalization)",
    titlesize=12.5,
    xlabel="Fourier mode k",
    ylabel="Fourier mode m",
    yreversed=true,
    aspect=DataAspect(),
)
hm_eig = heatmap!(
    ax_eig,
    1:25,
    1:25,
    abs.(X_diag)';
    colormap=:inferno,
    colorrange=(0.0, maximum(diag(X_diag))),
)
Colorbar(fig_sdp[1, 4], hm_eig; label="Eigenvalue magnitude")

colgap!(fig_sdp.layout, 1, 10)
colgap!(fig_sdp.layout, 2, 28)
colgap!(fig_sdp.layout, 3, 10)
fig_sdp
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

Turning to discrete optimization, a Boolean CNF formula on variables $x_1, \dots, x_N$ is
converted into an edge-colored incidence graph with two color-1 literal vertices
$(+x_i, -x_i)$ per variable joined by a negation edge of **edge color 2**, and one color-2
vertex per clause joined to its literals by incidence edges of **edge color 1**. Distinct
edge colors prevent binary clauses from masquerading as negation edges, guaranteeing zero
spurious automorphisms [Devriendt2016](@cite).

On the Pigeonhole Principle $\mathrm{PHP}(4, 3)$ (4 pigeons, 3 holes; 12 Boolean variables
$x_{p, h}$), this encoding recovers the exact symmetry group $S_4 \times S_3$ of order
$4! \cdot 3! = 144$.

````@example symmetry_reduction_optimization
function php_cnf(m::Int)
    holes = m - 1
    var(p, h) = (p - 1) * holes + h
    clauses = Vector{Int}[]
    for p in 1:m
        push!(clauses, [var(p, h) for h in 1:holes])
    end
    for h in 1:holes, p1 in 1:m, p2 in (p1 + 1):m
        push!(clauses, [-var(p1, h), -var(p2, h)])
    end
    return m * holes, clauses
end

function cnf_symmetry_graph(nvars::Int, clauses::Vector{Vector{Int}})
    lit_vertex(lit::Int) = lit > 0 ? lit : nvars + (-lit)
    colors = vcat(fill(1, 2 * nvars), fill(2, length(clauses)))
    edges = Tuple{Int,Int,Int}[]
    for v in 1:nvars
        push!(edges, (v, nvars + v, 2))
    end
    for (ci, cl) in enumerate(clauses)
        cnode = 2 * nvars + ci
        for lit in cl
            push!(edges, (cnode, lit_vertex(lit), 1))
        end
    end
    return ColoredGraph(colors, edges)
end

nvars_php, clauses_php = php_cnf(4)
g_php = cnf_symmetry_graph(nvars_php, clauses_php)
G_php = automorphism_group(g_php)
@assert group_order(G_php) == factorial(4) * factorial(3)
````

From each generator $\sigma \in \operatorname{Aut}(g_{\mathrm{PHP}})$, we emit
`BreakID`-style lex-leader symmetry-breaking clauses [Devriendt2016](@cite) enforcing
$x \le_{\mathrm{lex}} \sigma(x)$ along the support of $\sigma$ using auxiliary
prefix-equality variables $y_k$.

````@example symmetry_reduction_optimization
function lex_leader_clauses(perm::AbstractVector{<:Integer}, nvars::Int, next_aux::Int)
    support = [v for v in 1:nvars if perm[v] != v]
    isempty(support) && return Vector{Int}[], next_aux
    img_lit(v::Int) = perm[v] <= nvars ? perm[v] : -(perm[v] - nvars)
    sb_clauses = Vector{Int}[]
    s = min(length(support), 6)
    v1, w1 = support[1], img_lit(support[1])
    push!(sb_clauses, [-v1, w1])
    prev_y = 0
    for k in 1:(s - 1)
        vk, wk = support[k], img_lit(support[k])
        vnext, wnext = support[k + 1], img_lit(support[k + 1])
        yk = next_aux
        next_aux += 1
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

## 3. Hojny Reflection-Symmetry MIP Detection Graph

Binary mixed-integer programs can remain invariant not only under permuting variables
$x_i \mapsto x_{\pi(i)}$, but also under **reflections** $x_i \mapsto 1 - x_i$. Consider
the binary system on $x \in \{0, 1\}^4$ with zero objective and eight balanced parity-pair
inequalities:

$$x_1 + x_2 \le 1, \quad (1 - x_1) + (1 - x_2) \le 1, \quad x_3 + x_4 \le 1, \quad (1 - x_3) + (1 - x_4) \le 1,$$
$$x_1 + x_3 \le 1, \quad (1 - x_1) + (1 - x_3) \le 1, \quad x_2 + x_4 \le 1, \quad (1 - x_2) + (1 - x_4) \le 1.$$

In Hojny's reflection-symmetry detection graph (SDG), each binary variable $x_i$ yields a
literal pair $(x_i, \bar{x}_i)$ linked by a reflection edge of color 2, and each constraint
vertex (color 2) connects to its participating literals by incidence edges of color 1.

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

Distinguishing positive from negated literals by separate vertex colors restricts
$\Gamma$ to pure variable permutations preserving the 4-cycle $(1, 2, 4, 3)$ ($D_4$, order
8). Assigning both polarities the same literal color lets the SDG detect the global
reflection involution $x_i \mapsto 1 - x_i$, doubling the symmetry group to order 16.

````@example symmetry_reduction_optimization
g_sdg_reflect = mip_reflection_sdg(4, mip_constraints)
G_sdg_reflect = automorphism_group(g_sdg_reflect)

edges_perm_only = [(e.src, e.dst, e.color) for e in edge_entries(g_sdg_reflect)]
g_sdg_perm_only = ColoredGraph(
    vcat(fill(1, 4), fill(3, 4), fill(2, length(mip_constraints))), edges_perm_only
)
G_sdg_perm_only = automorphism_group(g_sdg_perm_only)

has_reflection = any(p -> any(i -> p[i] == i + 4, 1:4), generators(G_sdg_reflect))
@assert group_order(G_sdg_perm_only) == 8
@assert group_order(G_sdg_reflect) == 16
@assert has_reflection
````

Plotting the Hojny SDG with positive literals on the left, their negated partners on the
right linked by dashed vermilion reflection edges $(x_i, \bar{x}_i)$, and constraints along
the outer flanks shows why mirroring left-to-right leaves the entire graph invariant.

````@example symmetry_reduction_optimization
sg_sdg = Graphs.SimpleGraph{Int}(num_vertices(g_sdg_reflect))
sdg_edge_colors_map = Dict{Tuple{Int,Int},Int}()
for e in edge_entries(g_sdg_reflect)
    Graphs.add_edge!(sg_sdg, e.src, e.dst)
    sdg_edge_colors_map[(min(e.src, e.dst), max(e.src, e.dst))] = e.color
end

sdg_pos = Point2f[
    # Positive literals x1..x4 (inner left column, ordered around 4-cycle 1-2-4-3)
    Point2f(-0.95, 1.5),
    Point2f(-0.95, 0.5),
    Point2f(-0.95, -1.5),
    Point2f(-0.95, -0.5),
    # Negated literals ~x1..~x4 (inner right column, mirroring x1..x4)
    Point2f(0.95, 1.5),
    Point2f(0.95, 0.5),
    Point2f(0.95, -1.5),
    Point2f(0.95, -0.5),
    # 8 constraints: positive constraints on outer left, negated constraints on outer right
    Point2f(-2.35, 1.15),   # c1: [1, 2]
    Point2f(2.35, 1.15),    # c2: [-1, -2]
    Point2f(-2.35, -1.15),  # c3: [3, 4]
    Point2f(2.35, -1.15),   # c4: [-3, -4]
    Point2f(-2.35, 0.38),   # c5: [1, 3]
    Point2f(2.35, 0.38),    # c6: [-1, -3]
    Point2f(-2.35, -0.38),  # c7: [2, 4]
    Point2f(2.35, -0.38),   # c8: [-2, -4]
]

c_pos = RGBf(0.0, 0.45, 0.70)
c_neg = RGBf(0.90, 0.62, 0.0)
c_con = RGBf(0.0, 0.62, 0.45)
c_ref = RGBf(0.84, 0.37, 0.0)

sdg_ncolors = vcat(fill(c_pos, 4), fill(c_neg, 4), fill(c_con, 8))
sdg_labels = vcat(["x$i" for i in 1:4], ["~x$i" for i in 1:4], ["c$i" for i in 1:8])
sdg_ecolor = [
    if sdg_edge_colors_map[(
        min(Graphs.src(e), Graphs.dst(e)), max(Graphs.src(e), Graphs.dst(e))
    )] == 2
        c_ref
    else
        RGBf(0.55, 0.58, 0.62)
    end for e in Graphs.edges(sg_sdg)
]
sdg_estyle = [
    if sdg_edge_colors_map[(
        min(Graphs.src(e), Graphs.dst(e)), max(Graphs.src(e), Graphs.dst(e))
    )] == 2
        :dash
    else
        :solid
    end for e in Graphs.edges(sg_sdg)
]
sdg_ewidth = [
    if sdg_edge_colors_map[(
        min(Graphs.src(e), Graphs.dst(e)), max(Graphs.src(e), Graphs.dst(e))
    )] == 2
        2.6
    else
        1.5
    end for e in Graphs.edges(sg_sdg)
]

fig_sdg = Figure(; size=(780, 420))
ax_sdg = Axis(
    fig_sdg[1, 1];
    title="Hojny Reflection-Symmetry MIP Detection Graph (|Aut| = 16 vs. 8 Permutation-Only)",
    titlesize=13,
)
graphplot!(
    ax_sdg,
    sg_sdg;
    layout=Returns(sdg_pos),
    node_color=sdg_ncolors,
    node_size=26,
    edge_color=sdg_ecolor,
    edge_width=sdg_ewidth,
    edge_attr=(; linestyle=sdg_estyle),
    nlabels=sdg_labels,
    nlabels_align=(:center, :center),
    nlabels_color=:white,
    nlabels_fontsize=9.5,
)
hidedecorations!(ax_sdg)
hidespines!(ax_sdg)
xlims!(ax_sdg, -2.85, 2.85)
ylims!(ax_sdg, -2.05, 2.05)

Legend(
    fig_sdg[2, 1],
    [
        MarkerElement(; color=c_pos, marker=:circle, markersize=12),
        MarkerElement(; color=c_neg, marker=:circle, markersize=12),
        MarkerElement(; color=c_con, marker=:circle, markersize=12),
        LineElement(; color=c_ref, linestyle=:dash, linewidth=2.6),
        LineElement(; color=RGBf(0.55, 0.58, 0.62), linestyle=:solid, linewidth=1.8),
    ],
    [
        "Positive literals (xᵢ)",
        "Negated literals (~xᵢ)",
        "Constraints (cⱼ)",
        "Reflection edge (color 2)",
        "Incidence edge (color 1)",
    ];
    orientation=:horizontal,
    nbanks=2,
    framevisible=false,
    labelsize=10.5,
)
rowsize!(fig_sdg.layout, 2, Auto(0.18))
fig_sdg
````

Summarizing the permutation-only versus reflection-enabled group orders:

````@example symmetry_reduction_optimization
(;
    permutation_only_aut=group_order(G_sdg_perm_only),
    with_reflection_aut=group_order(G_sdg_reflect),
    reflection_generator_detected=has_reflection,
)
````

---

*This page was generated using [Literate.jl](https://github.com/fredrikekre/Literate.jl).*


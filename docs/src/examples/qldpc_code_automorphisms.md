```@meta
EditURL = "../../../examples/qldpc_code_automorphisms.jl"
```

# Automorphisms and Logical Clifford Gates of Quantum LDPC Codes

Fault-tolerant quantum computation benefits enormously from logical gates that act by
simply permuting physical qubits (possibly followed by transversal Hadamards): such
symmetry-induced logical Clifford gates require zero extra circuit depth
[Breuckmann2024](@cite). For any Calderbank-Shor-Steane (CSS) quantum error-correcting code
`[[n, k, d]]`, those qubit permutations are precisely the automorphisms of its colored
Tanner graph.

This example follows a single thread from small textbook codes to state-of-the-art
quantum LDPC codes using [`automorphism_group`](@ref):

1. Encoding CSS codes and their fold-transversal ZX-dualities as colored Tanner graphs.
2. Visualizing the Steane `[[7, 1, 3]]` ZX-duality Tanner graph and exposing a subtle
   pitfall on Steane and Reed-Muller `[[15, 1, 3]]`: a minimal check basis hides symmetries
   that only appear when all minimum-weight stabilizers are included.
3. Scaling the same construction to Bring's `[[30, 8, 3]]` hyperbolic surface code
   [Breuckmann2024](@cite), IBM's Bivariate Bicycle `[[72, 12, 6]]` code, and the Gross
   `[[144, 12, 12]]` code [Bravyi2024](@cite), comparing their automorphism group orders.
4. Extracting the exact logical Clifford matrices $(M_X, M_Z)$ and Hadamard duality maps
   $(M_{XZ}, M_{ZX})$ on the $k$-qubit encoded subspace via $\mathbb{F}_2$ linear algebra.

````@example qldpc_code_automorphisms
using GraphCombinations, Graphs, GraphMakie, CairoMakie
````

## 1. Colored CSS Tanner Graphs and the 2-Vertex ZX-Duality Gadget

A CSS code on $n$ physical data qubits is defined by binary parity-check matrices
$H_X \in \mathbb{F}_2^{m_X \times n}$ and $H_Z \in \mathbb{F}_2^{m_Z \times n}$ obeying the
commutativity condition $H_X H_Z^T = 0 \pmod 2$. Its colored Tanner graph assigns color 1
to the $n$ data qubits, color 2 to the $m_X$ $X$-checks, and color 3 to the $m_Z$
$Z$-checks. Automorphisms of this graph are qubit permutations that preserve $H_X$ and
$H_Z$ separately.

To capture fold-transversal ZX-dualities (qubit permutations that exchange
$H_X \leftrightarrow H_Z$, implementing logical Hadamard-type gates [Breuckmann2024](@cite)),
we place all check vertices into color 2 and connect two auxiliary color-3 hub vertices
$h_X$ and $h_Z$ to all $X$-checks and all $Z$-checks, respectively. Every automorphism of
this augmented gadget either fixes $(h_X, h_Z)$ (a pure CSS symmetry) or swaps
$h_X \leftrightarrow h_Z$ (a ZX-duality).

````@example qldpc_code_automorphisms
function css_tanner_graph(
    HX::AbstractMatrix{Int}, HZ::AbstractMatrix{Int}; zx_duality::Bool=false
)
    mX, n = size(HX)
    mZ = size(HZ, 1)
    @assert size(HZ, 2) == n
    @assert all(iszero, mod.(HX * HZ', 2))
    edges = Pair{Int,Int}[]
    if !zx_duality
        colors = vcat(fill(1, n), fill(2, mX), fill(3, mZ))
        for i in 1:mX, j in 1:n
            HX[i, j] == 1 && push!(edges, j => n + i)
        end
        for i in 1:mZ, j in 1:n
            HZ[i, j] == 1 && push!(edges, j => n + mX + i)
        end
        return ColoredGraph(colors, edges)
    else
        colors = vcat(fill(1, n), fill(2, mX + mZ), [3, 3])
        hx_hub = n + mX + mZ + 1
        hz_hub = n + mX + mZ + 2
        for i in 1:mX
            push!(edges, hx_hub => n + i)
            for j in 1:n
                HX[i, j] == 1 && push!(edges, j => n + i)
            end
        end
        for i in 1:mZ
            push!(edges, hz_hub => n + mX + i)
            for j in 1:n
                HZ[i, j] == 1 && push!(edges, j => n + mX + i)
            end
        end
        return ColoredGraph(colors, edges)
    end
end
````

We also define a compact $\mathbb{F}_2$ reduced row echelon routine that we will reuse both
to construct minimal check bases and to extract logical Clifford operators later.

````@example qldpc_code_automorphisms
function f2_rref(M::AbstractMatrix{Int})
    A = mod.(Matrix{Int}(M), 2)
    m, n = size(A)
    pivots = Int[]
    r = 1
    for c in 1:n
        p = findfirst(i -> A[i, c] == 1, r:m)
        isnothing(p) && continue
        p += r - 1
        if p != r
            A[r, :], A[p, :] = A[p, :], A[r, :]
        end
        push!(pivots, c)
        for i in 1:m
            if i != r && A[i, c] == 1
                A[i, :] .⊻= A[r, :]
            end
        end
        r += 1
        r > m && break
    end
    return A[1:length(pivots), :], pivots
end
````

## 2. Steane `[[7, 1, 3]]` and Reed-Muller `[[15, 1, 3]]`: The Check-Basis Trap

Because Tanner-graph automorphisms must permute the explicit check vertices present in the
graph, supplying only a minimal linearly independent check basis typically detects only a
small subgroup of the code's true symmetry group. Including all minimum-weight stabilizers
restores the full code automorphism group.

For the self-dual Steane `[[7, 1, 3]]` code, the 3-row Hamming parity-check matrix
$H_{\mathrm{Hamming}}$ exposes only 6 CSS symmetries, whereas its 7 nonzero linear
combinations (all weight-4 stabilizers) recover the full projective group
$|\mathrm{GL}(3, \mathbb{F}_2)| = 168$, doubled to $336$ by the ZX-duality hub.

````@example qldpc_code_automorphisms
H_hamming = [
    0 0 0 1 1 1 1
    0 1 1 0 0 1 1
    1 0 1 0 1 0 1
]
H_steane_full = reduce(
    vcat,
    [
        mod.(
            c[1] * H_hamming[1:1, :] .+ c[2] * H_hamming[2:2, :] .+
            c[3] * H_hamming[3:3, :],
            2,
        ) for c in Iterators.product(0:1, 0:1, 0:1) if any(!iszero, c)
    ],
)

steane_basis_ord = group_order(automorphism_group(css_tanner_graph(H_hamming, H_hamming)))
steane_full_ord = group_order(
    automorphism_group(css_tanner_graph(H_steane_full, H_steane_full))
)
steane_zx_ord = group_order(
    automorphism_group(css_tanner_graph(H_steane_full, H_steane_full; zx_duality=true))
)
@assert steane_basis_ord == 6
@assert steane_full_ord == 168
@assert steane_zx_ord == 336
````

Plotting the Steane `[[7, 1, 3]]` ZX-duality Tanner graph (for the 3 $X$-checks and 3
$Z$-checks of $H_{\mathrm{Hamming}}$) makes the hub mechanism transparent: horizontal
mirror reflection across the central column of 7 data qubits exchanges $h_X \leftrightarrow h_Z$
and $X_i \leftrightarrow Z_i$ while fixing every data qubit $q_j$, realizing transversal
Hadamard $H^{\otimes 7}$.

````@example qldpc_code_automorphisms
g_steane_vis = css_tanner_graph(H_hamming, H_hamming; zx_duality=true)
sg_steane = Graphs.SimpleGraph{Int}(num_vertices(g_steane_vis))
for e in edge_entries(g_steane_vis)
    Graphs.add_edge!(sg_steane, e.src, e.dst)
end

c_qubit = RGBf(0.0, 0.45, 0.70)
c_xchk = RGBf(0.90, 0.62, 0.0)
c_zchk = RGBf(0.0, 0.62, 0.45)
c_hub = RGBf(0.84, 0.37, 0.0)

steane_pos = Point2f[
    # 7 data qubits down the central symmetry axis
    [Point2f(0.0, 2.4 - 0.8 * (j - 1)) for j in 1:7]...,
    # 3 X-checks on the left
    Point2f(-1.25, 1.5),
    Point2f(-1.25, 0.0),
    Point2f(-1.25, -1.5),
    # 3 Z-checks on the right
    Point2f(1.25, 1.5),
    Point2f(1.25, 0.0),
    Point2f(1.25, -1.5),
    # ZX-duality hubs at the far left and far right
    Point2f(-2.35, 0.0),
    Point2f(2.35, 0.0),
]

steane_node_colors = vcat(
    fill(c_qubit, 7), fill(c_xchk, 3), fill(c_zchk, 3), fill(c_hub, 2)
)
steane_labels = vcat(
    ["q$j" for j in 1:7], ["X$i" for i in 1:3], ["Z$i" for i in 1:3], ["hX", "hZ"]
)
steane_edge_colors = [
    if (Graphs.src(e) >= 14 || Graphs.dst(e) >= 14)
        RGBf(0.84, 0.37, 0.0)
    else
        RGBf(0.55, 0.58, 0.62)
    end for e in Graphs.edges(sg_steane)
]
steane_edge_widths = [
    (Graphs.src(e) >= 14 || Graphs.dst(e) >= 14) ? 2.4 : 1.5 for
    e in Graphs.edges(sg_steane)
]

fig_steane = Figure(; size=(780, 440))
ax_st = Axis(
    fig_steane[1, 1];
    title="Steane [[7, 1, 3]] ZX-Duality Tanner Graph (Left-Right Mirror = Transversal Hadamard)",
    titlesize=13,
)
graphplot!(
    ax_st,
    sg_steane;
    layout=Returns(steane_pos),
    node_color=steane_node_colors,
    node_size=26,
    edge_color=steane_edge_colors,
    edge_width=steane_edge_widths,
    nlabels=steane_labels,
    nlabels_align=(:center, :center),
    nlabels_color=:white,
    nlabels_fontsize=10,
)
hidedecorations!(ax_st)
hidespines!(ax_st)
xlims!(ax_st, -2.85, 2.85)
ylims!(ax_st, -3.0, 3.0)

Legend(
    fig_steane[2, 1],
    [
        MarkerElement(; color=c_qubit, marker=:circle, markersize=13),
        MarkerElement(; color=c_xchk, marker=:circle, markersize=13),
        MarkerElement(; color=c_zchk, marker=:circle, markersize=13),
        MarkerElement(; color=c_hub, marker=:circle, markersize=13),
    ],
    ["Data qubits (7)", "X-checks (3)", "Z-checks (3)", "ZX-duality hubs (hX, hZ)"];
    orientation=:horizontal,
    framevisible=false,
    labelsize=11,
)
rowsize!(fig_steane.layout, 2, Auto(0.14))
fig_steane
````

The check-basis trap is even more dramatic on the punctured Reed-Muller `[[15, 1, 3]]`
code, whose 15 qubits correspond to the nonzero vectors in $\mathbb{F}_2^4$. Its 15
weight-8 $X$-stabilizers are the hyperplanes, and its 105 weight-4 $Z$-plaquettes are the
2D affine planes avoiding the origin ($\{a, b, c, a \oplus b \oplus c\}$). Supplying a
minimal 4-row $H_X$ and 10-row $H_Z$ basis finds only 24 automorphisms, whereas the full
plaquette set recovers $|\mathrm{GL}(4, \mathbb{F}_2)| = 20{,}160$ (because $H_X$ and $H_Z$
have different check weights, this code has no ZX-duality).

````@example qldpc_code_automorphisms
HX_rm_full = [isodd(count_ones(a & v)) ? 1 : 0 for a in 1:15, v in 1:15]
HX_rm_basis = HX_rm_full[[1, 2, 4, 8], :]

plaquettes = Vector{Int}[]
for a in 1:15, b in (a + 1):15, c in (b + 1):15
    d = a ⊻ b ⊻ c
    d > c && push!(plaquettes, [a, b, c, d])
end
HZ_rm_full = zeros(Int, length(plaquettes), 15)
for (i, pl) in enumerate(plaquettes), v in pl
    HZ_rm_full[i, v] = 1
end
HZ_rm_basis, _ = f2_rref(HZ_rm_full)

rm_basis_ord = group_order(automorphism_group(css_tanner_graph(HX_rm_basis, HZ_rm_basis)))
rm_full_ord = group_order(automorphism_group(css_tanner_graph(HX_rm_full, HZ_rm_full)))
rm_zx_ord = group_order(
    automorphism_group(css_tanner_graph(HX_rm_full, HZ_rm_full; zx_duality=true))
)
@assert rm_basis_ord == 24
@assert rm_full_ord == 20160
@assert rm_zx_ord == rm_full_ord

(;
    steane=(; basis=steane_basis_ord, full=steane_full_ord, zx_duality=steane_zx_ord),
    reed_muller_15=(; basis=rm_basis_ord, full_plaquettes=rm_full_ord),
)
````

## 3. Hyperbolic and Bivariate Bicycle qLDPC Codes

We now apply the exact same Tanner-graph machinery to three high-rate quantum LDPC codes.

First, Bring's `[[30, 8, 3]]` hyperbolic surface code lives on a genus-4 self-dual
$\{5, 5\}$ tessellation with 12 vertices, 30 edges (qubits), and 12 pentagonal faces
[Breuckmann2024](@cite). Equivalently, it can be constructed directly from the icosahedron:
the 30 edges are the qubits, the 12 weight-5 vertex stars are the $X$-checks, and the 12
link pentagons are the $Z$-checks.

````@example qldpc_code_automorphisms
function bring_code()
    icos_edges = Pair{Int,Int}[]
    for i in 0:4
        u, unext = 2 + i, 2 + mod(i + 1, 5)
        l, lnext = 7 + i, 7 + mod(i + 1, 5)
        push!(icos_edges, 1 => u, u => unext, u => l, u => lnext, l => lnext, l => 12)
    end
    icos_edges = sort!(unique!([min(a, b) => max(a, b) for (a, b) in icos_edges]))
    adj = [Int[] for _ in 1:12]
    for (a, b) in icos_edges
        push!(adj[a], b)
        push!(adj[b], a)
    end
    edge_idx = Dict(e => k for (k, e) in enumerate(icos_edges))
    HX = zeros(Int, 12, 30)
    HZ = zeros(Int, 12, 30)
    for v in 1:12
        for u in adj[v]
            HX[v, edge_idx[min(u, v) => max(u, v)]] = 1
        end
        nb = Set(adj[v])
        for (k, (a, b)) in enumerate(icos_edges)
            if a in nb && b in nb
                HZ[v, k] = 1
            end
        end
    end
    return HX, HZ
end

HX_bring, HZ_bring = bring_code()
G_bring_css = automorphism_group(css_tanner_graph(HX_bring, HZ_bring))
G_bring_zx = automorphism_group(css_tanner_graph(HX_bring, HZ_bring; zx_duality=true))
@assert group_order(G_bring_css) == 120
@assert group_order(G_bring_zx) == 240
````

Second, IBM's bivariate bicycle codes [Bravyi2024](@cite) set $H_X = [A \mid B]$ and
$H_Z = [B^T \mid A^T]$ from two group-algebra polynomials $A(x, y) = x^3 + y + y^2$ and
$B(x, y) = y^3 + x + x^2$ over $\mathbb{Z}_\ell \times \mathbb{Z}_m$. Setting
$(\ell, m) = (6, 6)$ gives the `[[72, 12, 6]]` code, and $(\ell, m) = (12, 6)$ gives the
Gross `[[144, 12, 12]]` code.

````@example qldpc_code_automorphisms
function bivariate_bicycle_code(l::Int, m::Int, A_terms, B_terms)
    N = l * m
    idx(i, j) = mod(i, l) * m + mod(j, m) + 1
    function poly_matrix(terms)
        M = zeros(Int, N, N)
        for i in 0:(l - 1), j in 0:(m - 1)
            r = idx(i, j)
            for (di, dj) in terms
                M[r, idx(i + di, j + dj)] ⊻= 1
            end
        end
        return M
    end
    A = poly_matrix(A_terms)
    B = poly_matrix(B_terms)
    return hcat(A, B), hcat(Matrix(B'), Matrix(A'))
end

A_terms = [(3, 0), (0, 1), (0, 2)]
B_terms = [(0, 3), (1, 0), (2, 0)]

HX_biv72, HZ_biv72 = bivariate_bicycle_code(6, 6, A_terms, B_terms)
HX_gross, HZ_gross = bivariate_bicycle_code(12, 6, A_terms, B_terms)

G_biv72_css = automorphism_group(css_tanner_graph(HX_biv72, HZ_biv72))
G_biv72_zx = automorphism_group(css_tanner_graph(HX_biv72, HZ_biv72; zx_duality=true))
G_gross_css = automorphism_group(css_tanner_graph(HX_gross, HZ_gross))
G_gross_zx = automorphism_group(css_tanner_graph(HX_gross, HZ_gross; zx_duality=true))

@assert group_order(G_biv72_css) == 432
@assert group_order(G_biv72_zx) == 864
@assert group_order(G_gross_css) == 144
@assert group_order(G_gross_zx) == 288
````

Comparing $\log_{10}|\mathrm{Aut}|$ across all five code families highlights two structural
features: the self-dual codes (`Steane`, `Bring`, `Bivariate Bicycle`, and `Gross`) each
gain an exact factor-of-2 symmetry extension under the ZX-duality hub, whereas the
asymmetric Reed-Muller `[[15, 1, 3]]` code has no ZX-duality yet achieves the largest pure
CSS group via its affine geometry $\mathrm{GL}(4, \mathbb{F}_2)$.

````@example qldpc_code_automorphisms
code_labels = [
    "Gross [[144, 12, 12]]\n(n = 144)",
    "Bivariate Bicycle [[72, 12, 6]]\n(n = 72)",
    "Bring [[30, 8, 3]]\n(n = 30)",
    "Reed-Muller [[15, 1, 3]]\n(n = 15)",
    "Steane [[7, 1, 3]]\n(n = 7)",
]
css_orders = Int[
    group_order(G_gross_css),
    group_order(G_biv72_css),
    group_order(G_bring_css),
    rm_full_ord,
    steane_full_ord,
]
zx_orders = Int[
    group_order(G_gross_zx),
    group_order(G_biv72_zx),
    group_order(G_bring_zx),
    rm_zx_ord,
    steane_zx_ord,
]

y_idx = collect(1:length(code_labels))
fig_orders = Figure(; size=(800, 420))
ax_ord = Axis(
    fig_orders[1, 1];
    xlabel="log₁₀ |Aut(code)|",
    title="Automorphism Group Orders Across Five Quantum CSS Code Families",
    yticks=(y_idx, code_labels),
)

barplot!(
    ax_ord,
    y_idx .- 0.17,
    log10.(css_orders);
    direction=:x,
    width=0.30,
    color=c_qubit,
    label="Pure CSS automorphisms",
)
barplot!(
    ax_ord,
    y_idx .+ 0.17,
    log10.(zx_orders);
    direction=:x,
    width=0.30,
    color=c_hub,
    label="With ZX-duality hub",
)

for i in eachindex(y_idx)
    text!(
        ax_ord,
        log10(css_orders[i]) + 0.08,
        y_idx[i] - 0.17;
        text="|CSS| = $(css_orders[i])",
        align=(:left, :center),
        fontsize=10,
        color=c_qubit,
    )
    zx_tag = if zx_orders[i] > css_orders[i]
        "|ZX| = $(zx_orders[i]) (2x)"
    else
        "|ZX| = $(zx_orders[i]) (no swap)"
    end
    text!(
        ax_ord,
        log10(zx_orders[i]) + 0.08,
        y_idx[i] + 0.17;
        text=zx_tag,
        align=(:left, :center),
        fontsize=10,
        color=c_hub,
    )
end

xlims!(ax_ord, 0.0, 5.75)
axislegend(ax_ord; position=:rb, framevisible=true, labelsize=11)
fig_orders
````

## 4. Extracting Transversal Logical Clifford Actions over $\mathbb{F}_2$

Finally, we compute the exact logical action of every physical symmetry generator on the
$k$-qubit encoded subspace. We first compute canonical symplectic logical bases
$(L_X, L_Z)$ satisfying $H_Z L_X^T = 0$, $H_X L_Z^T = 0$, and $L_X L_Z^T = I_k \pmod 2$.

````@example qldpc_code_automorphisms
I_k_matrix(k::Int) = [i == j ? 1 : 0 for i in 1:k, j in 1:k]

function f2_nullspace(M::AbstractMatrix{Int})
    R, pivots = f2_rref(M)
    n = size(M, 2)
    piv_set = Set(pivots)
    free_cols = [c for c in 1:n if !(c in piv_set)]
    basis = zeros(Int, length(free_cols), n)
    for (row, fc) in enumerate(free_cols)
        basis[row, fc] = 1
        for (i, pc) in enumerate(pivots)
            basis[row, pc] = R[i, fc]
        end
    end
    return basis
end

function f2_complement_basis(
    subspace_rref::Matrix{Int}, sub_pivots::Vector{Int}, ambient::Matrix{Int}
)
    n = size(ambient, 2)
    piv_rows = Dict(c => copy(subspace_rref[i, :]) for (i, c) in enumerate(sub_pivots))
    extra = Vector{Int}[]
    for i in axes(ambient, 1)
        v = copy(ambient[i, :])
        for c in 1:n
            v[c] == 1 || continue
            if haskey(piv_rows, c)
                v .⊻= piv_rows[c]
            else
                piv_rows[c] = v
                push!(extra, copy(ambient[i, :]))
                break
            end
        end
    end
    return reduce(vcat, (r' for r in extra); init=zeros(Int, 0, n))
end

function css_logical_operators(HX::Matrix{Int}, HZ::Matrix{Int})
    RX, pivX = f2_rref(HX)
    RZ, pivZ = f2_rref(HZ)
    kerZ = f2_nullspace(HZ)
    kerX = f2_nullspace(HX)

    LX = f2_complement_basis(RX, pivX, kerZ)
    k = size(LX, 1)
    LZ_raw = f2_complement_basis(RZ, pivZ, kerX)

    G = mod.(LX * LZ_raw', 2)
    aug = hcat(G, I_k_matrix(k))
    R, _ = f2_rref(aug)
    Ginv = R[:, (k + 1):(2k)]
    LZ = mod.(Ginv' * LZ_raw, 2)
    @assert mod.(LX * LZ', 2) == I_k_matrix(k)
    return LX, LZ
end
````

Given a generator $p$ of the ZX-duality Tanner graph, its qubit restriction `qperm = p[1:n]`
acts on a binary Pauli support vector $v$ as `v[qperm]`. Because $L_X L_Z^T = I_k$ and
$H_X L_Z^T = 0 \pmod 2$, projecting onto logical coordinates modulo stabilizers reduces to
a single matrix product over $\mathbb{F}_2$:

- If $p$ fixes $(h_X, h_Z)$, it induces an invertible logical CNOT-and-SWAP matrix
  $M_X = L_X P L_Z^T \in \mathrm{GL}(k, \mathbb{F}_2)$ with $M_Z = (M_X^{-1})^T$.
- If $p$ swaps $h_X \leftrightarrow h_Z$, it maps logical $X$ into logical $Z$ via
  $M_{XZ} = L_X P L_X^T$ and $M_{ZX} = L_Z P L_Z^T$, realizing a fold-transversal
  Hadamard-type logical Clifford gate.

````@example qldpc_code_automorphisms
function extract_logical_actions(HX::Matrix{Int}, HZ::Matrix{Int})
    mX, n = size(HX)
    mZ = size(HZ, 1)
    LX, LZ = css_logical_operators(HX, HZ)
    k = size(LX, 1)
    G_zx = automorphism_group(css_tanner_graph(HX, HZ; zx_duality=true))
    hx_hub = n + mX + mZ + 1

    nontrivial_css = 0
    duality_gens = 0
    sample_actions = NamedTuple[]

    for p in generators(G_zx)
        qperm = p[1:n]
        is_duality = p[hx_hub] != hx_hub
        if !is_duality
            MX = mod.(LX[:, qperm] * LZ', 2)
            MZ = mod.(LZ[:, qperm] * LX', 2)
            @assert mod.(MX * MZ', 2) == I_k_matrix(k)
            is_nontrivial = MX != I_k_matrix(k)
            is_nontrivial && (nontrivial_css += 1)
            push!(sample_actions, (; kind=:CSS, nontrivial=is_nontrivial, MX, MZ))
        else
            duality_gens += 1
            MXZ = mod.(LX[:, qperm] * LX', 2)
            MZX = mod.(LZ[:, qperm] * LZ', 2)
            @assert mod.(MXZ * MZX', 2) == I_k_matrix(k)
            push!(sample_actions, (; kind=:ZX_duality, nontrivial=true, MXZ, MZX))
        end
    end
    return (;
        n,
        k,
        aut_zx=group_order(G_zx),
        num_generators=length(generators(G_zx)),
        nontrivial_css_generators=nontrivial_css,
        zx_duality_generators=duality_gens,
        actions=sample_actions,
    )
end

code_summary = [
    (; name="Bring [[30, 8, 3]]", extract_logical_actions(HX_bring, HZ_bring)...),
    (;
        name="Bivariate Bicycle [[72, 12, 6]]",
        extract_logical_actions(HX_biv72, HZ_biv72)...,
    ),
    (; name="Gross [[144, 12, 12]]", extract_logical_actions(HX_gross, HZ_gross)...),
]
for row in code_summary
    @assert row.nontrivial_css_generators >= 1
    @assert row.zx_duality_generators >= 1
end

[
    (;
        r.name,
        r.n,
        r.k,
        r.aut_zx,
        r.num_generators,
        r.nontrivial_css_generators,
        r.zx_duality_generators,
    ) for r in code_summary
]
````

---

*This page was generated using [Literate.jl](https://github.com/fredrikekre/Literate.jl).*


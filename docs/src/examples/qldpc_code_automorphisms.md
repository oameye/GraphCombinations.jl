```@meta
EditURL = "../../../examples/qldpc_code_automorphisms.jl"
```

# Automorphisms and Logical Clifford Gates of Quantum LDPC Codes

Permutation symmetries of a CSS quantum error-correcting code induce fault-tolerant
transversal logical Clifford gates with zero extra depth [Breuckmann2024](@cite). This
example uses [`automorphism_group`](@ref) to compute exact CSS and ZX-duality symmetry
groups for five benchmark codes:

- the Steane `[[7, 1, 3]]` color code,
- the punctured Reed-Muller `[[15, 1, 3]]` code (comparing a check basis against the full
  minimum-weight plaquette set),
- Bring's `[[30, 8, 3]]` hyperbolic surface code with the 2-vertex ZX-duality gadget
  [Breuckmann2024](@cite),
- the IBM Bivariate Bicycle `[[72, 12, 6]]` and Gross `[[144, 12, 12]]` codes
  [Bravyi2024](@cite).

Finally, we use $\mathbb{F}_2$ Gaussian elimination to extract the exact logical Clifford
action of every physical symmetry generator on the encoded $k$-qubit subspace.

````@example qldpc_code_automorphisms
using GraphCombinations
````

## CSS Tanner Graphs and the 2-Vertex ZX-Duality Gadget

A CSS code is specified by binary parity-check matrices $H_X \in \mathbb{F}_2^{m_X \times n}$
and $H_Z \in \mathbb{F}_2^{m_Z \times n}$ satisfying $H_X H_Z^T = 0 \pmod 2$. Its colored
Tanner graph places $n$ qubits in color 1, $m_X$ $X$-checks in color 2, and $m_Z$ $Z$-checks
in color 3. Automorphisms of this graph are physical qubit permutations preserving $H_X$
and $H_Z$ separately.

To detect fold-transversal ZX-dualities (qubit permutations that swap $H_X \leftrightarrow H_Z$
and therefore implement logical Hadamard-type gates [Breuckmann2024](@cite)), we place all
check vertices in color 2 and attach two auxiliary color-3 hub vertices $h_X$ and $h_Z$
joined to all $X$-checks and all $Z$-checks, respectively. Every automorphism of the
resulting gadget graph either fixes $(h_X, h_Z)$ (a pure CSS automorphism) or swaps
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

## $\mathbb{F}_2$ Linear Algebra Helpers

We write compact $\mathbb{F}_2$ row reduction, nullspace, and logical-operator extraction
routines so the example has zero external algebra dependencies.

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
````

Given $H_X$ and $H_Z$, compute canonical symplectic pairs $(L_X, L_Z)$ satisfying
$H_Z L_X^T = 0$, $H_X L_Z^T = 0$, and $L_X L_Z^T = I_k \pmod 2$.

````@example qldpc_code_automorphisms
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

    # Transform LZ so that LX * LZ' == I_k (mod 2)
    G = mod.(LX * LZ_raw', 2)
    aug = hcat(G, I_k_matrix(k))
    R, _ = f2_rref(aug)
    Ginv = R[:, (k + 1):(2k)]
    LZ = mod.(Ginv' * LZ_raw, 2)
    @assert mod.(LX * LZ', 2) == I_k_matrix(k)
    return LX, LZ
end

I_k_matrix(k::Int) = [i == j ? 1 : 0 for i in 1:k, j in 1:k]
````

## Steane `[[7, 1, 3]]` and Reed-Muller `[[15, 1, 3]]`: Basis vs. Full Check Set

The Tanner graph only sees symmetries that preserve the chosen list of check vertices.
Using a minimal linearly independent basis of parity checks generally reveals only a
subgroup of the code's automorphism group, whereas including all minimum-weight
stabilizers recovers the full code automorphism group.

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

For the punctured Reed-Muller `[[15, 1, 3]]` code, the 15 qubits correspond to the nonzero
vectors in $\mathbb{F}_2^4$. The 15 weight-8 $X$-stabilizers are the hyperplanes, and the
105 weight-4 $Z$-plaquettes are the 2D affine planes avoiding the origin
($\{a, b, c, a \oplus b \oplus c\}$). Passing a 4-row $H_X$ and 10-row $H_Z$ basis finds
only 24 automorphisms, whereas the full plaquette set recovers
$|\mathrm{GL}(4, \mathbb{F}_2)| = 20160$.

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
@assert rm_basis_ord == 24
@assert rm_full_ord == 20160

(;
    steane=(; basis=steane_basis_ord, full=steane_full_ord, zx_duality=steane_zx_ord),
    reed_muller_15=(; basis=rm_basis_ord, full_plaquettes=rm_full_ord),
)
````

## Bring's `[[30, 8, 3]]` Hyperbolic Code

Bring's surface is a genus-4 surface carrying a self-dual $\{5, 5\}$ tessellation with 12
vertices, 30 edges (qubits), and 12 pentagonal faces [Breuckmann2024](@cite). It can be
constructed directly from the icosahedron: the 30 icosahedral edges are the qubits, the 12
vertex stars (each of weight 5) are the $X$-checks, and the 12 link pentagons (the 5-cycle
induced by the neighbors of each vertex) are the $Z$-checks.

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

## IBM Bivariate Bicycle `[[72, 12, 6]]` and Gross `[[144, 12, 12]]` Codes

Bivariate bicycle codes [Bravyi2024](@cite) define $H_X = [A \mid B]$ and
$H_Z = [B^T \mid A^T]$ from two group-algebra polynomials $A(x, y)$ and $B(x, y)$ over
$\mathbb{Z}_\ell \times \mathbb{Z}_m$. Both the `[[72, 12, 6]]` code ($\ell = 6, m = 6$)
and the Gross `[[144, 12, 12]]` code ($\ell = 12, m = 6$) use
$A = x^3 + y + y^2$ and $B = y^3 + x + x^2$.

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

HX_bb72, HZ_bb72 = bivariate_bicycle_code(6, 6, A_terms, B_terms)
HX_gross, HZ_gross = bivariate_bicycle_code(12, 6, A_terms, B_terms)

G_bb72_css = automorphism_group(css_tanner_graph(HX_bb72, HZ_bb72))
G_bb72_zx = automorphism_group(css_tanner_graph(HX_bb72, HZ_bb72; zx_duality=true))
G_gross_css = automorphism_group(css_tanner_graph(HX_gross, HZ_gross))
G_gross_zx = automorphism_group(css_tanner_graph(HX_gross, HZ_gross; zx_duality=true))

@assert group_order(G_bb72_css) == 432
@assert group_order(G_bb72_zx) == 864
@assert group_order(G_gross_css) == 144
@assert group_order(G_gross_zx) == 288
````

## Extracting Transversal Logical Clifford Actions via $\mathbb{F}_2$ Elimination

Given a generator $p$ of the ZX-duality Tanner graph, its restriction to qubits $1 \dots n$
acts on a binary Pauli support vector $v$ by $(P v)_j = v_{p[j]}$ (equivalently
`v[p[1:n]]`). If $p$ fixes the two check hubs $(h_X, h_Z)$, it maps logical $X$ operators
into logical $X$ operators modulo $\mathrm{row}(H_X)$ with an invertible matrix
$M_X \in \mathrm{GL}(k, \mathbb{F}_2)$, and logical $Z$ operators with
$M_Z = (M_X^{-1})^T$. If $p$ swaps $h_X \leftrightarrow h_Z$, it maps logical $X$ into
logical $Z$ and vice versa, realizing a fold-transversal Hadamard-type Clifford gate.

````@example qldpc_code_automorphisms
function extract_logical_actions(HX::Matrix{Int}, HZ::Matrix{Int})
    mX, n = size(HX)
    mZ = size(HZ, 1)
    LX, LZ = css_logical_operators(HX, HZ)
    k = size(LX, 1)
    G_zx = automorphism_group(css_tanner_graph(HX, HZ; zx_duality=true))
    hx_hub = n + mX + mZ + 1

    # Because LX * LZ' = I_k and HX * LZ' = 0 (mod 2), projecting onto logical coordinates
    # modulo stabilizers is simply matrix multiplication by LZ' (for X) and LX' (for Z).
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
    (; name="Bring [[30,8,3]]", extract_logical_actions(HX_bring, HZ_bring)...),
    (; name="BB [[72,12,6]]", extract_logical_actions(HX_bb72, HZ_bb72)...),
    (; name="Gross [[144,12,12]]", extract_logical_actions(HX_gross, HZ_gross)...),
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


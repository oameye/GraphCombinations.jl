```@meta
EditURL = "../../../examples/qldpc_code_automorphisms.jl"
```

# Automorphisms and Logical Clifford Gates of Quantum LDPC Codes

Symmetry-induced qubit permutations give zero-depth logical Clifford gates on CSS quantum
codes [Breuckmann2024](@cite). For parity-check matrices $H_X, H_Z$ ($H_X H_Z^T = 0 \pmod 2$),
these symmetries are automorphisms of the colored Tanner graph via [`automorphism_group`](@ref).

````@example qldpc_code_automorphisms
using GraphCombinations, CairoMakie

function css_tanner_graph(
    HX::AbstractMatrix{Int}, HZ::AbstractMatrix{Int}; zx_duality::Bool=false
)
    mX, n = size(HX)
    mZ = size(HZ, 1)
    colors = if zx_duality
        vcat(fill(1, n), fill(2, mX + mZ), [3, 3])
    else
        vcat(fill(1, n), fill(2, mX), fill(3, mZ))
    end
    edges = Pair{Int,Int}[j => n + i for i in 1:mX for j in 1:n if HX[i, j] == 1]
    append!(edges, (j => n + mX + i for i in 1:mZ for j in 1:n if HZ[i, j] == 1))
    if zx_duality
        append!(edges, (n + mX + mZ + 1 => n + i for i in 1:mX))
        append!(edges, (n + mX + mZ + 2 => n + mX + i for i in 1:mZ))
    end
    return ColoredGraph(colors, edges)
end

H_hamming = [0 0 0 1 1 1 1; 0 1 1 0 0 1 1; 1 0 1 0 1 0 1]
G_steane_basis = automorphism_group(css_tanner_graph(H_hamming, H_hamming))
group_order(G_steane_basis)
````

## 1. The Check-Basis Trap on Steane `[[7, 1, 3]]` and Reed-Muller `[[15, 1, 3]]`

Pure CSS symmetry (`zx_duality=false`) colors data qubits (1), $X$-checks (2), and
$Z$-checks (3); `zx_duality=true` merges checks into color 2 and adds two color-3 hubs
$(h_X, h_Z)$ so hub-swapping automorphisms detect fold-transversal ZX-dualities
[Breuckmann2024](@cite). Because automorphisms permute explicit check vertices, a minimal
3-row Steane basis exposes only 6 symmetries, whereas all 7 nonzero weight-4 stabilizers
recover $|\mathrm{GL}(3, \mathbb{F}_2)| = 168$ (336 with the ZX hub). Calling
[`restrict_to`](@ref)`(G, 1:n)` isolates the data-qubit action: its [`group_order`](@ref)
drops back from 336 to 168 because transversal $H^{\otimes 7}$ swaps $X_i \leftrightarrow
Z_i$ while fixing every qubit.

````@example qldpc_code_automorphisms
H_steane_full = mod.([1 0 0; 0 1 0; 0 0 1; 1 1 0; 1 0 1; 0 1 1; 1 1 1] * H_hamming, 2)
G_steane_css = automorphism_group(css_tanner_graph(H_steane_full, H_steane_full))
G_steane_zx = automorphism_group(
    css_tanner_graph(H_steane_full, H_steane_full; zx_duality=true)
)

function f2_rref(M::AbstractMatrix{Int})
    A = mod.(Matrix{Int}(M), 2)
    m, n = size(A)
    pivots, r = Int[], 1
    for c in 1:n
        p = findfirst(i -> A[i, c] == 1, r:m)
        isnothing(p) && continue
        p += r - 1
        p != r && ((A[r, :], A[p, :]) = (A[p, :], A[r, :]))
        push!(pivots, c)
        for i in 1:m
            i != r && A[i, c] == 1 && (A[i, :] .⊻= A[r, :])
        end
        r += 1
        r > m && break
    end
    return A[1:length(pivots), :], pivots
end

# Reed-Muller [[15, 1, 3]]: 15 weight-8 hyperplanes and 105 weight-4 affine plaquettes
HX_rm_full = [isodd(count_ones(a & v)) ? 1 : 0 for a in 1:15, v in 1:15]
plaquettes = [
    [a, b, c, a ⊻ b ⊻ c] for a in 1:15 for b in (a + 1):15 for
    c in (b + 1):15 if (a ⊻ b ⊻ c) > c
]
HZ_rm_full = [v in pl ? 1 : 0 for pl in plaquettes, v in 1:15]
HZ_rm_basis, _ = f2_rref(HZ_rm_full)
G_rm_basis = automorphism_group(css_tanner_graph(HX_rm_full[[1, 2, 4, 8], :], HZ_rm_basis))
G_rm_css = automorphism_group(css_tanner_graph(HX_rm_full, HZ_rm_full))
G_rm_zx = automorphism_group(css_tanner_graph(HX_rm_full, HZ_rm_full; zx_duality=true))

[
    (;
        code="Steane [[7,1,3]]",
        basis=group_order(G_steane_basis),
        css=group_order(G_steane_css),
        zx=group_order(G_steane_zx),
        qubit_aut=group_order(restrict_to(G_steane_zx, 1:7)),
    ),
    (;
        code="Reed-Muller [[15,1,3]]",
        basis=group_order(G_rm_basis),
        css=group_order(G_rm_css),
        zx=group_order(G_rm_zx),
        qubit_aut=group_order(restrict_to(G_rm_zx, 1:15)),
    ),
]
````

## 2. Bivariate Bicycle `[[72, 12, 6]]` and Gross `[[144, 12, 12]]` Codes

IBM's bivariate bicycle codes [Bravyi2024](@cite) set $H_X = [A \mid B]$ and
$H_Z = [B^T \mid A^T]$ from $A(x, y) = x^3 + y + y^2$ and $B(x, y) = y^3 + x + x^2$ over
$\mathbb{Z}_\ell \times \mathbb{Z}_m$: $(\ell, m) = (6, 6)$ gives `[[72, 12, 6]]` and
$(12, 6)$ gives the Gross `[[144, 12, 12]]` code.

````@example qldpc_code_automorphisms
function bivariate_bicycle_code(l::Int, m::Int, A_terms, B_terms)
    idx(i, j) = mod(i, l) * m + mod(j, m) + 1
    function poly(terms)
        M = zeros(Int, l * m, l * m)
        for i in 0:(l - 1), j in 0:(m - 1), (di, dj) in terms
            M[idx(i, j), idx(i + di, j + dj)] ⊻= 1
        end
        return M
    end
    A, B = poly(A_terms), poly(B_terms)
    return hcat(A, B), hcat(Matrix(B'), Matrix(A'))
end

A_terms, B_terms = [(3, 0), (0, 1), (0, 2)], [(0, 3), (1, 0), (2, 0)]
HX_biv72, HZ_biv72 = bivariate_bicycle_code(6, 6, A_terms, B_terms)
HX_gross, HZ_gross = bivariate_bicycle_code(12, 6, A_terms, B_terms)
G_biv72_css = automorphism_group(css_tanner_graph(HX_biv72, HZ_biv72))
G_biv72_zx = automorphism_group(css_tanner_graph(HX_biv72, HZ_biv72; zx_duality=true))
G_gross_css = automorphism_group(css_tanner_graph(HX_gross, HZ_gross))
G_gross_zx = automorphism_group(css_tanner_graph(HX_gross, HZ_gross; zx_duality=true))
(; biv72_zx=group_order(G_biv72_zx), gross_zx=group_order(G_gross_zx))
````

Comparing $\log_{10}|\mathrm{Aut}|$ across all four code families highlights the exact
factor-of-2 ZX-duality extension on the three self-dual families (absent on Reed-Muller due
to its asymmetric check weights 8 vs. 4):

````@example qldpc_code_automorphisms
labels = [
    "Gross [[144,12,12]]",
    "Biv. Bicycle [[72,12,6]]",
    "Reed-Muller [[15,1,3]]",
    "Steane [[7,1,3]]",
]
css_ords = Int[
    group_order(G_gross_css),
    group_order(G_biv72_css),
    group_order(G_rm_css),
    group_order(G_steane_css),
]
zx_ords = Int[
    group_order(G_gross_zx),
    group_order(G_biv72_zx),
    group_order(G_rm_zx),
    group_order(G_steane_zx),
]

y = collect(1:4)
fig = Figure(; size=(760, 310))
ax = Axis(
    fig[1, 1];
    xlabel="log₁₀ |Aut(code)|",
    title="CSS vs. ZX-Duality Automorphism Orders",
    yticks=(y, labels),
)
barplot!(ax, y .- 0.17, log10.(css_ords); direction=:x, width=0.30, label="Pure CSS")
barplot!(ax, y .+ 0.17, log10.(zx_ords); direction=:x, width=0.30, label="With ZX-duality")
for i in y
    text!(
        ax,
        log10(css_ords[i]) + 0.08,
        i - 0.17;
        text="$(css_ords[i])",
        align=(:left, :center),
        fontsize=10,
    )
    text!(
        ax,
        log10(zx_ords[i]) + 0.08,
        i + 0.17;
        text="$(zx_ords[i])",
        align=(:left, :center),
        fontsize=10,
    )
end
xlims!(ax, 0.0, 5.1)
axislegend(ax; position=:rb)
fig
````

## 3. Extracting Logical Clifford Matrices over $\mathbb{F}_2$

Given a symplectic logical basis $(L_X, L_Z)$ with $L_X L_Z^T = I_k \pmod 2$, each generator
$p$ of an already-computed group `G_zx` acts on data qubits via `qperm = p[1:n]`: CSS
generators yield $M_X = L_X P L_Z^T \in \mathrm{GL}(k, \mathbb{F}_2)$ (logical CNOT/SWAP
circuits), while hub-swapping generators yield fold-transversal Hadamard maps
$M_{XZ} = L_X P L_X^T$ and $M_{ZX} = L_Z P L_Z^T$. We also report [`num_generators`](@ref).

````@example qldpc_code_automorphisms
function f2_nullspace(M::AbstractMatrix{Int})
    R, pivots = f2_rref(M)
    free = setdiff(1:size(M, 2), pivots)
    B = zeros(Int, length(free), size(M, 2))
    for (r, fc) in enumerate(free)
        B[r, fc] = 1
        for (i, pc) in enumerate(pivots)
            B[r, pc] = R[i, fc]
        end
    end
    return B
end

function css_logical_basis(HX::Matrix{Int}, HZ::Matrix{Int})
    kerZ, kerX = f2_nullspace(HZ), f2_nullspace(HX)
    LX = kerZ[[p - size(HX, 1) for p in f2_rref(hcat(HX', kerZ'))[2] if p > size(HX, 1)], :]
    LZ_raw = kerX[
        [p - size(HZ, 1) for p in f2_rref(hcat(HZ', kerX'))[2] if p > size(HZ, 1)], :,
    ]
    k = size(LX, 1)
    R, _ = f2_rref(hcat(mod.(LX * LZ_raw', 2), [i == j ? 1 : 0 for i in 1:k, j in 1:k]))
    return LX, mod.(R[:, (k + 1):(2k)]' * LZ_raw, 2)
end

function extract_logical_actions(HX::Matrix{Int}, HZ::Matrix{Int}, G_zx::AutomorphismGroup)
    mX, n = size(HX)
    LX, LZ = css_logical_basis(HX, HZ)
    k = size(LX, 1)
    Ik = [i == j ? 1 : 0 for i in 1:k, j in 1:k]
    hx_hub = n + mX + size(HZ, 1) + 1
    css_mats, zx_mats = Matrix{Int}[], NamedTuple[]
    for p in generators(G_zx)
        qperm = p[1:n]
        if p[hx_hub] == hx_hub
            MX = mod.(LX[:, qperm] * LZ', 2)
            MX != Ik && push!(css_mats, MX)
        else
            push!(
                zx_mats,
                (; MXZ=mod.(LX[:, qperm] * LX', 2), MZX=mod.(LZ[:, qperm] * LZ', 2)),
            )
        end
    end
    return (;
        n,
        k,
        aut_zx=group_order(G_zx),
        qubit_aut=group_order(restrict_to(G_zx, 1:n)),
        gens=num_generators(G_zx),
        css_mats,
        zx_mats,
    )
end

acts = [
    (
        "Steane [[7,1,3]]",
        extract_logical_actions(H_steane_full, H_steane_full, G_steane_zx),
    ),
    ("Biv. Bicycle [[72,12,6]]", extract_logical_actions(HX_biv72, HZ_biv72, G_biv72_zx)),
    ("Gross [[144,12,12]]", extract_logical_actions(HX_gross, HZ_gross, G_gross_zx)),
]
[
    (;
        code,
        a.n,
        a.k,
        a.aut_zx,
        a.qubit_aut,
        a.gens,
        nontrivial_css=length(a.css_mats),
        zx_dualities=length(a.zx_mats),
    ) for (code, a) in acts
]
````

Concrete logical actions: Steane's hub-swapping generator gives transversal logical Hadamard
($M_{XZ} = M_{ZX} = [1]$), while a Bivariate Bicycle `[[72, 12, 6]]` qubit permutation gives
a nontrivial $12 \times 12$ logical CNOT/SWAP matrix:

````@example qldpc_code_automorphisms
(;
    steane_hadamard=first(acts[1][2].zx_mats),
    biv72_logical_cnot_swap=first(acts[2][2].css_mats),
)
````

---

*This page was generated using [Literate.jl](https://github.com/fredrikekre/Literate.jl).*


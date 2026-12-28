```@meta
EditURL = "../../../examples/butler_portugal_tensors.jl"
```

# Symbolic Tensor Canonicalization via Butler-Portugal Double Cosets

Canonicalizing a tensor monoterm minimizes an index assignment $g$ under two simultaneous
signed group actions: **slot symmetries** $S$ (character $\chi_S$) on the left and
**dummy-index symmetries** $D$ (character $\chi_D$) on the right, forming the double coset
$S \cdot g \cdot D$ [Portugal1998, Manssur2002, MartinGarcia2008](@cite).
`GraphCombinations.jl` provides signed Butler-Portugal canonicalization through
[`bsgs`](@ref) ([`PermutationBSGS`](@ref)), [`is_vanishing`](@ref),
[`PairSymmetry`](@ref) ([`PairFlip`](@ref)), and [`double_coset_canonicalize`](@ref),
including Niehoff's polynomial-time symmetric-block collapse [Niehoff2017](@cite).

````@example butler_portugal_tensors
using GraphCombinations, CairoMakie

# Riemann curvature tensor R_{abcd}: dihedral slot symmetry D_4 of order 8.
riemann_gens = [[2, 1, 3, 4], [1, 2, 4, 3], [3, 4, 1, 2]]
riemann_signs = [-1, -1, 1]
S_riemann = bsgs(4, riemann_gens; signs=riemann_signs)

(; order=group_order(S_riemann), base=base_points(S_riemann), zero=is_vanishing(S_riemann))
````

## 1. `PairSymmetry` Policies and Exact Zero-Tensor Certificates

[`double_coset_canonicalize`](@ref)`(S, D, g)` returns `(canonical_g, sign)` and certifies
zero (`sign == 0`) whenever [`is_vanishing`](@ref)`(S)` is `true` or a stabilizer pair
$(s, d) \in S \times D$ fixes $g$ with $\chi_S(s)\chi_D(d) = -1$. [`PairSymmetry`](@ref)
supports `SymmetricPair` ($+1$), `AntisymmetricPair` ($-1$), and `OrientedPair` (no flip).
For $T^a{}_b U^b{}_a$, slots `(1, 4)` carry $(a^{\mathrm{up}}, a_{\mathrm{down}})$ and
`(3, 2)` carry $(b^{\mathrm{up}}, b_{\mathrm{down}})$, so
`PairSymmetry([(1, 4), (3, 2)], OrientedPair)` identifies $a \leftrightarrow b$ while
forbidding upper/lower flips.

````@example butler_portugal_tensors
# 1) Inconsistent slot character: cyclic-antisymmetric T_{abc} = -T_{bca} forces T = 0.
S_cyc3 = bsgs(3, [[2, 3, 1]]; signs=[-1])
_, sgn_cyc3 = double_coset_canonicalize(S_cyc3, PairSymmetry(), [1, 2, 3])
# 2) Metric trace R^a_{abc} = 0 and symplectic contraction eps^{ab} S_{ab} = 0.
D_sym12 = PairSymmetry([(1, 2)], SymmetricPair)
_, sgn_R_aabc = double_coset_canonicalize(S_riemann, D_sym12, [1, 2, 3, 4])
S_sym2 = bsgs(2, [[2, 1]]; signs=[1])
D_asym12 = PairSymmetry([(1, 2)], AntisymmetricPair)
_, sgn_eps_S = double_coset_canonicalize(S_sym2, D_asym12, [1, 2])
# 3) Antisymmetric-symmetric contraction F^{ab} S_{ab} = 0.
S_FS = bsgs(4, [[2, 1, 3, 4], [1, 2, 4, 3]]; signs=[-1, 1])
D_FS = PairSymmetry([(1, 3), (2, 4)], SymmetricPair)
_, sgn_FS = double_coset_canonicalize(S_FS, D_FS, [1, 2, 3, 4])
# 4) Contragredient T^a{}_b U^b{}_a: a <-> b matches, flipping a does not.
S_triv4 = bsgs(4, Vector{Int}[]; signs=Int[])
D_ori = PairSymmetry([(1, 4), (3, 2)], OrientedPair)
c_d1, s_d1 = double_coset_canonicalize(S_triv4, D_ori, [1, 2, 3, 4])
c_d2, s_d2 = double_coset_canonicalize(S_triv4, D_ori, [3, 4, 1, 2])
c_flip, _ = double_coset_canonicalize(S_triv4, D_ori, [4, 2, 3, 1])
oriented_ok = c_d1 == c_d2 && c_d1 != c_flip && s_d1 == 1 && s_d2 == 1

[
    (; case="Cyclic T_{abc} = -T_{bca}", zero_S=is_vanishing(S_cyc3), sign=Int(sgn_cyc3)),
    (; case="Riemann trace R^a_{abc}", zero_S=false, sign=Int(sgn_R_aabc)),
    (; case="Symplectic eps^{ab} S_{ab}", zero_S=false, sign=Int(sgn_eps_S)),
    (; case="Mixed F^{ab} S_{ab}", zero_S=false, sign=Int(sgn_FS)),
    (; case="Oriented T^a_b U^b_a", zero_S=false, sign=Int(oriented_ok)),
]
````

## 2. Polynomial-Time Symmetric-Block Collapse (Niehoff 2017)

Naive double-coset search hits $k!$ blowup on large totally symmetric tensors contracted
with many dummy pairs. [`double_coset_canonicalize`](@ref) collapses symmetric and
antisymmetric blocks during candidate pruning [Niehoff2017](@cite): a scrambled rank-12
contraction ($|S_{12}| = 12! = 479{,}001{,}600$) with 6 dummy pairs collapses directly to
`1:12` when symmetric and vanishes immediately when antisymmetric.

````@example butler_portugal_tensors
n_blk = 12
swaps = [[j == i ? i + 1 : (j == i + 1 ? i : j) for j in 1:n_blk] for i in 1:(n_blk - 1)]
ord12 = factorial(big(n_blk))
S_sym12 = bsgs(n_blk, swaps; known_order=ord12, signs=ones(Int, n_blk - 1))
S_asym12 = bsgs(n_blk, swaps; known_order=ord12, signs=fill(-1, n_blk - 1))
D_6pairs = PairSymmetry([(2 * i - 1, 2 * i) for i in 1:6], SymmetricPair)

g_scrambled = [11, 4, 9, 2, 7, 12, 1, 6, 3, 10, 5, 8]
c_sym12, s_sym12 = double_coset_canonicalize(S_sym12, D_6pairs, g_scrambled)
_, s_asym12 = double_coset_canonicalize(S_asym12, D_6pairs, g_scrambled)

(;
    group_order=group_order(S_sym12),
    canonical_symmetric=c_sym12,
    symmetric_sign=Int(s_sym12),
    antisymmetric_sign=Int(s_asym12),
)
````

## 3. Classifying Cubic Riemann Scalar Invariants ($R^3$)

For $k$ identical Riemann factors, the slot group is the wreath product $S_k \wr D_4$ of
order $k! \cdot 8^k$ (3072 for $R^3$). We classify six cubic contractions into exact
equivalence classes, separating $I_1 = R_{ab}{}^{cd} R_{cd}{}^{ef} R_{ef}{}^{ab}$ and
$I_2 = R_{acbd} R^{ce}{}_{df} R^{ea}{}_{fb}$ from a vanishing contraction.

````@example butler_portugal_tensors
function riemann_product_bsgs(k::Int)
    n = 4 * k
    gens, signs = Vector{Int}[], Int[]
    for i in 0:(k - 1), (g_local, s_local) in zip(riemann_gens, riemann_signs)
        p = collect(1:n)
        p[(4 * i + 1):(4 * i + 4)] .= 4 * i .+ g_local
        push!(gens, p)
        push!(signs, s_local)
    end
    for i in 1:(k - 1)
        p = collect(1:n)
        a, b = (4 * (i - 1) + 1):(4 * i), (4 * i + 1):(4 * (i + 1))
        p[a], p[b] = collect(b), collect(a)
        push!(gens, p)
        push!(signs, 1)
    end
    return bsgs(n, gens; known_order=factorial(big(k)) * big(8)^k, signs=signs)
end

function indices_to_perm(syms::Vector{Symbol})
    ids = Dict{Symbol,Int}()
    return [haskey(ids, s) ? (ids[s] += 1) : (ids[s] = 2 * length(ids) + 1) for s in syms]
end

cubic_expressions = [
    ("I1_a", [:a, :b, :c, :d, :c, :d, :e, :f, :e, :f, :a, :b]),
    ("I1_b", [:b, :a, :c, :d, :c, :d, :e, :f, :e, :f, :a, :b]),
    ("I1_c", [:c, :d, :a, :b, :e, :f, :c, :d, :a, :b, :e, :f]),
    ("I2_a", [:a, :c, :b, :d, :c, :e, :d, :f, :e, :a, :f, :b]),
    ("I2_b", [:a, :c, :d, :b, :c, :e, :d, :f, :e, :a, :f, :b]),
    ("vanishing_R3", [:a, :a, :b, :c, :b, :c, :d, :e, :d, :e, :f, :f]),
]

S_R3 = riemann_product_bsgs(3)
D_R3 = PairSymmetry([(2 * i - 1, 2 * i) for i in 1:6], SymmetricPair)
dc_reps = Dict{Vector{Int},Tuple{String,Int8}}()
dc_classified = map(cubic_expressions) do (label, syms)
    c_perm, sgn = double_coset_canonicalize(S_R3, D_R3, indices_to_perm(syms))
    if sgn == 0
        (; label, status=:zero, representative="0", sign=0)
    elseif !haskey(dc_reps, c_perm)
        dc_reps[c_perm] = (label, sgn)
        (; label, status=:independent, representative=label, sign=1)
    else
        rep_label, rep_sgn = dc_reps[c_perm]
        (; label, status=:equivalent, representative=rep_label, sign=Int(sgn * rep_sgn))
    end
end
````

Visual breakdown of the $R^3$ equivalence class sizes and exact relative signs:

````@example butler_portugal_tensors
colors = [RGBf(0.0, 0.45, 0.70), RGBf(0.0, 0.62, 0.45), RGBf(0.60, 0.63, 0.67)]
counts = [
    count(r -> r.representative == "I1_a", dc_classified),
    count(r -> r.representative == "I2_a", dc_classified),
    count(r -> r.sign == 0, dc_classified),
]
bar_colors = [
    if r.representative == "I1_a"
        colors[1]
    else
        (r.representative == "I2_a" ? colors[2] : colors[3])
    end for r in dc_classified
]

fig = Figure(; size=(740, 290))
ax1 = Axis(
    fig[1, 1];
    title="R³ Classes (|S| = 3072)",
    xticks=(1:3, ["I₁", "I₂", "Zero"]),
    ylabel="Contractions",
    yticks=0:3,
)
barplot!(ax1, 1:3, counts; color=colors, width=0.55)
ax2 = Axis(
    fig[1, 2];
    title="Relative Sign per Contraction",
    xticks=(1:6, [r.label for r in dc_classified]),
    xticklabelrotation=pi / 6,
    ylabel="Canonical sign",
    yticks=-1:1,
)
hlines!(ax2, [0]; color=RGBf(0.3, 0.3, 0.3), linewidth=1)
barplot!(ax2, 1:6, [r.sign for r in dc_classified]; color=bar_colors, width=0.55)
fig
````

---

*This page was generated using [Literate.jl](https://github.com/fredrikekre/Literate.jl).*


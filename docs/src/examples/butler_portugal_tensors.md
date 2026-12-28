```@meta
EditURL = "../../../examples/butler_portugal_tensors.jl"
```

# Symbolic Tensor Canonicalization via Butler-Portugal Double Cosets

Simplifying high-rank tensor contractions in general relativity and gauge theory requires
bringing every monoterm into a unique normal form under two simultaneous group actions:
**slot symmetries** $S$ (monoterm index symmetries with character $\chi_S$) acting on the
left, and **dummy-index relabelings** $D$ (contraction permutations and metric swaps with
character $\chi_D$) acting on the right [Portugal1998, Manssur2002, MartinGarcia2008](@cite).
Every index assignment $g$ thus represents a signed double coset $S \cdot g \cdot D$.

`GraphCombinations.jl` provides native signed double-coset canonicalization through
[`PermutationBSGS`](@ref) ([`bsgs`](@ref)), [`PairSymmetry`](@ref), and
[`double_coset_canonicalize`](@ref), including Niehoff's polynomial-time symmetric-block
orbit collapse [Niehoff2017](@cite). This example follows that algebraic thread from a
single curvature tensor to cubic scalar invariants:

1. Constructing a certified signed [`PermutationBSGS`](@ref) for the Riemann tensor
   $R_{abcd}$ ($|S| = |D_4| = 8$) and matching it against a colored symmetry gadget.
2. Using [`PairSymmetry`](@ref) to certify zero tensors algebraically (`sign == 0`) across
   symmetric, symplectic, and directed contractions.
3. Defeating the $k!$ symmetric-block blowup on a rank-12 totally symmetric contraction
   ($|S_{12}| = 12!$) in sub-millisecond time [Niehoff2017](@cite).
4. Classifying cubic Riemann scalar invariants ($R^3$, $|S| = 3072$), cross-checking double
   cosets against colored symmetry gadgets, and visualizing both graph representations.

````@example butler_portugal_tensors
using GraphCombinations, Graphs, GraphMakie, CairoMakie
````

## 1. Certified `PermutationBSGS` for the Riemann Tensor $R_{abcd}$

The Riemann curvature tensor $R_{abcd}$ obeys the dihedral monoterm slot symmetry group
$S = D_4$ of order 8, generated on slots `(1, 2, 3, 4)` by:

- antisymmetry in the first pair: $R_{bacd} = -R_{abcd}$ (`[2, 1, 3, 4]`, $\chi_S = -1$),
- antisymmetry in the second pair: $R_{abdc} = -R_{abcd}$ (`[1, 2, 4, 3]`, $\chi_S = -1$),
- pair exchange: $R_{cdab} = +R_{abcd}$ (`[3, 4, 1, 2]`, $\chi_S = +1$).

We construct its certified signed [`PermutationBSGS`](@ref) directly with [`bsgs`](@ref),
and verify that its group order matches the [`bsgs`](@ref) extracted from a 7-vertex colored
tree gadget (`1` root tensor node, `2` antisymmetric pair nodes, and `4` index slot leaves).

````@example butler_portugal_tensors
riemann_gens = [[2, 1, 3, 4], [1, 2, 4, 3], [3, 4, 1, 2]]
riemann_signs = [-1, -1, 1]
S_riemann = bsgs(4, riemann_gens; signs=riemann_signs)

riemann_pure = ColoredGraph(
    [1, 2, 2, 3, 3, 3, 3], [1 => 2, 1 => 3, 2 => 4, 2 => 5, 3 => 6, 3 => 7]
)
B_gadget = bsgs(automorphism_group(riemann_pure))

@assert group_order(S_riemann) == 8
@assert group_order(B_gadget) == 8
@assert [4, 3, 2, 1] in S_riemann
@assert !([2, 3, 4, 1] in S_riemann)

(;
    riemann_bsgs_order=group_order(S_riemann),
    base=base_points(S_riemann),
    gadget_bsgs_order=group_order(B_gadget),
)
````

## 2. `PairSymmetry` and Exact Zero-Tensor Certificates

Calling [`double_coset_canonicalize`](@ref)`(S, D, g)` returns the signed lexicographically
minimal representative `(c, sgn)` in the double coset $S \cdot g \cdot D$. Whenever a
stabilizer pair $(s, d) \in S \times D$ fixes $g$ with combined sign
$\chi_S(s)\,\chi_D(d) = -1$, the tensor vanishes identically and the routine returns
`sgn == 0` as an exact algebraic zero certificate.

````@example butler_portugal_tensors
# 1) R_{aabc} = 0 (symmetric metric contraction across an antisymmetric pair)
D_aabc = PairSymmetry([(1, 2)]; symmetric=true)
_, sgn_R_aabc = double_coset_canonicalize(S_riemann, D_aabc, [1, 2, 3, 4])
@assert sgn_R_aabc == 0

# 2) Symplectic contraction eps^{ab} S_{ab} = 0 (antisymmetric metric on symmetric 2-tensor)
S_sym2 = bsgs(2, [[2, 1]]; signs=[1])
D_symplectic = PairSymmetry([(1, 2)]; antisymmetric=true)
_, sgn_eps_S = double_coset_canonicalize(S_sym2, D_symplectic, [1, 2])
@assert sgn_eps_S == 0

# 3) F^{ab} S_{ab} = 0 (antisymmetric 2-tensor contracted with symmetric 2-tensor)
S_FS = bsgs(4, [[2, 1, 3, 4], [1, 2, 4, 3]]; signs=[-1, 1])
D_FS = PairSymmetry([(1, 3), (2, 4)]; symmetric=true)
_, sgn_FS = double_coset_canonicalize(S_FS, D_FS, [1, 2, 3, 4])
@assert sgn_FS == 0

# 4) Directed non-metric contraction T^a{}_b U^b{}_a (permute dummy pairs without flipping)
S_triv4 = bsgs(4, Vector{Int}[]; signs=Int[])
D_directed = PairSymmetry([(1, 4), (2, 3)]; symmetric=false, antisymmetric=false)
c_dir1, s_dir1 = double_coset_canonicalize(S_triv4, D_directed, [1, 2, 3, 4])
c_dir2, s_dir2 = double_coset_canonicalize(S_triv4, D_directed, [2, 1, 4, 3])
@assert c_dir1 == c_dir2 && s_dir1 == 1 && s_dir2 == 1

# 5) Exact sign cancellation R_{abcd} R^{abdc} + R_{abcd} R^{abcd} = 0
# Build the wreath-product slot group for k identical Riemann factors (order k! * 8^k):
function riemann_product_bsgs(k::Int)
    n = 4 * k
    gens = Vector{Int}[]
    signs = Int[]
    for i in 0:(k - 1)
        off = 4 * i
        for (g_local, s_local) in zip(riemann_gens, riemann_signs)
            p = collect(1:n)
            for j in 1:4
                p[off + j] = off + g_local[j]
            end
            push!(gens, p)
            push!(signs, s_local)
        end
    end
    for i in 1:(k - 1)
        p = collect(1:n)
        for j in 1:4
            p[4 * (i - 1) + j] = 4 * i + j
            p[4 * i + j] = 4 * (i - 1) + j
        end
        push!(gens, p)
        push!(signs, 1)
    end
    return bsgs(n, gens; known_order=factorial(big(k)) * big(8)^k, signs=signs)
end

S_R2 = riemann_product_bsgs(2)
@assert group_order(S_R2) == 128
D_R2 = PairSymmetry([(1, 5), (2, 6), (3, 7), (4, 8)]; symmetric=true)

c_R2_plus, s_R2_plus = double_coset_canonicalize(S_R2, D_R2, [1, 2, 3, 4, 5, 6, 7, 8])
c_R2_minus, s_R2_minus = double_coset_canonicalize(S_R2, D_R2, [1, 2, 3, 4, 5, 6, 8, 7])
@assert c_R2_plus == c_R2_minus
@assert s_R2_plus == -s_R2_minus && s_R2_plus != 0

(;
    R_aabc_sign=sgn_R_aabc,
    eps_S_sign=sgn_eps_S,
    F_S_sign=sgn_FS,
    R2_same_canonical=(c_R2_plus == c_R2_minus),
    R2_sum_cancels=(s_R2_plus + s_R2_minus == 0),
)
````

## 3. Polynomial-Time Symmetric-Block Collapse (Niehoff 2017)

Naive Butler-Portugal search hits exponential $k!$ blowup when a large totally symmetric
tensor is contracted with many dummy pairs. [`double_coset_canonicalize`](@ref) detects
same-pair transpositions and cross-pair double transpositions directly inside its candidate
filter [Niehoff2017](@cite), collapsing both symmetric and antisymmetric blocks in
polynomial time.

Here we canonicalize a scrambled contraction of a totally symmetric rank-12 tensor
($|S_{12}| = 12! = 479{,}001{,}600$) with 6 dummy pairs, and certify that the analogous
totally antisymmetric contraction vanishes immediately:

````@example butler_portugal_tensors
n_block = 12
adj_swaps = [
    [j == i ? i + 1 : (j == i + 1 ? i : j) for j in 1:n_block] for i in 1:(n_block - 1)
]
S_sym12 = bsgs(
    n_block, adj_swaps; known_order=factorial(big(n_block)), signs=ones(Int, n_block - 1)
)
S_asym12 = bsgs(
    n_block, adj_swaps; known_order=factorial(big(n_block)), signs=fill(-1, n_block - 1)
)
D_6pairs = PairSymmetry([(2 * i - 1, 2 * i) for i in 1:6]; symmetric=true)

g_scrambled = [11, 4, 9, 2, 7, 12, 1, 6, 3, 10, 5, 8]
t0 = time_ns()
c_sym12, s_sym12 = double_coset_canonicalize(S_sym12, D_6pairs, g_scrambled)
_, s_asym12 = double_coset_canonicalize(S_asym12, D_6pairs, g_scrambled)
block_ms = (time_ns() - t0) / 1e6

@assert group_order(S_sym12) == factorial(big(12))
@assert c_sym12 == collect(1:12) && s_sym12 == 1
@assert s_asym12 == 0
(;
    symmetric_group_order=group_order(S_sym12),
    canonical_representative=c_sym12,
    symmetric_sign=s_sym12,
    antisymmetric_sign=s_asym12,
    elapsed_ms=round(block_ms; digits=3),
)
````

## 4. Cubic Riemann Scalar Invariants ($R^3$): Double Cosets vs. Colored Gadgets

Finally, we classify six cubic Riemann contractions separating the vanishing term from the
two independent scalar curvature invariants
$I_1 = R_{ab}{}^{cd} R_{cd}{}^{ef} R_{ef}{}^{ab}$ and
$I_2 = R_{acbd} R^{ce}{}_{df} R^{ea}{}_{fb}$. We run both native 12-slot
[`double_coset_canonicalize`](@ref) ($|S_{R^3}| = 3! \cdot 8^3 = 3072$) and colored
graph symmetry gadgets, verifying 100% agreement across all six contractions.

````@example butler_portugal_tensors
cubic_expressions = [
    ("I1_a", [:a, :b, :c, :d, :c, :d, :e, :f, :e, :f, :a, :b]),
    ("I1_b", [:b, :a, :c, :d, :c, :d, :e, :f, :e, :f, :a, :b]),
    ("I1_c", [:c, :d, :a, :b, :e, :f, :c, :d, :a, :b, :e, :f]),
    ("I2_a", [:a, :c, :b, :d, :c, :e, :d, :f, :e, :a, :f, :b]),
    ("I2_b", [:a, :c, :d, :b, :c, :e, :d, :f, :e, :a, :f, :b]),
    ("vanishing_R3", [:a, :a, :b, :c, :b, :c, :d, :e, :d, :e, :f, :f]),
]

# Method A: Native Butler-Portugal double-coset canonicalization on 12 slots
S_R3 = riemann_product_bsgs(3)
@assert group_order(S_R3) == 3072
D_R3 = PairSymmetry([(2 * i - 1, 2 * i) for i in 1:6]; symmetric=true)

function indices_to_perm(syms::Vector{Symbol})
    next_id = Dict{Symbol,Int}()
    used = Dict{Symbol,Int}()
    perm = Vector{Int}(undef, length(syms))
    pair_counter = 0
    for (i, sym) in enumerate(syms)
        if !haskey(next_id, sym)
            pair_counter += 1
            next_id[sym] = 2 * pair_counter - 1
            used[sym] = 0
        end
        perm[i] = next_id[sym] + used[sym]
        used[sym] += 1
    end
    return perm
end

dc_reps = Dict{Vector{Int},Tuple{String,Int8}}()
dc_classified = NamedTuple[]
for (label, syms) in cubic_expressions
    c_perm, sgn = double_coset_canonicalize(S_R3, D_R3, indices_to_perm(syms))
    if sgn == 0
        push!(dc_classified, (; label, status=:zero, representative="0", sign=0))
    elseif !haskey(dc_reps, c_perm)
        dc_reps[c_perm] = (label, sgn)
        push!(dc_classified, (; label, status=:independent, representative=label, sign=1))
    else
        rep_label, rep_sgn = dc_reps[c_perm]
        rel = Int(sgn * rep_sgn)
        push!(
            dc_classified, (; label, status=:equivalent, representative=rep_label, sign=rel)
        )
    end
end

# Method B: Colored Riemann symmetry gadget + parity character chi_S(sigma)
struct RiemannGadgetTerm
    graph::ColoredGraph
    antisym_pairs::Vector{Tuple{Int,Int}}
end

function build_riemann_gadget(syms::Vector{Symbol})
    colors = Int[]
    edges = Tuple{Int,Int,Int}[]
    antisym_pairs = Tuple{Int,Int}[]
    index_slots = Dict{Symbol,Vector{Int}}()
    add_v!(c::Int) = (push!(colors, c); length(colors))
    for k in 0:2
        r = add_v!(1)
        p1, p2 = add_v!(2), add_v!(2)
        s1, s2, s3, s4 = add_v!(3), add_v!(3), add_v!(3), add_v!(3)
        append!(
            edges,
            [(r, p1, 1), (r, p2, 1), (p1, s1, 1), (p1, s2, 1), (p2, s3, 1), (p2, s4, 1)],
        )
        push!(antisym_pairs, (s1, s2), (s3, s4))
        for (sym, v) in zip(syms[(4 * k + 1):(4 * k + 4)], (s1, s2, s3, s4))
            push!(get!(Vector{Int}, index_slots, sym), v)
        end
    end
    for slots in values(index_slots)
        push!(edges, (slots[1], slots[2], 2))
    end
    return RiemannGadgetTerm(ColoredGraph(colors, edges), antisym_pairs)
end

function parity_character(t1::RiemannGadgetTerm, t2::RiemannGadgetTerm, perm)
    rank = invperm(perm)
    fwd = Set(t2.antisym_pairs)
    rev = Set((v, u) for (u, v) in t2.antisym_pairs)
    chi = 1
    for (u, v) in t1.antisym_pairs
        img = (rank[u], rank[v])
        img in fwd && continue
        img in rev ? (chi = -chi) : error("Antisymmetric pair structure not preserved.")
    end
    return chi
end

gadget_reps = Dict{ColoredGraph,Tuple{String,RiemannGadgetTerm}}()
gadget_signs = Int[]
for (label, syms) in cubic_expressions
    term = build_riemann_gadget(syms)
    G = automorphism_group(term.graph)
    if any(p -> parity_character(term, term, p) == -1, generators(G))
        push!(gadget_signs, 0)
        continue
    end
    canon = canonical_form(term.graph)
    if !haskey(gadget_reps, canon)
        gadget_reps[canon] = (label, term)
        push!(gadget_signs, 1)
    else
        _, rep_term = gadget_reps[canon]
        w = isomorphism(term.graph, rep_term.graph)
        push!(gadget_signs, parity_character(term, rep_term, w))
    end
end

@assert length(dc_reps) == 2
@assert [c.sign for c in dc_classified] == [1, -1, 1, 1, -1, 0]
@assert [c.sign for c in dc_classified] == gadget_signs
````

Visualizing the single Riemann gadget next to the contracted cubic scalar invariant $I_1$
shows the direct geometric correspondence between double cosets and graph automorphisms:
left multiplication by $S$ permutes the internal tree branches and identical $R$-factors
(dark structural edges), while right multiplication by $D$ permutes and flips the six
vermilion dummy-contraction bridges connecting the slot leaves.

````@example butler_portugal_tensors
c_root = RGBf(0.11, 0.24, 0.45)
c_pair = RGBf(0.90, 0.62, 0.0)
c_slot = RGBf(0.0, 0.62, 0.45)
c_struct = RGBf(0.28, 0.31, 0.36)
c_dummy = RGBf(0.84, 0.37, 0.0)

# Panel (a): 7-vertex Riemann gadget
sg_r1 = Graphs.SimpleGraph{Int}(num_vertices(riemann_pure))
for e in edge_entries(riemann_pure)
    Graphs.add_edge!(sg_r1, e.src, e.dst)
end
r1_pos = Point2f[
    Point2f(0.0, 1.35),
    Point2f(-0.75, 0.25),
    Point2f(0.75, 0.25),
    Point2f(-1.25, -0.95),
    Point2f(-0.30, -0.95),
    Point2f(0.30, -0.95),
    Point2f(1.25, -0.95),
]
r1_colors = [c_root, c_pair, c_pair, c_slot, c_slot, c_slot, c_slot]
r1_labels = ["R", "p1", "p2", "a", "b", "c", "d"]

# Panel (b): 21-vertex contracted cubic invariant I_1
term_I1 = build_riemann_gadget(cubic_expressions[1][2])
g_I1 = term_I1.graph
sg_I1 = Graphs.SimpleGraph{Int}(num_vertices(g_I1))
I1_ecolor_map = Dict{Tuple{Int,Int},Int}()
for e in edge_entries(g_I1)
    Graphs.add_edge!(sg_I1, e.src, e.dst)
    I1_ecolor_map[(min(e.src, e.dst), max(e.src, e.dst))] = e.color
end

# Place the 3 Riemann trees radially at 90°, -30° (bottom-right), and 210° (bottom-left)
# so all 6 dummy-contraction bridges run in parallel pairs with zero edge crossings.
I1_pos = Point2f[]
I1_labels = String[]
I1_ncolors = RGBf[]
base_angles = [pi / 2, -pi / 6, 7pi / 6]
slot_names = [("a", "b", "c", "d"), ("c", "d", "e", "f"), ("e", "f", "a", "b")]
for (k, theta) in enumerate(base_angles)
    dir = Point2f(cos(theta), sin(theta))
    tan_v = Point2f(-sin(theta), cos(theta))
    r_pos = 2.45f0 * dir
    p1_pos = 1.65f0 * dir + 0.58f0 * tan_v
    p2_pos = 1.65f0 * dir - 0.58f0 * tan_v
    s1_pos = 1.04f0 * dir + 0.34f0 * tan_v
    s2_pos = 0.92f0 * dir + 0.92f0 * tan_v
    s3_pos = 1.04f0 * dir - 0.34f0 * tan_v
    s4_pos = 0.92f0 * dir - 0.92f0 * tan_v
    append!(I1_pos, [r_pos, p1_pos, p2_pos, s1_pos, s2_pos, s3_pos, s4_pos])
    append!(I1_ncolors, [c_root, c_pair, c_pair, c_slot, c_slot, c_slot, c_slot])
    append!(I1_labels, ["R$k", "", "", slot_names[k]...])
end

I1_ecolor = [
    if I1_ecolor_map[(
        min(Graphs.src(e), Graphs.dst(e)), max(Graphs.src(e), Graphs.dst(e))
    )] == 2
        c_dummy
    else
        c_struct
    end for e in Graphs.edges(sg_I1)
]
I1_ewidth = [
    if I1_ecolor_map[(
        min(Graphs.src(e), Graphs.dst(e)), max(Graphs.src(e), Graphs.dst(e))
    )] == 2
        2.5
    else
        1.7
    end for e in Graphs.edges(sg_I1)
]
I1_estyle = [
    if I1_ecolor_map[(
        min(Graphs.src(e), Graphs.dst(e)), max(Graphs.src(e), Graphs.dst(e))
    )] == 2
        :dash
    else
        :solid
    end for e in Graphs.edges(sg_I1)
]

fig_tensor = Figure(; size=(860, 440))
ax_r1 = Axis(
    fig_tensor[1, 1]; title="(a) Riemann Gadget R_abcd (|S| = |D₄| = 8)", titlesize=12.5
)
graphplot!(
    ax_r1,
    sg_r1;
    layout=Returns(r1_pos),
    node_color=r1_colors,
    node_size=28,
    edge_color=c_struct,
    edge_width=2.2,
    nlabels=r1_labels,
    nlabels_align=(:center, :center),
    nlabels_color=:white,
    nlabels_fontsize=11,
)
hidedecorations!(ax_r1)
hidespines!(ax_r1)
ax_r1.aspect = DataAspect()
xlims!(ax_r1, -1.75, 1.75)
ylims!(ax_r1, -1.5, 1.85)

ax_I1 = Axis(
    fig_tensor[1, 2];
    title="(b) Cubic Scalar Invariant I₁ = R_ab^cd R_cd^ef R_ef^ab",
    titlesize=12.5,
)
graphplot!(
    ax_I1,
    sg_I1;
    layout=Returns(I1_pos),
    node_color=I1_ncolors,
    node_size=20,
    edge_color=I1_ecolor,
    edge_width=I1_ewidth,
    edge_attr=(; linestyle=I1_estyle),
    nlabels=I1_labels,
    nlabels_align=(:center, :center),
    nlabels_color=:white,
    nlabels_fontsize=9,
)
hidedecorations!(ax_I1)
hidespines!(ax_I1)
ax_I1.aspect = DataAspect()
xlims!(ax_I1, -2.95, 2.95)
ylims!(ax_I1, -2.65, 2.95)

Legend(
    fig_tensor[2, 1:2],
    [
        MarkerElement(; color=c_root, marker=:circle, markersize=12),
        MarkerElement(; color=c_pair, marker=:circle, markersize=12),
        MarkerElement(; color=c_slot, marker=:circle, markersize=12),
        LineElement(; color=c_struct, linestyle=:solid, linewidth=2.0),
        LineElement(; color=c_dummy, linestyle=:dash, linewidth=2.5),
    ],
    [
        "Tensor root (R)",
        "Antisymmetric pair node",
        "Index slot leaf",
        "Slot-tree edge (S)",
        "Dummy contraction (D)",
    ];
    orientation=:horizontal,
    nbanks=2,
    framevisible=false,
    labelsize=10.5,
)
rowsize!(fig_tensor.layout, 2, Auto(0.16))
fig_tensor
````

Classification summary for all six cubic contractions:

````@example butler_portugal_tensors
dc_classified
````

---

*This page was generated using [Literate.jl](https://github.com/fredrikekre/Literate.jl).*


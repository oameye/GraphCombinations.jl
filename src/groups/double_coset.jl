# --- Butler-Portugal Signed Double-Coset Canonicalization ---

"""
    PairSymmetry(pairs, pair_classes, class_symmetric, class_antisymmetric)
    PairSymmetry(pairs; symmetric=true, antisymmetric=false)
    PairSymmetry()

Analytic paired-slot symmetry group `D` acting on `1:n` as a direct product of wreath products
`C_2 wr S_m` (with `+1` or `-1` pair-flip character) and symmetric groups `S_m`.

Each entry `(a, b)` in `pairs` is a disjoint ordered pair belonging to class
`c = pair_classes[k]`. Pairs within the same class `c` can be arbitrarily permuted with sign
`+1` (`S_m`). Swapping the two endpoints `(a, b) -> (b, a)` of a pair in class `c` is:
- allowed with sign `+1` when `class_symmetric[c]` is `true` (`C_2 wr S_m` with `+1` pair flip),
- allowed with sign `-1` when `class_antisymmetric[c]` is `true` (`C_2 wr S_m` with `-1` pair flip),
- disallowed when both are `false` (oriented pair symmetry, `S_m`).

Points not appearing in `pairs` are fixed by every element of `D`.
"""
struct PairSymmetry
    pairs::Vector{Tuple{Int,Int}}
    pair_classes::Vector{Int}
    class_symmetric::Vector{Bool}
    class_antisymmetric::Vector{Bool}

    function PairSymmetry(
        pairs::Vector{Tuple{Int,Int}},
        pair_classes::Vector{Int},
        class_symmetric::Vector{Bool},
        class_antisymmetric::Vector{Bool},
    )
        length(pairs) == length(pair_classes) || throw(
            ArgumentError(
                "PairSymmetry: pairs length $(length(pairs)) must match pair_classes length $(length(pair_classes))",
            ),
        )
        length(class_symmetric) == length(class_antisymmetric) || throw(
            ArgumentError(
                "PairSymmetry: class_symmetric and class_antisymmetric must have equal length",
            ),
        )
        num_classes = length(class_symmetric)
        for c in 1:num_classes
            if class_symmetric[c] && class_antisymmetric[c]
                throw(
                    ArgumentError(
                        "PairSymmetry: class $c cannot be both symmetric and antisymmetric"
                    ),
                )
            end
        end
        max_idx = 0
        for (idx, (a, b)) in enumerate(pairs)
            (a >= 1 && b >= 1) || throw(
                ArgumentError(
                    "PairSymmetry: pair endpoints must be positive integers, got ($a, $b)",
                ),
            )
            a != b || throw(
                ArgumentError(
                    "PairSymmetry: pair endpoints must be distinct, got ($a, $b)"
                ),
            )
            c = pair_classes[idx]
            (1 <= c <= num_classes) || throw(
                ArgumentError("PairSymmetry: pair class $c out of range 1:$num_classes")
            )
            a > max_idx && (max_idx = a)
            b > max_idx && (max_idx = b)
        end
        seen = falses(max_idx)
        for (a, b) in pairs
            (seen[a] || seen[b]) && throw(
                ArgumentError(
                    "PairSymmetry: point appears in more than one pair: ($a, $b)"
                ),
            )
            seen[a] = true
            seen[b] = true
        end
        return new(pairs, pair_classes, class_symmetric, class_antisymmetric)
    end
end

function PairSymmetry(
    pairs::AbstractVector{Tuple{Int,Int}},
    pair_classes::AbstractVector{<:Integer},
    class_symmetric::AbstractVector{Bool},
    class_antisymmetric::AbstractVector{Bool},
)
    return PairSymmetry(
        collect(Tuple{Int,Int}, pairs),
        Int[Int(c) for c in pair_classes],
        collect(Bool, class_symmetric),
        collect(Bool, class_antisymmetric),
    )
end

function PairSymmetry(
    pairs::AbstractVector{Tuple{Int,Int}};
    antisymmetric::Bool=false,
    symmetric::Bool=!antisymmetric,
)
    isempty(pairs) && return PairSymmetry(Tuple{Int,Int}[], Int[], Bool[], Bool[])
    return PairSymmetry(
        collect(Tuple{Int,Int}, pairs),
        fill(1, length(pairs)),
        Bool[symmetric],
        Bool[antisymmetric],
    )
end

PairSymmetry() = PairSymmetry(Tuple{Int,Int}[], Int[], Bool[], Bool[])

function Base.show(io::IO, D::PairSymmetry)
    print(
        io,
        "PairSymmetry(pairs=",
        length(D.pairs),
        ", classes=",
        length(D.class_symmetric),
        ")",
    )
    return nothing
end

# --- Internal O(1) PairSymmetry state and double-coset search context ---

struct PairState
    n::Int
    num_pairs::Int
    pair_a::Vector{Int}
    pair_b::Vector{Int}
    pair_class::Vector{Int}
    class_can_flip::Vector{Bool}
    class_flip_sign::Vector{Int8}
    pair_of::Vector{Int}
    side_of::Vector{Int8}
    partner_of::Vector{Int}
    class_offsets::Vector{Int}
    class_pairs_any::Vector{Int}
    class_pairs_s1::Vector{Int}
    class_pairs_s2::Vector{Int}
    pair_fixed::Vector{Bool}
end

function PairState(D::PairSymmetry, n::Int)::PairState
    num_pairs = length(D.pairs)
    num_classes = length(D.class_symmetric)
    pair_a = Vector{Int}(undef, num_pairs)
    pair_b = Vector{Int}(undef, num_pairs)
    pair_class = copy(D.pair_classes)
    pair_of = zeros(Int, n)
    side_of = zeros(Int8, n)
    partner_of = zeros(Int, n)

    @inbounds for k in 1:num_pairs
        a, b = D.pairs[k]
        (a <= n && b <= n) || throw(
            ArgumentError("double_coset_canonicalize: pair ($a, $b) exceeds degree $n")
        )
        pair_a[k] = a
        pair_b[k] = b
        pair_of[a] = k
        pair_of[b] = k
        side_of[a] = Int8(1)
        side_of[b] = Int8(2)
        partner_of[a] = b
        partner_of[b] = a
    end

    class_can_flip = Vector{Bool}(undef, num_classes)
    class_flip_sign = Vector{Int8}(undef, num_classes)
    @inbounds for c in 1:num_classes
        class_can_flip[c] = D.class_symmetric[c] || D.class_antisymmetric[c]
        class_flip_sign[c] = D.class_antisymmetric[c] ? Int8(-1) : Int8(1)
    end

    # Group pairs by class and pre-sort each class by min(a, b), by a, and by b.
    counts = zeros(Int, num_classes)
    @inbounds for k in 1:num_pairs
        counts[pair_class[k]] += 1
    end
    class_offsets = Vector{Int}(undef, num_classes + 1)
    pos = 1
    @inbounds for c in 1:num_classes
        class_offsets[c] = pos
        pos += counts[c]
    end
    @inbounds class_offsets[num_classes + 1] = pos

    class_pairs_any = Vector{Int}(undef, num_pairs)
    cursors = copy(class_offsets)
    @inbounds for k in 1:num_pairs
        c = pair_class[k]
        class_pairs_any[cursors[c]] = k
        cursors[c] += 1
    end
    class_pairs_s1 = copy(class_pairs_any)
    class_pairs_s2 = copy(class_pairs_any)

    for c in 1:num_classes
        lo = @inbounds class_offsets[c]
        hi = @inbounds class_offsets[c + 1] - 1
        lo >= hi && continue
        sort!(
            view(class_pairs_any, lo:hi);
            by=k -> min(@inbounds(pair_a[k]), @inbounds(pair_b[k])),
        )
        sort!(view(class_pairs_s1, lo:hi); by=k -> @inbounds(pair_a[k]))
        sort!(view(class_pairs_s2, lo:hi); by=k -> @inbounds(pair_b[k]))
    end

    return PairState(
        n,
        num_pairs,
        pair_a,
        pair_b,
        pair_class,
        class_can_flip,
        class_flip_sign,
        pair_of,
        side_of,
        partner_of,
        class_offsets,
        class_pairs_any,
        class_pairs_s1,
        class_pairs_s2,
        falses(num_pairs),
    )
end

# Returns `(r_min, target_pair)` for point `q` under the current stabilizer `D^(i)`.
# `target_pair == 0` means `q` is fixed by `D^(i)`.
@inline function pair_orbit_min(state::PairState, q::Int)::Tuple{Int,Int}
    @inbounds k = state.pair_of[q]
    (iszero(k) || @inbounds(state.pair_fixed[k])) && return q, 0
    @inbounds c = state.pair_class[k]
    @inbounds lo = state.class_offsets[c]
    @inbounds hi = state.class_offsets[c + 1] - 1
    @inbounds if state.class_can_flip[c]
        for idx in lo:hi
            j = state.class_pairs_any[idx]
            if !state.pair_fixed[j]
                return min(state.pair_a[j], state.pair_b[j]), j
            end
        end
    elseif state.side_of[q] == Int8(1)
        for idx in lo:hi
            j = state.class_pairs_s1[idx]
            if !state.pair_fixed[j]
                return state.pair_a[j], j
            end
        end
    else
        for idx in lo:hi
            j = state.class_pairs_s2[idx]
            if !state.pair_fixed[j]
                return state.pair_b[j], j
            end
        end
    end
    return q, 0
end

# Applies a coset rep `d in D^(i)` mapping `q -> r_min` on the right of `g_vec`, returning `chi_D(d)`.
function pair_apply_coset_right!(
    g_vec::Vector{Int}, state::PairState, q::Int, r_min::Int, target_pair::Int
)::Int8
    iszero(target_pair) && return Int8(1)
    @inbounds k = state.pair_of[q]
    @inbounds c = state.pair_class[k]
    n = state.n
    if k == target_pair
        q == r_min && return Int8(1)
        @inbounds ak = state.pair_a[k]
        @inbounds bk = state.pair_b[k]
        @inbounds for x in 1:n
            val = g_vec[x]
            if val == ak
                g_vec[x] = bk
            elseif val == bk
                g_vec[x] = ak
            end
        end
        return @inbounds state.class_flip_sign[c]
    end

    @inbounds ak = state.pair_a[k]
    @inbounds bk = state.pair_b[k]
    @inbounds aj = state.pair_a[target_pair]
    @inbounds bj = state.pair_b[target_pair]
    @inbounds if state.side_of[q] == state.side_of[r_min]
        # Swap `(ak <-> aj)` and `(bk <-> bj)`: pair swap with sign `+1`.
        for x in 1:n
            val = g_vec[x]
            if val == ak
                g_vec[x] = aj
            elseif val == aj
                g_vec[x] = ak
            elseif val == bk
                g_vec[x] = bj
            elseif val == bj
                g_vec[x] = bk
            end
        end
    else
        # Swap `(ak <-> bj)` and `(bk <-> aj)`: pair swap + 2 pair flips = sign `+1`.
        for x in 1:n
            val = g_vec[x]
            if val == ak
                g_vec[x] = bj
            elseif val == bj
                g_vec[x] = ak
            elseif val == bk
                g_vec[x] = aj
            elseif val == aj
                g_vec[x] = bk
            end
        end
    end
    return Int8(1)
end

# Tests whether bijection `d_img` belongs to the current stabilizer `D^(i)` and returns `(in_D, chi_D(d))`.
function pair_check_permutation(state::PairState, d_img::Vector{Int})::Tuple{Bool,Int8}
    n = state.n
    pair_of = state.pair_of
    pair_fixed = state.pair_fixed
    @inbounds for x in 1:n
        k = pair_of[x]
        if iszero(k) || pair_fixed[k]
            d_img[x] == x || return false, Int8(0)
        end
    end
    sgn = Int8(1)
    @inbounds for k in 1:state.num_pairs
        pair_fixed[k] && continue
        ak = state.pair_a[k]
        bk = state.pair_b[k]
        c = state.pair_class[k]
        img_a = d_img[ak]
        img_b = d_img[bk]
        j = pair_of[img_a]
        (iszero(j) || pair_fixed[j] || state.pair_class[j] != c) && return false, Int8(0)
        if img_a == state.pair_a[j] && img_b == state.pair_b[j]
            continue
        elseif state.class_can_flip[c] &&
            img_a == state.pair_b[j] &&
            img_b == state.pair_a[j]
            sgn = Int8(sgn * state.class_flip_sign[c])
        else
            return false, Int8(0)
        end
    end
    return true, sgn
end

mutable struct DoubleCosetContext
    S::PermutationBSGS
    state::PairState
    has_best::Bool
    vanished::Bool
    best::Vector{Int}
    best_sign::Int8
    d_img::Vector{Int}
    g_inv::Vector{Int}
    tau_buf::Vector{Int}
    tmp_left::Vector{Int}
    cand_pos::Vector{Int}
    word_ids::Vector{Int32}
end

function DoubleCosetContext(S::PermutationBSGS, state::PairState)
    n = S.n
    return DoubleCosetContext(
        S,
        state,
        false,
        false,
        Vector{Int}(undef, n),
        Int8(0),
        Vector{Int}(undef, n),
        Vector{Int}(undef, n),
        collect(1:n),
        Vector{Int}(undef, n),
        zeros(Int, n),
        Int32[],
    )
end

@inline function compare_prefix(a::Vector{Int}, b::Vector{Int}, len::Int)::Int
    @inbounds for idx in 1:len
        ai = a[idx]
        bi = b[idx]
        ai < bi && return -1
        ai > bi && return 1
    end
    return 0
end

# Applies `s_p` (from level `lvl` of `S`, mapping `base[lvl] -> pt`) on the left of `out`.
function apply_bsgs_coset_left!(
    out::Vector{Int}, tmp::Vector{Int}, S::PermutationBSGS, lvl::Int, pt::Int
)::Int8
    base_pt = Int(@inbounds S.base[lvl])
    pt == base_pt && return Int8(1)
    n = S.n
    off = (lvl - 1) * n
    cur = pt
    @inbounds while cur != base_pt
        step = Int(S.schreier_gen[off + cur])
        if step > 0
            sparse_perm_apply_left!(
                out, tmp, S.gen_offsets, S.gen_domain, S.gen_images, step
            )
        else
            sparse_perm_apply_left!(
                out, tmp, S.inv_offsets, S.inv_domain, S.inv_images, -step
            )
        end
        cur = Int(S.schreier_prev[off + cur])
    end
    return S.has_character ? (@inbounds S.schreier_sign[off + pt]) : Int8(1)
end

# Prunes equivalent candidates in `cands` using exact stabilizer elements in `S^(lvl) x D^(i)`.
# Sets `ctx.vanished = true` immediately if any stabilizer element has total sign `-1`.
function double_coset_prune_candidates!(
    ctx::DoubleCosetContext, cands::Vector{Int}, lvl::Int, g_cur::Vector{Int}
)::Vector{Int}
    nc = length(cands)
    nc <= 1 && return cands

    S = ctx.S
    state = ctx.state
    n = S.n
    L = length(S.base)
    cand_pos = ctx.cand_pos
    @inbounds for idx in 1:nc
        cand_pos[cands[idx]] = idx
    end

    parent = collect(1:nc)
    d_img = ctx.d_img
    goff = S.gen_offsets
    gdom = S.gen_domain
    gimg = S.gen_images

    # Step A: test strong generators of `S^(lvl)` for membership in `Stab_{S x D}(g_cur)`.
    checked_gens = 0
    @inbounds for k in lvl:L
        gen_id = Int(S.level_head[k])
        while !iszero(gen_id) && checked_gens < 64
            checked_gens += 1
            for x in 1:n
                d_img[x] = x
            end
            for k_idx in goff[gen_id]:(goff[gen_id + 1] - 1)
                x = Int(gdom[k_idx])
                sx = Int(gimg[k_idx])
                d_img[g_cur[sx]] = g_cur[x]
            end
            in_D, d_sgn = pair_check_permutation(state, d_img)
            if in_D
                s_sgn = S.has_character ? S.gen_sign[gen_id] : Int8(1)
                if Int8(s_sgn * d_sgn) == Int8(-1)
                    ctx.vanished = true
                    for idx in 1:nc
                        cand_pos[cands[idx]] = 0
                    end
                    return Int[]
                end
                for idx in 1:nc
                    p = cands[idx]
                    sp = sparse_perm_eval(goff, gdom, gimg, n, gen_id, p)
                    sp_idx = cand_pos[sp]
                    if !iszero(sp_idx)
                        union_min_root!(parent, idx, sp_idx)
                    end
                end
            end
            gen_id = Int(S.gen_next[gen_id])
        end
    end

    @inbounds for idx in 1:nc
        cand_pos[cands[idx]] = 0
    end

    reps = Int[]
    @inbounds for idx in 1:nc
        if find_root(parent, idx) == idx
            push!(reps, cands[idx])
        end
    end
    length(reps) <= 1 && return reps

    # Step B (Niehoff-style fast path): test same-pair transpositions `(p0, p)` and cross-pair
    # double transpositions `(p0, p)(p0', p')` in `S^(lvl)` to collapse symmetric/antisymmetric
    # slot orbits in polynomial time and detect vanishing double cosets immediately.
    g_inv = ctx.g_inv
    @inbounds for x in 1:n
        g_inv[g_cur[x]] = x
    end
    tau = ctx.tau_buf
    word_ids = ctx.word_ids
    kept = Int[]

    @inbounds for p in reps
        q = g_cur[p]
        k = state.pair_of[q]
        if iszero(k) || state.pair_fixed[k]
            push!(kept, p)
            continue
        end
        c = state.pair_class[k]
        q_partner = state.partner_of[q]
        p_partner = g_inv[q_partner]
        pruned = false

        # Case 1: check if a kept representative already holds `partner(q)` (same free pair `k`).
        if state.class_can_flip[c]
            for p0 in kept
                if g_cur[p0] == q_partner
                    tau[p0] = p
                    tau[p] = p0
                    in_S, s_sgn = sift_membership_sign!(word_ids, tau, S, lvl)
                    tau[p0] = p0
                    tau[p] = p
                    if in_S
                        if Int8(s_sgn * state.class_flip_sign[c]) == Int8(-1)
                            ctx.vanished = true
                            return Int[]
                        end
                        pruned = true
                    end
                    break
                end
            end
        end
        pruned && continue

        # Case 2: check cross-pair double transposition `(p0, p)(p0', p')` against first reps.
        limit_reps = min(length(kept), 4)
        for idx in 1:limit_reps
            p0 = kept[idx]
            q0 = g_cur[p0]
            k0 = state.pair_of[q0]
            (iszero(k0) || state.pair_fixed[k0] || k0 == k || state.pair_class[k0] != c) &&
                continue
            p0_partner = g_inv[state.partner_of[q0]]
            tau[p0] = p
            tau[p] = p0
            tau[p0_partner] = p_partner
            tau[p_partner] = p0_partner
            in_S, s_sgn = sift_membership_sign!(word_ids, tau, S, lvl)
            tau[p0] = p0
            tau[p] = p
            tau[p0_partner] = p0_partner
            tau[p_partner] = p_partner
            if in_S
                if s_sgn == Int8(-1)
                    ctx.vanished = true
                    return Int[]
                end
                pruned = true
                break
            end
        end
        pruned || push!(kept, p)
    end
    return kept
end

function double_coset_search!(
    ctx::DoubleCosetContext, slot::Int, lvl::Int, g_cur::Vector{Int}, sgn_cur::Int8
)::Nothing
    ctx.vanished && return nothing
    S = ctx.S
    n = S.n

    if slot > n
        if !ctx.has_best
            copyto!(ctx.best, g_cur)
            ctx.best_sign = sgn_cur
            ctx.has_best = true
        else
            cmp = compare_prefix(g_cur, ctx.best, n)
            if cmp < 0
                copyto!(ctx.best, g_cur)
                ctx.best_sign = sgn_cur
            elseif iszero(cmp) && sgn_cur != ctx.best_sign
                ctx.vanished = true
            end
        end
        return nothing
    end

    prefix_cmp = 0
    if ctx.has_best && slot > 1
        prefix_cmp = compare_prefix(g_cur, ctx.best, slot - 1)
        prefix_cmp > 0 && return nothing
    end

    state = ctx.state
    L = length(S.base)
    active_lvl = (lvl <= L && Int(@inbounds S.base[lvl]) == slot)

    if !active_lvl
        # Slot `slot` is fixed by `S^(lvl)`: only `p = slot` is reachable.
        q = @inbounds g_cur[slot]
        r_min, target_pair = pair_orbit_min(state, q)
        if ctx.has_best && iszero(prefix_cmp) && r_min > @inbounds(ctx.best[slot])
            return nothing
        end
        if iszero(target_pair)
            g_next = g_cur
            d_sgn = Int8(1)
        else
            g_next = copy(g_cur)
            d_sgn = pair_apply_coset_right!(g_next, state, q, r_min, target_pair)
        end
        toggled_pair = 0
        @inbounds begin
            rk = state.pair_of[r_min]
            if !iszero(rk) && !state.pair_fixed[rk]
                state.pair_fixed[rk] = true
                toggled_pair = rk
            end
        end
        double_coset_search!(ctx, slot + 1, lvl, g_next, Int8(sgn_cur * d_sgn))
        if !iszero(toggled_pair)
            @inbounds state.pair_fixed[toggled_pair] = false
        end
        return nothing
    end

    # Active BSGS level `lvl` with `S.base[lvl] == slot`: scan `orbit(S^(lvl), slot)`.
    lo = @inbounds S.orbit_offsets[lvl]
    hi = @inbounds S.orbit_offsets[lvl + 1] - 1
    r_min = typemax(Int)
    cands = Int[]
    @inbounds for idx in lo:hi
        pt = Int(S.orbit_pts[idx])
        q = g_cur[pt]
        cand_r, _ = pair_orbit_min(state, q)
        if cand_r < r_min
            r_min = cand_r
            empty!(cands)
            push!(cands, pt)
        elseif cand_r == r_min
            push!(cands, pt)
        end
    end

    if ctx.has_best && iszero(prefix_cmp) && r_min > @inbounds(ctx.best[slot])
        return nothing
    end

    kept = double_coset_prune_candidates!(ctx, cands, lvl, g_cur)
    ctx.vanished && return nothing

    # Fix the pair containing `r_min` (if any) for all child branches at `slot + 1`.
    # Compute `target_pair` before fixing so each branch can apply `d` cleanly.
    g_next = Vector{Int}(undef, n)
    for pt in kept
        ctx.vanished && return nothing
        # Re-check pruning in case an earlier branch tightened `ctx.best`.
        if ctx.has_best && slot > 1
            cmp_now = compare_prefix(g_cur, ctx.best, slot - 1)
            cmp_now > 0 && return nothing
            if iszero(cmp_now) && r_min > @inbounds(ctx.best[slot])
                return nothing
            end
        elseif ctx.has_best && slot == 1 && r_min > @inbounds(ctx.best[1])
            return nothing
        end

        q = @inbounds g_cur[pt]
        _, target_pair = pair_orbit_min(state, q)
        copyto!(g_next, g_cur)
        s_sgn = apply_bsgs_coset_left!(g_next, ctx.tmp_left, S, lvl, pt)
        d_sgn = pair_apply_coset_right!(g_next, state, q, r_min, target_pair)

        toggled_pair = 0
        @inbounds begin
            rk = state.pair_of[r_min]
            if !iszero(rk) && !state.pair_fixed[rk]
                state.pair_fixed[rk] = true
                toggled_pair = rk
            end
        end
        double_coset_search!(ctx, slot + 1, lvl + 1, g_next, Int8(sgn_cur * s_sgn * d_sgn))
        if !iszero(toggled_pair)
            @inbounds state.pair_fixed[toggled_pair] = false
        end
    end
    return nothing
end

"""
    double_coset_canonicalize(S::PermutationBSGS, D::PairSymmetry, g::AbstractVector{<:Integer}) -> Tuple{Vector{Int}, Int8}

Compute the signed lexicographically minimal representative `(canonical_g, sign)` in the
double coset `S * g * D`, where `(s * g * d)[i] = d[g[s[i]]]` (left symmetry `s in S` acts on
the left, paired-slot symmetry `d in D` acts on the right).

Returns `(canonical_g, Int8(0))` if and only if the signed double coset vanishes identically, i.e.,
`S.vanishes` is `true` or there exist `s in S` and `d in D` with `s * g * d == g` and
`chi_S(s) * chi_D(d) == -1`.
"""
function double_coset_canonicalize(
    S::PermutationBSGS, D::PairSymmetry, g::AbstractVector{<:Integer}
)::Tuple{Vector{Int},Int8}
    n = S.n
    length(g) == n || throw(
        ArgumentError(
            "double_coset_canonicalize: g length $(length(g)) does not match degree $n"
        ),
    )
    g_vec = Vector{Int}(undef, n)
    seen = falses(n)
    @inbounds for i in 1:n
        val = Int(g[i])
        (1 <= val <= n && !seen[val]) || throw(
            ArgumentError(
                "double_coset_canonicalize: g must be a valid permutation of 1:$n"
            ),
        )
        seen[val] = true
        g_vec[i] = val
    end

    S.vanishes && return g_vec, Int8(0)
    n == 0 && return Int[], Int8(1)

    state = PairState(D, n)
    S_inc = bsgs_rebase_increasing(S)
    ctx = DoubleCosetContext(S_inc, state)
    double_coset_search!(ctx, 1, 1, g_vec, Int8(1))

    if ctx.vanished
        return (ctx.has_best ? ctx.best : g_vec), Int8(0)
    end
    return ctx.best, ctx.best_sign
end

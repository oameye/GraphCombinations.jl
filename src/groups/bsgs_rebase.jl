# --- BSGS base change, conjugation, and Las Vegas rebasing ---

# Extracts levels `start_lvl:L` of `G` as a fresh `PermutationBSGS` (exact stabilizer of `base[1:start_lvl-1]`).
function bsgs_drop_prefix(G::PermutationBSGS, start_lvl::Int)::PermutationBSGS
    L = length(G.base)
    start_lvl > L && return bsgs_trivial(G.n, G.has_character, G.vanishes)
    start_lvl <= 1 && return G

    n = G.n
    new_L = L - start_lvl + 1
    new_base = G.base[start_lvl:L]

    # Collect only generators belonging to levels `start_lvl:L`.
    old_to_new = zeros(Int32, length(G.gen_offsets) - 1)
    new_gen_offsets = Int[1]
    new_gen_domain = Int32[]
    new_gen_images = Int32[]
    new_inv_offsets = Int[1]
    new_inv_domain = Int32[]
    new_inv_images = Int32[]
    new_gen_next = Int32[]
    new_level_head = zeros(Int32, new_L)
    new_gen_sign = Int8[]
    has_char = G.has_character

    next_id = 0
    @inbounds for lvl in start_lvl:L
        new_lvl = lvl - start_lvl + 1
        gen_id = Int(G.level_head[lvl])
        while !iszero(gen_id)
            next_id += 1
            old_to_new[gen_id] = Int32(next_id)
            lo = G.gen_offsets[gen_id]
            hi = G.gen_offsets[gen_id + 1] - 1
            for k in lo:hi
                push!(new_gen_domain, G.gen_domain[k])
                push!(new_gen_images, G.gen_images[k])
            end
            push!(new_gen_offsets, length(new_gen_domain) + 1)

            ilo = G.inv_offsets[gen_id]
            ihi = G.inv_offsets[gen_id + 1] - 1
            for k in ilo:ihi
                push!(new_inv_domain, G.inv_domain[k])
                push!(new_inv_images, G.inv_images[k])
            end
            push!(new_inv_offsets, length(new_inv_domain) + 1)

            push!(new_gen_next, new_level_head[new_lvl])
            new_level_head[new_lvl] = Int32(next_id)
            has_char && push!(new_gen_sign, G.gen_sign[gen_id])
            gen_id = Int(G.gen_next[gen_id])
        end
    end

    # Remap Schreier trees and copy orbit slices for levels `start_lvl:L`.
    new_sgen = Vector{Int32}(undef, new_L * n)
    new_sprev = Vector{Int32}(undef, new_L * n)
    new_ssign = has_char ? Vector{Int8}(undef, new_L * n) : Int8[]
    new_orb_offsets = Vector{Int}(undef, new_L + 1)
    orb_start = @inbounds G.orbit_offsets[start_lvl]
    orb_end = @inbounds G.orbit_offsets[L + 1] - 1
    new_orb_pts = G.orbit_pts[orb_start:orb_end]

    new_order = BigInt(1)
    @inbounds for lvl in start_lvl:L
        new_lvl = lvl - start_lvl + 1
        old_off = (lvl - 1) * n
        new_off = (new_lvl - 1) * n
        new_orb_offsets[new_lvl] = G.orbit_offsets[lvl] - orb_start + 1
        new_order *= (G.orbit_offsets[lvl + 1] - G.orbit_offsets[lvl])
        for v in 1:n
            sg = G.schreier_gen[old_off + v]
            if iszero(sg) || sg == BSGS_ROOT_SENTINEL
                new_sgen[new_off + v] = sg
            elseif sg > 0
                new_sgen[new_off + v] = old_to_new[Int(sg)]
            else
                new_sgen[new_off + v] = -old_to_new[Int(-sg)]
            end
            new_sprev[new_off + v] = G.schreier_prev[old_off + v]
            has_char && (new_ssign[new_off + v] = G.schreier_sign[old_off + v])
        end
    end
    @inbounds new_orb_offsets[new_L + 1] = length(new_orb_pts) + 1

    return PermutationBSGS(
        n,
        new_base,
        new_order,
        new_gen_offsets,
        new_gen_domain,
        new_gen_images,
        new_inv_offsets,
        new_inv_domain,
        new_inv_images,
        new_gen_next,
        new_level_head,
        new_sgen,
        new_sprev,
        new_orb_offsets,
        new_orb_pts,
        has_char,
        new_gen_sign,
        new_ssign,
        G.vanishes,
    )
end

# Materializes coset representative `u_v in G^(lvl)` mapping `base[lvl] -> target_pt`, plus sign.
function bsgs_coset_representative(
    G::PermutationBSGS, lvl::Int, target_pt::Int
)::Tuple{Vector{Int32},Int8}
    n = G.n
    perm = Vector{Int32}(undef, n)
    @inbounds for v in 1:n
        perm[v] = Int32(v)
    end
    base_pt = Int(@inbounds G.base[lvl])
    target_pt == base_pt && return perm, Int8(1)
    off = (lvl - 1) * n
    tmp = Vector{Int32}(undef, n)
    apply_coset_left!(
        perm,
        tmp,
        G.gen_offsets,
        G.gen_domain,
        G.gen_images,
        G.inv_offsets,
        G.inv_domain,
        G.inv_images,
        G.schreier_gen,
        G.schreier_prev,
        off,
        base_pt,
        target_pt,
    )
    sgn = G.has_character ? (@inbounds G.schreier_sign[off + target_pt]) : Int8(1)
    return perm, sgn
end

# Conjugates the entire BSGS `G` by `conj_perm` (an element of `G`):
# replaces `base[j] -> conj_perm[base[j]]` and every generator `g -> conj_perm^{-1} * g * conj_perm`.
function bsgs_conjugate(G::PermutationBSGS, conj_perm::Vector{Int32})::PermutationBSGS
    n = G.n
    L = length(G.base)
    new_base = Vector{Int32}(undef, L)
    @inbounds for lvl in 1:L
        new_base[lvl] = conj_perm[Int(G.base[lvl])]
    end

    num_gens = length(G.gen_offsets) - 1
    new_gen_offsets = Int[1]
    new_gen_domain = Int32[]
    new_gen_images = Int32[]
    new_inv_offsets = Int[1]
    new_inv_domain = Int32[]
    new_inv_images = Int32[]
    sizehint!(new_gen_domain, length(G.gen_domain))
    sizehint!(new_gen_images, length(G.gen_images))
    sizehint!(new_inv_domain, length(G.inv_domain))
    sizehint!(new_inv_images, length(G.inv_images))

    dense = Vector{Int32}(undef, n)
    inv_dense = Vector{Int32}(undef, n)
    @inbounds for gen_id in 1:num_gens
        for v in 1:n
            dense[v] = Int32(v)
        end
        lo = G.gen_offsets[gen_id]
        hi = G.gen_offsets[gen_id + 1] - 1
        for k in lo:hi
            old_x = Int(G.gen_domain[k])
            old_y = Int(G.gen_images[k])
            dense[Int(conj_perm[old_x])] = conj_perm[old_y]
        end
        sparse_perm_append_dense!(
            new_gen_offsets,
            new_gen_domain,
            new_gen_images,
            new_inv_offsets,
            new_inv_domain,
            new_inv_images,
            dense,
            inv_dense,
            n,
        )
    end

    new_sgen = zeros(Int32, L * n)
    new_sprev = zeros(Int32, L * n)
    has_char = G.has_character
    new_ssign = has_char ? zeros(Int8, L * n) : Int8[]
    new_orb_pts = Vector{Int32}(undef, length(G.orbit_pts))
    @inbounds for idx in eachindex(G.orbit_pts)
        new_orb_pts[idx] = conj_perm[Int(G.orbit_pts[idx])]
    end
    @inbounds for lvl in 1:L
        off = (lvl - 1) * n
        for v in 1:n
            sg = G.schreier_gen[off + v]
            iszero(sg) && continue
            cv = Int(conj_perm[v])
            new_sgen[off + cv] = sg
            new_sprev[off + cv] = conj_perm[Int(G.schreier_prev[off + v])]
            has_char && (new_ssign[off + cv] = G.schreier_sign[off + v])
        end
    end

    return PermutationBSGS(
        n,
        new_base,
        G.order,
        new_gen_offsets,
        new_gen_domain,
        new_gen_images,
        new_inv_offsets,
        new_inv_domain,
        new_inv_images,
        copy(G.gen_next),
        copy(G.level_head),
        new_sgen,
        new_sprev,
        copy(G.orbit_offsets),
        new_orb_pts,
        has_char,
        copy(G.gen_sign),
        new_ssign,
        G.vanishes,
    )
end

# Converts a frozen `PermutationBSGS` back into a mutable `BSGSBuilder` for base-change edits.
function bsgs_to_builder(G::PermutationBSGS)::BSGSBuilder
    n = G.n
    L = length(G.base)
    num_gens = length(G.gen_offsets) - 1
    gen_supp_mask = zeros(UInt64, num_gens)
    @inbounds for g in 1:num_gens
        m = UInt64(0)
        for idx in G.gen_offsets[g]:(G.gen_offsets[g + 1] - 1)
            m |= UInt64(1) << (Int(G.gen_domain[idx]) & 63)
        end
        gen_supp_mask[g] = m
    end
    orbit_lists = Vector{Vector{Int32}}(undef, L)
    sdepth = zeros(Int32, L * n)
    smask = zeros(UInt64, L * n)
    @inbounds for lvl in 1:L
        lo = G.orbit_offsets[lvl]
        hi = G.orbit_offsets[lvl + 1] - 1
        orb = G.orbit_pts[lo:hi]
        orbit_lists[lvl] = orb
        off = (lvl - 1) * n
        base_pt = Int(G.base[lvl])
        for pt32 in orb
            pt = Int(pt32)
            d = 0
            m = UInt64(0)
            cur = pt
            while cur != base_pt
                d += 1
                m |= gen_supp_mask[abs(Int(G.schreier_gen[off + cur]))]
                cur = Int(G.schreier_prev[off + cur])
            end
            sdepth[off + pt] = Int32(d)
            smask[off + pt] = m
        end
    end
    is_base = fill(false, n)
    @inbounds for b in G.base
        is_base[Int(b)] = true
    end
    nonbase = Int32[]
    sizehint!(nonbase, max(0, n - L))
    @inbounds for v in 1:n
        is_base[v] || push!(nonbase, Int32(v))
    end
    sift_p = Vector{Int32}(undef, n)
    sift_i = Vector{Int32}(undef, n)
    @inbounds for v in 1:n
        v32 = Int32(v)
        sift_p[v] = v32
        sift_i[v] = v32
    end
    return BSGSBuilder(
        n,
        copy(G.base),
        copy(G.gen_offsets),
        copy(G.gen_domain),
        copy(G.gen_images),
        copy(G.inv_offsets),
        copy(G.inv_domain),
        copy(G.inv_images),
        copy(G.gen_next),
        gen_supp_mask,
        copy(G.level_head),
        copy(G.schreier_gen),
        copy(G.schreier_prev),
        sdepth,
        smask,
        orbit_lists,
        is_base,
        nonbase,
        G.has_character,
        copy(G.gen_sign),
        copy(G.schreier_sign),
        G.vanishes,
        Vector{Int32}(undef, n),
        sift_p,
        sift_i,
        Vector{Int32}(undef, n),
        zeros(Int32, n),
        Int32(0),
        Vector{Int32}(undef, 256),
        Vector{Int32}(undef, max(n, 32)),
        Vector{Int32}(undef, n),
        UInt64(0x9e3779b97f4a7c15) ⊻ (UInt64(n) << 17),
    )
end

# Rebases `G` so that `v` becomes `base[1]` (assuming `v` is moved by `G`).
# Uses conjugation when `v` is in an existing basic orbit, followed by Sims adjacent swaps.
function bsgs_rebase_single_first(G::PermutationBSGS, v::Int)::PermutationBSGS
    n = G.n
    L = length(G.base)
    L == 0 && return G
    Int(@inbounds G.base[1]) == v && return G

    # Fast path 1: `v` is in the level-1 orbit -> one O(L*n) conjugation puts `v` at `base[1]`!
    if !iszero(@inbounds G.schreier_gen[v])
        conj_perm, _ = bsgs_coset_representative(G, 1, v)
        return bsgs_conjugate(G, conj_perm)
    end

    # Check if `v` is already in `base[2:L]`, or in some deeper basic orbit `Δ_j`.
    hit_lvl = 0
    @inbounds for lvl in 2:L
        if Int(G.base[lvl]) == v
            hit_lvl = lvl
            break
        end
    end
    work_G = G
    if iszero(hit_lvl)
        @inbounds for lvl in 2:L
            if !iszero(G.schreier_gen[(lvl - 1) * n + v])
                conj_perm, _ = bsgs_coset_representative(G, lvl, v)
                work_G = bsgs_conjugate(G, conj_perm)
                hit_lvl = lvl
                break
            end
        end
    end

    builder = bsgs_to_builder(work_G)
    if iszero(hit_lvl)
        # `v` is moved by `G` (checked by caller) but not in any basic orbit; append as
        # redundant base point at `L + 1` and bubble it left to position 1.
        hit_lvl = bsgs_builder_add_level!(builder, v)
    end
    for pos in (hit_lvl - 1):-1:1
        bsgs_builder_swap_adjacent!(builder, pos)
    end
    return bsgs_builder_prune_and_freeze(builder)
end

# Draws an exact uniform random element of `G` and its `Z_2` sign into `perm` using SplitMix64.
function bsgs_sample_int32!(
    perm::Vector{Int32}, tmp::Vector{Int32}, G::PermutationBSGS, rng_state::UInt64
)::Tuple{UInt64,Int8}
    n = G.n
    L = length(G.base)
    @inbounds for v in 1:n
        perm[v] = Int32(v)
    end
    sgn = Int8(1)
    has_char = G.has_character
    goff = G.gen_offsets
    gdom = G.gen_domain
    gimg = G.gen_images
    ioff = G.inv_offsets
    idom = G.inv_domain
    iimg = G.inv_images
    sgen = G.schreier_gen
    sprev = G.schreier_prev
    ssign = G.schreier_sign

    state = rng_state
    @inbounds for lvl in 1:L
        lo = G.orbit_offsets[lvl]
        hi = G.orbit_offsets[lvl + 1] - 1
        ol = hi - lo + 1
        state, r = bsgs_next_u64(state)
        pt = Int(G.orbit_pts[lo + Int(mod(r, UInt64(ol)))])
        base_pt = Int(G.base[lvl])
        pt == base_pt && continue
        off = (lvl - 1) * n
        has_char && (sgn = Int8(sgn * ssign[off + pt]))
        apply_coset_left!(
            perm, tmp, goff, gdom, gimg, ioff, idom, iimg, sgen, sprev, off, base_pt, pt
        )
    end
    return state, sgn
end

# Known-order Las Vegas base change placing `prefix` at the front of the base (for long prefixes
# or canonical increasing base `1:n`), drawing exact uniform random elements directly from `G`.
function bsgs_rebase_las_vegas(
    G::PermutationBSGS, prefix::AbstractVector{<:Integer}
)::PermutationBSGS
    n = G.n
    L = length(G.base)
    L == 0 && return G

    builder = BSGSBuilder(n, G.has_character)
    builder.vanishes = G.vanishes
    moved = falses(n)
    @inbounds for x in G.gen_domain
        moved[Int(x)] = true
    end
    in_prefix = falses(n)
    for p in prefix
        pi = Int(p)
        if 1 <= pi <= n && moved[pi] && !in_prefix[pi]
            in_prefix[pi] = true
            bsgs_builder_add_level!(builder, pi)
        end
    end

    # Sift all strong generators of `G` first.
    num_gens = length(G.gen_offsets) - 1
    perm = Vector{Int32}(undef, n)
    tmp = Vector{Int32}(undef, n)
    @inbounds for gen_id in 1:num_gens
        for v in 1:n
            perm[v] = Int32(v)
        end
        lo = G.gen_offsets[gen_id]
        hi = G.gen_offsets[gen_id + 1] - 1
        for k in lo:hi
            perm[Int(G.gen_domain[k])] = G.gen_images[k]
        end
        sgn = G.has_character ? G.gen_sign[gen_id] : Int8(1)
        bsgs_builder_sift_permutation_and_add!(builder, perm, sgn, 1)
    end

    target_order = G.order
    cur_order = bsgs_builder_order(builder)
    rng_state = UInt64(0x6a09e667f3bcc909) ⊻ (UInt64(n) << 13) ⊻ UInt64(L)
    stale_rounds = 0
    while cur_order < target_order && stale_rounds < 8
        progress = bsgs_builder_random_schreier_batch!(builder, 64)
        cur_order = bsgs_builder_order(builder)
        cur_order >= target_order && break
        for _ in 1:48
            rng_state, sgn = bsgs_sample_int32!(perm, tmp, G, rng_state)
            added = bsgs_builder_sift_permutation_and_add!(builder, perm, sgn, 1)
            if !iszero(added)
                progress = true
                cur_order = bsgs_builder_order(builder)
                cur_order >= target_order && break
            end
        end
        stale_rounds = progress ? 0 : stale_rounds + 1
    end
    if cur_order < target_order
        bsgs_builder_deterministic_closure!(builder)
    end
    return bsgs_builder_prune_and_freeze(builder)
end

# Checks whether `G` has strictly increasing base points where every point before `base[lvl]`
# is fixed by every generator at levels `lvl:L`.
function is_canonical_increasing_base(G::PermutationBSGS)::Bool
    L = length(G.base)
    L == 0 && return true
    @inbounds for lvl in 2:L
        G.base[lvl] > G.base[lvl - 1] || return false
    end
    # Check that every generator at level `lvl` fixes all points `< base[lvl]`.
    @inbounds for lvl in 1:L
        b32 = G.base[lvl]
        gen_id = Int(G.level_head[lvl])
        while !iszero(gen_id)
            lo = G.gen_offsets[gen_id]
            hi = G.gen_offsets[gen_id + 1] - 1
            if lo <= hi && G.gen_domain[lo] < b32
                return false
            end
            gen_id = Int(G.gen_next[gen_id])
        end
    end
    return true
end

# Returns an equivalent `PermutationBSGS` whose base is strictly increasing and minimal at each
# level (so level `lvl` is `G_{1, ..., base[lvl]-1}`). Used by `double_coset_canonicalize`.
function bsgs_rebase_increasing(G::PermutationBSGS)::PermutationBSGS
    is_canonical_increasing_base(G) && return G
    return bsgs_rebase_las_vegas(G, 1:(G.n))
end

# --- BSGS base change, conjugation, and Las Vegas rebasing ---

# --- Base change, stabilizers, and setwise pair stabilizer ---

function bsgs_trivial(n::Int, has_character::Bool, vanishes::Bool)::PermutationBSGS
    return PermutationBSGS(
        n,
        Int32[],
        BigInt(1),
        Int[1],
        Int32[],
        Int32[],
        Int[1],
        Int32[],
        Int32[],
        Int32[],
        Int32[],
        Int32[],
        Int32[],
        Int[1],
        Int32[],
        has_character,
        Int8[],
        Int8[],
        vanishes,
    )
end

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
    cur = target_pt
    @inbounds while cur != base_pt
        sparse_perm_apply_left_step!(
            perm,
            tmp,
            G.gen_offsets,
            G.gen_domain,
            G.gen_images,
            G.inv_offsets,
            G.inv_domain,
            G.inv_images,
            Int(G.schreier_gen[off + cur]),
        )
        cur = Int(G.schreier_prev[off + cur])
    end
    sgn = G.has_character ? (@inbounds G.schreier_sign[off + target_pt]) : Int8(1)
    return perm, sgn
end

# Conjugates the entire BSGS `G` by `conj_perm` (an element of `G`):
# replaces `base[j] -> conj_perm[base[j]]` and every generator `g -> conj_perm^{-1} * g * conj_perm`.
function bsgs_conjugate(G::PermutationBSGS, conj_perm::Vector{Int32})::PermutationBSGS
    n = G.n
    L = length(G.base)
    inv_c = Vector{Int32}(undef, n)
    @inbounds for v in 1:n
        inv_c[Int(conj_perm[v])] = Int32(v)
    end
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

# Sims adjacent base-point transposition: swaps `builder.base[i]` and `builder.base[i + 1]`
# using the exact known-order orbit size target `|Δ'_i| * |Δ'_{i+1}| = |Δ_i| * |Δ_{i+1}|`.
function bsgs_builder_swap_adjacent!(builder::BSGSBuilder, i::Int)::Nothing
    n = builder.n
    L = bsgs_builder_num_levels(builder)
    b1 = Int(@inbounds builder.base[i])
    b2 = Int(@inbounds builder.base[i + 1])

    old_orb1 = copy(builder.orbit_lists[i])
    old_size1 = length(old_orb1)
    old_size2 = length(builder.orbit_lists[i + 1])

    # Save old Schreier data at levels `i` and `i + 1` before overwriting.
    off1 = (i - 1) * n
    off2 = i * n
    old_sgen1 = builder.schreier_gen[(off1 + 1):(off1 + n)]
    old_sprev1 = builder.schreier_prev[(off1 + 1):(off1 + n)]
    old_sgen2 = builder.schreier_gen[(off2 + 1):(off2 + n)]
    old_sprev2 = builder.schreier_prev[(off2 + 1):(off2 + n)]
    has_char = builder.has_character
    old_ssign1 = has_char ? builder.schreier_sign[(off1 + 1):(off1 + n)] : Int8[]
    old_ssign2 = has_char ? builder.schreier_sign[(off2 + 1):(off2 + n)] : Int8[]

    # Move all generators currently at level `i + 1` up into level `i` (so `level_head[i]` + `i+2:L`
    # still generate `G^(i)`), then clear `level_head[i + 1]` to construct `G^(i)_{b2}`.
    @inbounds begin
        g_tail = Int(builder.level_head[i + 1])
        if !iszero(g_tail)
            if iszero(builder.level_head[i])
                builder.level_head[i] = Int32(g_tail)
            else
                cur_g = Int(builder.level_head[i])
                while !iszero(builder.gen_next[cur_g])
                    cur_g = Int(builder.gen_next[cur_g])
                end
                builder.gen_next[cur_g] = Int32(g_tail)
            end
            builder.level_head[i + 1] = Int32(0)
        end
    end

    # Swap base points and compute the exact new level-`i` orbit Δ'_i = orbit(G^(i), b2).
    @inbounds builder.base[i] = Int32(b2)
    @inbounds builder.base[i + 1] = Int32(b1)
    max_d1 = bsgs_builder_rebuild_schreier_level!(builder, i)
    bsgs_builder_enforce_shallow_tree!(builder, i, max_d1)
    new_size1 = length(builder.orbit_lists[i])

    # Orbit-Stabilizer exact target for the new level `i + 1` orbit Δ'_{i+1} = orbit(G^(i)_{b2}, b1).
    target_size2 = div(old_size1 * old_size2, new_size1)

    # Start level `i + 1` with generators from levels `(i + 2):L` (which fix both b1 and b2).
    max_d2 = bsgs_builder_rebuild_schreier_level!(builder, i + 1)
    cur_size2 = length(builder.orbit_lists[i + 1])

    if cur_size2 < target_size2
        goff = builder.gen_offsets
        gdom = builder.gen_domain
        gimg = builder.gen_images
        ioff = builder.inv_offsets
        idom = builder.inv_domain
        iimg = builder.inv_images
        sgen = builder.schreier_gen
        tmp = builder.tmp_i32
        cand_perm = Vector{Int32}(undef, n)

        @inbounds for x32 in old_orb1
            cur_size2 >= target_size2 && break
            x = Int(x32)
            # Skip if `x` is already in the current orbit of `b1` under `K`.
            !iszero(sgen[off2 + x]) && continue

            # Evaluate `y = b2^(u_x^{-1})` lazily by walking up old level `i` from `x` to `b1`.
            y = b2
            cur = x
            while cur != b1
                step = -Int(old_sgen1[cur])
                y = sparse_perm_eval_signed(goff, gdom, gimg, ioff, idom, iimg, n, step, y)
                cur = Int(old_sprev1[cur])
            end

            # If `y` is not in the old level `i + 1` orbit of `b2`, no `h in G^(i)_{b2}` maps `b1 -> x`.
            iszero(old_sgen2[y]) && continue

            # Construct `h = w_y * u_x`: fixes `b2` and maps `b1 -> x`.
            for v in 1:n
                cand_perm[v] = Int32(v)
            end
            # Apply `u_x` on the left (walk up old level `i` from `x` to `b1`).
            cur = x
            while cur != b1
                sparse_perm_apply_left_step!(
                    cand_perm, tmp, goff, gdom, gimg, ioff, idom, iimg, Int(old_sgen1[cur])
                )
                cur = Int(old_sprev1[cur])
            end
            # Apply `w_y` on the left (walk up old level `i + 1` from `y` to `b2`).
            cur = y
            while cur != b2
                sparse_perm_apply_left_step!(
                    cand_perm, tmp, goff, gdom, gimg, ioff, idom, iimg, Int(old_sgen2[cur])
                )
                cur = Int(old_sprev2[cur])
            end

            h_sgn = has_char ? Int8(old_ssign2[y] * old_ssign1[x]) : Int8(1)
            bsgs_builder_insert_generator_at_level!(builder, i + 1, cand_perm, h_sgn)
            max_d2 = bsgs_builder_rebuild_schreier_level!(builder, i + 1)
            cur_size2 = length(builder.orbit_lists[i + 1])
        end
    end
    bsgs_builder_enforce_shallow_tree!(builder, i + 1, max_d2)
    bsgs_builder_prune_level_generators!(builder, i)
    bsgs_builder_prune_level_generators!(builder, i + 1)
    return nothing
end

# Removes redundant base levels of orbit size 1 from a `BSGSBuilder` and freezes it.
function bsgs_builder_prune_and_freeze(builder::BSGSBuilder)::PermutationBSGS
    n = builder.n
    L = bsgs_builder_num_levels(builder)
    keep_levels = Int[]
    for lvl in 1:L
        if length(builder.orbit_lists[lvl]) > 1
            push!(keep_levels, lvl)
        end
    end
    isempty(keep_levels) && return bsgs_trivial(n, builder.has_character, builder.vanishes)
    if length(keep_levels) == L
        return bsgs_builder_freeze(builder)
    end

    # Note: any generator at a dropped level must be trivial (fixes its own base point and all
    # later base points, wait: a level with orbit size 1 has NO generators in `level_head[lvl]`
    # unless a redundant generator moved something deeper; re-bucket any remaining generators).
    # Actually, since every generator at level `lvl` moves `base[lvl]` or is trivial, if
    # `orbit_lists[lvl]` has size 1, `level_head[lvl]` is either empty or only contains
    # generators that fix `base[lvl]` (moved up during an adjacent swap!).
    # So move any generators from dropped level `lvl` down to the next kept level if they fix
    # `base[lvl]`, or rebuild cleanly.
    new_L = length(keep_levels)
    new_base = Int32[builder.base[lvl] for lvl in keep_levels]
    new_level_head = zeros(Int32, new_L)
    new_sgen = Vector{Int32}(undef, new_L * n)
    new_sprev = Vector{Int32}(undef, new_L * n)
    has_char = builder.has_character
    new_ssign = has_char ? Vector{Int8}(undef, new_L * n) : Int8[]
    new_orb_offsets = Vector{Int}(undef, new_L + 1)
    new_orb_pts = Int32[]

    # Map each kept level's Schreier tree and orbit list directly, and attach generators from
    # any dropped level immediately above kept level `k` to `k`? Wait: if a dropped level `d`
    # had `orbit_size == 1` and lay ABOVE kept level `k`, any generator in `level_head[d]` fixed
    # `base[1..d-1]` AND fixed `base[d]` (since orbit size is 1!), so it fixes `base[1..d]`
    # and therefore belongs to `G^(d+1)`! So attaching it to the next kept level `k` is exact!
    # If a dropped level lies AFTER the last kept level, any generator in it fixes all base points,
    # hence is the identity and can be discarded!
    gen_next = copy(builder.gen_next)
    next_kept = zeros(Int, L)
    cur_k = 0
    keep_idx = new_L
    @inbounds for lvl in L:-1:1
        if keep_idx >= 1 && keep_levels[keep_idx] == lvl
            cur_k = keep_idx
            keep_idx -= 1
        end
        next_kept[lvl] = cur_k
    end
    @inbounds for lvl in 1:L
        target_k = next_kept[lvl]
        iszero(target_k) && continue
        g_head = Int(builder.level_head[lvl])
        iszero(g_head) && continue
        if iszero(new_level_head[target_k])
            new_level_head[target_k] = Int32(g_head)
        else
            tail = g_head
            while !iszero(gen_next[tail])
                tail = Int(gen_next[tail])
            end
            gen_next[tail] = new_level_head[target_k]
            new_level_head[target_k] = Int32(g_head)
        end
    end

    new_order = BigInt(1)
    @inbounds for (new_lvl, old_lvl) in enumerate(keep_levels)
        old_off = (old_lvl - 1) * n
        new_off = (new_lvl - 1) * n
        for v in 1:n
            new_sgen[new_off + v] = builder.schreier_gen[old_off + v]
            new_sprev[new_off + v] = builder.schreier_prev[old_off + v]
            has_char && (new_ssign[new_off + v] = builder.schreier_sign[old_off + v])
        end
        new_orb_offsets[new_lvl] = length(new_orb_pts) + 1
        orb = builder.orbit_lists[old_lvl]
        append!(new_orb_pts, orb)
        new_order *= length(orb)
    end
    @inbounds new_orb_offsets[new_L + 1] = length(new_orb_pts) + 1

    return PermutationBSGS(
        n,
        new_base,
        new_order,
        builder.gen_offsets,
        builder.gen_domain,
        builder.gen_images,
        builder.inv_offsets,
        builder.inv_domain,
        builder.inv_images,
        gen_next,
        new_level_head,
        new_sgen,
        new_sprev,
        new_orb_offsets,
        new_orb_pts,
        has_char,
        builder.gen_sign,
        new_ssign,
        builder.vanishes,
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
        cur = pt
        while cur != base_pt
            sparse_perm_apply_left_step!(
                perm, tmp, goff, gdom, gimg, ioff, idom, iimg, Int(sgen[off + cur])
            )
            cur = Int(sprev[off + cur])
        end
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
    in_prefix = falses(n)
    for p in prefix
        pi = Int(p)
        if 1 <= pi <= n && !in_prefix[pi]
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

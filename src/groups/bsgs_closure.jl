# --- BSGS deterministic closure, random warm-start, and constructors ---

function bsgs_builder_load_schreier_word!(
    builder::BSGSBuilder, lvl::Int, pt::Int, step::Int
)::Tuple{Int,Int8}
    n = builder.n
    off = (lvl - 1) * n
    base_pt = Int(@inbounds builder.base[lvl])
    sgen = builder.schreier_gen
    sprev = builder.schreier_prev
    rev_buf = builder.rev_buf

    img = sparse_perm_eval_signed(
        builder.gen_offsets,
        builder.gen_domain,
        builder.gen_images,
        builder.inv_offsets,
        builder.inv_domain,
        builder.inv_images,
        n,
        step,
        pt,
    )
    # Skip trivial Schreier tree edges immediately.
    @inbounds if Int(sprev[off + img]) == pt && Int(sgen[off + img]) == step
        return 0, Int8(1)
    end
    @inbounds if Int(sprev[off + pt]) == img && Int(sgen[off + pt]) == -step
        return 0, Int8(1)
    end

    rlen = 0
    cur = pt
    @inbounds while cur != base_pt
        rlen += 1
        if rlen > length(rev_buf)
            resize!(rev_buf, 2 * length(rev_buf))
        end
        rev_buf[rlen] = sgen[off + cur]
        cur = Int(sprev[off + cur])
    end

    word_ids = builder.word_ids
    wlen = rlen + 1
    if wlen > length(word_ids)
        resize!(word_ids, max(wlen, 2 * length(word_ids)))
    end
    @inbounds for idx in 1:rlen
        word_ids[idx] = rev_buf[rlen - idx + 1]
    end
    @inbounds word_ids[wlen] = Int32(step)
    wlen = bsgs_builder_append_inverse_coset!(builder, off, img, base_pt, wlen)

    sgn = if builder.has_character
        @inbounds Int8(
            builder.schreier_sign[off + pt] *
            builder.gen_sign[abs(step)] *
            builder.schreier_sign[off + img],
        )
    else
        Int8(1)
    end
    return wlen, sgn
end

# Builds an `H`-orbit-first Schreier tree at level `lvl` (where `H = G^(lvl+1)` is already
# certified), sorting `S_lvl` generators by increasing support size so entry coset reps are
# as sparse as possible. Returns `(orbit_reps, orbit_sizes, max_depth)` where `orbit_reps[1] == base[lvl]`
# and each `orbit_reps[i]` (`i >= 2`) is the earliest base point in `O_i` (if any) or its entry point.
function bsgs_builder_build_h_orbit_tree!(
    builder::BSGSBuilder, lvl::Int
)::Tuple{Vector{Int32},Vector{Int},Int}
    n = builder.n
    L = bsgs_builder_num_levels(builder)
    off = (lvl - 1) * n
    base_pt = Int(@inbounds builder.base[lvl])
    sgen = builder.schreier_gen
    sprev = builder.schreier_prev
    sdepth = builder.schreier_depth
    smask = builder.schreier_mask
    ssign = builder.schreier_sign
    has_char = builder.has_character
    gsign = builder.gen_sign
    gmask = builder.gen_supp_mask
    goff = builder.gen_offsets
    gdom = builder.gen_domain
    gimg = builder.gen_images
    ioff = builder.inv_offsets
    idom = builder.inv_domain
    iimg = builder.inv_images
    lhead = builder.level_head
    gnext = builder.gen_next

    # Collect level-`lvl` generators sorted by ascending support size.
    s_lvl = Int32[]
    @inbounds begin
        g = Int(lhead[lvl])
        while !iszero(g)
            push!(s_lvl, Int32(g))
            g = Int(gnext[g])
        end
    end
    if length(s_lvl) > 1
        @inbounds for i in 2:length(s_lvl)
            gi = s_lvl[i]
            si = goff[Int(gi) + 1] - goff[Int(gi)]
            j = i - 1
            while j >= 1
                gj = s_lvl[j]
                if goff[Int(gj) + 1] - goff[Int(gj)] <= si
                    break
                end
                s_lvl[j + 1] = gj
                j -= 1
            end
            s_lvl[j + 1] = gi
        end
    end

    # Map each point to its base index (if in `base[(lvl+1):L]`), 0 otherwise.
    base_pos = builder.tmp_i32
    @inbounds for v in 1:n
        base_pos[v] = Int32(0)
    end
    @inbounds for p in (lvl + 1):L
        base_pos[Int(builder.base[p])] = Int32(p)
    end

    bsgs_builder_reset_schreier_level!(builder, lvl)
    orb = builder.orbit_lists[lvl]

    orbit_reps = Int32[Int32(base_pt)]
    orbit_sizes = Int[1]
    q_all = 1
    max_depth = 0

    @inbounds while q_all <= length(orb)
        u = Int(orb[q_all])
        q_all += 1
        depth_u = Int(sdepth[off + u])
        mask_u = smask[off + u]
        sgn_u = has_char ? ssign[off + u] : Int8(1)
        for g32 in s_lvl
            gen_id = Int(g32)
            gs = has_char ? gsign[gen_id] : Int8(1)
            gm = gmask[gen_id]
            for dir in 0:1
                v = if iszero(dir)
                    sparse_perm_eval(goff, gdom, gimg, n, gen_id, u)
                else
                    sparse_perm_eval(ioff, idom, iimg, n, gen_id, u)
                end
                added_v, max_depth = bsgs_builder_schreier_relax!(
                    sgen,
                    sprev,
                    sdepth,
                    smask,
                    ssign,
                    orb,
                    has_char,
                    off,
                    u,
                    v,
                    iszero(dir) ? Int32(gen_id) : Int32(-gen_id),
                    depth_u,
                    mask_u,
                    sgn_u,
                    gs,
                    gm,
                    max_depth,
                )
                added_v || continue

                # Flood-fill the entire `H`-orbit of `v` using only generators from `(lvl+1):L`.
                h_start = length(orb)
                q_h = h_start
                best_rep = v
                best_bp = Int(base_pos[v])
                while q_h <= length(orb)
                    hu = Int(orb[q_h])
                    q_h += 1
                    d_hu = Int(sdepth[off + hu])
                    m_hu = smask[off + hu]
                    s_hu = has_char ? ssign[off + hu] : Int8(1)
                    for k in (lvl + 1):L
                        hg = Int(lhead[k])
                        while !iszero(hg)
                            hgs = has_char ? gsign[hg] : Int8(1)
                            hgm = gmask[hg]
                            for hdir in 0:1
                                hv = if iszero(hdir)
                                    sparse_perm_eval(goff, gdom, gimg, n, hg, hu)
                                else
                                    sparse_perm_eval(ioff, idom, iimg, n, hg, hu)
                                end
                                added_hv, max_depth = bsgs_builder_schreier_relax!(
                                    sgen,
                                    sprev,
                                    sdepth,
                                    smask,
                                    ssign,
                                    orb,
                                    has_char,
                                    off,
                                    hu,
                                    hv,
                                    iszero(hdir) ? Int32(hg) : Int32(-hg),
                                    d_hu,
                                    m_hu,
                                    s_hu,
                                    hgs,
                                    hgm,
                                    max_depth,
                                )
                                if added_hv
                                    bp = Int(base_pos[hv])
                                    if !iszero(bp) && (iszero(best_bp) || bp < best_bp)
                                        best_bp = bp
                                        best_rep = hv
                                    end
                                end
                            end
                            hg = Int(gnext[hg])
                        end
                    end
                end
                push!(orbit_reps, Int32(best_rep))
                push!(orbit_sizes, length(orb) - h_start + 1)
            end
        end
    end
    return orbit_reps, orbit_sizes, max_depth
end

# Prunes redundant generators from `level_head[lvl]` on a certified level `lvl`:
# keeps any generator that appears as an edge in a Schreier tree at any level `1:lvl`
# (upper levels `1:(lvl-1)` may reference generators in `level_head[lvl]` in their trees).
function bsgs_builder_prune_level_generators!(builder::BSGSBuilder, lvl::Int)::Nothing
    head = Int(@inbounds builder.level_head[lvl])
    iszero(head) && return nothing
    n = builder.n
    sgen = builder.schreier_gen
    num_gens = length(builder.gen_offsets) - 1
    used = falses(num_gens)
    @inbounds for u in 1:lvl
        off = (u - 1) * n
        orb = builder.orbit_lists[u]
        for pt32 in orb
            sg = Int(sgen[off + Int(pt32)])
            if !iszero(sg) && sg != Int(BSGS_ROOT_SENTINEL)
                gid = sg > 0 ? sg : -sg
                used[gid] = true
            end
        end
    end
    new_head = Int32(0)
    g = head
    @inbounds while !iszero(g)
        nxt = Int(builder.gen_next[g])
        if used[g]
            builder.gen_next[g] = new_head
            new_head = Int32(g)
        end
        g = nxt
    end
    @inbounds builder.level_head[lvl] = new_head
    return nothing
end

@inline function bsgs_builder_check_schreier_word!(
    builder::BSGSBuilder, lvl::Int, pt::Int, gen_id::Int
)::Int
    wlen, w_sgn = bsgs_builder_load_schreier_word!(builder, lvl, pt, gen_id)
    if wlen > 0
        return bsgs_builder_sift_word_and_add!(builder, wlen, w_sgn, lvl + 1)
    elseif builder.has_character && w_sgn == Int8(-1)
        builder.vanishes = true
    end
    return 0
end

function bsgs_builder_check_level_generators!(builder::BSGSBuilder, lvl::Int)::Int
    orb = builder.orbit_lists[lvl]
    @inbounds for v_idx in 1:length(orb)
        pt = Int(orb[v_idx])
        gen_id = Int(builder.level_head[lvl])
        while !iszero(gen_id)
            added = bsgs_builder_check_schreier_word!(builder, lvl, pt, gen_id)
            !iszero(added) && return added
            gen_id = Int(builder.gen_next[gen_id])
        end
    end
    return 0
end

function bsgs_builder_check_deeper_generators!(
    builder::BSGSBuilder, lvl::Int, pt::Int, start_k::Int, end_k::Int, smask::UInt64
)::Int
    @inbounds for k in start_k:end_k
        gen_id = Int(builder.level_head[k])
        while !iszero(gen_id)
            if !iszero(smask & builder.gen_supp_mask[gen_id])
                added = bsgs_builder_check_schreier_word!(builder, lvl, pt, gen_id)
                !iszero(added) && return added
            end
            gen_id = Int(builder.gen_next[gen_id])
        end
    end
    return 0
end

# Deterministic Sims Verify + Schreier closure (also verifies `Z_2` character consistency).
# Verifies levels bottom-up (`L:-1:1`). At each level `lvl` where `H = G^(lvl+1)` is already
# certified, builds an `H`-orbit-first Schreier tree and checks:
#   (I)  Schreier generators `u_pt * g * u_{pt^g}^{-1}` for `g` in `S_lvl` (level `lvl` only),
#   (II) Stabilizer conjugates `t_i * y * t_i^{-1}` for `y` in `H_{γ_i}` (one rep per `H`-orbit).
function bsgs_builder_deterministic_closure!(builder::BSGSBuilder)::Nothing
    n = builder.n
    lvl = bsgs_builder_num_levels(builder)
    @inbounds while lvl >= 1
        L = bsgs_builder_num_levels(builder)
        orb = builder.orbit_lists[lvl]
        if length(orb) <= 1
            lvl -= 1
            continue
        end
        off = (lvl - 1) * n

        if lvl == L
            added = bsgs_builder_check_level_generators!(builder, lvl)
            lvl = !iszero(added) ? max(added, bsgs_builder_num_levels(builder)) : (lvl - 1)
            continue
        end

        # Build `H`-orbit-first Schreier tree for level `lvl`.
        orbit_reps, orbit_sizes, max_depth = bsgs_builder_build_h_orbit_tree!(builder, lvl)
        orb = builder.orbit_lists[lvl]

        # Check (I): Schreier generators for `g` in `S_lvl` (level `lvl` only).
        added = bsgs_builder_check_level_generators!(builder, lvl)

        # Check (II): For each non-trivial `H`-orbit `O_i` (`i >= 2`), verify either:
        #   - via base swap (`u_{γ_i} * H_{γ_i} * u_{γ_i}^{-1} ⊆ H`) when `γ_i` is already
        #     at or near `lvl + 1`, OR
        #   - directly over `pt in O_i` when `|O_i|` is small or `γ_i` is far down the base.
        if iszero(added)
            h_orb_off = 2
            for oi in 2:length(orbit_reps)
                gamma = Int(orbit_reps[oi])
                osz = orbit_sizes[oi]
                o_start = h_orb_off
                o_end = h_orb_off + osz - 1
                h_orb_off = o_end + 1

                use_swap = false
                p = 0
                if osz > 1
                    L_cur = bsgs_builder_num_levels(builder)
                    for j in (lvl + 1):L_cur
                        if Int(builder.base[j]) == gamma
                            p = j
                            break
                        end
                    end
                    if !iszero(p) && (p - (lvl + 1)) <= min(osz - 1, 8)
                        use_swap = true
                    end
                end

                if use_swap
                    for j in (p - 1):-1:(lvl + 1)
                        bsgs_builder_swap_adjacent!(builder, j)
                    end
                    added = bsgs_builder_check_deeper_generators!(
                        builder,
                        lvl,
                        gamma,
                        lvl + 2,
                        bsgs_builder_num_levels(builder),
                        builder.schreier_mask[off + gamma],
                    )
                else
                    L_cur = bsgs_builder_num_levels(builder)
                    for idx in o_start:o_end
                        pt = Int(orb[idx])
                        added = bsgs_builder_check_deeper_generators!(
                            builder,
                            lvl,
                            pt,
                            lvl + 1,
                            L_cur,
                            builder.schreier_mask[off + pt],
                        )
                        !iszero(added) && break
                    end
                end
                !iszero(added) && break
            end
        end

        if !iszero(added)
            lvl = max(added, bsgs_builder_num_levels(builder))
        else
            if max_depth > shallow_depth_limit(length(orb))
                bsgs_builder_enforce_shallow_tree!(builder, lvl, max_depth)
            end
            bsgs_builder_prune_level_generators!(builder, lvl)
            lvl -= 1
        end
    end
    return nothing
end

function product_replacement_init_bag(
    builder::BSGSBuilder,
    init_perms::Vector{Vector{Int32}},
    init_signs::Vector{Int8},
    bag_size::Int,
)::Tuple{Vector{Vector{Int32}},Vector{Int8}}
    num_init = length(init_perms)
    bag = Vector{Vector{Int32}}(undef, bag_size)
    bag_sgn = Vector{Int8}(undef, bag_size)
    for idx in 1:bag_size
        src = mod1(idx, num_init)
        bag[idx] = copy(init_perms[src])
        bag_sgn[idx] = builder.has_character ? init_signs[src] : Int8(1)
    end
    return bag, bag_sgn
end

@inline function product_replacement_step!(
    builder::BSGSBuilder,
    bag::Vector{Vector{Int32}},
    bag_sgn::Vector{Int8},
    work::Vector{Int32},
    bag_size::Int,
)::Int8
    n = builder.n
    @inbounds begin
        i = Int(mod(bsgs_builder_rand!(builder), UInt64(bag_size))) + 1
        j = Int(mod(bsgs_builder_rand!(builder), UInt64(bag_size - 1))) + 1
        j >= i && (j += 1)
        bi = bag[i]
        bj = bag[j]
        if iszero(bsgs_builder_rand!(builder) & UInt64(1))
            for v in 1:n
                work[v] = bj[Int(bi[v])]
            end
        else
            for v in 1:n
                work[v] = bi[Int(bj[v])]
            end
        end
        copyto!(bi, work)
        builder.has_character && (bag_sgn[i] = Int8(bag_sgn[i] * bag_sgn[j]))
        return bag_sgn[i]
    end
end

# Bounded random Schreier + Product Replacement warm-start for deterministic `bsgs`.
# Runs sparse random Schreier closure first to keep strong generators sparse, then draws
# bounded PRA words to catch any remaining generators before exact deterministic verification.
function bsgs_builder_random_warmstart!(
    builder::BSGSBuilder, init_perms::Vector{Vector{Int32}}, init_signs::Vector{Int8}
)::Nothing
    isempty(init_perms) && return nothing
    n = builder.n
    batch_budget = max(64, 4 * n)
    for _ in 1:16
        bsgs_builder_random_schreier_batch!(builder, batch_budget) || break
    end
    n >= 16 || return nothing

    bag_size = clamp(2 * length(init_perms), 10, 32)
    bag, bag_sgn = product_replacement_init_bag(builder, init_perms, init_signs, bag_size)
    work = Vector{Int32}(undef, n)

    for _ in 1:(2 * bag_size)
        product_replacement_step!(builder, bag, bag_sgn, work, bag_size)
    end

    stale_rounds = 0
    while stale_rounds < 2
        progress = false
        for _ in 1:16
            sgn = product_replacement_step!(builder, bag, bag_sgn, work, bag_size)
            if !iszero(bsgs_builder_sift_permutation_and_add!(builder, work, sgn, 1))
                progress = true
            end
        end
        if progress
            bsgs_builder_random_schreier_batch!(builder, batch_budget)
            stale_rounds = 0
        else
            stale_rounds += 1
        end
    end
    return nothing
end

# Verifies `Z_2` character consistency on a complete BSGS by checking all Schreier words.
function bsgs_builder_verify_character!(builder::BSGSBuilder)::Nothing
    (!builder.has_character || builder.vanishes) && return nothing
    n = builder.n
    L = bsgs_builder_num_levels(builder)
    smask_arr = builder.schreier_mask
    gmask_arr = builder.gen_supp_mask
    @inbounds for lvl in L:-1:1
        off = (lvl - 1) * n
        orb = builder.orbit_lists[lvl]
        for pt32 in orb
            pt = Int(pt32)
            smask = smask_arr[off + pt]
            for k in lvl:L
                is_deeper = k > lvl
                gen_id = Int(builder.level_head[k])
                while !iszero(gen_id)
                    if !(is_deeper && iszero(smask & gmask_arr[gen_id]))
                        bsgs_builder_check_schreier_word!(builder, lvl, pt, gen_id)
                        builder.vanishes && return nothing
                    end
                    gen_id = Int(builder.gen_next[gen_id])
                end
            end
        end
    end
    return nothing
end

# Random Schreier generator closure batch (for known-order Las Vegas path).
function bsgs_builder_random_schreier_batch!(builder::BSGSBuilder, max_sifts::Int)::Bool
    L = bsgs_builder_num_levels(builder)
    L <= 1 && return false
    added_any = false
    sifts = 0
    @inbounds while sifts < max_sifts
        L = bsgs_builder_num_levels(builder)
        made_progress = false
        for lvl in (L - 1):-1:1
            orb = builder.orbit_lists[lvl]
            ol = length(orb)
            ol >= 2 || continue
            trials = min(ol - 1, 3)
            for _ in 1:trials
                sifts >= max_sifts && return added_any
                sifts += 1
                v_idx = Int(mod(bsgs_builder_rand!(builder), UInt64(ol - 1))) + 2
                pt = Int(orb[v_idx])

                # Pick a random generator from levels `lvl:L`.
                gen_chosen = 0
                k0 = lvl + Int(mod(bsgs_builder_rand!(builder), UInt64(L - lvl + 1)))
                for offset in 0:(L - lvl)
                    k = lvl + mod(k0 - lvl + offset, L - lvl + 1)
                    head = Int(builder.level_head[k])
                    if !iszero(head)
                        hops = Int(bsgs_builder_rand!(builder) & UInt64(3))
                        cur_g = head
                        for _ in 1:hops
                            nxt = Int(builder.gen_next[cur_g])
                            iszero(nxt) && break
                            cur_g = nxt
                        end
                        gen_chosen = cur_g
                        break
                    end
                end
                iszero(gen_chosen) && break

                wlen, w_sgn = bsgs_builder_load_schreier_word!(builder, lvl, pt, gen_chosen)
                if wlen > 0
                    added = bsgs_builder_sift_word_and_add!(builder, wlen, w_sgn, lvl + 1)
                    if !iszero(added)
                        added_any = true
                        made_progress = true
                        break
                    end
                elseif builder.has_character && w_sgn == Int8(-1)
                    builder.vanishes = true
                end
            end
        end
        made_progress || break
    end
    return added_any
end

# Product Replacement Algorithm (PRA) + random Schreier closure for known-order Las Vegas BSGS.
function bsgs_builder_known_order_closure!(
    builder::BSGSBuilder,
    init_perms::Vector{Vector{Int32}},
    init_signs::Vector{Int8},
    target_order::BigInt,
)::Nothing
    cur_order = bsgs_builder_order(builder)
    if cur_order > target_order
        throw(
            ArgumentError(
                "bsgs: generated group order ($cur_order) exceeds known_order ($target_order)",
            ),
        )
    end
    cur_order == target_order && return nothing

    n = builder.n
    num_init = length(init_perms)
    if num_init == 0
        throw(
            ArgumentError(
                "bsgs: generators do not generate a group of known_order ($target_order)"
            ),
        )
    end

    # Initialize and warm up the Product Replacement bag.
    bag_size = max(10, 2 * num_init)
    bag, bag_sgn = product_replacement_init_bag(builder, init_perms, init_signs, bag_size)
    work = Vector{Int32}(undef, n)

    for _ in 1:(4 * bag_size)
        product_replacement_step!(builder, bag, bag_sgn, work, bag_size)
    end

    stale_rounds = 0
    while cur_order < target_order && stale_rounds < 8
        progress = bsgs_builder_random_schreier_batch!(builder, 64)
        cur_order = bsgs_builder_order(builder)
        cur_order >= target_order && break

        # Draw PRA elements and sift into the partial BSGS.
        for _ in 1:32
            sgn = product_replacement_step!(builder, bag, bag_sgn, work, bag_size)
            added = bsgs_builder_sift_permutation_and_add!(builder, work, sgn, 1)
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
        cur_order = bsgs_builder_order(builder)
    end
    if cur_order != target_order
        throw(
            ArgumentError(
                "bsgs: generated group order ($cur_order) does not match known_order ($target_order)",
            ),
        )
    end
    return nothing
end

function bsgs_builder_freeze(builder::BSGSBuilder)::PermutationBSGS
    L = bsgs_builder_num_levels(builder)
    orbit_offsets = Vector{Int}(undef, L + 1)
    total_orb = 0
    @inbounds for lvl in 1:L
        orbit_offsets[lvl] = total_orb + 1
        total_orb += length(builder.orbit_lists[lvl])
    end
    @inbounds orbit_offsets[L + 1] = total_orb + 1
    orbit_pts = Vector{Int32}(undef, total_orb)
    pos = 0
    @inbounds for lvl in 1:L
        for pt in builder.orbit_lists[lvl]
            pos += 1
            orbit_pts[pos] = pt
        end
    end
    return PermutationBSGS(
        builder.n,
        builder.base,
        bsgs_builder_order(builder),
        builder.gen_offsets,
        builder.gen_domain,
        builder.gen_images,
        builder.inv_offsets,
        builder.inv_domain,
        builder.inv_images,
        builder.gen_next,
        builder.level_head,
        builder.schreier_gen,
        builder.schreier_prev,
        orbit_offsets,
        orbit_pts,
        builder.has_character,
        builder.gen_sign,
        builder.schreier_sign,
        builder.vanishes,
    )
end

function validate_and_convert_permutation(
    p::AbstractVector{<:Integer}, n::Int, seen::Vector{Bool}
)::Vector{Int32}
    length(p) == n ||
        throw(ArgumentError("bsgs: generator length $(length(p)) does not match degree $n"))
    fill!(seen, false)
    out = Vector{Int32}(undef, n)
    @inbounds for v in 1:n
        img = Int(p[v])
        (1 <= img <= n && !seen[img]) ||
            throw(ArgumentError("bsgs: generator is not a valid permutation of 1:$n"))
        seen[img] = true
        out[v] = Int32(img)
    end
    return out
end

struct NoKnownOrder end
struct NoSigns end

@inline validate_known_order(::NoKnownOrder)::Nothing = nothing
@inline function validate_known_order(known_order::BigInt)::Nothing
    known_order < 1 &&
        throw(ArgumentError("bsgs: known_order must be positive, got $known_order"))
    return nothing
end

@inline normalize_known_order(::NoKnownOrder)::NoKnownOrder = NoKnownOrder()
@inline normalize_known_order(known_order::Integer)::BigInt = BigInt(known_order)

@inline has_signs(::NoSigns)::Bool = false
@inline has_signs(::AbstractVector{<:Integer})::Bool = true

@inline validate_signs_length(::NoSigns, ::Int)::Nothing = nothing
@inline function validate_signs_length(
    signs::AbstractVector{<:Integer}, n_gens::Int
)::Nothing
    length(signs) == n_gens || throw(
        ArgumentError(
            "bsgs: signs length $(length(signs)) must match generators length $n_gens"
        ),
    )
    return nothing
end

@inline extract_generator_sign(::NoSigns, ::Int)::Int8 = Int8(1)
@inline function extract_generator_sign(signs::AbstractVector{<:Integer}, idx::Int)::Int8
    sv = Int(signs[idx])
    (sv == 1 || sv == -1) ||
        throw(ArgumentError("bsgs: generator signs must be +1 or -1, got $sv"))
    return Int8(sv)
end

function finish_bsgs_build(
    builder::BSGSBuilder,
    init_perms::Vector{Vector{Int32}},
    init_signs::Vector{Int8},
    known_order::BigInt,
    has_char::Bool,
)::PermutationBSGS
    bsgs_builder_known_order_closure!(builder, init_perms, init_signs, known_order)
    has_char && bsgs_builder_verify_character!(builder)
    return bsgs_builder_freeze(builder)
end

function finish_bsgs_build(
    builder::BSGSBuilder,
    init_perms::Vector{Vector{Int32}},
    init_signs::Vector{Int8},
    ::NoKnownOrder,
    ::Bool,
)::PermutationBSGS
    bsgs_builder_random_warmstart!(builder, init_perms, init_signs)
    bsgs_builder_deterministic_closure!(builder)
    return bsgs_builder_prune_and_freeze(builder)
end

function bsgs_build(
    n::Int, gens::AbstractVector{<:AbstractVector{<:Integer}}, known_order::KO, signs::S
)::PermutationBSGS where {KO,S}
    n >= 0 || throw(ArgumentError("bsgs: degree n must be non-negative, got $n"))
    validate_known_order(known_order)
    has_char = has_signs(signs)
    validate_signs_length(signs, length(gens))

    builder = BSGSBuilder(n, has_char)
    seen = Vector{Bool}(undef, n)
    init_perms = Vector{Vector{Int32}}()
    init_signs = Int8[]
    init_first_moved = Int[]

    for idx in eachindex(gens)
        perm = validate_and_convert_permutation(gens[idx], n, seen)
        sgn = extract_generator_sign(signs, idx)
        fm = first_moved_point(perm, n)
        if iszero(fm)
            if has_char && sgn == Int8(-1)
                builder.vanishes = true
            end
            continue
        end
        push!(init_perms, perm)
        push!(init_signs, sgn)
        push!(init_first_moved, fm)
    end

    # Sort initial generators by smallest moved point so the natural base is usually increasing.
    perm_order = sortperm(init_first_moved)
    work = Vector{Int32}(undef, n)
    for idx in perm_order
        copyto!(work, init_perms[idx])
        bsgs_builder_sift_permutation_and_add!(builder, work, init_signs[idx], 1)
    end

    return finish_bsgs_build(builder, init_perms, init_signs, known_order, has_char)
end

"""
    bsgs(G::AutomorphismGroup) -> PermutationBSGS
    bsgs(n::Integer, gens; known_order, signs) -> PermutationBSGS

Build a certified [`PermutationBSGS`](@ref) for a permutation group of degree `n`.

From an [`AutomorphismGroup`](@ref), uses `group_order(G)` as an exact known-order Las Vegas
certificate. From explicit generators `gens`, runs known-order Las Vegas closure when
`known_order` is given and random-warm-started deterministic Schreier-Sims closure otherwise.

An exact `known_order` is trusted as a Las Vegas stopping certificate: if the caller supplies an
undersized `known_order` strictly smaller than `|<gens>|`, closure can stop early and return a
proper subgroup whose order equals `known_order`. Omit `known_order` when the exact group order
is not known in advance.

When `signs` (a vector of `+1`/`-1` values matching `gens`) is supplied, tracks the `Z_2`
character on the group and sets `G.vanishes = true` if any word in the generators sifts to the
identity with sign `-1`.
"""
function bsgs(G::AutomorphismGroup)::PermutationBSGS
    n = length(orbits(G))
    return bsgs_build(n, generators(G), group_order(G), NoSigns())
end

function bsgs(
    n::Integer,
    gens::AbstractVector{<:AbstractVector{<:Integer}};
    known_order=NoKnownOrder(),
    signs=NoSigns(),
)::PermutationBSGS
    return bsgs_build(Int(n), gens, normalize_known_order(known_order), signs)
end

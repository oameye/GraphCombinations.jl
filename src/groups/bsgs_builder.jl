# --- Internal SplitMix64 PRNG (zero global mutable state) ---

@inline function bsgs_next_u64(state::UInt64)::Tuple{UInt64,UInt64}
    return state + UInt64(0x9e3779b97f4a7c15), splitmix64(state)
end

# --- Mutable BSGS Builder ---

mutable struct BSGSBuilder
    n::Int
    base::Vector{Int32}
    gen_offsets::Vector{Int}
    gen_domain::Vector{Int32}
    gen_images::Vector{Int32}
    inv_offsets::Vector{Int}
    inv_domain::Vector{Int32}
    inv_images::Vector{Int32}
    gen_next::Vector{Int32}
    gen_supp_mask::Vector{UInt64}
    level_head::Vector{Int32}
    schreier_gen::Vector{Int32}
    schreier_prev::Vector{Int32}
    schreier_depth::Vector{Int32}
    schreier_mask::Vector{UInt64}
    orbit_lists::Vector{Vector{Int32}}
    is_base::Vector{Bool}
    nonbase_pts::Vector{Int32}
    has_character::Bool
    gen_sign::Vector{Int8}
    schreier_sign::Vector{Int8}
    vanishes::Bool
    inv_buf::Vector{Int32}
    sift_perm::Vector{Int32}
    sift_inv::Vector{Int32}
    sift_touched::Vector{Int32}
    sift_stamp::Vector{Int32}
    sift_stamp_val::Int32
    word_ids::Vector{Int32}
    rev_buf::Vector{Int32}
    tmp_i32::Vector{Int32}
    rng_state::UInt64
end

function BSGSBuilder(n::Int, has_character::Bool)
    nonbase = Vector{Int32}(undef, n)
    sift_p = Vector{Int32}(undef, n)
    sift_i = Vector{Int32}(undef, n)
    @inbounds for v in 1:n
        v32 = Int32(v)
        nonbase[v] = v32
        sift_p[v] = v32
        sift_i[v] = v32
    end
    return BSGSBuilder(
        n,
        Int32[],
        Int[1],
        Int32[],
        Int32[],
        Int[1],
        Int32[],
        Int32[],
        Int32[],
        UInt64[],
        Int32[],
        Int32[],
        Int32[],
        Int32[],
        UInt64[],
        Vector{Int32}[],
        fill(false, n),
        nonbase,
        has_character,
        Int8[],
        Int8[],
        false,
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

@inline function bsgs_builder_rand!(builder::BSGSBuilder)::UInt64
    state, val = bsgs_next_u64(builder.rng_state)
    builder.rng_state = state
    return val
end

@inline bsgs_builder_num_generators(builder::BSGSBuilder)::Int =
    length(builder.gen_offsets) - 1
@inline bsgs_builder_num_levels(builder::BSGSBuilder)::Int = length(builder.base)

@inline function shallow_depth_limit(orbit_len::Int)::Int
    clamped = orbit_len < 2 ? 2 : orbit_len
    bits = 64 - leading_zeros(UInt64(clamped - 1))
    return 2 * bits + 4
end

function bsgs_builder_add_level!(builder::BSGSBuilder, base_pt::Int)::Int
    n = builder.n
    push!(builder.base, Int32(base_pt))
    push!(builder.level_head, Int32(0))
    if !(@inbounds builder.is_base[base_pt])
        @inbounds builder.is_base[base_pt] = true
        nb = builder.nonbase_pts
        b32 = Int32(base_pt)
        @inbounds for idx in eachindex(nb)
            if nb[idx] == b32
                nb[idx] = nb[end]
                pop!(nb)
                break
            end
        end
    end
    lvl = length(builder.base)
    old_len = (lvl - 1) * n
    new_len = lvl * n
    resize!(builder.schreier_gen, new_len)
    resize!(builder.schreier_prev, new_len)
    resize!(builder.schreier_depth, new_len)
    resize!(builder.schreier_mask, new_len)
    @inbounds for idx in (old_len + 1):new_len
        builder.schreier_gen[idx] = Int32(0)
        builder.schreier_prev[idx] = Int32(0)
        builder.schreier_depth[idx] = Int32(0)
        builder.schreier_mask[idx] = UInt64(0)
    end
    @inbounds builder.schreier_gen[old_len + base_pt] = BSGS_ROOT_SENTINEL
    @inbounds builder.schreier_prev[old_len + base_pt] = Int32(base_pt)
    @inbounds builder.schreier_depth[old_len + base_pt] = Int32(0)
    @inbounds builder.schreier_mask[old_len + base_pt] = UInt64(0)
    if builder.has_character
        resize!(builder.schreier_sign, new_len)
        @inbounds for idx in (old_len + 1):new_len
            builder.schreier_sign[idx] = Int8(0)
        end
        @inbounds builder.schreier_sign[old_len + base_pt] = Int8(1)
    end
    push!(builder.orbit_lists, Int32[Int32(base_pt)])
    return lvl
end

function bsgs_builder_store_permutation!(
    builder::BSGSBuilder, perm::Vector{Int32}, sgn::Int8
)::Int
    supp_mask = sparse_perm_append_dense!(
        builder.gen_offsets,
        builder.gen_domain,
        builder.gen_images,
        builder.inv_offsets,
        builder.inv_domain,
        builder.inv_images,
        perm,
        builder.inv_buf,
        builder.n,
    )
    push!(builder.gen_next, Int32(0))
    push!(builder.gen_supp_mask, supp_mask)
    if builder.has_character
        push!(builder.gen_sign, sgn)
    end
    return bsgs_builder_num_generators(builder)
end

function bsgs_builder_insert_generator_at_level!(
    builder::BSGSBuilder, lvl::Int, perm::Vector{Int32}, sgn::Int8
)::Int
    gen_id = bsgs_builder_store_permutation!(builder, perm, sgn)
    @inbounds builder.gen_next[gen_id] = builder.level_head[lvl]
    @inbounds builder.level_head[lvl] = Int32(gen_id)
    return gen_id
end

@inline function bsgs_builder_reset_schreier_level!(builder::BSGSBuilder, lvl::Int)::Nothing
    n = builder.n
    off = (lvl - 1) * n
    base_pt = Int(@inbounds builder.base[lvl])
    sgen = builder.schreier_gen
    sprev = builder.schreier_prev
    sdepth = builder.schreier_depth
    smask = builder.schreier_mask
    ssign = builder.schreier_sign
    has_char = builder.has_character
    @inbounds for v in 1:n
        sgen[off + v] = Int32(0)
        sprev[off + v] = Int32(0)
        sdepth[off + v] = Int32(0)
        smask[off + v] = UInt64(0)
        has_char && (ssign[off + v] = Int8(0))
    end
    @inbounds sgen[off + base_pt] = BSGS_ROOT_SENTINEL
    @inbounds sprev[off + base_pt] = Int32(base_pt)
    @inbounds sdepth[off + base_pt] = Int32(0)
    @inbounds smask[off + base_pt] = UInt64(0)
    has_char && (@inbounds ssign[off + base_pt] = Int8(1))
    orb = builder.orbit_lists[lvl]
    empty!(orb)
    push!(orb, Int32(base_pt))
    return nothing
end

@inline function bsgs_builder_schreier_relax!(
    sgen::Vector{Int32},
    sprev::Vector{Int32},
    sdepth::Vector{Int32},
    smask::Vector{UInt64},
    ssign::Vector{Int8},
    orb::Vector{Int32},
    has_char::Bool,
    off::Int,
    u::Int,
    v::Int,
    signed_gen::Int32,
    depth_u::Int,
    mask_u::UInt64,
    sgn_u::Int8,
    gs::Int8,
    gm::UInt64,
    max_depth::Int,
)::Tuple{Bool,Int}
    @inbounds if iszero(sgen[off + v])
        sgen[off + v] = signed_gen
        sprev[off + v] = Int32(u)
        depth_v = depth_u + 1
        sdepth[off + v] = Int32(depth_v)
        smask[off + v] = mask_u | gm
        depth_v > max_depth && (max_depth = depth_v)
        has_char && (ssign[off + v] = Int8(sgn_u * gs))
        push!(orb, Int32(v))
        return true, max_depth
    end
    return false, max_depth
end

@inline function bsgs_builder_schreier_expand_queue!(
    builder::BSGSBuilder, lvl::Int, qpos::Int, max_depth::Int
)::Int
    n = builder.n
    L = bsgs_builder_num_levels(builder)
    off = (lvl - 1) * n
    orb = builder.orbit_lists[lvl]
    goff = builder.gen_offsets
    gdom = builder.gen_domain
    gimg = builder.gen_images
    ioff = builder.inv_offsets
    idom = builder.inv_domain
    iimg = builder.inv_images
    sgen = builder.schreier_gen
    sprev = builder.schreier_prev
    sdepth = builder.schreier_depth
    smask = builder.schreier_mask
    ssign = builder.schreier_sign
    has_char = builder.has_character
    gsign = builder.gen_sign
    gmask = builder.gen_supp_mask
    lhead = builder.level_head
    gnext = builder.gen_next

    @inbounds while qpos <= length(orb)
        u = Int(orb[qpos])
        qpos += 1
        depth_u = Int(sdepth[off + u])
        mask_u = smask[off + u]
        sgn_u = has_char ? ssign[off + u] : Int8(1)
        for k in lvl:L
            gen_id = Int(lhead[k])
            while !iszero(gen_id)
                gs = has_char ? gsign[gen_id] : Int8(1)
                gm = gmask[gen_id]
                v = sparse_perm_eval(goff, gdom, gimg, n, gen_id, u)
                _, max_depth = bsgs_builder_schreier_relax!(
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
                    Int32(gen_id),
                    depth_u,
                    mask_u,
                    sgn_u,
                    gs,
                    gm,
                    max_depth,
                )
                v2 = sparse_perm_eval(ioff, idom, iimg, n, gen_id, u)
                _, max_depth = bsgs_builder_schreier_relax!(
                    sgen,
                    sprev,
                    sdepth,
                    smask,
                    ssign,
                    orb,
                    has_char,
                    off,
                    u,
                    v2,
                    Int32(-gen_id),
                    depth_u,
                    mask_u,
                    sgn_u,
                    gs,
                    gm,
                    max_depth,
                )
                gen_id = Int(gnext[gen_id])
            end
        end
    end
    return max_depth
end

# Rebuilds level `lvl`'s Schreier tree from scratch by BFS over all generators at levels `lvl:L`.
function bsgs_builder_rebuild_schreier_level!(builder::BSGSBuilder, lvl::Int)::Int
    bsgs_builder_reset_schreier_level!(builder, lvl)
    return bsgs_builder_schreier_expand_queue!(builder, lvl, 1, 0)
end

# Materializes the coset representative `u_v` (mapping `base[lvl] -> target_pt`) into `perm`.
function bsgs_builder_coset_representative!(
    perm::Vector{Int32}, builder::BSGSBuilder, lvl::Int, target_pt::Int
)::Int8
    n = builder.n
    off = (lvl - 1) * n
    base_pt = Int(@inbounds builder.base[lvl])
    @inbounds for v in 1:n
        perm[v] = Int32(v)
    end
    target_pt == base_pt && return Int8(1)
    apply_coset_left!(
        perm,
        builder.tmp_i32,
        builder.gen_offsets,
        builder.gen_domain,
        builder.gen_images,
        builder.inv_offsets,
        builder.inv_domain,
        builder.inv_images,
        builder.schreier_gen,
        builder.schreier_prev,
        off,
        base_pt,
        target_pt,
    )
    return if builder.has_character
        (@inbounds builder.schreier_sign[off + target_pt])
    else
        Int8(1)
    end
end

# Inserts shortcut generators at `lvl` whenever the Schreier tree depth exceeds the bound.
function bsgs_builder_enforce_shallow_tree!(
    builder::BSGSBuilder, lvl::Int, max_depth::Int
)::Nothing
    orb = builder.orbit_lists[lvl]
    limit = shallow_depth_limit(length(orb))
    max_depth <= limit && return nothing

    n = builder.n
    off = (lvl - 1) * n
    sdepth = builder.schreier_depth
    sprev = builder.schreier_prev
    shortcut_perm = Vector{Int32}(undef, n)

    cur_max = max_depth
    guard = 0
    while cur_max > limit && guard < 32
        guard += 1
        # Find the deepest vertex in the orbit, then walk halfway up to get a midpoint shortcut.
        deep_v = Int(@inbounds orb[1])
        deep_d = 0
        @inbounds for pt in orb
            d = Int(sdepth[off + Int(pt)])
            if d > deep_d
                deep_d = d
                deep_v = Int(pt)
            end
        end
        deep_d <= limit && break
        steps_up = deep_d >>> 1
        mid_v = deep_v
        @inbounds for _ in 1:steps_up
            mid_v = Int(sprev[off + mid_v])
        end
        sgn = bsgs_builder_coset_representative!(shortcut_perm, builder, lvl, mid_v)
        bsgs_builder_insert_generator_at_level!(builder, lvl, shortcut_perm, sgn)
        cur_max = bsgs_builder_rebuild_schreier_level!(builder, lvl)
        limit = shallow_depth_limit(length(orb))
    end
    return nothing
end

# Incrementally extends level `lvl`'s Schreier tree with newly added generator `new_gen`.
function bsgs_builder_extend_schreier_level!(
    builder::BSGSBuilder, lvl::Int, new_gen::Int
)::Int
    n = builder.n
    off = (lvl - 1) * n
    orb = builder.orbit_lists[lvl]
    old_len = length(orb)
    goff = builder.gen_offsets
    gdom = builder.gen_domain
    gimg = builder.gen_images
    ioff = builder.inv_offsets
    idom = builder.inv_domain
    iimg = builder.inv_images
    sgen = builder.schreier_gen
    sprev = builder.schreier_prev
    sdepth = builder.schreier_depth
    smask = builder.schreier_mask
    ssign = builder.schreier_sign
    has_char = builder.has_character
    new_sgn = has_char ? (@inbounds builder.gen_sign[new_gen]) : Int8(1)
    new_mask = @inbounds builder.gen_supp_mask[new_gen]
    max_depth = 0

    @inbounds for idx in 1:old_len
        u = Int(orb[idx])
        depth_u = Int(sdepth[off + u])
        depth_u > max_depth && (max_depth = depth_u)
        mask_u = smask[off + u]
        sgn_u = has_char ? ssign[off + u] : Int8(1)
        v = sparse_perm_eval(goff, gdom, gimg, n, new_gen, u)
        _, max_depth = bsgs_builder_schreier_relax!(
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
            Int32(new_gen),
            depth_u,
            mask_u,
            sgn_u,
            new_sgn,
            new_mask,
            max_depth,
        )
        v2 = sparse_perm_eval(ioff, idom, iimg, n, new_gen, u)
        _, max_depth = bsgs_builder_schreier_relax!(
            sgen,
            sprev,
            sdepth,
            smask,
            ssign,
            orb,
            has_char,
            off,
            u,
            v2,
            Int32(-new_gen),
            depth_u,
            mask_u,
            sgn_u,
            new_sgn,
            new_mask,
            max_depth,
        )
    end
    return bsgs_builder_schreier_expand_queue!(builder, lvl, old_len + 1, max_depth)
end

# Propagates a newly added strong generator at `added_level` into Schreier trees `added_level:-1:1`.
function bsgs_builder_propagate_generator!(
    builder::BSGSBuilder, added_level::Int, new_gen::Int
)::Nothing
    @inbounds for lvl in added_level:-1:1
        max_depth = bsgs_builder_extend_schreier_level!(builder, lvl, new_gen)
        if max_depth > shallow_depth_limit(length(builder.orbit_lists[lvl]))
            bsgs_builder_enforce_shallow_tree!(builder, lvl, max_depth)
        end
    end
    return nothing
end

@inline function bsgs_builder_append_inverse_coset!(
    builder::BSGSBuilder, off::Int, target_pt::Int, base_pt::Int, wlen::Int
)::Int
    return append_inverse_coset_word!(
        builder.word_ids,
        builder.schreier_gen,
        builder.schreier_prev,
        off,
        target_pt,
        base_pt,
        wlen,
    )
end

@inline function first_moved_point(perm::Vector{Int32}, n::Int)::Int
    @inbounds for v in 1:n
        Int(perm[v]) != v && return v
    end
    return 0
end

# Point-lazy sift of a full permutation `perm` (mutated if added) with sign `sgn`.
# Returns the level at which a new strong generator was added, or `0` if `perm` sifted cleanly.
function bsgs_builder_sift_permutation_and_add!(
    builder::BSGSBuilder, perm::Vector{Int32}, sgn::Int8, start_level::Int=1
)::Int
    n = builder.n
    L = bsgs_builder_num_levels(builder)
    goff = builder.gen_offsets
    gdom = builder.gen_domain
    gimg = builder.gen_images
    ioff = builder.inv_offsets
    idom = builder.inv_domain
    iimg = builder.inv_images
    sgen = builder.schreier_gen
    ssign = builder.schreier_sign
    has_char = builder.has_character
    word_ids = builder.word_ids
    wlen = 0
    cur_sgn = sgn

    @inbounds for lvl in start_level:L
        base_pt = Int(builder.base[lvl])
        img = sparse_perm_eval_word(
            goff, gdom, gimg, ioff, idom, iimg, n, word_ids, wlen, Int(perm[base_pt])
        )
        img == base_pt && continue
        off = (lvl - 1) * n
        if iszero(sgen[off + img])
            wlen > 0 && sparse_perm_apply_word_right!(
                perm, goff, gdom, gimg, ioff, idom, iimg, n, word_ids, wlen
            )
            gen_id = bsgs_builder_insert_generator_at_level!(builder, lvl, perm, cur_sgn)
            bsgs_builder_propagate_generator!(builder, lvl, gen_id)
            return lvl
        end
        has_char && (cur_sgn = Int8(cur_sgn * ssign[off + img]))
        wlen = bsgs_builder_append_inverse_coset!(builder, off, img, base_pt, wlen)
        if wlen >= 512
            sparse_perm_apply_word_right!(
                perm, goff, gdom, gimg, ioff, idom, iimg, n, word_ids, wlen
            )
            wlen = 0
        end
    end

    # Check if the residual permutation is the identity on all non-base points
    # (every base point is already fixed; fixing n-1 points implies fixing the nth).
    moved_pt = 0
    nb = builder.nonbase_pts
    n_nb = length(nb)
    if n_nb >= 2
        @inbounds for idx in 1:(n_nb - 1)
            v = Int(nb[idx])
            img = sparse_perm_eval_word(
                goff, gdom, gimg, ioff, idom, iimg, n, word_ids, wlen, Int(perm[v])
            )
            if img != v
                moved_pt = v
                break
            end
        end
    end
    if iszero(moved_pt)
        if has_char && cur_sgn == Int8(-1)
            builder.vanishes = true
        end
        return 0
    end

    wlen > 0 && sparse_perm_apply_word_right!(
        perm, goff, gdom, gimg, ioff, idom, iimg, n, word_ids, wlen
    )
    new_lvl = bsgs_builder_add_level!(builder, moved_pt)
    gen_id = bsgs_builder_insert_generator_at_level!(builder, new_lvl, perm, cur_sgn)
    bsgs_builder_propagate_generator!(builder, new_lvl, gen_id)
    return new_lvl
end

# Replaces `(perm, inv_perm)` with `(perm * s, s^{-1} * inv_perm)` in `O(|supp(s)|)` time,
# recording each distinct modified `perm` index once in `touched[1:ntouched]`.
@inline function sparse_perm_apply_right_sparse!(
    perm::Vector{Int32},
    inv_perm::Vector{Int32},
    tmp::Vector{Int32},
    touched::Vector{Int32},
    stamp::Vector{Int32},
    cur_stamp::Int32,
    ntouched::Int,
    offsets::Vector{Int},
    domain::Vector{Int32},
    images::Vector{Int32},
    gen_id::Int,
)::Int
    @inbounds lo = offsets[gen_id]
    @inbounds hi = offsets[gen_id + 1] - 1
    supp = hi - lo + 1
    supp <= 0 && return ntouched
    if supp == 2
        @inbounds begin
            a = Int(domain[lo])
            b = Int(domain[lo + 1])
            xa = Int(inv_perm[a])
            xb = Int(inv_perm[b])
            perm[xa] = Int32(b)
            perm[xb] = Int32(a)
            inv_perm[a] = Int32(xb)
            inv_perm[b] = Int32(xa)
            if stamp[xa] != cur_stamp
                stamp[xa] = cur_stamp
                ntouched += 1
                touched[ntouched] = Int32(xa)
            end
            if stamp[xb] != cur_stamp
                stamp[xb] = cur_stamp
                ntouched += 1
                touched[ntouched] = Int32(xb)
            end
        end
        return ntouched
    end
    @inbounds for k in 1:supp
        tmp[k] = inv_perm[Int(domain[lo + k - 1])]
    end
    @inbounds for k in 1:supp
        x = Int(tmp[k])
        z = images[lo + k - 1]
        perm[x] = z
        inv_perm[Int(z)] = Int32(x)
        if stamp[x] != cur_stamp
            stamp[x] = cur_stamp
            ntouched += 1
            touched[ntouched] = Int32(x)
        end
    end
    return ntouched
end

@inline function reset_sift_permutation!(
    perm::Vector{Int32}, inv_perm::Vector{Int32}, touched::Vector{Int32}, ntouched::Int
)::Nothing
    @inbounds for idx in 1:ntouched
        x = Int(touched[idx])
        y = Int(perm[x])
        perm[x] = Int32(x)
        inv_perm[y] = Int32(y)
    end
    return nothing
end

@inline function sparse_perm_apply_right_sparse_step!(
    perm::Vector{Int32},
    inv_perm::Vector{Int32},
    tmp::Vector{Int32},
    touched::Vector{Int32},
    stamp::Vector{Int32},
    cur_stamp::Int32,
    ntouched::Int,
    goff::Vector{Int},
    gdom::Vector{Int32},
    gimg::Vector{Int32},
    ioff::Vector{Int},
    idom::Vector{Int32},
    iimg::Vector{Int32},
    step::Int,
)::Int
    if step > 0
        return sparse_perm_apply_right_sparse!(
            perm, inv_perm, tmp, touched, stamp, cur_stamp, ntouched, goff, gdom, gimg, step
        )
    else
        return sparse_perm_apply_right_sparse!(
            perm,
            inv_perm,
            tmp,
            touched,
            stamp,
            cur_stamp,
            ntouched,
            ioff,
            idom,
            iimg,
            -step,
        )
    end
end

# Sparse-state sift of `builder.word_ids[1:wlen]` with sign `sgn`, starting at `start_level`.
# Uses `(sift_perm, sift_inv, sift_touched, sift_stamp)` so each generator step takes
# `O(|supp(step)|)` with zero dynamic resizing and every base-point lookup is `O(1)`.
function bsgs_builder_sift_word_and_add!(
    builder::BSGSBuilder, wlen::Int, sgn::Int8, start_level::Int
)::Int
    n = builder.n
    L = bsgs_builder_num_levels(builder)
    goff = builder.gen_offsets
    gdom = builder.gen_domain
    gimg = builder.gen_images
    ioff = builder.inv_offsets
    idom = builder.inv_domain
    iimg = builder.inv_images
    sgen = builder.schreier_gen
    sprev = builder.schreier_prev
    ssign = builder.schreier_sign
    has_char = builder.has_character
    word_ids = builder.word_ids
    perm = builder.sift_perm
    inv_perm = builder.sift_inv
    touched = builder.sift_touched
    stamp = builder.sift_stamp
    tmp = builder.tmp_i32
    cur_sgn = sgn

    cur_stamp = builder.sift_stamp_val + Int32(1)
    if cur_stamp <= Int32(0)
        fill!(stamp, Int32(0))
        cur_stamp = Int32(1)
    end
    builder.sift_stamp_val = cur_stamp
    ntouched = 0

    @inbounds for idx in 1:wlen
        ntouched = sparse_perm_apply_right_sparse_step!(
            perm,
            inv_perm,
            tmp,
            touched,
            stamp,
            cur_stamp,
            ntouched,
            goff,
            gdom,
            gimg,
            ioff,
            idom,
            iimg,
            Int(word_ids[idx]),
        )
    end

    @inbounds for lvl in start_level:L
        base_pt = Int(builder.base[lvl])
        img = Int(perm[base_pt])
        img == base_pt && continue
        off = (lvl - 1) * n
        if iszero(sgen[off + img])
            gen_id = bsgs_builder_insert_generator_at_level!(builder, lvl, perm, cur_sgn)
            reset_sift_permutation!(perm, inv_perm, touched, ntouched)
            bsgs_builder_propagate_generator!(builder, lvl, gen_id)
            return lvl
        end
        has_char && (cur_sgn = Int8(cur_sgn * ssign[off + img]))
        cur = img
        while cur != base_pt
            ntouched = sparse_perm_apply_right_sparse_step!(
                perm,
                inv_perm,
                tmp,
                touched,
                stamp,
                cur_stamp,
                ntouched,
                goff,
                gdom,
                gimg,
                ioff,
                idom,
                iimg,
                -Int(sgen[off + cur]),
            )
            cur = Int(sprev[off + cur])
        end
    end

    moved_pt = 0
    @inbounds for idx in 1:ntouched
        v = Int(touched[idx])
        if Int(perm[v]) != v
            moved_pt = v
            break
        end
    end
    if iszero(moved_pt)
        reset_sift_permutation!(perm, inv_perm, touched, ntouched)
        if has_char && cur_sgn == Int8(-1)
            builder.vanishes = true
        end
        return 0
    end

    new_lvl = bsgs_builder_add_level!(builder, moved_pt)
    gen_id = bsgs_builder_insert_generator_at_level!(builder, new_lvl, perm, cur_sgn)
    reset_sift_permutation!(perm, inv_perm, touched, ntouched)
    bsgs_builder_propagate_generator!(builder, new_lvl, gen_id)
    return new_lvl
end

function bsgs_builder_order(builder::BSGSBuilder)::BigInt
    ord = BigInt(1)
    for orb in builder.orbit_lists
        ord *= length(orb)
    end
    return ord
end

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

# Sims adjacent base-point transposition: swaps `builder.base[i]` and `builder.base[i + 1]`
# using the exact known-order orbit size target `|Δ'_i| * |Δ'_{i+1}| = |Δ_i| * |Δ_{i+1}|`.
function bsgs_builder_swap_adjacent!(builder::BSGSBuilder, i::Int)::Nothing
    n = builder.n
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
            apply_coset_left!(
                cand_perm,
                tmp,
                goff,
                gdom,
                gimg,
                ioff,
                idom,
                iimg,
                old_sgen1,
                old_sprev1,
                0,
                b1,
                x,
            )
            apply_coset_left!(
                cand_perm,
                tmp,
                goff,
                gdom,
                gimg,
                ioff,
                idom,
                iimg,
                old_sgen2,
                old_sprev2,
                0,
                b2,
                y,
            )

            h_sgn = has_char ? Int8(old_ssign2[y] * old_ssign1[x]) : Int8(1)
            gen_id = bsgs_builder_insert_generator_at_level!(
                builder, i + 1, cand_perm, h_sgn
            )
            max_d2 = bsgs_builder_extend_schreier_level!(builder, i + 1, gen_id)
            cur_size2 = length(builder.orbit_lists[i + 1])
        end
    end
    bsgs_builder_enforce_shallow_tree!(builder, i + 1, max_d2)
    bsgs_builder_prune_level_generators!(builder, i)
    bsgs_builder_prune_level_generators!(builder, i + 1)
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

    new_L = length(keep_levels)
    new_base = Int32[builder.base[lvl] for lvl in keep_levels]
    new_level_head = zeros(Int32, new_L)
    new_sgen = Vector{Int32}(undef, new_L * n)
    new_sprev = Vector{Int32}(undef, new_L * n)
    has_char = builder.has_character
    new_ssign = has_char ? Vector{Int8}(undef, new_L * n) : Int8[]
    new_orb_offsets = Vector{Int}(undef, new_L + 1)
    new_orb_pts = Int32[]

    # Any generator at a dropped level `d` fixes `base[1..d]` (since orbit size is 1), so
    # it belongs to `G^(d+1)` and attaches to the next kept level below `d` (or is trivial).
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

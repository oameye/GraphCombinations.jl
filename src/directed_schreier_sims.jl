# --- Incremental Schreier-Sims BSGS and targeted experimental walks ---

# Dynamic BSGS generator ceiling (scales with vertex count so huge bases never drop generators).
@inline schreier_sims_max_permutations(n::Int)::Int = max(4096, 8 * n)

@inline function schreier_sims_rand!(ss::DirectedSchreierSimsScratch)::UInt64
    x = ss.rng_state + UInt64(0x9e3779b97f4a7c15)
    ss.rng_state = x
    z = (x ⊻ (x >> 30)) * UInt64(0xbf58476d1ce4e5b9)
    z = (z ⊻ (z >> 27)) * UInt64(0x94d049bb133111eb)
    return z ⊻ (z >> 31)
end

@inline function schreier_sims_eval_word(
    perms::Vector{Int32},
    inv_perms::Vector{Int32},
    n::Int,
    word_ids::Vector{Int32},
    wlen::Int,
    x::Int,
)::Int
    @inbounds for i in 1:wlen
        id = Int(word_ids[i])
        x = if id > 0
            Int(perms[(id - 1) * n + x])
        else
            Int(inv_perms[(-id - 1) * n + x])
        end
    end
    return x
end

# Cache-friendly layer-by-layer application of `word_ids[1:wlen]` to `h[1:n]`:
# streams sequentially through `h[1:n]` and indexes one L1-resident perm row per step.
function schreier_sims_apply_word_to_permutation!(
    h::Vector{Int32},
    perms::Vector{Int32},
    inv_perms::Vector{Int32},
    n::Int,
    word_ids::Vector{Int32},
    wlen::Int,
)::Nothing
    @inbounds for i in 1:wlen
        id = Int(word_ids[i])
        if id > 0
            off = (id - 1) * n
            for v in 1:n
                h[v] = perms[off + Int(h[v])]
            end
        else
            off = (-id - 1) * n
            for v in 1:n
                h[v] = inv_perms[off + Int(h[v])]
            end
        end
    end
    return nothing
end

function schreier_sims_prepare!(
    ss::DirectedSchreierSimsScratch, n::Int, L::Int, total_targets::Int
)::Nothing
    ss.num_perms = 0
    ss.unioned_above = L + 1
    ss.walk_leaf_ready = false
    if ss.perm_cap < 32 || length(ss.perms) < 32 * n
        ss.perm_cap = max(ss.perm_cap, 32)
        resize!(ss.perms, ss.perm_cap * n)
        resize!(ss.inv_perms, ss.perm_cap * n)
        resize!(ss.perm_next, ss.perm_cap)
    end
    length(ss.level_head) < L && resize!(ss.level_head, L)
    length(ss.orbit_len) < L && resize!(ss.orbit_len, L)
    length(ss.target_starts) < L && resize!(ss.target_starts, L)
    length(ss.target_sizes) < L && resize!(ss.target_sizes, L)
    needed_schreier = L * n
    length(ss.schreier_gen) < needed_schreier && resize!(ss.schreier_gen, needed_schreier)
    length(ss.schreier_prev) < needed_schreier && resize!(ss.schreier_prev, needed_schreier)
    length(ss.orbit_pts) < total_targets && resize!(ss.orbit_pts, total_targets)
    length(ss.dead) < total_targets && resize!(ss.dead, total_targets)
    length(ss.sift_perm) < n && resize!(ss.sift_perm, n)
    length(ss.word_ids) < 256 && resize!(ss.word_ids, 256)
    length(ss.rev_buf) < n && resize!(ss.rev_buf, n)
    @inbounds for i in 1:L
        ss.level_head[i] = Int32(0)
        ss.orbit_len[i] = Int32(0)
    end
    @inbounds for i in 1:needed_schreier
        ss.schreier_gen[i] = Int32(0)
    end
    @inbounds for i in 1:total_targets
        ss.dead[i] = UInt8(0)
    end
    ss.rng_state = UInt64(0x9e3779b97f4a7c15) ⊻ (UInt64(n) << 17) ⊻ UInt64(L)
    return nothing
end

function schreier_sims_allocate_permutation!(
    ss::DirectedSchreierSimsScratch, n::Int, h::Vector{Int32}
)::Int
    p = ss.num_perms + 1
    max_p = schreier_sims_max_permutations(n)
    p > max_p && return 0
    if p > ss.perm_cap || p * n > length(ss.perms)
        new_cap = min(max_p, max(p, 2 * ss.perm_cap, 32))
        ss.perm_cap = new_cap
        resize!(ss.perms, new_cap * n)
        resize!(ss.inv_perms, new_cap * n)
        resize!(ss.perm_next, new_cap)
    end
    ss.num_perms = p
    off = (p - 1) * n
    perms = ss.perms
    inv_perms = ss.inv_perms
    @inbounds for v in 1:n
        img = h[v]
        perms[off + v] = img
        inv_perms[off + Int(img)] = Int32(v)
    end
    @inbounds ss.perm_next[p] = Int32(0)
    return p
end

# Propagates a newly added strong generator `new_p` at level `added_level` into the
# Schreier trees of all unsaturated levels `j in added_level:-1:1`, using both `g` (+g)
# and `g^{-1}` (-g) edges to keep Schreier tree depths shallow.
function schreier_sims_propagate_generator!(
    ss::DirectedSchreierSimsScratch,
    target_offsets::Vector{Int},
    n::Int,
    L::Int,
    added_level::Int,
    new_p::Int,
)::Nothing
    perms = ss.perms
    inv_perms = ss.inv_perms
    sgen = ss.schreier_gen
    sprev = ss.schreier_prev
    opts = ss.orbit_pts
    olen = ss.orbit_len
    tsizes = ss.target_sizes
    lhead = ss.level_head
    pnext = ss.perm_next
    new_off = (new_p - 1) * n
    @inbounds for j in added_level:-1:1
        ts = tsizes[j]
        cur_len = Int(olen[j])
        cur_len >= ts && continue
        off = (j - 1) * n
        base = target_offsets[j]
        old_len = cur_len
        for idx in 1:old_len
            u = Int(opts[base + idx])
            v = Int(perms[new_off + u])
            if iszero(sgen[off + v])
                sgen[off + v] = Int32(new_p)
                sprev[off + v] = Int32(u)
                cur_len += 1
                opts[base + cur_len] = Int32(v)
                cur_len >= ts && break
            end
            v2 = Int(inv_perms[new_off + u])
            if iszero(sgen[off + v2])
                sgen[off + v2] = Int32(-new_p)
                sprev[off + v2] = Int32(u)
                cur_len += 1
                opts[base + cur_len] = Int32(v2)
                cur_len >= ts && break
            end
        end
        q = old_len + 1
        while q <= cur_len && cur_len < ts
            u = Int(opts[base + q])
            q += 1
            for k in j:L
                g = Int(lhead[k])
                while !iszero(g)
                    goff = (g - 1) * n
                    v = Int(perms[goff + u])
                    if iszero(sgen[off + v])
                        sgen[off + v] = Int32(g)
                        sprev[off + v] = Int32(u)
                        cur_len += 1
                        opts[base + cur_len] = Int32(v)
                        cur_len >= ts && break
                    end
                    v2 = Int(inv_perms[goff + u])
                    if iszero(sgen[off + v2])
                        sgen[off + v2] = Int32(-g)
                        sprev[off + v2] = Int32(u)
                        cur_len += 1
                        opts[base + cur_len] = Int32(v2)
                        cur_len >= ts && break
                    end
                    g = Int(pnext[g])
                end
                cur_len >= ts && break
            end
        end
        olen[j] = Int32(cur_len)
    end
    return nothing
end

@inline function schreier_sims_append_inverse_coset!(
    ss::DirectedSchreierSimsScratch, off::Int, w::Int, b::Int, wlen::Int
)::Int
    sgen = ss.schreier_gen
    sprev = ss.schreier_prev
    word_ids = ss.word_ids
    cur = w
    @inbounds while cur != b
        step = -sgen[off + cur]
        if wlen > 0 && word_ids[wlen] == -step
            wlen -= 1
        else
            wlen += 1
            if wlen > length(word_ids)
                resize!(word_ids, 2 * length(word_ids))
            end
            word_ids[wlen] = step
        end
        cur = Int(sprev[off + cur])
    end
    return wlen
end

# Point-lazy sift of a full permutation `h` (verified automorphism fixing `b_1..b_{start-1}`).
# Evaluates only base points through the stripped word; materializes layer-by-layer only when
# a genuinely new strong generator is found (or if the word length exceeds 128).
function schreier_sims_sift_permutation_and_add!(
    ss::DirectedSchreierSimsScratch,
    first_path::Vector{Int},
    target_offsets::Vector{Int},
    n::Int,
    L::Int,
    h::Vector{Int32},
    start_level::Int,
)::Int
    perms = ss.perms
    inv_perms = ss.inv_perms
    sgen = ss.schreier_gen
    word_ids = ss.word_ids
    wlen = 0
    @inbounds for d in start_level:L
        b = first_path[d]
        w = schreier_sims_eval_word(perms, inv_perms, n, word_ids, wlen, Int(h[b]))
        w == b && continue
        off = (d - 1) * n
        if iszero(sgen[off + w])
            wlen > 0 && schreier_sims_apply_word_to_permutation!(
                h, perms, inv_perms, n, word_ids, wlen
            )
            p = schreier_sims_allocate_permutation!(ss, n, h)
            iszero(p) && return 0
            ss.perm_next[p] = ss.level_head[d]
            ss.level_head[d] = Int32(p)
            schreier_sims_propagate_generator!(ss, target_offsets, n, L, d, p)
            return d
        end
        wlen = schreier_sims_append_inverse_coset!(ss, off, w, b, wlen)
        if wlen >= 1024
            schreier_sims_apply_word_to_permutation!(h, perms, inv_perms, n, word_ids, wlen)
            wlen = 0
        end
    end
    return 0
end

# Point-lazy sift of a word `ss.word_ids[1:wlen]` (fixing `b_1..b_{start_level-1}`).
function schreier_sims_sift_word_and_add!(
    ss::DirectedSchreierSimsScratch,
    first_path::Vector{Int},
    target_offsets::Vector{Int},
    n::Int,
    L::Int,
    wlen::Int,
    start_level::Int,
)::Int
    perms = ss.perms
    inv_perms = ss.inv_perms
    sgen = ss.schreier_gen
    word_ids = ss.word_ids
    h = ss.sift_perm
    materialized = false
    @inbounds for d in start_level:L
        b = first_path[d]
        x0 = materialized ? Int(h[b]) : b
        w = schreier_sims_eval_word(perms, inv_perms, n, word_ids, wlen, x0)
        w == b && continue
        off = (d - 1) * n
        if iszero(sgen[off + w])
            if !materialized
                if wlen > 0
                    id1 = Int(word_ids[1])
                    if id1 > 0
                        o1 = (id1 - 1) * n
                        for v in 1:n
                            h[v] = perms[o1 + v]
                        end
                    else
                        o1 = (-id1 - 1) * n
                        for v in 1:n
                            h[v] = inv_perms[o1 + v]
                        end
                    end
                    for i in 2:wlen
                        id = Int(word_ids[i])
                        if id > 0
                            oi = (id - 1) * n
                            for v in 1:n
                                h[v] = perms[oi + Int(h[v])]
                            end
                        else
                            oi = (-id - 1) * n
                            for v in 1:n
                                h[v] = inv_perms[oi + Int(h[v])]
                            end
                        end
                    end
                else
                    for v in 1:n
                        h[v] = Int32(v)
                    end
                end
            else
                wlen > 0 && schreier_sims_apply_word_to_permutation!(
                    h, perms, inv_perms, n, word_ids, wlen
                )
            end
            p = schreier_sims_allocate_permutation!(ss, n, h)
            iszero(p) && return 0
            ss.perm_next[p] = ss.level_head[d]
            ss.level_head[d] = Int32(p)
            schreier_sims_propagate_generator!(ss, target_offsets, n, L, d, p)
            return d
        end
        wlen = schreier_sims_append_inverse_coset!(ss, off, w, b, wlen)
        iszero(wlen) && !materialized && return 0
        if wlen >= 1024
            if !materialized
                for v in 1:n
                    h[v] = Int32(v)
                end
                materialized = true
            end
            schreier_sims_apply_word_to_permutation!(h, perms, inv_perms, n, word_ids, wlen)
            wlen = 0
        end
    end
    return 0
end

# Bounded point-lazy random Schreier closure running deep-to-shallow (`d_max - 1` up to `1`)
# so deeper unsaturated levels get short-word Schreier generators first.
function schreier_sims_closure!(
    ss::DirectedSchreierSimsScratch,
    first_path::Vector{Int},
    target_offsets::Vector{Int},
    n::Int,
    L::Int,
    max_sifts::Int,
)::Nothing
    sgen = ss.schreier_gen
    sprev = ss.schreier_prev
    opts = ss.orbit_pts
    olen = ss.orbit_len
    tsizes = ss.target_sizes
    lhead = ss.level_head
    pnext = ss.perm_next
    word_ids = ss.word_ids
    rev_buf = ss.rev_buf

    sifts = 0
    @inbounds while sifts < max_sifts
        d_max = 0
        for d in L:-1:1
            if Int(olen[d]) < tsizes[d]
                d_max = d
                break
            end
        end
        iszero(d_max) && return nothing

        added_any = false
        for d in min(d_max, L - 1):-1:1
            ol = Int(olen[d])
            ol >= 2 || continue
            off = (d - 1) * n
            base = target_offsets[d]
            b = first_path[d]
            trials = min(ol - 1, 2)
            for _ in 1:trials
                sifts >= max_sifts && return nothing
                sifts += 1
                w_idx = Int(mod(schreier_sims_rand!(ss), UInt64(ol - 1))) + 2
                w = Int(opts[base + w_idx])

                g_chosen = 0
                k0 = d + Int(mod(schreier_sims_rand!(ss), UInt64(L - d + 1)))
                for step in 0:(L - d)
                    k = d + mod(k0 - d + step, L - d + 1)
                    h0 = Int(lhead[k])
                    if !iszero(h0)
                        hops = Int(schreier_sims_rand!(ss) & UInt64(3))
                        g = h0
                        for _ in 1:hops
                            nxt = Int(pnext[g])
                            iszero(nxt) && break
                            g = nxt
                        end
                        g_chosen = g
                        break
                    end
                end
                iszero(g_chosen) && break

                rlen = 0
                cur = w
                while cur != b
                    rlen += 1
                    rev_buf[rlen] = sgen[off + cur]
                    cur = Int(sprev[off + cur])
                end
                wlen = rlen + 1
                if wlen > length(word_ids)
                    resize!(word_ids, max(wlen, 2 * length(word_ids)))
                end
                for i in 1:rlen
                    word_ids[i] = rev_buf[rlen - i + 1]
                end
                word_ids[wlen] = Int32(g_chosen)

                added = schreier_sims_sift_word_and_add!(
                    ss, first_path, target_offsets, n, L, wlen, d
                )
                if added > 0
                    added_any = true
                    break
                end
            end
        end
        added_any || return nothing
    end
    return nothing
end

function schreier_sims_union_level_orbits!(
    ss::DirectedSchreierSimsScratch,
    workspace::DirectedCanonicalizationWorkspace,
    n::Int,
    level::Int,
)::Nothing
    p = Int(@inbounds ss.level_head[level])
    perms = ss.perms
    pnext = ss.perm_next
    @inbounds while !iszero(p)
        off = (p - 1) * n
        for v in 1:n
            img = Int(perms[off + v])
            img != v && directed_orbit_union!(workspace, v, img)
        end
        p = Int(pnext[p])
    end
    return nothing
end

# Stores a newly added strong generator `p` from `ss.perms` into `workspace.generator_images`
# (for off-first-path pruning) and `workspace.recorded_*` (when recording mode is enabled).
function schreier_sims_record_permutation_id!(
    workspace::DirectedCanonicalizationWorkspace,
    ss::DirectedSchreierSimsScratch,
    n::Int,
    p::Int,
)::Nothing
    perms = ss.perms
    poff = (p - 1) * n
    if workspace.recording
        dom = workspace.recorded_domain
        img = workspace.recorded_images
        start_len = length(dom)
        @inbounds for v in 1:n
            w = perms[poff + v]
            if Int(w) != v
                push!(dom, Int32(v))
                push!(img, w)
            end
        end
        if length(dom) > start_len
            push!(workspace.recorded_offsets, length(dom) + 1)
        end
    end
    if workspace.generator_count < DIRECTED_STORED_GENERATORS
        stride = length(workspace.colors)
        needed = (workspace.generator_count + 1) * stride
        if length(workspace.generator_images) < needed
            cur_gens = div(length(workspace.generator_images), max(stride, 1))
            new_gens = min(
                DIRECTED_STORED_GENERATORS,
                max(workspace.generator_count + 1, 8, 2 * cur_gens),
            )
            resize!(workspace.generator_images, new_gens * stride)
        end
        offset = workspace.generator_count * stride
        @inbounds for v in 1:n
            workspace.generator_images[offset + v] = Int(perms[poff + v])
        end
        workspace.generator_count += 1
    end
    return nothing
end

# Marks `w0` and its entire orbit under the current generators of `G^{(d0)}` (levels `d0:L`)
# as dead in `ss.dead`. Sound whenever all levels `d > d0` are already saturated, because
# then any walk from a point in `G^{(d0)}(first_path[d0])` succeeds with probability 1.
function schreier_sims_mark_dead_orbit!(
    ss::DirectedSchreierSimsScratch,
    n::Int,
    L::Int,
    d0::Int,
    w0::Int,
    w0_idx::Int,
    base0::Int,
    ts0::Int,
    t_members::Vector{Int},
)::Nothing
    @inbounds ss.dead[base0 + w0_idx] = UInt8(1)
    pos_in_t = ss.sift_perm
    @inbounds for idx in 1:ts0
        pos_in_t[t_members[base0 + idx]] = Int32(idx)
    end
    q = ss.rev_buf
    length(q) < ts0 && resize!(q, ts0)
    @inbounds q[1] = Int32(w0)
    qhead = 1
    qtail = 1
    perms = ss.perms
    inv_perms = ss.inv_perms
    pnext = ss.perm_next
    lhead = ss.level_head
    dead = ss.dead
    @inbounds while qhead <= qtail
        cur = Int(q[qhead])
        qhead += 1
        for lv in d0:L
            p = Int(lhead[lv])
            while !iszero(p)
                off = (p - 1) * n
                img = Int(perms[off + cur])
                idx = Int(pos_in_t[img])
                if iszero(dead[base0 + idx])
                    dead[base0 + idx] = UInt8(1)
                    qtail += 1
                    q[qtail] = Int32(img)
                end
                inv_img = Int(inv_perms[off + cur])
                inv_idx = Int(pos_in_t[inv_img])
                if iszero(dead[base0 + inv_idx])
                    dead[base0 + inv_idx] = UInt8(1)
                    qtail += 1
                    q[qtail] = Int32(inv_img)
                end
                p = Int(pnext[p])
            end
        end
    end
    return nothing
end

@noinline function schreier_sims_walk_leaf_init!(
    ss::DirectedSchreierSimsScratch, n::Int
)::Nothing
    length(ss.walk_leaf_hash) < SCHREIER_SIMS_LEAF_SLOTS &&
        resize!(ss.walk_leaf_hash, SCHREIER_SIMS_LEAF_SLOTS)
    length(ss.walk_leaf_d0) < SCHREIER_SIMS_LEAF_SLOTS &&
        resize!(ss.walk_leaf_d0, SCHREIER_SIMS_LEAF_SLOTS)
    length(ss.walk_leaf_ref) < n && resize!(ss.walk_leaf_ref, n)
    needed = SCHREIER_SIMS_LEAF_SLOTS * n
    length(ss.walk_leaf_inv) < needed && resize!(ss.walk_leaf_inv, needed)
    hashes = ss.walk_leaf_hash
    @inbounds for i in 1:SCHREIER_SIMS_LEAF_SLOTS
        hashes[i] = UInt64(0)
    end
    ss.walk_leaf_stride = n
    ss.walk_leaf_ready = true
    return nothing
end

@noinline function schreier_sims_walk_leaf_store!(
    ss::DirectedSchreierSimsScratch,
    slot::Int,
    lh::UInt64,
    d0::Int,
    c_inv::Vector{Int},
    n::Int,
)::Nothing
    off = (slot - 1) * ss.walk_leaf_stride
    @inbounds begin
        ss.walk_leaf_hash[slot] = lh
        ss.walk_leaf_d0[slot] = Int32(d0)
        invs = ss.walk_leaf_inv
        for pos in 1:n
            invs[off + pos] = Int32(c_inv[pos])
        end
    end
    return nothing
end

@noinline function schreier_sims_accept_automorphism!(
    ss::DirectedSchreierSimsScratch,
    workspace::DirectedCanonicalizationWorkspace,
    n::Int,
    L::Int,
    d_start::Int,
    ref::Vector{Int},
)::Bool
    h = ss.sift_perm
    c_inv = workspace.inverse_mapping
    @inbounds for pos in 1:n
        h[ref[pos]] = Int32(c_inv[pos])
    end
    added = schreier_sims_sift_permutation_and_add!(
        ss, workspace.first_path, workspace.target_offsets, n, L, h, d_start
    )
    if added > 0
        schreier_sims_record_permutation_id!(workspace, ss, n, ss.num_perms)
        schreier_sims_closure!(
            ss, workspace.first_path, workspace.target_offsets, n, L, L <= 10 ? 80 : 48
        )
        return true
    end
    return false
end

# Birthday-paradox open-addressed hash table of non-automorphic walk leaves: when two walks
# land on isomorphic leaves with the same hash, their map `h[stored_inv[pos]] = cur_inv[pos]`
# is a verified automorphism fixing `first_path[1:(min(d0, stored_d0) - 1)]`.
function schreier_sims_walk_leaf_match_or_store!(
    ss::DirectedSchreierSimsScratch,
    refine!::R,
    workspace::DirectedCanonicalizationWorkspace,
    graph::G,
    n::Int,
    L::Int,
    d0::Int,
)::Bool where {R,G}
    lh = directed_leaf_hash(refine!, workspace, graph)
    iszero(lh) && return false
    ss.walk_leaf_ready || schreier_sims_walk_leaf_init!(ss, n)
    stride = ss.walk_leaf_stride
    hashes = ss.walk_leaf_hash
    d0s = ss.walk_leaf_d0
    invs = ss.walk_leaf_inv
    ref = ss.walk_leaf_ref
    c_inv = workspace.inverse_mapping
    slot0 = Int(lh & UInt64(SCHREIER_SIMS_LEAF_SLOTS - 1))
    @inbounds for probe in 0:3
        slot = ((slot0 + probe) & (SCHREIER_SIMS_LEAF_SLOTS - 1)) + 1
        sh = hashes[slot]
        if iszero(sh)
            schreier_sims_walk_leaf_store!(ss, slot, lh, d0, c_inv, n)
            return false
        elseif sh == lh
            off = (slot - 1) * stride
            for pos in 1:n
                ref[pos] = Int(invs[off + pos])
            end
            if directed_walk_is_automorphism(refine!, workspace, graph, n, ref)
                return schreier_sims_accept_automorphism!(
                    ss, workspace, n, L, min(d0, Int(d0s[slot])), ref
                )
            end
        end
    end
    schreier_sims_walk_leaf_store!(ss, slot0 + 1, lh, d0, c_inv, n)
    return false
end

@noinline function schreier_sims_pick_walk_target!(
    ss::DirectedSchreierSimsScratch,
    workspace::DirectedCanonicalizationWorkspace,
    n::Int,
    L::Int,
    d0::Int,
    bottom_up::Bool,
)::Tuple{Int,Int,Int}
    t_offsets = workspace.target_offsets
    t_members = workspace.target_members
    found_d0 = false
    @inbounds for step in 0:(L - 1)
        cand_d = bottom_up ? mod1(d0 - step, L) : mod1(d0 + step, L)
        Int(ss.orbit_len[cand_d]) < ss.target_sizes[cand_d] || continue
        off = (cand_d - 1) * n
        base = t_offsets[cand_d]
        ts = ss.target_sizes[cand_d]
        has_live = false
        for idx in 1:ts
            iszero(ss.dead[base + idx]) || continue
            if iszero(ss.schreier_gen[off + t_members[base + idx]])
                has_live = true
                break
            end
        end
        if has_live
            d0 = cand_d
            found_d0 = true
            break
        end
    end
    found_d0 || return (0, 0, 0)

    off0 = (d0 - 1) * n
    base0 = t_offsets[d0]
    ts0 = ss.target_sizes[d0]
    live_count = 0
    @inbounds for idx in 1:ts0
        if iszero(ss.dead[base0 + idx]) &&
            iszero(ss.schreier_gen[off0 + t_members[base0 + idx]])
            live_count += 1
        end
    end
    iszero(live_count) && return (0, 0, 0)
    pick_k = Int(mod(schreier_sims_rand!(ss), UInt64(live_count))) + 1
    seen_live = 0
    @inbounds for idx in 1:ts0
        if iszero(ss.dead[base0 + idx]) &&
            iszero(ss.schreier_gen[off0 + t_members[base0 + idx]])
            seen_live += 1
            if seen_live == pick_k
                return (d0, t_members[base0 + idx], idx)
            end
        end
    end
    return (0, 0, 0)
end

@noinline function schreier_sims_post_walk!(
    ss::DirectedSchreierSimsScratch,
    workspace::DirectedCanonicalizationWorkspace,
    n::Int,
    L::Int,
    d0::Int,
    w0::Int,
    w0_idx::Int,
    found_new::Bool,
    consecutive_fails::Int,
    bottom_up::Bool,
)::Tuple{Bool,Int,Int}
    if found_new
        @inbounds for d in L:-1:1
            if Int(ss.orbit_len[d]) < ss.target_sizes[d]
                return (false, 0, d0)
            end
        end
        return (true, 0, d0)
    end
    all_below_sat = true
    @inbounds for d in (d0 + 1):L
        if Int(ss.orbit_len[d]) < ss.target_sizes[d]
            all_below_sat = false
            break
        end
    end
    if all_below_sat
        base0 = @inbounds workspace.target_offsets[d0]
        ts0 = @inbounds ss.target_sizes[d0]
        schreier_sims_mark_dead_orbit!(
            ss, n, L, d0, w0, w0_idx, base0, ts0, workspace.target_members
        )
    end
    next_d0 = bottom_up ? mod1(d0 - 1, L) : mod1(d0 + 1, L)
    return (false, consecutive_fails + 1, next_d0)
end

@noinline function schreier_sims_init_from_first_leaf!(
    workspace::DirectedCanonicalizationWorkspace, n::Int, L::Int, depth::Int
)::DirectedSchreierSimsScratch
    total_targets = @inbounds workspace.target_offsets[depth]
    ss = if isempty(workspace.schreier_sims)
        s = DirectedSchreierSimsScratch()
        push!(workspace.schreier_sims, s)
        s
    else
        @inbounds workspace.schreier_sims[1]
    end
    schreier_sims_prepare!(ss, n, L, total_targets)
    @inbounds for d in 1:L
        ts = workspace.target_offsets[d + 1] - workspace.target_offsets[d]
        ss.target_starts[d] = workspace.first_target_starts[d]
        ss.target_sizes[d] = ts
        b = workspace.first_path[d]
        ss.schreier_gen[(d - 1) * n + b] = Int32(-1)
        ss.schreier_prev[(d - 1) * n + b] = Int32(b)
        ss.orbit_pts[workspace.target_offsets[d] + 1] = Int32(b)
        ss.orbit_len[d] = Int32(1)
    end
    return ss
end

@noinline function schreier_sims_finalize_order!(
    ss::DirectedSchreierSimsScratch,
    workspace::DirectedCanonicalizationWorkspace,
    n::Int,
    L::Int,
)::Int
    d_max = 0
    @inbounds for d in L:-1:1
        if Int(ss.orbit_len[d]) < ss.target_sizes[d]
            d_max = d
            break
        end
    end
    @inbounds for d in (d_max + 1):L
        orbit_size = ss.target_sizes[d]
        workspace.order_factors[d] = orbit_size
        order, overflowed = Base.mul_with_overflow(workspace.automorphism_order, orbit_size)
        workspace.automorphism_order = order
        workspace.order_overflowed |= overflowed
    end
    if iszero(d_max) && workspace.recording
        while ss.unioned_above > 1
            ss.unioned_above -= 1
            schreier_sims_union_level_orbits!(ss, workspace, n, ss.unioned_above)
        end
    end
    return d_max
end

# Runs the Schreier-Sims targeted experimental walk phase at the first leaf (`depth == L + 1`),
# keeping the active prefix on the refinement stack so walks never redundantly unwind/redescend.
function directed_run_schreier_sims!(
    refine!::R, workspace::DirectedCanonicalizationWorkspace, graph::G, depth::Int
)::Int where {R,G}
    L = depth - 1
    n = graph.num_vertices
    ss = schreier_sims_init_from_first_leaf!(workspace, n, L, depth)

    h = ss.sift_perm
    if !workspace.known_twin_free
        @inbounds for d in 1:L
            b = workspace.first_path[d]
            base = workspace.target_offsets[d]
            ts = ss.target_sizes[d]
            for idx in 1:ts
                w = workspace.target_members[base + idx]
                w == b && continue
                directed_twins(refine!, graph, b, w) || continue
                for x in 1:n
                    h[x] = Int32(x)
                end
                h[b] = Int32(w)
                h[w] = Int32(b)
                schreier_sims_sift_permutation_and_add!(
                    ss, workspace.first_path, workspace.target_offsets, n, L, h, d
                )
            end
        end
    end

    bottom_up = @inbounds (ss.target_sizes[1] <= 4 || (L >= 4 && ss.target_sizes[2] <= 4))
    cur_prefix = depth
    max_walks = min(max(6 * L, 48), 512)
    max_fails = L >= 16 ? 12 : 6
    total_walks = 0
    consecutive_fails = 0
    d0 = bottom_up ? L : 1
    first_path = workspace.first_path
    first_codes = workspace.first_codes
    t_offsets = workspace.target_offsets
    t_members = workspace.target_members

    while total_walks < max_walks && consecutive_fails < max_fails
        d0, w0, w0_idx = schreier_sims_pick_walk_target!(ss, workspace, n, L, d0, bottom_up)
        iszero(d0) && break
        base0 = @inbounds t_offsets[d0]

        total_walks += 1

        if cur_prefix > d0
            directed_restore_parent!(refine!, workspace, d0 + 1)
            cur_prefix = d0
        elseif cur_prefix < d0
            @inbounds for d in cur_prefix:(d0 - 1)
                workspace.current_path[d] = first_path[d]
                directed_walk_step!(refine!, workspace, graph, d + 1, ss.target_starts[d])
            end
            cur_prefix = d0
        end

        reached = d0
        ok = true
        same_code_leaf = true
        @inbounds begin
            workspace.current_path[d0] = w0
            code, is_disc = directed_walk_step!(
                refine!, workspace, graph, d0 + 1, ss.target_starts[d0]
            )
            reached = d0 + 1
            if code != first_codes[d0 + 1]
                ss.dead[base0 + w0_idx] = UInt8(1)
                if d0 == L && is_disc
                    same_code_leaf = false
                else
                    ok = false
                end
            elseif is_disc != (d0 == L)
                ss.dead[base0 + w0_idx] = UInt8(1)
                ok = false
            end
        end
        if ok
            @inbounds for d in (d0 + 1):L
                tstart = ss.target_starts[d]
                sz = directed_walk_cell_size(refine!, tstart)
                if sz != ss.target_sizes[d]
                    ok = false
                    break
                end
                k = Int(mod(schreier_sims_rand!(ss), UInt64(sz))) + 1
                v = directed_walk_pick_member(refine!, tstart, k)
                workspace.current_path[d] = v
                code, is_disc = directed_walk_step!(
                    refine!, workspace, graph, d + 1, tstart
                )
                reached = d + 1
                if code != first_codes[d + 1]
                    if d == L && is_disc
                        same_code_leaf = false
                    else
                        ok = false
                        break
                    end
                elseif is_disc != (d == L)
                    ok = false
                    break
                end
            end
        end

        found_new = false
        if ok
            directed_leaf_inverse!(refine!, workspace, n, depth)
            if same_code_leaf && directed_walk_is_automorphism(
                refine!, workspace, graph, n, workspace.first_inverse_mapping
            )
                found_new = schreier_sims_accept_automorphism!(
                    ss, workspace, n, L, d0, workspace.first_inverse_mapping
                )
            else
                found_new = schreier_sims_walk_leaf_match_or_store!(
                    ss, refine!, workspace, graph, n, L, d0
                )
            end
        end

        reached > d0 && directed_restore_parent!(refine!, workspace, d0 + 1)

        all_sat, consecutive_fails, d0 = schreier_sims_post_walk!(
            ss, workspace, n, L, d0, w0, w0_idx, found_new, consecutive_fails, bottom_up
        )
        all_sat && break
    end

    d_max = schreier_sims_finalize_order!(ss, workspace, n, L)
    if iszero(d_max)
        workspace.ss_active = true
        workspace.ss_unwinding = true
        workspace.ss_unwind_to = 0
        return 0
    end

    if cur_prefix > d_max
        directed_restore_parent!(refine!, workspace, d_max + 1)
    elseif cur_prefix < d_max
        @inbounds for d in cur_prefix:(d_max - 1)
            workspace.current_path[d] = first_path[d]
            directed_walk_step!(refine!, workspace, graph, d + 1, ss.target_starts[d])
        end
    end
    workspace.ss_active = true
    workspace.ss_unwinding = true
    workspace.ss_unwind_to = d_max
    return d_max
end

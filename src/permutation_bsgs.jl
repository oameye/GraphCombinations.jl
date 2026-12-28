# --- Certified Permutation Base and Strong Generating Set (BSGS) ---

const _BSGS_ROOT_SENTINEL = typemax(Int32)

"""
    PermutationBSGS

Certified base and strong generating set (BSGS) for a finite permutation group acting on `1:n`,
with CSR sparse strong generators, flat Schreier trees, and optional `Z_2` sign character
tracking.

Construct with [`bsgs`](@ref) from an [`AutomorphismGroup`](@ref) or directly from generators.
Query with `in`, [`group_order`](@ref), [`base_points`](@ref), [`orbit`](@ref),
[`orbits`](@ref), [`stabilizer`](@ref), [`setwise_pair_stabilizer`](@ref), `rand`, `rand!`,
and [`project_invariant`](@ref).
"""
struct PermutationBSGS
    n::Int
    base::Vector{Int32}
    order::BigInt
    gen_offsets::Vector{Int}
    gen_domain::Vector{Int32}
    gen_images::Vector{Int32}
    inv_offsets::Vector{Int}
    inv_domain::Vector{Int32}
    inv_images::Vector{Int32}
    gen_next::Vector{Int32}
    level_head::Vector{Int32}
    schreier_gen::Vector{Int32}
    schreier_prev::Vector{Int32}
    orbit_offsets::Vector{Int}
    orbit_pts::Vector{Int32}
    has_character::Bool
    gen_sign::Vector{Int8}
    schreier_sign::Vector{Int8}
    vanishes::Bool
end

function Base.show(io::IO, G::PermutationBSGS)
    print(io, "PermutationBSGS(n=", G.n, ", order=", G.order, ", base_len=", length(G.base))
    if G.has_character
        print(io, ", signed=true")
        G.vanishes && print(io, ", vanishes=true")
    end
    print(io, ")")
    return nothing
end

# --- CSR sparse permutation evaluation and composition ---

@inline function _csr_eval(
    offsets::Vector{Int},
    domain::Vector{Int32},
    images::Vector{Int32},
    n::Int,
    gen_id::Int,
    point::Int,
)::Int
    @inbounds lo = offsets[gen_id]
    @inbounds hi = offsets[gen_id + 1] - 1
    lo > hi && return point
    if hi - lo + 1 == n
        @inbounds return Int(images[lo + point - 1])
    end
    pt32 = Int32(point)
    @inbounds if pt32 < domain[lo] || pt32 > domain[hi]
        return point
    end
    if hi - lo <= 12
        @inbounds for idx in lo:hi
            dom_pt = domain[idx]
            dom_pt == pt32 && return Int(images[idx])
            dom_pt > pt32 && return point
        end
        return point
    end
    while lo <= hi
        mid = (lo + hi) >>> 1
        @inbounds dom_pt = domain[mid]
        if dom_pt == pt32
            @inbounds return Int(images[mid])
        elseif dom_pt < pt32
            lo = mid + 1
        else
            hi = mid - 1
        end
    end
    return point
end

@inline function _csr_eval_signed(
    gen_offsets::Vector{Int},
    gen_domain::Vector{Int32},
    gen_images::Vector{Int32},
    inv_offsets::Vector{Int},
    inv_domain::Vector{Int32},
    inv_images::Vector{Int32},
    n::Int,
    step::Int,
    point::Int,
)::Int
    if step > 0
        return _csr_eval(gen_offsets, gen_domain, gen_images, n, step, point)
    else
        return _csr_eval(inv_offsets, inv_domain, inv_images, n, -step, point)
    end
end

@inline function _csr_eval_word(
    gen_offsets::Vector{Int},
    gen_domain::Vector{Int32},
    gen_images::Vector{Int32},
    inv_offsets::Vector{Int},
    inv_domain::Vector{Int32},
    inv_images::Vector{Int32},
    n::Int,
    word_ids::Vector{Int32},
    wlen::Int,
    point::Int,
)::Int
    cur = point
    @inbounds for idx in 1:wlen
        cur = _csr_eval_signed(
            gen_offsets,
            gen_domain,
            gen_images,
            inv_offsets,
            inv_domain,
            inv_images,
            n,
            Int(word_ids[idx]),
            cur,
        )
    end
    return cur
end

# Replaces `perm` with `perm * g` where `(perm * g)[x] = g[perm[x]]`.
function _csr_apply_right!(
    perm::Vector{Int32},
    offsets::Vector{Int},
    domain::Vector{Int32},
    images::Vector{Int32},
    n::Int,
    gen_id::Int,
)::Nothing
    @inbounds lo = offsets[gen_id]
    @inbounds hi = offsets[gen_id + 1] - 1
    lo > hi && return nothing
    if hi - lo + 1 == n
        @inbounds for v in 1:n
            perm[v] = images[lo + Int(perm[v]) - 1]
        end
        return nothing
    end
    @inbounds for v in 1:n
        perm[v] = Int32(_csr_eval(offsets, domain, images, n, gen_id, Int(perm[v])))
    end
    return nothing
end

function _csr_apply_word_right!(
    perm::Vector{Int32},
    gen_offsets::Vector{Int},
    gen_domain::Vector{Int32},
    gen_images::Vector{Int32},
    inv_offsets::Vector{Int},
    inv_domain::Vector{Int32},
    inv_images::Vector{Int32},
    n::Int,
    word_ids::Vector{Int32},
    wlen::Int,
)::Nothing
    @inbounds for idx in 1:wlen
        step = Int(word_ids[idx])
        if step > 0
            _csr_apply_right!(perm, gen_offsets, gen_domain, gen_images, n, step)
        else
            _csr_apply_right!(perm, inv_offsets, inv_domain, inv_images, n, -step)
        end
    end
    return nothing
end

# Replaces `out` with `g * out` where `(g * out)[x] = out[g[x]]`, touching only `supp(g)`.
function _csr_apply_left!(
    out::Vector{Int},
    tmp::Vector{Int},
    offsets::Vector{Int},
    domain::Vector{Int32},
    images::Vector{Int32},
    gen_id::Int,
)::Nothing
    @inbounds lo = offsets[gen_id]
    @inbounds hi = offsets[gen_id + 1] - 1
    supp = hi - lo + 1
    supp <= 0 && return nothing
    if supp == 2
        @inbounds a = Int(domain[lo])
        @inbounds b = Int(domain[lo + 1])
        @inbounds out[a], out[b] = out[b], out[a]
        return nothing
    end
    @inbounds for idx in 1:supp
        tmp[idx] = out[Int(images[lo + idx - 1])]
    end
    @inbounds for idx in 1:supp
        out[Int(domain[lo + idx - 1])] = tmp[idx]
    end
    return nothing
end

function _csr_apply_left_i32!(
    out::Vector{Int32},
    tmp::Vector{Int32},
    offsets::Vector{Int},
    domain::Vector{Int32},
    images::Vector{Int32},
    gen_id::Int,
)::Nothing
    @inbounds lo = offsets[gen_id]
    @inbounds hi = offsets[gen_id + 1] - 1
    supp = hi - lo + 1
    supp <= 0 && return nothing
    if supp == 2
        @inbounds a = Int(domain[lo])
        @inbounds b = Int(domain[lo + 1])
        @inbounds out[a], out[b] = out[b], out[a]
        return nothing
    end
    @inbounds for idx in 1:supp
        tmp[idx] = out[Int(images[lo + idx - 1])]
    end
    @inbounds for idx in 1:supp
        out[Int(domain[lo + idx - 1])] = tmp[idx]
    end
    return nothing
end

# --- Internal SplitMix64 PRNG (zero global mutable state) ---

@inline function _bsgs_next_u64(state::UInt64)::Tuple{UInt64,UInt64}
    next_state = state + UInt64(0x9e3779b97f4a7c15)
    z = (next_state ⊻ (next_state >> 30)) * UInt64(0xbf58476d1ce4e5b9)
    z = (z ⊻ (z >> 27)) * UInt64(0x94d049bb133111eb)
    return next_state, z ⊻ (z >> 31)
end

# --- Mutable BSGS Builder ---

mutable struct _BSGSBuilder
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

function _BSGSBuilder(n::Int, has_character::Bool)
    nonbase = Vector{Int32}(undef, n)
    sift_p = Vector{Int32}(undef, n)
    sift_i = Vector{Int32}(undef, n)
    @inbounds for v in 1:n
        v32 = Int32(v)
        nonbase[v] = v32
        sift_p[v] = v32
        sift_i[v] = v32
    end
    return _BSGSBuilder(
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

@inline function _builder_rand!(builder::_BSGSBuilder)::UInt64
    state, val = _bsgs_next_u64(builder.rng_state)
    builder.rng_state = state
    return val
end

@inline _builder_num_gens(builder::_BSGSBuilder)::Int = length(builder.gen_offsets) - 1
@inline _builder_num_levels(builder::_BSGSBuilder)::Int = length(builder.base)

@inline function _shallow_depth_limit(orbit_len::Int)::Int
    clamped = orbit_len < 2 ? 2 : orbit_len
    bits = 64 - leading_zeros(UInt64(clamped - 1))
    return 2 * bits + 4
end

function _builder_add_level!(builder::_BSGSBuilder, base_pt::Int)::Int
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
    @inbounds builder.schreier_gen[old_len + base_pt] = _BSGS_ROOT_SENTINEL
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

function _builder_store_perm!(builder::_BSGSBuilder, perm::Vector{Int32}, sgn::Int8)::Int
    n = builder.n
    inv_buf = builder.inv_buf
    gen_dom = builder.gen_domain
    gen_img = builder.gen_images
    inv_dom = builder.inv_domain
    inv_img = builder.inv_images
    supp_mask = UInt64(0)
    @inbounds for v in 1:n
        img = Int(perm[v])
        inv_buf[img] = Int32(v)
        if img != v
            push!(gen_dom, Int32(v))
            push!(gen_img, Int32(img))
            supp_mask |= UInt64(1) << (v & 63)
        end
    end
    push!(builder.gen_offsets, length(gen_dom) + 1)
    @inbounds for y in 1:n
        pre = Int(inv_buf[y])
        if pre != y
            push!(inv_dom, Int32(y))
            push!(inv_img, Int32(pre))
        end
    end
    push!(builder.inv_offsets, length(inv_dom) + 1)
    push!(builder.gen_next, Int32(0))
    push!(builder.gen_supp_mask, supp_mask)
    if builder.has_character
        push!(builder.gen_sign, sgn)
    end
    return _builder_num_gens(builder)
end

function _builder_insert_gen_at_level!(
    builder::_BSGSBuilder, lvl::Int, perm::Vector{Int32}, sgn::Int8
)::Int
    gen_id = _builder_store_perm!(builder, perm, sgn)
    @inbounds builder.gen_next[gen_id] = builder.level_head[lvl]
    @inbounds builder.level_head[lvl] = Int32(gen_id)
    return gen_id
end

# Rebuilds level `lvl`'s Schreier tree from scratch by BFS over all generators at levels `lvl:L`.
function _builder_rebuild_schreier_level!(builder::_BSGSBuilder, lvl::Int)::Int
    n = builder.n
    L = _builder_num_levels(builder)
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
    @inbounds for v in 1:n
        sgen[off + v] = Int32(0)
        sprev[off + v] = Int32(0)
        sdepth[off + v] = Int32(0)
        smask[off + v] = UInt64(0)
        has_char && (ssign[off + v] = Int8(0))
    end
    @inbounds sgen[off + base_pt] = _BSGS_ROOT_SENTINEL
    @inbounds sprev[off + base_pt] = Int32(base_pt)
    @inbounds sdepth[off + base_pt] = Int32(0)
    @inbounds smask[off + base_pt] = UInt64(0)
    has_char && (@inbounds ssign[off + base_pt] = Int8(1))

    orb = builder.orbit_lists[lvl]
    empty!(orb)
    push!(orb, Int32(base_pt))

    goff = builder.gen_offsets
    gdom = builder.gen_domain
    gimg = builder.gen_images
    ioff = builder.inv_offsets
    idom = builder.inv_domain
    iimg = builder.inv_images
    lhead = builder.level_head
    gnext = builder.gen_next

    qpos = 1
    max_depth = 0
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
                v = _csr_eval(goff, gdom, gimg, n, gen_id, u)
                if iszero(sgen[off + v])
                    sgen[off + v] = Int32(gen_id)
                    sprev[off + v] = Int32(u)
                    depth_v = depth_u + 1
                    sdepth[off + v] = Int32(depth_v)
                    smask[off + v] = mask_u | gm
                    depth_v > max_depth && (max_depth = depth_v)
                    has_char && (ssign[off + v] = Int8(sgn_u * gs))
                    push!(orb, Int32(v))
                end
                v2 = _csr_eval(ioff, idom, iimg, n, gen_id, u)
                if iszero(sgen[off + v2])
                    sgen[off + v2] = Int32(-gen_id)
                    sprev[off + v2] = Int32(u)
                    depth_v = depth_u + 1
                    sdepth[off + v2] = Int32(depth_v)
                    smask[off + v2] = mask_u | gm
                    depth_v > max_depth && (max_depth = depth_v)
                    has_char && (ssign[off + v2] = Int8(sgn_u * gs))
                    push!(orb, Int32(v2))
                end
                gen_id = Int(gnext[gen_id])
            end
        end
    end
    return max_depth
end

# Materializes the coset representative `u_v` (mapping `base[lvl] -> target_pt`) into `perm`.
function _builder_coset_rep!(
    perm::Vector{Int32}, builder::_BSGSBuilder, lvl::Int, target_pt::Int
)::Int8
    n = builder.n
    off = (lvl - 1) * n
    base_pt = Int(@inbounds builder.base[lvl])
    @inbounds for v in 1:n
        perm[v] = Int32(v)
    end
    target_pt == base_pt && return Int8(1)
    sgen = builder.schreier_gen
    sprev = builder.schreier_prev
    tmp = builder.tmp_i32
    goff = builder.gen_offsets
    gdom = builder.gen_domain
    gimg = builder.gen_images
    ioff = builder.inv_offsets
    idom = builder.inv_domain
    iimg = builder.inv_images
    cur = target_pt
    @inbounds while cur != base_pt
        step = Int(sgen[off + cur])
        if step > 0
            _csr_apply_left_i32!(perm, tmp, goff, gdom, gimg, step)
        else
            _csr_apply_left_i32!(perm, tmp, ioff, idom, iimg, -step)
        end
        cur = Int(sprev[off + cur])
    end
    return if builder.has_character
        (@inbounds builder.schreier_sign[off + target_pt])
    else
        Int8(1)
    end
end

# Inserts shortcut generators at `lvl` whenever the Schreier tree depth exceeds the bound.
function _builder_enforce_shallow_tree!(
    builder::_BSGSBuilder, lvl::Int, max_depth::Int
)::Nothing
    orb = builder.orbit_lists[lvl]
    limit = _shallow_depth_limit(length(orb))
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
        sgn = _builder_coset_rep!(shortcut_perm, builder, lvl, mid_v)
        _builder_insert_gen_at_level!(builder, lvl, shortcut_perm, sgn)
        cur_max = _builder_rebuild_schreier_level!(builder, lvl)
        limit = _shallow_depth_limit(length(orb))
    end
    return nothing
end

# Incrementally extends level `lvl`'s Schreier tree with newly added generator `new_gen`.
function _builder_extend_schreier_level!(builder::_BSGSBuilder, lvl::Int, new_gen::Int)::Int
    n = builder.n
    L = _builder_num_levels(builder)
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
    gsign = builder.gen_sign
    gmask = builder.gen_supp_mask
    lhead = builder.level_head
    gnext = builder.gen_next
    new_sgn = has_char ? (@inbounds gsign[new_gen]) : Int8(1)
    new_mask = @inbounds gmask[new_gen]
    max_depth = 0

    @inbounds for idx in 1:old_len
        u = Int(orb[idx])
        depth_u = Int(sdepth[off + u])
        depth_u > max_depth && (max_depth = depth_u)
        mask_u = smask[off + u]
        sgn_u = has_char ? ssign[off + u] : Int8(1)
        v = _csr_eval(goff, gdom, gimg, n, new_gen, u)
        if iszero(sgen[off + v])
            sgen[off + v] = Int32(new_gen)
            sprev[off + v] = Int32(u)
            depth_v = depth_u + 1
            sdepth[off + v] = Int32(depth_v)
            smask[off + v] = mask_u | new_mask
            depth_v > max_depth && (max_depth = depth_v)
            has_char && (ssign[off + v] = Int8(sgn_u * new_sgn))
            push!(orb, Int32(v))
        end
        v2 = _csr_eval(ioff, idom, iimg, n, new_gen, u)
        if iszero(sgen[off + v2])
            sgen[off + v2] = Int32(-new_gen)
            sprev[off + v2] = Int32(u)
            depth_v = depth_u + 1
            sdepth[off + v2] = Int32(depth_v)
            smask[off + v2] = mask_u | new_mask
            depth_v > max_depth && (max_depth = depth_v)
            has_char && (ssign[off + v2] = Int8(sgn_u * new_sgn))
            push!(orb, Int32(v2))
        end
    end
    qpos = old_len + 1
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
                v = _csr_eval(goff, gdom, gimg, n, gen_id, u)
                if iszero(sgen[off + v])
                    sgen[off + v] = Int32(gen_id)
                    sprev[off + v] = Int32(u)
                    depth_v = depth_u + 1
                    sdepth[off + v] = Int32(depth_v)
                    smask[off + v] = mask_u | gm
                    depth_v > max_depth && (max_depth = depth_v)
                    has_char && (ssign[off + v] = Int8(sgn_u * gs))
                    push!(orb, Int32(v))
                end
                v2 = _csr_eval(ioff, idom, iimg, n, gen_id, u)
                if iszero(sgen[off + v2])
                    sgen[off + v2] = Int32(-gen_id)
                    sprev[off + v2] = Int32(u)
                    depth_v = depth_u + 1
                    sdepth[off + v2] = Int32(depth_v)
                    smask[off + v2] = mask_u | gm
                    depth_v > max_depth && (max_depth = depth_v)
                    has_char && (ssign[off + v2] = Int8(sgn_u * gs))
                    push!(orb, Int32(v2))
                end
                gen_id = Int(gnext[gen_id])
            end
        end
    end
    return max_depth
end

# Propagates a newly added strong generator at `added_level` into Schreier trees `added_level:-1:1`.
function _builder_propagate_generator!(
    builder::_BSGSBuilder, added_level::Int, new_gen::Int
)::Nothing
    @inbounds for lvl in added_level:-1:1
        max_depth = _builder_extend_schreier_level!(builder, lvl, new_gen)
        if max_depth > _shallow_depth_limit(length(builder.orbit_lists[lvl]))
            _builder_enforce_shallow_tree!(builder, lvl, max_depth)
        end
    end
    return nothing
end

@inline function _builder_append_inv_coset!(
    builder::_BSGSBuilder, off::Int, target_pt::Int, base_pt::Int, wlen::Int
)::Int
    sgen = builder.schreier_gen
    sprev = builder.schreier_prev
    word_ids = builder.word_ids
    cur = target_pt
    @inbounds while cur != base_pt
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

@inline function _first_moved_point(perm::Vector{Int32}, n::Int)::Int
    @inbounds for v in 1:n
        Int(perm[v]) != v && return v
    end
    return 0
end

# Point-lazy sift of a full permutation `perm` (mutated if added) with sign `sgn`.
# Returns the level at which a new strong generator was added, or `0` if `perm` sifted cleanly.
function _builder_sift_perm_and_add!(
    builder::_BSGSBuilder, perm::Vector{Int32}, sgn::Int8, start_level::Int=1
)::Int
    n = builder.n
    L = _builder_num_levels(builder)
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
        img = _csr_eval_word(
            goff, gdom, gimg, ioff, idom, iimg, n, word_ids, wlen, Int(perm[base_pt])
        )
        img == base_pt && continue
        off = (lvl - 1) * n
        if iszero(sgen[off + img])
            wlen > 0 && _csr_apply_word_right!(
                perm, goff, gdom, gimg, ioff, idom, iimg, n, word_ids, wlen
            )
            gen_id = _builder_insert_gen_at_level!(builder, lvl, perm, cur_sgn)
            _builder_propagate_generator!(builder, lvl, gen_id)
            return lvl
        end
        has_char && (cur_sgn = Int8(cur_sgn * ssign[off + img]))
        wlen = _builder_append_inv_coset!(builder, off, img, base_pt, wlen)
        if wlen >= 512
            _csr_apply_word_right!(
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
            img = _csr_eval_word(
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

    wlen > 0 &&
        _csr_apply_word_right!(perm, goff, gdom, gimg, ioff, idom, iimg, n, word_ids, wlen)
    new_lvl = _builder_add_level!(builder, moved_pt)
    gen_id = _builder_insert_gen_at_level!(builder, new_lvl, perm, cur_sgn)
    _builder_propagate_generator!(builder, new_lvl, gen_id)
    return new_lvl
end

# Replaces `(perm, inv_perm)` with `(perm * s, s^{-1} * inv_perm)` in `O(|supp(s)|)` time,
# recording each distinct modified `perm` index once in `touched[1:ntouched]`.
@inline function _csr_apply_right_sparse!(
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

@inline function _reset_sift_perm!(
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

# Sparse-state sift of `builder.word_ids[1:wlen]` with sign `sgn`, starting at `start_level`.
# Uses `(sift_perm, sift_inv, sift_touched, sift_stamp)` so each generator step takes
# `O(|supp(step)|)` with zero dynamic resizing and every base-point lookup is `O(1)`.
function _builder_sift_word_and_add!(
    builder::_BSGSBuilder, wlen::Int, sgn::Int8, start_level::Int
)::Int
    n = builder.n
    L = _builder_num_levels(builder)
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
        step = Int(word_ids[idx])
        if step > 0
            ntouched = _csr_apply_right_sparse!(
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
                step,
            )
        else
            ntouched = _csr_apply_right_sparse!(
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

    @inbounds for lvl in start_level:L
        base_pt = Int(builder.base[lvl])
        img = Int(perm[base_pt])
        img == base_pt && continue
        off = (lvl - 1) * n
        if iszero(sgen[off + img])
            gen_id = _builder_insert_gen_at_level!(builder, lvl, perm, cur_sgn)
            _reset_sift_perm!(perm, inv_perm, touched, ntouched)
            _builder_propagate_generator!(builder, lvl, gen_id)
            return lvl
        end
        has_char && (cur_sgn = Int8(cur_sgn * ssign[off + img]))
        cur = img
        while cur != base_pt
            step = -Int(sgen[off + cur])
            if step > 0
                ntouched = _csr_apply_right_sparse!(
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
                    step,
                )
            else
                ntouched = _csr_apply_right_sparse!(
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
        _reset_sift_perm!(perm, inv_perm, touched, ntouched)
        if has_char && cur_sgn == Int8(-1)
            builder.vanishes = true
        end
        return 0
    end

    new_lvl = _builder_add_level!(builder, moved_pt)
    gen_id = _builder_insert_gen_at_level!(builder, new_lvl, perm, cur_sgn)
    _reset_sift_perm!(perm, inv_perm, touched, ntouched)
    _builder_propagate_generator!(builder, new_lvl, gen_id)
    return new_lvl
end

function _builder_order(builder::_BSGSBuilder)::BigInt
    ord = BigInt(1)
    for orb in builder.orbit_lists
        ord *= length(orb)
    end
    return ord
end

# Loads the Schreier generator word `u_pt * step * u_{pt^step}^{-1}` into `builder.word_ids`.
# Returns `(wlen, word_sign)` or `(0, Int8(1))` if it cancels trivially.
function _builder_load_schreier_word!(
    builder::_BSGSBuilder, lvl::Int, pt::Int, step::Int
)::Tuple{Int,Int8}
    n = builder.n
    off = (lvl - 1) * n
    base_pt = Int(@inbounds builder.base[lvl])
    sgen = builder.schreier_gen
    sprev = builder.schreier_prev
    rev_buf = builder.rev_buf

    img = _csr_eval_signed(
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
    wlen = _builder_append_inv_coset!(builder, off, img, base_pt, wlen)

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
function _builder_build_h_orbit_tree!(
    builder::_BSGSBuilder, lvl::Int
)::Tuple{Vector{Int32},Vector{Int},Int}
    n = builder.n
    L = _builder_num_levels(builder)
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

    @inbounds for v in 1:n
        sgen[off + v] = Int32(0)
        sprev[off + v] = Int32(0)
        sdepth[off + v] = Int32(0)
        smask[off + v] = UInt64(0)
        has_char && (ssign[off + v] = Int8(0))
    end
    @inbounds sgen[off + base_pt] = _BSGS_ROOT_SENTINEL
    @inbounds sprev[off + base_pt] = Int32(base_pt)
    @inbounds sdepth[off + base_pt] = Int32(0)
    @inbounds smask[off + base_pt] = UInt64(0)
    has_char && (@inbounds ssign[off + base_pt] = Int8(1))

    orb = builder.orbit_lists[lvl]
    empty!(orb)
    push!(orb, Int32(base_pt))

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
                    _csr_eval(goff, gdom, gimg, n, gen_id, u)
                else
                    _csr_eval(ioff, idom, iimg, n, gen_id, u)
                end
                iszero(sgen[off + v]) || continue
                sgen[off + v] = iszero(dir) ? Int32(gen_id) : Int32(-gen_id)
                sprev[off + v] = Int32(u)
                depth_v = depth_u + 1
                sdepth[off + v] = Int32(depth_v)
                smask[off + v] = mask_u | gm
                depth_v > max_depth && (max_depth = depth_v)
                has_char && (ssign[off + v] = Int8(sgn_u * gs))
                push!(orb, Int32(v))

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
                            hv = _csr_eval(goff, gdom, gimg, n, hg, hu)
                            if iszero(sgen[off + hv])
                                sgen[off + hv] = Int32(hg)
                                sprev[off + hv] = Int32(hu)
                                dv = d_hu + 1
                                sdepth[off + hv] = Int32(dv)
                                smask[off + hv] = m_hu | hgm
                                dv > max_depth && (max_depth = dv)
                                has_char && (ssign[off + hv] = Int8(s_hu * hgs))
                                push!(orb, Int32(hv))
                                bp = Int(base_pos[hv])
                                if !iszero(bp) && (iszero(best_bp) || bp < best_bp)
                                    best_bp = bp
                                    best_rep = hv
                                end
                            end
                            hv2 = _csr_eval(ioff, idom, iimg, n, hg, hu)
                            if iszero(sgen[off + hv2])
                                sgen[off + hv2] = Int32(-hg)
                                sprev[off + hv2] = Int32(hu)
                                dv = d_hu + 1
                                sdepth[off + hv2] = Int32(dv)
                                smask[off + hv2] = m_hu | hgm
                                dv > max_depth && (max_depth = dv)
                                has_char && (ssign[off + hv2] = Int8(s_hu * hgs))
                                push!(orb, Int32(hv2))
                                bp = Int(base_pos[hv2])
                                if !iszero(bp) && (iszero(best_bp) || bp < best_bp)
                                    best_bp = bp
                                    best_rep = hv2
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
function _builder_prune_level_gens!(builder::_BSGSBuilder, lvl::Int)::Nothing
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
            if !iszero(sg) && sg != Int(_BSGS_ROOT_SENTINEL)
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

# Deterministic Sims Verify + Schreier closure (also verifies `Z_2` character consistency).
# Verifies levels bottom-up (`L:-1:1`). At each level `lvl` where `H = G^(lvl+1)` is already
# certified, builds an `H`-orbit-first Schreier tree and checks:
#   (I)  Schreier generators `u_pt * g * u_{pt^g}^{-1}` for `g` in `S_lvl` (level `lvl` only),
#   (II) Stabilizer conjugates `t_i * y * t_i^{-1}` for `y` in `H_{γ_i}` (one rep per `H`-orbit).
function _builder_deterministic_closure!(builder::_BSGSBuilder)::Nothing
    n = builder.n
    lvl = _builder_num_levels(builder)
    @inbounds while lvl >= 1
        L = _builder_num_levels(builder)
        orb = builder.orbit_lists[lvl]
        if length(orb) <= 1
            lvl -= 1
            continue
        end
        added = 0
        off = (lvl - 1) * n

        if lvl == L
            # Bottom level: `H = {1}`, check all `(pt, g)` for `g` in `S_lvl`.
            v_idx = 1
            while v_idx <= length(orb) && iszero(added)
                pt = Int(orb[v_idx])
                v_idx += 1
                gen_id = Int(builder.level_head[lvl])
                while !iszero(gen_id)
                    wlen, w_sgn = _builder_load_schreier_word!(builder, lvl, pt, gen_id)
                    if wlen > 0
                        added = _builder_sift_word_and_add!(builder, wlen, w_sgn, lvl + 1)
                        !iszero(added) && break
                    elseif builder.has_character && w_sgn == Int8(-1)
                        builder.vanishes = true
                    end
                    gen_id = Int(builder.gen_next[gen_id])
                end
            end
            if !iszero(added)
                lvl = max(added, _builder_num_levels(builder))
            else
                lvl -= 1
            end
            continue
        end

        # Build `H`-orbit-first Schreier tree for level `lvl`.
        orbit_reps, orbit_sizes, max_depth = _builder_build_h_orbit_tree!(builder, lvl)
        orb = builder.orbit_lists[lvl]

        # Check (I): Schreier generators for `g` in `S_lvl` (level `lvl` only).
        v_idx = 1
        while v_idx <= length(orb) && iszero(added)
            pt = Int(orb[v_idx])
            v_idx += 1
            gen_id = Int(builder.level_head[lvl])
            while !iszero(gen_id)
                wlen, w_sgn = _builder_load_schreier_word!(builder, lvl, pt, gen_id)
                if wlen > 0
                    added = _builder_sift_word_and_add!(builder, wlen, w_sgn, lvl + 1)
                    !iszero(added) && break
                elseif builder.has_character && w_sgn == Int8(-1)
                    builder.vanishes = true
                end
                gen_id = Int(builder.gen_next[gen_id])
            end
        end

        # Check (II): For each non-trivial `H`-orbit `O_i` (`i >= 2`), verify either:
        #   - via base swap (`u_{γ_i} * H_{γ_i} * u_{γ_i}^{-1} ⊆ H`) when `γ_i` is already
        #     at or near `lvl + 1`, OR
        #   - directly over `pt in O_i` when `|O_i|` is small or `γ_i` is far down the base.
        if iszero(added)
            h_orb_off = 2 # `orb[1]` is `base[lvl]`, `O_i` occupies `orb[h_orb_off : h_orb_off + osz - 1]`
            for oi in 2:length(orbit_reps)
                gamma = Int(orbit_reps[oi])
                osz = orbit_sizes[oi]
                o_start = h_orb_off
                o_end = h_orb_off + osz - 1
                h_orb_off = o_end + 1

                use_swap = false
                p = 0
                if osz > 1
                    L_cur = _builder_num_levels(builder)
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
                        _builder_swap_adjacent!(builder, j)
                    end
                    smask = builder.schreier_mask[off + gamma]
                    L_cur = _builder_num_levels(builder)
                    for k in (lvl + 2):L_cur
                        gen_id = Int(builder.level_head[k])
                        while !iszero(gen_id)
                            if !iszero(smask & builder.gen_supp_mask[gen_id])
                                wlen, w_sgn = _builder_load_schreier_word!(
                                    builder, lvl, gamma, gen_id
                                )
                                if wlen > 0
                                    added = _builder_sift_word_and_add!(
                                        builder, wlen, w_sgn, lvl + 1
                                    )
                                    !iszero(added) && break
                                elseif builder.has_character && w_sgn == Int8(-1)
                                    builder.vanishes = true
                                end
                            end
                            gen_id = Int(builder.gen_next[gen_id])
                        end
                        !iszero(added) && break
                    end
                else
                    L_cur = _builder_num_levels(builder)
                    for idx in o_start:o_end
                        pt = Int(orb[idx])
                        smask = builder.schreier_mask[off + pt]
                        for k in (lvl + 1):L_cur
                            gen_id = Int(builder.level_head[k])
                            while !iszero(gen_id)
                                if !iszero(smask & builder.gen_supp_mask[gen_id])
                                    wlen, w_sgn = _builder_load_schreier_word!(
                                        builder, lvl, pt, gen_id
                                    )
                                    if wlen > 0
                                        added = _builder_sift_word_and_add!(
                                            builder, wlen, w_sgn, lvl + 1
                                        )
                                        !iszero(added) && break
                                    elseif builder.has_character && w_sgn == Int8(-1)
                                        builder.vanishes = true
                                    end
                                end
                                gen_id = Int(builder.gen_next[gen_id])
                            end
                            !iszero(added) && break
                        end
                        !iszero(added) && break
                    end
                end
                !iszero(added) && break
            end
        end

        if !iszero(added)
            lvl = max(added, _builder_num_levels(builder))
        else
            if max_depth > _shallow_depth_limit(length(orb))
                _builder_enforce_shallow_tree!(builder, lvl, max_depth)
            end
            _builder_prune_level_gens!(builder, lvl)
            lvl -= 1
        end
    end
    return nothing
end

# Bounded random Schreier + Product Replacement warm-start for deterministic `bsgs`.
# Runs sparse random Schreier closure first to keep strong generators sparse, then draws
# bounded PRA words to catch any remaining generators before exact deterministic verification.
function _builder_random_warmstart!(
    builder::_BSGSBuilder, init_perms::Vector{Vector{Int32}}, init_signs::Vector{Int8}
)::Nothing
    isempty(init_perms) && return nothing
    n = builder.n
    batch_budget = max(64, 4 * n)
    for _ in 1:16
        _builder_random_schreier_batch!(builder, batch_budget) || break
    end
    n >= 16 || return nothing

    num_init = length(init_perms)
    bag_size = clamp(2 * num_init, 10, 32)
    bag = Vector{Vector{Int32}}(undef, bag_size)
    bag_sgn = Vector{Int8}(undef, bag_size)
    for idx in 1:bag_size
        src = mod1(idx, num_init)
        bag[idx] = copy(init_perms[src])
        bag_sgn[idx] = builder.has_character ? init_signs[src] : Int8(1)
    end
    work = Vector{Int32}(undef, n)

    warmup = 2 * bag_size
    @inbounds for _ in 1:warmup
        i = Int(mod(_builder_rand!(builder), UInt64(bag_size))) + 1
        j = Int(mod(_builder_rand!(builder), UInt64(bag_size - 1))) + 1
        j >= i && (j += 1)
        bi = bag[i]
        bj = bag[j]
        if iszero(_builder_rand!(builder) & UInt64(1))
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
    end

    stale_rounds = 0
    while stale_rounds < 2
        progress = false
        @inbounds for _ in 1:16
            i = Int(mod(_builder_rand!(builder), UInt64(bag_size))) + 1
            j = Int(mod(_builder_rand!(builder), UInt64(bag_size - 1))) + 1
            j >= i && (j += 1)
            bi = bag[i]
            bj = bag[j]
            if iszero(_builder_rand!(builder) & UInt64(1))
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
            added = _builder_sift_perm_and_add!(builder, work, bag_sgn[i], 1)
            if !iszero(added)
                progress = true
            end
        end
        if progress
            _builder_random_schreier_batch!(builder, batch_budget)
            stale_rounds = 0
        else
            stale_rounds += 1
        end
    end
    return nothing
end

# Verifies `Z_2` character consistency on a complete BSGS by checking all Schreier words.
function _builder_verify_character!(builder::_BSGSBuilder)::Nothing
    (!builder.has_character || builder.vanishes) && return nothing
    n = builder.n
    L = _builder_num_levels(builder)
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
                        wlen, w_sgn = _builder_load_schreier_word!(builder, lvl, pt, gen_id)
                        if wlen > 0
                            _builder_sift_word_and_add!(builder, wlen, w_sgn, lvl + 1)
                            builder.vanishes && return nothing
                        elseif w_sgn == Int8(-1)
                            builder.vanishes = true
                            return nothing
                        end
                    end
                    gen_id = Int(builder.gen_next[gen_id])
                end
            end
        end
    end
    return nothing
end

# Random Schreier generator closure batch (for known-order Las Vegas path).
function _builder_random_schreier_batch!(builder::_BSGSBuilder, max_sifts::Int)::Bool
    L = _builder_num_levels(builder)
    L <= 1 && return false
    added_any = false
    sifts = 0
    @inbounds while sifts < max_sifts
        L = _builder_num_levels(builder)
        made_progress = false
        for lvl in (L - 1):-1:1
            orb = builder.orbit_lists[lvl]
            ol = length(orb)
            ol >= 2 || continue
            trials = min(ol - 1, 3)
            for _ in 1:trials
                sifts >= max_sifts && return added_any
                sifts += 1
                v_idx = Int(mod(_builder_rand!(builder), UInt64(ol - 1))) + 2
                pt = Int(orb[v_idx])

                # Pick a random generator from levels `lvl:L`.
                gen_chosen = 0
                k0 = lvl + Int(mod(_builder_rand!(builder), UInt64(L - lvl + 1)))
                for offset in 0:(L - lvl)
                    k = lvl + mod(k0 - lvl + offset, L - lvl + 1)
                    head = Int(builder.level_head[k])
                    if !iszero(head)
                        hops = Int(_builder_rand!(builder) & UInt64(3))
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

                wlen, w_sgn = _builder_load_schreier_word!(builder, lvl, pt, gen_chosen)
                if wlen > 0
                    added = _builder_sift_word_and_add!(builder, wlen, w_sgn, lvl + 1)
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
function _builder_known_order_closure!(
    builder::_BSGSBuilder,
    init_perms::Vector{Vector{Int32}},
    init_signs::Vector{Int8},
    target_order::BigInt,
)::Nothing
    cur_order = _builder_order(builder)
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

    # Initialize Product Replacement bag.
    bag_size = max(10, 2 * num_init)
    bag = Vector{Vector{Int32}}(undef, bag_size)
    bag_sgn = Vector{Int8}(undef, bag_size)
    for idx in 1:bag_size
        src = mod1(idx, num_init)
        bag[idx] = copy(init_perms[src])
        bag_sgn[idx] = builder.has_character ? init_signs[src] : Int8(1)
    end
    work = Vector{Int32}(undef, n)

    # Warm up the PRA bag.
    warmup = 4 * bag_size
    @inbounds for _ in 1:warmup
        i = Int(mod(_builder_rand!(builder), UInt64(bag_size))) + 1
        j = Int(mod(_builder_rand!(builder), UInt64(bag_size - 1))) + 1
        j >= i && (j += 1)
        bi = bag[i]
        bj = bag[j]
        if iszero(_builder_rand!(builder) & UInt64(1))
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
    end

    stale_rounds = 0
    while cur_order < target_order && stale_rounds < 8
        progress = _builder_random_schreier_batch!(builder, 64)
        cur_order = _builder_order(builder)
        cur_order >= target_order && break

        # Draw PRA elements and sift into the partial BSGS.
        @inbounds for _ in 1:32
            i = Int(mod(_builder_rand!(builder), UInt64(bag_size))) + 1
            j = Int(mod(_builder_rand!(builder), UInt64(bag_size - 1))) + 1
            j >= i && (j += 1)
            bi = bag[i]
            bj = bag[j]
            if iszero(_builder_rand!(builder) & UInt64(1))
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
            added = _builder_sift_perm_and_add!(builder, work, bag_sgn[i], 1)
            if !iszero(added)
                progress = true
                cur_order = _builder_order(builder)
                cur_order >= target_order && break
            end
        end
        stale_rounds = progress ? 0 : stale_rounds + 1
    end

    if cur_order < target_order
        _builder_deterministic_closure!(builder)
        cur_order = _builder_order(builder)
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

function _builder_freeze(builder::_BSGSBuilder)::PermutationBSGS
    L = _builder_num_levels(builder)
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
        _builder_order(builder),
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

function _validate_and_convert_perm(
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

function _bsgs_build(
    n::Int,
    gens::AbstractVector{<:AbstractVector{<:Integer}},
    known_order::Union{Nothing,BigInt},
    signs::Union{Nothing,AbstractVector{<:Integer}},
)::PermutationBSGS
    n >= 0 || throw(ArgumentError("bsgs: degree n must be non-negative, got $n"))
    if known_order !== nothing && known_order < 1
        throw(ArgumentError("bsgs: known_order must be positive, got $known_order"))
    end
    has_char = signs !== nothing
    if has_char && length(signs) != length(gens)
        throw(
            ArgumentError(
                "bsgs: signs length $(length(signs)) must match generators length $(length(gens))",
            ),
        )
    end

    builder = _BSGSBuilder(n, has_char)
    seen = Vector{Bool}(undef, n)
    init_perms = Vector{Vector{Int32}}()
    init_signs = Int8[]
    init_first_moved = Int[]

    for idx in eachindex(gens)
        perm = _validate_and_convert_perm(gens[idx], n, seen)
        sgn = if has_char
            sv = Int(signs[idx])
            (sv == 1 || sv == -1) ||
                throw(ArgumentError("bsgs: generator signs must be +1 or -1, got $sv"))
            Int8(sv)
        else
            Int8(1)
        end
        fm = _first_moved_point(perm, n)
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
        _builder_sift_perm_and_add!(builder, work, init_signs[idx], 1)
    end

    if known_order !== nothing
        _builder_known_order_closure!(builder, init_perms, init_signs, known_order)
        has_char && _builder_verify_character!(builder)
        return _builder_freeze(builder)
    else
        _builder_random_warmstart!(builder, init_perms, init_signs)
        _builder_deterministic_closure!(builder)
        return _builder_prune_and_freeze(builder)
    end
end

"""
    bsgs(G::AutomorphismGroup) -> PermutationBSGS
    bsgs(n::Integer, gens; known_order=nothing, signs=nothing) -> PermutationBSGS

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
    return _bsgs_build(n, generators(G), group_order(G), nothing)
end

function bsgs(
    n::Integer,
    gens::AbstractVector{<:AbstractVector{<:Integer}};
    known_order::Union{Nothing,Integer}=nothing,
    signs::Union{Nothing,AbstractVector{<:Integer}}=nothing,
)::PermutationBSGS
    known_ord = known_order === nothing ? nothing : BigInt(known_order)
    return _bsgs_build(Int(n), gens, known_ord, signs)
end

# --- Core queries ---

group_order(G::PermutationBSGS)::BigInt = G.order
function group_order(::Type{Int}, G::PermutationBSGS)::Int
    G.order > typemax(Int) && throw(OverflowError("the group order does not fit in an Int"))
    return Int(G.order)
end

has_trivial_automorphisms(G::PermutationBSGS)::Bool = isone(G.order)

"""
    base_points(G::PermutationBSGS) -> Vector{Int}

Return the base points of the BSGS `G`.
"""
function base_points(G::PermutationBSGS)::Vector{Int}
    return Int[Int(b) for b in G.base]
end

# Point-lazy sift testing membership of `p` in `G` and returning `(in_group, sign)`.
function _sift_membership_sign(
    p::AbstractVector{<:Integer}, G::PermutationBSGS, start_level::Int=1
)::Tuple{Bool,Int8}
    n = G.n
    length(p) == n || return false, Int8(0)
    L = length(G.base)
    goff = G.gen_offsets
    gdom = G.gen_domain
    gimg = G.gen_images
    ioff = G.inv_offsets
    idom = G.inv_domain
    iimg = G.inv_images
    sgen = G.schreier_gen
    sprev = G.schreier_prev
    ssign = G.schreier_sign
    has_char = G.has_character

    word_ids = Int32[]
    wlen = 0
    sgn = Int8(1)

    @inbounds for lvl in start_level:L
        base_pt = Int(G.base[lvl])
        pv = Int(p[base_pt])
        (1 <= pv <= n) || return false, Int8(0)
        img = _csr_eval_word(goff, gdom, gimg, ioff, idom, iimg, n, word_ids, wlen, pv)
        img == base_pt && continue
        off = (lvl - 1) * n
        iszero(sgen[off + img]) && return false, Int8(0)
        has_char && (sgn = Int8(sgn * ssign[off + img]))
        cur = img
        while cur != base_pt
            step = -sgen[off + cur]
            if wlen > 0 && word_ids[wlen] == -step
                wlen -= 1
            else
                wlen += 1
                if wlen > length(word_ids)
                    push!(word_ids, step)
                else
                    word_ids[wlen] = step
                end
            end
            cur = Int(sprev[off + cur])
        end
    end

    @inbounds for v in 1:n
        pv = Int(p[v])
        (1 <= pv <= n) || return false, Int8(0)
        img = _csr_eval_word(goff, gdom, gimg, ioff, idom, iimg, n, word_ids, wlen, pv)
        img == v || return false, Int8(0)
    end
    return true, G.vanishes ? Int8(0) : sgn
end

function Base.in(p::AbstractVector{<:Integer}, G::PermutationBSGS)::Bool
    ok, _ = _sift_membership_sign(p, G, 1)
    return ok
end

"""
    orbit(G::PermutationBSGS, v::Integer) -> Vector{Int}

Return the sorted orbit of point `v` under the permutation group `G`.
"""
function orbit(G::PermutationBSGS, v::Integer)::Vector{Int}
    n = G.n
    v_int = Int(v)
    (1 <= v_int <= n) || throw(BoundsError(1:n, v_int))
    L = length(G.base)
    if L >= 1 && Int(@inbounds G.base[1]) == v_int
        lo = @inbounds G.orbit_offsets[1]
        hi = @inbounds G.orbit_offsets[2] - 1
        res = Vector{Int}(undef, hi - lo + 1)
        @inbounds for idx in lo:hi
            res[idx - lo + 1] = Int(G.orbit_pts[idx])
        end
        sort!(res)
        return res
    end
    num_gens = length(G.gen_offsets) - 1
    num_gens == 0 && return Int[v_int]

    visited = falses(n)
    queue = Int[v_int]
    visited[v_int] = true
    goff = G.gen_offsets
    gdom = G.gen_domain
    gimg = G.gen_images
    qpos = 1
    @inbounds while qpos <= length(queue)
        u = queue[qpos]
        qpos += 1
        for gen_id in 1:num_gens
            w = _csr_eval(goff, gdom, gimg, n, gen_id, u)
            if !visited[w]
                visited[w] = true
                push!(queue, w)
            end
        end
    end
    sort!(queue)
    return queue
end

function orbits(G::PermutationBSGS)::Vector{Int}
    n = G.n
    parent = collect(1:n)
    gdom = G.gen_domain
    gimg = G.gen_images
    @inbounds for idx in eachindex(gdom)
        a = _find_root(parent, Int(gdom[idx]))
        b = _find_root(parent, Int(gimg[idx]))
        if a != b
            parent[max(a, b)] = min(a, b)
        end
    end
    @inbounds for v in 1:n
        parent[v] = _find_root(parent, v)
    end
    return parent
end

# --- Base change, stabilizers, and setwise pair stabilizer ---

function _bsgs_trivial(n::Int, has_character::Bool, vanishes::Bool)::PermutationBSGS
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
function _bsgs_drop_prefix(G::PermutationBSGS, start_lvl::Int)::PermutationBSGS
    L = length(G.base)
    start_lvl > L && return _bsgs_trivial(G.n, G.has_character, G.vanishes)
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
            if iszero(sg) || sg == _BSGS_ROOT_SENTINEL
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
function _bsgs_coset_rep(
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
        step = Int(G.schreier_gen[off + cur])
        if step > 0
            _csr_apply_left_i32!(perm, tmp, G.gen_offsets, G.gen_domain, G.gen_images, step)
        else
            _csr_apply_left_i32!(
                perm, tmp, G.inv_offsets, G.inv_domain, G.inv_images, -step
            )
        end
        cur = Int(G.schreier_prev[off + cur])
    end
    sgn = G.has_character ? (@inbounds G.schreier_sign[off + target_pt]) : Int8(1)
    return perm, sgn
end

# Conjugates the entire BSGS `G` by `conj_perm` (an element of `G`):
# replaces `base[j] -> conj_perm[base[j]]` and every generator `g -> conj_perm^{-1} * g * conj_perm`.
function _bsgs_conjugate(G::PermutationBSGS, conj_perm::Vector{Int32})::PermutationBSGS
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
        for v in 1:n
            img = Int(dense[v])
            inv_dense[img] = Int32(v)
            if img != v
                push!(new_gen_domain, Int32(v))
                push!(new_gen_images, Int32(img))
            end
        end
        push!(new_gen_offsets, length(new_gen_domain) + 1)
        for y in 1:n
            pre = Int(inv_dense[y])
            if pre != y
                push!(new_inv_domain, Int32(y))
                push!(new_inv_images, Int32(pre))
            end
        end
        push!(new_inv_offsets, length(new_inv_domain) + 1)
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

# Converts a frozen `PermutationBSGS` back into a mutable `_BSGSBuilder` for base-change edits.
function _bsgs_to_builder(G::PermutationBSGS)::_BSGSBuilder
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
    return _BSGSBuilder(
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
function _builder_swap_adjacent!(builder::_BSGSBuilder, i::Int)::Nothing
    n = builder.n
    L = _builder_num_levels(builder)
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
    max_d1 = _builder_rebuild_schreier_level!(builder, i)
    _builder_enforce_shallow_tree!(builder, i, max_d1)
    new_size1 = length(builder.orbit_lists[i])

    # Orbit-Stabilizer exact target for the new level `i + 1` orbit Δ'_{i+1} = orbit(G^(i)_{b2}, b1).
    target_size2 = div(old_size1 * old_size2, new_size1)

    # Start level `i + 1` with generators from levels `(i + 2):L` (which fix both b1 and b2).
    max_d2 = _builder_rebuild_schreier_level!(builder, i + 1)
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
                y = _csr_eval_signed(goff, gdom, gimg, ioff, idom, iimg, n, step, y)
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
                step = Int(old_sgen1[cur])
                if step > 0
                    _csr_apply_left_i32!(cand_perm, tmp, goff, gdom, gimg, step)
                else
                    _csr_apply_left_i32!(cand_perm, tmp, ioff, idom, iimg, -step)
                end
                cur = Int(old_sprev1[cur])
            end
            # Apply `w_y` on the left (walk up old level `i + 1` from `y` to `b2`).
            cur = y
            while cur != b2
                step = Int(old_sgen2[cur])
                if step > 0
                    _csr_apply_left_i32!(cand_perm, tmp, goff, gdom, gimg, step)
                else
                    _csr_apply_left_i32!(cand_perm, tmp, ioff, idom, iimg, -step)
                end
                cur = Int(old_sprev2[cur])
            end

            h_sgn = has_char ? Int8(old_ssign2[y] * old_ssign1[x]) : Int8(1)
            _builder_insert_gen_at_level!(builder, i + 1, cand_perm, h_sgn)
            max_d2 = _builder_rebuild_schreier_level!(builder, i + 1)
            cur_size2 = length(builder.orbit_lists[i + 1])
        end
    end
    _builder_enforce_shallow_tree!(builder, i + 1, max_d2)
    _builder_prune_level_gens!(builder, i)
    _builder_prune_level_gens!(builder, i + 1)
    return nothing
end

# Removes redundant base levels of orbit size 1 from a `_BSGSBuilder` and freezes it.
function _builder_prune_and_freeze(builder::_BSGSBuilder)::PermutationBSGS
    n = builder.n
    L = _builder_num_levels(builder)
    keep_levels = Int[]
    for lvl in 1:L
        if length(builder.orbit_lists[lvl]) > 1
            push!(keep_levels, lvl)
        end
    end
    isempty(keep_levels) && return _bsgs_trivial(n, builder.has_character, builder.vanishes)
    if length(keep_levels) == L
        return _builder_freeze(builder)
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
    for lvl in L:-1:1
        pos = findfirst(==(lvl), keep_levels)
        if pos !== nothing
            cur_k = pos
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
function _bsgs_rebase_single_first(G::PermutationBSGS, v::Int)::PermutationBSGS
    n = G.n
    L = length(G.base)
    L == 0 && return G
    Int(@inbounds G.base[1]) == v && return G

    # Fast path 1: `v` is in the level-1 orbit -> one O(L*n) conjugation puts `v` at `base[1]`!
    if !iszero(@inbounds G.schreier_gen[v])
        conj_perm, _ = _bsgs_coset_rep(G, 1, v)
        return _bsgs_conjugate(G, conj_perm)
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
                conj_perm, _ = _bsgs_coset_rep(G, lvl, v)
                work_G = _bsgs_conjugate(G, conj_perm)
                hit_lvl = lvl
                break
            end
        end
    end

    builder = _bsgs_to_builder(work_G)
    if iszero(hit_lvl)
        # `v` is moved by `G` (checked by caller) but not in any basic orbit; append as
        # redundant base point at `L + 1` and bubble it left to position 1.
        hit_lvl = _builder_add_level!(builder, v)
    end
    for pos in (hit_lvl - 1):-1:1
        _builder_swap_adjacent!(builder, pos)
    end
    return _builder_prune_and_freeze(builder)
end

# Draws an exact uniform random element of `G` and its `Z_2` sign into `perm` using SplitMix64.
function _bsgs_sample_i32!(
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
        state, r = _bsgs_next_u64(state)
        pt = Int(G.orbit_pts[lo + Int(mod(r, UInt64(ol)))])
        base_pt = Int(G.base[lvl])
        pt == base_pt && continue
        off = (lvl - 1) * n
        has_char && (sgn = Int8(sgn * ssign[off + pt]))
        cur = pt
        while cur != base_pt
            step = Int(sgen[off + cur])
            if step > 0
                _csr_apply_left_i32!(perm, tmp, goff, gdom, gimg, step)
            else
                _csr_apply_left_i32!(perm, tmp, ioff, idom, iimg, -step)
            end
            cur = Int(sprev[off + cur])
        end
    end
    return state, sgn
end

# Known-order Las Vegas base change placing `prefix` at the front of the base (for long prefixes
# or canonical increasing base `1:n`), drawing exact uniform random elements directly from `G`.
function _bsgs_rebase_las_vegas(
    G::PermutationBSGS, prefix::AbstractVector{<:Integer}
)::PermutationBSGS
    n = G.n
    L = length(G.base)
    L == 0 && return G

    builder = _BSGSBuilder(n, G.has_character)
    builder.vanishes = G.vanishes
    in_prefix = falses(n)
    for p in prefix
        pi = Int(p)
        if 1 <= pi <= n && !in_prefix[pi]
            in_prefix[pi] = true
            _builder_add_level!(builder, pi)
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
        _builder_sift_perm_and_add!(builder, perm, sgn, 1)
    end

    target_order = G.order
    cur_order = _builder_order(builder)
    rng_state = UInt64(0x6a09e667f3bcc909) ⊻ (UInt64(n) << 13) ⊻ UInt64(L)
    stale_rounds = 0
    while cur_order < target_order && stale_rounds < 8
        progress = _builder_random_schreier_batch!(builder, 64)
        cur_order = _builder_order(builder)
        cur_order >= target_order && break
        for _ in 1:48
            rng_state, sgn = _bsgs_sample_i32!(perm, tmp, G, rng_state)
            added = _builder_sift_perm_and_add!(builder, perm, sgn, 1)
            if !iszero(added)
                progress = true
                cur_order = _builder_order(builder)
                cur_order >= target_order && break
            end
        end
        stale_rounds = progress ? 0 : stale_rounds + 1
    end
    if cur_order < target_order
        _builder_deterministic_closure!(builder)
    end
    return _builder_prune_and_freeze(builder)
end

@inline function _point_is_moved(G::PermutationBSGS, v::Int)::Bool
    num_gens = length(G.gen_offsets) - 1
    goff = G.gen_offsets
    gdom = G.gen_domain
    gimg = G.gen_images
    n = G.n
    @inbounds for gen_id in 1:num_gens
        _csr_eval(goff, gdom, gimg, n, gen_id, v) != v && return true
    end
    return false
end

"""
    stabilizer(G::PermutationBSGS, v::Integer) -> PermutationBSGS
    stabilizer(G::PermutationBSGS, pts::AbstractVector{<:Integer}) -> PermutationBSGS

Return the pointwise stabilizer of `v` (or of every point in `pts`) in `G` as a certified
[`PermutationBSGS`](@ref).
"""
function stabilizer(G::PermutationBSGS, v::Integer)::PermutationBSGS
    n = G.n
    v_int = Int(v)
    (1 <= v_int <= n) || throw(BoundsError(1:n, v_int))
    isempty(G.base) && return G
    if Int(@inbounds G.base[1]) == v_int
        return _bsgs_drop_prefix(G, 2)
    end
    _point_is_moved(G, v_int) || return G
    rebased = _bsgs_rebase_single_first(G, v_int)
    return _bsgs_drop_prefix(rebased, 2)
end

function stabilizer(G::PermutationBSGS, pts::AbstractVector{<:Integer})::PermutationBSGS
    n = G.n
    isempty(pts) && return G
    dedup = Int[]
    seen = falses(n)
    for p in pts
        pi = Int(p)
        (1 <= pi <= n) || throw(BoundsError(1:n, pi))
        if !seen[pi]
            seen[pi] = true
            push!(dedup, pi)
        end
    end
    isempty(G.base) && return G
    if length(dedup) <= 4 || length(G.base) <= 8
        cur = G
        for pi in dedup
            cur = stabilizer(cur, pi)
            isempty(cur.base) && return cur
        end
        return cur
    end
    rebased = _bsgs_rebase_las_vegas(G, dedup)
    # Drop all leading base points that belong to `dedup`.
    drop_until = 1
    while drop_until <= length(rebased.base) &&
          seen[Int(@inbounds rebased.base[drop_until])]
        drop_until += 1
    end
    return _bsgs_drop_prefix(rebased, drop_until)
end

# Prepends a single order-2 top level with base point `u`, orbit `[u, v]`, and swapping
# generator `swap_perm` (with sign `swap_sgn`) directly above `sub_G` (which fixes `u` and `v`).
function _bsgs_prepend_pair_swap(
    sub_G::PermutationBSGS, u::Int, v::Int, swap_perm::Vector{Int32}, swap_sgn::Int8
)::PermutationBSGS
    n = sub_G.n
    sub_L = length(sub_G.base)
    new_L = sub_L + 1
    has_char = sub_G.has_character

    new_base = Vector{Int32}(undef, new_L)
    @inbounds new_base[1] = Int32(u)
    @inbounds for lvl in 1:sub_L
        new_base[lvl + 1] = sub_G.base[lvl]
    end

    # Append `swap_perm` as the newest CSR generator (id = sub_num_gens + 1).
    new_gen_offsets = copy(sub_G.gen_offsets)
    new_gen_domain = copy(sub_G.gen_domain)
    new_gen_images = copy(sub_G.gen_images)
    new_inv_offsets = copy(sub_G.inv_offsets)
    new_inv_domain = copy(sub_G.inv_domain)
    new_inv_images = copy(sub_G.inv_images)
    inv_buf = Vector{Int32}(undef, n)
    @inbounds for x in 1:n
        img = Int(swap_perm[x])
        inv_buf[img] = Int32(x)
        if img != x
            push!(new_gen_domain, Int32(x))
            push!(new_gen_images, Int32(img))
        end
    end
    push!(new_gen_offsets, length(new_gen_domain) + 1)
    @inbounds for y in 1:n
        pre = Int(inv_buf[y])
        if pre != y
            push!(new_inv_domain, Int32(y))
            push!(new_inv_images, Int32(pre))
        end
    end
    push!(new_inv_offsets, length(new_inv_domain) + 1)
    swap_id = length(new_gen_offsets) - 1

    new_gen_next = copy(sub_G.gen_next)
    push!(new_gen_next, Int32(0))
    new_level_head = Vector{Int32}(undef, new_L)
    @inbounds new_level_head[1] = Int32(swap_id)
    @inbounds for lvl in 1:sub_L
        new_level_head[lvl + 1] = sub_G.level_head[lvl]
    end

    new_gen_sign = has_char ? vcat(sub_G.gen_sign, Int8[swap_sgn]) : Int8[]

    new_sgen = zeros(Int32, new_L * n)
    new_sprev = zeros(Int32, new_L * n)
    new_ssign = has_char ? zeros(Int8, new_L * n) : Int8[]
    @inbounds begin
        new_sgen[u] = _BSGS_ROOT_SENTINEL
        new_sprev[u] = Int32(u)
        new_sgen[v] = Int32(swap_id)
        new_sprev[v] = Int32(u)
        if has_char
            new_ssign[u] = Int8(1)
            new_ssign[v] = swap_sgn
        end
        if sub_L > 0
            copyto!(new_sgen, n + 1, sub_G.schreier_gen, 1, sub_L * n)
            copyto!(new_sprev, n + 1, sub_G.schreier_prev, 1, sub_L * n)
            if has_char
                copyto!(new_ssign, n + 1, sub_G.schreier_sign, 1, sub_L * n)
            end
        end
    end

    new_orb_offsets = Vector{Int}(undef, new_L + 1)
    @inbounds new_orb_offsets[1] = 1
    @inbounds for idx in 1:(sub_L + 1)
        new_orb_offsets[idx + 1] = sub_G.orbit_offsets[idx] + 2
    end
    new_orb_pts = Vector{Int32}(undef, length(sub_G.orbit_pts) + 2)
    @inbounds new_orb_pts[1] = Int32(u)
    @inbounds new_orb_pts[2] = Int32(v)
    @inbounds if !isempty(sub_G.orbit_pts)
        copyto!(new_orb_pts, 3, sub_G.orbit_pts, 1, length(sub_G.orbit_pts))
    end

    return PermutationBSGS(
        n,
        new_base,
        sub_G.order * 2,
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
        sub_G.vanishes,
    )
end

"""
    setwise_pair_stabilizer(G::PermutationBSGS, u::Integer, v::Integer) -> PermutationBSGS

Return the setwise stabilizer `G_{\\{u, v\\}} = {g in G : {g(u), g(v)} = {u, v}}` as a
certified [`PermutationBSGS`](@ref).
"""
function setwise_pair_stabilizer(
    G::PermutationBSGS, u::Integer, v::Integer
)::PermutationBSGS
    n = G.n
    u_int = Int(u)
    v_int = Int(v)
    (1 <= u_int <= n) || throw(BoundsError(1:n, u_int))
    (1 <= v_int <= n) || throw(BoundsError(1:n, v_int))
    u_int == v_int && return stabilizer(G, u_int)
    isempty(G.base) && return G

    if !_point_is_moved(G, u_int)
        return stabilizer(G, v_int)
    end

    G_u_first = _bsgs_rebase_single_first(G, u_int)
    G_u = _bsgs_drop_prefix(G_u_first, 2)

    # O(1) orbit lookup: can any element of `G` map `u -> v`?
    if iszero(@inbounds G_u_first.schreier_gen[v_int])
        return stabilizer(G_u, v_int)
    end

    # `c in G` satisfies `c(u) = v`. We seek `h in G_u` with `h(v) = c^{-1}(u)`.
    c_perm, c_sgn = _bsgs_coset_rep(G_u_first, 1, v_int)
    y = 0
    @inbounds for x in 1:n
        if Int(c_perm[x]) == u_int
            y = x
            break
        end
    end

    if y == v_int
        G_uv = stabilizer(G_u, v_int)
        return _bsgs_prepend_pair_swap(G_uv, u_int, v_int, c_perm, c_sgn)
    end

    _point_is_moved(G_u, v_int) || return G_u
    G_u_rebased = _bsgs_rebase_single_first(G_u, v_int)
    G_uv = _bsgs_drop_prefix(G_u_rebased, 2)

    # O(1) orbit lookup in `G_u`: can any element of `G_u` map `v -> y`?
    if iszero(@inbounds G_u_rebased.schreier_gen[y])
        return G_uv
    end

    h_perm, h_sgn = _bsgs_coset_rep(G_u_rebased, 1, y)
    swap_perm = Vector{Int32}(undef, n)
    @inbounds for x in 1:n
        swap_perm[x] = c_perm[Int(h_perm[x])]
    end
    swap_sgn = G.has_character ? Int8(h_sgn * c_sgn) : Int8(1)
    return _bsgs_prepend_pair_swap(G_uv, u_int, v_int, swap_perm, swap_sgn)
end

# Checks whether `G` has strictly increasing base points where every point before `base[lvl]`
# is fixed by every generator at levels `lvl:L`.
function _is_canonical_increasing_base(G::PermutationBSGS)::Bool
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
function _bsgs_rebase_increasing(G::PermutationBSGS)::PermutationBSGS
    _is_canonical_increasing_base(G) && return G
    return _bsgs_rebase_las_vegas(G, 1:(G.n))
end

# --- Exact uniform random sampling along the stabilizer chain ---

@inline function _csr_apply_right_int!(
    out::Vector{Int},
    offsets::Vector{Int},
    domain::Vector{Int32},
    images::Vector{Int32},
    n::Int,
    gen_id::Int,
)::Nothing
    @inbounds lo = offsets[gen_id]
    @inbounds hi = offsets[gen_id + 1] - 1
    lo > hi && return nothing
    if hi - lo + 1 == n
        @inbounds for v in 1:n
            out[v] = Int(images[lo + out[v] - 1])
        end
        return nothing
    end
    @inbounds for v in 1:n
        out[v] = _csr_eval(offsets, domain, images, n, gen_id, out[v])
    end
    return nothing
end

# Replaces `out` with `u_1^{-1} * ... * u_L^{-1} = (u_L * ... * u_1)^{-1}`, where each
# coset representative `u_lvl` is sampled uniformly and independently along the stabilizer chain.
# Since inversion is a bijection on `G`, `out` is uniformly distributed on `G` with 0 B allocations.
function _bsgs_rand_perm!(
    out::Vector{Int}, G::PermutationBSGS, pick_fn::F
)::Vector{Int} where {F}
    n = G.n
    length(out) == n || throw(
        DimensionMismatch(
            "rand!: output buffer length $(length(out)) does not match group degree $n"
        ),
    )
    @inbounds for v in 1:n
        out[v] = v
    end
    L = length(G.base)
    L == 0 && return out

    goff = G.gen_offsets
    gdom = G.gen_domain
    gimg = G.gen_images
    ioff = G.inv_offsets
    idom = G.inv_domain
    iimg = G.inv_images
    sgen = G.schreier_gen
    sprev = G.schreier_prev

    @inbounds for lvl in 1:L
        lo = G.orbit_offsets[lvl]
        hi = G.orbit_offsets[lvl + 1] - 1
        ol = hi - lo + 1
        choice = pick_fn(ol)::Int
        pt = Int(G.orbit_pts[lo + choice - 1])
        base_pt = Int(G.base[lvl])
        pt == base_pt && continue
        off = (lvl - 1) * n
        cur = pt
        while cur != base_pt
            step = Int(sgen[off + cur])
            if step > 0
                _csr_apply_right_int!(out, ioff, idom, iimg, n, step)
            else
                _csr_apply_right_int!(out, goff, gdom, gimg, n, -step)
            end
            cur = Int(sprev[off + cur])
        end
    end
    return out
end

function Base.rand(G::PermutationBSGS)::Vector{Int}
    out = Vector{Int}(undef, G.n)
    return _bsgs_rand_perm!(out, G, k -> Base.rand(1:k))
end

# --- Differentiable Reynolds orbit-averaging projection ---

function _project_vector_by_orbits(orb::Vector{Int}, x::AbstractVector)
    n = length(orb)
    length(x) == n || throw(
        DimensionMismatch(
            "project_invariant: vector length $(length(x)) does not match group degree $n",
        ),
    )
    T = eltype(x)
    R = typeof(zero(T) / 1)
    n == 0 && return Vector{R}()

    sums = fill(zero(R), n)
    counts = zeros(Int, n)
    @inbounds for i in 1:n
        rep = orb[i]
        sums[rep] = sums[rep] + x[i]
        counts[rep] += 1
    end
    out = Vector{R}(undef, n)
    @inbounds for i in 1:n
        rep = orb[i]
        out[i] = sums[rep] / counts[rep]
    end
    return out
end

function _project_matrix_by_gens(
    n::Int, gens::AbstractVector{<:AbstractVector{<:Integer}}, M::AbstractMatrix
)
    (size(M, 1) == n && size(M, 2) == n) || throw(
        DimensionMismatch(
            "project_invariant: matrix size $(size(M)) does not match ($n, $n)"
        ),
    )
    T = eltype(M)
    R = typeof(zero(T) / 1)
    out = Matrix{R}(undef, n, n)
    n == 0 && return out
    if isempty(gens)
        @inbounds for j in 1:n, i in 1:n
            out[i, j] = M[i, j] / 1
        end
        return out
    end

    visited = falses(n, n)
    queue_u = Vector{Int}(undef, n * n)
    queue_v = Vector{Int}(undef, n * n)
    @inbounds for j0 in 1:n, i0 in 1:n
        visited[i0, j0] && continue
        visited[i0, j0] = true
        queue_u[1] = i0
        queue_v[1] = j0
        qhead = 1
        qtail = 1
        acc = zero(R) + M[i0, j0]
        while qhead <= qtail
            u = queue_u[qhead]
            v = queue_v[qhead]
            qhead += 1
            for g in gens
                gu = g[u]
                gv = g[v]
                if !visited[gu, gv]
                    visited[gu, gv] = true
                    qtail += 1
                    queue_u[qtail] = gu
                    queue_v[qtail] = gv
                    acc = acc + M[gu, gv]
                end
            end
        end
        avg = acc / qtail
        for idx in 1:qtail
            out[queue_u[idx], queue_v[idx]] = avg
        end
    end
    return out
end

function _bsgs_dense_generators(G::PermutationBSGS)::Vector{Vector{Int}}
    n = G.n
    num_gens = length(G.gen_offsets) - 1
    gens = Vector{Vector{Int}}(undef, num_gens)
    @inbounds for gen_id in 1:num_gens
        p = collect(1:n)
        lo = G.gen_offsets[gen_id]
        hi = G.gen_offsets[gen_id + 1] - 1
        for k in lo:hi
            p[Int(G.gen_domain[k])] = Int(G.gen_images[k])
        end
        gens[gen_id] = p
    end
    return gens
end

"""
    project_invariant(G::Union{AutomorphismGroup,PermutationBSGS}, x::AbstractVector)
    project_invariant(G::Union{AutomorphismGroup,PermutationBSGS}, M::AbstractMatrix)

Project a vector `x` onto the `G`-invariant vertex-orbit subspace, or an `n x n` matrix `M`
onto the `G`-invariant 2-orbit subspace, via exact Reynolds orbit averaging:

- `(P_G x)_i = mean_{j in orbit(G, i)} x_j`
- `(P_G M)_{i, j} = mean_{(u, v) in 2-orbit(G, (i, j))} M_{u, v}`

Preserves generic element types (including `Float64`, `ComplexF64`, and forward-mode dual
numbers).
"""
function project_invariant(G::AutomorphismGroup, x::AbstractVector)
    return _project_vector_by_orbits(orbits(G), x)
end

function project_invariant(G::PermutationBSGS, x::AbstractVector)
    return _project_vector_by_orbits(orbits(G), x)
end

function project_invariant(G::AutomorphismGroup, M::AbstractMatrix)
    return _project_matrix_by_gens(length(orbits(G)), generators(G), M)
end

function project_invariant(G::PermutationBSGS, M::AbstractMatrix)
    return _project_matrix_by_gens(G.n, _bsgs_dense_generators(G), M)
end

# --- Certified Permutation Base and Strong Generating Set (BSGS) ---

const BSGS_ROOT_SENTINEL = typemax(Int32)

"""
    PermutationBSGS

Certified base and strong generating set (BSGS) for a finite permutation group acting on `1:n`,
with CSR sparse strong generators, flat Schreier trees, and optional `Z_2` sign character
tracking.

Construct with [`bsgs`](@ref) from an [`AutomorphismGroup`](@ref) or directly from generators.
Query with `in`, [`group_order`](@ref), [`base_points`](@ref), [`orbit`](@ref),
[`orbits`](@ref), [`vertex_orbits`](@ref), [`generators`](@ref), [`sparse_generators`](@ref),
[`num_generators`](@ref), [`generator`](@ref), [`stabilizer`](@ref),
[`setwise_pair_stabilizer`](@ref), [`edge_stabilizer`](@ref), `rand`, `rand!`,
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

@inline function sparse_perm_eval(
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

@inline function sparse_perm_eval_signed(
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
        return sparse_perm_eval(gen_offsets, gen_domain, gen_images, n, step, point)
    else
        return sparse_perm_eval(inv_offsets, inv_domain, inv_images, n, -step, point)
    end
end

@inline function sparse_perm_eval_word(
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
        cur = sparse_perm_eval_signed(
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
@inline function sparse_perm_apply_right!(
    perm::Vector{T},
    offsets::Vector{Int},
    domain::Vector{Int32},
    images::Vector{Int32},
    n::Int,
    gen_id::Int,
)::Nothing where {T<:Integer}
    @inbounds lo = offsets[gen_id]
    @inbounds hi = offsets[gen_id + 1] - 1
    lo > hi && return nothing
    if hi - lo + 1 == n
        @inbounds for v in 1:n
            perm[v] = T(images[lo + Int(perm[v]) - 1])
        end
        return nothing
    end
    @inbounds for v in 1:n
        perm[v] = T(sparse_perm_eval(offsets, domain, images, n, gen_id, Int(perm[v])))
    end
    return nothing
end

function sparse_perm_apply_word_right!(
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
            sparse_perm_apply_right!(perm, gen_offsets, gen_domain, gen_images, n, step)
        else
            sparse_perm_apply_right!(perm, inv_offsets, inv_domain, inv_images, n, -step)
        end
    end
    return nothing
end

# Replaces `out` with `g * out` where `(g * out)[x] = out[g[x]]`, touching only `supp(g)`.
@inline function sparse_perm_apply_left!(
    out::Vector{T},
    tmp::Vector{T},
    offsets::Vector{Int},
    domain::Vector{Int32},
    images::Vector{Int32},
    gen_id::Int,
)::Nothing where {T<:Integer}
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

@inline function sparse_perm_apply_left_step!(
    out::Vector{T},
    tmp::Vector{T},
    gen_offsets::Vector{Int},
    gen_domain::Vector{Int32},
    gen_images::Vector{Int32},
    inv_offsets::Vector{Int},
    inv_domain::Vector{Int32},
    inv_images::Vector{Int32},
    step::Int,
)::Nothing where {T<:Integer}
    if step > 0
        sparse_perm_apply_left!(out, tmp, gen_offsets, gen_domain, gen_images, step)
    else
        sparse_perm_apply_left!(out, tmp, inv_offsets, inv_domain, inv_images, -step)
    end
    return nothing
end

# Appends sparse CSR representation of dense `perm` and its inverse to the given CSR arrays.
# Returns the 64-bit support hash mask of `perm`.
function sparse_perm_append_dense!(
    gen_offsets::Vector{Int},
    gen_domain::Vector{Int32},
    gen_images::Vector{Int32},
    inv_offsets::Vector{Int},
    inv_domain::Vector{Int32},
    inv_images::Vector{Int32},
    perm::Vector{Int32},
    inv_buf::Vector{Int32},
    n::Int,
)::UInt64
    supp_mask = UInt64(0)
    @inbounds for v in 1:n
        img = Int(perm[v])
        inv_buf[img] = Int32(v)
        if img != v
            push!(gen_domain, Int32(v))
            push!(gen_images, Int32(img))
            supp_mask |= UInt64(1) << (v & 63)
        end
    end
    push!(gen_offsets, length(gen_domain) + 1)
    @inbounds for y in 1:n
        pre = Int(inv_buf[y])
        if pre != y
            push!(inv_domain, Int32(y))
            push!(inv_images, Int32(pre))
        end
    end
    push!(inv_offsets, length(inv_domain) + 1)
    return supp_mask
end

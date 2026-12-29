# --- Canonicalization-independent CSR sparse permutation primitives ---

@inline function sparse_perm_eval_slice(
    domain::AbstractVector{Int32},
    images::AbstractVector{Int32},
    lo::Int,
    hi::Int,
    n::Int,
    point::Int,
)::Int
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
    return sparse_perm_eval_slice(domain, images, lo, hi, n, point)
end

"""
    SparsePermutation{V<:AbstractVector{Int32}} <: AbstractVector{Int}

Permutation of `1:n` stored by its moved points only.

`domain` holds the moved vertices in strictly increasing order, and `images[k]` is the image of
`domain[k]`. Fixed points are omitted, so indexing `p[v]` takes `O(log support_size(p))` time
and returns `v` when `v` is fixed.

See also [`support_size`](@ref), [`support_domain`](@ref), [`support_images`](@ref),
[`sparse_generators`](@ref).
"""
struct SparsePermutation{V<:AbstractVector{Int32}} <: AbstractVector{Int}
    n::Int
    domain::V
    images::V
end

Base.size(p::SparsePermutation) = (p.n,)
Base.IndexStyle(::Type{<:SparsePermutation}) = IndexLinear()

@inline function Base.getindex(p::SparsePermutation, i::Int)::Int
    @boundscheck checkbounds(p, i)
    return sparse_perm_eval_slice(p.domain, p.images, 1, length(p.domain), p.n, i)
end

"""
    support_size(p::SparsePermutation)

Return the number of vertices moved by `p`.
"""
@inline support_size(p::SparsePermutation)::Int = length(p.domain)

"""
    support_domain(p::SparsePermutation)

Return the sorted vector of vertices moved by `p` (as `Int32` indices).
"""
@inline support_domain(p::SparsePermutation) = p.domain

"""
    support_images(p::SparsePermutation)

Return the images of [`support_domain`](@ref)`(p)` under `p` (as `Int32` indices).
"""
@inline support_images(p::SparsePermutation) = p.images

function Base.copy(p::SparsePermutation)
    return SparsePermutation(p.n, collect(Int32, p.domain), collect(Int32, p.images))
end

function Base.:(==)(a::SparsePermutation, b::SparsePermutation)::Bool
    return a.n == b.n && a.domain == b.domain && a.images == b.images
end

function Base.invperm(p::SparsePermutation)::Vector{Int}
    n = p.n
    inv_p = Vector{Int}(undef, n)
    @inbounds for v in 1:n
        inv_p[v] = v
    end
    dom = p.domain
    img = p.images
    @inbounds for k in eachindex(dom)
        inv_p[Int(img[k])] = Int(dom[k])
    end
    return inv_p
end

"""
    SparseGeneratorList{V,V32,S} <: AbstractVector{SparsePermutation{S}}

Zero-allocation indexable list of [`SparsePermutation`](@ref) generators backed by flat CSR
buffers.

Returned by [`sparse_generators`](@ref) and [`generators`](@ref) for an
[`AutomorphismGroup`](@ref) or [`PermutationBSGS`](@ref).

See also [`sparse_generators`](@ref), [`generators`](@ref), [`generator`](@ref).
"""
struct SparseGeneratorList{
    V<:AbstractVector{Int},V32<:AbstractVector{Int32},S<:AbstractVector{Int32}
} <: AbstractVector{SparsePermutation{S}}
    num_vertices::Int
    offsets::V
    domain::V32
    images::V32
end

function SparseGeneratorList(
    num_vertices::Int, offsets::V, domain::V32, images::V32
) where {V<:AbstractVector{Int},V32<:AbstractVector{Int32}}
    S = typeof(view(domain, 1:0))
    return SparseGeneratorList{V,V32,S}(num_vertices, offsets, domain, images)
end

Base.size(list::SparseGeneratorList) = (max(length(list.offsets) - 1, 0),)
Base.IndexStyle(::Type{<:SparseGeneratorList}) = IndexLinear()

@inline function Base.getindex(list::SparseGeneratorList, k::Int)
    @boundscheck checkbounds(list, k)
    @inbounds lo = list.offsets[k]
    @inbounds hi = list.offsets[k + 1] - 1
    return SparsePermutation(
        list.num_vertices, view(list.domain, lo:hi), view(list.images, lo:hi)
    )
end

function partition_vertex_orbits(n::Int, orbs::AbstractVector{Int})::Vector{Vector{Int}}
    n == 0 && return Vector{Int}[]
    rep_to_idx = zeros(Int, n)
    counts = Int[]
    @inbounds for v in 1:n
        r = orbs[v]
        idx = rep_to_idx[r]
        if iszero(idx)
            push!(counts, 1)
            rep_to_idx[r] = length(counts)
        else
            counts[idx] += 1
        end
    end
    num_orbs = length(counts)
    result = Vector{Vector{Int}}(undef, num_orbs)
    cursor = ones(Int, num_orbs)
    @inbounds for i in 1:num_orbs
        result[i] = Vector{Int}(undef, counts[i])
    end
    @inbounds for v in 1:n
        idx = rep_to_idx[orbs[v]]
        pos = cursor[idx]
        result[idx][pos] = v
        cursor[idx] = pos + 1
    end
    return result
end

# Generic group query stubs shared by AutomorphismGroup and PermutationBSGS.
function group_order end
function has_trivial_automorphisms end
function orbits end
function vertex_orbits end
function num_generators end
function generator end
function sparse_generators end
function generators end
function restrict_to end

# --- Sparse-support permutations and automorphism groups ---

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
    dom = p.domain
    lo = 1
    hi = length(dom)
    target = Int32(i)
    @inbounds while lo <= hi
        mid = (lo + hi) >>> 1
        d = dom[mid]
        if d == target
            return Int(p.images[mid])
        elseif d < target
            lo = mid + 1
        else
            hi = mid - 1
        end
    end
    return i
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

Zero-allocation indexable list of [`SparsePermutation`](@ref) generators backed by the flat
CSR buffers of an [`AutomorphismGroup`](@ref).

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

"""
    AutomorphismGroup

Result of [`automorphism_group`](@ref), [`automorphism_group!`](@ref),
[`canonicalize_with_group`](@ref) and [`restrict_to`](@ref): the automorphism group of a graph
with sparse-support generators stored in flat CSR buffers.

Read it with [`group_order`](@ref), [`has_trivial_automorphisms`](@ref), [`orbits`](@ref),
[`vertex_orbits`](@ref), [`edge_orbits`](@ref), [`num_generators`](@ref),
[`generator`](@ref), [`sparse_generators`](@ref) and [`generators`](@ref). A result of
`automorphism_group!` or `canonicalize_with_group!` views its workspace and is valid until the
next call on it; `copy` detaches it.
"""
struct AutomorphismGroup{V<:AbstractVector{Int},V32<:AbstractVector{Int32}}
    num_vertices::Int
    order::Int
    factors::V
    orbits::V
    gen_offsets::V
    gen_domain::V32
    gen_images::V32
end

function Base.copy(G::AutomorphismGroup)
    factors = iszero(G.order) ? collect(Int, G.factors) : Int[]
    return AutomorphismGroup(
        G.num_vertices,
        G.order,
        factors,
        collect(Int, G.orbits),
        collect(Int, G.gen_offsets),
        collect(Int32, G.gen_domain),
        collect(Int32, G.gen_images),
    )
end

function group_order(G::AutomorphismGroup)::BigInt
    return iszero(G.order) ? prod(BigInt, G.factors) : BigInt(G.order)
end
function group_order(::Type{Int}, G::AutomorphismGroup)::Int
    iszero(G.order) &&
        throw(OverflowError("the automorphism group order does not fit in an Int"))
    return G.order
end
has_trivial_automorphisms(G::AutomorphismGroup)::Bool = isone(G.order)

"""
    orbits(G)

Return, for each vertex, the smallest vertex of its orbit under the automorphism group `G`.
"""
orbits(G::AutomorphismGroup) = G.orbits

"""
    num_generators(G)

Return the number of generators stored in the [`AutomorphismGroup`](@ref) `G`.
"""
@inline num_generators(G::AutomorphismGroup)::Int = max(length(G.gen_offsets) - 1, 0)

"""
    generator(G, k)

Return the `k`-th generator of the [`AutomorphismGroup`](@ref) `G` as a
[`SparsePermutation`](@ref) viewing `G`'s storage.
"""
@inline function generator(G::AutomorphismGroup, k::Integer)
    idx = Int(k)
    @boundscheck (
        1 <= idx <= num_generators(G) || throw(BoundsError(sparse_generators(G), idx))
    )
    @inbounds lo = G.gen_offsets[idx]
    @inbounds hi = G.gen_offsets[idx + 1] - 1
    return SparsePermutation(
        G.num_vertices, view(G.gen_domain, lo:hi), view(G.gen_images, lo:hi)
    )
end

"""
    sparse_generators(G)

Return a zero-allocation [`SparseGeneratorList`](@ref) viewing the sparse-support generators
of the [`AutomorphismGroup`](@ref) `G`.

See also [`generators`](@ref), [`generator`](@ref), [`num_generators`](@ref).
"""
@inline function sparse_generators(G::AutomorphismGroup)
    return SparseGeneratorList(G.num_vertices, G.gen_offsets, G.gen_domain, G.gen_images)
end

"""
    generators(G)

Return permutations that generate the automorphism group `G`.

Each permutation is a [`SparsePermutation`](@ref) viewing `G`'s flat generator storage: `p[v]`
is the image of vertex `v`. The identity group has no generators.
"""
@inline generators(G::AutomorphismGroup) = sparse_generators(G)

# --- Reusable zero-allocation scratch for building CSR AutomorphismGroups ---

mutable struct AutomorphismScratch
    factors::Vector{Int}
    orbits::Vector{Int}
    gen_offsets::Vector{Int}
    gen_domain::Vector{Int32}
    gen_images::Vector{Int32}
    # Open-addressed hash table for deduplicating sparse generators (0 = empty slot).
    dedup_hashes::Vector{UInt64}
    dedup_slots::Vector{Int}
    dedup_used::Vector{Int}
    dedup_mask::UInt64
    dedup_count::Int
    # Reusable temporary buffers for assembling and sorting one sparse generator.
    tmp_dom::Vector{Int32}
    tmp_img::Vector{Int32}
    mark::Vector{Int}
    mark_val::Int
end

function AutomorphismScratch()
    return AutomorphismScratch(
        Int[],
        Int[],
        Int[1],
        Int32[],
        Int32[],
        UInt64[],
        Int[],
        Int[],
        UInt64(0),
        0,
        Int32[],
        Int32[],
        Int[],
        0,
    )
end

@inline function _aut_find_root(parent::Vector{Int}, v::Int)::Int
    @inbounds while parent[v] != v
        p = parent[v]
        parent[v] = parent[p]
        v = p
    end
    return v
end

function _aut_reset!(aut::AutomorphismScratch, n::Int)::Nothing
    empty!(aut.factors)
    resize!(aut.orbits, n)
    empty!(aut.gen_offsets)
    push!(aut.gen_offsets, 1)
    empty!(aut.gen_domain)
    empty!(aut.gen_images)
    if isempty(aut.dedup_slots)
        resize!(aut.dedup_hashes, 64)
        resize!(aut.dedup_slots, 64)
        fill!(aut.dedup_slots, 0)
        aut.dedup_mask = UInt64(63)
    else
        slots = aut.dedup_slots
        @inbounds for idx in aut.dedup_used
            slots[idx] = 0
        end
    end
    empty!(aut.dedup_used)
    aut.dedup_count = 0
    return nothing
end

@inline function _sparse_perm_hash(
    dom::AbstractVector{Int32}, img::AbstractVector{Int32}, lo::Int, hi::Int
)::UInt64
    h = UInt64(0xcbf29ce484222325) ⊻ UInt64(hi - lo + 1)
    @inbounds for k in lo:hi
        pair = (UInt64(UInt32(dom[k])) << 32) | UInt64(UInt32(img[k]))
        h = (h ⊻ pair) * UInt64(0x100000001b3)
    end
    return _splitmix64(h)
end

# Zero-allocation in-place paired introsort on `dom[lo:hi]` ascending (carrying `img[lo:hi]`).
function _sort_sparse_pairs!(
    dom::Vector{Int32}, img::Vector{Int32}, lo::Int, hi::Int
)::Nothing
    @inbounds while hi - lo > 16
        mid = lo + ((hi - lo) >> 1)
        if dom[mid] < dom[lo]
            dom[lo], dom[mid] = dom[mid], dom[lo]
            img[lo], img[mid] = img[mid], img[lo]
        end
        if dom[hi] < dom[lo]
            dom[lo], dom[hi] = dom[hi], dom[lo]
            img[lo], img[hi] = img[hi], img[lo]
        end
        if dom[hi] < dom[mid]
            dom[mid], dom[hi] = dom[hi], dom[mid]
            img[mid], img[hi] = img[hi], img[mid]
        end
        pivot = dom[mid]
        i = lo
        j = hi
        while i <= j
            while dom[i] < pivot
                i += 1
            end
            while dom[j] > pivot
                j -= 1
            end
            if i <= j
                dom[i], dom[j] = dom[j], dom[i]
                img[i], img[j] = img[j], img[i]
                i += 1
                j -= 1
            end
        end
        if j - lo < hi - i
            lo < j && _sort_sparse_pairs!(dom, img, lo, j)
            lo = i
        else
            i < hi && _sort_sparse_pairs!(dom, img, i, hi)
            hi = j
        end
    end
    @inbounds for i in (lo + 1):hi
        d = dom[i]
        v = img[i]
        j = i - 1
        while j >= lo && dom[j] > d
            dom[j + 1] = dom[j]
            img[j + 1] = img[j]
            j -= 1
        end
        dom[j + 1] = d
        img[j + 1] = v
    end
    return nothing
end

function _aut_rehash!(aut::AutomorphismScratch)::Nothing
    new_cap = max(2 * length(aut.dedup_slots), 64)
    mask = UInt64(new_cap - 1)
    resize!(aut.dedup_hashes, new_cap)
    resize!(aut.dedup_slots, new_cap)
    fill!(aut.dedup_slots, 0)
    empty!(aut.dedup_used)
    aut.dedup_mask = mask
    offsets = aut.gen_offsets
    dom = aut.gen_domain
    img = aut.gen_images
    hashes = aut.dedup_hashes
    slots = aut.dedup_slots
    used = aut.dedup_used
    ng = length(offsets) - 1
    @inbounds for gid in 1:ng
        lo = offsets[gid]
        hi = offsets[gid + 1] - 1
        h = _sparse_perm_hash(dom, img, lo, hi)
        slot = Int(h & mask) + 1
        while !iszero(slots[slot])
            slot = (slot & Int(mask)) + 1
        end
        slots[slot] = gid
        hashes[slot] = h
        push!(used, slot)
    end
    aut.dedup_count = ng
    return nothing
end

# Deduplicates and appends the sparse generator in `aut.tmp_dom[1:s]`, `aut.tmp_img[1:s]`
# (which must already be sorted by `tmp_dom` ascending with no fixed points).
function _aut_push_sorted_gen!(aut::AutomorphismScratch, s::Int)::Bool
    s <= 0 && return false
    tmp_dom = aut.tmp_dom
    tmp_img = aut.tmp_img
    h = _sparse_perm_hash(tmp_dom, tmp_img, 1, s)
    mask = aut.dedup_mask
    slots = aut.dedup_slots
    hashes = aut.dedup_hashes
    offsets = aut.gen_offsets
    dom = aut.gen_domain
    img = aut.gen_images
    slot = Int(h & mask) + 1
    @inbounds while true
        gid = slots[slot]
        iszero(gid) && break
        if hashes[slot] == h
            lo = offsets[gid]
            hi = offsets[gid + 1] - 1
            if hi - lo + 1 == s
                same = true
                for k in 1:s
                    if dom[lo + k - 1] != tmp_dom[k] || img[lo + k - 1] != tmp_img[k]
                        same = false
                        break
                    end
                end
                same && return false
            end
        end
        slot = (slot & Int(mask)) + 1
    end
    old_len = length(dom)
    resize!(dom, old_len + s)
    resize!(img, old_len + s)
    @inbounds for k in 1:s
        dom[old_len + k] = tmp_dom[k]
        img[old_len + k] = tmp_img[k]
    end
    push!(offsets, old_len + s + 1)
    gid = length(offsets) - 1
    @inbounds slots[slot] = gid
    @inbounds hashes[slot] = h
    push!(aut.dedup_used, slot)
    aut.dedup_count += 1
    if 2 * aut.dedup_count >= length(slots)
        _aut_rehash!(aut)
    end
    return true
end

function _aut_push_unsorted_gen!(aut::AutomorphismScratch, s::Int)::Bool
    s <= 0 && return false
    tmp_dom = aut.tmp_dom
    sorted = true
    @inbounds for k in 2:s
        if tmp_dom[k] < tmp_dom[k - 1]
            sorted = false
            break
        end
    end
    sorted || _sort_sparse_pairs!(tmp_dom, aut.tmp_img, 1, s)
    return _aut_push_sorted_gen!(aut, s)
end

@inline function _aut_push_transposition!(aut::AutomorphismScratch, a::Int, b::Int)::Bool
    a == b && return false
    length(aut.tmp_dom) < 2 && (resize!(aut.tmp_dom, 2); resize!(aut.tmp_img, 2))
    lo, hi = a < b ? (a, b) : (b, a)
    @inbounds begin
        aut.tmp_dom[1] = Int32(lo)
        aut.tmp_img[1] = Int32(hi)
        aut.tmp_dom[2] = Int32(hi)
        aut.tmp_img[2] = Int32(lo)
    end
    return _aut_push_sorted_gen!(aut, 2)
end

function _aut_compute_orbits!(aut::AutomorphismScratch, n::Int)::Nothing
    orbs = aut.orbits
    resize!(orbs, n)
    @inbounds for v in 1:n
        orbs[v] = v
    end
    dom = aut.gen_domain
    img = aut.gen_images
    @inbounds for k in eachindex(dom)
        u = Int(dom[k])
        v = Int(img[k])
        a = _aut_find_root(orbs, u)
        b = _aut_find_root(orbs, v)
        if a < b
            orbs[b] = a
        elseif b < a
            orbs[a] = b
        end
    end
    @inbounds for v in 1:n
        orbs[v] = orbs[orbs[v]]
    end
    return nothing
end

@inline function _aut_view(aut::AutomorphismScratch, n::Int, order::Int)
    return AutomorphismGroup(
        n,
        order,
        view(aut.factors, 1:length(aut.factors)),
        view(aut.orbits, 1:n),
        view(aut.gen_offsets, 1:length(aut.gen_offsets)),
        view(aut.gen_domain, 1:length(aut.gen_domain)),
        view(aut.gen_images, 1:length(aut.gen_images)),
    )
end

# Populates `aut` from `general.recorded_*` (filtering to original vertices `1:n` when
# `total > n`) and copies exact order factors. Returns the reported `Int` order (0 on overflow).
function _aut_from_general!(
    aut::AutomorphismScratch, general::DirectedCanonicalizationWorkspace, n::Int, total::Int
)::Int
    _aut_reset!(aut, n)
    rec_off = general.recorded_offsets
    rec_dom = general.recorded_domain
    rec_img = general.recorded_images
    ng = length(rec_off) - 1
    tmp_dom = aut.tmp_dom
    tmp_img = aut.tmp_img
    if total == n
        @inbounds for k in 1:ng
            lo = rec_off[k]
            hi = rec_off[k + 1] - 1
            s = hi - lo + 1
            if length(tmp_dom) < s
                resize!(tmp_dom, s)
                resize!(tmp_img, s)
            end
            for j in 1:s
                tmp_dom[j] = rec_dom[lo + j - 1]
                tmp_img[j] = rec_img[lo + j - 1]
            end
            _aut_push_unsorted_gen!(aut, s)
        end
    else
        limit = Int32(n)
        @inbounds for k in 1:ng
            lo = rec_off[k]
            hi = rec_off[k + 1] - 1
            s_max = hi - lo + 1
            if length(tmp_dom) < s_max
                resize!(tmp_dom, s_max)
                resize!(tmp_img, s_max)
            end
            s = 0
            for j in lo:hi
                u = rec_dom[j]
                if u <= limit
                    s += 1
                    tmp_dom[s] = u
                    tmp_img[s] = rec_img[j]
                end
            end
            s > 0 && _aut_push_unsorted_gen!(aut, s)
        end
    end
    _aut_compute_orbits!(aut, n)
    order = _directed_reported_order(general)
    if iszero(order)
        ofac = general.order_factors
        @inbounds for i in 1:(total + 1)
            f = ofac[i]
            f > 1 && push!(aut.factors, f)
        end
    end
    return order
end

# Lifts sparsely recorded component generators on `1:local_limit` via `verts[first_v + r - 1]`
# into `aut`, ignoring auxiliary vertices `> local_limit` (such as bit-layer copies).
function _aut_push_lifted_recorded!(
    aut::AutomorphismScratch,
    general::DirectedCanonicalizationWorkspace,
    verts::Vector{Int},
    first_v::Int,
    local_limit::Int,
)::Nothing
    rec_off = general.recorded_offsets
    rec_dom = general.recorded_domain
    rec_img = general.recorded_images
    ng = length(rec_off) - 1
    tmp_dom = aut.tmp_dom
    tmp_img = aut.tmp_img
    limit = Int32(local_limit)
    @inbounds for k in 1:ng
        lo = rec_off[k]
        hi = rec_off[k + 1] - 1
        s_max = hi - lo + 1
        if length(tmp_dom) < s_max
            resize!(tmp_dom, s_max)
            resize!(tmp_img, s_max)
        end
        s = 0
        for j in lo:hi
            lu = rec_dom[j]
            if lu <= limit
                u = verts[first_v + Int(lu) - 1]
                v = verts[first_v + Int(rec_img[j]) - 1]
                s += 1
                tmp_dom[s] = Int32(u)
                tmp_img[s] = Int32(v)
            end
        end
        s > 0 && _aut_push_unsorted_gen!(aut, s)
    end
    return nothing
end

# --- Vertex orbits, edge orbits, and subgroup restriction ---

"""
    vertex_orbits(G::AutomorphismGroup) -> Vector{Vector{Int}}

Partition the vertices `1:n` into the orbits of `G`.

Each orbit is sorted in ascending vertex order, and the orbits are ordered by their smallest
vertex.

# Examples
```jldoctest
julia> G = automorphism_group(ColoredGraph([1, 2, 1], [1 => 2, 2 => 3]));

julia> vertex_orbits(G)
2-element Vector{Vector{Int64}}:
 [1, 3]
 [2]
```
"""
function vertex_orbits(G::AutomorphismGroup)::Vector{Vector{Int}}
    n = G.num_vertices
    n == 0 && return Vector{Int}[]
    orbs = G.orbits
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

@inline function _find_edge_entry_index(
    g::ColoredMultigraph, src::Int, dst::Int, ec::Int
)::Int
    lo = @inbounds g.offsets[src]
    hi = @inbounds g.offsets[src + 1] - 1
    targets = g.targets
    ecs = g.edge_colors
    @inbounds while lo <= hi
        mid = (lo + hi) >>> 1
        t = targets[mid]
        if t < dst
            lo = mid + 1
        elseif t > dst
            hi = mid - 1
        else
            c = ecs[mid]
            if c == ec
                return mid
            elseif c < ec
                lo = mid + 1
            else
                hi = mid - 1
            end
        end
    end
    return 0
end

"""
    edge_orbits(g::ColoredMultigraph, G::AutomorphismGroup = automorphism_group(g)) -> Vector{Vector{Tuple{Int,Int,Int}}}

Partition the distinct edge entries `(u, v, edge_color)` of `g` into their exact orbits under
`G`.

In an undirected [`ColoredGraph`](@ref), each edge entry has `u <= v`. Each orbit is sorted
lexicographically, and the orbits are ordered by their smallest edge entry.

# Examples
```jldoctest
julia> k35 = ColoredGraph(8, [i => j for i in 1:3 for j in 4:8]);

julia> length(edge_orbits(k35))
1
```
"""
function edge_orbits(
    g::ColoredMultigraph{D}, G::AutomorphismGroup
)::Vector{Vector{Tuple{Int,Int,Int}}} where {D}
    n = num_vertices(g)
    G.num_vertices == n || throw(
        ArgumentError(
            "AutomorphismGroup has $(G.num_vertices) vertices, expected $n for the graph.",
        ),
    )
    m = length(g.targets)
    m == 0 && return Vector{Tuple{Int,Int,Int}}[]

    # Map each edge index 1:m to its source vertex `src[idx]`.
    edge_src = Vector{Int}(undef, m)
    @inbounds for u in 1:n
        for idx in g.offsets[u]:(g.offsets[u + 1] - 1)
            edge_src[idx] = u
        end
    end

    ng = num_generators(G)
    if ng == 0
        result = Vector{Vector{Tuple{Int,Int,Int}}}(undef, m)
        @inbounds for idx in 1:m
            result[idx] = Tuple{Int,Int,Int}[(
                edge_src[idx], g.targets[idx], g.edge_colors[idx]
            )]
        end
        return result
    end

    # Build vertex -> incident sparse generator CSR so BFS only touches generators moving u or v.
    gen_off = G.gen_offsets
    gen_dom = G.gen_domain
    v_deg = zeros(Int, n)
    @inbounds for k in eachindex(gen_dom)
        v_deg[Int(gen_dom[k])] += 1
    end
    v_off = Vector{Int}(undef, n + 1)
    @inbounds v_off[1] = 1
    @inbounds for v in 1:n
        v_off[v + 1] = v_off[v] + v_deg[v]
    end
    total_supp = @inbounds v_off[n + 1] - 1
    v_gens = Vector{Int32}(undef, total_supp)
    cursor = Vector{Int}(undef, n)
    @inbounds for v in 1:n
        cursor[v] = v_off[v]
    end
    @inbounds for gid in 1:ng
        for j in gen_off[gid]:(gen_off[gid + 1] - 1)
            u = Int(gen_dom[j])
            pos = cursor[u]
            v_gens[pos] = Int32(gid)
            cursor[u] = pos + 1
        end
    end

    gens = sparse_generators(G)
    visited = falses(m)
    queue = Int[]
    result = Vector{Vector{Tuple{Int,Int,Int}}}()
    targets = g.targets
    ecs = g.edge_colors

    @inbounds for start_idx in 1:m
        visited[start_idx] && continue
        visited[start_idx] = true
        empty!(queue)
        push!(queue, start_idx)
        head = 1
        while head <= length(queue)
            e_idx = queue[head]
            head += 1
            u = edge_src[e_idx]
            v = targets[e_idx]
            ec = ecs[e_idx]
            # Apply generators moving u.
            for j in v_off[u]:(v_off[u + 1] - 1)
                p = gens[Int(v_gens[j])]
                u2 = p[u]
                v2 = p[v]
                src2, dst2 = (!D && u2 > v2) ? (v2, u2) : (u2, v2)
                nxt = _find_edge_entry_index(g, src2, dst2, ec)
                iszero(nxt) && throw(ArgumentError("G does not preserve the edges of g."))
                if !visited[nxt]
                    visited[nxt] = true
                    push!(queue, nxt)
                end
            end
            # Apply generators moving v (when v != u).
            if v != u
                for j in v_off[v]:(v_off[v + 1] - 1)
                    p = gens[Int(v_gens[j])]
                    u2 = p[u]
                    v2 = p[v]
                    src2, dst2 = (!D && u2 > v2) ? (v2, u2) : (u2, v2)
                    nxt = _find_edge_entry_index(g, src2, dst2, ec)
                    iszero(nxt) &&
                        throw(ArgumentError("G does not preserve the edges of g."))
                    if !visited[nxt]
                        visited[nxt] = true
                        push!(queue, nxt)
                    end
                end
            end
        end
        sort!(queue)
        orb = Vector{Tuple{Int,Int,Int}}(undef, length(queue))
        for k in eachindex(queue)
            idx = queue[k]
            orb[k] = (edge_src[idx], targets[idx], ecs[idx])
        end
        push!(result, orb)
    end
    return result
end

function edge_orbits(g::ColoredMultigraph)::Vector{Vector{Tuple{Int,Int,Int}}}
    return edge_orbits(g, automorphism_group(g))
end

# Exact order of a single sparse permutation (lcm of disjoint cycle lengths), returning
# `order` (or 0 on Int overflow, with exact prime-power factors in `factors`).
function _cyclic_sparse_order!(
    factors::Vector{Int}, dom::Vector{Int32}, img::Vector{Int32}, lo::Int, hi::Int
)::Int
    s = hi - lo + 1
    s == 0 && return 1
    visited = falses(s)
    cycle_lens = Int[]
    @inbounds for k in 1:s
        visited[k] && continue
        len = 0
        cur_idx = k
        while !visited[cur_idx]
            visited[cur_idx] = true
            len += 1
            nxt_v = img[lo + cur_idx - 1]
            # Binary search for `nxt_v` in `dom[lo:hi]`.
            l = 1
            r = s
            found = 0
            while l <= r
                mid = (l + r) >>> 1
                dv = dom[lo + mid - 1]
                if dv == nxt_v
                    found = mid
                    break
                elseif dv < nxt_v
                    l = mid + 1
                else
                    r = mid - 1
                end
            end
            iszero(found) && break
            cur_idx = found
        end
        len > 1 && push!(cycle_lens, len)
    end
    order = 1
    overflowed = false
    for len in cycle_lens
        if !overflowed
            g = gcd(order, len)
            q = div(len, g)
            order, ovf = Base.mul_with_overflow(order, q)
            if ovf
                overflowed = true
                order = 0
            end
        end
    end
    if !overflowed
        return order
    end
    # Exact prime-power LCM in `factors` when `lcm` exceeds `typemax(Int)`.
    prime_exp = Dict{Int,Int}()
    for len in cycle_lens
        x = len
        d = 2
        while d * d <= x
            if x % d == 0
                e = 0
                while x % d == 0
                    x = div(x, d)
                    e += 1
                end
                if e > get(prime_exp, d, 0)
                    prime_exp[d] = e
                end
            end
            d += (d == 2 ? 1 : 2)
        end
        if x > 1 && 1 > get(prime_exp, x, 0)
            prime_exp[x] = 1
        end
    end
    empty!(factors)
    for (p, e) in prime_exp
        for _ in 1:e
            push!(factors, p)
        end
    end
    return 0
end

function _ss_apply_inv_coset!(
    h::Vector{Int32},
    base::Vector{Int},
    schreier_gen::Vector{Vector{Int}},
    schreier_prev::Vector{Vector{Int}},
    inv_perms::Vector{Vector{Int32}},
    k_active::Int,
    level::Int,
    x::Int,
)::Nothing
    b = @inbounds base[level]
    sgen = @inbounds schreier_gen[level]
    sprev = @inbounds schreier_prev[level]
    cur = x
    @inbounds while cur != b
        gid = sgen[cur]
        inv_g = inv_perms[gid]
        for v in 1:k_active
            h[v] = inv_g[Int(h[v])]
        end
        cur = sprev[cur]
    end
    return nothing
end

function _ss_build_coset_rep!(
    out::Vector{Int32},
    step_buf::Vector{Int},
    base::Vector{Int},
    schreier_gen::Vector{Vector{Int}},
    schreier_prev::Vector{Vector{Int}},
    perms::Vector{Vector{Int32}},
    k_active::Int,
    level::Int,
    x::Int,
)::Nothing
    b = @inbounds base[level]
    sgen = @inbounds schreier_gen[level]
    sprev = @inbounds schreier_prev[level]
    empty!(step_buf)
    cur = x
    @inbounds while cur != b
        push!(step_buf, sgen[cur])
        cur = sprev[cur]
    end
    @inbounds for v in 1:k_active
        out[v] = Int32(v)
    end
    @inbounds for idx in length(step_buf):-1:1
        g = perms[step_buf[idx]]
        for v in 1:k_active
            out[v] = g[Int(out[v])]
        end
    end
    return nothing
end

function _ss_sift!(
    h::Vector{Int32},
    base::Vector{Int},
    level_gens::Vector{Vector{Int}},
    schreier_gen::Vector{Vector{Int}},
    schreier_prev::Vector{Vector{Int}},
    orbit_pts::Vector{Vector{Int}},
    inv_perms::Vector{Vector{Int32}},
    k_active::Int,
    start_level::Int,
)::Int
    @inbounds for i in start_level:length(base)
        b = base[i]
        x = Int(h[b])
        iszero(schreier_gen[i][x]) && return i
        x != b && _ss_apply_inv_coset!(
            h, base, schreier_gen, schreier_prev, inv_perms, k_active, i, x
        )
    end
    pt = 0
    @inbounds for v in 1:k_active
        if Int(h[v]) != v
            pt = v
            break
        end
    end
    iszero(pt) && return 0
    push!(base, pt)
    push!(level_gens, Int[])
    sg = zeros(Int, k_active)
    sp = zeros(Int, k_active)
    @inbounds sg[pt] = -1
    @inbounds sp[pt] = pt
    push!(schreier_gen, sg)
    push!(schreier_prev, sp)
    push!(orbit_pts, Int[pt])
    return length(base)
end

# Exact deterministic Schreier-Sims using Schreier trees on the active moved points of a
# CSR generator list. Populates `factors` (when overflowed) and returns the `Int` order (0 on
# overflow).
function _sparse_schreier_sims_order!(
    factors::Vector{Int},
    m::Int,
    gen_offsets::Vector{Int},
    gen_domain::Vector{Int32},
    gen_images::Vector{Int32},
)::Int
    ng = length(gen_offsets) - 1
    ng == 0 && return 1

    # Compress to active moved vertices `1:k_active`.
    v_to_active = zeros(Int32, m)
    k_active = 0
    @inbounds for j in eachindex(gen_domain)
        u = Int(gen_domain[j])
        if iszero(v_to_active[u])
            k_active += 1
            v_to_active[u] = Int32(k_active)
        end
    end
    k_active == 0 && return 1

    base = Int[]
    perms = Vector{Vector{Int32}}()
    inv_perms = Vector{Vector{Int32}}()
    level_gens = Vector{Vector{Int}}()
    schreier_gen = Vector{Vector{Int}}()
    schreier_prev = Vector{Vector{Int}}()
    orbit_pts = Vector{Vector{Int}}()
    step_buf = Int[]

    pending = Tuple{Int,Vector{Int32}}[]
    @inbounds for k in 1:ng
        p = Vector{Int32}(undef, k_active)
        for v in 1:k_active
            p[v] = Int32(v)
        end
        for j in gen_offsets[k]:(gen_offsets[k + 1] - 1)
            u = Int(v_to_active[Int(gen_domain[j])])
            w = v_to_active[Int(gen_images[j])]
            p[u] = w
        end
        lvl = _ss_sift!(
            p,
            base,
            level_gens,
            schreier_gen,
            schreier_prev,
            orbit_pts,
            inv_perms,
            k_active,
            1,
        )
        lvl > 0 && push!(pending, (lvl, p))
    end

    sift_buf = Vector{Int32}(undef, k_active)
    bfs_queue = Int[]

    @inbounds while !isempty(pending)
        lvl, g_cand = pop!(pending)
        lvl2 = _ss_sift!(
            g_cand,
            base,
            level_gens,
            schreier_gen,
            schreier_prev,
            orbit_pts,
            inv_perms,
            k_active,
            lvl,
        )
        iszero(lvl2) && continue
        inv_g = Vector{Int32}(undef, k_active)
        for v in 1:k_active
            inv_g[Int(g_cand[v])] = Int32(v)
        end
        push!(perms, g_cand)
        push!(inv_perms, inv_g)
        new_gid = length(perms)

        for j in 1:lvl2
            lg = level_gens[j]
            push!(lg, new_gid)
            sg = schreier_gen[j]
            sp = schreier_prev[j]
            opts = orbit_pts[j]
            old_len = length(opts)
            empty!(bfs_queue)
            for idx in 1:old_len
                x = opts[idx]
                y = Int(g_cand[x])
                if iszero(sg[y])
                    sg[y] = new_gid
                    sp[y] = x
                    push!(opts, y)
                    push!(bfs_queue, y)
                else
                    _ss_build_coset_rep!(
                        sift_buf,
                        step_buf,
                        base,
                        schreier_gen,
                        schreier_prev,
                        perms,
                        k_active,
                        j,
                        x,
                    )
                    for v in 1:k_active
                        sift_buf[v] = g_cand[Int(sift_buf[v])]
                    end
                    _ss_apply_inv_coset!(
                        sift_buf,
                        base,
                        schreier_gen,
                        schreier_prev,
                        inv_perms,
                        k_active,
                        j,
                        y,
                    )
                    sl = _ss_sift!(
                        sift_buf,
                        base,
                        level_gens,
                        schreier_gen,
                        schreier_prev,
                        orbit_pts,
                        inv_perms,
                        k_active,
                        j + 1,
                    )
                    sl > 0 && push!(pending, (sl, copy(sift_buf)))
                end
            end
            qhead = 1
            while qhead <= length(bfs_queue)
                x = bfs_queue[qhead]
                qhead += 1
                for s_id in lg
                    s_perm = perms[s_id]
                    y = Int(s_perm[x])
                    if iszero(sg[y])
                        sg[y] = s_id
                        sp[y] = x
                        push!(opts, y)
                        push!(bfs_queue, y)
                    else
                        _ss_build_coset_rep!(
                            sift_buf,
                            step_buf,
                            base,
                            schreier_gen,
                            schreier_prev,
                            perms,
                            k_active,
                            j,
                            x,
                        )
                        for v in 1:k_active
                            sift_buf[v] = s_perm[Int(sift_buf[v])]
                        end
                        _ss_apply_inv_coset!(
                            sift_buf,
                            base,
                            schreier_gen,
                            schreier_prev,
                            inv_perms,
                            k_active,
                            j,
                            y,
                        )
                        sl = _ss_sift!(
                            sift_buf,
                            base,
                            level_gens,
                            schreier_gen,
                            schreier_prev,
                            orbit_pts,
                            inv_perms,
                            k_active,
                            j + 1,
                        )
                        sl > 0 && push!(pending, (sl, copy(sift_buf)))
                    end
                end
            end
        end
    end

    empty!(factors)
    order = 1
    for opts in orbit_pts
        ol = length(opts)
        ol > 1 || continue
        push!(factors, ol)
        if !iszero(order)
            order, overflowed = Base.mul_with_overflow(order, ol)
            overflowed && (order = 0)
        end
    end
    iszero(order) || empty!(factors)
    return order
end

"""
    restrict_to(G::AutomorphismGroup, subset::AbstractVector{<:Integer}; reindex::Bool = true) -> AutomorphismGroup

Restrict the automorphism group `G` to a `G`-invariant vertex `subset`.

Throws `ArgumentError` if `subset` contains duplicate or out-of-range vertices, or if `subset`
is not invariant under `G`. When `reindex = true`, vertices of `subset` are renumbered `1:length(subset)`
in the order given by `subset`; when `reindex = false`, original vertex indices `1:n` are kept
with all vertices outside `subset` fixed.

# Examples
```jldoctest
julia> k35 = ColoredGraph(8, [i => j for i in 1:3 for j in 4:8]);

julia> G = automorphism_group(k35);

julia> group_order(restrict_to(G, 1:3))
6
```
"""
function restrict_to(
    G::AutomorphismGroup, subset::AbstractVector{<:Integer}; reindex::Bool=true
)::AutomorphismGroup{Vector{Int},Vector{Int32}}
    n = G.num_vertices
    k_sub = length(subset)
    pos = zeros(Int, n)
    @inbounds for idx in 1:k_sub
        v = Int(subset[idx])
        1 <= v <= n || throw(ArgumentError("subset vertex $v is outside 1:$n."))
        iszero(pos[v]) || throw(ArgumentError("subset contains duplicate vertex $v."))
        pos[v] = idx
    end

    # Verify G-invariance: every vertex must agree in membership with its orbit representative.
    orbs = G.orbits
    @inbounds for v in 1:n
        in_v = !iszero(pos[v])
        in_r = !iszero(pos[orbs[v]])
        in_v == in_r ||
            throw(ArgumentError("subset is not invariant under the automorphism group."))
    end

    m = reindex ? k_sub : n
    if k_sub == 0
        out_orbs = reindex ? Int[] : collect(1:n)
        return AutomorphismGroup(m, 1, Int[], out_orbs, Int[1], Int32[], Int32[])
    end

    aut = AutomorphismScratch()
    _aut_reset!(aut, m)
    gen_off = G.gen_offsets
    gen_dom = G.gen_domain
    gen_img = G.gen_images
    ng = num_generators(G)
    has_outside_motion = false

    @inbounds for k in 1:ng
        lo = gen_off[k]
        hi = gen_off[k + 1] - 1
        s_max = hi - lo + 1
        if length(aut.tmp_dom) < s_max
            resize!(aut.tmp_dom, s_max)
            resize!(aut.tmp_img, s_max)
        end
        s = 0
        for j in lo:hi
            u = Int(gen_dom[j])
            pu = pos[u]
            if iszero(pu)
                has_outside_motion = true
            else
                w = Int(gen_img[j])
                s += 1
                if reindex
                    aut.tmp_dom[s] = Int32(pu)
                    aut.tmp_img[s] = Int32(pos[w])
                else
                    aut.tmp_dom[s] = Int32(u)
                    aut.tmp_img[s] = Int32(w)
                end
            end
        end
        s > 0 && _aut_push_unsorted_gen!(aut, s)
    end

    _aut_compute_orbits!(aut, m)
    num_proj = length(aut.gen_offsets) - 1
    if !has_outside_motion
        order = G.order
        factors = iszero(order) ? collect(Int, G.factors) : Int[]
    elseif num_proj == 0
        order = 1
        factors = Int[]
    elseif num_proj == 1
        factors = Int[]
        order = _cyclic_sparse_order!(
            factors, aut.gen_domain, aut.gen_images, 1, length(aut.gen_domain)
        )
    else
        factors = Int[]
        order = _sparse_schreier_sims_order!(
            factors, m, aut.gen_offsets, aut.gen_domain, aut.gen_images
        )
    end

    return AutomorphismGroup(
        m, order, factors, aut.orbits, aut.gen_offsets, aut.gen_domain, aut.gen_images
    )
end

# --- Automorphism groups and zero-allocation CSR scratch ---

"""
    AutomorphismGroup

Automorphism group of a graph with sparse-support generators stored in flat CSR buffers.

Returned by [`automorphism_group`](@ref), [`automorphism_group!`](@ref),
[`canonicalize_with_group`](@ref), [`canonicalize_with_group!`](@ref), and
[`restrict_to`](@ref). Read it with [`group_order`](@ref),
[`has_trivial_automorphisms`](@ref), [`orbits`](@ref), [`vertex_orbits`](@ref),
[`edge_orbits`](@ref), [`num_generators`](@ref), [`generator`](@ref),
[`sparse_generators`](@ref), and [`generators`](@ref). A result of `automorphism_group!` or
`canonicalize_with_group!` views its workspace and is valid until the next call on it; `copy`
detaches it.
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
    group_degree(G) -> Int

Return the degree (number of acted-on points / vertices) of the [`AutomorphismGroup`](@ref) or
[`PermutationBSGS`](@ref) `G`.
"""
@inline group_degree(G::AutomorphismGroup)::Int = G.num_vertices

"""
    orbits(G)

Return, for each point, the smallest point of its orbit under the [`AutomorphismGroup`](@ref)
or [`PermutationBSGS`](@ref) `G`.
"""
orbits(G::AutomorphismGroup) = G.orbits

"""
    num_generators(G)

Return the number of generators stored in the [`AutomorphismGroup`](@ref) or
[`PermutationBSGS`](@ref) `G`.
"""
@inline num_generators(G::AutomorphismGroup)::Int = max(length(G.gen_offsets) - 1, 0)

"""
    generator(G, k)

Return the `k`-th generator of the [`AutomorphismGroup`](@ref) or [`PermutationBSGS`](@ref)
`G` as a [`SparsePermutation`](@ref) viewing `G`'s storage.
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
of the [`AutomorphismGroup`](@ref) or [`PermutationBSGS`](@ref) `G`.

See also [`generators`](@ref), [`generator`](@ref), [`num_generators`](@ref).
"""
@inline function sparse_generators(G::AutomorphismGroup)
    return SparseGeneratorList(G.num_vertices, G.gen_offsets, G.gen_domain, G.gen_images)
end

"""
    generators(G)

Return permutations that generate the [`AutomorphismGroup`](@ref) or
[`PermutationBSGS`](@ref) `G`.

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
    )
end

function automorphism_reset!(aut::AutomorphismScratch, n::Int)::Nothing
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

@inline function sparse_perm_hash(
    dom::AbstractVector{Int32}, img::AbstractVector{Int32}, lo::Int, hi::Int
)::UInt64
    h = UInt64(0xcbf29ce484222325) ⊻ UInt64(hi - lo + 1)
    @inbounds for k in lo:hi
        pair = (UInt64(UInt32(dom[k])) << 32) | UInt64(UInt32(img[k]))
        h = (h ⊻ pair) * UInt64(0x100000001b3)
    end
    return splitmix64(h)
end

# Zero-allocation in-place sort on `dom[lo:hi]` ascending (carrying `img[lo:hi]`).
@inline function sort_sparse_pairs!(
    dom::Vector{Int32}, img::Vector{Int32}, lo::Int, hi::Int
)::Nothing
    return heapsort_range!(PairedSlice(dom, img), lo, hi, first_less)
end

function automorphism_rehash!(aut::AutomorphismScratch)::Nothing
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
        h = sparse_perm_hash(dom, img, lo, hi)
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
function automorphism_push_sorted_generator!(aut::AutomorphismScratch, s::Int)::Bool
    s <= 0 && return false
    tmp_dom = aut.tmp_dom
    tmp_img = aut.tmp_img
    h = sparse_perm_hash(tmp_dom, tmp_img, 1, s)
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
        automorphism_rehash!(aut)
    end
    return true
end

function automorphism_push_unsorted_generator!(aut::AutomorphismScratch, s::Int)::Bool
    s <= 0 && return false
    tmp_dom = aut.tmp_dom
    sorted = true
    @inbounds for k in 2:s
        if tmp_dom[k] < tmp_dom[k - 1]
            sorted = false
            break
        end
    end
    sorted || sort_sparse_pairs!(tmp_dom, aut.tmp_img, 1, s)
    return automorphism_push_sorted_generator!(aut, s)
end

@inline function automorphism_push_transposition!(
    aut::AutomorphismScratch, a::Int, b::Int
)::Bool
    a == b && return false
    length(aut.tmp_dom) < 2 && (resize!(aut.tmp_dom, 2); resize!(aut.tmp_img, 2))
    lo, hi = a < b ? (a, b) : (b, a)
    @inbounds begin
        aut.tmp_dom[1] = Int32(lo)
        aut.tmp_img[1] = Int32(hi)
        aut.tmp_dom[2] = Int32(hi)
        aut.tmp_img[2] = Int32(lo)
    end
    return automorphism_push_sorted_generator!(aut, 2)
end

# Swaps two disjoint equal-sized vertex blocks `arr[off1 .+ (0:sz-1)]` and
# `arr[off2 .+ (0:sz-1)]` (mapped through `vmap`), pushing a single sparse generator.
@inline function automorphism_push_block_swap!(
    aut::AutomorphismScratch,
    arr::Vector{Int},
    off1::Int,
    off2::Int,
    sz::Int,
    vmap::M=IdentityVertexMap(),
)::Bool where {M}
    if sz == 1
        @inbounds return automorphism_push_transposition!(
            aut, map_vertex(vmap, arr[off1]), map_vertex(vmap, arr[off2])
        )
    end
    need = 2 * sz
    if length(aut.tmp_dom) < need
        resize!(aut.tmp_dom, need)
        resize!(aut.tmp_img, need)
    end
    tmp_dom = aut.tmp_dom
    tmp_img = aut.tmp_img
    pos = 0
    @inbounds for r in 0:(sz - 1)
        a = Int32(map_vertex(vmap, arr[off1 + r]))
        b = Int32(map_vertex(vmap, arr[off2 + r]))
        pos += 1
        tmp_dom[pos] = a
        tmp_img[pos] = b
        pos += 1
        tmp_dom[pos] = b
        tmp_img[pos] = a
    end
    return automorphism_push_unsorted_generator!(aut, need)
end

# Emits the generating pair of `S_count` (swap of first two blocks plus cyclic shift when
# `count >= 3`) on `count` isomorphic blocks of size `sz` indexed by
# `offsets[items[base + j - 1]]` into `arr` (mapped through `vmap`).
@inline function automorphism_push_symmetric_blocks!(
    aut::AutomorphismScratch,
    arr::Vector{Int},
    items::Vector{Int},
    offsets::Vector{Int},
    base::Int,
    count::Int,
    sz::Int,
    vmap::M=IdentityVertexMap(),
)::Nothing where {M}
    count >= 2 || return nothing
    off1 = @inbounds offsets[items[base]]
    off2 = @inbounds offsets[items[base + 1]]
    automorphism_push_block_swap!(aut, arr, off1, off2, sz, vmap)
    if count >= 3
        need = count * sz
        if length(aut.tmp_dom) < need
            resize!(aut.tmp_dom, need)
            resize!(aut.tmp_img, need)
        end
        tmp_dom = aut.tmp_dom
        tmp_img = aut.tmp_img
        pos = 0
        @inbounds for j in 0:(count - 1)
            oa = offsets[items[base + j]]
            ob = offsets[items[base + (j + 1 == count ? 0 : j + 1)]]
            for r in 0:(sz - 1)
                pos += 1
                tmp_dom[pos] = Int32(map_vertex(vmap, arr[oa + r]))
                tmp_img[pos] = Int32(map_vertex(vmap, arr[ob + r]))
            end
        end
        automorphism_push_unsorted_generator!(aut, need)
    end
    return nothing
end

function automorphism_compute_orbits!(aut::AutomorphismScratch, n::Int)::Nothing
    orbs = aut.orbits
    resize!(orbs, n)
    @inbounds for v in 1:n
        orbs[v] = v
    end
    dom = aut.gen_domain
    img = aut.gen_images
    @inbounds for k in eachindex(dom)
        union_min_root!(orbs, Int(dom[k]), Int(img[k]))
    end
    @inbounds for v in 1:n
        orbs[v] = orbs[orbs[v]]
    end
    return nothing
end

@inline function automorphism_view(aut::AutomorphismScratch, n::Int, order::Int)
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
function automorphism_from_general!(
    aut::AutomorphismScratch, general::DirectedCanonicalizationWorkspace, n::Int, total::Int
)::Int
    automorphism_reset!(aut, n)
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
            automorphism_push_unsorted_generator!(aut, s)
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
            s > 0 && automorphism_push_unsorted_generator!(aut, s)
        end
    end
    automorphism_compute_orbits!(aut, n)
    order = directed_reported_order(general)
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
function automorphism_push_lifted_recorded!(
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
        s > 0 && automorphism_push_unsorted_generator!(aut, s)
    end
    return nothing
end

# --- Vertex orbits and edge orbits ---

"""
    vertex_orbits(G::AutomorphismGroup) -> Vector{Vector{Int}}
    vertex_orbits(G::PermutationBSGS) -> Vector{Vector{Int}}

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
    return partition_vertex_orbits(G.num_vertices, G.orbits)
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
            # Apply generators moving u (and v, when v != u).
            for pass in 1:(v == u ? 1 : 2)
                w = pass == 1 ? u : v
                for j in v_off[w]:(v_off[w + 1] - 1)
                    p = gens[Int(v_gens[j])]
                    u2 = p[u]
                    v2 = p[v]
                    src2, dst2 = (!D && u2 > v2) ? (v2, u2) : (u2, v2)
                    nxt = find_edge_entry_index(g, src2, dst2, ec)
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

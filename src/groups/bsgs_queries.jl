# --- Core queries ---

group_order(G::PermutationBSGS)::BigInt = G.order
function group_order(::Type{Int}, G::PermutationBSGS)::Int
    G.order > typemax(Int) && throw(OverflowError("the group order does not fit in an Int"))
    return Int(G.order)
end

has_trivial_automorphisms(G::PermutationBSGS)::Bool = isone(G.order)

@inline num_generators(G::PermutationBSGS)::Int = max(length(G.gen_offsets) - 1, 0)

@inline function generator(G::PermutationBSGS, k::Integer)
    idx = Int(k)
    @boundscheck (
        1 <= idx <= num_generators(G) || throw(BoundsError(sparse_generators(G), idx))
    )
    @inbounds lo = G.gen_offsets[idx]
    @inbounds hi = G.gen_offsets[idx + 1] - 1
    return SparsePermutation(G.n, view(G.gen_domain, lo:hi), view(G.gen_images, lo:hi))
end

@inline function sparse_generators(G::PermutationBSGS)
    return SparseGeneratorList(G.n, G.gen_offsets, G.gen_domain, G.gen_images)
end

@inline generators(G::PermutationBSGS) = sparse_generators(G)

function vertex_orbits(G::PermutationBSGS)::Vector{Vector{Int}}
    return partition_vertex_orbits(G.n, orbits(G))
end

"""
    base_points(G::PermutationBSGS) -> Vector{Int}

Return the base points of the BSGS `G`.
"""
function base_points(G::PermutationBSGS)::Vector{Int}
    return Int[Int(b) for b in G.base]
end

# Point-lazy sift testing membership of `p` in `G` and returning `(in_group, sign)`.
function sift_membership_sign(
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
        img = sparse_perm_eval_word(
            goff, gdom, gimg, ioff, idom, iimg, n, word_ids, wlen, pv
        )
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
        img = sparse_perm_eval_word(
            goff, gdom, gimg, ioff, idom, iimg, n, word_ids, wlen, pv
        )
        img == v || return false, Int8(0)
    end
    return true, G.vanishes ? Int8(0) : sgn
end

function Base.in(p::AbstractVector{<:Integer}, G::PermutationBSGS)::Bool
    ok, _ = sift_membership_sign(p, G, 1)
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
            w = sparse_perm_eval(goff, gdom, gimg, n, gen_id, u)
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
        a = find_root(parent, Int(gdom[idx]))
        b = find_root(parent, Int(gimg[idx]))
        if a != b
            parent[max(a, b)] = min(a, b)
        end
    end
    @inbounds for v in 1:n
        parent[v] = find_root(parent, v)
    end
    return parent
end

@inline function point_is_moved(G::PermutationBSGS, v::Int)::Bool
    num_gens = length(G.gen_offsets) - 1
    goff = G.gen_offsets
    gdom = G.gen_domain
    gimg = G.gen_images
    n = G.n
    @inbounds for gen_id in 1:num_gens
        sparse_perm_eval(goff, gdom, gimg, n, gen_id, v) != v && return true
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
        return bsgs_drop_prefix(G, 2)
    end
    point_is_moved(G, v_int) || return G
    rebased = bsgs_rebase_single_first(G, v_int)
    return bsgs_drop_prefix(rebased, 2)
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
    rebased = bsgs_rebase_las_vegas(G, dedup)
    # Drop all leading base points that belong to `dedup`.
    drop_until = 1
    while drop_until <= length(rebased.base) &&
          seen[Int(@inbounds rebased.base[drop_until])]
        drop_until += 1
    end
    return bsgs_drop_prefix(rebased, drop_until)
end

# Prepends a single order-2 top level with base point `u`, orbit `[u, v]`, and swapping
# generator `swap_perm` (with sign `swap_sgn`) directly above `sub_G` (which fixes `u` and `v`).
function bsgs_prepend_pair_swap(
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
    sparse_perm_append_dense!(
        new_gen_offsets,
        new_gen_domain,
        new_gen_images,
        new_inv_offsets,
        new_inv_domain,
        new_inv_images,
        swap_perm,
        Vector{Int32}(undef, n),
        n,
    )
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
        new_sgen[u] = BSGS_ROOT_SENTINEL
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

    if !point_is_moved(G, u_int)
        return stabilizer(G, v_int)
    end

    G_u_first = bsgs_rebase_single_first(G, u_int)
    G_u = bsgs_drop_prefix(G_u_first, 2)

    # O(1) orbit lookup: can any element of `G` map `u -> v`?
    if iszero(@inbounds G_u_first.schreier_gen[v_int])
        return stabilizer(G_u, v_int)
    end

    # `c in G` satisfies `c(u) = v`. We seek `h in G_u` with `h(v) = c^{-1}(u)`.
    c_perm, c_sgn = bsgs_coset_representative(G_u_first, 1, v_int)
    y = 0
    @inbounds for x in 1:n
        if Int(c_perm[x]) == u_int
            y = x
            break
        end
    end

    if y == v_int
        G_uv = stabilizer(G_u, v_int)
        return bsgs_prepend_pair_swap(G_uv, u_int, v_int, c_perm, c_sgn)
    end

    point_is_moved(G_u, v_int) || return G_u
    G_u_rebased = bsgs_rebase_single_first(G_u, v_int)
    G_uv = bsgs_drop_prefix(G_u_rebased, 2)

    # O(1) orbit lookup in `G_u`: can any element of `G_u` map `v -> y`?
    if iszero(@inbounds G_u_rebased.schreier_gen[y])
        return G_uv
    end

    h_perm, h_sgn = bsgs_coset_representative(G_u_rebased, 1, y)
    swap_perm = Vector{Int32}(undef, n)
    @inbounds for x in 1:n
        swap_perm[x] = c_perm[Int(h_perm[x])]
    end
    swap_sgn = G.has_character ? Int8(h_sgn * c_sgn) : Int8(1)
    return bsgs_prepend_pair_swap(G_uv, u_int, v_int, swap_perm, swap_sgn)
end

"""
    edge_stabilizer(G::PermutationBSGS, u::Integer, v::Integer; directed::Bool=false) -> PermutationBSGS

Return the exact stabilizer of edge `(u, v)` in `G` as a certified [`PermutationBSGS`](@ref).

For `directed=true`, returns the pointwise stabilizer `stabilizer(G, [u, v])`. For
`directed=false`, returns the setwise pair stabilizer `setwise_pair_stabilizer(G, u, v)`.
By the Single-Edge Stabilizer Invariance Theorem, when `G' = G +/- e` differs from `G` by a single
edge `e = (u, v)`, `Aut(G) intersect Aut(G') == edge_stabilizer(Aut(G), u, v; directed)`.
"""
function edge_stabilizer(
    G::PermutationBSGS, u::Integer, v::Integer; directed::Bool=false
)::PermutationBSGS
    if directed
        return stabilizer(G, Int[Int(u), Int(v)])
    else
        return setwise_pair_stabilizer(G, Int(u), Int(v))
    end
end

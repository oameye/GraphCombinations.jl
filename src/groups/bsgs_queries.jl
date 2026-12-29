# --- Core queries ---

@inline group_degree(G::PermutationBSGS)::Int = G.n

"""
    has_character(G::PermutationBSGS) -> Bool

Return whether `G` carries a tracked `Z_2` sign character (supplied via `signs` to
[`bsgs`](@ref)).
"""
@inline has_character(G::PermutationBSGS)::Bool = G.has_character

"""
    is_vanishing(G::PermutationBSGS) -> Bool

Return whether the `Z_2` sign character on `G` is inconsistent (some word in the generators
sifts to the identity with sign `-1`), causing signed canonicalization to vanish identically.
"""
@inline is_vanishing(G::PermutationBSGS)::Bool = G.vanishes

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
function sift_membership_sign!(
    word_ids::Vector{Int32},
    p::AbstractVector{<:Integer},
    G::PermutationBSGS,
    start_level::Int=1,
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
        wlen = append_inverse_coset_word!(word_ids, sgen, sprev, off, img, base_pt, wlen)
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

function sift_membership_sign(
    p::AbstractVector{<:Integer}, G::PermutationBSGS, start_level::Int=1
)::Tuple{Bool,Int8}
    return sift_membership_sign!(Int32[], p, G, start_level)
end

function Base.in(p::AbstractVector{<:Integer}, G::PermutationBSGS)::Bool
    ok, _ = sift_membership_sign(p, G, 1)
    return ok
end

"""
    orbit(G::PermutationBSGS, v::Integer) -> Vector{Int}

Return the sorted orbit of point `v` under the permutation group `G`.

# Examples

```jldoctest
julia> G = bsgs(4, [[2, 3, 1, 4]]);

julia> orbit(G, 1), orbit(G, 4)
([1, 2, 3], [4])
```

See also [`orbits`](@ref), [`vertex_orbits`](@ref), [`stabilizer`](@ref).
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
        union_min_root!(parent, Int(gdom[idx]), Int(gimg[idx]))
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

# Examples

```jldoctest
julia> G = bsgs(4, [[2, 1, 3, 4], [2, 3, 4, 1]]);

julia> group_order(stabilizer(G, 1)), group_order(stabilizer(G, [1, 2]))
(6, 2)
```

See also [`setwise_pair_stabilizer`](@ref), [`edge_stabilizer`](@ref), [`orbit`](@ref).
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

Return the setwise stabilizer ``G_{\\{u, v\\}} = \\{g \\in G : \\{g(u), g(v)\\} = \\{u, v\\}\\}`` as a
certified [`PermutationBSGS`](@ref).

# Examples

```jldoctest
julia> G = bsgs(4, [[2, 1, 3, 4], [2, 3, 4, 1]]);

julia> H = setwise_pair_stabilizer(G, 1, 2);

julia> group_order(H), [2, 1, 3, 4] in H
(4, true)
```

See also [`stabilizer`](@ref), [`edge_stabilizer`](@ref), [`bsgs`](@ref).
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

For `directed=true`, returns the pointwise stabilizer [`stabilizer`](@ref)`(G, [u, v])`. For
`directed=false`, returns [`setwise_pair_stabilizer`](@ref)`(G, u, v)`. By the Single-Edge
Stabilizer Invariance Theorem, when a graph ``g' = g \\pm e`` differs from ``g`` by a single
edge ``e = (u, v)``, ``\\operatorname{Aut}(g) \\cap \\operatorname{Aut}(g')`` equals
`edge_stabilizer(bsgs(automorphism_group(g)), u, v; directed)`.

# Examples

```jldoctest
julia> G = bsgs(automorphism_group(ColoredGraph(4, [1 => 2, 2 => 3, 3 => 4, 4 => 1])));

julia> group_order(edge_stabilizer(G, 1, 2)), group_order(edge_stabilizer(G, 1, 2; directed=true))
(2, 1)
```

See also [`setwise_pair_stabilizer`](@ref), [`stabilizer`](@ref),
[`symmetry_factor_ratio`](@ref).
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

# --- Subgroup restriction for AutomorphismGroup (uses bsgs) ---

# Exact order of a single sparse permutation (lcm of disjoint cycle lengths), returning
# `order` (or 0 on Int overflow, with exact prime-power factors in `factors`).
function cyclic_sparse_order!(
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

# Exact Schreier-Sims group order on the active moved points of a CSR generator list,
# delegating to `bsgs`. Populates `factors` (when overflowed) and returns the `Int` order
# (0 on overflow).
function sparse_schreier_sims_order!(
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

    dense_gens = Vector{Vector{Int}}(undef, ng)
    @inbounds for k in 1:ng
        p = collect(1:k_active)
        for j in gen_offsets[k]:(gen_offsets[k + 1] - 1)
            u = Int(v_to_active[Int(gen_domain[j])])
            w = Int(v_to_active[Int(gen_images[j])])
            p[u] = w
        end
        dense_gens[k] = p
    end

    G = bsgs(k_active, dense_gens)
    empty!(factors)
    order = 1
    @inbounds for lvl in eachindex(G.base)
        ol = bsgs_level_orbit_size(G, lvl)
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
    automorphism_reset!(aut, m)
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
        s > 0 && automorphism_push_unsorted_generator!(aut, s)
    end

    automorphism_compute_orbits!(aut, m)
    num_proj = length(aut.gen_offsets) - 1
    if !has_outside_motion
        order = G.order
        factors = iszero(order) ? collect(Int, G.factors) : Int[]
    elseif num_proj == 0
        order = 1
        factors = Int[]
    elseif num_proj == 1
        factors = Int[]
        order = cyclic_sparse_order!(
            factors, aut.gen_domain, aut.gen_images, 1, length(aut.gen_domain)
        )
    else
        factors = Int[]
        order = sparse_schreier_sims_order!(
            factors, m, aut.gen_offsets, aut.gen_domain, aut.gen_images
        )
    end

    return AutomorphismGroup(
        m, order, factors, aut.orbits, aut.gen_offsets, aut.gen_domain, aut.gen_images
    )
end

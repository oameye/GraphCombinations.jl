# --- Exact group iteration, conjugation, and k-tuple / k-subset orbit enumeration ---

mutable struct BSGSIteratorState
    indices::Vector{Int}
    orbit_sizes::Vector{Int}
    prefix::Vector{Int}
    buf::Vector{Int}
    tmp::Vector{Int}
    done::Bool
end

function bsgs_iterator_apply_from!(
    G::PermutationBSGS, state::BSGSIteratorState, start_lvl::Int
)::Nothing
    n, L = G.n, length(G.base)
    prefix, buf, tmp, indices = state.prefix, state.buf, state.tmp, state.indices
    copyto!(buf, 1, prefix, (start_lvl - 1) * n + 1, n)
    @inbounds for lvl in start_lvl:L
        pt = Int(G.orbit_pts[G.orbit_offsets[lvl] + indices[lvl] - 1])
        base_pt = Int(G.base[lvl])
        pt != base_pt && apply_coset_left!(buf, tmp, G, (lvl - 1) * n, base_pt, pt)
        lvl < L && copyto!(prefix, lvl * n + 1, buf, 1, n)
    end
    return nothing
end

function bsgs_iterator_init(G::PermutationBSGS)::BSGSIteratorState
    n, L = G.n, length(G.base)
    orbit_sizes = Int[bsgs_level_orbit_size(G, lvl) for lvl in 1:L]
    prefix = Vector{Int}(undef, L * n)
    @inbounds for v in 1:n
        prefix[v] = v
    end
    state = BSGSIteratorState(
        ones(Int, L),
        orbit_sizes,
        prefix,
        Vector{Int}(undef, n),
        Vector{Int}(undef, n),
        false,
    )
    bsgs_iterator_apply_from!(G, state, 1)
    return state
end

function bsgs_iterator_advance!(G::PermutationBSGS, state::BSGSIteratorState)::Bool
    indices, orbit_sizes = state.indices, state.orbit_sizes
    L = length(indices)
    pos = L
    @inbounds while pos >= 1 && indices[pos] >= orbit_sizes[pos]
        pos -= 1
    end
    if pos == 0
        state.done = true
        return false
    end
    @inbounds indices[pos] += 1
    @inbounds for j in (pos + 1):L
        indices[j] = 1
    end
    bsgs_iterator_apply_from!(G, state, pos)
    return true
end

Base.eltype(::Type{PermutationBSGS}) = Vector{Int}
Base.IteratorSize(::Type{PermutationBSGS}) = Base.SizeUnknown()
Base.isempty(::PermutationBSGS)::Bool = false

function Base.iterate(G::PermutationBSGS)
    if isempty(G.base)
        return collect(1:(G.n)), BSGSIteratorState(Int[], Int[], Int[], Int[], Int[], true)
    end
    state = bsgs_iterator_init(G)
    return copy(state.buf), state
end

function Base.iterate(G::PermutationBSGS, state::BSGSIteratorState)
    (state.done || !bsgs_iterator_advance!(G, state)) && return nothing
    return copy(state.buf), state
end

"""
    foreach_permutation(f, G::PermutationBSGS)
    foreach_permutation(f, G::AutomorphismGroup)

Apply `f(p)` once to every permutation `p::Vector{Int}` in `G` in deterministic
stabilizer-chain odometer order, reusing a single `Vector{Int}` buffer across elements (zero
bytes per element after setup; callers must not resize `p` and must `copy(p)` to retain it).

# Examples

```jldoctest
julia> G = bsgs(3, [[2, 3, 1]]);

julia> let perms = Vector{Vector{Int}}()
           foreach_permutation(p -> push!(perms, copy(p)), G)
           sort(perms)
       end
3-element Vector{Vector{Int64}}:
 [1, 2, 3]
 [2, 3, 1]
 [3, 1, 2]
```

See also [`PermutationBSGS`](@ref), [`AutomorphismGroup`](@ref), [`bsgs`](@ref),
[`group_order`](@ref).
"""
function foreach_permutation(f::F, G::PermutationBSGS)::Nothing where {F}
    if isempty(G.base)
        f(collect(1:(G.n)))
        return nothing
    end
    state = bsgs_iterator_init(G)
    f(state.buf)
    while bsgs_iterator_advance!(G, state)
        f(state.buf)
    end
    return nothing
end

function foreach_permutation(f::F, G::AutomorphismGroup)::Nothing where {F}
    return foreach_permutation(f, bsgs(G))
end

# --- Group conjugation and pullback relabeling ---

function conjugate_automorphism_group(
    G::AutomorphismGroup, p_i32::Vector{Int32}
)::AutomorphismGroup{Vector{Int},Vector{Int32}}
    n = G.num_vertices
    rep_min = fill(n + 1, n)
    old_orbs = G.orbits
    @inbounds for v in 1:n
        r = old_orbs[v]
        pv = Int(p_i32[v])
        pv < rep_min[r] && (rep_min[r] = pv)
    end
    new_orbs = Vector{Int}(undef, n)
    @inbounds for v in 1:n
        new_orbs[Int(p_i32[v])] = rep_min[old_orbs[v]]
    end

    ng = num_generators(G)
    new_gen_offsets = ng == 0 ? Int[1] : collect(Int, G.gen_offsets)
    total_nnz = @inbounds new_gen_offsets[ng + 1] - 1
    new_gen_domain = Vector{Int32}(undef, total_nnz)
    new_gen_images = Vector{Int32}(undef, total_nnz)
    old_dom, old_img = G.gen_domain, G.gen_images
    @inbounds for k in 1:ng
        lo, hi = new_gen_offsets[k], new_gen_offsets[k + 1] - 1
        for idx in lo:hi
            new_gen_domain[idx] = p_i32[Int(old_dom[idx])]
            new_gen_images[idx] = p_i32[Int(old_img[idx])]
        end
        lo < hi && sort_sparse_pairs!(new_gen_domain, new_gen_images, lo, hi)
    end
    factors = iszero(G.order) ? collect(Int, G.factors) : Int[]
    return AutomorphismGroup(
        n, G.order, factors, new_orbs, new_gen_offsets, new_gen_domain, new_gen_images
    )
end

function invert_validated_permutation(
    p::AbstractVector{<:Integer}, n::Int, context::String
)::Vector{Int32}
    p_i32 = validate_and_convert_permutation(p, n, context, "permutation")
    inv_p = Vector{Int32}(undef, n)
    @inbounds for i in 1:n
        inv_p[Int(p_i32[i])] = Int32(i)
    end
    return inv_p
end

"""
    conjugate(G::AutomorphismGroup, p::AbstractVector{<:Integer}) -> AutomorphismGroup
    conjugate(G::PermutationBSGS, p::AbstractVector{<:Integer}) -> PermutationBSGS

Return the conjugated permutation group ``p G p^{-1}`` acting on `1:n`: if ``g \\in G`` maps
``v \\mapsto g(v)``, then the conjugate maps ``p[v] \\mapsto p[g(v)]``.

Validates that `p` is a bijection on `1:n`, throwing `ArgumentError` otherwise. For a
[`PermutationBSGS`](@ref), base points, strong generators, Schreier trees, and any tracked
`Z_2` sign character are conjugated directly without re-running Schreier-Sims.

# Examples

```jldoctest
julia> G = bsgs(4, [[2, 1, 3, 4]]);

julia> H = conjugate(G, [3, 4, 1, 2]);

julia> [1, 2, 4, 3] in H, [2, 1, 3, 4] in H
(true, false)
```

See also [`AutomorphismGroup`](@ref), [`PermutationBSGS`](@ref), [`relabel`](@ref),
[`canonical_form`](@ref).
"""
function conjugate(
    G::AutomorphismGroup, p::AbstractVector{<:Integer}
)::AutomorphismGroup{Vector{Int},Vector{Int32}}
    p_i32 = validate_and_convert_permutation(p, G.num_vertices, "conjugate", "permutation")
    return conjugate_automorphism_group(G, p_i32)
end

function conjugate(G::PermutationBSGS, p::AbstractVector{<:Integer})::PermutationBSGS
    return bsgs_conjugate(
        G, validate_and_convert_permutation(p, G.n, "conjugate", "permutation")
    )
end

"""
    relabel(G::AutomorphismGroup, p::AbstractVector{<:Integer}) -> AutomorphismGroup
    relabel(G::PermutationBSGS, p::AbstractVector{<:Integer}) -> PermutationBSGS

Relabel the vertices acted on by `G` using the same pullback convention as
[`relabel`](@ref)`(g, p)`: new vertex `i` corresponds to old vertex `p[i]`, so
`relabel(G, canonical_permutation(c))` is the automorphism group of
[`canonical_form`](@ref)`(g, c)`. Equivalently, `conjugate(G, invperm(p))`. Throws
`ArgumentError` if `p` is not a permutation of `1:group_degree(G)`.

# Examples

```jldoctest
julia> g = ColoredGraph(4, [1 => 2, 2 => 3, 3 => 4]);

julia> c, G = canonicalize_with_group(g);

julia> G_can = relabel(G, canonical_permutation(c));

julia> orbits(G_can) == orbits(automorphism_group(canonical_form(g, c)))
true
```

See also [`conjugate`](@ref), [`canonical_permutation`](@ref), [`canonical_form`](@ref).
"""
function relabel(
    G::AutomorphismGroup, p::AbstractVector{<:Integer}
)::AutomorphismGroup{Vector{Int},Vector{Int32}}
    return conjugate_automorphism_group(
        G, invert_validated_permutation(p, G.num_vertices, "relabel")
    )
end

function relabel(G::PermutationBSGS, p::AbstractVector{<:Integer})::PermutationBSGS
    return bsgs_conjugate(G, invert_validated_permutation(p, G.n, "relabel"))
end

# --- Exact k-tuple and k-subset orbit enumeration ---

function tuple_orbit_recurse!(
    f::F,
    G::PermutationBSGS,
    buf::Vector{Int},
    out_buf::Vector{Int},
    used::BitVector,
    depth::Int,
    k::Int,
    n::Int,
)::Nothing where {F}
    triv = isempty(G.base)
    orbs = triv ? Int[] : orbits(G)
    @inbounds for v in 1:n
        (used[v] || (!triv && orbs[v] != v)) && continue
        buf[depth] = v
        if depth == k
            copyto!(out_buf, buf)
            f(out_buf)
        else
            used[v] = true
            sub_G = triv ? G : stabilizer(G, v)
            tuple_orbit_recurse!(f, sub_G, buf, out_buf, used, depth + 1, k, n)
            used[v] = false
        end
    end
    return nothing
end

struct SubsetLexScratch
    orbs_chain::Vector{Vector{Int}}
    rebased_chain::Vector{PermutationBSGS}
    stab_chain::Vector{PermutationBSGS}
    u_stack::Vector{Int}
    lb_buf::Vector{Int}
    word_ids::Vector{Int32}
end

function SubsetLexScratch(G::PermutationBSGS, max_m::Int)::SubsetLexScratch
    orbs_chain = Vector{Vector{Int}}(undef, max_m)
    rebased_chain = Vector{PermutationBSGS}(undef, max_m)
    stab_chain = Vector{PermutationBSGS}(undef, max_m)
    if max_m >= 1
        @inbounds stab_chain[1] = G
        @inbounds orbs_chain[1] = orbits(G)
    end
    return SubsetLexScratch(
        orbs_chain,
        rebased_chain,
        stab_chain,
        Vector{Int}(undef, (max_m * (max_m + 1)) ÷ 2),
        Vector{Int}(undef, max_m),
        Vector{Int32}(undef, 32),
    )
end

function subset_lex_advance_level!(scratch::SubsetLexScratch, lvl::Int, s_pt::Int)::Nothing
    H = @inbounds scratch.stab_chain[lvl]
    if isempty(H.base) || !point_is_moved(H, s_pt)
        @inbounds scratch.rebased_chain[lvl] = H
        @inbounds scratch.stab_chain[lvl + 1] = H
        @inbounds scratch.orbs_chain[lvl + 1] = scratch.orbs_chain[lvl]
    else
        R = bsgs_rebase_single_first(H, s_pt)
        H_next = bsgs_drop_prefix(R, 2)
        @inbounds scratch.rebased_chain[lvl] = R
        @inbounds scratch.stab_chain[lvl + 1] = H_next
        @inbounds scratch.orbs_chain[lvl + 1] = orbits(H_next)
    end
    return nothing
end

# Exact branch-and-bound on the pointwise stabilizer chain of `subset[1:m]`: returns `true`
# iff some `h in G_{subset[1:(j-1)]}` satisfies `sort(h(U)) <_{lex} subset[j:m]`.
function subset_search_smaller!(
    scratch::SubsetLexScratch, subset::Vector{Int}, m::Int, j::Int, u_off::Int
)::Bool
    r = m - j + 1
    target = @inbounds subset[j]
    orbs_j = @inbounds scratch.orbs_chain[j]
    u_stack, lb_buf = scratch.u_stack, scratch.lb_buf

    @inbounds for idx in 1:r
        orb_min = orbs_j[u_stack[u_off + idx]]
        orb_min < target && return true
        lb_buf[idx] = orb_min
    end
    j == m && return false

    @inbounds for i in 2:r
        key = lb_buf[i]
        p = i - 1
        while p >= 1 && lb_buf[p] > key
            lb_buf[p + 1] = lb_buf[p]
            p -= 1
        end
        lb_buf[p + 1] = key
    end

    @inbounds cur_b = lb_buf[1]
    cur_b > target && return false
    can_beat = false
    @inbounds for t in 2:r
        nxt_b = lb_buf[t]
        cur_b = nxt_b > cur_b ? nxt_b : cur_b + 1
        st = subset[j + t - 1]
        if cur_b < st
            can_beat = true
            break
        elseif cur_b > st
            return false
        end
    end
    can_beat || return false

    next_off = u_off + r
    R = @inbounds scratch.rebased_chain[j]
    sgen, sprev, word_ids = R.schreier_gen, R.schreier_prev, scratch.word_ids
    @inbounds for idx in 1:r
        u = u_stack[u_off + idx]
        orbs_j[u] == target || continue
        wlen = if u == target
            0
        else
            append_inverse_coset_word!(word_ids, sgen, sprev, 0, u, target, 0)
        end
        out_pos = next_off
        for q in 1:r
            q == idx && continue
            out_pos += 1
            w = u_stack[u_off + q]
            u_stack[out_pos] = wlen == 0 ? w : sparse_perm_eval_word(R, word_ids, wlen, w)
        end
        subset_search_smaller!(scratch, subset, m, j + 1, next_off) && return true
    end
    return false
end

function subset_orbit_recurse!(
    f::F,
    scratch::SubsetLexScratch,
    buf::Vector{Int},
    out_buf::Vector{Int},
    depth::Int,
    start_v::Int,
    k::Int,
    n::Int,
    triv::Bool,
)::Nothing where {F}
    max_v = n - (k - depth)
    orbs_d = @inbounds scratch.orbs_chain[depth]
    u_stack = scratch.u_stack
    @inbounds for v in start_v:max_v
        (!triv && orbs_d[v] != v) && continue
        buf[depth] = v
        if !triv && depth >= 2
            copyto!(u_stack, 1, buf, 1, depth)
            subset_search_smaller!(scratch, buf, depth, 1, 0) && continue
        end
        if depth == k
            copyto!(out_buf, buf)
            f(out_buf)
        else
            !triv && subset_lex_advance_level!(scratch, depth, v)
            subset_orbit_recurse!(f, scratch, buf, out_buf, depth + 1, v + 1, k, n, triv)
        end
    end
    return nothing
end

"""
    foreach_orbit_representative(f, G::PermutationBSGS, k::Integer; ordered=false)
    foreach_orbit_representative(f, G::AutomorphismGroup, k::Integer; ordered=false)

Apply `f(rep)` once to the canonical (lexicographically smallest) representative
`rep::Vector{Int}` of length `k` from each orbit of `G` acting on unordered `k`-subsets
(`ordered = false`, default) or ordered `k`-tuples of distinct points (`ordered = true`) in
`1:n`.

Throws `ArgumentError` if `k < 0`; calls `f(Int[])` once when `k == 0`, and does not call `f`
when `k > n`. Reuses one `Vector{Int}` buffer across calls (`copy(rep)` to retain).

# Examples

```jldoctest
julia> G = bsgs(4, [[2, 3, 4, 1]]);

julia> let subsets = Vector{Vector{Int}}()
           foreach_orbit_representative(s -> push!(subsets, copy(s)), G, 2)
           subsets
       end
2-element Vector{Vector{Int64}}:
 [1, 2]
 [1, 3]
```

See also [`orbit_representatives`](@ref), [`PermutationBSGS`](@ref), [`stabilizer`](@ref).
"""
Base.@constprop :aggressive function foreach_orbit_representative(
    f::F, G::PermutationBSGS, k::Integer; ordered::Bool=false
)::Nothing where {F}
    k < 0 && throw(ArgumentError("orbit size k must be non-negative, got $k"))
    n = G.n
    if iszero(k)
        f(Int[])
        return nothing
    end
    k > n && return nothing
    k_int = Int(k)
    buf = Vector{Int}(undef, k_int)
    out_buf = Vector{Int}(undef, k_int)
    if ordered
        tuple_orbit_recurse!(f, G, buf, out_buf, falses(n), 1, k_int, n)
    else
        triv = isempty(G.base)
        scratch = SubsetLexScratch(G, k_int)
        if triv
            @inbounds for d in 2:k_int
                scratch.orbs_chain[d] = scratch.orbs_chain[1]
            end
        end
        subset_orbit_recurse!(f, scratch, buf, out_buf, 1, 1, k_int, n, triv)
    end
    return nothing
end

Base.@constprop :aggressive function foreach_orbit_representative(
    f::F, G::AutomorphismGroup, k::Integer; ordered::Bool=false
)::Nothing where {F}
    return foreach_orbit_representative(f, bsgs(G), k; ordered)
end

"""
    orbit_representatives(G::PermutationBSGS, k::Integer; ordered=false) -> Vector{Vector{Int}}
    orbit_representatives(G::AutomorphismGroup, k::Integer; ordered=false) -> Vector{Vector{Int}}

Return the canonical (lexicographically smallest) representative of each orbit of `G` acting on
unordered `k`-subsets (`ordered = false`, default) or ordered `k`-tuples of distinct points
(`ordered = true`) in `1:n`.

Throws `ArgumentError` if `k < 0`. Returns `[Int[]]` when `k == 0` and an empty vector when
`k > n`.

# Examples

```jldoctest
julia> G = bsgs(4, [[2, 3, 4, 1]]);

julia> orbit_representatives(G, 2), orbit_representatives(G, 2; ordered=true)
([[1, 2], [1, 3]], [[1, 2], [1, 3], [1, 4]])
```

See also [`foreach_orbit_representative`](@ref), [`PermutationBSGS`](@ref), [`orbits`](@ref).
"""
Base.@constprop :aggressive function orbit_representatives(
    G::PermutationBSGS, k::Integer; ordered::Bool=false
)::Vector{Vector{Int}}
    reps = Vector{Vector{Int}}()
    foreach_orbit_representative(G, k; ordered) do rep
        return push!(reps, copy(rep))
    end
    return reps
end

Base.@constprop :aggressive function orbit_representatives(
    G::AutomorphismGroup, k::Integer; ordered::Bool=false
)::Vector{Vector{Int}}
    return orbit_representatives(bsgs(G), k; ordered)
end

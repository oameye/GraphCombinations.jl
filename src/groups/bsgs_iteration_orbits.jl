# --- Exact group iteration, conjugation, and k-tuple / k-subset orbit enumeration ---

# Concrete odometer state for iterating over a `PermutationBSGS` stabilizer chain.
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
    n = G.n
    L = length(G.base)
    prefix = state.prefix
    buf = state.buf
    tmp = state.tmp
    indices = state.indices

    start_off = (start_lvl - 1) * n
    @inbounds for v in 1:n
        buf[v] = prefix[start_off + v]
    end
    @inbounds for lvl in start_lvl:L
        pt = Int(G.orbit_pts[G.orbit_offsets[lvl] + indices[lvl] - 1])
        base_pt = Int(G.base[lvl])
        if pt != base_pt
            apply_coset_left!(buf, tmp, G, (lvl - 1) * n, base_pt, pt)
        end
        if lvl < L
            next_off = lvl * n
            for v in 1:n
                prefix[next_off + v] = buf[v]
            end
        end
    end
    return nothing
end

function bsgs_iterator_init(G::PermutationBSGS)::BSGSIteratorState
    n = G.n
    L = length(G.base)
    indices = ones(Int, L)
    orbit_sizes = Vector{Int}(undef, L)
    @inbounds for lvl in 1:L
        orbit_sizes[lvl] = bsgs_level_orbit_size(G, lvl)
    end
    prefix = Vector{Int}(undef, L * n)
    @inbounds for v in 1:n
        prefix[v] = v
    end
    buf = Vector{Int}(undef, n)
    tmp = Vector{Int}(undef, n)
    state = BSGSIteratorState(indices, orbit_sizes, prefix, buf, tmp, false)
    bsgs_iterator_apply_from!(G, state, 1)
    return state
end

function bsgs_iterator_advance!(G::PermutationBSGS, state::BSGSIteratorState)::Bool
    indices = state.indices
    orbit_sizes = state.orbit_sizes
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
        state = BSGSIteratorState(Int[], Int[], Int[], Int[], Int[], true)
        return collect(1:(G.n)), state
    end
    state = bsgs_iterator_init(G)
    return copy(state.buf), state
end

function Base.iterate(G::PermutationBSGS, state::BSGSIteratorState)
    state.done && return nothing
    bsgs_iterator_advance!(G, state) || return nothing
    return copy(state.buf), state
end

"""
    foreach_permutation(f, G::PermutationBSGS)
    foreach_permutation(f, G::AutomorphismGroup)

Apply `f(p)` once to every permutation `p::Vector{Int}` in `G` in deterministic stabilizer-chain
odometer order.

The same `Vector{Int}` buffer is reused across all elements, allocating zero bytes per element
after initial setup. Callers must not resize the yielded buffer and must `copy(p)` if
retaining permutations.

# Examples

```jldoctest
julia> G = bsgs(3, [[2, 3, 1]]);

julia> perms = Vector{Vector{Int}}();

julia> foreach_permutation(p -> push!(perms, copy(p)), G);

julia> sort(perms)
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
        buf = collect(1:(G.n))
        f(buf)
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

# --- Group conjugation ---

"""
    conjugate(G::AutomorphismGroup, p::AbstractVector{<:Integer}) -> AutomorphismGroup
    conjugate(G::PermutationBSGS, p::AbstractVector{<:Integer}) -> PermutationBSGS

Return the conjugated permutation group ``p G p^{-1}`` acting on `1:n`: if ``g \\in G`` maps
``v \\mapsto g(v)``, then the corresponding element of `conjugate(G, p)` maps
``p[v] \\mapsto p[g(v)]``.

Validates that `p` is a bijection on `1:n`, throwing `ArgumentError` otherwise. For a
[`PermutationBSGS`](@ref), base points, strong generators, Schreier trees, and any tracked
`Z_2` sign character are conjugated directly without re-running Schreier-Sims.

Because [`relabel`](@ref)`(g, q)` places old vertex `q[i]` at position `i` (moving old vertex
`v` to `invperm(q)[v]`), the automorphism group of `relabel(g, q)` is
`conjugate(automorphism_group(g), invperm(q))`. In particular, for
`c, G = canonicalize_with_group(g)`, the automorphism group of [`canonical_form`](@ref)`(g, c)`
is `conjugate(G, invperm(canonical_permutation(c)))`.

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
    n = G.num_vertices
    p_i32 = validate_and_convert_permutation(p, n, "conjugate", "permutation")

    rep_min = fill(n + 1, n)
    old_orbs = G.orbits
    @inbounds for v in 1:n
        r = old_orbs[v]
        pv = Int(p_i32[v])
        if pv < rep_min[r]
            rep_min[r] = pv
        end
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
    old_dom = G.gen_domain
    old_img = G.gen_images
    @inbounds for k in 1:ng
        lo = new_gen_offsets[k]
        hi = new_gen_offsets[k + 1] - 1
        for idx in lo:hi
            new_gen_domain[idx] = p_i32[Int(old_dom[idx])]
            new_gen_images[idx] = p_i32[Int(old_img[idx])]
        end
        if lo < hi
            sort_sparse_pairs!(new_gen_domain, new_gen_images, lo, hi)
        end
    end

    factors = iszero(G.order) ? collect(Int, G.factors) : Int[]
    return AutomorphismGroup(
        n, G.order, factors, new_orbs, new_gen_offsets, new_gen_domain, new_gen_images
    )
end

function conjugate(G::PermutationBSGS, p::AbstractVector{<:Integer})::PermutationBSGS
    p_i32 = validate_and_convert_permutation(p, G.n, "conjugate", "permutation")
    return bsgs_conjugate(G, p_i32)
end

function invert_validated_permutation(
    p::AbstractVector{<:Integer}, n::Int, context::AbstractString
)::Vector{Int32}
    p_i32 = validate_and_convert_permutation(p, n, context, "permutation")
    inv_p = Vector{Int32}(undef, n)
    @inbounds for i in 1:n
        inv_p[Int(p_i32[i])] = Int32(i)
    end
    return inv_p
end

"""
    relabel(G::AutomorphismGroup, p::AbstractVector{<:Integer}) -> AutomorphismGroup
    relabel(G::PermutationBSGS, p::AbstractVector{<:Integer}) -> PermutationBSGS

Relabel the vertices acted on by `G` using the same pullback convention as
[`relabel`](@ref)`(g, p)`: new vertex `i` corresponds to old vertex `p[i]`, so
`relabel(automorphism_group(g), p)` is the automorphism group of `relabel(g, p)` and
`relabel(G, canonical_permutation(c))` is the automorphism group of
[`canonical_form`](@ref)`(g, c)`.

Equivalently, `relabel(G, p)` computes `conjugate(G, invperm(p))`. Throws `ArgumentError` if
`p` is not a permutation of `1:group_degree(G)`.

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
    inv_p = invert_validated_permutation(p, G.num_vertices, "relabel")
    return conjugate(G, inv_p)
end

function relabel(G::PermutationBSGS, p::AbstractVector{<:Integer})::PermutationBSGS
    inv_p = invert_validated_permutation(p, G.n, "relabel")
    return bsgs_conjugate(G, inv_p)
end

# --- Exact k-tuple orbit enumeration ---

function tuple_orbit_recurse_trivial!(
    f::F,
    buf::Vector{Int},
    out_buf::Vector{Int},
    used::BitVector,
    depth::Int,
    k::Int,
    n::Int,
)::Nothing where {F}
    @inbounds for v in 1:n
        used[v] && continue
        buf[depth] = v
        if depth == k
            copyto!(out_buf, buf)
            f(out_buf)
        else
            used[v] = true
            tuple_orbit_recurse_trivial!(f, buf, out_buf, used, depth + 1, k, n)
            used[v] = false
        end
    end
    return nothing
end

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
    if isempty(G.base)
        return tuple_orbit_recurse_trivial!(f, buf, out_buf, used, depth, k, n)
    end
    orbs = orbits(G)
    @inbounds for v in 1:n
        (used[v] || orbs[v] != v) && continue
        buf[depth] = v
        if depth == k
            copyto!(out_buf, buf)
            f(out_buf)
        else
            used[v] = true
            sub_G = stabilizer(G, v)
            tuple_orbit_recurse!(f, sub_G, buf, out_buf, used, depth + 1, k, n)
            used[v] = false
        end
    end
    return nothing
end

function foreach_tuple_orbit_impl(f::F, G::PermutationBSGS, k::Integer)::Nothing where {F}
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
    used = falses(n)
    tuple_orbit_recurse!(f, G, buf, out_buf, used, 1, k_int, n)
    return nothing
end

# --- Exact k-subset orbit enumeration via prefix-hereditary orderly generation ---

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
    stack_len = (max_m * (max_m + 1)) ÷ 2
    return SubsetLexScratch(
        orbs_chain,
        rebased_chain,
        stab_chain,
        Vector{Int}(undef, stack_len),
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

# Exact branch-and-bound search on the pre-built pointwise stabilizer chain of `subset[1:m]`.
# Returns `true` iff there exists `h in G_{subset[1], ..., subset[j-1]}` such that
# `sort(h(U)) <_{lex} subset[j:m]`, where `U = u_stack[(u_off + 1):(u_off + m - j + 1)]`.
function subset_search_smaller!(
    scratch::SubsetLexScratch, subset::Vector{Int}, m::Int, j::Int, u_off::Int
)::Bool
    r = m - j + 1
    target = @inbounds subset[j]
    orbs_j = @inbounds scratch.orbs_chain[j]
    u_stack = scratch.u_stack
    lb_buf = scratch.lb_buf

    @inbounds for idx in 1:r
        u = u_stack[u_off + idx]
        orb_min = orbs_j[u]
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
    sgen = R.schreier_gen
    sprev = R.schreier_prev
    word_ids = scratch.word_ids

    @inbounds for idx in 1:r
        u = u_stack[u_off + idx]
        orbs_j[u] == target || continue
        if u == target
            out_pos = next_off
            for q in 1:r
                q == idx && continue
                out_pos += 1
                u_stack[out_pos] = u_stack[u_off + q]
            end
        else
            wlen = append_inverse_coset_word!(word_ids, sgen, sprev, 0, u, target, 0)
            out_pos = next_off
            for q in 1:r
                q == idx && continue
                out_pos += 1
                w = u_stack[u_off + q]
                u_stack[out_pos] = sparse_perm_eval_word(R, word_ids, wlen, w)
            end
        end
        if subset_search_smaller!(scratch, subset, m, j + 1, next_off)
            return true
        end
    end
    return false
end

function subset_orbit_recurse_trivial!(
    f::F, buf::Vector{Int}, out_buf::Vector{Int}, depth::Int, start_v::Int, k::Int, n::Int
)::Nothing where {F}
    max_v = n - (k - depth)
    @inbounds for v in start_v:max_v
        buf[depth] = v
        if depth == k
            copyto!(out_buf, buf)
            f(out_buf)
        else
            subset_orbit_recurse_trivial!(f, buf, out_buf, depth + 1, v + 1, k, n)
        end
    end
    return nothing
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
)::Nothing where {F}
    max_v = n - (k - depth)
    orbs_d = @inbounds scratch.orbs_chain[depth]
    u_stack = scratch.u_stack
    @inbounds for v in start_v:max_v
        orbs_d[v] == v || continue
        buf[depth] = v
        if depth >= 2
            for i in 1:depth
                u_stack[i] = buf[i]
            end
            subset_search_smaller!(scratch, buf, depth, 1, 0) && continue
        end
        if depth == k
            copyto!(out_buf, buf)
            f(out_buf)
        else
            subset_lex_advance_level!(scratch, depth, v)
            subset_orbit_recurse!(f, scratch, buf, out_buf, depth + 1, v + 1, k, n)
        end
    end
    return nothing
end

function foreach_subset_orbit_impl(f::F, G::PermutationBSGS, k::Integer)::Nothing where {F}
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
    if isempty(G.base)
        subset_orbit_recurse_trivial!(f, buf, out_buf, 1, 1, k_int, n)
        return nothing
    end
    scratch = SubsetLexScratch(G, k_int)
    subset_orbit_recurse!(f, scratch, buf, out_buf, 1, 1, k_int, n)
    return nothing
end

"""
    foreach_orbit_representative(f, G::PermutationBSGS, k::Integer; ordered=false)
    foreach_orbit_representative(f, G::AutomorphismGroup, k::Integer; ordered=false)

Apply `f(rep)` once to the canonical (lexicographically smallest) representative
`rep::Vector{Int}` of length `k` from each orbit of `G` acting on `1:n`.

When `ordered = false` (default), enumerates orbits on unordered `k`-subsets (each `rep` is
sorted) via prefix-hereditary orderly generation on the BSGS stabilizer chain without
enumerating `G`. When `ordered = true`, enumerates orbits on ordered `k`-tuples of distinct
points. Throws `ArgumentError` if `k < 0`; calls `f(Int[])` once when `k == 0`, and calls `f`
zero times when `k > n`. The same `Vector{Int}` buffer is reused across calls; callers must
not resize it and must `copy(rep)` if retaining representatives.

# Examples

```jldoctest
julia> G = bsgs(4, [[2, 3, 4, 1]]);

julia> subsets = Vector{Vector{Int}}();

julia> foreach_orbit_representative(s -> push!(subsets, copy(s)), G, 2);

julia> subsets
2-element Vector{Vector{Int64}}:
 [1, 2]
 [1, 3]
```

See also [`orbit_representatives`](@ref), [`PermutationBSGS`](@ref), [`stabilizer`](@ref).
"""
Base.@constprop :aggressive function foreach_orbit_representative(
    f::F, G::PermutationBSGS, k::Integer; ordered::Bool=false
)::Nothing where {F}
    if ordered
        return foreach_tuple_orbit_impl(f, G, k)
    end
    return foreach_subset_orbit_impl(f, G, k)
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

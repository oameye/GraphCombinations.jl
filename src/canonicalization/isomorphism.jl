# --- Public canonical hashing and 5-stage isomorphism entry points ---

"""
    canonical_hash128!(ws, g) -> UInt128
    canonical_hash128!(ws, g, c) -> UInt128

Compute a 128-bit isomorphism-invariant hash of `g` using the reusable workspace `ws`, without
materializing [`canonical_form`](@ref).

When a [`Canonicalization`](@ref) `c` of `g` is already available, passing `c` hashes the
canonical edge stream directly without a second search. Isomorphic graphs always produce the
same `UInt128` digest. After warmup, repeated calls allocate zero bytes.

See also [`canonical_hash128`](@ref), [`CanonicalizationWorkspace`](@ref).
"""
function canonical_hash128!(
    ws::CanonicalizationWorkspace, g::ColoredMultigraph{D}, c::Canonicalization
)::UInt128 where {D}
    return canonical_hash128_core!(ws.hash, g, canonical_permutation(c), c.rank)
end

function canonical_hash128!(
    ws::CanonicalizationWorkspace, g::ColoredMultigraph{D}
)::UInt128 where {D}
    c = canonicalize!(ws, g)
    return canonical_hash128!(ws, g, c)
end

function canonical_hash128!(
    ws::CanonicalizationWorkspace,
    b::GraphBuilder{ColoredMultigraph{D}},
    c::Canonicalization,
)::UInt128 where {D}
    g_view = materialize_builder_csr!(ws.builder, b)
    return canonical_hash128!(ws, g_view, c)
end

function canonical_hash128!(
    ws::CanonicalizationWorkspace, b::GraphBuilder{ColoredMultigraph{D}}
)::UInt128 where {D}
    g_view = materialize_builder_csr!(ws.builder, b)
    return canonical_hash128!(ws, g_view)
end

"""
    canonical_hash128(g) -> UInt128

Return a 128-bit isomorphism-invariant hash of `g`, where `g` is a [`ColoredMultigraph`](@ref)
or a [`GraphBuilder`](@ref).

Two isomorphic graphs always receive the same `UInt128` digest without materializing
[`canonical_form`](@ref). Loops use [`canonical_hash128!`](@ref) with a reusable
[`CanonicalizationWorkspace`](@ref).

# Examples
```jldoctest
julia> g = ColoredGraph(6, [i => mod1(i + 1, 6) for i in 1:6]);

julia> canonical_hash128(g) == canonical_hash128(relabel(g, [4, 1, 6, 3, 5, 2]))
true
```

See also [`canonical_hash128!`](@ref), [`canonical_form`](@ref).
"""
function canonical_hash128(g::Union{ColoredMultigraph,GraphBuilder})::UInt128
    return canonical_hash128!(CanonicalizationWorkspace(), g)
end

# Runs the 5-stage isomorphism pipeline using `ws` with zero warmed allocations.
# When returning `true` with `need_map = true`, `ws.hash.colors_a[1:n]` holds `phi`
# where `phi[u]` is the vertex in `h` corresponding to vertex `u` in `g`.
function verify_isomorphic!(
    ws::CanonicalizationWorkspace,
    g::ColoredMultigraph{D},
    h::ColoredMultigraph{D},
    need_map::Bool,
)::Bool where {D}
    hs = ws.hash
    verdict = verify_isomorphic_prefilter!(hs, g, h, need_map)
    verdict != Int8(0) && return verdict == Int8(1)

    # Stage 3: Single-workspace canonicalization and group-order match.
    n = num_vertices(g)
    cg = canonicalize!(ws, g)
    order_g = cg.order
    rank_g = hs.rank_g
    length(rank_g) < n && resize!(rank_g, n)
    crank_g = cg.rank
    @inbounds for u in 1:n
        rank_g[u] = crank_g[u]
    end

    ch = canonicalize!(ws, h)
    order_g == ch.order || return false

    return verify_isomorphic_candidate!(hs, g, h, ch.permutation)
end

"""
    is_isomorphic!(ws, g, h) -> Bool

Test whether `g` and `h` are isomorphic using the reusable workspace `ws`, preserving vertex
and edge colors.

Fast structural, degree-multiset, and 1-WL invariant filters reject most non-isomorphic pairs
in linear time before canonicalization; matching candidates are verified directly against the
adjacency lists without calling [`relabel`](@ref). After warmup, repeated calls allocate zero
bytes.

See also [`is_isomorphic`](@ref), [`isomorphism!`](@ref), [`CanonicalizationWorkspace`](@ref).
"""
function is_isomorphic!(
    ws::CanonicalizationWorkspace, g::ColoredMultigraph{D}, h::ColoredMultigraph{D}
)::Bool where {D}
    return verify_isomorphic!(ws, g, h, false)
end

function is_isomorphic!(
    ::CanonicalizationWorkspace, ::ColoredMultigraph, ::ColoredMultigraph
)::Bool
    return false
end

"""
    is_isomorphic(g, h) -> Bool

Return whether the graphs `g` and `h` are isomorphic, preserving vertex and edge colors.

Loops use [`is_isomorphic!`](@ref) with a reusable [`CanonicalizationWorkspace`](@ref).

# Examples

```jldoctest
julia> g = ColoredGraph([1, 1, 2], [1 => 3, 2 => 3]);

julia> h = ColoredGraph([2, 1, 1], [1 => 2, 1 => 3]);

julia> is_isomorphic(g, h)
true
```

See also [`is_isomorphic!`](@ref), [`isomorphism`](@ref), [`canonical_form`](@ref).
"""
function is_isomorphic(g::ColoredMultigraph{D}, h::ColoredMultigraph{D})::Bool where {D}
    return is_isomorphic!(CanonicalizationWorkspace(), g, h)
end

is_isomorphic(::ColoredMultigraph, ::ColoredMultigraph)::Bool = false

"""
    isomorphism!(out::Vector{Int}, ws, g, h) -> Bool

Find an isomorphism `p` with `relabel(g, p) == h` using the reusable workspace `ws`.

Writes `p` into `out` (resizing `out` to `num_vertices(g)`, including `0` for isomorphic empty
graphs) and returns `true` when `g` and `h` are isomorphic; returns `false` and leaves `out`
untouched otherwise. After warmup with `length(out) == num_vertices(g)`, repeated calls allocate
zero bytes.

See also [`isomorphism`](@ref), [`is_isomorphic!`](@ref), [`relabel`](@ref).
"""
function isomorphism!(
    out::Vector{Int},
    ws::CanonicalizationWorkspace,
    g::ColoredMultigraph{D},
    h::ColoredMultigraph{D},
)::Bool where {D}
    verify_isomorphic!(ws, g, h, true) || return false
    n = num_vertices(g)
    length(out) != n && resize!(out, n)
    phi = ws.hash.colors_a
    @inbounds for u in 1:n
        out[phi[u]] = u
    end
    return true
end

function isomorphism!(
    ::Vector{Int}, ::CanonicalizationWorkspace, ::ColoredMultigraph, ::ColoredMultigraph
)::Bool
    return false
end

"""
    isomorphism(g, h) -> Tuple{Bool,Vector{Int}}

Return `(true, p)` where `p` satisfies `relabel(g, p) == h` if `g` and `h` are isomorphic, or
`(false, Int[])` if they are not.

Isomorphic empty (0-vertex) graphs of the same directedness return `(true, Int[])`, whereas
non-isomorphic pairs (including mixed-directedness 0-vertex graphs) return `(false, Int[])`.
Isomorphisms preserve vertex and edge colors. Loops use [`isomorphism!`](@ref) with a reusable
[`CanonicalizationWorkspace`](@ref).

# Examples
```jldoctest
julia> g, h = ColoredGraph([1, 2], [1 => 2]), ColoredGraph([2, 1], [1 => 2]);

julia> isomorphism(g, h)
(true, [2, 1])
```

See also [`isomorphism!`](@ref), [`is_isomorphic`](@ref), [`relabel`](@ref).
"""
function isomorphism(
    g::ColoredMultigraph{D}, h::ColoredMultigraph{D}
)::Tuple{Bool,Vector{Int}} where {D}
    out = Int[]
    ok = isomorphism!(out, CanonicalizationWorkspace(), g, h)
    return (ok, out)
end

function isomorphism(::ColoredMultigraph, ::ColoredMultigraph)::Tuple{Bool,Vector{Int}}
    return (false, Int[])
end

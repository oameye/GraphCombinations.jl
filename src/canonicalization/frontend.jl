# --- Verbs ---

function solve_dispatch!(
    ws::CanonicalizationWorkspace,
    frame::GraphFrame,
    depth::Int,
    ::Val{D},
    ::Val{NEED_CANON},
    ::Val{NEED_AUT},
)::Nothing where {D,NEED_CANON,NEED_AUT}
    n = frame.n
    if n == 0
        NEED_AUT && automorphism_reset!(ws.aut, 0)
        if NEED_CANON
            set_result!(ws, SLOT_EMPTY, 1, 0)
        else
            ws.res_order = 1
        end
        return nothing
    elseif n == 1
        if NEED_CANON
            ss = ws.structural
            resize!(ss.ord, 1)
            resize!(ss.rank, 1)
            @inbounds ss.ord[1] = 1
            @inbounds ss.rank[1] = 1
            empty!(ss.factors)
        end
        if NEED_AUT
            automorphism_reset!(ws.aut, 1)
            @inbounds ws.aut.orbits[1] = 1
        end
        if NEED_CANON
            set_result!(ws, SLOT_STRUCTURAL, 1, 0)
        else
            ws.res_order = 1
        end
        return nothing
    end
    g = frame_graph(frame, Val(D))
    flags = frame.flags
    if !NEED_CANON
        if uniform_edge_colors(g) && all_unit_multiplicities(g.multiplicities)
            if (!D && (g.num_edges == n - 1 || g.num_edges == n)) || (D && g.num_edges == n)
                order = try_canonicalize_structural_connected!(
                    ws.structural, g, n; need_canon=false, save_aut=true
                )
                if order >= 0
                    automorphism_from_structural!(ws, n, order)
                    ws.res_order = order
                    return nothing
                end
            end
            if !iszero(flags & FLAG_ALLOW_TWINS) && n >= 65
                q = detect_twins!(ws.twins, g, n)
                if n - q >= max(16, n >> 4)
                    frame.aux = q
                    return solve_twin_quotient!(
                        ws, frame, depth, 1, Val(D), Val(false), Val(true)
                    )
                end
                frame.flags = q == n ? (flags | FLAG_TWIN_FREE) : (flags & ~FLAG_TWIN_FREE)
                return solve_no_twins!(ws, frame, depth, Val(D), Val(false), Val(true))
            end
        end
    else
        enters_packed = should_use_packed(n, g.num_edges, Val(D))
        if !iszero(flags & FLAG_ALLOW_TWINS) &&
            !enters_packed &&
            129 <= n <= 8192 &&
            uniform_edge_colors(g) &&
            all_unit_multiplicities(g.multiplicities)
            if !D && (g.num_edges == n - 1 || g.num_edges == n)
                ss = ws.structural
                struct_order = try_canonicalize_structural_connected!(
                    ss, g, n; need_canon=true, save_aut=NEED_AUT
                )
                if struct_order >= 0
                    if NEED_AUT
                        automorphism_from_structural!(ws, n, struct_order)
                        set_result!(
                            ws, SLOT_STRUCTURAL, struct_order, length(ws.aut.factors)
                        )
                    else
                        set_result!(ws, SLOT_STRUCTURAL, struct_order, length(ss.factors))
                    end
                    return nothing
                end
            end
            if has_low_degree_diversity!(ws.twins, g, n)
                q = detect_twins!(ws.twins, g, n)
                if n - q >= max(16, n >> 4)
                    frame.aux = q
                    return solve_twin_quotient!(
                        ws, frame, depth, 1, Val(D), Val(true), Val(NEED_AUT)
                    )
                end
                if q == n
                    frame.flags = flags | FLAG_TWIN_FREE
                    return solve_no_twins!(
                        ws, frame, depth, Val(D), Val(true), Val(NEED_AUT)
                    )
                end
            end
        end
    end
    return solve_no_twins!(ws, frame, depth, Val(D), Val(NEED_CANON), Val(NEED_AUT))
end

"""
    canonicalize!(ws, g)
    canonicalize!(st::DynamicCanonicalState)

Canonicalize `g` with the workspace `ws`, or update and return the cached
[`Canonicalization`](@ref) of `st`.

For `canonicalize!(ws, g)`, `g` is a [`ColoredMultigraph`](@ref) or a [`GraphBuilder`](@ref);
a builder is not mutated. The result equals that of [`canonicalize`](@ref) and views `ws`
until the next call on `ws`. After warmup, repeated calls allocate zero bytes across graphs
and builders, with or without multiple edge colors, multi-edges, self-loops or disconnected
components.

For `canonicalize!(st)`, returns a zero-allocation view backed by `st`'s internal cache
buffers (valid until the next mutating edit or cache refresh on `st`).

See also [`CanonicalizationWorkspace`](@ref), [`canonicalize`](@ref),
[`DynamicCanonicalState`](@ref).
"""
function canonicalize!(ws::CanonicalizationWorkspace, g::ColoredMultigraph{D}) where {D}
    n = num_vertices(g)
    frame = load_frame!(ws, 1, g, n, FLAG_ALL_PREPROCESSING)
    solve_dispatch!(ws, frame, 1, Val(D), Val(true), Val(false))
    return result_canonical_view(ws, n)
end

@inline function try_packed_builder!(
    ws::CanonicalizationWorkspace,
    p::PackedRefinementScratch{N,W,I},
    b::GraphBuilder{ColoredMultigraph{D}},
    n::Int,
    can_peel::Bool,
)::Bool where {N,W,I<:Unsigned,D}
    packed_load_builder!(p, b, n) == 1 && !(can_peel && packed_has_degree1(p, n)) ||
        return false
    buffer = ws.buffers[1]
    general = ws.kernels[1].general
    canonicalize_directed_packed!(buffer, general, p, n, b.colors)
    return true
end

function canonicalize!(
    ws::CanonicalizationWorkspace, b::GraphBuilder{ColoredMultigraph{D}}
) where {D}
    n = length(b.colors)
    if n == 0
        empty = view(ws.empty_vec, 1:0)
        return Canonicalization(empty, empty, 1, empty)
    elseif n == 1
        ss = ws.structural
        resize!(ss.ord, 1)
        resize!(ss.rank, 1)
        @inbounds ss.ord[1] = 1
        @inbounds ss.rank[1] = 1
        empty!(ss.factors)
        return Canonicalization(
            view(ss.ord, 1:1), view(ss.rank, 1:1), 1, view(ss.factors, 1:0)
        )
    end
    m = length(b.sources)
    if n <= 128 && m >= n - 1 && (D || (m != n - 1 && m != n))
        reserve!(ws, n)
        kernel = ws.kernels[1]
        can_peel = !D && n >= 19 && m >= n
        solved = if n <= 64
            try_packed_builder!(ws, ensure_packed64!(kernel), b, n, can_peel)
        else
            try_packed_builder!(ws, ensure_packed128!(kernel), b, n, can_peel)
        end
        if solved
            buffer = ws.buffers[1]
            return Canonicalization(
                view(buffer.canonical_to_old, 1:n),
                view(buffer.old_to_canonical, 1:n),
                buffer.automorphism_order,
                view(kernel.general.order_factors, 1:(n + 1)),
            )
        end
    end
    g_view = materialize_builder_csr!(ws.builder, b)
    return canonicalize!(ws, g_view)
end

"""
    canonicalize(g)
    canonicalize(st::DynamicCanonicalState)

Return the canonical labeling of `g` and the order of its automorphism group as a
[`Canonicalization`](@ref).

`g` is a [`ColoredMultigraph`](@ref) or a [`GraphBuilder`](@ref); a builder is not mutated.
Isomorphisms preserve vertex colors and edge colors, and edges count with multiplicity. The
kernel is chosen from isomorphism invariants of `g`, so isomorphic graphs get the same
[`canonical_form`](@ref). A disconnected graph is canonicalized component by component, with
canonical positions still grouped by vertex color. Each call allocates its storage; loops use
[`canonicalize!`](@ref). On a [`DynamicCanonicalState`](@ref) `st`, returns a detached copy
that survives subsequent edits to `st`.

# Examples

```jldoctest
julia> g = ColoredGraph([1, 1, 2], [1 => 3, 2 => 3]);

julia> group_order(canonicalize(g))
2
```

See also [`canonicalize!`](@ref), [`canonical_form`](@ref), [`canonicalize_with_group`](@ref).
"""
function canonicalize(g::Union{ColoredMultigraph,GraphBuilder})
    return copy(canonicalize!(CanonicalizationWorkspace(), g))
end

"""
    canonical_form(g)

Return the canonical image of `g` as an immutable graph.

For a [`ColoredGraph`](@ref) or [`ColoredDiGraph`](@ref), returns a graph of the same type; for
a [`GraphBuilder`](@ref)`{G}`, returns a graph of type `G`. Two graphs are isomorphic exactly
when their canonical forms are equal. Pass an existing [`Canonicalization`](@ref) via
[`canonical_form(::ColoredMultigraph, ::Canonicalization)`](@ref) to avoid a second search.

# Examples

```jldoctest
julia> g = ColoredGraph([1, 2, 1], [1 => 2, 2 => 3]);

julia> h = relabel(g, [2, 3, 1]);

julia> canonical_form(g) == canonical_form(h)
true
```

See also [`canonicalize`](@ref), [`relabel`](@ref), [`is_isomorphic`](@ref).
"""
canonical_form(g::ColoredMultigraph) = canonical_form(g, canonicalize(g))

"""
    canonical_form(g, c::Canonicalization)

Build the canonical image of `g` (`ColoredGraph`, `ColoredDiGraph`, or `GraphBuilder`) from an
existing [`Canonicalization`](@ref) `c` without running a second canonicalization search.
"""
function canonical_form(g::ColoredMultigraph, c::Canonicalization)
    return relabel(g, canonical_permutation(c))
end
function canonical_form(b::GraphBuilder{G}, c::Canonicalization) where {G}
    return relabel(G(b), canonical_permutation(c))
end
canonical_form(b::GraphBuilder{G}) where {G} = canonical_form(G(b))

# --- Automorphism groups and single-pass canonicalize_with_group ---

function automorphism_from_structural!(ws::CanonicalizationWorkspace, n::Int, order::Int)
    aut = ws.aut
    ss = ws.structural
    automorphism_reset!(aut, n)
    order != 1 && emit_structural_automorphisms!(ss, aut)
    if iszero(order)
        @inbounds for f in ss.factors
            f > 1 && push!(aut.factors, f)
        end
    end
    automorphism_compute_orbits!(aut, n)
    return automorphism_view(aut, n, order)
end

"""
    automorphism_group!(ws, g)
    automorphism_group!(st::DynamicCanonicalState)

Compute the automorphism group of `g` using `ws`, or update and return the cached
[`AutomorphismGroup`](@ref) of `st`.

For `automorphism_group!(ws, g)`, `g` is a [`ColoredMultigraph`](@ref) or a
[`GraphBuilder`](@ref); a builder is not mutated. The result equals that of
[`automorphism_group`](@ref) and views `ws` until the next call on `ws`; `copy` detaches it.
After warmup, repeated calls allocate zero bytes across connected, structural, twin-rich,
disconnected, directed, multi-edge-color and large graphs.

For `automorphism_group!(st)`, returns a zero-allocation view backed by `st`'s internal cache
buffers.

See also [`CanonicalizationWorkspace`](@ref), [`automorphism_group`](@ref),
[`canonicalize_with_group!`](@ref), [`DynamicCanonicalState`](@ref).
"""
function automorphism_group!(
    ws::CanonicalizationWorkspace, g::ColoredMultigraph{D}
) where {D}
    n = num_vertices(g)
    frame = load_frame!(ws, 1, g, n, FLAG_ALL_PREPROCESSING)
    solve_dispatch!(ws, frame, 1, Val(D), Val(false), Val(true))
    return automorphism_view(ws.aut, n, ws.res_order)
end

function automorphism_group!(
    ws::CanonicalizationWorkspace, b::GraphBuilder{ColoredMultigraph{D}}
) where {D}
    g_view = materialize_builder_csr!(ws.builder, b)
    return automorphism_group!(ws, g_view)
end

"""
    automorphism_group(g)
    automorphism_group(st::DynamicCanonicalState)

Return the automorphism group of `g` as an [`AutomorphismGroup`](@ref).

`g` is a [`ColoredMultigraph`](@ref) or a [`GraphBuilder`](@ref); a builder is not mutated.
Automorphisms preserve vertex and edge colors. The group holds its exact order, the orbits of
the vertices and a sparse-support generating set. Loops use [`automorphism_group!`](@ref) with
a reusable [`CanonicalizationWorkspace`](@ref). On a [`DynamicCanonicalState`](@ref) `st`,
returns a detached copy that survives subsequent edits to `st`.

# Examples

```jldoctest
julia> G = automorphism_group(ColoredGraph(4, [1 => 2, 2 => 3, 3 => 4, 4 => 1]));

julia> group_order(G), orbits(G)
(8, [1, 1, 1, 1])
```

See also [`automorphism_group!`](@ref), [`canonicalize_with_group`](@ref), [`bsgs`](@ref).
"""
function automorphism_group(g::Union{ColoredMultigraph,GraphBuilder})
    n = g isa ColoredMultigraph ? num_vertices(g) : length(g.colors)
    n == 0 && return AutomorphismGroup(0, 1, Int[], Int[], Int[1], Int32[], Int32[])
    n == 1 && return AutomorphismGroup(1, 1, Int[], Int[1], Int[1], Int32[], Int32[])
    return copy(automorphism_group!(CanonicalizationWorkspace(), g))
end

# --- Single-pass canonicalize_with_group! ---

"""
    canonicalize_with_group!(ws, g) -> Tuple{Canonicalization, AutomorphismGroup}
    canonicalize_with_group!(st::DynamicCanonicalState) -> Tuple{Canonicalization, AutomorphismGroup}

Compute both the canonical labeling and the full automorphism group of `g` in a single pass.

For `canonicalize_with_group!(ws, g)`, `g` is a [`ColoredMultigraph`](@ref) or a
[`GraphBuilder`](@ref); a builder is not mutated. Both returned objects view `ws` and are
valid until the next call on `ws`; `copy` detaches either one. After warmup, repeated calls
allocate zero bytes.

For `canonicalize_with_group!(st)`, updates `st`'s cache if needed and returns views backed by
`st`'s internal cache buffers.

See also [`canonicalize_with_group`](@ref), [`canonicalize!`](@ref),
[`automorphism_group!`](@ref), [`DynamicCanonicalState`](@ref).
"""
function canonicalize_with_group!(
    ws::CanonicalizationWorkspace, g::ColoredMultigraph{D}
) where {D}
    n = num_vertices(g)
    frame = load_frame!(ws, 1, g, n, FLAG_ALL_PREPROCESSING)
    solve_dispatch!(ws, frame, 1, Val(D), Val(true), Val(true))
    G = automorphism_view(ws.aut, n, ws.res_order)
    c = Canonicalization(
        view(result_permutation_vector(ws), 1:n),
        view(result_rank_vector(ws), 1:n),
        ws.res_order,
        view(ws.aut.factors, 1:length(ws.aut.factors)),
    )
    return (c, G)
end

function canonicalize_with_group!(
    ws::CanonicalizationWorkspace, b::GraphBuilder{ColoredMultigraph{D}}
) where {D}
    g_view = materialize_builder_csr!(ws.builder, b)
    return canonicalize_with_group!(ws, g_view)
end

"""
    canonicalize_with_group(g) -> Tuple{Canonicalization, AutomorphismGroup}
    canonicalize_with_group(st::DynamicCanonicalState) -> Tuple{Canonicalization, AutomorphismGroup}

Return `(c, G)`, the canonical labeling and the automorphism group of `g`, computed in a
single search pass.

`g` is a [`ColoredMultigraph`](@ref) or a [`GraphBuilder`](@ref); a builder is not mutated.
Each call allocates its own workspace and returns detached copies; loops use
[`canonicalize_with_group!`](@ref). On a [`DynamicCanonicalState`](@ref) `st`, returns
detached copies that survive subsequent edits to `st`.

# Examples

```jldoctest
julia> g = ColoredGraph(4, [1 => 2, 2 => 3, 3 => 4, 4 => 1]);

julia> c, G = canonicalize_with_group(g);

julia> group_order(c) == group_order(G) == 8
true
```

See also [`canonicalize_with_group!`](@ref), [`canonicalize`](@ref),
[`automorphism_group`](@ref).
"""
function canonicalize_with_group(g::Union{ColoredMultigraph,GraphBuilder})
    c, G = canonicalize_with_group!(CanonicalizationWorkspace(), g)
    return (copy(c), copy(G))
end

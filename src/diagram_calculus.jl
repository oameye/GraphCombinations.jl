# --- Diagram calculus: edge cutting, functional derivatives, amputation, Nickel index ---

function _default_external_colors(
    g::ColoredMultigraph{D}, orient_undirected::Bool
)::Tuple{Int,Int} where {D}
    max_c = isempty(g.colors) ? 0 : maximum(g.colors)
    return (D || orient_undirected) ? (max_c + 1, max_c + 2) : (max_c + 1, max_c + 1)
end

function _apply_cut_graph(
    g::ColoredMultigraph{D},
    cut_src::Int,
    cut_dst::Int,
    cut_ec::Int,
    ext_colors::Tuple{Int,Int},
)::ColoredMultigraph{D} where {D}
    n = num_vertices(g)
    colors = Vector{Int}(undef, n + 2)
    @inbounds for v in 1:n
        colors[v] = g.colors[v]
    end
    colors[n + 1] = ext_colors[1]
    colors[n + 2] = ext_colors[2]

    # Locate the matching stored edge entry (in undirected graphs `src <= dst`).
    match_src, match_dst = D || cut_src <= cut_dst ? (cut_src, cut_dst) : (cut_dst, cut_src)
    sources = Int[]
    targets = Int[]
    ecolors = Int[]
    counts = Int[]
    num_distinct = length(g.targets)
    sizehint!(sources, num_distinct + 2)
    sizehint!(targets, num_distinct + 2)
    sizehint!(ecolors, num_distinct + 2)
    sizehint!(counts, num_distinct + 2)

    removed = false
    @inbounds for u in 1:n
        for idx in g.offsets[u]:(g.offsets[u + 1] - 1)
            v = g.targets[idx]
            ec = g.edge_colors[idx]
            m = g.multiplicities[idx]
            if !removed && u == match_src && v == match_dst && ec == cut_ec
                removed = true
                if m > 1
                    push!(sources, u)
                    push!(targets, v)
                    push!(ecolors, ec)
                    push!(counts, m - 1)
                end
            else
                push!(sources, u)
                push!(targets, v)
                push!(ecolors, ec)
                push!(counts, m)
            end
        end
    end
    removed || error("Internal error: cut edge not found in graph.")

    # Attach external leg 1 to `cut_src` (outgoing for directed graphs) and external leg 2 to
    # `cut_dst` (incoming for directed graphs).
    push!(sources, cut_src)
    push!(targets, n + 1)
    push!(ecolors, cut_ec)
    push!(counts, 1)

    if D
        push!(sources, n + 2)
        push!(targets, cut_dst)
    else
        push!(sources, cut_dst)
        push!(targets, n + 2)
    end
    push!(ecolors, cut_ec)
    push!(counts, 1)

    return _colored_multigraph(Val(D), colors, sources, targets, ecolors, counts)
end

"""
    cut_edges(
        g::ColoredMultigraph{D};
        edge_color=nothing,
        orient_undirected=true,
        external_colors=nothing,
        external_vertices=Int[],
    ) -> Vector{Tuple{ColoredMultigraph{D},Int}}

Partition the edges of `g` matching `edge_color` (and not incident to `external_vertices`) into
exact `Aut(g)`-orbits and return one canonical cut graph per orbit paired with its exact cut
multiplicity `M_orbit`.

Each cut removes one copy of the chosen edge and attaches two external leg vertices colored by
`external_colors` (defaulting to two fresh distinct colors `(max_color + 1, max_color + 2)` when
directed or `orient_undirected=true`, and `(max_color + 1, max_color + 1)` when undirected with
`orient_undirected=false`).

For every returned `(g_cut, M_orbit)` with fresh external colors, the exact symmetry-factor
identity `M_orbit / symmetry_factor(g) == 1 / symmetry_factor(g_cut)` holds.
"""
function cut_edges(
    g::ColoredMultigraph{D};
    edge_color::Union{Nothing,Int}=nothing,
    orient_undirected::Bool=true,
    external_colors::Union{Nothing,Tuple{Int,Int}}=nothing,
    external_vertices::AbstractVector{<:Integer}=1:0,
)::Vector{Tuple{ColoredMultigraph{D},Int}} where {D}
    n = num_vertices(g)
    skip_vertex = falses(n)
    @inbounds for raw_v in external_vertices
        v = Int(raw_v)
        1 <= v <= n || throw(ArgumentError("External vertex $v is outside 1:$n."))
        skip_vertex[v] = true
    end

    # Collect edge slots (u, v, ec) and their slot multiplicities.
    oriented = D || orient_undirected
    slot_keys = NTuple{3,Int}[]
    slot_mults = Int[]
    @inbounds for u in 1:n
        skip_vertex[u] && continue
        for idx in g.offsets[u]:(g.offsets[u + 1] - 1)
            v = g.targets[idx]
            skip_vertex[v] && continue
            ec = g.edge_colors[idx]
            edge_color !== nothing && ec != edge_color && continue
            m = g.multiplicities[idx]
            if D
                push!(slot_keys, (u, v, ec))
                push!(slot_mults, m)
            elseif orient_undirected
                if u == v
                    # Each undirected self-loop has 2 distinct half-edge orientations.
                    push!(slot_keys, (u, u, ec))
                    push!(slot_mults, 2 * m)
                else
                    push!(slot_keys, (u, v, ec))
                    push!(slot_mults, m)
                    push!(slot_keys, (v, u, ec))
                    push!(slot_mults, m)
                end
            else
                push!(slot_keys, (u, v, ec))
                push!(slot_mults, m)
            end
        end
    end
    isempty(slot_keys) && return Tuple{ColoredMultigraph{D},Int}[]

    # Partition slots into exact Aut(g)-orbits via BFS over group generators.
    slot_index = Dict{NTuple{3,Int},Int}()
    sizehint!(slot_index, length(slot_keys))
    for (idx, key) in enumerate(slot_keys)
        slot_index[key] = idx
    end

    gens = generators(automorphism_group(g))
    ext_cols = if external_colors === nothing
        _default_external_colors(g, orient_undirected)
    else
        external_colors
    end

    visited = falses(length(slot_keys))
    queue = Int[]
    ws = CanonicalizationWorkspace()
    merged = Dict{ColoredMultigraph{D},Int}()

    for start in eachindex(slot_keys)
        visited[start] && continue
        visited[start] = true
        empty!(queue)
        push!(queue, start)
        qhead = 1
        orbit_mult = 0
        while qhead <= length(queue)
            cur = queue[qhead]
            qhead += 1
            orbit_mult += slot_mults[cur]
            u, v, ec = slot_keys[cur]
            for perm in gens
                pu = perm[u]
                pv = perm[v]
                img = oriented ? (pu, pv, ec) : (min(pu, pv), max(pu, pv), ec)
                nxt = slot_index[img]
                if !visited[nxt]
                    visited[nxt] = true
                    push!(queue, nxt)
                end
            end
        end
        rep_u, rep_v, rep_ec = slot_keys[start]
        cut_raw = _apply_cut_graph(g, rep_u, rep_v, rep_ec, ext_cols)
        cut_canon = canonical_form(cut_raw, canonicalize!(ws, cut_raw))
        merged[cut_canon] = get(merged, cut_canon, 0) + orbit_mult
    end

    results = Tuple{ColoredMultigraph{D},Int}[(k, v) for (k, v) in merged]
    sort!(results; by=first)
    return results
end

# Detects external leg stub vertices automatically: degree-1 vertices with a unique vertex color.
function _detect_external_stubs(g::ColoredMultigraph)::Vector{Int}
    n = num_vertices(g)
    n == 0 && return Int[]
    deg = zeros(Int, n)
    @inbounds for u in 1:n
        for idx in g.offsets[u]:(g.offsets[u + 1] - 1)
            v = g.targets[idx]
            m = g.multiplicities[idx]
            deg[u] += m
            deg[v] += m
        end
    end
    color_counts = Dict{Int,Int}()
    for c in g.colors
        color_counts[c] = get(color_counts, c, 0) + 1
    end
    stubs = Int[]
    @inbounds for v in 1:n
        if deg[v] == 1 && color_counts[g.colors[v]] == 1
            push!(stubs, v)
        end
    end
    return stubs
end

@inline _diagram_pair(r::GeneratedGraph) = (r.graph, r.weight)
@inline _diagram_pair(p::Tuple{ColoredMultigraph,Any}) = p
@inline _diagram_pair(p::Pair{<:ColoredMultigraph}) = (first(p), last(p))

@inline _deriv_result_type(::Type{ColoredMultigraph{true}}, ::Type{W}) where {W} =
    typeof(zero(W) * 2)
@inline _deriv_result_type(::Type{ColoredMultigraph{false}}, ::Type{W}) where {W<:Integer} =
    Rational{W}
@inline _deriv_result_type(::Type{ColoredMultigraph{false}}, ::Type{W}) where {W} =
    typeof((zero(W) * 1) / 2)

@inline function _deriv_contrib(
    ::Type{R}, ::Val{D}, w::W, mult::Int, is_real::Bool
)::R where {R,D,W}
    if D
        return convert(R, is_real ? w * (2 * mult) : w * mult)
    elseif W <: Integer
        return is_real ? R(w * mult) : R((w * mult) // 2)
    else
        return convert(R, is_real ? w * mult : (w * mult) / 2)
    end
end

"""
    functional_derivative(
        diagrams;
        edge_color=nothing,
        external_colors=nothing,
        external_vertices=nothing,
        symmetry_convention=:complex,
    )

Differentiate a linear combination of diagrams `Φ = ∑_i w_i D_i` with respect to propagator
`G_γ`, merging isomorphic outputs and summing their weights.

`diagrams` may be any iterable of `(graph, weight)` tuples, `graph => weight` pairs, or
[`GeneratedGraph`](@ref) values.

- `symmetry_convention = :complex` computes `δΦ / δG`.
- `symmetry_convention = :real` computes `2 δΦ / δG` (the standard convention for real scalar
  fields where `Σ = 2 δΦ / δG`).

When `external_vertices` is `nothing`, degree-1 vertices with a unique vertex color are treated as
amputated external leg stubs and skipped when cutting, so chained derivatives such as
`Φ[G] -> Σ[G] -> Γ_2PI^(4)[G]` compose directly. Weight types `W` (such as `BigInt`,
`Rational{BigInt}`, `Float64`, or dual numbers) are preserved generically, with integer weights on
undirected graphs promoted to `Rational{W}` for exact division by 2.
"""
function functional_derivative(
    diagrams;
    edge_color::Union{Nothing,Int}=nothing,
    external_colors::Union{Nothing,Tuple{Int,Int}}=nothing,
    external_vertices::Union{Nothing,AbstractVector{<:Integer}}=nothing,
    symmetry_convention::Symbol=:complex,
)
    if symmetry_convention !== :complex && symmetry_convention !== :real
        throw(
            ArgumentError(
                "symmetry_convention must be :complex or :real; got :$(symmetry_convention).",
            ),
        )
    end
    is_real = symmetry_convention === :real
    pairs = [_diagram_pair(item) for item in diagrams]
    return _functional_derivative_pairs(
        pairs, edge_color, external_colors, external_vertices, is_real
    )
end

function _functional_derivative_pairs(
    pairs::Vector{Tuple{G,W}},
    edge_color::Union{Nothing,Int},
    external_colors::Union{Nothing,Tuple{Int,Int}},
    external_vertices::Union{Nothing,AbstractVector{<:Integer}},
    is_real::Bool,
)::Vector{Tuple{G,_deriv_result_type(G, W)}} where {D,G<:ColoredMultigraph{D},W}
    R = _deriv_result_type(G, W)
    accum = Dict{G,R}()
    for (g, w) in pairs
        iszero(w) && continue
        ext_verts =
            external_vertices === nothing ? _detect_external_stubs(g) : external_vertices
        cuts = cut_edges(
            g;
            edge_color,
            orient_undirected=true,
            external_colors,
            external_vertices=ext_verts,
        )
        for (g_cut, mult) in cuts
            contrib = _deriv_contrib(R, Val(D), w, mult, is_real)
            if haskey(accum, g_cut)
                new_val = accum[g_cut] + contrib
                if iszero(new_val)
                    delete!(accum, g_cut)
                else
                    accum[g_cut] = new_val
                end
            elseif !iszero(contrib)
                accum[g_cut] = contrib
            end
        end
    end
    results = Tuple{G,R}[(k, v) for (k, v) in accum]
    sort!(results; by=first)
    return results
end

function _functional_derivative_pairs(
    ::Vector{Any},
    ::Union{Nothing,Int},
    ::Union{Nothing,Tuple{Int,Int}},
    ::Union{Nothing,AbstractVector{<:Integer}},
    ::Bool,
)::Vector{Tuple{ColoredGraph,Rational{BigInt}}}
    return Tuple{ColoredGraph,Rational{BigInt}}[]
end

"""
    amputate(g::ColoredMultigraph{D}, external_vertices) -> ColoredMultigraph{D}

Remove all vertices in `external_vertices` and all edges incident to them from `g`, preserving the
relative order, vertex colors, edge colors, and multiplicities of the remaining internal vertices.
"""
function amputate(
    g::ColoredMultigraph{D}, external_vertices::AbstractVector{<:Integer}
)::ColoredMultigraph{D} where {D}
    n = num_vertices(g)
    removed = falses(n)
    @inbounds for raw_v in external_vertices
        v = Int(raw_v)
        1 <= v <= n || throw(ArgumentError("External vertex $v is outside 1:$n."))
        removed[v] = true
    end
    new_index = zeros(Int, n)
    colors = Int[]
    sizehint!(colors, n)
    kept = 0
    @inbounds for v in 1:n
        removed[v] && continue
        kept += 1
        new_index[v] = kept
        push!(colors, g.colors[v])
    end
    sources = Int[]
    targets = Int[]
    ecolors = Int[]
    counts = Int[]
    @inbounds for u in 1:n
        u2 = new_index[u]
        u2 == 0 && continue
        for idx in g.offsets[u]:(g.offsets[u + 1] - 1)
            v2 = new_index[g.targets[idx]]
            v2 == 0 && continue
            push!(sources, u2)
            push!(targets, v2)
            push!(ecolors, g.edge_colors[idx])
            push!(counts, g.multiplicities[idx])
        end
    end
    return _colored_multigraph(Val(D), colors, sources, targets, ecolors, counts)
end

"""
    attach_legs(g::ColoredMultigraph{D}, attachments; edge_color=1) -> ColoredMultigraph{D}

Attach new degree-1 external leg vertices to `g`.

Each element `(vertex, leg_color)` of `attachments` adds a new vertex of color `leg_color` joined
to `vertex` by a single edge of color `edge_color` (outgoing `vertex -> new_vertex` for directed
graphs).
"""
function attach_legs(
    g::ColoredMultigraph{D},
    attachments::AbstractVector{<:Tuple{Integer,Integer}};
    edge_color::Integer=1,
)::ColoredMultigraph{D} where {D}
    n = num_vertices(g)
    k = length(attachments)
    ec_leg = Int(edge_color)
    colors = Vector{Int}(undef, n + k)
    @inbounds for v in 1:n
        colors[v] = g.colors[v]
    end

    entries = edge_entries(g)
    m = length(entries)
    sources = Vector{Int}(undef, m + k)
    targets = Vector{Int}(undef, m + k)
    ecolors = Vector{Int}(undef, m + k)
    counts = Vector{Int}(undef, m + k)
    @inbounds for idx in 1:m
        e = entries[idx]
        sources[idx] = e.src
        targets[idx] = e.dst
        ecolors[idx] = e.color
        counts[idx] = e.multiplicity
    end

    @inbounds for idx in 1:k
        raw_v, raw_c = attachments[idx]
        v = Int(raw_v)
        1 <= v <= n || throw(ArgumentError("Attachment vertex $v is outside 1:$n."))
        new_v = n + idx
        colors[new_v] = Int(raw_c)
        sources[m + idx] = v
        targets[m + idx] = new_v
        ecolors[m + idx] = ec_leg
        counts[m + idx] = 1
    end
    return _colored_multigraph(Val(D), colors, sources, targets, ecolors, counts)
end

function _write_nickel_vertex!(io::IOBuffer, zero_based_idx::Int)::Nothing
    if zero_based_idx < 10
        write(io, UInt8('0') + UInt8(zero_based_idx))
    elseif zero_based_idx < 36
        write(io, UInt8('A') + UInt8(zero_based_idx - 10))
    else
        print(io, '(', zero_based_idx, ')')
    end
    return nothing
end

"""
    nickel_index(g::ColoredMultigraph) -> String

Return a compact canonical Nickel index string for `g` (Batkovich et al. 2014), computed from
[`canonical_form`](@ref)`(g)`.

The string is a complete isomorphism invariant: `nickel_index(g) == nickel_index(h)` if and only
if `g` and `h` are isomorphic graphs of the same directedness. For uncolored undirected multigraphs
(all vertex and edge colors equal to 1), this produces standard Nickel notation such as `"00|"`
(figure-8), `"1111||"` (basketball), and `"123|23|3||"` (tetrahedron). Directed graphs are prefixed
with `"d:"`, and non-trivial vertex or edge colors are appended after `":"`.
"""
function nickel_index(g::ColoredMultigraph{D})::String where {D}
    canon = canonical_form(g)
    n = num_vertices(canon)
    io = IOBuffer()
    D && print(io, "d:")
    offsets = canon.offsets
    targets = canon.targets
    ec = canon.edge_colors
    mults = canon.multiplicities

    nonunit_vcolor = false
    @inbounds for c in canon.colors
        if c != 1
            nonunit_vcolor = true
            break
        end
    end
    nonunit_ecolor = false
    @inbounds for c in ec
        if c != 1
            nonunit_ecolor = true
            break
        end
    end

    @inbounds for u in 1:n
        for idx in offsets[u]:(offsets[u + 1] - 1)
            v = targets[idx]
            m = mults[idx]
            for _ in 1:m
                _write_nickel_vertex!(io, v - 1)
            end
        end
        write(io, UInt8('|'))
    end

    if nonunit_vcolor || nonunit_ecolor
        write(io, UInt8(':'))
        @inbounds for v in 1:n
            v > 1 && write(io, UInt8(','))
            print(io, canon.colors[v])
        end
    end
    if nonunit_ecolor
        write(io, UInt8(':'))
        first_edge = true
        @inbounds for u in 1:n
            for idx in offsets[u]:(offsets[u + 1] - 1)
                c = ec[idx]
                m = mults[idx]
                for _ in 1:m
                    first_edge || write(io, UInt8(','))
                    first_edge = false
                    print(io, c)
                end
            end
        end
    end
    return String(take!(io))
end

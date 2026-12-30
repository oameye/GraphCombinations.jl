# --- Simple directed graphs: problem type and AllDigraphs/Oriented decoration ---

@enum OrientationMode AllDigraphs Oriented Tournament

function default_digraph_edges(n::Int, orientation::OrientationMode)::UnitRange{Int}
    m = div(n * max(0, n - 1), 2)
    orientation == AllDigraphs && return 0:(2 * m)
    orientation == Oriented && return 0:m
    return m:m
end

"""
    SimpleDiGraphs(n; colors, edges, min_out_degree, max_out_degree, min_in_degree, max_in_degree, connectivity)

Generation problem of all simple loopless directed graphs on `n` vertices up to color-preserving
isomorphism.

Between any two distinct vertices `u` and `v`, either, both, or neither of the arcs `u -> v` and
`v -> u` may appear. `colors` assigns a vertex color in `1:C` to each vertex (every color used;
default all 1). `edges` is an integer or unit range bounding [`num_edges`](@ref),
`min_out_degree`, `max_out_degree`, `min_in_degree`, and `max_in_degree` bound vertex out- and
in-degrees, and `connectivity` is `Connected` (weakly connected, default) or `AnyConnectivity`.

Enumerate graphs with [`foreach_graph`](@ref) or collect canonical [`ColoredDiGraph`](@ref)
representatives with [`generate_graphs`](@ref). Invalid input raises `ArgumentError`.

# Examples
```jldoctest
julia> length(generate_graphs(SimpleDiGraphs(3; connectivity=AnyConnectivity)))
16
```

See also [`OrientedGraphs`](@ref), [`Tournaments`](@ref), [`SimpleGraphs`](@ref),
[`generate_graphs`](@ref), [`foreach_graph`](@ref).
"""
struct SimpleDiGraphs
    n::Int
    colors::Vector{Int}
    min_edges::Int
    max_edges::Int
    min_out_degree::Int
    max_out_degree::Int
    min_in_degree::Int
    max_in_degree::Int
    orientation::OrientationMode
    connectivity::Connectivity
end

function build_simple_digraphs(
    n::Integer,
    orientation::OrientationMode;
    colors::AbstractVector{<:Integer}=ones(Int, max(0, Int(n))),
    edges::Union{Integer,AbstractUnitRange{<:Integer}}=default_digraph_edges(
        max(0, Int(n)), orientation
    ),
    min_out_degree::Integer=0,
    max_out_degree::Integer=max(0, Int(n) - 1),
    min_in_degree::Integer=0,
    max_in_degree::Integer=max(0, Int(n) - 1),
    connectivity::Connectivity=Connected,
)::SimpleDiGraphs
    n_int = Int(n)
    n_int >= 0 || throw(ArgumentError("The vertex count must be non-negative."))
    color_vec = collect(Int, colors)
    check_problem_colors(color_vec, n_int)
    min_e, max_e = parse_edge_bounds(edges)
    min_out = Int(min_out_degree)
    max_out = Int(max_out_degree)
    min_in = Int(min_in_degree)
    max_in = Int(max_in_degree)
    min_out >= 0 || throw(ArgumentError("min_out_degree must be non-negative."))
    max_out >= 0 || throw(ArgumentError("max_out_degree must be non-negative."))
    min_in >= 0 || throw(ArgumentError("min_in_degree must be non-negative."))
    max_in >= 0 || throw(ArgumentError("max_in_degree must be non-negative."))
    return SimpleDiGraphs(
        n_int,
        color_vec,
        min_e,
        max_e,
        min_out,
        max_out,
        min_in,
        max_in,
        orientation,
        connectivity,
    )
end

function SimpleDiGraphs(
    n::Integer;
    colors::AbstractVector{<:Integer}=ones(Int, max(0, Int(n))),
    edges::Union{Integer,AbstractUnitRange{<:Integer}}=default_digraph_edges(
        max(0, Int(n)), AllDigraphs
    ),
    min_out_degree::Integer=0,
    max_out_degree::Integer=max(0, Int(n) - 1),
    min_in_degree::Integer=0,
    max_in_degree::Integer=max(0, Int(n) - 1),
    connectivity::Connectivity=Connected,
)::SimpleDiGraphs
    return build_simple_digraphs(
        n,
        AllDigraphs;
        colors,
        edges,
        min_out_degree,
        max_out_degree,
        min_in_degree,
        max_in_degree,
        connectivity,
    )
end

"""
    OrientedGraphs(n; colors, edges, min_out_degree, max_out_degree, min_in_degree, max_in_degree, connectivity)

Construct a [`SimpleDiGraphs`](@ref) generation problem for simple loopless oriented graphs on
`n` vertices (at most one of `u -> v` or `v -> u` between any distinct pair `u, v`, forbidding
antiparallel 2-cycles).

`colors`, `edges`, `min_out_degree`, `max_out_degree`, `min_in_degree`, `max_in_degree`, and
`connectivity` behave as in [`SimpleDiGraphs`](@ref), with `edges` defaulting to
`0:div(n * (n - 1), 2)`. Invalid input raises `ArgumentError`.

# Examples
```jldoctest
julia> length(generate_graphs(OrientedGraphs(4; connectivity=AnyConnectivity)))
42
```

See also [`SimpleDiGraphs`](@ref), [`Tournaments`](@ref), [`generate_graphs`](@ref),
[`foreach_graph`](@ref).
"""
function OrientedGraphs(
    n::Integer;
    colors::AbstractVector{<:Integer}=ones(Int, max(0, Int(n))),
    edges::Union{Integer,AbstractUnitRange{<:Integer}}=default_digraph_edges(
        max(0, Int(n)), Oriented
    ),
    min_out_degree::Integer=0,
    max_out_degree::Integer=max(0, Int(n) - 1),
    min_in_degree::Integer=0,
    max_in_degree::Integer=max(0, Int(n) - 1),
    connectivity::Connectivity=Connected,
)::SimpleDiGraphs
    return build_simple_digraphs(
        n,
        Oriented;
        colors,
        edges,
        min_out_degree,
        max_out_degree,
        min_in_degree,
        max_in_degree,
        connectivity,
    )
end

"""
    Tournaments(n; colors, min_out_degree, max_out_degree, min_in_degree, max_in_degree)

Construct a [`SimpleDiGraphs`](@ref) generation problem for tournaments on `n` vertices (exactly
one of `u -> v` or `v -> u` for every distinct pair `u != v`), enumerated via dedicated
vertex-by-vertex McKay canonical augmentation.

`colors` assigns a vertex color in `1:C` to each vertex (default all 1); `min_out_degree`,
`max_out_degree`, `min_in_degree`, and `max_in_degree` bound vertex out- and in-degrees.
Invalid input raises `ArgumentError`.

# Examples
```jldoctest
julia> length(generate_graphs(Tournaments(5)))
12
```

See also [`SimpleDiGraphs`](@ref), [`OrientedGraphs`](@ref), [`generate_graphs`](@ref),
[`foreach_graph`](@ref).
"""
function Tournaments(
    n::Integer;
    colors::AbstractVector{<:Integer}=ones(Int, max(0, Int(n))),
    min_out_degree::Integer=0,
    max_out_degree::Integer=max(0, Int(n) - 1),
    min_in_degree::Integer=0,
    max_in_degree::Integer=max(0, Int(n) - 1),
)::SimpleDiGraphs
    return build_simple_digraphs(
        n,
        Tournament;
        colors,
        edges=default_digraph_edges(max(0, Int(n)), Tournament),
        min_out_degree,
        max_out_degree,
        min_in_degree,
        max_in_degree,
        connectivity=Connected,
    )
end

vertex_colors(p::SimpleDiGraphs)::Vector{Int} = copy(p.colors)

# --- Stage 1 + Stage 2 for AllDigraphs and Oriented ---

struct DiGraphDecorationPlan
    n::Int
    colors::Vector{Int}
    min_edges::Int
    max_edges::Int
    min_out_degree::Int
    max_out_degree::Int
    min_in_degree::Int
    max_in_degree::Int
    allow_bidirectional::Bool
    simple_problem::SimpleGraphs{AllPairs}
end

function build_digraph_decoration_plan(p::SimpleDiGraphs)::Tuple{Bool,DiGraphDecorationPlan}
    n = p.n
    sorted_colors = sort(p.colors)
    allow_bidir = p.orientation == AllDigraphs
    undir_cap = allow_bidir ? 2 : 1
    max_undir_edges = div(n * max(0, n - 1), 2)

    eff_min_edges = max(p.min_edges, n * p.min_out_degree, n * p.min_in_degree)
    eff_max_edges = min(p.max_edges, n * p.max_out_degree, n * p.max_in_degree)

    simple_min_edges = cld(eff_min_edges, undir_cap)
    if p.connectivity == Connected && n >= 2
        simple_min_edges = max(simple_min_edges, n - 1)
    end
    simple_max_edges = min(eff_max_edges, max_undir_edges)

    simple_min_degree = if allow_bidir
        max(p.min_out_degree, p.min_in_degree)
    else
        p.min_out_degree + p.min_in_degree
    end
    simple_max_degree = min(max(0, n - 1), p.max_out_degree + p.max_in_degree)

    feasible =
        eff_min_edges <= eff_max_edges &&
        p.min_out_degree <= p.max_out_degree &&
        p.min_in_degree <= p.max_in_degree &&
        simple_min_edges <= simple_max_edges &&
        simple_min_degree <= simple_max_degree

    simple_p = SimpleGraphs(
        n;
        colors=sorted_colors,
        edges=feasible ? (simple_min_edges:simple_max_edges) : (0:0),
        min_degree=feasible ? simple_min_degree : 0,
        max_degree=feasible ? simple_max_degree : 0,
        connectivity=p.connectivity,
    )
    dplan = DiGraphDecorationPlan(
        n,
        sorted_colors,
        eff_min_edges,
        eff_max_edges,
        p.min_out_degree,
        p.max_out_degree,
        p.min_in_degree,
        p.max_in_degree,
        allow_bidir,
        simple_p,
    )
    return (feasible, dplan)
end

# Constructs a sorted CSR ColoredDiGraph in O(n + m) without sorting using two ordered passes.
function colored_digraph_from_arc_slots(
    n::Int,
    colors::Vector{Int},
    edge_u::Vector{Int},
    edge_v::Vector{Int},
    arc_vals::Vector{Int},
    num_arcs::Int,
)::ColoredDiGraph
    m = length(edge_u)
    row_counts = zeros(Int, n)
    @inbounds for i in 1:m
        if arc_vals[2 * i - 1] == 1
            row_counts[edge_u[i]] += 1
        end
        if arc_vals[2 * i] == 1
            row_counts[edge_v[i]] += 1
        end
    end
    offsets = Vector{Int}(undef, n + 1)
    offsets[1] = 1
    @inbounds for v in 1:n
        offsets[v + 1] = offsets[v] + row_counts[v]
    end
    targets = Vector{Int}(undef, num_arcs)
    edge_colors = ones(Int, num_arcs)
    multiplicities = ones(Int, num_arcs)
    cursor = copy(view(offsets, 1:n))
    # Pass 1: backward arcs v -> u (u < v), inserted in increasing order of u.
    @inbounds for i in 1:m
        if arc_vals[2 * i] == 1
            v = edge_v[i]
            pos = cursor[v]
            targets[pos] = edge_u[i]
            cursor[v] = pos + 1
        end
    end
    # Pass 2: forward arcs u -> v (u < v), inserted in increasing order of v (> u).
    @inbounds for i in 1:m
        if arc_vals[2 * i - 1] == 1
            u = edge_u[i]
            pos = cursor[u]
            targets[pos] = edge_v[i]
            cursor[u] = pos + 1
        end
    end
    return ColoredDiGraph(
        copy(colors), offsets, targets, edge_colors, multiplicities, num_arcs
    )
end

struct DiGraphArcState{W,G,F}
    canon_ws::CanonicalizationWorkspace
    lex_ws::W
    grp::G
    dplan::DiGraphDecorationPlan
    m::Int
    edge_u::Vector{Int}
    edge_v::Vector{Int}
    out_deg::Vector{Int}
    in_deg::Vector{Int}
    rem_inc::Matrix{Int}
    arc_vals::Vector{Int}
    emit_graph::F
end

function backtrack_digraph_arcs!(st::DiGraphArcState, idx::Int, cur_arcs::Int)::Nothing
    dplan = st.dplan
    m = st.m
    if idx > m
        dplan.min_edges <= cur_arcs <= dplan.max_edges || return nothing
        g = colored_digraph_from_arc_slots(
            dplan.n, dplan.colors, st.edge_u, st.edge_v, st.arc_vals, cur_arcs
        )
        st.emit_graph(canonical_form(g, canonicalize!(st.canon_ws, g)))
        return nothing
    end

    u = @inbounds st.edge_u[idx]
    v = @inbounds st.edge_v[idx]
    out_deg = st.out_deg
    in_deg = st.in_deg
    ou = @inbounds out_deg[u]
    iu = @inbounds in_deg[u]
    ov = @inbounds out_deg[v]
    iv = @inbounds in_deg[v]
    rem_u = @inbounds st.rem_inc[idx + 1, u]
    rem_v = @inbounds st.rem_inc[idx + 1, v]
    rem_e = m - idx
    undir_cap = dplan.allow_bidirectional ? 2 : 1
    min_e, max_e = dplan.min_edges, dplan.max_edges
    min_out, max_out = dplan.min_out_degree, dplan.max_out_degree
    min_in, max_in = dplan.min_in_degree, dplan.max_in_degree
    arc_vals = st.arc_vals
    grp = st.grp
    lex_ws = st.lex_ws

    s1 = 2 * idx - 1
    s2 = 2 * idx
    lb1 = decoration_slot_lower_bound(grp, arc_vals, s1, 0)

    # Option 1: (0, 1) -> arc v -> u (adds 1 arc).
    if lb1 == 0 &&
        ov + 1 <= max_out &&
        iu + 1 <= max_in &&
        ou + rem_u >= min_out &&
        iv + rem_v >= min_in &&
        cur_arcs + 1 + rem_e <= max_e &&
        cur_arcs + 1 + rem_e * undir_cap >= min_e
        @inbounds (arc_vals[s1]=0; arc_vals[s2]=1)
        if is_lex_min_prefix!(lex_ws, grp, arc_vals, s2, false)
            @inbounds (out_deg[v]=ov + 1; in_deg[u]=iu + 1)
            backtrack_digraph_arcs!(st, idx + 1, cur_arcs + 1)
            @inbounds (out_deg[v]=ov; in_deg[u]=iu)
        end
    end

    # Option 2: (1, 0) -> arc u -> v (adds 1 arc).
    if ou + 1 <= max_out &&
        iv + 1 <= max_in &&
        ov + rem_v >= min_out &&
        iu + rem_u >= min_in &&
        cur_arcs + 1 + rem_e <= max_e &&
        cur_arcs + 1 + rem_e * undir_cap >= min_e
        @inbounds (arc_vals[s1]=1; arc_vals[s2]=0)
        if decoration_slot_lower_bound(grp, arc_vals, s2, 0) == 0 &&
            is_lex_min_prefix!(lex_ws, grp, arc_vals, s2, false)
            @inbounds (out_deg[u]=ou + 1; in_deg[v]=iv + 1)
            backtrack_digraph_arcs!(st, idx + 1, cur_arcs + 1)
            @inbounds (out_deg[u]=ou; in_deg[v]=iv)
        end
    end

    # Option 3 (AllDigraphs only): (1, 1) -> both u -> v and v -> u (adds 2 arcs).
    if dplan.allow_bidirectional &&
        ou + 1 <= max_out &&
        iv + 1 <= max_in &&
        ov + 1 <= max_out &&
        iu + 1 <= max_in &&
        cur_arcs + 2 + rem_e <= max_e &&
        cur_arcs + 2 + rem_e * 2 >= min_e
        @inbounds (arc_vals[s1]=1; arc_vals[s2]=1)
        if is_lex_min_prefix!(lex_ws, grp, arc_vals, s2, false)
            @inbounds begin
                out_deg[u] = ou + 1
                in_deg[v] = iv + 1
                out_deg[v] = ov + 1
                in_deg[u] = iu + 1
            end
            backtrack_digraph_arcs!(st, idx + 1, cur_arcs + 2)
            @inbounds begin
                out_deg[u] = ou
                in_deg[v] = iv
                out_deg[v] = ov
                in_deg[u] = iu
            end
        end
    end
    return nothing
end

function decorate_skeleton!(
    canon_ws::CanonicalizationWorkspace,
    dplan::DiGraphDecorationPlan,
    edge_u::Vector{Int},
    edge_v::Vector{Int},
    simple_deg::Vector{Int},
    v_gens::Vector{Vector{Int}},
    emit_graph::F,
)::Nothing where {F}
    n = dplan.n
    m = length(edge_u)
    undir_cap = dplan.allow_bidirectional ? 2 : 1
    (m > dplan.max_edges || m * undir_cap < dplan.min_edges) && return nothing
    @inbounds for v in 1:n
        dv = simple_deg[v]
        if dv < dplan.min_out_degree || dv < dplan.min_in_degree
            return nothing
        end
        if !dplan.allow_bidirectional && dv < dplan.min_out_degree + dplan.min_in_degree
            return nothing
        end
        if dv > dplan.max_out_degree + dplan.max_in_degree
            return nothing
        end
    end
    if m == 0
        g = ColoredDiGraph(copy(dplan.colors), ones(Int, n + 1), Int[], Int[], Int[], 0)
        emit_graph(canonical_form(g, canonicalize!(canon_ws, g)))
        return nothing
    end

    rem_inc = zeros(Int, m + 1, n)
    @inbounds for idx in m:-1:1
        for v in 1:n
            rem_inc[idx, v] = rem_inc[idx + 1, v]
        end
        rem_inc[idx, edge_u[idx]] += 1
        rem_inc[idx, edge_v[idx]] += 1
    end

    out_deg = zeros(Int, n)
    in_deg = zeros(Int, n)
    arc_vals = zeros(Int, 2 * m)
    arc_gens = induced_directed_arc_generators(edge_u, edge_v, v_gens)
    with_decoration_group(2 * m, arc_gens, 0) do lex_ws, grp
        st = DiGraphArcState(
            canon_ws,
            lex_ws,
            grp,
            dplan,
            m,
            edge_u,
            edge_v,
            out_deg,
            in_deg,
            rem_inc,
            arc_vals,
            emit_graph,
        )
        return backtrack_digraph_arcs!(st, 1, 0)
    end
    return nothing
end

function emit_small_decorated!(
    dplan::DiGraphDecorationPlan, has_shard::Bool, shard_res::Int, emit::F
)::Nothing where {F}
    return emit_small_empty_graph!(ColoredDiGraph, dplan.colors, has_shard, shard_res, emit)
end

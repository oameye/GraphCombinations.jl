# --- Edge-colored simple graphs and simple directed graphs (AllDigraphs, Oriented, Tournament) ---

# --- Problem type: EdgeColoredGraphs ---

"""
    EdgeColoredGraphs(n, num_colors; colors, allowed, edges, min_degree, max_degree, connectivity, color_symmetry)

Generation problem of all simple undirected edge-colored graphs on `n` vertices whose edges take
colors in `1:num_colors` (multiplicity 1, no self-loops).

`colors` assigns a vertex color in `1:C_v` to each vertex (every color used; default all 1).
`allowed` is [`AllPairs`](@ref)`()` or a symmetric boolean matrix specifying which vertex-color
pairs may be joined. `edges` is an integer or unit range bounding [`num_edges`](@ref),
`min_degree` and `max_degree` bound every vertex degree, and `connectivity` is `Connected`
(default) or `AnyConnectivity`.

When `color_symmetry = false` (default), edge colors are distinguishable (fixed palette
`1:num_colors`), and each emitted [`ColoredGraph`](@ref) is canonical under
[`canonical_form`](@ref). When `color_symmetry = true`, edge-color permutations in `S_{num_colors}`
are quotiented out simultaneously with vertex automorphisms, emitting one representative per
orbit with first-appearance edge-color numbering `1..used`.

Enumerate graphs with [`foreach_graph`](@ref) or collect them with [`generate_graphs`](@ref).
Invalid input raises `ArgumentError`.

# Examples
```jldoctest
julia> length(generate_graphs(EdgeColoredGraphs(4, 2; edges=6, connectivity=AnyConnectivity)))
11

julia> length(generate_graphs(EdgeColoredGraphs(4, 2; edges=6, connectivity=AnyConnectivity, color_symmetry=true)))
6
```
"""
struct EdgeColoredGraphs{A<:Union{AllPairs,BitMatrix}}
    n::Int
    num_colors::Int
    colors::Vector{Int}
    allowed::A
    min_edges::Int
    max_edges::Int
    min_degree::Int
    max_degree::Int
    connectivity::Connectivity
    color_symmetry::Bool
end

function EdgeColoredGraphs(
    n::Integer,
    num_colors::Integer;
    colors::AbstractVector{<:Integer}=ones(Int, max(0, Int(n))),
    allowed::Union{AllPairs,AbstractMatrix{Bool}}=AllPairs(),
    edges::Union{Integer,AbstractUnitRange{<:Integer}}=0:div(
        max(0, Int(n)) * max(0, Int(n) - 1), 2
    ),
    min_degree::Integer=0,
    max_degree::Integer=max(0, Int(n) - 1),
    connectivity::Connectivity=Connected,
    color_symmetry::Bool=false,
)
    n_int = Int(n)
    n_int >= 0 || throw(ArgumentError("The vertex count must be non-negative."))
    c_int = Int(num_colors)
    c_int >= 1 || throw(ArgumentError("num_colors must be at least 1."))
    color_vec = collect(Int, colors)
    num_v_colors = check_problem_colors(color_vec, n_int)
    min_e, max_e = parse_edge_bounds(edges)
    min_d = Int(min_degree)
    max_d = Int(max_degree)
    min_d >= 0 || throw(ArgumentError("min_degree must be non-negative."))
    max_d >= 0 || throw(ArgumentError("max_degree must be non-negative."))
    if allowed isa AllPairs
        return EdgeColoredGraphs{AllPairs}(
            n_int,
            c_int,
            color_vec,
            AllPairs(),
            min_e,
            max_e,
            min_d,
            max_d,
            connectivity,
            color_symmetry,
        )
    end
    matrix = validate_allowed_matrix(allowed, num_v_colors)
    return EdgeColoredGraphs{BitMatrix}(
        n_int,
        c_int,
        color_vec,
        matrix,
        min_e,
        max_e,
        min_d,
        max_d,
        connectivity,
        color_symmetry,
    )
end

vertex_colors(p::EdgeColoredGraphs)::Vector{Int} = copy(p.colors)
function allowed_pairs(p::EdgeColoredGraphs{AllPairs})::BitMatrix
    num_v_colors = isempty(p.colors) ? 0 : maximum(p.colors)
    return trues(num_v_colors, num_v_colors)
end
allowed_pairs(p::EdgeColoredGraphs{BitMatrix})::BitMatrix = copy(p.allowed)

# --- EdgeColoredGraphs two-stage execution ---

struct EdgeColoredPlan
    n::Int
    num_colors::Int
    colors::Vector{Int}
    min_edges::Int
    max_edges::Int
    min_degree::Int
    max_degree::Int
    color_symmetry::Bool
    simple_problem::SimpleGraphs{BitMatrix}
end

function build_edge_colored_plan(p::EdgeColoredGraphs)::Tuple{Bool,EdgeColoredPlan}
    n = p.n
    sorted_colors = sort(p.colors)
    num_v_colors = isempty(sorted_colors) ? 0 : sorted_colors[end]
    allowed = p.allowed isa AllPairs ? trues(num_v_colors, num_v_colors) : copy(p.allowed)
    feasible = p.min_edges <= p.max_edges && p.min_degree <= p.max_degree
    edge_range = feasible ? (p.min_edges:p.max_edges) : (0:0)
    simple_p = SimpleGraphs(
        n;
        colors=sorted_colors,
        allowed=allowed,
        edges=edge_range,
        min_degree=p.min_degree,
        max_degree=p.max_degree,
        connectivity=p.connectivity,
    )
    ecplan = EdgeColoredPlan(
        n,
        p.num_colors,
        sorted_colors,
        p.min_edges,
        p.max_edges,
        p.min_degree,
        p.max_degree,
        p.color_symmetry,
        simple_p,
    )
    return (feasible, ecplan)
end

function colored_edge_graph_from_slots(
    n::Int,
    colors::Vector{Int},
    edge_u::Vector{Int},
    edge_v::Vector{Int},
    edge_vals::Vector{Int},
)::ColoredGraph
    m = length(edge_u)
    row_counts = zeros(Int, n)
    @inbounds for i in 1:m
        row_counts[edge_u[i]] += 1
    end
    offsets = Vector{Int}(undef, n + 1)
    offsets[1] = 1
    @inbounds for v in 1:n
        offsets[v + 1] = offsets[v] + row_counts[v]
    end
    targets = Vector{Int}(undef, m)
    edge_colors = Vector{Int}(undef, m)
    multiplicities = ones(Int, m)
    cursor = copy(view(offsets, 1:n))
    @inbounds for i in 1:m
        u = edge_u[i]
        pos = cursor[u]
        targets[pos] = edge_v[i]
        edge_colors[pos] = edge_vals[i]
        cursor[u] = pos + 1
    end
    return ColoredGraph(copy(colors), offsets, targets, edge_colors, multiplicities, m)
end

function backtrack_edge_colors_fixed!(
    canon_ws::CanonicalizationWorkspace,
    lex_ws::DecorationLexWorkspace,
    grp::StabilizerDecorationGroup,
    ecplan::EdgeColoredPlan,
    idx::Int,
    m::Int,
    edge_u::Vector{Int},
    edge_v::Vector{Int},
    vals::Vector{Int},
    emit_graph::F,
)::Nothing where {F}
    if idx > m
        g = colored_edge_graph_from_slots(ecplan.n, ecplan.colors, edge_u, edge_v, vals)
        emit_graph(canonical_form(g, canonicalize!(canon_ws, g)))
        return nothing
    end
    lo = decoration_slot_lower_bound(grp, vals, idx, 1)
    hi = ecplan.num_colors
    @inbounds for c in lo:hi
        vals[idx] = c
        if is_lex_min_prefix!(lex_ws, grp, vals, idx, false)
            backtrack_edge_colors_fixed!(
                canon_ws, lex_ws, grp, ecplan, idx + 1, m, edge_u, edge_v, vals, emit_graph
            )
        end
    end
    return nothing
end

function backtrack_edge_colors_symmetric!(
    canon_ws::CanonicalizationWorkspace,
    lex_ws::DecorationLexWorkspace,
    grp::StabilizerDecorationGroup,
    ecplan::EdgeColoredPlan,
    idx::Int,
    m::Int,
    max_used::Int,
    edge_u::Vector{Int},
    edge_v::Vector{Int},
    vals::Vector{Int},
    emit_graph::F,
)::Nothing where {F}
    if idx > m
        g = colored_edge_graph_from_slots(ecplan.n, ecplan.colors, edge_u, edge_v, vals)
        if ecplan.num_colors == 1
            emit_graph(canonical_form(g, canonicalize!(canon_ws, g)))
        else
            emit_graph(g)
        end
        return nothing
    end
    hi = min(ecplan.num_colors, max_used + 1)
    @inbounds for c in 1:hi
        vals[idx] = c
        if is_lex_min_prefix!(lex_ws, grp, vals, idx, true)
            next_max = c > max_used ? c : max_used
            backtrack_edge_colors_symmetric!(
                canon_ws,
                lex_ws,
                grp,
                ecplan,
                idx + 1,
                m,
                next_max,
                edge_u,
                edge_v,
                vals,
                emit_graph,
            )
        end
    end
    return nothing
end

function decorate_edge_colored_skeleton!(
    canon_ws::CanonicalizationWorkspace,
    ecplan::EdgeColoredPlan,
    edge_u::Vector{Int},
    edge_v::Vector{Int},
    v_gens::Vector{Vector{Int}},
    emit_graph::F,
)::Nothing where {F}
    m = length(edge_u)
    if m == 0
        g = ColoredGraph(
            copy(ecplan.colors), ones(Int, ecplan.n + 1), Int[], Int[], Int[], 0
        )
        emit_graph(canonical_form(g, canonicalize!(canon_ws, g)))
        return nothing
    end
    slot_gens = induced_edge_slot_generators(edge_u, edge_v, v_gens)
    grp = build_stabilizer_decoration_group(m, slot_gens)
    lex_ws = DecorationLexWorkspace(m, max(1, length(grp.G.base)), ecplan.num_colors)
    vals = zeros(Int, m)
    if ecplan.color_symmetry
        backtrack_edge_colors_symmetric!(
            canon_ws, lex_ws, grp, ecplan, 1, m, 0, edge_u, edge_v, vals, emit_graph
        )
    else
        backtrack_edge_colors_fixed!(
            canon_ws, lex_ws, grp, ecplan, 1, m, edge_u, edge_v, vals, emit_graph
        )
    end
    return nothing
end

struct EdgeColoredLeafCallback64{F}
    ecplan::EdgeColoredPlan
    emit::F
end

function (cb::EdgeColoredLeafCallback64)(
    ws::AugmentationWorkspace64,
    plan::SimpleAugmentationPlan,
    num_edges::Int,
    has_aut::Bool,
    aut_order::Int,
    gens::Vector{Vector{Int}},
)::Nothing
    n = plan.n
    v_gens = if has_aut
        isone(aut_order) ? Vector{Vector{Int}}() : gens
    else
        ord = solve_packed64_symmetric!(
            ws.canon_ws,
            ws.adj,
            ws.deg,
            n,
            plan.colors;
            find_canonical=false,
            record_gens=true,
        )
        extract_recorded_dense_generators(ws.canon_ws, n, ord)
    end
    edge_u = Vector{Int}(undef, num_edges)
    edge_v = Vector{Int}(undef, num_edges)
    pos = 1
    adj = ws.adj
    @inbounds for u in 1:n
        upper = u < 64 ? (adj[u] & (~UInt64(0) << u)) : UInt64(0)
        while !iszero(upper)
            v = trailing_zeros(upper) + 1
            upper &= upper - UInt64(1)
            edge_u[pos] = u
            edge_v[pos] = v
            pos += 1
        end
    end
    decorate_edge_colored_skeleton!(ws.canon_ws, cb.ecplan, edge_u, edge_v, v_gens, cb.emit)
    return nothing
end

struct GeneralEdgeColoredLeafCallback{F}
    ecplan::EdgeColoredPlan
    emit::F
end

function (cb::GeneralEdgeColoredLeafCallback)(
    canon_ws::CanonicalizationWorkspace, g::ColoredGraph
)::Nothing
    G = automorphism_group!(canon_ws, g)
    v_gens = if has_trivial_automorphisms(G)
        Vector{Vector{Int}}()
    else
        Vector{Int}[collect(Int, gen) for gen in generators(G)]
    end
    entries = edge_entries(g)
    m = length(entries)
    edge_u = Vector{Int}(undef, m)
    edge_v = Vector{Int}(undef, m)
    @inbounds for i in 1:m
        e = entries[i]
        edge_u[i] = e.src
        edge_v[i] = e.dst
    end
    decorate_edge_colored_skeleton!(canon_ws, cb.ecplan, edge_u, edge_v, v_gens, cb.emit)
    return nothing
end

function emit_small_edge_colored!(
    ecplan::EdgeColoredPlan, has_shard::Bool, shard_res::Int, emit::F
)::Nothing where {F}
    (!has_shard || shard_res == 0) || return nothing
    if ecplan.n == 0
        if ecplan.min_edges <= 0 <= ecplan.max_edges
            emit(ColoredGraph(Int[], Tuple{Int,Int}[]))
        end
    elseif ecplan.n == 1
        if ecplan.min_edges <= 0 <= ecplan.max_edges &&
            ecplan.min_degree <= 0 <= ecplan.max_degree
            emit(ColoredGraph(copy(ecplan.colors), Tuple{Int,Int}[]))
        end
    end
    return nothing
end

function foreach_edge_colored_serial(
    f::F, p::EdgeColoredGraphs, has_shard::Bool, shard_res::Int, shard_mod::Int
)::Nothing where {F}
    feasible, ecplan = build_edge_colored_plan(p)
    feasible || return nothing
    if ecplan.n <= 1
        emit_small_edge_colored!(ecplan, has_shard, shard_res, f)
        return nothing
    end
    sfeasible, splan = build_simple_plan(ecplan.simple_problem)
    sfeasible || return nothing
    run_simple_serial_core!(
        splan,
        has_shard,
        shard_res,
        shard_mod,
        EdgeColoredLeafCallback64(ecplan, f),
        GeneralEdgeColoredLeafCallback(ecplan, f),
        NoopSmallEmit(),
        true,
    )
    return nothing
end

function generate_edge_colored_serial(
    p::EdgeColoredGraphs, has_shard::Bool, shard_res::Int, shard_mod::Int
)::Vector{ColoredGraph}
    out = ColoredGraph[]
    foreach_edge_colored_serial(PushGraph(out), p, has_shard, shard_res, shard_mod)
    return sort!(out)
end

function foreach_edge_colored_threaded(
    f::F, p::EdgeColoredGraphs, has_shard::Bool, shard_res::Int, shard_mod::Int
)::Nothing where {F}
    feasible, ecplan = build_edge_colored_plan(p)
    feasible || return nothing
    if ecplan.n <= 1 || ecplan.n > 64 || Base.Threads.nthreads() <= 1
        foreach_edge_colored_serial(f, p, has_shard, shard_res, shard_mod)
        return nothing
    end
    sfeasible, splan = build_simple_plan(ecplan.simple_problem)
    sfeasible || return nothing
    nodes = collect_frontier64(splan, has_shard, shard_res, shard_mod, true)
    run_frontier_threaded!(splan, nodes, EdgeColoredLeafCallback64(ecplan, f), true)
    return nothing
end

struct MakeEdgeColoredCollectCallback
    ecplan::EdgeColoredPlan
end
@inline (m::MakeEdgeColoredCollectCallback)(bucket::Vector{ColoredGraph}) =
    EdgeColoredLeafCallback64(m.ecplan, PushGraph(bucket))

function generate_edge_colored_threaded(
    p::EdgeColoredGraphs, has_shard::Bool, shard_res::Int, shard_mod::Int
)::Vector{ColoredGraph}
    feasible, ecplan = build_edge_colored_plan(p)
    feasible || return ColoredGraph[]
    if ecplan.n <= 1 || ecplan.n > 64 || Base.Threads.nthreads() <= 1
        return generate_edge_colored_serial(p, has_shard, shard_res, shard_mod)
    end
    sfeasible, splan = build_simple_plan(ecplan.simple_problem)
    sfeasible || return ColoredGraph[]
    nodes = collect_frontier64(splan, has_shard, shard_res, shard_mod, true)
    return collect_frontier_threaded!(
        splan, nodes, MakeEdgeColoredCollectCallback(ecplan), true
    )
end

# --- Problem type: SimpleDiGraphs & OrientationMode ---

"""
    OrientationMode

Orientation constraint for [`SimpleDiGraphs`](@ref):

- `AllDigraphs`: simple loopless directed graphs (between distinct `u, v`, any subset of
  `u -> v` and `v -> u` may appear).
- `Oriented`: simple loopless oriented graphs (at most one of `u -> v` or `v -> u` between any
  distinct `u, v`, forbidding antiparallel 2-cycles).
- `Tournament`: complete oriented graphs (exactly one of `u -> v` or `v -> u` for every
  distinct pair `u != v`).
"""
@enum OrientationMode AllDigraphs Oriented Tournament

function default_digraph_edges(n::Int, orientation::OrientationMode)::UnitRange{Int}
    m = div(n * max(0, n - 1), 2)
    orientation == AllDigraphs && return 0:(2 * m)
    orientation == Oriented && return 0:m
    return m:m
end

"""
    SimpleDiGraphs(n; colors, edges, min_out_degree, max_out_degree, min_in_degree, max_in_degree, orientation, connectivity)

Generation problem of all simple loopless directed graphs on `n` vertices up to color-preserving
isomorphism.

`colors` assigns a vertex color in `1:C` to each vertex (every color used; default all 1).
`orientation` is an [`OrientationMode`](@ref): `AllDigraphs` (default), `Oriented`, or
`Tournament`. `edges` is an integer or unit range bounding [`num_edges`](@ref) (defaulting to
all feasible edge counts for `orientation`). `min_out_degree`, `max_out_degree`,
`min_in_degree`, and `max_in_degree` bound every vertex's out-degree and in-degree.
`connectivity` is `Connected` (weakly connected, default) or `AnyConnectivity`.

Enumerate graphs with [`foreach_graph`](@ref) or collect canonical [`ColoredDiGraph`](@ref)
representatives with [`generate_graphs`](@ref). Invalid input raises `ArgumentError`.

# Examples
```jldoctest
julia> length(generate_graphs(SimpleDiGraphs(3; orientation=AllDigraphs, connectivity=AnyConnectivity)))
16

julia> length(generate_graphs(SimpleDiGraphs(5; orientation=Tournament)))
12
```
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

function SimpleDiGraphs(
    n::Integer;
    colors::AbstractVector{<:Integer}=ones(Int, max(0, Int(n))),
    orientation::OrientationMode=AllDigraphs,
    edges::Union{Integer,AbstractUnitRange{<:Integer}}=default_digraph_edges(
        max(0, Int(n)), orientation
    ),
    min_out_degree::Integer=0,
    max_out_degree::Integer=max(0, Int(n) - 1),
    min_in_degree::Integer=0,
    max_in_degree::Integer=max(0, Int(n) - 1),
    connectivity::Connectivity=Connected,
)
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

vertex_colors(p::SimpleDiGraphs)::Vector{Int} = copy(p.colors)

struct PushDiGraph
    out::Vector{ColoredDiGraph}
end
@inline function (p::PushDiGraph)(g::ColoredDiGraph)::Nothing
    push!(p.out, g)
    return nothing
end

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

    simple_min_edges = cld(p.min_edges, undir_cap)
    if p.connectivity == Connected && n >= 2
        simple_min_edges = max(simple_min_edges, n - 1)
    end
    simple_max_edges = min(p.max_edges, max_undir_edges)

    simple_min_degree = if allow_bidir
        max(p.min_out_degree, p.min_in_degree)
    else
        p.min_out_degree + p.min_in_degree
    end
    simple_max_degree = min(max(0, n - 1), p.max_out_degree + p.max_in_degree)

    feasible =
        p.min_edges <= p.max_edges &&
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
        p.min_edges,
        p.max_edges,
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

function backtrack_digraph_arcs!(
    canon_ws::CanonicalizationWorkspace,
    lex_ws::DecorationLexWorkspace,
    grp::StabilizerDecorationGroup,
    dplan::DiGraphDecorationPlan,
    idx::Int,
    m::Int,
    cur_arcs::Int,
    edge_u::Vector{Int},
    edge_v::Vector{Int},
    out_deg::Vector{Int},
    in_deg::Vector{Int},
    rem_inc::Matrix{Int},
    arc_vals::Vector{Int},
    emit_graph::F,
)::Nothing where {F}
    if idx > m
        dplan.min_edges <= cur_arcs <= dplan.max_edges || return nothing
        g = colored_digraph_from_arc_slots(
            dplan.n, dplan.colors, edge_u, edge_v, arc_vals, cur_arcs
        )
        emit_graph(canonical_form(g, canonicalize!(canon_ws, g)))
        return nothing
    end

    u = @inbounds edge_u[idx]
    v = @inbounds edge_v[idx]
    ou = @inbounds out_deg[u]
    iu = @inbounds in_deg[u]
    ov = @inbounds out_deg[v]
    iv = @inbounds in_deg[v]
    rem_u = @inbounds rem_inc[idx + 1, u]
    rem_v = @inbounds rem_inc[idx + 1, v]
    rem_e = m - idx
    undir_cap = dplan.allow_bidirectional ? 2 : 1
    min_e = dplan.min_edges
    max_e = dplan.max_edges
    min_out = dplan.min_out_degree
    max_out = dplan.max_out_degree
    min_in = dplan.min_in_degree
    max_in = dplan.max_in_degree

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
        @inbounds begin
            arc_vals[s1] = 0
            arc_vals[s2] = 1
        end
        if is_lex_min_prefix!(lex_ws, grp, arc_vals, s2, false)
            @inbounds begin
                out_deg[v] = ov + 1
                in_deg[u] = iu + 1
            end
            backtrack_digraph_arcs!(
                canon_ws,
                lex_ws,
                grp,
                dplan,
                idx + 1,
                m,
                cur_arcs + 1,
                edge_u,
                edge_v,
                out_deg,
                in_deg,
                rem_inc,
                arc_vals,
                emit_graph,
            )
            @inbounds begin
                out_deg[v] = ov
                in_deg[u] = iu
            end
        end
    end

    # Option 2: (1, 0) -> arc u -> v (adds 1 arc).
    if ou + 1 <= max_out &&
        iv + 1 <= max_in &&
        ov + rem_v >= min_out &&
        iu + rem_u >= min_in &&
        cur_arcs + 1 + rem_e <= max_e &&
        cur_arcs + 1 + rem_e * undir_cap >= min_e
        @inbounds begin
            arc_vals[s1] = 1
            arc_vals[s2] = 0
        end
        lb2 = decoration_slot_lower_bound(grp, arc_vals, s2, 0)
        if lb2 == 0 && is_lex_min_prefix!(lex_ws, grp, arc_vals, s2, false)
            @inbounds begin
                out_deg[u] = ou + 1
                in_deg[v] = iv + 1
            end
            backtrack_digraph_arcs!(
                canon_ws,
                lex_ws,
                grp,
                dplan,
                idx + 1,
                m,
                cur_arcs + 1,
                edge_u,
                edge_v,
                out_deg,
                in_deg,
                rem_inc,
                arc_vals,
                emit_graph,
            )
            @inbounds begin
                out_deg[u] = ou
                in_deg[v] = iv
            end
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
        @inbounds begin
            arc_vals[s1] = 1
            arc_vals[s2] = 1
        end
        if is_lex_min_prefix!(lex_ws, grp, arc_vals, s2, false)
            @inbounds begin
                out_deg[u] = ou + 1
                in_deg[v] = iv + 1
                out_deg[v] = ov + 1
                in_deg[u] = iu + 1
            end
            backtrack_digraph_arcs!(
                canon_ws,
                lex_ws,
                grp,
                dplan,
                idx + 1,
                m,
                cur_arcs + 2,
                edge_u,
                edge_v,
                out_deg,
                in_deg,
                rem_inc,
                arc_vals,
                emit_graph,
            )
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

function decorate_digraph_skeleton!(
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

    arc_gens = induced_directed_arc_generators(edge_u, edge_v, v_gens)
    grp = build_stabilizer_decoration_group(2 * m, arc_gens)
    lex_ws = DecorationLexWorkspace(2 * m, max(1, length(grp.G.base)), 2)
    out_deg = zeros(Int, n)
    in_deg = zeros(Int, n)
    arc_vals = zeros(Int, 2 * m)
    backtrack_digraph_arcs!(
        canon_ws,
        lex_ws,
        grp,
        dplan,
        1,
        m,
        0,
        edge_u,
        edge_v,
        out_deg,
        in_deg,
        rem_inc,
        arc_vals,
        emit_graph,
    )
    return nothing
end

struct DiGraphLeafCallback64{F}
    dplan::DiGraphDecorationPlan
    emit::F
end

function (cb::DiGraphLeafCallback64)(
    ws::AugmentationWorkspace64,
    plan::SimpleAugmentationPlan,
    num_edges::Int,
    has_aut::Bool,
    aut_order::Int,
    gens::Vector{Vector{Int}},
)::Nothing
    n = plan.n
    v_gens = if has_aut
        isone(aut_order) ? Vector{Vector{Int}}() : gens
    else
        ord = solve_packed64_symmetric!(
            ws.canon_ws,
            ws.adj,
            ws.deg,
            n,
            plan.colors;
            find_canonical=false,
            record_gens=true,
        )
        extract_recorded_dense_generators(ws.canon_ws, n, ord)
    end
    edge_u = Vector{Int}(undef, num_edges)
    edge_v = Vector{Int}(undef, num_edges)
    pos = 1
    adj = ws.adj
    @inbounds for u in 1:n
        upper = u < 64 ? (adj[u] & (~UInt64(0) << u)) : UInt64(0)
        while !iszero(upper)
            v = trailing_zeros(upper) + 1
            upper &= upper - UInt64(1)
            edge_u[pos] = u
            edge_v[pos] = v
            pos += 1
        end
    end
    simple_deg = ws.deg[1:n]
    decorate_digraph_skeleton!(
        ws.canon_ws, cb.dplan, edge_u, edge_v, simple_deg, v_gens, cb.emit
    )
    return nothing
end

struct GeneralDiGraphLeafCallback{F}
    dplan::DiGraphDecorationPlan
    emit::F
end

function (cb::GeneralDiGraphLeafCallback)(
    canon_ws::CanonicalizationWorkspace, g::ColoredGraph
)::Nothing
    n = num_vertices(g)
    G = automorphism_group!(canon_ws, g)
    v_gens = if has_trivial_automorphisms(G)
        Vector{Vector{Int}}()
    else
        Vector{Int}[collect(Int, gen) for gen in generators(G)]
    end
    entries = edge_entries(g)
    m = length(entries)
    edge_u = Vector{Int}(undef, m)
    edge_v = Vector{Int}(undef, m)
    simple_deg = zeros(Int, n)
    @inbounds for i in 1:m
        e = entries[i]
        edge_u[i] = e.src
        edge_v[i] = e.dst
        simple_deg[e.src] += 1
        simple_deg[e.dst] += 1
    end
    decorate_digraph_skeleton!(
        canon_ws, cb.dplan, edge_u, edge_v, simple_deg, v_gens, cb.emit
    )
    return nothing
end

function collect_digraph_frontier_threaded!(
    plan::SimpleAugmentationPlan,
    nodes::Vector{FrontierNode64},
    dplan::DiGraphDecorationPlan,
)::Vector{ColoredDiGraph}
    total = length(nodes)
    total == 0 && return ColoredDiGraph[]
    nt = min(Base.Threads.nthreads(), total)
    buckets = [ColoredDiGraph[] for _ in 1:nt]
    if nt <= 1
        run_frontier_slice64!(
            plan,
            nodes,
            1,
            total,
            DiGraphLeafCallback64(dplan, PushDiGraph(buckets[1])),
            true,
        )
        return sort!(buckets[1])
    end
    tasks = Vector{Task}(undef, nt)
    for tid in 1:nt
        lo = div((tid - 1) * total, nt) + 1
        hi = div(tid * total, nt)
        bucket = buckets[tid]
        tasks[tid] = Base.Threads.@spawn run_frontier_slice64!(
            plan, nodes, lo, hi, DiGraphLeafCallback64(dplan, PushDiGraph(bucket)), true
        )
    end
    for tid in 1:nt
        wait(tasks[tid])
    end
    total_graphs = sum(length, buckets; init=0)
    out = Vector{ColoredDiGraph}(undef, total_graphs)
    pos = 1
    for tid in 1:nt
        b = buckets[tid]
        nb = length(b)
        if nb > 0
            copyto!(out, pos, b, 1, nb)
            pos += nb
        end
    end
    return sort!(out)
end

# --- Dedicated fast vertex-by-vertex McKay CCP for Tournament ---

function solve_packed64_directed!(
    ws::CanonicalizationWorkspace,
    out_adj::Vector{UInt64},
    in_adj::Vector{UInt64},
    out_deg::Vector{Int},
    k::Int,
    colors::AbstractVector{Int};
    find_canonical::Bool=true,
    record_gens::Bool=true,
)::Int
    k > ws.capacity && reserve!(ws, k)
    kernel = ws.kernels[1]
    buffer = ws.buffers[1]
    general = kernel.general
    p64 = ensure_packed64!(kernel)
    out_rows = p64.out_rows
    in_rows = p64.in_rows
    max_deg = 0
    sym = true
    @inbounds for v in 1:k
        ov = out_adj[v]
        iv = in_adj[v]
        out_rows[v] = ov
        in_rows[v] = iv
        dv = out_deg[v]
        dv > max_deg && (max_deg = dv)
        sym && ov != iv && (sym = false)
    end
    p64.symmetric = sym
    p64.max_out_degree = max_deg
    p64.n = k

    enter_kernel_search_flags!(general, record_gens, find_canonical, false)
    try
        canonicalize_directed_packed!(buffer, general, p64, k, colors)
    finally
        exit_kernel_search_flags!(general, record_gens)
    end
    return buffer.automorphism_order
end

function colored_digraph_from_adjacency64(
    out_adj::Vector{UInt64}, colors::Vector{Int}, n::Int, num_edges::Int
)::ColoredDiGraph
    offsets = Vector{Int}(undef, n + 1)
    targets = Vector{Int}(undef, num_edges)
    edge_colors = ones(Int, num_edges)
    multiplicities = ones(Int, num_edges)
    pos = 1
    @inbounds for u in 1:n
        offsets[u] = pos
        row = out_adj[u]
        while !iszero(row)
            v = trailing_zeros(row) + 1
            row &= row - UInt64(1)
            targets[pos] = v
            pos += 1
        end
    end
    @inbounds offsets[n + 1] = pos
    return ColoredDiGraph(
        copy(colors), offsets, targets, edge_colors, multiplicities, num_edges
    )
end

struct TournamentPlan
    n::Int
    colors::Vector{Int}
    eff_min_out::Int
    eff_max_out::Int
    total_edges::Int
    same_color_mask::Vector{UInt64}
    k_split::Int
end

function build_tournament_plan(p::SimpleDiGraphs)::Tuple{Bool,TournamentPlan}
    n = p.n
    sorted_colors = sort(p.colors)
    total_edges = div(n * max(0, n - 1), 2)
    eff_min_out = if n == 0
        0
    else
        max(p.min_out_degree, (n - 1) - p.max_in_degree)
    end
    eff_max_out = if n == 0
        0
    else
        min(p.max_out_degree, (n - 1) - p.min_in_degree)
    end
    feasible =
        p.min_edges <= total_edges <= p.max_edges &&
        p.min_out_degree <= p.max_out_degree &&
        p.min_in_degree <= p.max_in_degree &&
        eff_min_out <= eff_max_out
    same_color_mask = zeros(UInt64, n)
    if n <= 64
        @inbounds for k in 1:n
            ck = sorted_colors[k]
            sm = UInt64(0)
            for u in 1:(k - 1)
                sorted_colors[u] == ck && (sm |= UInt64(1) << (u - 1))
            end
            same_color_mask[k] = sm
        end
    end
    k_split = choose_split_depth(n)
    plan = TournamentPlan(
        n, sorted_colors, eff_min_out, eff_max_out, total_edges, same_color_mask, k_split
    )
    return (feasible, plan)
end

mutable struct TournamentWorkspace64
    canon_ws::CanonicalizationWorkspace
    out_adj::Vector{UInt64}
    in_adj::Vector{UInt64}
    out_deg::Vector{Int}
    orbit_queue::Vector{UInt64}
    orbit_seen::Set{UInt64}
    cand_r1::Vector{Int}
    cand_r2::Vector{Int}
    frontier_counter::Int
end

function TournamentWorkspace64(n::Int)
    cap = max(n, 2)
    canon_ws = CanonicalizationWorkspace()
    reserve!(canon_ws, cap)
    return TournamentWorkspace64(
        canon_ws,
        zeros(UInt64, cap),
        zeros(UInt64, cap),
        zeros(Int, cap),
        UInt64[],
        Set{UInt64}(),
        Int[],
        Int[],
        0,
    )
end

struct FrontierNodeTournament64
    k::Int
    out_adj::Vector{UInt64}
    in_adj::Vector{UInt64}
    out_deg::Vector{Int}
    gens::Vector{Vector{Int}}
end

struct TournamentFrontierCollector64
    nodes::Vector{FrontierNodeTournament64}
end

struct NoTournamentFrontierSink end

@inline function local_tournament_score64(
    out_adj::Vector{UInt64}, out_deg::Vector{Int}, colors::Vector{Int}, v::Int
)::UInt64
    s1 = UInt64(0)
    s2 = UInt64(0)
    sc = UInt64(0)
    nb = @inbounds out_adj[v]
    @inbounds while !iszero(nb)
        w = trailing_zeros(nb) + 1
        nb &= nb - UInt64(1)
        dw = UInt64(out_deg[w])
        s1 += dw
        s2 += dw * dw
        sc += UInt64(colors[w]) * (dw + UInt64(1))
    end
    return (s1 << 42) | ((s2 & UInt64(0x1fffff)) << 21) | (sc & UInt64(0x1fffff))
end

function is_orbit_min_tournament_subset64!(
    ws::TournamentWorkspace64, subset::UInt64, gens::Vector{Vector{Int}}
)::Bool
    isempty(gens) && return true
    @inbounds for g in gens
        nxt = apply_permutation_mask64(subset, g)
        nxt < subset && return false
    end
    queue = ws.orbit_queue
    seen = ws.orbit_seen
    empty!(queue)
    empty!(seen)
    push!(queue, subset)
    push!(seen, subset)
    head = 1
    @inbounds while head <= length(queue)
        cur = queue[head]
        head += 1
        for g in gens
            nxt = apply_permutation_mask64(cur, g)
            nxt < subset && return false
            if !(nxt in seen)
                push!(seen, nxt)
                push!(queue, nxt)
            end
        end
    end
    return true
end

function test_and_recurse_tournament64!(
    ws::TournamentWorkspace64,
    plan::TournamentPlan,
    k::Int,
    subset::UInt64,
    d::Int,
    gens_X::Vector{Vector{Int}},
    has_shard::Bool,
    shard_res::Int,
    shard_mod::Int,
    frontier_sink::FS,
    emit_graph::F,
)::Nothing where {FS,F}
    is_orbit_min_tournament_subset64!(ws, subset, gens_X) || return nothing

    m = k - 1
    out_adj = ws.out_adj
    in_adj = ws.in_adj
    out_deg = ws.out_deg
    colors = plan.colors
    bit_k = UInt64(1) << (k - 1)
    all_prev = packed_all_mask(UInt64, m)
    in_mask = all_prev & ~subset

    # Apply vertex k: k -> u for u in subset, u -> k for u in in_mask.
    @inbounds begin
        out_adj[k] = subset
        in_adj[k] = in_mask
        out_deg[k] = d
        rem_out = subset
        while !iszero(rem_out)
            u = trailing_zeros(rem_out) + 1
            rem_out &= rem_out - UInt64(1)
            in_adj[u] |= bit_k
        end
        rem_in = in_mask
        while !iszero(rem_in)
            u = trailing_zeros(rem_in) + 1
            rem_in &= rem_in - UInt64(1)
            out_adj[u] |= bit_k
            out_deg[u] += 1
        end
    end

    # Tiered canonical deletion test on same-color vertices.
    accepted = true
    has_aut = false
    aut_order = 1
    gens_Y = Vector{Vector{Int}}()

    cand_r1 = ws.cand_r1
    empty!(cand_r1)
    rem_same = @inbounds plan.same_color_mask[k]
    @inbounds while !iszero(rem_same)
        v = trailing_zeros(rem_same) + 1
        rem_same &= rem_same - UInt64(1)
        dv = out_deg[v]
        if dv > d
            accepted = false
            break
        elseif dv == d
            push!(cand_r1, v)
        end
    end
    accepted && push!(cand_r1, k)

    if accepted && length(cand_r1) > 1
        cand_r2 = ws.cand_r2
        empty!(cand_r2)
        score_k = local_tournament_score64(out_adj, out_deg, colors, k)
        @inbounds for idx in 1:(length(cand_r1) - 1)
            v = cand_r1[idx]
            sv = local_tournament_score64(out_adj, out_deg, colors, v)
            if sv > score_k
                accepted = false
                break
            elseif sv == score_k
                push!(cand_r2, v)
            end
        end
        if accepted && !isempty(cand_r2)
            push!(cand_r2, k)
            aut_order = solve_packed64_directed!(
                ws.canon_ws,
                out_adj,
                in_adj,
                out_deg,
                k,
                colors;
                find_canonical=true,
                record_gens=true,
            )
            has_aut = true
            best_rank = -1
            best_v = 0
            @inbounds for v in cand_r2
                rk = packed64_canonical_rank(ws.canon_ws, v)
                if rk > best_rank
                    best_rank = rk
                    best_v = v
                end
            end
            if isone(aut_order)
                accepted = (best_v == k)
            else
                accepted = packed64_same_orbit(ws.canon_ws, best_v, k)
            end
            if accepted && k < plan.n
                gens_Y = extract_recorded_dense_generators(ws.canon_ws, k, aut_order)
            end
        end
    end

    if accepted
        pass_shard = true
        if k == plan.k_split
            idx = ws.frontier_counter
            ws.frontier_counter = idx + 1
            if has_shard && (idx % shard_mod != shard_res)
                pass_shard = false
            end
        end

        if pass_shard
            if frontier_sink isa TournamentFrontierCollector64 && k == plan.k_split
                if k < plan.n && !has_aut
                    aut_order = solve_packed64_directed!(
                        ws.canon_ws,
                        out_adj,
                        in_adj,
                        out_deg,
                        k,
                        colors;
                        find_canonical=false,
                        record_gens=true,
                    )
                    gens_Y = extract_recorded_dense_generators(ws.canon_ws, k, aut_order)
                end
                push!(
                    frontier_sink.nodes,
                    FrontierNodeTournament64(
                        k, out_adj[1:k], in_adj[1:k], out_deg[1:k], gens_Y
                    ),
                )
            elseif k == plan.n
                g = colored_digraph_from_adjacency64(
                    out_adj, colors, plan.n, plan.total_edges
                )
                emit_graph(canonical_form(g, canonicalize!(ws.canon_ws, g)))
            else
                if !has_aut
                    aut_order = solve_packed64_directed!(
                        ws.canon_ws,
                        out_adj,
                        in_adj,
                        out_deg,
                        k,
                        colors;
                        find_canonical=false,
                        record_gens=true,
                    )
                    gens_Y = extract_recorded_dense_generators(ws.canon_ws, k, aut_order)
                end
                expand_tournament_node64!(
                    ws,
                    plan,
                    k + 1,
                    gens_Y,
                    has_shard,
                    shard_res,
                    shard_mod,
                    frontier_sink,
                    emit_graph,
                )
            end
        end
    end

    # Undo vertex k cleanly.
    @inbounds begin
        out_adj[k] = UInt64(0)
        in_adj[k] = UInt64(0)
        out_deg[k] = 0
        rem_out = subset
        while !iszero(rem_out)
            u = trailing_zeros(rem_out) + 1
            rem_out &= rem_out - UInt64(1)
            in_adj[u] &= ~bit_k
        end
        rem_in = in_mask
        while !iszero(rem_in)
            u = trailing_zeros(rem_in) + 1
            rem_in &= rem_in - UInt64(1)
            out_adj[u] &= ~bit_k
            out_deg[u] -= 1
        end
    end
    return nothing
end

function choose_tournament_subsets64!(
    ws::TournamentWorkspace64,
    plan::TournamentPlan,
    k::Int,
    need::Int,
    avail::UInt64,
    chosen::UInt64,
    target_d::Int,
    gens_X::Vector{Vector{Int}},
    has_shard::Bool,
    shard_res::Int,
    shard_mod::Int,
    frontier_sink::FS,
    emit_graph::F,
)::Nothing where {FS,F}
    if need == 0
        test_and_recurse_tournament64!(
            ws,
            plan,
            k,
            chosen,
            target_d,
            gens_X,
            has_shard,
            shard_res,
            shard_mod,
            frontier_sink,
            emit_graph,
        )
        return nothing
    end
    count_ones(avail) < need && return nothing
    rem = avail
    while count_ones(rem) >= need
        u = trailing_zeros(rem) + 1
        u_bit = UInt64(1) << (u - 1)
        rem &= ~u_bit
        choose_tournament_subsets64!(
            ws,
            plan,
            k,
            need - 1,
            rem,
            chosen | u_bit,
            target_d,
            gens_X,
            has_shard,
            shard_res,
            shard_mod,
            frontier_sink,
            emit_graph,
        )
    end
    return nothing
end

function expand_tournament_node64!(
    ws::TournamentWorkspace64,
    plan::TournamentPlan,
    k::Int,
    gens_X::Vector{Vector{Int}},
    has_shard::Bool,
    shard_res::Int,
    shard_mod::Int,
    frontier_sink::FS,
    emit_graph::F,
)::Nothing where {FS,F}
    m = k - 1
    rem_future = plan.n - k
    out_deg = ws.out_deg
    min_out = plan.eff_min_out
    max_out = plan.eff_max_out

    mandatory_mask = UInt64(0)
    forbidden_mask = UInt64(0)
    @inbounds for u in 1:m
        du = out_deg[u]
        u_bit = UInt64(1) << (u - 1)
        if du == max_out
            # u cannot gain another out-edge -> k -> u is mandatory.
            mandatory_mask |= u_bit
        end
        if du + rem_future < min_out
            # u must gain an out-edge now -> u -> k is mandatory (k -> u forbidden).
            du + 1 + rem_future < min_out && return nothing
            forbidden_mask |= u_bit
        end
    end
    !iszero(mandatory_mask & forbidden_mask) && return nothing

    all_prev = packed_all_mask(UInt64, m)
    same_mask = @inbounds plan.same_color_mask[k]
    m1 = 0
    max_same_mask = UInt64(0)
    if !iszero(same_mask)
        m1 = -1
        rem_s = same_mask
        @inbounds while !iszero(rem_s)
            v = trailing_zeros(rem_s) + 1
            rem_s &= rem_s - UInt64(1)
            dv = out_deg[v]
            if dv > m1
                m1 = dv
                max_same_mask = UInt64(1) << (v - 1)
            elseif dv == m1
                max_same_mask |= UInt64(1) << (v - 1)
            end
        end
    end

    d_lo = max(0, min_out - rem_future, m1, count_ones(mandatory_mask))
    d_hi = min(m, max_out, m - count_ones(forbidden_mask))
    d_lo > d_hi && return nothing

    for target_d in d_lo:d_hi
        eff_mand = mandatory_mask
        if !iszero(same_mask) && target_d == m1
            # Any vertex in `max_same_mask` omitted from `subset` would reach out-degree `m1 + 1 > target_d`.
            !iszero(forbidden_mask & max_same_mask) && continue
            eff_mand |= max_same_mask
        end
        n_mand = count_ones(eff_mand)
        n_mand > target_d && continue
        avail = all_prev & ~forbidden_mask & ~eff_mand
        choose_tournament_subsets64!(
            ws,
            plan,
            k,
            target_d - n_mand,
            avail,
            eff_mand,
            target_d,
            gens_X,
            has_shard,
            shard_res,
            shard_mod,
            frontier_sink,
            emit_graph,
        )
    end
    return nothing
end

# General n > 64 fallback for Tournament (rare; e.g. tight degree filters).
mutable struct GeneralTournamentState
    canon_ws::CanonicalizationWorkspace
    out_adj::Vector{Vector{Int}}
    out_deg::Vector{Int}
    frontier_counter::Int
end

function colored_digraph_from_adjacency_general(
    out_adj::Vector{Vector{Int}}, colors::Vector{Int}, n::Int, num_edges::Int
)::ColoredDiGraph
    offsets = Vector{Int}(undef, n + 1)
    targets = Vector{Int}(undef, num_edges)
    edge_colors = ones(Int, num_edges)
    multiplicities = ones(Int, num_edges)
    pos = 1
    @inbounds for u in 1:n
        offsets[u] = pos
        for v in out_adj[u]
            targets[pos] = v
            pos += 1
        end
        hi = pos - 1
        lo = offsets[u]
        hi > lo && heapsort_range!(targets, lo, hi)
    end
    @inbounds offsets[n + 1] = pos
    return ColoredDiGraph(
        copy(colors), offsets, targets, edge_colors, multiplicities, num_edges
    )
end

function expand_tournament_general!(
    st::GeneralTournamentState,
    plan::TournamentPlan,
    k::Int,
    gens_X::Vector{Vector{Int}},
    has_shard::Bool,
    shard_res::Int,
    shard_mod::Int,
    emit_graph::F,
)::Nothing where {F}
    m = k - 1
    rem_future = plan.n - k
    out_deg = st.out_deg
    min_out = plan.eff_min_out
    max_out = plan.eff_max_out
    mandatory = Int[]
    forbidden = falses(m)
    for u in 1:m
        du = out_deg[u]
        is_m = du == max_out
        is_f = du + rem_future < min_out
        if is_f && du + 1 + rem_future < min_out
            return nothing
        end
        is_m && is_f && return nothing
        is_m && push!(mandatory, u)
        forbidden[u] = is_f
    end
    mand_set = Set{Int}(mandatory)
    opt = Int[u for u in 1:m if !forbidden[u] && !(u in mand_set)]
    d_lo = max(0, min_out - rem_future, length(mandatory))
    d_hi = min(m, max_out, m - count(forbidden))
    d_lo > d_hi && return nothing
    chosen = copy(mandatory)
    for target_d in d_lo:d_hi
        choose_tournament_general!(
            st,
            plan,
            k,
            target_d - length(mandatory),
            1,
            opt,
            chosen,
            target_d,
            gens_X,
            has_shard,
            shard_res,
            shard_mod,
            emit_graph,
        )
    end
    return nothing
end

function choose_tournament_general!(
    st::GeneralTournamentState,
    plan::TournamentPlan,
    k::Int,
    need::Int,
    start_idx::Int,
    opt::Vector{Int},
    chosen::Vector{Int},
    target_d::Int,
    gens_X::Vector{Vector{Int}},
    has_shard::Bool,
    shard_res::Int,
    shard_mod::Int,
    emit_graph::F,
)::Nothing where {F}
    if need == 0
        is_orbit_min_subset_general(chosen, gens_X) || return nothing
        m = k - 1
        in_chosen = falses(m)
        for u in chosen
            in_chosen[u] = true
            push!(st.out_adj[k], u)
        end
        st.out_deg[k] = target_d
        for u in 1:m
            if !in_chosen[u]
                push!(st.out_adj[u], k)
                st.out_deg[u] += 1
            end
        end

        accepted = true
        gens_Y = Vector{Vector{Int}}()
        have_gens = false
        ck = plan.colors[k]
        r1 = Int[]
        for v in 1:k
            plan.colors[v] == ck || continue
            dv = st.out_deg[v]
            if dv > target_d
                accepted = false
                break
            elseif dv == target_d
                push!(r1, v)
            end
        end
        if accepted && length(r1) > 1
            g_sub = colored_digraph_from_adjacency_general(
                st.out_adj, plan.colors[1:k], k, div(k * (k - 1), 2)
            )
            c, G = canonicalize_with_group!(st.canon_ws, g_sub)
            best_rank = -1
            best_v = 0
            for v in r1
                rk = canonical_rank(c, v)
                if rk > best_rank
                    best_rank = rk
                    best_v = v
                end
            end
            if has_trivial_automorphisms(c)
                accepted = (best_v == k)
            else
                accepted = (G.orbits[best_v] == G.orbits[k])
            end
            if accepted && k < plan.n
                have_gens = true
                if !has_trivial_automorphisms(G)
                    gens_Y = Vector{Int}[collect(Int, gen) for gen in generators(G)]
                end
            end
        end

        if accepted
            pass_shard = true
            if k == plan.k_split
                idx = st.frontier_counter
                st.frontier_counter = idx + 1
                if has_shard && (idx % shard_mod != shard_res)
                    pass_shard = false
                end
            end
            if pass_shard
                if k == plan.n
                    g_leaf = colored_digraph_from_adjacency_general(
                        st.out_adj, plan.colors, plan.n, plan.total_edges
                    )
                    emit_graph(canonical_form(g_leaf, canonicalize!(st.canon_ws, g_leaf)))
                else
                    if !have_gens
                        g_sub = colored_digraph_from_adjacency_general(
                            st.out_adj, plan.colors[1:k], k, div(k * (k - 1), 2)
                        )
                        G = automorphism_group!(st.canon_ws, g_sub)
                        if !has_trivial_automorphisms(G)
                            gens_Y = Vector{Int}[collect(Int, gen) for gen in generators(G)]
                        end
                    end
                    expand_tournament_general!(
                        st, plan, k + 1, gens_Y, has_shard, shard_res, shard_mod, emit_graph
                    )
                end
            end
        end

        for u in 1:m
            if !in_chosen[u]
                pop!(st.out_adj[u])
                st.out_deg[u] -= 1
            end
        end
        empty!(st.out_adj[k])
        st.out_deg[k] = 0
        return nothing
    end
    length(opt) - start_idx + 1 < need && return nothing
    for idx in start_idx:(length(opt) - need + 1)
        push!(chosen, opt[idx])
        choose_tournament_general!(
            st,
            plan,
            k,
            need - 1,
            idx + 1,
            opt,
            chosen,
            target_d,
            gens_X,
            has_shard,
            shard_res,
            shard_mod,
            emit_graph,
        )
        pop!(chosen)
    end
    return nothing
end

struct NoopDiGraphEmit end
@inline (::NoopDiGraphEmit)(::ColoredDiGraph)::Nothing = nothing

function collect_tournament_frontier64(
    plan::TournamentPlan, has_shard::Bool, shard_res::Int, shard_mod::Int
)::Vector{FrontierNodeTournament64}
    ws = TournamentWorkspace64(plan.n)
    sink = TournamentFrontierCollector64(FrontierNodeTournament64[])
    expand_tournament_node64!(
        ws,
        plan,
        2,
        Vector{Vector{Int}}(),
        has_shard,
        shard_res,
        shard_mod,
        sink,
        NoopDiGraphEmit(),
    )
    return sink.nodes
end

function run_tournament_frontier_slice64!(
    plan::TournamentPlan,
    nodes::Vector{FrontierNodeTournament64},
    lo::Int,
    hi::Int,
    emit_graph::F,
)::Nothing where {F}
    ws = TournamentWorkspace64(plan.n)
    @inbounds for idx in lo:hi
        node = nodes[idx]
        k = node.k
        for v in 1:plan.n
            ws.out_adj[v] = v <= k ? node.out_adj[v] : UInt64(0)
            ws.in_adj[v] = v <= k ? node.in_adj[v] : UInt64(0)
            ws.out_deg[v] = v <= k ? node.out_deg[v] : 0
        end
        if k == plan.n
            g = colored_digraph_from_adjacency64(
                ws.out_adj, plan.colors, plan.n, plan.total_edges
            )
            emit_graph(canonical_form(g, canonicalize!(ws.canon_ws, g)))
        else
            expand_tournament_node64!(
                ws,
                plan,
                k + 1,
                node.gens,
                false,
                0,
                1,
                NoTournamentFrontierSink(),
                emit_graph,
            )
        end
    end
    return nothing
end

function emit_small_digraph!(
    p::SimpleDiGraphs, has_shard::Bool, shard_res::Int, emit::F
)::Nothing where {F}
    (!has_shard || shard_res == 0) || return nothing
    if p.n == 0
        if p.min_edges <= 0 <= p.max_edges
            emit(ColoredDiGraph(Int[], Tuple{Int,Int}[]))
        end
    elseif p.n == 1
        if p.min_edges <= 0 <= p.max_edges &&
            p.min_out_degree <= 0 <= p.max_out_degree &&
            p.min_in_degree <= 0 <= p.max_in_degree
            emit(ColoredDiGraph(sort(p.colors), Tuple{Int,Int}[]))
        end
    end
    return nothing
end

function foreach_tournament_serial(
    f::F, p::SimpleDiGraphs, has_shard::Bool, shard_res::Int, shard_mod::Int
)::Nothing where {F}
    feasible, plan = build_tournament_plan(p)
    feasible || return nothing
    if plan.n <= 1
        emit_small_digraph!(p, has_shard, shard_res, f)
        return nothing
    end
    if plan.n <= 64
        ws = TournamentWorkspace64(plan.n)
        expand_tournament_node64!(
            ws,
            plan,
            2,
            Vector{Vector{Int}}(),
            has_shard,
            shard_res,
            shard_mod,
            NoTournamentFrontierSink(),
            f,
        )
    else
        st = GeneralTournamentState(
            CanonicalizationWorkspace(), [Int[] for _ in 1:plan.n], zeros(Int, plan.n), 0
        )
        expand_tournament_general!(
            st, plan, 2, Vector{Vector{Int}}(), has_shard, shard_res, shard_mod, f
        )
    end
    return nothing
end

function foreach_tournament_threaded(
    f::F, p::SimpleDiGraphs, has_shard::Bool, shard_res::Int, shard_mod::Int
)::Nothing where {F}
    feasible, plan = build_tournament_plan(p)
    feasible || return nothing
    if plan.n <= 1 || plan.n > 64 || Base.Threads.nthreads() <= 1
        foreach_tournament_serial(f, p, has_shard, shard_res, shard_mod)
        return nothing
    end
    nodes = collect_tournament_frontier64(plan, has_shard, shard_res, shard_mod)
    total = length(nodes)
    total == 0 && return nothing
    nt = min(Base.Threads.nthreads(), total)
    if nt <= 1
        run_tournament_frontier_slice64!(plan, nodes, 1, total, f)
        return nothing
    end
    tasks = Vector{Task}(undef, nt)
    for tid in 1:nt
        lo = div((tid - 1) * total, nt) + 1
        hi = div(tid * total, nt)
        tasks[tid] = Base.Threads.@spawn run_tournament_frontier_slice64!(
            plan, nodes, lo, hi, f
        )
    end
    for tid in 1:nt
        wait(tasks[tid])
    end
    return nothing
end

function generate_tournament_threaded(
    p::SimpleDiGraphs, has_shard::Bool, shard_res::Int, shard_mod::Int
)::Vector{ColoredDiGraph}
    feasible, plan = build_tournament_plan(p)
    feasible || return ColoredDiGraph[]
    if plan.n <= 1 || plan.n > 64 || Base.Threads.nthreads() <= 1
        out = ColoredDiGraph[]
        foreach_tournament_serial(PushDiGraph(out), p, has_shard, shard_res, shard_mod)
        return sort!(out)
    end
    nodes = collect_tournament_frontier64(plan, has_shard, shard_res, shard_mod)
    total = length(nodes)
    total == 0 && return ColoredDiGraph[]
    nt = min(Base.Threads.nthreads(), total)
    buckets = [ColoredDiGraph[] for _ in 1:nt]
    if nt <= 1
        run_tournament_frontier_slice64!(plan, nodes, 1, total, PushDiGraph(buckets[1]))
        return sort!(buckets[1])
    end
    tasks = Vector{Task}(undef, nt)
    for tid in 1:nt
        lo = div((tid - 1) * total, nt) + 1
        hi = div(tid * total, nt)
        bucket = buckets[tid]
        tasks[tid] = Base.Threads.@spawn run_tournament_frontier_slice64!(
            plan, nodes, lo, hi, PushDiGraph(bucket)
        )
    end
    for tid in 1:nt
        wait(tasks[tid])
    end
    total_graphs = sum(length, buckets; init=0)
    out = Vector{ColoredDiGraph}(undef, total_graphs)
    pos = 1
    for tid in 1:nt
        b = buckets[tid]
        nb = length(b)
        if nb > 0
            copyto!(out, pos, b, 1, nb)
            pos += nb
        end
    end
    return sort!(out)
end

# --- Top-level SimpleDiGraphs dispatch ---

function foreach_digraph_serial(
    f::F, p::SimpleDiGraphs, has_shard::Bool, shard_res::Int, shard_mod::Int
)::Nothing where {F}
    if p.orientation == Tournament
        foreach_tournament_serial(f, p, has_shard, shard_res, shard_mod)
        return nothing
    end
    feasible, dplan = build_digraph_decoration_plan(p)
    feasible || return nothing
    if dplan.n <= 1
        emit_small_digraph!(p, has_shard, shard_res, f)
        return nothing
    end
    sfeasible, splan = build_simple_plan(dplan.simple_problem)
    sfeasible || return nothing
    run_simple_serial_core!(
        splan,
        has_shard,
        shard_res,
        shard_mod,
        DiGraphLeafCallback64(dplan, f),
        GeneralDiGraphLeafCallback(dplan, f),
        NoopSmallEmit(),
        true,
    )
    return nothing
end

function generate_digraph_serial(
    p::SimpleDiGraphs, has_shard::Bool, shard_res::Int, shard_mod::Int
)::Vector{ColoredDiGraph}
    out = ColoredDiGraph[]
    foreach_digraph_serial(PushDiGraph(out), p, has_shard, shard_res, shard_mod)
    return sort!(out)
end

function foreach_digraph_threaded(
    f::F, p::SimpleDiGraphs, has_shard::Bool, shard_res::Int, shard_mod::Int
)::Nothing where {F}
    if p.orientation == Tournament
        foreach_tournament_threaded(f, p, has_shard, shard_res, shard_mod)
        return nothing
    end
    feasible, dplan = build_digraph_decoration_plan(p)
    feasible || return nothing
    if dplan.n <= 1 || dplan.n > 64 || Base.Threads.nthreads() <= 1
        foreach_digraph_serial(f, p, has_shard, shard_res, shard_mod)
        return nothing
    end
    sfeasible, splan = build_simple_plan(dplan.simple_problem)
    sfeasible || return nothing
    nodes = collect_frontier64(splan, has_shard, shard_res, shard_mod, true)
    run_frontier_threaded!(splan, nodes, DiGraphLeafCallback64(dplan, f), true)
    return nothing
end

function generate_digraph_threaded(
    p::SimpleDiGraphs, has_shard::Bool, shard_res::Int, shard_mod::Int
)::Vector{ColoredDiGraph}
    if p.orientation == Tournament
        return generate_tournament_threaded(p, has_shard, shard_res, shard_mod)
    end
    feasible, dplan = build_digraph_decoration_plan(p)
    feasible || return ColoredDiGraph[]
    if dplan.n <= 1 || dplan.n > 64 || Base.Threads.nthreads() <= 1
        return generate_digraph_serial(p, has_shard, shard_res, shard_mod)
    end
    sfeasible, splan = build_simple_plan(dplan.simple_problem)
    sfeasible || return ColoredDiGraph[]
    nodes = collect_frontier64(splan, has_shard, shard_res, shard_mod, true)
    return collect_digraph_frontier_threaded!(splan, nodes, dplan)
end

# --- Public API entry points (kept in this file to avoid merge conflicts with api.jl) ---

Base.@constprop :aggressive function foreach_graph(
    f::F,
    problem::EdgeColoredGraphs;
    threads::Bool=false,
    shard::Tuple{Integer,Integer}=(0, 1),
)::Nothing where {F}
    has_shard, shard_res, shard_mod = validate_shard(shard)
    if threads
        foreach_edge_colored_threaded(f, problem, has_shard, shard_res, shard_mod)
    else
        foreach_edge_colored_serial(f, problem, has_shard, shard_res, shard_mod)
    end
    return nothing
end

Base.@constprop :aggressive function generate_graphs(
    problem::EdgeColoredGraphs; threads::Bool=false, shard::Tuple{Integer,Integer}=(0, 1)
)::Vector{ColoredGraph}
    has_shard, shard_res, shard_mod = validate_shard(shard)
    if threads
        return generate_edge_colored_threaded(problem, has_shard, shard_res, shard_mod)
    else
        return generate_edge_colored_serial(problem, has_shard, shard_res, shard_mod)
    end
end

Base.@constprop :aggressive function foreach_graph(
    f::F, problem::SimpleDiGraphs; threads::Bool=false, shard::Tuple{Integer,Integer}=(0, 1)
)::Nothing where {F}
    has_shard, shard_res, shard_mod = validate_shard(shard)
    if threads
        foreach_digraph_threaded(f, problem, has_shard, shard_res, shard_mod)
    else
        foreach_digraph_serial(f, problem, has_shard, shard_res, shard_mod)
    end
    return nothing
end

Base.@constprop :aggressive function generate_graphs(
    problem::SimpleDiGraphs; threads::Bool=false, shard::Tuple{Integer,Integer}=(0, 1)
)::Vector{ColoredDiGraph}
    has_shard, shard_res, shard_mod = validate_shard(shard)
    if threads
        return generate_digraph_threaded(problem, has_shard, shard_res, shard_mod)
    else
        return generate_digraph_serial(problem, has_shard, shard_res, shard_mod)
    end
end

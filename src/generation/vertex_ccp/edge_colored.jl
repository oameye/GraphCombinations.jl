# --- Edge-colored simple undirected graphs (two-stage decoration modulo Aut(G_simple)) ---

"""
    EdgeColoredGraphs(n, num_edge_colors; colors, allowed, edges, min_degree, max_degree, connectivity, edge_color_symmetry)

Generation problem of all simple undirected edge-colored graphs on `n` vertices whose edges take
colors in `1:num_edge_colors` (multiplicity 1, no self-loops).

`colors` assigns a vertex color in `1:C_v` to each vertex (every color used; default all 1).
`allowed` is [`AllPairs`](@ref)`()` or a symmetric boolean matrix specifying which vertex-color
pairs may be joined. `edges` is an integer or unit range bounding [`num_edges`](@ref),
`min_degree` and `max_degree` bound every vertex degree, and `connectivity` is `Connected`
(default) or `AnyConnectivity`.

When `edge_color_symmetry = false` (default), edge colors are distinguishable (fixed palette
`1:num_edge_colors`), and each emitted [`ColoredGraph`](@ref) is canonical under
[`canonical_form`](@ref). When `edge_color_symmetry = true`, edge-color permutations in
``S_{\\text{num\\_edge\\_colors}}`` are quotiented out simultaneously with vertex automorphisms,
emitting one representative per orbit with first-appearance edge-color numbering `1..used`.

Enumerate graphs with [`foreach_graph`](@ref) or collect them with [`generate_graphs`](@ref).
Invalid input raises `ArgumentError`.

# Examples
```jldoctest
julia> length(generate_graphs(EdgeColoredGraphs(4, 2; edges=6, connectivity=AnyConnectivity)))
11

julia> length(generate_graphs(EdgeColoredGraphs(4, 2; edges=6, connectivity=AnyConnectivity, edge_color_symmetry=true)))
6
```

See also [`SimpleGraphs`](@ref), [`Multigraphs`](@ref), [`generate_graphs`](@ref),
[`foreach_graph`](@ref).
"""
struct EdgeColoredGraphs{A<:Union{AllPairs,BitMatrix}}
    n::Int
    num_edge_colors::Int
    colors::Vector{Int}
    allowed::A
    min_edges::Int
    max_edges::Int
    min_degree::Int
    max_degree::Int
    connectivity::Connectivity
    edge_color_symmetry::Bool
end

function EdgeColoredGraphs(
    n::Integer,
    num_edge_colors::Integer;
    colors::AbstractVector{<:Integer}=ones(Int, max(0, Int(n))),
    allowed::Union{AllPairs,AbstractMatrix{Bool}}=AllPairs(),
    edges::Union{Integer,AbstractUnitRange{<:Integer}}=0:div(
        max(0, Int(n)) * max(0, Int(n) - 1), 2
    ),
    min_degree::Integer=0,
    max_degree::Integer=max(0, Int(n) - 1),
    connectivity::Connectivity=Connected,
    edge_color_symmetry::Bool=false,
)
    n_int = Int(n)
    n_int >= 0 || throw(ArgumentError("The vertex count must be non-negative."))
    c_int = Int(num_edge_colors)
    c_int >= 1 || throw(ArgumentError("num_edge_colors must be at least 1."))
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
            edge_color_symmetry,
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
        edge_color_symmetry,
    )
end

vertex_colors(p::EdgeColoredGraphs)::Vector{Int} = copy(p.colors)
function allowed_pairs(p::EdgeColoredGraphs{AllPairs})::BitMatrix
    num_v_colors = isempty(p.colors) ? 0 : maximum(p.colors)
    return trues(num_v_colors, num_v_colors)
end
allowed_pairs(p::EdgeColoredGraphs{BitMatrix})::BitMatrix = copy(p.allowed)

struct EdgeColoredPlan
    n::Int
    num_colors::Int
    colors::Vector{Int}
    min_edges::Int
    max_edges::Int
    min_degree::Int
    max_degree::Int
    edge_color_symmetry::Bool
    simple_problem::SimpleGraphs{BitMatrix}
end

function build_edge_colored_plan(p::EdgeColoredGraphs)::Tuple{Bool,EdgeColoredPlan}
    n = p.n
    sorted_colors = sort(p.colors)
    num_v_colors = isempty(sorted_colors) ? 0 : sorted_colors[end]
    allowed = p.allowed isa AllPairs ? trues(num_v_colors, num_v_colors) : copy(p.allowed)
    eff_max_edges = min(p.max_edges, div(n * max(0, n - 1), 2))
    eff_max_degree = min(p.max_degree, max(0, n - 1))
    feasible =
        p.min_edges <= eff_max_edges &&
        p.min_degree <= eff_max_degree &&
        p.min_degree <= p.max_degree
    edge_range = feasible ? (p.min_edges:eff_max_edges) : (0:0)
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
        p.num_edge_colors,
        sorted_colors,
        p.min_edges,
        eff_max_edges,
        p.min_degree,
        eff_max_degree,
        p.edge_color_symmetry,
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

function backtrack_edge_colors!(
    canon_ws::CanonicalizationWorkspace,
    lex_ws::W,
    grp::G,
    ecplan::EdgeColoredPlan,
    idx::Int,
    m::Int,
    max_used::Int,
    edge_u::Vector{Int},
    edge_v::Vector{Int},
    vals::Vector{Int},
    emit_graph::F,
    ::Val{CS},
)::Nothing where {W,G,F,CS}
    if idx > m
        g = colored_edge_graph_from_slots(ecplan.n, ecplan.colors, edge_u, edge_v, vals)
        if !CS || ecplan.num_colors == 1
            emit_graph(canonical_form(g, canonicalize!(canon_ws, g)))
        else
            emit_graph(g)
        end
        return nothing
    end
    lo = CS ? 1 : decoration_slot_lower_bound(grp, vals, idx, 1)
    hi = CS ? min(ecplan.num_colors, max_used + 1) : ecplan.num_colors
    @inbounds for c in lo:hi
        vals[idx] = c
        if is_lex_min_prefix!(lex_ws, grp, vals, idx, CS)
            next_max = (CS && c > max_used) ? c : max_used
            backtrack_edge_colors!(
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
                Val(CS),
            )
        end
    end
    return nothing
end

function decorate_skeleton!(
    canon_ws::CanonicalizationWorkspace,
    ecplan::EdgeColoredPlan,
    edge_u::Vector{Int},
    edge_v::Vector{Int},
    ::Vector{Int},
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
    max_c = ecplan.edge_color_symmetry ? min(m, ecplan.num_colors) : 0
    vals = zeros(Int, m)
    with_decoration_group(m, slot_gens, max_c) do lex_ws, grp
        if ecplan.edge_color_symmetry
            backtrack_edge_colors!(
                canon_ws,
                lex_ws,
                grp,
                ecplan,
                1,
                m,
                0,
                edge_u,
                edge_v,
                vals,
                emit_graph,
                Val(true),
            )
        else
            backtrack_edge_colors!(
                canon_ws,
                lex_ws,
                grp,
                ecplan,
                1,
                m,
                0,
                edge_u,
                edge_v,
                vals,
                emit_graph,
                Val(false),
            )
        end
    end
    return nothing
end

function emit_small_decorated!(
    ecplan::EdgeColoredPlan, has_shard::Bool, shard_res::Int, emit::F
)::Nothing where {F}
    return emit_small_empty_graph!(ColoredGraph, ecplan.colors, has_shard, shard_res, emit)
end

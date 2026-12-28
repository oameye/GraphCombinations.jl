# --- Exact Leaf Weight Computation and Emission ---

function materialize_port_edges(
    ws::AugmentationWorkspace{true}, spec::EdgeProblemSpec{true}
)::Vector{ColoredPortEdge}
    pedges = Vector{ColoredPortEdge}(undef, spec.total_edges)
    pos = 0
    ns = spec.ns
    e_src = ws.e_src
    e_dst = ws.e_dst
    e_col = ws.e_col
    e_mult = ws.e_mult
    @inbounds for i in 1:ws.num_dist
        u = e_src[i]
        v = e_dst[i]
        gamma = e_col[i]
        sc = mod1(gamma, ns)
        tc = div(gamma - 1, ns) + 1
        edge = ColoredPortEdge(u, v, sc, tc)
        for _ in 1:e_mult[i]
            pos += 1
            pedges[pos] = edge
        end
    end
    return pedges
end

@inline function build_leaf_result(
    ::UndirectedEmitter,
    ::AugmentationWorkspace{false},
    ::EdgeProblemSpec{false},
    canon_g::ColoredGraph,
    mult::BigInt,
)
    return GeneratedGraph{ColoredGraph,BigInt}(canon_g, mult, ColoredPortEdge[])
end

@inline function build_leaf_result(
    ::Union{PortMultiplicityEmitter,PrunedPortEmitter},
    ws::AugmentationWorkspace{true},
    spec::EdgeProblemSpec{true},
    canon_g::ColoredDiGraph,
    mult::BigInt,
)
    return GeneratedGraph{ColoredDiGraph,BigInt}(
        canon_g, mult, materialize_port_edges(ws, spec)
    )
end

@inline function build_leaf_result(
    emitter::MatchingSignsEmitter,
    ws::AugmentationWorkspace{true},
    spec::EdgeProblemSpec{true},
    canon_g::ColoredDiGraph,
    mult::BigInt,
)
    sgn = matching_sign_at_leaf(ws, spec, emitter)
    return GeneratedGraph{ColoredDiGraph,BigInt}(
        canon_g, sgn < 0 ? -mult : mult, materialize_port_edges(ws, spec)
    )
end

function emit_leaf!(
    sink::F, ws::AugmentationWorkspace{D}, spec::EdgeProblemSpec{D}, emitter::E
)::Nothing where {F,D,E}
    g_leaf = build_full_graph!(ws, spec; sorted=true)
    if spec.has_constraints
        satisfies_constraints(
            ws.pruning_scratch,
            g_leaf,
            spec.constraints;
            boundary_vertices=spec.boundary_vertices,
        ) || return nothing
    end
    c_leaf = canonicalize!(ws.canon_ws, g_leaf)
    canon_g = canonical_form(g_leaf, c_leaf)
    sym_f = symmetry_factor_from_canonicalization(g_leaf, c_leaf)
    mult, remainder = divrem(spec.combinatoric, sym_f)
    iszero(remainder) ||
        error("Internal error: symmetry factor does not divide combinatoric factor.")
    sink(build_leaf_result(emitter, ws, spec, canon_g, mult))
    return nothing
end

# --- Recursive McKay Edge-Augmentation DFS ---

@inline function check_pruned_keep(
    ws::AugmentationWorkspace{D},
    spec::EdgeProblemSpec{D},
    emitter,
    u::Int,
    v::Int,
    gamma::Int,
)::Bool where {D}
    return true
end

@inline function check_pruned_keep(
    ws::AugmentationWorkspace{true},
    spec::EdgeProblemSpec{true},
    emitter::PrunedPortEmitter,
    u::Int,
    v::Int,
    gamma::Int,
)::Bool
    sc = mod1(gamma, spec.ns)
    tc = div(gamma - 1, spec.ns) + 1
    edge = ColoredPortEdge(u, v, sc, tc)
    push!(ws.port_edges_buf, edge)
    state = ColoredPortState(PortMatchingState(ws.port_edges_buf, ws.rem_src, ws.rem_tgt))
    return keep(emitter.rule, state, edge)
end

@inline function undo_pruned_keep!(ws::AugmentationWorkspace, emitter)::Nothing
    return nothing
end

@inline function undo_pruned_keep!(
    ws::AugmentationWorkspace{true}, ::PrunedPortEmitter
)::Nothing
    pop!(ws.port_edges_buf)
    return nothing
end

@inline function active_connectivity_feasible(
    ws::AugmentationWorkspace, spec::EdgeProblemSpec
)::Bool
    spec.connectivity == Connected || return true
    rem_e = spec.total_edges - ws.num_edges
    na = length(ws.active_list)
    return !(rem_e < spec.n - na || (na < spec.n && ws.active_rem_deg == 0))
end

struct FrontierNode
    edges::Vector{NTuple{3,Int}}
end

struct LeafSink{F}
    f::F
end

struct FrontierSink
    frontier::Vector{FrontierNode}
    path::Vector{NTuple{3,Int}}
    split_depth::Int
end

@inline is_target_depth(
    ::LeafSink, ws::AugmentationWorkspace, spec::EdgeProblemSpec
)::Bool = ws.num_edges == spec.total_edges
@inline is_target_depth(
    sink::FrontierSink, ws::AugmentationWorkspace, ::EdgeProblemSpec
)::Bool = ws.num_edges == sink.split_depth

@inline function handle_target!(
    sink::LeafSink,
    ws::AugmentationWorkspace{D},
    spec::EdgeProblemSpec{D},
    emitter::E,
    ::Int,
    ::Int,
    ::Int,
)::Nothing where {D,E}
    emit_leaf!(sink.f, ws, spec, emitter)
    return nothing
end

@inline function handle_target!(
    sink::FrontierSink,
    ws::AugmentationWorkspace{D},
    spec::EdgeProblemSpec{D},
    ::E,
    u::Int,
    v::Int,
    gamma::Int,
)::Nothing where {D,E}
    (ws.num_edges == spec.total_edges || !in_flight_prune!(ws, spec)) || return nothing
    push!(sink.path, (u, v, gamma))
    push!(sink.frontier, FrontierNode(copy(sink.path)))
    pop!(sink.path)
    return nothing
end

@inline push_sink_path!(::LeafSink, ::Int, ::Int, ::Int)::Nothing = nothing
@inline pop_sink_path!(::LeafSink)::Nothing = nothing
@inline function push_sink_path!(sink::FrontierSink, u::Int, v::Int, gamma::Int)::Nothing
    push!(sink.path, (u, v, gamma))
    return nothing
end
@inline function pop_sink_path!(sink::FrontierSink)::Nothing
    pop!(sink.path)
    return nothing
end

function step_augmentation_candidate!(
    sink::S,
    ws::AugmentationWorkspace{D},
    spec::EdgeProblemSpec{D},
    emitter::E,
    u::Int,
    v::Int,
    gamma::Int,
    idx::Int,
)::Nothing where {S,D,E}
    check_pruned_keep(ws, spec, emitter, u, v, gamma) || return nothing
    active_connectivity_feasible(ws, spec) || return nothing
    t01 = fast_tier01_test!(ws, spec, idx)
    t01 == 0 && return nothing
    if is_target_depth(sink, ws, spec)
        if t01 == -1
            accepted, _ = tier2_canonical_test!(ws, spec, idx)
            accepted || return nothing
        end
        handle_target!(sink, ws, spec, emitter, u, v, gamma)
        return nothing
    end
    in_flight_prune!(ws, spec) && return nothing
    G_child = if t01 == -1
        accepted, G_y = tier2_canonical_test!(ws, spec, idx)
        accepted || return nothing
        G_y
    else
        automorphism_group!(ws.canon_ws, build_active_graph!(ws, spec))
    end
    push_sink_path!(sink, u, v, gamma)
    augmentation_expand!(sink, ws, spec, emitter, G_child)
    pop_sink_path!(sink)
    return nothing
end

function augmentation_expand!(
    sink::S,
    ws::AugmentationWorkspace{D},
    spec::EdgeProblemSpec{D},
    emitter::E,
    G_parent::AutomorphismGroup,
)::Nothing where {S,D,E}
    cand_start = length(ws.cand_u) + 1
    generate_candidates!(ws, spec, G_parent)
    cand_end = length(ws.cand_u)

    @inbounds for ci in cand_start:cand_end
        u = ws.cand_u[ci]
        v = ws.cand_v[ci]
        gamma = ws.cand_c[ci]
        idx, is_new, pushed_u, pushed_v = push_augmentation_edge!(ws, spec, u, v, gamma)
        step_augmentation_candidate!(sink, ws, spec, emitter, u, v, gamma, idx)
        undo_pruned_keep!(ws, emitter)
        pop_augmentation_edge!(ws, spec, u, v, gamma, idx, is_new, pushed_u, pushed_v)
    end

    resize!(ws.cand_u, cand_start - 1)
    resize!(ws.cand_v, cand_start - 1)
    resize!(ws.cand_c, cand_start - 1)
    return nothing
end

# --- Deterministic Depth-k Frontier Snapshots for Sharding & Threading ---

function replay_and_expand!(
    sink::F,
    node::FrontierNode,
    ws::AugmentationWorkspace{D},
    spec::EdgeProblemSpec{D},
    emitter::E,
)::Nothing where {F,D,E}
    reset_workspace!(ws, spec)
    edges = node.edges
    @inbounds for k in eachindex(edges)
        u, v, gamma = edges[k]
        push_augmentation_edge!(ws, spec, u, v, gamma)
        if has_edge_keep(emitter)
            sc = mod1(gamma, spec.ns)
            tc = div(gamma - 1, spec.ns) + 1
            push!(ws.port_edges_buf, ColoredPortEdge(u, v, sc, tc))
        end
    end
    if ws.num_edges == spec.total_edges
        emit_leaf!(sink, ws, spec, emitter)
    else
        y_active = build_active_graph!(ws, spec)
        G_node = automorphism_group!(ws.canon_ws, y_active)
        augmentation_expand!(LeafSink(sink), ws, spec, emitter, G_node)
    end
    return nothing
end

function augmentation_edge_choose_split_depth(total_edges::Int)::Int
    total_edges <= 2 && return total_edges
    return min(max(2, div(total_edges, 3)), min(total_edges - 1, 4))
end

function collect_frontier(
    spec::EdgeProblemSpec{D}, emitter::E
)::Vector{FrontierNode} where {D,E}
    ws = AugmentationWorkspace(spec)
    frontier = FrontierNode[]
    path = NTuple{3,Int}[]
    split_depth = augmentation_edge_choose_split_depth(spec.total_edges)
    y_active = build_active_graph!(ws, spec)
    G_root = automorphism_group!(ws.canon_ws, y_active)
    augmentation_expand!(
        FrontierSink(frontier, path, split_depth), ws, spec, emitter, G_root
    )
    return frontier
end

# --- Serial vs Threaded Dispatch (--trim=safe clean) ---

function run_augmentation_worker(
    ::Type{R},
    frontier::Vector{FrontierNode},
    indices::Vector{Int},
    worker_id::Int,
    num_workers::Int,
    spec::EdgeProblemSpec{D},
    emitter::E,
)::Vector{R} where {R,D,E}
    ws = AugmentationWorkspace(spec)
    local_out = R[]
    sink = Base.Fix1(push!, local_out)
    for pos in worker_id:num_workers:length(indices)
        replay_and_expand!(sink, frontier[indices[pos]], ws, spec, emitter)
    end
    return local_out
end

function run_augmentation_serial!(
    sink::F, spec::EdgeProblemSpec{D}, emitter::E, shard_res::Int, shard_mod::Int
)::Nothing where {F,D,E}
    if shard_mod == 0
        ws = AugmentationWorkspace(spec)
        y_active = build_active_graph!(ws, spec)
        G_root = automorphism_group!(ws.canon_ws, y_active)
        augmentation_expand!(LeafSink(sink), ws, spec, emitter, G_root)
    else
        frontier = collect_frontier(spec, emitter)
        ws = AugmentationWorkspace(spec)
        for idx in eachindex(frontier)
            mod(idx - 1, shard_mod) == shard_res || continue
            replay_and_expand!(sink, frontier[idx], ws, spec, emitter)
        end
    end
    return nothing
end

function run_augmentation_threaded!(
    sink::F, ::Type{R}, spec::EdgeProblemSpec{D}, emitter::E, shard_res::Int, shard_mod::Int
)::Nothing where {F,R,D,E}
    frontier = collect_frontier(spec, emitter)
    indices = if shard_mod == 0
        collect(1:length(frontier))
    else
        Int[idx for idx in eachindex(frontier) if mod(idx - 1, shard_mod) == shard_res]
    end
    isempty(indices) && return nothing

    num_workers = min(Threads.nthreads(), length(indices))
    if num_workers <= 1
        ws = AugmentationWorkspace(spec)
        for idx in indices
            replay_and_expand!(sink, frontier[idx], ws, spec, emitter)
        end
        return nothing
    end

    tasks = Vector{Task}(undef, num_workers)
    for wid in 1:num_workers
        tasks[wid] = Threads.@spawn run_augmentation_worker(
            R, frontier, indices, wid, num_workers, spec, emitter
        )
    end
    merged = R[]
    for wid in 1:num_workers
        chunk = fetch(tasks[wid])::Vector{R}
        append!(merged, chunk)
    end
    sort!(merged; by=r -> r.graph)
    for r in merged
        sink(r)
    end
    return nothing
end

function check_problem_feasible(spec::EdgeProblemSpec)::Bool
    spec.total_edges < 0 && return false
    if spec.constraints.max_degree < typemax(Int)
        @inbounds for d in spec.target_deg
            d > spec.constraints.max_degree && return false
        end
    end
    if spec.connectivity == Connected && spec.n >= 2
        spec.total_edges < spec.n - 1 && return false
        @inbounds for d in spec.target_deg
            d == 0 && return false
        end
    end
    return true
end

function emit_edgeless_augmentation!(
    sink::F, spec::EdgeProblemSpec{D}, emitter::E, shard_res::Int, shard_mod::Int
)::Nothing where {F,D,E}
    shard_mod > 0 && shard_res != 0 && return nothing
    spec.connectivity == Connected && spec.n > 1 && return nothing
    ws = AugmentationWorkspace(spec)
    emit_leaf!(sink, ws, spec, emitter)
    return nothing
end

Base.@constprop :aggressive function run_augmentation!(
    sink::F,
    spec::EdgeProblemSpec{D},
    emitter::E,
    threads::Bool,
    shard_res::Int,
    shard_mod::Int,
)::Nothing where {F,D,E}
    check_problem_feasible(spec) || return nothing
    if spec.total_edges == 0
        emit_edgeless_augmentation!(sink, spec, emitter, shard_res, shard_mod)
        return nothing
    end
    R = result_type(emitter)
    if threads && Threads.nthreads() > 1 && spec.total_edges >= 2
        run_augmentation_threaded!(sink, R, spec, emitter, shard_res, shard_mod)
    else
        run_augmentation_serial!(sink, spec, emitter, shard_res, shard_mod)
    end
    return nothing
end

# --- Public API: foreach_graph and generate_graphs ---

Base.@constprop :aggressive function foreach_graph(
    f::F,
    p::DegreeSequence,
    connectivity::Connectivity=Connected;
    constraints::GraphConstraints=GraphConstraints(; connectivity),
    max_multiplicity::Integer=constraints.max_multiplicity,
    allow_loops::Bool=constraints.allow_loops,
    bridge_free::Bool=constraints.bridge_free,
    min_edge_connectivity::Integer=constraints.min_edge_connectivity,
    min_girth::Integer=constraints.min_girth,
    max_degree::Integer=constraints.max_degree,
    boundary_vertices=AutoBoundary(),
    threads::Bool=false,
    shard::Tuple{Integer,Integer}=(0, 1),
)::Nothing where {F}
    shard_res, shard_mod = parse_shard(shard)
    resolved_c, has_c = resolve_constraints(
        connectivity,
        constraints,
        max_multiplicity,
        allow_loops,
        bridge_free,
        min_edge_connectivity,
        min_girth,
        max_degree,
    )
    spec = build_undirected_spec(p, resolved_c, has_c, boundary_vertices)
    run_augmentation!(f, spec, UndirectedEmitter(), threads, shard_res, shard_mod)
    return nothing
end

Base.@constprop :aggressive function foreach_graph(
    f::F,
    p::DegreeHistogram,
    connectivity::Connectivity=Connected;
    constraints::GraphConstraints=GraphConstraints(; connectivity),
    max_multiplicity::Integer=constraints.max_multiplicity,
    allow_loops::Bool=constraints.allow_loops,
    bridge_free::Bool=constraints.bridge_free,
    min_edge_connectivity::Integer=constraints.min_edge_connectivity,
    min_girth::Integer=constraints.min_girth,
    max_degree::Integer=constraints.max_degree,
    boundary_vertices=AutoBoundary(),
    threads::Bool=false,
    shard::Tuple{Integer,Integer}=(0, 1),
)::Nothing where {F}
    return foreach_graph(
        f,
        to_degree_sequence(p),
        connectivity;
        constraints,
        max_multiplicity,
        allow_loops,
        bridge_free,
        min_edge_connectivity,
        min_girth,
        max_degree,
        boundary_vertices,
        threads,
        shard,
    )
end

Base.@constprop :aggressive function run_port_transport!(
    f::F,
    ::PortMatching,
    spec::EdgeProblemSpec{true},
    ::GraphConstraints,
    ::Bool,
    ::Multiplicities,
    threads::Bool,
    shard_res::Int,
    shard_mod::Int,
)::Nothing where {F}
    run_augmentation!(f, spec, PortMultiplicityEmitter(), threads, shard_res, shard_mod)
    return nothing
end

Base.@constprop :aggressive function run_port_transport!(
    f::F,
    ::PortMatching,
    spec::EdgeProblemSpec{true},
    ::GraphConstraints,
    ::Bool,
    transport::PrunedMultiplicities,
    threads::Bool,
    shard_res::Int,
    shard_mod::Int,
)::Nothing where {F}
    run_augmentation!(
        f, spec, PrunedPortEmitter(transport.rule), threads, shard_res, shard_mod
    )
    return nothing
end

Base.@constprop :aggressive function run_port_transport!(
    f::F,
    p::PortMatching,
    spec::EdgeProblemSpec{true},
    ::GraphConstraints,
    ::Bool,
    transport::MatchingSigns,
    threads::Bool,
    shard_res::Int,
    shard_mod::Int,
)::Nothing where {F}
    nonzero, emitter = prepare_matching_signs(p, transport, spec)
    nonzero || return nothing
    run_augmentation!(f, spec, emitter, threads, shard_res, shard_mod)
    return nothing
end

# Arbitrary custom AbstractTransport{W}: retain frontier-DAG backend, filtering
# by connectivity and structural constraints before canonicalizing.
function run_port_transport!(
    f::F,
    p::PortMatching,
    spec::EdgeProblemSpec{true},
    resolved_c::GraphConstraints,
    has_c::Bool,
    transport::AbstractTransport{W},
    ::Bool,
    shard_res::Int,
    shard_mod::Int,
)::Nothing where {F,W}
    raw, _ = weighted_port_matchings_pruned_with_stats(p.problem, transport)
    results = GeneratedGraph{ColoredDiGraph,W}[]
    ws = CanonicalizationWorkspace()
    scratch = PruningScratch()
    need_conn = resolved_c.connectivity == Connected
    for (edges, weight) in raw
        iszero(weight) && continue
        g = port_graph(p, edges)
        need_conn && !weakly_connected(g) && continue
        if has_c
            satisfies_constraints(
                scratch, g, resolved_c; boundary_vertices=spec.boundary_vertices
            ) || continue
        end
        push!(
            results, GeneratedGraph(canonical_form(g, canonicalize!(ws, g)), weight, edges)
        )
    end
    sort!(results; by=r -> r.graph)
    for idx in eachindex(results)
        if shard_mod == 0 || mod(idx - 1, shard_mod) == shard_res
            f(results[idx])
        end
    end
    return nothing
end

Base.@constprop :aggressive function foreach_graph(
    f::F,
    p::PortMatching,
    connectivity::Connectivity=Connected,
    transport::AbstractTransport=Multiplicities();
    constraints::GraphConstraints=GraphConstraints(; connectivity),
    max_multiplicity::Integer=constraints.max_multiplicity,
    allow_loops::Bool=constraints.allow_loops,
    bridge_free::Bool=constraints.bridge_free,
    min_edge_connectivity::Integer=constraints.min_edge_connectivity,
    min_girth::Integer=constraints.min_girth,
    max_degree::Integer=constraints.max_degree,
    boundary_vertices=AutoBoundary(),
    threads::Bool=false,
    shard::Tuple{Integer,Integer}=(0, 1),
)::Nothing where {F}
    shard_res, shard_mod = parse_shard(shard)
    resolved_c, has_c = resolve_constraints(
        connectivity,
        constraints,
        max_multiplicity,
        allow_loops,
        bridge_free,
        min_edge_connectivity,
        min_girth,
        max_degree,
    )
    spec = build_directed_spec(p, resolved_c, has_c, boundary_vertices)
    run_port_transport!(
        f, p, spec, resolved_c, has_c, transport, threads, shard_res, shard_mod
    )
    return nothing
end

"""
    generate_graphs(
        problem,
        connectivity=Connected[,
        transport=Multiplicities()];
        constraints=GraphConstraints(; connectivity),
        max_multiplicity=constraints.max_multiplicity,
        allow_loops=constraints.allow_loops,
        bridge_free=constraints.bridge_free,
        min_edge_connectivity=constraints.min_edge_connectivity,
        min_girth=constraints.min_girth,
        max_degree=constraints.max_degree,
        boundary_vertices=AutoBoundary(),
        threads=false,
        shard=(0, 1),
    )

Return one representative of every isomorphism class of graphs of `problem`, as a `Vector` of
[`GeneratedGraph`](@ref)s sorted by `graph`.

`problem` is a [`DegreeHistogram`](@ref), a [`DegreeSequence`](@ref) or a [`PortMatching`](@ref),
and `connectivity` a [`Connectivity`](@ref). Isomorphisms preserve vertex colors. Representatives,
their order and their weights are deterministic and exact. A `PortMatching` takes an
[`AbstractTransport`](@ref) for custom weights and pruning, by default
[`Multiplicities`](@ref)`()`.

Optional structural constraints may be supplied via `constraints::GraphConstraints` or
the keyword shortcuts `max_multiplicity`, `allow_loops`, `bridge_free`, `min_edge_connectivity`,
`min_girth`, and `max_degree`. Pass `threads=true` for deterministic multithreaded traversal, or
`shard=(res, mod)` for deterministic disjoint sharding.

# Examples
```jldoctest
julia> length(generate_graphs(DegreeHistogram([2, 0, 0, 2]), Connected))
3
```
"""
Base.@constprop :aggressive function generate_graphs(
    p::DegreeSequence,
    connectivity::Connectivity=Connected;
    constraints::GraphConstraints=GraphConstraints(; connectivity),
    max_multiplicity::Integer=constraints.max_multiplicity,
    allow_loops::Bool=constraints.allow_loops,
    bridge_free::Bool=constraints.bridge_free,
    min_edge_connectivity::Integer=constraints.min_edge_connectivity,
    min_girth::Integer=constraints.min_girth,
    max_degree::Integer=constraints.max_degree,
    boundary_vertices=AutoBoundary(),
    threads::Bool=false,
    shard::Tuple{Integer,Integer}=(0, 1),
)::Vector{GeneratedGraph{ColoredGraph,BigInt}}
    results = GeneratedGraph{ColoredGraph,BigInt}[]
    foreach_graph(
        Base.Fix1(push!, results),
        p,
        connectivity;
        constraints,
        max_multiplicity,
        allow_loops,
        bridge_free,
        min_edge_connectivity,
        min_girth,
        max_degree,
        boundary_vertices,
        threads,
        shard,
    )
    return sort!(results; by=r -> r.graph)
end

Base.@constprop :aggressive function generate_graphs(
    p::DegreeHistogram,
    connectivity::Connectivity=Connected;
    constraints::GraphConstraints=GraphConstraints(; connectivity),
    max_multiplicity::Integer=constraints.max_multiplicity,
    allow_loops::Bool=constraints.allow_loops,
    bridge_free::Bool=constraints.bridge_free,
    min_edge_connectivity::Integer=constraints.min_edge_connectivity,
    min_girth::Integer=constraints.min_girth,
    max_degree::Integer=constraints.max_degree,
    boundary_vertices=AutoBoundary(),
    threads::Bool=false,
    shard::Tuple{Integer,Integer}=(0, 1),
)::Vector{GeneratedGraph{ColoredGraph,BigInt}}
    return generate_graphs(
        to_degree_sequence(p),
        connectivity;
        constraints,
        max_multiplicity,
        allow_loops,
        bridge_free,
        min_edge_connectivity,
        min_girth,
        max_degree,
        boundary_vertices,
        threads,
        shard,
    )
end

Base.@constprop :aggressive function generate_graphs(
    p::PortMatching,
    connectivity::Connectivity=Connected,
    transport::AbstractTransport{W}=Multiplicities();
    constraints::GraphConstraints=GraphConstraints(; connectivity),
    max_multiplicity::Integer=constraints.max_multiplicity,
    allow_loops::Bool=constraints.allow_loops,
    bridge_free::Bool=constraints.bridge_free,
    min_edge_connectivity::Integer=constraints.min_edge_connectivity,
    min_girth::Integer=constraints.min_girth,
    max_degree::Integer=constraints.max_degree,
    boundary_vertices=AutoBoundary(),
    threads::Bool=false,
    shard::Tuple{Integer,Integer}=(0, 1),
)::Vector{GeneratedGraph{ColoredDiGraph,W}} where {W}
    results = GeneratedGraph{ColoredDiGraph,W}[]
    foreach_graph(
        Base.Fix1(push!, results),
        p,
        connectivity,
        transport;
        constraints,
        max_multiplicity,
        allow_loops,
        bridge_free,
        min_edge_connectivity,
        min_girth,
        max_degree,
        boundary_vertices,
        threads,
        shard,
    )
    return sort!(results; by=r -> r.graph)
end

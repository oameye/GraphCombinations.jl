# --- Exact Leaf Weight Computation and Emission ---

function materialize_port_edges(
    ws::AugmentationWorkspace{true,false}, spec::EdgeProblemSpec{true,false}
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

function materialize_port_edges(
    ws::AugmentationWorkspace{true,true}, spec::EdgeProblemSpec{true,true}
)::Vector{ColoredPortEdge}
    pedges = Vector{ColoredPortEdge}(undef, spec.total_edges)
    pos = 0
    pair_p1 = spec.pair_p1
    pair_p2 = spec.pair_p2
    e_src = ws.e_src
    e_dst = ws.e_dst
    e_col = ws.e_col
    e_mult = ws.e_mult
    @inbounds for i in 1:ws.num_dist
        u = e_src[i]
        v = e_dst[i]
        gamma = e_col[i]
        edge = ColoredPortEdge(u, v, pair_p1[gamma], pair_p2[gamma])
        for _ in 1:e_mult[i]
            pos += 1
            pedges[pos] = edge
        end
    end
    return pedges
end

@inline function symmetry_factor_at_leaf(
    ws::AugmentationWorkspace{D,false},
    ::EdgeProblemSpec{D,false},
    g_leaf::ColoredMultigraph{D},
    c_leaf::Canonicalization,
)::BigInt where {D}
    return symmetry_factor_from_canonicalization(g_leaf, c_leaf)
end

function symmetry_factor_at_leaf(
    ws::AugmentationWorkspace{true,true},
    spec::EdgeProblemSpec{true,true},
    ::ColoredDiGraph,
    c_leaf::Canonicalization,
)::BigInt
    factor = group_order(c_leaf)
    e_src = ws.e_src
    e_dst = ws.e_dst
    e_col = ws.e_col
    e_mult = ws.e_mult
    pair_is_sym = spec.pair_is_sym
    @inbounds for i in 1:ws.num_dist
        m = e_mult[i]
        m > 1 && (factor *= factorial(big(m)))
        if pair_is_sym[e_col[i]] && e_src[i] == e_dst[i]
            factor <<= m
        end
    end
    return factor
end

@inline function build_leaf_result(
    ::UndirectedEmitter,
    ::AugmentationWorkspace{false,false},
    ::EdgeProblemSpec{false,false},
    canon_g::ColoredGraph,
    mult::BigInt,
)
    return GeneratedGraph{ColoredGraph,BigInt}(canon_g, mult, ColoredPortEdge[])
end

@inline function build_leaf_result(
    ::Union{
        PortMultiplicityEmitter,
        PrunedPortEmitter,
        MixedPortMultiplicityEmitter,
        PrunedMixedPortEmitter,
    },
    ws::AugmentationWorkspace{true,M},
    spec::EdgeProblemSpec{true,M},
    canon_g::ColoredDiGraph,
    mult::BigInt,
) where {M}
    return GeneratedGraph{ColoredDiGraph,BigInt}(
        canon_g, mult, materialize_port_edges(ws, spec)
    )
end

@inline function build_leaf_result(
    emitter::MatchingSignsEmitter,
    ws::AugmentationWorkspace{true,false},
    spec::EdgeProblemSpec{true,false},
    canon_g::ColoredDiGraph,
    mult::BigInt,
)
    sgn = matching_sign_at_leaf(ws, spec, emitter)
    return GeneratedGraph{ColoredDiGraph,BigInt}(
        canon_g, sgn < 0 ? -mult : mult, materialize_port_edges(ws, spec)
    )
end

@inline function build_leaf_result(
    emitter::PrunedMatchingSignsEmitter,
    ws::AugmentationWorkspace{true,false},
    spec::EdgeProblemSpec{true,false},
    canon_g::ColoredDiGraph,
    mult::BigInt,
)
    sgn = matching_sign_at_leaf(ws, spec, emitter.signs)
    return GeneratedGraph{ColoredDiGraph,BigInt}(
        canon_g, sgn < 0 ? -mult : mult, materialize_port_edges(ws, spec)
    )
end

@inline is_pfaffian_emitter(::Any)::Bool = false
@inline is_pfaffian_emitter(::PfaffianSignsEmitter)::Bool = true
@inline is_pfaffian_emitter(::PrunedPfaffianSignsEmitter)::Bool = true
@inline pfaffian_inner(e::PfaffianSignsEmitter) = e
@inline pfaffian_inner(e::PrunedPfaffianSignsEmitter) = e.signs

function emit_leaf!(
    sink::F, ws::AugmentationWorkspace{D,M}, spec::EdgeProblemSpec{D,M}, emitter::E
)::Nothing where {F,D,M,E}
    if spec.has_constraints
        g_c = build_constraint_graph!(ws, spec)
        satisfies_constraints(
            ws.pruning_scratch,
            g_c,
            spec.constraints;
            boundary_vertices=spec.boundary_vertices,
        ) || return nothing
    end
    g_leaf = build_full_graph!(ws, spec; sorted=true)
    if is_pfaffian_emitter(emitter)
        c_leaf, G_leaf = canonicalize_with_group!(ws.canon_ws, g_leaf)
        sgn = pfaffian_sign_at_leaf(ws, spec, pfaffian_inner(emitter), G_leaf)
        sgn == 0 && return nothing
        canon_g = canonical_form(g_leaf, c_leaf)
        sym_f = symmetry_factor_at_leaf(ws, spec, g_leaf, c_leaf)
        mult, remainder = divrem(spec.combinatoric, sym_f)
        iszero(remainder) ||
            error("Internal error: symmetry factor does not divide combinatoric factor.")
        sink(
            GeneratedGraph{ColoredDiGraph,BigInt}(
                canon_g, sgn < 0 ? -mult : mult, materialize_port_edges(ws, spec)
            ),
        )
        return nothing
    end
    c_leaf = canonicalize!(ws.canon_ws, g_leaf)
    canon_g = canonical_form(g_leaf, c_leaf)
    sym_f = symmetry_factor_at_leaf(ws, spec, g_leaf, c_leaf)
    mult, remainder = divrem(spec.combinatoric, sym_f)
    iszero(remainder) ||
        error("Internal error: symmetry factor does not divide combinatoric factor.")
    sink(build_leaf_result(emitter, ws, spec, canon_g, mult))
    return nothing
end

# --- Recursive McKay Edge-Augmentation DFS ---

@inline function check_pruned_keep(
    ws::AugmentationWorkspace{D,M},
    spec::EdgeProblemSpec{D,M},
    emitter,
    u::Int,
    v::Int,
    gamma::Int,
)::Bool where {D,M}
    return true
end

@inline function check_pruned_keep(
    ws::AugmentationWorkspace{true,false},
    spec::EdgeProblemSpec{true,false},
    emitter::Union{PrunedPortEmitter,PrunedMatchingSignsEmitter},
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

@inline function check_pruned_keep(
    ws::AugmentationWorkspace{true,true},
    spec::EdgeProblemSpec{true,true},
    emitter::Union{PrunedMixedPortEmitter,PrunedPfaffianSignsEmitter},
    u::Int,
    v::Int,
    gamma::Int,
)::Bool
    p1 = @inbounds spec.pair_p1[gamma]
    p2 = @inbounds spec.pair_p2[gamma]
    src, dst = (p1 == p2 && u > v) ? (v, u) : (u, v)
    edge = ColoredPortEdge(src, dst, p1, p2)
    push!(ws.port_edges_buf, edge)
    state = UndirectedPortState(ws.port_edges_buf, ws.rem_src)
    return keep(emitter.rule, state, edge)
end

@inline function undo_pruned_keep!(ws::AugmentationWorkspace, emitter)::Nothing
    return nothing
end

@inline function undo_pruned_keep!(
    ws::AugmentationWorkspace{true,M},
    ::Union{
        PrunedPortEmitter,
        PrunedMatchingSignsEmitter,
        PrunedMixedPortEmitter,
        PrunedPfaffianSignsEmitter,
    },
)::Nothing where {M}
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
    ws::AugmentationWorkspace{D,M},
    spec::EdgeProblemSpec{D,M},
    emitter::E,
    ::Int,
    ::Int,
    ::Int,
)::Nothing where {D,M,E}
    emit_leaf!(sink.f, ws, spec, emitter)
    return nothing
end

@inline function handle_target!(
    sink::FrontierSink,
    ws::AugmentationWorkspace{D,M},
    spec::EdgeProblemSpec{D,M},
    ::E,
    u::Int,
    v::Int,
    gamma::Int,
)::Nothing where {D,M,E}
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
    ws::AugmentationWorkspace{D,M},
    spec::EdgeProblemSpec{D,M},
    emitter::E,
    u::Int,
    v::Int,
    gamma::Int,
    idx::Int,
)::Nothing where {S,D,M,E}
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
    ws::AugmentationWorkspace{D,M},
    spec::EdgeProblemSpec{D,M},
    emitter::E,
    G_parent::AutomorphismGroup,
)::Nothing where {S,D,M,E}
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
    ws::AugmentationWorkspace{D,M},
    spec::EdgeProblemSpec{D,M},
    emitter::E,
)::Nothing where {F,D,M,E}
    reset_workspace!(ws, spec)
    edges = node.edges
    @inbounds for k in eachindex(edges)
        u, v, gamma = edges[k]
        push_augmentation_edge!(ws, spec, u, v, gamma)
        if has_edge_keep(emitter)
            if M
                p1 = spec.pair_p1[gamma]
                p2 = spec.pair_p2[gamma]
                src, dst = (p1 == p2 && u > v) ? (v, u) : (u, v)
                push!(ws.port_edges_buf, ColoredPortEdge(src, dst, p1, p2))
            else
                sc = mod1(gamma, spec.ns)
                tc = div(gamma - 1, spec.ns) + 1
                push!(ws.port_edges_buf, ColoredPortEdge(u, v, sc, tc))
            end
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
    spec::EdgeProblemSpec{D,M}, emitter::E
)::Vector{FrontierNode} where {D,M,E}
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
    spec::EdgeProblemSpec{D,M},
    emitter::E,
)::Vector{R} where {R,D,M,E}
    ws = AugmentationWorkspace(spec)
    local_out = R[]
    sink = Base.Fix1(push!, local_out)
    for pos in worker_id:num_workers:length(indices)
        replay_and_expand!(sink, frontier[indices[pos]], ws, spec, emitter)
    end
    return local_out
end

function run_augmentation_serial!(
    sink::F, spec::EdgeProblemSpec{D,M}, emitter::E, shard_res::Int, shard_mod::Int
)::Nothing where {F,D,M,E}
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
    sink::F,
    ::Type{R},
    spec::EdgeProblemSpec{D,M},
    emitter::E,
    shard_res::Int,
    shard_mod::Int,
)::Nothing where {F,R,D,M,E}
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
    sink::F, spec::EdgeProblemSpec{D,M}, emitter::E, shard_res::Int, shard_mod::Int
)::Nothing where {F,D,M,E}
    shard_mod > 0 && shard_res != 0 && return nothing
    spec.connectivity == Connected && spec.n > 1 && return nothing
    ws = AugmentationWorkspace(spec)
    emit_leaf!(sink, ws, spec, emitter)
    return nothing
end

Base.@constprop :aggressive function run_augmentation!(
    sink::F,
    spec::EdgeProblemSpec{D,M},
    emitter::E,
    threads::Bool,
    shard_res::Int,
    shard_mod::Int,
)::Nothing where {F,D,M,E}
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
    p::AbstractDegreeProblem,
    constraints::GraphConstraints;
    boundary_vertices=AutoBoundary(),
    threads::Bool=false,
    shard::Tuple{Integer,Integer}=(0, 1),
)::Nothing where {F}
    shard_res, shard_mod = parse_shard(shard)
    spec = build_undirected_spec(
        to_degree_sequence(p),
        constraints,
        has_nontrivial_constraints(constraints),
        boundary_vertices,
    )
    run_augmentation!(f, spec, UndirectedEmitter(), threads, shard_res, shard_mod)
    return nothing
end

Base.@constprop :aggressive function foreach_graph(
    f::F,
    p::AbstractDegreeProblem;
    connectivity::Connectivity=Connected,
    max_multiplicity::Integer=typemax(Int),
    allow_loops::Bool=true,
    bridge_free::Bool=false,
    min_edge_connectivity::Integer=0,
    min_girth::Integer=0,
    max_degree::Integer=typemax(Int),
    boundary_vertices=AutoBoundary(),
    threads::Bool=false,
    shard::Tuple{Integer,Integer}=(0, 1),
)::Nothing where {F}
    constraints = GraphConstraints(;
        connectivity,
        max_multiplicity,
        allow_loops,
        bridge_free,
        min_edge_connectivity,
        min_girth,
        max_degree,
    )
    return foreach_graph(f, p, constraints; boundary_vertices, threads, shard)
end

Base.@constprop :aggressive function run_port_transport!(
    f::F,
    ::PortMatching,
    spec::EdgeProblemSpec{true,false},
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
    spec::EdgeProblemSpec{true,false},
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
    spec::EdgeProblemSpec{true,false},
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

Base.@constprop :aggressive function run_port_transport!(
    f::F,
    p::PortMatching,
    spec::EdgeProblemSpec{true,false},
    ::GraphConstraints,
    ::Bool,
    transport::PrunedMatchingSigns,
    threads::Bool,
    shard_res::Int,
    shard_mod::Int,
)::Nothing where {F}
    nonzero, emitter = prepare_matching_signs(p, transport.signs, spec)
    nonzero || return nothing
    run_augmentation!(
        f,
        spec,
        PrunedMatchingSignsEmitter(emitter, transport.rule),
        threads,
        shard_res,
        shard_mod,
    )
    return nothing
end

# Arbitrary custom AbstractTransport{W}: retain frontier-DAG backend, filtering
# by connectivity and structural constraints before canonicalizing.
function run_port_transport!(
    f::F,
    p::PortMatching,
    spec::EdgeProblemSpec{true,false},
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
    constraints::GraphConstraints;
    transport::AbstractTransport=Multiplicities(),
    boundary_vertices=AutoBoundary(),
    threads::Bool=false,
    shard::Tuple{Integer,Integer}=(0, 1),
)::Nothing where {F}
    shard_res, shard_mod = parse_shard(shard)
    has_c = has_nontrivial_constraints(constraints)
    spec = build_directed_spec(p, constraints, has_c, boundary_vertices)
    run_port_transport!(
        f, p, spec, constraints, has_c, transport, threads, shard_res, shard_mod
    )
    return nothing
end

Base.@constprop :aggressive function foreach_graph(
    f::F,
    p::PortMatching;
    transport::AbstractTransport=Multiplicities(),
    connectivity::Connectivity=Connected,
    max_multiplicity::Integer=typemax(Int),
    allow_loops::Bool=true,
    bridge_free::Bool=false,
    min_edge_connectivity::Integer=0,
    min_girth::Integer=0,
    max_degree::Integer=typemax(Int),
    boundary_vertices=AutoBoundary(),
    threads::Bool=false,
    shard::Tuple{Integer,Integer}=(0, 1),
)::Nothing where {F}
    constraints = GraphConstraints(;
        connectivity,
        max_multiplicity,
        allow_loops,
        bridge_free,
        min_edge_connectivity,
        min_girth,
        max_degree,
    )
    return foreach_graph(f, p, constraints; transport, boundary_vertices, threads, shard)
end

"""
    generate_graphs(problem; threads=false, shard=(0, 1))
    generate_graphs(
        problem::AbstractDegreeProblem;
        connectivity=Connected,
        max_multiplicity=typemax(Int),
        allow_loops=true,
        bridge_free=false,
        min_edge_connectivity=0,
        min_girth=0,
        max_degree=typemax(Int),
        boundary_vertices=AutoBoundary(),
        threads=false,
        shard=(0, 1),
    )
    generate_graphs(
        problem::AbstractDegreeProblem,
        constraints::GraphConstraints;
        boundary_vertices=AutoBoundary(),
        threads=false,
        shard=(0, 1),
    )
    generate_graphs(
        problem::PortMatching;
        transport=Multiplicities(),
        connectivity=Connected,
        max_multiplicity=typemax(Int),
        allow_loops=true,
        bridge_free=false,
        min_edge_connectivity=0,
        min_girth=0,
        max_degree=typemax(Int),
        boundary_vertices=AutoBoundary(),
        threads=false,
        shard=(0, 1),
    )
    generate_graphs(
        problem::PortMatching,
        constraints::GraphConstraints;
        transport=Multiplicities(),
        boundary_vertices=AutoBoundary(),
        threads=false,
        shard=(0, 1),
    )

Return one representative of every isomorphism class of graphs of `problem`, sorted by graph.

For [`SimpleGraphs`](@ref), [`BipartiteGraphs`](@ref), and [`Multigraphs`](@ref), returns a
`Vector{ColoredGraph}`. For [`DegreeHistogram`](@ref), [`DegreeSequence`](@ref), and
[`PortMatching`](@ref), returns a `Vector` of [`GeneratedGraph`](@ref)s.

Isomorphisms preserve vertex colors. Representatives, their order, and their weights are
deterministic and exact. Structural constraints may be passed either as flat keywords
(`connectivity`, `max_multiplicity`, `allow_loops`, `bridge_free`, `min_edge_connectivity`,
`min_girth`, `max_degree`) OR as a positional [`GraphConstraints`](@ref) bundle (the two forms
are disjoint). A [`PortMatching`](@ref) accepts `transport` (an [`AbstractTransport`](@ref),
by default [`Multiplicities`](@ref)`()`). Pass `threads=true` for deterministic multithreaded
traversal, or `shard=(res, mod)` for deterministic disjoint sharding.

# Examples

```jldoctest
julia> length(generate_graphs(DegreeHistogram([2, 0, 0, 2])))
3
```

See also [`foreach_graph`](@ref), [`GraphConstraints`](@ref), [`GeneratedGraph`](@ref).
"""
Base.@constprop :aggressive function generate_graphs(
    p::AbstractDegreeProblem,
    constraints::GraphConstraints;
    boundary_vertices=AutoBoundary(),
    threads::Bool=false,
    shard::Tuple{Integer,Integer}=(0, 1),
)::Vector{GeneratedGraph{ColoredGraph,BigInt}}
    results = GeneratedGraph{ColoredGraph,BigInt}[]
    foreach_graph(
        Base.Fix1(push!, results), p, constraints; boundary_vertices, threads, shard
    )
    return sort!(results; by=r -> r.graph)
end

Base.@constprop :aggressive function generate_graphs(
    p::AbstractDegreeProblem;
    connectivity::Connectivity=Connected,
    max_multiplicity::Integer=typemax(Int),
    allow_loops::Bool=true,
    bridge_free::Bool=false,
    min_edge_connectivity::Integer=0,
    min_girth::Integer=0,
    max_degree::Integer=typemax(Int),
    boundary_vertices=AutoBoundary(),
    threads::Bool=false,
    shard::Tuple{Integer,Integer}=(0, 1),
)::Vector{GeneratedGraph{ColoredGraph,BigInt}}
    constraints = GraphConstraints(;
        connectivity,
        max_multiplicity,
        allow_loops,
        bridge_free,
        min_edge_connectivity,
        min_girth,
        max_degree,
    )
    return generate_graphs(p, constraints; boundary_vertices, threads, shard)
end

Base.@constprop :aggressive function generate_graphs(
    p::PortMatching,
    constraints::GraphConstraints;
    transport::AbstractTransport{W}=Multiplicities(),
    boundary_vertices=AutoBoundary(),
    threads::Bool=false,
    shard::Tuple{Integer,Integer}=(0, 1),
)::Vector{GeneratedGraph{ColoredDiGraph,W}} where {W}
    results = GeneratedGraph{ColoredDiGraph,W}[]
    foreach_graph(
        Base.Fix1(push!, results),
        p,
        constraints;
        transport,
        boundary_vertices,
        threads,
        shard,
    )
    return sort!(results; by=r -> r.graph)
end

Base.@constprop :aggressive function generate_graphs(
    p::PortMatching;
    transport::AbstractTransport{W}=Multiplicities(),
    connectivity::Connectivity=Connected,
    max_multiplicity::Integer=typemax(Int),
    allow_loops::Bool=true,
    bridge_free::Bool=false,
    min_edge_connectivity::Integer=0,
    min_girth::Integer=0,
    max_degree::Integer=typemax(Int),
    boundary_vertices=AutoBoundary(),
    threads::Bool=false,
    shard::Tuple{Integer,Integer}=(0, 1),
)::Vector{GeneratedGraph{ColoredDiGraph,W}} where {W}
    constraints = GraphConstraints(;
        connectivity,
        max_multiplicity,
        allow_loops,
        bridge_free,
        min_edge_connectivity,
        min_girth,
        max_degree,
    )
    return generate_graphs(p, constraints; transport, boundary_vertices, threads, shard)
end

Base.@constprop :aggressive function run_mixed_port_transport!(
    f::F,
    ::UndirectedPortMatching,
    spec::EdgeProblemSpec{true,true},
    ::Multiplicities,
    threads::Bool,
    shard_res::Int,
    shard_mod::Int,
)::Nothing where {F}
    run_augmentation!(
        f, spec, MixedPortMultiplicityEmitter(), threads, shard_res, shard_mod
    )
    return nothing
end

Base.@constprop :aggressive function run_mixed_port_transport!(
    f::F,
    ::UndirectedPortMatching,
    spec::EdgeProblemSpec{true,true},
    transport::PrunedMultiplicities,
    threads::Bool,
    shard_res::Int,
    shard_mod::Int,
)::Nothing where {F}
    run_augmentation!(
        f, spec, PrunedMixedPortEmitter(transport.rule), threads, shard_res, shard_mod
    )
    return nothing
end

Base.@constprop :aggressive function run_mixed_port_transport!(
    f::F,
    p::UndirectedPortMatching,
    spec::EdgeProblemSpec{true,true},
    transport::PfaffianSigns,
    threads::Bool,
    shard_res::Int,
    shard_mod::Int,
)::Nothing where {F}
    nonzero, emitter = prepare_pfaffian_signs(p, transport, spec)
    nonzero || return nothing
    run_augmentation!(f, spec, emitter, threads, shard_res, shard_mod)
    return nothing
end

Base.@constprop :aggressive function run_mixed_port_transport!(
    f::F,
    p::UndirectedPortMatching,
    spec::EdgeProblemSpec{true,true},
    transport::PrunedPfaffianSigns,
    threads::Bool,
    shard_res::Int,
    shard_mod::Int,
)::Nothing where {F}
    nonzero, emitter = prepare_pfaffian_signs(p, transport.signs, spec)
    nonzero || return nothing
    run_augmentation!(
        f,
        spec,
        PrunedPfaffianSignsEmitter(emitter, transport.rule),
        threads,
        shard_res,
        shard_mod,
    )
    return nothing
end

Base.@constprop :aggressive function foreach_graph(
    f::F,
    p::UndirectedPortMatching,
    constraints::GraphConstraints;
    transport::AbstractTransport=Multiplicities(),
    boundary_vertices=AutoBoundary(),
    threads::Bool=false,
    shard::Tuple{Integer,Integer}=(0, 1),
)::Nothing where {F}
    shard_res, shard_mod = parse_shard(shard)
    has_c = has_nontrivial_constraints(constraints)
    spec = build_mixed_port_spec(p, constraints, has_c, boundary_vertices)
    run_mixed_port_transport!(f, p, spec, transport, threads, shard_res, shard_mod)
    return nothing
end

Base.@constprop :aggressive function foreach_graph(
    f::F,
    p::UndirectedPortMatching;
    transport::AbstractTransport=Multiplicities(),
    connectivity::Connectivity=Connected,
    max_multiplicity::Integer=typemax(Int),
    allow_loops::Bool=true,
    bridge_free::Bool=false,
    min_edge_connectivity::Integer=0,
    min_girth::Integer=0,
    max_degree::Integer=typemax(Int),
    boundary_vertices=AutoBoundary(),
    threads::Bool=false,
    shard::Tuple{Integer,Integer}=(0, 1),
)::Nothing where {F}
    constraints = GraphConstraints(;
        connectivity,
        max_multiplicity,
        allow_loops,
        bridge_free,
        min_edge_connectivity,
        min_girth,
        max_degree,
    )
    return foreach_graph(f, p, constraints; transport, boundary_vertices, threads, shard)
end

Base.@constprop :aggressive function generate_graphs(
    p::UndirectedPortMatching,
    constraints::GraphConstraints;
    transport::AbstractTransport{W}=Multiplicities(),
    boundary_vertices=AutoBoundary(),
    threads::Bool=false,
    shard::Tuple{Integer,Integer}=(0, 1),
)::Vector{GeneratedGraph{ColoredDiGraph,W}} where {W}
    results = GeneratedGraph{ColoredDiGraph,W}[]
    foreach_graph(
        Base.Fix1(push!, results),
        p,
        constraints;
        transport,
        boundary_vertices,
        threads,
        shard,
    )
    return sort!(results; by=r -> r.graph)
end

Base.@constprop :aggressive function generate_graphs(
    p::UndirectedPortMatching;
    transport::AbstractTransport{W}=Multiplicities(),
    connectivity::Connectivity=Connected,
    max_multiplicity::Integer=typemax(Int),
    allow_loops::Bool=true,
    bridge_free::Bool=false,
    min_edge_connectivity::Integer=0,
    min_girth::Integer=0,
    max_degree::Integer=typemax(Int),
    boundary_vertices=AutoBoundary(),
    threads::Bool=false,
    shard::Tuple{Integer,Integer}=(0, 1),
)::Vector{GeneratedGraph{ColoredDiGraph,W}} where {W}
    constraints = GraphConstraints(;
        connectivity,
        max_multiplicity,
        allow_loops,
        bridge_free,
        min_edge_connectivity,
        min_girth,
        max_degree,
    )
    return generate_graphs(p, constraints; transport, boundary_vertices, threads, shard)
end

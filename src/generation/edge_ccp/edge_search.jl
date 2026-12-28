# --- Exact Leaf Weight Computation and Emission ---

function symmetry_factor_from_canonicalization(
    g::ColoredMultigraph{D}, c::Canonicalization
)::BigInt where {D}
    factor = group_order(c)
    offsets = g.offsets
    targets = g.targets
    mults = g.multiplicities
    @inbounds for u in 1:num_vertices(g)
        for idx in offsets[u]:(offsets[u + 1] - 1)
            m = mults[idx]
            m > 1 && (factor *= factorial(big(m)))
            if !D && targets[idx] == u
                factor <<= m
            end
        end
    end
    return factor
end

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

function matching_sign_at_leaf(
    ws::AugmentationWorkspace{true},
    spec::EdgeProblemSpec{true},
    emitter::MatchingSignsEmitter,
)::Int
    total_e = spec.total_edges
    total_e == 0 && return 1
    perm = ws.sign_perm
    seen = ws.sign_seen
    ns = spec.ns
    src_slot = emitter.src_slot
    tgt_slot = emitter.tgt_slot
    e_src = ws.e_src
    e_dst = ws.e_dst
    e_col = ws.e_col
    @inbounds for i in 1:ws.num_dist
        u = e_src[i]
        v = e_dst[i]
        gamma = e_col[i]
        sc = mod1(gamma, ns)
        tc = div(gamma - 1, ns) + 1
        perm[src_slot[u, sc]] = tgt_slot[v, tc]
    end
    fill!(seen, false)
    cycles = 0
    @inbounds for i in 1:total_e
        seen[i] && continue
        cycles += 1
        cur = i
        while !seen[cur]
            seen[cur] = true
            cur = perm[cur]
        end
    end
    return iseven(total_e - cycles) ? 1 : -1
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

function augmentation_expand!(
    sink::F,
    ws::AugmentationWorkspace{D},
    spec::EdgeProblemSpec{D},
    emitter::E,
    G_parent::AutomorphismGroup,
)::Nothing where {F,D,E}
    cand_start = length(ws.cand_u) + 1
    generate_candidates!(ws, spec, G_parent)
    cand_end = length(ws.cand_u)

    total_edges = spec.total_edges
    n = spec.n
    is_conn = spec.connectivity == Connected

    @inbounds for ci in cand_start:cand_end
        u = ws.cand_u[ci]
        v = ws.cand_v[ci]
        gamma = ws.cand_c[ci]
        idx, is_new, pushed_u, pushed_v = push_augmentation_edge!(ws, spec, u, v, gamma)

        keep_ok = check_pruned_keep(ws, spec, emitter, u, v, gamma)
        if keep_ok
            # O(1) active-subgraph connectivity feasibility bound.
            feasible = true
            if is_conn
                rem_e = total_edges - ws.num_edges
                na = length(ws.active_list)
                if rem_e < n - na || (na < n && ws.active_rem_deg == 0)
                    feasible = false
                end
            end

            if feasible
                t01 = fast_tier01_test!(ws, spec, idx)
                if t01 != 0
                    if ws.num_edges == total_edges
                        if t01 == 1
                            emit_leaf!(sink, ws, spec, emitter)
                        else
                            accepted, _ = tier2_canonical_test!(ws, spec, idx)
                            accepted && emit_leaf!(sink, ws, spec, emitter)
                        end
                    else
                        if !in_flight_prune!(ws, spec)
                            if t01 == -1
                                accepted, G_child = tier2_canonical_test!(ws, spec, idx)
                                if accepted
                                    augmentation_expand!(sink, ws, spec, emitter, G_child)
                                end
                            else
                                y_active = build_active_graph!(ws, spec)
                                G_child = automorphism_group!(ws.canon_ws, y_active)
                                augmentation_expand!(sink, ws, spec, emitter, G_child)
                            end
                        end
                    end
                end
            end
        end

        undo_pruned_keep!(ws, emitter)
        pop_augmentation_edge!(ws, spec, u, v, gamma, idx, is_new, pushed_u, pushed_v)
    end

    resize!(ws.cand_u, cand_start - 1)
    resize!(ws.cand_v, cand_start - 1)
    resize!(ws.cand_c, cand_start - 1)
    return nothing
end

# --- Deterministic Depth-k Frontier Snapshots for Sharding & Threading ---

struct FrontierNode
    edges::Vector{NTuple{3,Int}}
end

function collect_frontier_expand!(
    frontier::Vector{FrontierNode},
    path::Vector{NTuple{3,Int}},
    split_depth::Int,
    ws::AugmentationWorkspace{D},
    spec::EdgeProblemSpec{D},
    emitter::E,
    G_parent::AutomorphismGroup,
)::Nothing where {D,E}
    cand_start = length(ws.cand_u) + 1
    generate_candidates!(ws, spec, G_parent)
    cand_end = length(ws.cand_u)

    total_edges = spec.total_edges
    n = spec.n
    is_conn = spec.connectivity == Connected

    @inbounds for ci in cand_start:cand_end
        u = ws.cand_u[ci]
        v = ws.cand_v[ci]
        gamma = ws.cand_c[ci]
        idx, is_new, pushed_u, pushed_v = push_augmentation_edge!(ws, spec, u, v, gamma)

        keep_ok = check_pruned_keep(ws, spec, emitter, u, v, gamma)
        if keep_ok
            feasible = true
            if is_conn
                rem_e = total_edges - ws.num_edges
                na = length(ws.active_list)
                if rem_e < n - na || (na < n && ws.active_rem_deg == 0)
                    feasible = false
                end
            end

            if feasible
                t01 = fast_tier01_test!(ws, spec, idx)
                if t01 != 0
                    if ws.num_edges == split_depth
                        accepted = true
                        if t01 == -1
                            accepted, _ = tier2_canonical_test!(ws, spec, idx)
                        end
                        if accepted &&
                            (ws.num_edges == total_edges || !in_flight_prune!(ws, spec))
                            push!(path, (u, v, gamma))
                            push!(frontier, FrontierNode(copy(path)))
                            pop!(path)
                        end
                    else
                        if !in_flight_prune!(ws, spec)
                            if t01 == -1
                                accepted, G_child = tier2_canonical_test!(ws, spec, idx)
                                if accepted
                                    push!(path, (u, v, gamma))
                                    collect_frontier_expand!(
                                        frontier,
                                        path,
                                        split_depth,
                                        ws,
                                        spec,
                                        emitter,
                                        G_child,
                                    )
                                    pop!(path)
                                end
                            else
                                y_active = build_active_graph!(ws, spec)
                                G_child = automorphism_group!(ws.canon_ws, y_active)
                                push!(path, (u, v, gamma))
                                collect_frontier_expand!(
                                    frontier, path, split_depth, ws, spec, emitter, G_child
                                )
                                pop!(path)
                            end
                        end
                    end
                end
            end
        end

        undo_pruned_keep!(ws, emitter)
        pop_augmentation_edge!(ws, spec, u, v, gamma, idx, is_new, pushed_u, pushed_v)
    end

    resize!(ws.cand_u, cand_start - 1)
    resize!(ws.cand_v, cand_start - 1)
    resize!(ws.cand_c, cand_start - 1)
    return nothing
end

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
        augmentation_expand!(sink, ws, spec, emitter, G_node)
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
    collect_frontier_expand!(frontier, path, split_depth, ws, spec, emitter, G_root)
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
        augmentation_expand!(sink, ws, spec, emitter, G_root)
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

# --- MatchingSigns algebraic character fast path ---

# Validates `t` against `p`. Returns `(nonzero::Bool, emitter::MatchingSignsEmitter)`.
# If any vertex has >1 port of the same color, or any interchangeable vertex class of size >= 2
# has odd total port count, the character on H_prob is non-trivial and every class cancels to 0.
function prepare_matching_signs(
    p::PortMatching, t::MatchingSigns, spec::EdgeProblemSpec{true}
)::Tuple{Bool,MatchingSignsEmitter}
    sources = p.problem.source_ports
    targets = p.problem.target_ports
    check_port_cells(t.sources, sources, "sources")
    check_port_cells(t.targets, targets, "targets")

    n = spec.n
    ns = spec.ns
    nt = spec.nt
    empty_emitter = MatchingSignsEmitter(EMPTY_INT_MATRIX, EMPTY_INT_MATRIX)

    # Criterion 1: any vertex with >= 2 identical source or target ports cancels every matching.
    @inbounds for v in 1:n
        for sc in 1:ns
            sources[v, sc] > 1 && return (false, empty_emitter)
        end
        for tc in 1:nt
            targets[v, tc] > 1 && return (false, empty_emitter)
        end
    end

    # Criterion 2: any interchangeable kappa-class of size >= 2 with odd total port count cancels.
    koff = spec.kappa_offsets
    kmem = spec.kappa_members
    @inbounds for k in 1:spec.num_kappa
        sz = koff[k + 1] - koff[k]
        if sz >= 2
            rep_v = kmem[koff[k]]
            isodd(spec.target_deg[rep_v]) && return (false, empty_emitter)
        end
    end

    # Otherwise chi === +1 on H_prob: record unique slot indices for O(E) leaf sign computation.
    src_slot = zeros(Int, n, ns)
    tgt_slot = zeros(Int, n, nt)
    @inbounds for (slot, (v, sc)) in enumerate(t.sources)
        src_slot[v, sc] = slot
    end
    @inbounds for (slot, (v, tc)) in enumerate(t.targets)
        tgt_slot[v, tc] = slot
    end
    return (true, MatchingSignsEmitter(src_slot, tgt_slot))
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

# Arbitrary custom AbstractTransport{W}: retain frontier-DAG backend unchanged.
function run_port_transport!(
    f::F,
    p::PortMatching,
    spec::EdgeProblemSpec{true},
    resolved_c::GraphConstraints,
    has_c::Bool,
    transport::AbstractTransport,
    ::Bool,
    shard_res::Int,
    shard_mod::Int,
)::Nothing where {F}
    raw, _ = port_matchings(p, transport)
    results = port_results(p, resolved_c.connectivity, raw)
    if has_c
        scratch = PruningScratch()
        filtered = similar(results, 0)
        for r in results
            g_orig = port_graph(p, r.port_edges)
            if satisfies_constraints(
                scratch, g_orig, resolved_c; boundary_vertices=spec.boundary_vertices
            )
                push!(filtered, r)
            end
        end
        results = filtered
    end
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

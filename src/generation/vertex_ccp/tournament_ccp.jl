# --- Dedicated fast vertex-by-vertex McKay CCP for Tournament ---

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
    deg_cap = max(0, n - 1)
    eff_min_out = max(p.min_out_degree, deg_cap - p.max_in_degree)
    eff_max_out = min(p.max_out_degree, deg_cap - p.min_in_degree)
    feasible =
        p.min_edges <= total_edges <= p.max_edges &&
        p.min_out_degree <= p.max_out_degree &&
        p.min_in_degree <= p.max_in_degree &&
        eff_min_out <= eff_max_out &&
        n * eff_min_out <= total_edges <= n * eff_max_out &&
        n * p.min_in_degree <= total_edges <= n * p.max_in_degree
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
    is_orbit_min_mask64!(ws.orbit_queue, ws.orbit_seen, subset, gens_X, identity) ||
        return nothing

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
        score_k = local_vertex_score64(out_adj, out_deg, colors, k)
        @inbounds for idx in 1:(length(cand_r1) - 1)
            v = cand_r1[idx]
            sv = local_vertex_score64(out_adj, out_deg, colors, v)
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
            accepted, have_gens, gens_Y = canonical_test_general!(
                st.canon_ws, g_sub, r1, k, plan.n
            )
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
        NoopSmallEmit(),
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

function foreach_tournament_serial(
    f::F, p::SimpleDiGraphs, has_shard::Bool, shard_res::Int, shard_mod::Int
)::Nothing where {F}
    feasible, plan = build_tournament_plan(p)
    feasible || return nothing
    if plan.n <= 1
        emit_small_empty_graph!(ColoredDiGraph, plan.colors, has_shard, shard_res, f)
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

function generate_tournament_serial(
    p::SimpleDiGraphs, has_shard::Bool, shard_res::Int, shard_mod::Int
)::Vector{ColoredDiGraph}
    out = ColoredDiGraph[]
    foreach_tournament_serial(PushGraph(out), p, has_shard, shard_res, shard_mod)
    return sort!(out)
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
    return spawn_frontier_chunks!(length(nodes)) do lo, hi
        return run_tournament_frontier_slice64!(plan, nodes, lo, hi, f)
    end
end

function generate_tournament_threaded(
    p::SimpleDiGraphs, has_shard::Bool, shard_res::Int, shard_mod::Int
)::Vector{ColoredDiGraph}
    feasible, plan = build_tournament_plan(p)
    feasible || return ColoredDiGraph[]
    if plan.n <= 1 || plan.n > 64 || Base.Threads.nthreads() <= 1
        return generate_tournament_serial(p, has_shard, shard_res, shard_mod)
    end
    nodes = collect_tournament_frontier64(plan, has_shard, shard_res, shard_mod)
    return collect_frontier_chunks!(ColoredDiGraph, length(nodes)) do bucket, lo, hi
        return run_tournament_frontier_slice64!(plan, nodes, lo, hi, PushGraph(bucket))
    end
end

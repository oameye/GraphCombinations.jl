# --- Dedicated fast vertex-by-vertex McKay CCP for Tournaments (n <= 64) ---

function colored_digraph_from_adjacency64(
    out_adj::Vector{UInt64}, colors::Vector{Int}, n::Int, num_edges::Int
)::ColoredDiGraph
    offsets = Vector{Int}(undef, n + 1)
    targets = Vector{Int}(undef, num_edges)
    pos = 1
    @inbounds for u in 1:n
        offsets[u] = pos
        row = out_adj[u]
        while !iszero(row)
            targets[pos] = trailing_zeros(row) + 1
            row &= row - UInt64(1)
            pos += 1
        end
    end
    @inbounds offsets[n + 1] = pos
    return ColoredDiGraph(
        copy(colors),
        offsets,
        targets,
        ones(Int, num_edges),
        ones(Int, num_edges),
        num_edges,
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
    plan = TournamentPlan(
        n,
        sorted_colors,
        eff_min_out,
        eff_max_out,
        total_edges,
        same_color_mask,
        choose_split_depth(n),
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

struct TournamentCtx{FS,F}
    plan::TournamentPlan
    has_shard::Bool
    shard_res::Int
    shard_mod::Int
    frontier_sink::FS
    emit_graph::F
end

@inline function apply_tournament_vertex!(
    ws::TournamentWorkspace64, k::Int, subset::UInt64, in_mask::UInt64, d::Int
)::Nothing
    bit_k = UInt64(1) << (k - 1)
    out_adj, in_adj, out_deg = ws.out_adj, ws.in_adj, ws.out_deg
    @inbounds begin
        out_adj[k] = subset
        in_adj[k] = in_mask
        out_deg[k] = d
        rem = subset
        while !iszero(rem)
            in_adj[trailing_zeros(rem) + 1] |= bit_k
            rem &= rem - UInt64(1)
        end
        rem = in_mask
        while !iszero(rem)
            u = trailing_zeros(rem) + 1
            rem &= rem - UInt64(1)
            out_adj[u] |= bit_k
            out_deg[u] += 1
        end
    end
    return nothing
end

@inline function undo_tournament_vertex!(
    ws::TournamentWorkspace64, k::Int, subset::UInt64, in_mask::UInt64
)::Nothing
    not_bit_k = ~(UInt64(1) << (k - 1))
    out_adj, in_adj, out_deg = ws.out_adj, ws.in_adj, ws.out_deg
    @inbounds begin
        out_adj[k] = UInt64(0)
        in_adj[k] = UInt64(0)
        out_deg[k] = 0
        rem = subset
        while !iszero(rem)
            in_adj[trailing_zeros(rem) + 1] &= not_bit_k
            rem &= rem - UInt64(1)
        end
        rem = in_mask
        while !iszero(rem)
            u = trailing_zeros(rem) + 1
            rem &= rem - UInt64(1)
            out_adj[u] &= not_bit_k
            out_deg[u] -= 1
        end
    end
    return nothing
end

function test_and_recurse_tournament64!(
    ws::TournamentWorkspace64,
    ctx::TournamentCtx,
    k::Int,
    subset::UInt64,
    d::Int,
    gens_X::Vector{Vector{Int}},
)::Nothing
    is_orbit_min_mask64!(ws.orbit_queue, ws.orbit_seen, subset, gens_X, identity) ||
        return nothing

    plan = ctx.plan
    colors = plan.colors
    in_mask = packed_all_mask(UInt64, k - 1) & ~subset
    apply_tournament_vertex!(ws, k, subset, in_mask, d)

    out_adj, in_adj, out_deg = ws.out_adj, ws.in_adj, ws.out_deg
    accepted = true
    has_aut = false
    gens_Y = Vector{Vector{Int}}()

    cand_r1 = empty!(ws.cand_r1)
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
        cand_r2 = empty!(ws.cand_r2)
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
            accepted = if isone(aut_order)
                (best_v == k)
            else
                packed64_same_orbit(ws.canon_ws, best_v, k)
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
            ctx.has_shard && (idx % ctx.shard_mod != ctx.shard_res) && (pass_shard = false)
        end
        if pass_shard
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
            if ctx.frontier_sink isa TournamentFrontierCollector64 && k == plan.k_split
                push!(
                    ctx.frontier_sink.nodes,
                    FrontierNodeTournament64(
                        k, out_adj[1:k], in_adj[1:k], out_deg[1:k], gens_Y
                    ),
                )
            elseif k == plan.n
                g = colored_digraph_from_adjacency64(
                    out_adj, colors, plan.n, plan.total_edges
                )
                ctx.emit_graph(canonical_form(g, canonicalize!(ws.canon_ws, g)))
            else
                expand_tournament_node64!(ws, ctx, k + 1, gens_Y)
            end
        end
    end

    undo_tournament_vertex!(ws, k, subset, in_mask)
    return nothing
end

function choose_tournament_subsets64!(
    ws::TournamentWorkspace64,
    ctx::TournamentCtx,
    k::Int,
    need::Int,
    avail::UInt64,
    chosen::UInt64,
    target_d::Int,
    gens_X::Vector{Vector{Int}},
)::Nothing
    if need == 0
        return test_and_recurse_tournament64!(ws, ctx, k, chosen, target_d, gens_X)
    end
    rem = avail
    while count_ones(rem) >= need
        u_bit = UInt64(1) << trailing_zeros(rem)
        rem &= ~u_bit
        choose_tournament_subsets64!(
            ws, ctx, k, need - 1, rem, chosen | u_bit, target_d, gens_X
        )
    end
    return nothing
end

function expand_tournament_node64!(
    ws::TournamentWorkspace64, ctx::TournamentCtx, k::Int, gens_X::Vector{Vector{Int}}
)::Nothing
    plan = ctx.plan
    m = k - 1
    rem_future = plan.n - k
    out_deg = ws.out_deg
    min_out, max_out = plan.eff_min_out, plan.eff_max_out

    mandatory_mask = UInt64(0)
    forbidden_mask = UInt64(0)
    @inbounds for u in 1:m
        du = out_deg[u]
        u_bit = UInt64(1) << (u - 1)
        du == max_out && (mandatory_mask |= u_bit)
        if du + rem_future < min_out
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
            !iszero(forbidden_mask & max_same_mask) && continue
            eff_mand |= max_same_mask
        end
        n_mand = count_ones(eff_mand)
        n_mand > target_d && continue
        avail = all_prev & ~forbidden_mask & ~eff_mand
        choose_tournament_subsets64!(
            ws, ctx, k, target_d - n_mand, avail, eff_mand, target_d, gens_X
        )
    end
    return nothing
end

function run_tournament_frontier_slice64!(
    plan::TournamentPlan,
    nodes::Vector{FrontierNodeTournament64},
    lo::Int,
    hi::Int,
    emit_graph::F,
)::Nothing where {F}
    ws = TournamentWorkspace64(plan.n)
    ctx = TournamentCtx(plan, false, 0, 1, NoTournamentFrontierSink(), emit_graph)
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
            expand_tournament_node64!(ws, ctx, k + 1, node.gens)
        end
    end
    return nothing
end

function collect_tournament_frontier64(
    plan::TournamentPlan, has_shard::Bool, shard_res::Int, shard_mod::Int
)::Vector{FrontierNodeTournament64}
    sink = TournamentFrontierCollector64(FrontierNodeTournament64[])
    ctx = TournamentCtx(plan, has_shard, shard_res, shard_mod, sink, NoopSmallEmit())
    expand_tournament_node64!(TournamentWorkspace64(plan.n), ctx, 2, Vector{Vector{Int}}())
    return sink.nodes
end

function foreach_tournament_serial(
    f::F, p::SimpleDiGraphs, has_shard::Bool, shard_res::Int, shard_mod::Int
)::Nothing where {F}
    feasible, plan = build_tournament_plan(p)
    feasible || return nothing
    if plan.n <= 1
        return emit_small_empty_graph!(ColoredDiGraph, plan.colors, has_shard, shard_res, f)
    end
    if plan.n <= 64
        ctx = TournamentCtx(
            plan, has_shard, shard_res, shard_mod, NoTournamentFrontierSink(), f
        )
        expand_tournament_node64!(
            TournamentWorkspace64(plan.n), ctx, 2, Vector{Vector{Int}}()
        )
        return nothing
    end
    dfeasible, dplan = build_digraph_decoration_plan(p)
    return foreach_decorated_serial(f, dfeasible, dplan, has_shard, shard_res, shard_mod)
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
        return foreach_tournament_serial(f, p, has_shard, shard_res, shard_mod)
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

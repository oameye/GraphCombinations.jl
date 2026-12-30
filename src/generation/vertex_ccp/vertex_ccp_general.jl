# --- General fallback for n > 64 ---

function colored_graph_from_adjacency_general(
    adj::Vector{Vector{Int}}, colors::Vector{Int}, n::Int, num_edges::Int
)::ColoredGraph
    offsets = Vector{Int}(undef, n + 1)
    targets = Vector{Int}(undef, num_edges)
    edge_colors = ones(Int, num_edges)
    multiplicities = ones(Int, num_edges)
    pos = 1
    @inbounds for u in 1:n
        offsets[u] = pos
        for v in adj[u]
            if v > u
                targets[pos] = v
                pos += 1
            end
        end
        hi = pos - 1
        lo = offsets[u]
        hi > lo && heapsort_range!(targets, lo, hi)
    end
    @inbounds offsets[n + 1] = pos
    return ColoredGraph(
        copy(colors), offsets, targets, edge_colors, multiplicities, num_edges
    )
end

function is_connected_without_general(adj::Vector{Vector{Int}}, k::Int, skip::Int)::Bool
    k <= 2 && return true
    visited = falses(k)
    visited[skip] = true
    start = skip == 1 ? 2 : 1
    queue = Int[start]
    visited[start] = true
    head = 1
    seen = 1
    @inbounds while head <= length(queue)
        u = queue[head]
        head += 1
        for v in adj[u]
            if !visited[v]
                visited[v] = true
                seen += 1
                push!(queue, v)
            end
        end
    end
    return seen == k - 1
end

function count_components_general(adj::Vector{Vector{Int}}, k::Int)::Int
    visited = falses(k)
    queue = Int[]
    count = 0
    @inbounds for s in 1:k
        visited[s] && continue
        count += 1
        visited[s] = true
        empty!(queue)
        push!(queue, s)
        head = 1
        while head <= length(queue)
            u = queue[head]
            head += 1
            for v in adj[u]
                if !visited[v]
                    visited[v] = true
                    push!(queue, v)
                end
            end
        end
    end
    return count
end

function girth_ok_general(
    adj::Vector{Vector{Int}}, k::Int, chosen::Vector{Int}, u::Int, min_girth::Int
)::Bool
    min_girth <= 3 && return true
    isempty(chosen) && return true
    max_dist = min_girth - 3
    dist = fill(-1, k)
    dist[u] = 0
    queue = Int[u]
    head = 1
    @inbounds while head <= length(queue)
        cur = queue[head]
        head += 1
        dc = dist[cur]
        dc >= max_dist && continue
        for w in adj[cur]
            if dist[w] == -1
                dist[w] = dc + 1
                push!(queue, w)
            end
        end
    end
    @inbounds for v in chosen
        dist[v] != -1 && return false
    end
    return true
end

function is_orbit_min_subset_general(subset::Vector{Int}, gens::Vector{Vector{Int}})::Bool
    isempty(gens) && return true
    start = sort(subset)
    queue = Vector{Vector{Int}}([start])
    seen = Set{Vector{Int}}([start])
    head = 1
    buf = Vector{Int}(undef, length(start))
    while head <= length(queue)
        cur = queue[head]
        head += 1
        for g in gens
            @inbounds for i in eachindex(cur)
                buf[i] = g[cur[i]]
            end
            sort!(buf)
            if isless(buf, start)
                return false
            end
            if !(buf in seen)
                nxt = copy(buf)
                push!(seen, nxt)
                push!(queue, nxt)
            end
        end
    end
    return true
end

mutable struct GeneralAugmentationState{EW<:Union{NoForbidden,EmbeddingWorkspace}}
    canon_ws::CanonicalizationWorkspace
    emb_ws::EW
    adj::Vector{Vector{Int}}
    deg::Vector{Int}
    frontier_counter::Int
end

@inline make_general_embed_ws(::NoForbidden)::NoForbidden = NoForbidden()
@inline make_general_embed_ws(::CompiledForbidden)::EmbeddingWorkspace =
    EmbeddingWorkspace()

@inline needs_forbidden_general(::NoForbidden, ::Int)::Bool = false
@inline needs_forbidden_general(fb::CompiledForbidden, k::Int)::Bool =
    !isempty(fb.raw) && @inbounds(num_vertices(fb.raw[1].pattern)) <= k

@inline has_forbidden_general!(
    ::NoForbidden, ::Union{NoForbidden,CompiledForbidden}, ::ColoredGraph
)::Bool = false
@inline has_forbidden_general!(::EmbeddingWorkspace, ::NoForbidden, ::ColoredGraph)::Bool =
    false
function has_forbidden_general!(
    emb_ws::EmbeddingWorkspace, fb::CompiledForbidden, g_sub::ColoredGraph
)::Bool
    k = num_vertices(g_sub)
    for pat in fb.raw
        num_vertices(pat.pattern) > k && break
        has_embedding!(emb_ws, pat, g_sub) && return true
    end
    return false
end

function canonical_test_general!(
    canon_ws::CanonicalizationWorkspace,
    g_sub::ColoredMultigraph,
    r1::Vector{Int},
    k::Int,
    n_target::Int,
)::Tuple{Bool,Bool,Vector{Vector{Int}}}
    c, G = canonicalize_with_group!(canon_ws, g_sub)
    best_rank = -1
    best_v = 0
    for v in r1
        rk = canonical_rank(c, v)
        if rk > best_rank
            best_rank = rk
            best_v = v
        end
    end
    accepted = if has_trivial_automorphisms(c)
        best_v == k
    else
        orb = G.orbits
        orb[best_v] == orb[k]
    end
    gens_Y = Vector{Vector{Int}}()
    have_gens = false
    if accepted && k < n_target
        have_gens = true
        if !has_trivial_automorphisms(G)
            gens_Y = Vector{Int}[collect(Int, gen) for gen in generators(G)]
        end
    end
    return (accepted, have_gens, gens_Y)
end

function expand_node_general!(
    st::GeneralAugmentationState,
    plan::SimpleAugmentationPlan,
    k::Int,
    cur_edges::Int,
    gens_X::Vector{Vector{Int}},
    has_shard::Bool,
    shard_res::Int,
    shard_mod::Int,
    leaf_cb::CB,
)::Nothing where {CB}
    m = k - 1
    deg = st.deg
    colors = plan.colors
    ck = colors[k]
    avail = Int[]
    mandatory = Int[]
    for u in 1:m
        can_conn = plan.allowed[colors[u], ck] && deg[u] < plan.max_degree
        can_conn && push!(avail, u)
        if plan.min_degree > 0
            rem_cap = plan.future_allowed[k, colors[u]]
            if deg[u] + rem_cap < plan.min_degree
                if deg[u] + rem_cap == plan.min_degree - 1 && can_conn
                    push!(mandatory, u)
                else
                    return nothing
                end
            end
        end
    end
    d_lo = max(
        0, plan.min_edges_at[k] - cur_edges, plan.min_degree - plan.future_allowed[k, ck]
    )
    plan.connected_mode && k >= 2 && (d_lo = max(d_lo, 1))
    d_hi = min(plan.max_degree, plan.max_edges - cur_edges, length(avail))
    d_lo > d_hi && return nothing
    length(mandatory) > d_hi && return nothing
    if plan.min_girth >= 4 && length(mandatory) >= 2
        prefix = Int[mandatory[1]]
        for idx in 2:length(mandatory)
            u = mandatory[idx]
            girth_ok_general(st.adj, m, prefix, u, plan.min_girth) || return nothing
            push!(prefix, u)
        end
    end
    mand_set = Set{Int}(mandatory)
    opt = Int[u for u in avail if !(u in mand_set)]

    chosen = copy(mandatory)
    for target_d in max(d_lo, length(mandatory)):d_hi
        choose_subsets_general!(
            st,
            plan,
            k,
            target_d - length(mandatory),
            1,
            opt,
            chosen,
            target_d,
            cur_edges,
            gens_X,
            has_shard,
            shard_res,
            shard_mod,
            leaf_cb,
        )
    end
    return nothing
end

function choose_subsets_general!(
    st::GeneralAugmentationState,
    plan::SimpleAugmentationPlan,
    k::Int,
    need::Int,
    start_idx::Int,
    opt::Vector{Int},
    chosen::Vector{Int},
    target_d::Int,
    cur_edges::Int,
    gens_X::Vector{Vector{Int}},
    has_shard::Bool,
    shard_res::Int,
    shard_mod::Int,
    leaf_cb::CB,
)::Nothing where {CB}
    if need == 0
        is_orbit_min_subset_general(chosen, gens_X) || return nothing
        adj = st.adj
        deg = st.deg
        new_edges = cur_edges + target_d
        for u in chosen
            push!(adj[u], k)
            push!(adj[k], u)
            deg[u] += 1
        end
        deg[k] = target_d

        accepted = true
        gens_Y = Vector{Vector{Int}}()
        have_gens = false
        if plan.connectivity == Connected && !plan.connected_mode
            if count_components_general(adj, k) - 1 > plan.max_comp_merges[k]
                accepted = false
            end
        end
        if accepted
            r1 = Int[]
            if plan.connected_mode
                for v in 1:k
                    if v == k || is_connected_without_general(adj, k, v)
                        if deg[v] > target_d
                            accepted = false
                            break
                        elseif deg[v] == target_d
                            push!(r1, v)
                        end
                    end
                end
            else
                ck = plan.colors[k]
                for v in 1:k
                    plan.colors[v] == ck || continue
                    if deg[v] > target_d
                        accepted = false
                        break
                    elseif deg[v] == target_d
                        push!(r1, v)
                    end
                end
            end
            if accepted
                check_forb = needs_forbidden_general(plan.forbidden, k)
                if check_forb || length(r1) > 1
                    g_sub = colored_graph_from_adjacency_general(
                        adj, plan.colors[1:k], k, new_edges
                    )
                    if check_forb &&
                        has_forbidden_general!(st.emb_ws, plan.forbidden, g_sub)
                        accepted = false
                    end
                    if accepted && length(r1) > 1
                        accepted, have_gens, gens_Y = canonical_test_general!(
                            st.canon_ws, g_sub, r1, k, plan.n
                        )
                    end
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
                    g_leaf = colored_graph_from_adjacency_general(
                        adj, plan.colors, plan.n, new_edges
                    )
                    leaf_cb(st.canon_ws, g_leaf)
                else
                    if !have_gens
                        g_sub = colored_graph_from_adjacency_general(
                            adj, plan.colors[1:k], k, new_edges
                        )
                        G = automorphism_group!(st.canon_ws, g_sub)
                        if !has_trivial_automorphisms(G)
                            gens_Y = Vector{Int}[collect(Int, gen) for gen in generators(G)]
                        end
                    end
                    expand_node_general!(
                        st,
                        plan,
                        k + 1,
                        new_edges,
                        gens_Y,
                        has_shard,
                        shard_res,
                        shard_mod,
                        leaf_cb,
                    )
                end
            end
        end

        for u in chosen
            pop!(adj[u])
            deg[u] -= 1
        end
        empty!(adj[k])
        deg[k] = 0
        return nothing
    end
    length(opt) - start_idx + 1 < need && return nothing
    for idx in start_idx:(length(opt) - need + 1)
        u = opt[idx]
        if girth_ok_general(st.adj, k - 1, chosen, u, plan.min_girth)
            push!(chosen, u)
            choose_subsets_general!(
                st,
                plan,
                k,
                need - 1,
                idx + 1,
                opt,
                chosen,
                target_d,
                cur_edges,
                gens_X,
                has_shard,
                shard_res,
                shard_mod,
                leaf_cb,
            )
            pop!(chosen)
        end
    end
    return nothing
end

# --- Top-level SimpleGraphs execution (serial vs threaded strictly separated) ---

function run_simple_small_n!(
    plan::SimpleAugmentationPlan, has_shard::Bool, shard_res::Int, emit::F
)::Nothing where {F}
    if plan.n == 0
        if plan.min_edges <= 0 <= plan.max_edges && (!has_shard || shard_res == 0)
            emit(ColoredGraph(Int[], Tuple{Int,Int}[]))
        end
    elseif plan.n == 1
        if plan.min_edges <= 0 <= plan.max_edges &&
            plan.min_degree <= 0 <= plan.max_degree &&
            (!has_shard || shard_res == 0)
            emit(ColoredGraph(copy(plan.colors), Tuple{Int,Int}[]))
        end
    end
    return nothing
end

function run_simple_serial_core!(
    plan::SimpleAugmentationPlan,
    has_shard::Bool,
    shard_res::Int,
    shard_mod::Int,
    leaf_cb64::CB64,
    leaf_cb_gen::CBG,
    small_emit::SF,
    need_leaf_aut::Bool,
)::Nothing where {CB64,CBG,SF}
    if plan.n <= 1
        run_simple_small_n!(plan, has_shard, shard_res, small_emit)
        return nothing
    end
    if plan.n <= 64
        ws = AugmentationWorkspace64(plan.n, plan.forbidden)
        expand_node64!(
            ws,
            plan,
            2,
            0,
            UInt64(1),
            Vector{Vector{Int}}(),
            has_shard,
            shard_res,
            shard_mod,
            NoFrontierSink(),
            leaf_cb64,
            need_leaf_aut,
        )
    else
        st = GeneralAugmentationState(
            CanonicalizationWorkspace(),
            make_general_embed_ws(plan.forbidden),
            [Int[] for _ in 1:plan.n],
            zeros(Int, plan.n),
            0,
        )
        expand_node_general!(
            st,
            plan,
            2,
            0,
            Vector{Vector{Int}}(),
            has_shard,
            shard_res,
            shard_mod,
            leaf_cb_gen,
        )
    end
    return nothing
end

struct GeneralEmitCallback{F}
    f::F
end
@inline function (cb::GeneralEmitCallback)(
    ws::CanonicalizationWorkspace, g::ColoredGraph
)::Nothing
    cb.f(canonical_form(g, canonicalize!(ws, g)))
    return nothing
end

function foreach_simple_serial(
    f::F, p::SimpleGraphs, has_shard::Bool, shard_res::Int, shard_mod::Int
)::Nothing where {F}
    feasible, plan = build_simple_plan(p)
    feasible || return nothing
    run_simple_serial_core!(
        plan,
        has_shard,
        shard_res,
        shard_mod,
        EmitSimpleCallback(f),
        GeneralEmitCallback(f),
        f,
        false,
    )
    return nothing
end

struct NoopLeafCallback end
@inline function (::NoopLeafCallback)(
    ::AugmentationWorkspace64,
    ::SimpleAugmentationPlan,
    ::Int,
    ::Bool,
    ::Int,
    ::Vector{Vector{Int}},
)::Nothing
    return nothing
end

struct NoopSmallEmit end
@inline (::NoopSmallEmit)(::Any)::Nothing = nothing

function generate_simple_serial(
    p::SimpleGraphs, has_shard::Bool, shard_res::Int, shard_mod::Int
)::Vector{ColoredGraph}
    out = ColoredGraph[]
    foreach_simple_serial(PushGraph(out), p, has_shard, shard_res, shard_mod)
    return sort!(out)
end

function collect_frontier64(
    plan::SimpleAugmentationPlan,
    has_shard::Bool,
    shard_res::Int,
    shard_mod::Int,
    need_leaf_aut::Bool,
)::Vector{FrontierNode64}
    ws = AugmentationWorkspace64(plan.n, plan.forbidden)
    sink = FrontierCollector64(FrontierNode64[])
    expand_node64!(
        ws,
        plan,
        2,
        0,
        UInt64(1),
        Vector{Vector{Int}}(),
        has_shard,
        shard_res,
        shard_mod,
        sink,
        NoopLeafCallback(),
        need_leaf_aut,
    )
    return sink.nodes
end

function run_frontier_slice64!(
    plan::SimpleAugmentationPlan,
    nodes::Vector{FrontierNode64},
    lo::Int,
    hi::Int,
    leaf_cb::CB,
    need_leaf_aut::Bool,
)::Nothing where {CB}
    ws = AugmentationWorkspace64(plan.n, plan.forbidden)
    @inbounds for idx in lo:hi
        node = nodes[idx]
        k = node.k
        for v in 1:plan.n
            ws.adj[v] = v <= k ? node.adj[v] : UInt64(0)
            ws.deg[v] = v <= k ? node.deg[v] : 0
        end
        if k == plan.n
            leaf_cb(ws, plan, node.num_edges, node.has_aut, node.aut_order, node.gens)
        else
            expand_node64!(
                ws,
                plan,
                k + 1,
                node.num_edges,
                node.nc_mask,
                node.gens,
                false,
                0,
                1,
                NoFrontierSink(),
                leaf_cb,
                need_leaf_aut,
            )
        end
    end
    return nothing
end

function spawn_frontier_chunks!(run_slice!::F, total::Int)::Nothing where {F}
    total == 0 && return nothing
    nt = min(Base.Threads.nthreads(), total)
    if nt <= 1
        run_slice!(1, total)
        return nothing
    end
    tasks = Vector{Task}(undef, nt)
    for tid in 1:nt
        lo = div((tid - 1) * total, nt) + 1
        hi = div(tid * total, nt)
        tasks[tid] = Base.Threads.@spawn run_slice!(lo, hi)
    end
    for tid in 1:nt
        wait(tasks[tid])
    end
    return nothing
end

function collect_frontier_chunks!(
    run_bucket!::F, ::Type{G}, total::Int
)::Vector{G} where {F,G}
    total == 0 && return G[]
    nt = min(Base.Threads.nthreads(), total)
    buckets = [G[] for _ in 1:nt]
    if nt <= 1
        run_bucket!(buckets[1], 1, total)
        return sort!(buckets[1])
    end
    tasks = Vector{Task}(undef, nt)
    for tid in 1:nt
        lo = div((tid - 1) * total, nt) + 1
        hi = div(tid * total, nt)
        bucket = buckets[tid]
        tasks[tid] = Base.Threads.@spawn run_bucket!(bucket, lo, hi)
    end
    for tid in 1:nt
        wait(tasks[tid])
    end
    total_graphs = sum(length, buckets; init=0)
    out = Vector{G}(undef, total_graphs)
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

function run_frontier_threaded!(
    plan::SimpleAugmentationPlan, nodes::Vector{FrontierNode64}, cb::CB, need_leaf_aut::Bool
)::Nothing where {CB}
    return spawn_frontier_chunks!(length(nodes)) do lo, hi
        return run_frontier_slice64!(plan, nodes, lo, hi, cb, need_leaf_aut)
    end
end

struct MakeSimpleCollectCallback end
@inline (::MakeSimpleCollectCallback)(bucket::Vector{ColoredGraph}) =
    EmitSimpleCallback(PushGraph(bucket))

function collect_frontier_threaded!(
    ::Type{G},
    plan::SimpleAugmentationPlan,
    nodes::Vector{FrontierNode64},
    make_cb::MC,
    need_leaf_aut::Bool,
)::Vector{G} where {G,MC}
    return collect_frontier_chunks!(G, length(nodes)) do bucket, lo, hi
        return run_frontier_slice64!(plan, nodes, lo, hi, make_cb(bucket), need_leaf_aut)
    end
end

function foreach_simple_threaded(
    f::F, p::SimpleGraphs, has_shard::Bool, shard_res::Int, shard_mod::Int
)::Nothing where {F}
    feasible, plan = build_simple_plan(p)
    feasible || return nothing
    if plan.n <= 1 || plan.n > 64 || Base.Threads.nthreads() <= 1
        foreach_simple_serial(f, p, has_shard, shard_res, shard_mod)
        return nothing
    end
    nodes = collect_frontier64(plan, has_shard, shard_res, shard_mod, false)
    run_frontier_threaded!(plan, nodes, EmitSimpleCallback(f), false)
    return nothing
end

function generate_simple_threaded(
    p::SimpleGraphs, has_shard::Bool, shard_res::Int, shard_mod::Int
)::Vector{ColoredGraph}
    feasible, plan = build_simple_plan(p)
    feasible || return ColoredGraph[]
    if plan.n <= 1 || plan.n > 64 || Base.Threads.nthreads() <= 1
        return generate_simple_serial(p, has_shard, shard_res, shard_mod)
    end
    nodes = collect_frontier64(plan, has_shard, shard_res, shard_mod, false)
    return collect_frontier_threaded!(
        ColoredGraph, plan, nodes, MakeSimpleCollectCallback(), false
    )
end

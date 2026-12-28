# --- Stage 2: Multigraphs decoration modulo Aut(G_simple) ---

struct MultigraphPlan
    n::Int
    colors::Vector{Int}
    allowed::BitMatrix
    min_edges::Int
    max_edges::Int
    max_multiplicity::Int
    allow_loops::Bool
    min_degree::Int
    max_degree::Int
    connectivity::Connectivity
    loop_eligible::Vector{Bool}
    simple_problem::SimpleGraphs{BitMatrix}
end

function build_multigraph_plan(p::Multigraphs)::Tuple{Bool,MultigraphPlan}
    n = p.n
    sorted_colors = sort(p.colors)
    num_colors = isempty(sorted_colors) ? 0 : sorted_colors[end]
    allowed = p.allowed isa AllPairs ? trues(num_colors, num_colors) : copy(p.allowed)
    loop_eligible = Bool[
        p.allow_loops && allowed[sorted_colors[v], sorted_colors[v]] for v in 1:n
    ]
    num_loop_verts = count(loop_eligible)
    mult_cap = p.max_multiplicity
    max_loop_edges = mult_cap * num_loop_edges_cap(num_loop_verts)
    simple_min_edges = max(0, cld(p.min_edges - max_loop_edges, mult_cap))
    if p.connectivity == Connected && n >= 2
        simple_min_edges = max(simple_min_edges, n - 1)
    end
    simple_max_edges = min(p.max_edges, div(n * max(0, n - 1), 2))
    loop_deg_cap = num_loop_verts > 0 ? 2 * mult_cap : 0
    simple_min_degree = max(0, cld(p.min_degree - loop_deg_cap, mult_cap))
    simple_max_degree = min(p.max_degree, max(0, n - 1))

    feasible =
        p.min_edges <= p.max_edges &&
        p.min_degree <= p.max_degree &&
        simple_min_edges <= simple_max_edges &&
        simple_min_degree <= simple_max_degree

    simple_p = SimpleGraphs{BitMatrix}(
        n,
        sorted_colors,
        allowed,
        simple_min_edges,
        simple_max_edges,
        simple_min_degree,
        simple_max_degree,
        3,
        p.connectivity,
    )
    mplan = MultigraphPlan(
        n,
        sorted_colors,
        allowed,
        p.min_edges,
        p.max_edges,
        mult_cap,
        p.allow_loops,
        p.min_degree,
        p.max_degree,
        p.connectivity,
        loop_eligible,
        simple_p,
    )
    return (feasible, mplan)
end

@inline num_loop_edges_cap(num_loop_verts::Int)::Int = num_loop_verts

function colored_multigraph_from_slots(
    n::Int,
    colors::Vector{Int},
    edge_u::Vector{Int},
    edge_v::Vector{Int},
    loop_verts::Vector{Int},
    slot_vals::Vector{Int},
    total_edges::Int,
)::ColoredGraph
    m = length(edge_u)
    l = length(loop_verts)
    row_counts = zeros(Int, n)
    @inbounds for i in 1:m
        row_counts[edge_u[i]] += 1
    end
    @inbounds for j in 1:l
        slot_vals[m + j] > 0 && (row_counts[loop_verts[j]] += 1)
    end
    offsets = Vector{Int}(undef, n + 1)
    offsets[1] = 1
    @inbounds for v in 1:n
        offsets[v + 1] = offsets[v] + row_counts[v]
    end
    distinct = offsets[n + 1] - 1
    targets = Vector{Int}(undef, distinct)
    edge_colors = ones(Int, distinct)
    multiplicities = Vector{Int}(undef, distinct)
    cursor = copy(view(offsets, 1:n))
    # Loops (v, v) always have target == v < all non-loop targets u < v, so write them first!
    @inbounds for j in 1:l
        val = slot_vals[m + j]
        val > 0 || continue
        v = loop_verts[j]
        pos = cursor[v]
        targets[pos] = v
        multiplicities[pos] = val
        cursor[v] = pos + 1
    end
    # Edges (edge_u[i], edge_v[i]) are already ordered by increasing (u, v).
    @inbounds for i in 1:m
        u = edge_u[i]
        pos = cursor[u]
        targets[pos] = edge_v[i]
        multiplicities[pos] = slot_vals[i]
        cursor[u] = pos + 1
    end
    return ColoredGraph(
        copy(colors), offsets, targets, edge_colors, multiplicities, total_edges
    )
end

function is_lex_min_decoration(
    vals::Vector{Int}, n_active::Int, slot_gens::Vector{Vector{Int}}
)::Bool
    isempty(slot_gens) && return true
    buf = Vector{Int}(undef, n_active)
    @inbounds for g in slot_gens
        for i in 1:n_active
            buf[g[i]] = vals[i]
        end
        for i in 1:n_active
            bi = buf[i]
            vi = vals[i]
            bi != vi && (bi < vi && return false; break)
        end
    end
    start = vals[1:n_active]
    queue = Vector{Vector{Int}}([start])
    seen = Set{Vector{Int}}([start])
    head = 1
    while head <= length(queue)
        cur = queue[head]
        head += 1
        @inbounds for g in slot_gens
            for i in 1:n_active
                buf[g[i]] = cur[i]
            end
            for i in 1:n_active
                bi = buf[i]
                vi = start[i]
                bi != vi && (bi < vi && return false; break)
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

function decorate_simple_skeleton!(
    canon_ws::CanonicalizationWorkspace,
    mplan::MultigraphPlan,
    edge_u::Vector{Int},
    edge_v::Vector{Int},
    simple_deg::Vector{Int},
    v_gens::Vector{Vector{Int}},
    emit_graph::F,
    canonicalize_output::Bool,
)::Nothing where {F}
    n = mplan.n
    m = length(edge_u)
    colors = mplan.colors
    mult_cap = mplan.max_multiplicity
    min_e = mplan.min_edges
    max_e = mplan.max_edges
    min_d = mplan.min_degree
    max_d = mplan.max_degree

    # Partition loop-eligible vertices into active (non-isolated) and isolated (symmetric within color).
    active_loops = Int[]
    iso_loops = Int[]
    @inbounds for v in 1:n
        mplan.loop_eligible[v] || continue
        if simple_deg[v] > 0
            push!(active_loops, v)
        else
            push!(iso_loops, v)
        end
    end
    loop_verts = vcat(active_loops, iso_loops)
    n_active_loops = length(active_loops)
    n_iso_loops = length(iso_loops)
    n_active = m + n_active_loops
    total_slots = m + length(loop_verts)

    # Check immediate degree / edge feasibility on this skeleton.
    @inbounds for v in 1:n
        simple_deg[v] > max_d && return nothing
        max_v_deg = simple_deg[v] * mult_cap + (mplan.loop_eligible[v] ? 2 * mult_cap : 0)
        max_v_deg < min_d && return nothing
    end
    max_total_edges = m * mult_cap + length(loop_verts) * mult_cap
    (m > max_e || max_total_edges < min_e) && return nothing

    # Build induced slot permutations on 1:n_active (zero cost when v_gens is empty!).
    slot_gens = Vector{Vector{Int}}()
    trans_prev = zeros(Int, total_slots)
    if !isempty(v_gens) && n_active > 0
        edge_lookup = Dict{Tuple{Int,Int},Int}()
        sizehint!(edge_lookup, m)
        @inbounds for i in 1:m
            edge_lookup[(edge_u[i], edge_v[i])] = i
        end
        loop_lookup = zeros(Int, n)
        @inbounds for j in 1:n_active_loops
            loop_lookup[active_loops[j]] = m + j
        end
        for g in v_gens
            sg = Vector{Int}(undef, n_active)
            is_id = true
            @inbounds for i in 1:m
                gu = g[edge_u[i]]
                gv = g[edge_v[i]]
                key = gu < gv ? (gu, gv) : (gv, gu)
                img = edge_lookup[key]
                sg[i] = img
                img != i && (is_id = false)
            end
            @inbounds for j in 1:n_active_loops
                img = loop_lookup[g[active_loops[j]]]
                sg[m + j] = img
                img != m + j && (is_id = false)
            end
            is_id && continue
            push!(slot_gens, sg)
            # Detect pure transpositions (a, b) with a < b for instant backtracking pruning.
            moved_a = 0
            moved_b = 0
            moved_count = 0
            @inbounds for i in 1:n_active
                if sg[i] != i
                    moved_count += 1
                    if moved_count == 1
                        moved_a = i
                    elseif moved_count == 2
                        moved_b = i
                    end
                end
            end
            if moved_count == 2 && sg[moved_a] == moved_b && sg[moved_b] == moved_a
                if trans_prev[moved_b] == 0 || moved_a > trans_prev[moved_b]
                    trans_prev[moved_b] = moved_a
                end
            end
        end
    end
    # Isolated loop vertices of identical color are completely symmetric: enforce non-decreasing!
    @inbounds for idx in 2:n_iso_loops
        v_prev = iso_loops[idx - 1]
        v_cur = iso_loops[idx]
        if colors[v_prev] == colors[v_cur]
            trans_prev[n_active + idx] = n_active + idx - 1
        end
    end

    # Precompute suffix edge and vertex-degree capacities for tight backtracking pruning.
    rem_edges_cap = zeros(Int, total_slots + 1)
    rem_deg_cap = zeros(Int, total_slots + 1, n)
    @inbounds for idx in total_slots:-1:1
        for v in 1:n
            rem_deg_cap[idx, v] = rem_deg_cap[idx + 1, v]
        end
        if idx <= m
            extra = mult_cap - 1
            rem_edges_cap[idx] = rem_edges_cap[idx + 1] + extra
            rem_deg_cap[idx, edge_u[idx]] += extra
            rem_deg_cap[idx, edge_v[idx]] += extra
        else
            rem_edges_cap[idx] = rem_edges_cap[idx + 1] + mult_cap
            rem_deg_cap[idx, loop_verts[idx - m]] += 2 * mult_cap
        end
    end

    cur_deg = copy(simple_deg)
    slot_vals = zeros(Int, total_slots)
    backtrack_multigraph_slots!(
        canon_ws,
        mplan,
        1,
        m,
        n_active,
        total_slots,
        m,
        edge_u,
        edge_v,
        loop_verts,
        cur_deg,
        slot_vals,
        rem_edges_cap,
        rem_deg_cap,
        trans_prev,
        slot_gens,
        emit_graph,
        canonicalize_output,
    )
    return nothing
end

function backtrack_multigraph_slots!(
    canon_ws::CanonicalizationWorkspace,
    mplan::MultigraphPlan,
    idx::Int,
    m::Int,
    n_active::Int,
    total_slots::Int,
    cur_edges::Int,
    edge_u::Vector{Int},
    edge_v::Vector{Int},
    loop_verts::Vector{Int},
    cur_deg::Vector{Int},
    slot_vals::Vector{Int},
    rem_edges_cap::Vector{Int},
    rem_deg_cap::Matrix{Int},
    trans_prev::Vector{Int},
    slot_gens::Vector{Vector{Int}},
    emit_graph::F,
    canonicalize_output::Bool,
)::Nothing where {F}
    if idx > total_slots
        mplan.min_edges <= cur_edges <= mplan.max_edges || return nothing
        is_lex_min_decoration(slot_vals, n_active, slot_gens) || return nothing
        g = colored_multigraph_from_slots(
            mplan.n, mplan.colors, edge_u, edge_v, loop_verts, slot_vals, cur_edges
        )
        if canonicalize_output
            emit_graph(canonical_form(g, canonicalize!(canon_ws, g)))
        else
            emit_graph(g)
        end
        return nothing
    end

    min_e = mplan.min_edges
    max_e = mplan.max_edges
    min_d = mplan.min_degree
    max_d = mplan.max_degree
    mult_cap = mplan.max_multiplicity
    rem_e_after = @inbounds rem_edges_cap[idx + 1]
    prev_slot = @inbounds trans_prev[idx]

    if idx <= m
        u = @inbounds edge_u[idx]
        v = @inbounds edge_v[idx]
        du = @inbounds cur_deg[u]
        dv = @inbounds cur_deg[v]
        rem_u = @inbounds rem_deg_cap[idx + 1, u]
        rem_v = @inbounds rem_deg_cap[idx + 1, v]
        lo = max(
            1,
            min_e - cur_edges - rem_e_after + 1,
            min_d - du - rem_u + 1,
            min_d - dv - rem_v + 1,
        )
        if prev_slot > 0
            lo = max(lo, @inbounds slot_vals[prev_slot])
        end
        hi = min(mult_cap, max_e - cur_edges + 1, max_d - du + 1, max_d - dv + 1)
        @inbounds for val in lo:hi
            delta = val - 1
            slot_vals[idx] = val
            cur_deg[u] = du + delta
            cur_deg[v] = dv + delta
            backtrack_multigraph_slots!(
                canon_ws,
                mplan,
                idx + 1,
                m,
                n_active,
                total_slots,
                cur_edges + delta,
                edge_u,
                edge_v,
                loop_verts,
                cur_deg,
                slot_vals,
                rem_edges_cap,
                rem_deg_cap,
                trans_prev,
                slot_gens,
                emit_graph,
                canonicalize_output,
            )
        end
        @inbounds begin
            cur_deg[u] = du
            cur_deg[v] = dv
        end
    else
        w = @inbounds loop_verts[idx - m]
        dw = @inbounds cur_deg[w]
        rem_w = @inbounds rem_deg_cap[idx + 1, w]
        lo = max(0, min_e - cur_edges - rem_e_after, cld(max(0, min_d - dw - rem_w), 2))
        if prev_slot > 0
            lo = max(lo, @inbounds slot_vals[prev_slot])
        end
        hi = min(mult_cap, max_e - cur_edges, div(max_d - dw, 2))
        @inbounds for val in lo:hi
            slot_vals[idx] = val
            cur_deg[w] = dw + 2 * val
            backtrack_multigraph_slots!(
                canon_ws,
                mplan,
                idx + 1,
                m,
                n_active,
                total_slots,
                cur_edges + val,
                edge_u,
                edge_v,
                loop_verts,
                cur_deg,
                slot_vals,
                rem_edges_cap,
                rem_deg_cap,
                trans_prev,
                slot_gens,
                emit_graph,
                canonicalize_output,
            )
        end
        @inbounds cur_deg[w] = dw
    end
    return nothing
end

# Leaf callbacks connecting Stage 1 (SimpleGraphs CCP) to Stage 2 (Multigraphs decoration).

struct MultigraphLeafCallback64{F}
    mplan::MultigraphPlan
    emit::F
    canonicalize_output::Bool
end

function (cb::MultigraphLeafCallback64)(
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
        ord = packed_canonicalize_and_automorphisms64!(ws, n, plan.colors, false, true)
        extract_generators_from_workspace64(ws, n, ord)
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
    decorate_simple_skeleton!(
        ws.canon_ws,
        cb.mplan,
        edge_u,
        edge_v,
        simple_deg,
        v_gens,
        cb.emit,
        cb.canonicalize_output,
    )
    return nothing
end

struct GeneralMultigraphLeafCallback{F}
    mplan::MultigraphPlan
    emit::F
    canonicalize_output::Bool
end

function (cb::GeneralMultigraphLeafCallback)(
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
    decorate_simple_skeleton!(
        canon_ws,
        cb.mplan,
        edge_u,
        edge_v,
        simple_deg,
        v_gens,
        cb.emit,
        cb.canonicalize_output,
    )
    return nothing
end

function decorate_small_multigraph!(
    mplan::MultigraphPlan,
    has_shard::Bool,
    shard_res::Int,
    emit::F,
    canonicalize_output::Bool,
)::Nothing where {F}
    (!has_shard || shard_res == 0) || return nothing
    if mplan.n == 0
        if mplan.min_edges <= 0 <= mplan.max_edges
            emit(ColoredGraph(Int[], Tuple{Int,Int}[]))
        end
    elseif mplan.n == 1
        ws = CanonicalizationWorkspace()
        decorate_simple_skeleton!(
            ws, mplan, Int[], Int[], [0], Vector{Vector{Int}}(), emit, canonicalize_output
        )
    end
    return nothing
end

function foreach_multigraph_serial(
    f::F, p::Multigraphs, has_shard::Bool, shard_res::Int, shard_mod::Int
)::Nothing where {F}
    mfeasible, mplan = build_multigraph_plan(p)
    mfeasible || return nothing
    if mplan.n <= 1
        decorate_small_multigraph!(mplan, has_shard, shard_res, f, true)
        return nothing
    end
    sfeasible, splan = build_simple_plan(mplan.simple_problem)
    sfeasible || return nothing
    run_simple_serial_core!(
        splan,
        has_shard,
        shard_res,
        shard_mod,
        MultigraphLeafCallback64(mplan, f, true),
        GeneralMultigraphLeafCallback(mplan, f, true),
        NoopSmallEmit(),
        true,
    )
    return nothing
end

struct PushGraph
    out::Vector{ColoredGraph}
end
@inline function (p::PushGraph)(g::ColoredGraph)::Nothing
    push!(p.out, g)
    return nothing
end

function generate_multigraph_serial(
    p::Multigraphs, has_shard::Bool, shard_res::Int, shard_mod::Int
)::Vector{ColoredGraph}
    out = ColoredGraph[]
    mfeasible, mplan = build_multigraph_plan(p)
    mfeasible || return out
    if mplan.n <= 1
        decorate_small_multigraph!(mplan, has_shard, shard_res, PushGraph(out), true)
        return sort!(out)
    end
    sfeasible, splan = build_simple_plan(mplan.simple_problem)
    sfeasible || return out
    run_simple_serial_core!(
        splan,
        has_shard,
        shard_res,
        shard_mod,
        MultigraphLeafCallback64(mplan, PushGraph(out), true),
        GeneralMultigraphLeafCallback(mplan, PushGraph(out), true),
        NoopSmallEmit(),
        true,
    )
    return sort!(out)
end

function foreach_multigraph_threaded(
    f::F, p::Multigraphs, has_shard::Bool, shard_res::Int, shard_mod::Int
)::Nothing where {F}
    mfeasible, mplan = build_multigraph_plan(p)
    mfeasible || return nothing
    if mplan.n <= 1 || mplan.n > 64 || Base.Threads.nthreads() <= 1
        foreach_multigraph_serial(f, p, has_shard, shard_res, shard_mod)
        return nothing
    end
    sfeasible, splan = build_simple_plan(mplan.simple_problem)
    sfeasible || return nothing
    nodes = collect_frontier64(splan, has_shard, shard_res, shard_mod, true)
    run_frontier_threaded!(splan, nodes, MultigraphLeafCallback64(mplan, f, true), true)
    return nothing
end

struct MakeMultigraphCollectCallback
    mplan::MultigraphPlan
end
@inline (m::MakeMultigraphCollectCallback)(bucket::Vector{ColoredGraph}) =
    MultigraphLeafCallback64(m.mplan, PushGraph(bucket), true)

function generate_multigraph_threaded(
    p::Multigraphs, has_shard::Bool, shard_res::Int, shard_mod::Int
)::Vector{ColoredGraph}
    mfeasible, mplan = build_multigraph_plan(p)
    mfeasible || return ColoredGraph[]
    if mplan.n <= 1 || mplan.n > 64 || Base.Threads.nthreads() <= 1
        return generate_multigraph_serial(p, has_shard, shard_res, shard_mod)
    end
    sfeasible, splan = build_simple_plan(mplan.simple_problem)
    sfeasible || return ColoredGraph[]
    nodes = collect_frontier64(splan, has_shard, shard_res, shard_mod, true)
    return collect_frontier_threaded!(
        splan, nodes, MakeMultigraphCollectCallback(mplan), true
    )
end

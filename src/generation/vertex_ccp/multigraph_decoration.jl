# --- Stage 2: Multigraphs decoration modulo Aut(G_simple) ---

struct MultigraphPlan
    n::Int
    colors::Vector{Int}
    min_edges::Int
    max_edges::Int
    max_multiplicity::Int
    min_degree::Int
    max_degree::Int
    loop_eligible::Vector{Bool}
    simple_problem::SimpleGraphs{BitMatrix,NoForbidden}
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
    simple_min_edges = max(0, cld(p.min_edges - mult_cap * num_loop_verts, mult_cap))
    p.connectivity == Connected &&
        n >= 2 &&
        (simple_min_edges = max(simple_min_edges, n - 1))
    simple_max_edges = min(p.max_edges, div(n * max(0, n - 1), 2))
    loop_deg_cap = num_loop_verts > 0 ? 2 * mult_cap : 0
    simple_min_degree = max(0, cld(p.min_degree - loop_deg_cap, mult_cap))
    simple_max_degree = min(p.max_degree, max(0, n - 1))

    feasible =
        p.min_edges <= p.max_edges &&
        p.min_degree <= p.max_degree &&
        simple_min_edges <= simple_max_edges &&
        simple_min_degree <= simple_max_degree

    simple_p = SimpleGraphs(
        n;
        colors=sorted_colors,
        allowed=allowed,
        edges=feasible ? (simple_min_edges:simple_max_edges) : (0:0),
        min_degree=feasible ? simple_min_degree : 0,
        max_degree=feasible ? simple_max_degree : 0,
        connectivity=p.connectivity,
    )
    mplan = MultigraphPlan(
        n,
        sorted_colors,
        p.min_edges,
        p.max_edges,
        mult_cap,
        p.min_degree,
        p.max_degree,
        loop_eligible,
        simple_p,
    )
    return (feasible, mplan)
end

function colored_multigraph_from_slots(
    n::Int,
    colors::Vector{Int},
    edge_u::Vector{Int},
    edge_v::Vector{Int},
    loop_verts::Vector{Int},
    slot_vals::Vector{Int},
    total_edges::Int,
)::ColoredGraph
    m, l = length(edge_u), length(loop_verts)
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
    multiplicities = Vector{Int}(undef, distinct)
    cursor = copy(view(offsets, 1:n))
    # Loops (v, v) have target v < all non-loop targets u < v, so write them first.
    @inbounds for j in 1:l
        val = slot_vals[m + j]
        val > 0 || continue
        v = loop_verts[j]
        pos = cursor[v]
        targets[pos] = v
        multiplicities[pos] = val
        cursor[v] = pos + 1
    end
    @inbounds for i in 1:m
        u = edge_u[i]
        pos = cursor[u]
        targets[pos] = edge_v[i]
        multiplicities[pos] = slot_vals[i]
        cursor[u] = pos + 1
    end
    return ColoredGraph(
        copy(colors), offsets, targets, ones(Int, distinct), multiplicities, total_edges
    )
end

struct MultigraphSlotState{W,G,F}
    canon_ws::CanonicalizationWorkspace
    lex_ws::W
    grp::G
    mplan::MultigraphPlan
    m::Int
    n_active::Int
    total_slots::Int
    edge_u::Vector{Int}
    edge_v::Vector{Int}
    loop_verts::Vector{Int}
    cur_deg::Vector{Int}
    slot_vals::Vector{Int}
    rem_edges_cap::Vector{Int}
    rem_deg_cap::Matrix{Int}
    emit_graph::F
end

function backtrack_multigraph_slots!(
    st::MultigraphSlotState, idx::Int, cur_edges::Int
)::Nothing
    mplan = st.mplan
    if idx > st.total_slots
        mplan.min_edges <= cur_edges <= mplan.max_edges || return nothing
        g = colored_multigraph_from_slots(
            mplan.n,
            mplan.colors,
            st.edge_u,
            st.edge_v,
            st.loop_verts,
            st.slot_vals,
            cur_edges,
        )
        st.emit_graph(canonical_form(g, canonicalize!(st.canon_ws, g)))
        return nothing
    end

    min_e, max_e = mplan.min_edges, mplan.max_edges
    min_d, max_d = mplan.min_degree, mplan.max_degree
    mult_cap = mplan.max_multiplicity
    rem_e_after = @inbounds st.rem_edges_cap[idx + 1]
    cur_deg, slot_vals = st.cur_deg, st.slot_vals
    grp, lex_ws = st.grp, st.lex_ws
    m, n_active = st.m, st.n_active

    if idx <= m
        u, v = @inbounds(st.edge_u[idx]), @inbounds(st.edge_v[idx])
        du, dv = @inbounds(cur_deg[u]), @inbounds(cur_deg[v])
        rem_u = @inbounds st.rem_deg_cap[idx + 1, u]
        rem_v = @inbounds st.rem_deg_cap[idx + 1, v]
        lo = max(
            1,
            min_e - cur_edges - rem_e_after + 1,
            min_d - du - rem_u + 1,
            min_d - dv - rem_v + 1,
        )
        lo = decoration_slot_lower_bound(grp, slot_vals, idx, lo)
        hi = min(mult_cap, max_e - cur_edges + 1, max_d - du + 1, max_d - dv + 1)
        @inbounds for val in lo:hi
            slot_vals[idx] = val
            if is_lex_min_prefix!(lex_ws, grp, slot_vals, idx, false)
                delta = val - 1
                cur_deg[u] = du + delta
                cur_deg[v] = dv + delta
                backtrack_multigraph_slots!(st, idx + 1, cur_edges + delta)
            end
        end
        @inbounds (cur_deg[u]=du; cur_deg[v]=dv)
    else
        w = @inbounds st.loop_verts[idx - m]
        dw = @inbounds cur_deg[w]
        rem_w = @inbounds st.rem_deg_cap[idx + 1, w]
        lo = max(0, min_e - cur_edges - rem_e_after, cld(max(0, min_d - dw - rem_w), 2))
        if idx <= n_active
            lo = decoration_slot_lower_bound(grp, slot_vals, idx, lo)
        elseif idx > n_active + 1 &&
            @inbounds(mplan.colors[w] == mplan.colors[st.loop_verts[idx - m - 1]])
            lo = max(lo, @inbounds(slot_vals[idx - 1]))
        end
        hi = min(mult_cap, max_e - cur_edges, div(max_d - dw, 2))
        @inbounds for val in lo:hi
            slot_vals[idx] = val
            if idx > n_active || is_lex_min_prefix!(lex_ws, grp, slot_vals, idx, false)
                cur_deg[w] = dw + 2 * val
                backtrack_multigraph_slots!(st, idx + 1, cur_edges + val)
            end
        end
        @inbounds cur_deg[w] = dw
    end
    return nothing
end

function decorate_skeleton!(
    canon_ws::CanonicalizationWorkspace,
    mplan::MultigraphPlan,
    edge_u::Vector{Int},
    edge_v::Vector{Int},
    simple_deg::Vector{Int},
    v_gens::Vector{Vector{Int}},
    emit_graph::F,
)::Nothing where {F}
    n, m = mplan.n, length(edge_u)
    mult_cap = mplan.max_multiplicity
    active_loops, iso_loops = Int[], Int[]
    @inbounds for v in 1:n
        mplan.loop_eligible[v] || continue
        push!(simple_deg[v] > 0 ? active_loops : iso_loops, v)
    end
    loop_verts = vcat(active_loops, iso_loops)
    n_active, total_slots = m + length(active_loops), m + length(loop_verts)

    @inbounds for v in 1:n
        simple_deg[v] > mplan.max_degree && return nothing
        max_v_deg = simple_deg[v] * mult_cap + (mplan.loop_eligible[v] ? 2 * mult_cap : 0)
        max_v_deg < mplan.min_degree && return nothing
    end
    (m > mplan.max_edges || total_slots * mult_cap < mplan.min_edges) && return nothing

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

    cur_deg = Int[simple_deg[v] for v in 1:n]
    slot_gens = induced_slot_generators(n, edge_u, edge_v, v_gens; active_loops)
    with_decoration_group(n_active, slot_gens, 0) do lex_ws, grp
        st = MultigraphSlotState(
            canon_ws,
            lex_ws,
            grp,
            mplan,
            m,
            n_active,
            total_slots,
            edge_u,
            edge_v,
            loop_verts,
            cur_deg,
            zeros(Int, total_slots),
            rem_edges_cap,
            rem_deg_cap,
            emit_graph,
        )
        return backtrack_multigraph_slots!(st, 1, m)
    end
    return nothing
end

function emit_small_decorated!(
    mplan::MultigraphPlan, has_shard::Bool, shard_res::Int, emit::F
)::Nothing where {F}
    (!has_shard || shard_res == 0) || return nothing
    if mplan.n == 0
        if mplan.min_edges <= 0 <= mplan.max_edges &&
            mplan.min_degree <= 0 <= mplan.max_degree
            emit(ColoredGraph(Int[], Tuple{Int,Int}[]))
        end
    elseif mplan.n == 1
        ws = CanonicalizationWorkspace()
        decorate_skeleton!(ws, mplan, Int[], Int[], [0], Vector{Vector{Int}}(), emit)
    end
    return nothing
end

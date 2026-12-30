# --- Stabilizer-chain canonical edge-decoration engine ---

struct TrivialDecorationGroup end
struct TrivialDecorationWorkspace end

const SMALL_DECORATION_GROUP_LIMIT = 32

struct SmallDecorationGroup
    perms::Vector{Vector{Int}}
end

struct SmallDecorationWorkspace
    cmap::Vector{Int}
    assigned_colors::Vector{Int}
end

function SmallDecorationWorkspace(n_slots::Int, max_colors::Int)
    cap_c = max(0, max_colors)
    return SmallDecorationWorkspace(
        zeros(Int, cap_c), Vector{Int}(undef, cap_c > 0 ? max(1, n_slots) : 0)
    )
end

function try_small_decoration_group(
    n_slots::Int, slot_gens::Vector{Vector{Int}}
)::Tuple{Bool,Vector{Vector{Int}}}
    elems = Vector{Vector{Int}}([collect(1:n_slots)])
    head = 1
    while head <= length(elems)
        cur = @inbounds elems[head]
        head += 1
        for g in slot_gens
            nxt = Vector{Int}(undef, n_slots)
            @inbounds for i in 1:n_slots
                nxt[i] = g[cur[i]]
            end
            found = false
            @inbounds for e in elems
                e == nxt && (found=true; break)
            end
            if !found
                length(elems) >= SMALL_DECORATION_GROUP_LIMIT &&
                    return (false, Vector{Vector{Int}}())
                push!(elems, nxt)
            end
        end
    end
    popfirst!(elems)
    return (true, elems)
end

@inline decoration_slot_lower_bound(
    ::SmallDecorationGroup, ::Vector{Int}, ::Int, min_val::Int
)::Int = min_val

function is_lex_min_prefix_small!(
    ws::SmallDecorationWorkspace,
    grp::SmallDecorationGroup,
    vals::Vector{Int},
    k::Int,
    ::Val{CS},
)::Bool where {CS}
    cmap, assigned = ws.cmap, ws.assigned_colors
    @inbounds for g in grp.perms
        next_c = 1
        top = 0
        smaller = false
        for pos in 1:k
            q = g[pos]
            q > k && break
            raw_c = vals[q]
            if CS
                mc = cmap[raw_c]
                if iszero(mc)
                    mc = next_c
                    cmap[raw_c] = mc
                    next_c += 1
                    top += 1
                    assigned[top] = raw_c
                end
            else
                mc = raw_c
            end
            vp = vals[pos]
            if mc < vp
                smaller = true
                break
            elseif mc > vp
                break
            end
        end
        if CS
            for i in 1:top
                cmap[assigned[i]] = 0
            end
        end
        smaller && return false
    end
    return true
end

@inline function is_lex_min_prefix!(
    ws::SmallDecorationWorkspace,
    grp::SmallDecorationGroup,
    vals::Vector{Int},
    k::Int,
    color_sym::Bool,
)::Bool
    k <= 0 && return true
    return if color_sym
        is_lex_min_prefix_small!(ws, grp, vals, k, Val(true))
    else
        is_lex_min_prefix_small!(ws, grp, vals, k, Val(false))
    end
end

# Shared CSR prefix-sum helper for graph builders and lower-bound tables.
function build_csr_offsets(row_counts::Vector{Int})::Vector{Int}
    n = length(row_counts)
    offsets = Vector{Int}(undef, n + 1)
    @inbounds offsets[1] = 1
    @inbounds for v in 1:n
        offsets[v + 1] = offsets[v] + row_counts[v]
    end
    return offsets
end

struct StabilizerDecorationGroup
    n_slots::Int
    is_trivial::Bool
    G::PermutationBSGS
    orb_lower_offsets::Vector{Int}
    orb_lower_bases::Vector{Int}
end

function build_stabilizer_decoration_group(
    n_slots::Int, slot_gens::Vector{Vector{Int}}
)::StabilizerDecorationGroup
    if n_slots <= 0 || isempty(slot_gens)
        return StabilizerDecorationGroup(
            n_slots,
            true,
            bsgs_trivial(max(0, n_slots), false, false),
            ones(Int, max(0, n_slots) + 1),
            Int[],
        )
    end
    G_raw = bsgs(n_slots, slot_gens)
    if has_trivial_automorphisms(G_raw)
        return StabilizerDecorationGroup(
            n_slots, true, G_raw, ones(Int, n_slots + 1), Int[]
        )
    end
    G = bsgs_rebase_increasing(G_raw)

    L = length(G.base)
    counts = zeros(Int, n_slots)
    @inbounds for lvl in 1:L
        b = Int(G.base[lvl])
        for idx in G.orbit_offsets[lvl]:(G.orbit_offsets[lvl + 1] - 1)
            t = Int(G.orbit_pts[idx])
            t > b && (counts[t] += 1)
        end
    end
    orb_lower_offsets = build_csr_offsets(counts)
    orb_lower_bases = Vector{Int}(undef, @inbounds(orb_lower_offsets[n_slots + 1]) - 1)
    cursor = copy(view(orb_lower_offsets, 1:n_slots))
    @inbounds for lvl in 1:L
        b = Int(G.base[lvl])
        for idx in G.orbit_offsets[lvl]:(G.orbit_offsets[lvl + 1] - 1)
            t = Int(G.orbit_pts[idx])
            if t > b
                orb_lower_bases[cursor[t]] = b
                cursor[t] += 1
            end
        end
    end
    return StabilizerDecorationGroup(n_slots, false, G, orb_lower_offsets, orb_lower_bases)
end

@inline decoration_slot_lower_bound(
    ::TrivialDecorationGroup, ::Vector{Int}, ::Int, min_val::Int
)::Int = min_val

@inline function decoration_slot_lower_bound(
    grp::StabilizerDecorationGroup, vals::Vector{Int}, idx::Int, min_val::Int
)::Int
    grp.is_trivial && return min_val
    lo = min_val
    @inbounds for pos in grp.orb_lower_offsets[idx]:(grp.orb_lower_offsets[idx + 1] - 1)
        vb = vals[grp.orb_lower_bases[pos]]
        vb > lo && (lo = vb)
    end
    return lo
end

const MAX_PREFIX_STABILIZERS = 64

mutable struct DecorationLexWorkspace
    perm_stack::Vector{Vector{Int32}}
    tmp_perm::Vector{Int32}
    ties_stack::Vector{Vector{Int}}
    skip_stamp::Vector{Vector{Int}}
    skip_stamp_val::Vector{Int}
    bfs_queue::Vector{Int}
    stab_buf::Matrix{Int32}
    stab_count::Int
    local_stab::Vector{Vector{Int}}
    cmap::Vector{Int}
    assigned_colors::Vector{Int}
end

function DecorationLexWorkspace(n_slots::Int, max_levels::Int, max_colors::Int)
    cap_n, cap_l, cap_c = max(1, n_slots), max(1, max_levels), max(0, max_colors)
    return DecorationLexWorkspace(
        [Vector{Int32}(undef, cap_n) for _ in 1:(cap_l + 1)],
        Vector{Int32}(undef, cap_n),
        [Int[] for _ in 1:cap_l],
        [zeros(Int, cap_n) for _ in 1:cap_l],
        zeros(Int, cap_l),
        Vector{Int}(undef, cap_n),
        Matrix{Int32}(undef, cap_n, MAX_PREFIX_STABILIZERS),
        0,
        [Int[] for _ in 1:cap_l],
        zeros(Int, cap_c),
        Vector{Int}(undef, cap_c > 0 ? cap_n : 0),
    )
end

@inline function refresh_local_stabs!(
    local_ids::Vector{Int},
    stab_buf::Matrix{Int32},
    from_sid::Int,
    to_sid::Int,
    p::Vector{Int32},
    b::Int,
)::Int
    @inbounds for sid in from_sid:to_sid
        fixes = true
        for i in 1:(b - 1)
            pi = Int(p[i])
            Int(stab_buf[pi, sid]) != pi && (fixes=false; break)
        end
        fixes && push!(local_ids, sid)
    end
    return to_sid
end

function mark_stab_orbit!(
    stamps::Vector{Int},
    stab_buf::Matrix{Int32},
    q::Vector{Int},
    start_q::Int,
    local_ids::Vector{Int},
    cur_stamp::Int,
)::Nothing
    @inbounds stamps[start_q] = cur_stamp
    isempty(local_ids) && return nothing
    @inbounds q[1] = start_q
    head, tail = 1, 1
    @inbounds while head <= tail
        u = q[head]
        head += 1
        for sid in local_ids
            v = Int(stab_buf[u, sid])
            if stamps[v] != cur_stamp
                stamps[v] = cur_stamp
                tail += 1
                q[tail] = v
            end
        end
    end
    return nothing
end

@inline function rollback_cmap!(
    cmap::Vector{Int},
    assigned::Vector{Int},
    assigned_top::Int,
    cur_top::Int,
    color_sym::Bool,
)::Nothing
    if color_sym && cur_top > assigned_top
        @inbounds for idx in (assigned_top + 1):cur_top
            cmap[assigned[idx]] = 0
        end
    end
    return nothing
end

# Exact BSGS branch-and-bound test: returns `true` iff no element `h` in the current coset
# proves `(h * vals)[1..k] <_lex vals[1..k]` (or its first-appearance renormalization when
# `color_sym == true`).
function bsgs_lex_search!(
    ws::DecorationLexWorkspace,
    grp::StabilizerDecorationGroup,
    vals::Vector{Int},
    k::Int,
    lvl::Int,
    start_pos::Int,
    next_color::Int,
    assigned_top::Int,
    color_sym::Bool,
)::Bool
    G = grp.G
    L = length(G.base)
    p = @inbounds ws.perm_stack[lvl]
    stop_pos = lvl <= L ? min(Int(@inbounds G.base[lvl]) - 1, k) : k

    cmap, assigned = ws.cmap, ws.assigned_colors
    cur_top, cur_next_c, pos, status = assigned_top, next_color, start_pos, 0
    @inbounds while pos <= stop_pos
        q = Int(p[pos])
        q > k && (status=1; break)
        raw_c = vals[q]
        if color_sym
            mc = cmap[raw_c]
            if iszero(mc)
                mc = cur_next_c
                cmap[raw_c] = mc
                cur_next_c += 1
                cur_top += 1
                assigned[cur_top] = raw_c
            end
        else
            mc = raw_c
        end
        vp = vals[pos]
        if mc < vp
            status = -1
            break
        elseif mc > vp
            status = 1
            break
        end
        pos += 1
    end

    if status != 0 || pos > k
        if status == 0 && ws.stab_count < MAX_PREFIX_STABILIZERS
            is_id = true
            @inbounds for i in 1:grp.n_slots
                Int(p[i]) != i && (is_id=false; break)
            end
            if !is_id
                cnt = ws.stab_count + 1
                ws.stab_count = cnt
                @inbounds for i in 1:grp.n_slots
                    ws.stab_buf[i, cnt] = p[i]
                end
            end
        end
        rollback_cmap!(cmap, assigned, assigned_top, cur_top, color_sym)
        return status >= 0
    end

    b = Int(@inbounds G.base[lvl])
    vb = @inbounds vals[b]
    ties = empty!(@inbounds ws.ties_stack[lvl])

    @inbounds for idx in G.orbit_offsets[lvl]:(G.orbit_offsets[lvl + 1] - 1)
        t = Int(G.orbit_pts[idx])
        q = Int(p[t])
        q > k && continue
        raw_c = vals[q]
        mc = color_sym ? (iszero(cmap[raw_c]) ? cur_next_c : cmap[raw_c]) : raw_c
        if mc < vb
            rollback_cmap!(cmap, assigned, assigned_top, cur_top, color_sym)
            return false
        elseif mc == vb
            push!(ties, t)
        end
    end

    if !isempty(ties)
        local_ids = empty!(@inbounds ws.local_stab[lvl])
        stab_buf = ws.stab_buf
        known_stabs = refresh_local_stabs!(local_ids, stab_buf, 1, ws.stab_count, p, b)
        stamps = @inbounds ws.skip_stamp[lvl]
        cur_stamp = (@inbounds ws.skip_stamp_val[lvl]) + 1
        if cur_stamp <= 0
            fill!(stamps, 0)
            cur_stamp = 1
        end
        @inbounds ws.skip_stamp_val[lvl] = cur_stamp

        p_child = @inbounds ws.perm_stack[lvl + 1]
        off = (lvl - 1) * G.n
        @inbounds for t in ties
            q = Int(p[t])
            stamps[q] == cur_stamp && continue
            copyto!(p_child, 1, p, 1, grp.n_slots)
            t != b && apply_coset_left!(p_child, ws.tmp_perm, G, off, b, t)

            raw_c = vals[q]
            added_c = false
            child_next_c = cur_next_c
            if color_sym && iszero(cmap[raw_c])
                cmap[raw_c] = cur_next_c
                child_next_c = cur_next_c + 1
                added_c = true
            end

            ok = bsgs_lex_search!(
                ws, grp, vals, k, lvl + 1, b + 1, child_next_c, cur_top, color_sym
            )
            added_c && (cmap[raw_c] = 0)
            if !ok
                rollback_cmap!(cmap, assigned, assigned_top, cur_top, color_sym)
                return false
            end
            if ws.stab_count > known_stabs
                known_stabs = refresh_local_stabs!(
                    local_ids, stab_buf, known_stabs + 1, ws.stab_count, p, b
                )
            end
            mark_stab_orbit!(stamps, stab_buf, ws.bfs_queue, q, local_ids, cur_stamp)
        end
    end

    rollback_cmap!(cmap, assigned, assigned_top, cur_top, color_sym)
    return true
end

@inline is_lex_min_prefix!(
    ::TrivialDecorationWorkspace, ::TrivialDecorationGroup, ::Vector{Int}, ::Int, ::Bool
)::Bool = true

function is_lex_min_prefix!(
    ws::DecorationLexWorkspace,
    grp::StabilizerDecorationGroup,
    vals::Vector{Int},
    k::Int,
    color_sym::Bool,
)::Bool
    (grp.is_trivial || k <= 0) && return true
    v1 = @inbounds vals[1]
    all_eq = true
    @inbounds for i in 2:k
        vals[i] != v1 && (all_eq=false; break)
    end
    all_eq && return true
    ws.stab_count = 0
    p0 = @inbounds ws.perm_stack[1]
    @inbounds for i in 1:grp.n_slots
        p0[i] = Int32(i)
    end
    return bsgs_lex_search!(ws, grp, vals, k, 1, 1, 1, 0, color_sym)
end

function with_decoration_group(
    run!::F, n_slots::Int, slot_gens::Vector{Vector{Int}}, max_colors::Int
)::Nothing where {F}
    if n_slots <= 0 || isempty(slot_gens)
        run!(TrivialDecorationWorkspace(), TrivialDecorationGroup())
        return nothing
    end
    is_small, perms = try_small_decoration_group(n_slots, slot_gens)
    if is_small
        if isempty(perms)
            run!(TrivialDecorationWorkspace(), TrivialDecorationGroup())
        else
            run!(SmallDecorationWorkspace(n_slots, max_colors), SmallDecorationGroup(perms))
        end
        return nothing
    end
    grp = build_stabilizer_decoration_group(n_slots, slot_gens)
    if grp.is_trivial
        run!(TrivialDecorationWorkspace(), TrivialDecorationGroup())
        return nothing
    end
    lex_ws = DecorationLexWorkspace(n_slots, max(1, length(grp.G.base)), max_colors)
    run!(lex_ws, grp)
    return nothing
end

function build_edge_row_offsets(n::Int, edge_u::Vector{Int})::Vector{Int}
    offsets = Vector{Int}(undef, n + 1)
    m = length(edge_u)
    pos = 1
    @inbounds for u in 1:n
        offsets[u] = pos
        while pos <= m && edge_u[pos] == u
            pos += 1
        end
    end
    @inbounds offsets[n + 1] = pos
    return offsets
end

@inline function lookup_edge_slot(
    offsets::Vector{Int}, edge_v::Vector{Int}, u::Int, v::Int
)::Int
    lo, hi = u < v ? (u, v) : (v, u)
    @inbounds for idx in offsets[lo]:(offsets[lo + 1] - 1)
        edge_v[idx] == hi && return idx
    end
    return 0
end

function induced_slot_generators(
    n::Int,
    edge_u::Vector{Int},
    edge_v::Vector{Int},
    v_gens::Vector{Vector{Int}};
    active_loops::Vector{Int}=Int[],
)::Vector{Vector{Int}}
    m, n_loops = length(edge_u), length(active_loops)
    n_slots = m + n_loops
    (n_slots == 0 || isempty(v_gens)) && return Vector{Vector{Int}}()
    offsets = build_edge_row_offsets(n, edge_u)
    loop_lookup = zeros(Int, n_loops > 0 ? n : 0)
    @inbounds for j in 1:n_loops
        loop_lookup[active_loops[j]] = m + j
    end
    slot_gens = Vector{Vector{Int}}()
    sizehint!(slot_gens, length(v_gens))
    for g in v_gens
        sg = Vector{Int}(undef, n_slots)
        is_id = true
        @inbounds for i in 1:m
            img = lookup_edge_slot(offsets, edge_v, g[edge_u[i]], g[edge_v[i]])
            sg[i] = img
            img != i && (is_id = false)
        end
        @inbounds for j in 1:n_loops
            img = loop_lookup[g[active_loops[j]]]
            sg[m + j] = img
            img != m + j && (is_id = false)
        end
        !is_id && push!(slot_gens, sg)
    end
    return slot_gens
end

# Slot `2i - 1` is `edge_u[i] -> edge_v[i]`; slot `2i` is `edge_v[i] -> edge_u[i]`.
function induced_directed_arc_generators(
    n::Int, edge_u::Vector{Int}, edge_v::Vector{Int}, v_gens::Vector{Vector{Int}}
)::Vector{Vector{Int}}
    m = length(edge_u)
    (m == 0 || isempty(v_gens)) && return Vector{Vector{Int}}()
    offsets = build_edge_row_offsets(n, edge_u)
    arc_gens = Vector{Vector{Int}}()
    sizehint!(arc_gens, length(v_gens))
    for g in v_gens
        ag = Vector{Int}(undef, 2 * m)
        is_id = true
        @inbounds for i in 1:m
            gu, gv = g[edge_u[i]], g[edge_v[i]]
            r = lookup_edge_slot(offsets, edge_v, gu, gv)
            a1, a2 = gu < gv ? (2 * r - 1, 2 * r) : (2 * r, 2 * r - 1)
            ag[2 * i - 1], ag[2 * i] = a1, a2
            (a1 != 2 * i - 1 || a2 != 2 * i) && (is_id = false)
        end
        !is_id && push!(arc_gens, ag)
    end
    return arc_gens
end

# --- Shared Stage-1 leaf callbacks & two-stage decorated execution ---

struct DecorationLeafCallback64{P,F}
    dplan::P
    emit::F
end

function (cb::DecorationLeafCallback64)(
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
            edge_u[pos], edge_v[pos] = u, v
            pos += 1
        end
    end
    decorate_skeleton!(ws.canon_ws, cb.dplan, edge_u, edge_v, ws.deg, v_gens, cb.emit)
    return nothing
end

struct GeneralDecorationLeafCallback{P,F}
    dplan::P
    emit::F
end

function (cb::GeneralDecorationLeafCallback)(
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
    edge_u, edge_v, simple_deg = Vector{Int}(undef, m), Vector{Int}(undef, m), zeros(Int, n)
    @inbounds for i in 1:m
        e = entries[i]
        edge_u[i], edge_v[i] = e.src, e.dst
        simple_deg[e.src] += 1
        simple_deg[e.dst] += 1
    end
    decorate_skeleton!(canon_ws, cb.dplan, edge_u, edge_v, simple_deg, v_gens, cb.emit)
    return nothing
end

struct MakeDecorationCollectCallback{P}
    dplan::P
end
@inline (m::MakeDecorationCollectCallback)(bucket::Vector{G}) where {G} =
    DecorationLeafCallback64(m.dplan, PushGraph(bucket))

@inline function emit_small_empty_graph!(
    ::Type{G}, colors::Vector{Int}, has_shard::Bool, shard_res::Int, emit::F
)::Nothing where {G<:ColoredMultigraph,F}
    (!has_shard || shard_res == 0) && emit(G(copy(colors), Tuple{Int,Int}[]))
    return nothing
end

function foreach_decorated_serial(
    f::F, feasible::Bool, dplan::P, has_shard::Bool, shard_res::Int, shard_mod::Int
)::Nothing where {F,P}
    feasible || return nothing
    dplan.n <= 1 && return emit_small_decorated!(dplan, has_shard, shard_res, f)
    sfeasible, splan = build_simple_plan(dplan.simple_problem)
    sfeasible || return nothing
    return run_simple_serial_core!(
        splan,
        has_shard,
        shard_res,
        shard_mod,
        DecorationLeafCallback64(dplan, f),
        GeneralDecorationLeafCallback(dplan, f),
        NoopSmallEmit(),
        true,
    )
end

function generate_decorated_serial(
    ::Type{G}, feasible::Bool, dplan::P, has_shard::Bool, shard_res::Int, shard_mod::Int
)::Vector{G} where {G,P}
    out = G[]
    foreach_decorated_serial(
        PushGraph(out), feasible, dplan, has_shard, shard_res, shard_mod
    )
    return sort!(out)
end

function foreach_decorated_threaded(
    f::F, feasible::Bool, dplan::P, has_shard::Bool, shard_res::Int, shard_mod::Int
)::Nothing where {F,P}
    feasible || return nothing
    if dplan.n <= 1 || dplan.n > 64 || Base.Threads.nthreads() <= 1
        return foreach_decorated_serial(f, feasible, dplan, has_shard, shard_res, shard_mod)
    end
    sfeasible, splan = build_simple_plan(dplan.simple_problem)
    sfeasible || return nothing
    nodes = collect_frontier64(splan, has_shard, shard_res, shard_mod, true)
    return run_frontier_threaded!(splan, nodes, DecorationLeafCallback64(dplan, f), true)
end

function generate_decorated_threaded(
    ::Type{G}, feasible::Bool, dplan::P, has_shard::Bool, shard_res::Int, shard_mod::Int
)::Vector{G} where {G,P}
    feasible || return G[]
    if dplan.n <= 1 || dplan.n > 64 || Base.Threads.nthreads() <= 1
        return generate_decorated_serial(
            G, feasible, dplan, has_shard, shard_res, shard_mod
        )
    end
    sfeasible, splan = build_simple_plan(dplan.simple_problem)
    sfeasible || return G[]
    nodes = collect_frontier64(splan, has_shard, shard_res, shard_mod, true)
    return collect_frontier_threaded!(
        G, splan, nodes, MakeDecorationCollectCallback(dplan), true
    )
end

Base.@constprop :aggressive function dispatch_decorated_foreach(
    f::F, feasible::Bool, dplan::P, threads::Bool, shard::Tuple{Integer,Integer}
)::Nothing where {F,P}
    has_shard, shard_res, shard_mod = validate_shard(shard)
    if threads
        foreach_decorated_threaded(f, feasible, dplan, has_shard, shard_res, shard_mod)
    else
        foreach_decorated_serial(f, feasible, dplan, has_shard, shard_res, shard_mod)
    end
    return nothing
end

Base.@constprop :aggressive function dispatch_decorated_generate(
    ::Type{G}, feasible::Bool, dplan::P, threads::Bool, shard::Tuple{Integer,Integer}
)::Vector{G} where {G,P}
    has_shard, shard_res, shard_mod = validate_shard(shard)
    if threads
        return generate_decorated_threaded(
            G, feasible, dplan, has_shard, shard_res, shard_mod
        )
    else
        return generate_decorated_serial(
            G, feasible, dplan, has_shard, shard_res, shard_mod
        )
    end
end

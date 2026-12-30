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
    id = collect(1:n_slots)
    if length(slot_gens) == 1
        g = @inbounds slot_gens[1]
        g == id && return (true, Vector{Vector{Int}}())
        perms = Vector{Vector{Int}}()
        cur = g
        while true
            push!(perms, cur)
            length(perms) >= SMALL_DECORATION_GROUP_LIMIT &&
                return (false, Vector{Vector{Int}}())
            nxt = Vector{Int}(undef, n_slots)
            @inbounds for i in 1:n_slots
                nxt[i] = g[cur[i]]
            end
            nxt == id && return (true, perms)
            cur = nxt
        end
    end
    elems = Vector{Vector{Int}}([id])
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
                if e == nxt
                    found = true
                    break
                end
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

function is_lex_min_prefix!(
    ws::SmallDecorationWorkspace,
    grp::SmallDecorationGroup,
    vals::Vector{Int},
    k::Int,
    color_sym::Bool,
)::Bool
    k <= 0 && return true
    if !color_sym
        @inbounds for g in grp.perms
            for pos in 1:k
                q = g[pos]
                q > k && break
                vq, vp = vals[q], vals[pos]
                vq < vp && return false
                vq > vp && break
            end
        end
        return true
    end
    cmap = ws.cmap
    assigned = ws.assigned_colors
    @inbounds for g in grp.perms
        next_c = 1
        top = 0
        smaller = false
        for pos in 1:k
            q = g[pos]
            q > k && break
            raw_c = vals[q]
            mc = cmap[raw_c]
            if iszero(mc)
                mc = next_c
                cmap[raw_c] = mc
                next_c += 1
                top += 1
                assigned[top] = raw_c
            end
            vp = vals[pos]
            if mc < vp
                smaller = true
                break
            elseif mc > vp
                break
            end
        end
        for i in 1:top
            cmap[assigned[i]] = 0
        end
        smaller && return false
    end
    return true
end

"""
    StabilizerDecorationGroup

Prepared canonical-base BSGS and prefix lower-bound tables for lex-min edge decoration
modulo an induced slot-permutation group acting on `1:n_slots`.
"""
struct StabilizerDecorationGroup
    n_slots::Int
    is_trivial::Bool
    G::PermutationBSGS
    # For each slot `j in 1:n_slots`, base points `b < j` whose basic orbit contains `j`.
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

    # Since `G^(lvl)` fixes `1:(b - 1)`, any `t > b` in `orb(G^(lvl), b)` forces
    # `vals[t] >= vals[b]` for fixed-palette lex-min assignments (including transpositions).
    L = length(G.base)
    counts = zeros(Int, n_slots)
    @inbounds for lvl in 1:L
        b = Int(G.base[lvl])
        for idx in G.orbit_offsets[lvl]:(G.orbit_offsets[lvl + 1] - 1)
            t = Int(G.orbit_pts[idx])
            t > b && (counts[t] += 1)
        end
    end
    orb_lower_offsets = Vector{Int}(undef, n_slots + 1)
    orb_lower_offsets[1] = 1
    @inbounds for j in 1:n_slots
        orb_lower_offsets[j + 1] = orb_lower_offsets[j] + counts[j]
    end
    orb_lower_bases = Vector{Int}(undef, orb_lower_offsets[n_slots + 1] - 1)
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

struct DecorationLexWorkspace
    perm_stack::Vector{Vector{Int32}}
    tmp_perm::Vector{Int32}
    ties_stack::Vector{Vector{Int}}
    cmap::Vector{Int}
    assigned_colors::Vector{Int}
end

function DecorationLexWorkspace(n_slots::Int, max_levels::Int, max_colors::Int)
    cap_n = max(1, n_slots)
    cap_l = max(1, max_levels)
    cap_c = max(0, max_colors)
    return DecorationLexWorkspace(
        [Vector{Int32}(undef, cap_n) for _ in 1:(cap_l + 1)],
        Vector{Int32}(undef, cap_n),
        [Int[] for _ in 1:cap_l],
        zeros(Int, cap_c),
        Vector{Int}(undef, cap_c > 0 ? cap_n : 0),
    )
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

    cmap = ws.cmap
    assigned = ws.assigned_colors
    cur_top = assigned_top
    cur_next_c = next_color
    pos = start_pos
    status = 0 # 0 = tie, 1 = greater/inconclusive (prune), -1 = strictly smaller (witness)
    @inbounds while pos <= stop_pos
        q = Int(p[pos])
        if q > k
            status = 1
            break
        end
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
        rollback_cmap!(cmap, assigned, assigned_top, cur_top, color_sym)
        return status >= 0
    end

    b = Int(@inbounds G.base[lvl])
    vb = @inbounds vals[b]
    ties = @inbounds ws.ties_stack[lvl]
    empty!(ties)

    # Read-only pass: detect any immediate witness before composing permutations.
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

    p_child = @inbounds ws.perm_stack[lvl + 1]
    off = (lvl - 1) * G.n
    @inbounds for t in ties
        q = Int(p[t])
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
        if vals[i] != v1
            all_eq = false
            break
        end
    end
    all_eq && return true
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

# Sorted CSR row-offset index over `(edge_u[i], edge_v[i])` with `edge_u` non-decreasing.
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
    @inbounds for idx in offsets[u]:(offsets[u + 1] - 1)
        edge_v[idx] == v && return idx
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
            gu, gv = g[edge_u[i]], g[edge_v[i]]
            img = if gu < gv
                lookup_edge_slot(offsets, edge_v, gu, gv)
            else
                lookup_edge_slot(offsets, edge_v, gv, gu)
            end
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
            r = if gu < gv
                lookup_edge_slot(offsets, edge_v, gu, gv)
            else
                lookup_edge_slot(offsets, edge_v, gv, gu)
            end
            a1, a2 = gu < gv ? (2 * r - 1, 2 * r) : (2 * r, 2 * r - 1)
            ag[2 * i - 1] = a1
            ag[2 * i] = a2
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
            edge_u[pos] = u
            edge_v[pos] = v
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
    if dplan.n <= 1
        emit_small_decorated!(dplan, has_shard, shard_res, f)
        return nothing
    end
    sfeasible, splan = build_simple_plan(dplan.simple_problem)
    sfeasible || return nothing
    run_simple_serial_core!(
        splan,
        has_shard,
        shard_res,
        shard_mod,
        DecorationLeafCallback64(dplan, f),
        GeneralDecorationLeafCallback(dplan, f),
        NoopSmallEmit(),
        true,
    )
    return nothing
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

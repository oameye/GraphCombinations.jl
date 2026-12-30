# --- Stabilizer-chain canonical edge-decoration engine ---

const MAX_PREFIX_STABILIZERS = 64

struct TrivialDecorationGroup end
struct TrivialDecorationWorkspace end

"""
    StabilizerDecorationGroup

Prepared canonical-base BSGS and prefix lower-bound tables for lex-min edge decoration
modulo an induced slot-permutation group acting on `1:n_slots`.
"""
struct StabilizerDecorationGroup
    n_slots::Int
    is_trivial::Bool
    G::PermutationBSGS
    # Dense strong generators of `G` (for fast stabilizer pre-seeding).
    dense_gens::Vector{Vector{Int32}}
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
            Vector{Vector{Int32}}(),
            ones(Int, max(0, n_slots) + 1),
            Int[],
        )
    end

    G_raw = bsgs(n_slots, slot_gens)
    if has_trivial_automorphisms(G_raw)
        return StabilizerDecorationGroup(
            n_slots, true, G_raw, Vector{Vector{Int32}}(), ones(Int, n_slots + 1), Int[]
        )
    end
    G = bsgs_rebase_increasing(G_raw)

    # Extract dense strong generators.
    num_gens = length(G.gen_offsets) - 1
    dense_gens = Vector{Vector{Int32}}()
    sizehint!(dense_gens, num_gens)
    @inbounds for gid in 1:num_gens
        lo = G.gen_offsets[gid]
        hi = G.gen_offsets[gid + 1] - 1
        hi < lo && continue
        p = Vector{Int32}(undef, n_slots)
        for v in 1:n_slots
            p[v] = Int32(v)
        end
        for idx in lo:hi
            p[Int(G.gen_domain[idx])] = G.gen_images[idx]
        end
        push!(dense_gens, p)
    end

    # For each slot `j`, collect all base points `b < j` such that `j in orb(G^(lvl), b)`.
    # Since `G^(lvl)` fixes `1:(b - 1)`, `u_j in G^(lvl)` maps `b -> j`, forcing `vals[j] >= vals[b]`
    # for any fixed-palette lex-min assignment `vals` (including every pure transposition `(a, j)`).
    L = length(G.base)
    counts = zeros(Int, n_slots)
    @inbounds for lvl in 1:L
        b = Int(G.base[lvl])
        lo = G.orbit_offsets[lvl]
        hi = G.orbit_offsets[lvl + 1] - 1
        for idx in lo:hi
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
        lo = G.orbit_offsets[lvl]
        hi = G.orbit_offsets[lvl + 1] - 1
        for idx in lo:hi
            t = Int(G.orbit_pts[idx])
            if t > b
                orb_lower_bases[cursor[t]] = b
                cursor[t] += 1
            end
        end
    end

    return StabilizerDecorationGroup(
        n_slots, false, G, dense_gens, orb_lower_offsets, orb_lower_bases
    )
end

@inline function decoration_slot_lower_bound(
    ::TrivialDecorationGroup, ::Vector{Int}, ::Int, min_val::Int
)::Int
    return min_val
end

@inline function decoration_slot_lower_bound(
    grp::StabilizerDecorationGroup, vals::Vector{Int}, idx::Int, min_val::Int
)::Int
    grp.is_trivial && return min_val
    lo = min_val
    @inbounds begin
        o_lo = grp.orb_lower_offsets[idx]
        o_hi = grp.orb_lower_offsets[idx + 1] - 1
        for pos in o_lo:o_hi
            vb = vals[grp.orb_lower_bases[pos]]
            vb > lo && (lo = vb)
        end
    end
    return lo
end

# Reusable scratch workspace for exact BSGS prefix-lex-min testing with stabilizer pruning.
mutable struct DecorationLexWorkspace
    n_slots::Int
    max_levels::Int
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
    cap_n = max(1, n_slots)
    cap_l = max(1, max_levels)
    cap_c = max(0, max_colors)
    perm_stack = [Vector{Int32}(undef, cap_n) for _ in 1:(cap_l + 1)]
    ties_stack = [Int[] for _ in 1:cap_l]
    skip_stamp = [zeros(Int, cap_n) for _ in 1:cap_l]
    skip_stamp_val = zeros(Int, cap_l)
    stab_buf = Matrix{Int32}(undef, cap_n, MAX_PREFIX_STABILIZERS)
    local_stab = [Int[] for _ in 1:cap_l]
    return DecorationLexWorkspace(
        cap_n,
        cap_l,
        perm_stack,
        Vector{Int32}(undef, cap_n),
        ties_stack,
        skip_stamp,
        skip_stamp_val,
        Vector{Int}(undef, cap_n),
        stab_buf,
        0,
        local_stab,
        zeros(Int, cap_c),
        Vector{Int}(undef, cap_c > 0 ? cap_n : 0),
    )
end

@inline function is_prefix_stabilizer_fixed(
    g::Vector{Int32}, vals::Vector{Int}, k::Int
)::Bool
    @inbounds for i in 1:k
        gi = Int(g[i])
        (gi > k || vals[gi] != vals[i]) && return false
    end
    return true
end

@inline function is_identity_perm32(p::Vector{Int32}, n::Int)::Bool
    @inbounds for i in 1:n
        Int(p[i]) != i && return false
    end
    return true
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

@inline function refresh_local_stabilizers!(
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
            if Int(stab_buf[pi, sid]) != pi
                fixes = false
                break
            end
        end
        fixes && push!(local_ids, sid)
    end
    return to_sid
end

function seed_prefix_stabilizers!(
    ws::DecorationLexWorkspace, grp::StabilizerDecorationGroup, vals::Vector{Int}, k::Int
)::Nothing
    stab_buf = ws.stab_buf
    n_slots = grp.n_slots
    cnt = 0
    @inbounds for g in grp.dense_gens
        if is_prefix_stabilizer_fixed(g, vals, k)
            cnt += 1
            for i in 1:n_slots
                stab_buf[i, cnt] = g[i]
            end
            cnt >= MAX_PREFIX_STABILIZERS && break
        end
    end
    ws.stab_count = cnt
    return nothing
end

# Marks the `local_stab`-orbit of `start_q` in `skip_stamp[lvl]` with `cur_stamp`.
function mark_local_stabilizer_orbit!(
    ws::DecorationLexWorkspace,
    lvl::Int,
    start_q::Int,
    local_ids::Vector{Int},
    cur_stamp::Int,
)::Nothing
    stamps = @inbounds ws.skip_stamp[lvl]
    stab_buf = ws.stab_buf
    q = ws.bfs_queue
    @inbounds stamps[start_q] = cur_stamp
    isempty(local_ids) && return nothing
    @inbounds q[1] = start_q
    head = 1
    tail = 1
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

# Recursive BSGS branch-and-bound test: returns `true` if no element `h` in the current coset
# proves `(h * vals)[1..k] <_lex vals[1..k]` (or `renorm(h * vals)[1..k] <_lex vals[1..k]` when
# `color_sym == true`), and `false` as soon as a strict witness is found.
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

    # Step 1: Verify deterministic non-base positions `start_pos:stop_pos`.
    cmap = ws.cmap
    assigned = ws.assigned_colors
    cur_top = assigned_top
    cur_next_c = next_color
    pos = start_pos
    status = 0 # 0 = tie so far, 1 = greater/inconclusive (prune coset), -1 = strictly smaller (witness!)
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

    if status != 0
        rollback_cmap!(cmap, assigned, assigned_top, cur_top, color_sym)
        return status > 0
    end

    # Step 2: If all positions `1..k` matched, record `p` as a discovered prefix automorphism.
    if pos > k
        if ws.stab_count < MAX_PREFIX_STABILIZERS && !is_identity_perm32(p, grp.n_slots)
            cnt = ws.stab_count + 1
            ws.stab_count = cnt
            stab_buf = ws.stab_buf
            @inbounds for i in 1:grp.n_slots
                stab_buf[i, cnt] = p[i]
            end
        end
        rollback_cmap!(cmap, assigned, assigned_top, cur_top, color_sym)
        return true
    end

    # Step 3: Branch at base point `b = G.base[lvl] == pos <= k`.
    b = Int(@inbounds G.base[lvl])
    vb = @inbounds vals[b]
    orb_lo = @inbounds G.orbit_offsets[lvl]
    orb_hi = @inbounds G.orbit_offsets[lvl + 1] - 1
    orb_pts = G.orbit_pts
    ties = @inbounds ws.ties_stack[lvl]
    empty!(ties)

    # Pass 1 (O(1) read-only): detect immediate witnesses before any permutation composition.
    witness = false
    @inbounds for idx in orb_lo:orb_hi
        t = Int(orb_pts[idx])
        q = Int(p[t])
        q > k && continue
        raw_c = vals[q]
        mc = color_sym ? (iszero(cmap[raw_c]) ? cur_next_c : cmap[raw_c]) : raw_c
        if mc < vb
            witness = true
            break
        elseif mc == vb
            push!(ties, t)
        end
    end

    if witness
        rollback_cmap!(cmap, assigned, assigned_top, cur_top, color_sym)
        return false
    end

    # Pass 2: Recurse on exact ties, pruning equivalent images via `Stab(vals[1..k])_{p[1..b-1]}`.
    if !isempty(ties)
        local_ids = @inbounds ws.local_stab[lvl]
        empty!(local_ids)
        stab_buf = ws.stab_buf
        known_stab_count = refresh_local_stabilizers!(
            local_ids, stab_buf, 1, ws.stab_count, p, b
        )

        stamps = @inbounds ws.skip_stamp[lvl]
        cur_stamp = (@inbounds ws.skip_stamp_val[lvl]) + 1
        if cur_stamp <= 0
            fill!(stamps, 0)
            cur_stamp = 1
        end
        @inbounds ws.skip_stamp_val[lvl] = cur_stamp

        p_child = @inbounds ws.perm_stack[lvl + 1]
        tmp = ws.tmp_perm
        off = (lvl - 1) * G.n
        goff = G.gen_offsets
        gdom = G.gen_domain
        gimg = G.gen_images
        ioff = G.inv_offsets
        idom = G.inv_domain
        iimg = G.inv_images
        sgen = G.schreier_gen
        sprev = G.schreier_prev
        n_slots = grp.n_slots

        @inbounds for ti in eachindex(ties)
            t = ties[ti]
            q = Int(p[t])
            stamps[q] == cur_stamp && continue

            if ws.stab_count > known_stab_count
                known_stab_count = refresh_local_stabilizers!(
                    local_ids, stab_buf, known_stab_count + 1, ws.stab_count, p, b
                )
            end

            copyto!(p_child, 1, p, 1, n_slots)
            if t != b
                apply_coset_left!(
                    p_child, tmp, goff, gdom, gimg, ioff, idom, iimg, sgen, sprev, off, b, t
                )
            end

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

            if added_c
                cmap[raw_c] = 0
            end

            if !ok
                rollback_cmap!(cmap, assigned, assigned_top, cur_top, color_sym)
                return false
            end

            if ws.stab_count > known_stab_count
                known_stab_count = refresh_local_stabilizers!(
                    local_ids, stab_buf, known_stab_count + 1, ws.stab_count, p, b
                )
            end
            mark_local_stabilizer_orbit!(ws, lvl, q, local_ids, cur_stamp)
        end
    end

    rollback_cmap!(cmap, assigned, assigned_top, cur_top, color_sym)
    return true
end

@inline function is_lex_min_prefix!(
    ::TrivialDecorationWorkspace, ::TrivialDecorationGroup, ::Vector{Int}, ::Int, ::Bool
)::Bool
    return true
end

"""
    is_lex_min_prefix!(ws, grp, vals, k, color_sym) -> Bool

Exact prefix-pruning and leaf lex-min test under `grp` on `vals[1:k]`.
Sound for every `1 <= k <= grp.n_slots` (never falsely rejects a prefix that has a lex-min
completion) and exact at `k == grp.n_slots`.
"""
function is_lex_min_prefix!(
    ws::DecorationLexWorkspace,
    grp::StabilizerDecorationGroup,
    vals::Vector{Int},
    k::Int,
    color_sym::Bool,
)::Bool
    grp.is_trivial && return true
    k <= 0 && return true

    # Fast path: constant prefix cannot be strictly improved by any permutation.
    v1 = @inbounds vals[1]
    all_eq = true
    @inbounds for i in 2:k
        if vals[i] != v1
            all_eq = false
            break
        end
    end
    all_eq && return true

    # Initialize root permutation to identity and pre-seed known prefix stabilizers.
    p0 = @inbounds ws.perm_stack[1]
    @inbounds for i in 1:grp.n_slots
        p0[i] = Int32(i)
    end
    seed_prefix_stabilizers!(ws, grp, vals, k)
    return bsgs_lex_search!(ws, grp, vals, k, 1, 1, 1, 0, color_sym)
end

# Short-circuits trivial-automorphism skeletons without allocating BSGS or lex workspace.
function with_decoration_group(
    run!::F, n_slots::Int, slot_gens::Vector{Vector{Int}}, max_colors::Int
)::Nothing where {F}
    if isempty(slot_gens)
        run!(TrivialDecorationWorkspace(), TrivialDecorationGroup())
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

# Build induced undirected edge-slot permutations on `1:m` from vertex automorphisms `v_gens`.
function induced_edge_slot_generators(
    edge_u::Vector{Int}, edge_v::Vector{Int}, v_gens::Vector{Vector{Int}}
)::Vector{Vector{Int}}
    m = length(edge_u)
    (m == 0 || isempty(v_gens)) && return Vector{Vector{Int}}()
    edge_lookup = Dict{Tuple{Int,Int},Int}()
    sizehint!(edge_lookup, m)
    @inbounds for i in 1:m
        edge_lookup[(edge_u[i], edge_v[i])] = i
    end
    slot_gens = Vector{Vector{Int}}()
    sizehint!(slot_gens, length(v_gens))
    for g in v_gens
        sg = Vector{Int}(undef, m)
        is_id = true
        @inbounds for i in 1:m
            gu = g[edge_u[i]]
            gv = g[edge_v[i]]
            img = edge_lookup[gu < gv ? (gu, gv) : (gv, gu)]
            sg[i] = img
            img != i && (is_id = false)
        end
        !is_id && push!(slot_gens, sg)
    end
    return slot_gens
end

# Build induced directed-arc permutations on `1:(2m)` from vertex automorphisms `v_gens`.
# Slot `2i - 1` represents `edge_u[i] -> edge_v[i]` and slot `2i` represents `edge_v[i] -> edge_u[i]`.
# Captures edge-flipping automorphisms faithfully (even when an undirected edge is fixed as a set).
function induced_directed_arc_generators(
    edge_u::Vector{Int}, edge_v::Vector{Int}, v_gens::Vector{Vector{Int}}
)::Vector{Vector{Int}}
    m = length(edge_u)
    (m == 0 || isempty(v_gens)) && return Vector{Vector{Int}}()
    edge_lookup = Dict{Tuple{Int,Int},Int}()
    sizehint!(edge_lookup, m)
    @inbounds for i in 1:m
        edge_lookup[(edge_u[i], edge_v[i])] = i
    end
    arc_gens = Vector{Vector{Int}}()
    sizehint!(arc_gens, length(v_gens))
    for g in v_gens
        ag = Vector{Int}(undef, 2 * m)
        is_id = true
        @inbounds for i in 1:m
            gu = g[edge_u[i]]
            gv = g[edge_v[i]]
            if gu < gv
                r = edge_lookup[(gu, gv)]
                a1 = 2 * r - 1
                a2 = 2 * r
            else
                r = edge_lookup[(gv, gu)]
                a1 = 2 * r
                a2 = 2 * r - 1
            end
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
    if !has_shard || shard_res == 0
        emit(G(copy(colors), Tuple{Int,Int}[]))
    end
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
        foreach_decorated_serial(f, feasible, dplan, has_shard, shard_res, shard_mod)
        return nothing
    end
    sfeasible, splan = build_simple_plan(dplan.simple_problem)
    sfeasible || return nothing
    nodes = collect_frontier64(splan, has_shard, shard_res, shard_mod, true)
    run_frontier_threaded!(splan, nodes, DecorationLeafCallback64(dplan, f), true)
    return nothing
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

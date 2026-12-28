# --- Tier 0 & Tier 1 Local Invariant Fast-Accept / Fast-Reject Cascade ---

@inline function tier1_invariant_undirected(
    ws::AugmentationWorkspace, spec::EdgeProblemSpec, idx::Int
)::NTuple{8,Int}
    @inbounds begin
        u = ws.e_src[idx]
        v = ws.e_dst[idx]
        m = ws.e_mult[idx]
        gamma = ws.e_col[idx]
        is_loop = u == v ? 1 : 0
        du = ws.deg[u]
        dv = ws.deg[v]
        ku = spec.kappa[u]
        kv = spec.kappa[v]
        if du < dv || (du == dv && ku <= kv)
            lo_d, lo_k = du, ku
            hi_d, hi_k = dv, kv
        else
            lo_d, lo_k = dv, kv
            hi_d, hi_k = du, ku
        end
        is_leaf = lo_d == 1 ? 1 : 0
        return (is_loop, is_leaf, m, -lo_d, -hi_d, lo_k, hi_k, gamma)
    end
end

@inline function tier1_invariant_directed(
    ws::AugmentationWorkspace, spec::EdgeProblemSpec, idx::Int
)::NTuple{10,Int}
    @inbounds begin
        u = ws.e_src[idx]
        v = ws.e_dst[idx]
        m = ws.e_mult[idx]
        gamma = ws.e_col[idx]
        is_loop = u == v ? 1 : 0
        du = ws.deg[u]
        dv = ws.deg[v]
        is_leaf = (du == 1 || dv == 1) ? 1 : 0
        return (
            is_loop,
            is_leaf,
            m,
            -ws.out_deg[u],
            -ws.in_deg[u],
            -ws.out_deg[v],
            -ws.in_deg[v],
            spec.kappa[u],
            spec.kappa[v],
            gamma,
        )
    end
end

@inline function tier1_invariant(
    ::Val{false}, ws::AugmentationWorkspace, spec::EdgeProblemSpec, idx::Int
)
    return tier1_invariant_undirected(ws, spec, idx)
end

@inline function tier1_invariant(
    ::Val{true}, ws::AugmentationWorkspace, spec::EdgeProblemSpec, idx::Int
)
    return tier1_invariant_directed(ws, spec, idx)
end

@inline function mix_edge_signature(a::Int, b::Int, c::Int, d::Int, e::Int)::UInt64
    h = UInt64(0x9e3779b97f4a7c15)
    h = splitmix64(h ⊻ UInt64(a + 1))
    h = splitmix64(h ⊻ (UInt64(b + 1) * 0x517cc1b727220a95))
    h = splitmix64(h ⊻ (UInt64(c + 1) * 0x94d049bb133111eb))
    h = splitmix64(h ⊻ (UInt64(d + 1) * 0xbf58476d1ce4e5b9))
    return splitmix64(h ⊻ UInt64(e + 1))
end

# Returns:
#   0  -> FAST REJECT (Tier 0 or Tier 1)
#   1  -> FAST ACCEPT (unique strict maximizer at Tier 0 or Tier 1)
#  -1  -> UNRESOLVED TIE (ws.tied_edges contains all tied removable edge indices, including new_idx)
function fast_tier01_test!(
    ws::AugmentationWorkspace{D}, spec::EdgeProblemSpec{D}, new_idx::Int
)::Int where {D}
    compute_removable_edges!(ws, spec)

    num_dist = ws.num_dist
    removable = ws.removable
    tied = ws.tied_edges
    empty!(tied)

    # Tier 0: O(E) local endpoint + multiplicity + color invariant.
    v_new = tier1_invariant(Val(D), ws, spec, new_idx)
    @inbounds for idx in 1:num_dist
        removable[idx] || continue
        idx == new_idx && continue
        v_cur = tier1_invariant(Val(D), ws, spec, idx)
        if v_cur > v_new
            return 0
        elseif v_cur == v_new
            push!(tied, idx)
        end
    end
    isempty(tied) && return 1
    push!(tied, new_idx)

    # Tier 1: O(|A| + |E|) 1-hop neighborhood multiset signature tie-breaker.
    nb_sig = ws.nb_sig
    active_list = ws.active_list
    @inbounds for v in active_list
        nb_sig[v] = UInt64(0)
    end
    e_src = ws.e_src
    e_dst = ws.e_dst
    e_col = ws.e_col
    e_mult = ws.e_mult
    deg = ws.deg
    kappa = spec.kappa
    if !D
        @inbounds for i in 1:num_dist
            u = e_src[i]
            v = e_dst[i]
            c = e_col[i]
            m = e_mult[i]
            lp = u == v ? 1 : 0
            nb_sig[u] += mix_edge_signature(deg[v], kappa[v], c, m, lp)
            if u != v
                nb_sig[v] += mix_edge_signature(deg[u], kappa[u], c, m, 0)
            end
        end
    else
        out_deg = ws.out_deg
        in_deg = ws.in_deg
        @inbounds for i in 1:num_dist
            u = e_src[i]
            v = e_dst[i]
            c = e_col[i]
            m = e_mult[i]
            lp = u == v ? 1 : 0
            hu = mix_edge_signature(
                out_deg[v] * 1024 + in_deg[v], kappa[v], c, m, lp * 2 + 1
            )
            hv = mix_edge_signature(
                out_deg[u] * 1024 + in_deg[u], kappa[u], c, m, lp * 2 + 2
            )
            nb_sig[u] += hu
            nb_sig[v] += hv
        end
    end

    su = @inbounds nb_sig[e_src[new_idx]]
    sv = @inbounds nb_sig[e_dst[new_idx]]
    new_t1 = (!D && su > sv) ? (sv, su) : (su, sv)

    tied_next = ws.tied_next
    empty!(tied_next)
    @inbounds for idx in tied
        idx == new_idx && continue
        au = nb_sig[e_src[idx]]
        av = nb_sig[e_dst[idx]]
        cur_t1 = (!D && au > av) ? (av, au) : (au, av)
        if cur_t1 > new_t1
            return 0
        elseif cur_t1 == new_t1
            push!(tied_next, idx)
        end
    end
    isempty(tied_next) && return 1
    push!(tied_next, new_idx)
    resize!(tied, length(tied_next))
    copyto!(tied, tied_next)
    return -1
end

# --- Zero-allocation CSR builders for active subgraph and full graph ---

function sort_csr_rows!(
    offsets::Vector{Int}, targets::Vector{Int}, ec::Vector{Int}, mult::Vector{Int}, n::Int
)::Nothing
    slice = TripleSlice(targets, ec, mult)
    @inbounds for u in 1:n
        lo = offsets[u]
        hi = offsets[u + 1] - 1
        hi > lo && heapsort_range!(slice, lo, hi, pair_key_less)
    end
    return nothing
end

function build_active_graph!(
    ws::AugmentationWorkspace{D}, spec::EdgeProblemSpec{D}
)::ColoredMultigraph{D} where {D}
    active_list = ws.active_list
    active_pos = ws.active_pos
    na = length(active_list)
    num_dist = ws.num_dist

    act_colors = ws.act_colors
    act_offsets = ws.act_offsets
    act_targets = ws.act_targets
    act_ec = ws.act_ec
    act_mult = ws.act_mult
    act_cursor = ws.act_cursor

    resize!(act_colors, na)
    resize!(act_offsets, na + 1)
    resize!(act_targets, num_dist)
    resize!(act_ec, num_dist)
    resize!(act_mult, num_dist)
    resize!(act_cursor, na)

    kappa = spec.kappa
    @inbounds for a in 1:na
        act_colors[a] = kappa[active_list[a]]
    end
    fill!(act_offsets, 0)

    e_src = ws.e_src
    e_dst = ws.e_dst
    e_col = ws.e_col
    e_mult = ws.e_mult
    @inbounds for i in 1:num_dist
        au = active_pos[e_src[i]]
        av = active_pos[e_dst[i]]
        src = (!D && au > av) ? av : au
        act_offsets[src + 1] += 1
    end
    @inbounds act_offsets[1] = 1
    @inbounds for a in 1:na
        act_offsets[a + 1] += act_offsets[a]
        act_cursor[a] = act_offsets[a]
    end
    @inbounds for i in 1:num_dist
        au = active_pos[e_src[i]]
        av = active_pos[e_dst[i]]
        src, dst = (!D && au > av) ? (av, au) : (au, av)
        p = act_cursor[src]
        act_targets[p] = dst
        act_ec[p] = e_col[i]
        act_mult[p] = e_mult[i]
        act_cursor[src] = p + 1
    end
    sort_csr_rows!(act_offsets, act_targets, act_ec, act_mult, na)
    return ColoredMultigraph{D}(
        act_colors, act_offsets, act_targets, act_ec, act_mult, ws.num_edges
    )
end

function build_full_graph!(
    ws::AugmentationWorkspace{D}, spec::EdgeProblemSpec{D}; sorted::Bool=false
)::ColoredMultigraph{D} where {D}
    n = spec.n
    num_dist = ws.num_dist
    full_offsets = ws.full_offsets
    full_targets = ws.full_targets
    full_ec = ws.full_ec
    full_mult = ws.full_mult
    full_cursor = ws.full_cursor

    resize!(full_targets, num_dist)
    resize!(full_ec, num_dist)
    resize!(full_mult, num_dist)
    fill!(full_offsets, 0)

    e_src = ws.e_src
    e_dst = ws.e_dst
    e_col = ws.e_col
    e_mult = ws.e_mult
    @inbounds for i in 1:num_dist
        full_offsets[e_src[i] + 1] += 1
    end
    @inbounds full_offsets[1] = 1
    @inbounds for v in 1:n
        full_offsets[v + 1] += full_offsets[v]
        full_cursor[v] = full_offsets[v]
    end
    @inbounds for i in 1:num_dist
        u = e_src[i]
        p = full_cursor[u]
        full_targets[p] = e_dst[i]
        full_ec[p] = e_col[i]
        full_mult[p] = e_mult[i]
        full_cursor[u] = p + 1
    end
    sorted && sort_csr_rows!(full_offsets, full_targets, full_ec, full_mult, n)
    return ColoredMultigraph{D}(
        spec.problem_colors, full_offsets, full_targets, full_ec, full_mult, ws.num_edges
    )
end

# --- Tier 2: Exact canonicalization + AutomorphismGroup orbit test ---

# Returns `(accepted::Bool, G_Y)` where `G_Y` views `ws.canon_ws.aut`.
function tier2_canonical_test!(
    ws::AugmentationWorkspace{D}, spec::EdgeProblemSpec{D}, new_idx::Int
) where {D}
    y_active = build_active_graph!(ws, spec)
    c_y, G_y = canonicalize_with_group!(ws.canon_ws, y_active)

    tied = ws.tied_edges
    active_pos = ws.active_pos
    e_src = ws.e_src
    e_dst = ws.e_dst
    e_col = ws.e_col

    best_idx = 0
    best_code = (0, 0, 0)
    @inbounds for idx in tied
        ru = canonical_rank(c_y, active_pos[e_src[idx]])
        rv = canonical_rank(c_y, active_pos[e_dst[idx]])
        code = (!D && ru > rv) ? (rv, ru, e_col[idx]) : (ru, rv, e_col[idx])
        if best_idx == 0 || code > best_code
            best_idx = idx
            best_code = code
        end
    end
    best_idx == new_idx && return (true, G_y)
    has_trivial_automorphisms(G_y) && return (false, G_y)

    # Quick vertex-orbit filter before running edge-orbit BFS.
    orbs = orbits(G_y)
    au_new = @inbounds active_pos[e_src[new_idx]]
    av_new = @inbounds active_pos[e_dst[new_idx]]
    au_best = @inbounds active_pos[e_src[best_idx]]
    av_best = @inbounds active_pos[e_dst[best_idx]]
    if D
        @inbounds (orbs[au_new] == orbs[au_best] && orbs[av_new] == orbs[av_best]) ||
            return (false, G_y)
    else
        @inbounds (
            (orbs[au_new] == orbs[au_best] && orbs[av_new] == orbs[av_best]) ||
            (orbs[au_new] == orbs[av_best] && orbs[av_new] == orbs[au_best])
        ) || return (false, G_y)
    end

    # Exact edge-orbit BFS starting from best_idx using sparse generators of G_y.
    num_dist = ws.num_dist
    orb_seen = ws.orb_seen
    old_orb_len = length(orb_seen)
    if old_orb_len < num_dist
        resize!(orb_seen, num_dist)
        @inbounds for i in (old_orb_len + 1):num_dist
            orb_seen[i] = 0
        end
    end
    ws.orb_stamp += 1
    if ws.orb_stamp == typemax(Int)
        fill!(orb_seen, 0)
        ws.orb_stamp = 1
    end
    stamp = ws.orb_stamp
    queue = ws.orb_queue
    empty!(queue)
    @inbounds orb_seen[best_idx] = stamp
    push!(queue, best_idx)

    gens = sparse_generators(G_y)
    ng = length(gens)
    active_list = ws.active_list
    head = 1
    @inbounds while head <= length(queue)
        cur_idx = queue[head]
        head += 1
        au = active_pos[e_src[cur_idx]]
        av = active_pos[e_dst[cur_idx]]
        gamma = e_col[cur_idx]
        for k in 1:ng
            gen = gens[k]
            au2 = gen[au]
            av2 = gen[av]
            u2 = active_list[au2]
            v2 = active_list[av2]
            nxt_idx = lookup_edge(ws, u2, v2, gamma)
            if nxt_idx == new_idx
                return (true, G_y)
            elseif nxt_idx > 0 && orb_seen[nxt_idx] != stamp
                orb_seen[nxt_idx] = stamp
                push!(queue, nxt_idx)
            end
        end
    end
    return (false, G_y)
end

# --- In-flight monotone structural constraint pruning ---

# Sound partial bridge-free check when boundary_vertices is non-empty:
# fuses all boundary-attached and open interior vertices into supervertex 1; any bridge
# isolating a closed unattached interior subtree is permanently unrepairable.
function prune_partial_bridge_free(
    scratch::PruningScratch,
    g::ColoredMultigraph,
    remaining_degrees::Vector{Int},
    boundary_vertices::Vector{Int},
)::Bool
    n = num_vertices(g)
    n <= 1 && return false
    m, _ = prepare_partial_interior!(scratch, g, remaining_degrees, boundary_vertices)
    m <= 1 && return false
    has_super, m_super = contract_supervertex!(
        Val(:attached_or_open), scratch, n, remaining_degrees
    )
    (has_super && m_super > 1) || return false
    build_mapped_undirected_csr!(scratch, g, m_super)
    return !dfs_is_bridgeless!(scratch, m_super)
end

function in_flight_prune!(
    ws::AugmentationWorkspace{D}, spec::EdgeProblemSpec{D}
)::Bool where {D}
    c = spec.constraints
    min_ec = c.min_edge_connectivity
    need_2ec =
        min_ec == 2 ||
        (c.bridge_free && isempty(spec.boundary_vertices) && spec.connectivity == Connected)
    need_3ec = min_ec == 3
    need_bridge_free =
        c.bridge_free &&
        !isempty(spec.boundary_vertices) &&
        min_ec < 2 &&
        spec.connectivity == Connected
    need_girth = c.min_girth >= 4
    (need_2ec || need_3ec || need_bridge_free || need_girth) || return false

    g_full = build_full_graph!(ws, spec; sorted=false)
    scratch = ws.pruning_scratch
    if need_3ec
        prune_partial_3edge_connected(
            scratch, g_full, ws.rem_deg; boundary_vertices=spec.boundary_vertices
        ) && return true
    elseif need_2ec
        prune_partial_2edge_connected(
            scratch, g_full, ws.rem_deg; boundary_vertices=spec.boundary_vertices
        ) && return true
    elseif need_bridge_free
        prune_partial_bridge_free(scratch, g_full, ws.rem_deg, spec.boundary_vertices) &&
            return true
    end
    if need_girth
        undirected_girth!(scratch, g_full) < c.min_girth && return true
    end
    return false
end

# --- Orbit-pruned candidate edge generation at parent X ---

@inline function pair_is_admissible(
    ::Val{false}, ws::AugmentationWorkspace, spec::EdgeProblemSpec, u::Int, v::Int
)::Bool
    if u == v
        spec.eff_allow_loops || return false
        @inbounds ws.rem_deg[u] >= 2 || return false
    else
        @inbounds (ws.rem_deg[u] >= 1 && ws.rem_deg[v] >= 1) || return false
    end
    @inbounds spec.allowed_undir[spec.problem_colors[u], spec.problem_colors[v]] ||
        return false
    if spec.eff_max_mult < typemax(Int)
        src, dst = u <= v ? (u, v) : (v, u)
        idx = lookup_edge(ws, src, dst, 1)
        idx > 0 && @inbounds(ws.e_mult[idx] >= spec.eff_max_mult) && return false
    end
    return true
end

@inline function pair_is_admissible(
    ::Val{true}, ws::AugmentationWorkspace, spec::EdgeProblemSpec, u::Int, v::Int
)::Bool
    if u == v
        spec.eff_allow_loops || return false
        @inbounds ws.rem_deg[u] >= 2 || return false
    else
        @inbounds (ws.rem_deg[u] >= 1 && ws.rem_deg[v] >= 1) || return false
        if spec.forbid_parallel_pairs && has_any_pair_edge(ws, u, v)
            return false
        end
    end
    cu = @inbounds spec.problem_colors[u]
    cv = @inbounds spec.problem_colors[v]
    ns = spec.ns
    nt = spec.nt
    rem_src = ws.rem_src
    rem_tgt = ws.rem_tgt
    is_loop = u == v
    @inbounds for sc in 1:ns
        rem_src[u, sc] > 0 || continue
        for tc in 1:nt
            rem_tgt[v, tc] > 0 || continue
            ok = is_loop ? spec.loops_dir[cu, sc, tc] : spec.allowed_dir[cu, sc, cv, tc]
            ok || continue
            if spec.eff_max_mult < typemax(Int)
                gamma = sc + (tc - 1) * ns
                idx = lookup_edge(ws, u, v, gamma)
                idx > 0 && ws.e_mult[idx] >= spec.eff_max_mult && continue
            end
            return true
        end
    end
    return false
end

@inline function emit_admissible_edges!(
    ::Val{false}, ws::AugmentationWorkspace, spec::EdgeProblemSpec, u::Int, v::Int
)::Nothing
    pair_is_admissible(Val(false), ws, spec, u, v) || return nothing
    src, dst = u <= v ? (u, v) : (v, u)
    push!(ws.cand_u, src)
    push!(ws.cand_v, dst)
    push!(ws.cand_c, 1)
    return nothing
end

@inline function emit_admissible_edges!(
    ::Val{true}, ws::AugmentationWorkspace, spec::EdgeProblemSpec, u::Int, v::Int
)::Nothing
    if u == v
        spec.eff_allow_loops || return nothing
        @inbounds ws.rem_deg[u] >= 2 || return nothing
    else
        @inbounds (ws.rem_deg[u] >= 1 && ws.rem_deg[v] >= 1) || return nothing
        if spec.forbid_parallel_pairs && has_any_pair_edge(ws, u, v)
            return nothing
        end
    end
    cu = @inbounds spec.problem_colors[u]
    cv = @inbounds spec.problem_colors[v]
    ns = spec.ns
    nt = spec.nt
    rem_src = ws.rem_src
    rem_tgt = ws.rem_tgt
    is_loop = u == v
    @inbounds for sc in 1:ns
        rem_src[u, sc] > 0 || continue
        for tc in 1:nt
            rem_tgt[v, tc] > 0 || continue
            ok = if is_loop
                spec.loops_dir[cu, sc, tc]
            else
                spec.allowed_dir[cu, sc, cv, tc]
            end
            ok || continue
            gamma = sc + (tc - 1) * ns
            if spec.eff_max_mult < typemax(Int)
                idx = lookup_edge(ws, u, v, gamma)
                idx > 0 && ws.e_mult[idx] >= spec.eff_max_mult && continue
            end
            push!(ws.cand_u, u)
            push!(ws.cand_v, v)
            push!(ws.cand_c, gamma)
        end
    end
    return nothing
end

function compute_untouched_representatives!(
    ws::AugmentationWorkspace{D}, spec::EdgeProblemSpec{D}
)::Nothing where {D}
    first_u = ws.first_untouched
    second_u = ws.second_untouched
    active = ws.active
    koff = spec.kappa_offsets
    kmem = spec.kappa_members
    @inbounds for k in 1:spec.num_kappa
        f1 = 0
        f2 = 0
        for idx in koff[k]:(koff[k + 1] - 1)
            v = kmem[idx]
            active[v] && continue
            if f1 == 0
                f1 = v
            else
                f2 = v
                break
            end
        end
        first_u[k] = f1
        second_u[k] = f2
    end
    return nothing
end

function generate_candidates!(
    ws::AugmentationWorkspace{D}, spec::EdgeProblemSpec{D}, G_x::AutomorphismGroup
)::Nothing where {D}
    active_list = ws.active_list
    na = length(active_list)
    trivial = has_trivial_automorphisms(G_x)
    vorbs = orbits(G_x)

    # Case 1: Both endpoints active (u, v in A(X)).
    if na > 0
        if trivial
            @inbounds for au in 1:na
                u = active_list[au]
                ws.rem_deg[u] > 0 || continue
                av_start = D ? 1 : au
                for av in av_start:na
                    v = active_list[av]
                    ws.rem_deg[v] > 0 || continue
                    emit_admissible_edges!(Val(D), ws, spec, u, v)
                end
            end
        else
            needed = na * na
            pair_seen = ws.pair_seen
            old_pair_len = length(pair_seen)
            if old_pair_len < needed
                resize!(pair_seen, needed)
                @inbounds for i in (old_pair_len + 1):needed
                    pair_seen[i] = 0
                end
            end
            ws.pair_stamp += 1
            if ws.pair_stamp == typemax(Int)
                fill!(pair_seen, 0)
                ws.pair_stamp = 1
            end
            stamp = ws.pair_stamp
            pqueue = ws.pair_queue
            gens = sparse_generators(G_x)
            ng = length(gens)

            @inbounds for au in 1:na
                u = active_list[au]
                ws.rem_deg[u] > 0 || continue
                av_start = D ? 1 : au
                for av in av_start:na
                    v = active_list[av]
                    ws.rem_deg[v] > 0 || continue
                    code0 = (au - 1) * na + av
                    pair_seen[code0] == stamp && continue
                    # G_x preserves vertex colors, remaining degrees/ports, multiplicities,
                    # and loop/parallel status, so an entire orbit is admissible or not.
                    pair_is_admissible(Val(D), ws, spec, u, v) || continue

                    # Mark entire G_x-orbit of pair (au, av) in pair_seen.
                    pair_seen[code0] = stamp
                    empty!(pqueue)
                    push!(pqueue, code0)
                    qhead = 1
                    while qhead <= length(pqueue)
                        code = pqueue[qhead]
                        qhead += 1
                        a1 = div(code - 1, na) + 1
                        b1 = code - (a1 - 1) * na
                        for k in 1:ng
                            gen = gens[k]
                            a2 = gen[a1]
                            b2 = gen[b1]
                            if !D && a2 > b2
                                a2, b2 = b2, a2
                            end
                            code2 = (a2 - 1) * na + b2
                            if pair_seen[code2] != stamp
                                pair_seen[code2] = stamp
                                push!(pqueue, code2)
                            end
                        end
                    end
                    if !D
                        src, dst = u <= v ? (u, v) : (v, u)
                        push!(ws.cand_u, src)
                        push!(ws.cand_v, dst)
                        push!(ws.cand_c, 1)
                    else
                        emit_admissible_edges!(Val(true), ws, spec, u, v)
                    end
                end
            end
        end
    end

    # Compute first/second untouched vertex per kappa-class.
    compute_untouched_representatives!(ws, spec)
    first_u = ws.first_untouched
    second_u = ws.second_untouched

    # Case 2: One endpoint active (u in A(X)), one endpoint untouched (v not in A(X)).
    if na > 0
        @inbounds for au in 1:na
            (!trivial && vorbs[au] != au) && continue
            u = active_list[au]
            ws.rem_deg[u] > 0 || continue
            for k in 1:spec.num_kappa
                v = first_u[k]
                v == 0 && continue
                ws.rem_deg[v] > 0 || continue
                emit_admissible_edges!(Val(D), ws, spec, u, v)
                if D
                    emit_admissible_edges!(Val(D), ws, spec, v, u)
                end
            end
        end
    end

    # Case 3: Both endpoints untouched (allowed in AnyConnectivity, or at depth 0 with no fixed root).
    if spec.connectivity == AnyConnectivity || (ws.num_edges == 0 && spec.root_vertex == 0)
        @inbounds for k1 in 1:spec.num_kappa
            u1 = first_u[k1]
            u1 == 0 && continue
            ws.rem_deg[u1] > 0 || continue
            # Self-loop on u1.
            emit_admissible_edges!(Val(D), ws, spec, u1, u1)
            # Same-class pair (u1, u2).
            u2 = second_u[k1]
            if u2 != 0 && ws.rem_deg[u2] > 0
                emit_admissible_edges!(Val(D), ws, spec, u1, u2)
            end
            # Cross-class pair (u1, v1).
            k2_start = D ? 1 : (k1 + 1)
            for k2 in k2_start:spec.num_kappa
                k2 == k1 && continue
                v1 = first_u[k2]
                v1 == 0 && continue
                ws.rem_deg[v1] > 0 || continue
                emit_admissible_edges!(Val(D), ws, spec, u1, v1)
            end
        end
    end
    return nothing
end

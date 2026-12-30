# --- Stabilizer-chain canonical edge-decoration engine ---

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
    # For each slot `j in 1:n_slots`, points `a < j` linked by a pure transposition `(a, j)`.
    trans_prev::Vector{Int}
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
            zeros(Int, max(0, n_slots)),
        )
    end

    G_raw = bsgs(n_slots, slot_gens)
    if has_trivial_automorphisms(G_raw)
        return StabilizerDecorationGroup(
            n_slots,
            true,
            G_raw,
            Vector{Vector{Int32}}(),
            ones(Int, n_slots + 1),
            Int[],
            zeros(Int, n_slots),
        )
    end
    G = bsgs_rebase_increasing(G_raw)

    # Extract dense strong generators and detect pure transpositions.
    num_gens = length(G.gen_offsets) - 1
    dense_gens = Vector{Vector{Int32}}()
    sizehint!(dense_gens, num_gens)
    trans_prev = zeros(Int, n_slots)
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
        if hi - lo + 1 == 2
            a = Int(G.gen_domain[lo])
            b = Int(G.gen_domain[lo + 1])
            if Int(G.gen_images[lo]) == b && Int(G.gen_images[lo + 1]) == a
                lo_pt = min(a, b)
                hi_pt = max(a, b)
                if trans_prev[hi_pt] < lo_pt
                    trans_prev[hi_pt] = lo_pt
                end
            end
        end
    end
    # Also scan input `slot_gens` for pure transpositions.
    @inbounds for sg in slot_gens
        moved_a = 0
        moved_b = 0
        moved_count = 0
        for i in 1:n_slots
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
            if trans_prev[moved_b] < moved_a
                trans_prev[moved_b] = moved_a
            end
        end
    end

    # For each slot `j`, collect all base points `b < j` such that `j in orb(G^(lvl), b)`.
    # Since `G^(lvl)` fixes `1:(b - 1)`, `u_j in G^(lvl)` maps `b -> j`, forcing `vals[j] >= vals[b]`
    # for any fixed-palette lex-min assignment `vals`.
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
        n_slots, false, G, dense_gens, orb_lower_offsets, orb_lower_bases, trans_prev
    )
end

@inline function decoration_slot_lower_bound(
    grp::StabilizerDecorationGroup, vals::Vector{Int}, idx::Int, min_val::Int
)::Int
    grp.is_trivial && return min_val
    lo = min_val
    @inbounds begin
        tp = grp.trans_prev[idx]
        if tp > 0
            vt = vals[tp]
            vt > lo && (lo = vt)
        end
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
    stab_list::Vector{Vector{Int32}}
    local_stab::Vector{Vector{Int}}
    cmap::Vector{Int}
    assigned_colors::Vector{Int}
end

function DecorationLexWorkspace(n_slots::Int, max_levels::Int, max_colors::Int)
    cap_n = max(1, n_slots)
    cap_l = max(1, max_levels)
    cap_c = max(2, max_colors)
    perm_stack = [Vector{Int32}(undef, cap_n) for _ in 1:(cap_l + 1)]
    ties_stack = [Int[] for _ in 1:cap_l]
    skip_stamp = [zeros(Int, cap_n) for _ in 1:cap_l]
    skip_stamp_val = zeros(Int, cap_l)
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
        Vector{Vector{Int32}}(),
        local_stab,
        zeros(Int, cap_c),
        Vector{Int}(undef, cap_n),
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

function seed_prefix_stabilizers!(
    ws::DecorationLexWorkspace, grp::StabilizerDecorationGroup, vals::Vector{Int}, k::Int
)::Nothing
    stab = ws.stab_list
    empty!(stab)
    @inbounds for g in grp.dense_gens
        if is_prefix_stabilizer_fixed(g, vals, k)
            push!(stab, g)
            length(stab) >= 64 && break
        end
    end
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
    stab_list = ws.stab_list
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
            v = Int(stab_list[sid][u])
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
        if color_sym && cur_top > assigned_top
            @inbounds for idx in (assigned_top + 1):cur_top
                cmap[assigned[idx]] = 0
            end
        end
        return status > 0
    end

    # Step 2: If all positions `1..k` matched, record `p` as a discovered prefix automorphism.
    if pos > k
        if length(ws.stab_list) < 64 && !is_identity_perm32(p, grp.n_slots)
            push!(ws.stab_list, copy(p))
        end
        if color_sym && cur_top > assigned_top
            @inbounds for idx in (assigned_top + 1):cur_top
                cmap[assigned[idx]] = 0
            end
        end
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
        if color_sym && cur_top > assigned_top
            @inbounds for idx in (assigned_top + 1):cur_top
                cmap[assigned[idx]] = 0
            end
        end
        return false
    end

    # Pass 2: Recurse on exact ties, pruning equivalent images via `Stab(vals[1..k])_{p[1..b-1]}`.
    if !isempty(ties)
        local_ids = @inbounds ws.local_stab[lvl]
        empty!(local_ids)
        stab_list = ws.stab_list
        known_stab_count = length(stab_list)
        @inbounds for sid in 1:known_stab_count
            s = stab_list[sid]
            fixes = true
            for i in 1:(b - 1)
                pi = Int(p[i])
                if Int(s[pi]) != pi
                    fixes = false
                    break
                end
            end
            fixes && push!(local_ids, sid)
        end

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

            # Refresh `local_ids` if recursive calls discovered new stabilizers.
            cur_stab_count = length(stab_list)
            if cur_stab_count > known_stab_count
                for sid in (known_stab_count + 1):cur_stab_count
                    s = stab_list[sid]
                    fixes = true
                    for i in 1:(b - 1)
                        pi = Int(p[i])
                        if Int(s[pi]) != pi
                            fixes = false
                            break
                        end
                    end
                    fixes && push!(local_ids, sid)
                end
                known_stab_count = cur_stab_count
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
                if color_sym && cur_top > assigned_top
                    for idx in (assigned_top + 1):cur_top
                        cmap[assigned[idx]] = 0
                    end
                end
                return false
            end

            # Mark the entire local-stabilizer orbit of `q` as already verified.
            cur_stab_count = length(stab_list)
            if cur_stab_count > known_stab_count
                for sid in (known_stab_count + 1):cur_stab_count
                    s = stab_list[sid]
                    fixes = true
                    for i in 1:(b - 1)
                        pi = Int(p[i])
                        if Int(s[pi]) != pi
                            fixes = false
                            break
                        end
                    end
                    fixes && push!(local_ids, sid)
                end
                known_stab_count = cur_stab_count
            end
            mark_local_stabilizer_orbit!(ws, lvl, q, local_ids, cur_stamp)
        end
    end

    if color_sym && cur_top > assigned_top
        @inbounds for idx in (assigned_top + 1):cur_top
            cmap[assigned[idx]] = 0
        end
    end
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

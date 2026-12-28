# --- Fast bitset graph utilities (n <= 64) ---

function colored_graph_from_adjacency64(
    adj::Vector{UInt64}, colors::Vector{Int}, n::Int, num_edges::Int
)::ColoredGraph
    offsets = Vector{Int}(undef, n + 1)
    targets = Vector{Int}(undef, num_edges)
    edge_colors = ones(Int, num_edges)
    multiplicities = ones(Int, num_edges)
    pos = 1
    @inbounds for u in 1:n
        offsets[u] = pos
        upper = u < 64 ? (adj[u] & (~UInt64(0) << u)) : UInt64(0)
        while !iszero(upper)
            v = trailing_zeros(upper) + 1
            upper &= upper - UInt64(1)
            targets[pos] = v
            pos += 1
        end
    end
    @inbounds offsets[n + 1] = pos
    return ColoredGraph(
        copy(colors), offsets, targets, edge_colors, multiplicities, num_edges
    )
end

@inline function is_connected_without64(adj::Vector{UInt64}, k::Int, skip::Int)::Bool
    k <= 2 && return true
    skip_bit = UInt64(1) << (skip - 1)
    target = (packed_all_mask(UInt64, k)) & ~skip_bit
    start = skip == 1 ? 2 : 1
    visited = UInt64(1) << (start - 1)
    frontier = visited
    @inbounds while !iszero(frontier)
        next_front = UInt64(0)
        fw = frontier
        while !iszero(fw)
            v = trailing_zeros(fw) + 1
            fw &= fw - UInt64(1)
            next_front |= adj[v]
        end
        frontier = (next_front & target) & ~visited
        visited |= frontier
        visited == target && return true
    end
    return visited == target
end

@inline function count_components64(adj::Vector{UInt64}, k::Int)::Int
    k == 0 && return 0
    remaining = packed_all_mask(UInt64, k)
    count = 0
    @inbounds while !iszero(remaining)
        count += 1
        start_bit = remaining & (~remaining + UInt64(1))
        visited = start_bit
        frontier = start_bit
        while !iszero(frontier)
            next_front = UInt64(0)
            fw = frontier
            while !iszero(fw)
                v = trailing_zeros(fw) + 1
                fw &= fw - UInt64(1)
                next_front |= adj[v]
            end
            frontier = (next_front & remaining) & ~visited
            visited |= frontier
        end
        remaining &= ~visited
    end
    return count
end

@inline function local_vertex_score64(
    adj::Vector{UInt64}, deg::Vector{Int}, colors::Vector{Int}, v::Int
)::UInt64
    s1 = UInt64(0)
    s2 = UInt64(0)
    sc = UInt64(0)
    nb = @inbounds adj[v]
    @inbounds while !iszero(nb)
        w = trailing_zeros(nb) + 1
        nb &= nb - UInt64(1)
        dw = UInt64(deg[w])
        s1 += dw
        s2 += dw * dw
        sc += UInt64(colors[w]) * (dw + UInt64(1))
    end
    return (s1 << 42) | ((s2 & UInt64(0x1fffff)) << 21) | (sc & UInt64(0x1fffff))
end

@inline function apply_permutation_mask64(mask::UInt64, perm::Vector{Int})::UInt64
    out = UInt64(0)
    m = mask
    @inbounds while !iszero(m)
        v = trailing_zeros(m) + 1
        m &= m - UInt64(1)
        out |= UInt64(1) << (perm[v] - 1)
    end
    return out
end

# --- Workspace for n <= 64 vertex-augmentation CCP ---

mutable struct AugmentationWorkspace64
    canon_ws::CanonicalizationWorkspace
    adj::Vector{UInt64}
    deg::Vector{Int}
    forbid_levels::Vector{Vector{UInt64}}
    twin_tail_levels::Vector{Vector{UInt64}}
    twin_class_masks::Vector{Vector{UInt64}}
    twin_prefix_offsets::Vector{Vector{Int}}
    twin_prefix_table::Vector{Vector{UInt64}}
    twin_id::Vector{Int}
    twin_rep::Vector{Int}
    quotient_gens_levels::Vector{Vector{Vector{Int}}}
    orbit_queue::Vector{UInt64}
    orbit_seen::Set{UInt64}
    disc::Vector{Int}
    low::Vector{Int}
    tparent::Vector{Int}
    titer::Vector{UInt64}
    tstack::Vector{Int}
    tchild_count::Vector{Int}
    cand_r1::Vector{Int}
    cand_r2::Vector{Int}
    frontier_counter::Int
end

function AugmentationWorkspace64(n::Int)
    cap = max(n, 2)
    canon_ws = CanonicalizationWorkspace()
    reserve!(canon_ws, cap)
    ensure_packed64!(canon_ws.kernels[1])
    forbid_levels = Vector{Vector{UInt64}}(undef, cap)
    twin_tail_levels = Vector{Vector{UInt64}}(undef, cap)
    twin_class_masks = Vector{Vector{UInt64}}(undef, cap)
    twin_prefix_offsets = Vector{Vector{Int}}(undef, cap)
    twin_prefix_table = Vector{Vector{UInt64}}(undef, cap)
    quotient_gens_levels = Vector{Vector{Vector{Int}}}(undef, cap)
    @inbounds for i in 1:cap
        forbid_levels[i] = zeros(UInt64, cap)
        twin_tail_levels[i] = zeros(UInt64, cap)
        twin_class_masks[i] = UInt64[]
        twin_prefix_offsets[i] = Int[]
        twin_prefix_table[i] = UInt64[]
        quotient_gens_levels[i] = Vector{Vector{Int}}()
    end
    return AugmentationWorkspace64(
        canon_ws,
        zeros(UInt64, cap),
        zeros(Int, cap),
        forbid_levels,
        twin_tail_levels,
        twin_class_masks,
        twin_prefix_offsets,
        twin_prefix_table,
        zeros(Int, cap),
        zeros(Int, cap),
        quotient_gens_levels,
        UInt64[],
        Set{UInt64}(),
        zeros(Int, cap),
        zeros(Int, cap),
        zeros(Int, cap),
        zeros(UInt64, cap),
        zeros(Int, cap),
        zeros(Int, cap),
        Int[],
        Int[],
        0,
    )
end

# Iterative Tarjan articulation-point detector returning the bitmask of non-cut-vertices.
function noncut_mask_tarjan64!(ws::AugmentationWorkspace64, k::Int)::UInt64
    k <= 2 && return packed_all_mask(UInt64, k)
    adj = ws.adj
    disc = ws.disc
    low = ws.low
    tparent = ws.tparent
    titer = ws.titer
    tstack = ws.tstack
    tchild_count = ws.tchild_count
    @inbounds for v in 1:k
        disc[v] = 0
        tparent[v] = 0
        tchild_count[v] = 0
    end
    cut_mask = UInt64(0)
    timer = 1
    @inbounds begin
        disc[1] = 1
        low[1] = 1
        titer[1] = adj[1]
        tstack[1] = 1
    end
    top = 1
    @inbounds while top > 0
        u = tstack[top]
        rem = titer[u]
        if !iszero(rem)
            v = trailing_zeros(rem) + 1
            titer[u] = rem & (rem - UInt64(1))
            if disc[v] == 0
                tparent[v] = u
                tchild_count[u] += 1
                timer += 1
                disc[v] = timer
                low[v] = timer
                titer[v] = adj[v]
                top += 1
                tstack[top] = v
            elseif v != tparent[u]
                dv = disc[v]
                dv < low[u] && (low[u] = dv)
            end
        else
            top -= 1
            p = tparent[u]
            if p != 0
                lu = low[u]
                lu < low[p] && (low[p] = lu)
                if p != 1 && lu >= disc[p]
                    cut_mask |= UInt64(1) << (p - 1)
                end
            end
        end
    end
    @inbounds if tchild_count[1] > 1
        cut_mask |= UInt64(1)
    end
    return packed_all_mask(UInt64, k) & ~cut_mask
end

function packed_canonicalize_and_automorphisms64!(
    ws::AugmentationWorkspace64,
    k::Int,
    colors::Vector{Int},
    find_canonical::Bool,
    record_gens::Bool,
)::Int
    kernel = ws.canon_ws.kernels[1]
    buffer = ws.canon_ws.buffers[1]
    general = kernel.general
    p64 = ensure_packed64!(kernel)
    out_rows = p64.out_rows
    adj = ws.adj
    deg = ws.deg
    max_deg = 0
    @inbounds for v in 1:k
        out_rows[v] = adj[v]
        dv = deg[v]
        dv > max_deg && (max_deg = dv)
    end
    p64.symmetric = true
    p64.max_out_degree = max_deg
    p64.n = k

    general.recording = record_gens
    general.find_canonical = find_canonical
    general.known_twin_free = false
    record_gens && clear_recorded!(general)
    try
        canonicalize_directed_packed!(buffer, general, p64, k, view(colors, 1:k))
    finally
        general.recording = false
        general.find_canonical = true
        general.known_twin_free = false
    end
    return buffer.automorphism_order
end

function extract_generators_from_workspace64(
    ws::AugmentationWorkspace64, k::Int, order::Int
)::Vector{Vector{Int}}
    isone(order) && return Vector{Vector{Int}}()
    general = ws.canon_ws.kernels[1].general
    rec_off = general.recorded_offsets
    rec_dom = general.recorded_domain
    rec_img = general.recorded_images
    ngens = length(rec_off) - 1
    ngens <= 0 && return Vector{Vector{Int}}()
    out = Vector{Vector{Int}}()
    sizehint!(out, ngens)
    @inbounds for gidx in 1:ngens
        lo = rec_off[gidx]
        hi = rec_off[gidx + 1] - 1
        hi < lo && continue
        p = collect(1:k)
        moved = false
        for idx in lo:hi
            u = Int(rec_dom[idx])
            v = Int(rec_img[idx])
            if 1 <= u <= k && u != v
                p[u] = v
                moved = true
            end
        end
        moved && push!(out, p)
    end
    return out
end

# Compute twin equivalence classes on vertices 1:m and quotient generators modulo the normal
# twin-permutation subgroup.
function prepare_twins_and_quotient64!(
    ws::AugmentationWorkspace64,
    k::Int,
    m::Int,
    colors::Vector{Int},
    gens::Vector{Vector{Int}},
)::Int
    tail_masks = ws.twin_tail_levels[k]
    c_masks = ws.twin_class_masks[k]
    p_offsets = ws.twin_prefix_offsets[k]
    p_table = ws.twin_prefix_table[k]
    q_gens = ws.quotient_gens_levels[k]
    empty!(c_masks)
    empty!(p_offsets)
    empty!(p_table)
    empty!(q_gens)
    @inbounds for u in 1:m
        tail_masks[u] = UInt64(0)
    end
    isempty(gens) && return 0

    adj = ws.adj
    twin_id = ws.twin_id
    twin_rep = ws.twin_rep
    num_classes = 0
    @inbounds for u in 1:m
        au = adj[u]
        au_closed = au | (UInt64(1) << (u - 1))
        cu = colors[u]
        found = 0
        for cid in 1:num_classes
            r = twin_rep[cid]
            colors[r] == cu || continue
            ar = adj[r]
            if au == ar || au_closed == (ar | (UInt64(1) << (r - 1)))
                found = cid
                break
            end
        end
        if found == 0
            num_classes += 1
            twin_rep[num_classes] = u
            twin_id[u] = num_classes
        else
            twin_id[u] = found
        end
    end

    # Build tail masks and non-trivial twin class normalization tables.
    n_nontrivial = 0
    @inbounds for cid in 1:num_classes
        cmask = UInt64(0)
        cnt = 0
        for u in 1:m
            if twin_id[u] == cid
                cmask |= UInt64(1) << (u - 1)
                cnt += 1
            end
        end
        cnt >= 2 || continue
        n_nontrivial += 1
        push!(c_masks, cmask)
        push!(p_offsets, length(p_table))
        prefix = UInt64(0)
        rem = cmask
        while !iszero(rem)
            v = trailing_zeros(rem) + 1
            v_bit = UInt64(1) << (v - 1)
            rem &= ~v_bit
            tail_masks[v] = rem
            prefix |= v_bit
            push!(p_table, prefix)
        end
    end

    # Keep only generators that move at least one vertex across distinct twin classes.
    @inbounds for g in gens
        crosses = false
        for u in 1:m
            if twin_id[g[u]] != twin_id[u]
                crosses = true
                break
            end
        end
        crosses && push!(q_gens, g)
    end
    return n_nontrivial
end

@inline function twin_normalize64(
    mask::UInt64,
    n_nontrivial::Int,
    c_masks::Vector{UInt64},
    p_offsets::Vector{Int},
    p_table::Vector{UInt64},
)::UInt64
    out = mask
    @inbounds for ci in 1:n_nontrivial
        cm = c_masks[ci]
        sub = out & cm
        if !iszero(sub)
            r = count_ones(sub)
            out = (out & ~cm) | p_table[p_offsets[ci] + r]
        end
    end
    return out
end

function is_orbit_min_subset64!(
    ws::AugmentationWorkspace64, subset::UInt64, k::Int, n_nontrivial::Int
)::Bool
    q_gens = ws.quotient_gens_levels[k]
    isempty(q_gens) && return true
    c_masks = ws.twin_class_masks[k]
    p_offsets = ws.twin_prefix_offsets[k]
    p_table = ws.twin_prefix_table[k]

    # Quick single-step check against generators before touching the BFS set.
    @inbounds for g in q_gens
        nxt = apply_permutation_mask64(subset, g)
        if n_nontrivial > 0
            nxt = twin_normalize64(nxt, n_nontrivial, c_masks, p_offsets, p_table)
        end
        nxt < subset && return false
    end

    queue = ws.orbit_queue
    seen = ws.orbit_seen
    empty!(queue)
    empty!(seen)
    push!(queue, subset)
    push!(seen, subset)
    head = 1
    @inbounds while head <= length(queue)
        cur = queue[head]
        head += 1
        for g in q_gens
            nxt = apply_permutation_mask64(cur, g)
            if n_nontrivial > 0
                nxt = twin_normalize64(nxt, n_nontrivial, c_masks, p_offsets, p_table)
            end
            nxt < subset && return false
            if !(nxt in seen)
                push!(seen, nxt)
                push!(queue, nxt)
            end
        end
    end
    return true
end

function precompute_girth_forbid64!(
    ws::AugmentationWorkspace64, k::Int, m::Int, min_girth::Int
)
    forbid = ws.forbid_levels[k]
    adj = ws.adj
    if min_girth <= 3
        @inbounds for u in 1:m
            forbid[u] = UInt64(0)
        end
        return nothing
    elseif min_girth == 4
        @inbounds for u in 1:m
            forbid[u] = adj[u]
        end
        return nothing
    end
    # General girth g >= 5: forbid all vertices within BFS distance <= g - 3 of u.
    max_dist = min_girth - 3
    @inbounds for u in 1:m
        visited = UInt64(1) << (u - 1)
        frontier = adj[u]
        visited |= frontier
        step = 1
        while step < max_dist && !iszero(frontier)
            next_front = UInt64(0)
            fw = frontier
            while !iszero(fw)
                w = trailing_zeros(fw) + 1
                fw &= fw - UInt64(1)
                next_front |= adj[w]
            end
            frontier = next_front & ~visited
            visited |= frontier
            step += 1
        end
        forbid[u] = visited & ~(UInt64(1) << (u - 1))
    end
    return nothing
end

# --- Frontier snapshots for deterministic multi-threading ---

struct FrontierNode64
    k::Int
    num_edges::Int
    nc_mask::UInt64
    adj::Vector{UInt64}
    deg::Vector{Int}
    gens::Vector{Vector{Int}}
    has_aut::Bool
    aut_order::Int
end

# --- Leaf handlers (concrete functor structs for strict type stability) ---

struct EmitSimpleCallback{F}
    f::F
end

@inline function (cb::EmitSimpleCallback)(
    ws::AugmentationWorkspace64,
    plan::SimpleAugmentationPlan,
    num_edges::Int,
    ::Bool,
    ::Int,
    ::Vector{Vector{Int}},
)::Nothing
    g = colored_graph_from_adjacency64(ws.adj, plan.colors, plan.n, num_edges)
    cb.f(canonical_form(g, canonicalize!(ws.canon_ws, g)))
    return nothing
end

struct CollectSimpleCanonical
    out::Vector{ColoredGraph}
end

@inline function (cb::CollectSimpleCanonical)(
    ws::AugmentationWorkspace64,
    plan::SimpleAugmentationPlan,
    num_edges::Int,
    ::Bool,
    ::Int,
    ::Vector{Vector{Int}},
)::Nothing
    g = colored_graph_from_adjacency64(ws.adj, plan.colors, plan.n, num_edges)
    push!(cb.out, canonical_form(g, canonicalize!(ws.canon_ws, g)))
    return nothing
end

struct FrontierCollector64
    nodes::Vector{FrontierNode64}
end

struct NoFrontierSink end

# --- Core recursive McKay CCP search (n <= 64) ---

function test_and_recurse64!(
    ws::AugmentationWorkspace64,
    plan::SimpleAugmentationPlan,
    k::Int,
    subset::UInt64,
    d::Int,
    cur_edges::Int,
    nc_X::UInt64,
    n_nontrivial::Int,
    has_shard::Bool,
    shard_res::Int,
    shard_mod::Int,
    frontier_sink::FS,
    leaf_cb::CB,
    need_leaf_aut::Bool,
)::Nothing where {FS,CB}
    # Step 1: Parent-automorphism orbit deduplication.
    is_orbit_min_subset64!(ws, subset, k, n_nontrivial) || return nothing

    m = k - 1
    adj = ws.adj
    deg = ws.deg
    colors = plan.colors
    bit_k = UInt64(1) << (k - 1)
    new_edges = cur_edges + d

    # Step 2: Apply vertex k with neighborhood `subset`.
    @inbounds begin
        adj[k] = subset
        deg[k] = d
        rem = subset
        while !iszero(rem)
            u = trailing_zeros(rem) + 1
            rem &= rem - UInt64(1)
            adj[u] |= bit_k
            deg[u] += 1
        end
    end

    # Step 3: Connectivity feasibility for multi-colored Connected graphs.
    accepted = true
    if plan.connectivity == Connected && !plan.connected_mode
        ncomp = count_components64(adj, k)
        if ncomp - 1 > @inbounds plan.max_comp_merges[k]
            accepted = false
        end
    end

    # Step 4: Tiered McKay canonical deletion test (Tier 0a -> Tier 0b -> Tier 1/2).
    has_aut = false
    aut_order = 1
    gens_Y = Vector{Vector{Int}}()

    if accepted
        cand_r1 = ws.cand_r1
        empty!(cand_r1)
        if plan.connected_mode
            if k == 2
                push!(cand_r1, 1)
                push!(cand_r1, 2)
            else
                known_nc = d >= 2 ? nc_X : (nc_X & ~subset)
                rem_nc = known_nc
                @inbounds while !iszero(rem_nc)
                    v = trailing_zeros(rem_nc) + 1
                    rem_nc &= rem_nc - UInt64(1)
                    dv = deg[v]
                    if dv > d
                        accepted = false
                        break
                    elseif dv == d
                        push!(cand_r1, v)
                    end
                end
                if accepted
                    # Check vertices that were cut-vertices of X; only those with deg >= d matter.
                    cut_X = packed_all_mask(UInt64, m) & ~nc_X
                    @inbounds while !iszero(cut_X)
                        u = trailing_zeros(cut_X) + 1
                        cut_X &= cut_X - UInt64(1)
                        du = deg[u]
                        du < d && continue
                        if is_connected_without64(adj, k, u)
                            if du > d
                                accepted = false
                                break
                            else
                                push!(cand_r1, u)
                            end
                        end
                    end
                end
                accepted && push!(cand_r1, k)
            end
        else
            rem_same = @inbounds plan.same_color_mask[k]
            @inbounds while !iszero(rem_same)
                v = trailing_zeros(rem_same) + 1
                rem_same &= rem_same - UInt64(1)
                dv = deg[v]
                if dv > d
                    accepted = false
                    break
                elseif dv == d
                    push!(cand_r1, v)
                end
            end
            accepted && push!(cand_r1, k)
        end

        # Tier 0b: Neighbor-degree local invariant on ties in R_1(Y).
        if accepted && length(cand_r1) > 1
            cand_r2 = ws.cand_r2
            empty!(cand_r2)
            score_k = local_vertex_score64(adj, deg, colors, k)
            @inbounds for idx in 1:(length(cand_r1) - 1)
                v = cand_r1[idx]
                sv = local_vertex_score64(adj, deg, colors, v)
                if sv > score_k
                    accepted = false
                    break
                elseif sv == score_k
                    push!(cand_r2, v)
                end
            end
            if accepted && !isempty(cand_r2)
                push!(cand_r2, k)
                # Tier 1/2: Exact canonicalization + automorphism orbit test.
                # Recording mode guarantees `orbit_parent` is populated for every vertex.
                record_now = (k < plan.n) || need_leaf_aut
                aut_order = packed_canonicalize_and_automorphisms64!(
                    ws, k, colors, true, true
                )
                has_aut = true
                buffer = ws.canon_ws.buffers[1]
                general = ws.canon_ws.kernels[1].general
                best_rank = -1
                best_v = 0
                @inbounds for v in cand_r2
                    rk = buffer.old_to_canonical[v]
                    if rk > best_rank
                        best_rank = rk
                        best_v = v
                    end
                end
                if isone(aut_order)
                    accepted = (best_v == k)
                else
                    accepted =
                        directed_orbit_root(general, best_v) ==
                        directed_orbit_root(general, k)
                end
                if accepted && record_now
                    gens_Y = extract_generators_from_workspace64(ws, k, aut_order)
                end
            end
        end
    end

    # Step 5: Handle accepted child Y.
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
            if frontier_sink isa FrontierCollector64 && k == plan.k_split
                nc_Y = if (plan.connected_mode && k < plan.n)
                    noncut_mask_tarjan64!(ws, k)
                else
                    UInt64(0)
                end
                if k < plan.n && !has_aut
                    aut_order = packed_canonicalize_and_automorphisms64!(
                        ws, k, colors, false, true
                    )
                    gens_Y = extract_generators_from_workspace64(ws, k, aut_order)
                    has_aut = true
                end
                push!(
                    frontier_sink.nodes,
                    FrontierNode64(
                        k, new_edges, nc_Y, adj[1:k], deg[1:k], gens_Y, has_aut, aut_order
                    ),
                )
            elseif k == plan.n
                leaf_cb(ws, plan, new_edges, has_aut, aut_order, gens_Y)
            else
                nc_Y = plan.connected_mode ? noncut_mask_tarjan64!(ws, k) : UInt64(0)
                if !has_aut
                    aut_order = packed_canonicalize_and_automorphisms64!(
                        ws, k, colors, false, true
                    )
                    gens_Y = extract_generators_from_workspace64(ws, k, aut_order)
                end
                expand_node64!(
                    ws,
                    plan,
                    k + 1,
                    new_edges,
                    nc_Y,
                    gens_Y,
                    has_shard,
                    shard_res,
                    shard_mod,
                    frontier_sink,
                    leaf_cb,
                    need_leaf_aut,
                )
            end
        end
    end

    # Step 6: Undo vertex k cleanly.
    @inbounds begin
        adj[k] = UInt64(0)
        deg[k] = 0
        rem = subset
        while !iszero(rem)
            u = trailing_zeros(rem) + 1
            rem &= rem - UInt64(1)
            adj[u] &= ~bit_k
            deg[u] -= 1
        end
    end
    return nothing
end

function choose_subsets64!(
    ws::AugmentationWorkspace64,
    plan::SimpleAugmentationPlan,
    k::Int,
    need::Int,
    avail::UInt64,
    chosen::UInt64,
    target_d::Int,
    cur_edges::Int,
    nc_X::UInt64,
    n_nontrivial::Int,
    base_deficit::Int,
    under_min_mask::UInt64,
    has_shard::Bool,
    shard_res::Int,
    shard_mod::Int,
    frontier_sink::FS,
    leaf_cb::CB,
    need_leaf_aut::Bool,
)::Nothing where {FS,CB}
    if need == 0
        # Hereditary min_degree deficit check: |E(Y)| + E_needed(Y) <= max_edges.
        if base_deficit > 0 || target_d < plan.min_degree
            new_deficit =
                base_deficit - count_ones(chosen & under_min_mask) +
                max(0, plan.min_degree - target_d)
            cur_edges + target_d + new_deficit <= plan.max_edges || return nothing
        end
        test_and_recurse64!(
            ws,
            plan,
            k,
            chosen,
            target_d,
            cur_edges,
            nc_X,
            n_nontrivial,
            has_shard,
            shard_res,
            shard_mod,
            frontier_sink,
            leaf_cb,
            need_leaf_aut,
        )
        return nothing
    end
    count_ones(avail) < need && return nothing

    forbid = ws.forbid_levels[k]
    twin_tail = ws.twin_tail_levels[k]
    rem = avail
    @inbounds while count_ones(rem) >= need
        u = trailing_zeros(rem) + 1
        u_bit = UInt64(1) << (u - 1)
        rem &= ~u_bit
        # Branch 1: include u in subset (exclude girth conflicts).
        next_avail = plan.min_girth >= 4 ? (rem & ~forbid[u]) : rem
        choose_subsets64!(
            ws,
            plan,
            k,
            need - 1,
            next_avail,
            chosen | u_bit,
            target_d,
            cur_edges,
            nc_X,
            n_nontrivial,
            base_deficit,
            under_min_mask,
            has_shard,
            shard_res,
            shard_mod,
            frontier_sink,
            leaf_cb,
            need_leaf_aut,
        )
        # Branch 2: exclude u -> skip all later vertices in the same twin class.
        if n_nontrivial > 0
            rem &= ~twin_tail[u]
        end
    end
    return nothing
end

function expand_node64!(
    ws::AugmentationWorkspace64,
    plan::SimpleAugmentationPlan,
    k::Int,
    cur_edges::Int,
    nc_X::UInt64,
    gens_X::Vector{Vector{Int}},
    has_shard::Bool,
    shard_res::Int,
    shard_mod::Int,
    frontier_sink::FS,
    leaf_cb::CB,
    need_leaf_aut::Bool,
)::Nothing where {FS,CB}
    m = k - 1
    deg = ws.deg
    colors = plan.colors

    # Eligible neighbors in 1:m.
    allowed_prev = @inbounds plan.allowed_prev_mask[k]
    base_avail = UInt64(0)
    mandatory_mask = UInt64(0)
    base_deficit = 0
    under_min_mask = UInt64(0)
    max_d = plan.max_degree
    min_d = plan.min_degree
    @inbounds for u in 1:m
        du = deg[u]
        u_bit = UInt64(1) << (u - 1)
        can_conn = !iszero(allowed_prev & u_bit) && (du < max_d)
        can_conn && (base_avail |= u_bit)
        if min_d > 0
            if du < min_d
                base_deficit += (min_d - du)
                under_min_mask |= u_bit
            end
            rem_cap = plan.future_allowed[k, colors[u]]
            if du + rem_cap < min_d
                if du + rem_cap == min_d - 1 && can_conn
                    mandatory_mask |= u_bit
                else
                    return nothing
                end
            end
        end
    end

    # Feasible degree range for new vertex k.
    d_lo = max(
        0,
        @inbounds(plan.min_edges_at[k]) - cur_edges,
        min_d - @inbounds(plan.future_allowed[k, colors[k]]),
    )
    if plan.connected_mode && k >= 2
        d_lo = max(d_lo, 1)
    end
    d_hi = min(max_d, plan.max_edges - cur_edges, count_ones(base_avail))
    d_lo > d_hi && return nothing

    n_mand = count_ones(mandatory_mask)
    n_mand > d_hi && return nothing

    # Precompute girth forbid masks and twin quotient structure.
    if plan.min_girth >= 4
        precompute_girth_forbid64!(ws, k, m, plan.min_girth)
    end
    forbid_mand = UInt64(0)
    if !iszero(mandatory_mask) && plan.min_girth >= 4
        forbid = ws.forbid_levels[k]
        rem = mandatory_mask
        @inbounds while !iszero(rem)
            u = trailing_zeros(rem) + 1
            rem &= rem - UInt64(1)
            !iszero(forbid[u] & mandatory_mask) && return nothing
            forbid_mand |= forbid[u]
        end
    end

    n_nontrivial = prepare_twins_and_quotient64!(ws, k, m, colors, gens_X)
    opt_base = (base_avail & ~mandatory_mask) & ~forbid_mand

    # Apply exact max-degree pre-filter from R(Y).
    if plan.connected_mode && k >= 3
        m1 = -1
        m2 = -1
        max_nc_mask = UInt64(0)
        rem_nc = nc_X
        @inbounds while !iszero(rem_nc)
            v = trailing_zeros(rem_nc) + 1
            rem_nc &= rem_nc - UInt64(1)
            dv = deg[v]
            if dv > m1
                m2 = m1
                m1 = dv
                max_nc_mask = UInt64(1) << (v - 1)
            elseif dv == m1
                m2 = m1
                max_nc_mask |= UInt64(1) << (v - 1)
            elseif dv > m2
                m2 = dv
            end
        end
        # Special case d == 1: only possible if m2 <= 1.
        if d_lo <= 1 <= d_hi && n_mand <= 1 && m2 <= 1
            if m1 >= 2
                # Unique possible neighbor is the single vertex in max_nc_mask.
                if iszero(mandatory_mask)
                    cand1 = opt_base & max_nc_mask
                    !iszero(cand1) && choose_subsets64!(
                        ws,
                        plan,
                        k,
                        1,
                        cand1,
                        UInt64(0),
                        1,
                        cur_edges,
                        nc_X,
                        n_nontrivial,
                        base_deficit,
                        under_min_mask,
                        has_shard,
                        shard_res,
                        shard_mod,
                        frontier_sink,
                        leaf_cb,
                        need_leaf_aut,
                    )
                elseif mandatory_mask == max_nc_mask
                    choose_subsets64!(
                        ws,
                        plan,
                        k,
                        0,
                        UInt64(0),
                        mandatory_mask,
                        1,
                        cur_edges,
                        nc_X,
                        n_nontrivial,
                        base_deficit,
                        under_min_mask,
                        has_shard,
                        shard_res,
                        shard_mod,
                        frontier_sink,
                        leaf_cb,
                        need_leaf_aut,
                    )
                end
            else
                choose_subsets64!(
                    ws,
                    plan,
                    k,
                    1 - n_mand,
                    opt_base,
                    mandatory_mask,
                    1,
                    cur_edges,
                    nc_X,
                    n_nontrivial,
                    base_deficit,
                    under_min_mask,
                    has_shard,
                    shard_res,
                    shard_mod,
                    frontier_sink,
                    leaf_cb,
                    need_leaf_aut,
                )
            end
        end
        # General case d >= 2: must have d >= m1, and for d == m1 avoid max_nc_mask.
        d_start = max(d_lo, 2, m1, n_mand)
        for target_d in d_start:d_hi
            if target_d == m1
                !iszero(mandatory_mask & max_nc_mask) && continue
                avail = opt_base & ~max_nc_mask
            else
                avail = opt_base
            end
            choose_subsets64!(
                ws,
                plan,
                k,
                target_d - n_mand,
                avail,
                mandatory_mask,
                target_d,
                cur_edges,
                nc_X,
                n_nontrivial,
                base_deficit,
                under_min_mask,
                has_shard,
                shard_res,
                shard_mod,
                frontier_sink,
                leaf_cb,
                need_leaf_aut,
            )
        end
    else
        same_mask = @inbounds plan.same_color_mask[k]
        m1 = 0
        max_same_mask = UInt64(0)
        if !iszero(same_mask)
            m1 = -1
            rem_s = same_mask
            @inbounds while !iszero(rem_s)
                v = trailing_zeros(rem_s) + 1
                rem_s &= rem_s - UInt64(1)
                dv = deg[v]
                if dv > m1
                    m1 = dv
                    max_same_mask = UInt64(1) << (v - 1)
                elseif dv == m1
                    max_same_mask |= UInt64(1) << (v - 1)
                end
            end
        end
        d_start = max(d_lo, m1, n_mand)
        for target_d in d_start:d_hi
            if !iszero(same_mask) && target_d == m1
                !iszero(mandatory_mask & max_same_mask) && continue
                avail = opt_base & ~max_same_mask
            else
                avail = opt_base
            end
            choose_subsets64!(
                ws,
                plan,
                k,
                target_d - n_mand,
                avail,
                mandatory_mask,
                target_d,
                cur_edges,
                nc_X,
                n_nontrivial,
                base_deficit,
                under_min_mask,
                has_shard,
                shard_res,
                shard_mod,
                frontier_sink,
                leaf_cb,
                need_leaf_aut,
            )
        end
    end
    return nothing
end

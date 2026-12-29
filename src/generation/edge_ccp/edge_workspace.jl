# --- Reusable task-local workspace for McKay edge-augmentation CCP ---

mutable struct AugmentationWorkspace{D,M}
    # Dynamic edge entries (1:num_dist); for undirected always e_src[i] <= e_dst[i].
    e_src::Vector{Int}
    e_dst::Vector{Int}
    e_col::Vector{Int}
    e_mult::Vector{Int}
    num_dist::Int
    num_edges::Int
    edge_lookup::Vector{Int}
    use_lookup::Bool
    lookup_stride_v::Int
    lookup_stride_u::Int

    # Dynamic per-vertex state (length n).
    deg::Vector{Int}
    out_deg::Vector{Int}
    in_deg::Vector{Int}
    rem_deg::Vector{Int}
    rem_src::Matrix{Int}
    rem_tgt::Matrix{Int}
    active::Vector{Bool}
    active_list::Vector{Int}
    active_pos::Vector{Int}
    active_rem_deg::Int

    # Removable-edge / Tarjan bridge scratch.
    removable::Vector{Bool}
    tarjan_head::Vector{Int}
    tarjan_cur::Vector{Int}
    tarjan_to::Vector{Int}
    tarjan_eid::Vector{Int}
    tarjan_disc::Vector{Int}
    tarjan_low::Vector{Int}
    tarjan_par::Vector{Int}
    tarjan_par_eid::Vector{Int}
    tarjan_stack::Vector{Int}
    edge_is_bridge::Vector{Bool}
    pair_key::Vector{Int}
    pair_edge_id::Vector{Int}

    # Tier 0 / Tier 1 / Tier 2 scratch.
    tied_edges::Vector{Int}
    tied_next::Vector{Int}
    nb_sig::Vector{UInt64}
    orb_queue::Vector{Int}
    orb_seen::Vector{Int}
    orb_stamp::Int

    # Active-subgraph CSR buffers (0 B after warmup).
    act_colors::Vector{Int}
    act_offsets::Vector{Int}
    act_targets::Vector{Int}
    act_ec::Vector{Int}
    act_mult::Vector{Int}
    act_cursor::Vector{Int}

    # Full-graph CSR buffers (for in-flight constraint pruning & leaves).
    full_offsets::Vector{Int}
    full_targets::Vector{Int}
    full_ec::Vector{Int}
    full_mult::Vector{Int}
    full_cursor::Vector{Int}

    # Candidate stack across DFS depths.
    cand_u::Vector{Int}
    cand_v::Vector{Int}
    cand_c::Vector{Int}

    # Orbit-pruning scratch for active/untouched pairs.
    pair_seen::Vector{Int}
    pair_stamp::Int
    pair_queue::Vector{Int}
    first_untouched::Vector{Int}
    second_untouched::Vector{Int}

    # Port-matching scratch (for PrunedMultiplicities and MatchingSigns).
    port_edges_buf::Vector{ColoredPortEdge}
    sign_perm::Vector{Int}
    sign_seen::Vector{Bool}

    # Task-local canonicalization and constraint-pruning workspaces.
    canon_ws::CanonicalizationWorkspace
    pruning_scratch::PruningScratch
end

function AugmentationWorkspace(spec::EdgeProblemSpec{D,M}) where {D,M}
    n = spec.n
    total_e = max(spec.total_edges, 0)
    ce = max(spec.num_edge_colors, 1)
    max_slots = n * n * ce
    use_lookup = max_slots <= 16384 && n > 0
    edge_lookup = use_lookup ? zeros(Int, max_slots) : Int[]

    deg = zeros(Int, n)
    out_deg = zeros(Int, n)
    in_deg = zeros(Int, n)
    rem_deg = copy(spec.target_deg)
    rem_src = D ? copy(spec.target_src) : EMPTY_INT_MATRIX
    rem_tgt = (D && !M) ? copy(spec.target_tgt) : EMPTY_INT_MATRIX
    active = fill(false, n)
    active_list = Int[]
    sizehint!(active_list, n)
    active_pos = zeros(Int, n)
    active_rem_deg = 0
    if spec.root_vertex > 0
        rv = spec.root_vertex
        active[rv] = true
        push!(active_list, rv)
        active_pos[rv] = 1
        active_rem_deg = rem_deg[rv]
    end

    ws = AugmentationWorkspace{D,M}(
        Vector{Int}(undef, total_e),
        Vector{Int}(undef, total_e),
        Vector{Int}(undef, total_e),
        Vector{Int}(undef, total_e),
        0,
        0,
        edge_lookup,
        use_lookup,
        ce,
        n * ce,
        deg,
        out_deg,
        in_deg,
        rem_deg,
        rem_src,
        rem_tgt,
        active,
        active_list,
        active_pos,
        active_rem_deg,
        Vector{Bool}(undef, total_e),
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Bool[],
        Int[],
        Int[],
        Int[],
        Int[],
        Vector{UInt64}(undef, n),
        Int[],
        zeros(Int, max(total_e, 1)),
        0,
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Vector{Int}(undef, n + 1),
        Int[],
        Int[],
        Int[],
        Vector{Int}(undef, n),
        Int[],
        Int[],
        Int[],
        Int[],
        0,
        Int[],
        Vector{Int}(undef, spec.num_kappa),
        Vector{Int}(undef, spec.num_kappa),
        ColoredPortEdge[],
        Vector{Int}(undef, total_e),
        Vector{Bool}(undef, total_e),
        CanonicalizationWorkspace(),
        PruningScratch(),
    )
    return ws
end

function reset_workspace!(
    ws::AugmentationWorkspace{D,M}, spec::EdgeProblemSpec{D,M}
) where {D,M}
    if ws.use_lookup
        @inbounds for i in 1:ws.num_dist
            key =
                (ws.e_src[i] - 1) * ws.lookup_stride_u +
                (ws.e_dst[i] - 1) * ws.lookup_stride_v +
                ws.e_col[i]
            ws.edge_lookup[key] = 0
        end
    end
    ws.num_dist = 0
    ws.num_edges = 0
    fill!(ws.deg, 0)
    fill!(ws.out_deg, 0)
    fill!(ws.in_deg, 0)
    copyto!(ws.rem_deg, spec.target_deg)
    if D
        copyto!(ws.rem_src, spec.target_src)
        if !M
            copyto!(ws.rem_tgt, spec.target_tgt)
        end
    end
    fill!(ws.active, false)
    empty!(ws.active_list)
    fill!(ws.active_pos, 0)
    ws.active_rem_deg = 0
    if spec.root_vertex > 0
        rv = spec.root_vertex
        @inbounds begin
            ws.active[rv] = true
            push!(ws.active_list, rv)
            ws.active_pos[rv] = 1
            ws.active_rem_deg = ws.rem_deg[rv]
        end
    end
    empty!(ws.cand_u)
    empty!(ws.cand_v)
    empty!(ws.cand_c)
    empty!(ws.port_edges_buf)
    return nothing
end

# --- O(1) Edge lookup, push, and undo ---

@inline function edge_is_symmetric(
    ::Val{D}, ::Val{M}, spec::EdgeProblemSpec{D,M}, gamma::Int
)::Bool where {D,M}
    !D && return true
    !M && return false
    return @inbounds spec.pair_is_sym[gamma]
end

@inline function lookup_edge(
    ws::AugmentationWorkspace{D,M}, spec::EdgeProblemSpec{D,M}, u::Int, v::Int, gamma::Int
)::Int where {D,M}
    src, dst = (edge_is_symmetric(Val(D), Val(M), spec, gamma) && u > v) ? (v, u) : (u, v)
    if ws.use_lookup
        key = (src - 1) * ws.lookup_stride_u + (dst - 1) * ws.lookup_stride_v + gamma
        return @inbounds ws.edge_lookup[key]
    end
    e_src = ws.e_src
    e_dst = ws.e_dst
    e_col = ws.e_col
    @inbounds for i in 1:ws.num_dist
        if e_src[i] == src && e_dst[i] == dst && e_col[i] == gamma
            return i
        end
    end
    return 0
end

@inline function has_any_pair_edge(
    ws::AugmentationWorkspace{D,M}, u::Int, v::Int
)::Bool where {D,M}
    e_src = ws.e_src
    e_dst = ws.e_dst
    @inbounds for i in 1:ws.num_dist
        a = e_src[i]
        b = e_dst[i]
        if (a == u && b == v) || (a == v && b == u)
            return true
        end
    end
    return false
end

@inline function push_augmentation_edge!(
    ws::AugmentationWorkspace{D,M}, spec::EdgeProblemSpec{D,M}, u::Int, v::Int, gamma::Int
)::Tuple{Int,Bool,Bool,Bool} where {D,M}
    sym = edge_is_symmetric(Val(D), Val(M), spec, gamma)
    src, dst = (sym && u > v) ? (v, u) : (u, v)
    idx = lookup_edge(ws, spec, src, dst, gamma)
    is_new = idx == 0
    @inbounds if is_new
        idx = ws.num_dist + 1
        ws.num_dist = idx
        ws.e_src[idx] = src
        ws.e_dst[idx] = dst
        ws.e_col[idx] = gamma
        ws.e_mult[idx] = 1
        if ws.use_lookup
            key = (src - 1) * ws.lookup_stride_u + (dst - 1) * ws.lookup_stride_v + gamma
            ws.edge_lookup[key] = idx
        end
    else
        ws.e_mult[idx] += 1
    end
    ws.num_edges += 1

    pushed_u = false
    pushed_v = false
    @inbounds begin
        if !ws.active[src]
            ws.active[src] = true
            push!(ws.active_list, src)
            ws.active_pos[src] = length(ws.active_list)
            ws.active_rem_deg += ws.rem_deg[src]
            pushed_u = true
        end
        if !ws.active[dst]
            ws.active[dst] = true
            push!(ws.active_list, dst)
            ws.active_pos[dst] = length(ws.active_list)
            ws.active_rem_deg += ws.rem_deg[dst]
            pushed_v = true
        end
        ws.deg[src] += 1
        ws.deg[dst] += 1
        ws.rem_deg[src] -= 1
        ws.rem_deg[dst] -= 1
        ws.active_rem_deg -= 2
        if D && !M
            ws.out_deg[src] += 1
            ws.in_deg[dst] += 1
            sc = mod1(gamma, spec.ns)
            tc = div(gamma - 1, spec.ns) + 1
            ws.rem_src[src, sc] -= 1
            ws.rem_tgt[dst, tc] -= 1
        elseif M
            p1 = spec.pair_p1[gamma]
            p2 = spec.pair_p2[gamma]
            ws.rem_src[src, p1] -= 1
            ws.rem_src[dst, p2] -= 1
            if !sym
                ws.out_deg[src] += 1
                ws.in_deg[dst] += 1
            end
        end
    end
    return (idx, is_new, pushed_u, pushed_v)
end

@inline function pop_augmentation_edge!(
    ws::AugmentationWorkspace{D,M},
    spec::EdgeProblemSpec{D,M},
    u::Int,
    v::Int,
    gamma::Int,
    idx::Int,
    is_new::Bool,
    pushed_u::Bool,
    pushed_v::Bool,
)::Nothing where {D,M}
    sym = edge_is_symmetric(Val(D), Val(M), spec, gamma)
    src, dst = (sym && u > v) ? (v, u) : (u, v)
    @inbounds begin
        if D && !M
            ws.out_deg[src] -= 1
            ws.in_deg[dst] -= 1
            sc = mod1(gamma, spec.ns)
            tc = div(gamma - 1, spec.ns) + 1
            ws.rem_src[src, sc] += 1
            ws.rem_tgt[dst, tc] += 1
        elseif M
            p1 = spec.pair_p1[gamma]
            p2 = spec.pair_p2[gamma]
            ws.rem_src[src, p1] += 1
            ws.rem_src[dst, p2] += 1
            if !sym
                ws.out_deg[src] -= 1
                ws.in_deg[dst] -= 1
            end
        end
        ws.active_rem_deg += 2
        ws.rem_deg[src] += 1
        ws.rem_deg[dst] += 1
        ws.deg[src] -= 1
        ws.deg[dst] -= 1
        if pushed_v
            ws.active_rem_deg -= ws.rem_deg[dst]
            ws.active[dst] = false
            ws.active_pos[dst] = 0
            pop!(ws.active_list)
        end
        if pushed_u
            ws.active_rem_deg -= ws.rem_deg[src]
            ws.active[src] = false
            ws.active_pos[src] = 0
            pop!(ws.active_list)
        end
        ws.num_edges -= 1
        if is_new
            if ws.use_lookup
                key =
                    (src - 1) * ws.lookup_stride_u + (dst - 1) * ws.lookup_stride_v + gamma
                ws.edge_lookup[key] = 0
            end
            ws.num_dist -= 1
        else
            ws.e_mult[idx] -= 1
        end
    end
    return nothing
end

# --- Exact Removable Edge Set R(Y) via iterative Tarjan bridge detection ---

function compute_removable_edges!(
    ws::AugmentationWorkspace{D,M}, spec::EdgeProblemSpec{D,M}
)::Nothing where {D,M}
    num_dist = ws.num_dist
    removable = ws.removable
    if spec.connectivity == AnyConnectivity || ws.num_edges == 1
        @inbounds for i in 1:num_dist
            removable[i] = true
        end
        return nothing
    end

    na = length(ws.active_list)
    active_pos = ws.active_pos
    e_src = ws.e_src
    e_dst = ws.e_dst
    e_mult = ws.e_mult

    # Deduplicate non-loop unordered active pairs {a, b} (a < b) and sum their multiplicities.
    head = ws.tarjan_head
    cur = ws.tarjan_cur
    resize!(head, na + 1)
    fill!(head, 0)

    # First count non-loop edge entries per active vertex to size pair list.
    num_nonloop = 0
    @inbounds for i in 1:num_dist
        if e_src[i] != e_dst[i]
            num_nonloop += 1
        end
    end
    if num_nonloop == 0
        @inbounds for i in 1:num_dist
            removable[i] = true
        end
        return nothing
    end

    to = ws.tarjan_to
    teid = ws.tarjan_eid
    edge_is_bridge = ws.edge_is_bridge
    resize!(edge_is_bridge, num_dist)
    fill!(edge_is_bridge, false)

    if !D && spec.num_edge_colors == 1
        # Undirected single-color: every non-loop entry is already a unique unordered pair.
        @inbounds for i in 1:num_dist
            u = e_src[i]
            v = e_dst[i]
            u == v && continue
            head[active_pos[u] + 1] += 1
            head[active_pos[v] + 1] += 1
        end
        @inbounds head[1] = 1
        @inbounds for a in 1:na
            head[a + 1] += head[a]
        end
        total_half = @inbounds head[na + 1] - 1
        resize!(to, total_half)
        resize!(teid, total_half)
        resize!(cur, na)
        @inbounds for a in 1:na
            cur[a] = head[a]
        end
        @inbounds for i in 1:num_dist
            u = e_src[i]
            v = e_dst[i]
            u == v && continue
            a = active_pos[u]
            b = active_pos[v]
            eff_eid = e_mult[i] == 1 ? i : 0
            pa = cur[a]
            to[pa] = b
            teid[pa] = eff_eid
            cur[a] = pa + 1
            pb = cur[b]
            to[pb] = a
            teid[pb] = eff_eid
            cur[b] = pb + 1
        end
    else
        # Collect (pair_key = (a - 1) * na + b, edge_idx) for non-loop entries and sort to merge parallel colors/directions.
        pair_key = ws.pair_key
        pair_edge_id = ws.pair_edge_id
        resize!(pair_key, num_nonloop)
        resize!(pair_edge_id, num_nonloop)
        pos = 0
        @inbounds for i in 1:num_dist
            u = e_src[i]
            v = e_dst[i]
            u == v && continue
            au = active_pos[u]
            av = active_pos[v]
            a, b = au < av ? (au, av) : (av, au)
            pos += 1
            pair_key[pos] = (a - 1) * na + b
            pair_edge_id[pos] = i
        end
        heapsort_range!(PairedSlice(pair_key, pair_edge_id), 1, num_nonloop, first_less)

        # Count unique unordered pairs and build undirected CSR over 1:na.
        prev_k = -1
        @inbounds for idx in 1:num_nonloop
            k = pair_key[idx]
            if k != prev_k
                prev_k = k
                a = div(k - 1, na) + 1
                b = k - (a - 1) * na
                head[a + 1] += 1
                head[b + 1] += 1
            end
        end
        @inbounds head[1] = 1
        @inbounds for a in 1:na
            head[a + 1] += head[a]
        end
        total_half = @inbounds head[na + 1] - 1
        resize!(to, total_half)
        resize!(teid, total_half)
        resize!(cur, na)
        @inbounds for a in 1:na
            cur[a] = head[a]
        end

        idx = 1
        @inbounds while idx <= num_nonloop
            k = pair_key[idx]
            a = div(k - 1, na) + 1
            b = k - (a - 1) * na
            tot_m = 0
            first_eid = pair_edge_id[idx]
            while idx <= num_nonloop && pair_key[idx] == k
                tot_m += e_mult[pair_edge_id[idx]]
                idx += 1
            end
            # Store unique edge entry index if tot_m == 1, else 0 (multi-edge is never a bridge).
            eff_eid = tot_m == 1 ? first_eid : 0
            pa = cur[a]
            to[pa] = b
            teid[pa] = eff_eid
            cur[a] = pa + 1
            pb = cur[b]
            to[pb] = a
            teid[pb] = eff_eid
            cur[b] = pb + 1
        end
    end

    # Iterative Tarjan bridge-finding DFS starting at active vertex 1.
    disc = ws.tarjan_disc
    low = ws.tarjan_low
    par = ws.tarjan_par
    par_eid = ws.tarjan_par_eid
    stack = ws.tarjan_stack
    resize!(disc, na)
    resize!(low, na)
    resize!(par, na)
    resize!(par_eid, na)
    resize!(stack, na)
    fill!(disc, 0)
    fill!(low, 0)
    fill!(par, 0)
    fill!(par_eid, 0)
    @inbounds for a in 1:na
        cur[a] = head[a]
    end

    timer = 1
    @inbounds begin
        disc[1] = 1
        low[1] = 1
        stack[1] = 1
    end
    top = 1
    @inbounds while top > 0
        u = stack[top]
        if cur[u] < head[u + 1]
            p_idx = cur[u]
            cur[u] = p_idx + 1
            v = to[p_idx]
            eff_eid = teid[p_idx]
            if disc[v] == 0
                par[v] = u
                par_eid[v] = eff_eid
                timer += 1
                disc[v] = timer
                low[v] = timer
                if iszero(eff_eid) && disc[u] < low[v]
                    low[v] = disc[u]
                end
                top += 1
                stack[top] = v
            elseif v == par[u]
                continue
            elseif disc[v] < low[u]
                low[u] = disc[v]
            end
        else
            top -= 1
            p = par[u]
            if p != 0
                if low[u] < low[p]
                    low[p] = low[u]
                end
                if low[u] > disc[p]
                    eid = par_eid[u]
                    eid > 0 && (edge_is_bridge[eid] = true)
                end
            end
        end
    end

    # Populate exact removable flags.
    root_v = spec.root_vertex
    deg = ws.deg
    @inbounds for i in 1:num_dist
        if !edge_is_bridge[i]
            removable[i] = true
        else
            u = e_src[i]
            v = e_dst[i]
            removable[i] = (deg[u] == 1 && u != root_v) || (deg[v] == 1 && v != root_v)
        end
    end
    return nothing
end

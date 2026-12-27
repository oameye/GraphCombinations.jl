# --- Exact subgraph embedding counting with Grochow-Kellis BSGS symmetry-breaking and NLCE weights ---

mutable struct _BigCounter
    lo::UInt128
    hi::BigInt
end

_BigCounter() = _BigCounter(UInt128(0), BigInt(0))

@inline function _add_count!(counter::_BigCounter, delta::Integer)::Nothing
    counter.lo += UInt128(delta)
    if counter.lo > (UInt128(1) << 120)
        counter.hi += BigInt(counter.lo)
        counter.lo = UInt128(0)
    end
    return nothing
end

@inline function _counter_value(counter::_BigCounter)::BigInt
    return iszero(counter.hi) ? BigInt(counter.lo) : counter.hi + BigInt(counter.lo)
end

# --- Exact deterministic Schreier-Sims BSGS for Grochow-Kellis symmetry-breaking ---

struct _SymmetryConstraints
    lb_offsets::Vector{Int}
    lb_sources::Vector{Int}
    ub_margin::Vector{Int}
end

function _bsgs_current_order(orbits::Vector{Vector{Int}})::BigInt
    acc = BigInt(1)
    for orb in orbits
        acc *= length(orb)
    end
    return acc
end

function _bsgs_propagate!(
    orbits::Vector{Vector{Int}},
    parent_pt::Vector{Vector{Int}},
    parent_gen::Vector{Vector{Int}},
    level_gens::Vector{Vector{Int}},
    perms::Vector{Vector{Int}},
    inv_perms::Vector{Vector{Int}},
    level_limit::Int,
    new_id::Int,
)::Nothing
    num_levels = length(orbits)
    g_fwd = perms[new_id]
    g_inv = inv_perms[new_id]
    @inbounds for j in 1:level_limit
        orb = orbits[j]
        ppt = parent_pt[j]
        pgen = parent_gen[j]
        old_len = length(orb)
        for idx in 1:old_len
            u = orb[idx]
            v1 = g_fwd[u]
            if ppt[v1] == 0
                ppt[v1] = u
                pgen[v1] = new_id
                push!(orb, v1)
            end
            v2 = g_inv[u]
            if ppt[v2] == 0
                ppt[v2] = u
                pgen[v2] = -new_id
                push!(orb, v2)
            end
        end
        q = old_len + 1
        while q <= length(orb)
            u = orb[q]
            q += 1
            for lv in j:num_levels
                for gid in level_gens[lv]
                    v1 = perms[gid][u]
                    if ppt[v1] == 0
                        ppt[v1] = u
                        pgen[v1] = gid
                        push!(orb, v1)
                    end
                    v2 = inv_perms[gid][u]
                    if ppt[v2] == 0
                        ppt[v2] = u
                        pgen[v2] = -gid
                        push!(orb, v2)
                    end
                end
            end
        end
    end
    return nothing
end

function _bsgs_sift_and_add!(
    h::Vector{Int},
    start_level::Int,
    base::Vector{Int},
    orbits::Vector{Vector{Int}},
    parent_pt::Vector{Vector{Int}},
    parent_gen::Vector{Vector{Int}},
    level_gens::Vector{Vector{Int}},
    perms::Vector{Vector{Int}},
    inv_perms::Vector{Vector{Int}},
    k::Int,
)::Int
    num_levels = length(base)
    @inbounds for i in start_level:num_levels
        b = base[i]
        w = h[b]
        w == b && continue
        ppt = parent_pt[i]
        if ppt[w] == 0
            push!(perms, copy(h))
            push!(inv_perms, invperm(h))
            new_id = length(perms)
            push!(level_gens[i], new_id)
            _bsgs_propagate!(
                orbits, parent_pt, parent_gen, level_gens, perms, inv_perms, i, new_id
            )
            return i
        else
            pgen = parent_gen[i]
            cur = w
            while cur != b
                gid = pgen[cur]
                g_inv = gid > 0 ? inv_perms[gid] : perms[-gid]
                for v in 1:k
                    h[v] = g_inv[h[v]]
                end
                cur = ppt[cur]
            end
        end
    end
    return 0
end

function _bsgs_coset_rep!(
    u_buf::Vector{Int},
    path_buf::Vector{Int},
    ppt::Vector{Int},
    pgen::Vector{Int},
    perms::Vector{Vector{Int}},
    inv_perms::Vector{Vector{Int}},
    b::Int,
    x::Int,
    k::Int,
)::Nothing
    empty!(path_buf)
    cur = x
    @inbounds while cur != b
        push!(path_buf, pgen[cur])
        cur = ppt[cur]
    end
    @inbounds for v in 1:k
        u_buf[v] = v
    end
    @inbounds for idx in length(path_buf):-1:1
        gid = path_buf[idx]
        g = gid > 0 ? perms[gid] : inv_perms[-gid]
        for v in 1:k
            u_buf[v] = g[u_buf[v]]
        end
    end
    return nothing
end

function _compute_symmetry_constraints(
    pattern::ColoredMultigraph{D}, order::Vector{Int}, pos::Vector{Int}
)::_SymmetryConstraints where {D}
    k = num_vertices(pattern)
    aut = automorphism_group(pattern)
    expected_order = group_order(aut)
    if isone(expected_order)
        return _SymmetryConstraints(ones(Int, k + 1), Int[], zeros(Int, k))
    end

    gens = generators(aut)
    base = Int[]
    for v in order
        moved = false
        for g in gens
            if g[v] != v
                moved = true
                break
            end
        end
        moved && push!(base, v)
    end
    num_levels = length(base)
    if num_levels == 0
        return _SymmetryConstraints(ones(Int, k + 1), Int[], zeros(Int, k))
    end

    perms = Vector{Vector{Int}}()
    inv_perms = Vector{Vector{Int}}()
    level_gens = [Int[] for _ in 1:num_levels]
    orbits = [Int[base[i]] for i in 1:num_levels]
    parent_pt = [zeros(Int, k) for _ in 1:num_levels]
    parent_gen = [zeros(Int, k) for _ in 1:num_levels]
    for i in 1:num_levels
        parent_pt[i][base[i]] = base[i]
    end

    tmp = Vector{Int}(undef, k)
    for g in gens
        copyto!(tmp, g)
        _bsgs_sift_and_add!(
            tmp, 1, base, orbits, parent_pt, parent_gen, level_gens, perms, inv_perms, k
        )
    end

    u_buf = Vector{Int}(undef, k)
    path_buf = Int[]
    cur_level = num_levels
    while cur_level >= 1
        _bsgs_current_order(orbits) == expected_order && break
        restarted = false
        orb = orbits[cur_level]
        b = base[cur_level]
        ppt = parent_pt[cur_level]
        pgen = parent_gen[cur_level]
        o_idx = 1
        while o_idx <= length(orb) && !restarted
            x = orb[o_idx]
            _bsgs_coset_rep!(u_buf, path_buf, ppt, pgen, perms, inv_perms, b, x, k)
            for lv in cur_level:num_levels
                for gid in level_gens[lv]
                    s = perms[gid]
                    @inbounds for v in 1:k
                        tmp[v] = s[u_buf[v]]
                    end
                    added = _bsgs_sift_and_add!(
                        tmp,
                        cur_level,
                        base,
                        orbits,
                        parent_pt,
                        parent_gen,
                        level_gens,
                        perms,
                        inv_perms,
                        k,
                    )
                    if added > 0
                        cur_level = added
                        restarted = true
                        break
                    end
                end
                restarted && break
            end
            o_idx += 1
        end
        restarted || (cur_level -= 1)
    end

    lb_lists = [Int[] for _ in 1:k]
    ub_margin = zeros(Int, k)
    for i in 1:num_levels
        orb = orbits[i]
        length(orb) > 1 || continue
        b = base[i]
        b_step = pos[b]
        ub_margin[b_step] = length(orb) - 1
        for w in orb
            w == b && continue
            push!(lb_lists[pos[w]], b_step)
        end
    end

    lb_offsets = Vector{Int}(undef, k + 1)
    lb_sources = Int[]
    lb_offsets[1] = 1
    for t in 1:k
        sort!(lb_lists[t])
        append!(lb_sources, lb_lists[t])
        lb_offsets[t + 1] = length(lb_sources) + 1
    end
    return _SymmetryConstraints(lb_offsets, lb_sources, ub_margin)
end

# --- CSR representation for general colored multigraphs ---

struct _EmbGraphCSR
    n::Int
    colors::Vector{Int}
    loop_offsets::Vector{Int}
    loop_colors::Vector{Int}
    loop_mults::Vector{Int}
    out_nbr_offsets::Vector{Int}
    out_nbrs::Vector{Int}
    out_edge_offsets::Vector{Int}
    out_edge_colors::Vector{Int}
    out_edge_mults::Vector{Int}
    out_deg_distinct::Vector{Int}
    out_mult_sum::Vector{Int}
    in_nbr_offsets::Vector{Int}
    in_nbrs::Vector{Int}
    in_edge_offsets::Vector{Int}
    in_edge_colors::Vector{Int}
    in_edge_mults::Vector{Int}
    in_deg_distinct::Vector{Int}
    in_mult_sum::Vector{Int}
end

function _pack_adj_csr(
    n::Int,
    nbr_lists::Vector{Vector{Int}},
    edge_maps::Vector{Dict{Int,Vector{Tuple{Int,Int}}}},
)
    nbr_offsets = Vector{Int}(undef, n + 1)
    nbrs = Int[]
    edge_offsets = Int[1]
    edge_colors = Int[]
    edge_mults = Int[]
    deg_distinct = Vector{Int}(undef, n)
    mult_sum = zeros(Int, n)

    nbr_offsets[1] = 1
    for u in 1:n
        list = nbr_lists[u]
        sort!(list)
        deg_distinct[u] = length(list)
        total_m = 0
        emap = edge_maps[u]
        for v in list
            push!(nbrs, v)
            entries = emap[v]
            sort!(entries)
            for (col, mult) in entries
                push!(edge_colors, col)
                push!(edge_mults, mult)
                total_m += mult
            end
            push!(edge_offsets, length(edge_colors) + 1)
        end
        mult_sum[u] = total_m
        nbr_offsets[u + 1] = length(nbrs) + 1
    end
    return nbr_offsets, nbrs, edge_offsets, edge_colors, edge_mults, deg_distinct, mult_sum
end

function _build_emb_csr(g::ColoredMultigraph{D})::_EmbGraphCSR where {D}
    n = num_vertices(g)
    loop_lists = [Tuple{Int,Int}[] for _ in 1:n]
    out_nbr_lists = [Int[] for _ in 1:n]
    out_edge_maps = [Dict{Int,Vector{Tuple{Int,Int}}}() for _ in 1:n]
    in_nbr_lists = D ? [Int[] for _ in 1:n] : Vector{Int}[]
    in_edge_maps = if D
        [Dict{Int,Vector{Tuple{Int,Int}}}() for _ in 1:n]
    else
        Dict{Int,Vector{Tuple{Int,Int}}}[]
    end

    for u in 1:n
        for idx in g.offsets[u]:(g.offsets[u + 1] - 1)
            v = g.targets[idx]
            col = g.edge_colors[idx]
            mult = g.multiplicities[idx]
            if u == v
                push!(loop_lists[u], (col, mult))
            else
                bucket_u = get!(Vector{Tuple{Int,Int}}, out_edge_maps[u], v)
                isempty(bucket_u) && push!(out_nbr_lists[u], v)
                push!(bucket_u, (col, mult))
                if D
                    bucket_v = get!(Vector{Tuple{Int,Int}}, in_edge_maps[v], u)
                    isempty(bucket_v) && push!(in_nbr_lists[v], u)
                    push!(bucket_v, (col, mult))
                else
                    bucket_v = get!(Vector{Tuple{Int,Int}}, out_edge_maps[v], u)
                    isempty(bucket_v) && push!(out_nbr_lists[v], u)
                    push!(bucket_v, (col, mult))
                end
            end
        end
    end

    loop_offsets = Vector{Int}(undef, n + 1)
    loop_colors = Int[]
    loop_mults = Int[]
    loop_offsets[1] = 1
    for u in 1:n
        sort!(loop_lists[u])
        for (col, mult) in loop_lists[u]
            push!(loop_colors, col)
            push!(loop_mults, mult)
        end
        loop_offsets[u + 1] = length(loop_colors) + 1
    end

    out_nbr_offsets, out_nbrs, out_edge_offsets, out_edge_colors, out_edge_mults, out_deg_distinct, out_mult_sum = _pack_adj_csr(
        n, out_nbr_lists, out_edge_maps
    )

    if D
        in_nbr_offsets, in_nbrs, in_edge_offsets, in_edge_colors, in_edge_mults, in_deg_distinct, in_mult_sum = _pack_adj_csr(
            n, in_nbr_lists, in_edge_maps
        )
    else
        in_nbr_offsets = Int[]
        in_nbrs = Int[]
        in_edge_offsets = Int[]
        in_edge_colors = Int[]
        in_edge_mults = Int[]
        in_deg_distinct = Int[]
        in_mult_sum = Int[]
    end

    return _EmbGraphCSR(
        n,
        g.colors,
        loop_offsets,
        loop_colors,
        loop_mults,
        out_nbr_offsets,
        out_nbrs,
        out_edge_offsets,
        out_edge_colors,
        out_edge_mults,
        out_deg_distinct,
        out_mult_sum,
        in_nbr_offsets,
        in_nbrs,
        in_edge_offsets,
        in_edge_colors,
        in_edge_mults,
        in_deg_distinct,
        in_mult_sum,
    )
end

@inline function _find_nbr_entry(
    offsets::Vector{Int}, nbrs::Vector{Int}, u::Int, target::Int
)::Int
    lo = @inbounds offsets[u]
    hi = @inbounds offsets[u + 1] - 1
    @inbounds while lo <= hi
        mid = (lo + hi) >>> 1
        val = nbrs[mid]
        if val == target
            return mid
        elseif val < target
            lo = mid + 1
        else
            hi = mid - 1
        end
    end
    return 0
end

@inline function _profile_matches(
    h_cols::Vector{Int},
    h_mults::Vector{Int},
    h_lo::Int,
    h_hi::Int,
    p_cols::Vector{Int},
    p_mults::Vector{Int},
    p_lo::Int,
    p_hi::Int,
    ::Val{Induced},
)::Bool where {Induced}
    if Induced
        (h_hi - h_lo) == (p_hi - p_lo) || return false
        @inbounds for off in 0:(p_hi - p_lo)
            h_cols[h_lo + off] == p_cols[p_lo + off] || return false
            h_mults[h_lo + off] == p_mults[p_lo + off] || return false
        end
        return true
    else
        h_ptr = h_lo
        @inbounds for p_ptr in p_lo:p_hi
            pc = p_cols[p_ptr]
            pm = p_mults[p_ptr]
            while h_ptr <= h_hi && h_cols[h_ptr] < pc
                h_ptr += 1
            end
            (h_ptr <= h_hi && h_cols[h_ptr] == pc && h_mults[h_ptr] >= pm) || return false
            h_ptr += 1
        end
        return true
    end
end

function _build_color_mult_table(
    n::Int,
    nbr_offsets::Vector{Int},
    edge_offsets::Vector{Int},
    edge_colors::Vector{Int},
    edge_mults::Vector{Int},
)::Vector{Dict{Int,Int}}
    tables = [Dict{Int,Int}() for _ in 1:n]
    for u in 1:n
        tbl = tables[u]
        for nidx in nbr_offsets[u]:(nbr_offsets[u + 1] - 1)
            for eidx in edge_offsets[nidx]:(edge_offsets[nidx + 1] - 1)
                col = edge_colors[eidx]
                tbl[col] = get(tbl, col, 0) + edge_mults[eidx]
            end
        end
    end
    return tables
end

function _color_mult_compatible(h_tbl::Dict{Int,Int}, p_tbl::Dict{Int,Int})::Bool
    for (col, pm) in p_tbl
        get(h_tbl, col, 0) >= pm || return false
    end
    return true
end

# --- RI-style connectivity-first matching order ---

function _ri_matching_order(
    pat::_EmbGraphCSR, ::Val{D}, dom_sizes::Vector{Int}
)::Tuple{Vector{Int},Vector{Int}} where {D}
    k = pat.n
    # Build undirected underlying adjacency of pattern for connectivity scoring.
    undir_nbrs = [Int[] for _ in 1:k]
    for u in 1:k
        for idx in pat.out_nbr_offsets[u]:(pat.out_nbr_offsets[u + 1] - 1)
            v = pat.out_nbrs[idx]
            push!(undir_nbrs[u], v)
            D && push!(undir_nbrs[v], u)
        end
    end
    for u in 1:k
        sort!(undir_nbrs[u])
        unique!(undir_nbrs[u])
    end

    chosen = falses(k)
    adjacent_to_chosen = falses(k)
    order = Vector{Int}(undef, k)
    pos = Vector{Int}(undef, k)

    # First vertex: smallest domain size, breaking ties by highest degree, then smallest id.
    best_v = 1
    best_dom = dom_sizes[1]
    best_deg = length(undir_nbrs[1])
    for v in 2:k
        dv = dom_sizes[v]
        degv = length(undir_nbrs[v])
        if dv < best_dom || (dv == best_dom && degv > best_deg)
            best_v = v
            best_dom = dv
            best_deg = degv
        end
    end
    order[1] = best_v
    pos[best_v] = 1
    chosen[best_v] = true
    for w in undir_nbrs[best_v]
        adjacent_to_chosen[w] = true
    end

    for step in 2:k
        pick = 0
        best_c1 = -1
        best_c2 = -1
        best_c3 = -1
        best_dom_neg = typemin(Int)
        for u in 1:k
            chosen[u] && continue
            c1 = 0
            c2 = 0
            c3 = 0
            for w in undir_nbrs[u]
                if chosen[w]
                    c1 += 1
                elseif adjacent_to_chosen[w]
                    c2 += 1
                else
                    c3 += 1
                end
            end
            dom_neg = -dom_sizes[u]
            better =
                c1 > best_c1 || (
                    c1 == best_c1 && (
                        c2 > best_c2 || (
                            c2 == best_c2 &&
                            (c3 > best_c3 || (c3 == best_c3 && dom_neg > best_dom_neg))
                        )
                    )
                )
            if better
                pick = u
                best_c1 = c1
                best_c2 = c2
                best_c3 = c3
                best_dom_neg = dom_neg
            end
        end
        order[step] = pick
        pos[pick] = step
        chosen[pick] = true
        for w in undir_nbrs[pick]
            adjacent_to_chosen[w] = true
        end
    end
    return order, pos
end

# --- Fast UInt64 / UInt128 bitset search for simple single-edge-color hosts (n_host <= 128) ---

struct _BitsetPlan{U<:Unsigned}
    k::Int
    n_host::Int
    out_adj::Vector{U}
    in_adj::Vector{U}
    domain_mask::Vector{U}
    lb_offsets::Vector{Int}
    lb_sources::Vector{Int}
    back_out_off::Vector{Int}
    back_out_step::Vector{Int}
    back_in_off::Vector{Int}
    back_in_step::Vector{Int}
    back_non_out_off::Vector{Int}
    back_non_out_step::Vector{Int}
    back_non_in_off::Vector{Int}
    back_non_in_step::Vector{Int}
end

function _bitset_dfs!(
    counter::_BigCounter,
    plan::_BitsetPlan{U},
    matched_host::Vector{Int},
    step::Int,
    used_mask::U,
    ::Val{D},
    ::Val{Induced},
)::Nothing where {U<:Unsigned,D,Induced}
    cand = (@inbounds plan.domain_mask[step]) & ~used_mask
    iszero(cand) && return nothing

    # Grochow-Kellis symmetry-breaking lower bound.
    lb = 0
    lb_lo = @inbounds plan.lb_offsets[step]
    lb_hi = @inbounds plan.lb_offsets[step + 1] - 1
    @inbounds for idx in lb_lo:lb_hi
        v = matched_host[plan.lb_sources[idx]]
        v > lb && (lb = v)
    end
    if lb > 0
        lb >= plan.n_host && return nothing
        cand &= ~((U(1) << lb) - U(1))
        iszero(cand) && return nothing
    end

    out_adj = plan.out_adj
    @inbounds for idx in plan.back_out_off[step]:(plan.back_out_off[step + 1] - 1)
        cand &= out_adj[matched_host[plan.back_out_step[idx]]]
        iszero(cand) && return nothing
    end
    if D
        in_adj = plan.in_adj
        @inbounds for idx in plan.back_in_off[step]:(plan.back_in_off[step + 1] - 1)
            cand &= in_adj[matched_host[plan.back_in_step[idx]]]
            iszero(cand) && return nothing
        end
    end
    if Induced
        @inbounds for idx in
                      plan.back_non_out_off[step]:(plan.back_non_out_off[step + 1] - 1)

            cand &= ~out_adj[matched_host[plan.back_non_out_step[idx]]]
            iszero(cand) && return nothing
        end
        if D
            in_adj = plan.in_adj
            @inbounds for idx in
                          plan.back_non_in_off[step]:(plan.back_non_in_off[step + 1] - 1)

                cand &= ~in_adj[matched_host[plan.back_non_in_step[idx]]]
                iszero(cand) && return nothing
            end
        end
    end

    if step == plan.k
        _add_count!(counter, count_ones(cand))
        return nothing
    end

    next_step = step + 1
    while !iszero(cand)
        bit = cand & -cand
        h = trailing_zeros(cand) + 1
        cand ⊻= bit
        @inbounds matched_host[step] = h
        _bitset_dfs!(
            counter, plan, matched_host, next_step, used_mask | bit, Val(D), Val(Induced)
        )
    end
    return nothing
end

function _count_embeddings_bitset(
    ::Type{U},
    pattern::ColoredMultigraph{D},
    host::ColoredMultigraph{D},
    pat_csr::_EmbGraphCSR,
    host_csr::_EmbGraphCSR,
    domain_lists::Vector{Vector{Int}},
    order::Vector{Int},
    sym::_SymmetryConstraints,
    ::Val{Induced},
)::BigInt where {U<:Unsigned,D,Induced}
    k = pat_csr.n
    n_host = host_csr.n

    out_adj = zeros(U, n_host)
    for u in 1:n_host
        mask = U(0)
        for idx in host_csr.out_nbr_offsets[u]:(host_csr.out_nbr_offsets[u + 1] - 1)
            v = host_csr.out_nbrs[idx]
            mask |= U(1) << (v - 1)
        end
        out_adj[u] = mask
    end

    in_adj = D ? zeros(U, n_host) : U[]
    if D
        for u in 1:n_host
            mask = U(0)
            for idx in host_csr.in_nbr_offsets[u]:(host_csr.in_nbr_offsets[u + 1] - 1)
                v = host_csr.in_nbrs[idx]
                mask |= U(1) << (v - 1)
            end
            in_adj[u] = mask
        end
    end

    domain_mask = zeros(U, k)
    for step in 1:k
        u = order[step]
        max_h = n_host - sym.ub_margin[step]
        mask = U(0)
        for h in domain_lists[u]
            h <= max_h || break
            mask |= U(1) << (h - 1)
        end
        iszero(mask) && return BigInt(0)
        domain_mask[step] = mask
    end

    back_out_off = Vector{Int}(undef, k + 1)
    back_out_step = Int[]
    back_in_off = Vector{Int}(undef, k + 1)
    back_in_step = Int[]
    back_non_out_off = Vector{Int}(undef, k + 1)
    back_non_out_step = Int[]
    back_non_in_off = Vector{Int}(undef, k + 1)
    back_non_in_step = Int[]

    back_out_off[1] = 1
    back_in_off[1] = 1
    back_non_out_off[1] = 1
    back_non_in_off[1] = 1
    for step in 1:k
        u = order[step]
        for prev in 1:(step - 1)
            w = order[prev]
            has_w_to_u =
                _find_nbr_entry(pat_csr.out_nbr_offsets, pat_csr.out_nbrs, w, u) != 0
            if has_w_to_u
                push!(back_out_step, prev)
            elseif Induced
                push!(back_non_out_step, prev)
            end
            if D
                has_u_to_w =
                    _find_nbr_entry(pat_csr.out_nbr_offsets, pat_csr.out_nbrs, u, w) != 0
                if has_u_to_w
                    push!(back_in_step, prev)
                elseif Induced
                    push!(back_non_in_step, prev)
                end
            end
        end
        back_out_off[step + 1] = length(back_out_step) + 1
        back_in_off[step + 1] = length(back_in_step) + 1
        back_non_out_off[step + 1] = length(back_non_out_step) + 1
        back_non_in_off[step + 1] = length(back_non_in_step) + 1
    end

    plan = _BitsetPlan{U}(
        k,
        n_host,
        out_adj,
        in_adj,
        domain_mask,
        sym.lb_offsets,
        sym.lb_sources,
        back_out_off,
        back_out_step,
        back_in_off,
        back_in_step,
        back_non_out_off,
        back_non_out_step,
        back_non_in_off,
        back_non_in_step,
    )
    counter = _BigCounter()
    matched_host = zeros(Int, k)
    _bitset_dfs!(counter, plan, matched_host, 1, U(0), Val(D), Val(Induced))
    return _counter_value(counter)
end

# --- General CSR backtracking search (arbitrary size, edge colors, multigraphs, directed/undirected) ---

struct _GeneralPlan
    k::Int
    n_host::Int
    pat::_EmbGraphCSR
    host::_EmbGraphCSR
    domain_lists::Vector{Vector{Int}}
    in_domain::BitMatrix
    max_host::Vector{Int}
    lb_offsets::Vector{Int}
    lb_sources::Vector{Int}
    back_out_off::Vector{Int}
    back_out_step::Vector{Int}
    back_out_pidx::Vector{Int}
    back_in_off::Vector{Int}
    back_in_step::Vector{Int}
    back_in_pidx::Vector{Int}
    back_non_out_off::Vector{Int}
    back_non_out_step::Vector{Int}
    back_non_in_off::Vector{Int}
    back_non_in_step::Vector{Int}
end

@inline function _first_gt_index(vec::Vector{Int}, lo::Int, hi::Int, target::Int)::Int
    l = lo
    r = hi + 1
    @inbounds while l < r
        mid = (l + r) >>> 1
        if vec[mid] <= target
            l = mid + 1
        else
            r = mid
        end
    end
    return l
end

function _general_candidate_ok(
    plan::_GeneralPlan,
    matched_host::Vector{Int},
    step::Int,
    h::Int,
    ::Val{D},
    ::Val{Induced},
)::Bool where {D,Induced}
    pat = plan.pat
    host = plan.host

    @inbounds for idx in plan.back_out_off[step]:(plan.back_out_off[step + 1] - 1)
        prev = plan.back_out_step[idx]
        pidx = plan.back_out_pidx[idx]
        hw = matched_host[prev]
        hidx = _find_nbr_entry(host.out_nbr_offsets, host.out_nbrs, hw, h)
        hidx == 0 && return false
        _profile_matches(
            host.out_edge_colors,
            host.out_edge_mults,
            host.out_edge_offsets[hidx],
            host.out_edge_offsets[hidx + 1] - 1,
            pat.out_edge_colors,
            pat.out_edge_mults,
            pat.out_edge_offsets[pidx],
            pat.out_edge_offsets[pidx + 1] - 1,
            Val(Induced),
        ) || return false
    end

    if D
        @inbounds for idx in plan.back_in_off[step]:(plan.back_in_off[step + 1] - 1)
            prev = plan.back_in_step[idx]
            pidx = plan.back_in_pidx[idx]
            hw = matched_host[prev]
            hidx = _find_nbr_entry(host.in_nbr_offsets, host.in_nbrs, hw, h)
            hidx == 0 && return false
            _profile_matches(
                host.in_edge_colors,
                host.in_edge_mults,
                host.in_edge_offsets[hidx],
                host.in_edge_offsets[hidx + 1] - 1,
                pat.out_edge_colors,
                pat.out_edge_mults,
                pat.out_edge_offsets[pidx],
                pat.out_edge_offsets[pidx + 1] - 1,
                Val(Induced),
            ) || return false
        end
    end

    if Induced
        @inbounds for idx in
                      plan.back_non_out_off[step]:(plan.back_non_out_off[step + 1] - 1)

            hw = matched_host[plan.back_non_out_step[idx]]
            _find_nbr_entry(host.out_nbr_offsets, host.out_nbrs, hw, h) == 0 || return false
        end
        if D
            @inbounds for idx in
                          plan.back_non_in_off[step]:(plan.back_non_in_off[step + 1] - 1)

                hw = matched_host[plan.back_non_in_step[idx]]
                _find_nbr_entry(host.in_nbr_offsets, host.in_nbrs, hw, h) == 0 ||
                    return false
            end
        end
    end
    return true
end

function _general_dfs!(
    counter::_BigCounter,
    plan::_GeneralPlan,
    matched_host::Vector{Int},
    used::Vector{Bool},
    step::Int,
    ::Val{D},
    ::Val{Induced},
)::Nothing where {D,Induced}
    lb = 0
    @inbounds for idx in plan.lb_offsets[step]:(plan.lb_offsets[step + 1] - 1)
        v = matched_host[plan.lb_sources[idx]]
        v > lb && (lb = v)
    end
    max_h = @inbounds plan.max_host[step]
    lb >= max_h && return nothing

    host = plan.host
    # Pick the smallest sorted candidate slice among domain and incident neighbor lists.
    cand_vec = @inbounds plan.domain_lists[step]
    cand_lo = 1
    cand_hi = length(cand_vec)
    best_len = cand_hi

    @inbounds for idx in plan.back_out_off[step]:(plan.back_out_off[step + 1] - 1)
        hw = matched_host[plan.back_out_step[idx]]
        lo = host.out_nbr_offsets[hw]
        hi = host.out_nbr_offsets[hw + 1] - 1
        len = hi - lo + 1
        if len < best_len
            best_len = len
            cand_vec = host.out_nbrs
            cand_lo = lo
            cand_hi = hi
        end
    end

    if D
        @inbounds for idx in plan.back_in_off[step]:(plan.back_in_off[step + 1] - 1)
            hw = matched_host[plan.back_in_step[idx]]
            lo = host.in_nbr_offsets[hw]
            hi = host.in_nbr_offsets[hw + 1] - 1
            len = hi - lo + 1
            if len < best_len
                best_len = len
                cand_vec = host.in_nbrs
                cand_lo = lo
                cand_hi = hi
            end
        end
    end

    best_len <= 0 && return nothing
    start_idx = lb > 0 ? _first_gt_index(cand_vec, cand_lo, cand_hi, lb) : cand_lo
    in_dom = plan.in_domain
    is_leaf = (step == plan.k)

    @inbounds for idx in start_idx:cand_hi
        h = cand_vec[idx]
        h > max_h && break
        used[h] && continue
        in_dom[h, step] || continue
        _general_candidate_ok(plan, matched_host, step, h, Val(D), Val(Induced)) || continue
        if is_leaf
            _add_count!(counter, 1)
        else
            used[h] = true
            matched_host[step] = h
            _general_dfs!(counter, plan, matched_host, used, step + 1, Val(D), Val(Induced))
            used[h] = false
        end
    end
    return nothing
end

function _count_embeddings_general(
    pat_csr::_EmbGraphCSR,
    host_csr::_EmbGraphCSR,
    domain_lists_by_pat::Vector{Vector{Int}},
    order::Vector{Int},
    sym::_SymmetryConstraints,
    ::Val{D},
    ::Val{Induced},
)::BigInt where {D,Induced}
    k = pat_csr.n
    n_host = host_csr.n

    domain_lists = Vector{Vector{Int}}(undef, k)
    in_domain = falses(n_host, k)
    max_host = Vector{Int}(undef, k)
    for step in 1:k
        u = order[step]
        mh = n_host - sym.ub_margin[step]
        max_host[step] = mh
        filtered = Int[]
        for h in domain_lists_by_pat[u]
            h <= mh || break
            push!(filtered, h)
            in_domain[h, step] = true
        end
        isempty(filtered) && return BigInt(0)
        domain_lists[step] = filtered
    end

    back_out_off = Vector{Int}(undef, k + 1)
    back_out_step = Int[]
    back_out_pidx = Int[]
    back_in_off = Vector{Int}(undef, k + 1)
    back_in_step = Int[]
    back_in_pidx = Int[]
    back_non_out_off = Vector{Int}(undef, k + 1)
    back_non_out_step = Int[]
    back_non_in_off = Vector{Int}(undef, k + 1)
    back_non_in_step = Int[]

    back_out_off[1] = 1
    back_in_off[1] = 1
    back_non_out_off[1] = 1
    back_non_in_off[1] = 1
    for step in 1:k
        u = order[step]
        for prev in 1:(step - 1)
            w = order[prev]
            pidx_out = _find_nbr_entry(pat_csr.out_nbr_offsets, pat_csr.out_nbrs, w, u)
            if pidx_out != 0
                push!(back_out_step, prev)
                push!(back_out_pidx, pidx_out)
            elseif Induced
                push!(back_non_out_step, prev)
            end
            if D
                pidx_in = _find_nbr_entry(pat_csr.out_nbr_offsets, pat_csr.out_nbrs, u, w)
                if pidx_in != 0
                    push!(back_in_step, prev)
                    push!(back_in_pidx, pidx_in)
                elseif Induced
                    push!(back_non_in_step, prev)
                end
            end
        end
        back_out_off[step + 1] = length(back_out_step) + 1
        back_in_off[step + 1] = length(back_in_step) + 1
        back_non_out_off[step + 1] = length(back_non_out_step) + 1
        back_non_in_off[step + 1] = length(back_non_in_step) + 1
    end

    plan = _GeneralPlan(
        k,
        n_host,
        pat_csr,
        host_csr,
        domain_lists,
        in_domain,
        max_host,
        sym.lb_offsets,
        sym.lb_sources,
        back_out_off,
        back_out_step,
        back_out_pidx,
        back_in_off,
        back_in_step,
        back_in_pidx,
        back_non_out_off,
        back_non_out_step,
        back_non_in_off,
        back_non_in_step,
    )
    counter = _BigCounter()
    matched_host = zeros(Int, k)
    used = fill(false, n_host)
    _general_dfs!(counter, plan, matched_host, used, 1, Val(D), Val(Induced))
    return _counter_value(counter)
end

# --- Public count_embeddings ---

function _count_embeddings_impl(
    pattern::ColoredMultigraph{D}, host::ColoredMultigraph{D}, ::Val{Induced}
)::BigInt where {D,Induced}
    k = num_vertices(pattern)
    n_host = num_vertices(host)
    k == 0 && return BigInt(1)
    k > n_host && return BigInt(0)
    num_edges(pattern) > num_edges(host) && return BigInt(0)

    pat_csr = _build_emb_csr(pattern)
    host_csr = _build_emb_csr(host)

    # Fast 1-vertex path: check vertex color and self-loop profile only.
    if k == 1
        pcol = pat_csr.colors[1]
        p_lo = pat_csr.loop_offsets[1]
        p_hi = pat_csr.loop_offsets[2] - 1
        cnt = 0
        for h in 1:n_host
            host_csr.colors[h] == pcol || continue
            _profile_matches(
                host_csr.loop_colors,
                host_csr.loop_mults,
                host_csr.loop_offsets[h],
                host_csr.loop_offsets[h + 1] - 1,
                pat_csr.loop_colors,
                pat_csr.loop_mults,
                p_lo,
                p_hi,
                Val(Induced),
            ) && (cnt += 1)
        end
        return BigInt(cnt)
    end

    # Per-color incident edge multiplicity tables for domain pruning.
    need_color_tables = !(_uniform_edge_colors(pattern) && _uniform_edge_colors(host))
    p_out_col_tbl = if need_color_tables
        _build_color_mult_table(
            k,
            pat_csr.out_nbr_offsets,
            pat_csr.out_edge_offsets,
            pat_csr.out_edge_colors,
            pat_csr.out_edge_mults,
        )
    else
        Dict{Int,Int}[]
    end
    h_out_col_tbl = if need_color_tables
        _build_color_mult_table(
            n_host,
            host_csr.out_nbr_offsets,
            host_csr.out_edge_offsets,
            host_csr.out_edge_colors,
            host_csr.out_edge_mults,
        )
    else
        Dict{Int,Int}[]
    end
    p_in_col_tbl = if (need_color_tables && D)
        _build_color_mult_table(
            k,
            pat_csr.in_nbr_offsets,
            pat_csr.in_edge_offsets,
            pat_csr.in_edge_colors,
            pat_csr.in_edge_mults,
        )
    else
        Dict{Int,Int}[]
    end
    h_in_col_tbl = if (need_color_tables && D)
        _build_color_mult_table(
            n_host,
            host_csr.in_nbr_offsets,
            host_csr.in_edge_offsets,
            host_csr.in_edge_colors,
            host_csr.in_edge_mults,
        )
    else
        Dict{Int,Int}[]
    end

    # Build initial domains (sorted host vertices per pattern vertex).
    domain_lists = [Int[] for _ in 1:k]
    dom_sizes = Vector{Int}(undef, k)
    for u in 1:k
        ucol = pat_csr.colors[u]
        p_lo = pat_csr.loop_offsets[u]
        p_hi = pat_csr.loop_offsets[u + 1] - 1
        p_odeg = pat_csr.out_deg_distinct[u]
        p_omult = pat_csr.out_mult_sum[u]
        p_ideg = D ? pat_csr.in_deg_distinct[u] : 0
        p_imult = D ? pat_csr.in_mult_sum[u] : 0
        dom = domain_lists[u]
        for h in 1:n_host
            host_csr.colors[h] == ucol || continue
            host_csr.out_deg_distinct[h] >= p_odeg || continue
            host_csr.out_mult_sum[h] >= p_omult || continue
            if D
                host_csr.in_deg_distinct[h] >= p_ideg || continue
                host_csr.in_mult_sum[h] >= p_imult || continue
            end
            _profile_matches(
                host_csr.loop_colors,
                host_csr.loop_mults,
                host_csr.loop_offsets[h],
                host_csr.loop_offsets[h + 1] - 1,
                pat_csr.loop_colors,
                pat_csr.loop_mults,
                p_lo,
                p_hi,
                Val(Induced),
            ) || continue
            if need_color_tables
                _color_mult_compatible(h_out_col_tbl[h], p_out_col_tbl[u]) || continue
                if D
                    _color_mult_compatible(h_in_col_tbl[h], p_in_col_tbl[u]) || continue
                end
            end
            push!(dom, h)
        end
        isempty(dom) && return BigInt(0)
        dom_sizes[u] = length(dom)
    end

    # Quick check for uniform-edge-color mismatch on simple non-loop edges.
    uniform_colors = !need_color_tables
    if uniform_colors && !isempty(pattern.edge_colors) && !isempty(host.edge_colors)
        if pattern.edge_colors[1] != host.edge_colors[1]
            return BigInt(0)
        end
    end

    order, pos = _ri_matching_order(pat_csr, Val(D), dom_sizes)
    sym = _compute_symmetry_constraints(pattern, order, pos)

    use_bitset =
        n_host <= 128 &&
        uniform_colors &&
        _all_unit_multiplicities(pattern.multiplicities) &&
        _all_unit_multiplicities(host.multiplicities)

    if use_bitset
        if n_host <= 64
            return _count_embeddings_bitset(
                UInt64,
                pattern,
                host,
                pat_csr,
                host_csr,
                domain_lists,
                order,
                sym,
                Val(Induced),
            )
        else
            return _count_embeddings_bitset(
                UInt128,
                pattern,
                host,
                pat_csr,
                host_csr,
                domain_lists,
                order,
                sym,
                Val(Induced),
            )
        end
    end

    return _count_embeddings_general(
        pat_csr, host_csr, domain_lists, order, sym, Val(D), Val(Induced)
    )
end

"""
    count_embeddings(pattern::ColoredMultigraph{D}, host::ColoredMultigraph{D}; induced=true) -> BigInt

Return the exact number of distinct unlabeled subgraphs of `host` isomorphic to `pattern`,
preserving vertex colors, edge colors, and multiplicities.

- When `induced=true`, counts vertex-induced subgraphs (`H[im(phi)] == P`).
- When `induced=false`, counts edge-monomorphic subgraphs (`m_H(phi(u), phi(v), c) >= m_P(u, v, c)`).

Uses Grochow-Kellis BSGS symmetry-breaking derived from `automorphism_group(pattern)` so every
unlabeled embedding is visited once with exact `|Aut(pattern)|` speedup and zero post-division.

# Examples
```jldoctest
julia> tri = ColoredGraph(3, [1 => 2, 2 => 3, 3 => 1]);

julia> k4 = ColoredGraph(4, [i => j for i in 1:4 for j in (i + 1):4]);

julia> count_embeddings(tri, k4)
4
```
"""
function count_embeddings(
    pattern::ColoredMultigraph{D}, host::ColoredMultigraph{D}; induced::Bool=true
)::BigInt where {D}
    return if induced
        _count_embeddings_impl(pattern, host, Val(true))
    else
        _count_embeddings_impl(pattern, host, Val(false))
    end
end

# --- NLCE subcluster embedding matrix and topological weights ---

"""
    nlce_embedding_matrix(clusters::AbstractVector{<:LatticeCluster}; induced=true) -> Matrix{BigInt}

Build the exact subcluster embedding count matrix `M` where
`M[i, j] = count_embeddings(clusters[i].graph, clusters[j].graph; induced)`.

When `clusters` is sorted by `(num_vertices, num_edges)` (as returned by
[`enumerate_clusters`](@ref)), `M` is unit upper-triangular (`M[i, i] == 1`).
"""
function nlce_embedding_matrix(
    clusters::AbstractVector{<:LatticeCluster}; induced::Bool=true
)::Matrix{BigInt}
    m = length(clusters)
    M = zeros(BigInt, m, m)
    nv = Int[num_vertices(c.graph) for c in clusters]
    ne = Int[num_edges(c.graph) for c in clusters]
    for i in 1:m
        M[i, i] = BigInt(1)
    end
    for j in 1:m
        nv_j = nv[j]
        ne_j = ne[j]
        g_j = clusters[j].graph
        for i in 1:m
            i == j && continue
            nv_i = nv[i]
            ne_i = ne[i]
            if induced
                (nv_i < nv_j && ne_i <= ne_j) || continue
            else
                (nv_i <= nv_j && ne_i <= ne_j && (nv_i < nv_j || ne_i < ne_j)) || continue
            end
            M[i, j] = count_embeddings(clusters[i].graph, g_j; induced=induced)
        end
    end
    return M
end

"""
    nlce_subcluster_weights(clusters::AbstractVector{<:LatticeCluster}; induced=true) -> Vector{BigInt}
    nlce_subcluster_weights(M::AbstractMatrix, lattice_constants::AbstractVector) -> Vector

Compute the exact topological NLCE weights `W_top` satisfying
`W_top[i] = L(C_i) - sum_{j != i} M[i, j] * W_top[j]` (solving `M * W_top = L`), so any extensive
observable per unit cell evaluates directly as `sum(W_top[i] * O(C_i))`.

The two-argument method is type-generic over `M` and `lattice_constants`, preserving `BigInt`,
`Rational{BigInt}`, `Float64`, and automatic differentiation dual types.
"""
function nlce_subcluster_weights(
    M::AbstractMatrix{TM}, lattice_constants::AbstractVector{TL}
) where {TM,TL}
    m = length(lattice_constants)
    size(M) == (m, m) || throw(
        DimensionMismatch(
            "Embedding matrix size $(size(M)) must match lattice_constants length $m."
        ),
    )
    T = promote_type(TM, TL)
    W = Vector{T}(undef, m)
    for i in m:-1:1
        acc = convert(T, lattice_constants[i])
        for j in (i + 1):m
            mij = M[i, j]
            iszero(mij) && continue
            acc -= mij * W[j]
        end
        W[i] = acc
    end
    return W
end

function nlce_subcluster_weights(
    clusters::AbstractVector{<:LatticeCluster}; induced::Bool=true
)::Vector{BigInt}
    m = length(clusters)
    m == 0 && return BigInt[]
    M = nlce_embedding_matrix(clusters; induced=induced)
    ord = sortperm(
        1:m; by=i -> (num_vertices(clusters[i].graph), num_edges(clusters[i].graph))
    )
    W = Vector{BigInt}(undef, m)
    for k in m:-1:1
        i = ord[k]
        acc = copy(clusters[i].lattice_constant)
        for l in (k + 1):m
            j = ord[l]
            mij = M[i, j]
            iszero(mij) && continue
            acc -= mij * W[j]
        end
        W[i] = acc
    end
    return W
end

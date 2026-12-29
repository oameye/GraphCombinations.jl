# --- Exact subgraph embedding counting, decision, and enumeration ---

"""
    DefaultVertexRelation()

Default `vertex_relation` sentinel for subgraph embedding queries, requiring exact vertex-color
equality between matched pattern and host vertices.
"""
struct DefaultVertexRelation end

"""
    DefaultEdgeRelation()

Default `edge_relation` sentinel for subgraph embedding queries, requiring exact edge-color and
multiplicity agreement (`induced=true`) or host multiplicity dominance (`induced=false`).
"""
struct DefaultEdgeRelation end

mutable struct BigCounter
    lo::UInt128
    hi::BigInt
end

BigCounter() = BigCounter(UInt128(0), BigInt(0))

@inline function add_count!(counter::BigCounter, delta::Integer)::Nothing
    counter.lo += UInt128(delta)
    if counter.lo > (UInt128(1) << 120)
        counter.hi += BigInt(counter.lo)
        counter.lo = UInt128(0)
    end
    return nothing
end

@inline function counter_value(counter::BigCounter)::BigInt
    return iszero(counter.hi) ? BigInt(counter.lo) : counter.hi + BigInt(counter.lo)
end

mutable struct EmbeddingSearchState
    count::BigCounter
    matches_found::Int
    max_matches::Int
    deadline_ns::UInt64
    nodes_visited::UInt64
    stopped::Bool
    timed_out::Bool
end

function EmbeddingSearchState(max_matches::Int, deadline_ns::UInt64)
    return EmbeddingSearchState(
        BigCounter(), 0, max_matches, deadline_ns, UInt64(0), max_matches == 0, false
    )
end

@inline function check_timeout!(
    state::EmbeddingSearchState, ::Val{HasTimeout}
)::Bool where {HasTimeout}
    HasTimeout || return false
    n = state.nodes_visited
    state.nodes_visited = n + UInt64(1)
    if (n & UInt64(1023)) == UInt64(0)
        if time_ns() >= state.deadline_ns
            state.timed_out = true
            state.stopped = true
            return true
        end
    end
    return false
end

function reset_search_state!(
    state::EmbeddingSearchState, max_matches::Int, deadline_ns::UInt64
)::Nothing
    state.count.lo = UInt128(0)
    iszero(state.count.hi) || (state.count.hi = BigInt(0))
    state.matches_found = 0
    state.max_matches = max_matches
    state.deadline_ns = deadline_ns
    state.nodes_visited = UInt64(0)
    state.stopped = (max_matches == 0)
    state.timed_out = false
    return nothing
end

struct CountSink end

struct DecisionSink end

struct FirstMatchSink
    out::Vector{Int}
end

struct CallbackSink{F}
    f::F
    mapping::Vector{Int}
end

# --- Grochow-Kellis BSGS symmetry-breaking via `PermutationBSGS` ---

struct SymmetryConstraints
    lb_offsets::Vector{Int}
    lb_sources::Vector{Int}
    ub_margin::Vector{Int}
end

function trivial_symmetry_constraints(k::Int)::SymmetryConstraints
    return SymmetryConstraints(ones(Int, k + 1), Int[], zeros(Int, k))
end

function compute_symmetry_constraints(
    pattern::ColoredMultigraph{D}, order::Vector{Int}, pos::Vector{Int}
)::SymmetryConstraints where {D}
    k = num_vertices(pattern)
    aut = automorphism_group(pattern)
    if has_trivial_automorphisms(aut)
        return trivial_symmetry_constraints(k)
    end

    G = bsgs(aut)
    lb_lists = [Int[] for _ in 1:k]
    ub_margin = zeros(Int, k)
    for b in order
        has_trivial_automorphisms(G) && break
        orb = orbit(G, b)
        length(orb) > 1 || continue
        b_step = pos[b]
        ub_margin[b_step] = length(orb) - 1
        for w in orb
            w == b && continue
            push!(lb_lists[pos[w]], b_step)
        end
        G = stabilizer(G, b)
    end

    lb_offsets = Vector{Int}(undef, k + 1)
    lb_sources = Int[]
    lb_offsets[1] = 1
    for t in 1:k
        sort!(lb_lists[t])
        append!(lb_sources, lb_lists[t])
        lb_offsets[t + 1] = length(lb_sources) + 1
    end
    return SymmetryConstraints(lb_offsets, lb_sources, ub_margin)
end

# --- CSR representation for general colored multigraphs ---

struct EmbeddingGraphCSR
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

function pack_flat_adjacency_csr(
    n::Int,
    raw_offsets::Vector{Int},
    raw_targets::Vector{Int},
    raw_colors::Vector{Int},
    raw_mults::Vector{Int},
    needs_sort::Bool,
)
    if needs_sort
        slice = TripleSlice(raw_targets, raw_colors, raw_mults)
        @inbounds for u in 1:n
            lo = raw_offsets[u]
            hi = raw_offsets[u + 1] - 1
            hi > lo && heapsort_range!(slice, lo, hi, pair_key_less)
        end
    end

    nbr_offsets = Vector{Int}(undef, n + 1)
    nbrs = Int[]
    edge_offsets = Int[]
    sizehint!(nbrs, length(raw_targets))
    sizehint!(edge_offsets, length(raw_targets) + 1)
    deg_distinct = Vector{Int}(undef, n)
    mult_sum = Vector{Int}(undef, n)

    @inbounds nbr_offsets[1] = 1
    @inbounds for u in 1:n
        lo = raw_offsets[u]
        hi = raw_offsets[u + 1] - 1
        total_m = 0
        start_nbrs = length(nbrs)
        for p in lo:hi
            total_m += raw_mults[p]
            t = raw_targets[p]
            if p == lo || t != raw_targets[p - 1]
                push!(nbrs, t)
                push!(edge_offsets, p)
            end
        end
        deg_distinct[u] = length(nbrs) - start_nbrs
        mult_sum[u] = total_m
        nbr_offsets[u + 1] = length(nbrs) + 1
    end
    push!(edge_offsets, length(raw_colors) + 1)
    return nbr_offsets, nbrs, edge_offsets, raw_colors, raw_mults, deg_distinct, mult_sum
end

function build_embedding_csr(g::ColoredMultigraph{D})::EmbeddingGraphCSR where {D}
    n = num_vertices(g)
    goff = g.offsets
    gtgt = g.targets
    gec = g.edge_colors
    gmult = g.multiplicities

    loop_offsets = zeros(Int, n + 1)
    out_raw_offsets = zeros(Int, n + 1)
    in_raw_offsets = D ? zeros(Int, n + 1) : Int[]

    # Pass 1: count loops and non-loop half-edges per vertex.
    @inbounds for u in 1:n
        for idx in goff[u]:(goff[u + 1] - 1)
            v = gtgt[idx]
            if u == v
                loop_offsets[u + 1] += 1
            else
                out_raw_offsets[u + 1] += 1
                if D
                    in_raw_offsets[v + 1] += 1
                else
                    out_raw_offsets[v + 1] += 1
                end
            end
        end
    end

    @inbounds loop_offsets[1] = 1
    @inbounds out_raw_offsets[1] = 1
    @inbounds for u in 1:n
        loop_offsets[u + 1] += loop_offsets[u]
        out_raw_offsets[u + 1] += out_raw_offsets[u]
    end
    if D
        @inbounds in_raw_offsets[1] = 1
        @inbounds for u in 1:n
            in_raw_offsets[u + 1] += in_raw_offsets[u]
        end
    end

    n_loops = @inbounds loop_offsets[n + 1] - 1
    loop_colors = Vector{Int}(undef, n_loops)
    loop_mults = Vector{Int}(undef, n_loops)

    n_out = @inbounds out_raw_offsets[n + 1] - 1
    out_raw_targets = Vector{Int}(undef, n_out)
    out_raw_colors = Vector{Int}(undef, n_out)
    out_raw_mults = Vector{Int}(undef, n_out)

    n_in = D ? (@inbounds in_raw_offsets[n + 1] - 1) : 0
    in_raw_targets = Vector{Int}(undef, n_in)
    in_raw_colors = Vector{Int}(undef, n_in)
    in_raw_mults = Vector{Int}(undef, n_in)

    loop_cur = Vector{Int}(undef, n)
    out_cur = Vector{Int}(undef, n)
    in_cur = D ? Vector{Int}(undef, n) : Int[]
    @inbounds for u in 1:n
        loop_cur[u] = loop_offsets[u]
        out_cur[u] = out_raw_offsets[u]
        D && (in_cur[u] = in_raw_offsets[u])
    end

    # Pass 2: scatter into flat CSR arrays.
    @inbounds for u in 1:n
        for idx in goff[u]:(goff[u + 1] - 1)
            v = gtgt[idx]
            col = gec[idx]
            mult = gmult[idx]
            if u == v
                p = loop_cur[u]
                loop_colors[p] = col
                loop_mults[p] = mult
                loop_cur[u] = p + 1
            else
                pu = out_cur[u]
                out_raw_targets[pu] = v
                out_raw_colors[pu] = col
                out_raw_mults[pu] = mult
                out_cur[u] = pu + 1
                if D
                    pv = in_cur[v]
                    in_raw_targets[pv] = u
                    in_raw_colors[pv] = col
                    in_raw_mults[pv] = mult
                    in_cur[v] = pv + 1
                else
                    pv = out_cur[v]
                    out_raw_targets[pv] = u
                    out_raw_colors[pv] = col
                    out_raw_mults[pv] = mult
                    out_cur[v] = pv + 1
                end
            end
        end
    end

    # For directed graphs, out-rows are already sorted by `(target, color)` from `g`.
    # In-rows receive entries in ascending `u` and ascending `col` order per `u`, so they
    # are also already sorted by `(source, color)`.
    # For undirected graphs, rows may interleave `v < u` and `v > u`, so sort each row.
    out_nbr_offsets, out_nbrs, out_edge_offsets, out_edge_colors, out_edge_mults, out_deg_distinct, out_mult_sum = pack_flat_adjacency_csr(
        n, out_raw_offsets, out_raw_targets, out_raw_colors, out_raw_mults, !D
    )

    if D
        in_nbr_offsets, in_nbrs, in_edge_offsets, in_edge_colors, in_edge_mults, in_deg_distinct, in_mult_sum = pack_flat_adjacency_csr(
            n, in_raw_offsets, in_raw_targets, in_raw_colors, in_raw_mults, false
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

    return EmbeddingGraphCSR(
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

@inline function find_neighbor_entry(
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

@inline function profile_matches(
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

@inline function vertex_compatible(
    ::DefaultVertexRelation,
    pat_csr::EmbeddingGraphCSR,
    host_csr::EmbeddingGraphCSR,
    u::Int,
    h::Int,
)::Bool
    return @inbounds host_csr.colors[h] == pat_csr.colors[u]
end

@inline function vertex_compatible(
    vertex_relation, ::EmbeddingGraphCSR, ::EmbeddingGraphCSR, u::Int, h::Int
)::Bool
    return Bool(vertex_relation(u, h))
end

@inline function loop_compatible(
    ::DefaultEdgeRelation,
    pat_csr::EmbeddingGraphCSR,
    host_csr::EmbeddingGraphCSR,
    u::Int,
    h::Int,
    ::Val{Induced},
)::Bool where {Induced}
    return profile_matches(
        host_csr.loop_colors,
        host_csr.loop_mults,
        @inbounds(host_csr.loop_offsets[h]),
        @inbounds(host_csr.loop_offsets[h + 1]) - 1,
        pat_csr.loop_colors,
        pat_csr.loop_mults,
        @inbounds(pat_csr.loop_offsets[u]),
        @inbounds(pat_csr.loop_offsets[u + 1]) - 1,
        Val(Induced),
    )
end

@inline function loop_compatible(
    edge_relation,
    pat_csr::EmbeddingGraphCSR,
    host_csr::EmbeddingGraphCSR,
    u::Int,
    h::Int,
    ::Val{Induced},
)::Bool where {Induced}
    p_has_loop = @inbounds pat_csr.loop_offsets[u] < pat_csr.loop_offsets[u + 1]
    h_has_loop = @inbounds host_csr.loop_offsets[h] < host_csr.loop_offsets[h + 1]
    if p_has_loop
        h_has_loop || return false
        return Bool(edge_relation(u, u, h, h))
    end
    return Induced ? !h_has_loop : true
end

function build_color_multiplicity_table(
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

function color_multiplicity_compatible(h_tbl::Dict{Int,Int}, p_tbl::Dict{Int,Int})::Bool
    for (col, pm) in p_tbl
        get(h_tbl, col, 0) >= pm || return false
    end
    return true
end

# --- Pin (`mandatory` / `forbidden`) validation and domain filtering ---

function validate_and_apply_pins!(
    domain_lists::Vector{Vector{Int}}, k::Int, n_host::Int, mandatory, forbidden
)::Bool
    pinned_host = zeros(Int, k)
    used_pin_hosts = falses(n_host)
    for (u_raw, h_raw) in mandatory
        u = Int(u_raw)
        h = Int(h_raw)
        (1 <= u <= k) ||
            throw(ArgumentError("Mandatory pattern vertex $u is outside 1:$k."))
        (1 <= h <= n_host) ||
            throw(ArgumentError("Mandatory host vertex $h is outside 1:$n_host."))
        prev = pinned_host[u]
        if prev != 0
            prev == h || return false
        else
            used_pin_hosts[h] && return false
            pinned_host[u] = h
            used_pin_hosts[h] = true
        end
    end

    forbidden_lists = [Int[] for _ in 1:k]
    for (u_raw, h_raw) in forbidden
        u = Int(u_raw)
        h = Int(h_raw)
        (1 <= u <= k) ||
            throw(ArgumentError("Forbidden pattern vertex $u is outside 1:$k."))
        (1 <= h <= n_host) ||
            throw(ArgumentError("Forbidden host vertex $h is outside 1:$n_host."))
        pinned_host[u] == h && return false
        push!(forbidden_lists[u], h)
    end

    for u in 1:k
        dom = domain_lists[u]
        ph = pinned_host[u]
        if ph != 0
            idx = searchsortedfirst(dom, ph)
            (idx <= length(dom) && dom[idx] == ph) || return false
            resize!(dom, 1)
            dom[1] = ph
        else
            forb = forbidden_lists[u]
            if !isempty(forb)
                sort!(forb)
                unique!(forb)
            end
            write_pos = 1
            forb_pos = 1
            n_forb = length(forb)
            @inbounds for i in eachindex(dom)
                h = dom[i]
                used_pin_hosts[h] && continue
                while forb_pos <= n_forb && forb[forb_pos] < h
                    forb_pos += 1
                end
                if forb_pos <= n_forb && forb[forb_pos] == h
                    continue
                end
                dom[write_pos] = h
                write_pos += 1
            end
            resize!(dom, write_pos - 1)
            isempty(dom) && return false
        end
    end
    return true
end

# --- RI-style connectivity-first matching order ---

function ri_matching_order(
    pat::EmbeddingGraphCSR, ::Val{D}, dom_sizes::Vector{Int}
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

function build_back_edge_tables(
    pat_csr::EmbeddingGraphCSR,
    order::Vector{Int},
    ::Val{D},
    ::Val{Induced},
    ::Val{NeedPidx},
) where {D,Induced,NeedPidx}
    k = pat_csr.n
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
            pidx_out = find_neighbor_entry(pat_csr.out_nbr_offsets, pat_csr.out_nbrs, w, u)
            if pidx_out != 0
                push!(back_out_step, prev)
                NeedPidx && push!(back_out_pidx, pidx_out)
            elseif Induced
                push!(back_non_out_step, prev)
            end
            if D
                pidx_in = find_neighbor_entry(
                    pat_csr.out_nbr_offsets, pat_csr.out_nbrs, u, w
                )
                if pidx_in != 0
                    push!(back_in_step, prev)
                    NeedPidx && push!(back_in_pidx, pidx_in)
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
    return (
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
end

# --- Sink leaf handlers ---

@inline function record_leaf_bitset!(
    ::CountSink,
    state::EmbeddingSearchState,
    order::Vector{Int},
    matched_host::Vector{Int},
    cand::U,
    ::Val{Unlimited},
)::Nothing where {U<:Unsigned,Unlimited}
    n_hit = count_ones(cand)
    if Unlimited
        add_count!(state.count, n_hit)
    else
        rem = state.max_matches - state.matches_found
        take = n_hit < rem ? n_hit : rem
        add_count!(state.count, take)
        state.matches_found += take
        if state.matches_found >= state.max_matches
            state.stopped = true
        end
    end
    return nothing
end

@inline function record_leaf_bitset!(
    ::DecisionSink,
    state::EmbeddingSearchState,
    ::Vector{Int},
    ::Vector{Int},
    ::U,
    ::Val{Unlimited},
)::Nothing where {U<:Unsigned,Unlimited}
    state.matches_found = 1
    state.stopped = true
    return nothing
end

@inline function record_leaf_bitset!(
    sink::FirstMatchSink,
    state::EmbeddingSearchState,
    order::Vector{Int},
    matched_host::Vector{Int},
    cand::U,
    ::Val{Unlimited},
)::Nothing where {U<:Unsigned,Unlimited}
    k = length(order)
    out = sink.out
    resize!(out, k)
    @inbounds for s in 1:(k - 1)
        out[order[s]] = matched_host[s]
    end
    @inbounds out[order[k]] = trailing_zeros(cand) + 1
    state.matches_found = 1
    state.stopped = true
    return nothing
end

@inline function record_leaf_bitset!(
    sink::CallbackSink,
    state::EmbeddingSearchState,
    order::Vector{Int},
    matched_host::Vector{Int},
    cand::U,
    ::Val{Unlimited},
)::Nothing where {U<:Unsigned,Unlimited}
    k = length(order)
    mapping = sink.mapping
    @inbounds for s in 1:(k - 1)
        mapping[order[s]] = matched_host[s]
    end
    last_pat = @inbounds order[k]
    rem_cand = cand
    while !iszero(rem_cand)
        bit = rem_cand & -rem_cand
        h = trailing_zeros(rem_cand) + 1
        rem_cand ⊻= bit
        @inbounds mapping[last_pat] = h
        sink.f(mapping)
        state.matches_found += 1
        if !Unlimited && state.matches_found >= state.max_matches
            state.stopped = true
            return nothing
        end
    end
    return nothing
end

@inline function record_leaf_single!(
    ::CountSink,
    state::EmbeddingSearchState,
    ::Vector{Int},
    ::Vector{Int},
    ::Int,
    ::Val{Unlimited},
)::Nothing where {Unlimited}
    add_count!(state.count, 1)
    if !Unlimited
        state.matches_found += 1
        if state.matches_found >= state.max_matches
            state.stopped = true
        end
    end
    return nothing
end

@inline function record_leaf_single!(
    ::DecisionSink,
    state::EmbeddingSearchState,
    ::Vector{Int},
    ::Vector{Int},
    ::Int,
    ::Val{Unlimited},
)::Nothing where {Unlimited}
    state.matches_found = 1
    state.stopped = true
    return nothing
end

@inline function record_leaf_single!(
    sink::FirstMatchSink,
    state::EmbeddingSearchState,
    order::Vector{Int},
    matched_host::Vector{Int},
    h::Int,
    ::Val{Unlimited},
)::Nothing where {Unlimited}
    k = length(order)
    out = sink.out
    resize!(out, k)
    @inbounds for s in 1:(k - 1)
        out[order[s]] = matched_host[s]
    end
    @inbounds out[order[k]] = h
    state.matches_found = 1
    state.stopped = true
    return nothing
end

@inline function record_leaf_single!(
    sink::CallbackSink,
    state::EmbeddingSearchState,
    order::Vector{Int},
    matched_host::Vector{Int},
    h::Int,
    ::Val{Unlimited},
)::Nothing where {Unlimited}
    k = length(order)
    mapping = sink.mapping
    @inbounds for s in 1:(k - 1)
        mapping[order[s]] = matched_host[s]
    end
    @inbounds mapping[order[k]] = h
    sink.f(mapping)
    state.matches_found += 1
    if !Unlimited && state.matches_found >= state.max_matches
        state.stopped = true
    end
    return nothing
end

# --- Fast UInt64 / UInt128 bitset search for simple single-edge-color hosts (n_host <= 128) ---

struct BitsetPlan{U<:Unsigned}
    k::Int
    n_host::Int
    order::Vector{Int}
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

function bitset_dfs!(
    sink::S,
    state::EmbeddingSearchState,
    plan::BitsetPlan{U},
    matched_host::Vector{Int},
    step::Int,
    used_mask::U,
    ::Val{D},
    ::Val{Induced},
    ::Val{Unlimited},
    ::Val{HasTimeout},
)::Nothing where {S,U<:Unsigned,D,Induced,Unlimited,HasTimeout}
    check_timeout!(state, Val(HasTimeout)) && return nothing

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
        record_leaf_bitset!(sink, state, plan.order, matched_host, cand, Val(Unlimited))
        return nothing
    end

    next_step = step + 1
    while !iszero(cand)
        bit = cand & -cand
        h = trailing_zeros(cand) + 1
        cand ⊻= bit
        @inbounds matched_host[step] = h
        bitset_dfs!(
            sink,
            state,
            plan,
            matched_host,
            next_step,
            used_mask | bit,
            Val(D),
            Val(Induced),
            Val(Unlimited),
            Val(HasTimeout),
        )
        state.stopped && return nothing
    end
    return nothing
end

function run_embeddings_bitset!(
    sink::S,
    state::EmbeddingSearchState,
    ::Type{U},
    ::Val{D},
    pat_csr::EmbeddingGraphCSR,
    host_csr::EmbeddingGraphCSR,
    domain_lists::Vector{Vector{Int}},
    order::Vector{Int},
    sym::SymmetryConstraints,
    ::Val{Induced},
    ::Val{Unlimited},
    ::Val{HasTimeout},
)::Nothing where {S,U<:Unsigned,D,Induced,Unlimited,HasTimeout}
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
        iszero(mask) && return nothing
        domain_mask[step] = mask
    end

    back_out_off, back_out_step, _, back_in_off, back_in_step, _, back_non_out_off, back_non_out_step, back_non_in_off, back_non_in_step = build_back_edge_tables(
        pat_csr, order, Val(D), Val(Induced), Val(false)
    )

    plan = BitsetPlan{U}(
        k,
        n_host,
        order,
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
    matched_host = zeros(Int, k)
    bitset_dfs!(
        sink,
        state,
        plan,
        matched_host,
        1,
        U(0),
        Val(D),
        Val(Induced),
        Val(Unlimited),
        Val(HasTimeout),
    )
    return nothing
end

# --- General CSR backtracking search (arbitrary size, edge colors, multigraphs, custom edge predicates) ---

struct GeneralPlan{ER}
    k::Int
    order::Vector{Int}
    pat::EmbeddingGraphCSR
    host::EmbeddingGraphCSR
    edge_relation::ER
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

@inline function first_greater_index(vec::Vector{Int}, lo::Int, hi::Int, target::Int)::Int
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

@inline function back_out_edge_ok(
    plan::GeneralPlan{DefaultEdgeRelation},
    ::Int,
    ::Int,
    pidx::Int,
    ::Int,
    ::Int,
    hidx::Int,
    ::Val{Induced},
)::Bool where {Induced}
    host = plan.host
    pat = plan.pat
    return profile_matches(
        host.out_edge_colors,
        host.out_edge_mults,
        @inbounds(host.out_edge_offsets[hidx]),
        @inbounds(host.out_edge_offsets[hidx + 1]) - 1,
        pat.out_edge_colors,
        pat.out_edge_mults,
        @inbounds(pat.out_edge_offsets[pidx]),
        @inbounds(pat.out_edge_offsets[pidx + 1]) - 1,
        Val(Induced),
    )
end

@inline function back_out_edge_ok(
    plan::GeneralPlan{ER}, pw::Int, pu::Int, ::Int, hw::Int, h::Int, ::Int, ::Val{Induced}
)::Bool where {ER,Induced}
    return Bool(plan.edge_relation(pw, pu, hw, h))
end

@inline function back_in_edge_ok(
    plan::GeneralPlan{DefaultEdgeRelation},
    ::Int,
    ::Int,
    pidx::Int,
    ::Int,
    ::Int,
    hidx::Int,
    ::Val{Induced},
)::Bool where {Induced}
    host = plan.host
    pat = plan.pat
    return profile_matches(
        host.in_edge_colors,
        host.in_edge_mults,
        @inbounds(host.in_edge_offsets[hidx]),
        @inbounds(host.in_edge_offsets[hidx + 1]) - 1,
        pat.out_edge_colors,
        pat.out_edge_mults,
        @inbounds(pat.out_edge_offsets[pidx]),
        @inbounds(pat.out_edge_offsets[pidx + 1]) - 1,
        Val(Induced),
    )
end

@inline function back_in_edge_ok(
    plan::GeneralPlan{ER}, pu::Int, pw::Int, ::Int, h::Int, hw::Int, ::Int, ::Val{Induced}
)::Bool where {ER,Induced}
    return Bool(plan.edge_relation(pu, pw, h, hw))
end

function general_candidate_ok(
    plan::GeneralPlan,
    matched_host::Vector{Int},
    step::Int,
    h::Int,
    ::Val{D},
    ::Val{Induced},
)::Bool where {D,Induced}
    host = plan.host
    pu = @inbounds plan.order[step]

    @inbounds for idx in plan.back_out_off[step]:(plan.back_out_off[step + 1] - 1)
        prev = plan.back_out_step[idx]
        pidx = plan.back_out_pidx[idx]
        hw = matched_host[prev]
        hidx = find_neighbor_entry(host.out_nbr_offsets, host.out_nbrs, hw, h)
        hidx == 0 && return false
        back_out_edge_ok(plan, plan.order[prev], pu, pidx, hw, h, hidx, Val(Induced)) ||
            return false
    end

    if D
        @inbounds for idx in plan.back_in_off[step]:(plan.back_in_off[step + 1] - 1)
            prev = plan.back_in_step[idx]
            pidx = plan.back_in_pidx[idx]
            hw = matched_host[prev]
            hidx = find_neighbor_entry(host.in_nbr_offsets, host.in_nbrs, hw, h)
            hidx == 0 && return false
            back_in_edge_ok(plan, pu, plan.order[prev], pidx, h, hw, hidx, Val(Induced)) ||
                return false
        end
    end

    if Induced
        @inbounds for idx in
                      plan.back_non_out_off[step]:(plan.back_non_out_off[step + 1] - 1)

            hw = matched_host[plan.back_non_out_step[idx]]
            find_neighbor_entry(host.out_nbr_offsets, host.out_nbrs, hw, h) == 0 ||
                return false
        end
        if D
            @inbounds for idx in
                          plan.back_non_in_off[step]:(plan.back_non_in_off[step + 1] - 1)

                hw = matched_host[plan.back_non_in_step[idx]]
                find_neighbor_entry(host.in_nbr_offsets, host.in_nbrs, hw, h) == 0 ||
                    return false
            end
        end
    end
    return true
end

function general_dfs!(
    sink::S,
    state::EmbeddingSearchState,
    plan::GeneralPlan,
    matched_host::Vector{Int},
    used::Vector{Bool},
    step::Int,
    ::Val{D},
    ::Val{Induced},
    ::Val{Unlimited},
    ::Val{HasTimeout},
)::Nothing where {S,D,Induced,Unlimited,HasTimeout}
    check_timeout!(state, Val(HasTimeout)) && return nothing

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
    start_idx = lb > 0 ? first_greater_index(cand_vec, cand_lo, cand_hi, lb) : cand_lo
    in_dom = plan.in_domain
    is_leaf = (step == plan.k)

    @inbounds for idx in start_idx:cand_hi
        h = cand_vec[idx]
        h > max_h && break
        used[h] && continue
        in_dom[h, step] || continue
        general_candidate_ok(plan, matched_host, step, h, Val(D), Val(Induced)) || continue
        if is_leaf
            record_leaf_single!(sink, state, plan.order, matched_host, h, Val(Unlimited))
            state.stopped && return nothing
        else
            used[h] = true
            matched_host[step] = h
            general_dfs!(
                sink,
                state,
                plan,
                matched_host,
                used,
                step + 1,
                Val(D),
                Val(Induced),
                Val(Unlimited),
                Val(HasTimeout),
            )
            used[h] = false
            state.stopped && return nothing
        end
    end
    return nothing
end

function run_embeddings_general!(
    sink::S,
    state::EmbeddingSearchState,
    pat_csr::EmbeddingGraphCSR,
    host_csr::EmbeddingGraphCSR,
    edge_relation::ER,
    domain_lists_by_pat::Vector{Vector{Int}},
    order::Vector{Int},
    sym::SymmetryConstraints,
    ::Val{D},
    ::Val{Induced},
    ::Val{Unlimited},
    ::Val{HasTimeout},
)::Nothing where {S,ER,D,Induced,Unlimited,HasTimeout}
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
        isempty(filtered) && return nothing
        domain_lists[step] = filtered
    end

    back_out_off, back_out_step, back_out_pidx, back_in_off, back_in_step, back_in_pidx, back_non_out_off, back_non_out_step, back_non_in_off, back_non_in_step = build_back_edge_tables(
        pat_csr, order, Val(D), Val(Induced), Val(true)
    )

    plan = GeneralPlan{ER}(
        k,
        order,
        pat_csr,
        host_csr,
        edge_relation,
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
    matched_host = zeros(Int, k)
    used = fill(false, n_host)
    general_dfs!(
        sink,
        state,
        plan,
        matched_host,
        used,
        1,
        Val(D),
        Val(Induced),
        Val(Unlimited),
        Val(HasTimeout),
    )
    return nothing
end

# --- Unified embedding search driver ---

@inline function has_custom_constraints(
    vertex_relation, edge_relation, mandatory, forbidden
)::Bool
    return !(vertex_relation isa DefaultVertexRelation) ||
           !(edge_relation isa DefaultEdgeRelation) ||
           !isempty(mandatory) ||
           !isempty(forbidden)
end

function compute_deadline_ns(timeout::Real)::Tuple{UInt64,Bool}
    t = Float64(timeout)
    if isnan(t) || t <= 0.0
        throw(ArgumentError("timeout must be positive or Inf."))
    end
    if isinf(t)
        return typemax(UInt64), false
    end
    delta_ns = floor(UInt64, min(t, 1e9) * 1.0e9)
    now = time_ns()
    deadline = now > typemax(UInt64) - delta_ns ? typemax(UInt64) : now + delta_ns
    return deadline, true
end

function dispatch_embeddings_bitset!(
    sink::S,
    state::EmbeddingSearchState,
    ::Type{U},
    ::Val{D},
    pat_csr::EmbeddingGraphCSR,
    host_csr::EmbeddingGraphCSR,
    domain_lists::Vector{Vector{Int}},
    order::Vector{Int},
    sym::SymmetryConstraints,
    ::Val{Induced},
    unlimited::Bool,
    has_timeout::Bool,
)::Nothing where {S,U<:Unsigned,D,Induced}
    if unlimited && !has_timeout
        run_embeddings_bitset!(
            sink,
            state,
            U,
            Val(D),
            pat_csr,
            host_csr,
            domain_lists,
            order,
            sym,
            Val(Induced),
            Val(true),
            Val(false),
        )
    elseif !unlimited && !has_timeout
        run_embeddings_bitset!(
            sink,
            state,
            U,
            Val(D),
            pat_csr,
            host_csr,
            domain_lists,
            order,
            sym,
            Val(Induced),
            Val(false),
            Val(false),
        )
    elseif unlimited && has_timeout
        run_embeddings_bitset!(
            sink,
            state,
            U,
            Val(D),
            pat_csr,
            host_csr,
            domain_lists,
            order,
            sym,
            Val(Induced),
            Val(true),
            Val(true),
        )
    else
        run_embeddings_bitset!(
            sink,
            state,
            U,
            Val(D),
            pat_csr,
            host_csr,
            domain_lists,
            order,
            sym,
            Val(Induced),
            Val(false),
            Val(true),
        )
    end
    return nothing
end

function run_embeddings_core!(
    sink::S,
    pattern::ColoredMultigraph{D},
    host::ColoredMultigraph{D},
    ::Val{Induced},
    use_symmetry_breaking::Bool,
    max_matches::Int,
    vertex_relation::VR,
    edge_relation::ER,
    mandatory,
    forbidden,
    timeout::Real,
)::EmbeddingSearchState where {S,D,Induced,VR,ER}
    max_matches >= 0 || throw(ArgumentError("max_matches must be non-negative."))
    deadline_ns, has_timeout = compute_deadline_ns(timeout)
    state = EmbeddingSearchState(max_matches, deadline_ns)

    k = num_vertices(pattern)
    n_host = num_vertices(host)

    # Validate pin bounds even when early exits trigger.
    if !isempty(mandatory) || !isempty(forbidden)
        for (u_raw, h_raw) in mandatory
            u, h = Int(u_raw), Int(h_raw)
            (1 <= u <= k) ||
                throw(ArgumentError("Mandatory pattern vertex $u is outside 1:$k."))
            (1 <= h <= n_host) ||
                throw(ArgumentError("Mandatory host vertex $h is outside 1:$n_host."))
        end
        for (u_raw, h_raw) in forbidden
            u, h = Int(u_raw), Int(h_raw)
            (1 <= u <= k) ||
                throw(ArgumentError("Forbidden pattern vertex $u is outside 1:$k."))
            (1 <= h <= n_host) ||
                throw(ArgumentError("Forbidden host vertex $h is outside 1:$n_host."))
        end
    end

    state.stopped && return state

    if k == 0
        if sink isa CountSink
            add_count!(state.count, 1)
            state.matches_found = 1
        elseif sink isa DecisionSink
            state.matches_found = 1
            state.stopped = true
        elseif sink isa FirstMatchSink
            empty!(sink.out)
            state.matches_found = 1
            state.stopped = true
        elseif sink isa CallbackSink
            empty!(sink.mapping)
            sink.f(sink.mapping)
            state.matches_found = 1
        end
        return state
    end

    k > n_host && return state
    if edge_relation isa DefaultEdgeRelation && num_edges(pattern) > num_edges(host)
        return state
    end

    pat_csr = build_embedding_csr(pattern)
    host_csr = build_embedding_csr(host)

    # Fast 1-vertex path: check vertex compatibility, self-loop compatibility, and pins.
    if k == 1
        domain1 = [Int[]]
        dom1 = domain1[1]
        for h in 1:n_host
            vertex_compatible(vertex_relation, pat_csr, host_csr, 1, h) || continue
            loop_compatible(edge_relation, pat_csr, host_csr, 1, h, Val(Induced)) ||
                continue
            push!(dom1, h)
        end
        isempty(dom1) && return state
        if !isempty(mandatory) || !isempty(forbidden)
            validate_and_apply_pins!(domain1, 1, n_host, mandatory, forbidden) ||
                return state
        end
        order1 = Int[1]
        mh1 = Int[0]
        unlimited = (max_matches == typemax(Int))
        for h in domain1[1]
            if unlimited
                record_leaf_single!(sink, state, order1, mh1, h, Val(true))
            else
                record_leaf_single!(sink, state, order1, mh1, h, Val(false))
            end
            state.stopped && break
        end
        return state
    end

    default_edge = (edge_relation isa DefaultEdgeRelation)
    uniform_colors =
        default_edge && uniform_edge_colors(pattern) && uniform_edge_colors(host)
    if uniform_colors && !isempty(pattern.edge_colors) && !isempty(host.edge_colors)
        if pattern.edge_colors[1] != host.edge_colors[1]
            return state
        end
    end
    need_color_tables = default_edge && !uniform_colors

    p_out_col_tbl = if need_color_tables
        build_color_multiplicity_table(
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
        build_color_multiplicity_table(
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
        build_color_multiplicity_table(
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
        build_color_multiplicity_table(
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
    for u in 1:k
        p_odeg = pat_csr.out_deg_distinct[u]
        p_omult = pat_csr.out_mult_sum[u]
        p_ideg = D ? pat_csr.in_deg_distinct[u] : 0
        p_imult = D ? pat_csr.in_mult_sum[u] : 0
        dom = domain_lists[u]
        for h in 1:n_host
            vertex_compatible(vertex_relation, pat_csr, host_csr, u, h) || continue
            host_csr.out_deg_distinct[h] >= p_odeg || continue
            if default_edge
                host_csr.out_mult_sum[h] >= p_omult || continue
            end
            if D
                host_csr.in_deg_distinct[h] >= p_ideg || continue
                if default_edge
                    host_csr.in_mult_sum[h] >= p_imult || continue
                end
            end
            loop_compatible(edge_relation, pat_csr, host_csr, u, h, Val(Induced)) ||
                continue
            if need_color_tables
                color_multiplicity_compatible(h_out_col_tbl[h], p_out_col_tbl[u]) ||
                    continue
                if D
                    color_multiplicity_compatible(h_in_col_tbl[h], p_in_col_tbl[u]) ||
                        continue
                end
            end
            push!(dom, h)
        end
        isempty(dom) && return state
    end

    if !isempty(mandatory) || !isempty(forbidden)
        validate_and_apply_pins!(domain_lists, k, n_host, mandatory, forbidden) ||
            return state
    end

    # Reject early if fewer than k distinct host vertices appear across all domains.
    if n_host <= 64
        union_mask = UInt64(0)
        @inbounds for u in 1:k
            for h in domain_lists[u]
                union_mask |= UInt64(1) << (h - 1)
            end
        end
        count_ones(union_mask) < k && return state
    else
        seen_host = falses(n_host)
        seen_count = 0
        @inbounds for u in 1:k
            for h in domain_lists[u]
                if !seen_host[h]
                    seen_host[h] = true
                    seen_count += 1
                end
            end
        end
        seen_count < k && return state
    end

    dom_sizes = Vector{Int}(undef, k)
    @inbounds for u in 1:k
        dom_sizes[u] = length(domain_lists[u])
    end
    order, pos = ri_matching_order(pat_csr, Val(D), dom_sizes)
    sym = if use_symmetry_breaking
        compute_symmetry_constraints(pattern, order, pos)
    else
        trivial_symmetry_constraints(k)
    end

    use_bitset =
        default_edge &&
        n_host <= 128 &&
        uniform_colors &&
        all_unit_multiplicities(pattern.multiplicities) &&
        all_unit_multiplicities(host.multiplicities)

    unlimited = (max_matches == typemax(Int))

    if use_bitset
        if n_host <= 64
            dispatch_embeddings_bitset!(
                sink,
                state,
                UInt64,
                Val(D),
                pat_csr,
                host_csr,
                domain_lists,
                order,
                sym,
                Val(Induced),
                unlimited,
                has_timeout,
            )
        else
            dispatch_embeddings_bitset!(
                sink,
                state,
                UInt128,
                Val(D),
                pat_csr,
                host_csr,
                domain_lists,
                order,
                sym,
                Val(Induced),
                unlimited,
                has_timeout,
            )
        end
        return state
    end

    if unlimited && !has_timeout
        run_embeddings_general!(
            sink,
            state,
            pat_csr,
            host_csr,
            edge_relation,
            domain_lists,
            order,
            sym,
            Val(D),
            Val(Induced),
            Val(true),
            Val(false),
        )
    elseif !unlimited && !has_timeout
        run_embeddings_general!(
            sink,
            state,
            pat_csr,
            host_csr,
            edge_relation,
            domain_lists,
            order,
            sym,
            Val(D),
            Val(Induced),
            Val(false),
            Val(false),
        )
    elseif unlimited && has_timeout
        run_embeddings_general!(
            sink,
            state,
            pat_csr,
            host_csr,
            edge_relation,
            domain_lists,
            order,
            sym,
            Val(D),
            Val(Induced),
            Val(true),
            Val(true),
        )
    else
        run_embeddings_general!(
            sink,
            state,
            pat_csr,
            host_csr,
            edge_relation,
            domain_lists,
            order,
            sym,
            Val(D),
            Val(Induced),
            Val(false),
            Val(true),
        )
    end
    return state
end

# --- Public subgraph embedding API ---

"""
    count_embeddings(
        pattern::ColoredMultigraph{D},
        host::ColoredMultigraph{D};
        induced=true,
        labeled=false,
        max_matches=typemax(Int),
        vertex_relation=DefaultVertexRelation(),
        edge_relation=DefaultEdgeRelation(),
        mandatory=(),
        forbidden=(),
        timeout=Inf,
    ) -> BigInt
    count_embeddings(
        pat::EmbeddingPattern{D},
        host::ColoredMultigraph{D};
        max_matches=typemax(Int),
        timeout=Inf,
    ) -> BigInt

Return the exact number of subgraph embeddings of `pattern` in `host`, preserving vertex
colors, edge colors, and multiplicities.

- When `induced=true`, matches vertex-induced subgraphs (`H[im(phi)] == P`).
- When `induced=false`, matches edge-monomorphic subgraphs (`m_H(phi(u), phi(v), c) >= m_P(u, v, c)`).
- When `labeled=false` (default), counts distinct unlabeled embeddings modulo `Aut(pattern)`
  using Grochow-Kellis BSGS symmetry-breaking for an exact `|Aut(pattern)|` speedup.
- When `labeled=true`, counts all injective mappings `phi: V(pattern) -> V(host)`.

Optional VF2-style predicates and constraints:
- `vertex_relation(u, h) -> Bool` replaces vertex-color equality between pattern vertex `u`
  and host vertex `h`.
- `edge_relation(u, v, hu, hv) -> Bool` replaces edge-color/multiplicity matching on matched
  edges `(u, v) -> (hu, hv)` (symmetric in `(u, v)` and `(hu, hv)` for undirected graphs).
- `mandatory` and `forbidden` accept iterables of `(u, h)` / `u => h` pairs pinning or
  forbidding pattern vertex `u` from mapping to host vertex `h`.
- `max_matches` caps the count, and `timeout` (in seconds) stops the search early.

Custom `vertex_relation`, `edge_relation`, `mandatory`, or `forbidden` constraints may break
`Aut(pattern)` symmetry and therefore require `labeled=true`.

# Examples

```jldoctest
julia> tri = ColoredGraph(3, [1 => 2, 2 => 3, 3 => 1]);

julia> k4 = ColoredGraph(4, [i => j for i in 1:4 for j in (i + 1):4]);

julia> count_embeddings(tri, k4), count_embeddings(tri, k4; labeled=true)
(4, 24)
```

See also [`has_embedding`](@ref), [`find_embedding`](@ref), [`foreach_embedding`](@ref).
"""
function count_embeddings(
    pattern::ColoredMultigraph{D},
    host::ColoredMultigraph{D};
    induced::Bool=true,
    labeled::Bool=false,
    max_matches::Int=typemax(Int),
    vertex_relation=DefaultVertexRelation(),
    edge_relation=DefaultEdgeRelation(),
    mandatory=(),
    forbidden=(),
    timeout::Real=Inf,
)::BigInt where {D}
    custom = has_custom_constraints(vertex_relation, edge_relation, mandatory, forbidden)
    if custom && !labeled
        throw(
            ArgumentError(
                "Custom vertex_relation, edge_relation, mandatory, or forbidden constraints require labeled=true.",
            ),
        )
    end
    use_sym = !labeled && !custom
    state = if induced
        run_embeddings_core!(
            CountSink(),
            pattern,
            host,
            Val(true),
            use_sym,
            max_matches,
            vertex_relation,
            edge_relation,
            mandatory,
            forbidden,
            timeout,
        )
    else
        run_embeddings_core!(
            CountSink(),
            pattern,
            host,
            Val(false),
            use_sym,
            max_matches,
            vertex_relation,
            edge_relation,
            mandatory,
            forbidden,
            timeout,
        )
    end
    return counter_value(state.count)
end

"""
    has_embedding(
        pattern::ColoredMultigraph{D},
        host::ColoredMultigraph{D};
        induced=true,
        vertex_relation=DefaultVertexRelation(),
        edge_relation=DefaultEdgeRelation(),
        mandatory=(),
        forbidden=(),
        timeout=Inf,
    ) -> Bool
    has_embedding(
        pat::EmbeddingPattern{D},
        host::ColoredMultigraph{D};
        timeout=Inf,
    ) -> Bool

Return whether `pattern` embeds into `host` as an induced (`induced=true`) or edge-monomorphic
(`induced=false`) subgraph, stopping immediately on the first match.

Supports custom `vertex_relation(u, h)`, `edge_relation(u, v, hu, hv)`, `mandatory` and
`forbidden` vertex-pair constraints, and `timeout` (in seconds). When no custom constraints
are given, Grochow-Kellis BSGS symmetry-breaking accelerates unsatisfiable searches by
`|Aut(pattern)|`.

# Examples

```jldoctest
julia> tri = ColoredGraph(3, [1 => 2, 2 => 3, 3 => 1]);

julia> c4 = ColoredGraph(4, [1 => 2, 2 => 3, 3 => 4, 4 => 1]);

julia> k4 = ColoredGraph(4, [i => j for i in 1:4 for j in (i + 1):4]);

julia> has_embedding(tri, c4), has_embedding(tri, k4)
(false, true)
```

See also [`find_embedding`](@ref), [`foreach_embedding`](@ref), [`count_embeddings`](@ref).
"""
function has_embedding(
    pattern::ColoredMultigraph{D},
    host::ColoredMultigraph{D};
    induced::Bool=true,
    vertex_relation=DefaultVertexRelation(),
    edge_relation=DefaultEdgeRelation(),
    mandatory=(),
    forbidden=(),
    timeout::Real=Inf,
)::Bool where {D}
    use_sym = !has_custom_constraints(vertex_relation, edge_relation, mandatory, forbidden)
    state = if induced
        run_embeddings_core!(
            DecisionSink(),
            pattern,
            host,
            Val(true),
            use_sym,
            1,
            vertex_relation,
            edge_relation,
            mandatory,
            forbidden,
            timeout,
        )
    else
        run_embeddings_core!(
            DecisionSink(),
            pattern,
            host,
            Val(false),
            use_sym,
            1,
            vertex_relation,
            edge_relation,
            mandatory,
            forbidden,
            timeout,
        )
    end
    return state.matches_found > 0
end

"""
    find_embedding(
        pattern::ColoredMultigraph{D},
        host::ColoredMultigraph{D};
        induced=true,
        vertex_relation=DefaultVertexRelation(),
        edge_relation=DefaultEdgeRelation(),
        mandatory=(),
        forbidden=(),
        timeout=Inf,
    ) -> Tuple{Bool,Vector{Int}}
    find_embedding(
        pat::EmbeddingPattern{D},
        host::ColoredMultigraph{D};
        timeout=Inf,
    ) -> Tuple{Bool,Vector{Int}}

Find one subgraph embedding of `pattern` into `host`, returning `(true, mapping)` or
`(false, Int[])`.

On success, `mapping[u]` is the host vertex matched to pattern vertex `u`. Returns
`(false, Int[])` if no embedding exists or `timeout` is reached. Supports induced
(`induced=true`) and edge-monomorphic (`induced=false`) matching, custom
`vertex_relation(u, h)`, `edge_relation(u, v, hu, hv)`, `mandatory` and `forbidden`
constraints, and `timeout` (in seconds).

# Examples

```jldoctest
julia> p3 = ColoredGraph(3, [1 => 2, 2 => 3]);

julia> k4 = ColoredGraph(4, [i => j for i in 1:4 for j in (i + 1):4]);

julia> ok, phi = find_embedding(p3, k4; induced=false, mandatory=[1 => 4]);

julia> ok && phi[1] == 4 && length(unique(phi)) == 3
true
```

See also [`has_embedding`](@ref), [`foreach_embedding`](@ref), [`count_embeddings`](@ref).
"""
function find_embedding(
    pattern::ColoredMultigraph{D},
    host::ColoredMultigraph{D};
    induced::Bool=true,
    vertex_relation=DefaultVertexRelation(),
    edge_relation=DefaultEdgeRelation(),
    mandatory=(),
    forbidden=(),
    timeout::Real=Inf,
)::Tuple{Bool,Vector{Int}} where {D}
    out = Int[]
    use_sym = !has_custom_constraints(vertex_relation, edge_relation, mandatory, forbidden)
    state = if induced
        run_embeddings_core!(
            FirstMatchSink(out),
            pattern,
            host,
            Val(true),
            use_sym,
            1,
            vertex_relation,
            edge_relation,
            mandatory,
            forbidden,
            timeout,
        )
    else
        run_embeddings_core!(
            FirstMatchSink(out),
            pattern,
            host,
            Val(false),
            use_sym,
            1,
            vertex_relation,
            edge_relation,
            mandatory,
            forbidden,
            timeout,
        )
    end
    if state.matches_found > 0
        return (true, out)
    end
    return (false, Int[])
end

"""
    foreach_embedding(
        f,
        pattern::ColoredMultigraph{D},
        host::ColoredMultigraph{D};
        induced=true,
        labeled=false,
        max_matches=typemax(Int),
        vertex_relation=DefaultVertexRelation(),
        edge_relation=DefaultEdgeRelation(),
        mandatory=(),
        forbidden=(),
        timeout=Inf,
    ) -> Nothing
    foreach_embedding(
        f,
        pat::EmbeddingPattern{D},
        host::ColoredMultigraph{D};
        max_matches=typemax(Int),
        timeout=Inf,
    ) -> Nothing

Stream subgraph embeddings of `pattern` into `host`, calling `f(mapping)` for each match
where `mapping::Vector{Int}` maps pattern vertex `u` to host vertex `mapping[u]`.

The vector `mapping` is reused across calls to `f`; copy it if you retain it. When
`labeled=false` (default), visits one representative per unlabeled embedding modulo
`Aut(pattern)` via Grochow-Kellis BSGS symmetry-breaking; when `labeled=true`, visits every
injective mapping `phi: V(pattern) -> V(host)`. Custom `vertex_relation`, `edge_relation`,
`mandatory`, or `forbidden` constraints require `labeled=true`.

# Examples

```jldoctest
julia> tri = ColoredGraph(3, [1 => 2, 2 => 3, 3 => 1]);

julia> k4 = ColoredGraph(4, [i => j for i in 1:4 for j in (i + 1):4]);

julia> let found = Vector{Int}[]
           foreach_embedding(m -> push!(found, copy(m)), tri, k4)
           length(found)
       end
4
```

See also [`find_embedding`](@ref), [`has_embedding`](@ref), [`count_embeddings`](@ref).
"""
function foreach_embedding(
    f,
    pattern::ColoredMultigraph{D},
    host::ColoredMultigraph{D};
    induced::Bool=true,
    labeled::Bool=false,
    max_matches::Int=typemax(Int),
    vertex_relation=DefaultVertexRelation(),
    edge_relation=DefaultEdgeRelation(),
    mandatory=(),
    forbidden=(),
    timeout::Real=Inf,
)::Nothing where {D}
    custom = has_custom_constraints(vertex_relation, edge_relation, mandatory, forbidden)
    if custom && !labeled
        throw(
            ArgumentError(
                "Custom vertex_relation, edge_relation, mandatory, or forbidden constraints require labeled=true.",
            ),
        )
    end
    use_sym = !labeled && !custom
    mapping = Vector{Int}(undef, num_vertices(pattern))
    sink = CallbackSink(f, mapping)
    if induced
        run_embeddings_core!(
            sink,
            pattern,
            host,
            Val(true),
            use_sym,
            max_matches,
            vertex_relation,
            edge_relation,
            mandatory,
            forbidden,
            timeout,
        )
    else
        run_embeddings_core!(
            sink,
            pattern,
            host,
            Val(false),
            use_sym,
            max_matches,
            vertex_relation,
            edge_relation,
            mandatory,
            forbidden,
            timeout,
        )
    end
    return nothing
end

"""
    GraphCombinationsAlg()

Return a `Graphs.Experimental.IsomorphismAlgorithm` backed by `GraphCombinations.jl`.

Requires `Graphs.jl` to be loaded (`using Graphs`). Pass `GraphCombinationsAlg()` as the
third argument to any of the nine `Graphs.Experimental` isomorphism and subgraph-isomorphism
functions:

- `Graphs.Experimental.has_isomorph`, `count_isomorph`, `all_isomorph`
- `Graphs.Experimental.has_subgraphisomorph`, `count_subgraphisomorph`, `all_subgraphisomorph`
- `Graphs.Experimental.has_induced_subgraphisomorph`, `count_induced_subgraphisomorph`,
  `all_induced_subgraphisomorph`

Full-graph `has_isomorph` and `count_isomorph` (without custom `vertex_relation` or
`edge_relation`) dispatch directly to [`is_isomorphic`](@ref) and [`automorphism_group`](@ref),
avoiding exponential enumeration on symmetric or regular graphs. Subgraph and
predicate-constrained queries delegate to [`has_embedding`](@ref), [`count_embeddings`](@ref),
and [`foreach_embedding`](@ref), respecting `Graphs.Experimental`'s `(host, pattern)` argument
order and `vertex_relation(u, v)` / `edge_relation(e1, e2)` conventions.

# Examples

```julia
using GraphCombinations, Graphs

alg = GraphCombinationsAlg()
Graphs.Experimental.has_isomorph(grid([2, 3]), grid([3, 2]), alg)
Graphs.Experimental.count_isomorph(complete_graph(12), complete_graph(12), alg)
Graphs.Experimental.has_subgraphisomorph(complete_graph(5), cycle_graph(4), alg)
```

See also [`is_isomorphic`](@ref), [`has_embedding`](@ref), [`count_embeddings`](@ref),
[`foreach_embedding`](@ref).
"""
function GraphCombinationsAlg end

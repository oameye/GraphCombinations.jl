# --- Pinned zero-allocation UInt64 bitset subgraph checker ---
#
# During McKay vertex-by-vertex augmentation, parent X on vertices 1:(k - 1) is already
# H-free, so any copy of H in child Y on vertices 1:k must contain the newly added vertex k.
# Precompiling one matching plan per vertex orbit representative u0 of Aut(H) with u0 pinned
# to k (and Grochow-Kellis symmetry-breaking constraints computed from the pointwise
# stabilizer Stab(Aut(H), u0)) tests for all copies containing k directly on UInt64 adjacency
# bitsets without constructing a ColoredGraph or CSR representation.

struct PinnedOrbitPlan
    k::Int
    order::Vector{Int}
    step_colors::Vector{Int}
    step_deg::Vector{Int}
    step_adj_u0::Vector{Bool}
    lb_offsets::Vector{Int}
    lb_sources::Vector{Int}
    ub_margin::Vector{Int}
    back_out_off::Vector{Int}
    back_out_step::Vector{Int}
    back_non_out_off::Vector{Int}
    back_non_out_step::Vector{Int}
end

struct PinnedForbiddenPattern
    k::Int
    induced::Bool
    orbit_plans::Vector{PinnedOrbitPlan}
end

function pinned_ri_matching_order(
    pat_csr::EmbeddingGraphCSR, u0::Int
)::Tuple{Vector{Int},Vector{Int}}
    k = pat_csr.n
    chosen = falses(k)
    adjacent_to_chosen = falses(k)
    adj_to_u0 = falses(k)
    order = Vector{Int}(undef, k)
    pos = Vector{Int}(undef, k)

    order[1] = u0
    pos[u0] = 1
    chosen[u0] = true
    @inbounds for idx in pat_csr.out_nbr_offsets[u0]:(pat_csr.out_nbr_offsets[u0 + 1] - 1)
        w = pat_csr.out_nbrs[idx]
        adjacent_to_chosen[w] = true
        adj_to_u0[w] = true
    end

    @inbounds for step in 2:k
        pick = 0
        best_c1 = -1
        best_c2 = -1
        best_c3 = -1
        best_adj_u0 = false
        for u in 1:k
            chosen[u] && continue
            c1 = 0
            c2 = 0
            c3 = 0
            for idx in pat_csr.out_nbr_offsets[u]:(pat_csr.out_nbr_offsets[u + 1] - 1)
                w = pat_csr.out_nbrs[idx]
                if chosen[w]
                    c1 += 1
                elseif adjacent_to_chosen[w]
                    c2 += 1
                else
                    c3 += 1
                end
            end
            au0 = adj_to_u0[u]
            better =
                c1 > best_c1 || (
                    c1 == best_c1 && (
                        c2 > best_c2 || (
                            c2 == best_c2 &&
                            (c3 > best_c3 || (c3 == best_c3 && au0 && !best_adj_u0))
                        )
                    )
                )
            if better
                pick = u
                best_c1 = c1
                best_c2 = c2
                best_c3 = c3
                best_adj_u0 = au0
            end
        end
        order[step] = pick
        pos[pick] = step
        chosen[pick] = true
        for idx in pat_csr.out_nbr_offsets[pick]:(pat_csr.out_nbr_offsets[pick + 1] - 1)
            adjacent_to_chosen[pat_csr.out_nbrs[idx]] = true
        end
    end
    return order, pos
end

function compute_symmetry_constraints_from_bsgs(
    G_in::PermutationBSGS, order::Vector{Int}, pos::Vector{Int}
)::SymmetryConstraints
    k = length(order)
    has_trivial_automorphisms(G_in) && return trivial_symmetry_constraints(k)
    G = G_in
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

function build_pinned_orbit_plan(
    pat_csr::EmbeddingGraphCSR, order::Vector{Int}, sym::SymmetryConstraints, induced::Bool
)::PinnedOrbitPlan
    k = pat_csr.n
    u0 = order[1]
    step_colors = Vector{Int}(undef, k)
    step_deg = Vector{Int}(undef, k)
    step_adj_u0 = Vector{Bool}(undef, k)
    @inbounds for step in 1:k
        u = order[step]
        step_colors[step] = pat_csr.colors[u]
        step_deg[step] = pat_csr.out_deg_distinct[u]
        step_adj_u0[step] =
            step > 1 &&
            find_neighbor_entry(pat_csr.out_nbr_offsets, pat_csr.out_nbrs, u0, u) != 0
    end

    # Back-edges only to steps 2:(step - 1); step 1 (u0) is applied directly to domain_mask.
    back_out_off = Vector{Int}(undef, k + 1)
    back_out_step = Int[]
    back_non_out_off = Vector{Int}(undef, k + 1)
    back_non_out_step = Int[]
    @inbounds back_out_off[1] = 1
    @inbounds back_non_out_off[1] = 1
    for step in 1:k
        u = order[step]
        for prev in 2:(step - 1)
            w = order[prev]
            if find_neighbor_entry(pat_csr.out_nbr_offsets, pat_csr.out_nbrs, w, u) != 0
                push!(back_out_step, prev)
            elseif induced
                push!(back_non_out_step, prev)
            end
        end
        @inbounds back_out_off[step + 1] = length(back_out_step) + 1
        @inbounds back_non_out_off[step + 1] = length(back_non_out_step) + 1
    end

    return PinnedOrbitPlan(
        k,
        order,
        step_colors,
        step_deg,
        step_adj_u0,
        sym.lb_offsets,
        sym.lb_sources,
        sym.ub_margin,
        back_out_off,
        back_out_step,
        back_non_out_off,
        back_non_out_step,
    )
end

function PinnedForbiddenPattern(pat::EmbeddingPattern{false})::PinnedForbiddenPattern
    k = num_vertices(pat.pattern)
    k >= 2 || throw(ArgumentError("PinnedForbiddenPattern requires at least 2 vertices."))
    pat.unit_multiplicities ||
        throw(ArgumentError("PinnedForbiddenPattern requires unit edge multiplicities."))
    pat.uniform_colors ||
        throw(ArgumentError("PinnedForbiddenPattern requires uniform edge colors."))
    any(pat.step_has_loop) &&
        throw(ArgumentError("PinnedForbiddenPattern does not support self-loops."))

    pat_csr = pat.pat_csr
    aut = automorphism_group(pat.pattern)
    use_sym = !pat.labeled
    orbit_plans = PinnedOrbitPlan[]

    if has_trivial_automorphisms(aut)
        sizehint!(orbit_plans, k)
        triv = trivial_symmetry_constraints(k)
        for u0 in 1:k
            order, _ = pinned_ri_matching_order(pat_csr, u0)
            push!(orbit_plans, build_pinned_orbit_plan(pat_csr, order, triv, pat.induced))
        end
    else
        G_aut = bsgs(aut)
        v_orbits = vertex_orbits(aut)
        sizehint!(orbit_plans, length(v_orbits))
        for orb in v_orbits
            u0 = orb[1]
            order, pos = pinned_ri_matching_order(pat_csr, u0)
            sym = if use_sym
                compute_symmetry_constraints_from_bsgs(stabilizer(G_aut, u0), order, pos)
            else
                trivial_symmetry_constraints(k)
            end
            push!(orbit_plans, build_pinned_orbit_plan(pat_csr, order, sym, pat.induced))
        end
    end

    return PinnedForbiddenPattern(k, pat.induced, orbit_plans)
end

function pinned_bitset_dfs!(
    op::PinnedOrbitPlan,
    adj::Vector{UInt64},
    domain_mask::Vector{UInt64},
    matched_host::Vector{Int},
    step::Int,
    used_mask::UInt64,
    n_host::Int,
    ::Val{Induced},
)::Bool where {Induced}
    cand = (@inbounds domain_mask[step]) & ~used_mask
    iszero(cand) && return false

    lb = 0
    lb_lo = @inbounds op.lb_offsets[step]
    lb_hi = @inbounds op.lb_offsets[step + 1] - 1
    @inbounds for idx in lb_lo:lb_hi
        v = matched_host[op.lb_sources[idx]]
        v > lb && (lb = v)
    end
    if lb > 0
        lb >= n_host && return false
        cand &= ~((UInt64(1) << lb) - UInt64(1))
        iszero(cand) && return false
    end

    @inbounds for idx in op.back_out_off[step]:(op.back_out_off[step + 1] - 1)
        cand &= adj[matched_host[op.back_out_step[idx]]]
        iszero(cand) && return false
    end
    if Induced
        @inbounds for idx in op.back_non_out_off[step]:(op.back_non_out_off[step + 1] - 1)
            cand &= ~adj[matched_host[op.back_non_out_step[idx]]]
            iszero(cand) && return false
        end
    end

    step == op.k && return true

    next_step = step + 1
    while !iszero(cand)
        bit = cand & -cand
        h = trailing_zeros(cand) + 1
        cand ⊻= bit
        @inbounds matched_host[step] = h
        if pinned_bitset_dfs!(
            op,
            adj,
            domain_mask,
            matched_host,
            next_step,
            used_mask | bit,
            n_host,
            Val(Induced),
        )
            return true
        end
    end
    return false
end

function has_pinned_forbidden64_impl!(
    matched_host::Vector{Int},
    domain_mask::Vector{UInt64},
    pfp::PinnedForbiddenPattern,
    adj::Vector{UInt64},
    colors::Vector{Int},
    n_host::Int,
    pinned_v::Int,
    ::Val{Induced},
)::Bool where {Induced}
    k = pfp.k
    host_full_mask = packed_all_mask(UInt64, n_host)
    pinned_bit = UInt64(1) << (pinned_v - 1)
    host_mask = host_full_mask & ~pinned_bit
    nbr_pinned = (@inbounds adj[pinned_v]) & host_mask
    non_nbr_pinned = host_mask & ~nbr_pinned
    deg_pinned = count_ones(nbr_pinned)
    non_deg_pinned = n_host - 1 - deg_pinned
    pinned_color = @inbounds colors[pinned_v]
    max_base = pinned_v == n_host ? (n_host - 1) : n_host

    @inbounds matched_host[1] = pinned_v
    @inbounds domain_mask[1] = pinned_bit

    @inbounds for op in pfp.orbit_plans
        op.step_colors[1] == pinned_color || continue
        d0 = op.step_deg[1]
        deg_pinned >= d0 || continue
        if Induced
            non_deg_pinned >= (k - 1 - d0) || continue
        end

        ok = true
        union_mask = UInt64(0)
        for step in 2:k
            max_h = max_base - op.ub_margin[step]
            if max_h <= 0
                ok = false
                break
            end
            base_pool = if op.step_adj_u0[step]
                nbr_pinned
            elseif Induced
                non_nbr_pinned
            else
                host_mask
            end
            pool = base_pool & packed_all_mask(UInt64, max_h)
            if iszero(pool)
                ok = false
                break
            end
            pc = op.step_colors[step]
            pd = op.step_deg[step]
            max_deg_allowed = n_host - k + pd
            mask = UInt64(0)
            rem = pool
            while !iszero(rem)
                bit = rem & -rem
                h = trailing_zeros(rem) + 1
                rem ⊻= bit
                colors[h] == pc || continue
                dh = count_ones(adj[h] & host_full_mask)
                dh >= pd || continue
                if Induced && dh > max_deg_allowed
                    continue
                end
                mask |= bit
            end
            if iszero(mask)
                ok = false
                break
            end
            domain_mask[step] = mask
            union_mask |= mask
        end
        ok || continue
        count_ones(union_mask) >= k - 1 || continue
        k == 2 && return true
        if pinned_bitset_dfs!(
            op, adj, domain_mask, matched_host, 2, pinned_bit, n_host, Val(Induced)
        )
            return true
        end
    end
    return false
end

function has_pinned_forbidden64!(
    matched_host::Vector{Int},
    domain_mask::Vector{UInt64},
    pfp::PinnedForbiddenPattern,
    adj::Vector{UInt64},
    colors::Vector{Int},
    n_host::Int,
    pinned_v::Int,
)::Bool
    pfp.k > n_host && return false
    length(matched_host) < pfp.k && resize!(matched_host, pfp.k)
    length(domain_mask) < pfp.k && resize!(domain_mask, pfp.k)
    if pfp.induced
        return has_pinned_forbidden64_impl!(
            matched_host, domain_mask, pfp, adj, colors, n_host, pinned_v, Val(true)
        )
    else
        return has_pinned_forbidden64_impl!(
            matched_host, domain_mask, pfp, adj, colors, n_host, pinned_v, Val(false)
        )
    end
end

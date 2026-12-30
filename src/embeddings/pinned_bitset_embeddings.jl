# --- Pinned zero-allocation UInt64 bitset subgraph checker ---
#
# During McKay vertex-by-vertex augmentation, parent X on 1:(k - 1) is already H-free, so any
# copy of H in Y on 1:k must contain vertex k. Precompiling one matching plan per vertex orbit
# of Aut(H) with u0 pinned to k reuses `BackEdgeTables`, `BitsetPlan`, and `bitset_dfs!`
# directly on UInt64 adjacency bitsets without constructing a ColoredGraph.

struct PinnedOrbitPlan
    order::Vector{Int}
    step_colors::Vector{Int}
    step_deg::Vector{Int}
    step_adj_u0::Vector{Bool}
    sym::SymmetryConstraints
    back::BackEdgeTables
end

struct PinnedForbiddenPattern
    k::Int
    induced::Bool
    orbit_plans::Vector{PinnedOrbitPlan}
end

mutable struct PinnedForbiddenWorkspace
    matched::Vector{Int}
    domains::Vector{UInt64}
    state::EmbeddingSearchState
end

function PinnedForbiddenWorkspace(cap::Int)
    return PinnedForbiddenWorkspace(
        zeros(Int, cap), zeros(UInt64, cap), EmbeddingSearchState(1, typemax(UInt64))
    )
end

struct NoPinnedAut end

@inline pinned_symmetry_constraints(
    ::NoPinnedAut, k::Int, ::Int, ::Vector{Int}, ::Vector{Int}
)::SymmetryConstraints = trivial_symmetry_constraints(k)

@inline pinned_symmetry_constraints(
    G::PermutationBSGS, ::Int, u0::Int, order::Vector{Int}, pos::Vector{Int}
)::SymmetryConstraints = compute_symmetry_constraints(stabilizer(G, u0), order, pos)

function build_pinned_orbit_plan(
    pat_csr::EmbeddingGraphCSR, u0::Int, sym_group::G, induced::Bool
)::PinnedOrbitPlan where {G}
    k = pat_csr.n
    dom_sizes = fill(3, k)
    @inbounds dom_sizes[u0] = 1
    @inbounds for idx in pat_csr.out_nbr_offsets[u0]:(pat_csr.out_nbr_offsets[u0 + 1] - 1)
        dom_sizes[pat_csr.out_nbrs[idx]] = 2
    end
    order, pos = ri_matching_order(pat_csr, Val(false), dom_sizes)
    sym = pinned_symmetry_constraints(sym_group, k, u0, order, pos)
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
    back = if induced
        build_back_edge_tables(pat_csr, order, Val(false), Val(true), Val(true))
    else
        build_back_edge_tables(pat_csr, order, Val(false), Val(false), Val(true))
    end
    return PinnedOrbitPlan(order, step_colors, step_deg, step_adj_u0, sym, back)
end

function PinnedForbiddenPattern(pat::EmbeddingPattern{false})::PinnedForbiddenPattern
    k = num_vertices(pat.pattern)
    k >= 2 || throw(ArgumentError("PinnedForbiddenPattern requires at least 2 vertices."))
    pat.unit_multiplicities ||
        throw(ArgumentError("PinnedForbiddenPattern requires unit edge multiplicities."))
    pat.uniform_colors ||
        throw(ArgumentError("PinnedForbiddenPattern requires uniform edge colors."))
    if !isempty(pat.pattern.edge_colors) && @inbounds(pat.pattern.edge_colors[1]) != 1
        throw(ArgumentError("PinnedForbiddenPattern requires edge color 1."))
    end
    any(pat.step_has_loop) &&
        throw(ArgumentError("PinnedForbiddenPattern does not support self-loops."))

    pat_csr = pat.pat_csr
    aut = automorphism_group(pat.pattern)
    if has_trivial_automorphisms(aut)
        plans = PinnedOrbitPlan[
            build_pinned_orbit_plan(pat_csr, u0, NoPinnedAut(), pat.induced) for u0 in 1:k
        ]
    else
        G_aut = bsgs(aut)
        plans = PinnedOrbitPlan[
            build_pinned_orbit_plan(pat_csr, orb[1], G_aut, pat.induced) for
            orb in vertex_orbits(aut)
        ]
    end
    return PinnedForbiddenPattern(k, pat.induced, plans)
end

function has_pinned_forbidden64_impl!(
    pws::PinnedForbiddenWorkspace,
    pfp::PinnedForbiddenPattern,
    adj::Vector{UInt64},
    colors::Vector{Int},
    n_host::Int,
    pinned_v::Int,
    ::Val{Induced},
)::Bool where {Induced}
    k = pfp.k
    matched_host, domain_mask, state = pws.matched, pws.domains, pws.state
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
        Induced && non_deg_pinned < (k - 1 - d0) && continue

        ok = true
        union_mask = UInt64(0)
        for step in 2:k
            max_h = max_base - op.sym.ub_margin[step]
            max_h <= 0 && (ok=false; break)
            base_pool =
                op.step_adj_u0[step] ? nbr_pinned : (Induced ? non_nbr_pinned : host_mask)
            pool = base_pool & packed_all_mask(UInt64, max_h)
            iszero(pool) && (ok=false; break)
            pc, pd = op.step_colors[step], op.step_deg[step]
            max_deg_allowed = n_host - k + pd
            mask = UInt64(0)
            rem = pool
            while !iszero(rem)
                bit = rem & -rem
                h = trailing_zeros(rem) + 1
                rem ⊻= bit
                colors[h] == pc || continue
                dh = count_ones(adj[h] & host_full_mask)
                (dh < pd || (Induced && dh > max_deg_allowed)) && continue
                mask |= bit
            end
            iszero(mask) && (ok=false; break)
            domain_mask[step] = mask
            union_mask |= mask
        end
        ok && count_ones(union_mask) >= k - 1 || continue
        k == 2 && return true

        reset_search_state!(state, 1, typemax(UInt64))
        bplan = BitsetPlan{UInt64}(
            k,
            n_host,
            op.order,
            adj,
            adj,
            domain_mask,
            op.sym.lb_offsets,
            op.sym.lb_sources,
            op.back,
        )
        bitset_dfs!(
            DecisionSink(),
            state,
            bplan,
            matched_host,
            2,
            pinned_bit,
            Val(false),
            Val(Induced),
            Val(false),
            Val(false),
        )
        state.matches_found > 0 && return true
    end
    return false
end

function has_pinned_forbidden64!(
    pws::PinnedForbiddenWorkspace,
    pfp::PinnedForbiddenPattern,
    adj::Vector{UInt64},
    colors::Vector{Int},
    n_host::Int,
    pinned_v::Int,
)::Bool
    pfp.k > n_host && return false
    length(pws.matched) < pfp.k && resize!(pws.matched, pfp.k)
    length(pws.domains) < pfp.k && resize!(pws.domains, pfp.k)
    return if pfp.induced
        has_pinned_forbidden64_impl!(pws, pfp, adj, colors, n_host, pinned_v, Val(true))
    else
        has_pinned_forbidden64_impl!(pws, pfp, adj, colors, n_host, pinned_v, Val(false))
    end
end

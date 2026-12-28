# --- Root 1-WL singleton-cell stripping ---

# Reusable flat CSR and lifting buffers for root 1-WL singleton-cell stripping (0 B warmed).
mutable struct SingletonStripScratch
    r_verts::Vector{Int}
    r_idx::Vector{Int}
    r_slots::Vector{Int}
    r_colors::Vector{Int}
    r_offsets::Vector{Int}
    r_targets::Vector{Int}
    r_edge_colors::Vector{Int}
    r_mults::Vector{Int}
    perm::Vector{Int}
    rank::Vector{Int}
    factors::Vector{Int}
    tmp_orbits::Vector{Int}
end

function SingletonStripScratch()
    return SingletonStripScratch(
        Int[], Int[], Int[], Int[], Int[], Int[], Int[], Int[], Int[], Int[], Int[], Int[]
    )
end

@inline function strip_count_nonsingletons(
    queue::DirectedQueueRefinementScratch, n::Int
)::Int
    cend = queue.cell_end
    n_R = 0
    pos = 1
    @inbounds while pos <= n
        stop = cend[pos]
        stop > pos && (n_R += stop - pos + 1)
        pos = stop + 1
    end
    return n_R
end

function strip_extract_subgraph!(
    st::SingletonStripScratch,
    queue::DirectedQueueRefinementScratch,
    g::ColoredMultigraph{D},
    n::Int,
    n_R::Int;
    save_canon::Bool,
)::ColoredMultigraph{D} where {D}
    vstart = queue.vertex_start
    r_verts = st.r_verts
    r_idx = st.r_idx
    r_colors = st.r_colors
    resize!(r_verts, n_R)
    resize!(r_idx, n)
    resize!(r_colors, n_R)
    ri = 0
    @inbounds for v in 1:n
        cs = vstart[v]
        if iszero(cs)
            r_idx[v] = 0
        else
            ri += 1
            r_verts[ri] = v
            r_idx[v] = ri
            r_colors[ri] = cs
        end
    end

    if save_canon
        perm = st.perm
        r_slots = st.r_slots
        resize!(perm, n)
        resize!(r_slots, n_R)
        lab = queue.lab
        cend = queue.cell_end
        slot_k = 0
        pos = 1
        @inbounds while pos <= n
            stop = cend[pos]
            if pos == stop
                perm[pos] = lab[pos]
            else
                for p in pos:stop
                    slot_k += 1
                    r_slots[slot_k] = p
                end
            end
            pos = stop + 1
        end
    end

    r_offsets = st.r_offsets
    r_targets = st.r_targets
    resize!(r_offsets, n_R + 1)
    empty!(r_targets)
    g_offsets = g.offsets
    g_targets = g.targets
    @inbounds for i in 1:n_R
        r_offsets[i] = length(r_targets) + 1
        u = r_verts[i]
        for idx in g_offsets[u]:(g_offsets[u + 1] - 1)
            j = r_idx[g_targets[idx]]
            iszero(j) || push!(r_targets, j)
        end
    end
    r_m = length(r_targets)
    @inbounds r_offsets[n_R + 1] = r_m + 1
    old_ec = length(st.r_edge_colors)
    if old_ec != r_m
        resize!(st.r_edge_colors, r_m)
        resize!(st.r_mults, r_m)
        if r_m > old_ec
            @inbounds for idx in (old_ec + 1):r_m
                st.r_edge_colors[idx] = 1
                st.r_mults[idx] = 1
            end
        end
    end
    return ColoredMultigraph{D}(
        r_colors, r_offsets, r_targets, st.r_edge_colors, st.r_mults, r_m
    )
end

function strip_lift_canonicalization!(
    st::SingletonStripScratch,
    n::Int,
    n_R::Int,
    cR_perm::AbstractVector{Int},
    cR_order::Int,
    cR_factors::AbstractVector{Int},
)::Int
    perm = st.perm
    rank = st.rank
    r_verts = st.r_verts
    r_slots = st.r_slots
    resize!(rank, n)
    @inbounds for k in 1:n_R
        perm[r_slots[k]] = r_verts[cR_perm[k]]
    end
    @inbounds for p in 1:n
        rank[perm[p]] = p
    end
    factors = st.factors
    empty!(factors)
    if iszero(cR_order)
        @inbounds for f in cR_factors
            f > 1 && push!(factors, f)
        end
    end
    return cR_order
end

function strip_lift_automorphisms!(
    st::SingletonStripScratch, aut::AutomorphismScratch, n::Int, n_R::Int
)::Nothing
    r_verts = st.r_verts
    dom = aut.gen_domain
    img = aut.gen_images
    @inbounds for k in eachindex(dom)
        dom[k] = Int32(r_verts[Int(dom[k])])
        img[k] = Int32(r_verts[Int(img[k])])
    end
    tmp = st.tmp_orbits
    resize!(tmp, n_R)
    copyto!(tmp, 1, aut.orbits, 1, n_R)
    orbs = aut.orbits
    resize!(orbs, n)
    @inbounds for v in 1:n
        orbs[v] = v
    end
    @inbounds for i in 1:n_R
        orbs[r_verts[i]] = r_verts[tmp[i]]
    end
    return nothing
end

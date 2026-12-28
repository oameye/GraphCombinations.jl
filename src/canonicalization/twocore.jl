# --- Exact O(n + m) 2-core degree-1 tree appendage peeling ---
#
# Any connected, simple, loop-free, uniform-edge-color undirected graph G with m >= n
# uniquely decomposes into its non-empty 2-core K (|K| >= 3, min degree >= 2) and a rooted
# colored tree T_r attached to each r in K. Bottom-up AHU encodes each T_r into a dense
# monotone vertex color on K; solving K and lifting gives exact canonicalization and exact
# AutomorphismGroup with zero warmed allocations.

mutable struct TwoCoreScratch
    deg::Vector{Int}
    adj_offsets::Vector{Int}
    adj_targets::Vector{Int}
    queue::Vector{Int}
    peeled::Vector{UInt8}
    parent::Vector{Int}
    height::Vector{Int}
    child_offsets::Vector{Int}
    children::Vector{Int}
    level_offsets::Vector{Int}
    level_nodes::Vector{Int}
    node_id::Vector{Int}
    sig_offsets::Vector{Int}
    sig_data::Vector{Int}
    sub_size::Vector{Int}
    pre_ord::Vector{Int}
    pre_pos::Vector{Int}
    tree_factors::Vector{Int}
    # Core CSR storage (reused across calls for 0 B warmed allocations).
    core_verts::Vector{Int}
    core_idx::Vector{Int}
    core_order::Vector{Int}
    k_colors::Vector{Int}
    k_offsets::Vector{Int}
    k_targets::Vector{Int}
    k_edge_colors::Vector{Int}
    k_mults::Vector{Int}
    # Output / lifting buffers.
    perm::Vector{Int}
    rank::Vector{Int}
    tmp::Vector{Int}
    factors::Vector{Int}
    k_gen_offsets::Vector{Int}
    k_gen_domain::Vector{Int32}
    k_gen_images::Vector{Int32}
    k_orbits::Vector{Int}
    k_factors::Vector{Int}
end

function TwoCoreScratch()
    return TwoCoreScratch(
        Int[],
        Int[],
        Int[],
        Int[],
        UInt8[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[1],
        Int32[],
        Int32[],
        Int[],
        Int[],
    )
end

# Peels all degree-1 tree appendages from a connected, simple, uniform-edge-color undirected
# graph `g` with `m >= n`. Returns `0` immediately if `n < 19`, `g` has a self-loop, no
# degree-1 vertex exists, or the canonical threshold `n - |K| >= max(16, n >> 4)` is not met.
# Otherwise populates `tc` with the 2-core CSR `K` and AHU tree metadata and returns `|K|`.
function try_peel_twocore!(tc::TwoCoreScratch, g::ColoredMultigraph{false}, n::Int)::Int
    (n >= 19 && g.num_edges >= n) || return 0
    offsets = g.offsets
    targets = g.targets
    deg = tc.deg
    resize!(deg, n)
    @inbounds for v in 1:n
        deg[v] = 0
    end
    @inbounds for u in 1:n
        for idx in offsets[u]:(offsets[u + 1] - 1)
            v = targets[idx]
            u == v && return 0
            deg[u] += 1
            deg[v] += 1
        end
    end

    queue = tc.queue
    resize!(queue, n)
    qtail = 0
    @inbounds for v in 1:n
        if deg[v] == 1
            qtail += 1
            queue[qtail] = v
        end
    end
    iszero(qtail) && return 0

    # Build full symmetric adjacency CSR.
    m = g.num_edges
    adj_off = tc.adj_offsets
    adj_tgt = tc.adj_targets
    resize!(adj_off, n + 1)
    resize!(adj_tgt, 2 * m)
    @inbounds adj_off[1] = 1
    @inbounds for v in 1:n
        adj_off[v + 1] = adj_off[v] + deg[v]
    end
    cursor = tc.tmp
    resize!(cursor, n)
    @inbounds for v in 1:n
        cursor[v] = adj_off[v]
    end
    @inbounds for u in 1:n
        for idx in offsets[u]:(offsets[u + 1] - 1)
            v = targets[idx]
            su = cursor[u]
            adj_tgt[su] = v
            cursor[u] = su + 1
            sv = cursor[v]
            adj_tgt[sv] = u
            cursor[v] = sv + 1
        end
    end

    # Iterative leaf peeling.
    peeled = tc.peeled
    parent = tc.parent
    height = tc.height
    resize!(peeled, n)
    resize!(parent, n)
    resize!(height, n)
    @inbounds for v in 1:n
        peeled[v] = 0x00
        parent[v] = 0
        height[v] = 1
    end
    qhead = 1
    max_h = 0
    @inbounds while qhead <= qtail
        u = queue[qhead]
        qhead += 1
        peeled[u] = 0x01
        hu = height[u]
        hu > max_h && (max_h = hu)
        p = 0
        for e in adj_off[u]:(adj_off[u + 1] - 1)
            w = adj_tgt[e]
            if iszero(peeled[w])
                p = w
                break
            end
        end
        iszero(p) && return 0
        parent[u] = p
        hp = hu + 1
        hp > height[p] && (height[p] = hp)
        deg[p] -= 1
        if deg[p] == 1
            qtail += 1
            queue[qtail] = p
        end
    end

    n_peeled = qtail
    n_core = n - n_peeled
    (n_core >= 3 && n_peeled >= max(16, n >> 4)) || return 0

    # Build child CSR for all 1:n (peeled nodes and core roots).
    child_off = tc.child_offsets
    children = tc.children
    resize!(child_off, n + 1)
    resize!(children, n_peeled)
    @inbounds for v in 1:(n + 1)
        child_off[v] = 0
    end
    @inbounds for i in 1:n_peeled
        child_off[parent[queue[i]] + 1] += 1
    end
    @inbounds child_off[1] = 1
    @inbounds for v in 1:n
        child_off[v + 1] += child_off[v]
        cursor[v] = child_off[v]
    end
    @inbounds for i in 1:n_peeled
        u = queue[i]
        p = parent[u]
        slot = cursor[p]
        children[slot] = u
        cursor[p] = slot + 1
    end

    # Group peeled vertices by height 1..max_h.
    level_off = tc.level_offsets
    level_nodes = tc.level_nodes
    resize!(level_off, max_h + 2)
    resize!(level_nodes, n_peeled)
    @inbounds for h in 1:(max_h + 2)
        level_off[h] = 0
    end
    @inbounds for i in 1:n_peeled
        level_off[height[queue[i]] + 1] += 1
    end
    @inbounds level_off[1] = 1
    @inbounds for h in 1:max_h
        level_off[h + 1] += level_off[h]
    end
    # Use `deg` as per-height write cursor (`max_h <= n`).
    @inbounds for h in 1:max_h
        deg[h] = level_off[h]
    end
    @inbounds for i in 1:n_peeled
        u = queue[i]
        hu = height[u]
        slot = deg[hu]
        level_nodes[slot] = u
        deg[hu] = slot + 1
    end

    # Bottom-up AHU over heights 1..max_h with globally monotone IDs across heights.
    colors = g.colors
    node_id = tc.node_id
    sig_off = tc.sig_offsets
    sig_data = tc.sig_data
    resize!(node_id, n)
    resize!(sig_off, n)
    empty!(tc.tree_factors)

    next_id = 0
    @inbounds for h in 1:max_h
        lo = level_off[h]
        hi = level_off[h + 1] - 1
        lo > hi && continue
        empty!(sig_data)
        for idx in lo:hi
            u = level_nodes[idx]
            c_lo = child_off[u]
            c_hi = child_off[u + 1] - 1
            k = c_hi - c_lo + 1
            if k > 1
                sort_children_by_id!(children, c_lo, c_hi, node_id)
                run = 1
                prev = node_id[children[c_lo]]
                for j in (c_lo + 1):c_hi
                    cur = node_id[children[j]]
                    if cur == prev
                        run += 1
                        push!(tc.tree_factors, run)
                    else
                        prev = cur
                        run = 1
                    end
                end
            end
            sig_off[u] = length(sig_data) + 1
            push!(sig_data, colors[u])
            push!(sig_data, k)
            for j in c_lo:c_hi
                push!(sig_data, node_id[children[j]])
            end
        end
        hi > lo && sort_tree_nodes!(level_nodes, lo, hi, sig_off, sig_data)
        next_id += 1
        node_id[level_nodes[lo]] = next_id
        for idx in (lo + 1):hi
            u = level_nodes[idx]
            prev = level_nodes[idx - 1]
            if !tree_signature_equal(sig_off, sig_data, prev, u)
                next_id += 1
            end
            node_id[u] = next_id
        end
    end

    # Collect core vertices in ascending order, sort children of core roots, build core colors.
    core_verts = tc.core_verts
    core_idx = tc.core_idx
    core_order = tc.core_order
    resize!(core_verts, n_core)
    resize!(core_idx, n)
    resize!(core_order, n_core)
    ci = 0
    empty!(sig_data)
    @inbounds for v in 1:n
        if iszero(peeled[v])
            ci += 1
            core_verts[ci] = v
            core_idx[v] = ci
            core_order[ci] = v
            c_lo = child_off[v]
            c_hi = child_off[v + 1] - 1
            k = c_hi - c_lo + 1
            if k > 1
                sort_children_by_id!(children, c_lo, c_hi, node_id)
                run = 1
                prev = node_id[children[c_lo]]
                for j in (c_lo + 1):c_hi
                    cur = node_id[children[j]]
                    if cur == prev
                        run += 1
                        push!(tc.tree_factors, run)
                    else
                        prev = cur
                        run = 1
                    end
                end
            end
            sig_off[v] = length(sig_data) + 1
            push!(sig_data, colors[v])
            push!(sig_data, k)
            for j in c_lo:c_hi
                push!(sig_data, node_id[children[j]])
            end
        else
            core_idx[v] = 0
        end
    end
    n_core > 1 && sort_tree_nodes!(core_order, 1, n_core, sig_off, sig_data)

    k_colors = tc.k_colors
    resize!(k_colors, n_core)
    rank = 1
    @inbounds begin
        prev = core_order[1]
        k_colors[core_idx[prev]] = 1
        for i in 2:n_core
            cur = core_order[i]
            if !tree_signature_equal(sig_off, sig_data, prev, cur)
                rank += 1
            end
            k_colors[core_idx[cur]] = rank
            prev = cur
        end
    end

    # Compute subtree sizes bottom-up (queue[1:n_peeled] is in topological leaf-to-root order).
    sub_size = tc.sub_size
    resize!(sub_size, n)
    @inbounds for v in 1:n
        sub_size[v] = 1
    end
    @inbounds for i in 1:n_peeled
        u = queue[i]
        sub_size[parent[u]] += sub_size[u]
    end

    # Precompute canonical AHU DFS preorder per core root (reusing `queue` as explicit stack).
    pre_ord = tc.pre_ord
    pre_pos = tc.pre_pos
    resize!(pre_ord, n)
    resize!(pre_pos, n)
    pos = 0
    @inbounds for i in 1:n_core
        r = core_verts[i]
        top = 1
        queue[1] = r
        while top > 0
            u = queue[top]
            top -= 1
            pos += 1
            pre_ord[pos] = u
            pre_pos[u] = pos
            c_lo = child_off[u]
            c_hi = child_off[u + 1] - 1
            for j in c_hi:-1:c_lo
                top += 1
                queue[top] = children[j]
            end
        end
    end

    # Materialize core graph K into CSR buffers (core_verts is ascending, so targets stay sorted).
    k_offsets = tc.k_offsets
    k_targets = tc.k_targets
    resize!(k_offsets, n_core + 1)
    empty!(k_targets)
    @inbounds for i in 1:n_core
        k_offsets[i] = length(k_targets) + 1
        u = core_verts[i]
        for idx in offsets[u]:(offsets[u + 1] - 1)
            j = core_idx[targets[idx]]
            iszero(j) || push!(k_targets, j)
        end
    end
    k_m = length(k_targets)
    @inbounds k_offsets[n_core + 1] = k_m + 1
    old_ec = length(tc.k_edge_colors)
    if old_ec != k_m
        resize!(tc.k_edge_colors, k_m)
        resize!(tc.k_mults, k_m)
        if k_m > old_ec
            @inbounds for idx in (old_ec + 1):k_m
                tc.k_edge_colors[idx] = 1
                tc.k_mults[idx] = 1
            end
        end
    end
    return n_core
end

@inline function twocore_graph(tc::TwoCoreScratch)::ColoredMultigraph{false}
    return ColoredMultigraph{false}(
        tc.k_colors,
        tc.k_offsets,
        tc.k_targets,
        tc.k_edge_colors,
        tc.k_mults,
        length(tc.k_targets),
    )
end

# Lifts canonical permutation and order from 2-core K back to the full graph G.
function twocore_lift_canonicalization!(
    tc::TwoCoreScratch,
    colors::AbstractVector{Int},
    n::Int,
    n_core::Int,
    cK_perm::AbstractVector{Int},
    cK_order::Int,
    cK_factors::AbstractVector{Int},
)::Int
    perm = tc.perm
    rank = tc.rank
    resize!(perm, n)
    resize!(rank, n)
    core_verts = tc.core_verts
    pre_ord = tc.pre_ord
    pre_pos = tc.pre_pos
    sub_size = tc.sub_size

    pos = 0
    @inbounds for qp in 1:n_core
        r = core_verts[cK_perm[qp]]
        pr = pre_pos[r]
        sz = sub_size[r]
        for t in 0:(sz - 1)
            pos += 1
            perm[pos] = pre_ord[pr + t]
        end
    end

    c1 = @inbounds colors[1]
    uniform = true
    @inbounds for v in 2:n
        if colors[v] != c1
            uniform = false
            break
        end
    end
    uniform || stable_sort_by_color!(perm, tc.tmp, colors, n)
    @inbounds for p in 1:n
        rank[perm[p]] = p
    end

    factors = tc.factors
    empty!(factors)
    order = cK_order
    if iszero(order)
        @inbounds for f in cK_factors
            f > 1 && push!(factors, f)
        end
    elseif order > 1
        push!(factors, order)
    end
    @inbounds for f in tc.tree_factors
        f > 1 || continue
        push!(factors, f)
        if !iszero(order)
            order, overflowed = Base.mul_with_overflow(order, f)
            overflowed && (order = 0)
        end
    end
    iszero(order) || empty!(factors)
    return order
end

# Lifts AutomorphismGroup of 2-core K currently in `ws.aut` back to the full graph G,
# writing lifted CSR generators, exact orbits, and exact order factors into `ws.aut`.
function twocore_lift_automorphisms!(
    tc::TwoCoreScratch, aut::AutomorphismScratch, n::Int, n_core::Int, GK_order::Int
)::Int
    # Snapshot K's CSR generators, orbits, and overflow factors.
    ngo = length(aut.gen_offsets)
    ngd = length(aut.gen_domain)
    resize!(tc.k_gen_offsets, ngo)
    copyto!(tc.k_gen_offsets, 1, aut.gen_offsets, 1, ngo)
    resize!(tc.k_gen_domain, ngd)
    ngd > 0 && copyto!(tc.k_gen_domain, 1, aut.gen_domain, 1, ngd)
    resize!(tc.k_gen_images, ngd)
    ngd > 0 && copyto!(tc.k_gen_images, 1, aut.gen_images, 1, ngd)
    resize!(tc.k_orbits, n_core)
    copyto!(tc.k_orbits, 1, aut.orbits, 1, n_core)
    nkf = length(aut.factors)
    resize!(tc.k_factors, nkf)
    nkf > 0 && copyto!(tc.k_factors, 1, aut.factors, 1, nkf)

    automorphism_reset!(aut, n)
    core_verts = tc.core_verts
    pre_ord = tc.pre_ord
    pre_pos = tc.pre_pos
    sub_size = tc.sub_size
    k_off = tc.k_gen_offsets
    k_dom = tc.k_gen_domain
    k_img = tc.k_gen_images
    k_orbits = tc.k_orbits
    ng = ngo - 1

    # 1. Lift each generator of Aut(K) blockwise across attached AHU-ordered subtrees.
    @inbounds for g_idx in 1:ng
        lo = k_off[g_idx]
        hi = k_off[g_idx + 1] - 1
        total_s = 0
        for j in lo:hi
            total_s += sub_size[core_verts[Int(k_dom[j])]]
        end
        if length(aut.tmp_dom) < total_s
            resize!(aut.tmp_dom, total_s)
            resize!(aut.tmp_img, total_s)
        end
        pos = 0
        for j in lo:hi
            r1 = core_verts[Int(k_dom[j])]
            r2 = core_verts[Int(k_img[j])]
            p1 = pre_pos[r1]
            p2 = pre_pos[r2]
            sz = sub_size[r1]
            for t in 0:(sz - 1)
                pos += 1
                aut.tmp_dom[pos] = Int32(pre_ord[p1 + t])
                aut.tmp_img[pos] = Int32(pre_ord[p2 + t])
            end
        end
        automorphism_push_unsorted_generator!(aut, total_s)
    end

    # 2. Emit internal tree wreath generators once per Aut(K)-orbit of core vertices.
    node_id = tc.node_id
    child_off = tc.child_offsets
    children = tc.children
    stack = tc.queue
    @inbounds for i in 1:n_core
        k_orbits[i] == i || continue
        r = core_verts[i]
        sub_size[r] > 1 || continue
        stack[1] = r
        emit_tree_wreath_generators!(
            aut,
            stack,
            1,
            node_id,
            sub_size,
            pre_ord,
            pre_pos,
            child_off,
            children,
            IdentityVertexMap(),
        )
    end

    automorphism_compute_orbits!(aut, n)

    order = GK_order
    if iszero(order)
        @inbounds for f in tc.k_factors
            f > 1 && push!(aut.factors, f)
        end
    elseif order > 1
        push!(aut.factors, order)
    end
    @inbounds for f in tc.tree_factors
        f > 1 || continue
        push!(aut.factors, f)
        if !iszero(order)
            order, overflowed = Base.mul_with_overflow(order, f)
            overflowed && (order = 0)
        end
    end
    iszero(order) || empty!(aut.factors)
    return order
end

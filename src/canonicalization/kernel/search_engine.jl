# --- McKay-DFS individualization-refinement search engine ---

# Restores parent partition state after child `child_depth` returns.
@inline directed_restore_parent!(::Any, ::DirectedCanonicalizationWorkspace, ::Int) =
    nothing

# Fast O(m) isomorphism-invariant hash of the current leaf's canonical image, or 0 if not
# supported by `refine!`. Used by the lazy leaf pool to match equivalent non-best leaves.
@inline directed_leaf_hash(::Any, ::DirectedCanonicalizationWorkspace, ::G) where {G} =
    UInt64(0)

@noinline function leaf_pool_ensure!(
    workspace::DirectedCanonicalizationWorkspace, n::Int
)::Int
    lp = workspace.leaf_pool
    if isempty(lp.hashes)
        resize!(lp.hashes, DIRECTED_LEAF_POOL)
        resize!(lp.depths, DIRECTED_LEAF_POOL)
        resize!(lp.invs, DIRECTED_LEAF_POOL * n)
        resize!(lp.paths, DIRECTED_LEAF_POOL * n)
        resize!(lp.scratch_inv, n)
        resize!(lp.scratch_path, n)
        return n
    end
    stride = div(length(lp.invs), DIRECTED_LEAF_POOL)
    if stride < n
        resize!(lp.invs, DIRECTED_LEAF_POOL * n)
        resize!(lp.paths, DIRECTED_LEAF_POOL * n)
        resize!(lp.scratch_inv, n)
        resize!(lp.scratch_path, n)
        lp.count = 0
        lp.next = 0
        return n
    end
    return stride
end

@noinline function leaf_pool_accept!(
    workspace::DirectedCanonicalizationWorkspace, n::Int, depth::Int, off::Int
)::Int
    lp = workspace.leaf_pool
    paths = lp.paths
    scratch_inv = lp.scratch_inv
    scratch_path = lp.scratch_path
    @inbounds for level in 1:(depth - 1)
        scratch_path[level] = paths[off + level]
    end
    resume = directed_workspace_automorphism!(
        workspace, n, depth, scratch_inv, scratch_path
    )
    directed_local_orbits_union!(workspace, n, min(resume, depth - 1), scratch_inv)
    return resume
end

@noinline function leaf_pool_store!(
    workspace::DirectedCanonicalizationWorkspace, h::UInt64, n::Int, depth::Int, stride::Int
)::Nothing
    lp = workspace.leaf_pool
    pool_count = lp.count
    slot = (lp.next & (DIRECTED_LEAF_POOL - 1)) + 1
    lp.next += 1
    pool_count < DIRECTED_LEAF_POOL && (lp.count = pool_count + 1)
    off = (slot - 1) * stride
    @inbounds begin
        lp.hashes[slot] = h
        lp.depths[slot] = depth
        invs = lp.invs
        paths = lp.paths
        for i in 1:n
            invs[off + i] = workspace.inverse_mapping[i]
        end
        for level in 1:(depth - 1)
            paths[off + level] = workspace.current_path[level]
        end
    end
    return nothing
end

function directed_leaf_pool_match_or_store!(
    refine!::R, workspace::DirectedCanonicalizationWorkspace, graph::G, n::Int, depth::Int
)::Int where {R,G}
    workspace.search_leaves >= 8 || return 0
    h = directed_leaf_hash(refine!, workspace, graph)
    iszero(h) && return 0
    stride = leaf_pool_ensure!(workspace, n)
    lp = workspace.leaf_pool
    pool_count = lp.count
    hashes = lp.hashes
    depths = lp.depths
    invs = lp.invs
    scratch_inv = lp.scratch_inv
    @inbounds for slot in 1:pool_count
        hashes[slot] == h && depths[slot] == depth || continue
        off = (slot - 1) * stride
        for i in 1:n
            scratch_inv[i] = invs[off + i]
        end
        if iszero(directed_leaf_compare(refine!, workspace, graph, depth, scratch_inv))
            return leaf_pool_accept!(workspace, n, depth, off)
        end
    end
    leaf_pool_store!(workspace, h, n, depth, stride)
    return 0
end

# Default walk hooks: kernels that do not support zero-bestcell walks return `false`.
@inline directed_supports_walks(::Any)::Bool = false

# Probes a child refinement to populate its step-by-step trace without computing `target`.
# When `abort_vs_best` is true, aborts early if the trace falls strictly below
# `workspace.best_trace[:, child_depth]`.
@inline function directed_probe_trace!(
    refine!::R,
    workspace::DirectedCanonicalizationWorkspace,
    graph::G,
    child_depth::Int,
    target_color::Int,
    ::Bool,
)::Nothing where {R,G}
    refine!(workspace, graph, child_depth, target_color)
    return nothing
end

# Default dynamic component recursion hooks: kernels without component decomposition return
# `false` so the branch is constant-folded away at compile time.
@inline directed_has_decoupled_components(::Any)::Bool = false
@inline directed_solve_decoupled_components!(
    ::Any, ::DirectedCanonicalizationWorkspace, ::G, ::Int, ::Bool
) where {G} = 0

@noinline function directed_record_first_leaf!(
    workspace::DirectedCanonicalizationWorkspace, n::Int, depth::Int, is_composite::Bool
)::Nothing
    @inbounds for position in 1:n
        v = workspace.inverse_mapping[position]
        workspace.first_inverse_mapping[position] = v
        workspace.best_inverse_mapping[position] = v
    end
    @inbounds for level in 1:(depth - 1)
        p = workspace.current_path[level]
        workspace.first_path[level] = p
        workspace.best_path[level] = p
    end
    @inbounds for level in 1:depth
        c = workspace.current_codes[level]
        workspace.first_codes[level] = c
        workspace.best_codes[level] = c
        workspace.equal_first[level] = true
        workspace.versus_best[level] = 0
    end
    tb = workspace.trace_bfs
    max_td = min(depth, TRACE_MAX_DEPTH)
    @inbounds for level in 2:max_td
        tlen = tb.cur_trace_len[level]
        tb.first_trace_len[level] = tlen
        for s in 1:tlen
            v = tb.cur_trace[s, level]
            tb.first_trace[s, level] = v
            tb.best_trace[s, level] = v
        end
    end
    workspace.first_leaf_depth = depth
    workspace.first_leaf_composite = is_composite
    workspace.best_leaf_depth = depth
    workspace.best_leaf_composite = is_composite
    workspace.has_best = true
    return nothing
end

@noinline function directed_record_best_leaf!(
    workspace::DirectedCanonicalizationWorkspace, n::Int, depth::Int, is_composite::Bool
)::Nothing
    @inbounds for position in 1:n
        workspace.best_inverse_mapping[position] = workspace.inverse_mapping[position]
    end
    @inbounds for level in 1:(depth - 1)
        workspace.best_path[level] = workspace.current_path[level]
    end
    # The current path is now the best: its ancestors compare equal with it.
    @inbounds for level in 1:depth
        workspace.best_codes[level] = workspace.current_codes[level]
        workspace.versus_best[level] = 0
    end
    tb = workspace.trace_bfs
    max_td = min(depth, TRACE_MAX_DEPTH)
    @inbounds for level in 2:max_td
        tlen = tb.cur_trace_len[level]
        for s in 1:tlen
            tb.best_trace[s, level] = tb.cur_trace[s, level]
        end
    end
    workspace.best_leaf_depth = depth
    workspace.best_leaf_composite = is_composite
    return nothing
end

# Handles the discrete partition at `depth` and returns the depth whose node continues.
function record_directed_workspace_leaf!(
    refine!::R,
    workspace::DirectedCanonicalizationWorkspace,
    graph::G,
    depth::Int;
    allow_ss::Bool=true,
    is_composite::Bool=false,
)::Int where {R,G}
    n = graph.num_vertices
    directed_leaf_inverse!(refine!, workspace, n, depth)
    workspace.search_leaves += 1
    if !workspace.has_best
        directed_record_first_leaf!(workspace, n, depth, is_composite)
        L = depth - 1
        if allow_ss && directed_supports_walks(refine!) && L >= 3
            total_targets = @inbounds workspace.target_offsets[depth]
            if total_targets - L >= 7
                return directed_run_schreier_sims!(refine!, workspace, graph, depth)
            end
        end
        return depth - 1
    end
    codes = directed_node_codes(refine!)
    if !workspace.find_canonical
        is_aut = if (!codes || workspace.equal_first[depth])
            if directed_supports_walks(refine!)
                directed_walk_is_automorphism(
                    refine!, workspace, graph, n, workspace.first_inverse_mapping
                )
            else
                iszero(
                    directed_leaf_compare(
                        refine!,
                        workspace,
                        graph,
                        depth,
                        workspace.first_inverse_mapping,
                    ),
                )
            end
        else
            false
        end
        if is_aut
            resume = directed_workspace_automorphism!(
                workspace, n, depth, workspace.first_inverse_mapping, workspace.first_path
            )
            directed_local_orbits_union!(
                workspace, n, min(resume, depth - 1), workspace.first_inverse_mapping
            )
            return resume
        end
        resume = directed_leaf_pool_match_or_store!(refine!, workspace, graph, n, depth)
        return iszero(resume) ? depth - 1 : resume
    end
    if (!codes || workspace.equal_first[depth]) && iszero(
        directed_leaf_compare(
            refine!, workspace, graph, depth, workspace.first_inverse_mapping
        ),
    )
        resume = directed_workspace_automorphism!(
            workspace, n, depth, workspace.first_inverse_mapping, workspace.first_path
        )
        directed_local_orbits_union!(
            workspace, n, min(resume, depth - 1), workspace.first_inverse_mapping
        )
        return resume
    end
    # Leaves are ordered by their node codes first, then by their images.
    comparison = codes ? workspace.versus_best[depth] : 0
    if comparison > 0
        resume = directed_leaf_pool_match_or_store!(refine!, workspace, graph, n, depth)
        return iszero(resume) ? depth - 1 : resume
    end
    if iszero(comparison)
        comparison = directed_leaf_compare(
            refine!, workspace, graph, depth, workspace.best_inverse_mapping
        )
    end
    if comparison < 0
        directed_record_best_leaf!(workspace, n, depth, is_composite)
    elseif iszero(comparison)
        resume = directed_workspace_automorphism!(
            workspace, n, depth, workspace.best_inverse_mapping, workspace.best_path
        )
        directed_local_orbits_union!(
            workspace, n, min(resume, depth - 1), workspace.best_inverse_mapping
        )
        return resume
    else
        resume = directed_leaf_pool_match_or_store!(refine!, workspace, graph, n, depth)
        iszero(resume) || return resume
    end
    return depth - 1
end

# Depth-first individualization-refinement search with automorphism pruning (McKay). Each
# node is refined by `refine!(workspace, graph, depth, singleton_color)`, where
# `singleton_color` is the color of the vertex just individualized, or 0 at the root. Leaves
# equivalent to the first or the best leaf give automorphisms and end the subtree that holds
# them. On the first path, children in the orbit of an earlier child are skipped, and the
# automorphism order is the product of the orbit sizes of the first child at each level.
# Exact twins in the target cell are skipped everywhere. Returns the depth whose node
# continues; the minimum leaf is that of the unpruned search.
@inline function directed_local_root(
    workspace::DirectedCanonicalizationWorkspace, depth::Int, vertex::Int
)::Int
    parent = workspace.local_orbits
    offset = (depth - 1) * length(workspace.colors)
    root = vertex
    @inbounds while parent[offset + root] != root
        root = parent[offset + root]
    end
    @inbounds while parent[offset + vertex] != root
        next = parent[offset + vertex]
        parent[offset + vertex] = root
        vertex = next
    end
    return root
end

# Adds the automorphism from the current leaf to `reference` to the local orbits of the
# depths `1:deepest`, whose nodes' paths it fixes.
function directed_local_orbits_union!(
    workspace::DirectedCanonicalizationWorkspace,
    n::Int,
    deepest::Int,
    reference::Vector{Int},
)::Nothing
    directed_store_generator!(workspace, n, reference)
    stride = length(workspace.colors)
    parent = workspace.local_orbits
    @inbounds for level in 1:deepest
        workspace.node_on_first_path[level] && continue
        offset = (level - 1) * stride
        if !workspace.local_ready[level]
            for vertex in 1:n
                parent[offset + vertex] = vertex
            end
            workspace.local_ready[level] = true
        end
        for position in 1:n
            source = workspace.inverse_mapping[position]
            image = reference[position]
            source == image && continue
            left = directed_local_root(workspace, level, source)
            right = directed_local_root(workspace, level, image)
            if left < right
                parent[offset + right] = left
            elseif right < left
                parent[offset + left] = right
            end
        end
    end
    return nothing
end

# Stores the automorphism from the current leaf to `reference`, while there is room.
function directed_store_generator!(
    workspace::DirectedCanonicalizationWorkspace, n::Int, reference::Vector{Int}
)::Nothing
    workspace.generator_count < DIRECTED_STORED_GENERATORS || return nothing
    stride = length(workspace.colors)
    needed = (workspace.generator_count + 1) * stride
    if length(workspace.generator_images) < needed
        cur_gens = div(length(workspace.generator_images), max(stride, 1))
        new_gens = min(
            DIRECTED_STORED_GENERATORS, max(workspace.generator_count + 1, 8, 2 * cur_gens)
        )
        resize!(workspace.generator_images, new_gens * stride)
    end
    offset = workspace.generator_count * stride
    @inbounds for position in 1:n
        workspace.generator_images[offset + workspace.inverse_mapping[position]] = reference[position]
    end
    workspace.generator_count += 1
    return nothing
end

# Finds the fixed points and cycle minima of the stored automorphisms that lack them.
# `refined_colors` marks visited vertices of their cycles.
function directed_ready_generators!(
    workspace::DirectedCanonicalizationWorkspace, n::Int
)::Nothing
    words = cld(n, 64)
    needed_words = workspace.generator_count * words
    if length(workspace.generator_fixed) < needed_words
        resize!(workspace.generator_fixed, DIRECTED_STORED_GENERATORS * words)
        resize!(workspace.generator_minima, DIRECTED_STORED_GENERATORS * words)
    end
    fixed = workspace.generator_fixed
    minima = workspace.generator_minima
    seen = workspace.refined_colors
    @inbounds for generator in (workspace.generators_ready + 1):(workspace.generator_count)
        offset = (generator - 1) * words
        image = (generator - 1) * length(workspace.colors)
        for word in 1:words
            fixed[offset + word] = UInt64(0)
            minima[offset + word] = UInt64(0)
        end
        for vertex in 1:n
            seen[vertex] = 0
        end
        for vertex in 1:n
            iszero(seen[vertex]) || continue
            workspace.generator_images[image + vertex] == vertex && (
                fixed[offset + ((vertex - 1) >> 6) + 1] |=
                    UInt64(1) << ((vertex - 1) & 63)
            )
            # Vertices are visited in increasing order: the first of a cycle is its minimum.
            minima[offset + ((vertex - 1) >> 6) + 1] |= UInt64(1) << ((vertex - 1) & 63)
            member = vertex
            while iszero(seen[member])
                seen[member] = 1
                member = workspace.generator_images[image + member]
            end
        end
    end
    workspace.generators_ready = workspace.generator_count
    return nothing
end

function directed_local_union_generator!(
    workspace::DirectedCanonicalizationWorkspace, n::Int, depth::Int, generator::Int
)::Nothing
    stride = length(workspace.colors)
    parent = workspace.local_orbits
    offset = (depth - 1) * stride
    if !workspace.local_ready[depth]
        @inbounds for v in 1:n
            parent[offset + v] = v
        end
        workspace.local_ready[depth] = true
    end
    img_off = (generator - 1) * stride
    @inbounds for v in 1:n
        img = workspace.generator_images[img_off + v]
        v == img && continue
        left = directed_local_root(workspace, depth, v)
        right = directed_local_root(workspace, depth, img)
        if left < right
            parent[offset + right] = left
        elseif right < left
            parent[offset + left] = right
        end
    end
    return nothing
end

# Restricts the children left at `depth` by every stored automorphism, not yet applied, that
# fixes the depth's path.
function directed_update_allowed!(
    workspace::DirectedCanonicalizationWorkspace, n::Int, depth::Int
)::Nothing
    workspace.generators_ready == workspace.generator_count ||
        directed_ready_generators!(workspace, n)
    words = cld(n, 64)
    path = (depth - 1) * words
    first_new = workspace.allowed_count[depth] + 1
    off_first = !workspace.node_on_first_path[depth]
    @inbounds for generator in first_new:(workspace.generator_count)
        offset = (generator - 1) * words
        fixes = true
        for word in 1:words
            path_word = workspace.path_bits[path + word]
            fixes &= path_word & workspace.generator_fixed[offset + word] == path_word
        end
        fixes || continue
        for word in 1:words
            workspace.allowed[path + word] &= workspace.generator_minima[offset + word]
        end
        count = workspace.applicable_count[depth] + 1
        workspace.applicable[(depth - 1) * DIRECTED_STORED_GENERATORS + count] = generator
        workspace.applicable_count[depth] = count
        if off_first
            if count == 2 && !workspace.local_ready[depth]
                first_gen = workspace.applicable[(depth - 1) * DIRECTED_STORED_GENERATORS + 1]
                directed_local_union_generator!(workspace, n, depth, first_gen)
            end
            count >= 2 && directed_local_union_generator!(workspace, n, depth, generator)
        end
    end
    @inbounds workspace.allowed_count[depth] = workspace.generator_count
    return nothing
end

# Whether a search orders leaves by node codes first and prunes nodes by them.
directed_node_codes(::Any)::Bool = false

# Records the node code at `depth` and compares the current path with the first and best
# paths. Returns false when the node can be pruned: its codes differ from the first path's,
# so it holds no automorphism of the first leaf, and are below the best path's, so it holds
# no better leaf.
function directed_node_invariant!(
    refine!::R, workspace::DirectedCanonicalizationWorkspace, graph::G, depth::Int
)::Bool where {R,G}
    is_comp = directed_has_decoupled_components(refine!)
    tb = workspace.trace_bfs
    if tb.active
        tb.aborted && return false
        code = directed_node_code(refine!, workspace, graph, depth)
        @inbounds workspace.current_codes[depth] = code
        workspace.has_best || return true
        eq_first = tb.eq_first
        versus = tb.vs_best
        if is_comp
            if depth != workspace.first_leaf_depth || !workspace.first_leaf_composite
                eq_first = false
            end
            if iszero(versus) &&
                (depth != workspace.best_leaf_depth || !workspace.best_leaf_composite)
                versus = -1
            end
        else
            if depth > workspace.first_leaf_depth ||
                (depth == workspace.first_leaf_depth && workspace.first_leaf_composite)
                eq_first = false
            end
            if iszero(versus) && (
                depth > workspace.best_leaf_depth ||
                (depth == workspace.best_leaf_depth && workspace.best_leaf_composite)
            )
                versus = 1
            end
        end
        @inbounds workspace.equal_first[depth] = eq_first
        @inbounds workspace.versus_best[depth] = versus
        return workspace.find_canonical ? (eq_first || versus <= 0) : eq_first
    end
    code = directed_node_code(refine!, workspace, graph, depth)
    @inbounds workspace.current_codes[depth] = code
    workspace.has_best || return true
    @inbounds begin
        parent_first = depth == 1 || workspace.equal_first[depth - 1]
        equal_first =
            parent_first &&
            depth <= workspace.first_leaf_depth &&
            code == workspace.first_codes[depth]
        if equal_first && (
            if is_comp
                (depth != workspace.first_leaf_depth || !workspace.first_leaf_composite)
            else
                (depth == workspace.first_leaf_depth && workspace.first_leaf_composite)
            end
        )
            equal_first = false
        end
        workspace.equal_first[depth] = equal_first
        if !workspace.find_canonical
            return equal_first
        end
        versus = depth == 1 ? 0 : workspace.versus_best[depth - 1]
        if iszero(versus)
            if depth > workspace.best_leaf_depth
                versus = 1
            else
                best = workspace.best_codes[depth]
                versus = code == best ? 0 : (code > best ? -1 : 1)
                if iszero(versus)
                    if is_comp
                        if depth != workspace.best_leaf_depth ||
                            !workspace.best_leaf_composite
                            versus = -1
                        end
                    elseif depth == workspace.best_leaf_depth &&
                        workspace.best_leaf_composite
                        versus = 1
                    end
                end
            end
        end
        workspace.versus_best[depth] = versus
    end
    return equal_first || versus <= 0
end

# Sets up the pruning state of a node at `depth`: no local orbits yet, its path bits, and the
# stored automorphisms of its parent that also fix its chosen vertex.
function directed_enter_node!(
    workspace::DirectedCanonicalizationWorkspace, n::Int, depth::Int, on_first_path::Bool
)::Nothing
    words = cld(n, 64)
    @inbounds workspace.local_ready[depth] = false
    @inbounds workspace.node_on_first_path[depth] = on_first_path
    # The path bits of this depth are the parent's and its chosen vertex; every child is
    # allowed until a stored automorphism fixing the path is applied.
    @inbounds for word in 1:words
        workspace.path_bits[(depth - 1) * words + word] =
            depth == 1 ? UInt64(0) : workspace.path_bits[(depth - 2) * words + word]
        workspace.allowed[(depth - 1) * words + word] = typemax(UInt64)
    end
    @inbounds workspace.applicable_count[depth] = 0
    @inbounds workspace.allowed_count[depth] = 0
    if depth > 1
        chosen = workspace.current_path[depth - 1]
        word_index = ((chosen - 1) >> 6) + 1
        bit = UInt64(1) << ((chosen - 1) & 63)
        @inbounds workspace.path_bits[(depth - 1) * words + word_index] |= bit
        # A stored automorphism fixing this path fixes the parent's: of the parent's, keep
        # those that also fix the chosen vertex.
        @inbounds for index in 1:workspace.applicable_count[depth - 1]
            generator = workspace.applicable[(depth - 2) * DIRECTED_STORED_GENERATORS + index]
            offset = (generator - 1) * words
            iszero(workspace.generator_fixed[offset + word_index] & bit) && continue
            for word in 1:words
                workspace.allowed[(depth - 1) * words + word] &= workspace.generator_minima[offset + word]
            end
            count = workspace.applicable_count[depth] + 1
            workspace.applicable[(depth - 1) * DIRECTED_STORED_GENERATORS + count] =
                generator
            workspace.applicable_count[depth] = count
        end
        @inbounds workspace.allowed_count[depth] = workspace.allowed_count[depth - 1]
    end
    return nothing
end

@noinline function directed_bfs_filter_children!(
    refine!::R,
    workspace::DirectedCanonicalizationWorkspace,
    graph::G,
    depth::Int,
    child_depth::Int,
    target_color::Int,
    members::Int,
    member_count::Int,
)::Int where {R,G}
    n = graph.num_vertices
    bfs_off = (depth - 1) * BFS_MAX_WIDTH
    tb = workspace.trace_bfs
    bfs_codes = tb.bfs_codes
    bfs_order = tb.bfs_order
    cur_trace = tb.cur_trace
    best_trace = tb.best_trace
    best_gen = 0
    best_code = typemin(Int)
    saw_diff = false
    use_bfs = true
    @inbounds for member in 1:member_count
        chosen_vertex = workspace.target_members[members + member]
        directed_prepare_child!(
            refine!, workspace, n, depth, child_depth, target_color, chosen_vertex
        )
        workspace.current_path[depth] = chosen_vertex
        tb.active = false
        tb.aborted = false
        abort_vs_best = !iszero(best_gen)
        directed_probe_trace!(
            refine!, workspace, graph, child_depth, target_color, abort_vs_best
        )
        if tb.active
            if tb.aborted
                saw_diff = true
                bfs_codes[bfs_off + member] = 0
            else
                tlen = tb.cur_trace_len[child_depth]
                if iszero(best_gen) || tb.vs_best < 0
                    !iszero(best_gen) && (saw_diff = true)
                    best_gen += 1
                    for s in 1:tlen
                        best_trace[s, child_depth] = cur_trace[s, child_depth]
                    end
                    bfs_codes[bfs_off + member] = best_gen
                elseif iszero(tb.vs_best)
                    bfs_codes[bfs_off + member] = best_gen
                else
                    saw_diff = true
                    bfs_codes[bfs_off + member] = 0
                end
            end
        else
            c = directed_node_code(refine!, workspace, graph, child_depth)
            if iszero(best_gen) || c > best_code
                !iszero(best_gen) && (saw_diff = true)
                best_gen += 1
                best_code = c
                bfs_codes[bfs_off + member] = best_gen
            elseif c == best_code
                bfs_codes[bfs_off + member] = best_gen
            else
                saw_diff = true
                bfs_codes[bfs_off + member] = 0
            end
        end
        directed_restore_parent!(refine!, workspace, child_depth)
        if member == 4 && !saw_diff
            use_bfs = false
            break
        end
    end
    tb.active = false
    tb.aborted = false
    use_bfs || return 0
    max_count = 0
    @inbounds for member in 1:member_count
        if bfs_codes[bfs_off + member] == best_gen
            max_count += 1
            bfs_order[bfs_off + max_count] = member
        end
    end
    return max_count
end

function search_directed_partition_workspace!(
    refine!::R,
    workspace::DirectedCanonicalizationWorkspace,
    graph::G,
    depth::Int,
    on_first_path::Bool,
    singleton_color::Int,
)::Int where {R,G}
    workspace.search_nodes += 1
    tb = workspace.trace_bfs
    tb.active = false
    tb.aborted = false
    if depth == 1 && workspace.skip_root_refine
        workspace.skip_root_refine = false
    else
        refine!(workspace, graph, depth, singleton_color)
    end
    target_color = directed_target(refine!, workspace, graph, depth)
    directed_node_codes(refine!) &&
        !directed_node_invariant!(refine!, workspace, graph, depth) &&
        return depth - 1
    iszero(target_color) &&
        return record_directed_workspace_leaf!(refine!, workspace, graph, depth)
    if directed_has_decoupled_components(refine!)
        n = graph.num_vertices
        if depth == 1 && !workspace.recording
            @inbounds for level in 1:(n + 1)
                workspace.order_factors[level] = 1
            end
            @inbounds for vertex in 1:n
                workspace.orbit_parent[vertex] = vertex
            end
        end
        return directed_solve_decoupled_components!(
            refine!, workspace, graph, depth, on_first_path
        )
    end

    n = graph.num_vertices
    if depth == 1 && !workspace.recording
        @inbounds for level in 1:(n + 1)
            workspace.order_factors[level] = 1
        end
        @inbounds for vertex in 1:n
            workspace.orbit_parent[vertex] = vertex
        end
    end
    child_depth = depth + 1
    first_child = 0
    words = cld(n, 64)
    ensure_depth_capacity!(workspace, depth)
    directed_enter_node!(workspace, n, depth, on_first_path)
    depth == 1 && (@inbounds workspace.target_offsets[1] = 0)
    on_first_path && (@inbounds workspace.first_target_starts[depth] = target_color)
    members = @inbounds workspace.target_offsets[depth]
    member_count = directed_target_members!(refine!, workspace, graph, depth, target_color)
    # Recording: the exact-twin transpositions of the first path's target cells, which the
    # search prunes without finding them as leaves. With the leaf automorphisms they generate
    # the group (McKay); twins are never split by refinement, so every twin pair meets here.
    if on_first_path && workspace.recording && !workspace.known_twin_free
        @inbounds for member in 2:member_count
            b = workspace.target_members[members + member]
            for earlier in 1:(member - 1)
                a = workspace.target_members[members + earlier]
                if directed_twins(refine!, graph, a, b)
                    directed_record_transposition!(workspace, n, a, b)
                    break
                end
            end
        end
    end
    # Canonical-sound shallow-BFS level expansion: when searching for the canonical form on
    # a large graph before the first leaf, pre-score all `member_count` children in a zero-
    # allocation probe-and-restore pass and retain only children achieving the lexicographic
    # maximum refinement trace (preserving increasing vertex order so first-path orbit root
    # pruning remains exact). Every strictly worse child is provably neither in the orbit of
    # the first child nor capable of beating the best trace.
    use_bfs =
        workspace.find_canonical &&
        depth <= BFS_MAX_DEPTH &&
        n >= 128 &&
        4 <= member_count <= BFS_MAX_WIDTH &&
        !workspace.has_best &&
        !iszero(singleton_color) &&
        directed_node_codes(refine!) &&
        directed_supports_walks(refine!)
    bfs_off = (depth - 1) * BFS_MAX_WIDTH
    iter_count = member_count
    if use_bfs
        max_count = directed_bfs_filter_children!(
            refine!,
            workspace,
            graph,
            depth,
            child_depth,
            target_color,
            members,
            member_count,
        )
        if max_count > 0
            iter_count = max_count
        else
            use_bfs = false
        end
    end
    child_dirty = false
    @inbounds for iter in 1:iter_count
        member = use_bfs ? tb.bfs_order[bfs_off + iter] : iter
        chosen_vertex = workspace.target_members[members + member]
        # Off the first path, the automorphisms found below this node and the stored ones
        # that fix its path prune.
        if !on_first_path
            workspace.local_ready[depth] &&
                directed_local_root(workspace, depth, chosen_vertex) != chosen_vertex &&
                continue
            workspace.allowed_count[depth] == workspace.generator_count ||
                directed_update_allowed!(workspace, n, depth)
            iszero(
                workspace.allowed[(depth - 1) * words + ((chosen_vertex - 1) >> 6) + 1] &
                (UInt64(1) << ((chosen_vertex - 1) & 63)),
            ) && continue
        end
        # On the first path the orbits are those of automorphisms fixing this node, and an
        # orbit whose smallest vertex is smaller than this one has an explored child.
        on_first_path &&
            directed_orbit_root(workspace, chosen_vertex) != chosen_vertex &&
            continue

        if !workspace.known_twin_free
            has_earlier_twin = false
            for earlier in 1:(member - 1)
                earlier_vertex = workspace.target_members[members + earlier]
                if directed_twins(refine!, graph, chosen_vertex, earlier_vertex)
                    has_earlier_twin = true
                    on_first_path &&
                        directed_orbit_union!(workspace, earlier_vertex, chosen_vertex)
                    break
                end
            end
            has_earlier_twin && continue
        end

        if child_dirty
            directed_restore_parent!(refine!, workspace, child_depth)
            child_dirty = false
        end
        directed_prepare_child!(
            refine!, workspace, n, depth, child_depth, target_color, chosen_vertex
        )
        workspace.current_path[depth] = chosen_vertex
        iszero(first_child) && (first_child = chosen_vertex)
        resume = search_directed_partition_workspace!(
            refine!,
            workspace,
            graph,
            child_depth,
            on_first_path && chosen_vertex == first_child,
            target_color,
        )
        if workspace.ss_unwinding
            if depth == workspace.ss_unwind_to
                workspace.ss_unwinding = false
            end
            child_dirty = false
        else
            child_dirty = true
        end
        resume < depth && return resume
        if on_first_path && workspace.ss_active
            ss = @inbounds workspace.schreier_sims[1]
            while ss.unioned_above > depth
                ss.unioned_above -= 1
                schreier_sims_union_level_orbits!(ss, workspace, n, ss.unioned_above)
            end
        end
    end

    if on_first_path
        first_root = directed_orbit_root(workspace, first_child)
        orbit_size = 0
        @inbounds for member in 1:member_count
            vertex = workspace.target_members[members + member]
            orbit_size += directed_orbit_root(workspace, vertex) == first_root
        end
        workspace.order_factors[depth] = orbit_size
        order, overflowed = Base.mul_with_overflow(workspace.automorphism_order, orbit_size)
        workspace.automorphism_order = order
        workspace.order_overflowed |= overflowed
    end
    return depth - 1
end

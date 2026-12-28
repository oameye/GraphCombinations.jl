# --- Search engine hooks for DirectedQueueRefine ---

@inline directed_has_decoupled_components(refine::DirectedQueueRefine)::Bool =
    refine.scratch.comp_count[] >= 2

function directed_solve_decoupled_components!(
    refine::DirectedQueueRefine,
    workspace::DirectedCanonicalizationWorkspace,
    graph::G,
    depth::Int,
    on_first_path::Bool,
)::Int where {G}
    scratch = refine.scratch
    rows = refine.rows
    ns_count = scratch.comp_ns_count[]
    k, new_cell_base, new_comp_base = component_collect_components!(
        scratch, scratch.comp_ns_cells, ns_count, 0, 0
    )
    component_solve_list!(
        workspace,
        scratch,
        rows,
        1,
        k,
        0,
        new_cell_base,
        new_comp_base,
        on_first_path,
        on_first_path,
        RootComponentParent(),
        depth,
    )
    return record_directed_workspace_leaf!(
        refine, workspace, graph, depth; allow_ss=false, is_composite=true
    )
end

@inline function directed_walk_step!(
    refine::DirectedQueueRefine,
    workspace::DirectedCanonicalizationWorkspace,
    graph::G,
    child_depth::Int,
    target_start::Int,
)::Tuple{Int,Bool} where {G}
    scratch = refine.scratch
    n = graph.num_vertices
    if !isempty(workspace.schreier_sims)
        ss = @inbounds workspace.schreier_sims[1]
        if child_depth <= length(ss.bp_active) && @inbounds ss.bp_active[child_depth]
            return queue_replay_blueprint!(
                workspace, scratch, refine.rows, ss, n, child_depth, target_start
            )
        end
    end
    queue_refine!(
        workspace, scratch, refine.rows, n, child_depth, target_start, false, false
    )
    return (scratch.code[], scratch.num_cells[] == n)
end

@inline function directed_probe_trace!(
    refine::DirectedQueueRefine,
    workspace::DirectedCanonicalizationWorkspace,
    graph::G,
    child_depth::Int,
    target_start::Int,
    abort_vs_best::Bool,
)::Nothing where {G}
    queue_refine!(
        workspace,
        refine.scratch,
        refine.rows,
        graph.num_vertices,
        child_depth,
        target_start,
        false,
        true,
        abort_vs_best,
    )
    return nothing
end

@inline function directed_walk_cell_size(
    refine::DirectedQueueRefine, target_start::Int
)::Int
    scratch = refine.scratch
    @inbounds begin
        v = scratch.lab[target_start]
        scratch.vertex_start[v] == target_start || return 0
        return scratch.cell_end[target_start] - target_start + 1
    end
end

@inline function directed_walk_pick_member(
    refine::DirectedQueueRefine, target_start::Int, k::Int
)::Int
    return @inbounds refine.scratch.lab[target_start + k - 1]
end

@inline function directed_walk_is_automorphism(
    refine::DirectedQueueRefine,
    workspace::DirectedCanonicalizationWorkspace,
    graph::G,
    ::Int,
    reference::Vector{Int},
)::Bool where {G}
    return directed_sparse_automorphism(refine, workspace, graph, reference)
end

@inline function directed_leaf_inverse!(
    refine::DirectedQueueRefine, workspace::DirectedCanonicalizationWorkspace, n::Int
)::Nothing
    iszero(n) || copyto!(workspace.inverse_mapping, 1, refine.scratch.lab, 1, n)
    return nothing
end

@noinline function directed_restore_parent!(
    refine::DirectedQueueRefine, ::DirectedCanonicalizationWorkspace, child_depth::Int
)::Nothing
    scratch = refine.scratch
    mark = @inbounds scratch.undo_mark[child_depth]
    cells = @inbounds scratch.cells_stack[child_depth]
    if iszero(mark) && cells == 1
        n = refine.rows.num_vertices
        @inbounds scratch.cell_end[1] = n
        vstart = scratch.vertex_start
        @inbounds for v in 1:n
            vstart[v] = 1
        end
        scratch.undo_top[] = 0
        scratch.num_cells[] = 1
        return nothing
    end
    return component_restore_scratch!(scratch, mark, cells)
end

# The target cell is `target_start:cell_end[target_start]` in `lab`; bits over its members
# list them in increasing order.
function directed_target_members!(
    refine::DirectedQueueRefine,
    workspace::DirectedCanonicalizationWorkspace,
    graph::G,
    depth::Int,
    target_start::Int,
)::Int where {G}
    scratch = refine.scratch
    start = target_start
    stop = @inbounds scratch.cell_end[start]
    sz = stop - start + 1
    base = @inbounds workspace.target_offsets[depth]
    ensure_target_capacity!(workspace, base + sz)
    members = workspace.target_members
    lab = scratch.lab
    if sz == 2
        @inbounds begin
            a = lab[start]
            b = lab[stop]
            if a < b
                members[base + 1] = a
                members[base + 2] = b
            else
                members[base + 1] = b
                members[base + 2] = a
            end
            workspace.target_offsets[depth + 1] = base + 2
        end
        return 2
    elseif sz <= 16
        @inbounds for k in 1:sz
            v = lab[start + k - 1]
            j = k - 1
            while j >= 1 && v < members[base + j]
                members[base + j + 1] = members[base + j]
                j -= 1
            end
            members[base + j + 1] = v
        end
        @inbounds workspace.target_offsets[depth + 1] = base + sz
        return sz
    end
    n = graph.num_vertices
    words = cld(n, 64)
    bits = scratch.splitter_bits
    @inbounds for word in 1:words
        bits[word] = UInt64(0)
    end
    @inbounds for position in start:stop
        vertex = lab[position]
        bits[((vertex - 1) >> 6) + 1] |= UInt64(1) << ((vertex - 1) & 63)
    end
    count = 0
    @inbounds for word in 1:words
        mask = bits[word]
        while !iszero(mask)
            count += 1
            members[base + count] = ((word - 1) << 6) + trailing_zeros(mask) + 1
            mask &= mask - UInt64(1)
        end
    end
    @inbounds workspace.target_offsets[depth + 1] = base + count
    return count
end

function directed_node_code(refine::DirectedQueueRefine)::Int
    return refine.scratch.code[]
end

@inline function (refine::DirectedQueueRefine)(
    workspace::DirectedCanonicalizationWorkspace, graph::G, depth::Int, singleton_color::Int
)::Nothing where {G}
    queue_refine!(
        workspace, refine.scratch, refine.rows, graph.num_vertices, depth, singleton_color
    )
    return nothing
end

# Whether the map from the current leaf (`scratch.lab`) to `reference` is an automorphism,
# on a graph with neighbor bits: precomputes 0-based `perm0[v] = reference[rank(v)] - 1`
# and `fixed_bits`, verifies fixed neighbors in O(words), and for symmetric graphs scans
# sorted rows backward breaking immediately when `target < source`.
function directed_bit_automorphism(
    scratch::DirectedQueueRefinementScratch,
    rows::DirectedSparseRows,
    reference::Vector{Int},
)::Bool
    ensure_row_bits!(rows)
    n = rows.num_vertices
    words = rows.words
    perm0 = scratch.cursor
    fixed_bits = scratch.splitter_bits
    @inbounds for w in 1:words
        fixed_bits[w] = UInt64(0)
    end
    @inbounds for pos in 1:n
        src = scratch.lab[pos]
        dst = reference[pos]
        perm0[src] = dst - 1
        if src == dst
            s0 = src - 1
            fixed_bits[(s0 >> 6) + 1] |= UInt64(1) << (s0 & 63)
        end
    end
    out_bits = rows.out_bits
    out_offsets = rows.out_offsets
    out_targets = rows.out_targets
    if rows.symmetric
        @inbounds for source in 1:n
            img0 = perm0[source]
            img0 == source - 1 && continue
            image = img0 + 1
            lo = out_offsets[source]
            hi = out_offsets[source + 1] - 1
            hi - lo == out_offsets[image + 1] - out_offsets[image] - 1 || return false
            src_off = (source - 1) * words
            img_off = img0 * words
            for w in 1:words
                fb = fixed_bits[w]
                (out_bits[src_off + w] & fb) == (out_bits[img_off + w] & fb) || return false
            end
            # Binary search first `edge` in `lo:hi` with `out_targets[edge] >= source`,
            # then stream forward branchlessly with no `target < source` check.
            bl = lo
            bh = hi + 1
            while bl < bh
                mid = (bl + bh) >>> 1
                if out_targets[mid] < source
                    bl = mid + 1
                else
                    bh = mid
                end
            end
            ok = UInt64(1)
            for edge in bl:hi
                t0 = perm0[out_targets[edge]]
                ok &= out_bits[img_off + (t0 >> 6) + 1] >> (t0 & 63)
            end
            iszero(ok & UInt64(1)) && return false
        end
    else
        in_bits = rows.in_bits
        @inbounds for source in 1:n
            img0 = perm0[source]
            img0 == source - 1 && continue
            image = img0 + 1
            lo = out_offsets[source]
            hi = out_offsets[source + 1] - 1
            hi - lo == out_offsets[image + 1] - out_offsets[image] - 1 || return false
            src_off = (source - 1) * words
            img_off = img0 * words
            for w in 1:words
                fb = fixed_bits[w]
                (out_bits[src_off + w] & fb) == (out_bits[img_off + w] & fb) || return false
                (in_bits[src_off + w] & fb) == (in_bits[img_off + w] & fb) || return false
            end
            ok = UInt64(1)
            for edge in lo:hi
                t0 = perm0[out_targets[edge]]
                ok &= out_bits[img_off + (t0 >> 6) + 1] >> (t0 & 63)
            end
            iszero(ok & UInt64(1)) && return false
        end
    end
    return true
end

@inline function directed_target(refine::DirectedQueueRefine)::Int
    return refine.scratch.target[]
end

# Whether the map from the current leaf (`scratch.lab`) to `reference` is an automorphism,
# which holds exactly when their images are equal: each row's image row is scattered and checked.
function directed_sparse_automorphism(
    refine::DirectedQueueRefine,
    ::DirectedCanonicalizationWorkspace,
    graph::G,
    reference::Vector{Int},
)::Bool where {G}
    scratch = refine.scratch
    rows = refine.rows
    rows.bits && return directed_bit_automorphism(scratch, rows, reference)
    n = graph.num_vertices
    perm = scratch.cursor
    @inbounds for pos in 1:n
        perm[scratch.lab[pos]] = reference[pos]
    end
    row = scratch.row_current
    out_offsets = rows.out_offsets
    out_targets = rows.out_targets
    out_weights = rows.out_weights
    simple = rows.simple
    symmetric = rows.symmetric
    automorphism = true
    @inbounds for source in 1:n
        image = perm[source]
        symmetric && image == source && continue
        lo = out_offsets[source]
        hi = out_offsets[source + 1] - 1
        im_lo = out_offsets[image]
        im_hi = out_offsets[image + 1] - 1
        deg = hi - lo + 1
        deg == im_hi - im_lo + 1 || return false
        iszero(deg) && continue
        if simple && deg <= 8
            if deg == 4
                a = out_targets[im_lo]
                b = out_targets[im_lo + 1]
                c = out_targets[im_lo + 2]
                d = out_targets[im_lo + 3]
                t1 = perm[out_targets[lo]]
                t2 = perm[out_targets[lo + 1]]
                t3 = perm[out_targets[lo + 2]]
                t4 = perm[out_targets[lo + 3]]
                ((t1 == a) | (t1 == b) | (t1 == c) | (t1 == d)) || return false
                ((t2 == a) | (t2 == b) | (t2 == c) | (t2 == d)) || return false
                ((t3 == a) | (t3 == b) | (t3 == c) | (t3 == d)) || return false
                ((t4 == a) | (t4 == b) | (t4 == c) | (t4 == d)) || return false
            elseif deg == 3
                a = out_targets[im_lo]
                b = out_targets[im_lo + 1]
                c = out_targets[im_lo + 2]
                t1 = perm[out_targets[lo]]
                t2 = perm[out_targets[lo + 1]]
                t3 = perm[out_targets[lo + 2]]
                ((t1 == a) | (t1 == b) | (t1 == c)) || return false
                ((t2 == a) | (t2 == b) | (t2 == c)) || return false
                ((t3 == a) | (t3 == b) | (t3 == c)) || return false
            elseif deg == 2
                a = out_targets[im_lo]
                b = out_targets[im_lo + 1]
                t1 = perm[out_targets[lo]]
                t2 = perm[out_targets[lo + 1]]
                ((t1 == a) | (t1 == b)) || return false
                ((t2 == a) | (t2 == b)) || return false
            elseif deg == 1
                perm[out_targets[lo]] == out_targets[im_lo] || return false
            else
                for edge in lo:hi
                    target = out_targets[edge]
                    t = perm[target]
                    symmetric && target < source && t != target && continue
                    found = false
                    for ie in im_lo:im_hi
                        if out_targets[ie] == t
                            found = true
                            break
                        end
                    end
                    found || return false
                end
            end
            continue
        end
        for edge in im_lo:im_hi
            row[out_targets[edge]] = simple ? 1 : out_weights[edge]
        end
        for edge in lo:hi
            if row[perm[out_targets[edge]]] != (simple ? 1 : out_weights[edge])
                automorphism = false
                break
            end
        end
        for edge in im_lo:im_hi
            row[out_targets[edge]] = 0
        end
        automorphism || return false
    end
    return true
end

# Compares two leaves' canonical adjacency matrices row by row from the sparse out-rows:
# both leaves' rows are scattered and the first differing column decides.
function directed_leaf_compare(
    refine::DirectedQueueRefine,
    workspace::DirectedCanonicalizationWorkspace,
    graph::G,
    reference::Vector{Int},
)::Int where {G}
    directed_sparse_automorphism(refine, workspace, graph, reference) && return 0
    scratch = refine.scratch
    rows = refine.rows
    n = graph.num_vertices
    current = workspace.inverse_mapping
    row_current = scratch.row_current
    row_reference = scratch.row_reference
    current_position = scratch.cursor
    reference_position = scratch.reference_position
    @inbounds for canonical_vertex in 1:n
        current_position[current[canonical_vertex]] = canonical_vertex
        reference_position[reference[canonical_vertex]] = canonical_vertex
    end
    simple = rows.simple
    @inbounds for canonical_source in 1:n
        current_source = current[canonical_source]
        reference_source = reference[canonical_source]
        current_edges =
            rows.out_offsets[current_source]:(rows.out_offsets[current_source + 1] - 1)
        reference_edges =
            rows.out_offsets[reference_source]:(rows.out_offsets[reference_source + 1] - 1)
        for edge in current_edges
            row_current[current_position[rows.out_targets[edge]]] =
                simple ? 1 : rows.out_weights[edge]
        end
        for edge in reference_edges
            row_reference[reference_position[rows.out_targets[edge]]] =
                simple ? 1 : rows.out_weights[edge]
        end
        column = n + 1
        for edge in current_edges
            target = current_position[rows.out_targets[edge]]
            row_current[target] == row_reference[target] || (column = min(column, target))
        end
        for edge in reference_edges
            target = reference_position[rows.out_targets[edge]]
            row_current[target] == row_reference[target] || (column = min(column, target))
        end
        comparison = if column > n
            0
        else
            row_current[column] < row_reference[column] ? -1 : 1
        end
        for edge in current_edges
            row_current[current_position[rows.out_targets[edge]]] = 0
        end
        for edge in reference_edges
            row_reference[reference_position[rows.out_targets[edge]]] = 0
        end
        iszero(comparison) || return comparison
    end
    return 0
end

# Order-invariant 64-bit hash of the current leaf's canonical adjacency matrix from sparse rows.
function directed_leaf_hash(
    refine::DirectedQueueRefine, workspace::DirectedCanonicalizationWorkspace, graph::G
)::UInt64 where {G}
    rows = refine.rows
    n = graph.num_vertices
    inv = workspace.inverse_mapping
    pos = workspace.refined_colors
    @inbounds for c in 1:n
        pos[inv[c]] = c
    end
    h = UInt64(0xcbf29ce484222325)
    simple = rows.simple
    @inbounds for c in 1:n
        u = inv[c]
        s = UInt64(0)
        x = UInt64(0)
        for edge in rows.out_offsets[u]:(rows.out_offsets[u + 1] - 1)
            w = simple ? UInt64(1) : UInt64(rows.out_weights[edge])
            k = splitmix64((UInt64(pos[rows.out_targets[edge]]) << 16) ⊻ w)
            s += k
            x ⊻= k
        end
        h = (h ⊻ s ⊻ (x << 1)) * 0x100000001b3
    end
    return iszero(h) ? UInt64(1) : h
end

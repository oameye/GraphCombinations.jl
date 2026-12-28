# --- Active cell-graph components and recursive dynamic component decomposition ---

# Fused nauty bestcell + active cell-graph union-find (`0 B` warmed).
# Returns `(best_target_start, num_components)`. As soon as `num_components == 1` (the
# common connected case), restores full early-exit pruning identically to bestcell.
function queue_best_cell_and_components!(
    scratch::DirectedQueueRefinementScratch,
    rows::DirectedSparseRows,
    ns_cells::Vector{Int},
    ns_count::Int,
)::Tuple{Int,Int}
    hits = scratch.cell_touched
    hit_list = scratch.touched
    vstart = scratch.vertex_start
    cend = scratch.cell_end
    out_offsets = rows.out_offsets
    out_targets = rows.out_targets
    out_weights = rows.out_weights
    edge_colored = rows.edge_colored
    comp_parent = scratch.comp_parent
    comp_label = scratch.comp_label
    comp_same_label = scratch.comp_same_label
    @inbounds for idx in 1:ns_count
        s = ns_cells[idx]
        comp_parent[s] = s
    end
    num_comps = ns_count
    max_possible = min(ns_count, rows.max_out_degree)
    best = 0
    best_count = -1
    best_size = typemax(Int)
    @inbounds for idx in 1:ns_count
        start = ns_cells[idx]
        stop = cend[start]
        sz = stop - start + 1
        vertex = scratch.lab[start]
        e_lo = out_offsets[vertex]
        e_hi = out_offsets[vertex + 1] - 1
        num_comps == 1 && e_hi - e_lo + 1 < best_count + Int(sz >= best_size) && continue
        hit_count = 0
        if edge_colored
            for edge in e_lo:e_hi
                cell = vstart[out_targets[edge]]
                iszero(cell) && continue
                w = out_weights[edge]
                h = hits[cell]
                if iszero(h)
                    hit_count += 1
                    hit_list[hit_count] = cell
                    comp_label[cell] = w
                    comp_same_label[cell] = true
                elseif comp_label[cell] != w
                    comp_same_label[cell] = false
                end
                hits[cell] = h + 1
            end
        else
            for edge in e_lo:e_hi
                cell = vstart[out_targets[edge]]
                iszero(cell) && continue
                h = hits[cell]
                if iszero(h)
                    hit_count += 1
                    hit_list[hit_count] = cell
                end
                hits[cell] = h + 1
            end
        end
        count = 0
        for i in 1:hit_count
            cell = hit_list[i]
            h = hits[cell]
            hits[cell] = 0
            csz = cend[cell] - cell + 1
            splits = edge_colored ? (h < csz || !comp_same_label[cell]) : (h < csz)
            if splits
                count += 1
                if num_comps > 1 && cell != start
                    ra = find_root(comp_parent, start)
                    rb = find_root(comp_parent, cell)
                    if ra != rb
                        if ra < rb
                            comp_parent[rb] = ra
                        else
                            comp_parent[ra] = rb
                        end
                        num_comps -= 1
                    end
                end
            end
        end
        if count > best_count || (count == best_count && sz < best_size)
            best_count = count
            best_size = sz
            best = start
            num_comps == 1 &&
                best_count == max_possible &&
                best_size == 2 &&
                return (best, 1)
        end
    end
    return (best, num_comps)
end

# --- Recursive dynamic component decomposition (0 B warmed) ---

function ensure_component_frame!(
    scratch::DirectedQueueRefinementScratch, nest_depth::Int, n_c::Int
)::ComponentSearchFrame
    frames = scratch.comp_frames
    while length(frames) < nest_depth
        push!(frames, ComponentSearchFrame())
    end
    f = @inbounds frames[nest_depth]
    if length(f.verts) < n_c
        resize!(f.verts, n_c)
        resize!(f.slots, n_c)
        resize!(f.orig_starts, n_c)
        resize!(f.orig_stops, n_c)
        resize!(f.first_lab, n_c)
        resize!(f.best_lab, n_c)
        resize!(f.cur_lab, n_c)
        resize!(f.first_path, n_c)
        resize!(f.best_path, n_c)
        resize!(f.cur_path, n_c)
        resize!(f.first_codes, n_c + 1)
        resize!(f.best_codes, n_c + 1)
        resize!(f.cur_codes, n_c + 1)
        resize!(f.equal_first, n_c + 1)
        resize!(f.versus_best, n_c + 1)
        resize!(f.orbit_parent, n_c)
        resize!(f.local_ready, n_c + 1)
        resize!(f.node_on_first, n_c + 1)
        resize!(f.target_offsets, n_c + 2)
        resize!(f.undo_mark, n_c + 2)
        resize!(f.cells_stack, n_c + 2)
        resize!(f.ns_buf, n_c)
    end
    return f
end

@inline function component_ensure_local_depth!(
    f::ComponentSearchFrame, n_c::Int, depth::Int
)::Nothing
    needed = n_c * depth
    if length(f.local_orbits) < needed || depth > f.depth_cap
        new_cap = max(depth, 2 * max(f.depth_cap, 4))
        new_len = max(length(f.verts), n_c) * new_cap
        length(f.local_orbits) < new_len && resize!(f.local_orbits, new_len)
        f.depth_cap = new_cap
    end
    return nothing
end

@inline function component_orbit_union!(parent::Vector{Int}, a::Int, b::Int)::Nothing
    @inbounds parent[a] == parent[b] && return nothing
    ra = find_root(parent, a)
    rb = find_root(parent, b)
    @inbounds if ra < rb
        parent[rb] = ra
    elseif rb < ra
        parent[ra] = rb
    end
    return nothing
end

@inline function component_local_root(
    f::ComponentSearchFrame, n_c::Int, d::Int, v::Int
)::Int
    parent = f.local_orbits
    off = (d - 1) * n_c
    r = v
    @inbounds while parent[off + r] != r
        r = parent[off + r]
    end
    @inbounds while parent[off + v] != r
        nxt = parent[off + v]
        parent[off + v] = r
        v = nxt
    end
    return r
end

function component_local_orbits_union!(
    f::ComponentSearchFrame,
    comp_in::Vector{Int},
    n_c::Int,
    deepest::Int,
    cur_lab::Vector{Int},
    ref_lab::Vector{Int},
)::Nothing
    parent = f.local_orbits
    @inbounds for lv in 1:deepest
        f.node_on_first[lv] && continue
        off = (lv - 1) * n_c
        if !f.local_ready[lv]
            for i in 1:n_c
                parent[off + i] = i
            end
            f.local_ready[lv] = true
        end
        for k in 1:n_c
            s = cur_lab[k]
            t = ref_lab[k]
            s == t && continue
            la = component_local_root(f, n_c, lv, comp_in[s])
            lb = component_local_root(f, n_c, lv, comp_in[t])
            if la < lb
                parent[off + lb] = la
            elseif lb < la
                parent[off + la] = lb
            end
        end
    end
    return nothing
end

@inline function component_restore_scratch!(
    scratch::DirectedQueueRefinementScratch, mark::Int, cells::Int
)::Nothing
    top = scratch.undo_top[]
    ustart = scratch.undo_start
    umid = scratch.undo_mid
    ustop = scratch.undo_stop
    cend = scratch.cell_end
    vstart = scratch.vertex_start
    lab = scratch.lab
    @inbounds while top > mark
        start = ustart[top]
        mid = umid[top]
        stop = ustop[top]
        top -= 1
        cend[start] = stop
        mid == start + 1 && (vstart[lab[start]] = start)
        for p in mid:stop
            vstart[lab[p]] = start
        end
    end
    scratch.undo_top[] = mark
    scratch.num_cells[] = cells
    return nothing
end

# Collects connected components from `ns_cells[1:ns_count]` (whose UF parents are in
# `scratch.comp_parent`), sorts them canonically by `(vertex_count, min_cell_start)`
# ascending, and pushes their cell lists onto `scratch.comp_cell_stack` / `comp_*_stack`.
function component_collect_components!(
    scratch::DirectedQueueRefinementScratch,
    ns_cells::Vector{Int},
    ns_count::Int,
    cell_base::Int,
    comp_base::Int,
)::Tuple{Int,Int,Int}
    comp_parent = scratch.comp_parent
    comp_vcount = scratch.comp_vcount
    comp_mincell = scratch.comp_mincell
    comp_roots = scratch.comp_roots
    comp_id_map = scratch.comp_id_map
    cend = scratch.cell_end

    # Reset root markers for all ns_cells.
    @inbounds for idx in 1:ns_count
        s = ns_cells[idx]
        comp_vcount[s] = 0
    end
    k = 0
    @inbounds for idx in 1:ns_count
        s = ns_cells[idx]
        r = find_root(comp_parent, s)
        vc = comp_vcount[r]
        if iszero(vc)
            k += 1
            comp_roots[k] = r
            comp_mincell[r] = s
        elseif s < comp_mincell[r]
            comp_mincell[r] = s
        end
        comp_vcount[r] = vc + (cend[s] - s + 1)
    end

    # Sort `comp_roots[1:k]` by `(comp_vcount[r], comp_mincell[r])` ascending.
    @inbounds for i in 2:k
        r = comp_roots[i]
        vr = comp_vcount[r]
        mr = comp_mincell[r]
        j = i - 1
        while j >= 1
            rj = comp_roots[j]
            vj = comp_vcount[rj]
            if vj > vr || (vj == vr && comp_mincell[rj] > mr)
                comp_roots[j + 1] = rj
                j -= 1
            else
                break
            end
        end
        comp_roots[j + 1] = r
    end

    new_comp_base = comp_base + k
    new_cell_base = cell_base + ns_count
    length(scratch.comp_off_stack) < new_comp_base && resize!(
        scratch.comp_off_stack,
        max(new_comp_base, 2 * length(scratch.comp_off_stack), 16),
    )
    length(scratch.comp_cnt_stack) < new_comp_base && resize!(
        scratch.comp_cnt_stack,
        max(new_comp_base, 2 * length(scratch.comp_cnt_stack), 16),
    )
    length(scratch.comp_v_stack) < new_comp_base && resize!(
        scratch.comp_v_stack, max(new_comp_base, 2 * length(scratch.comp_v_stack), 16)
    )
    length(scratch.comp_cell_stack) < new_cell_base && resize!(
        scratch.comp_cell_stack,
        max(new_cell_base, 2 * length(scratch.comp_cell_stack), 64),
    )

    off_stack = scratch.comp_off_stack
    cnt_stack = scratch.comp_cnt_stack
    v_stack = scratch.comp_v_stack
    cell_stack = scratch.comp_cell_stack

    @inbounds for c in 1:k
        r = comp_roots[c]
        comp_id_map[r] = c
        cnt_stack[comp_base + c] = 0
        v_stack[comp_base + c] = comp_vcount[r]
    end
    @inbounds for idx in 1:ns_count
        s = ns_cells[idx]
        c = comp_id_map[find_root(comp_parent, s)]
        cnt_stack[comp_base + c] += 1
    end
    cur_off = cell_base + 1
    @inbounds for c in 1:k
        off_stack[comp_base + c] = cur_off
        cur_off += cnt_stack[comp_base + c]
    end
    # Use `comp_mincell[comp_roots[c]]` as write cursor (no longer needed).
    @inbounds for c in 1:k
        comp_mincell[comp_roots[c]] = off_stack[comp_base + c]
    end
    @inbounds for idx in 1:ns_count
        s = ns_cells[idx]
        r = find_root(comp_parent, s)
        slot = comp_mincell[r]
        cell_stack[slot] = s
        comp_mincell[r] = slot + 1
    end
    return (k, new_cell_base, new_comp_base)
end

# Exact O(n_c + |E(H_c)|) component-local automorphism check (cur_lab -> ref_lab).
function component_is_automorphism(
    scratch::DirectedQueueRefinementScratch,
    rows::DirectedSparseRows,
    comp_in::Vector{Int},
    cur_lab::Vector{Int},
    ref_lab::Vector{Int},
    n_c::Int,
)::Bool
    perm = scratch.cursor
    @inbounds for k in 1:n_c
        perm[cur_lab[k]] = ref_lab[k]
    end
    row = scratch.row_current
    out_offsets = rows.out_offsets
    out_targets = rows.out_targets
    out_weights = rows.out_weights
    simple = rows.simple
    symmetric = rows.symmetric
    ok = true
    @inbounds for k in 1:n_c
        src = cur_lab[k]
        img = ref_lab[k]
        symmetric && img == src && continue
        im_lo = out_offsets[img]
        im_hi = out_offsets[img + 1] - 1
        im_deg = 0
        for edge in im_lo:im_hi
            t = out_targets[edge]
            iszero(comp_in[t]) && continue
            row[t] = simple ? 1 : out_weights[edge]
            im_deg += 1
        end
        src_deg = 0
        for edge in out_offsets[src]:(out_offsets[src + 1] - 1)
            t = out_targets[edge]
            iszero(comp_in[t]) && continue
            src_deg += 1
            if row[perm[t]] != (simple ? 1 : out_weights[edge])
                ok = false
                break
            end
        end
        for edge in im_lo:im_hi
            t = out_targets[edge]
            iszero(comp_in[t]) || (row[t] = 0)
        end
        (ok && src_deg == im_deg) || return false
    end
    return true
end

# Exact O(n_c + |E(H_c)|) lexicographic comparison of induced canonical adjacency on H_c.
function component_compare_leaves(
    scratch::DirectedQueueRefinementScratch,
    rows::DirectedSparseRows,
    comp_in::Vector{Int},
    cur_lab::Vector{Int},
    ref_lab::Vector{Int},
    n_c::Int,
)::Int
    component_is_automorphism(scratch, rows, comp_in, cur_lab, ref_lab, n_c) && return 0
    row_cur = scratch.row_current
    row_ref = scratch.row_reference
    cur_pos = scratch.cursor
    ref_pos = scratch.reference_position
    @inbounds for k in 1:n_c
        cur_pos[cur_lab[k]] = k
        ref_pos[ref_lab[k]] = k
    end
    out_offsets = rows.out_offsets
    out_targets = rows.out_targets
    out_weights = rows.out_weights
    simple = rows.simple
    @inbounds for k in 1:n_c
        cu = cur_lab[k]
        ru = ref_lab[k]
        c_lo = out_offsets[cu]
        c_hi = out_offsets[cu + 1] - 1
        r_lo = out_offsets[ru]
        r_hi = out_offsets[ru + 1] - 1
        for edge in c_lo:c_hi
            t = out_targets[edge]
            iszero(comp_in[t]) && continue
            row_cur[cur_pos[t]] = simple ? 1 : out_weights[edge]
        end
        for edge in r_lo:r_hi
            t = out_targets[edge]
            iszero(comp_in[t]) && continue
            row_ref[ref_pos[t]] = simple ? 1 : out_weights[edge]
        end
        col = n_c + 1
        for edge in c_lo:c_hi
            t = out_targets[edge]
            iszero(comp_in[t]) && continue
            p = cur_pos[t]
            row_cur[p] == row_ref[p] || (col = min(col, p))
        end
        for edge in r_lo:r_hi
            t = out_targets[edge]
            iszero(comp_in[t]) && continue
            p = ref_pos[t]
            row_cur[p] == row_ref[p] || (col = min(col, p))
        end
        cmp = col > n_c ? 0 : (row_cur[col] < row_ref[col] ? -1 : 1)
        for edge in c_lo:c_hi
            t = out_targets[edge]
            iszero(comp_in[t]) || (row_cur[cur_pos[t]] = 0)
        end
        for edge in r_lo:r_hi
            t = out_targets[edge]
            iszero(comp_in[t]) || (row_ref[ref_pos[t]] = 0)
        end
        iszero(cmp) || return cmp
    end
    return 0
end

# Propagates a component-local automorphism `cur_lab -> ref_lab` (which fixes V \ V_c
# pointwise) to the parent workspace when on the global first path.
function component_record_to_parent!(
    workspace::DirectedCanonicalizationWorkspace,
    n::Int,
    cur_lab::Vector{Int},
    ref_lab::Vector{Int},
    n_c::Int,
)::Nothing
    @inbounds for k in 1:n_c
        s = cur_lab[k]
        t = ref_lab[k]
        s == t && continue
        directed_orbit_union!(workspace, s, t)
    end
    if workspace.recording
        dom = workspace.recorded_domain
        img = workspace.recorded_images
        start_len = length(dom)
        @inbounds for k in 1:n_c
            u = cur_lab[k]
            v = ref_lab[k]
            if u != v
                push!(dom, Int32(u))
                push!(img, Int32(v))
            end
        end
        if length(dom) > start_len
            push!(workspace.recorded_offsets, length(dom) + 1)
        end
    end
    if workspace.generator_count < DIRECTED_STORED_GENERATORS
        stride = length(workspace.colors)
        needed = (workspace.generator_count + 1) * stride
        if length(workspace.generator_images) < needed
            cur_gens = div(length(workspace.generator_images), max(stride, 1))
            new_gens = min(
                DIRECTED_STORED_GENERATORS,
                max(workspace.generator_count + 1, 8, 2 * cur_gens),
            )
            resize!(workspace.generator_images, new_gens * stride)
        end
        offset = workspace.generator_count * stride
        @inbounds for v in 1:n
            workspace.generator_images[offset + v] = v
        end
        @inbounds for k in 1:n_c
            workspace.generator_images[offset + cur_lab[k]] = ref_lab[k]
        end
        workspace.generator_count += 1
    end
    return nothing
end

@inline function component_handle_automorphism!(
    workspace::DirectedCanonicalizationWorkspace,
    f::ComponentSearchFrame,
    comp_in::Vector{Int},
    cur_lab::Vector{Int},
    ref_lab::Vector{Int},
    ref_path::Vector{Int},
    d::Int,
    n::Int,
    n_c::Int,
    record_to_parent::Bool,
)::Int
    @inbounds for k in 1:n_c
        s = cur_lab[k]
        t = ref_lab[k]
        s == t && continue
        component_orbit_union!(f.orbit_parent, comp_in[s], comp_in[t])
    end
    record_to_parent && component_record_to_parent!(workspace, n, cur_lab, ref_lab, n_c)
    common_depth = 1
    @inbounds while common_depth < d && f.cur_path[common_depth] == ref_path[common_depth]
        common_depth += 1
    end
    component_local_orbits_union!(
        f, comp_in, n_c, min(common_depth, d - 1), cur_lab, ref_lab
    )
    return common_depth
end

function component_record_leaf!(
    workspace::DirectedCanonicalizationWorkspace,
    scratch::DirectedQueueRefinementScratch,
    rows::DirectedSparseRows,
    f::ComponentSearchFrame,
    d::Int,
    n_c::Int,
    record_to_parent::Bool;
    is_composite::Bool=false,
)::Int
    n = rows.num_vertices
    lab = scratch.lab
    slots = f.slots
    cur_lab = f.cur_lab
    @inbounds for k in 1:n_c
        cur_lab[k] = lab[slots[k]]
    end
    if !f.has_best
        @inbounds for k in 1:n_c
            v = cur_lab[k]
            f.first_lab[k] = v
            f.best_lab[k] = v
        end
        @inbounds for lv in 1:(d - 1)
            f.first_path[lv] = f.cur_path[lv]
            f.best_path[lv] = f.cur_path[lv]
        end
        @inbounds for lv in 1:d
            f.first_codes[lv] = f.cur_codes[lv]
            f.best_codes[lv] = f.cur_codes[lv]
            f.equal_first[lv] = true
            f.versus_best[lv] = 0
        end
        f.first_leaf_depth = d
        f.first_leaf_composite = is_composite
        f.best_leaf_depth = d
        f.best_leaf_composite = is_composite
        f.has_best = true
        return d - 1
    end

    comp_in = scratch.comp_in
    if @inbounds(f.equal_first[d]) &&
        component_is_automorphism(scratch, rows, comp_in, cur_lab, f.first_lab, n_c)
        return component_handle_automorphism!(
            workspace,
            f,
            comp_in,
            cur_lab,
            f.first_lab,
            f.first_path,
            d,
            n,
            n_c,
            record_to_parent,
        )
    end

    cmp = @inbounds f.versus_best[d]
    cmp > 0 && return d - 1
    if iszero(cmp)
        cmp = component_compare_leaves(scratch, rows, comp_in, cur_lab, f.best_lab, n_c)
    end
    if cmp < 0
        @inbounds for k in 1:n_c
            f.best_lab[k] = cur_lab[k]
        end
        @inbounds for lv in 1:(d - 1)
            f.best_path[lv] = f.cur_path[lv]
        end
        @inbounds for lv in 1:d
            f.best_codes[lv] = f.cur_codes[lv]
            f.versus_best[lv] = 0
        end
        f.best_leaf_depth = d
        f.best_leaf_composite = is_composite
    elseif iszero(cmp)
        return component_handle_automorphism!(
            workspace,
            f,
            comp_in,
            cur_lab,
            f.best_lab,
            f.best_path,
            d,
            n,
            n_c,
            record_to_parent,
        )
    end
    return d - 1
end

@inline function component_node_invariant!(
    f::ComponentSearchFrame, d::Int, is_comp::Bool
)::Bool
    f.has_best || return true
    @inbounds begin
        code = f.cur_codes[d]
        parent_first = d == 1 || f.equal_first[d - 1]
        eq_first = parent_first && d <= f.first_leaf_depth && code == f.first_codes[d]
        if eq_first && (
            if is_comp
                (d != f.first_leaf_depth || !f.first_leaf_composite)
            else
                (d == f.first_leaf_depth && f.first_leaf_composite)
            end
        )
            eq_first = false
        end
        f.equal_first[d] = eq_first
        versus = d == 1 ? 0 : f.versus_best[d - 1]
        if iszero(versus)
            if d > f.best_leaf_depth
                versus = 1
            else
                best = f.best_codes[d]
                versus = code == best ? 0 : (code > best ? -1 : 1)
                if iszero(versus)
                    if is_comp
                        if d != f.best_leaf_depth || !f.best_leaf_composite
                            versus = -1
                        end
                    elseif d == f.best_leaf_depth && f.best_leaf_composite
                        versus = 1
                    end
                end
            end
        end
        f.versus_best[d] = versus
        return eq_first || versus <= 0
    end
end

# Collects members of `target_start` sorted by `comp_in[v]` ascending into `f.target_members`.
function component_target_members!(
    scratch::DirectedQueueRefinementScratch,
    f::ComponentSearchFrame,
    d::Int,
    target_start::Int,
)::Int
    stop = @inbounds scratch.cell_end[target_start]
    sz = stop - target_start + 1
    base = @inbounds f.target_offsets[d]
    needed = base + sz
    if length(f.target_members) < needed
        resize!(f.target_members, max(needed, 2 * length(f.target_members), 32))
    end
    members = f.target_members
    lab = scratch.lab
    comp_in = scratch.comp_in
    @inbounds for k in 1:sz
        v = lab[target_start + k - 1]
        lv = comp_in[v]
        j = k - 1
        while j >= 1 && lv < comp_in[members[base + j]]
            members[base + j + 1] = members[base + j]
            j -= 1
        end
        members[base + j + 1] = v
    end
    @inbounds f.target_offsets[d + 1] = base + sz
    return sz
end

function component_dfs!(
    workspace::DirectedCanonicalizationWorkspace,
    scratch::DirectedQueueRefinementScratch,
    rows::DirectedSparseRows,
    f::ComponentSearchFrame,
    nest_depth::Int,
    d::Int,
    on_first_c::Bool,
    n_c::Int,
    r_c::Int,
    cells_before::Int,
    record_to_parent::Bool,
    cell_base::Int,
    comp_base::Int,
)::Int
    n = rows.num_vertices
    target_cells = cells_before + (n_c - r_c)
    if scratch.num_cells[] == target_cells
        component_node_invariant!(f, d, false) || return d - 1
        return component_record_leaf!(
            workspace, scratch, rows, f, d, n_c, record_to_parent; is_composite=false
        )
    end

    # Gather remaining non-singleton cells inside H_c.
    cend = scratch.cell_end
    ns_buf = f.ns_buf
    orig_starts = f.orig_starts
    orig_stops = f.orig_stops
    ns_c = 0
    @inbounds for ci in 1:r_c
        p = orig_starts[ci]
        lim = orig_stops[ci]
        while p <= lim
            stop = cend[p]
            if stop > p
                ns_c += 1
                ns_buf[ns_c] = p
            end
            p = stop + 1
        end
    end
    if iszero(ns_c)
        component_node_invariant!(f, d, false) || return d - 1
        return component_record_leaf!(
            workspace, scratch, rows, f, d, n_c, record_to_parent; is_composite=false
        )
    end

    target_start = @inbounds ns_buf[1]
    sub_k = 1
    if ns_c >= 2
        target_start, sub_k = queue_best_cell_and_components!(scratch, rows, ns_buf, ns_c)
    end

    is_comp = sub_k >= 2
    component_node_invariant!(f, d, is_comp) || return d - 1

    if is_comp
        comp_in = scratch.comp_in
        @inbounds for i in 1:n_c
            comp_in[f.verts[i]] = 0
        end
        k_sub, new_cell_base, new_comp_base = component_collect_components!(
            scratch, ns_buf, ns_c, cell_base, comp_base
        )
        sub_undo = scratch.undo_top[]
        sub_cells = scratch.num_cells[]
        component_solve_list!(
            workspace,
            scratch,
            rows,
            nest_depth + 1,
            k_sub,
            comp_base,
            new_cell_base,
            new_comp_base,
            record_to_parent && on_first_c,
            on_first_c,
            f,
            0,
        )
        @inbounds for i in 1:n_c
            comp_in[f.verts[i]] = i
        end
        resume = component_record_leaf!(
            workspace, scratch, rows, f, d, n_c, record_to_parent; is_composite=true
        )
        component_restore_scratch!(scratch, sub_undo, sub_cells)
        return resume
    end

    component_ensure_local_depth!(f, n_c, d)
    @inbounds f.local_ready[d] = false
    @inbounds f.node_on_first[d] = on_first_c
    base = @inbounds f.target_offsets[d]
    member_count = component_target_members!(scratch, f, d, target_start)
    members = f.target_members
    refine_ref = DirectedQueueRefine(scratch, rows)

    if on_first_c && record_to_parent && workspace.recording && !workspace.known_twin_free
        @inbounds for m in 2:member_count
            b = members[base + m]
            for e in 1:(m - 1)
                a = members[base + e]
                if directed_twins(refine_ref, rows, a, b)
                    directed_record_transposition!(workspace, n, a, b)
                    break
                end
            end
        end
    end

    comp_in = scratch.comp_in
    first_child = 0
    child_d = d + 1
    @inbounds for m in 1:member_count
        chosen = members[base + m]
        lc = comp_in[chosen]
        if !on_first_c
            f.local_ready[d] && component_local_root(f, n_c, d, lc) != lc && continue
        else
            find_root(f.orbit_parent, lc) != lc && continue
        end

        if !workspace.known_twin_free
            has_twin = false
            for e in 1:(m - 1)
                ev = members[base + e]
                if directed_twins(refine_ref, rows, chosen, ev)
                    has_twin = true
                    if on_first_c
                        component_orbit_union!(f.orbit_parent, comp_in[ev], lc)
                        record_to_parent && directed_orbit_union!(workspace, ev, chosen)
                    end
                    break
                end
            end
            has_twin && continue
        end

        # Individualize `chosen` in `target_start` and refine in `scratch`.
        f.undo_mark[child_d] = scratch.undo_top[]
        f.cells_stack[child_d] = scratch.num_cells[]
        queue_individualize!(scratch, target_start, chosen, n, true)
        cells = scratch.num_cells[] + 1
        ss = ensure_schreier_sims!(workspace)
        cells, trace, _, _, _, _, _ = queue_drain!(
            workspace, scratch, rows, n, cells, child_d, false, false, false, ss
        )
        scratch.num_cells[] = cells
        delta_c = cells - cells_before
        code_h = (trace ⊻ (delta_c % UInt64)) * 0x100000001b3
        code_c = min(delta_c, (1 << 21) - 1) % UInt64
        code_u = (code_c << 42) | (code_h & ((UInt64(1) << 42) - UInt64(1)))
        f.cur_codes[child_d] = reinterpret(Int, code_u)
        f.cur_path[d] = chosen
        iszero(first_child) && (first_child = chosen)

        resume = component_dfs!(
            workspace,
            scratch,
            rows,
            f,
            nest_depth,
            child_d,
            on_first_c && chosen == first_child,
            n_c,
            r_c,
            cells_before,
            record_to_parent,
            cell_base,
            comp_base,
        )
        component_restore_scratch!(scratch, f.undo_mark[child_d], f.cells_stack[child_d])
        resume < d && return resume
    end

    if on_first_c
        first_root = find_root(f.orbit_parent, @inbounds comp_in[first_child])
        orb_sz = 0
        @inbounds for m in 1:member_count
            v = members[base + m]
            orb_sz += find_root(f.orbit_parent, comp_in[v]) == first_root
        end
        if orb_sz > 1
            push!(f.order_factors, orb_sz)
            ord, ovf = Base.mul_with_overflow(f.order, orb_sz)
            f.order = ord
            f.order_overflowed |= ovf
        end
    end
    return d - 1
end

struct RootComponentParent end

@inline function merge_component_order_factors!(
    workspace::DirectedCanonicalizationWorkspace,
    ::RootComponentParent,
    order_factors::Vector{Int},
    slot_cursor::Int,
)::Int
    @inbounds for fac in order_factors
        fac > 1 || continue
        ord, ovf = Base.mul_with_overflow(workspace.automorphism_order, fac)
        workspace.automorphism_order = ord
        workspace.order_overflowed |= ovf
        if slot_cursor <= length(workspace.order_factors)
            workspace.order_factors[slot_cursor] = fac
            slot_cursor += 1
        end
    end
    return slot_cursor
end

@inline function merge_component_order_factors!(
    ::DirectedCanonicalizationWorkspace,
    parent_frame::ComponentSearchFrame,
    order_factors::Vector{Int},
    slot_cursor::Int,
)::Int
    @inbounds for fac in order_factors
        fac > 1 || continue
        push!(parent_frame.order_factors, fac)
        ord, ovf = Base.mul_with_overflow(parent_frame.order, fac)
        parent_frame.order = ord
        parent_frame.order_overflowed |= ovf
    end
    return slot_cursor
end

# Solves `k` decoupled components at `comp_base + (1:k)` sequentially, locking each
# component's canonical ordering into `scratch` (on `scratch`'s undo stack) and merging
# order factors when `accumulate_order` is true.
function component_solve_list!(
    workspace::DirectedCanonicalizationWorkspace,
    scratch::DirectedQueueRefinementScratch,
    rows::DirectedSparseRows,
    nest_depth::Int,
    k::Int,
    comp_base::Int,
    cell_base::Int,
    next_comp_base::Int,
    record_to_parent::Bool,
    accumulate_order::Bool,
    parent_frame::P,
    ws_factor_slot::Int,
)::Int where {P}
    lab = scratch.lab
    pos = scratch.position
    vstart = scratch.vertex_start
    cend = scratch.cell_end
    comp_in = scratch.comp_in
    slot_cursor = ws_factor_slot

    for c in 1:k
        off_c = @inbounds scratch.comp_off_stack[comp_base + c]
        r_c = @inbounds scratch.comp_cnt_stack[comp_base + c]
        n_c = @inbounds scratch.comp_v_stack[comp_base + c]
        f = ensure_component_frame!(scratch, nest_depth, n_c)

        # Snapshot component's cell ranges, slots, and vertices.
        vi = 0
        @inbounds for ci in 1:r_c
            start = scratch.comp_cell_stack[off_c + ci - 1]
            stop = cend[start]
            f.orig_starts[ci] = start
            f.orig_stops[ci] = stop
            for p in start:stop
                vi += 1
                v = lab[p]
                f.slots[vi] = p
                f.verts[vi] = v
                comp_in[v] = vi
            end
        end

        undo_before = scratch.undo_top[]
        cells_before = scratch.num_cells[]
        f.has_best = false
        f.order = 1
        f.order_overflowed = false
        empty!(f.order_factors)
        f.first_leaf_depth = 0
        f.first_leaf_composite = false
        f.best_leaf_depth = 0
        f.best_leaf_composite = false
        @inbounds begin
            f.cur_codes[1] = 0
            f.equal_first[1] = true
            f.versus_best[1] = 0
            f.target_offsets[1] = 0
            for i in 1:n_c
                f.orbit_parent[i] = i
            end
        end

        component_dfs!(
            workspace,
            scratch,
            rows,
            f,
            nest_depth,
            1,
            true,
            n_c,
            r_c,
            cells_before,
            record_to_parent,
            cell_base,
            next_comp_base,
        )

        # Clear comp_in and ensure scratch is restored before locking winning order.
        @inbounds for i in 1:n_c
            comp_in[f.verts[i]] = 0
        end
        component_restore_scratch!(scratch, undo_before, cells_before)

        # Lock `f.best_lab[1:n_c]` into `scratch` (one undo entry per original cell).
        bi = 0
        added_cells = 0
        @inbounds for ci in 1:r_c
            start = f.orig_starts[ci]
            stop = f.orig_stops[ci]
            for p in start:stop
                bi += 1
                v = f.best_lab[bi]
                lab[p] = v
                pos[v] = p
                vstart[v] = 0
                cend[p] = p
            end
            queue_record_split!(scratch, start, start + 1, stop)
            added_cells += stop - start
        end
        scratch.num_cells[] = cells_before + added_cells

        if accumulate_order
            slot_cursor = merge_component_order_factors!(
                workspace, parent_frame, f.order_factors, slot_cursor
            )
        end
    end
    return slot_cursor
end

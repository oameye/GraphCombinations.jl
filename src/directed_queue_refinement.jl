# --- Splitter-queue refinement for the general directed kernel ---

"""
Sparse weighted rows of a directed multigraph with at most `capacity` vertices and `edge_capacity`
distinct edges: each out-row sorted by target and each in-row sorted by source, with the
multiplicity of every edge.
"""
mutable struct DirectedSparseRows
    num_vertices::Int
    out_offsets::Vector{Int}
    out_targets::Vector{Int}
    out_weights::Vector{Int}
    in_offsets::Vector{Int}
    in_sources::Vector{Int}
    in_weights::Vector{Int}
    # The in-rows equal the out-rows: in-keys then equal out-keys and are not accumulated.
    symmetric::Bool
    # Every edge has multiplicity 1.
    simple::Bool
    # On a simple graph, `words` words per vertex hold its out- and in-neighbors as bits, and
    # `edges_per_vertex` is the average number of edges into a vertex, rounded up.
    bits::Bool
    bits_ready::Bool
    words::Int
    edges_per_vertex::Int
    max_out_degree::Int
    # A refinement key is `out_count * key_scale + in_count`: `key_scale` exceeds every in-count,
    # so keys order as the pairs (out_count, in_count).
    key_scale::Int
    # When true, `out_weights`/`in_weights` store categorical edge bundle IDs in `1:max_label`
    # instead of additive multiplicities.
    edge_colored::Bool
    max_label::Int
    out_bits::Vector{UInt64}
    in_bits::Vector{UInt64}
end

function DirectedSparseRows(capacity::Integer, edge_capacity::Integer)
    n = Int(capacity)
    m = Int(edge_capacity)
    return DirectedSparseRows(
        0,
        allocate_ones(Int, n + 1),
        allocate_zeros(Int, m),
        allocate_zeros(Int, m),
        allocate_ones(Int, n + 1),
        allocate_zeros(Int, m),
        allocate_zeros(Int, m),
        true,
        true,
        false,
        false,
        0,
        0,
        0,
        1,
        false,
        0,
        UInt64[],
        UInt64[],
    )
end

@noinline function ensure_row_bits!(rows::DirectedSparseRows)::Nothing
    rows.bits_ready && return nothing
    n = rows.num_vertices
    words = rows.words
    needed_bits = n * words
    length(rows.out_bits) < needed_bits && resize!(rows.out_bits, needed_bits)
    out_bits = rows.out_bits
    fill!(view(out_bits, 1:needed_bits), UInt64(0))
    out_offsets = rows.out_offsets
    out_targets = rows.out_targets
    @inbounds for source in 1:n
        base = (source - 1) * words
        for edge in out_offsets[source]:(out_offsets[source + 1] - 1)
            target = out_targets[edge]
            out_bits[base + ((target - 1) >> 6) + 1] |= UInt64(1) << ((target - 1) & 63)
        end
    end
    if !rows.symmetric
        length(rows.in_bits) < needed_bits && resize!(rows.in_bits, needed_bits)
        in_bits = rows.in_bits
        fill!(view(in_bits, 1:needed_bits), UInt64(0))
        in_offsets = rows.in_offsets
        in_sources = rows.in_sources
        @inbounds for target in 1:n
            base = (target - 1) * words
            for edge in in_offsets[target]:(in_offsets[target + 1] - 1)
                source = in_sources[edge]
                in_bits[base + ((source - 1) >> 6) + 1] |= UInt64(1) << ((source - 1) & 63)
            end
        end
    end
    rows.bits_ready = true
    return nothing
end

# Reusable per-nesting-level search frame for recursive dynamic component decomposition
# (all concrete fields, lazily allocated once and reused for 0 B warmed allocations).
mutable struct ComponentSearchFrame
    verts::Vector{Int}
    slots::Vector{Int}
    orig_starts::Vector{Int}
    orig_stops::Vector{Int}
    first_lab::Vector{Int}
    best_lab::Vector{Int}
    cur_lab::Vector{Int}
    first_path::Vector{Int}
    best_path::Vector{Int}
    cur_path::Vector{Int}
    first_codes::Vector{Int}
    best_codes::Vector{Int}
    cur_codes::Vector{Int}
    equal_first::Vector{Bool}
    versus_best::Vector{Int}
    orbit_parent::Vector{Int}
    local_orbits::Vector{Int}
    depth_cap::Int
    local_ready::Vector{Bool}
    node_on_first::Vector{Bool}
    target_members::Vector{Int}
    target_offsets::Vector{Int}
    undo_mark::Vector{Int}
    cells_stack::Vector{Int}
    ns_buf::Vector{Int}
    order_factors::Vector{Int}
    first_leaf_depth::Int
    first_leaf_composite::Bool
    best_leaf_depth::Int
    best_leaf_composite::Bool
    has_best::Bool
    order::Int
    order_overflowed::Bool
end

function ComponentSearchFrame()
    return ComponentSearchFrame(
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
        Bool[],
        Int[],
        Int[],
        Int[],
        0,
        Bool[],
        Bool[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        0,
        false,
        0,
        false,
        false,
        1,
        false,
    )
end

"""
Scratch for `canonicalize_directed_queue!` on graphs with at most `capacity` vertices: sparse
rows for dense input, the ordered partition as positions and cells, splitter keys and the
queue.
"""
struct DirectedQueueRefinementScratch
    rows::DirectedSparseRows
    # `lab[position]` is a vertex; the cell starting at `start` ends at `cell_end[start]`.
    lab::Vector{Int}
    # Undo log of splits `(undo_start[k], undo_mid[k], undo_stop[k])` along the active DFS path:
    # vertices in `undo_mid[k]:undo_stop[k]` moved out of cell `undo_start[k]`.
    undo_start::Vector{Int}
    undo_mid::Vector{Int}
    undo_stop::Vector{Int}
    undo_mark::Vector{Int}
    cells_stack::Vector{Int}
    undo_top::Base.RefValue{Int}
    num_cells::Base.RefValue{Int}
    position::Vector{Int}
    vertex_start::Vector{Int}
    cell_end::Vector{Int}
    # Compact 2-queue splitter structure: `active_singletons` is a LIFO stack drained before
    # `active_cells`, which is a FIFO queue preserving BFS wave order. `in_queue[start]` is
    # `0x00` (not queued), `0x01` (in `active_cells`), or `0x02` (in `active_singletons`).
    active_singletons::Vector{Int}
    active_cells::Vector{Int}
    in_queue::Vector{UInt8}
    act_sing_top::Base.RefValue{Int}
    act_cell_head::Base.RefValue{Int}
    act_cell_tail::Base.RefValue{Int}
    cursor::Vector{Int}
    splitter::Vector{Int}
    keys::Vector{Int}
    touched::Vector{Int}
    touched_cells::Vector{Int}
    # Touched members of a cell, by its start.
    cell_touched::Vector{Int}
    cell_marked::Vector{Bool}
    sort_scratch::Vector{Int}
    bucket_counts::Vector{Int}
    splitter_bits::Vector{UInt64}
    # Rows of two leaves' images, zero between uses, and the positions of a reference leaf.
    row_current::Vector{Int}
    row_reference::Vector{Int}
    reference_position::Vector{Int}
    # The target cell of the last refined partition, as `_directed_workspace_target_color!`.
    target::Base.RefValue{Int}
    # The node code of the last refined partition: its trace and cell sizes, hashed.
    code::Base.RefValue{Int}
    # Commutative split accumulator for the current splitter round.
    round_hash::Base.RefValue{UInt64}
    # Dynamic component decomposition scratch (0 B warmed).
    comp_count::Base.RefValue{Int}
    comp_ns_count::Base.RefValue{Int}
    comp_ns_cells::Vector{Int}
    comp_parent::Vector{Int}
    comp_vcount::Vector{Int}
    comp_mincell::Vector{Int}
    comp_roots::Vector{Int}
    comp_id_map::Vector{Int}
    comp_cell_stack::Vector{Int}
    comp_off_stack::Vector{Int}
    comp_cnt_stack::Vector{Int}
    comp_v_stack::Vector{Int}
    comp_in::Vector{Int}
    comp_label::Vector{Int}
    comp_same_label::Vector{Bool}
    comp_frames::Vector{ComponentSearchFrame}
end

function DirectedQueueRefinementScratch(capacity::Integer)
    n = Int(capacity)
    n >= 0 || throw(ArgumentError("capacity must be non-negative."))
    words = cld(n, 64)
    # The rows serve only dense input; their edge storage grows when that first needs it.
    return DirectedQueueRefinementScratch(
        DirectedSparseRows(n, 0),
        allocate_zeros(Int, n),
        allocate_zeros(Int, max(n, 1)),
        allocate_zeros(Int, max(n, 1)),
        allocate_zeros(Int, max(n, 1)),
        allocate_zeros(Int, n + 2),
        allocate_zeros(Int, n + 2),
        Ref(0),
        Ref(0),
        allocate_zeros(Int, n),
        allocate_zeros(Int, n),
        allocate_zeros(Int, n),
        allocate_zeros(Int, max(n, 1)),
        allocate_zeros(Int, 2 * max(n, 1)),
        allocate_zeros(UInt8, max(n, 1)),
        Ref(0),
        Ref(1),
        Ref(0),
        allocate_zeros(Int, n),
        allocate_zeros(Int, n),
        allocate_zeros(Int, n),
        allocate_zeros(Int, n),
        allocate_zeros(Int, n),
        allocate_zeros(Int, n),
        allocate_zeros(Bool, n),
        allocate_zeros(Int, n),
        allocate_zeros(Int, max(n + 1, 256)),
        allocate_zeros(UInt64, words),
        allocate_zeros(Int, n),
        allocate_zeros(Int, n),
        allocate_zeros(Int, n),
        Ref(0),
        Ref(0),
        Ref(UInt64(0)),
        Ref(0),
        Ref(0),
        allocate_zeros(Int, n),
        allocate_zeros(Int, n),
        allocate_zeros(Int, n),
        allocate_zeros(Int, n),
        allocate_zeros(Int, n),
        allocate_zeros(Int, n),
        Int[],
        Int[],
        Int[],
        Int[],
        allocate_zeros(Int, n),
        allocate_zeros(Int, n),
        allocate_zeros(Bool, n),
        ComponentSearchFrame[],
    )
end

function directed_rows_build_in_rows!(
    rows::DirectedSparseRows, cursor::Vector{Int}, n::Int, count::Int, known_simple::Bool
)::Bool
    @inbounds rows.in_offsets[1] = 1
    @inbounds for vertex in 1:n
        rows.in_offsets[vertex + 1] += rows.in_offsets[vertex]
        cursor[vertex] = rows.in_offsets[vertex]
    end
    out_offsets = rows.out_offsets
    out_targets = rows.out_targets
    in_sources = rows.in_sources
    simple = true
    if known_simple
        @inbounds for source in 1:n
            for edge in out_offsets[source]:(out_offsets[source + 1] - 1)
                target = out_targets[edge]
                slot = cursor[target]
                in_sources[slot] = source
                cursor[target] = slot + 1
            end
        end
    else
        out_weights = rows.out_weights
        in_weights = rows.in_weights
        @inbounds for source in 1:n
            for edge in out_offsets[source]:(out_offsets[source + 1] - 1)
                target = out_targets[edge]
                slot = cursor[target]
                weight = out_weights[edge]
                in_sources[slot] = source
                in_weights[slot] = weight
                cursor[target] = slot + 1
                simple &= weight == 1
            end
        end
    end
    # Both row sets are sorted, so they are equal exactly when the matrix is symmetric.
    symmetric = true
    @inbounds for index in 1:(n + 1)
        if out_offsets[index] != rows.in_offsets[index]
            symmetric = false
            break
        end
    end
    if symmetric
        if simple
            @inbounds for edge in 1:count
                if out_targets[edge] != in_sources[edge]
                    symmetric = false
                    break
                end
            end
        else
            out_weights = rows.out_weights
            in_weights = rows.in_weights
            @inbounds for edge in 1:count
                if out_targets[edge] != in_sources[edge] ||
                    out_weights[edge] != in_weights[edge]
                    symmetric = false
                    break
                end
            end
        end
    end
    rows.symmetric = symmetric
    return simple
end

# The in-rows and the symmetry flag of `rows`, whose out-rows are set and whose
# `in_offsets[target + 1]` hold the in-degrees.
function directed_rows_complete!(
    rows::DirectedSparseRows,
    cursor::Vector{Int},
    out_bits_ready::Bool,
    known_symmetric::Bool;
    copy_in::Bool=true,
    known_simple::Bool=false,
)::Nothing
    n = rows.num_vertices
    count = rows.out_offsets[n + 1] - 1
    # Neighbor bits pay off only when a vertex has more edges than words.
    words = cld(n, 64)
    rows.words = words
    rows.edges_per_vertex = iszero(n) ? 0 : cld(count, n)
    want_bits = rows.edges_per_vertex >= 2 * words
    simple = true
    if known_symmetric
        if copy_in
            copyto!(rows.in_offsets, 1, rows.out_offsets, 1, n + 1)
            copyto!(rows.in_sources, 1, rows.out_targets, 1, count)
            known_simple || copyto!(rows.in_weights, 1, rows.out_weights, 1, count)
        end
        if !known_simple
            @inbounds for edge in 1:count
                simple &= rows.out_weights[edge] == 1
            end
        end
        rows.symmetric = true
    else
        simple = directed_rows_build_in_rows!(rows, cursor, n, count, known_simple)
    end
    max_degree = 0
    max_out_degree = 0
    max_out_weight = 0
    max_in_weight = 0
    @inbounds for vertex in 1:n
        out_deg = rows.out_offsets[vertex + 1] - rows.out_offsets[vertex]
        in_deg = if known_symmetric
            out_deg
        else
            rows.in_offsets[vertex + 1] - rows.in_offsets[vertex]
        end
        degree = out_deg + in_deg
        max_degree = max(max_degree, degree)
        max_out_degree = max(max_out_degree, out_deg)
        if simple
            out_weight = out_deg
            in_weight = in_deg
        else
            out_weight = 0
            for edge in rows.out_offsets[vertex]:(rows.out_offsets[vertex + 1] - 1)
                out_weight = Base.checked_add(out_weight, rows.out_weights[edge])
            end
            if known_symmetric
                in_weight = out_weight
            else
                in_weight = 0
                for edge in rows.in_offsets[vertex]:(rows.in_offsets[vertex + 1] - 1)
                    in_weight = Base.checked_add(in_weight, rows.in_weights[edge])
                end
            end
        end
        max_out_weight = max(max_out_weight, out_weight)
        max_in_weight = max(max_in_weight, in_weight)
    end
    # Symmetric graphs accumulate only out-counts.
    rows.key_scale = rows.symmetric ? 1 : max_in_weight + 1
    Base.checked_add(Base.checked_mul(max_out_weight, rows.key_scale), max_in_weight)
    rows.simple = simple
    rows.edge_colored = false
    rows.max_label = 0
    rows.max_out_degree = max_out_degree
    rows.bits = want_bits && simple
    rows.bits_ready = rows.bits && out_bits_ready && rows.symmetric
    return nothing
end

# Completes `rows` whose out-rows carry categorical edge bundle IDs in `1:max_label`
# (`max_label >= 2`). Skips additive weight-sum checks and sets `edge_colored = true`.
function directed_rows_complete_colored!(
    rows::DirectedSparseRows, cursor::Vector{Int}, known_symmetric::Bool, max_label::Int
)::Nothing
    n = rows.num_vertices
    count = @inbounds rows.out_offsets[n + 1] - 1
    rows.words = cld(n, 64)
    rows.edges_per_vertex = iszero(n) ? 0 : cld(count, n)
    if known_symmetric
        rows.symmetric = true
    else
        directed_rows_build_in_rows!(rows, cursor, n, count, false)
    end
    max_out_degree = 0
    @inbounds for vertex in 1:n
        out_deg = rows.out_offsets[vertex + 1] - rows.out_offsets[vertex]
        out_deg > max_out_degree && (max_out_degree = out_deg)
    end
    rows.key_scale = 1
    rows.simple = false
    rows.edge_colored = true
    rows.max_label = max_label
    rows.max_out_degree = max_out_degree
    rows.bits = false
    rows.bits_ready = false
    return nothing
end

@inline function all_unit_multiplicities(mults::Vector{Int})::Bool
    m = length(mults)
    acc = 0
    @inbounds @simd for i in 1:m
        acc |= mults[i] ⊻ 1
    end
    return iszero(acc)
end

struct RowsIdentityMap end
@inline rows_original_vertex(::RowsIdentityMap, i::Int)::Int = i
@inline rows_local_vertex(::RowsIdentityMap, v::Int)::Int = v

struct RowsComponentMap
    verts::Vector{Int}
    first_v::Int
    local_index::Vector{Int}
end
@inline rows_original_vertex(m::RowsComponentMap, i::Int)::Int =
    @inbounds m.verts[m.first_v + i - 1]
@inline rows_local_vertex(m::RowsComponentMap, v::Int)::Int = @inbounds m.local_index[v]

function directed_rows_expand_undirected!(
    rows::DirectedSparseRows,
    cursor::Vector{Int},
    g::ColoredMultigraph{false},
    sz::Int,
    simple::Bool,
    vmap::M,
    allow_fuse_bits::Bool,
)::Nothing where {M}
    out_offsets = rows.out_offsets
    @inbounds for v in 1:(sz + 1)
        out_offsets[v] = 0
    end
    g_offsets = g.offsets
    g_targets = g.targets
    @inbounds for i in 1:sz
        u = rows_original_vertex(vmap, i)
        lo = g_offsets[u]
        hi = g_offsets[u + 1] - 1
        out_offsets[i + 1] += hi - lo + 1
        for idx in lo:hi
            lv = rows_local_vertex(vmap, g_targets[idx])
            i != lv && (out_offsets[lv + 1] += 1)
        end
    end
    @inbounds out_offsets[1] = 1
    @inbounds for i in 1:sz
        out_offsets[i + 1] += out_offsets[i]
        cursor[i] = out_offsets[i]
    end
    total = @inbounds out_offsets[sz + 1] - 1
    length(rows.out_targets) < total && resize!(rows.out_targets, total)
    out_targets = rows.out_targets
    fuse_bits = false
    if simple
        words = cld(sz, 64)
        fuse_bits = allow_fuse_bits && sz > 0 && cld(total, sz) >= 2 * words
        if fuse_bits
            needed_bits = sz * words
            length(rows.out_bits) < needed_bits && resize!(rows.out_bits, needed_bits)
            out_bits = rows.out_bits
            fill!(view(out_bits, 1:needed_bits), UInt64(0))
            @inbounds for i in 1:sz
                u = rows_original_vertex(vmap, i)
                lo = g_offsets[u]
                hi = g_offsets[u + 1] - 1
                lo > hi && continue
                u_base = (i - 1) * words
                u0 = i - 1
                u_w = (u0 >> 6) + 1
                u_b = UInt64(1) << (u0 & 63)
                su = cursor[i]
                cur_w = 0
                cur_mask = UInt64(0)
                for idx in lo:hi
                    lv = rows_local_vertex(vmap, g_targets[idx])
                    out_targets[su] = lv
                    su += 1
                    v0 = lv - 1
                    vw = (v0 >> 6) + 1
                    vb = UInt64(1) << (v0 & 63)
                    if vw == cur_w
                        cur_mask |= vb
                    else
                        cur_w != 0 && (out_bits[u_base + cur_w] |= cur_mask)
                        cur_w = vw
                        cur_mask = vb
                    end
                    if i != lv
                        sv = cursor[lv]
                        out_targets[sv] = i
                        cursor[lv] = sv + 1
                        out_bits[(lv - 1) * words + u_w] |= u_b
                    end
                end
                cur_w != 0 && (out_bits[u_base + cur_w] |= cur_mask)
                cursor[i] = su
            end
        else
            @inbounds for i in 1:sz
                u = rows_original_vertex(vmap, i)
                lo = g_offsets[u]
                hi = g_offsets[u + 1] - 1
                lo > hi && continue
                su = cursor[i]
                for idx in lo:hi
                    lv = rows_local_vertex(vmap, g_targets[idx])
                    out_targets[su] = lv
                    su += 1
                    if i != lv
                        sv = cursor[lv]
                        out_targets[sv] = i
                        cursor[lv] = sv + 1
                    end
                end
                cursor[i] = su
            end
        end
    else
        length(rows.out_weights) < total && resize!(rows.out_weights, total)
        out_weights = rows.out_weights
        g_mults = g.multiplicities
        @inbounds for i in 1:sz
            u = rows_original_vertex(vmap, i)
            for idx in g_offsets[u]:(g_offsets[u + 1] - 1)
                lv = rows_local_vertex(vmap, g_targets[idx])
                w = g_mults[idx]
                su = cursor[i]
                out_targets[su] = lv
                out_weights[su] = w
                cursor[i] = su + 1
                if i != lv
                    sv = cursor[lv]
                    out_targets[sv] = i
                    out_weights[sv] = w
                    cursor[lv] = sv + 1
                end
            end
        end
    end
    directed_rows_complete!(
        rows, cursor, fuse_bits, true; copy_in=false, known_simple=simple
    )
    return nothing
end

# Direct O(n + m) load from a single-edge-color ColoredMultigraph (distinct and sorted).
# Undirected graphs are expanded into sorted symmetric out-rows in one pass without sorting.
function directed_rows_from_multigraph!(
    rows::DirectedSparseRows, cursor::Vector{Int}, g::ColoredMultigraph{D}
)::Nothing where {D}
    n = length(g.colors)
    rows.num_vertices = n
    simple = all_unit_multiplicities(g.multiplicities)
    if !D
        directed_rows_expand_undirected!(
            rows, cursor, g, n, simple, RowsIdentityMap(), true
        )
    else
        total = @inbounds g.offsets[n + 1] - 1
        length(rows.out_targets) < total && resize!(rows.out_targets, total)
        length(rows.in_sources) < total && resize!(rows.in_sources, total)
        if !simple
            length(rows.out_weights) < total && resize!(rows.out_weights, total)
            length(rows.in_weights) < total && resize!(rows.in_weights, total)
        end
        copyto!(rows.out_offsets, 1, g.offsets, 1, n + 1)
        if total > 0
            copyto!(rows.out_targets, 1, g.targets, 1, total)
            simple || copyto!(rows.out_weights, 1, g.multiplicities, 1, total)
        end
        @inbounds for v in 1:(n + 1)
            rows.in_offsets[v] = 0
        end
        out_targets = rows.out_targets
        in_offsets = rows.in_offsets
        @inbounds for e in 1:total
            in_offsets[out_targets[e] + 1] += 1
        end
        directed_rows_complete!(rows, cursor, false, false; known_simple=simple)
    end
    return nothing
end

# Direct O(sz + m_c) load of one weak component of a single-edge-color ColoredMultigraph
# into `rows`. `comp_vertices[first_v:(first_v + sz - 1)]` lists the original vertices in
# strictly increasing order, and `local_index[u]` gives each vertex's 1..sz local index.
function directed_rows_from_component!(
    rows::DirectedSparseRows,
    cursor::Vector{Int},
    g::ColoredMultigraph{D},
    comp_vertices::Vector{Int},
    first_v::Int,
    sz::Int,
    local_index::Vector{Int},
)::Nothing where {D}
    rows.num_vertices = sz
    simple = all_unit_multiplicities(g.multiplicities)
    if !D
        directed_rows_expand_undirected!(
            rows,
            cursor,
            g,
            sz,
            simple,
            RowsComponentMap(comp_vertices, first_v, local_index),
            false,
        )
    else
        offsets = g.offsets
        targets = g.targets
        mults = g.multiplicities
        @inbounds rows.out_offsets[1] = 1
        @inbounds for v in 1:(sz + 1)
            rows.in_offsets[v] = 0
        end
        total = 0
        @inbounds for i in 1:sz
            u = comp_vertices[first_v + i - 1]
            total += offsets[u + 1] - offsets[u]
            rows.out_offsets[i + 1] = total + 1
        end
        length(rows.out_targets) < total && resize!(rows.out_targets, total)
        length(rows.in_sources) < total && resize!(rows.in_sources, total)
        if !simple
            length(rows.out_weights) < total && resize!(rows.out_weights, total)
            length(rows.in_weights) < total && resize!(rows.in_weights, total)
        end
        pos = 0
        out_targets = rows.out_targets
        out_weights = rows.out_weights
        in_offsets = rows.in_offsets
        @inbounds for i in 1:sz
            u = comp_vertices[first_v + i - 1]
            for idx in offsets[u]:(offsets[u + 1] - 1)
                lv = local_index[targets[idx]]
                pos += 1
                out_targets[pos] = lv
                simple || (out_weights[pos] = mults[idx])
                in_offsets[lv + 1] += 1
            end
        end
        directed_rows_complete!(rows, cursor, false, false; known_simple=simple)
    end
    return nothing
end

# `_write_directed_buffer!` from the sparse out-rows: the canonical image is cleared and its
# edges are scattered.
function queue_write_buffer!(
    buffer::DirectedCanonicalizationBuffer,
    rows::DirectedSparseRows,
    n::Int,
    best_inverse_mapping::Vector{Int},
    automorphism_order::Int,
    compute_inverse::Bool=true,
)::Nothing
    iszero(n) || copyto!(buffer.canonical_to_old, 1, best_inverse_mapping, 1, n)
    if compute_inverse
        @inbounds for canonical_vertex in 1:n
            buffer.old_to_canonical[best_inverse_mapping[canonical_vertex]] =
                canonical_vertex
        end
    end
    buffer.automorphism_order = automorphism_order
    buffer.num_vertices = n
    return nothing
end

@inline function queue_is_queued(scratch::DirectedQueueRefinementScratch, start::Int)::Bool
    return !iszero(@inbounds scratch.in_queue[start])
end

@inline function queue_push_singleton!(
    scratch::DirectedQueueRefinementScratch, start::Int
)::Nothing
    top = scratch.act_sing_top[] + 1
    @inbounds scratch.active_singletons[top] = start
    scratch.act_sing_top[] = top
    return nothing
end

@inline function queue_push_cell!(
    scratch::DirectedQueueRefinementScratch, start::Int
)::Nothing
    tail = scratch.act_cell_tail[] + 1
    @inbounds scratch.active_cells[tail] = start
    @inbounds scratch.in_queue[start] = 0x01
    scratch.act_cell_tail[] = tail
    return nothing
end

@inline function queue_push!(
    scratch::DirectedQueueRefinementScratch, start::Int, is_sing::Bool
)::Nothing
    if is_sing
        queue_push_singleton!(scratch, start)
    else
        queue_push_cell!(scratch, start)
    end
    return nothing
end

@inline function queue_clear!(scratch::DirectedQueueRefinementScratch, ::Int)::Nothing
    scratch.act_sing_top[] = 0
    head = scratch.act_cell_head[]
    tail = scratch.act_cell_tail[]
    if head <= tail
        in_q = scratch.in_queue
        actc = scratch.active_cells
        @inbounds for i in head:tail
            in_q[actc[i]] = 0x00
        end
    end
    scratch.act_cell_head[] = 1
    scratch.act_cell_tail[] = 0
    return nothing
end

@noinline function queue_sort_touched_cells_many!(tcells::Vector{Int}, k::Int)::Nothing
    return heapsort_range!(tcells, 1, k)
end

# Sorts `tcells[1:k]` in ascending order so stack pushes are strictly isomorphism-invariant.
@inline function queue_sort_touched_cells!(tcells::Vector{Int}, k::Int)::Nothing
    k <= 1 && return nothing
    if k == 2
        @inbounds begin
            a = tcells[1]
            b = tcells[2]
            if a > b
                tcells[1] = b
                tcells[2] = a
            end
        end
        return nothing
    end
    return queue_sort_touched_cells_many!(tcells, k)
end

@inline function queue_enqueue_2way!(
    scratch::DirectedQueueRefinementScratch,
    cstart::Int,
    mid::Int,
    cstop::Int,
    was_queued::Bool,
)::Nothing
    if was_queued
        if mid - 1 == cstart
            @inbounds scratch.in_queue[cstart] = 0x00
            queue_push_singleton!(scratch, cstart)
        end
        queue_push!(scratch, mid, mid == cstop)
    elseif mid - cstart < cstop - mid + 1
        queue_push!(scratch, cstart, mid - 1 == cstart)
    else
        queue_push!(scratch, mid, mid == cstop)
    end
    return nothing
end

# Enqueues fragments of a split cell `[start .. stop]` after `cell_end` is updated: if the
# cell was already queued, keeps `start` in `active_cells` (promoting to `active_singletons`
# if it became a singleton) and pushes every new fragment; otherwise pushes every fragment
# except `largest_start`.
@noinline function queue_enqueue_multi!(
    scratch::DirectedQueueRefinementScratch,
    start::Int,
    stop::Int,
    was_queued::Bool,
    largest_start::Int,
)::Nothing
    cend = scratch.cell_end
    p = start
    @inbounds while p <= stop
        fe = cend[p]
        if was_queued
            if p == start
                if fe == start
                    scratch.in_queue[start] = 0x00
                    queue_push_singleton!(scratch, start)
                end
            else
                queue_push!(scratch, p, fe == p)
            end
        elseif p != largest_start
            queue_push!(scratch, p, fe == p)
        end
        p = fe + 1
    end
    return nothing
end

struct QueueKeyLess
    keys::Vector{Int}
end
@inline (lt::QueueKeyLess)(a::Int, b::Int)::Bool = @inbounds lt.keys[a] < lt.keys[b]

# Sorts `lab[start:stop]` by `scratch.keys`.
function queue_sort_cell!(
    scratch::DirectedQueueRefinementScratch, start::Int, stop::Int
)::Nothing
    return heapsort_range!(scratch.lab, start, stop, QueueKeyLess(scratch.keys))
end

# Orders `lab[start:stop]` by `scratch.keys`, given `min_key < max_key`: 2-way linear
# partition when `max_key == min_key + 1`, O(k + range) counting sort when `k >= 16` and the
# key span is small, else `queue_sort_cell!`.
function queue_order_cell!(
    scratch::DirectedQueueRefinementScratch,
    start::Int,
    stop::Int,
    min_key::Int,
    max_key::Int,
)::Nothing
    lab = scratch.lab
    keys = scratch.keys
    if max_key == min_key + 1
        front = start
        @inbounds for pos in start:stop
            v = lab[pos]
            if keys[v] == min_key
                lab[pos] = lab[front]
                lab[front] = v
                front += 1
            end
        end
        return nothing
    end
    len = stop - start + 1
    span = max_key - min_key + 1
    if len >= 16 && span <= length(scratch.bucket_counts) && span <= 4 * len
        counts = scratch.bucket_counts
        buf = scratch.sort_scratch
        @inbounds for b in 1:span
            counts[b] = 0
        end
        @inbounds for pos in start:stop
            counts[keys[lab[pos]] - min_key + 1] += 1
        end
        acc = start
        @inbounds for b in 1:span
            c = counts[b]
            counts[b] = acc
            acc += c
        end
        @inbounds for pos in start:stop
            v = lab[pos]
            b = keys[v] - min_key + 1
            dst = counts[b]
            buf[dst] = v
            counts[b] = dst + 1
        end
        @inbounds for pos in start:stop
            lab[pos] = buf[pos]
        end
        return nothing
    end
    return queue_sort_cell!(scratch, start, stop)
end

const EDGE_COLOR_HASH_MASK = (Int(1) << 42) - 1
const EDGE_COLOR_COUNT_INCREMENT = Int(1) << 42
const EDGE_COLOR_COUNT_MAX = Int(0x3ffff) << 42

@inline function edge_color_hash_update(k::Int, h::Int)::Int
    hi = k & ~EDGE_COLOR_HASH_MASK
    new_hi = hi < EDGE_COLOR_COUNT_MAX ? hi + EDGE_COLOR_COUNT_INCREMENT : hi
    return new_hi | ((k + h) & EDGE_COLOR_HASH_MASK)
end

@inline function queue_accumulate_edges!(
    touched::Vector{Int},
    touched_count::Int,
    keys::Vector{Int},
    vstart::Vector{Int},
    lab::Vector{Int},
    splitter_start::Int,
    splitter_end::Int,
    offsets::Vector{Int},
    nbrs::Vector{Int},
    weights::Vector{Int},
    update_fn::F,
)::Int where {F}
    @inbounds for pos in splitter_start:splitter_end
        member = lab[pos]
        for edge in offsets[member]:(offsets[member + 1] - 1)
            u = nbrs[edge]
            iszero(vstart[u]) && continue
            k = keys[u]
            if iszero(k)
                touched_count += 1
                touched[touched_count] = u
            end
            keys[u] = update_fn(k, weights, edge)
        end
    end
    return touched_count
end

@inline queue_popcount_words_recursive(
    out_bits::Vector{UInt64}, o::Int, idx::Int, s::UInt64
)::Int = count_ones(@inbounds(out_bits[o + idx]) & s)
@inline function queue_popcount_words_recursive(
    out_bits::Vector{UInt64}, o::Int, idx::Int, s::UInt64, rest::Vararg{UInt64,M}
)::Int where {M}
    return count_ones(@inbounds(out_bits[o + idx]) & s) +
           queue_popcount_words_recursive(out_bits, o, idx + 1, rest...)
end

@inline function queue_accumulate_bits_undirected!(
    touched::Vector{Int},
    keys::Vector{Int},
    vstart::Vector{Int},
    out_bits::Vector{UInt64},
    splitter_bits::Vector{UInt64},
    n::Int,
    ::Val{W},
)::Int where {W}
    sb = ntuple(i -> @inbounds(splitter_bits[i]), Val(W))
    touched_count = 0
    @inbounds for vertex in 1:n
        iszero(vstart[vertex]) && continue
        out_key = queue_popcount_words_recursive(out_bits, (vertex - 1) * W, 1, sb...)
        iszero(out_key) && continue
        touched_count += 1
        touched[touched_count] = vertex
        keys[vertex] = out_key
    end
    return touched_count
end

struct QueueUpdateSetWeight end
@inline (::QueueUpdateSetWeight)(::Int, ws::Vector{Int}, e::Int)::Int = @inbounds ws[e]

struct QueueUpdateAddWeight end
@inline (::QueueUpdateAddWeight)(k::Int, ws::Vector{Int}, e::Int)::Int = k + @inbounds ws[e]

struct QueueUpdateAddScaledWeight
    s::Int
end
@inline (u::QueueUpdateAddScaledWeight)(k::Int, ws::Vector{Int}, e::Int)::Int =
    k + @inbounds(ws[e]) * u.s

struct QueueUpdateAddConst
    c::Int
end
@inline (u::QueueUpdateAddConst)(k::Int, ::Vector{Int}, ::Int)::Int = k + u.c

struct QueueUpdateBin2
    c1::Int
    c2::Int
end
@inline (u::QueueUpdateBin2)(k::Int, ws::Vector{Int}, e::Int)::Int =
    k + ifelse(@inbounds(ws[e]) == 1, u.c1, u.c2)

struct QueueUpdateBin3
    b::Int
    b2::Int
end
@inline function (u::QueueUpdateBin3)(k::Int, ws::Vector{Int}, e::Int)::Int
    w = @inbounds ws[e]
    return k + (w == 1 ? 1 : (w == 2 ? u.b : u.b2))
end

struct QueueUpdateBin4
    b::Int
    b2::Int
    b3::Int
end
@inline function (u::QueueUpdateBin4)(k::Int, ws::Vector{Int}, e::Int)::Int
    w = @inbounds ws[e]
    return k + (w == 1 ? 1 : (w == 2 ? u.b : (w == 3 ? u.b2 : u.b3)))
end

struct QueueUpdateHashOut end
@inline (::QueueUpdateHashOut)(k::Int, ws::Vector{Int}, e::Int)::Int =
    edge_color_hash_update(
        k,
        Int(
            splitmix64(UInt64(@inbounds(ws[e])) * UInt64(0x9e3779b97f4a7c15)) &
            UInt64(EDGE_COLOR_HASH_MASK),
        ),
    )

struct QueueUpdateHashIn end
@inline (::QueueUpdateHashIn)(k::Int, ws::Vector{Int}, e::Int)::Int =
    edge_color_hash_update(
        k,
        Int(
            splitmix64(
                (UInt64(@inbounds(ws[e])) * UInt64(0xbf58476d1ce4e5b9)) ⊻
                UInt64(0x517cc1b727220a95),
            ) & UInt64(EDGE_COLOR_HASH_MASK),
        ),
    )

# Categorical edge-colored neighbor accumulation for `rows.edge_colored == true`.
# Every touched vertex receives a strictly positive key in `1:typemax(Int)` that depends only
# on its multiset of `(direction, bundle_id)` edges to the splitter cell (100% relabeling-
# invariant): exact for singleton splitters and small `L`, and exact/saturated neighbor count
# paired with a 42-bit commutative SplitMix64 multiset sum for large `L`.
function queue_accumulate_colored!(
    scratch::DirectedQueueRefinementScratch, rows::DirectedSparseRows, splitter_start::Int
)::Int
    splitter_end = @inbounds scratch.cell_end[splitter_start]
    splitter_size = splitter_end - splitter_start + 1
    lab = scratch.lab
    vstart = scratch.vertex_start
    touched = scratch.touched
    keys = scratch.keys
    out_offsets = rows.out_offsets
    out_targets = rows.out_targets
    out_weights = rows.out_weights
    symmetric = rows.symmetric
    L = rows.max_label

    if splitter_size == 1 && (symmetric || L <= 1_000_000_000)
        tc = queue_accumulate_edges!(
            touched,
            0,
            keys,
            vstart,
            lab,
            splitter_start,
            splitter_end,
            out_offsets,
            out_targets,
            out_weights,
            QueueUpdateSetWeight(),
        )
        if !symmetric
            tc = queue_accumulate_edges!(
                touched,
                tc,
                keys,
                vstart,
                lab,
                splitter_start,
                splitter_end,
                rows.in_offsets,
                rows.in_sources,
                rows.in_weights,
                QueueUpdateAddScaledWeight(L + 1),
            )
        end
        return tc
    end

    B = splitter_size + 1
    if symmetric
        if L == 2 && B <= 2_000_000_000
            return queue_accumulate_edges!(
                touched,
                0,
                keys,
                vstart,
                lab,
                splitter_start,
                splitter_end,
                out_offsets,
                out_targets,
                out_weights,
                QueueUpdateBin2(1, B),
            )
        elseif L == 3 && B <= 1_600_000
            return queue_accumulate_edges!(
                touched,
                0,
                keys,
                vstart,
                lab,
                splitter_start,
                splitter_end,
                out_offsets,
                out_targets,
                out_weights,
                QueueUpdateBin3(B, B * B),
            )
        elseif L == 4 && B <= 46_000
            B2 = B * B
            return queue_accumulate_edges!(
                touched,
                0,
                keys,
                vstart,
                lab,
                splitter_start,
                splitter_end,
                out_offsets,
                out_targets,
                out_weights,
                QueueUpdateBin4(B, B2, B2 * B),
            )
        end
        return queue_accumulate_edges!(
            touched,
            0,
            keys,
            vstart,
            lab,
            splitter_start,
            splitter_end,
            out_offsets,
            out_targets,
            out_weights,
            QueueUpdateHashOut(),
        )
    end

    in_offsets = rows.in_offsets
    in_sources = rows.in_sources
    in_weights = rows.in_weights
    if L == 2 && B <= 46_000
        B2 = B * B
        tc = queue_accumulate_edges!(
            touched,
            0,
            keys,
            vstart,
            lab,
            splitter_start,
            splitter_end,
            out_offsets,
            out_targets,
            out_weights,
            QueueUpdateBin2(1, B),
        )
        return queue_accumulate_edges!(
            touched,
            tc,
            keys,
            vstart,
            lab,
            splitter_start,
            splitter_end,
            in_offsets,
            in_sources,
            in_weights,
            QueueUpdateBin2(B2, B2 * B),
        )
    end

    tc = queue_accumulate_edges!(
        touched,
        0,
        keys,
        vstart,
        lab,
        splitter_start,
        splitter_end,
        out_offsets,
        out_targets,
        out_weights,
        QueueUpdateHashOut(),
    )
    return queue_accumulate_edges!(
        touched,
        tc,
        keys,
        vstart,
        lab,
        splitter_start,
        splitter_end,
        in_offsets,
        in_sources,
        in_weights,
        QueueUpdateHashIn(),
    )
end

# Adds every splitter member's edges to the keys of its neighbors and lists the touched
# vertices; returns their number. `lab[splitter_start:splitter_end]` is read directly
# because `queue_accumulate!` does not mutate `lab`.
@noinline function queue_accumulate!(
    scratch::DirectedQueueRefinementScratch, rows::DirectedSparseRows, splitter_start::Int
)::Int
    rows.edge_colored && return queue_accumulate_colored!(scratch, rows, splitter_start)
    splitter_end = @inbounds scratch.cell_end[splitter_start]
    splitter_size = splitter_end - splitter_start + 1
    lab = scratch.lab
    vstart = scratch.vertex_start
    touched = scratch.touched
    keys = scratch.keys
    touched_count = 0
    symmetric = rows.symmetric
    scale = rows.key_scale
    n = rows.num_vertices
    if splitter_size == n && rows.simple
        out_offsets = rows.out_offsets
        in_offsets = rows.in_offsets
        @inbounds for vertex in 1:n
            iszero(vstart[vertex]) && continue
            out_key = out_offsets[vertex + 1] - out_offsets[vertex]
            in_key = symmetric ? 0 : in_offsets[vertex + 1] - in_offsets[vertex]
            iszero(out_key) && iszero(in_key) && continue
            touched_count += 1
            touched[touched_count] = vertex
            keys[vertex] = out_key * scale + in_key
        end
        return touched_count
    end
    words = rows.words
    bit_thresh = words <= 8 ? 8 : 6
    if rows.bits && bit_thresh * splitter_size * rows.edges_per_vertex > n * words
        ensure_row_bits!(rows)
        # A large splitter: each vertex outside the singleton cells counts its neighbors in
        # the splitter by bits. The keys are those of the edge loop below.
        splitter_bits = scratch.splitter_bits
        @inbounds for word in 1:words
            splitter_bits[word] = UInt64(0)
        end
        @inbounds for pos in splitter_start:splitter_end
            m0 = lab[pos] - 1
            splitter_bits[(m0 >> 6) + 1] |= UInt64(1) << (m0 & 63)
        end
        out_bits = rows.out_bits
        if symmetric
            if words == 5
                return queue_accumulate_bits_undirected!(
                    touched, keys, vstart, out_bits, splitter_bits, n, Val(5)
                )
            elseif words == 6
                return queue_accumulate_bits_undirected!(
                    touched, keys, vstart, out_bits, splitter_bits, n, Val(6)
                )
            elseif words == 8
                return queue_accumulate_bits_undirected!(
                    touched, keys, vstart, out_bits, splitter_bits, n, Val(8)
                )
            end
            @inbounds for vertex in 1:n
                iszero(vstart[vertex]) && continue
                offset = (vertex - 1) * words
                k1 = 0
                k2 = 0
                k3 = 0
                k4 = 0
                w = 1
                while w + 3 <= words
                    k1 += count_ones(out_bits[offset + w] & splitter_bits[w])
                    k2 += count_ones(out_bits[offset + w + 1] & splitter_bits[w + 1])
                    k3 += count_ones(out_bits[offset + w + 2] & splitter_bits[w + 2])
                    k4 += count_ones(out_bits[offset + w + 3] & splitter_bits[w + 3])
                    w += 4
                end
                out_key = (k1 + k2) + (k3 + k4)
                while w <= words
                    out_key += count_ones(out_bits[offset + w] & splitter_bits[w])
                    w += 1
                end
                iszero(out_key) && continue
                touched_count += 1
                touched[touched_count] = vertex
                keys[vertex] = out_key
            end
        else
            in_bits = rows.in_bits
            @inbounds for vertex in 1:n
                iszero(vstart[vertex]) && continue
                offset = (vertex - 1) * words
                ok1 = 0
                ok2 = 0
                ik1 = 0
                ik2 = 0
                w = 1
                while w + 1 <= words
                    sb1 = splitter_bits[w]
                    sb2 = splitter_bits[w + 1]
                    ok1 += count_ones(out_bits[offset + w] & sb1)
                    ok2 += count_ones(out_bits[offset + w + 1] & sb2)
                    ik1 += count_ones(in_bits[offset + w] & sb1)
                    ik2 += count_ones(in_bits[offset + w + 1] & sb2)
                    w += 2
                end
                out_key = ok1 + ok2
                in_key = ik1 + ik2
                if w <= words
                    sb = splitter_bits[w]
                    out_key += count_ones(out_bits[offset + w] & sb)
                    in_key += count_ones(in_bits[offset + w] & sb)
                end
                iszero(out_key) && iszero(in_key) && continue
                touched_count += 1
                touched[touched_count] = vertex
                keys[vertex] = out_key * scale + in_key
            end
        end
        return touched_count
    end
    # Members of singleton cells (`vstart[u] == 0`) cannot split and are skipped.
    out_offsets = rows.out_offsets
    out_targets = rows.out_targets
    out_weights = rows.out_weights
    if rows.simple
        touched_count = queue_accumulate_edges!(
            touched,
            0,
            keys,
            vstart,
            lab,
            splitter_start,
            splitter_end,
            out_offsets,
            out_targets,
            out_weights,
            QueueUpdateAddConst(1),
        )
        if !symmetric
            touched_count = queue_accumulate_edges!(
                touched,
                touched_count,
                keys,
                vstart,
                lab,
                splitter_start,
                splitter_end,
                rows.in_offsets,
                rows.in_sources,
                rows.in_weights,
                QueueUpdateAddConst(scale),
            )
        end
    else
        touched_count = queue_accumulate_edges!(
            touched,
            0,
            keys,
            vstart,
            lab,
            splitter_start,
            splitter_end,
            out_offsets,
            out_targets,
            out_weights,
            QueueUpdateAddWeight(),
        )
        if !symmetric
            touched_count = queue_accumulate_edges!(
                touched,
                touched_count,
                keys,
                vstart,
                lab,
                splitter_start,
                splitter_end,
                rows.in_offsets,
                rows.in_sources,
                rows.in_weights,
                QueueUpdateAddScaledWeight(scale),
            )
        end
    end
    return touched_count
end

@inline function queue_record_split!(
    scratch::DirectedQueueRefinementScratch, start::Int, mid::Int, stop::Int
)::Nothing
    top = scratch.undo_top[] + 1
    @inbounds scratch.undo_start[top] = start
    @inbounds scratch.undo_mid[top] = mid
    @inbounds scratch.undo_stop[top] = stop
    scratch.undo_top[] = top
    scratch.round_hash[] =
        (
            scratch.round_hash[] ⊻
            (((start % UInt64) << 42) ⊻ ((mid % UInt64) << 21) ⊻ (stop % UInt64))
        ) * 0x100000001b3
    return nothing
end

@inline function queue_gather_small_touched!(
    scratch::DirectedQueueRefinementScratch, touched_count::Int
)::Nothing
    lab = scratch.lab
    pos = scratch.position
    vstart = scratch.vertex_start
    cend = scratch.cell_end
    ctouched = scratch.cell_touched
    cursor = scratch.cursor
    touched_arr = scratch.touched
    @inbounds for i in 1:touched_count
        u = touched_arr[i]
        cstart = vstart[u]
        2 * ctouched[cstart] < cend[cstart] - cstart + 1 || continue
        back = cursor[cstart]
        from = pos[u]
        if from != back
            other = lab[back]
            lab[from] = other
            pos[other] = from
            lab[back] = u
            pos[u] = back
        end
        cursor[cstart] = back - 1
    end
    return nothing
end

@inline function queue_partition_untouched_front!(
    scratch::DirectedQueueRefinementScratch, cstart::Int, cstop::Int, touched_start::Int
)::Nothing
    lab = scratch.lab
    pos = scratch.position
    keys = scratch.keys
    front = cstart
    @inbounds for p in cstart:cstop
        u = lab[p]
        if iszero(keys[u])
            lab[p] = lab[front]
            lab[front] = u
            front += 1
        end
    end
    @inbounds for p in cstart:(touched_start - 1)
        pos[lab[p]] = p
    end
    return nothing
end

@inline function queue_commit_2way!(
    scratch::DirectedQueueRefinementScratch,
    cstart::Int,
    mid::Int,
    cstop::Int,
    is_root::Bool,
)::Nothing
    lab = scratch.lab
    vstart = scratch.vertex_start
    cend = scratch.cell_end
    @inbounds begin
        if mid == cstop
            vstart[lab[cstop]] = 0
        else
            for p in mid:cstop
                vstart[lab[p]] = mid
            end
        end
        mid - 1 == cstart && (vstart[lab[cstart]] = 0)
        was_queued = queue_is_queued(scratch, cstart)
        cend[cstart] = mid - 1
        cend[mid] = cstop
        is_root || queue_record_split!(scratch, cstart, mid, cstop)
        queue_enqueue_2way!(scratch, cstart, mid, cstop, was_queued)
    end
    return nothing
end

@inline function queue_commit_fragment!(
    scratch::DirectedQueueRefinementScratch,
    fs::Int,
    fe::Int,
    update_pos::Bool,
    do_hash::Bool,
    largest_start::Int,
    largest_size::Int,
)::Tuple{Int,Int}
    lab = scratch.lab
    pos = scratch.position
    vstart = scratch.vertex_start
    @inbounds begin
        if fs == fe
            v = lab[fs]
            update_pos && (pos[v] = fs)
            vstart[v] = 0
        else
            for p in fs:fe
                v = lab[p]
                update_pos && (pos[v] = p)
                vstart[v] = fs
            end
        end
        scratch.cell_end[fs] = fe
        if do_hash
            scratch.round_hash[] += splitmix64(((fs % UInt64) << 32) ⊻ (fe % UInt64))
        end
        sz = fe - fs + 1
        if sz > largest_size
            return (fs, sz)
        end
        return (largest_start, largest_size)
    end
end

@inline function queue_commit_sorted_fragments!(
    scratch::DirectedQueueRefinementScratch,
    start::Int,
    stop::Int,
    scan_start::Int,
    is_root::Bool,
    was_queued::Bool,
    largest_start::Int,
    largest_size::Int,
)::Int
    lab = scratch.lab
    pos = scratch.position
    vstart = scratch.vertex_start
    cend = scratch.cell_end
    keys = scratch.keys
    added = 0
    fragment_start = scan_start
    @inbounds for position in scan_start:stop
        vertex = lab[position]
        pos[vertex] = position
        if position > scan_start && keys[lab[position - 1]] != keys[vertex]
            fragment_start = position
            added += 1
        end
        vstart[vertex] = fragment_start
        if position == stop || keys[vertex] != keys[lab[position + 1]]
            cend[fragment_start] = position
            fragment_start == position && (vstart[vertex] = 0)
            sz = position - fragment_start + 1
            if !is_root
                scratch.round_hash[] += splitmix64(
                    ((fragment_start % UInt64) << 32) ⊻ (position % UInt64)
                )
            end
            if sz > largest_size
                largest_start = fragment_start
                largest_size = sz
            end
        end
    end
    queue_enqueue_multi!(scratch, start, stop, was_queued, largest_start)
    is_root || queue_record_split!(scratch, start, @inbounds(cend[start]) + 1, stop)
    return added
end

# Fast 2-way split when every touched vertex has key == 1.
@noinline function queue_split_all_key1!(
    scratch::DirectedQueueRefinementScratch,
    touched_count::Int,
    cell_count::Int,
    is_root::Bool,
)::Int
    lab = scratch.lab
    pos = scratch.position
    vstart = scratch.vertex_start
    cend = scratch.cell_end
    ctouched = scratch.cell_touched
    cursor = scratch.cursor
    tcells = scratch.touched_cells
    touched_arr = scratch.touched
    keys = scratch.keys
    @inbounds for i in 1:touched_count
        u = touched_arr[i]
        keys[u] = 0
        cstart = vstart[u]
        cnt = ctouched[cstart]
        cstop = cend[cstart]
        cnt == cstop - cstart + 1 && continue
        back = cursor[cstart]
        from = pos[u]
        if from != back
            other = lab[back]
            lab[from] = other
            pos[other] = from
            lab[back] = u
            pos[u] = back
        end
        cursor[cstart] = back - 1
    end
    queue_sort_touched_cells!(tcells, cell_count)
    new_cells = 0
    @inbounds for ci in 1:cell_count
        cstart = tcells[ci]
        cnt = ctouched[cstart]
        ctouched[cstart] = 0
        cstop = cend[cstart]
        cnt == cstop - cstart + 1 && continue
        queue_commit_2way!(scratch, cstart, cstop - cnt + 1, cstop, is_root)
        new_cells += 1
    end
    return new_cells
end

# The split of the touched cells on a graph of low degree.
function queue_split_touched!(
    scratch::DirectedQueueRefinementScratch, touched_count::Int, is_root::Bool
)::Int
    new_cells = 0
    # The touched members of each cell are gathered at its back, so a split sorts only them:
    # the untouched members keep the smallest key, zero, and stay one fragment in front. A
    # cell with few touched members gets them by swaps, any other by one partitioning scan.
    lab = scratch.lab
    pos = scratch.position
    vstart = scratch.vertex_start
    cend = scratch.cell_end
    ctouched = scratch.cell_touched
    cursor = scratch.cursor
    tcells = scratch.touched_cells
    keys = scratch.keys
    cell_count = 0
    @inbounds for index in 1:touched_count
        start = vstart[scratch.touched[index]]
        if iszero(ctouched[start])
            cell_count += 1
            tcells[cell_count] = start
            cursor[start] = cend[start]
        end
        ctouched[start] += 1
    end
    queue_gather_small_touched!(scratch, touched_count)

    queue_sort_touched_cells!(tcells, cell_count)
    @inbounds for cell_index in 1:cell_count
        start = tcells[cell_index]
        touched = ctouched[start]
        ctouched[start] = 0
        stop = cend[start]
        start == stop && continue
        size = stop - start + 1
        touched_start = stop - touched + 1
        if touched_start == start
            first_key = keys[lab[start]]
            min_key = first_key
            max_key = first_key
            for position in (start + 1):stop
                k = keys[lab[position]]
                k < min_key && (min_key = k)
                k > max_key && (max_key = k)
            end
            min_key == max_key && continue
        elseif 2 * touched >= size
            front = start
            min_key = typemax(Int)
            max_key = 0
            for position in start:stop
                vertex = lab[position]
                k = keys[vertex]
                if iszero(k)
                    if position != front
                        other = lab[front]
                        lab[position] = other
                        lab[front] = vertex
                    end
                    pos[vertex] = front
                    front += 1
                else
                    k < min_key && (min_key = k)
                    k > max_key && (max_key = k)
                end
            end
        else
            first_key = keys[lab[touched_start]]
            min_key = first_key
            max_key = first_key
            for position in (touched_start + 1):stop
                k = keys[lab[position]]
                k < min_key && (min_key = k)
                k > max_key && (max_key = k)
            end
        end
        if min_key == max_key
            if 2 * touched >= size
                for position in touched_start:stop
                    pos[lab[position]] = position
                end
            end
            queue_commit_2way!(scratch, start, touched_start, stop, is_root)
            new_cells += 1
            continue
        end
        if max_key == min_key + 1
            # Fast inline 2-key partition (common on BFS shells of grids, tori, hypercubes).
            mid2 = touched_start
            for p in touched_start:stop
                v = lab[p]
                if keys[v] == min_key
                    if p != mid2
                        lab[p] = lab[mid2]
                        lab[mid2] = v
                    end
                    mid2 += 1
                end
            end
            was_queued = queue_is_queued(scratch, start)
            has0 = touched_start > start
            do_hash = !is_root && has0
            largest_start = start
            largest_size = 0
            if has0
                fe = touched_start - 1
                cend[start] = fe
                fe == start && (vstart[lab[start]] = 0)
                largest_size = touched_start - start
                if do_hash
                    scratch.round_hash[] += splitmix64(
                        ((start % UInt64) << 32) ⊻ (fe % UInt64)
                    )
                end
            end
            largest_start, largest_size = queue_commit_fragment!(
                scratch, touched_start, mid2 - 1, true, do_hash, largest_start, largest_size
            )
            largest_start, largest_size = queue_commit_fragment!(
                scratch, mid2, stop, true, do_hash, largest_start, largest_size
            )
            new_cells += 1 + Int(has0)
            queue_enqueue_multi!(scratch, start, stop, was_queued, largest_start)
            is_root || queue_record_split!(scratch, start, cend[start] + 1, stop)
            continue
        end
        queue_order_cell!(scratch, touched_start, stop, min_key, max_key)

        was_queued = queue_is_queued(scratch, start)
        largest_start = start
        largest_size = 0
        if touched_start > start
            fe = touched_start - 1
            cend[start] = fe
            fe == start && (vstart[lab[start]] = 0)
            largest_size = touched_start - start
            new_cells += 1
            if !is_root
                scratch.round_hash[] += splitmix64(((start % UInt64) << 32) ⊻ (fe % UInt64))
            end
        end
        new_cells += queue_commit_sorted_fragments!(
            scratch,
            start,
            stop,
            touched_start,
            is_root,
            was_queued,
            largest_start,
            largest_size,
        )
    end
    return new_cells
end

# The split of the touched cells, each scanned whole: on graphs of higher degree this is
# cheaper than keeping positions.
function queue_split_whole!(
    scratch::DirectedQueueRefinementScratch, touched_count::Int, is_root::Bool
)::Int
    lab = scratch.lab
    pos = scratch.position
    vstart = scratch.vertex_start
    cend = scratch.cell_end
    cmarked = scratch.cell_marked
    tcells = scratch.touched_cells
    keys = scratch.keys
    new_cells = 0
    cell_count = 0
    @inbounds for index in 1:touched_count
        start = vstart[scratch.touched[index]]
        cmarked[start] && continue
        cmarked[start] = true
        cell_count += 1
        tcells[cell_count] = start
    end

    queue_sort_touched_cells!(tcells, cell_count)
    @inbounds for cell_index in 1:cell_count
        start = tcells[cell_index]
        cmarked[start] = false
        stop = cend[start]
        start == stop && continue
        # One pass moves the untouched members, key zero, to the front and finds the range
        # of the touched keys.
        touched_start = start
        smallest = typemax(Int)
        largest = 0
        for position in start:stop
            vertex = lab[position]
            key = keys[vertex]
            if iszero(key)
                lab[position] = lab[touched_start]
                lab[touched_start] = vertex
                touched_start += 1
            else
                smallest = min(smallest, key)
                largest = max(largest, key)
            end
        end
        smallest == largest && touched_start == start && continue
        if smallest == largest
            for position in start:stop
                pos[lab[position]] = position
            end
            queue_commit_2way!(scratch, start, touched_start, stop, is_root)
            new_cells += 1
            continue
        end
        queue_order_cell!(scratch, touched_start, stop, smallest, largest)
        was_queued = queue_is_queued(scratch, start)
        new_cells += queue_commit_sorted_fragments!(
            scratch, start, stop, start, is_root, was_queued, start, 0
        )
    end
    return new_cells
end

# Fast singleton splitter for simple directed graphs: every neighbor of `v` has key 1 (out),
# 2 (in), or 3 (both), partitioned in O(hits) via 3-way Dutch National Flag without sorting.
@noinline function queue_split_singleton_directed!(
    scratch::DirectedQueueRefinementScratch,
    rows::DirectedSparseRows,
    splitter_start::Int,
    is_root::Bool,
)::Int
    v = @inbounds scratch.lab[splitter_start]
    lab = scratch.lab
    pos = scratch.position
    vstart = scratch.vertex_start
    cend = scratch.cell_end
    ctouched = scratch.cell_touched
    cursor = scratch.cursor
    tcells = scratch.touched_cells
    touched = scratch.touched
    keys = scratch.keys
    out_targets = rows.out_targets
    in_sources = rows.in_sources
    cell_count = 0
    touched_count = 0
    @inbounds for edge in rows.out_offsets[v]:(rows.out_offsets[v + 1] - 1)
        u = out_targets[edge]
        cstart = vstart[u]
        iszero(cstart) && continue
        keys[u] = 1
        cnt = ctouched[cstart]
        if iszero(cnt)
            cell_count += 1
            tcells[cell_count] = cstart
            cursor[cstart] = cend[cstart]
        end
        ctouched[cstart] = cnt + 1
        touched_count += 1
        touched[touched_count] = u
    end
    has_in = false
    @inbounds for edge in rows.in_offsets[v]:(rows.in_offsets[v + 1] - 1)
        u = in_sources[edge]
        cstart = vstart[u]
        iszero(cstart) && continue
        has_in = true
        k = keys[u]
        if iszero(k)
            keys[u] = 2
            cnt = ctouched[cstart]
            if iszero(cnt)
                cell_count += 1
                tcells[cell_count] = cstart
                cursor[cstart] = cend[cstart]
            end
            ctouched[cstart] = cnt + 1
            touched_count += 1
            touched[touched_count] = u
        else
            keys[u] = 3
        end
    end
    iszero(cell_count) && return 0
    has_in || return queue_split_all_key1!(scratch, touched_count, cell_count, is_root)

    queue_gather_small_touched!(scratch, touched_count)
    queue_sort_touched_cells!(tcells, cell_count)
    new_cells = 0
    @inbounds for ci in 1:cell_count
        cstart = tcells[ci]
        cnt = ctouched[cstart]
        ctouched[cstart] = 0
        cstop = cend[cstart]
        size = cstop - cstart + 1
        touched_start = cstop - cnt + 1
        if 2 * cnt >= size && touched_start > cstart
            queue_partition_untouched_front!(scratch, cstart, cstop, touched_start)
        end
        # 3-way Dutch National Flag partition of `lab[touched_start:cstop]` by key in {1, 2, 3}.
        lo = touched_start
        idx = touched_start
        hi = cstop
        while idx <= hi
            u = lab[idx]
            k = keys[u]
            if k == 1
                if idx != lo
                    lab[idx] = lab[lo]
                    lab[lo] = u
                end
                lo += 1
                idx += 1
            elseif k == 3
                lab[idx] = lab[hi]
                lab[hi] = u
                hi -= 1
            else
                idx += 1
            end
        end
        for p in touched_start:cstop
            pos[lab[p]] = p
        end
        has0 = touched_start > cstart
        has1 = lo > touched_start
        has2 = hi >= lo
        has3 = hi < cstop
        nfrags = Int(has0) + Int(has1) + Int(has2) + Int(has3)
        nfrags <= 1 && continue
        was_queued = queue_is_queued(scratch, cstart)
        do_hash = !is_root && nfrags > 2
        largest_start = cstart
        largest_size = 0
        if has0
            fe = touched_start - 1
            cend[cstart] = fe
            fe == cstart && (vstart[lab[cstart]] = 0)
            largest_size = fe - cstart + 1
            if do_hash
                scratch.round_hash[] += splitmix64(
                    ((cstart % UInt64) << 32) ⊻ (fe % UInt64)
                )
            end
        end
        if has1
            largest_start, largest_size = queue_commit_fragment!(
                scratch, touched_start, lo - 1, false, do_hash, largest_start, largest_size
            )
        end
        if has2
            largest_start, largest_size = queue_commit_fragment!(
                scratch, lo, hi, false, do_hash, largest_start, largest_size
            )
        end
        if has3
            largest_start, largest_size = queue_commit_fragment!(
                scratch, hi + 1, cstop, false, do_hash, largest_start, largest_size
            )
        end
        new_cells += nfrags - 1
        queue_enqueue_multi!(scratch, cstart, cstop, was_queued, largest_start)
        is_root || queue_record_split!(scratch, cstart, cend[cstart] + 1, cstop)
    end
    @inbounds for i in 1:touched_count
        keys[touched[i]] = 0
    end
    return new_cells
end

# Fast pair (size-2) splitter for simple symmetric graphs: every neighbor of `{v1, v2}` has
# key 1 unless both hit the same vertex (key 2). When all hits have key 1, splits in O(hits)
# via `position` without sorting.
@noinline function queue_split_pair_undirected!(
    scratch::DirectedQueueRefinementScratch,
    rows::DirectedSparseRows,
    splitter_start::Int,
    is_root::Bool,
)::Int
    v1 = @inbounds scratch.lab[splitter_start]
    v2 = @inbounds scratch.lab[splitter_start + 1]
    lab = scratch.lab
    pos = scratch.position
    vstart = scratch.vertex_start
    cend = scratch.cell_end
    ctouched = scratch.cell_touched
    cursor = scratch.cursor
    tcells = scratch.touched_cells
    touched_arr = scratch.touched
    keys = scratch.keys
    out_targets = rows.out_targets
    cell_count = 0
    touched_count = 0
    @inbounds for edge in rows.out_offsets[v1]:(rows.out_offsets[v1 + 1] - 1)
        u = out_targets[edge]
        cstart = vstart[u]
        iszero(cstart) && continue
        keys[u] = 1
        cnt = ctouched[cstart]
        if iszero(cnt)
            cell_count += 1
            tcells[cell_count] = cstart
            cursor[cstart] = cend[cstart]
        end
        ctouched[cstart] = cnt + 1
        touched_count += 1
        touched_arr[touched_count] = u
    end
    has_two = false
    @inbounds for edge in rows.out_offsets[v2]:(rows.out_offsets[v2 + 1] - 1)
        u = out_targets[edge]
        cstart = vstart[u]
        iszero(cstart) && continue
        if iszero(keys[u])
            keys[u] = 1
            cnt = ctouched[cstart]
            if iszero(cnt)
                cell_count += 1
                tcells[cell_count] = cstart
                cursor[cstart] = cend[cstart]
            end
            ctouched[cstart] = cnt + 1
            touched_count += 1
            touched_arr[touched_count] = u
        else
            keys[u] = 2
            has_two = true
        end
    end
    iszero(cell_count) && return 0
    has_two || return queue_split_all_key1!(scratch, touched_count, cell_count, is_root)

    # Every touched vertex has key 1 or 2; move touched vertices to back of each cell
    # and partition 1s before 2s directly without clearing or recounting `cell_touched`.
    queue_gather_small_touched!(scratch, touched_count)
    queue_sort_touched_cells!(tcells, cell_count)
    new_cells = 0
    @inbounds for ci in 1:cell_count
        cstart = tcells[ci]
        touched = ctouched[cstart]
        ctouched[cstart] = 0
        cstop = cend[cstart]
        cstart == cstop && continue
        size = cstop - cstart + 1
        touched_start = cstop - touched + 1
        if 2 * touched >= size && touched_start > cstart
            queue_partition_untouched_front!(scratch, cstart, cstop, touched_start)
        end
        # Partition `lab[touched_start:cstop]` into key==1 before key==2.
        mid2 = touched_start
        for p in touched_start:cstop
            u = lab[p]
            if keys[u] == 1
                if p != mid2
                    lab[p] = lab[mid2]
                    lab[mid2] = u
                end
                mid2 += 1
            end
        end
        if touched_start == cstart && (mid2 == cstart || mid2 > cstop)
            continue
        end
        for p in touched_start:cstop
            pos[lab[p]] = p
        end
        has0 = touched_start > cstart
        has1 = mid2 > touched_start
        has2 = mid2 <= cstop
        nfrags = Int(has0) + Int(has1) + Int(has2)
        was_queued = queue_is_queued(scratch, cstart)
        do_hash = !is_root && nfrags > 2
        largest_start = cstart
        largest_size = 0
        if has0
            fe = touched_start - 1
            cend[cstart] = fe
            fe == cstart && (vstart[lab[cstart]] = 0)
            largest_size = touched_start - cstart
            if do_hash
                scratch.round_hash[] += splitmix64(
                    ((cstart % UInt64) << 32) ⊻ (fe % UInt64)
                )
            end
        end
        if has1
            largest_start, largest_size = queue_commit_fragment!(
                scratch,
                touched_start,
                mid2 - 1,
                false,
                do_hash,
                largest_start,
                largest_size,
            )
        end
        if has2
            largest_start, largest_size = queue_commit_fragment!(
                scratch, mid2, cstop, false, do_hash, largest_start, largest_size
            )
        end
        new_cells += nfrags - 1
        queue_enqueue_multi!(scratch, cstart, cstop, was_queued, largest_start)
        is_root || queue_record_split!(scratch, cstart, cend[cstart] + 1, cstop)
    end
    @inbounds for i in 1:touched_count
        keys[touched_arr[i]] = 0
    end
    return new_cells
end

# Splits every cell that the splitter cell starting at `splitter_start` distinguishes. A
# member's key is its total edge multiplicity to the splitter, then from it; a split cell
# becomes its key classes in ascending key order. A split cell that was queued queues all its
# fragments, any other all but its first largest. Returns the change in the number of cells.
@noinline function queue_split_general!(
    scratch::DirectedQueueRefinementScratch,
    rows::DirectedSparseRows,
    splitter_start::Int,
    is_root::Bool,
)::Int
    touched_count = queue_accumulate!(scratch, rows, splitter_start)
    new_cells = if 2 * touched_count <= rows.num_vertices
        queue_split_touched!(scratch, touched_count, is_root)
    else
        queue_split_whole!(scratch, touched_count, is_root)
    end
    @inbounds for index in 1:touched_count
        vertex = scratch.touched[index]
        scratch.keys[vertex] = 0
    end
    return new_cells
end

const BLUEPRINT_MAX_STEPS = 16384

@inline function blueprint_record!(
    ss::DirectedSchreierSimsScratch, enc::Int, cells::Int
)::Bool
    len = ss.bp_len + 1
    len > BLUEPRINT_MAX_STEPS && return false
    if len > length(ss.bp_splitter)
        new_cap = min(BLUEPRINT_MAX_STEPS, max(len, 256, 2 * length(ss.bp_splitter)))
        resize!(ss.bp_splitter, new_cap)
        resize!(ss.bp_cells_after, new_cap)
    end
    @inbounds ss.bp_splitter[len] = enc
    @inbounds ss.bp_cells_after[len] = cells
    ss.bp_len = len
    return true
end

@noinline function queue_trace_step!(
    cur_trace::Matrix{UInt64},
    first_trace::Matrix{UInt64},
    best_trace::Matrix{UInt64},
    depth::Int,
    cells::Int,
    trace::UInt64,
    step_idx::Int,
    use_trace::Bool,
    first_len::Int,
    eq_first::Bool,
    vs_best::Int,
)::Tuple{Int,Bool,Int,Bool}
    step_idx < TRACE_MAX_STEPS - 1 || return (step_idx, eq_first, vs_best, false)
    step_idx += 1
    step_sig =
        (UInt64(1) << 63) | ((min(cells, (1 << 21) - 1) % UInt64) << 42) |
        (trace & ((UInt64(1) << 42) - UInt64(1)))
    @inbounds cur_trace[step_idx, depth] = step_sig
    if use_trace
        if eq_first &&
            (step_idx > first_len || @inbounds(first_trace[step_idx, depth]) != step_sig)
            eq_first = false
        end
        if iszero(vs_best)
            bt = @inbounds best_trace[step_idx, depth]
            if step_sig != bt
                vs_best = step_sig > bt ? -1 : 1
            end
        end
        if !eq_first && vs_best > 0
            return (step_idx, eq_first, vs_best, true)
        end
    end
    return (step_idx, eq_first, vs_best, false)
end

@inline function ensure_schreier_sims!(
    workspace::DirectedCanonicalizationWorkspace
)::DirectedSchreierSimsScratch
    if isempty(workspace.schreier_sims)
        s = DirectedSchreierSimsScratch()
        push!(workspace.schreier_sims, s)
        return s
    end
    return @inbounds workspace.schreier_sims[1]
end

@inline function queue_gather_undirected_singleton!(
    lab::Vector{Int},
    pos::Vector{Int},
    vstart::Vector{Int},
    cend::Vector{Int},
    ctouched::Vector{Int},
    tcells::Vector{Int},
    out_offsets::Vector{Int},
    out_targets::Vector{Int},
    v::Int,
)::Tuple{Int,Int}
    cell_count = 0
    first_cstart = 0
    @inbounds for edge in out_offsets[v]:(out_offsets[v + 1] - 1)
        u = out_targets[edge]
        cstart = vstart[u]
        iszero(cstart) && continue
        cstop = cend[cstart]
        cnt = ctouched[cstart]
        if iszero(cnt)
            if iszero(cell_count)
                first_cstart = cstart
                cell_count = 1
            else
                cell_count == 1 && (tcells[1] = first_cstart)
                cell_count += 1
                tcells[cell_count] = cstart
            end
        end
        back = cstop - cnt
        from = pos[u]
        if from != back
            other = lab[back]
            lab[from] = other
            pos[other] = from
            lab[back] = u
            pos[u] = back
        end
        ctouched[cstart] = cnt + 1
    end
    return (cell_count, first_cstart)
end

@inline function queue_apply_undirected_cell!(
    lab::Vector{Int},
    vstart::Vector{Int},
    cend::Vector{Int},
    ctouched::Vector{Int},
    ustart::Vector{Int},
    umid::Vector{Int},
    ustop::Vector{Int},
    acts::Vector{Int},
    actc::Vector{Int},
    in_q::Vector{UInt8},
    cstart::Int,
    is_root::Bool,
    utop::Int,
    ns::Int,
    tail::Int,
    rhash::UInt64,
    ::Val{ENQUEUE},
)::Tuple{Bool,Int,Int,Int,UInt64} where {ENQUEUE}
    @inbounds begin
        cnt = ctouched[cstart]
        ctouched[cstart] = 0
        cstop = cend[cstart]
        cnt == cstop - cstart + 1 && return (false, utop, ns, tail, rhash)
        mid = cstop - cnt + 1
        if cnt == 1
            vstart[lab[cstop]] = 0
        else
            for p in mid:cstop
                vstart[lab[p]] = mid
            end
        end
        mid - 1 == cstart && (vstart[lab[cstart]] = 0)
        was_queued = ENQUEUE ? !iszero(in_q[cstart]) : false
        cend[cstart] = mid - 1
        cend[mid] = cstop
        if !is_root
            utop += 1
            ustart[utop] = cstart
            umid[utop] = mid
            ustop[utop] = cstop
            rhash =
                (
                    rhash ⊻ ((cstart % UInt64) << 42) ⊻ ((mid % UInt64) << 21) ⊻
                    (cstop % UInt64)
                ) * 0x100000001b3
        end
        if ENQUEUE
            if was_queued
                if mid - 1 == cstart
                    in_q[cstart] = 0x00
                    ns += 1
                    acts[ns] = cstart
                end
                if mid == cstop
                    ns += 1
                    acts[ns] = mid
                else
                    tail += 1
                    actc[tail] = mid
                    in_q[mid] = 0x01
                end
            elseif mid - cstart < cnt
                if mid - 1 == cstart
                    ns += 1
                    acts[ns] = cstart
                else
                    tail += 1
                    actc[tail] = cstart
                    in_q[cstart] = 0x01
                end
            else
                if mid == cstop
                    ns += 1
                    acts[ns] = mid
                else
                    tail += 1
                    actc[tail] = mid
                    in_q[mid] = 0x01
                end
            end
        end
        return (true, utop, ns, tail, rhash)
    end
end

@inline function queue_individualize!(
    scratch::DirectedQueueRefinementScratch,
    target_start::Int,
    chosen::Int,
    n::Int,
    init_queue::Bool,
)::Nothing
    @inbounds begin
        stop = scratch.cell_end[target_start]
        other = scratch.position[chosen]
        last_v = scratch.lab[stop]
        scratch.lab[other] = last_v
        scratch.lab[stop] = chosen
        scratch.position[last_v] = other
        scratch.position[chosen] = stop
        queue_record_split!(scratch, target_start, stop, stop)
        scratch.cell_end[target_start] = stop - 1
        scratch.cell_end[stop] = stop
        scratch.vertex_start[chosen] = 0
        stop - 1 == target_start && (scratch.vertex_start[scratch.lab[target_start]] = 0)
        if init_queue
            queue_clear!(scratch, n)
            scratch.active_singletons[1] = stop
            scratch.act_sing_top[] = 1
        end
    end
    return nothing
end

# Runs the 2-queue equitable refinement loop with runtime `is_root`, `do_trace`, and `do_bp`
# flags (single specialization for low compile latency). For simple symmetric graphs, the
# singleton splitter is inlined directly into the drain loop so all scratch array pointers
# and stack/undo counters stay in registers.
@noinline function queue_drain_simple_undirected!(
    workspace::DirectedCanonicalizationWorkspace,
    scratch::DirectedQueueRefinementScratch,
    rows::DirectedSparseRows,
    n::Int,
    cells::Int,
    depth::Int,
    is_root::Bool,
    do_trace::Bool,
    do_bp::Bool,
    ss::DirectedSchreierSimsScratch,
    probe_vs_best::Bool,
)::Tuple{Int,UInt64,Int,Bool,Int,Bool,Bool}
    trace = UInt64(0xcbf29ce484222325)
    use_trace = do_trace && (workspace.has_best || probe_vs_best)
    find_canon = do_trace && workspace.find_canonical
    eq_first = use_trace && !probe_vs_best && @inbounds workspace.equal_first[depth - 1]
    vs_best = if probe_vs_best
        0
    elseif use_trace && find_canon
        @inbounds workspace.versus_best[depth - 1]
    else
        1
    end
    first_len =
        use_trace && !probe_vs_best ? (@inbounds workspace.first_trace_len[depth]) : 0
    cur_trace = workspace.cur_trace
    first_trace = workspace.first_trace
    best_trace = workspace.best_trace
    step_idx = 0
    aborted = false
    bp_ok = do_bp
    acts = scratch.active_singletons
    actc = scratch.active_cells
    in_q = scratch.in_queue
    cend = scratch.cell_end
    lab = scratch.lab
    pos = scratch.position
    vstart = scratch.vertex_start
    ctouched = scratch.cell_touched
    tcells = scratch.touched_cells
    out_offsets = rows.out_offsets
    out_targets = rows.out_targets
    ustart = scratch.undo_start
    umid = scratch.undo_mid
    ustop = scratch.undo_stop
    ns = scratch.act_sing_top[]
    tail = scratch.act_cell_tail[]
    head = scratch.act_cell_head[]
    utop = scratch.undo_top[]
    @inbounds while cells < n
        if ns > 0
            start = acts[ns]
            ns -= 1
            cell_count, first_cstart = queue_gather_undirected_singleton!(
                lab,
                pos,
                vstart,
                cend,
                ctouched,
                tcells,
                out_offsets,
                out_targets,
                lab[start],
            )
            iszero(cell_count) && continue
            delta = 0
            rhash = UInt64(0)
            if cell_count == 1
                did, utop, ns, tail, rhash = queue_apply_undirected_cell!(
                    lab,
                    vstart,
                    cend,
                    ctouched,
                    ustart,
                    umid,
                    ustop,
                    acts,
                    actc,
                    in_q,
                    first_cstart,
                    is_root,
                    utop,
                    ns,
                    tail,
                    rhash,
                    Val(true),
                )
                delta = Int(did)
            else
                queue_sort_touched_cells!(tcells, cell_count)
                for ci in 1:cell_count
                    did, utop, ns, tail, rhash = queue_apply_undirected_cell!(
                        lab,
                        vstart,
                        cend,
                        ctouched,
                        ustart,
                        umid,
                        ustop,
                        acts,
                        actc,
                        in_q,
                        tcells[ci],
                        is_root,
                        utop,
                        ns,
                        tail,
                        rhash,
                        Val(true),
                    )
                    delta += Int(did)
                end
            end
            cells += delta
            if !is_root && delta > 0
                trace = (trace ⊻ rhash ⊻ (start % UInt64)) * 0x100000001b3
                if do_bp && bp_ok
                    bp_ok = blueprint_record!(ss, start, cells)
                end
                if do_trace
                    step_idx, eq_first, vs_best, aborted = queue_trace_step!(
                        cur_trace,
                        first_trace,
                        best_trace,
                        depth,
                        cells,
                        trace,
                        step_idx,
                        use_trace,
                        first_len,
                        eq_first,
                        vs_best,
                    )
                    aborted && break
                end
            end
        else
            head > tail && break
            start = actc[head]
            head += 1
            in_q[start] == 0x01 || continue
            in_q[start] = 0x00
            scratch.act_sing_top[] = ns
            scratch.act_cell_head[] = head
            scratch.act_cell_tail[] = tail
            is_root || (scratch.undo_top[]=utop; scratch.round_hash[]=UInt64(0))
            stop = cend[start]
            delta = if stop == start + 1
                queue_split_pair_undirected!(scratch, rows, start, is_root)
            else
                queue_split_general!(scratch, rows, start, is_root)
            end
            ns = scratch.act_sing_top[]
            tail = scratch.act_cell_tail[]
            is_root || (utop = scratch.undo_top[])
            cells += delta
            if !is_root && delta > 0
                trace = (trace ⊻ scratch.round_hash[] ⊻ (start % UInt64)) * 0x100000001b3
                if do_bp && bp_ok
                    bp_ok = blueprint_record!(ss, -start, cells)
                end
                if do_trace
                    step_idx, eq_first, vs_best, aborted = queue_trace_step!(
                        cur_trace,
                        first_trace,
                        best_trace,
                        depth,
                        cells,
                        trace,
                        step_idx,
                        use_trace,
                        first_len,
                        eq_first,
                        vs_best,
                    )
                    aborted && break
                end
            end
        end
    end
    scratch.act_sing_top[] = ns
    scratch.act_cell_head[] = head
    scratch.act_cell_tail[] = tail
    is_root || (scratch.undo_top[] = utop)
    if do_trace && aborted
        queue_clear!(scratch, n)
    end
    return (cells, trace, step_idx, eq_first, vs_best, aborted, bp_ok)
end

@noinline function queue_drain_general!(
    workspace::DirectedCanonicalizationWorkspace,
    scratch::DirectedQueueRefinementScratch,
    rows::DirectedSparseRows,
    n::Int,
    cells::Int,
    depth::Int,
    is_root::Bool,
    do_trace::Bool,
    do_bp::Bool,
    ss::DirectedSchreierSimsScratch,
    probe_vs_best::Bool,
)::Tuple{Int,UInt64,Int,Bool,Int,Bool,Bool}
    trace = UInt64(0xcbf29ce484222325)
    use_trace = do_trace && (workspace.has_best || probe_vs_best)
    find_canon = do_trace && workspace.find_canonical
    eq_first = use_trace && !probe_vs_best && @inbounds workspace.equal_first[depth - 1]
    vs_best = if probe_vs_best
        0
    elseif use_trace && find_canon
        @inbounds workspace.versus_best[depth - 1]
    else
        1
    end
    first_len =
        use_trace && !probe_vs_best ? (@inbounds workspace.first_trace_len[depth]) : 0
    cur_trace = workspace.cur_trace
    first_trace = workspace.first_trace
    best_trace = workspace.best_trace
    step_idx = 0
    aborted = false
    bp_ok = do_bp
    acts = scratch.active_singletons
    actc = scratch.active_cells
    in_q = scratch.in_queue
    simple = rows.simple
    @inbounds while cells < n
        ns = scratch.act_sing_top[]
        if ns > 0
            start = acts[ns]
            scratch.act_sing_top[] = ns - 1
            is_root || (scratch.round_hash[] = UInt64(0))
            delta = if simple
                queue_split_singleton_directed!(scratch, rows, start, is_root)
            else
                queue_split_general!(scratch, rows, start, is_root)
            end
            cells += delta
            if !is_root && delta > 0
                trace = (trace ⊻ scratch.round_hash[] ⊻ (start % UInt64)) * 0x100000001b3
                if do_bp && bp_ok
                    bp_ok = blueprint_record!(ss, start, cells)
                end
                if do_trace
                    step_idx, eq_first, vs_best, aborted = queue_trace_step!(
                        cur_trace,
                        first_trace,
                        best_trace,
                        depth,
                        cells,
                        trace,
                        step_idx,
                        use_trace,
                        first_len,
                        eq_first,
                        vs_best,
                    )
                    aborted && break
                end
            end
        else
            head = scratch.act_cell_head[]
            head > scratch.act_cell_tail[] && break
            start = actc[head]
            scratch.act_cell_head[] = head + 1
            in_q[start] == 0x01 || continue
            in_q[start] = 0x00
            is_root || (scratch.round_hash[] = UInt64(0))
            delta = queue_split_general!(scratch, rows, start, is_root)
            cells += delta
            if !is_root && delta > 0
                trace = (trace ⊻ scratch.round_hash[] ⊻ (start % UInt64)) * 0x100000001b3
                if do_bp && bp_ok
                    bp_ok = blueprint_record!(ss, -start, cells)
                end
                if do_trace
                    step_idx, eq_first, vs_best, aborted = queue_trace_step!(
                        cur_trace,
                        first_trace,
                        best_trace,
                        depth,
                        cells,
                        trace,
                        step_idx,
                        use_trace,
                        first_len,
                        eq_first,
                        vs_best,
                    )
                    aborted && break
                end
            end
        end
    end
    if do_trace && aborted
        queue_clear!(scratch, n)
    end
    return (cells, trace, step_idx, eq_first, vs_best, aborted, bp_ok)
end

function queue_drain!(
    workspace::DirectedCanonicalizationWorkspace,
    scratch::DirectedQueueRefinementScratch,
    rows::DirectedSparseRows,
    n::Int,
    cells::Int,
    depth::Int,
    is_root::Bool,
    do_trace::Bool,
    do_bp::Bool,
    ss::DirectedSchreierSimsScratch,
    probe_vs_best::Bool=false,
)::Tuple{Int,UInt64,Int,Bool,Int,Bool,Bool}
    if rows.simple && rows.symmetric
        return queue_drain_simple_undirected!(
            workspace,
            scratch,
            rows,
            n,
            cells,
            depth,
            is_root,
            do_trace,
            do_bp,
            ss,
            probe_vs_best,
        )
    end
    return queue_drain_general!(
        workspace,
        scratch,
        rows,
        n,
        cells,
        depth,
        is_root,
        do_trace,
        do_bp,
        ss,
        probe_vs_best,
    )
end

# Replays the first-path splitter blueprint for `depth` during a Schreier-Sims walk without
# active-queue push/pop bookkeeping, aborting immediately on any `cells` mismatch.
function queue_replay_blueprint!(
    workspace::DirectedCanonicalizationWorkspace,
    scratch::DirectedQueueRefinementScratch,
    rows::DirectedSparseRows,
    ss::DirectedSchreierSimsScratch,
    n::Int,
    depth::Int,
    target_start::Int,
)::Tuple{Int,Bool}
    @inbounds scratch.undo_mark[depth] = scratch.undo_top[]
    @inbounds scratch.cells_stack[depth] = scratch.num_cells[]
    queue_individualize!(
        scratch, target_start, @inbounds(workspace.current_path[depth - 1]), n, false
    )
    cells = scratch.num_cells[] + 1
    trace = UInt64(0xcbf29ce484222325)
    bp_lo = @inbounds ss.bp_level_off[depth] + 1
    bp_hi = @inbounds ss.bp_level_off[depth + 1]
    bp_splitter = ss.bp_splitter
    bp_cells = ss.bp_cells_after
    lab = scratch.lab
    pos = scratch.position
    vstart = scratch.vertex_start
    cend = scratch.cell_end
    ctouched = scratch.cell_touched
    tcells = scratch.touched_cells
    out_offsets = rows.out_offsets
    out_targets = rows.out_targets
    ustart = scratch.undo_start
    umid = scratch.undo_mid
    ustop = scratch.undo_stop
    acts = scratch.active_singletons
    actc = scratch.active_cells
    in_q = scratch.in_queue
    utop = scratch.undo_top[]
    simple = rows.simple
    symmetric = rows.symmetric
    dirty_queue = false
    mismatch = false

    @inbounds for k in bp_lo:bp_hi
        enc = bp_splitter[k]
        exp_cells = bp_cells[k]
        if enc > 0
            start = enc
            if !iszero(vstart[lab[start]])
                mismatch = true
                break
            end
            if simple && symmetric
                cell_count, first_cstart = queue_gather_undirected_singleton!(
                    lab,
                    pos,
                    vstart,
                    cend,
                    ctouched,
                    tcells,
                    out_offsets,
                    out_targets,
                    lab[start],
                )
                if iszero(cell_count)
                    mismatch = true
                    break
                end
                delta = 0
                rhash = UInt64(0)
                if cell_count == 1
                    did, utop, _, _, rhash = queue_apply_undirected_cell!(
                        lab,
                        vstart,
                        cend,
                        ctouched,
                        ustart,
                        umid,
                        ustop,
                        acts,
                        actc,
                        in_q,
                        first_cstart,
                        false,
                        utop,
                        0,
                        0,
                        rhash,
                        Val(false),
                    )
                    if !did
                        mismatch = true
                        break
                    end
                    delta = 1
                else
                    queue_sort_touched_cells!(tcells, cell_count)
                    for ci in 1:cell_count
                        did, utop, _, _, rhash = queue_apply_undirected_cell!(
                            lab,
                            vstart,
                            cend,
                            ctouched,
                            ustart,
                            umid,
                            ustop,
                            acts,
                            actc,
                            in_q,
                            tcells[ci],
                            false,
                            utop,
                            0,
                            0,
                            rhash,
                            Val(false),
                        )
                        delta += Int(did)
                    end
                end
                cells += delta
                if delta > 0
                    trace = (trace ⊻ rhash ⊻ (start % UInt64)) * 0x100000001b3
                end
            else
                if !dirty_queue
                    queue_clear!(scratch, n)
                    dirty_queue = true
                end
                scratch.undo_top[] = utop
                scratch.round_hash[] = UInt64(0)
                delta = if simple
                    queue_split_singleton_directed!(scratch, rows, start, false)
                else
                    queue_split_general!(scratch, rows, start, false)
                end
                utop = scratch.undo_top[]
                cells += delta
                if delta > 0
                    trace =
                        (trace ⊻ scratch.round_hash[] ⊻ (start % UInt64)) * 0x100000001b3
                end
            end
        else
            start = -enc
            if vstart[lab[start]] != start
                mismatch = true
                break
            end
            if !dirty_queue
                queue_clear!(scratch, n)
                dirty_queue = true
            end
            scratch.undo_top[] = utop
            scratch.round_hash[] = UInt64(0)
            stop_c = cend[start]
            delta = if simple && symmetric && stop_c == start + 1
                queue_split_pair_undirected!(scratch, rows, start, false)
            else
                queue_split_general!(scratch, rows, start, false)
            end
            utop = scratch.undo_top[]
            cells += delta
            if delta > 0
                trace = (trace ⊻ scratch.round_hash[] ⊻ (start % UInt64)) * 0x100000001b3
            end
        end
        if cells != exp_cells
            mismatch = true
            break
        end
    end

    scratch.undo_top[] = utop
    scratch.num_cells[] = cells
    dirty_queue && queue_clear!(scratch, n)
    workspace.refinement_rounds += 1
    if mismatch
        return (~(@inbounds workspace.first_codes[depth]), false)
    end
    code_h = (trace ⊻ (cells % UInt64)) * 0x100000001b3
    code_c = min(cells, (1 << 21) - 1) % UInt64
    code_u = (code_c << 42) | (code_h & ((UInt64(1) << 42) - UInt64(1)))
    code = reinterpret(Int, code_u)
    scratch.code[] = code
    return (code, cells == n)
end

# Refines the ordered partition in `scratch` in place to an equitable one with a splitter
# queue. At `depth == 1`, initializes from `workspace.root_colors`; at `depth > 1`,
# individualizes `workspace.current_path[depth - 1]` inside the parent's target cell
# starting at `target_start` and logs every split for O(splits) backtracking.
function queue_refine!(
    workspace::DirectedCanonicalizationWorkspace,
    scratch::DirectedQueueRefinementScratch,
    rows::DirectedSparseRows,
    n::Int,
    depth::Int,
    target_start::Int,
    compute_target::Bool=true,
    record_trace::Bool=compute_target,
    probe_vs_best::Bool=false,
)::Nothing
    scratch.comp_count[] = 0
    if iszero(n)
        scratch.target[] = 0
        scratch.code[] = 0
        return nothing
    end
    is_root = depth == 1
    skip_queue = false
    if is_root || iszero(target_start)
        root_colors = workspace.root_colors
        num_colors = 0
        @inbounds for vertex in 1:n
            color = root_colors[vertex]
            color > num_colors && (num_colors = color)
        end
        queue_clear!(scratch, n)
        scratch.undo_top[] = 0
        lab = scratch.lab
        pos = scratch.position
        vstart = scratch.vertex_start
        cend = scratch.cell_end
        if num_colors == 1 && rows.simple && rows.symmetric && n > 1
            out_offsets = rows.out_offsets
            min_deg = @inbounds out_offsets[2] - out_offsets[1]
            max_deg = min_deg
            @inbounds for v in 2:n
                d = out_offsets[v + 1] - out_offsets[v]
                d < min_deg && (min_deg = d)
                d > max_deg && (max_deg = d)
            end
            if min_deg == max_deg
                @inbounds for v in 1:n
                    lab[v] = v
                    pos[v] = v
                    vstart[v] = 1
                end
                @inbounds cend[1] = n
                cells = 1
                skip_queue = true
            else
                # Fused counting sort by vertex degree directly into `lab[1:n]`, omitting
                # degree-0 vertices (no edges) and the largest positive-degree cell.
                span = max_deg - min_deg + 1
                bcounts = scratch.bucket_counts
                @inbounds for b in 1:span
                    bcounts[b] = 0
                end
                @inbounds for v in 1:n
                    bcounts[out_offsets[v + 1] - out_offsets[v] - min_deg + 1] += 1
                end
                cells = 0
                acc = 1
                largest_start = 0
                largest_size = 0
                @inbounds for b in 1:span
                    c = bcounts[b]
                    iszero(c) && continue
                    cells += 1
                    cend[acc] = acc + c - 1
                    bcounts[b] = acc
                    if !(b == 1 && iszero(min_deg)) && c > largest_size
                        largest_start = acc
                        largest_size = c
                    end
                    acc += c
                end
                @inbounds for v in 1:n
                    b = out_offsets[v + 1] - out_offsets[v] - min_deg + 1
                    p = bcounts[b]
                    bcounts[b] = p + 1
                    lab[p] = v
                    pos[v] = p
                end
                p = 1
                skip_zero = iszero(min_deg)
                @inbounds while p <= n
                    stop = cend[p]
                    if p == stop
                        vstart[lab[p]] = 0
                    else
                        for idx in p:stop
                            vstart[lab[idx]] = p
                        end
                    end
                    if !(skip_zero && p == 1) && p != largest_start
                        queue_push!(scratch, p, p == stop)
                    end
                    p = stop + 1
                end
            end
        else
            counts = workspace.cell_counts
            @inbounds for color in 1:num_colors
                counts[color] = 0
            end
            @inbounds for vertex in 1:n
                counts[root_colors[vertex]] += 1
            end
            position = 1
            @inbounds for color in 1:num_colors
                scratch.splitter[color] = position
                scratch.cursor[color] = position
                cend[position] = position + counts[color] - 1
                position += counts[color]
            end
            @inbounds for vertex in 1:n
                color = root_colors[vertex]
                cstart = scratch.splitter[color]
                vstart[vertex] = counts[color] == 1 ? 0 : cstart
                pos_v = scratch.cursor[color]
                lab[pos_v] = vertex
                pos[vertex] = pos_v
                scratch.cursor[color] = pos_v + 1
            end
            cells = num_colors
            if num_colors == 1 && rows.simple && n > 1
                d0_out = @inbounds rows.out_offsets[2] - rows.out_offsets[1]
                d0_in = @inbounds rows.in_offsets[2] - rows.in_offsets[1]
                regular = true
                @inbounds for v in 2:n
                    if rows.out_offsets[v + 1] - rows.out_offsets[v] != d0_out ||
                        rows.in_offsets[v + 1] - rows.in_offsets[v] != d0_in
                        regular = false
                        break
                    end
                end
                skip_queue = regular
            end
            if !skip_queue
                @inbounds for color in 1:num_colors
                    cstart = scratch.splitter[color]
                    queue_push!(scratch, cstart, cend[cstart] == cstart)
                end
            end
        end
    else
        @inbounds scratch.undo_mark[depth] = scratch.undo_top[]
        @inbounds scratch.cells_stack[depth] = scratch.num_cells[]
        queue_individualize!(
            scratch, target_start, @inbounds(workspace.current_path[depth - 1]), n, true
        )
        cells = scratch.num_cells[] + 1
    end
    trace = UInt64(0xcbf29ce484222325)
    do_trace = record_trace && 2 <= depth <= TRACE_MAX_DEPTH && !iszero(target_start)
    do_bp = compute_target && !workspace.has_best && !is_root && !iszero(target_start)
    step_idx = 0
    eq_first =
        do_trace &&
        !probe_vs_best &&
        workspace.has_best &&
        @inbounds workspace.equal_first[depth - 1]
    vs_best = if probe_vs_best
        0
    elseif do_trace && workspace.has_best && workspace.find_canonical
        @inbounds workspace.versus_best[depth - 1]
    else
        1
    end
    aborted = false
    if !skip_queue
        ss = ensure_schreier_sims!(workspace)
        bp_start = 0
        if !is_root && do_bp
            depth == 2 && (ss.bp_len = 0)
            if length(ss.bp_level_off) < depth + 1
                old_len = length(ss.bp_active)
                new_cap = max(depth + 1, 64, 2 * length(ss.bp_level_off))
                resize!(ss.bp_level_off, new_cap)
                resize!(ss.bp_active, new_cap)
                fill!(view(ss.bp_active, (old_len + 1):new_cap), false)
            end
            bp_start = ss.bp_len
            @inbounds ss.bp_level_off[depth] = bp_start
            @inbounds ss.bp_active[depth] = false
        end
        cells, trace, step_idx, eq_first, vs_best, aborted, bp_ok = queue_drain!(
            workspace,
            scratch,
            rows,
            n,
            cells,
            depth,
            is_root,
            !is_root && do_trace,
            !is_root && do_bp,
            ss,
            !is_root && !do_bp && do_trace && probe_vs_best,
        )
        if !is_root && do_bp && bp_ok && ss.bp_len > bp_start
            @inbounds ss.bp_level_off[depth + 1] = ss.bp_len
            @inbounds ss.bp_active[depth] = true
        end
    end
    if aborted
        workspace.trace_active = true
        workspace.trace_aborted = true
        scratch.target[] = 0
        workspace.refinement_rounds += 1
        return nothing
    end
    scratch.num_cells[] = cells
    code_h = (trace ⊻ (cells % UInt64)) * 0x100000001b3
    code_c = min(cells, (1 << 21) - 1) % UInt64
    code_u = (code_c << 42) | (code_h & ((UInt64(1) << 42) - UInt64(1)))
    scratch.code[] = reinterpret(Int, code_u)
    if do_trace
        step_idx += 1
        @inbounds workspace.cur_trace[step_idx, depth] = code_u
        @inbounds workspace.cur_trace_len[depth] = step_idx
        if workspace.has_best || probe_vs_best
            first_len = probe_vs_best ? 0 : (@inbounds workspace.first_trace_len[depth])
            if eq_first && (
                step_idx != first_len ||
                @inbounds(workspace.first_trace[step_idx, depth]) != code_u
            )
                eq_first = false
            end
            if iszero(vs_best)
                bt = @inbounds workspace.best_trace[step_idx, depth]
                if code_u != bt
                    vs_best = code_u > bt ? -1 : 1
                end
            end
            if !eq_first && vs_best > 0
                workspace.trace_active = true
                workspace.trace_aborted = true
                scratch.target[] = 0
                workspace.refinement_rounds += 1
                return nothing
            end
        end
        workspace.trace_active = true
        workspace.trace_aborted = false
        workspace.trace_eq_first = eq_first
        workspace.trace_vs_best = vs_best
    end

    if cells == n || !compute_target
        scratch.target[] = 0
    else
        target = 0
        target_size = typemax(Int)
        ns_count = 0
        pos = 1
        ns_cells = scratch.touched_cells
        cend = scratch.cell_end
        @inbounds while pos <= n
            stop = cend[pos]
            size = stop - pos + 1
            if size > 1
                ns_count += 1
                ns_cells[ns_count] = pos
                if size < target_size
                    target = pos
                    target_size = size
                end
            end
            pos = stop + 1
        end
        if target != 0 &&
            depth <= 100 &&
            ns_count > 1 &&
            (
                rows.simple || (
                    rows.edge_colored &&
                    (rows.symmetric ? rows.max_label <= 4 : rows.max_label <= 2)
                )
            )
            target, num_comps = queue_best_cell_and_components!(
                scratch, rows, ns_cells, ns_count
            )
            if num_comps >= 2
                scratch.comp_count[] = num_comps
                scratch.comp_ns_count[] = ns_count
                copyto!(scratch.comp_ns_cells, 1, ns_cells, 1, ns_count)
            end
        end
        scratch.target[] = target
    end
    workspace.refinement_rounds += 1
    return nothing
end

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

struct DirectedQueueRefine
    scratch::DirectedQueueRefinementScratch
    rows::DirectedSparseRows
end

directed_node_codes(::DirectedQueueRefine)::Bool = true
@inline directed_supports_walks(::DirectedQueueRefine)::Bool = true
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
    return directed_sparse_automorphism(refine, workspace, graph, 0, reference)
end

@inline function directed_leaf_inverse!(
    refine::DirectedQueueRefine, workspace::DirectedCanonicalizationWorkspace, n::Int, ::Int
)::Nothing
    iszero(n) || copyto!(workspace.inverse_mapping, 1, refine.scratch.lab, 1, n)
    return nothing
end

@inline function directed_prepare_child!(
    ::DirectedQueueRefine,
    ::DirectedCanonicalizationWorkspace,
    ::Int,
    ::Int,
    ::Int,
    ::Int,
    ::Int,
)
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

function directed_node_code(
    refine::DirectedQueueRefine, ::DirectedCanonicalizationWorkspace, ::G, ::Int
)::Int where {G}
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

@inline function directed_bit(bits::Vector{UInt64}, row::Int, words::Int, vertex::Int)::Bool
    @inbounds return !iszero(
        bits[(row - 1) * words + ((vertex - 1) >> 6) + 1] &
        (UInt64(1) << ((vertex - 1) & 63)),
    )
end

# Exact twins on a graph with neighbor bits: outside `left` and `right` their rows of bits
# agree, and the four entries between them match under the swap.
function directed_bit_twins(rows::DirectedSparseRows, left::Int, right::Int)::Bool
    ensure_row_bits!(rows)
    words = rows.words
    directed_bit(rows.out_bits, left, words, left) ==
    directed_bit(rows.out_bits, right, words, right) || return false
    directed_bit(rows.out_bits, left, words, right) ==
    directed_bit(rows.out_bits, right, words, left) || return false
    left_word = ((left - 1) >> 6) + 1
    right_word = ((right - 1) >> 6) + 1
    left_bit = UInt64(1) << ((left - 1) & 63)
    right_bit = UInt64(1) << ((right - 1) & 63)
    left_offset = (left - 1) * words
    right_offset = (right - 1) * words
    symmetric = rows.symmetric
    @inbounds for word in 1:words
        mask = ~(
            (word == left_word ? left_bit : UInt64(0)) |
            (word == right_word ? right_bit : UInt64(0))
        )
        rows.out_bits[left_offset + word] & mask ==
        rows.out_bits[right_offset + word] & mask || return false
        symmetric ||
            rows.in_bits[left_offset + word] & mask ==
            rows.in_bits[right_offset + word] & mask ||
            return false
    end
    return true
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

@inline function directed_target(
    refine::DirectedQueueRefine, ::DirectedCanonicalizationWorkspace, ::G, ::Int
)::Int where {G}
    return refine.scratch.target[]
end

# Whether the map from the current leaf (`scratch.lab`) to `reference` is an automorphism,
# which holds exactly when their images are equal: each row's image row is scattered and checked.
function directed_sparse_automorphism(
    refine::DirectedQueueRefine,
    ::DirectedCanonicalizationWorkspace,
    graph::G,
    ::Int,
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

# `_compare_directed_inverse_mappings` from the sparse rows: canonical row by canonical row,
# both leaves' rows are scattered and the first differing column decides.
function directed_leaf_compare(
    refine::DirectedQueueRefine,
    workspace::DirectedCanonicalizationWorkspace,
    graph::G,
    depth::Int,
    reference::Vector{Int},
)::Int where {G}
    directed_sparse_automorphism(refine, workspace, graph, depth, reference) && return 0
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

# `_directed_workspace_exact_twins` from the sparse rows: `left` and `right` are exact twins
# exactly when swapping them is an automorphism.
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

function directed_twins(
    refine::DirectedQueueRefine, graph::G, left::Int, right::Int
)::Bool where {G}
    rows = refine.rows
    rows.bits && return directed_bit_twins(rows, left, right)
    row = refine.scratch.row_current
    left_out = rows.out_offsets[left]:(rows.out_offsets[left + 1] - 1)
    right_out = rows.out_offsets[right]:(rows.out_offsets[right + 1] - 1)
    length(left_out) == length(right_out) || return false
    simple = rows.simple
    @inbounds for edge in right_out
        row[rows.out_targets[edge]] = simple ? 1 : rows.out_weights[edge]
    end
    twins = true
    @inbounds for edge in left_out
        target = rows.out_targets[edge]
        swapped = if target == left
            right
        elseif target == right
            left
        else
            target
        end
        if row[swapped] != (simple ? 1 : rows.out_weights[edge])
            twins = false
            break
        end
    end
    @inbounds for edge in right_out
        row[rows.out_targets[edge]] = 0
    end
    twins || return false
    rows.symmetric && return true
    # Columns from the other vertices: the weights into `left` and into `right` agree.
    left_in = rows.in_offsets[left]:(rows.in_offsets[left + 1] - 1)
    right_in = rows.in_offsets[right]:(rows.in_offsets[right + 1] - 1)
    outside = 0
    @inbounds for edge in right_in
        source = rows.in_sources[edge]
        (source == left || source == right) && continue
        row[source] = simple ? 1 : rows.in_weights[edge]
        outside += 1
    end
    @inbounds for edge in left_in
        source = rows.in_sources[edge]
        (source == left || source == right) && continue
        if row[source] != (simple ? 1 : rows.in_weights[edge])
            twins = false
            break
        end
        outside -= 1
    end
    @inbounds for edge in right_in
        row[rows.in_sources[edge]] = 0
    end
    return twins && iszero(outside)
end

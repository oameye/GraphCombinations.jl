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
    # Every vertex has at most `num_vertices / 16` edges in and out: splits then handle only
    # the touched members of a cell.
    low_degree::Bool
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
    out_bits::Vector{UInt64}
    in_bits::Vector{UInt64}
end

function DirectedSparseRows(capacity::Integer, edge_capacity::Integer)
    n = Int(capacity)
    m = Int(edge_capacity)
    return DirectedSparseRows(
        0,
        ones(Int, n + 1),
        zeros(Int, m),
        zeros(Int, m),
        ones(Int, n + 1),
        zeros(Int, m),
        zeros(Int, m),
        true,
        true,
        true,
        false,
        false,
        0,
        0,
        0,
        1,
        UInt64[],
        UInt64[],
    )
end

@inline function _ensure_row_bits!(rows::DirectedSparseRows)::Nothing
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

"""
Scratch for `_canonicalize_directed_queue!` on graphs with at most `capacity` vertices: sparse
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
    # Bit `start` is set when the cell starting at `start` is queued, and in `queued_singletons`
    # too when that cell is a singleton. For `n <= 4096`, bit `w` of each summary word marks
    # whether word `w` is nonzero so `_directed_queue_first` runs in O(1).
    queued::Vector{UInt64}
    queued_singletons::Vector{UInt64}
    queued_summary::Base.RefValue{UInt64}
    queued_singletons_summary::Base.RefValue{UInt64}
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
    # Packed multi-word refinement scratch (lazily allocated for simple graphs <= 256).
    packed128::Vector{Packed128RefinementScratch}
    packed256::Vector{Packed256RefinementScratch}
end

function DirectedQueueRefinementScratch(capacity::Integer)
    n = Int(capacity)
    n >= 0 || throw(ArgumentError("capacity must be non-negative."))
    # The rows serve only dense input; their edge storage grows when that first needs it.
    return DirectedQueueRefinementScratch(
        DirectedSparseRows(n, 0),
        zeros(Int, n),
        zeros(Int, max(n, 1)),
        zeros(Int, max(n, 1)),
        zeros(Int, max(n, 1)),
        zeros(Int, n + 2),
        zeros(Int, n + 2),
        Ref(0),
        Ref(0),
        zeros(Int, n),
        zeros(Int, n),
        zeros(Int, n),
        zeros(UInt64, cld(n, 64)),
        zeros(UInt64, cld(n, 64)),
        Ref(UInt64(0)),
        Ref(UInt64(0)),
        zeros(Int, n),
        zeros(Int, n),
        zeros(Int, n),
        zeros(Int, n),
        zeros(Int, n),
        zeros(Int, n),
        zeros(Bool, n),
        zeros(Int, n),
        zeros(Int, max(n + 1, 256)),
        zeros(UInt64, cld(n, 64)),
        zeros(Int, n),
        zeros(Int, n),
        zeros(Int, n),
        Ref(0),
        Ref(0),
        Ref(UInt64(0)),
        Packed128RefinementScratch[],
        Packed256RefinementScratch[],
    )
end

# Sparse rows of `graph`: the out-rows from a scan of the multiplicity matrix, then the in-rows.
function _directed_queue_prepare!(
    rows::DirectedSparseRows, cursor::Vector{Int}, graph::DirectedGCGraph
)::Nothing
    n = graph.num_vertices
    multiplicities = graph.multiplicities
    if length(rows.out_targets) < n * n
        for edges in (rows.out_targets, rows.out_weights, rows.in_sources, rows.in_weights)
            resize!(edges, n * n)
        end
    end
    rows.num_vertices = n
    @inbounds for vertex in 1:(n + 1)
        rows.in_offsets[vertex] = 0
    end
    count = 0
    words = cld(n, 64)
    needed_bits = n * words
    length(rows.out_bits) < needed_bits && resize!(rows.out_bits, needed_bits)
    @inbounds for source in 1:n
        rows.out_offsets[source] = count + 1
        offset = (source - 1) * n
        # A vectorized pass marks the nonzero targets of each block of 64; the set bits are
        # then visited in order.
        for block in 0:64:(n - 1)
            mask = UInt64(0)
            @simd for k in 1:min(64, n - block)
                mask |= UInt64(!iszero(multiplicities[offset + block + k])) << (k - 1)
            end
            # The mask is also the block's word of out-neighbor bits.
            rows.out_bits[(source - 1) * words + (block >> 6) + 1] = mask
            while !iszero(mask)
                target = block + trailing_zeros(mask) + 1
                count += 1
                rows.out_targets[count] = target
                rows.out_weights[count] = multiplicities[offset + target]
                rows.in_offsets[target + 1] += 1
                mask &= mask - UInt64(1)
            end
        end
    end
    @inbounds rows.out_offsets[n + 1] = count + 1
    # A symmetric matrix has its out-rows as in-rows: one lookup per edge decides it.
    symmetric = true
    @inbounds for source in 1:n
        for edge in rows.out_offsets[source]:(rows.out_offsets[source + 1] - 1)
            target = rows.out_targets[edge]
            if multiplicities[(target - 1) * n + source] != rows.out_weights[edge]
                symmetric = false
                break
            end
        end
        symmetric || break
    end
    _directed_rows_complete!(rows, cursor, true, symmetric)
    return nothing
end

# The in-rows and the symmetry flag of `rows`, whose out-rows are set and whose
# `in_offsets[target + 1]` hold the in-degrees.
function _directed_rows_complete!(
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
    want_bits = rows.edges_per_vertex > words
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
        @inbounds rows.in_offsets[1] = 1
        @inbounds for vertex in 1:n
            rows.in_offsets[vertex + 1] += rows.in_offsets[vertex]
            cursor[vertex] = rows.in_offsets[vertex]
        end
        if known_simple
            out_offsets = rows.out_offsets
            out_targets = rows.out_targets
            in_sources = rows.in_sources
            @inbounds for source in 1:n
                for edge in out_offsets[source]:(out_offsets[source + 1] - 1)
                    target = out_targets[edge]
                    slot = cursor[target]
                    in_sources[slot] = source
                    cursor[target] = slot + 1
                end
            end
        else
            @inbounds for source in 1:n
                for edge in rows.out_offsets[source]:(rows.out_offsets[source + 1] - 1)
                    target = rows.out_targets[edge]
                    slot = cursor[target]
                    weight = rows.out_weights[edge]
                    rows.in_sources[slot] = source
                    rows.in_weights[slot] = weight
                    cursor[target] = slot + 1
                    simple &= weight == 1
                end
            end
        end
        # Both row sets are sorted, so they are equal exactly when the matrix is symmetric.
        symmetric = true
        @inbounds for index in 1:(n + 1)
            if rows.out_offsets[index] != rows.in_offsets[index]
                symmetric = false
                break
            end
        end
        if symmetric
            if simple
                @inbounds for edge in 1:count
                    if rows.out_targets[edge] != rows.in_sources[edge]
                        symmetric = false
                        break
                    end
                end
            else
                @inbounds for edge in 1:count
                    if rows.out_targets[edge] != rows.in_sources[edge] ||
                        rows.out_weights[edge] != rows.in_weights[edge]
                        symmetric = false
                        break
                    end
                end
            end
        end
        rows.symmetric = symmetric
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
    rows.max_out_degree = max_out_degree
    rows.low_degree = 16 * max_degree <= n
    rows.bits = want_bits && simple
    rows.bits_ready = rows.bits && out_bits_ready && rows.symmetric
    return nothing
end

@inline function _all_unit_multiplicities(mults::Vector{Int})::Bool
    @inbounds for i in eachindex(mults)
        mults[i] == 1 || return false
    end
    return true
end

# Direct O(n + m) load from a single-edge-color ColoredMultigraph (distinct and sorted).
# Undirected graphs are expanded into sorted symmetric out-rows in one pass without sorting.
function _directed_rows_from_multigraph!(
    rows::DirectedSparseRows, cursor::Vector{Int}, g::ColoredMultigraph{D}
)::Nothing where {D}
    n = length(g.colors)
    rows.num_vertices = n
    simple = _all_unit_multiplicities(g.multiplicities)
    if !D
        # Count total degree of each vertex (undirected edges stored once with u <= v).
        out_offsets = rows.out_offsets
        @inbounds for v in 1:(n + 1)
            out_offsets[v] = 0
        end
        g_offsets = g.offsets
        g_targets = g.targets
        @inbounds for u in 1:n
            for idx in g_offsets[u]:(g_offsets[u + 1] - 1)
                v = g_targets[idx]
                out_offsets[u + 1] += 1
                u != v && (out_offsets[v + 1] += 1)
            end
        end
        @inbounds out_offsets[1] = 1
        @inbounds for v in 1:n
            out_offsets[v + 1] += out_offsets[v]
            cursor[v] = out_offsets[v]
        end
        total = @inbounds out_offsets[n + 1] - 1
        length(rows.out_targets) < total && resize!(rows.out_targets, total)
        out_targets = rows.out_targets
        # Iterating u = 1..n with sorted targets v >= u appends neighbors of every vertex
        # in strictly increasing order: all u' < w first, optional loop w, then v' > w.
        if simple
            words = cld(n, 64)
            fuse_bits = cld(total, n) > words
            if fuse_bits
                needed_bits = n * words
                length(rows.out_bits) < needed_bits && resize!(rows.out_bits, needed_bits)
                out_bits = rows.out_bits
                fill!(view(out_bits, 1:needed_bits), UInt64(0))
                @inbounds for u in 1:n
                    u_base = (u - 1) * words
                    u0 = u - 1
                    u_w = (u0 >> 6) + 1
                    u_b = UInt64(1) << (u0 & 63)
                    for idx in g_offsets[u]:(g_offsets[u + 1] - 1)
                        v = g_targets[idx]
                        su = cursor[u]
                        out_targets[su] = v
                        cursor[u] = su + 1
                        v0 = v - 1
                        out_bits[u_base + (v0 >> 6) + 1] |= UInt64(1) << (v0 & 63)
                        if u != v
                            sv = cursor[v]
                            out_targets[sv] = u
                            cursor[v] = sv + 1
                            out_bits[(v - 1) * words + u_w] |= u_b
                        end
                    end
                end
            else
                @inbounds for u in 1:n
                    for idx in g_offsets[u]:(g_offsets[u + 1] - 1)
                        v = g_targets[idx]
                        su = cursor[u]
                        out_targets[su] = v
                        cursor[u] = su + 1
                        if u != v
                            sv = cursor[v]
                            out_targets[sv] = u
                            cursor[v] = sv + 1
                        end
                    end
                end
            end
            _directed_rows_complete!(
                rows, cursor, fuse_bits, true; copy_in=false, known_simple=true
            )
        else
            length(rows.out_weights) < total && resize!(rows.out_weights, total)
            out_weights = rows.out_weights
            g_mults = g.multiplicities
            @inbounds for u in 1:n
                for idx in g_offsets[u]:(g_offsets[u + 1] - 1)
                    v = g_targets[idx]
                    w = g_mults[idx]
                    su = cursor[u]
                    out_targets[su] = v
                    out_weights[su] = w
                    cursor[u] = su + 1
                    if u != v
                        sv = cursor[v]
                        out_targets[sv] = u
                        out_weights[sv] = w
                        cursor[v] = sv + 1
                    end
                end
            end
            _directed_rows_complete!(
                rows, cursor, false, true; copy_in=false, known_simple=false
            )
        end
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
        _directed_rows_complete!(rows, cursor, false, false; known_simple=simple)
    end
    return nothing
end

# Direct O(sz + m_c) load of one weak component of a single-edge-color ColoredMultigraph
# into `rows`. `comp_vertices[first_v:(first_v + sz - 1)]` lists the original vertices in
# strictly increasing order, and `local_index[u]` gives each vertex's 1..sz local index.
function _directed_rows_from_component!(
    rows::DirectedSparseRows,
    cursor::Vector{Int},
    g::ColoredMultigraph{D},
    comp_vertices::Vector{Int},
    first_v::Int,
    sz::Int,
    local_index::Vector{Int},
)::Nothing where {D}
    rows.num_vertices = sz
    offsets = g.offsets
    targets = g.targets
    mults = g.multiplicities
    simple = _all_unit_multiplicities(mults)
    if !D
        out_offsets = rows.out_offsets
        @inbounds for v in 1:(sz + 1)
            out_offsets[v] = 0
        end
        @inbounds for i in 1:sz
            u = comp_vertices[first_v + i - 1]
            for idx in offsets[u]:(offsets[u + 1] - 1)
                lv = local_index[targets[idx]]
                out_offsets[i + 1] += 1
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
        # `comp_vertices` is sorted in increasing order, so local indices preserve order.
        if simple
            @inbounds for i in 1:sz
                u = comp_vertices[first_v + i - 1]
                for idx in offsets[u]:(offsets[u + 1] - 1)
                    lv = local_index[targets[idx]]
                    su = cursor[i]
                    out_targets[su] = lv
                    cursor[i] = su + 1
                    if i != lv
                        sv = cursor[lv]
                        out_targets[sv] = i
                        cursor[lv] = sv + 1
                    end
                end
            end
        else
            length(rows.out_weights) < total && resize!(rows.out_weights, total)
            out_weights = rows.out_weights
            @inbounds for i in 1:sz
                u = comp_vertices[first_v + i - 1]
                for idx in offsets[u]:(offsets[u + 1] - 1)
                    lv = local_index[targets[idx]]
                    w = mults[idx]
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
        _directed_rows_complete!(
            rows, cursor, false, true; copy_in=false, known_simple=simple
        )
    else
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
        in_offsets = rows.in_offsets
        if simple
            @inbounds for i in 1:sz
                u = comp_vertices[first_v + i - 1]
                for idx in offsets[u]:(offsets[u + 1] - 1)
                    lv = local_index[targets[idx]]
                    pos += 1
                    out_targets[pos] = lv
                    in_offsets[lv + 1] += 1
                end
            end
        else
            out_weights = rows.out_weights
            @inbounds for i in 1:sz
                u = comp_vertices[first_v + i - 1]
                for idx in offsets[u]:(offsets[u + 1] - 1)
                    lv = local_index[targets[idx]]
                    pos += 1
                    out_targets[pos] = lv
                    out_weights[pos] = mults[idx]
                    in_offsets[lv + 1] += 1
                end
            end
        end
        _directed_rows_complete!(rows, cursor, false, false; known_simple=simple)
    end
    return nothing
end

# `_write_directed_buffer!` from the sparse out-rows: the canonical image is cleared and its
# edges are scattered.
function _directed_queue_write_buffer!(
    buffer::DirectedCanonicalizationBuffer,
    rows::DirectedSparseRows,
    n::Int,
    best_inverse_mapping::Vector{Int},
    automorphism_order::Int,
)::Nothing
    iszero(n) || copyto!(buffer.canonical_to_old, 1, best_inverse_mapping, 1, n)
    @inbounds for canonical_vertex in 1:n
        buffer.old_to_canonical[best_inverse_mapping[canonical_vertex]] = canonical_vertex
    end
    multiplicities = buffer.canonical_multiplicities
    if !isempty(multiplicities)
        fill!(view(multiplicities, 1:(n * n)), 0)
        simple = rows.simple
        @inbounds for source in 1:n
            offset = (buffer.old_to_canonical[source] - 1) * n
            for edge in rows.out_offsets[source]:(rows.out_offsets[source + 1] - 1)
                canonical_target = buffer.old_to_canonical[rows.out_targets[edge]]
                multiplicities[offset + canonical_target] =
                    simple ? 1 : rows.out_weights[edge]
            end
        end
    end
    buffer.automorphism_order = automorphism_order
    buffer.num_vertices = n
    return nothing
end

@inline function _directed_queue_key_less(
    scratch::DirectedQueueRefinementScratch, left::Int, right::Int
)::Bool
    @inbounds return scratch.keys[left] < scratch.keys[right]
end

@inline function _directed_queue_key_equal(
    scratch::DirectedQueueRefinementScratch, left::Int, right::Int
)::Bool
    @inbounds return scratch.keys[left] == scratch.keys[right]
end

@inline function _directed_queue_is_queued(
    scratch::DirectedQueueRefinementScratch, start::Int
)::Bool
    @inbounds return !iszero(
        scratch.queued[((start - 1) >> 6) + 1] & (UInt64(1) << ((start - 1) & 63))
    )
end

@inline function _directed_queue_set_queued!(
    scratch::DirectedQueueRefinementScratch, start::Int, value::Bool
)::Nothing
    word = ((start - 1) >> 6) + 1
    bit = UInt64(1) << ((start - 1) & 63)
    @inbounds if value
        scratch.queued[word] |= bit
        word <= 64 && (scratch.queued_summary[] |= UInt64(1) << (word - 1))
        if scratch.cell_end[start] == start
            scratch.queued_singletons[word] |= bit
            word <= 64 && (scratch.queued_singletons_summary[] |= UInt64(1) << (word - 1))
        end
    else
        q = scratch.queued[word] & ~bit
        scratch.queued[word] = q
        if word <= 64 && iszero(q)
            scratch.queued_summary[] &= ~(UInt64(1) << (word - 1))
        end
        s = scratch.queued_singletons[word] & ~bit
        scratch.queued_singletons[word] = s
        if word <= 64 && iszero(s)
            scratch.queued_singletons_summary[] &= ~(UInt64(1) << (word - 1))
        end
    end
    return nothing
end

# Pops and returns the lowest queued singleton start, else the lowest queued cell start,
# or 0.
@inline function _directed_queue_pop!(scratch::DirectedQueueRefinementScratch, n::Int)::Int
    if n <= 4096
        ss = scratch.queued_singletons_summary[]
        if !iszero(ss)
            word = trailing_zeros(ss) + 1
            @inbounds begin
                s = scratch.queued_singletons[word]
                bit = s & -s
                ns = s ⊻ bit
                scratch.queued_singletons[word] = ns
                if iszero(ns)
                    scratch.queued_singletons_summary[] = ss ⊻ (UInt64(1) << (word - 1))
                end
                q = scratch.queued[word] & ~bit
                scratch.queued[word] = q
                iszero(q) && (scratch.queued_summary[] &= ~(UInt64(1) << (word - 1)))
            end
            return ((word - 1) << 6) + trailing_zeros(bit) + 1
        end
        qs = scratch.queued_summary[]
        if !iszero(qs)
            word = trailing_zeros(qs) + 1
            @inbounds begin
                q = scratch.queued[word]
                bit = q & -q
                nq = q ⊻ bit
                scratch.queued[word] = nq
                iszero(nq) && (scratch.queued_summary[] = qs ⊻ (UInt64(1) << (word - 1)))
            end
            return ((word - 1) << 6) + trailing_zeros(bit) + 1
        end
        return 0
    end
    words = cld(n, 64)
    @inbounds for word in 1:words
        s = scratch.queued_singletons[word]
        if !iszero(s)
            bit = s & -s
            scratch.queued_singletons[word] = s ⊻ bit
            scratch.queued[word] &= ~bit
            return ((word - 1) << 6) + trailing_zeros(bit) + 1
        end
    end
    @inbounds for word in 1:words
        q = scratch.queued[word]
        if !iszero(q)
            bit = q & -q
            scratch.queued[word] = q ⊻ bit
            return ((word - 1) << 6) + trailing_zeros(bit) + 1
        end
    end
    return 0
end

# Sorts `lab[start:stop]` by key: insertion sort for up to 32 members, else sorted runs of 16
# merged bottom-up through `sort_scratch`.
function _directed_queue_sort_cell!(
    scratch::DirectedQueueRefinementScratch, start::Int, stop::Int
)::Nothing
    lab = scratch.lab
    run = stop - start < 32 ? 32 : 16
    @inbounds for run_start in start:run:stop
        for position in (run_start + 1):min(stop, run_start + run - 1)
            vertex = lab[position]
            previous = position - 1
            while previous >= run_start &&
                  _directed_queue_key_less(scratch, vertex, lab[previous])
                lab[previous + 1] = lab[previous]
                previous -= 1
            end
            lab[previous + 1] = vertex
        end
    end
    buffer = scratch.sort_scratch
    src = lab
    dst = buffer
    width = run
    @inbounds while width <= stop - start
        left = start
        while left <= stop
            middle = min(left + width - 1, stop)
            right_end = min(left + 2 * width - 1, stop)
            if middle == right_end
                for index in left:right_end
                    dst[index] = src[index]
                end
            else
                i = left
                j = middle + 1
                out = left
                while i <= middle && j <= right_end
                    if _directed_queue_key_less(scratch, src[j], src[i])
                        dst[out] = src[j]
                        j += 1
                    else
                        dst[out] = src[i]
                        i += 1
                    end
                    out += 1
                end
                while i <= middle
                    dst[out] = src[i]
                    i += 1
                    out += 1
                end
                while j <= right_end
                    dst[out] = src[j]
                    j += 1
                    out += 1
                end
            end
            left += 2 * width
        end
        src, dst = dst, src
        width *= 2
    end
    if src !== lab
        @inbounds for index in start:stop
            lab[index] = src[index]
        end
    end
    return nothing
end

# Orders `lab[start:stop]` by `scratch.keys`, given `min_key < max_key`: 2-way linear
# partition when `max_key == min_key + 1`, O(k + range) counting sort when `k >= 16` and the
# key span is small, else `_directed_queue_sort_cell!`.
function _directed_queue_order_cell!(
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
    return _directed_queue_sort_cell!(scratch, start, stop)
end

# Adds every splitter member's edges to the keys of its neighbors and lists the touched
# vertices; returns their number.
@inline function _directed_queue_accumulate!(
    scratch::DirectedQueueRefinementScratch, rows::DirectedSparseRows, splitter_start::Int
)::Int
    splitter_end = @inbounds scratch.cell_end[splitter_start]
    splitter_size = splitter_end - splitter_start + 1
    @inbounds for index in 1:splitter_size
        scratch.splitter[index] = scratch.lab[splitter_start + index - 1]
    end
    touched_count = 0
    symmetric = rows.symmetric
    scale = rows.key_scale
    n = rows.num_vertices
    if splitter_size == n && rows.simple
        @inbounds for vertex in 1:n
            start = scratch.vertex_start[vertex]
            scratch.cell_end[start] == start && continue
            out_key = rows.out_offsets[vertex + 1] - rows.out_offsets[vertex]
            in_key = symmetric ? 0 : rows.in_offsets[vertex + 1] - rows.in_offsets[vertex]
            iszero(out_key) && iszero(in_key) && continue
            touched_count += 1
            scratch.touched[touched_count] = vertex
            scratch.keys[vertex] = out_key * scale + in_key
        end
        return touched_count
    end
    words = rows.words
    if rows.bits && 4 * splitter_size * rows.edges_per_vertex > n * words
        _ensure_row_bits!(rows)
        # A large splitter: each vertex outside the singleton cells counts its neighbors in
        # the splitter by bits. The keys are those of the edge loop below.
        splitter_bits = scratch.splitter_bits
        @inbounds for word in 1:words
            splitter_bits[word] = UInt64(0)
        end
        @inbounds for index in 1:splitter_size
            member = scratch.splitter[index]
            splitter_bits[((member - 1) >> 6) + 1] |= UInt64(1) << ((member - 1) & 63)
        end
        vstart = scratch.vertex_start
        cend = scratch.cell_end
        out_bits = rows.out_bits
        touched = scratch.touched
        keys = scratch.keys
        if symmetric
            @inbounds for vertex in 1:n
                start = vstart[vertex]
                cend[start] == start && continue
                offset = (vertex - 1) * words
                out_key = 0
                for word in 1:words
                    out_key += count_ones(out_bits[offset + word] & splitter_bits[word])
                end
                iszero(out_key) && continue
                touched_count += 1
                touched[touched_count] = vertex
                keys[vertex] = out_key
            end
        else
            in_bits = rows.in_bits
            @inbounds for vertex in 1:n
                start = vstart[vertex]
                cend[start] == start && continue
                offset = (vertex - 1) * words
                out_key = 0
                in_key = 0
                for word in 1:words
                    sb = splitter_bits[word]
                    out_key += count_ones(out_bits[offset + word] & sb)
                    in_key += count_ones(in_bits[offset + word] & sb)
                end
                iszero(out_key) && iszero(in_key) && continue
                touched_count += 1
                touched[touched_count] = vertex
                keys[vertex] = out_key * scale + in_key
            end
        end
        return touched_count
    end
    # Members of singleton cells cannot split and are skipped.
    out_offsets = rows.out_offsets
    out_targets = rows.out_targets
    vstart = scratch.vertex_start
    cend = scratch.cell_end
    keys = scratch.keys
    touched = scratch.touched
    splitter = scratch.splitter
    if symmetric && rows.simple
        @inbounds for index in 1:splitter_size
            member = splitter[index]
            for edge in out_offsets[member]:(out_offsets[member + 1] - 1)
                target = out_targets[edge]
                start = vstart[target]
                cend[start] == start && continue
                k = keys[target]
                if iszero(k)
                    touched_count += 1
                    touched[touched_count] = target
                end
                keys[target] = k + 1
            end
        end
    elseif symmetric
        out_weights = rows.out_weights
        @inbounds for index in 1:splitter_size
            member = splitter[index]
            for edge in out_offsets[member]:(out_offsets[member + 1] - 1)
                target = out_targets[edge]
                start = vstart[target]
                cend[start] == start && continue
                k = keys[target]
                if iszero(k)
                    touched_count += 1
                    touched[touched_count] = target
                end
                keys[target] = k + out_weights[edge]
            end
        end
    elseif rows.simple
        in_offsets = rows.in_offsets
        in_sources = rows.in_sources
        @inbounds for index in 1:splitter_size
            member = splitter[index]
            for edge in out_offsets[member]:(out_offsets[member + 1] - 1)
                target = out_targets[edge]
                start = vstart[target]
                cend[start] == start && continue
                k = keys[target]
                if iszero(k)
                    touched_count += 1
                    touched[touched_count] = target
                end
                keys[target] = k + 1
            end
            for edge in in_offsets[member]:(in_offsets[member + 1] - 1)
                source = in_sources[edge]
                start = vstart[source]
                cend[start] == start && continue
                k = keys[source]
                if iszero(k)
                    touched_count += 1
                    touched[touched_count] = source
                end
                keys[source] = k + scale
            end
        end
    else
        out_weights = rows.out_weights
        in_offsets = rows.in_offsets
        in_sources = rows.in_sources
        in_weights = rows.in_weights
        @inbounds for index in 1:splitter_size
            member = splitter[index]
            for edge in out_offsets[member]:(out_offsets[member + 1] - 1)
                target = out_targets[edge]
                start = vstart[target]
                cend[start] == start && continue
                k = keys[target]
                if iszero(k)
                    touched_count += 1
                    touched[touched_count] = target
                end
                keys[target] = k + out_weights[edge]
            end
            for edge in in_offsets[member]:(in_offsets[member + 1] - 1)
                source = in_sources[edge]
                start = vstart[source]
                cend[start] == start && continue
                k = keys[source]
                if iszero(k)
                    touched_count += 1
                    touched[touched_count] = source
                end
                keys[source] = k + in_weights[edge] * scale
            end
        end
    end
    return touched_count
end

@inline function _directed_queue_record_split!(
    scratch::DirectedQueueRefinementScratch, start::Int, mid::Int, stop::Int
)::Nothing
    top = scratch.undo_top[] + 1
    @inbounds scratch.undo_start[top] = start
    @inbounds scratch.undo_mid[top] = mid
    @inbounds scratch.undo_stop[top] = stop
    scratch.undo_top[] = top
    scratch.round_hash[] += _splitmix64(
        (UInt64(start) << 42) ⊻ (UInt64(mid) << 21) ⊻ UInt64(stop)
    )
    return nothing
end

# The split of the touched cells on a graph of low degree.
function _directed_queue_split_touched!(
    scratch::DirectedQueueRefinementScratch, touched_count::Int
)::Int
    new_cells = 0
    # The touched members of each cell are gathered at its back, so a split sorts only them:
    # the untouched members keep the smallest key, zero, and stay one fragment in front. A
    # cell with few touched members gets them by swaps, any other by one partitioning scan.
    cell_count = 0
    @inbounds for index in 1:touched_count
        start = scratch.vertex_start[scratch.touched[index]]
        if iszero(scratch.cell_touched[start])
            cell_count += 1
            scratch.touched_cells[cell_count] = start
            scratch.cursor[start] = scratch.cell_end[start]
        end
        scratch.cell_touched[start] += 1
    end
    @inbounds for index in 1:touched_count
        vertex = scratch.touched[index]
        start = scratch.vertex_start[vertex]
        2 * scratch.cell_touched[start] < scratch.cell_end[start] - start + 1 || continue
        back = scratch.cursor[start]
        from = scratch.position[vertex]
        other = scratch.lab[back]
        scratch.lab[from] = other
        scratch.position[other] = from
        scratch.lab[back] = vertex
        scratch.position[vertex] = back
        scratch.cursor[start] = back - 1
    end

    @inbounds for cell_index in 1:cell_count
        start = scratch.touched_cells[cell_index]
        touched = scratch.cell_touched[start]
        scratch.cell_touched[start] = 0
        stop = scratch.cell_end[start]
        start == stop && continue
        touched_start = stop - touched + 1
        if touched_start == start
            # A fully touched cell with one key class is not split.
            first_vertex = scratch.lab[start]
            uniform = true
            for position in (start + 1):stop
                uniform &= _directed_queue_key_equal(
                    scratch, first_vertex, scratch.lab[position]
                )
            end
            uniform && continue
        end
        if 2 * touched >= stop - start + 1
            front = start
            for position in start:stop
                vertex = scratch.lab[position]
                if iszero(scratch.keys[vertex])
                    scratch.lab[position] = scratch.lab[front]
                    scratch.lab[front] = vertex
                    front += 1
                end
            end
            for position in start:(touched_start - 1)
                scratch.position[scratch.lab[position]] = position
            end
        end
        # Find key range among touched members; one pass decides uniformity and bounds.
        first_key = scratch.keys[scratch.lab[touched_start]]
        min_key = first_key
        max_key = first_key
        for position in (touched_start + 1):stop
            k = scratch.keys[scratch.lab[position]]
            k < min_key && (min_key = k)
            k > max_key && (max_key = k)
        end
        if min_key == max_key
            if 2 * touched >= stop - start + 1
                for position in touched_start:stop
                    scratch.position[scratch.lab[position]] = position
                end
            end
            for position in touched_start:stop
                scratch.vertex_start[scratch.lab[position]] = touched_start
            end
            was_queued = _directed_queue_is_queued(scratch, start)
            scratch.cell_end[start] = touched_start - 1
            scratch.cell_end[touched_start] = stop
            _directed_queue_record_split!(scratch, start, touched_start, stop)
            new_cells += 1
            if was_queued
                touched_start - 1 == start &&
                    _directed_queue_set_queued!(scratch, start, true)
                _directed_queue_set_queued!(scratch, touched_start, true)
            elseif touched_start - start < touched
                _directed_queue_set_queued!(scratch, start, true)
            else
                _directed_queue_set_queued!(scratch, touched_start, true)
            end
            continue
        end
        _directed_queue_order_cell!(scratch, touched_start, stop, min_key, max_key)
        for position in touched_start:stop
            scratch.position[scratch.lab[position]] = position
        end

        was_queued = _directed_queue_is_queued(scratch, start)
        largest_start = start
        largest_size = 0
        if touched_start > start
            scratch.cell_end[start] = touched_start - 1
            _directed_queue_set_queued!(scratch, start, true)
            largest_size = touched_start - start
            new_cells += 1
        end
        fragment_start = touched_start
        for position in touched_start:stop
            vertex = scratch.lab[position]
            if position > touched_start &&
                !_directed_queue_key_equal(scratch, scratch.lab[position - 1], vertex)
                fragment_start = position
                new_cells += 1
            end
            scratch.vertex_start[vertex] = fragment_start
            if position == stop ||
                !_directed_queue_key_equal(scratch, vertex, scratch.lab[position + 1])
                scratch.cell_end[fragment_start] = position
                size = position - fragment_start + 1
                _directed_queue_set_queued!(scratch, fragment_start, true)
                if size > largest_size
                    largest_start = fragment_start
                    largest_size = size
                end
            end
        end
        was_queued || _directed_queue_set_queued!(scratch, largest_start, false)
        _directed_queue_record_split!(scratch, start, scratch.cell_end[start] + 1, stop)
    end
    return new_cells
end

# The split of the touched cells, each scanned whole: on graphs of higher degree this is
# cheaper than keeping positions.
function _directed_queue_split_whole!(
    scratch::DirectedQueueRefinementScratch, touched_count::Int
)::Int
    new_cells = 0
    cell_count = 0
    @inbounds for index in 1:touched_count
        start = scratch.vertex_start[scratch.touched[index]]
        scratch.cell_marked[start] && continue
        scratch.cell_marked[start] = true
        cell_count += 1
        scratch.touched_cells[cell_count] = start
    end

    @inbounds for cell_index in 1:cell_count
        start = scratch.touched_cells[cell_index]
        scratch.cell_marked[start] = false
        stop = scratch.cell_end[start]
        start == stop && continue
        # One pass moves the untouched members, key zero, to the front and finds the range
        # of the touched keys.
        touched_start = start
        smallest = typemax(Int)
        largest = 0
        for position in start:stop
            vertex = scratch.lab[position]
            key = scratch.keys[vertex]
            if iszero(key)
                scratch.lab[position] = scratch.lab[touched_start]
                scratch.lab[touched_start] = vertex
                touched_start += 1
            else
                smallest = min(smallest, key)
                largest = max(largest, key)
            end
        end
        smallest == largest && touched_start == start && continue
        was_queued = _directed_queue_is_queued(scratch, start)
        if smallest == largest
            # Two fragments: the untouched members and the touched ones.
            _directed_queue_record_split!(scratch, start, touched_start, stop)
            for position in start:(touched_start - 1)
                scratch.position[scratch.lab[position]] = position
            end
            for position in touched_start:stop
                v = scratch.lab[position]
                scratch.position[v] = position
                scratch.vertex_start[v] = touched_start
            end
            scratch.cell_end[start] = touched_start - 1
            scratch.cell_end[touched_start] = stop
            new_cells += 1
            _directed_queue_set_queued!(scratch, touched_start, true)
            _directed_queue_set_queued!(scratch, start, true)
            if !was_queued
                untouched_size = touched_start - start
                _directed_queue_set_queued!(
                    scratch,
                    untouched_size >= stop - touched_start + 1 ? start : touched_start,
                    false,
                )
            end
            continue
        end
        _directed_queue_order_cell!(scratch, touched_start, stop, smallest, largest)

        largest_start = start
        largest_size = 0
        fragment_start = start
        for position in start:stop
            vertex = scratch.lab[position]
            scratch.position[vertex] = position
            if position > start &&
                !_directed_queue_key_equal(scratch, scratch.lab[position - 1], vertex)
                fragment_start = position
                new_cells += 1
            end
            scratch.vertex_start[vertex] = fragment_start
            if position == stop ||
                !_directed_queue_key_equal(scratch, vertex, scratch.lab[position + 1])
                scratch.cell_end[fragment_start] = position
                size = position - fragment_start + 1
                _directed_queue_set_queued!(scratch, fragment_start, true)
                if size > largest_size
                    largest_start = fragment_start
                    largest_size = size
                end
            end
        end
        was_queued || _directed_queue_set_queued!(scratch, largest_start, false)
        _directed_queue_record_split!(scratch, start, scratch.cell_end[start] + 1, stop)
    end
    return new_cells
end

# Fast singleton splitter for simple symmetric graphs: every neighbor of `v` has key 1 and
# non-neighbors have key 0, so each hit vertex is swapped directly to the back of its cell
# in one pass over `v`'s neighbors without touching `keys` or `touched`.
function _directed_queue_split_singleton_sym!(
    scratch::DirectedQueueRefinementScratch, rows::DirectedSparseRows, splitter_start::Int
)::Int
    v = @inbounds scratch.lab[splitter_start]
    cell_count = 0
    lab = scratch.lab
    pos = scratch.position
    vstart = scratch.vertex_start
    cend = scratch.cell_end
    ctouched = scratch.cell_touched
    cursor = scratch.cursor
    tcells = scratch.touched_cells
    @inbounds for edge in rows.out_offsets[v]:(rows.out_offsets[v + 1] - 1)
        u = rows.out_targets[edge]
        cstart = vstart[u]
        cstop = cend[cstart]
        cstart == cstop && continue
        cnt = ctouched[cstart]
        if iszero(cnt)
            cell_count += 1
            tcells[cell_count] = cstart
            back = cstop
        else
            back = cursor[cstart]
        end
        from = pos[u]
        if from != back
            other = lab[back]
            lab[from] = other
            pos[other] = from
            lab[back] = u
            pos[u] = back
        end
        cursor[cstart] = back - 1
        ctouched[cstart] = cnt + 1
    end
    iszero(cell_count) && return 0
    new_cells = 0
    @inbounds for ci in 1:cell_count
        cstart = tcells[ci]
        cnt = ctouched[cstart]
        ctouched[cstart] = 0
        cstop = cend[cstart]
        size = cstop - cstart + 1
        cnt == size && continue
        mid = cstop - cnt + 1
        if cnt == 1
            vstart[lab[cstop]] = cstop
        else
            for p in mid:cstop
                vstart[lab[p]] = mid
            end
        end
        was_queued = _directed_queue_is_queued(scratch, cstart)
        cend[cstart] = mid - 1
        cend[mid] = cstop
        _directed_queue_record_split!(scratch, cstart, mid, cstop)
        new_cells += 1
        if was_queued
            mid - 1 == cstart && _directed_queue_set_queued!(scratch, cstart, true)
            _directed_queue_set_queued!(scratch, mid, true)
        elseif mid - cstart < cnt
            _directed_queue_set_queued!(scratch, cstart, true)
        else
            _directed_queue_set_queued!(scratch, mid, true)
        end
    end
    return new_cells
end

# Fast pair (size-2) splitter for simple symmetric graphs: every neighbor of `{v1, v2}` has
# key 1 unless both hit the same vertex (key 2). When all hits have key 1, splits in O(hits)
# via `position` without sorting.
function _directed_queue_split_pair_sym!(
    scratch::DirectedQueueRefinementScratch, rows::DirectedSparseRows, splitter_start::Int
)::Int
    v1 = @inbounds scratch.lab[splitter_start]
    v2 = @inbounds scratch.lab[splitter_start + 1]
    cell_count = 0
    touched_count = 0
    @inbounds for edge in rows.out_offsets[v1]:(rows.out_offsets[v1 + 1] - 1)
        u = rows.out_targets[edge]
        cstart = scratch.vertex_start[u]
        cstop = scratch.cell_end[cstart]
        cstart == cstop && continue
        scratch.keys[u] = 1
        cnt = scratch.cell_touched[cstart]
        if iszero(cnt)
            cell_count += 1
            scratch.touched_cells[cell_count] = cstart
            scratch.cursor[cstart] = cstop
        end
        scratch.cell_touched[cstart] = cnt + 1
        touched_count += 1
        scratch.touched[touched_count] = u
    end
    has_two = false
    @inbounds for edge in rows.out_offsets[v2]:(rows.out_offsets[v2 + 1] - 1)
        u = rows.out_targets[edge]
        cstart = scratch.vertex_start[u]
        cstop = scratch.cell_end[cstart]
        cstart == cstop && continue
        if iszero(scratch.keys[u])
            scratch.keys[u] = 1
            cnt = scratch.cell_touched[cstart]
            if iszero(cnt)
                cell_count += 1
                scratch.touched_cells[cell_count] = cstart
                scratch.cursor[cstart] = cstop
            end
            scratch.cell_touched[cstart] = cnt + 1
            touched_count += 1
            scratch.touched[touched_count] = u
        else
            scratch.keys[u] = 2
            has_two = true
        end
    end
    iszero(cell_count) && return 0
    lab = scratch.lab
    pos = scratch.position
    vstart = scratch.vertex_start
    cend = scratch.cell_end
    ctouched = scratch.cell_touched
    cursor = scratch.cursor
    tcells = scratch.touched_cells
    keys = scratch.keys
    if has_two
        # Every touched vertex has key 1 or 2; move touched vertices to back of each cell
        # and partition 1s before 2s directly without clearing or recounting `cell_touched`.
        @inbounds for i in 1:touched_count
            u = scratch.touched[i]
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
        new_cells = 0
        @inbounds for ci in 1:cell_count
            cstart = tcells[ci]
            touched = ctouched[cstart]
            ctouched[cstart] = 0
            cstop = cend[cstart]
            cstart == cstop && continue
            size = cstop - cstart + 1
            touched_start = cstop - touched + 1
            if 2 * touched >= size
                front = cstart
                for p in cstart:cstop
                    u = lab[p]
                    if iszero(keys[u])
                        lab[p] = lab[front]
                        lab[front] = u
                        front += 1
                    end
                end
                for p in cstart:(touched_start - 1)
                    pos[lab[p]] = p
                end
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
                # Entire cell had one uniform key (all 1s or all 2s); no split.
                if 2 * touched >= size
                    for p in cstart:cstop
                        pos[lab[p]] = p
                    end
                end
                continue
            end
            for p in touched_start:cstop
                pos[lab[p]] = p
            end
            was_queued = _directed_queue_is_queued(scratch, cstart)
            largest_start = cstart
            largest_size = 0
            # Fragment 0: untouched [cstart .. touched_start-1]
            if touched_start > cstart
                cend[cstart] = touched_start - 1
                _directed_queue_set_queued!(scratch, cstart, true)
                largest_size = touched_start - cstart
                new_cells += 1
            end
            # Fragment 1: key==1 [touched_start .. mid2-1]
            if mid2 > touched_start
                for p in touched_start:(mid2 - 1)
                    vstart[lab[p]] = touched_start
                end
                cend[touched_start] = mid2 - 1
                _directed_queue_set_queued!(scratch, touched_start, true)
                f1 = mid2 - touched_start
                if f1 > largest_size
                    largest_start = touched_start
                    largest_size = f1
                end
                mid2 <= cstop && (new_cells += 1)
            end
            # Fragment 2: key==2 [mid2 .. cstop]
            if mid2 <= cstop
                for p in mid2:cstop
                    vstart[lab[p]] = mid2
                end
                cend[mid2] = cstop
                _directed_queue_set_queued!(scratch, mid2, true)
                f2 = cstop - mid2 + 1
                if f2 > largest_size
                    largest_start = mid2
                    largest_size = f2
                end
            end
            was_queued || _directed_queue_set_queued!(scratch, largest_start, false)
            _directed_queue_record_split!(scratch, cstart, cend[cstart] + 1, cstop)
        end
        @inbounds for i in 1:touched_count
            keys[scratch.touched[i]] = 0
        end
        return new_cells
    end
    @inbounds for i in 1:touched_count
        u = scratch.touched[i]
        scratch.keys[u] = 0
        cstart = scratch.vertex_start[u]
        cnt = scratch.cell_touched[cstart]
        cstop = scratch.cell_end[cstart]
        cnt == cstop - cstart + 1 && continue
        back = scratch.cursor[cstart]
        from = scratch.position[u]
        if from != back
            other = scratch.lab[back]
            scratch.lab[from] = other
            scratch.position[other] = from
            scratch.lab[back] = u
            scratch.position[u] = back
        end
        scratch.cursor[cstart] = back - 1
    end
    new_cells = 0
    @inbounds for ci in 1:cell_count
        cstart = scratch.touched_cells[ci]
        cnt = scratch.cell_touched[cstart]
        scratch.cell_touched[cstart] = 0
        cstop = scratch.cell_end[cstart]
        size = cstop - cstart + 1
        cnt == size && continue
        mid = cstop - cnt + 1
        for pos in mid:cstop
            scratch.vertex_start[scratch.lab[pos]] = mid
        end
        was_queued = _directed_queue_is_queued(scratch, cstart)
        scratch.cell_end[cstart] = mid - 1
        scratch.cell_end[mid] = cstop
        _directed_queue_record_split!(scratch, cstart, mid, cstop)
        new_cells += 1
        if was_queued
            mid - 1 == cstart && _directed_queue_set_queued!(scratch, cstart, true)
            _directed_queue_set_queued!(scratch, mid, true)
        elseif mid - cstart < cnt
            _directed_queue_set_queued!(scratch, cstart, true)
        else
            _directed_queue_set_queued!(scratch, mid, true)
        end
    end
    return new_cells
end

# Splits every cell that the splitter cell starting at `splitter_start` distinguishes. A
# member's key is its total edge multiplicity to the splitter, then from it; a split cell
# becomes its key classes in ascending key order. A split cell that was queued queues all its
# fragments, any other all but its first largest. Returns the change in the number of cells.
function _directed_queue_split!(
    scratch::DirectedQueueRefinementScratch, rows::DirectedSparseRows, splitter_start::Int
)::Int
    if rows.symmetric && rows.simple
        stop = @inbounds scratch.cell_end[splitter_start]
        if stop == splitter_start
            return _directed_queue_split_singleton_sym!(scratch, rows, splitter_start)
        elseif stop == splitter_start + 1
            return _directed_queue_split_pair_sym!(scratch, rows, splitter_start)
        end
    end
    touched_count = _directed_queue_accumulate!(scratch, rows, splitter_start)
    new_cells = if 2 * touched_count <= rows.num_vertices
        _directed_queue_split_touched!(scratch, touched_count)
    else
        _directed_queue_split_whole!(scratch, touched_count)
    end
    @inbounds for index in 1:touched_count
        vertex = scratch.touched[index]
        scratch.keys[vertex] = 0
    end
    return new_cells
end

# Refines the ordered partition in `scratch` in place to an equitable one with a splitter
# queue, lowest start first. At `depth == 1`, initializes from `workspace.color_stack[:, 1]`;
# at `depth > 1`, individualizes `workspace.current_path[depth - 1]` inside the parent's
# target cell starting at `target_start` and logs every split for O(splits) backtracking.
function _directed_queue_refine!(
    workspace::DirectedCanonicalizationWorkspace,
    scratch::DirectedQueueRefinementScratch,
    rows::DirectedSparseRows,
    n::Int,
    depth::Int,
    target_start::Int,
    compute_target::Bool=true,
)::Nothing
    if iszero(n)
        scratch.target[] = 0
        scratch.code[] = 0
        return nothing
    end
    skip_queue = false
    if depth == 1 || iszero(target_start)
        color_stack = workspace.color_stack
        counts = workspace.cell_counts
        @inbounds for color in 1:n
            counts[color] = 0
        end
        num_colors = 0
        @inbounds for vertex in 1:n
            color = color_stack[vertex, depth]
            counts[color] += 1
            num_colors = max(num_colors, color)
        end
        position = 1
        @inbounds for color in 1:num_colors
            scratch.splitter[color] = position
            scratch.cursor[color] = position
            scratch.cell_end[position] = position + counts[color] - 1
            position += counts[color]
        end
        @inbounds for word in 1:cld(n, 64)
            scratch.queued[word] = UInt64(0)
            scratch.queued_singletons[word] = UInt64(0)
        end
        scratch.queued_summary[] = UInt64(0)
        scratch.queued_singletons_summary[] = UInt64(0)
        @inbounds for vertex in 1:n
            color = color_stack[vertex, depth]
            scratch.vertex_start[vertex] = scratch.splitter[color]
            pos_v = scratch.cursor[color]
            scratch.lab[pos_v] = vertex
            scratch.position[vertex] = pos_v
            scratch.cursor[color] = pos_v + 1
        end
        scratch.undo_top[] = 0
        cells = num_colors
        if num_colors == 1 && rows.simple && n > 1
            d0_out = @inbounds rows.out_offsets[2] - rows.out_offsets[1]
            d0_in = if rows.symmetric
                0
            else
                @inbounds rows.in_offsets[2] - rows.in_offsets[1]
            end
            regular = true
            @inbounds for v in 2:n
                if rows.out_offsets[v + 1] - rows.out_offsets[v] != d0_out ||
                    (!rows.symmetric && rows.in_offsets[v + 1] - rows.in_offsets[v] != d0_in)
                    regular = false
                    break
                end
            end
            skip_queue = regular
        end
        if !skip_queue
            @inbounds for color in 1:num_colors
                _directed_queue_set_queued!(scratch, scratch.splitter[color], true)
            end
        end
    else
        @inbounds scratch.undo_mark[depth] = scratch.undo_top[]
        @inbounds scratch.cells_stack[depth] = scratch.num_cells[]
        chosen = @inbounds workspace.current_path[depth - 1]
        stop = @inbounds scratch.cell_end[target_start]
        other = @inbounds scratch.position[chosen]
        @inbounds begin
            last_v = scratch.lab[stop]
            scratch.lab[other] = last_v
            scratch.lab[stop] = chosen
            scratch.position[last_v] = other
            scratch.position[chosen] = stop
            _directed_queue_record_split!(scratch, target_start, stop, stop)
            scratch.cell_end[target_start] = stop - 1
            scratch.cell_end[stop] = stop
            scratch.vertex_start[chosen] = stop
            for word in 1:cld(n, 64)
                scratch.queued[word] = UInt64(0)
                scratch.queued_singletons[word] = UInt64(0)
            end
            word = ((stop - 1) >> 6) + 1
            bit = UInt64(1) << ((stop - 1) & 63)
            scratch.queued[word] = bit
            scratch.queued_singletons[word] = bit
            sbit = word <= 64 ? (UInt64(1) << (word - 1)) : UInt64(0)
            scratch.queued_summary[] = sbit
            scratch.queued_singletons_summary[] = sbit
        end
        cells = scratch.num_cells[] + 1
    end
    trace = UInt64(0xcbf29ce484222325)
    @inbounds if !skip_queue
        while cells < n
            start = _directed_queue_pop!(scratch, n)
            iszero(start) && break
            scratch.round_hash[] = UInt64(0)
            delta = _directed_queue_split!(scratch, rows, start)
            cells += delta
            if delta > 0
                trace = (trace ⊻ scratch.round_hash[] ⊻ UInt64(start)) * 0x100000001b3
            end
        end
    end
    scratch.num_cells[] = cells

    if cells == n
        scratch.target[] = 0
        scratch.code[] = reinterpret(Int, (trace ⊻ UInt64(n)) * 0x100000001b3)
    else
        target = 0
        target_size = typemax(Int)
        ns_count = 0
        code = trace
        pos = 1
        ns_cells = scratch.touched_cells
        @inbounds while pos <= n
            stop = scratch.cell_end[pos]
            size = stop - pos + 1
            code = (code ⊻ UInt64(size)) * 0x100000001b3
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
        if compute_target && target != 0 && depth <= 100 && ns_count > 1
            target = _directed_queue_best_cell(scratch, rows, ns_count)
        end
        scratch.target[] = target
        scratch.code[] = reinterpret(Int, (code ⊻ UInt64(cells)) * 0x100000001b3)
    end
    workspace.refinement_rounds += 1
    return nothing
end

# nauty's bestcell: the start in `lab` of the non-singleton cell whose first member's
# out-neighbors split the most non-singleton cells, breaking ties by smaller cell size and
# then first cell.
function _directed_queue_best_cell(
    scratch::DirectedQueueRefinementScratch, rows::DirectedSparseRows, ns_count::Int
)::Int
    hits = scratch.cell_touched
    ns_cells = scratch.touched_cells
    hit_list = scratch.touched
    vstart = scratch.vertex_start
    cend = scratch.cell_end
    out_offsets = rows.out_offsets
    out_targets = rows.out_targets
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
        e_hi - e_lo + 1 < best_count && continue
        hit_count = 0
        for edge in e_lo:e_hi
            cell = vstart[out_targets[edge]]
            cend[cell] == cell && continue
            h = hits[cell]
            if iszero(h)
                hit_count += 1
                hit_list[hit_count] = cell
            end
            hits[cell] = h + 1
        end
        count = 0
        for i in 1:hit_count
            cell = hit_list[i]
            h = hits[cell]
            hits[cell] = 0
            h < cend[cell] - cell + 1 && (count += 1)
        end
        if count > best_count || (count == best_count && sz < best_size)
            best_count = count
            best_size = sz
            best = start
            best_count == max_possible && best_size == 2 && return best
        end
    end
    return best
end

struct _DirectedQueueRefine
    scratch::DirectedQueueRefinementScratch
    rows::DirectedSparseRows
end

_directed_node_codes(::_DirectedQueueRefine)::Bool = true
@inline _directed_supports_walks(::_DirectedQueueRefine)::Bool = true

@inline function _directed_walk_step!(
    refine::_DirectedQueueRefine,
    workspace::DirectedCanonicalizationWorkspace,
    graph::G,
    child_depth::Int,
    target_start::Int,
)::Tuple{Int,Bool} where {G}
    scratch = refine.scratch
    n = graph.num_vertices
    _directed_queue_refine!(
        workspace, scratch, refine.rows, n, child_depth, target_start, false
    )
    return (scratch.code[], scratch.num_cells[] == n)
end

@inline function _directed_walk_cell_size(
    refine::_DirectedQueueRefine, target_start::Int
)::Int
    scratch = refine.scratch
    @inbounds begin
        v = scratch.lab[target_start]
        scratch.vertex_start[v] == target_start || return 0
        return scratch.cell_end[target_start] - target_start + 1
    end
end

@inline function _directed_walk_pick_member(
    refine::_DirectedQueueRefine, target_start::Int, k::Int
)::Int
    return @inbounds refine.scratch.lab[target_start + k - 1]
end

@inline function _directed_walk_is_automorphism(
    refine::_DirectedQueueRefine,
    workspace::DirectedCanonicalizationWorkspace,
    graph::G,
    ::Int,
    reference::Vector{Int},
)::Bool where {G}
    return _directed_sparse_automorphism(refine, workspace, graph, 0, reference)
end

@inline function _directed_leaf_inverse!(
    refine::_DirectedQueueRefine,
    workspace::DirectedCanonicalizationWorkspace,
    n::Int,
    ::Int,
)::Nothing
    iszero(n) || copyto!(workspace.inverse_mapping, 1, refine.scratch.lab, 1, n)
    return nothing
end

@inline function _directed_prepare_child!(
    ::_DirectedQueueRefine,
    ::DirectedCanonicalizationWorkspace,
    ::Int,
    ::Int,
    ::Int,
    ::Int,
    ::Int,
)
    return nothing
end

@inline function _directed_restore_parent!(
    refine::_DirectedQueueRefine, ::DirectedCanonicalizationWorkspace, child_depth::Int
)::Nothing
    scratch = refine.scratch
    mark = @inbounds scratch.undo_mark[child_depth]
    top = scratch.undo_top[]
    @inbounds while top > mark
        start = scratch.undo_start[top]
        mid = scratch.undo_mid[top]
        stop = scratch.undo_stop[top]
        top -= 1
        scratch.cell_end[start] = stop
        for pos in mid:stop
            scratch.vertex_start[scratch.lab[pos]] = start
        end
    end
    scratch.undo_top[] = mark
    scratch.num_cells[] = @inbounds scratch.cells_stack[child_depth]
    return nothing
end

# The target cell is `target_start:cell_end[target_start]` in `lab`; bits over its members
# list them in increasing order.
function _directed_target_members!(
    refine::_DirectedQueueRefine,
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
    _ensure_target_capacity!(workspace, base + sz)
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

function _directed_node_code(
    refine::_DirectedQueueRefine, ::DirectedCanonicalizationWorkspace, ::G, ::Int
)::Int where {G}
    return refine.scratch.code[]
end

@inline function (refine::_DirectedQueueRefine)(
    workspace::DirectedCanonicalizationWorkspace, graph::G, depth::Int, singleton_color::Int
)::Nothing where {G}
    _directed_queue_refine!(
        workspace, refine.scratch, refine.rows, graph.num_vertices, depth, singleton_color
    )
    return nothing
end

@inline function _directed_bit(
    bits::Vector{UInt64}, row::Int, words::Int, vertex::Int
)::Bool
    @inbounds return !iszero(
        bits[(row - 1) * words + ((vertex - 1) >> 6) + 1] &
        (UInt64(1) << ((vertex - 1) & 63)),
    )
end

# Exact twins on a graph with neighbor bits: outside `left` and `right` their rows of bits
# agree, and the four entries between them match under the swap.
function _directed_bit_twins(rows::DirectedSparseRows, left::Int, right::Int)::Bool
    _ensure_row_bits!(rows)
    words = rows.words
    _directed_bit(rows.out_bits, left, words, left) ==
    _directed_bit(rows.out_bits, right, words, right) || return false
    _directed_bit(rows.out_bits, left, words, right) ==
    _directed_bit(rows.out_bits, right, words, left) || return false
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
function _directed_bit_automorphism(
    scratch::DirectedQueueRefinementScratch,
    rows::DirectedSparseRows,
    reference::Vector{Int},
)::Bool
    _ensure_row_bits!(rows)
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
            for edge in hi:-1:lo
                target = out_targets[edge]
                target < source && break
                t0 = perm0[target]
                w = out_bits[img_off + (t0 >> 6) + 1]
                iszero(w & (UInt64(1) << (t0 & 63))) && return false
            end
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
            for edge in lo:hi
                t0 = perm0[out_targets[edge]]
                w = out_bits[img_off + (t0 >> 6) + 1]
                iszero(w & (UInt64(1) << (t0 & 63))) && return false
            end
        end
    end
    return true
end

@inline function _directed_target(
    refine::_DirectedQueueRefine, ::DirectedCanonicalizationWorkspace, ::G, ::Int
)::Int where {G}
    return refine.scratch.target[]
end

# On dense input equal images mean that the map from the current leaf to `reference` is an
# automorphism, which the sparse rows test in O(edges); only unequal leaves need the dense
# comparison.
function _directed_leaf_compare(
    refine::_DirectedQueueRefine,
    workspace::DirectedCanonicalizationWorkspace,
    graph::DirectedGCGraph,
    ::Int,
    reference::Vector{Int},
)::Int
    scratch = refine.scratch
    rows = refine.rows
    n = graph.num_vertices
    perm = scratch.cursor
    @inbounds for pos in 1:n
        perm[scratch.lab[pos]] = reference[pos]
    end
    multiplicities = graph.multiplicities
    @inbounds for source in 1:n
        offset = (perm[source] - 1) * n
        for edge in rows.out_offsets[source]:(rows.out_offsets[source + 1] - 1)
            image = perm[rows.out_targets[edge]]
            multiplicities[offset + image] == rows.out_weights[edge] ||
                return _compare_directed_inverse_mappings(
                    graph, workspace.inverse_mapping, reference
                )
        end
    end
    return 0
end

function _directed_twins(
    refine::_DirectedQueueRefine, graph::DirectedGCGraph, left::Int, right::Int
)::Bool
    refine.rows.bits && return _directed_bit_twins(refine.rows, left, right)
    return _directed_workspace_exact_twins(graph, left, right)
end

# Whether the map from the current leaf (`scratch.lab`) to `reference` is an automorphism,
# which holds exactly when their images are equal: each row's image row is scattered and checked.
function _directed_sparse_automorphism(
    refine::_DirectedQueueRefine,
    ::DirectedCanonicalizationWorkspace,
    graph::G,
    ::Int,
    reference::Vector{Int},
)::Bool where {G}
    scratch = refine.scratch
    rows = refine.rows
    rows.bits && return _directed_bit_automorphism(scratch, rows, reference)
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
function _directed_leaf_compare(
    refine::_DirectedQueueRefine,
    workspace::DirectedCanonicalizationWorkspace,
    graph::G,
    depth::Int,
    reference::Vector{Int},
)::Int where {G}
    _directed_sparse_automorphism(refine, workspace, graph, depth, reference) && return 0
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
function _directed_leaf_hash(
    refine::_DirectedQueueRefine, workspace::DirectedCanonicalizationWorkspace, graph::G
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
            k = _splitmix64((UInt64(pos[rows.out_targets[edge]]) << 16) ⊻ w)
            s += k
            x ⊻= k
        end
        h = (h ⊻ s ⊻ (x << 1)) * 0x100000001b3
    end
    return iszero(h) ? UInt64(1) : h
end

function _directed_twins(
    refine::_DirectedQueueRefine, graph::G, left::Int, right::Int
)::Bool where {G}
    rows = refine.rows
    rows.bits && return _directed_bit_twins(rows, left, right)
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

function _packed128_prepare!(
    p128::Packed128RefinementScratch, rows::DirectedSparseRows, n::Int
)::Nothing
    p128.symmetric = rows.symmetric
    p128.max_out_degree = rows.max_out_degree
    p128.n = n
    if rows.bits_ready && rows.words == 2
        @inbounds for v in 1:n
            off = (v - 1) * 2
            p128.out_rows[v] =
                UInt128(rows.out_bits[off + 1]) | (UInt128(rows.out_bits[off + 2]) << 64)
        end
        if !rows.symmetric
            @inbounds for v in 1:n
                off = (v - 1) * 2
                p128.in_rows[v] =
                    UInt128(rows.in_bits[off + 1]) | (UInt128(rows.in_bits[off + 2]) << 64)
            end
        end
    else
        @inbounds for v in 1:n
            m = UInt128(0)
            for edge in rows.out_offsets[v]:(rows.out_offsets[v + 1] - 1)
                m |= _bit128(rows.out_targets[edge])
            end
            p128.out_rows[v] = m
        end
        if !rows.symmetric
            @inbounds for v in 1:n
                m = UInt128(0)
                for edge in rows.in_offsets[v]:(rows.in_offsets[v + 1] - 1)
                    m |= _bit128(rows.in_sources[edge])
                end
                p128.in_rows[v] = m
            end
        end
    end
    return nothing
end

function _packed256_prepare!(
    p256::Packed256RefinementScratch, rows::DirectedSparseRows, n::Int
)::Nothing
    p256.symmetric = rows.symmetric
    p256.max_out_degree = rows.max_out_degree
    p256.n = n
    z = _zero256()
    out_rows = p256.out_rows
    in_rows = p256.in_rows
    if rows.bits_ready && rows.words == 4
        ob = rows.out_bits
        @inbounds for v in 1:n
            off = (v - 1) * 4
            out_rows[v] = (ob[off + 1], ob[off + 2], ob[off + 3], ob[off + 4])
        end
        if !rows.symmetric
            ib = rows.in_bits
            @inbounds for v in 1:n
                off = (v - 1) * 4
                in_rows[v] = (ib[off + 1], ib[off + 2], ib[off + 3], ib[off + 4])
            end
        end
    else
        @inbounds for v in 1:n
            out_rows[v] = z
        end
        out_u64 = reinterpret(UInt64, out_rows)
        @inbounds for v in 1:n
            base = (v - 1) * 4
            for edge in rows.out_offsets[v]:(rows.out_offsets[v + 1] - 1)
                t0 = rows.out_targets[edge] - 1
                out_u64[base + (t0 >> 6) + 1] |= UInt64(1) << (t0 & 63)
            end
        end
        if !rows.symmetric
            @inbounds for v in 1:n
                in_rows[v] = z
            end
            in_u64 = reinterpret(UInt64, in_rows)
            @inbounds for v in 1:n
                base = (v - 1) * 4
                for edge in rows.in_offsets[v]:(rows.in_offsets[v + 1] - 1)
                    s0 = rows.in_sources[edge] - 1
                    in_u64[base + (s0 >> 6) + 1] |= UInt64(1) << (s0 & 63)
                end
            end
        end
    end
    return nothing
end

"""
Exact canonicalization of any directed multigraph with the general search, refined by a
splitter queue instead of waves, on the sparse `rows` of `graph`. Its canonical images follow
their own convention, not that of `canonicalize_directed!`; witnesses and automorphism orders
are exact.
"""
function _canonicalize_directed_queue!(
    buffer::DirectedCanonicalizationBuffer,
    workspace::DirectedCanonicalizationWorkspace,
    scratch::DirectedQueueRefinementScratch,
    rows::DirectedSparseRows,
    graph::G,
    vertex_colors::AbstractVector{<:Integer},
)::DirectedCanonicalizationBuffer where {G}
    n = graph.num_vertices
    length(vertex_colors) == n ||
        throw(ArgumentError("vertex_colors must have one entry per vertex."))
    _check_directed_workspace_capacity(buffer, workspace, graph)
    length(scratch.lab) >= n ||
        throw(DimensionMismatch("directed queue refinement scratch capacity is too small"))
    @inbounds for vertex in 1:n
        workspace.colors[vertex] = Int(vertex_colors[vertex])
    end
    _start_directed_workspace_search!(workspace, n)
    _directed_workspace_initialize_colors!(workspace, n)
    if 65 <= n <= 128 && rows.simple
        if isempty(scratch.packed128)
            push!(scratch.packed128, Packed128RefinementScratch(length(scratch.lab)))
        end
        p128 = @inbounds scratch.packed128[1]
        _packed128_prepare!(p128, rows, n)
        _search_directed_partition_workspace!(
            _DirectedPacked128Refine(p128), workspace, graph, 1, true, 0
        )
    elseif 129 <= n <= 256 && rows.simple
        if isempty(scratch.packed256)
            push!(scratch.packed256, Packed256RefinementScratch(length(scratch.lab)))
        end
        p256 = @inbounds scratch.packed256[1]
        _packed256_prepare!(p256, rows, n)
        _search_directed_partition_workspace!(
            _DirectedPacked256Refine(p256), workspace, graph, 1, true, 0
        )
    else
        _search_directed_partition_workspace!(
            _DirectedQueueRefine(scratch, rows), workspace, graph, 1, true, 0
        )
    end
    workspace.has_best ||
        error("Internal error: directed canonical search produced no candidate.")
    _directed_queue_write_buffer!(
        buffer, rows, n, workspace.best_inverse_mapping, _directed_reported_order(workspace)
    )
    return buffer
end

function _canonicalize_directed_queue!(
    buffer::DirectedCanonicalizationBuffer,
    workspace::DirectedCanonicalizationWorkspace,
    scratch::DirectedQueueRefinementScratch,
    graph::DirectedGCGraph,
    vertex_colors::AbstractVector{<:Integer},
)::DirectedCanonicalizationBuffer
    length(scratch.lab) >= graph.num_vertices ||
        throw(DimensionMismatch("directed queue refinement scratch capacity is too small"))
    _directed_queue_prepare!(scratch.rows, scratch.cursor, graph)
    return _canonicalize_directed_queue!(
        buffer, workspace, scratch, scratch.rows, graph, vertex_colors
    )
end

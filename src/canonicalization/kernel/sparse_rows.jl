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

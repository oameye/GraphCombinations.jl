# --- Sparse directed multigraph input ---

"""
    DirectedSparseGCGraph(edges, num_vertices)

Exact directed multigraph stored as sparse weighted rows, for `canonicalize_directed_simple!`.
`edges` holds `source => target` pairs or `(source, target)` integer tuples; repeated entries
accumulate exact edge multiplicity. It is the same graph as `DirectedGCGraph(edges,
num_vertices)` and canonicalizes to the same result, without storing or scanning the
`num_vertices^2` multiplicity matrix on graphs that leave the one-word kernels.
"""
struct DirectedSparseGCGraph
    num_vertices::Int
    rows::DirectedSparseRows
end

function DirectedSparseGCGraph(
    edges::AbstractVector{<:Union{Pair{<:Integer,<:Integer},Tuple{<:Integer,<:Integer}}},
    num_vertices::Integer,
)::DirectedSparseGCGraph
    n = Int(num_vertices)
    n >= 0 || throw(ArgumentError("num_vertices must be non-negative."))
    m = length(edges)
    sources = Vector{Int}(undef, m)
    targets = Vector{Int}(undef, m)
    for (index, edge) in enumerate(edges)
        source = Int(first(edge))
        target = Int(last(edge))
        1 <= source <= n || throw(ArgumentError("Source vertex $source is outside 1:$n."))
        1 <= target <= n || throw(ArgumentError("Target vertex $target is outside 1:$n."))
        sources[index] = source
        targets[index] = target
    end
    # Counting sort by target, then stably by source: every row is sorted by target.
    by_target = _directed_counting_order(targets, 1:m, n)
    order = _directed_counting_order(sources, by_target, n)
    rows = DirectedSparseRows(n, m)
    rows.num_vertices = n
    fill!(rows.in_offsets, 0)
    count = 0
    position = 1
    for source in 1:n
        rows.out_offsets[source] = count + 1
        while position <= m && sources[order[position]] == source
            target = targets[order[position]]
            if count >= rows.out_offsets[source] && rows.out_targets[count] == target
                rows.out_weights[count] += 1
            else
                count += 1
                rows.out_targets[count] = target
                rows.out_weights[count] = 1
                rows.in_offsets[target + 1] += 1
            end
            position += 1
        end
    end
    rows.out_offsets[n + 1] = count + 1
    _directed_rows_complete!(rows, zeros(Int, n), false, false)
    return DirectedSparseGCGraph(n, rows)
end

# The permutation of `order` that sorts it stably by `keys`, which lie in `1:n`.
function _directed_counting_order!(
    sorted::Vector{Int},
    starts::Vector{Int},
    keys::Vector{Int},
    order::AbstractVector{Int},
    n::Int,
)::Nothing
    resize!(starts, n + 1)
    fill!(starts, 0)
    @inbounds for index in order
        starts[keys[index] + 1] += 1
    end
    @inbounds starts[1] = 1
    @inbounds for key in 1:n
        starts[key + 1] += starts[key]
    end
    resize!(sorted, length(order))
    @inbounds for index in order
        key = keys[index]
        pos = starts[key]
        sorted[pos] = index
        starts[key] = pos + 1
    end
    return nothing
end

function _directed_counting_order(
    keys::Vector{Int}, order::AbstractVector{Int}, n::Int
)::Vector{Int}
    sorted = Vector{Int}(undef, length(order))
    _directed_counting_order!(sorted, Vector{Int}(undef, n + 1), keys, order, n)
    return sorted
end

# Fills `rows` in place from parallel `sources` and `targets` edge lists without allocating
# once `rows` and scratch buffers have been sized.
function _directed_rows_from_edgelist!(
    rows::DirectedSparseRows,
    cursor::Vector{Int},
    starts::Vector{Int},
    by_target::Vector{Int},
    order::Vector{Int},
    sources::Vector{Int},
    targets::Vector{Int},
    n::Int,
)::Nothing
    m = length(sources)
    if length(rows.out_targets) < m
        for edges in (rows.out_targets, rows.out_weights, rows.in_sources, rows.in_weights)
            resize!(edges, m)
        end
    end
    _directed_counting_order!(by_target, starts, targets, 1:m, n)
    _directed_counting_order!(order, starts, sources, by_target, n)
    rows.num_vertices = n
    @inbounds for vertex in 1:(n + 1)
        rows.in_offsets[vertex] = 0
    end
    count = 0
    position = 1
    @inbounds for source in 1:n
        rows.out_offsets[source] = count + 1
        while position <= m && sources[order[position]] == source
            target = targets[order[position]]
            if count >= rows.out_offsets[source] && rows.out_targets[count] == target
                rows.out_weights[count] += 1
            else
                count += 1
                rows.out_targets[count] = target
                rows.out_weights[count] = 1
                rows.in_offsets[target + 1] += 1
            end
            position += 1
        end
    end
    @inbounds rows.out_offsets[n + 1] = count + 1
    _directed_rows_complete!(rows, cursor, false, false)
    return nothing
end

# Whether every edge of `graph` has multiplicity one.
function _directed_sparse_simple(graph::DirectedSparseGCGraph)::Bool
    rows = graph.rows
    @inbounds for edge in 1:(rows.out_offsets[graph.num_vertices + 1] - 1)
        rows.out_weights[edge] == 1 || return false
    end
    return true
end

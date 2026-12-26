# --- Sparse canonical image of sparse input ---

"""
    DirectedSparseCanonicalizationBuffer(capacity, edge_capacity)

Reusable result of `canonicalize_directed_simple!` for a `DirectedSparseGCGraph` with at most
`capacity` vertices and `edge_capacity` distinct edges. It holds the witness, its inverse and
the automorphism order, as `DirectedCanonicalizationBuffer`, and the canonical image as sparse
rows sorted by source and then target, never as a `capacity^2` matrix. `canonical_graph`
returns the image as a `DirectedSparseGCGraph`; isomorphic inputs with matching colors give
equal images.
"""
mutable struct DirectedSparseCanonicalizationBuffer
    witness::DirectedCanonicalizationBuffer
    # Row `vertex` of the canonical image is `offsets[vertex]:(offsets[vertex + 1] - 1)`.
    offsets::Vector{Int}
    targets::Vector{Int}
    weights::Vector{Int}
    # The next free slot of each canonical row while the image is written.
    cursor::Vector{Int}
    num_vertices::Int
end

function DirectedSparseCanonicalizationBuffer(
    capacity::Integer, edge_capacity::Integer
)::DirectedSparseCanonicalizationBuffer
    n = Int(capacity)
    m = Int(edge_capacity)
    n >= 0 || throw(ArgumentError("capacity must be non-negative."))
    m >= 0 || throw(ArgumentError("edge_capacity must be non-negative."))
    return DirectedSparseCanonicalizationBuffer(
        DirectedCanonicalizationBuffer(n; materialize_canonical=false),
        ones(Int, n + 1),
        zeros(Int, m),
        zeros(Int, m),
        zeros(Int, n),
        0,
    )
end

function canonicalize_directed_simple!(
    buffer::DirectedSparseCanonicalizationBuffer,
    workspace::DirectedSimpleCanonicalizationWorkspace,
    graph::DirectedSparseGCGraph,
    vertex_colors::AbstractVector{<:Integer},
)::DirectedSparseCanonicalizationBuffer
    n = graph.num_vertices
    rows = graph.rows
    count = rows.out_offsets[n + 1] - 1
    n < length(buffer.offsets) ||
        throw(ArgumentError("graph has more vertices than the buffer capacity."))
    count <= length(buffer.targets) ||
        throw(ArgumentError("graph has more distinct edges than the buffer edge capacity."))
    canonicalize_directed_simple!(buffer.witness, workspace, graph, vertex_colors)
    _directed_sparse_write_canonical!(buffer, rows, n)
    return buffer
end

# Canonical targets are visited in increasing order, each appended to the rows of its
# canonical in-neighbors through the in-rows, so every row comes out sorted without sorting.
function _directed_sparse_write_canonical!(
    buffer::DirectedSparseCanonicalizationBuffer, rows::DirectedSparseRows, n::Int
)::Nothing
    old_to_canonical = buffer.witness.old_to_canonical
    canonical_to_old = buffer.witness.canonical_to_old
    offsets = buffer.offsets
    cursor = buffer.cursor
    slot = 1
    @inbounds for rank in 1:n
        offsets[rank] = slot
        cursor[rank] = slot
        source = canonical_to_old[rank]
        slot += rows.out_offsets[source + 1] - rows.out_offsets[source]
    end
    @inbounds offsets[n + 1] = slot
    if rows.simple
        count = slot - 1
        fill!(view(buffer.weights, 1:count), 1)
        @inbounds for target in 1:n
            vertex = canonical_to_old[target]
            for edge in rows.in_offsets[vertex]:(rows.in_offsets[vertex + 1] - 1)
                rank = old_to_canonical[rows.in_sources[edge]]
                position = cursor[rank]
                buffer.targets[position] = target
                cursor[rank] = position + 1
            end
        end
    else
        @inbounds for target in 1:n
            vertex = canonical_to_old[target]
            for edge in rows.in_offsets[vertex]:(rows.in_offsets[vertex + 1] - 1)
                rank = old_to_canonical[rows.in_sources[edge]]
                position = cursor[rank]
                buffer.targets[position] = target
                buffer.weights[position] = rows.in_weights[edge]
                cursor[rank] = position + 1
            end
        end
    end
    buffer.num_vertices = n
    return nothing
end

canonical_automorphism_order(buffer::DirectedSparseCanonicalizationBuffer)::Int =
    canonical_automorphism_order(buffer.witness)
canonical_rank(buffer::DirectedSparseCanonicalizationBuffer, old_vertex::Integer)::Int =
    canonical_rank(buffer.witness, old_vertex)
original_vertex(
    buffer::DirectedSparseCanonicalizationBuffer, canonical_vertex::Integer
)::Int = original_vertex(buffer.witness, canonical_vertex)

function canonical_graph(
    buffer::DirectedSparseCanonicalizationBuffer
)::DirectedSparseGCGraph
    n = buffer.num_vertices
    edges = Pair{Int,Int}[]
    for source in 1:n, edge in buffer.offsets[source]:(buffer.offsets[source + 1] - 1)
        for _ in 1:buffer.weights[edge]
            push!(edges, source => buffer.targets[edge])
        end
    end
    return DirectedSparseGCGraph(edges, n)
end

# Rows are sorted by source and target, so equal graphs have equal rows.
function Base.isequal(a::DirectedSparseGCGraph, b::DirectedSparseGCGraph)
    n = a.num_vertices
    n == b.num_vertices || return false
    count = a.rows.out_offsets[n + 1] - 1
    count == b.rows.out_offsets[n + 1] - 1 || return false
    return view(a.rows.out_offsets, 1:(n + 1)) == view(b.rows.out_offsets, 1:(n + 1)) &&
           view(a.rows.out_targets, 1:count) == view(b.rows.out_targets, 1:count) &&
           view(a.rows.out_weights, 1:count) == view(b.rows.out_weights, 1:count)
end
Base.:(==)(a::DirectedSparseGCGraph, b::DirectedSparseGCGraph) = isequal(a, b)
function Base.hash(graph::DirectedSparseGCGraph, h::UInt)
    n = graph.num_vertices
    count = graph.rows.out_offsets[n + 1] - 1
    h = hash(DirectedSparseGCGraph, h)
    h = hash(n, h)
    h = hash(view(graph.rows.out_offsets, 1:(n + 1)), h)
    h = hash(view(graph.rows.out_targets, 1:count), h)
    return hash(view(graph.rows.out_weights, 1:count), h)
end

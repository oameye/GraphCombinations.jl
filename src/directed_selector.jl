# --- Deterministic structural kernel selection for simple directed graphs ---

"""
    DirectedSimpleCanonicalizationWorkspace(capacity)

Reusable workspace for `canonicalize_directed_simple!` on graphs with at most `capacity`
vertices. It holds the prepared one-word and multi-word kernels lazily so each graph allocates
only the kernel it uses.
"""
struct DirectedSimpleCanonicalizationWorkspace
    capacity::Int
    general::DirectedCanonicalizationWorkspace
    queue::Vector{DirectedQueueRefinementScratch}
    packed64::Vector{Packed64RefinementScratch}
    packed128::Vector{Packed128RefinementScratch}
    packed256::Vector{Packed256RefinementScratch}
    packed512::Vector{Packed512RefinementScratch}
end

function DirectedSimpleCanonicalizationWorkspace(capacity::Integer)
    cap = Int(capacity)
    return DirectedSimpleCanonicalizationWorkspace(
        cap,
        DirectedCanonicalizationWorkspace(cap),
        DirectedQueueRefinementScratch[],
        Packed64RefinementScratch[],
        Packed128RefinementScratch[],
        Packed256RefinementScratch[],
        Packed512RefinementScratch[],
    )
end

@inline function _ensure_queue!(
    workspace::DirectedSimpleCanonicalizationWorkspace
)::DirectedQueueRefinementScratch
    if isempty(workspace.queue)
        push!(workspace.queue, DirectedQueueRefinementScratch(workspace.capacity))
    end
    return @inbounds workspace.queue[1]
end

@inline function _ensure_packed64!(
    workspace::DirectedSimpleCanonicalizationWorkspace
)::Packed64RefinementScratch
    if isempty(workspace.packed64)
        push!(workspace.packed64, Packed64RefinementScratch(workspace.capacity))
    end
    return @inbounds workspace.packed64[1]
end

@inline function _ensure_packed128!(
    workspace::DirectedSimpleCanonicalizationWorkspace
)::Packed128RefinementScratch
    if isempty(workspace.packed128)
        push!(workspace.packed128, Packed128RefinementScratch(workspace.capacity))
    end
    return @inbounds workspace.packed128[1]
end

@inline function _ensure_packed256!(
    workspace::DirectedSimpleCanonicalizationWorkspace
)::Packed256RefinementScratch
    if isempty(workspace.packed256)
        push!(workspace.packed256, Packed256RefinementScratch(workspace.capacity))
    end
    return @inbounds workspace.packed256[1]
end

@inline function _ensure_packed512!(
    workspace::DirectedSimpleCanonicalizationWorkspace
)::Packed512RefinementScratch
    if isempty(workspace.packed512)
        push!(workspace.packed512, Packed512RefinementScratch(workspace.capacity))
    end
    return @inbounds workspace.packed512[1]
end

"""
    canonicalize_directed_simple!(buffer, workspace, graph, vertex_colors)

Canonicalize a colored directed graph exactly with the fastest prepared kernel for its structure.
Simple graphs with at most 64 vertices use the one-word packed McKay-DFS kernel; graphs with
repeated edges or more than 64 vertices use the general search of `canonicalize_directed!` with
splitter-queue refinement. Every route returns an exact canonical image with its old-to-canonical
witness and automorphism order.

The caller owns `buffer` and `workspace`; repeated warmed calls reuse all search scratch.
"""
function canonicalize_directed_simple!(
    buffer::DirectedCanonicalizationBuffer,
    workspace::DirectedSimpleCanonicalizationWorkspace,
    graph::DirectedGCGraph,
    vertex_colors::AbstractVector{<:Integer},
)::DirectedCanonicalizationBuffer
    n = graph.num_vertices
    general = workspace.general
    n <= length(general.colors) ||
        throw(ArgumentError("graph has more vertices than the workspace capacity."))
    length(vertex_colors) == n ||
        throw(ArgumentError("vertex_colors must have one entry per vertex."))
    _check_directed_workspace_capacity(buffer, general, graph)
    if iszero(n)
        buffer.automorphism_order = 1
        buffer.num_vertices = 0
        return buffer
    end
    if n <= 64
        p64 = _ensure_packed64!(workspace)
        if _pb_prepare_dense!(p64, graph)
            return _canonicalize_directed_packed!(buffer, general, p64, n, vertex_colors)
        end
    end
    return _canonicalize_directed_queue!(buffer, workspace, graph, vertex_colors)
end

function canonicalize_directed_simple!(
    buffer::DirectedCanonicalizationBuffer,
    workspace::DirectedSimpleCanonicalizationWorkspace,
    graph::DirectedSparseGCGraph,
    vertex_colors::AbstractVector{<:Integer},
)::DirectedCanonicalizationBuffer
    n = graph.num_vertices
    general = workspace.general
    n <= length(general.colors) ||
        throw(ArgumentError("graph has more vertices than the workspace capacity."))
    length(vertex_colors) == n ||
        throw(ArgumentError("vertex_colors must have one entry per vertex."))
    _check_directed_workspace_capacity(buffer, general, graph)
    if iszero(n)
        buffer.automorphism_order = 1
        buffer.num_vertices = 0
        return buffer
    end
    if n <= 64 && _directed_sparse_simple(graph)
        p64 = _ensure_packed64!(workspace)
        _pb_prepare_sparse!(p64, graph.rows, n)
        return _canonicalize_directed_packed!(buffer, general, p64, n, vertex_colors)
    end
    return _canonicalize_directed_queue!(
        buffer, workspace, graph.rows, graph, vertex_colors
    )
end

"""
Exact canonicalization of any directed multigraph with the general search, refined by a
splitter queue instead of waves, on the sparse `rows` of `graph`. Its canonical images follow
their own convention, not that of `canonicalize_directed!`; witnesses and automorphism orders
are exact.
"""
function _canonicalize_directed_queue!(
    buffer::DirectedCanonicalizationBuffer,
    kernel::DirectedSimpleCanonicalizationWorkspace,
    rows::DirectedSparseRows,
    graph::G,
    vertex_colors::AbstractVector{<:Integer};
    compute_inverse::Bool=true,
    root_ready::Bool=false,
)::DirectedCanonicalizationBuffer where {G}
    workspace = kernel.general
    scratch = _ensure_queue!(kernel)
    n = graph.num_vertices
    length(vertex_colors) == n ||
        throw(ArgumentError("vertex_colors must have one entry per vertex."))
    _check_directed_workspace_capacity(buffer, workspace, graph)
    length(scratch.lab) >= n ||
        throw(DimensionMismatch("directed queue refinement scratch capacity is too small"))
    if !root_ready
        @inbounds for vertex in 1:n
            workspace.colors[vertex] = Int(vertex_colors[vertex])
        end
        _start_directed_workspace_search!(workspace, n)
        _directed_workspace_initialize_colors!(workspace, n)
    end
    if !root_ready && 65 <= n <= 128 && rows.simple
        p128 = _ensure_packed128!(kernel)
        _pb_prepare_sparse!(p128, rows, n)
        _search_directed_partition_workspace!(
            _DirectedPackedRefine(p128), workspace, _PackedGraphRef(n), 1, true, 0
        )
    elseif !root_ready &&
        129 <= n <= 256 &&
        rows.simple &&
        (!rows.symmetric || rows.edges_per_vertex > 4)
        p256 = _ensure_packed256!(kernel)
        _pb_prepare_sparse!(p256, rows, n)
        _search_directed_partition_workspace!(
            _DirectedPackedRefine(p256), workspace, _PackedGraphRef(n), 1, true, 0
        )
    elseif !root_ready &&
        257 <= n <= 512 &&
        rows.simple &&
        (!rows.symmetric ? rows.edges_per_vertex > 8 : rows.edges_per_vertex > 12)
        p512 = _ensure_packed512!(kernel)
        _pb_prepare_sparse!(p512, rows, n)
        _search_directed_partition_workspace!(
            _DirectedPackedRefine(p512), workspace, _PackedGraphRef(n), 1, true, 0
        )
    else
        workspace.skip_root_refine = root_ready
        try
            _search_directed_partition_workspace!(
                _DirectedQueueRefine(scratch, rows), workspace, graph, 1, true, 0
            )
        finally
            workspace.skip_root_refine = false
        end
    end
    workspace.has_best ||
        error("Internal error: directed canonical search produced no candidate.")
    _directed_queue_write_buffer!(
        buffer,
        rows,
        n,
        workspace.best_inverse_mapping,
        _directed_reported_order(workspace),
        compute_inverse,
    )
    return buffer
end

function _canonicalize_directed_queue!(
    buffer::DirectedCanonicalizationBuffer,
    kernel::DirectedSimpleCanonicalizationWorkspace,
    graph::DirectedGCGraph,
    vertex_colors::AbstractVector{<:Integer},
)::DirectedCanonicalizationBuffer
    scratch = _ensure_queue!(kernel)
    length(scratch.lab) >= graph.num_vertices ||
        throw(DimensionMismatch("directed queue refinement scratch capacity is too small"))
    _directed_queue_prepare!(scratch.rows, scratch.cursor, graph)
    return _canonicalize_directed_queue!(buffer, kernel, scratch.rows, graph, vertex_colors)
end

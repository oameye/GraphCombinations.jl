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
        if _packed64_prepare_dense!(p64, graph)
            return _canonicalize_directed_packed64!(buffer, general, p64, n, vertex_colors)
        end
    end
    return _canonicalize_directed_queue!(
        buffer, general, _ensure_queue!(workspace), graph, vertex_colors
    )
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
        _packed64_prepare_sparse!(p64, graph.rows, n)
        return _canonicalize_directed_packed64!(buffer, general, p64, n, vertex_colors)
    end
    return _canonicalize_directed_queue!(
        buffer, general, _ensure_queue!(workspace), graph.rows, graph, vertex_colors
    )
end

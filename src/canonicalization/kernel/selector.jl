# --- Deterministic structural kernel selection for directed canonicalization ---

"""
    DirectedSimpleCanonicalizationWorkspace(capacity)

Reusable workspace holding the prepared packed and sparse-queue refinement kernels lazily
for graphs with at most `capacity` vertices.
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

@inline function ensure_queue!(
    workspace::DirectedSimpleCanonicalizationWorkspace
)::DirectedQueueRefinementScratch
    if isempty(workspace.queue)
        push!(workspace.queue, DirectedQueueRefinementScratch(workspace.capacity))
    end
    return @inbounds workspace.queue[1]
end

@inline function ensure_packed64!(
    workspace::DirectedSimpleCanonicalizationWorkspace
)::Packed64RefinementScratch
    if isempty(workspace.packed64)
        push!(workspace.packed64, Packed64RefinementScratch(workspace.capacity))
    end
    return @inbounds workspace.packed64[1]
end

@inline function ensure_packed128!(
    workspace::DirectedSimpleCanonicalizationWorkspace
)::Packed128RefinementScratch
    if isempty(workspace.packed128)
        push!(workspace.packed128, Packed128RefinementScratch(workspace.capacity))
    end
    return @inbounds workspace.packed128[1]
end

@inline function ensure_packed256!(
    workspace::DirectedSimpleCanonicalizationWorkspace
)::Packed256RefinementScratch
    if isempty(workspace.packed256)
        push!(workspace.packed256, Packed256RefinementScratch(workspace.capacity))
    end
    return @inbounds workspace.packed256[1]
end

@inline function ensure_packed512!(
    workspace::DirectedSimpleCanonicalizationWorkspace
)::Packed512RefinementScratch
    if isempty(workspace.packed512)
        push!(workspace.packed512, Packed512RefinementScratch(workspace.capacity))
    end
    return @inbounds workspace.packed512[1]
end

"""
Exact canonicalization of any directed multigraph with the general search, refined by a
splitter queue on the sparse `rows`. Witnesses and automorphism orders are exact.
"""
function canonicalize_directed_queue!(
    buffer::DirectedCanonicalizationBuffer,
    kernel::DirectedSimpleCanonicalizationWorkspace,
    rows::DirectedSparseRows,
    vertex_colors::AbstractVector{<:Integer};
    compute_inverse::Bool=true,
    root_ready::Bool=false,
)::DirectedCanonicalizationBuffer
    workspace = kernel.general
    scratch = ensure_queue!(kernel)
    n = rows.num_vertices
    length(vertex_colors) == n ||
        throw(ArgumentError("vertex_colors must have one entry per vertex."))
    check_directed_workspace_capacity(buffer, workspace, rows)
    length(scratch.lab) >= n ||
        throw(DimensionMismatch("directed queue refinement scratch capacity is too small"))
    if !root_ready
        @inbounds for vertex in 1:n
            workspace.colors[vertex] = Int(vertex_colors[vertex])
        end
        start_directed_workspace_search!(workspace, n)
        directed_workspace_initialize_colors!(workspace, n)
    end
    workspace.skip_root_refine = root_ready
    try
        search_directed_partition_workspace!(
            DirectedQueueRefine(scratch, rows), workspace, rows, 1, true, 0
        )
    finally
        workspace.skip_root_refine = false
    end
    workspace.has_best ||
        error("Internal error: directed canonical search produced no candidate.")
    return write_directed_buffer!(
        buffer,
        n,
        workspace.best_inverse_mapping,
        directed_reported_order(workspace),
        compute_inverse,
    )
end

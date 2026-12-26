# --- Deterministic structural kernel selection for simple directed graphs ---

"""
    DirectedSimpleCanonicalizationWorkspace(capacity; frontier_capacity=max(256, 16 * min(capacity, 64)))

Reusable workspace for `canonicalize_directed_simple!` on graphs with at most `capacity`
vertices. It holds both one-word kernels: the recursive stabilizer kernel and the levelwise
kernel. `frontier_capacity` is the initial number of levelwise search nodes stored per level;
the workspace grows it when a search needs more, so it only affects memory and the first call.
"""
struct DirectedSimpleCanonicalizationWorkspace
    capacity::Int
    frontier_capacity::Int
    recursive::DirectedRecursive.PackedRecursiveStabilizerWorkspace
    levelwise::Vector{DirectedLevelwise.PackedLevelwiseIncrementalWorkspace}
    queue::Vector{DirectedQueueRefinementScratch}
    # Multiplicity matrix of a sparse input graph with at most 64 vertices (allocated lazily).
    dense::Vector{Int}
end

function DirectedSimpleCanonicalizationWorkspace(
    capacity::Integer; frontier_capacity::Integer=max(256, 16 * clamp(Int(capacity), 1, 64))
)
    cap = Int(capacity)
    return DirectedSimpleCanonicalizationWorkspace(
        cap,
        Int(frontier_capacity),
        DirectedRecursive.PackedRecursiveStabilizerWorkspace(cap),
        DirectedLevelwise.PackedLevelwiseIncrementalWorkspace[],
        DirectedQueueRefinementScratch[],
        Int[],
    )
end

@inline function _ensure_levelwise!(
    workspace::DirectedSimpleCanonicalizationWorkspace
)::DirectedLevelwise.PackedLevelwiseIncrementalWorkspace
    if isempty(workspace.levelwise)
        push!(
            workspace.levelwise,
            DirectedLevelwise.PackedLevelwiseIncrementalWorkspace(
                min(workspace.capacity, 64); frontier_capacity=workspace.frontier_capacity
            ),
        )
    end
    return @inbounds workspace.levelwise[1]
end

@inline function _ensure_queue!(
    workspace::DirectedSimpleCanonicalizationWorkspace
)::DirectedQueueRefinementScratch
    if isempty(workspace.queue)
        push!(workspace.queue, DirectedQueueRefinementScratch(workspace.capacity))
    end
    return @inbounds workspace.queue[1]
end

@inline function _directed_has_loop(graph::DirectedGCGraph)::Bool
    n = graph.num_vertices
    @inbounds for vertex in 1:n
        iszero(graph.multiplicities[_directed_slot(vertex, vertex, n)]) || return true
    end
    return false
end

"""
    canonicalize_directed_simple!(buffer, workspace, graph, vertex_colors)

Canonicalize a colored directed graph exactly with the fastest prepared kernel for its structure.
Simple graphs with at most 64 vertices use a one-word kernel chosen from isomorphism-invariant
properties of the graph, so the result is canonical. If refinement alone makes the partition of
a loop-free graph discrete, that partition is the result. Graphs with loops, and graphs whose
refined non-singleton cells are all classes of mutual exact twins (as in complete and empty
graphs), use the recursive stabilizer kernel; all others use the levelwise kernel. Graphs with repeated edges
or more than 64 vertices use the general search of `canonicalize_directed!` with splitter-queue
refinement. Every route returns an exact canonical image with its old-to-canonical witness and
automorphism order. The routes refine in other orders than `canonicalize_directed!`, so on many
graphs their canonical images differ from its images; the automorphism order is always the
same.

The caller owns `buffer` and `workspace`; repeated warmed calls reuse all search scratch.
"""
function canonicalize_directed_simple!(
    buffer::DirectedCanonicalizationBuffer,
    workspace::DirectedSimpleCanonicalizationWorkspace,
    graph::DirectedGCGraph,
    vertex_colors::AbstractVector{<:Integer},
)::DirectedCanonicalizationBuffer
    recursive = workspace.recursive
    general = recursive.packed.workspace
    graph.num_vertices <= length(general.colors) ||
        throw(ArgumentError("graph has more vertices than the workspace capacity."))
    length(vertex_colors) == graph.num_vertices ||
        throw(ArgumentError("vertex_colors must have one entry per vertex."))
    _check_directed_workspace_capacity(buffer, general, graph)
    if !_prepare_packed_directed_rows!(recursive.packed, graph)
        return _canonicalize_directed_queue!(
            buffer, general, _ensure_queue!(workspace), graph, vertex_colors
        )
    end
    return _canonicalize_directed_simple_packed!(
        Returns(nothing), buffer, workspace, graph, vertex_colors, _directed_has_loop(graph)
    )
end

# The one-word kernels on prepared packed rows. Only the recursive kernel, which every graph
# with a loop takes, reads the graph's matrix: `fill_matrix!()` writes it first.
function _canonicalize_directed_simple_packed!(
    fill_matrix!::F,
    buffer::DirectedCanonicalizationBuffer,
    workspace::DirectedSimpleCanonicalizationWorkspace,
    graph::DirectedGCGraph,
    vertex_colors::AbstractVector{<:Integer},
    has_loop::Bool,
)::DirectedCanonicalizationBuffer where {F}
    recursive = workspace.recursive
    general = recursive.packed.workspace
    root = if has_loop
        fill_matrix!()
        # The recursive kernel's own root step: a discrete root is its only leaf.
        DirectedRecursive.recursive_discrete_root!(
            buffer, recursive, graph, vertex_colors
        ) && return buffer
        -1
    else
        DirectedRecursive.recursive_root_class(recursive, graph, vertex_colors)
    end
    if iszero(root)
        # The refined root partition is discrete: it is the only leaf of every kernel.
        @inbounds for position in 1:(graph.num_vertices)
            general.best_inverse_mapping[position] =
                trailing_zeros(recursive.packed.start_masks[position]) + 1
        end
        _write_directed_buffer_packed!(
            buffer, recursive.packed, graph, general.best_inverse_mapping, 1
        )
        return buffer
    elseif root < 0
        has_loop || fill_matrix!()
        return DirectedRecursive.canonicalize_recursive_prepared!(
            buffer, recursive, graph, vertex_colors
        )
    end
    # A loop-free simple graph: the levelwise kernel reuses the prepared rows.
    levelwise = _ensure_levelwise!(workspace)
    DirectedLevelwise.levelwise_copy_rows!(
        levelwise.orbit.base, recursive.packed, graph.num_vertices
    )
    return DirectedLevelwise.levelwise_search_prepared!(
        buffer, levelwise, graph, vertex_colors
    )
end

function canonicalize_directed_simple!(
    buffer::DirectedCanonicalizationBuffer,
    workspace::DirectedSimpleCanonicalizationWorkspace,
    graph::DirectedGCGraphBuffer,
    vertex_colors::AbstractVector{<:Integer},
)::DirectedCanonicalizationBuffer
    n = graph.num_vertices
    length(vertex_colors) >= n ||
        throw(ArgumentError("vertex_colors must cover every active vertex."))
    return canonicalize_directed_simple!(
        buffer, workspace, _directed_graph_view(graph), @view(vertex_colors[1:n])
    )
end

# A simple sparse graph with at most 64 vertices is written into the workspace's matrix for the
# one-word kernels; every other sparse graph runs the general search on its own rows.
function canonicalize_directed_simple!(
    buffer::DirectedCanonicalizationBuffer,
    workspace::DirectedSimpleCanonicalizationWorkspace,
    graph::DirectedSparseGCGraph,
    vertex_colors::AbstractVector{<:Integer},
)::DirectedCanonicalizationBuffer
    n = graph.num_vertices
    general = workspace.recursive.packed.workspace
    n <= length(general.colors) ||
        throw(ArgumentError("graph has more vertices than the workspace capacity."))
    if n > 64 || !_directed_sparse_simple(graph)
        return _canonicalize_directed_queue!(
            buffer, general, _ensure_queue!(workspace), graph.rows, graph, vertex_colors
        )
    end
    length(vertex_colors) == n ||
        throw(ArgumentError("vertex_colors must have one entry per vertex."))
    dense = workspace.dense
    length(dense) < n * n && resize!(dense, min(workspace.capacity, 64)^2)
    rows = graph.rows
    matrix = DirectedGCGraph(n, dense)
    _check_directed_workspace_capacity(buffer, general, matrix)
    # The packed rows come from the sparse rows; the matrix is written only if the recursive
    # kernel runs.
    packed = workspace.recursive.packed
    has_loop = false
    @inbounds for vertex in 1:n
        packed.in_rows[vertex] = 0
    end
    @inbounds for source in 1:n
        row = UInt64(0)
        source_bit = _packed_directed_vertex_bit(source)
        for edge in rows.out_offsets[source]:(rows.out_offsets[source + 1] - 1)
            target = rows.out_targets[edge]
            has_loop |= target == source
            row |= _packed_directed_vertex_bit(target)
            packed.in_rows[target] |= source_bit
        end
        packed.out_rows[source] = row
    end
    fill_matrix! =
        () -> begin
            fill!(view(dense, 1:(n * n)), 0)
            @inbounds for source in 1:n
                offset = (source - 1) * n
                for edge in rows.out_offsets[source]:(rows.out_offsets[source + 1] - 1)
                    dense[offset + rows.out_targets[edge]] = rows.out_weights[edge]
                end
            end
            return nothing
        end
    return _canonicalize_directed_simple_packed!(
        fill_matrix!, buffer, workspace, matrix, vertex_colors, has_loop
    )
end

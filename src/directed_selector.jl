# --- Deterministic structural kernel selection for simple directed graphs ---

"""
    DirectedSimpleCanonicalizationWorkspace(capacity; frontier_capacity=max(256, 16 * capacity))

Reusable workspace for `canonicalize_directed_simple!` on graphs with at most `capacity`
vertices. It holds both one-word kernels: the recursive stabilizer kernel and the levelwise
kernel. `frontier_capacity` is the initial number of levelwise search nodes stored per level;
the workspace grows it when a search needs more, so it only affects memory and the first call.
"""
struct DirectedSimpleCanonicalizationWorkspace
    recursive::DirectedRecursive.PackedRecursiveStabilizerWorkspace
    levelwise::DirectedLevelwise.PackedLevelwiseIncrementalWorkspace
end

function DirectedSimpleCanonicalizationWorkspace(
    capacity::Integer; frontier_capacity::Integer=max(256, 16 * max(Int(capacity), 1))
)
    return DirectedSimpleCanonicalizationWorkspace(
        DirectedRecursive.PackedRecursiveStabilizerWorkspace(capacity),
        DirectedLevelwise.PackedLevelwiseIncrementalWorkspace(capacity; frontier_capacity),
    )
end

# A partition still unresolved after this many individualizations on the first search path
# marks the deep symmetric regime in which the levelwise kernel wins (hard-corpus crossover).
const _SELECTOR_SHALLOW_DEPTH = 2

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
Simple graphs with at most 64 vertices use a one-word kernel chosen deterministically from the
graph. If refinement alone makes the partition discrete, that partition is the result. The
recursive stabilizer kernel handles graphs with loops, root target cells holding exact twins,
and graphs whose first search path becomes discrete within two individualizations; the levelwise
kernel handles the rest. Graphs with repeated edges or more than 64 vertices use
the general `canonicalize_directed!` kernel. Every route writes the same old-to-canonical
witness, inverse order, canonical image, and automorphism order as `canonicalize_directed!`, so
the choice affects only speed.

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
        return canonicalize_directed!(buffer, general, graph, vertex_colors)
    end
    depth = if _directed_has_loop(graph)
        -1
    else
        DirectedRecursive.recursive_probe_depth(
            recursive, graph, vertex_colors, _SELECTOR_SHALLOW_DEPTH
        )
    end
    if iszero(depth)
        # The refined root partition is discrete: it is the only leaf of every kernel.
        @inbounds for vertex in 1:(graph.num_vertices)
            general.best_inverse_mapping[general.color_stack[vertex, 1]] = vertex
        end
        _write_directed_buffer!(buffer, graph, general.best_inverse_mapping, 1)
        return buffer
    elseif depth <= _SELECTOR_SHALLOW_DEPTH
        return DirectedRecursive.canonicalize_recursive_prepared!(
            buffer, recursive, graph, vertex_colors
        )
    end
    return DirectedLevelwise.canonicalize_levelwise_incremental!(
        buffer, workspace.levelwise, graph, vertex_colors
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

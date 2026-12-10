import GraphCombinations as GC

mutable struct IncrementalRefinementTraceWorkspace
    packed::GC.PackedDirectedCanonicalizationWorkspace
    trace::Vector{Int}
    trace_length::Int
    split_events::Int
end

function IncrementalRefinementTraceWorkspace(capacity::Integer)
    n = Int(capacity)
    n >= 0 || throw(ArgumentError("capacity must be non-negative"))
    # A successful cell split strictly increases the number of cells.  The
    # event payload can nevertheless be quadratic because each split records
    # all fragments.  This generous bound keeps the prepared path
    # allocation-free for the one-word regime.
    trace_capacity = max(64, 16 * max(n, 1)^2 + 32 * max(n, 1) + 64)
    return IncrementalRefinementTraceWorkspace(
        GC.PackedDirectedCanonicalizationWorkspace(n), zeros(Int, trace_capacity), 0, 0
    )
end

@inline function trace_event_push!(
    traced::IncrementalRefinementTraceWorkspace, value::Int
)::Nothing
    next = traced.trace_length + 1
    next <= length(traced.trace) || error("incremental refinement trace capacity exhausted")
    @inbounds traced.trace[next] = value
    traced.trace_length = next
    return nothing
end

function trace_event_reset!(traced::IncrementalRefinementTraceWorkspace)::Nothing
    traced.trace_length = 0
    traced.split_events = 0
    return nothing
end

function trace_record_split!(
    traced::IncrementalRefinementTraceWorkspace,
    color::Int,
    count::Int,
    next_color::Int,
    fragments::Int,
)::Nothing
    packed = traced.packed
    # Tag 3 = one cell split.  Record only canonical partition coordinates and
    # invariant directed-count keys/sizes, never original vertex identities.
    trace_event_push!(traced, 3)
    trace_event_push!(traced, color)
    trace_event_push!(traced, count)
    trace_event_push!(traced, next_color + 1)
    trace_event_push!(traced, fragments)
    @inbounds for index in 1:fragments
        trace_event_push!(traced, packed.fragment_keys[index])
        trace_event_push!(traced, count_ones(packed.fragment_masks[index]))
    end
    traced.split_events += 1
    return nothing
end

# Packed rows must already be prepared by `levelwise_prepare_rows!`.
function prepare_traced_partition!(
    traced::IncrementalRefinementTraceWorkspace,
    graph::GC.DirectedGCGraph,
    colors::AbstractVector{<:Integer},
)::Nothing
    n = graph.num_vertices
    length(colors) == n || error("one color required per vertex")
    packed = traced.packed
    workspace = packed.workspace
    @inbounds for vertex in 1:n
        workspace.colors[vertex] = Int(colors[vertex])
    end
    GC._reset_directed_workspace_search!(workspace)
    packed.active_splitter_steps = 0
    packed.active_cell_splits = 0
    GC._directed_workspace_initialize_colors!(workspace, n)
    trace_event_reset!(traced)
    return nothing
end

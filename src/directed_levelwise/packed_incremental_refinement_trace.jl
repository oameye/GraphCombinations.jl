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

function traced_refine_splitter!(
    traced::IncrementalRefinementTraceWorkspace,
    graph::GC.DirectedGCGraph,
    splitter_mask::UInt64,
    splitter_index::Int,
)::UInt64
    packed = traced.packed
    # Tag 2 = splitter application.  The splitter index is its canonical
    # position in the active wave; the mask itself is intentionally absent.
    trace_event_push!(traced, 2)
    trace_event_push!(traced, splitter_index)
    trace_event_push!(traced, count_ones(splitter_mask))
    trace_event_push!(traced, GC._packed_directed_num_cells(packed))
    record =
        (old_rank, count, new_rank, fragments) ->
            trace_record_split!(traced, old_rank, count, new_rank - 1, fragments)
    return GC._packed_directed_split_step!(record, packed, graph, splitter_mask)
end

function traced_refine!(
    traced::IncrementalRefinementTraceWorkspace, graph::GC.DirectedGCGraph, depth::Int
)::Nothing
    packed = traced.packed
    workspace = packed.workspace
    n = graph.num_vertices
    iszero(n) && return nothing

    active_count = GC._packed_directed_cells_from_stack!(packed, graph, depth)
    initial_starts = packed.cell_starts
    @inbounds for index in 1:active_count
        packed.active_masks[index] = packed.cell_masks[index]
    end

    wave = 0
    while active_count > 0
        wave += 1
        # Tag 1 = active splitter wave.
        trace_event_push!(traced, 1)
        trace_event_push!(traced, wave)
        trace_event_push!(traced, active_count)
        trace_event_push!(traced, GC._packed_directed_num_cells(packed))

        split_members = UInt64(0)
        @inbounds for index in 1:active_count
            split_members |= traced_refine_splitter!(
                traced, graph, packed.active_masks[index], index
            )
        end
        workspace.refinement_rounds += 1
        iszero(split_members) && break
        active_count = GC._packed_directed_next_active!(packed, split_members)
    end

    trace_event_push!(traced, 0) # end-of-refinement sentinel
    trace_event_push!(
        traced, GC._packed_directed_cells_to_stack!(packed, depth, initial_starts)
    )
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

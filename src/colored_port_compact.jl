# --- Compact weighted colored-port traversal (#158, provenance #150) ---
#
# A state of layer `m` is one `Vector{Int}`:
#
#     [e₁ ≤ … ≤ eₘ | residual source counts | residual target counts]
#
# where `eᵢ` are edge indices ordered like `isless(::ColoredPortEdge, ::ColoredPortEdge)` and the count blocks
# use the vertex-fast layout of `_PortStateKey`. The order on these vectors is therefore the order
# on `_PortStateKey`, and the traversal returns the same canonical completions, weights and
# statistics as `_weighted_port_matchings_with_stats`, which remains the independent oracle.

struct _CompactPortLayout
    num_vertices::Int
    num_source_colors::Int
    num_target_colors::Int
    source_length::Int
    target_length::Int
end

function _CompactPortLayout(problem::_PortMatchingProblem)::_CompactPortLayout
    num_vertices = length(problem.vertex_colors)
    num_source_colors = size(problem.source_ports, 2)
    num_target_colors = size(problem.target_ports, 2)
    return _CompactPortLayout(
        num_vertices,
        num_source_colors,
        num_target_colors,
        num_vertices * num_source_colors,
        num_vertices * num_target_colors,
    )
end

@inline function _compact_port_edge_index(
    layout::_CompactPortLayout,
    source_vertex::Int,
    target_vertex::Int,
    source_color::Int,
    target_color::Int,
)::Int
    n = layout.num_vertices
    return (
        ((source_vertex - 1) * n + (target_vertex - 1)) * layout.num_source_colors +
        (source_color - 1)
    ) * layout.num_target_colors + target_color
end

function _compact_port_edge(layout::_CompactPortLayout, index::Int)::ColoredPortEdge
    rest, target_color = divrem(index - 1, layout.num_target_colors)
    rest, source_color = divrem(rest, layout.num_source_colors)
    source_vertex, target_vertex = divrem(rest, layout.num_vertices)
    return ColoredPortEdge(
        source_vertex + 1, target_vertex + 1, source_color + 1, target_color + 1
    )
end

"""
Compiled induced actions of every admissibility-preserving automorphism: the old -> new edge-index
table and the shared vertex-block coordinate actions for the residual counts.
"""
struct _CompactPortActions
    edge_tables::Matrix{Int}
    count_actions::Vector{_PortCanonicalizationAction}
end

function _CompactPortActions(
    problem::_PortMatchingProblem, layout::_CompactPortLayout
)::_CompactPortActions
    automorphisms = _port_automorphisms(problem)
    count_actions = _port_canonicalization_actions(problem, automorphisms)
    n = layout.num_vertices
    num_edges = n * n * layout.num_source_colors * layout.num_target_colors
    edge_tables = Matrix{Int}(undef, num_edges, length(automorphisms))
    @inbounds for (action, mapping) in pairs(automorphisms)
        for source_vertex in 1:n, target_vertex in 1:n
            for source_color in 1:(layout.num_source_colors),
                target_color in 1:(layout.num_target_colors)

                old_index = _compact_port_edge_index(
                    layout, source_vertex, target_vertex, source_color, target_color
                )
                edge_tables[old_index, action] = _compact_port_edge_index(
                    layout,
                    mapping[source_vertex],
                    mapping[target_vertex],
                    source_color,
                    target_color,
                )
            end
        end
    end
    return _CompactPortActions(edge_tables, count_actions)
end

"""Reusable scratch for one compact traversal; never aliased into dictionary keys."""
mutable struct _CompactPortWorkspace
    child::Vector{Int}
    canonical::Vector{Int}
    candidate_edges::Vector{Int}
    best_edges::Vector{Int}
end

function _CompactPortWorkspace(layout::_CompactPortLayout, num_edges::Int)
    state_length = num_edges + layout.source_length + layout.target_length
    return _CompactPortWorkspace(
        Vector{Int}(undef, state_length),
        Vector{Int}(undef, state_length),
        Vector{Int}(undef, num_edges),
        Vector{Int}(undef, num_edges),
    )
end

function _prepare_compact_port_workspace!(
    workspace::_CompactPortWorkspace, layout::_CompactPortLayout, num_edges::Int
)::Nothing
    state_length = num_edges + layout.source_length + layout.target_length
    resize!(workspace.child, state_length)
    resize!(workspace.canonical, state_length)
    resize!(workspace.candidate_edges, num_edges)
    resize!(workspace.best_edges, num_edges)
    return nothing
end

@inline function _write_compact_port_edges!(
    destination::Vector{Int},
    state::Vector{Int},
    num_edges::Int,
    edge_tables::Matrix{Int},
    action::Int,
)::Nothing
    @inbounds for i in 1:num_edges
        value = edge_tables[state[i], action]
        j = i - 1
        while j >= 1 && value < destination[j]
            destination[j + 1] = destination[j]
            j -= 1
        end
        destination[j + 1] = value
    end
    return nothing
end

"""
Map the edges of `state` under `action` into `candidate` and compare their sorted image with the
sorted `best` edges. The image is sorted by selection with early exit: a candidate is rejected at
the first sorted position where it exceeds `best`, without sorting the rest. Returns `-1` (and a
fully sorted `candidate`) when the candidate is smaller, `1` when it is larger, `0` when equal.
"""
@inline function _compare_compact_port_edges!(
    candidate::Vector{Int},
    best::Vector{Int},
    state::Vector{Int},
    num_edges::Int,
    edge_tables::Matrix{Int},
    action::Int,
)::Int
    @inbounds for i in 1:num_edges
        candidate[i] = edge_tables[state[i], action]
    end
    @inbounds for position in 1:num_edges
        smallest = position
        for i in (position + 1):num_edges
            candidate[i] < candidate[smallest] && (smallest = i)
        end
        candidate[position], candidate[smallest] = candidate[smallest], candidate[position]
        candidate[position] == best[position] && continue
        candidate[position] > best[position] && return 1
        _insertion_sort_tail!(candidate, position + 1, num_edges)
        return -1
    end
    return 0
end

@inline function _insertion_sort_tail!(values::Vector{Int}, first::Int, last::Int)::Nothing
    @inbounds for i in (first + 1):last
        value = values[i]
        j = i - 1
        while j >= first && value < values[j]
            values[j + 1] = values[j]
            j -= 1
        end
        values[j + 1] = value
    end
    return nothing
end

"""
Write the canonical form of `state` (with `num_edges` edges) into `workspace.canonical`. Ties are
broken exactly as in `_canonicalize_port_state`: sorted edges, then source counts, then target
counts, each lexicographically smaller.
"""
function _canonicalize_compact_port_state!(
    workspace::_CompactPortWorkspace,
    state::Vector{Int},
    num_edges::Int,
    actions::_CompactPortActions,
    layout::_CompactPortLayout,
)::Vector{Int}
    source_range = (num_edges + 1):(num_edges + layout.source_length)
    target_range = (last(source_range) + 1):length(state)
    sources = view(state, source_range)
    targets = view(state, target_range)
    count_actions = actions.count_actions

    best = 1
    _write_compact_port_edges!(
        workspace.best_edges, state, num_edges, actions.edge_tables, best
    )
    @inbounds for action in 2:length(count_actions)
        order = _compare_compact_port_edges!(
            workspace.candidate_edges,
            workspace.best_edges,
            state,
            num_edges,
            actions.edge_tables,
            action,
        )
        if iszero(order)
            order = _compare_coordinate_actions(
                sources,
                count_actions[action].source_counts,
                count_actions[best].source_counts,
                Val(false),
            )
        end
        if iszero(order)
            order = _compare_coordinate_actions(
                targets,
                count_actions[action].target_counts,
                count_actions[best].target_counts,
                Val(false),
            )
        end
        if order < 0
            workspace.candidate_edges, workspace.best_edges = workspace.best_edges,
            workspace.candidate_edges
            best = action
        end
    end

    canonical = workspace.canonical
    copyto!(canonical, 1, workspace.best_edges, 1, num_edges)
    _write_coordinate_action!(
        view(canonical, source_range), sources, count_actions[best].source_counts
    )
    _write_coordinate_action!(
        view(canonical, target_range), targets, count_actions[best].target_counts
    )
    return canonical
end

@inline function _first_remaining_compact_source(
    state::Vector{Int}, num_edges::Int, layout::_CompactPortLayout
)::_PortSourceCursor
    n = layout.num_vertices
    @inbounds for vertex in 1:n, color in 1:(layout.num_source_colors)
        state[num_edges + vertex + (color - 1) * n] > 0 &&
            return _PortSourceCursor(true, vertex, color)
    end
    return _PortSourceCursor(false, 0, 0)
end

"""
Accumulate `weight` on the state equal to `canonical`. The scratch vector is only used for lookup;
a new state stores its own copy.
"""
function _accumulate_compact_port_state!(
    slots::Dict{Vector{Int},Int},
    states::Vector{Vector{Int}},
    weights::Vector{BigInt},
    canonical::Vector{Int},
    weight::BigInt,
)::Bool
    slot = get(slots, canonical, 0)
    if iszero(slot)
        key = copy(canonical)
        push!(states, key)
        push!(weights, weight)
        slots[key] = length(states)
        return false
    end
    @inbounds weights[slot] += weight
    return true
end

struct _CompactKeepAll end

@inline (::_CompactKeepAll)(::Vector{Int}, ::Int, ::_CompactPortLayout)::Bool = true

"""
Hands a raw compact child to a pruning rule as a `_PortMatchingState`. The buffer is reused for
every child, so the rule sees it only during the call.
"""
struct _CompactKeep{F}
    keep_child::F
    state::_PortMatchingState
end

function _CompactKeep(keep_child::F, problem::_PortMatchingProblem) where {F}
    state = _PortMatchingState(
        ColoredPortEdge[], similar(problem.source_ports), similar(problem.target_ports)
    )
    return _CompactKeep{F}(keep_child, state)
end

function (k::_CompactKeep)(
    child::Vector{Int}, num_edges::Int, layout::_CompactPortLayout
)::Bool
    state = k.state
    resize!(state.edges, num_edges)
    @inbounds for i in 1:num_edges
        state.edges[i] = _compact_port_edge(layout, child[i])
    end
    copyto!(state.source_ports, 1, child, num_edges + 1, layout.source_length)
    copyto!(
        state.target_ports,
        1,
        child,
        num_edges + layout.source_length + 1,
        layout.target_length,
    )
    return k.keep_child(state)
end

"""
Exact weighted colored-port traversal for the default multiplicity transport with compact states,
compiled actions and reusable scratch. Same results and statistics as
`_weighted_port_matchings_with_stats(problem)`.
"""
function _weighted_port_matchings_compact_with_stats(
    problem::_PortMatchingProblem
)::Tuple{Vector{Tuple{Vector{ColoredPortEdge},BigInt}},_PortGenerationStats}
    results, stats = _weighted_port_matchings_compact_with_stats(problem, _CompactKeepAll())
    return results,
    _PortGenerationStats(
        stats.automorphisms,
        stats.layer_states,
        stats.transitions,
        stats.canonicalization_calls,
        stats.merged_transitions,
    )
end

"""
The compact multiplicity traversal with the pruning rule `keep_child`, called on each raw child
before canonicalization. Same results and statistics as
`_weighted_port_matchings_pruned_with_stats(problem, keep_child)`.
"""
function _weighted_port_matchings_compact_with_stats(
    problem::_PortMatchingProblem, keep_child::F
)::Tuple{Vector{Tuple{Vector{ColoredPortEdge},BigInt}},_PrunedPortGenerationStats} where {F}
    layout = _CompactPortLayout(problem)
    actions = _CompactPortActions(problem, layout)
    num_actions = length(actions.count_actions)
    workspace = _CompactPortWorkspace(layout, 0)

    initial = vcat(vec(problem.source_ports), vec(problem.target_ports))
    canonical = _canonicalize_compact_port_state!(workspace, initial, 0, actions, layout)
    states = Vector{Int}[copy(canonical)]
    weights = BigInt[big(1)]
    next_slots = Dict{Vector{Int},Int}()
    next_states = Vector{Int}[]
    next_weights = BigInt[]

    layer_states = Int[1]
    transitions = 0
    canonicalization_calls = 1
    merged_transitions = 0
    pruned_transitions = 0
    num_edges = 0
    target_offset = layout.source_length

    while _first_remaining_compact_source(first(states), num_edges, layout).found
        child_edges = num_edges + 1
        _prepare_compact_port_workspace!(workspace, layout, child_edges)
        child = workspace.child
        empty!(next_slots)
        empty!(next_states)
        empty!(next_weights)

        for (parent, parent_weight) in zip(states, weights)
            source = _first_remaining_compact_source(parent, num_edges, layout)
            source.found ||
                error("Internal error: compact port-matching layers are inconsistent.")
            copyto!(child, 1, parent, 1, num_edges)
            copyto!(
                child, child_edges + 1, parent, num_edges + 1, length(parent) - num_edges
            )
            source_slot =
                child_edges + source.vertex + (source.color - 1) * layout.num_vertices
            child[source_slot] -= 1

            @inbounds for target_vertex in 1:(layout.num_vertices),
                target_color in 1:(layout.num_target_colors)

                target_slot =
                    child_edges +
                    target_offset +
                    target_vertex +
                    (target_color - 1) * layout.num_vertices
                multiplicity = child[target_slot]
                iszero(multiplicity) && continue
                problem.compatibility[
                    source.vertex, source.color, target_vertex, target_color
                ] || continue

                transitions += 1
                child[child_edges] = _compact_port_edge_index(
                    layout, source.vertex, target_vertex, source.color, target_color
                )
                child[target_slot] -= 1
                if !keep_child(child, child_edges, layout)
                    pruned_transitions += 1
                    child[target_slot] += 1
                    continue
                end
                canonical = _canonicalize_compact_port_state!(
                    workspace, child, child_edges, actions, layout
                )
                canonicalization_calls += 1
                merged_transitions += Int(
                    _accumulate_compact_port_state!(
                        next_slots,
                        next_states,
                        next_weights,
                        canonical,
                        parent_weight * multiplicity,
                    ),
                )
                child[target_slot] += 1
            end
        end

        push!(layer_states, length(next_states))
        states, next_states = next_states, states
        weights, next_weights = next_weights, weights
        num_edges = child_edges
        if isempty(states)
            stats = _PrunedPortGenerationStats(
                num_actions,
                layer_states,
                transitions,
                canonicalization_calls,
                merged_transitions,
                pruned_transitions,
            )
            return Tuple{Vector{ColoredPortEdge},BigInt}[], stats
        end
    end

    results = Tuple{Vector{ColoredPortEdge},BigInt}[]
    sizehint!(results, length(states))
    for (key, weight) in zip(states, weights)
        all(iszero, view(key, (num_edges + target_offset + 1):length(key))) ||
            error("Internal error: unmatched target ports remain at completion.")
        edges = [_compact_port_edge(layout, key[i]) for i in 1:num_edges]
        iszero(weight) || push!(results, (edges, weight))
    end
    sort!(results; lt=(a, b) -> _lexless_port_edges(first(a), first(b)))
    stats = _PrunedPortGenerationStats(
        num_actions,
        layer_states,
        transitions,
        canonicalization_calls,
        merged_transitions,
        pruned_transitions,
    )
    return results, stats
end

# --- Port DAG automorphisms, canonical actions, and weighted pruned traversal ---

"""
Apply an exact induced coordinate action.

`action[output_index]` is the source coordinate copied into `output_index`. The action itself is
pure combinatorial data: callers own the meaning and ordering of the coordinates.
"""
@inline function write_coordinate_action!(
    destination::D, source::S, action::Vector{Int}
)::Nothing where {T,D<:AbstractVector{T},S<:AbstractArray{T}}
    length(destination) == length(action) ||
        error("Internal error: coordinate-action destination has the wrong size.")
    length(source) == length(action) ||
        error("Internal error: coordinate-action source has the wrong size.")
    @inbounds for output_index in eachindex(action)
        destination[output_index] = source[action[output_index]]
    end
    return nothing
end

function vertex_block_coordinate_action_from_inverse(
    inverse_mapping::Vector{Int}, num_blocks::Int
)::Vector{Int}
    num_blocks >= 0 || throw(ArgumentError("num_blocks must be non-negative."))
    num_vertices = length(inverse_mapping)
    action = Vector{Int}(undef, num_vertices * num_blocks)
    @inbounds for block in 0:(num_blocks - 1)
        offset = block * num_vertices
        for new_vertex in 1:num_vertices
            action[offset + new_vertex] = offset + inverse_mapping[new_vertex]
        end
    end
    return action
end

"""
Compile the induced action for `num_blocks` repeated vertex-coordinate blocks.

Each block is stored vertex-fast, i.e. `[v₁, …, vₙ]` followed by the next block. The returned
vector follows the output-to-source convention used by `write_coordinate_action!`.
"""
function vertex_block_coordinate_action(mapping::Vector{Int}, num_blocks::Int)::Vector{Int}
    return vertex_block_coordinate_action_from_inverse(invperm(mapping), num_blocks)
end

function vertex_color_cells(vertex_colors::Vector{Int}, num_fixed::Int)::Vector{Vector{Int}}
    first_internal = num_fixed + 1
    first_internal > length(vertex_colors) && return Vector{Vector{Int}}()

    colors = sort!(unique(vertex_colors[first_internal:end]))
    cells = Vector{Vector{Int}}()
    sizehint!(cells, length(colors))
    for color in colors
        cell = Int[]
        for vertex in first_internal:length(vertex_colors)
            vertex_colors[vertex] == color && push!(cell, vertex)
        end
        length(cell) > 1 && push!(cells, cell)
    end
    return cells
end

function collect_problem_relabelings!(
    relabelings::Vector{Vector{Int}},
    preserves::F,
    cells::Vector{Vector{Int}},
    mapping::Vector{Int},
    cell_index::Int,
)::Nothing where {F}
    if cell_index > length(cells)
        preserves(mapping) && push!(relabelings, copy(mapping))
        return nothing
    end

    cell = cells[cell_index]
    permutation = copy(cell)
    while true
        @inbounds for i in eachindex(cell)
            mapping[cell[i]] = permutation[i]
        end
        collect_problem_relabelings!(relabelings, preserves, cells, mapping, cell_index + 1)
        next_permutation!(permutation) || break
    end
    return nothing
end

function problem_relabelings(
    vertex_colors::Vector{Int}, num_fixed::Int, preserves::F
)::Vector{Vector{Int}} where {F}
    0 <= num_fixed <= length(vertex_colors) ||
        throw(ArgumentError("num_fixed must lie in 0:length(vertex_colors)."))

    mapping = collect(eachindex(vertex_colors))
    relabelings = Vector{Vector{Int}}()
    collect_problem_relabelings!(
        relabelings, preserves, vertex_color_cells(vertex_colors, num_fixed), mapping, 1
    )
    isempty(relabelings) &&
        error("Internal error: problem-preserving relabeling group is empty.")
    return relabelings
end

# Refine vertex colors into equivalence classes keyed by
# `(vertex_colors[v], source_ports[v, :], target_ports[v, :])` before enumerating permutations.
function refined_port_colors(problem::PortMatchingProblem)::Vector{Int}
    vcolors = problem.vertex_colors
    sources = problem.source_ports
    targets = problem.target_ports
    n = length(vcolors)
    ns = size(sources, 2)
    nt = size(targets, 2)
    refined = zeros(Int, n)
    next_color = 0
    @inbounds for v in 1:n
        refined[v] != 0 && continue
        next_color += 1
        refined[v] = next_color
        cv = vcolors[v]
        for w in (v + 1):n
            refined[w] == 0 || continue
            vcolors[w] == cv || continue
            same = true
            for c in 1:ns
                if sources[w, c] != sources[v, c]
                    same = false
                    break
                end
            end
            same || continue
            for c in 1:nt
                if targets[w, c] != targets[v, c]
                    same = false
                    break
                end
            end
            same && (refined[w] = next_color)
        end
    end
    return refined
end

function preserves_port_compatibility(
    compatibility::BitArray{4}, mapping::Vector{Int}
)::Bool
    @inbounds for source_vertex in axes(compatibility, 1)
        for source_color in axes(compatibility, 2)
            for target_vertex in axes(compatibility, 3)
                for target_color in axes(compatibility, 4)
                    compatibility[
                        source_vertex, source_color, target_vertex, target_color
                    ] == compatibility[
                        mapping[source_vertex],
                        source_color,
                        mapping[target_vertex],
                        target_color,
                    ] || return false
                end
            end
        end
    end
    return true
end

function port_automorphisms(problem::PortMatchingProblem)::Vector{Vector{Int}}
    return problem_relabelings(
        refined_port_colors(problem),
        0,
        Base.Fix1(preserves_port_compatibility, problem.compatibility),
    )
end

struct PortCanonicalizationAction
    mapping::Vector{Int}
    inverse::Vector{Int}
    source_counts::Vector{Int}
    target_counts::Vector{Int}
end

function port_canonicalization_actions(
    problem::PortMatchingProblem, automorphisms::Vector{Vector{Int}}
)::Vector{PortCanonicalizationAction}
    num_source_colors = size(problem.source_ports, 2)
    num_target_colors = size(problem.target_ports, 2)
    actions = Vector{PortCanonicalizationAction}(undef, length(automorphisms))
    @inbounds for i in eachindex(automorphisms)
        mapping = automorphisms[i]
        inverse = invperm(mapping)
        source_counts = vertex_block_coordinate_action_from_inverse(
            inverse, num_source_colors
        )
        target_counts = if num_target_colors == num_source_colors
            source_counts
        else
            vertex_block_coordinate_action_from_inverse(inverse, num_target_colors)
        end
        actions[i] = PortCanonicalizationAction(
            mapping, inverse, source_counts, target_counts
        )
    end
    return actions
end

@inline function compare_port_edges(
    a::Vector{ColoredPortEdge}, b::Vector{ColoredPortEdge}
)::Int
    @inbounds for i in eachindex(a, b)
        ai = a[i]
        bi = b[i]
        isequal(ai, bi) && continue
        return isless(ai, bi) ? -1 : 1
    end
    la = length(a)
    lb = length(b)
    return la < lb ? -1 : (la > lb ? 1 : 0)
end

@inline function lexless_port_edges(
    a::Vector{ColoredPortEdge}, b::Vector{ColoredPortEdge}
)::Bool
    return compare_port_edges(a, b) < 0
end

@inline function compare_int_vectors(a::Vector{Int}, b::Vector{Int})::Int
    @inbounds for i in eachindex(a, b)
        ai = a[i]
        bi = b[i]
        ai == bi && continue
        return ai < bi ? -1 : 1
    end
    la = length(a)
    lb = length(b)
    return la < lb ? -1 : (la > lb ? 1 : 0)
end

function write_mapped_port_edges!(
    destination::Vector{ColoredPortEdge}, state::PortMatchingState, mapping::Vector{Int}
)::Nothing
    @inbounds for i in eachindex(state.edges)
        edge = state.edges[i]
        destination[i] = ColoredPortEdge(
            mapping[edge.source],
            mapping[edge.target],
            edge.source_port_color,
            edge.target_port_color,
        )
    end
    heapsort_range!(destination, 1, length(destination), isless)
    return nothing
end

function mapped_port_key(
    state::PortMatchingState, action::PortCanonicalizationAction
)::PortStateKey
    edges = Vector{ColoredPortEdge}(undef, length(state.edges))
    source_ports = Vector{Int}(undef, length(state.source_ports))
    target_ports = Vector{Int}(undef, length(state.target_ports))
    write_mapped_port_edges!(edges, state, action.mapping)
    write_coordinate_action!(source_ports, state.source_ports, action.source_counts)
    write_coordinate_action!(target_ports, state.target_ports, action.target_counts)
    return PortStateKey(edges, source_ports, target_ports)
end

mutable struct PortCanonicalizationWorkspace
    edges::Vector{ColoredPortEdge}
    source_ports::Vector{Int}
    target_ports::Vector{Int}
    best_edges::Vector{ColoredPortEdge}
    best_sources::Vector{Int}
    best_targets::Vector{Int}
    canon_sources::Matrix{Int}
    canon_targets::Matrix{Int}
end

function PortCanonicalizationWorkspace(state::PortMatchingState)
    ne = length(state.edges)
    ns = length(state.source_ports)
    nt = length(state.target_ports)
    return PortCanonicalizationWorkspace(
        Vector{ColoredPortEdge}(undef, ne),
        Vector{Int}(undef, ns),
        Vector{Int}(undef, nt),
        Vector{ColoredPortEdge}(undef, ne),
        Vector{Int}(undef, ns),
        Vector{Int}(undef, nt),
        similar(state.source_ports),
        similar(state.target_ports),
    )
end

function prepare_port_workspace!(
    workspace::PortCanonicalizationWorkspace, state::PortMatchingState
)::Nothing
    ne = length(state.edges)
    ns = length(state.source_ports)
    nt = length(state.target_ports)
    length(workspace.edges) == ne || resize!(workspace.edges, ne)
    length(workspace.best_edges) == ne || resize!(workspace.best_edges, ne)
    length(workspace.source_ports) == ns || resize!(workspace.source_ports, ns)
    length(workspace.best_sources) == ns || resize!(workspace.best_sources, ns)
    length(workspace.target_ports) == nt || resize!(workspace.target_ports, nt)
    length(workspace.best_targets) == nt || resize!(workspace.best_targets, nt)
    if size(workspace.canon_sources) != size(state.source_ports)
        workspace.canon_sources = similar(state.source_ports)
    end
    if size(workspace.canon_targets) != size(state.target_ports)
        workspace.canon_targets = similar(state.target_ports)
    end
    return nothing
end

# Canonicalize `state` directly into `workspace.best_*` and `workspace.canon_*` with zero
# allocations per call. Returns the winning `PortCanonicalizationAction`.
function canonicalize_port_state_in_workspace!(
    workspace::PortCanonicalizationWorkspace,
    state::PortMatchingState,
    actions::Vector{PortCanonicalizationAction},
)::PortCanonicalizationAction
    prepare_port_workspace!(workspace, state)
    best = @inbounds actions[1]
    write_mapped_port_edges!(workspace.best_edges, state, best.mapping)
    write_coordinate_action!(workspace.best_sources, state.source_ports, best.source_counts)
    write_coordinate_action!(workspace.best_targets, state.target_ports, best.target_counts)

    @inbounds for i in 2:length(actions)
        action = actions[i]
        write_mapped_port_edges!(workspace.edges, state, action.mapping)
        cmp_e = compare_port_edges(workspace.edges, workspace.best_edges)
        cmp_e > 0 && continue
        if cmp_e < 0
            workspace.edges, workspace.best_edges = workspace.best_edges, workspace.edges
            write_coordinate_action!(
                workspace.best_sources, state.source_ports, action.source_counts
            )
            write_coordinate_action!(
                workspace.best_targets, state.target_ports, action.target_counts
            )
            best = action
            continue
        end

        write_coordinate_action!(
            workspace.source_ports, state.source_ports, action.source_counts
        )
        cmp_s = compare_int_vectors(workspace.source_ports, workspace.best_sources)
        cmp_s > 0 && continue
        if cmp_s < 0
            workspace.source_ports, workspace.best_sources = workspace.best_sources,
            workspace.source_ports
            write_coordinate_action!(
                workspace.best_targets, state.target_ports, action.target_counts
            )
            best = action
            continue
        end

        write_coordinate_action!(
            workspace.target_ports, state.target_ports, action.target_counts
        )
        if compare_int_vectors(workspace.target_ports, workspace.best_targets) < 0
            workspace.target_ports, workspace.best_targets = workspace.best_targets,
            workspace.target_ports
            best = action
        end
    end

    copyto!(workspace.canon_sources, workspace.best_sources)
    copyto!(workspace.canon_targets, workspace.best_targets)
    return best
end

function canonicalize_port_state(
    state::PortMatchingState,
    actions::Vector{PortCanonicalizationAction},
    workspace::PortCanonicalizationWorkspace,
)::Tuple{PortStateKey,PortMatchingState,Vector{Int},Vector{Int}}
    best = canonicalize_port_state_in_workspace!(workspace, state, actions)
    edges = copy(workspace.best_edges)
    sources = copy(workspace.best_sources)
    targets = copy(workspace.best_targets)
    key = PortStateKey(edges, sources, targets)
    canonical = PortMatchingState(
        edges, copy(workspace.canon_sources), copy(workspace.canon_targets)
    )
    return key, canonical, best.mapping, best.inverse
end

function canonicalize_port_state(
    state::PortMatchingState, actions::Vector{PortCanonicalizationAction}
)::Tuple{PortStateKey,PortMatchingState,Vector{Int},Vector{Int}}
    workspace = PortCanonicalizationWorkspace(state)
    return canonicalize_port_state(state, actions, workspace)
end

"""
Canonicalize a partial colored-port matching state under color-preserving automorphisms of the
pair-local admissibility relation. Residual source/target counts are part of the key, so equal keys
have identical remaining matching spaces as well as isomorphic completed edges.
"""
function canonicalize_port_state(
    problem::PortMatchingProblem, state::PortMatchingState
)::Tuple{PortStateKey,PortMatchingState,Vector{Int},Vector{Int}}
    automorphisms = port_automorphisms(problem)
    actions = port_canonicalization_actions(problem, automorphisms)
    return canonicalize_port_state(state, actions)
end

function first_remaining_source(state::PortMatchingState)::PortSourceCursor
    @inbounds for vertex in axes(state.source_ports, 1)
        for color in axes(state.source_ports, 2)
            state.source_ports[vertex, color] > 0 &&
                return PortSourceCursor(true, vertex, color)
        end
    end
    return PortSourceCursor(false, 0, 0)
end

mutable struct WeightedPortState{W}
    state::PortMatchingState
    weight::W
end

# Fixed-width weights accumulate with overflow checks; others (BigInt, user types) with `+`.
@inline port_weight_add(a::W, b::W) where {W<:Base.BitInteger} = Base.checked_add(a, b)
@inline port_weight_add(a::W, b::W) where {W} = a + b

"""
Generate weighted colored-port matchings while rejecting proven-invalid partial states before
canonicalization via `keep(transport, state, added_edge)`.
"""
function weighted_port_matchings_pruned_with_stats(
    problem::PortMatchingProblem, transport::T
)::Tuple{
    Vector{Tuple{Vector{ColoredPortEdge},port_weight_type(T)}},PortGenerationStats
} where {T<:AbstractTransport}
    W = port_weight_type(T)
    automorphisms = port_automorphisms(problem)
    actions = port_canonicalization_actions(problem, automorphisms)
    initial = PortMatchingState(
        ColoredPortEdge[], copy(problem.source_ports), copy(problem.target_ports)
    )
    workspace = PortCanonicalizationWorkspace(initial)
    initial_key, initial_state, initial_mapping, initial_inverse = canonicalize_port_state(
        initial, actions, workspace
    )
    init_weight = initial_weight(
        transport,
        ColoredPortState(initial),
        ColoredPortState(initial_state),
        PortRelabeling(ReadOnlyArray(initial_mapping), ReadOnlyArray(initial_inverse)),
    )
    states = Dict(initial_key => WeightedPortState{W}(initial_state, init_weight))
    sentinel = WeightedPortState{W}(
        PortMatchingState(
            ColoredPortEdge[], Matrix{Int}(undef, 0, 0), Matrix{Int}(undef, 0, 0)
        ),
        zero(W),
    )
    child_edges = ColoredPortEdge[]
    child_sources = similar(problem.source_ports)
    child_targets = similar(problem.target_ports)
    child = PortMatchingState(child_edges, child_sources, child_targets)

    layer_states = Int[1]
    transitions = 0
    canonicalization_calls = 1
    merged_transitions = 0
    pruned_transitions = 0

    while true
        first_state = first(values(states)).state
        first_source = first_remaining_source(first_state)
        first_source.found || break

        next_states = Dict{PortStateKey,WeightedPortState{W}}()
        for weighted in values(states)
            state = weighted.state
            source = first_remaining_source(state)
            source.found || error("Internal error: port-matching layers are inconsistent.")
            source_vertex = source.vertex
            source_color = source.color

            n_edges = length(state.edges)
            resize!(child_edges, n_edges)
            copyto!(child_edges, state.edges)
            copyto!(child_sources, state.source_ports)
            copyto!(child_targets, state.target_ports)

            @inbounds for target_vertex in axes(state.target_ports, 1)
                for target_color in axes(state.target_ports, 2)
                    multiplicity = state.target_ports[target_vertex, target_color]
                    iszero(multiplicity) && continue
                    problem.compatibility[
                        source_vertex, source_color, target_vertex, target_color
                    ] || continue

                    transitions += 1
                    edge = ColoredPortEdge(
                        source_vertex, target_vertex, source_color, target_color
                    )
                    child_sources[source_vertex, source_color] -= 1
                    child_targets[target_vertex, target_color] -= 1
                    push!(child_edges, edge)

                    if !keep(transport, ColoredPortState(child), edge)
                        pruned_transitions += 1
                        pop!(child_edges)
                        child_sources[source_vertex, source_color] += 1
                        child_targets[target_vertex, target_color] += 1
                        continue
                    end

                    best_action = canonicalize_port_state_in_workspace!(
                        workspace, child, actions
                    )
                    canonicalization_calls += 1
                    canonical_view = PortMatchingState(
                        workspace.best_edges,
                        workspace.canon_sources,
                        workspace.canon_targets,
                    )
                    child_weight = transport_weight(
                        transport,
                        weighted.weight,
                        multiplicity,
                        edge,
                        ColoredPortState(child),
                        ColoredPortState(canonical_view),
                        PortRelabeling(
                            ReadOnlyArray(best_action.mapping),
                            ReadOnlyArray(best_action.inverse),
                        ),
                    )

                    lookup_key = PortStateKey(
                        workspace.best_edges, workspace.best_sources, workspace.best_targets
                    )
                    existing = get(next_states, lookup_key, sentinel)
                    if existing !== sentinel
                        new_w = port_weight_add(existing.weight, child_weight)
                        existing.weight = new_w
                        iszero(new_w) && delete!(next_states, lookup_key)
                        merged_transitions += 1
                    elseif !iszero(child_weight)
                        owned_edges = copy(workspace.best_edges)
                        owned_key = PortStateKey(
                            owned_edges,
                            copy(workspace.best_sources),
                            copy(workspace.best_targets),
                        )
                        owned_state = PortMatchingState(
                            owned_edges,
                            copy(workspace.canon_sources),
                            copy(workspace.canon_targets),
                        )
                        next_states[owned_key] = WeightedPortState{W}(
                            owned_state, child_weight
                        )
                    end

                    pop!(child_edges)
                    child_sources[source_vertex, source_color] += 1
                    child_targets[target_vertex, target_color] += 1
                end
            end
        end

        push!(layer_states, length(next_states))
        if isempty(next_states)
            stats = PortGenerationStats(
                length(actions),
                layer_states,
                transitions,
                canonicalization_calls,
                merged_transitions,
                pruned_transitions,
            )
            return Tuple{Vector{ColoredPortEdge},W}[], stats
        end
        states = next_states
    end

    results = Tuple{Vector{ColoredPortEdge},W}[]
    sizehint!(results, length(states))
    for weighted in values(states)
        iszero(sum(weighted.state.target_ports)) ||
            error("Internal error: unmatched target ports remain at completion.")
        iszero(weighted.weight) || push!(results, (weighted.state.edges, weighted.weight))
    end
    sort!(results; lt=(a, b) -> lexless_port_edges(first(a), first(b)))
    stats = PortGenerationStats(
        length(actions),
        layer_states,
        transitions,
        canonicalization_calls,
        merged_transitions,
        pruned_transitions,
    )
    return results, stats
end

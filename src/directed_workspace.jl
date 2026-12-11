# --- Reusable production storage for directed canonicalization ---

"""
    DirectedCanonicalizationWorkspace(capacity)

Reusable flat scratch storage for repeated exact directed canonicalization of graphs with at most
`capacity` vertices. The workspace owns the complete individualization/refinement search scratch,
including one color column per possible search depth, flat refinement signatures,
ordering/count buffers, both witness orientations, and search counters.
"""
mutable struct DirectedCanonicalizationWorkspace
    colors::Vector{Int}
    color_stack::Matrix{Int}
    refined_colors::Vector{Int}
    order::Vector{Int}
    signatures::Vector{Int}
    cell_counts::Vector{Int}
    inverse_mapping::Vector{Int}
    best_inverse_mapping::Vector{Int}
    # Automorphism pruning: the first leaf, the vertices chosen on the first, best and
    # current paths, and the orbits of the automorphisms found so far (union-find whose root
    # is the smallest vertex of its orbit).
    first_inverse_mapping::Vector{Int}
    first_path::Vector{Int}
    best_path::Vector{Int}
    current_path::Vector{Int}
    orbit_parent::Vector{Int}
    automorphism_order::Int
    has_best::Bool
    search_nodes::Int
    search_leaves::Int
    refinement_rounds::Int
end

function DirectedCanonicalizationWorkspace(capacity::Integer)
    n = Int(capacity)
    n >= 0 || throw(ArgumentError("capacity must be non-negative."))
    return DirectedCanonicalizationWorkspace(
        Vector{Int}(undef, n),
        Matrix{Int}(undef, n, n + 1),
        Vector{Int}(undef, n),
        Vector{Int}(undef, n),
        Vector{Int}(undef, n * (1 + 2 * n)),
        Vector{Int}(undef, n),
        Vector{Int}(undef, n),
        Vector{Int}(undef, n),
        Vector{Int}(undef, n),
        Vector{Int}(undef, n),
        Vector{Int}(undef, n),
        Vector{Int}(undef, n),
        Vector{Int}(undef, n),
        0,
        false,
        0,
        0,
        0,
    )
end

"""
    DirectedCanonicalizationBuffer(capacity; materialize_canonical=true)

Reusable output storage for `canonicalize_directed!` on graphs with at most `capacity` vertices.
It always retains the old-vertex -> canonical-rank witness, the inverse canonical-rank ->
old-vertex order, and the exact color-preserving automorphism order.

By default the buffer also retains the active canonical multiplicity image. Set
`materialize_canonical=false` when only the witness, inverse, and automorphism order are needed;
this removes the `capacity^2` image storage and skips the post-search `n^2` image write.
"""
mutable struct DirectedCanonicalizationBuffer
    canonical_multiplicities::Vector{Int}
    old_to_canonical::Vector{Int}
    canonical_to_old::Vector{Int}
    automorphism_order::Int
    num_vertices::Int
end

function DirectedCanonicalizationBuffer(capacity::Integer; materialize_canonical::Bool=true)
    n = Int(capacity)
    n >= 0 || throw(ArgumentError("capacity must be non-negative."))
    canonical_multiplicities = if materialize_canonical
        Vector{Int}(undef, n * n)
    else
        Int[]
    end
    return DirectedCanonicalizationBuffer(
        canonical_multiplicities, Vector{Int}(undef, n), Vector{Int}(undef, n), 0, n
    )
end

@inline function _check_directed_workspace_capacity(
    buffer::DirectedCanonicalizationBuffer,
    workspace::DirectedCanonicalizationWorkspace,
    graph::G,
)::Nothing where {G}
    n = graph.num_vertices
    length(workspace.colors) >= n || throw(
        DimensionMismatch("directed canonicalization workspace capacity is too small")
    )
    size(workspace.color_stack, 1) >= n && size(workspace.color_stack, 2) >= n + 1 || throw(
        DimensionMismatch("directed canonicalization workspace capacity is too small")
    )
    length(workspace.refined_colors) >= n || throw(
        DimensionMismatch("directed canonicalization workspace capacity is too small")
    )
    length(workspace.order) >= n || throw(
        DimensionMismatch("directed canonicalization workspace capacity is too small")
    )
    length(workspace.signatures) >= n * (1 + 2 * n) || throw(
        DimensionMismatch("directed canonicalization workspace capacity is too small")
    )
    length(workspace.cell_counts) >= n || throw(
        DimensionMismatch("directed canonicalization workspace capacity is too small")
    )
    length(workspace.inverse_mapping) >= n || throw(
        DimensionMismatch("directed canonicalization workspace capacity is too small")
    )
    length(workspace.best_inverse_mapping) >= n || throw(
        DimensionMismatch("directed canonicalization workspace capacity is too small")
    )
    length(buffer.old_to_canonical) >= n ||
        throw(DimensionMismatch("directed canonicalization buffer capacity is too small"))
    length(buffer.canonical_to_old) >= n ||
        throw(DimensionMismatch("directed canonicalization buffer capacity is too small"))
    isempty(buffer.canonical_multiplicities) ||
        length(buffer.canonical_multiplicities) >= n * n ||
        throw(DimensionMismatch("directed canonicalization buffer capacity is too small"))
    return nothing
end

@inline function _directed_workspace_signature_less(
    workspace::DirectedCanonicalizationWorkspace,
    left_vertex::Int,
    right_vertex::Int,
    signature_length::Int,
    stride::Int,
)::Bool
    left_offset = (left_vertex - 1) * stride
    right_offset = (right_vertex - 1) * stride
    @inbounds for coordinate in 1:signature_length
        left = workspace.signatures[left_offset + coordinate]
        right = workspace.signatures[right_offset + coordinate]
        left == right && continue
        return left < right
    end
    return false
end

function _directed_workspace_sort_signatures!(
    workspace::DirectedCanonicalizationWorkspace, n::Int, signature_length::Int, stride::Int
)::Nothing
    @inbounds for vertex in 1:n
        workspace.order[vertex] = vertex
    end
    @inbounds for index in 2:n
        vertex = workspace.order[index]
        position = index - 1
        while position >= 1 && _directed_workspace_signature_less(
            workspace, vertex, workspace.order[position], signature_length, stride
        )
            workspace.order[position + 1] = workspace.order[position]
            position -= 1
        end
        workspace.order[position + 1] = vertex
    end
    return nothing
end

function _directed_workspace_initialize_colors!(
    workspace::DirectedCanonicalizationWorkspace, n::Int
)::Nothing
    @inbounds for vertex in 1:n
        workspace.order[vertex] = vertex
    end
    @inbounds for index in 2:n
        vertex = workspace.order[index]
        value = workspace.colors[vertex]
        position = index - 1
        while position >= 1 && value < workspace.colors[workspace.order[position]]
            workspace.order[position + 1] = workspace.order[position]
            position -= 1
        end
        workspace.order[position + 1] = vertex
    end

    next_color = 0
    previous_value = 0
    @inbounds for index in 1:n
        vertex = workspace.order[index]
        value = workspace.colors[vertex]
        if index == 1 || value != previous_value
            next_color += 1
            previous_value = value
        end
        workspace.color_stack[vertex, 1] = next_color
    end
    return nothing
end

function _directed_workspace_refine_once!(
    workspace::DirectedCanonicalizationWorkspace, graph::DirectedGCGraph, depth::Int
)::Bool
    n = graph.num_vertices
    iszero(n) && return true

    num_colors = 0
    @inbounds for vertex in 1:n
        num_colors = max(num_colors, workspace.color_stack[vertex, depth])
    end
    stride = 1 + 2 * n
    signature_length = 1 + 2 * num_colors

    @inbounds for vertex in 1:n
        offset = (vertex - 1) * stride
        for coordinate in 1:signature_length
            workspace.signatures[offset + coordinate] = 0
        end
        workspace.signatures[offset + 1] = workspace.color_stack[vertex, depth]
    end

    @inbounds for vertex in 1:n
        offset = (vertex - 1) * stride
        for other in 1:n
            cell = workspace.color_stack[other, depth]
            workspace.signatures[offset + 2 * cell] += graph.multiplicities[_directed_slot(
                vertex, other, n
            )]
            workspace.signatures[offset + 2 * cell + 1] += graph.multiplicities[_directed_slot(
                other, vertex, n
            )]
        end
    end

    _directed_workspace_sort_signatures!(workspace, n, signature_length, stride)
    next_color = 0
    previous_vertex = 0
    @inbounds for index in 1:n
        vertex = workspace.order[index]
        if iszero(previous_vertex) || _directed_workspace_signature_less(
            workspace, previous_vertex, vertex, signature_length, stride
        )
            next_color += 1
        end
        workspace.refined_colors[vertex] = next_color
        previous_vertex = vertex
    end

    stable = true
    @inbounds for vertex in 1:n
        refined = workspace.refined_colors[vertex]
        stable &= refined == workspace.color_stack[vertex, depth]
        workspace.color_stack[vertex, depth] = refined
    end
    workspace.refinement_rounds += 1
    return stable
end

function _directed_workspace_refine!(
    workspace::DirectedCanonicalizationWorkspace, graph::DirectedGCGraph, depth::Int
)::Nothing
    while !_directed_workspace_refine_once!(workspace, graph, depth)
    end
    return nothing
end

function _directed_workspace_target_color!(
    workspace::DirectedCanonicalizationWorkspace, graph::G, depth::Int
)::Int where {G}
    n = graph.num_vertices
    @inbounds for color in 1:n
        workspace.cell_counts[color] = 0
    end
    num_colors = 0
    @inbounds for vertex in 1:n
        color = workspace.color_stack[vertex, depth]
        workspace.cell_counts[color] += 1
        num_colors = max(num_colors, color)
    end

    target_color = 0
    target_size = typemax(Int)
    @inbounds for color in 1:num_colors
        count = workspace.cell_counts[color]
        if 1 < count < target_size
            target_color = color
            target_size = count
        end
    end
    return target_color
end

@inline function _directed_workspace_exact_twins(
    graph::DirectedGCGraph, left::Int, right::Int
)::Bool
    left == right && return true
    n = graph.num_vertices
    multiplicities = graph.multiplicities
    @inbounds begin
        multiplicities[_directed_slot(left, left, n)] ==
        multiplicities[_directed_slot(right, right, n)] || return false
        multiplicities[_directed_slot(left, right, n)] ==
        multiplicities[_directed_slot(right, left, n)] || return false
        for other in 1:n
            (other == left || other == right) && continue
            multiplicities[_directed_slot(left, other, n)] ==
            multiplicities[_directed_slot(right, other, n)] || return false
            multiplicities[_directed_slot(other, left, n)] ==
            multiplicities[_directed_slot(other, right, n)] || return false
        end
    end
    return true
end

# Orbit helpers for any search workspace with `orbit_parent`, `inverse_mapping` and
# `current_path`.
@inline function _directed_orbit_root(workspace::W, vertex::Int)::Int where {W}
    parent = workspace.orbit_parent
    root = vertex
    @inbounds while parent[root] != root
        root = parent[root]
    end
    @inbounds while parent[vertex] != root
        next = parent[vertex]
        parent[vertex] = root
        vertex = next
    end
    return root
end

@inline function _directed_orbit_union!(
    workspace::W, left::Int, right::Int
)::Nothing where {W}
    left_root = _directed_orbit_root(workspace, left)
    right_root = _directed_orbit_root(workspace, right)
    @inbounds if left_root < right_root
        workspace.orbit_parent[right_root] = left_root
    elseif right_root < left_root
        workspace.orbit_parent[left_root] = right_root
    end
    return nothing
end

# Records the automorphism that maps the current leaf onto the leaf `reference` and returns
# the depth of the deepest common ancestor of the current path, which leads to a leaf at
# `depth`, and `path`. The automorphism fixes the common prefix and maps the current child of
# that ancestor to the child on `path`, so the current child's subtree holds nothing new.
function _directed_workspace_automorphism!(
    workspace::W, n::Int, depth::Int, reference::Vector{Int}, path::Vector{Int}
)::Int where {W}
    @inbounds for position in 1:n
        _directed_orbit_union!(
            workspace, workspace.inverse_mapping[position], reference[position]
        )
    end
    ancestor = 1
    @inbounds while ancestor < depth && workspace.current_path[ancestor] == path[ancestor]
        ancestor += 1
    end
    return ancestor
end

# Compares the image of the current leaf at `depth` with that of the leaf `reference`, as
# `_compare_directed_inverse_mappings`. `refine!` may supply a faster comparison.
@inline function _directed_leaf_compare(
    ::Any,
    workspace::DirectedCanonicalizationWorkspace,
    graph::G,
    ::Int,
    reference::Vector{Int},
)::Int where {G}
    return _compare_directed_inverse_mappings(graph, workspace.inverse_mapping, reference)
end

# The target cell at `depth` after `refine!`; it may supply it from its own pass.
@inline function _directed_target(
    ::Any, workspace::DirectedCanonicalizationWorkspace, graph::G, depth::Int
)::Int where {G}
    return _directed_workspace_target_color!(workspace, graph, depth)
end

# Whether `left` and `right` are exact twins, as `_directed_workspace_exact_twins`. `refine!`
# may supply a faster test.
@inline function _directed_twins(::Any, graph::G, left::Int, right::Int)::Bool where {G}
    return _directed_workspace_exact_twins(graph, left, right)
end

# Handles the discrete partition at `depth` and returns the depth whose node continues.
function _record_directed_workspace_leaf!(
    refine!::R, workspace::DirectedCanonicalizationWorkspace, graph::G, depth::Int
)::Int where {R,G}
    n = graph.num_vertices
    @inbounds for vertex in 1:n
        canonical_vertex = workspace.color_stack[vertex, depth]
        workspace.inverse_mapping[canonical_vertex] = vertex
    end
    workspace.search_leaves += 1
    if !workspace.has_best
        @inbounds for position in 1:n
            workspace.first_inverse_mapping[position] = workspace.inverse_mapping[position]
            workspace.best_inverse_mapping[position] = workspace.inverse_mapping[position]
        end
        @inbounds for level in 1:(depth - 1)
            workspace.first_path[level] = workspace.current_path[level]
            workspace.best_path[level] = workspace.current_path[level]
        end
        workspace.has_best = true
        return depth - 1
    end
    if iszero(
        _directed_leaf_compare(
            refine!, workspace, graph, depth, workspace.first_inverse_mapping
        ),
    )
        return _directed_workspace_automorphism!(
            workspace, n, depth, workspace.first_inverse_mapping, workspace.first_path
        )
    end
    comparison = _directed_leaf_compare(
        refine!, workspace, graph, depth, workspace.best_inverse_mapping
    )
    if comparison < 0
        @inbounds for position in 1:n
            workspace.best_inverse_mapping[position] = workspace.inverse_mapping[position]
        end
        @inbounds for level in 1:(depth - 1)
            workspace.best_path[level] = workspace.current_path[level]
        end
    elseif iszero(comparison)
        return _directed_workspace_automorphism!(
            workspace, n, depth, workspace.best_inverse_mapping, workspace.best_path
        )
    end
    return depth - 1
end

# Wave refinement for the search; it needs no singleton hint.
@inline function _directed_workspace_wave_refine!(
    workspace::DirectedCanonicalizationWorkspace, graph::DirectedGCGraph, depth::Int, ::Int
)::Nothing
    _directed_workspace_refine!(workspace, graph, depth)
    return nothing
end

# Depth-first individualization-refinement search with automorphism pruning (McKay). Each
# node is refined by `refine!(workspace, graph, depth, singleton_color)`, where
# `singleton_color` is the color of the vertex just individualized, or 0 at the root. Leaves
# equivalent to the first or the best leaf give automorphisms and end the subtree that holds
# them. On the first path, children in the orbit of an earlier child are skipped, and the
# automorphism order is the product of the orbit sizes of the first child at each level.
# Exact twins in the target cell are skipped everywhere. Returns the depth whose node
# continues; the minimum leaf is that of the unpruned search.
function _search_directed_partition_workspace!(
    refine!::R,
    workspace::DirectedCanonicalizationWorkspace,
    graph::G,
    depth::Int,
    on_first_path::Bool,
    singleton_color::Int,
)::Int where {R,G}
    workspace.search_nodes += 1
    refine!(workspace, graph, depth, singleton_color)
    target_color = _directed_target(refine!, workspace, graph, depth)
    iszero(target_color) &&
        return _record_directed_workspace_leaf!(refine!, workspace, graph, depth)

    n = graph.num_vertices
    child_depth = depth + 1
    first_child = 0
    @inbounds for chosen_vertex in 1:n
        workspace.color_stack[chosen_vertex, depth] == target_color || continue
        # On the first path the orbits are those of automorphisms fixing this node, and an
        # orbit whose smallest vertex is smaller than this one has an explored child.
        on_first_path &&
            _directed_orbit_root(workspace, chosen_vertex) != chosen_vertex &&
            continue

        has_earlier_twin = false
        for earlier_vertex in 1:(chosen_vertex - 1)
            workspace.color_stack[earlier_vertex, depth] == target_color || continue
            if _directed_twins(refine!, graph, chosen_vertex, earlier_vertex)
                has_earlier_twin = true
                on_first_path &&
                    _directed_orbit_union!(workspace, earlier_vertex, chosen_vertex)
                break
            end
        end
        has_earlier_twin && continue

        for vertex in 1:n
            color = workspace.color_stack[vertex, depth]
            workspace.color_stack[vertex, child_depth] = if color < target_color
                color
            elseif color > target_color
                color + 1
            elseif vertex == chosen_vertex
                target_color
            else
                target_color + 1
            end
        end
        workspace.current_path[depth] = chosen_vertex
        iszero(first_child) && (first_child = chosen_vertex)
        resume = _search_directed_partition_workspace!(
            refine!,
            workspace,
            graph,
            child_depth,
            on_first_path && chosen_vertex == first_child,
            target_color,
        )
        resume < depth && return resume
    end

    if on_first_path
        first_root = _directed_orbit_root(workspace, first_child)
        orbit_size = 0
        @inbounds for vertex in 1:n
            workspace.color_stack[vertex, depth] == target_color || continue
            orbit_size += _directed_orbit_root(workspace, vertex) == first_root
        end
        workspace.automorphism_order = Base.Checked.checked_mul(
            workspace.automorphism_order, orbit_size
        )
    end
    return depth - 1
end

# Starts a general search: trivial automorphism group and singleton orbits.
function _start_directed_workspace_search!(
    workspace::DirectedCanonicalizationWorkspace, n::Int
)::Nothing
    _reset_directed_workspace_search!(workspace)
    workspace.automorphism_order = 1
    @inbounds for vertex in 1:n
        workspace.orbit_parent[vertex] = vertex
    end
    return nothing
end

function _reset_directed_workspace_search!(
    workspace::DirectedCanonicalizationWorkspace
)::Nothing
    workspace.automorphism_order = 0
    workspace.has_best = false
    workspace.search_nodes = 0
    workspace.search_leaves = 0
    workspace.refinement_rounds = 0
    return nothing
end

function _write_directed_buffer!(
    buffer::DirectedCanonicalizationBuffer,
    graph::DirectedGCGraph,
    best_inverse_mapping::Vector{Int},
    automorphism_order::Int,
)::Nothing
    n = graph.num_vertices
    iszero(n) || copyto!(buffer.canonical_to_old, 1, best_inverse_mapping, 1, n)
    @inbounds for canonical_vertex in 1:n
        old_vertex = best_inverse_mapping[canonical_vertex]
        buffer.old_to_canonical[old_vertex] = canonical_vertex
    end
    if !isempty(buffer.canonical_multiplicities)
        @inbounds for canonical_source in 1:n
            old_source = best_inverse_mapping[canonical_source]
            for canonical_target in 1:n
                old_target = best_inverse_mapping[canonical_target]
                buffer.canonical_multiplicities[_directed_slot(canonical_source, canonical_target, n)] = graph.multiplicities[_directed_slot(
                    old_source, old_target, n
                )]
            end
        end
    end
    buffer.automorphism_order = automorphism_order
    buffer.num_vertices = n
    return nothing
end

"""
    canonicalize_directed!(buffer, workspace, graph, vertex_colors)

Canonicalize `graph` using reusable flat output and search storage. The buffer and workspace may
have greater capacity than the active graph. Once prepared, refinement, individualization, leaf
comparison, and witness construction do not create per-search vectors or canonical graph objects.
If `buffer` was constructed with `materialize_canonical=false`, only the witness, inverse, and
exact automorphism order are written after search.
"""
function canonicalize_directed!(
    buffer::DirectedCanonicalizationBuffer,
    workspace::DirectedCanonicalizationWorkspace,
    graph::DirectedGCGraph,
    vertex_colors::AbstractVector{<:Integer},
)::DirectedCanonicalizationBuffer
    n = graph.num_vertices
    length(vertex_colors) == n ||
        throw(ArgumentError("vertex_colors must have one entry per vertex."))
    _check_directed_workspace_capacity(buffer, workspace, graph)
    @inbounds for vertex in 1:n
        workspace.colors[vertex] = Int(vertex_colors[vertex])
    end

    _start_directed_workspace_search!(workspace, n)
    _directed_workspace_initialize_colors!(workspace, n)
    _search_directed_partition_workspace!(
        _directed_workspace_wave_refine!, workspace, graph, 1, true, 0
    )
    workspace.has_best ||
        error("Internal error: directed canonical search produced no candidate.")
    _write_directed_buffer!(
        buffer, graph, workspace.best_inverse_mapping, workspace.automorphism_order
    )
    return buffer
end

function canonicalize_directed!(
    buffer::DirectedCanonicalizationBuffer,
    workspace::DirectedCanonicalizationWorkspace,
    graph::DirectedGCGraph,
)::DirectedCanonicalizationBuffer
    n = graph.num_vertices
    _check_directed_workspace_capacity(buffer, workspace, graph)
    @inbounds for vertex in 1:n
        workspace.colors[vertex] = 1
    end
    _start_directed_workspace_search!(workspace, n)
    _directed_workspace_initialize_colors!(workspace, n)
    _search_directed_partition_workspace!(
        _directed_workspace_wave_refine!, workspace, graph, 1, true, 0
    )
    workspace.has_best ||
        error("Internal error: directed canonical search produced no candidate.")
    _write_directed_buffer!(
        buffer, graph, workspace.best_inverse_mapping, workspace.automorphism_order
    )
    return buffer
end

"""Return the canonical rank of one old vertex from the active in-place result."""
@inline function canonical_rank(
    buffer::DirectedCanonicalizationBuffer, old_vertex::Integer
)::Int
    vertex = Int(old_vertex)
    1 <= vertex <= buffer.num_vertices ||
        throw(BoundsError(buffer.old_to_canonical, vertex))
    return buffer.old_to_canonical[vertex]
end

"""Return the old vertex occupying one canonical rank from the active in-place result."""
@inline function original_vertex(
    buffer::DirectedCanonicalizationBuffer, canonical_vertex::Integer
)::Int
    vertex = Int(canonical_vertex)
    1 <= vertex <= buffer.num_vertices ||
        throw(BoundsError(buffer.canonical_to_old, vertex))
    return buffer.canonical_to_old[vertex]
end

function canonical_graph(buffer::DirectedCanonicalizationBuffer)::DirectedGCGraph
    n = buffer.num_vertices
    if n > 0 && isempty(buffer.canonical_multiplicities)
        throw(
            ArgumentError(
                "canonical image was not materialized; construct the buffer with materialize_canonical=true",
            ),
        )
    end
    multiplicities = Vector{Int}(undef, n * n)
    iszero(n) || copyto!(multiplicities, 1, buffer.canonical_multiplicities, 1, n * n)
    return DirectedGCGraph(n, multiplicities)
end

canonical_automorphism_order(buffer::DirectedCanonicalizationBuffer)::Int =
    buffer.automorphism_order

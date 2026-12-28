# --- Reusable production storage for directed canonicalization ---

const _DIRECTED_STORED_GENERATORS = 128
const _DIRECTED_LEAF_POOL = 32
const _TRACE_MAX_DEPTH = 8
const _TRACE_MAX_STEPS = 32
const _SS_LEAF_SLOTS = 256
const _BFS_MAX_DEPTH = 3
const _BFS_MAX_WIDTH = 64

mutable struct DirectedSchreierSimsScratch
    num_perms::Int
    perm_cap::Int
    perms::Vector{Int32}
    inv_perms::Vector{Int32}
    perm_next::Vector{Int32}
    level_head::Vector{Int32}
    schreier_gen::Vector{Int32}
    schreier_prev::Vector{Int32}
    orbit_pts::Vector{Int32}
    orbit_len::Vector{Int32}
    target_starts::Vector{Int}
    target_sizes::Vector{Int}
    dead::Vector{UInt8}
    sift_perm::Vector{Int32}
    word_ids::Vector{Int32}
    rev_buf::Vector{Int32}
    rng_state::UInt64
    unioned_above::Int
    # Birthday-paradox open-addressed hash table of non-automorphic walk leaves.
    walk_leaf_ready::Bool
    walk_leaf_stride::Int
    walk_leaf_hash::Vector{UInt64}
    walk_leaf_d0::Vector{Int32}
    walk_leaf_inv::Vector{Int32}
    walk_leaf_ref::Vector{Int}
    # First-path splitter blueprint for zero-queue replay during queue-kernel walks.
    bp_len::Int
    bp_level_off::Vector{Int}
    bp_splitter::Vector{Int}
    bp_cells_after::Vector{Int}
    bp_active::Vector{Bool}
end

function DirectedSchreierSimsScratch()
    return DirectedSchreierSimsScratch(
        0,
        0,
        Int32[],
        Int32[],
        Int32[],
        Int32[],
        Int32[],
        Int32[],
        Int32[],
        Int32[],
        Int[],
        Int[],
        UInt8[],
        Int32[],
        Int32[],
        Int32[],
        UInt64(0x9e3779b97f4a7c15),
        0,
        false,
        0,
        UInt64[],
        Int32[],
        Int32[],
        Int[],
        0,
        Int[],
        Int[],
        Int[],
        Bool[],
    )
end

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
    # Node invariants, as nauty's: the code of each depth on the first, best and current
    # paths, whether the current path's codes equal the first path's up to a depth, and how
    # they compare with the best path's (negative: better, as `_directed_leaf_compare`).
    first_codes::Vector{Int}
    best_codes::Vector{Int}
    current_codes::Vector{Int}
    equal_first::Vector{Bool}
    versus_best::Vector{Int}
    # Orbits, by depth, of the automorphisms found below the current node of that depth: they
    # fix its path, so they prune its children (union-find whose root is the smallest vertex).
    # Stored flat with `length(colors)` entries per depth up to `depth_capacity`.
    local_orbits::Vector{Int}
    depth_capacity::Int
    # Whether the local orbits of a depth are set up for its current node, and whether that
    # node is on the first path, whose global orbits prune instead.
    local_ready::Vector{Bool}
    node_on_first_path::Vector{Bool}
    # Up to `_DIRECTED_STORED_GENERATORS` automorphisms, as nauty stores them: each one's fixed
    # points and the smallest vertex of each of its cycles, `words` words per set. A stored
    # automorphism that fixes a node's path prunes the children outside its cycle minima.
    # `path_bits` holds each depth's chosen vertices above it, `allowed` each depth's children
    # left by the stored automorphisms, and `allowed_count` how many it has applied.
    generator_count::Int
    generator_fixed::Vector{UInt64}
    generator_minima::Vector{UInt64}
    # The stored automorphisms as images of the vertices, `length(colors)` slots each; fixed
    # points and cycle minima are found only for the first `generators_ready`, when a node off
    # the first path needs them.
    generator_images::Vector{Int}
    generators_ready::Int
    path_bits::Vector{UInt64}
    allowed::Vector{UInt64}
    allowed_count::Vector{Int}
    # The stored automorphisms that fix each depth's path, `_DIRECTED_STORED_GENERATORS` slots
    # per depth, and their number.
    applicable::Vector{Int}
    applicable_count::Vector{Int}
    # The members of each active depth's target cell in increasing order, stacked flat;
    # `target_offsets[depth]` is the 0-based start offset for `depth`.
    target_members::Vector{Int}
    target_offsets::Vector{Int}
    # The orbit size of the first leaf's vertex at each depth of the first path, whose product
    # is the group order, and whether that product overflows an `Int`.
    order_factors::Vector{Int}
    order_overflowed::Bool
    # In recording mode, every automorphism the search finds, stored sparsely in CSR form:
    # generator `k` moves `recorded_domain[lo:hi]` to `recorded_images[lo:hi]` where
    # `lo = recorded_offsets[k]` and `hi = recorded_offsets[k + 1] - 1`.
    recording::Bool
    recorded_offsets::Vector{Int}
    recorded_domain::Vector{Int32}
    recorded_images::Vector{Int32}
    # Lazy leaf hash pool for discovering automorphisms between non-best leaves (e.g.
    # Miyazaki-type search trees); allocated only once a search sees at least 4 leaves.
    leaf_hashes::Vector{UInt64}
    leaf_depths::Vector{Int}
    leaf_invs::Vector{Int}
    leaf_paths::Vector{Int}
    leaf_scratch_inv::Vector{Int}
    leaf_scratch_path::Vector{Int}
    leaf_pool_count::Int
    leaf_pool_next::Int
    # Lazy Schreier-Sims BSGS scratch for high-symmetry targeted experimental walks.
    schreier_sims::Vector{DirectedSchreierSimsScratch}
    first_target_starts::Vector{Int}
    ss_active::Bool
    ss_unwinding::Bool
    ss_unwind_to::Int
    # Step-by-step Traces-style refinement traces for shallow depths (`2.._TRACE_MAX_DEPTH`).
    first_trace::Matrix{UInt64}
    best_trace::Matrix{UInt64}
    cur_trace::Matrix{UInt64}
    first_trace_len::Vector{Int}
    cur_trace_len::Vector{Int}
    trace_active::Bool
    trace_aborted::Bool
    trace_eq_first::Bool
    trace_vs_best::Int
    # Reusable scratch for shallow-BFS level expansion (`depth <= _BFS_MAX_DEPTH`).
    bfs_codes::Vector{Int}
    bfs_order::Vector{Int}
    find_canonical::Bool
    known_twin_free::Bool
    skip_root_refine::Bool
    first_leaf_depth::Int
    first_leaf_composite::Bool
    best_leaf_depth::Int
    best_leaf_composite::Bool
    automorphism_order::Int
    has_best::Bool
    search_nodes::Int
    search_leaves::Int
    refinement_rounds::Int
end

@noinline _alloc_vec(::Type{T}, n::Int) where {T} = Vector{T}(undef, n)
@noinline _alloc_zeros(::Type{T}, n::Int) where {T} = zeros(T, n)
@noinline _alloc_ones(::Type{T}, n::Int) where {T} = ones(T, n)
@noinline _alloc_fill(val::T, n::Int) where {T} = fill(val, n)

struct _WsColorLess
    colors::Vector{Int}
end
@inline (lt::_WsColorLess)(a::Int, b::Int)::Bool = @inbounds lt.colors[a] < lt.colors[b]

function DirectedCanonicalizationWorkspace(capacity::Integer)
    n = Int(capacity)
    n >= 0 || throw(ArgumentError("capacity must be non-negative."))
    words = cld(n, 64)
    small = n <= 64
    depth_cap = small ? n + 1 : min(n + 1, 16)
    return DirectedCanonicalizationWorkspace(
        _alloc_vec(Int, n),
        Matrix{Int}(undef, n, small ? n + 1 : 1),
        _alloc_vec(Int, n),
        _alloc_vec(Int, n),
        _alloc_vec(Int, small ? n * (1 + 2 * n) : 0),
        _alloc_vec(Int, n),
        _alloc_vec(Int, n),
        _alloc_vec(Int, n),
        _alloc_vec(Int, n),
        _alloc_vec(Int, n),
        _alloc_vec(Int, n),
        _alloc_vec(Int, n),
        _alloc_vec(Int, n),
        _alloc_zeros(Int, n + 1),
        _alloc_zeros(Int, n + 1),
        _alloc_zeros(Int, n + 1),
        _alloc_zeros(Bool, n + 1),
        _alloc_zeros(Int, n + 1),
        _alloc_zeros(Int, n * depth_cap),
        depth_cap,
        _alloc_zeros(Bool, n + 1),
        _alloc_zeros(Bool, n + 1),
        0,
        _alloc_zeros(UInt64, small ? words * _DIRECTED_STORED_GENERATORS : 0),
        _alloc_zeros(UInt64, small ? words * _DIRECTED_STORED_GENERATORS : 0),
        _alloc_zeros(Int, small ? n * _DIRECTED_STORED_GENERATORS : 0),
        0,
        _alloc_zeros(UInt64, words * (depth_cap + 1)),
        _alloc_zeros(UInt64, words * (depth_cap + 1)),
        _alloc_zeros(Int, n + 2),
        _alloc_zeros(Int, _DIRECTED_STORED_GENERATORS * (depth_cap + 1)),
        _alloc_zeros(Int, n + 2),
        _alloc_zeros(Int, max(2 * n, 64)),
        _alloc_zeros(Int, n + 2),
        _alloc_ones(Int, n + 1),
        false,
        false,
        Int[1],
        Int32[],
        Int32[],
        UInt64[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        0,
        0,
        DirectedSchreierSimsScratch[],
        _alloc_zeros(Int, n + 1),
        false,
        false,
        0,
        zeros(UInt64, _TRACE_MAX_STEPS, _TRACE_MAX_DEPTH),
        zeros(UInt64, _TRACE_MAX_STEPS, _TRACE_MAX_DEPTH),
        zeros(UInt64, _TRACE_MAX_STEPS, _TRACE_MAX_DEPTH),
        _alloc_zeros(Int, _TRACE_MAX_DEPTH),
        _alloc_zeros(Int, _TRACE_MAX_DEPTH),
        false,
        false,
        false,
        0,
        _alloc_zeros(Int, _BFS_MAX_DEPTH * _BFS_MAX_WIDTH),
        _alloc_zeros(Int, _BFS_MAX_DEPTH * _BFS_MAX_WIDTH),
        true,
        false,
        false,
        0,
        false,
        0,
        false,
        0,
        false,
        0,
        0,
        0,
    )
end

@inline function _ensure_depth_capacity!(
    workspace::DirectedCanonicalizationWorkspace, depth::Int
)::Nothing
    depth <= workspace.depth_capacity && return nothing
    cap = length(workspace.colors)
    new_depth = min(cap + 1, max(depth, 2 * max(workspace.depth_capacity, 1)))
    words = cld(cap, 64)
    resize!(workspace.local_orbits, cap * new_depth)
    resize!(workspace.path_bits, words * (new_depth + 1))
    resize!(workspace.allowed, words * (new_depth + 1))
    resize!(workspace.applicable, _DIRECTED_STORED_GENERATORS * (new_depth + 1))
    workspace.depth_capacity = new_depth
    return nothing
end

@inline function _ensure_target_capacity!(
    workspace::DirectedCanonicalizationWorkspace, needed::Int
)::Nothing
    needed <= length(workspace.target_members) && return nothing
    resize!(workspace.target_members, max(needed, 2 * length(workspace.target_members)))
    return nothing
end

function _ensure_dense_scratch!(
    workspace::DirectedCanonicalizationWorkspace, n::Int
)::Nothing
    cap = length(workspace.colors)
    if size(workspace.color_stack, 2) < n + 1
        old = workspace.color_stack
        stack = Matrix{Int}(undef, cap, cap + 1)
        if size(old, 2) >= 1 && cap > 0
            copyto!(stack, 1, old, 1, cap)
        end
        workspace.color_stack = stack
    end
    needed_sig = cap * (1 + 2 * cap)
    if length(workspace.signatures) < needed_sig
        resize!(workspace.signatures, needed_sig)
    end
    return nothing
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

@noinline function _check_directed_workspace_capacity(
    buffer::DirectedCanonicalizationBuffer,
    workspace::DirectedCanonicalizationWorkspace,
    graph::G,
)::Nothing where {G}
    n = graph.num_vertices
    length(workspace.colors) >= n || throw(
        DimensionMismatch("directed canonicalization workspace capacity is too small")
    )
    size(workspace.color_stack, 1) >= n && size(workspace.color_stack, 2) >= 1 || throw(
        DimensionMismatch("directed canonicalization workspace capacity is too small")
    )
    length(workspace.refined_colors) >= n || throw(
        DimensionMismatch("directed canonicalization workspace capacity is too small")
    )
    length(workspace.order) >= n || throw(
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
    iszero(n) && return nothing
    colors = workspace.colors
    first_color = @inbounds colors[1]
    uniform = true
    @inbounds for vertex in 2:n
        if colors[vertex] != first_color
            uniform = false
            break
        end
    end
    if uniform
        @inbounds for vertex in 1:n
            workspace.color_stack[vertex, 1] = 1
        end
        return nothing
    end
    order = workspace.order
    @inbounds for vertex in 1:n
        order[vertex] = vertex
    end
    if n <= 32
        @inbounds for index in 2:n
            vertex = order[index]
            value = colors[vertex]
            position = index - 1
            while position >= 1 && value < colors[order[position]]
                order[position + 1] = order[position]
                position -= 1
            end
            order[position + 1] = vertex
        end
    else
        _heapsort!(order, n, _WsColorLess(colors))
    end

    next_color = 0
    previous_value = 0
    @inbounds for index in 1:n
        vertex = order[index]
        value = colors[vertex]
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

function _directed_refined_colors(
    graph::DirectedGCGraph, vertex_colors::Vector{Int}
)::Vector{Int}
    n = graph.num_vertices
    length(vertex_colors) == n ||
        error("Internal error: directed refinement color size mismatch.")
    iszero(n) && return Int[]
    workspace = DirectedCanonicalizationWorkspace(n)
    _ensure_dense_scratch!(workspace, n)
    copyto!(workspace.colors, 1, vertex_colors, 1, n)
    _directed_workspace_initialize_colors!(workspace, n)
    _directed_workspace_refine!(workspace, graph, 1)
    return Int[workspace.color_stack[vertex, 1] for vertex in 1:n]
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
    @inbounds while parent[vertex] != vertex
        p = parent[vertex]
        parent[vertex] = parent[p]
        vertex = p
    end
    return vertex
end

@inline function _directed_orbit_union!(
    workspace::W, left::Int, right::Int
)::Nothing where {W}
    parent = workspace.orbit_parent
    @inbounds parent[left] == parent[right] && return nothing
    left_root = _directed_orbit_root(workspace, left)
    right_root = _directed_orbit_root(workspace, right)
    @inbounds if left_root < right_root
        parent[right_root] = left_root
    elseif right_root < left_root
        parent[left_root] = right_root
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
    _directed_record_automorphism!(workspace, n, reference)
    @inbounds for position in 1:n
        s = workspace.inverse_mapping[position]
        t = reference[position]
        s == t && continue
        _directed_orbit_union!(workspace, s, t)
    end
    ancestor = 1
    @inbounds while ancestor < depth && workspace.current_path[ancestor] == path[ancestor]
        ancestor += 1
    end
    return ancestor
end

@inline function _clear_recorded!(workspace::DirectedCanonicalizationWorkspace)::Nothing
    empty!(workspace.recorded_offsets)
    push!(workspace.recorded_offsets, 1)
    empty!(workspace.recorded_domain)
    empty!(workspace.recorded_images)
    return nothing
end

# Appends the automorphism from the current leaf to `reference` in recording mode.
_directed_record_automorphism!(::Any, ::Int, ::Vector{Int}) = nothing
function _directed_record_automorphism!(
    workspace::DirectedCanonicalizationWorkspace, n::Int, reference::Vector{Int}
)::Nothing
    workspace.recording || return nothing
    dom = workspace.recorded_domain
    img = workspace.recorded_images
    start_len = length(dom)
    inv_map = workspace.inverse_mapping
    @inbounds for position in 1:n
        u = inv_map[position]
        v = reference[position]
        if u != v
            push!(dom, Int32(u))
            push!(img, Int32(v))
        end
    end
    if length(dom) > start_len
        push!(workspace.recorded_offsets, length(dom) + 1)
    end
    return nothing
end

# Appends the transposition of `a` and `b` in recording mode.
function _directed_record_transposition!(
    workspace::DirectedCanonicalizationWorkspace, ::Int, a::Int, b::Int
)::Nothing
    a == b && return nothing
    lo, hi = a < b ? (a, b) : (b, a)
    push!(workspace.recorded_domain, Int32(lo), Int32(hi))
    push!(workspace.recorded_images, Int32(hi), Int32(lo))
    push!(workspace.recorded_offsets, length(workspace.recorded_domain) + 1)
    return nothing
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

# Writes `workspace.inverse_mapping[1:n]` from the discrete partition at `depth`.
@inline function _directed_leaf_inverse!(
    ::Any, workspace::DirectedCanonicalizationWorkspace, n::Int, depth::Int
)::Nothing
    @inbounds for vertex in 1:n
        canonical_vertex = workspace.color_stack[vertex, depth]
        workspace.inverse_mapping[canonical_vertex] = vertex
    end
    return nothing
end

# Prepares child depth `child_depth` by individualizing `chosen_vertex` in `target_color`.
@inline function _directed_prepare_child!(
    ::Any,
    workspace::DirectedCanonicalizationWorkspace,
    n::Int,
    depth::Int,
    child_depth::Int,
    target_color::Int,
    chosen_vertex::Int,
)::Nothing
    @inbounds for vertex in 1:n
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
    return nothing
end

# Restores parent partition state after child `child_depth` returns.
@inline _directed_restore_parent!(::Any, ::DirectedCanonicalizationWorkspace, ::Int) =
    nothing

# Fast O(m) isomorphism-invariant hash of the current leaf's canonical image, or 0 if not
# supported by `refine!`. Used by the lazy leaf pool to match equivalent non-best leaves.
@inline _directed_leaf_hash(::Any, ::DirectedCanonicalizationWorkspace, ::G) where {G} =
    UInt64(0)

@inline function _splitmix64(x::UInt64)::UInt64
    z = x + 0x9e3779b97f4a7c15
    z = (z ⊻ (z >> 30)) * 0xbf58476d1ce4e5b9
    z = (z ⊻ (z >> 27)) * 0x94d049bb133111eb
    return z ⊻ (z >> 31)
end

@noinline function _leaf_pool_ensure!(
    workspace::DirectedCanonicalizationWorkspace, n::Int
)::Int
    if isempty(workspace.leaf_hashes)
        resize!(workspace.leaf_hashes, _DIRECTED_LEAF_POOL)
        resize!(workspace.leaf_depths, _DIRECTED_LEAF_POOL)
        resize!(workspace.leaf_invs, _DIRECTED_LEAF_POOL * n)
        resize!(workspace.leaf_paths, _DIRECTED_LEAF_POOL * n)
        resize!(workspace.leaf_scratch_inv, n)
        resize!(workspace.leaf_scratch_path, n)
        return n
    end
    stride = div(length(workspace.leaf_invs), _DIRECTED_LEAF_POOL)
    if stride < n
        resize!(workspace.leaf_invs, _DIRECTED_LEAF_POOL * n)
        resize!(workspace.leaf_paths, _DIRECTED_LEAF_POOL * n)
        resize!(workspace.leaf_scratch_inv, n)
        resize!(workspace.leaf_scratch_path, n)
        workspace.leaf_pool_count = 0
        workspace.leaf_pool_next = 0
        return n
    end
    return stride
end

@noinline function _leaf_pool_accept!(
    workspace::DirectedCanonicalizationWorkspace, n::Int, depth::Int, off::Int
)::Int
    paths = workspace.leaf_paths
    scratch_inv = workspace.leaf_scratch_inv
    scratch_path = workspace.leaf_scratch_path
    @inbounds for level in 1:(depth - 1)
        scratch_path[level] = paths[off + level]
    end
    resume = _directed_workspace_automorphism!(
        workspace, n, depth, scratch_inv, scratch_path
    )
    _directed_local_orbits_union!(workspace, n, min(resume, depth - 1), scratch_inv)
    return resume
end

@noinline function _leaf_pool_store!(
    workspace::DirectedCanonicalizationWorkspace, h::UInt64, n::Int, depth::Int, stride::Int
)::Nothing
    pool_count = workspace.leaf_pool_count
    slot = (workspace.leaf_pool_next & (_DIRECTED_LEAF_POOL - 1)) + 1
    workspace.leaf_pool_next += 1
    pool_count < _DIRECTED_LEAF_POOL && (workspace.leaf_pool_count = pool_count + 1)
    off = (slot - 1) * stride
    @inbounds begin
        workspace.leaf_hashes[slot] = h
        workspace.leaf_depths[slot] = depth
        invs = workspace.leaf_invs
        paths = workspace.leaf_paths
        for i in 1:n
            invs[off + i] = workspace.inverse_mapping[i]
        end
        for level in 1:(depth - 1)
            paths[off + level] = workspace.current_path[level]
        end
    end
    return nothing
end

function _directed_leaf_pool_match_or_store!(
    refine!::R, workspace::DirectedCanonicalizationWorkspace, graph::G, n::Int, depth::Int
)::Int where {R,G}
    workspace.search_leaves >= 8 || return 0
    h = _directed_leaf_hash(refine!, workspace, graph)
    iszero(h) && return 0
    stride = _leaf_pool_ensure!(workspace, n)
    pool_count = workspace.leaf_pool_count
    hashes = workspace.leaf_hashes
    depths = workspace.leaf_depths
    invs = workspace.leaf_invs
    scratch_inv = workspace.leaf_scratch_inv
    @inbounds for slot in 1:pool_count
        hashes[slot] == h && depths[slot] == depth || continue
        off = (slot - 1) * stride
        for i in 1:n
            scratch_inv[i] = invs[off + i]
        end
        if iszero(_directed_leaf_compare(refine!, workspace, graph, depth, scratch_inv))
            return _leaf_pool_accept!(workspace, n, depth, off)
        end
    end
    _leaf_pool_store!(workspace, h, n, depth, stride)
    return 0
end

# Default walk hooks: kernels that do not support zero-bestcell walks return `false`.
@inline _directed_supports_walks(::Any)::Bool = false

# Probes a child refinement to populate its step-by-step trace without computing `target`.
# When `abort_vs_best` is true, aborts early if the trace falls strictly below
# `workspace.best_trace[:, child_depth]`.
@inline function _directed_probe_trace!(
    refine!::R,
    workspace::DirectedCanonicalizationWorkspace,
    graph::G,
    child_depth::Int,
    target_color::Int,
    ::Bool,
)::Nothing where {R,G}
    refine!(workspace, graph, child_depth, target_color)
    return nothing
end

# Default dynamic component recursion hooks: kernels without component decomposition return
# `false` so the branch is constant-folded away at compile time.
@inline _directed_has_decoupled_components(::Any)::Bool = false
@inline _directed_solve_decoupled_components!(
    ::Any, ::DirectedCanonicalizationWorkspace, ::G, ::Int, ::Bool
) where {G} = 0

@noinline function _directed_record_first_leaf!(
    workspace::DirectedCanonicalizationWorkspace, n::Int, depth::Int, is_composite::Bool
)::Nothing
    @inbounds for position in 1:n
        v = workspace.inverse_mapping[position]
        workspace.first_inverse_mapping[position] = v
        workspace.best_inverse_mapping[position] = v
    end
    @inbounds for level in 1:(depth - 1)
        p = workspace.current_path[level]
        workspace.first_path[level] = p
        workspace.best_path[level] = p
    end
    @inbounds for level in 1:depth
        c = workspace.current_codes[level]
        workspace.first_codes[level] = c
        workspace.best_codes[level] = c
        workspace.equal_first[level] = true
        workspace.versus_best[level] = 0
    end
    max_td = min(depth, _TRACE_MAX_DEPTH)
    @inbounds for level in 2:max_td
        tlen = workspace.cur_trace_len[level]
        workspace.first_trace_len[level] = tlen
        for s in 1:tlen
            v = workspace.cur_trace[s, level]
            workspace.first_trace[s, level] = v
            workspace.best_trace[s, level] = v
        end
    end
    workspace.first_leaf_depth = depth
    workspace.first_leaf_composite = is_composite
    workspace.best_leaf_depth = depth
    workspace.best_leaf_composite = is_composite
    workspace.has_best = true
    return nothing
end

@noinline function _directed_record_best_leaf!(
    workspace::DirectedCanonicalizationWorkspace, n::Int, depth::Int, is_composite::Bool
)::Nothing
    @inbounds for position in 1:n
        workspace.best_inverse_mapping[position] = workspace.inverse_mapping[position]
    end
    @inbounds for level in 1:(depth - 1)
        workspace.best_path[level] = workspace.current_path[level]
    end
    # The current path is now the best: its ancestors compare equal with it.
    @inbounds for level in 1:depth
        workspace.best_codes[level] = workspace.current_codes[level]
        workspace.versus_best[level] = 0
    end
    max_td = min(depth, _TRACE_MAX_DEPTH)
    @inbounds for level in 2:max_td
        tlen = workspace.cur_trace_len[level]
        for s in 1:tlen
            workspace.best_trace[s, level] = workspace.cur_trace[s, level]
        end
    end
    workspace.best_leaf_depth = depth
    workspace.best_leaf_composite = is_composite
    return nothing
end

# Handles the discrete partition at `depth` and returns the depth whose node continues.
function _record_directed_workspace_leaf!(
    refine!::R,
    workspace::DirectedCanonicalizationWorkspace,
    graph::G,
    depth::Int;
    allow_ss::Bool=true,
    is_composite::Bool=false,
)::Int where {R,G}
    n = graph.num_vertices
    _directed_leaf_inverse!(refine!, workspace, n, depth)
    workspace.search_leaves += 1
    if !workspace.has_best
        _directed_record_first_leaf!(workspace, n, depth, is_composite)
        L = depth - 1
        if allow_ss && _directed_supports_walks(refine!) && L >= 3
            total_targets = @inbounds workspace.target_offsets[depth]
            if total_targets - L >= 7
                return _directed_run_schreier_sims!(refine!, workspace, graph, depth)
            end
        end
        return depth - 1
    end
    codes = _directed_node_codes(refine!)
    if !workspace.find_canonical
        is_aut = if (!codes || workspace.equal_first[depth])
            if _directed_supports_walks(refine!)
                _directed_walk_is_automorphism(
                    refine!, workspace, graph, n, workspace.first_inverse_mapping
                )
            else
                iszero(
                    _directed_leaf_compare(
                        refine!,
                        workspace,
                        graph,
                        depth,
                        workspace.first_inverse_mapping,
                    ),
                )
            end
        else
            false
        end
        if is_aut
            resume = _directed_workspace_automorphism!(
                workspace, n, depth, workspace.first_inverse_mapping, workspace.first_path
            )
            _directed_local_orbits_union!(
                workspace, n, min(resume, depth - 1), workspace.first_inverse_mapping
            )
            return resume
        end
        resume = _directed_leaf_pool_match_or_store!(refine!, workspace, graph, n, depth)
        return iszero(resume) ? depth - 1 : resume
    end
    if (!codes || workspace.equal_first[depth]) && iszero(
        _directed_leaf_compare(
            refine!, workspace, graph, depth, workspace.first_inverse_mapping
        ),
    )
        resume = _directed_workspace_automorphism!(
            workspace, n, depth, workspace.first_inverse_mapping, workspace.first_path
        )
        _directed_local_orbits_union!(
            workspace, n, min(resume, depth - 1), workspace.first_inverse_mapping
        )
        return resume
    end
    # Leaves are ordered by their node codes first, then by their images.
    comparison = codes ? workspace.versus_best[depth] : 0
    if comparison > 0
        resume = _directed_leaf_pool_match_or_store!(refine!, workspace, graph, n, depth)
        return iszero(resume) ? depth - 1 : resume
    end
    if iszero(comparison)
        comparison = _directed_leaf_compare(
            refine!, workspace, graph, depth, workspace.best_inverse_mapping
        )
    end
    if comparison < 0
        _directed_record_best_leaf!(workspace, n, depth, is_composite)
    elseif iszero(comparison)
        resume = _directed_workspace_automorphism!(
            workspace, n, depth, workspace.best_inverse_mapping, workspace.best_path
        )
        _directed_local_orbits_union!(
            workspace, n, min(resume, depth - 1), workspace.best_inverse_mapping
        )
        return resume
    else
        resume = _directed_leaf_pool_match_or_store!(refine!, workspace, graph, n, depth)
        iszero(resume) || return resume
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
@inline function _directed_local_root(
    workspace::DirectedCanonicalizationWorkspace, depth::Int, vertex::Int
)::Int
    parent = workspace.local_orbits
    offset = (depth - 1) * length(workspace.colors)
    root = vertex
    @inbounds while parent[offset + root] != root
        root = parent[offset + root]
    end
    @inbounds while parent[offset + vertex] != root
        next = parent[offset + vertex]
        parent[offset + vertex] = root
        vertex = next
    end
    return root
end

# Adds the automorphism from the current leaf to `reference` to the local orbits of the
# depths `1:deepest`, whose nodes' paths it fixes.
function _directed_local_orbits_union!(
    workspace::DirectedCanonicalizationWorkspace,
    n::Int,
    deepest::Int,
    reference::Vector{Int},
)::Nothing
    _directed_store_generator!(workspace, n, reference)
    stride = length(workspace.colors)
    parent = workspace.local_orbits
    @inbounds for level in 1:deepest
        workspace.node_on_first_path[level] && continue
        offset = (level - 1) * stride
        if !workspace.local_ready[level]
            for vertex in 1:n
                parent[offset + vertex] = vertex
            end
            workspace.local_ready[level] = true
        end
        for position in 1:n
            source = workspace.inverse_mapping[position]
            image = reference[position]
            source == image && continue
            left = _directed_local_root(workspace, level, source)
            right = _directed_local_root(workspace, level, image)
            if left < right
                parent[offset + right] = left
            elseif right < left
                parent[offset + left] = right
            end
        end
    end
    return nothing
end

# Stores the automorphism from the current leaf to `reference`, while there is room.
function _directed_store_generator!(
    workspace::DirectedCanonicalizationWorkspace, n::Int, reference::Vector{Int}
)::Nothing
    workspace.generator_count < _DIRECTED_STORED_GENERATORS || return nothing
    stride = length(workspace.colors)
    needed = (workspace.generator_count + 1) * stride
    if length(workspace.generator_images) < needed
        cur_gens = div(length(workspace.generator_images), max(stride, 1))
        new_gens = min(
            _DIRECTED_STORED_GENERATORS, max(workspace.generator_count + 1, 8, 2 * cur_gens)
        )
        resize!(workspace.generator_images, new_gens * stride)
    end
    offset = workspace.generator_count * stride
    @inbounds for position in 1:n
        workspace.generator_images[offset + workspace.inverse_mapping[position]] = reference[position]
    end
    workspace.generator_count += 1
    return nothing
end

# Finds the fixed points and cycle minima of the stored automorphisms that lack them.
# `refined_colors` marks visited vertices of their cycles.
function _directed_ready_generators!(
    workspace::DirectedCanonicalizationWorkspace, n::Int
)::Nothing
    words = cld(n, 64)
    needed_words = workspace.generator_count * words
    if length(workspace.generator_fixed) < needed_words
        resize!(workspace.generator_fixed, _DIRECTED_STORED_GENERATORS * words)
        resize!(workspace.generator_minima, _DIRECTED_STORED_GENERATORS * words)
    end
    fixed = workspace.generator_fixed
    minima = workspace.generator_minima
    seen = workspace.refined_colors
    @inbounds for generator in (workspace.generators_ready + 1):(workspace.generator_count)
        offset = (generator - 1) * words
        image = (generator - 1) * length(workspace.colors)
        for word in 1:words
            fixed[offset + word] = UInt64(0)
            minima[offset + word] = UInt64(0)
        end
        for vertex in 1:n
            seen[vertex] = 0
        end
        for vertex in 1:n
            iszero(seen[vertex]) || continue
            workspace.generator_images[image + vertex] == vertex && (
                fixed[offset + ((vertex - 1) >> 6) + 1] |=
                    UInt64(1) << ((vertex - 1) & 63)
            )
            # Vertices are visited in increasing order: the first of a cycle is its minimum.
            minima[offset + ((vertex - 1) >> 6) + 1] |= UInt64(1) << ((vertex - 1) & 63)
            member = vertex
            while iszero(seen[member])
                seen[member] = 1
                member = workspace.generator_images[image + member]
            end
        end
    end
    workspace.generators_ready = workspace.generator_count
    return nothing
end

function _directed_local_union_gen!(
    workspace::DirectedCanonicalizationWorkspace, n::Int, depth::Int, generator::Int
)::Nothing
    stride = length(workspace.colors)
    parent = workspace.local_orbits
    offset = (depth - 1) * stride
    if !workspace.local_ready[depth]
        @inbounds for v in 1:n
            parent[offset + v] = v
        end
        workspace.local_ready[depth] = true
    end
    img_off = (generator - 1) * stride
    @inbounds for v in 1:n
        img = workspace.generator_images[img_off + v]
        v == img && continue
        left = _directed_local_root(workspace, depth, v)
        right = _directed_local_root(workspace, depth, img)
        if left < right
            parent[offset + right] = left
        elseif right < left
            parent[offset + left] = right
        end
    end
    return nothing
end

# Restricts the children left at `depth` by every stored automorphism, not yet applied, that
# fixes the depth's path.
function _directed_update_allowed!(
    workspace::DirectedCanonicalizationWorkspace, n::Int, depth::Int
)::Nothing
    workspace.generators_ready == workspace.generator_count ||
        _directed_ready_generators!(workspace, n)
    words = cld(n, 64)
    path = (depth - 1) * words
    first_new = workspace.allowed_count[depth] + 1
    off_first = !workspace.node_on_first_path[depth]
    @inbounds for generator in first_new:(workspace.generator_count)
        offset = (generator - 1) * words
        fixes = true
        for word in 1:words
            path_word = workspace.path_bits[path + word]
            fixes &= path_word & workspace.generator_fixed[offset + word] == path_word
        end
        fixes || continue
        for word in 1:words
            workspace.allowed[path + word] &= workspace.generator_minima[offset + word]
        end
        count = workspace.applicable_count[depth] + 1
        workspace.applicable[(depth - 1) * _DIRECTED_STORED_GENERATORS + count] = generator
        workspace.applicable_count[depth] = count
        if off_first
            if count == 2 && !workspace.local_ready[depth]
                first_gen = workspace.applicable[(depth - 1) * _DIRECTED_STORED_GENERATORS + 1]
                _directed_local_union_gen!(workspace, n, depth, first_gen)
            end
            count >= 2 && _directed_local_union_gen!(workspace, n, depth, generator)
        end
    end
    @inbounds workspace.allowed_count[depth] = workspace.generator_count
    return nothing
end

# Lists the target cell of `depth` in increasing order in `target_members` and returns its
# size.
function _directed_target_members!(
    ::Any,
    workspace::DirectedCanonicalizationWorkspace,
    graph::G,
    depth::Int,
    target_color::Int,
)::Int where {G}
    n = graph.num_vertices
    base = @inbounds workspace.target_offsets[depth]
    _ensure_target_capacity!(workspace, base + n)
    count = 0
    @inbounds for vertex in 1:n
        workspace.color_stack[vertex, depth] == target_color || continue
        count += 1
        workspace.target_members[base + count] = vertex
    end
    @inbounds workspace.target_offsets[depth + 1] = base + count
    return count
end

# Whether a search orders leaves by node codes first and prunes nodes by them. The reference
# kernel orders leaves by image alone: the one-word kernels are certified against its images.
_directed_node_codes(::Any)::Bool = false

# The code of the refined partition at `depth`: its cell sizes in color order, hashed.
function _directed_node_code(
    ::Any, workspace::DirectedCanonicalizationWorkspace, graph::G, depth::Int
)::Int where {G}
    n = graph.num_vertices
    counts = workspace.cell_counts
    @inbounds for color in 1:n
        counts[color] = 0
    end
    num_colors = 0
    @inbounds for vertex in 1:n
        color = workspace.color_stack[vertex, depth]
        counts[color] += 1
        num_colors = max(num_colors, color)
    end
    code = UInt64(num_colors)
    @inbounds for color in 1:num_colors
        code = (code ⊻ UInt64(counts[color])) * 0x100000001b3
    end
    return reinterpret(Int, code)
end

# Records the node code at `depth` and compares the current path with the first and best
# paths. Returns false when the node can be pruned: its codes differ from the first path's,
# so it holds no automorphism of the first leaf, and are below the best path's, so it holds
# no better leaf.
function _directed_node_invariant!(
    refine!::R, workspace::DirectedCanonicalizationWorkspace, graph::G, depth::Int
)::Bool where {R,G}
    is_comp = _directed_has_decoupled_components(refine!)
    if workspace.trace_active
        workspace.trace_aborted && return false
        code = _directed_node_code(refine!, workspace, graph, depth)
        @inbounds workspace.current_codes[depth] = code
        workspace.has_best || return true
        eq_first = workspace.trace_eq_first
        versus = workspace.trace_vs_best
        if is_comp
            if depth != workspace.first_leaf_depth || !workspace.first_leaf_composite
                eq_first = false
            end
            if iszero(versus) &&
                (depth != workspace.best_leaf_depth || !workspace.best_leaf_composite)
                versus = -1
            end
        else
            if depth > workspace.first_leaf_depth ||
                (depth == workspace.first_leaf_depth && workspace.first_leaf_composite)
                eq_first = false
            end
            if iszero(versus) && (
                depth > workspace.best_leaf_depth ||
                (depth == workspace.best_leaf_depth && workspace.best_leaf_composite)
            )
                versus = 1
            end
        end
        @inbounds workspace.equal_first[depth] = eq_first
        @inbounds workspace.versus_best[depth] = versus
        return workspace.find_canonical ? (eq_first || versus <= 0) : eq_first
    end
    code = _directed_node_code(refine!, workspace, graph, depth)
    @inbounds workspace.current_codes[depth] = code
    workspace.has_best || return true
    @inbounds begin
        parent_first = depth == 1 || workspace.equal_first[depth - 1]
        equal_first =
            parent_first &&
            depth <= workspace.first_leaf_depth &&
            code == workspace.first_codes[depth]
        if equal_first && (
            if is_comp
                (depth != workspace.first_leaf_depth || !workspace.first_leaf_composite)
            else
                (depth == workspace.first_leaf_depth && workspace.first_leaf_composite)
            end
        )
            equal_first = false
        end
        workspace.equal_first[depth] = equal_first
        if !workspace.find_canonical
            return equal_first
        end
        versus = depth == 1 ? 0 : workspace.versus_best[depth - 1]
        if iszero(versus)
            if depth > workspace.best_leaf_depth
                versus = 1
            else
                best = workspace.best_codes[depth]
                versus = code == best ? 0 : (code > best ? -1 : 1)
                if iszero(versus)
                    if is_comp
                        if depth != workspace.best_leaf_depth ||
                            !workspace.best_leaf_composite
                            versus = -1
                        end
                    elseif depth == workspace.best_leaf_depth &&
                        workspace.best_leaf_composite
                        versus = 1
                    end
                end
            end
        end
        workspace.versus_best[depth] = versus
    end
    return equal_first || versus <= 0
end

# Sets up the pruning state of a node at `depth`: no local orbits yet, its path bits, and the
# stored automorphisms of its parent that also fix its chosen vertex.
function _directed_enter_node!(
    workspace::DirectedCanonicalizationWorkspace, n::Int, depth::Int, on_first_path::Bool
)::Nothing
    words = cld(n, 64)
    @inbounds workspace.local_ready[depth] = false
    @inbounds workspace.node_on_first_path[depth] = on_first_path
    # The path bits of this depth are the parent's and its chosen vertex; every child is
    # allowed until a stored automorphism fixing the path is applied.
    @inbounds for word in 1:words
        workspace.path_bits[(depth - 1) * words + word] =
            depth == 1 ? UInt64(0) : workspace.path_bits[(depth - 2) * words + word]
        workspace.allowed[(depth - 1) * words + word] = typemax(UInt64)
    end
    @inbounds workspace.applicable_count[depth] = 0
    @inbounds workspace.allowed_count[depth] = 0
    if depth > 1
        chosen = workspace.current_path[depth - 1]
        word_index = ((chosen - 1) >> 6) + 1
        bit = UInt64(1) << ((chosen - 1) & 63)
        @inbounds workspace.path_bits[(depth - 1) * words + word_index] |= bit
        # A stored automorphism fixing this path fixes the parent's: of the parent's, keep
        # those that also fix the chosen vertex.
        @inbounds for index in 1:workspace.applicable_count[depth - 1]
            generator = workspace.applicable[(depth - 2) * _DIRECTED_STORED_GENERATORS + index]
            offset = (generator - 1) * words
            iszero(workspace.generator_fixed[offset + word_index] & bit) && continue
            for word in 1:words
                workspace.allowed[(depth - 1) * words + word] &= workspace.generator_minima[offset + word]
            end
            count = workspace.applicable_count[depth] + 1
            workspace.applicable[(depth - 1) * _DIRECTED_STORED_GENERATORS + count] =
                generator
            workspace.applicable_count[depth] = count
        end
        @inbounds workspace.allowed_count[depth] = workspace.allowed_count[depth - 1]
    end
    return nothing
end

@noinline function _directed_bfs_filter_children!(
    refine!::R,
    workspace::DirectedCanonicalizationWorkspace,
    graph::G,
    depth::Int,
    child_depth::Int,
    target_color::Int,
    members::Int,
    member_count::Int,
)::Int where {R,G}
    n = graph.num_vertices
    bfs_off = (depth - 1) * _BFS_MAX_WIDTH
    bfs_codes = workspace.bfs_codes
    bfs_order = workspace.bfs_order
    cur_trace = workspace.cur_trace
    best_trace = workspace.best_trace
    best_gen = 0
    best_code = typemin(Int)
    saw_diff = false
    use_bfs = true
    @inbounds for member in 1:member_count
        chosen_vertex = workspace.target_members[members + member]
        _directed_prepare_child!(
            refine!, workspace, n, depth, child_depth, target_color, chosen_vertex
        )
        workspace.current_path[depth] = chosen_vertex
        workspace.trace_active = false
        workspace.trace_aborted = false
        abort_vs_best = !iszero(best_gen)
        _directed_probe_trace!(
            refine!, workspace, graph, child_depth, target_color, abort_vs_best
        )
        if workspace.trace_active
            if workspace.trace_aborted
                saw_diff = true
                bfs_codes[bfs_off + member] = 0
            else
                tlen = workspace.cur_trace_len[child_depth]
                if iszero(best_gen) || workspace.trace_vs_best < 0
                    !iszero(best_gen) && (saw_diff = true)
                    best_gen += 1
                    for s in 1:tlen
                        best_trace[s, child_depth] = cur_trace[s, child_depth]
                    end
                    bfs_codes[bfs_off + member] = best_gen
                elseif iszero(workspace.trace_vs_best)
                    bfs_codes[bfs_off + member] = best_gen
                else
                    saw_diff = true
                    bfs_codes[bfs_off + member] = 0
                end
            end
        else
            c = _directed_node_code(refine!, workspace, graph, child_depth)
            if iszero(best_gen) || c > best_code
                !iszero(best_gen) && (saw_diff = true)
                best_gen += 1
                best_code = c
                bfs_codes[bfs_off + member] = best_gen
            elseif c == best_code
                bfs_codes[bfs_off + member] = best_gen
            else
                saw_diff = true
                bfs_codes[bfs_off + member] = 0
            end
        end
        _directed_restore_parent!(refine!, workspace, child_depth)
        if member == 4 && !saw_diff
            use_bfs = false
            break
        end
    end
    workspace.trace_active = false
    workspace.trace_aborted = false
    use_bfs || return 0
    max_count = 0
    @inbounds for member in 1:member_count
        if bfs_codes[bfs_off + member] == best_gen
            max_count += 1
            bfs_order[bfs_off + max_count] = member
        end
    end
    return max_count
end

function _search_directed_partition_workspace!(
    refine!::R,
    workspace::DirectedCanonicalizationWorkspace,
    graph::G,
    depth::Int,
    on_first_path::Bool,
    singleton_color::Int,
)::Int where {R,G}
    workspace.search_nodes += 1
    workspace.trace_active = false
    workspace.trace_aborted = false
    if depth == 1 && workspace.skip_root_refine
        workspace.skip_root_refine = false
    else
        refine!(workspace, graph, depth, singleton_color)
    end
    target_color = _directed_target(refine!, workspace, graph, depth)
    _directed_node_codes(refine!) &&
        !_directed_node_invariant!(refine!, workspace, graph, depth) &&
        return depth - 1
    iszero(target_color) &&
        return _record_directed_workspace_leaf!(refine!, workspace, graph, depth)
    if _directed_has_decoupled_components(refine!)
        n = graph.num_vertices
        if depth == 1 && !workspace.recording
            @inbounds for level in 1:(n + 1)
                workspace.order_factors[level] = 1
            end
            @inbounds for vertex in 1:n
                workspace.orbit_parent[vertex] = vertex
            end
        end
        return _directed_solve_decoupled_components!(
            refine!, workspace, graph, depth, on_first_path
        )
    end

    n = graph.num_vertices
    if depth == 1 && !workspace.recording
        @inbounds for level in 1:(n + 1)
            workspace.order_factors[level] = 1
        end
        @inbounds for vertex in 1:n
            workspace.orbit_parent[vertex] = vertex
        end
    end
    child_depth = depth + 1
    first_child = 0
    words = cld(n, 64)
    _ensure_depth_capacity!(workspace, depth)
    _directed_enter_node!(workspace, n, depth, on_first_path)
    depth == 1 && (@inbounds workspace.target_offsets[1] = 0)
    on_first_path && (@inbounds workspace.first_target_starts[depth] = target_color)
    members = @inbounds workspace.target_offsets[depth]
    member_count = _directed_target_members!(refine!, workspace, graph, depth, target_color)
    # Recording: the exact-twin transpositions of the first path's target cells, which the
    # search prunes without finding them as leaves. With the leaf automorphisms they generate
    # the group (McKay); twins are never split by refinement, so every twin pair meets here.
    if on_first_path && workspace.recording && !workspace.known_twin_free
        @inbounds for member in 2:member_count
            b = workspace.target_members[members + member]
            for earlier in 1:(member - 1)
                a = workspace.target_members[members + earlier]
                if _directed_twins(refine!, graph, a, b)
                    _directed_record_transposition!(workspace, n, a, b)
                    break
                end
            end
        end
    end
    # Canonical-sound shallow-BFS level expansion: when searching for the canonical form on
    # a large graph before the first leaf, pre-score all `member_count` children in a zero-
    # allocation probe-and-restore pass and retain only children achieving the lexicographic
    # maximum refinement trace (preserving increasing vertex order so first-path orbit root
    # pruning remains exact). Every strictly worse child is provably neither in the orbit of
    # the first child nor capable of beating the best trace.
    use_bfs =
        workspace.find_canonical &&
        depth <= _BFS_MAX_DEPTH &&
        n >= 128 &&
        4 <= member_count <= _BFS_MAX_WIDTH &&
        !workspace.has_best &&
        !iszero(singleton_color) &&
        _directed_node_codes(refine!) &&
        _directed_supports_walks(refine!)
    bfs_off = (depth - 1) * _BFS_MAX_WIDTH
    iter_count = member_count
    if use_bfs
        max_count = _directed_bfs_filter_children!(
            refine!,
            workspace,
            graph,
            depth,
            child_depth,
            target_color,
            members,
            member_count,
        )
        if max_count > 0
            iter_count = max_count
        else
            use_bfs = false
        end
    end
    child_dirty = false
    @inbounds for iter in 1:iter_count
        member = use_bfs ? workspace.bfs_order[bfs_off + iter] : iter
        chosen_vertex = workspace.target_members[members + member]
        # Off the first path, the automorphisms found below this node and the stored ones
        # that fix its path prune.
        if !on_first_path
            workspace.local_ready[depth] &&
                _directed_local_root(workspace, depth, chosen_vertex) != chosen_vertex &&
                continue
            workspace.allowed_count[depth] == workspace.generator_count ||
                _directed_update_allowed!(workspace, n, depth)
            iszero(
                workspace.allowed[(depth - 1) * words + ((chosen_vertex - 1) >> 6) + 1] &
                (UInt64(1) << ((chosen_vertex - 1) & 63)),
            ) && continue
        end
        # On the first path the orbits are those of automorphisms fixing this node, and an
        # orbit whose smallest vertex is smaller than this one has an explored child.
        on_first_path &&
            _directed_orbit_root(workspace, chosen_vertex) != chosen_vertex &&
            continue

        if !workspace.known_twin_free
            has_earlier_twin = false
            for earlier in 1:(member - 1)
                earlier_vertex = workspace.target_members[members + earlier]
                if _directed_twins(refine!, graph, chosen_vertex, earlier_vertex)
                    has_earlier_twin = true
                    on_first_path &&
                        _directed_orbit_union!(workspace, earlier_vertex, chosen_vertex)
                    break
                end
            end
            has_earlier_twin && continue
        end

        if child_dirty
            _directed_restore_parent!(refine!, workspace, child_depth)
            child_dirty = false
        end
        _directed_prepare_child!(
            refine!, workspace, n, depth, child_depth, target_color, chosen_vertex
        )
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
        if workspace.ss_unwinding
            if depth == workspace.ss_unwind_to
                workspace.ss_unwinding = false
            end
            child_dirty = false
        else
            child_dirty = true
        end
        resume < depth && return resume
        if on_first_path && workspace.ss_active
            ss = @inbounds workspace.schreier_sims[1]
            while ss.unioned_above > depth
                ss.unioned_above -= 1
                _ss_union_level_orbits!(ss, workspace, n, ss.unioned_above)
            end
        end
    end

    if on_first_path
        first_root = _directed_orbit_root(workspace, first_child)
        orbit_size = 0
        @inbounds for member in 1:member_count
            vertex = workspace.target_members[members + member]
            orbit_size += _directed_orbit_root(workspace, vertex) == first_root
        end
        workspace.order_factors[depth] = orbit_size
        order, overflowed = Base.mul_with_overflow(workspace.automorphism_order, orbit_size)
        workspace.automorphism_order = order
        workspace.order_overflowed |= overflowed
    end
    return depth - 1
end

# The group order written to a buffer; 0 when it overflows an `Int`, in which case the factors
# stay in the workspace and `canonical_automorphism_order` throws.
@inline function _directed_reported_order(workspace::DirectedCanonicalizationWorkspace)::Int
    return workspace.order_overflowed ? 0 : workspace.automorphism_order
end

# Starts a general search: trivial automorphism group and singleton orbits.
function _start_directed_workspace_search!(
    workspace::DirectedCanonicalizationWorkspace, n::Int
)::Nothing
    _reset_directed_workspace_search!(workspace)
    workspace.automorphism_order = 1
    workspace.order_overflowed = false
    if workspace.recording
        @inbounds for level in 1:(n + 1)
            workspace.order_factors[level] = 1
        end
        @inbounds for vertex in 1:n
            workspace.orbit_parent[vertex] = vertex
        end
    end
    return nothing
end

function _reset_directed_workspace_search!(
    workspace::DirectedCanonicalizationWorkspace
)::Nothing
    workspace.automorphism_order = 0
    workspace.has_best = false
    workspace.generator_count = 0
    workspace.generators_ready = 0
    workspace.search_nodes = 0
    workspace.search_leaves = 0
    workspace.refinement_rounds = 0
    workspace.leaf_pool_count = 0
    workspace.leaf_pool_next = 0
    workspace.ss_active = false
    workspace.ss_unwinding = false
    workspace.ss_unwind_to = 0
    workspace.trace_active = false
    workspace.trace_aborted = false
    workspace.skip_root_refine = false
    workspace.first_leaf_depth = 0
    workspace.first_leaf_composite = false
    workspace.best_leaf_depth = 0
    workspace.best_leaf_composite = false
    @inbounds for d in 1:_TRACE_MAX_DEPTH
        workspace.first_trace_len[d] = 0
        workspace.cur_trace_len[d] = 0
    end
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
    _ensure_dense_scratch!(workspace, n)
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
        buffer, graph, workspace.best_inverse_mapping, _directed_reported_order(workspace)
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
    _ensure_dense_scratch!(workspace, n)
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
        buffer, graph, workspace.best_inverse_mapping, _directed_reported_order(workspace)
    )
    return buffer
end

# The canonical rank of one old vertex from the active in-place result.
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

function canonical_automorphism_order(buffer::DirectedCanonicalizationBuffer)::Int
    iszero(buffer.automorphism_order) &&
        throw(OverflowError("the automorphism group order does not fit in an Int"))
    return buffer.automorphism_order
end

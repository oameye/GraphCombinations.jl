# --- Reusable production storage for directed canonicalization ---

const DIRECTED_STORED_GENERATORS = 128
const DIRECTED_LEAF_POOL = 32
const TRACE_MAX_DEPTH = 8
const TRACE_MAX_STEPS = 32
const SCHREIER_SIMS_LEAF_SLOTS = 256
const BFS_MAX_DEPTH = 3
const BFS_MAX_WIDTH = 64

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

mutable struct LeafPoolScratch
    hashes::Vector{UInt64}
    depths::Vector{Int}
    invs::Vector{Int}
    paths::Vector{Int}
    scratch_inv::Vector{Int}
    scratch_path::Vector{Int}
    count::Int
    next::Int
end

function LeafPoolScratch()
    return LeafPoolScratch(UInt64[], Int[], Int[], Int[], Int[], Int[], 0, 0)
end

mutable struct TraceBfsScratch
    first_trace::Matrix{UInt64}
    best_trace::Matrix{UInt64}
    cur_trace::Matrix{UInt64}
    first_trace_len::Vector{Int}
    cur_trace_len::Vector{Int}
    active::Bool
    aborted::Bool
    eq_first::Bool
    vs_best::Int
    bfs_codes::Vector{Int}
    bfs_order::Vector{Int}
end

function TraceBfsScratch()
    return TraceBfsScratch(
        zeros(UInt64, TRACE_MAX_STEPS, TRACE_MAX_DEPTH),
        zeros(UInt64, TRACE_MAX_STEPS, TRACE_MAX_DEPTH),
        zeros(UInt64, TRACE_MAX_STEPS, TRACE_MAX_DEPTH),
        allocate_zeros(Int, TRACE_MAX_DEPTH),
        allocate_zeros(Int, TRACE_MAX_DEPTH),
        false,
        false,
        false,
        0,
        allocate_zeros(Int, BFS_MAX_DEPTH * BFS_MAX_WIDTH),
        allocate_zeros(Int, BFS_MAX_DEPTH * BFS_MAX_WIDTH),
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
    root_colors::Vector{Int}
    refined_colors::Vector{Int}
    order::Vector{Int}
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
    # they compare with the best path's (negative: better, as `directed_leaf_compare`).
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
    # Up to `DIRECTED_STORED_GENERATORS` automorphisms, as nauty stores them: each one's fixed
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
    # The stored automorphisms that fix each depth's path, `DIRECTED_STORED_GENERATORS` slots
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
    # Miyazaki-type search trees); allocated only once a search sees at least 8 leaves.
    leaf_pool::LeafPoolScratch
    # Lazy Schreier-Sims BSGS scratch for high-symmetry targeted experimental walks.
    schreier_sims::Vector{DirectedSchreierSimsScratch}
    first_target_starts::Vector{Int}
    ss_active::Bool
    ss_unwinding::Bool
    ss_unwind_to::Int
    # Step-by-step Traces-style refinement traces and shallow-BFS level expansion scratch.
    trace_bfs::TraceBfsScratch
    find_canonical::Bool
    known_twin_free::Bool
    skip_root_refine::Bool
    first_leaf_depth::Int
    first_leaf_composite::Bool
    best_leaf_depth::Int
    best_leaf_composite::Bool
    automorphism_order::Int
    has_best::Bool
    search_leaves::Int
end

@noinline allocate_vector(::Type{T}, n::Int) where {T} = Vector{T}(undef, n)
@noinline allocate_zeros(::Type{T}, n::Int) where {T} = zeros(T, n)
@noinline allocate_ones(::Type{T}, n::Int) where {T} = ones(T, n)
@noinline allocate_fill(val::T, n::Int) where {T} = fill(val, n)

function DirectedCanonicalizationWorkspace(capacity::Integer)
    n = Int(capacity)
    n >= 0 || throw(ArgumentError("capacity must be non-negative."))
    words = cld(n, 64)
    small = n <= 64
    depth_cap = small ? n + 1 : min(n + 1, 16)
    return DirectedCanonicalizationWorkspace(
        allocate_vector(Int, n),
        allocate_vector(Int, n),
        allocate_vector(Int, n),
        allocate_vector(Int, n),
        allocate_vector(Int, n),
        allocate_vector(Int, n),
        allocate_vector(Int, n),
        allocate_vector(Int, n),
        allocate_vector(Int, n),
        allocate_vector(Int, n),
        allocate_vector(Int, n),
        allocate_vector(Int, n),
        allocate_zeros(Int, n + 1),
        allocate_zeros(Int, n + 1),
        allocate_zeros(Int, n + 1),
        allocate_zeros(Bool, n + 1),
        allocate_zeros(Int, n + 1),
        allocate_zeros(Int, n * depth_cap),
        depth_cap,
        allocate_zeros(Bool, n + 1),
        allocate_zeros(Bool, n + 1),
        0,
        allocate_zeros(UInt64, small ? words * DIRECTED_STORED_GENERATORS : 0),
        allocate_zeros(UInt64, small ? words * DIRECTED_STORED_GENERATORS : 0),
        allocate_zeros(Int, small ? n * DIRECTED_STORED_GENERATORS : 0),
        0,
        allocate_zeros(UInt64, words * (depth_cap + 1)),
        allocate_zeros(UInt64, words * (depth_cap + 1)),
        allocate_zeros(Int, n + 2),
        allocate_zeros(Int, DIRECTED_STORED_GENERATORS * (depth_cap + 1)),
        allocate_zeros(Int, n + 2),
        allocate_zeros(Int, max(2 * n, 64)),
        allocate_zeros(Int, n + 2),
        allocate_ones(Int, n + 1),
        false,
        false,
        Int[1],
        Int32[],
        Int32[],
        LeafPoolScratch(),
        DirectedSchreierSimsScratch[],
        allocate_zeros(Int, n + 1),
        false,
        false,
        0,
        TraceBfsScratch(),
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
    )
end

@inline function ensure_depth_capacity!(
    workspace::DirectedCanonicalizationWorkspace, depth::Int
)::Nothing
    depth <= workspace.depth_capacity && return nothing
    cap = length(workspace.colors)
    new_depth = min(cap + 1, max(depth, 2 * max(workspace.depth_capacity, 1)))
    words = cld(cap, 64)
    resize!(workspace.local_orbits, cap * new_depth)
    resize!(workspace.path_bits, words * (new_depth + 1))
    resize!(workspace.allowed, words * (new_depth + 1))
    resize!(workspace.applicable, DIRECTED_STORED_GENERATORS * (new_depth + 1))
    workspace.depth_capacity = new_depth
    return nothing
end

@inline function ensure_target_capacity!(
    workspace::DirectedCanonicalizationWorkspace, needed::Int
)::Nothing
    needed <= length(workspace.target_members) && return nothing
    resize!(workspace.target_members, max(needed, 2 * length(workspace.target_members)))
    return nothing
end

"""
    DirectedCanonicalizationBuffer(capacity)

Reusable output storage for internal directed canonicalization on graphs with at most
`capacity` vertices. It retains the old-vertex -> canonical-rank witness, the inverse
canonical-rank -> old-vertex order, and the exact color-preserving automorphism order.
"""
mutable struct DirectedCanonicalizationBuffer
    old_to_canonical::Vector{Int}
    canonical_to_old::Vector{Int}
    automorphism_order::Int
    num_vertices::Int
end

function DirectedCanonicalizationBuffer(capacity::Integer)
    n = Int(capacity)
    n >= 0 || throw(ArgumentError("capacity must be non-negative."))
    return DirectedCanonicalizationBuffer(
        Vector{Int}(undef, n), Vector{Int}(undef, n), 0, n
    )
end

@inline function pack_node_code(cells::Int, h::UInt64)::UInt64
    code_c = min(cells, (1 << 21) - 1) % UInt64
    return (code_c << 42) | (h & ((UInt64(1) << 42) - UInt64(1)))
end

@inline function trace_bfs_step!(
    cur_trace::Matrix{UInt64},
    first_trace::Matrix{UInt64},
    best_trace::Matrix{UInt64},
    depth::Int,
    cells::Int,
    trace::UInt64,
    step_idx::Int,
    use_trace::Bool,
    first_len::Int,
    eq_first::Bool,
    vs_best::Int,
)::Tuple{Int,Bool,Int,Bool}
    step_idx < TRACE_MAX_STEPS - 1 || return (step_idx, eq_first, vs_best, false)
    step_idx += 1
    step_sig = (UInt64(1) << 63) | pack_node_code(cells, trace)
    @inbounds cur_trace[step_idx, depth] = step_sig
    if use_trace
        if eq_first &&
            (step_idx > first_len || @inbounds(first_trace[step_idx, depth]) != step_sig)
            eq_first = false
        end
        if iszero(vs_best)
            bt = @inbounds best_trace[step_idx, depth]
            if step_sig != bt
                vs_best = step_sig > bt ? -1 : 1
            end
        end
        if !eq_first && vs_best > 0
            return (step_idx, eq_first, vs_best, true)
        end
    end
    return (step_idx, eq_first, vs_best, false)
end

@inline function trace_bfs_finalize!(
    tb::TraceBfsScratch,
    depth::Int,
    step_idx::Int,
    code_u::UInt64,
    use_trace::Bool,
    first_len::Int,
    eq_first::Bool,
    vs_best::Int,
)::Bool
    step_idx += 1
    @inbounds tb.cur_trace[step_idx, depth] = code_u
    @inbounds tb.cur_trace_len[depth] = step_idx
    if use_trace
        if eq_first &&
            (step_idx != first_len || @inbounds(tb.first_trace[step_idx, depth]) != code_u)
            eq_first = false
        end
        if iszero(vs_best)
            bt = @inbounds tb.best_trace[step_idx, depth]
            if code_u != bt
                vs_best = code_u > bt ? -1 : 1
            end
        end
        if !eq_first && vs_best > 0
            tb.active = true
            tb.aborted = true
            return true
        end
    end
    tb.active = true
    tb.aborted = false
    tb.eq_first = eq_first
    tb.vs_best = vs_best
    return false
end

function write_directed_buffer!(
    buffer::DirectedCanonicalizationBuffer,
    n::Int,
    best_inverse_mapping::Vector{Int},
    automorphism_order::Int,
    compute_inverse::Bool=true,
)::DirectedCanonicalizationBuffer
    if compute_inverse
        @inbounds for rank in 1:n
            old_v = best_inverse_mapping[rank]
            buffer.canonical_to_old[rank] = old_v
            buffer.old_to_canonical[old_v] = rank
        end
    else
        iszero(n) || copyto!(buffer.canonical_to_old, 1, best_inverse_mapping, 1, n)
    end
    buffer.automorphism_order = automorphism_order
    buffer.num_vertices = n
    return buffer
end

@noinline function check_directed_workspace_capacity(
    buffer::DirectedCanonicalizationBuffer,
    workspace::DirectedCanonicalizationWorkspace,
    graph::G,
)::Nothing where {G}
    n = graph.num_vertices
    length(workspace.colors) >= n || throw(
        DimensionMismatch("directed canonicalization workspace capacity is too small")
    )
    length(workspace.root_colors) >= n || throw(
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
    return nothing
end

function directed_workspace_initialize_colors!(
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
            workspace.root_colors[vertex] = 1
        end
        return nothing
    end
    order = workspace.order
    @inbounds for vertex in 1:n
        order[vertex] = vertex
    end
    heapsort_range!(order, 1, n, KeyVectorLess(colors))

    next_color = 0
    previous_value = 0
    @inbounds for index in 1:n
        vertex = order[index]
        value = colors[vertex]
        if index == 1 || value != previous_value
            next_color += 1
            previous_value = value
        end
        workspace.root_colors[vertex] = next_color
    end
    return nothing
end

# Orbit helpers for any search workspace with `orbit_parent`, `inverse_mapping` and
# `current_path`.
@inline function directed_orbit_root(workspace::W, vertex::Int)::Int where {W}
    return find_root(workspace.orbit_parent, vertex)
end

@inline function directed_orbit_union!(
    workspace::W, left::Int, right::Int
)::Nothing where {W}
    return union_min_root!(workspace.orbit_parent, left, right)
end

# Records the automorphism that maps the current leaf onto the leaf `reference` and returns
# the depth of the deepest common ancestor of the current path, which leads to a leaf at
# `depth`, and `path`. The automorphism fixes the common prefix and maps the current child of
# that ancestor to the child on `path`, so the current child's subtree holds nothing new.
function directed_workspace_automorphism!(
    workspace::W, n::Int, depth::Int, reference::Vector{Int}, path::Vector{Int}
)::Int where {W}
    directed_record_automorphism!(workspace, n, reference)
    @inbounds for position in 1:n
        s = workspace.inverse_mapping[position]
        t = reference[position]
        s == t && continue
        directed_orbit_union!(workspace, s, t)
    end
    ancestor = 1
    @inbounds while ancestor < depth && workspace.current_path[ancestor] == path[ancestor]
        ancestor += 1
    end
    return ancestor
end

@inline function clear_recorded!(workspace::DirectedCanonicalizationWorkspace)::Nothing
    empty!(workspace.recorded_offsets)
    push!(workspace.recorded_offsets, 1)
    empty!(workspace.recorded_domain)
    empty!(workspace.recorded_images)
    return nothing
end

# Appends the automorphism from the current leaf to `reference` in recording mode.
directed_record_automorphism!(::Any, ::Int, ::Vector{Int}) = nothing
function directed_record_automorphism!(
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
function directed_record_transposition!(
    workspace::DirectedCanonicalizationWorkspace, ::Int, a::Int, b::Int
)::Nothing
    a == b && return nothing
    lo, hi = a < b ? (a, b) : (b, a)
    push!(workspace.recorded_domain, Int32(lo), Int32(hi))
    push!(workspace.recorded_images, Int32(hi), Int32(lo))
    push!(workspace.recorded_offsets, length(workspace.recorded_domain) + 1)
    return nothing
end

# The group order written to a buffer; 0 when it overflows an `Int`, in which case the factors
# stay in the workspace and `canonical_automorphism_order` throws.
@inline function directed_reported_order(workspace::DirectedCanonicalizationWorkspace)::Int
    return workspace.order_overflowed ? 0 : workspace.automorphism_order
end

# Starts a general search: trivial automorphism group and singleton orbits.
function start_directed_workspace_search!(
    workspace::DirectedCanonicalizationWorkspace, n::Int
)::Nothing
    reset_directed_workspace_search!(workspace)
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

function reset_directed_workspace_search!(
    workspace::DirectedCanonicalizationWorkspace
)::Nothing
    workspace.automorphism_order = 0
    workspace.has_best = false
    workspace.generator_count = 0
    workspace.generators_ready = 0
    workspace.search_leaves = 0
    lp = workspace.leaf_pool
    lp.count = 0
    lp.next = 0
    workspace.ss_active = false
    workspace.ss_unwinding = false
    workspace.ss_unwind_to = 0
    tb = workspace.trace_bfs
    tb.active = false
    tb.aborted = false
    workspace.skip_root_refine = false
    workspace.first_leaf_depth = 0
    workspace.first_leaf_composite = false
    workspace.best_leaf_depth = 0
    workspace.best_leaf_composite = false
    @inbounds for d in 1:TRACE_MAX_DEPTH
        tb.first_trace_len[d] = 0
        tb.cur_trace_len[d] = 0
    end
    return nothing
end

mutable struct PackedLevelwiseOrbitWorkspace
    base::PackedLevelwiseWorkspace
    parent::Vector{Int}
    orbit_weight::Vector{Int}
    path_ready::Vector{Bool}
    permutation::Vector{Int}
    generators::Int
    generator_unions::Int
    orbit_path_skips::Int
end

function PackedLevelwiseOrbitWorkspace(
    capacity::Integer; frontier_capacity::Integer=max(256, 16 * max(Int(capacity), 1))
)
    n = Int(capacity)
    frontier = Int(frontier_capacity)
    return PackedLevelwiseOrbitWorkspace(
        PackedLevelwiseWorkspace(n; frontier_capacity=frontier),
        zeros(Int, frontier),
        zeros(Int, frontier),
        falses(frontier),
        zeros(Int, max(n, 1)),
        0,
        0,
        0,
    )
end

@inline function frontier_find!(candidate::PackedLevelwiseOrbitWorkspace, node::Int)::Int
    parent = candidate.parent
    root = node
    @inbounds while parent[root] != root
        root = parent[root]
    end
    current = node
    @inbounds while parent[current] != current
        next = parent[current]
        parent[current] = root
        current = next
    end
    return root
end

@inline function frontier_union_min!(
    candidate::PackedLevelwiseOrbitWorkspace, left::Int, right::Int
)::Bool
    left_root = frontier_find!(candidate, left)
    right_root = frontier_find!(candidate, right)
    left_root == right_root && return false
    low = min(left_root, right_root)
    high = max(left_root, right_root)
    @inbounds candidate.parent[high] = low
    candidate.generator_unions += 1
    return true
end

function frontier_store_path_inverse!(
    candidate::PackedLevelwiseOrbitWorkspace, node::Int, n::Int
)::Nothing
    base = candidate.base
    @inbounds for canonical_vertex in 1:n
        base.retained_inverses[levelwise_slot(base, node, canonical_vertex)] = base.scratch_inverse[canonical_vertex]
    end
    candidate.path_ready[node] = true
    return nothing
end

function frontier_build_generator!(
    candidate::PackedLevelwiseOrbitWorkspace, retained::Int, n::Int
)::Nothing
    base = candidate.base
    @inbounds for canonical_vertex in 1:n
        left_vertex = base.retained_inverses[levelwise_slot(
            base, retained, canonical_vertex
        )]
        right_vertex = base.scratch_inverse[canonical_vertex]
        candidate.permutation[left_vertex] = right_vertex
    end
    return nothing
end

function frontier_partition_transport_by_generator(
    candidate::PackedLevelwiseOrbitWorkspace,
    colors::Vector{Int},
    left::Int,
    right::Int,
    n::Int,
)::Bool
    base = candidate.base
    permutation = candidate.permutation
    @inbounds for vertex in 1:n
        colors[levelwise_slot(base, left, vertex)] ==
        colors[levelwise_slot(base, right, permutation[vertex])] || return false
    end
    return true
end

function frontier_apply_generator!(
    candidate::PackedLevelwiseOrbitWorkspace, colors::Vector{Int}, count::Int, n::Int
)::Nothing
    candidate.generators += 1
    @inbounds for left in 1:count
        for right in 1:count
            frontier_partition_transport_by_generator(candidate, colors, left, right, n) ||
                continue
            frontier_union_min!(candidate, left, right)
            break
        end
    end
    return nothing
end

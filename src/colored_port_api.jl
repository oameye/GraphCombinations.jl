struct _ReadOnlyArray{T,N,A<:AbstractArray{T,N}} <: AbstractArray{T,N}
    _parent::A
end

Base.size(array::_ReadOnlyArray) = size(array._parent)
Base.axes(array::_ReadOnlyArray) = axes(array._parent)
Base.IndexStyle(::Type{<:_ReadOnlyArray{T,N,A}}) where {T,N,A} = Base.IndexStyle(A)
@inline Base.getindex(array::_ReadOnlyArray, i::Int) = getindex(array._parent, i)
@inline Base.getindex(array::_ReadOnlyArray, indices::Vararg{Int}) =
    getindex(array._parent, indices...)

"""
    ColoredPortState

Read-only view of a partial port matching, as a transport sees it.

Read it with [`port_edges`](@ref), [`source_port_counts`](@ref) and [`target_port_counts`](@ref);
the views cannot mutate the traversal's arrays.
"""
struct ColoredPortState
    _state::_PortMatchingState
end

function ColoredPortState(
    edges::AbstractVector{ColoredPortEdge},
    source_ports::AbstractMatrix{<:Integer},
    target_ports::AbstractMatrix{<:Integer},
)::ColoredPortState
    return ColoredPortState(
        _PortMatchingState(
            collect(ColoredPortEdge, edges),
            Matrix{Int}(source_ports),
            Matrix{Int}(target_ports),
        ),
    )
end

"""
    port_edges(state)

Return a read-only view of the placed [`ColoredPortEdge`](@ref)s of the partial port matching
`state`.
"""
port_edges(state::ColoredPortState) = _ReadOnlyArray(state._state.edges)

"""
    source_port_counts(state)

Return a read-only view of the free source ports of the partial port matching `state`, one row per
vertex and one column per source port color.
"""
source_port_counts(state::ColoredPortState) = _ReadOnlyArray(state._state.source_ports)

"""
    target_port_counts(state)

Return a read-only view of the free target ports of the partial port matching `state`, one row per
vertex and one column per target port color.
"""
target_port_counts(state::ColoredPortState) = _ReadOnlyArray(state._state.target_ports)

"""
    PortRelabeling

Vertex relabeling that maps a raw port state to its canonical state.

Read it with [`canonical_rank`](@ref) and [`canonical_permutation`](@ref). Fixed vertices map to
themselves.
"""
struct PortRelabeling
    vertex_map::_ReadOnlyArray{Int,1,Vector{Int}}
    inverse::_ReadOnlyArray{Int,1,Vector{Int}}
end

function PortRelabeling(vertex_map::AbstractVector{<:Integer})
    map = collect(Int, vertex_map)
    return PortRelabeling(_ReadOnlyArray(map), _ReadOnlyArray(invperm(map)))
end

@inline _port_relabeling_view(vertex_map::Vector{Int}, inverse::Vector{Int}) =
    PortRelabeling(_ReadOnlyArray(vertex_map), _ReadOnlyArray(inverse))

"""
    PortGenerationStats

Traversal statistics returned by [`generation_statistics`](@ref).

`relabeling_count` is the number of port relabelings the traversal canonicalizes over, and
`layer_states[k]` the number of canonical states with `k - 1` placed edges. `transitions` counts the
children, `canonicalization_calls` the calls to the canonicalizer, `merged_transitions` the
children that joined an existing canonical state, and `pruned_transitions` the children rejected
by [`keep`](@ref) before canonicalization (zero without a pruning rule).
"""
struct PortGenerationStats
    relabeling_count::Int
    layer_states::Vector{Int}
    transitions::Int
    canonicalization_calls::Int
    merged_transitions::Int
    pruned_transitions::Int
end

function PortGenerationStats(stats::_PrunedPortGenerationStats)
    return PortGenerationStats(
        stats.automorphisms,
        stats.layer_states,
        stats.transitions,
        stats.canonicalization_calls,
        stats.merged_transitions,
        stats.pruned_transitions,
    )
end

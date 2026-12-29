# --- Public colored-port types and AbstractTransport interface ---

"""
    AbstractTransport{W}

Supertype of custom weights of type `W` carried through [`PortMatching`](@ref) generation, with an
optional pruning rule.

A subtype defines [`transport_weight`](@ref) and may define [`initial_weight`](@ref) (default
`one(W)`) and [`keep`](@ref) (default `true`). `transport_weight` must be additive in the parent
weight: the generator sums the weights of all transitions into one canonical state and drops
states whose sum is zero. Fixed-width integer weights accumulate with overflow checks.
"""
abstract type AbstractTransport{W} end

port_weight_type(::Type{<:AbstractTransport{W}}) where {W} = W

"""
    initial_weight(t, raw, canonical, witness)

Return the weight of the empty state for the transport `t`; `one(W)` by default.

It is called once, with the raw and canonical empty [`ColoredPortState`](@ref)s and the
[`PortRelabeling`](@ref) `witness` between them.
"""
initial_weight(::AbstractTransport{W}, raw, canonical, witness) where {W} = one(W)

"""
    transport_weight(t, parent_weight, target_multiplicity, added_edge, raw_child, canonical_child, witness)

Return the weight that one transition contributes to `canonical_child` for the transport `t`.

`parent_weight` refers to the labeling of the canonical parent. `added_edge` is the
[`ColoredPortEdge`](@ref) the transition adds, and `target_multiplicity` the number of free target
ports it could have used. `raw_child` and `canonical_child` are [`ColoredPortState`](@ref)s, and
the [`PortRelabeling`](@ref) `witness` maps the first to the second. The result must be additive
in `parent_weight`.

The traversal reuses the storage backing `raw_child` and `canonical_child` across transitions;
copy any data that must outlive the call.
"""
function transport_weight end

"""
    keep(t, state, added_edge)

Return whether the transport or rule `t` keeps the raw child `state` reached by adding
`added_edge`.

Defaults to `true` for subtypes of [`AbstractTransport`](@ref); for the rule of a
[`PrunedMultiplicities`](@ref), there is no default. The rule must be invariant under the
problem's relabelings and monotone: a rejected state has no kept extension. Rejected states are
not canonicalized. The traversal reuses the storage backing `state` across transitions; copy any
data that must outlive the call.
"""
keep(::AbstractTransport, state, added_edge) = true

struct ReadOnlyArray{T,N,A<:AbstractArray{T,N}} <: AbstractArray{T,N}
    data::A
end

Base.size(array::ReadOnlyArray) = size(array.data)
Base.axes(array::ReadOnlyArray) = axes(array.data)
Base.IndexStyle(::Type{<:ReadOnlyArray{T,N,A}}) where {T,N,A} = Base.IndexStyle(A)
@inline Base.getindex(array::ReadOnlyArray, i::Int) = getindex(array.data, i)
@inline Base.getindex(array::ReadOnlyArray, indices::Vararg{Int}) =
    getindex(array.data, indices...)

"""
    ColoredPortEdge(source, target, source_port_color, target_port_color)

Directed edge of a port matching, from vertex `source` to vertex `target`.

The edge leaves through a source port of color `source_port_color` and enters through a target
port of color `target_port_color`, the columns of [`source_ports`](@ref) and
[`target_ports`](@ref). Its fields carry these names and are public.
"""
struct ColoredPortEdge
    source::Int
    target::Int
    source_port_color::Int
    target_port_color::Int
end

function Base.isequal(a::ColoredPortEdge, b::ColoredPortEdge)
    return a.source == b.source &&
           a.target == b.target &&
           a.source_port_color == b.source_port_color &&
           a.target_port_color == b.target_port_color
end
Base.:(==)(a::ColoredPortEdge, b::ColoredPortEdge) = isequal(a, b)
function Base.hash(edge::ColoredPortEdge, h::UInt)
    return hash(
        edge.target_port_color,
        hash(
            edge.source_port_color,
            hash(edge.target, hash(edge.source, hash(ColoredPortEdge, h))),
        ),
    )
end
function Base.isless(a::ColoredPortEdge, b::ColoredPortEdge)
    a.source == b.source || return a.source < b.source
    a.target == b.target || return a.target < b.target
    a.source_port_color == b.source_port_color ||
        return a.source_port_color < b.source_port_color
    return a.target_port_color < b.target_port_color
end

"""
Internal specification for a directed colored-port matching problem.

Rows of `source_ports` and `target_ports` are vertices; columns are opaque source/target port
colors. `compatibility[vₛ, cₛ, vₜ, cₜ]` is the complete pair-local admissibility relation.
Vertices may be relabeled only within equal `vertex_colors` and port counts, and only by
permutations preserving the admissibility relation.
"""
struct PortMatchingProblem
    vertex_colors::Vector{Int}
    source_ports::Matrix{Int}
    target_ports::Matrix{Int}
    compatibility::BitArray{4}

    function PortMatchingProblem(
        vertex_colors::AbstractVector{<:Integer},
        source_ports::AbstractMatrix{<:Integer},
        target_ports::AbstractMatrix{<:Integer},
        compatibility::AbstractArray{Bool,4},
    )::PortMatchingProblem
        colors = collect(Int, vertex_colors)
        sources = Matrix{Int}(source_ports)
        targets = Matrix{Int}(target_ports)
        compatible = BitArray(compatibility)

        num_vertices = length(colors)
        size(sources, 1) == num_vertices ||
            throw(ArgumentError("source-port rows must match the number of vertices."))
        size(targets, 1) == num_vertices ||
            throw(ArgumentError("target-port rows must match the number of vertices."))
        size(compatible) ==
        (num_vertices, size(sources, 2), num_vertices, size(targets, 2)) || throw(
            ArgumentError(
                "compatibility dimensions must be vertex/source-color/vertex/target-color.",
            ),
        )
        any(x -> x < 0, sources) &&
            throw(ArgumentError("source-port counts must be non-negative."))
        any(x -> x < 0, targets) &&
            throw(ArgumentError("target-port counts must be non-negative."))
        sum(sources) == sum(targets) ||
            throw(ArgumentError("source and target port totals must agree."))

        return new(colors, sources, targets, compatible)
    end
end

struct PortMatchingState
    edges::Vector{ColoredPortEdge}
    source_ports::Matrix{Int}
    target_ports::Matrix{Int}
end

struct PortSourceCursor
    found::Bool
    vertex::Int
    color::Int
end

struct PortStateKey
    edges::Vector{ColoredPortEdge}
    source_ports::Vector{Int}
    target_ports::Vector{Int}
end

function Base.isequal(a::PortStateKey, b::PortStateKey)
    return isequal(a.edges, b.edges) &&
           isequal(a.source_ports, b.source_ports) &&
           isequal(a.target_ports, b.target_ports)
end
Base.:(==)(a::PortStateKey, b::PortStateKey) = isequal(a, b)
function Base.hash(key::PortStateKey, h::UInt)
    return hash(
        key.target_ports, hash(key.source_ports, hash(key.edges, hash(PortStateKey, h)))
    )
end

"""
    ColoredPortState

Read-only view of a partial port matching, as a transport sees it.

Read it with [`port_edges`](@ref), [`source_port_counts`](@ref) and [`target_port_counts`](@ref);
the views cannot mutate the traversal's arrays. States passed to [`keep`](@ref) and
[`transport_weight`](@ref) are backed by scratch storage reused across transitions and must be
copied if retained beyond the callback.
"""
struct ColoredPortState
    state::PortMatchingState
end

function ColoredPortState(
    edges::AbstractVector{ColoredPortEdge},
    source_ports::AbstractMatrix{<:Integer},
    target_ports::AbstractMatrix{<:Integer},
)::ColoredPortState
    return ColoredPortState(
        PortMatchingState(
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
port_edges(state::ColoredPortState) = ReadOnlyArray(state.state.edges)

"""
    source_port_counts(state)

Return a read-only view of the free source ports of the partial port matching `state`, one row per
vertex and one column per source port color.
"""
source_port_counts(state::ColoredPortState) = ReadOnlyArray(state.state.source_ports)

"""
    target_port_counts(state)

Return a read-only view of the free target ports of the partial port matching `state`, one row per
vertex and one column per target port color.
"""
target_port_counts(state::ColoredPortState) = ReadOnlyArray(state.state.target_ports)

"""
    UndirectedPortState

Read-only view of a partial [`UndirectedPortMatching`](@ref), as a pruning rule sees it.

Read it with [`port_edges`](@ref) and [`port_counts`](@ref); the views cannot mutate the
traversal's arrays. States passed to [`keep`](@ref) are backed by scratch storage reused across
transitions and must be copied if retained beyond the callback.
"""
struct UndirectedPortState
    edges::Vector{ColoredPortEdge}
    ports::Matrix{Int}
end

"""
    port_edges(state::UndirectedPortState)

Return a read-only view of the placed [`ColoredPortEdge`](@ref)s of `state`.
"""
port_edges(state::UndirectedPortState) = ReadOnlyArray(state.edges)

"""
    port_counts(state::UndirectedPortState)

Return a read-only view of the free ports of `state`, one row per vertex and one column per port
color.
"""
port_counts(state::UndirectedPortState) = ReadOnlyArray(state.ports)

"""
    PortRelabeling

Vertex relabeling that maps a raw port state to its canonical state.

Read it with [`canonical_rank`](@ref) and [`canonical_permutation`](@ref). Fixed vertices map to
themselves.
"""
struct PortRelabeling
    vertex_map::ReadOnlyArray{Int,1,Vector{Int}}
    inverse::ReadOnlyArray{Int,1,Vector{Int}}
end

function PortRelabeling(vertex_map::AbstractVector{<:Integer})
    map = collect(Int, vertex_map)
    return PortRelabeling(ReadOnlyArray(map), ReadOnlyArray(invperm(map)))
end

"""
    canonical_rank(witness::PortRelabeling, v)

Return the canonical label of original vertex `v` under the port relabeling `witness`.
"""
canonical_rank(w::PortRelabeling, v::Integer)::Int = w.vertex_map[v]

"""
    canonical_permutation(witness::PortRelabeling)

Return the original vertex at each canonical label of the port relabeling `witness`.

It inverts `canonical_rank(witness, v)` and allocates nothing.
"""
canonical_permutation(w::PortRelabeling) = w.inverse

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

# --- Fermion loop counting and (-N_f)^L port-matching transport ---

"""
    FermionLoopTransport(nf[, fermion_ports])

[`AbstractTransport`](@ref) for [`PortMatching`](@ref) generation that weights each diagram by
`(-nf)^L`, where `L` is the number of closed directed fermion loops.

`nf` may be any numeric or algebraic weight type `W` (such as `BigInt`, `Rational{BigInt}`,
`Float64`, or a dual number type). `fermion_ports` is either `nothing` (default, treating every
port-color pair as a fermion propagator) or a `Bool` matrix `fermion_ports[source_color, target_color]`
marking which port-color pairs carry fermion lines.

Each vertex may have at most one incoming and one outgoing port for each fermion port color so
that fermion lines form disjoint directed paths and cycles.
"""
struct FermionLoopTransport{W,M<:Union{Nothing,BitMatrix}} <: AbstractTransport{W}
    nf::W
    fermion_ports::M
end

FermionLoopTransport(nf::W) where {W} = FermionLoopTransport{W,Nothing}(nf, nothing)
function FermionLoopTransport(nf::W, ::Nothing) where {W}
    return FermionLoopTransport{W,Nothing}(nf, nothing)
end
function FermionLoopTransport(nf::W, fermion_ports::AbstractMatrix{Bool}) where {W}
    return FermionLoopTransport{W,BitMatrix}(nf, BitMatrix(fermion_ports))
end

@inline _is_fermion_port(::Nothing, ::Int, ::Int)::Bool = true
@inline _is_fermion_port(mask::BitMatrix, sc::Int, tc::Int)::Bool = mask[sc, tc]

function _validate_fermion_ports(
    ::Nothing, sources::AbstractMatrix{<:Integer}, targets::AbstractMatrix{<:Integer}
)::Nothing
    @inbounds for v in axes(sources, 1), sc in axes(sources, 2)
        sources[v, sc] <= 1 || throw(
            ArgumentError(
                "FermionLoopTransport requires at most 1 outgoing port per vertex and fermion color; got $(sources[v, sc]) at vertex $v, color $sc.",
            ),
        )
    end
    @inbounds for v in axes(targets, 1), tc in axes(targets, 2)
        targets[v, tc] <= 1 || throw(
            ArgumentError(
                "FermionLoopTransport requires at most 1 incoming port per vertex and fermion color; got $(targets[v, tc]) at vertex $v, color $tc.",
            ),
        )
    end
    return nothing
end

function _validate_fermion_ports(
    mask::BitMatrix, sources::AbstractMatrix{<:Integer}, targets::AbstractMatrix{<:Integer}
)::Nothing
    ns, nt = size(sources, 2), size(targets, 2)
    size(mask) == (ns, nt) ||
        throw(ArgumentError("fermion_ports must have size ($ns, $nt); got $(size(mask))."))
    @inbounds for sc in 1:ns, tc in 1:nt
        mask[sc, tc] || continue
        for v in axes(sources, 1)
            sources[v, sc] <= 1 || throw(
                ArgumentError(
                    "FermionLoopTransport requires at most 1 outgoing port per vertex for fermion source color $sc; got $(sources[v, sc]) at vertex $v.",
                ),
            )
            targets[v, tc] <= 1 || throw(
                ArgumentError(
                    "FermionLoopTransport requires at most 1 incoming port per vertex for fermion target color $tc; got $(targets[v, tc]) at vertex $v.",
                ),
            )
        end
    end
    return nothing
end

function initial_weight(
    t::FermionLoopTransport{W,M},
    raw::ColoredPortState,
    ::ColoredPortState,
    ::PortRelabeling,
)::W where {W,M}
    _validate_fermion_ports(
        t.fermion_ports, source_port_counts(raw), target_port_counts(raw)
    )
    return one(W)
end

keep(::FermionLoopTransport, ::ColoredPortState, ::ColoredPortEdge)::Bool = true

function _closes_fermion_cycle(
    edges::AbstractVector{ColoredPortEdge}, added::ColoredPortEdge
)::Bool
    src = added.source
    dst = added.target
    src == dst && return true
    sc = added.source_port_color
    tc = added.target_port_color
    limit = length(edges) - 1
    current = dst
    steps = 0
    @inbounds while steps < limit
        found_next = 0
        for idx in 1:limit
            e = edges[idx]
            if e.source == current && e.source_port_color == sc && e.target_port_color == tc
                found_next = e.target
                break
            end
        end
        found_next == 0 && return false
        found_next == src && return true
        current = found_next
        steps += 1
    end
    return false
end

function transport_weight(
    t::FermionLoopTransport{W,M},
    parent_weight::W,
    target_multiplicity::Int,
    added_edge::ColoredPortEdge,
    raw_child::ColoredPortState,
    ::ColoredPortState,
    ::PortRelabeling,
)::W where {W,M}
    weighted =
        target_multiplicity == 1 ? parent_weight : parent_weight * target_multiplicity
    if !_is_fermion_port(
        t.fermion_ports, added_edge.source_port_color, added_edge.target_port_color
    )
        return weighted
    end
    if _closes_fermion_cycle(port_edges(raw_child), added_edge)
        return (-t.nf) * weighted
    end
    return weighted
end

function _count_cycles_for_color(g::ColoredDiGraph, color::Int)::Int
    n = num_vertices(g)
    next_vertex = zeros(Int, n)
    in_deg = zeros(Int, n)
    offsets = g.offsets
    targets = g.targets
    ec = g.edge_colors
    mults = g.multiplicities
    @inbounds for u in 1:n
        for idx in offsets[u]:(offsets[u + 1] - 1)
            ec[idx] == color || continue
            m = mults[idx]
            m > 1 && throw(
                ArgumentError(
                    "count_fermion_loops requires at most 1 outgoing edge per vertex for color $color; vertex $u has multiplicity $m.",
                ),
            )
            next_vertex[u] != 0 && throw(
                ArgumentError(
                    "count_fermion_loops requires at most 1 outgoing edge per vertex for color $color; vertex $u has out-degree > 1.",
                ),
            )
            v = targets[idx]
            in_deg[v] += 1
            in_deg[v] > 1 && throw(
                ArgumentError(
                    "count_fermion_loops requires at most 1 incoming edge per vertex for color $color; vertex $v has in-degree > 1.",
                ),
            )
            next_vertex[u] = v
        end
    end

    # State: 0 = unvisited, >0 = visited in traversal `mark`, -1 = finished.
    state = zeros(Int, n)
    loops = 0
    @inbounds for start in 1:n
        (state[start] != 0 || next_vertex[start] == 0) && continue
        current = start
        while current != 0 && state[current] == 0
            state[current] = start
            current = next_vertex[current]
        end
        if current != 0 && state[current] == start
            loops += 1
        end
    end
    return loops
end

"""
    count_fermion_loops(g::ColoredDiGraph; edge_colors=nothing) -> Int

Count the total number of closed directed cycles formed by fermion edges in `g`.

If `edge_colors` is `nothing`, every distinct edge color present in `g` is counted independently;
otherwise only edge colors in `edge_colors` are counted. Each vertex must have in-degree at most 1
and out-degree at most 1 in each counted edge color (otherwise an `ArgumentError` is thrown).
"""
function count_fermion_loops(g::ColoredDiGraph; edge_colors=nothing)::Int
    colors = if edge_colors === nothing
        unique(g.edge_colors)
    else
        unique(Int[Int(c) for c in edge_colors])
    end
    total = 0
    for c in colors
        total += _count_cycles_for_color(g, c)
    end
    return total
end

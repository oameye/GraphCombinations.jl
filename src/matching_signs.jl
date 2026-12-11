"""
    MatchingSigns(sources, targets)
    MatchingSigns(p::PortMatching)

Transport whose weight is the signed number of labeled matchings of a class.

`sources` and `targets` list the source and the target ports as `(vertex, port_color)` pairs, in
the order that defines the sign: the labeled matching that pairs the `i`th source with the
`σ(i)`th target counts `sign(σ)`. This is the sign of a Wick contraction of anticommuting fields
written in that order. `MatchingSigns(p)` orders the ports of `p` by vertex, then by port color.

The weight type is `BigInt`. A class whose signs cancel is dropped, as is every class of a problem
in which two interchangeable ports make all signs cancel. Lists that do not name every port of the
problem exactly once raise `ArgumentError` when the generation starts.
"""
struct MatchingSigns <: AbstractTransport{BigInt}
    sources::Vector{NTuple{2,Int}}
    targets::Vector{NTuple{2,Int}}
end

function MatchingSigns(p::PortMatching)
    return MatchingSigns(
        _port_cells(p.problem.source_ports), _port_cells(p.problem.target_ports)
    )
end

function _port_cells(counts::AbstractMatrix{<:Integer})
    return NTuple{2,Int}[
        (v, c) for v in axes(counts, 1) for c in axes(counts, 2) for _ in 1:counts[v, c]
    ]
end

# Parity of sorting `cells` by canonical vertex rank, then port color.
function _port_order_sign(cells::Vector{NTuple{2,Int}}, witness::PortRelabeling)::Int
    sign = 1
    @inbounds for i in eachindex(cells), j in (i + 1):lastindex(cells)
        a = (canonical_rank(witness, cells[i][1]), cells[i][2])
        b = (canonical_rank(witness, cells[j][1]), cells[j][2])
        b < a && (sign = -sign)
    end
    return sign
end

function _check_port_cells(
    cells::Vector{NTuple{2,Int}}, counts::AbstractMatrix{<:Integer}, name::String
)
    listed = zeros(Int, size(counts))
    for (v, c) in cells
        checkbounds(Bool, listed, v, c) || throw(
            ArgumentError(
                "MatchingSigns: $name names the port ($v, $c) outside the problem."
            ),
        )
        listed[v, c] += 1
    end
    listed == counts ||
        throw(ArgumentError("MatchingSigns: $name must name every port exactly once."))
    return nothing
end

function initial_weight(
    t::MatchingSigns, raw::ColoredPortState, ::ColoredPortState, witness::PortRelabeling
)::BigInt
    _check_port_cells(t.sources, source_port_counts(raw), "sources")
    _check_port_cells(t.targets, target_port_counts(raw), "targets")
    return big(_port_order_sign(t.sources, witness) * _port_order_sign(t.targets, witness))
end

# Parity of sorting the free ports, listed by vertex then port color, by canonical vertex rank.
# Ports of one vertex keep their order, so only pairs of vertices whose ranks are exchanged count.
function _relabeling_sign(counts::AbstractMatrix{<:Integer}, witness::PortRelabeling)::Int
    odd = false
    @inbounds for u in axes(counts, 1)
        isodd(sum(view(counts, u, :))) || continue
        for v in (u + 1):lastindex(counts, 1)
            canonical_rank(witness, u) > canonical_rank(witness, v) || continue
            odd ⊻= isodd(sum(view(counts, v, :)))
        end
    end
    return odd ? -1 : 1
end

# Number of free ports listed before the port `(vertex, color)`.
function _ports_before(counts::AbstractMatrix{<:Integer}, vertex::Int, color::Int)::Int
    before = 0
    @inbounds for v in 1:(vertex - 1)
        before += sum(view(counts, v, :))
    end
    @inbounds for c in 1:(color - 1)
        before += counts[vertex, c]
    end
    return before
end

# Expanding the determinant along the matched source gives the cofactor sign
# `(-1)^(i + j)` for source slot `i` and target slot `j`. The interchangeable target ports occupy
# consecutive slots and leave the same free ports behind, so their signs alternate: an even number
# cancels and an odd number leaves one. The relabeling then reorders the free ports.
function transport_weight(
    ::MatchingSigns,
    parent_weight::BigInt,
    target_multiplicity::Int,
    edge::ColoredPortEdge,
    raw_child::ColoredPortState,
    ::ColoredPortState,
    witness::PortRelabeling,
)::BigInt
    iseven(target_multiplicity) && return zero(BigInt)
    sources = source_port_counts(raw_child)
    targets = target_port_counts(raw_child)
    slots =
        _ports_before(sources, edge.source, edge.source_port_color) +
        _ports_before(targets, edge.target, edge.target_port_color)
    sign =
        (isodd(slots) ? -1 : 1) *
        _relabeling_sign(sources, witness) *
        _relabeling_sign(targets, witness)
    return sign * parent_weight
end

"""
    MatchingSigns(sources, targets)
    MatchingSigns(p::PortMatching)

Transport whose weight is the signed number of labeled matchings of a class.

`sources` and `targets` list the source and the target ports as `(vertex, port_color)` pairs, in
the order that defines the sign: the labeled matching that pairs the ``i``-th source with the
``\\sigma(i)``-th target counts ``\\operatorname{sgn}(\\sigma)``. `MatchingSigns(p)` orders the
ports of `p` by vertex, then by port color.

The weight type is `BigInt`. A class whose signs cancel is dropped, as is every class of a problem
in which two interchangeable ports make all signs cancel. Lists that do not name every port of the
problem exactly once raise `ArgumentError` when the generation starts.

# Examples

```jldoctest
julia> using GraphCombinations: MatchingSigns

julia> p = PortMatching(ones(Int, 2, 1), ones(Int, 2, 1));

julia> only(generate_graphs(p; transport=MatchingSigns(p))).weight
-1
```

See also [`PortMatching`](@ref), [`AbstractTransport`](@ref), [`Multiplicities`](@ref),
[`generate_graphs`](@ref).
"""
struct MatchingSigns <: AbstractTransport{BigInt}
    sources::Vector{NTuple{2,Int}}
    targets::Vector{NTuple{2,Int}}
end

function MatchingSigns(p::PortMatching)
    return MatchingSigns(
        port_cells(p.problem.source_ports), port_cells(p.problem.target_ports)
    )
end

function port_cells(counts::AbstractMatrix{<:Integer})
    return NTuple{2,Int}[
        (v, c) for v in axes(counts, 1) for c in axes(counts, 2) for _ in 1:counts[v, c]
    ]
end

# Parity of sorting `cells` by canonical vertex rank, then port color.
function port_order_sign(cells::Vector{NTuple{2,Int}}, witness::PortRelabeling)::Int
    sign = 1
    @inbounds for i in eachindex(cells), j in (i + 1):lastindex(cells)
        a = (canonical_rank(witness, cells[i][1]), cells[i][2])
        b = (canonical_rank(witness, cells[j][1]), cells[j][2])
        b < a && (sign = -sign)
    end
    return sign
end

function check_port_cells(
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
    check_port_cells(t.sources, source_port_counts(raw), "sources")
    check_port_cells(t.targets, target_port_counts(raw), "targets")
    return big(port_order_sign(t.sources, witness) * port_order_sign(t.targets, witness))
end

# Parity of sorting the free ports, listed by vertex then port color, by canonical vertex rank.
# Ports of one vertex keep their order, so only pairs of vertices whose ranks are exchanged count.
function relabeling_sign(counts::AbstractMatrix{<:Integer}, witness::PortRelabeling)::Int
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
function ports_before(counts::AbstractMatrix{<:Integer}, vertex::Int, color::Int)::Int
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
        ports_before(sources, edge.source, edge.source_port_color) +
        ports_before(targets, edge.target, edge.target_port_color)
    sign =
        (isodd(slots) ? -1 : 1) *
        relabeling_sign(sources, witness) *
        relabeling_sign(targets, witness)
    return sign * parent_weight
end

# --- Edge-CCP algebraic character fast path ---

struct MatchingSignsEmitter
    src_slot::Matrix{Int}
    tgt_slot::Matrix{Int}
end

@inline result_type(::MatchingSignsEmitter) = GeneratedGraph{ColoredDiGraph,BigInt}

# Validates `t` against `p`. Returns `(nonzero::Bool, emitter::MatchingSignsEmitter)`.
# If any vertex has >1 port of the same color, or any interchangeable vertex class of size >= 2
# has odd total port count, the character on H_prob is non-trivial and every class cancels to 0.
function prepare_matching_signs(
    p::PortMatching, t::MatchingSigns, spec::EdgeProblemSpec{true}
)::Tuple{Bool,MatchingSignsEmitter}
    sources = p.problem.source_ports
    targets = p.problem.target_ports
    check_port_cells(t.sources, sources, "sources")
    check_port_cells(t.targets, targets, "targets")

    n = spec.n
    ns = spec.ns
    nt = spec.nt
    empty_emitter = MatchingSignsEmitter(EMPTY_INT_MATRIX, EMPTY_INT_MATRIX)

    # Criterion 1: any vertex with >= 2 identical source or target ports cancels every matching.
    @inbounds for v in 1:n
        for sc in 1:ns
            sources[v, sc] > 1 && return (false, empty_emitter)
        end
        for tc in 1:nt
            targets[v, tc] > 1 && return (false, empty_emitter)
        end
    end

    # Criterion 2: any interchangeable kappa-class of size >= 2 with odd total port count cancels.
    koff = spec.kappa_offsets
    kmem = spec.kappa_members
    @inbounds for k in 1:spec.num_kappa
        sz = koff[k + 1] - koff[k]
        if sz >= 2
            rep_v = kmem[koff[k]]
            isodd(spec.target_deg[rep_v]) && return (false, empty_emitter)
        end
    end

    # Otherwise chi === +1 on H_prob: record unique slot indices for O(E) leaf sign computation.
    src_slot = zeros(Int, n, ns)
    tgt_slot = zeros(Int, n, nt)
    @inbounds for (slot, (v, sc)) in enumerate(t.sources)
        src_slot[v, sc] = slot
    end
    @inbounds for (slot, (v, tc)) in enumerate(t.targets)
        tgt_slot[v, tc] = slot
    end
    return (true, MatchingSignsEmitter(src_slot, tgt_slot))
end

function matching_sign_at_leaf(
    ws::AugmentationWorkspace{true},
    spec::EdgeProblemSpec{true},
    emitter::MatchingSignsEmitter,
)::Int
    total_e = spec.total_edges
    total_e == 0 && return 1
    perm = ws.sign_perm
    seen = ws.sign_seen
    ns = spec.ns
    src_slot = emitter.src_slot
    tgt_slot = emitter.tgt_slot
    e_src = ws.e_src
    e_dst = ws.e_dst
    e_col = ws.e_col
    @inbounds for i in 1:ws.num_dist
        u = e_src[i]
        v = e_dst[i]
        gamma = e_col[i]
        sc = mod1(gamma, ns)
        tc = div(gamma - 1, ns) + 1
        perm[src_slot[u, sc]] = tgt_slot[v, tc]
    end
    fill!(seen, false)
    cycles = 0
    @inbounds for i in 1:total_e
        seen[i] && continue
        cycles += 1
        cur = i
        while !seen[cur]
            seen[cur] = true
            cur = perm[cur]
        end
    end
    return iseven(total_e - cycles) ? 1 : -1
end

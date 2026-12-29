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

"""
    PrunedMatchingSigns(signs::MatchingSigns, rule)
    PrunedMatchingSigns(p::PortMatching, rule)

The signed weights of [`MatchingSigns`](@ref) with the hereditary pruning rule `rule`, executed on
the fast McKay edge-augmentation traversal.

The type of `rule` defines [`keep`](@ref)`(rule, state, added_edge)`. For sound canonical pruning,
`keep` must be hereditary (monotone under edge deletion), insertion-order-independent, and
isomorphism-invariant under the problem's vertex symmetries.
"""
struct PrunedMatchingSigns{R} <: AbstractTransport{BigInt}
    signs::MatchingSigns
    rule::R
end

PrunedMatchingSigns(p::PortMatching, rule) = PrunedMatchingSigns(MatchingSigns(p), rule)

keep(t::PrunedMatchingSigns, state, added_edge) = keep(t.rule, state, added_edge)

function initial_weight(
    t::PrunedMatchingSigns,
    raw::ColoredPortState,
    canonical::ColoredPortState,
    witness::PortRelabeling,
)::BigInt
    return initial_weight(t.signs, raw, canonical, witness)
end

function transport_weight(
    t::PrunedMatchingSigns,
    parent_weight::BigInt,
    target_multiplicity::Int,
    edge::ColoredPortEdge,
    raw_child::ColoredPortState,
    canonical_child::ColoredPortState,
    witness::PortRelabeling,
)::BigInt
    return transport_weight(
        t.signs,
        parent_weight,
        target_multiplicity,
        edge,
        raw_child,
        canonical_child,
        witness,
    )
end

struct MatchingSignsEmitter
    src_slot::Matrix{Int}
    tgt_slot::Matrix{Int}
end

struct PrunedMatchingSignsEmitter{R}
    signs::MatchingSignsEmitter
    rule::R
end

@inline has_edge_keep(::PrunedMatchingSignsEmitter)::Bool = true
@inline result_type(::MatchingSignsEmitter) = GeneratedGraph{ColoredDiGraph,BigInt}
@inline result_type(::PrunedMatchingSignsEmitter) = GeneratedGraph{ColoredDiGraph,BigInt}

# Validates `t` against `p`. Returns `(nonzero::Bool, emitter::MatchingSignsEmitter)`.
# If any vertex has >1 port of the same color, or any interchangeable vertex class of size >= 2
# has odd total port count, the character on H_prob is non-trivial and every class cancels to 0.
function prepare_matching_signs(
    p::PortMatching, t::MatchingSigns, spec::EdgeProblemSpec{true,false}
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
    ws::AugmentationWorkspace{true,false},
    spec::EdgeProblemSpec{true,false},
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

# --- Pfaffian (Grassmann) signs for UndirectedPortMatching ---

"""
    PfaffianSigns(ports)
    PfaffianSigns(p::UndirectedPortMatching)

Transport for [`UndirectedPortMatching`](@ref) whose weight is the signed number of labeled
matchings under Grassmann antisymmetry of the ordered signed half-edge list `ports`.

`ports` lists the signed `(vertex, port_color)` pairs in Grassmann order. Any port color not
appearing in `ports` is treated as unsigned (bosonic), allowing mixed signed/unsigned problems.
Every signed port color must list all of its occurrences in `p`, and each signed `(u, v, p1, p2)`
edge in the representative contributes the ordered slot pair `(slot[u, p1], slot[v, p2])` to the
Pfaffian inversion parity. Classes whose signs cancel under automorphisms are dropped.
"""
struct PfaffianSigns <: AbstractTransport{BigInt}
    ports::Vector{NTuple{2,Int}}
end

function PfaffianSigns(p::UndirectedPortMatching)
    return PfaffianSigns(port_cells(p.ports))
end

"""
    PrunedPfaffianSigns(signs::PfaffianSigns, rule)
    PrunedPfaffianSigns(p::UndirectedPortMatching, rule)

The signed weights of [`PfaffianSigns`](@ref) combined with the hereditary pruning rule `rule`,
executed on the McKay edge-augmentation traversal.
"""
struct PrunedPfaffianSigns{R} <: AbstractTransport{BigInt}
    signs::PfaffianSigns
    rule::R
end

function PrunedPfaffianSigns(p::UndirectedPortMatching, rule)
    return PrunedPfaffianSigns(PfaffianSigns(p), rule)
end

keep(t::PrunedPfaffianSigns, state, added_edge) = keep(t.rule, state, added_edge)

struct PfaffianSignsEmitter
    port_slot::Matrix{Int}
    is_signed_color::BitVector
    num_signed::Int
end

struct PrunedPfaffianSignsEmitter{R}
    signs::PfaffianSignsEmitter
    rule::R
end

@inline has_edge_keep(::PrunedPfaffianSignsEmitter)::Bool = true
@inline result_type(::PfaffianSignsEmitter) = GeneratedGraph{ColoredDiGraph,BigInt}
@inline result_type(::PrunedPfaffianSignsEmitter) = GeneratedGraph{ColoredDiGraph,BigInt}

function prepare_pfaffian_signs(
    p::UndirectedPortMatching, t::PfaffianSigns, spec::EdgeProblemSpec{true,true}
)::Tuple{Bool,PfaffianSignsEmitter}
    ports = p.ports
    n, np = size(ports)
    listed = zeros(Int, n, np)
    for (v, pc) in t.ports
        checkbounds(Bool, listed, v, pc) ||
            throw(ArgumentError("PfaffianSigns: port ($v, $pc) is outside the problem."))
        listed[v, pc] += 1
    end
    is_signed = falses(np)
    for pc in 1:np
        any_listed = false
        for v in 1:n
            if listed[v, pc] > 0
                any_listed = true
                break
            end
        end
        if any_listed
            is_signed[pc] = true
            for v in 1:n
                listed[v, pc] == ports[v, pc] || throw(
                    ArgumentError(
                        "PfaffianSigns: signed port color $pc must list every occurrence at vertex $v.",
                    ),
                )
            end
        end
    end
    num_signed = length(t.ports)
    empty_emitter = PfaffianSignsEmitter(EMPTY_INT_MATRIX, EMPTY_BIT_VECTOR, 0)
    isodd(num_signed) && return (false, empty_emitter)

    # Reject pairing between signed and unsigned active port colors.
    has_port = BitVector(any(>(0), view(ports, :, pc)) for pc in 1:np)
    num_colors = size(p.allowed, 1)
    for c1 in 1:num_colors, p1 in 1:np, c2 in 1:num_colors, p2 in 1:np
        if has_port[p1] &&
            has_port[p2] &&
            p.allowed[c1, p1, c2, p2] &&
            (is_signed[p1] != is_signed[p2])
            throw(
                ArgumentError(
                    "PfaffianSigns: signed port color $p1 cannot pair with unsigned port color $p2.",
                ),
            )
        end
    end
    for c in 1:num_colors, p1 in 1:np, p2 in 1:np
        if has_port[p1] &&
            has_port[p2] &&
            p.loops[c, p1, p2] &&
            (is_signed[p1] != is_signed[p2])
            throw(
                ArgumentError(
                    "PfaffianSigns: signed port color $p1 cannot loop with unsigned port color $p2.",
                ),
            )
        end
    end

    # Criterion 1: any vertex with >= 2 identical signed ports cancels every matching.
    @inbounds for v in 1:n, pc in 1:np
        is_signed[pc] && ports[v, pc] > 1 && return (false, empty_emitter)
    end

    # Criterion 2: any interchangeable kappa-class of size >= 2 with odd signed port count cancels.
    koff = spec.kappa_offsets
    kmem = spec.kappa_members
    @inbounds for k in 1:spec.num_kappa
        sz = koff[k + 1] - koff[k]
        if sz >= 2
            rep_v = kmem[koff[k]]
            sdeg = 0
            for pc in 1:np
                is_signed[pc] && (sdeg += ports[rep_v, pc])
            end
            isodd(sdeg) && return (false, empty_emitter)
        end
    end

    port_slot = zeros(Int, n, np)
    @inbounds for (slot, (v, pc)) in enumerate(t.ports)
        port_slot[v, pc] = slot
    end
    return (true, PfaffianSignsEmitter(port_slot, is_signed, num_signed))
end

# Returns 0 if any automorphism of G_leaf flips the Pfaffian character; otherwise +1 or -1.
function pfaffian_sign_at_leaf(
    ws::AugmentationWorkspace{true,true},
    spec::EdgeProblemSpec{true,true},
    emitter::PfaffianSignsEmitter,
    G_leaf::AutomorphismGroup,
)::Int
    num_signed = emitter.num_signed
    num_signed == 0 && return 1
    port_slot = emitter.port_slot
    is_signed = emitter.is_signed_color
    pair_p1 = spec.pair_p1
    pair_p2 = spec.pair_p2
    pair_is_sym = spec.pair_is_sym
    e_src = ws.e_src
    e_dst = ws.e_dst
    e_col = ws.e_col
    num_dist = ws.num_dist

    # Verify character chi(gen) == +1 on every generator of Aut(G_leaf).
    if !has_trivial_automorphisms(G_leaf)
        gens = sparse_generators(G_leaf)
        n = spec.n
        np = spec.ns
        perm = ws.sign_perm
        seen = ws.sign_seen
        if length(perm) < num_signed
            resize!(perm, num_signed)
            resize!(seen, num_signed)
        end
        @inbounds for gen in gens
            # Build induced permutation on 1:num_signed slots.
            for v in 1:n
                gv = gen[v]
                for pc in 1:np
                    s = port_slot[v, pc]
                    s == 0 && continue
                    perm[s] = port_slot[gv, pc]
                end
            end
            fill!(view(seen, 1:num_signed), false)
            cycles = 0
            for i in 1:num_signed
                seen[i] && continue
                cycles += 1
                cur = i
                while !seen[cur]
                    seen[cur] = true
                    cur = perm[cur]
                end
            end
            odd_perm = isodd(num_signed - cycles)
            # Count symmetric signed edges (u < v, p1 == p2) reversed by gen.
            flips = 0
            for i in 1:num_dist
                gamma = e_col[i]
                pair_is_sym[gamma] || continue
                p1 = pair_p1[gamma]
                is_signed[p1] || continue
                u = e_src[i]
                v = e_dst[i]
                if u < v && gen[u] > gen[v]
                    flips += 1
                end
            end
            (odd_perm ⊻ isodd(flips)) && return 0
        end
    end

    # Compute exact Pfaffian inversion parity of the representative matching.
    seq = ws.sign_perm
    if length(seq) < num_signed
        resize!(seq, num_signed)
    end
    pos = 0
    @inbounds for i in 1:num_dist
        gamma = e_col[i]
        p1 = pair_p1[gamma]
        is_signed[p1] || continue
        p2 = pair_p2[gamma]
        u = e_src[i]
        v = e_dst[i]
        pos += 1
        seq[pos] = port_slot[u, p1]
        pos += 1
        seq[pos] = port_slot[v, p2]
    end
    inv_cnt = 0
    @inbounds for i in 1:num_signed
        si = seq[i]
        for j in (i + 1):num_signed
            seq[j] < si && (inv_cnt += 1)
        end
    end
    return iseven(inv_cnt) ? 1 : -1
end

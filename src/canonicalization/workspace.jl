# --- Canonicalization workspace and result container ---

# Reusable flat CSR buffers for zero-allocation simple adjacency-list views (e.g. Graphs.jl).
struct SimpleAdjScratch
    colors::Vector{Int}
    offsets::Vector{Int}
    targets::Vector{Int}
    edge_colors::Vector{Int}
    multiplicities::Vector{Int}
end

SimpleAdjScratch() = SimpleAdjScratch(Int[], Int[], Int[], Int[], Int[])

mutable struct GraphFrame
    colors::Vector{Int}
    offsets::Vector{Int}
    targets::Vector{Int}
    edge_colors::Vector{Int}
    multiplicities::Vector{Int}
    num_edges::Int
    n::Int
    aux::Int
    flags::UInt8
end

function GraphFrame()
    return GraphFrame(Int[], Int[], Int[], Int[], Int[], 0, 0, 0, UInt8(0))
end

const SLOT_EMPTY = UInt8(0)
const SLOT_BUFFER = UInt8(1)
const SLOT_STRUCTURAL = UInt8(2)
const SLOT_COMPONENTS = UInt8(3)
const SLOT_TWINS = UInt8(4)
const SLOT_TWOCORE = UInt8(5)
const SLOT_STRIP = UInt8(6)

"""
    CanonicalizationWorkspace()

Create reusable search storage for zero-allocation canonicalization and isomorphism queries.

Pass the workspace to [`canonicalize!`](@ref), [`automorphism_group!`](@ref),
[`canonicalize_with_group!`](@ref), [`canonical_hash128!`](@ref), [`is_isomorphic!`](@ref),
and [`isomorphism!`](@ref). Creation is cheap: the kernels are built on first use and grow
with the largest graph seen. One workspace serves directed and undirected graphs, with or
without edge colors and multi-edges. A workspace, and every [`Canonicalization`](@ref) or
[`AutomorphismGroup`](@ref) it returns, belongs to one task.
"""
mutable struct CanonicalizationWorkspace
    capacity::Int
    # Empty until first use, then the kernels for graphs with at most `capacity` vertices.
    kernels::Vector{DirectedSimpleCanonicalizationWorkspace}
    buffers::Vector{DirectedCanonicalizationBuffer}
    empty_vec::Vector{Int}
    components::ComponentScratch
    structural::StructuralScratch
    twocore::TwoCoreScratch
    strip::SingletonStripScratch
    twins::TwinScratch
    aut::AutomorphismScratch
    hash::HashScratch
    adj_a::SimpleAdjScratch
    adj_b::SimpleAdjScratch
    bundles::EdgeBundleScratch
    builder::BuilderScratch
    frames::Vector{GraphFrame}
    res_slot::UInt8
    res_order::Int
    res_fac_len::Int
end

function CanonicalizationWorkspace()
    return CanonicalizationWorkspace(
        0,
        DirectedSimpleCanonicalizationWorkspace[],
        DirectedCanonicalizationBuffer[],
        Int[],
        ComponentScratch(),
        StructuralScratch(),
        TwoCoreScratch(),
        SingletonStripScratch(),
        TwinScratch(),
        AutomorphismScratch(),
        HashScratch(),
        SimpleAdjScratch(),
        SimpleAdjScratch(),
        EdgeBundleScratch(),
        BuilderScratch(),
        [GraphFrame(), GraphFrame(), GraphFrame(), GraphFrame()],
        SLOT_EMPTY,
        1,
        0,
    )
end

@inline function load_frame!(
    ws::CanonicalizationWorkspace, depth::Int, g::ColoredMultigraph{D}, n::Int, flags::UInt8
)::GraphFrame where {D}
    frames = ws.frames
    while length(frames) < depth
        push!(frames, GraphFrame())
    end
    @inbounds f = frames[depth]
    f.colors = g.colors
    f.offsets = g.offsets
    f.targets = g.targets
    f.edge_colors = g.edge_colors
    f.multiplicities = g.multiplicities
    f.num_edges = g.num_edges
    f.n = n
    f.aux = 0
    f.flags = flags
    return f
end

@inline function frame_graph(f::GraphFrame, ::Val{D})::ColoredMultigraph{D} where {D}
    return ColoredMultigraph{D}(
        f.colors, f.offsets, f.targets, f.edge_colors, f.multiplicities, f.num_edges
    )
end

@inline function set_result!(
    ws::CanonicalizationWorkspace, slot::UInt8, order::Int, fac_len::Int
)
    ws.res_slot = slot
    ws.res_order = order
    ws.res_fac_len = fac_len
    return nothing
end

@inline function result_permutation_vector(ws::CanonicalizationWorkspace)::Vector{Int}
    s = ws.res_slot
    s == SLOT_BUFFER && return ws.buffers[1].canonical_to_old
    s == SLOT_STRUCTURAL && return ws.structural.ord
    s == SLOT_COMPONENTS && return ws.components.permutation
    s == SLOT_TWINS && return ws.twins.perm
    s == SLOT_TWOCORE && return ws.twocore.perm
    s == SLOT_STRIP && return ws.strip.perm
    return ws.empty_vec
end

@inline function result_rank_vector(ws::CanonicalizationWorkspace)::Vector{Int}
    s = ws.res_slot
    s == SLOT_BUFFER && return ws.buffers[1].old_to_canonical
    s == SLOT_STRUCTURAL && return ws.structural.rank
    s == SLOT_COMPONENTS && return ws.components.rank
    s == SLOT_TWINS && return ws.twins.rank
    s == SLOT_TWOCORE && return ws.twocore.rank
    s == SLOT_STRIP && return ws.strip.rank
    return ws.empty_vec
end

@inline function result_factors_vector(ws::CanonicalizationWorkspace)::Vector{Int}
    s = ws.res_slot
    s == SLOT_BUFFER && return ws.kernels[1].general.order_factors
    s == SLOT_STRUCTURAL && return ws.structural.factors
    s == SLOT_COMPONENTS && return ws.components.factors
    s == SLOT_TWINS && return ws.twins.factors
    s == SLOT_TWOCORE && return ws.twocore.factors
    s == SLOT_STRIP && return ws.strip.factors
    return ws.empty_vec
end

@inline function result_canonical_view(ws::CanonicalizationWorkspace, n::Int)::CanonicalView
    return Canonicalization(
        view(result_permutation_vector(ws), 1:n),
        view(result_rank_vector(ws), 1:n),
        ws.res_order,
        view(result_factors_vector(ws), 1:ws.res_fac_len),
    )
end

function reserve!(ws::CanonicalizationWorkspace, n::Int)
    if isempty(ws.kernels) || n > ws.capacity
        capacity = max(n, 2 * ws.capacity, 8)
        empty!(ws.kernels)
        empty!(ws.buffers)
        push!(ws.kernels, DirectedSimpleCanonicalizationWorkspace(capacity))
        push!(ws.buffers, DirectedCanonicalizationBuffer(capacity))
        ws.capacity = capacity
    end
    return nothing
end

"""
    Canonicalization

Result of [`canonicalize`](@ref) and [`canonicalize!`](@ref): a canonical labeling of a graph and
the order of its automorphism group.

Read it with [`canonical_permutation`](@ref), [`canonical_rank`](@ref), [`group_order`](@ref) and
[`has_trivial_automorphisms`](@ref). A result of `canonicalize!` views its workspace and is valid
until the next call on it; `copy` detaches it.
"""
struct Canonicalization{V<:AbstractVector{Int}}
    permutation::V
    rank::V
    # The group order, or 0 when it exceeds `typemax(Int)`; the order is then `prod(factors)`.
    order::Int
    factors::V
end

const CanonicalView = Canonicalization{
    SubArray{Int,1,Vector{Int},Tuple{UnitRange{Int}},true}
}

function Base.copy(c::Canonicalization)
    factors = iszero(c.order) ? collect(c.factors) : Int[]
    return Canonicalization(collect(c.permutation), collect(c.rank), c.order, factors)
end

"""
    canonical_permutation(c)

Return the original vertex at each canonical position of the [`Canonicalization`](@ref) `c`.

`relabel(g, canonical_permutation(c))` is the canonical form of the canonicalized graph `g`.
Canonical positions are grouped by increasing vertex color.

See also [`canonical_rank`](@ref), [`relabel`](@ref).
"""
canonical_permutation(c::Canonicalization) = c.permutation

"""
    canonical_rank(c, v)

Return the canonical position of original vertex `v` under the [`Canonicalization`](@ref) `c`.

It inverts [`canonical_permutation`](@ref): `canonical_permutation(c)[canonical_rank(c, v)] == v`.
"""
canonical_rank(c::Canonicalization, v::Integer)::Int = c.rank[v]

"""
    group_order(x)
    group_order(Int, x)

Return the order of the group recorded in `x`, as a `BigInt` or as an `Int`.

`x` is a [`Canonicalization`](@ref), an [`AutomorphismGroup`](@ref), or a
[`PermutationBSGS`](@ref). The order is exact; `group_order(Int, x)` raises `OverflowError`
when it exceeds `typemax(Int)`.

# Examples

```jldoctest
julia> K6 = ColoredGraph(6, [i => j for i in 1:6 for j in (i + 1):6]);

julia> group_order(canonicalize(K6))
720
```
"""
function group_order(c::Canonicalization)::BigInt
    return iszero(c.order) ? prod(BigInt, c.factors) : BigInt(c.order)
end
function group_order(::Type{Int}, c::Canonicalization)::Int
    iszero(c.order) &&
        throw(OverflowError("the automorphism group order does not fit in an Int"))
    return c.order
end

"""
    has_trivial_automorphisms(x)

Return whether the group recorded in `x` is trivial (has order 1).

`x` is a [`Canonicalization`](@ref), an [`AutomorphismGroup`](@ref), or a
[`PermutationBSGS`](@ref).
"""
has_trivial_automorphisms(c::Canonicalization)::Bool = isone(c.order)

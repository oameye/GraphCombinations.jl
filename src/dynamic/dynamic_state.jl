# --- Incremental dynamic canonicalization, edge stabilizers, symmetry ratios, and lazy cache ---

const EDIT_ADD_EDGE = UInt8(1)
const EDIT_REMOVE_EDGE = UInt8(2)
const EDIT_SET_COLOR = UInt8(3)

struct DynamicEdit
    kind::UInt8
    u::Int32
    v::Int32
    edge_color::Int
    old_val::Int
end

mutable struct CanonicalCacheState
    canon_valid::Bool
    perm::Vector{Int}
    rank::Vector{Int}
    order::Int
    factors::Vector{Int}
    aut_valid::Bool
    orbits::Vector{Int}
    gen_offsets::Vector{Int}
    gen_domain::Vector{Int32}
    gen_images::Vector{Int32}
    bsgs::Vector{PermutationBSGS}
end

function CanonicalCacheState()
    return CanonicalCacheState(
        false,
        Int[],
        Int[],
        0,
        Int[],
        false,
        Int[],
        Int[1],
        Int32[],
        Int32[],
        PermutationBSGS[],
    )
end

"""
    DynamicCanonicalState(g::ColoredMultigraph{D})

Mutable graph state supporting incremental edits, nested checkpoints, and cached canonicalization
and automorphism queries.

Supports [`insert_edge!`](@ref), [`remove_edge!`](@ref), [`set_vertex_color!`](@ref),
[`checkpoint!`](@ref), [`rollback!`](@ref), surviving-automorphism filtering, orbit-reduced edge
proposals, and exact multigraph symmetry-factor ratios. Rolling back to a canonicalized checkpoint
restores the cached canonical state in `O(1)` time without re-running canonicalization. Mutating
query verbs ([`canonicalize!`](@ref), [`automorphism_group!`](@ref), and
[`canonicalize_with_group!`](@ref)) update the cache in place and return `0 B` views backed by
`st`'s internal cache buffers; non-mutating counterparts ([`canonicalize`](@ref),
[`automorphism_group`](@ref), and [`canonicalize_with_group`](@ref)) return detached copies that
survive subsequent edits to `st`. [`vertex_colors`](@ref)`(st)` also returns a detached copy of
the current vertex colors.

# Examples

```jldoctest
julia> st = DynamicCanonicalState(ColoredGraph(4, [1 => 2, 2 => 3, 3 => 4, 4 => 1]));

julia> mark = checkpoint!(st);

julia> insert_edge!(st, 1, 3); num_edges(st)
5

julia> rollback!(st, mark); num_edges(st)
4
```

See also [`current_graph`](@ref), [`insert_edge!`](@ref), [`remove_edge!`](@ref),
[`checkpoint!`](@ref), [`rollback!`](@ref).
"""
mutable struct DynamicCanonicalState{D}
    n::Int
    colors::Vector{Int}
    # Per-vertex sorted `(dst, edge_color, multiplicity)` entries; for undirected graphs (`D == false`),
    # each distinct edge is stored once under `src <= dst`.
    adj::Vector{Vector{NTuple{3,Int}}}
    num_edges::Int
    edits::Vector{DynamicEdit}
    checkpoint_marks::Vector{Int}
    checkpoint_snapshots::Vector{CanonicalCacheState}
    ws::CanonicalizationWorkspace
    # Reusable CSR scratch buffers for zero-allocation canonicalization views.
    csr_offsets::Vector{Int}
    csr_targets::Vector{Int}
    csr_edge_colors::Vector{Int}
    csr_multiplicities::Vector{Int}
    cache::CanonicalCacheState
    has_cached_gens::Bool
    cached_aut_edit_pos::Int
end

function DynamicCanonicalState(g::ColoredMultigraph{D}) where {D}
    n = num_vertices(g)
    colors = copy(g.colors)
    adj = Vector{Vector{NTuple{3,Int}}}(undef, n)
    offsets = g.offsets
    targets = g.targets
    ecolors = g.edge_colors
    mults = g.multiplicities
    @inbounds for u in 1:n
        lo = offsets[u]
        hi = offsets[u + 1] - 1
        row = Vector{NTuple{3,Int}}(undef, hi - lo + 1)
        for k in lo:hi
            row[k - lo + 1] = (targets[k], ecolors[k], mults[k])
        end
        adj[u] = row
    end
    return DynamicCanonicalState{D}(
        n,
        colors,
        adj,
        g.num_edges,
        DynamicEdit[],
        Int[],
        CanonicalCacheState[],
        CanonicalizationWorkspace(),
        Vector{Int}(undef, n + 1),
        Int[],
        Int[],
        Int[],
        CanonicalCacheState(),
        false,
        -1,
    )
end

function Base.show(io::IO, st::DynamicCanonicalState{D}) where {D}
    print(
        io,
        "DynamicCanonicalState{",
        D,
        "}(n=",
        st.n,
        ", num_edges=",
        st.num_edges,
        ", canon_valid=",
        st.cache.canon_valid,
        ")",
    )
    return nothing
end

# --- Internal adjacency helpers ---

@inline function normalize_endpoints(::Val{D}, u::Int, v::Int)::Tuple{Int,Int} where {D}
    return (D || u <= v) ? (u, v) : (v, u)
end

function find_adjacency_slot(row::Vector{NTuple{3,Int}}, dst::Int, ec::Int)::Int
    lo = 1
    hi = length(row)
    @inbounds while lo <= hi
        mid = (lo + hi) >>> 1
        entry = row[mid]
        d = entry[1]
        if d < dst || (d == dst && entry[2] < ec)
            lo = mid + 1
        elseif d > dst || entry[2] > ec
            hi = mid - 1
        else
            return mid
        end
    end
    return -lo
end

function state_multiplicity(
    st::DynamicCanonicalState{D}, u::Int, v::Int, ec::Int
)::Int where {D}
    src, dst = normalize_endpoints(Val(D), u, v)
    row = @inbounds st.adj[src]
    pos = find_adjacency_slot(row, dst, ec)
    pos <= 0 && return 0
    return @inbounds row[pos][3]
end

function adjacency_increment!(row::Vector{NTuple{3,Int}}, dst::Int, ec::Int)::Int
    pos = find_adjacency_slot(row, dst, ec)
    if pos > 0
        old_m = @inbounds row[pos][3]
        @inbounds row[pos] = (dst, ec, old_m + 1)
        return old_m
    else
        insert!(row, -pos, (dst, ec, 1))
        return 0
    end
end

function adjacency_decrement!(row::Vector{NTuple{3,Int}}, dst::Int, ec::Int)::Int
    pos = find_adjacency_slot(row, dst, ec)
    pos <= 0 && return 0
    old_m = @inbounds row[pos][3]
    if old_m == 1
        deleteat!(row, pos)
    else
        @inbounds row[pos] = (dst, ec, old_m - 1)
    end
    return old_m
end

function make_snapshot(st::DynamicCanonicalState)::CanonicalCacheState
    c = st.cache
    return CanonicalCacheState(
        c.canon_valid,
        c.canon_valid ? copy(c.perm) : Int[],
        c.canon_valid ? copy(c.rank) : Int[],
        c.order,
        if (c.canon_valid || c.aut_valid) && iszero(c.order)
            copy(c.factors)
        else
            Int[]
        end,
        c.aut_valid,
        c.aut_valid ? copy(c.orbits) : Int[],
        c.aut_valid ? copy(c.gen_offsets) : Int[1],
        c.aut_valid ? copy(c.gen_domain) : Int32[],
        c.aut_valid ? copy(c.gen_images) : Int32[],
        c.aut_valid && !isempty(c.bsgs) ? copy(c.bsgs) : PermutationBSGS[],
    )
end

function fill_state_csr!(
    st::DynamicCanonicalState,
    offsets::Vector{Int},
    targets::Vector{Int},
    ecolors::Vector{Int},
    mults::Vector{Int},
)::Nothing
    n = st.n
    length(offsets) != n + 1 && resize!(offsets, n + 1)
    @inbounds offsets[1] = 1
    @inbounds for u in 1:n
        offsets[u + 1] = offsets[u] + length(st.adj[u])
    end
    total_distinct = @inbounds offsets[n + 1] - 1
    length(targets) != total_distinct && resize!(targets, total_distinct)
    length(ecolors) != total_distinct && resize!(ecolors, total_distinct)
    length(mults) != total_distinct && resize!(mults, total_distinct)
    pos = 0
    @inbounds for u in 1:n
        row = st.adj[u]
        for k in eachindex(row)
            entry = row[k]
            pos += 1
            targets[pos] = entry[1]
            ecolors[pos] = entry[2]
            mults[pos] = entry[3]
        end
    end
    return nothing
end

# Fills `st`'s reusable CSR scratch buffers and returns a stack-allocated view over them.
function state_graph_view!(st::DynamicCanonicalState{D})::ColoredMultigraph{D} where {D}
    fill_state_csr!(
        st, st.csr_offsets, st.csr_targets, st.csr_edge_colors, st.csr_multiplicities
    )
    return ColoredMultigraph{D}(
        st.colors,
        st.csr_offsets,
        st.csr_targets,
        st.csr_edge_colors,
        st.csr_multiplicities,
        st.num_edges,
    )
end

function copy_cache_state_into!(dst::CanonicalCacheState, src::CanonicalCacheState)::Nothing
    dst.canon_valid = src.canon_valid
    if src.canon_valid
        copy_into!(dst.perm, src.perm)
        copy_into!(dst.rank, src.rank)
    else
        empty!(dst.perm)
        empty!(dst.rank)
    end
    dst.order = src.order
    if (src.canon_valid || src.aut_valid) && iszero(src.order)
        copy_into!(dst.factors, src.factors)
    else
        empty!(dst.factors)
    end
    dst.aut_valid = src.aut_valid
    if src.aut_valid
        copy_into!(dst.orbits, src.orbits)
        copy_into!(dst.gen_offsets, src.gen_offsets)
        copy_into!(dst.gen_domain, src.gen_domain)
        copy_into!(dst.gen_images, src.gen_images)
        copy_into!(dst.bsgs, src.bsgs)
    else
        empty!(dst.orbits)
        resize!(dst.gen_offsets, 1)
        @inbounds dst.gen_offsets[1] = 1
        empty!(dst.gen_domain)
        empty!(dst.gen_images)
        empty!(dst.bsgs)
    end
    return nothing
end

function refresh_top_snapshot!(st::DynamicCanonicalState)::Nothing
    marks = st.checkpoint_marks
    if !isempty(marks) && (@inbounds marks[end]) == length(st.edits)
        copy_cache_state_into!(@inbounds(st.checkpoint_snapshots[end]), st.cache)
    end
    return nothing
end

@inline function cached_group_order(st::DynamicCanonicalState)::BigInt
    c = st.cache
    return iszero(c.order) ? prod(BigInt, c.factors) : BigInt(c.order)
end

# --- Public graph access and mutation on DynamicCanonicalState ---

num_vertices(st::DynamicCanonicalState)::Int = st.n
num_edges(st::DynamicCanonicalState)::Int = st.num_edges
vertex_colors(st::DynamicCanonicalState)::Vector{Int} = copy(st.colors)
vertex_color(st::DynamicCanonicalState, v::Integer)::Int = st.colors[v]

"""
    current_graph(st::DynamicCanonicalState{D}) -> ColoredMultigraph{D}

Materialize the current graph stored in `st` as an immutable [`ColoredMultigraph`](@ref).
"""
function current_graph(st::DynamicCanonicalState{D})::ColoredMultigraph{D} where {D}
    offsets = Vector{Int}(undef, st.n + 1)
    targets = Int[]
    ecolors = Int[]
    mults = Int[]
    fill_state_csr!(st, offsets, targets, ecolors, mults)
    return ColoredMultigraph{D}(
        copy(st.colors), offsets, targets, ecolors, mults, st.num_edges
    )
end

"""
    insert_edge!(st::DynamicCanonicalState{D}, u::Integer, v::Integer, edge_color::Integer=1)

Add one copy of edge `(u, v)` with color `edge_color` to `st`, returning `st`.

Increments the multiplicity if the edge is already present and invalidates cached canonicalization
and automorphism data. For undirected states (`D == false`), endpoints are normalized to
`min(u, v) <= max(u, v)`.

See also [`remove_edge!`](@ref), [`checkpoint!`](@ref), [`rollback!`](@ref).
"""
function insert_edge!(
    st::DynamicCanonicalState{D}, u::Integer, v::Integer, edge_color::Integer=1
)::DynamicCanonicalState{D} where {D}
    n = st.n
    ui = Int(u)
    vi = Int(v)
    (1 <= ui <= n) || throw(ArgumentError("Vertex $ui is outside 1:$n."))
    (1 <= vi <= n) || throw(ArgumentError("Vertex $vi is outside 1:$n."))
    src, dst = normalize_endpoints(Val(D), ui, vi)
    ec = Int(edge_color)
    old_m = adjacency_increment!(@inbounds(st.adj[src]), dst, ec)
    st.num_edges += 1
    push!(st.edits, DynamicEdit(EDIT_ADD_EDGE, Int32(src), Int32(dst), ec, old_m))
    st.cache.canon_valid = false
    st.cache.aut_valid = false
    return st
end

"""
    remove_edge!(st::DynamicCanonicalState{D}, u::Integer, v::Integer, edge_color::Integer=1)

Remove one copy of edge `(u, v)` with color `edge_color` from `st`, returning `st`.

Decrements the edge multiplicity or deletes the edge entry when multiplicity reaches zero,
invalidating cached canonicalization and automorphism data. Throws `ArgumentError` if no such
edge is present.

See also [`insert_edge!`](@ref), [`checkpoint!`](@ref), [`rollback!`](@ref).
"""
function remove_edge!(
    st::DynamicCanonicalState{D}, u::Integer, v::Integer, edge_color::Integer=1
)::DynamicCanonicalState{D} where {D}
    n = st.n
    ui = Int(u)
    vi = Int(v)
    (1 <= ui <= n) || throw(ArgumentError("Vertex $ui is outside 1:$n."))
    (1 <= vi <= n) || throw(ArgumentError("Vertex $vi is outside 1:$n."))
    src, dst = normalize_endpoints(Val(D), ui, vi)
    ec = Int(edge_color)
    old_m = adjacency_decrement!(@inbounds(st.adj[src]), dst, ec)
    old_m > 0 || throw(
        ArgumentError("Edge ($src, $dst) with edge color $ec is not present in the graph."),
    )
    st.num_edges -= 1
    push!(st.edits, DynamicEdit(EDIT_REMOVE_EDGE, Int32(src), Int32(dst), ec, old_m))
    st.cache.canon_valid = false
    st.cache.aut_valid = false
    return st
end

function set_vertex_color!(
    st::DynamicCanonicalState{D}, v::Integer, color::Integer
)::DynamicCanonicalState{D} where {D}
    n = st.n
    vi = Int(v)
    (1 <= vi <= n) || throw(ArgumentError("Vertex $vi is outside 1:$n."))
    new_c = Int(color)
    old_c = @inbounds st.colors[vi]
    old_c == new_c && return st
    @inbounds st.colors[vi] = new_c
    push!(st.edits, DynamicEdit(EDIT_SET_COLOR, Int32(vi), Int32(0), 0, old_c))
    st.cache.canon_valid = false
    st.cache.aut_valid = false
    return st
end

"""
    checkpoint!(st::DynamicCanonicalState) -> Int

Record a nested checkpoint at the current edit position of `st` and return its mark.

If `st` has a valid cached canonicalization or automorphism group at this position, the cached
state is snapshotted in `O(1)` time so that [`rollback!`](@ref) restores it without
re-canonicalizing.
"""
function checkpoint!(st::DynamicCanonicalState)::Int
    pos = length(st.edits)
    snap = make_snapshot(st)
    marks = st.checkpoint_marks
    if !isempty(marks) && (@inbounds marks[end]) == pos
        @inbounds st.checkpoint_snapshots[end] = snap
    else
        push!(marks, pos)
        push!(st.checkpoint_snapshots, snap)
    end
    return pos
end

"""
    rollback!(st::DynamicCanonicalState, mark::Int)

Reverse all edits applied to `st` after checkpoint `mark` in `O(Delta)` time.

If `mark` corresponds to a canonicalized checkpoint, the cached canonical labeling, group order,
and automorphism data are restored in `O(1)` time without re-canonicalizing.
"""
function rollback!(
    st::DynamicCanonicalState{D}, mark::Int
)::DynamicCanonicalState{D} where {D}
    cur_len = length(st.edits)
    (0 <= mark <= cur_len) || throw(
        ArgumentError("Invalid checkpoint mark $mark for edit log of length $cur_len.")
    )
    did_reverse = cur_len > mark
    @inbounds for idx in cur_len:-1:(mark + 1)
        edit = st.edits[idx]
        if edit.kind == EDIT_ADD_EDGE
            adjacency_decrement!(st.adj[Int(edit.u)], Int(edit.v), Int(edit.edge_color))
            st.num_edges -= 1
        elseif edit.kind == EDIT_REMOVE_EDGE
            adjacency_increment!(st.adj[Int(edit.u)], Int(edit.v), Int(edit.edge_color))
            st.num_edges += 1
        else
            st.colors[Int(edit.u)] = Int(edit.old_val)
        end
    end
    resize!(st.edits, mark)

    marks = st.checkpoint_marks
    snaps = st.checkpoint_snapshots
    while !isempty(marks) && (@inbounds marks[end]) > mark
        pop!(marks)
        pop!(snaps)
    end

    c = st.cache
    if !isempty(marks) && (@inbounds marks[end]) == mark
        snap = @inbounds snaps[end]
        if did_reverse || (!c.canon_valid && snap.canon_valid)
            c.canon_valid = snap.canon_valid
            copy_into!(c.perm, snap.perm)
            copy_into!(c.rank, snap.rank)
            c.order = snap.order
            copy_into!(c.factors, snap.factors)
        end
        if did_reverse || (!c.aut_valid && snap.aut_valid)
            c.aut_valid = snap.aut_valid
            copy_into!(c.orbits, snap.orbits)
            if snap.aut_valid
                copy_into!(c.gen_offsets, snap.gen_offsets)
                copy_into!(c.gen_domain, snap.gen_domain)
                copy_into!(c.gen_images, snap.gen_images)
                copy_into!(c.bsgs, snap.bsgs)
                st.has_cached_gens = true
                st.cached_aut_edit_pos = mark
            elseif did_reverse
                st.cached_aut_edit_pos = -1
            end
        end
    elseif did_reverse
        c.canon_valid = false
        c.aut_valid = false
        st.cached_aut_edit_pos = -1
    end
    return st
end

# --- Cached canonicalization and automorphism queries ---

@inline function copy_into!(dst::Vector{T}, src::AbstractVector{T})::Nothing where {T}
    len = length(src)
    length(dst) != len && resize!(dst, len)
    len > 0 && copyto!(dst, 1, src, 1, len)
    return nothing
end

@inline function store_order_cache!(
    st::DynamicCanonicalState, order::Int, factors::AbstractVector{Int}
)::Nothing
    c = st.cache
    c.order = order
    if iszero(order)
        copy_into!(c.factors, factors)
    else
        empty!(c.factors)
    end
    return nothing
end

function store_canonicalization_cache!(
    st::DynamicCanonicalState, c_view::Canonicalization
)::Nothing
    c = st.cache
    copy_into!(c.perm, c_view.permutation)
    copy_into!(c.rank, c_view.rank)
    store_order_cache!(st, c_view.order, c_view.factors)
    c.canon_valid = true
    return nothing
end

function store_automorphism_cache!(st::DynamicCanonicalState, G::AutomorphismGroup)::Nothing
    c = st.cache
    copy_into!(c.orbits, G.orbits)
    copy_into!(c.gen_offsets, G.gen_offsets)
    copy_into!(c.gen_domain, G.gen_domain)
    copy_into!(c.gen_images, G.gen_images)
    empty!(c.bsgs)
    c.aut_valid = true
    st.has_cached_gens = true
    st.cached_aut_edit_pos = length(st.edits)
    return nothing
end

function canonicalize!(
    st::DynamicCanonicalState{D}
)::Canonicalization{Vector{Int}} where {D}
    c = st.cache
    if c.canon_valid
        return Canonicalization(c.perm, c.rank, c.order, c.factors)
    end
    g = state_graph_view!(st)
    if !c.aut_valid
        c_view, G = canonicalize_with_group!(st.ws, g)
        store_canonicalization_cache!(st, c_view)
        store_automorphism_cache!(st, G)
    else
        c_view = canonicalize!(st.ws, g)
        store_canonicalization_cache!(st, c_view)
    end
    refresh_top_snapshot!(st)
    return Canonicalization(c.perm, c.rank, c.order, c.factors)
end

function canonicalize(st::DynamicCanonicalState{D})::Canonicalization{Vector{Int}} where {D}
    return copy(canonicalize!(st))
end

"""
    canonical_form(st::DynamicCanonicalState{D}) -> ColoredMultigraph{D}

Return the canonical image of the current graph in `st`, reusing the cached canonical labeling
when valid.
"""
function canonical_form(st::DynamicCanonicalState)
    c = canonicalize!(st)
    return relabel(state_graph_view!(st), canonical_permutation(c))
end

function automorphism_group!(
    st::DynamicCanonicalState{D}
)::AutomorphismGroup{Vector{Int},Vector{Int32}} where {D}
    c = st.cache
    if !c.aut_valid
        g = state_graph_view!(st)
        G = automorphism_group!(st.ws, g)
        store_order_cache!(st, G.order, G.factors)
        store_automorphism_cache!(st, G)
        refresh_top_snapshot!(st)
    end
    return AutomorphismGroup(
        st.n, c.order, c.factors, c.orbits, c.gen_offsets, c.gen_domain, c.gen_images
    )
end

function automorphism_group(
    st::DynamicCanonicalState{D}
)::AutomorphismGroup{Vector{Int},Vector{Int32}} where {D}
    return copy(automorphism_group!(st))
end

function canonicalize_with_group!(
    st::DynamicCanonicalState{D}
)::Tuple{
    Canonicalization{Vector{Int}},AutomorphismGroup{Vector{Int},Vector{Int32}}
} where {D}
    c = st.cache
    if !(c.canon_valid && c.aut_valid)
        g = state_graph_view!(st)
        c_view, G = canonicalize_with_group!(st.ws, g)
        store_canonicalization_cache!(st, c_view)
        store_automorphism_cache!(st, G)
        refresh_top_snapshot!(st)
    end
    return (
        Canonicalization(c.perm, c.rank, c.order, c.factors),
        AutomorphismGroup(
            st.n, c.order, c.factors, c.orbits, c.gen_offsets, c.gen_domain, c.gen_images
        ),
    )
end

function canonicalize_with_group(
    st::DynamicCanonicalState{D}
)::Tuple{
    Canonicalization{Vector{Int}},AutomorphismGroup{Vector{Int},Vector{Int32}}
} where {D}
    c, G = canonicalize_with_group!(st)
    return (copy(c), copy(G))
end

function ensure_cached_bsgs!(st::DynamicCanonicalState)::PermutationBSGS
    c = st.cache
    if !c.aut_valid
        automorphism_group!(st)
    end
    if isempty(c.bsgs)
        G = AutomorphismGroup(
            st.n,
            c.order,
            iszero(c.order) ? c.factors : Int[],
            c.orbits,
            c.gen_offsets,
            c.gen_domain,
            c.gen_images,
        )
        push!(c.bsgs, bsgs(G))
        refresh_top_snapshot!(st)
    end
    return @inbounds c.bsgs[1]
end

# --- Single-Edge Stabilizer Invariance, Surviving Automorphisms, Symmetry Ratios & Edge Orbits ---

@inline function sparse_generator_to_dense!(
    perm::Vector{Int},
    invp::Vector{Int},
    dom::Vector{Int32},
    img::Vector{Int32},
    lo::Int,
    hi::Int,
    n::Int,
)::Nothing
    @inbounds for v in 1:n
        perm[v] = v
        invp[v] = v
    end
    @inbounds for idx in lo:hi
        u = Int(dom[idx])
        w = Int(img[idx])
        perm[u] = w
        invp[w] = u
    end
    return nothing
end

function preserves_dirty_edits(
    st::DynamicCanonicalState{D}, p::Vector{Int}, invp::Vector{Int}, start_pos::Int
)::Bool where {D}
    colors = st.colors
    edits = st.edits
    cur_len = length(edits)
    @inbounds for idx in (start_pos + 1):cur_len
        edit = edits[idx]
        if edit.kind == EDIT_SET_COLOR
            w = Int(edit.u)
            cw = colors[w]
            colors[p[w]] == cw || return false
            colors[invp[w]] == cw || return false
        else
            u = Int(edit.u)
            v = Int(edit.v)
            ec = Int(edit.edge_color)
            m_uv = state_multiplicity(st, u, v, ec)
            state_multiplicity(st, p[u], p[v], ec) == m_uv || return false
            state_multiplicity(st, invp[u], invp[v], ec) == m_uv || return false
        end
    end
    return true
end

function is_state_automorphism(st::DynamicCanonicalState{D}, p::Vector{Int})::Bool where {D}
    n = st.n
    colors = st.colors
    @inbounds for v in 1:n
        colors[p[v]] == colors[v] || return false
    end
    @inbounds for u in 1:n
        pu = p[u]
        row = st.adj[u]
        for k in eachindex(row)
            entry = row[k]
            pv = p[entry[1]]
            state_multiplicity(st, pu, pv, entry[2]) == entry[3] || return false
        end
    end
    return true
end

"""
    surviving_automorphisms(st::DynamicCanonicalState) -> Vector{Vector{Int}}

Filter the cached pre-edit automorphism generators of `st` to those that still preserve all vertex
colors and incident edges of the edited graph.

Every returned permutation `p` is a certified automorphism of `current_graph(st)`, satisfying
`relabel(current_graph(st), p) == current_graph(st)`.

# Examples

```jldoctest
julia> st = DynamicCanonicalState(ColoredGraph([1, 1, 2, 2], [1 => 3, 2 => 3, 3 => 4]));

julia> automorphism_group!(st);

julia> insert_edge!(st, 1, 2); surviving_automorphisms(st)
1-element Vector{Vector{Int64}}:
 [2, 1, 3, 4]

julia> insert_edge!(st, 1, 4); isempty(surviving_automorphisms(st))
true
```

See also [`DynamicCanonicalState`](@ref), [`automorphism_group!`](@ref),
[`edge_stabilizer`](@ref).
"""
function surviving_automorphisms(
    st::DynamicCanonicalState{D}
)::Vector{Vector{Int}} where {D}
    n = st.n
    c = st.cache
    offs = c.gen_offsets
    dom = c.gen_domain
    img = c.gen_images
    ng = length(offs) - 1
    if c.aut_valid
        res = Vector{Vector{Int}}(undef, ng)
        @inbounds for k in 1:ng
            p = collect(1:n)
            for idx in offs[k]:(offs[k + 1] - 1)
                p[Int(dom[idx])] = Int(img[idx])
            end
            res[k] = p
        end
        return res
    end
    (st.has_cached_gens && ng > 0) || return Vector{Int}[]

    survivors = Vector{Int}[]
    p = Vector{Int}(undef, n)
    invp = Vector{Int}(undef, n)
    start_pos = st.cached_aut_edit_pos
    use_dirty = start_pos >= 0 && start_pos <= length(st.edits)
    @inbounds for k in 1:ng
        sparse_generator_to_dense!(p, invp, dom, img, offs[k], offs[k + 1] - 1, n)
        if use_dirty
            preserves_dirty_edits(st, p, invp, start_pos) && push!(survivors, copy(p))
        else
            is_state_automorphism(st, p) && push!(survivors, copy(p))
        end
    end
    return survivors
end

function is_unique_edge_after_edit(
    st::DynamicCanonicalState, src::Int, dst::Int, ec::Int, m_new::Int
)::Bool
    m_new >= 1 || return false
    @inbounds for u in 1:(st.n)
        row = st.adj[u]
        for k in eachindex(row)
            entry = row[k]
            if entry[2] == ec && entry[3] == m_new && !(u == src && entry[1] == dst)
                return false
            end
        end
    end
    return true
end

"""
    symmetry_factor_ratio(
        st::DynamicCanonicalState{D},
        u::Integer,
        v::Integer,
        edge_color::Integer=1;
        add::Bool=true,
    ) -> Rational{BigInt}

Compute the exact multigraph symmetry-factor ratio `symmetry_factor(g') // symmetry_factor(g)`
for adding or removing one copy of an edge.

Adding (`add=true`) or removing (`add=false`) one copy of `(u, v, edge_color)` leaves `st`
unchanged: when the edited edge attains a unique positive multiplicity among edges of color
`edge_color`, ``\\operatorname{Aut}(g')`` equals
[`edge_stabilizer`](@ref)`(bsgs(automorphism_group(g)), u, v; directed=D)` by the Single-Edge
Stabilizer Invariance Theorem and is evaluated without mutating `st`; otherwise the single-edge
edit is applied temporarily in place and restored before returning.

# Examples

```jldoctest
julia> st = DynamicCanonicalState(ColoredGraph(4, [1 => 2, 2 => 3, 3 => 4, 4 => 1]));

julia> symmetry_factor_ratio(st, 1, 3)
1//2
```

See also [`symmetry_factor`](@ref), [`edge_stabilizer`](@ref),
[`DynamicCanonicalState`](@ref).
"""
function symmetry_factor_ratio(
    st::DynamicCanonicalState{D},
    u::Integer,
    v::Integer,
    edge_color::Integer=1;
    add::Bool=true,
)::Rational{BigInt} where {D}
    n = st.n
    ui = Int(u)
    vi = Int(v)
    (1 <= ui <= n) || throw(ArgumentError("Vertex $ui is outside 1:$n."))
    (1 <= vi <= n) || throw(ArgumentError("Vertex $vi is outside 1:$n."))
    src, dst = normalize_endpoints(Val(D), ui, vi)
    ec = Int(edge_color)

    m_old = state_multiplicity(st, src, dst, ec)
    if !add && m_old == 0
        throw(
            ArgumentError(
                "Edge ($src, $dst) with edge color $ec is not present in the graph."
            ),
        )
    end
    m_new = add ? m_old + 1 : m_old - 1
    loop_factor = (!D && src == dst) ? 2 : 1
    edge_num = add ? BigInt(m_new) * loop_factor : BigInt(1)
    edge_den = add ? BigInt(1) : BigInt(m_old) * loop_factor

    if !st.cache.canon_valid && !st.cache.aut_valid
        canonicalize!(st)
    end
    ord_g = cached_group_order(st)

    if is_unique_edge_after_edit(st, src, dst, ec, m_new)
        if isone(ord_g)
            return edge_num // edge_den
        end
        B = ensure_cached_bsgs!(st)
        ord_gp = group_order(edge_stabilizer(B, src, dst; directed=D))
        return (ord_gp * edge_num) // (ord_g * edge_den)
    end

    row = @inbounds st.adj[src]
    ord_gp = BigInt(1)
    if add
        adjacency_increment!(row, dst, ec)
        st.num_edges += 1
    else
        adjacency_decrement!(row, dst, ec)
        st.num_edges -= 1
    end
    try
        ord_gp = group_order(canonicalize!(st.ws, state_graph_view!(st)))
    finally
        if add
            adjacency_decrement!(row, dst, ec)
            st.num_edges -= 1
        else
            adjacency_increment!(row, dst, ec)
            st.num_edges += 1
        end
    end
    return (ord_gp * edge_num) // (ord_g * edge_den)
end

"""
    equivalent_edge_orbit(st::DynamicCanonicalState{D}, u::Integer, v::Integer) -> Tuple{Int,Int}

Return the canonical (lexicographically smallest) representative of the vertex pair `(u, v)` under
the automorphism group of `st`.

For undirected states (`D == false`), pairs are unordered (`a <= b`); for directed states
(`D == true`), pairs are ordered. Two candidate edge edits lie in the same symmetry orbit if and
only if they return the same representative.

# Examples

```jldoctest
julia> st = DynamicCanonicalState(ColoredGraph(4, [1 => 2, 2 => 3, 3 => 4, 4 => 1]));

julia> equivalent_edge_orbit(st, 3, 4), equivalent_edge_orbit(st, 2, 4)
((1, 2), (1, 3))
```

See also [`edge_orbits`](@ref), [`DynamicCanonicalState`](@ref),
[`symmetry_factor_ratio`](@ref).
"""
function equivalent_edge_orbit(
    st::DynamicCanonicalState{D}, u::Integer, v::Integer
)::Tuple{Int,Int} where {D}
    n = st.n
    ui = Int(u)
    vi = Int(v)
    (1 <= ui <= n) || throw(ArgumentError("Vertex $ui is outside 1:$n."))
    (1 <= vi <= n) || throw(ArgumentError("Vertex $vi is outside 1:$n."))
    c = st.cache
    c.aut_valid || automorphism_group!(st)

    start = normalize_endpoints(Val(D), ui, vi)
    offs = c.gen_offsets
    dom = c.gen_domain
    img = c.gen_images
    ng = length(offs) - 1
    iszero(ng) && return start

    best = start
    start_key = (UInt64(start[1]) << 32) | UInt64(start[2])
    visited = Set{UInt64}()
    push!(visited, start_key)
    queue = Tuple{Int,Int}[start]
    qhead = 1
    @inbounds while qhead <= length(queue)
        a, b = queue[qhead]
        qhead += 1
        for k in 1:ng
            pa = sparse_perm_eval(offs, dom, img, n, k, a)
            pb = sparse_perm_eval(offs, dom, img, n, k, b)
            nxt = normalize_endpoints(Val(D), pa, pb)
            key = (UInt64(nxt[1]) << 32) | UInt64(nxt[2])
            if !(key in visited)
                push!(visited, key)
                push!(queue, nxt)
                if nxt[1] < best[1] || (nxt[1] == best[1] && nxt[2] < best[2])
                    best = nxt
                end
            end
        end
    end
    return best
end

# --- Incremental dynamic canonicalization, edge stabilizers, symmetry ratios, and lazy cache ---

const _EDIT_ADD_EDGE = UInt8(1)
const _EDIT_REMOVE_EDGE = UInt8(2)
const _EDIT_SET_COLOR = UInt8(3)

struct DynamicEdit
    kind::UInt8
    u::Int32
    v::Int32
    edge_color::Int
    old_val::Int
end

struct _CanonSnapshot
    canon_valid::Bool
    perm::Vector{Int}
    rank::Vector{Int}
    order::Int
    factors::Vector{Int}
    canon_hash::UInt64
    aut_valid::Bool
    orbits::Vector{Int}
    gen_offsets::Vector{Int}
    gen_domain::Vector{Int32}
    gen_images::Vector{Int32}
    bsgs::Vector{PermutationBSGS}
end

"""
    DynamicCanonicalState(g::ColoredMultigraph{D})

Mutable graph state supporting incremental edits ([`insert_edge!`](@ref), [`remove_edge!`](@ref),
[`set_vertex_color!`](@ref)), nested [`checkpoint!`](@ref) and [`rollback!`](@ref), cached
canonicalization and automorphism queries, surviving-automorphism filtering, orbit-reduced edge
proposals, and exact multigraph symmetry-factor ratios.

Rolling back to a canonicalized checkpoint restores the cached canonical state in `O(1)` time
without re-running canonicalization.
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
    checkpoint_snapshots::Vector{_CanonSnapshot}
    ws::CanonicalizationWorkspace
    # Reusable CSR scratch buffers for zero-allocation canonicalization views.
    csr_offsets::Vector{Int}
    csr_targets::Vector{Int}
    csr_edge_colors::Vector{Int}
    csr_multiplicities::Vector{Int}
    canon_valid::Bool
    cached_perm::Vector{Int}
    cached_rank::Vector{Int}
    cached_order::Int
    cached_factors::Vector{Int}
    cached_orbits::Vector{Int}
    cached_hash::UInt64
    aut_valid::Bool
    has_cached_gens::Bool
    cached_aut_edit_pos::Int
    cached_gen_offsets::Vector{Int}
    cached_gen_domain::Vector{Int32}
    cached_gen_images::Vector{Int32}
    cached_bsgs::Vector{PermutationBSGS}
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
        _CanonSnapshot[],
        CanonicalizationWorkspace(),
        Vector{Int}(undef, n + 1),
        Int[],
        Int[],
        Int[],
        false,
        Int[],
        Int[],
        0,
        Int[],
        Int[],
        UInt64(0),
        false,
        false,
        -1,
        Int[1],
        Int32[],
        Int32[],
        PermutationBSGS[],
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
        st.canon_valid,
        ")",
    )
    return nothing
end

# --- Internal adjacency helpers ---

@inline function _normalize_endpoints(::Val{D}, u::Int, v::Int)::Tuple{Int,Int} where {D}
    return (D || u <= v) ? (u, v) : (v, u)
end

function _find_adj_slot(row::Vector{NTuple{3,Int}}, dst::Int, ec::Int)::Int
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

function _state_multiplicity(
    st::DynamicCanonicalState{D}, u::Int, v::Int, ec::Int
)::Int where {D}
    src, dst = _normalize_endpoints(Val(D), u, v)
    row = @inbounds st.adj[src]
    pos = _find_adj_slot(row, dst, ec)
    pos <= 0 && return 0
    return @inbounds row[pos][3]
end

function _adj_increment!(row::Vector{NTuple{3,Int}}, dst::Int, ec::Int)::Int
    pos = _find_adj_slot(row, dst, ec)
    if pos > 0
        old_m = @inbounds row[pos][3]
        @inbounds row[pos] = (dst, ec, old_m + 1)
        return old_m
    else
        insert!(row, -pos, (dst, ec, 1))
        return 0
    end
end

function _adj_decrement!(row::Vector{NTuple{3,Int}}, dst::Int, ec::Int)::Int
    pos = _find_adj_slot(row, dst, ec)
    pos <= 0 && return 0
    old_m = @inbounds row[pos][3]
    if old_m == 1
        deleteat!(row, pos)
    else
        @inbounds row[pos] = (dst, ec, old_m - 1)
    end
    return old_m
end

function _make_snapshot(st::DynamicCanonicalState)::_CanonSnapshot
    return _CanonSnapshot(
        st.canon_valid,
        st.canon_valid ? copy(st.cached_perm) : Int[],
        st.canon_valid ? copy(st.cached_rank) : Int[],
        st.cached_order,
        if (st.canon_valid || st.aut_valid) && iszero(st.cached_order)
            copy(st.cached_factors)
        else
            Int[]
        end,
        st.cached_hash,
        st.aut_valid,
        st.aut_valid ? copy(st.cached_orbits) : Int[],
        st.aut_valid ? copy(st.cached_gen_offsets) : Int[1],
        st.aut_valid ? copy(st.cached_gen_domain) : Int32[],
        st.aut_valid ? copy(st.cached_gen_images) : Int32[],
        st.aut_valid && !isempty(st.cached_bsgs) ? copy(st.cached_bsgs) : PermutationBSGS[],
    )
end

# Fills `st`'s reusable CSR scratch buffers and returns a stack-allocated view over them.
function _state_graph_view!(st::DynamicCanonicalState{D})::ColoredMultigraph{D} where {D}
    n = st.n
    offsets = st.csr_offsets
    length(offsets) != n + 1 && resize!(offsets, n + 1)
    @inbounds offsets[1] = 1
    @inbounds for u in 1:n
        offsets[u + 1] = offsets[u] + length(st.adj[u])
    end
    total_distinct = @inbounds offsets[n + 1] - 1
    targets = st.csr_targets
    ecolors = st.csr_edge_colors
    mults = st.csr_multiplicities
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
    return ColoredMultigraph{D}(st.colors, offsets, targets, ecolors, mults, st.num_edges)
end

function _refresh_top_snapshot!(st::DynamicCanonicalState)::Nothing
    marks = st.checkpoint_marks
    if !isempty(marks) && (@inbounds marks[end]) == length(st.edits)
        @inbounds st.checkpoint_snapshots[end] = _make_snapshot(st)
    end
    return nothing
end

function _canonical_graph_hash(
    g::ColoredMultigraph{D}, perm::Vector{Int}, rank::Vector{Int}
)::UInt64 where {D}
    n = num_vertices(g)
    h = _splitmix64(
        UInt64(n) ⊻ (D ? UInt64(0x9e3779b97f4a7c15) : UInt64(0x243f6a8885a308d3))
    )
    gcolors = g.colors
    @inbounds for pos in 1:n
        c = gcolors[perm[pos]]
        h = _splitmix64(
            h ⊻ reinterpret(UInt64, Int64(c)) ⊻ UInt64(pos) * UInt64(0x517cc1b727220a95)
        )
    end
    edge_sum = UInt64(0)
    edge_xor = UInt64(0)
    offsets = g.offsets
    targets = g.targets
    ecolors = g.edge_colors
    mults = g.multiplicities
    @inbounds for u in 1:n
        cu = rank[u]
        for idx in offsets[u]:(offsets[u + 1] - 1)
            cv = rank[targets[idx]]
            a, b = (D || cu <= cv) ? (cu, cv) : (cv, cu)
            ec = ecolors[idx]
            mult = mults[idx]
            code = _splitmix64(
                (UInt64(a) << 32) | UInt64(b) ⊻ _splitmix64(
                    reinterpret(UInt64, Int64(ec)) ⊻
                    UInt64(mult) * UInt64(0x94d049bb133111eb),
                ),
            )
            edge_sum += code
            edge_xor ⊻= _splitmix64(code ⊻ UInt64(0xa0761d6478bd642f))
        end
    end
    return _splitmix64(h ⊻ edge_sum ⊻ _splitmix64(edge_xor ⊻ UInt64(g.num_edges)))
end

@inline function _cached_group_order(st::DynamicCanonicalState)::BigInt
    return if iszero(st.cached_order)
        prod(BigInt, st.cached_factors)
    else
        BigInt(st.cached_order)
    end
end

# --- Public graph access and mutation on DynamicCanonicalState ---

"""
    current_graph(st::DynamicCanonicalState{D}) -> ColoredMultigraph{D}

Materialize the current graph stored in `st` as an immutable [`ColoredMultigraph`](@ref).
"""
function current_graph(st::DynamicCanonicalState{D})::ColoredMultigraph{D} where {D}
    n = st.n
    offsets = Vector{Int}(undef, n + 1)
    @inbounds offsets[1] = 1
    @inbounds for u in 1:n
        offsets[u + 1] = offsets[u] + length(st.adj[u])
    end
    total_distinct = @inbounds offsets[n + 1] - 1
    targets = Vector{Int}(undef, total_distinct)
    ecolors = Vector{Int}(undef, total_distinct)
    mults = Vector{Int}(undef, total_distinct)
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
    return ColoredMultigraph{D}(
        copy(st.colors), offsets, targets, ecolors, mults, st.num_edges
    )
end

"""
    insert_edge!(st::DynamicCanonicalState{D}, u::Integer, v::Integer, edge_color::Integer=1)

Add one copy of edge `(u, v)` with color `edge_color` to `st`, incrementing its multiplicity if
already present. For undirected states (`D == false`), endpoints are normalized to `min(u, v) <= max(u, v)`.
"""
function insert_edge!(
    st::DynamicCanonicalState{D}, u::Integer, v::Integer, edge_color::Integer=1
)::DynamicCanonicalState{D} where {D}
    n = st.n
    ui = Int(u)
    vi = Int(v)
    (1 <= ui <= n) || throw(ArgumentError("Vertex $ui is outside 1:$n."))
    (1 <= vi <= n) || throw(ArgumentError("Vertex $vi is outside 1:$n."))
    src, dst = _normalize_endpoints(Val(D), ui, vi)
    ec = Int(edge_color)
    old_m = _adj_increment!(@inbounds(st.adj[src]), dst, ec)
    st.num_edges += 1
    push!(st.edits, DynamicEdit(_EDIT_ADD_EDGE, Int32(src), Int32(dst), ec, old_m))
    st.canon_valid = false
    st.aut_valid = false
    return st
end

"""
    remove_edge!(st::DynamicCanonicalState{D}, u::Integer, v::Integer, edge_color::Integer=1)

Remove one copy of edge `(u, v)` with color `edge_color` from `st`, decrementing its multiplicity
or deleting the edge entry when multiplicity reaches zero. Throws `ArgumentError` if no such edge
is present.
"""
function remove_edge!(
    st::DynamicCanonicalState{D}, u::Integer, v::Integer, edge_color::Integer=1
)::DynamicCanonicalState{D} where {D}
    n = st.n
    ui = Int(u)
    vi = Int(v)
    (1 <= ui <= n) || throw(ArgumentError("Vertex $ui is outside 1:$n."))
    (1 <= vi <= n) || throw(ArgumentError("Vertex $vi is outside 1:$n."))
    src, dst = _normalize_endpoints(Val(D), ui, vi)
    ec = Int(edge_color)
    old_m = _adj_decrement!(@inbounds(st.adj[src]), dst, ec)
    old_m > 0 || throw(
        ArgumentError("Edge ($src, $dst) with edge color $ec is not present in the graph."),
    )
    st.num_edges -= 1
    push!(st.edits, DynamicEdit(_EDIT_REMOVE_EDGE, Int32(src), Int32(dst), ec, old_m))
    st.canon_valid = false
    st.aut_valid = false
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
    push!(st.edits, DynamicEdit(_EDIT_SET_COLOR, Int32(vi), Int32(0), 0, old_c))
    st.canon_valid = false
    st.aut_valid = false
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
    snap = _make_snapshot(st)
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
and automorphism data are restored in `O(1)` time (`st.canon_valid == true`).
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
        if edit.kind == _EDIT_ADD_EDGE
            _adj_decrement!(st.adj[Int(edit.u)], Int(edit.v), Int(edit.edge_color))
            st.num_edges -= 1
        elseif edit.kind == _EDIT_REMOVE_EDGE
            _adj_increment!(st.adj[Int(edit.u)], Int(edit.v), Int(edit.edge_color))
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

    if !isempty(marks) && (@inbounds marks[end]) == mark
        snap = @inbounds snaps[end]
        if did_reverse || (!st.canon_valid && snap.canon_valid)
            st.canon_valid = snap.canon_valid
            _copy_into!(st.cached_perm, snap.perm)
            _copy_into!(st.cached_rank, snap.rank)
            st.cached_order = snap.order
            _copy_into!(st.cached_factors, snap.factors)
            st.cached_hash = snap.canon_hash
        end
        if did_reverse || (!st.aut_valid && snap.aut_valid)
            st.aut_valid = snap.aut_valid
            _copy_into!(st.cached_orbits, snap.orbits)
            if snap.aut_valid
                _copy_into!(st.cached_gen_offsets, snap.gen_offsets)
                _copy_into!(st.cached_gen_domain, snap.gen_domain)
                _copy_into!(st.cached_gen_images, snap.gen_images)
                _copy_into!(st.cached_bsgs, snap.bsgs)
                st.has_cached_gens = true
                st.cached_aut_edit_pos = mark
            elseif did_reverse
                st.cached_aut_edit_pos = -1
            end
        end
    elseif did_reverse
        st.canon_valid = false
        st.aut_valid = false
        st.cached_aut_edit_pos = -1
    end
    return st
end

# --- Cached canonicalization and automorphism queries ---

@inline function _copy_into!(dst::Vector{T}, src::AbstractVector{T})::Nothing where {T}
    len = length(src)
    length(dst) != len && resize!(dst, len)
    len > 0 && copyto!(dst, 1, src, 1, len)
    return nothing
end

function canonicalize!(
    st::DynamicCanonicalState{D}
)::Canonicalization{Vector{Int}} where {D}
    if st.canon_valid
        return Canonicalization(
            st.cached_perm, st.cached_rank, st.cached_order, st.cached_factors
        )
    end
    g = _state_graph_view!(st)
    if !st.aut_valid
        c_view, G = canonicalize_with_group!(st.ws, g)
        _copy_into!(st.cached_perm, c_view.permutation)
        _copy_into!(st.cached_rank, c_view.rank)
        order = c_view.order
        st.cached_order = order
        if iszero(order)
            _copy_into!(st.cached_factors, c_view.factors)
        else
            empty!(st.cached_factors)
        end
        st.cached_hash = _canonical_graph_hash(g, st.cached_perm, st.cached_rank)
        st.canon_valid = true
        _copy_into!(st.cached_orbits, G.orbits)
        _copy_into!(st.cached_gen_offsets, G.gen_offsets)
        _copy_into!(st.cached_gen_domain, G.gen_domain)
        _copy_into!(st.cached_gen_images, G.gen_images)
        empty!(st.cached_bsgs)
        st.aut_valid = true
        st.has_cached_gens = true
        st.cached_aut_edit_pos = length(st.edits)
    else
        c_view = canonicalize!(st.ws, g)
        _copy_into!(st.cached_perm, c_view.permutation)
        _copy_into!(st.cached_rank, c_view.rank)
        order = c_view.order
        st.cached_order = order
        if iszero(order)
            _copy_into!(st.cached_factors, c_view.factors)
        else
            empty!(st.cached_factors)
        end
        st.cached_hash = _canonical_graph_hash(g, st.cached_perm, st.cached_rank)
        st.canon_valid = true
    end
    _refresh_top_snapshot!(st)
    return Canonicalization(
        st.cached_perm, st.cached_rank, st.cached_order, st.cached_factors
    )
end

"""
    canonical_form(st::DynamicCanonicalState{D}) -> ColoredMultigraph{D}

Return the canonical image of the current graph in `st`, reusing the cached canonical labeling
when valid.
"""
function canonical_form(st::DynamicCanonicalState)
    c = canonicalize!(st)
    return relabel(current_graph(st), canonical_permutation(c))
end

function automorphism_group(
    st::DynamicCanonicalState{D}
)::AutomorphismGroup{Vector{Int},Vector{Int32}} where {D}
    if st.aut_valid
        return AutomorphismGroup(
            st.n,
            st.cached_order,
            iszero(st.cached_order) ? copy(st.cached_factors) : Int[],
            copy(st.cached_orbits),
            copy(st.cached_gen_offsets),
            copy(st.cached_gen_domain),
            copy(st.cached_gen_images),
        )
    end
    g = _state_graph_view!(st)
    G = automorphism_group!(st.ws, g)
    st.cached_order = G.order
    if iszero(G.order)
        _copy_into!(st.cached_factors, G.factors)
    else
        empty!(st.cached_factors)
    end
    _copy_into!(st.cached_orbits, G.orbits)
    _copy_into!(st.cached_gen_offsets, G.gen_offsets)
    _copy_into!(st.cached_gen_domain, G.gen_domain)
    _copy_into!(st.cached_gen_images, G.gen_images)
    empty!(st.cached_bsgs)
    st.aut_valid = true
    st.has_cached_gens = true
    st.cached_aut_edit_pos = length(st.edits)
    _refresh_top_snapshot!(st)
    return copy(G)
end

function _ensure_cached_bsgs!(st::DynamicCanonicalState)::PermutationBSGS
    if !st.aut_valid
        automorphism_group(st)
    end
    if isempty(st.cached_bsgs)
        G = AutomorphismGroup(
            st.n,
            st.cached_order,
            iszero(st.cached_order) ? st.cached_factors : Int[],
            st.cached_orbits,
            st.cached_gen_offsets,
            st.cached_gen_domain,
            st.cached_gen_images,
        )
        push!(st.cached_bsgs, bsgs(G))
        _refresh_top_snapshot!(st)
    end
    return @inbounds st.cached_bsgs[1]
end

# --- Single-Edge Stabilizer Invariance, Surviving Automorphisms, Symmetry Ratios & Edge Orbits ---

@inline function _sparse_gen_dense!(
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

function _preserves_dirty_edits(
    st::DynamicCanonicalState{D}, p::Vector{Int}, invp::Vector{Int}, start_pos::Int
)::Bool where {D}
    colors = st.colors
    edits = st.edits
    cur_len = length(edits)
    @inbounds for idx in (start_pos + 1):cur_len
        edit = edits[idx]
        if edit.kind == _EDIT_SET_COLOR
            w = Int(edit.u)
            cw = colors[w]
            colors[p[w]] == cw || return false
            colors[invp[w]] == cw || return false
        else
            u = Int(edit.u)
            v = Int(edit.v)
            ec = Int(edit.edge_color)
            m_uv = _state_multiplicity(st, u, v, ec)
            _state_multiplicity(st, p[u], p[v], ec) == m_uv || return false
            _state_multiplicity(st, invp[u], invp[v], ec) == m_uv || return false
        end
    end
    return true
end

function _is_state_automorphism(
    st::DynamicCanonicalState{D}, p::Vector{Int}
)::Bool where {D}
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
            _state_multiplicity(st, pu, pv, entry[2]) == entry[3] || return false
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
"""
function surviving_automorphisms(
    st::DynamicCanonicalState{D}
)::Vector{Vector{Int}} where {D}
    n = st.n
    offs = st.cached_gen_offsets
    dom = st.cached_gen_domain
    img = st.cached_gen_images
    ng = length(offs) - 1
    if st.aut_valid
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
        _sparse_gen_dense!(p, invp, dom, img, offs[k], offs[k + 1] - 1, n)
        if use_dirty
            _preserves_dirty_edits(st, p, invp, start_pos) && push!(survivors, copy(p))
        else
            _is_state_automorphism(st, p) && push!(survivors, copy(p))
        end
    end
    return survivors
end

"""
    edge_stabilizer(G::PermutationBSGS, u::Integer, v::Integer; directed::Bool=false) -> PermutationBSGS

Return the exact stabilizer of edge `(u, v)` in `G` as a certified [`PermutationBSGS`](@ref).

For `directed=true`, returns the pointwise stabilizer `stabilizer(G, [u, v])`. For
`directed=false`, returns the setwise pair stabilizer `setwise_pair_stabilizer(G, u, v)`.
By the Single-Edge Stabilizer Invariance Theorem, when `G' = G +/- e` differs from `G` by a single
edge `e = (u, v)`, `Aut(G) intersect Aut(G') == edge_stabilizer(Aut(G), u, v; directed)`.
"""
function edge_stabilizer(
    G::PermutationBSGS, u::Integer, v::Integer; directed::Bool=false
)::PermutationBSGS
    if directed
        return stabilizer(G, Int[Int(u), Int(v)])
    else
        return setwise_pair_stabilizer(G, Int(u), Int(v))
    end
end

function _is_unique_edge_after_edit(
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
for adding (`add=true`) or removing (`add=false`) one copy of edge `(u, v, edge_color)` on `st`,
leaving `st` unchanged via [`checkpoint!`](@ref) and [`rollback!`](@ref).

When the edited edge attains a unique positive multiplicity among edges of color `edge_color`,
`Aut(g') == edge_stabilizer(Aut(g), u, v; directed=D)` by the Single-Edge Stabilizer Invariance
Theorem, allowing direct stabilizer evaluation without re-canonicalizing `g'`.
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
    src, dst = _normalize_endpoints(Val(D), ui, vi)
    ec = Int(edge_color)

    m_old = _state_multiplicity(st, src, dst, ec)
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

    if !st.canon_valid && !st.aut_valid
        canonicalize!(st)
    end
    ord_g = _cached_group_order(st)

    if _is_unique_edge_after_edit(st, src, dst, ec, m_new)
        if isone(ord_g)
            return edge_num // edge_den
        end
        B = _ensure_cached_bsgs!(st)
        ord_gp = group_order(edge_stabilizer(B, src, dst; directed=D))
        return (ord_gp * edge_num) // (ord_g * edge_den)
    end

    mark = checkpoint!(st)
    ord_gp = BigInt(1)
    try
        if add
            insert_edge!(st, src, dst, ec)
        else
            remove_edge!(st, src, dst, ec)
        end
        ord_gp = group_order(canonicalize!(st.ws, _state_graph_view!(st)))
    finally
        rollback!(st, mark)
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
"""
function equivalent_edge_orbit(
    st::DynamicCanonicalState{D}, u::Integer, v::Integer
)::Tuple{Int,Int} where {D}
    n = st.n
    ui = Int(u)
    vi = Int(v)
    (1 <= ui <= n) || throw(ArgumentError("Vertex $ui is outside 1:$n."))
    (1 <= vi <= n) || throw(ArgumentError("Vertex $vi is outside 1:$n."))
    st.aut_valid || automorphism_group(st)

    start = _normalize_endpoints(Val(D), ui, vi)
    offs = st.cached_gen_offsets
    dom = st.cached_gen_domain
    img = st.cached_gen_images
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
            pa = _csr_eval(offs, dom, img, n, k, a)
            pb = _csr_eval(offs, dom, img, n, k, b)
            nxt = _normalize_endpoints(Val(D), pa, pb)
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

# --- Two-Tier Lazy CanonicalCache{D,V} ---

const _WL1_ROUNDS = 3

function _wl1_signature_hash!(
    wl_cur::Vector{UInt64},
    wl_nxt::Vector{UInt64},
    wl_sum::Vector{UInt64},
    wl_xor::Vector{UInt64},
    wl_deg::Vector{Int},
    g::ColoredMultigraph{D},
)::UInt64 where {D}
    n = num_vertices(g)
    if n == 0
        return D ? UInt64(0x6a09e667f3bcc909) : UInt64(0x243f6a8885a308d3)
    end
    length(wl_cur) < n && resize!(wl_cur, n)
    length(wl_nxt) < n && resize!(wl_nxt, n)
    length(wl_sum) < n && resize!(wl_sum, n)
    length(wl_xor) < n && resize!(wl_xor, n)
    length(wl_deg) < n && resize!(wl_deg, n)

    gcolors = g.colors
    @inbounds for v in 1:n
        wl_cur[v] = _splitmix64(
            reinterpret(UInt64, Int64(gcolors[v])) ⊻ UInt64(0x9e3779b97f4a7c15)
        )
    end

    offsets = g.offsets
    targets = g.targets
    ecolors = g.edge_colors
    mults = g.multiplicities
    @inbounds for _ in 1:_WL1_ROUNDS
        for v in 1:n
            wl_sum[v] = UInt64(0)
            wl_xor[v] = UInt64(0)
            wl_deg[v] = 0
        end
        for u in 1:n
            hu = wl_cur[u]
            for idx in offsets[u]:(offsets[u + 1] - 1)
                v = targets[idx]
                ec_tag = _splitmix64(
                    reinterpret(UInt64, Int64(ecolors[idx])) ⊻ UInt64(0x517cc1b727220a95)
                )
                m_tag = _splitmix64(UInt64(mults[idx]) ⊻ UInt64(0x94d049bb133111eb))
                etag = _splitmix64(ec_tag ⊻ m_tag)
                if u == v
                    msg = _splitmix64(hu ⊻ etag ⊻ UInt64(0xd1b54a32d192ed03))
                    wl_sum[u] += msg
                    wl_xor[u] ⊻= _splitmix64(msg ⊻ UInt64(0x6c62272e07bb0142))
                    wl_deg[u] += 1
                elseif D
                    hv = wl_cur[v]
                    msg_out = _splitmix64(hv ⊻ etag ⊻ UInt64(0xa0761d6478bd642f))
                    wl_sum[u] += msg_out
                    wl_xor[u] ⊻= _splitmix64(msg_out ⊻ UInt64(0xe7037ed1a0b428db))
                    wl_deg[u] += 1

                    msg_in = _splitmix64(hu ⊻ etag ⊻ UInt64(0x8ebc6af09c88c6e3))
                    wl_sum[v] += msg_in
                    wl_xor[v] ⊻= _splitmix64(msg_in ⊻ UInt64(0x589965cc75374cc3))
                    wl_deg[v] += 1
                else
                    hv = wl_cur[v]
                    msg_uv = _splitmix64(hv ⊻ etag ⊻ UInt64(0xa0761d6478bd642f))
                    wl_sum[u] += msg_uv
                    wl_xor[u] ⊻= _splitmix64(msg_uv ⊻ UInt64(0xe7037ed1a0b428db))
                    wl_deg[u] += 1

                    msg_vu = _splitmix64(hu ⊻ etag ⊻ UInt64(0xa0761d6478bd642f))
                    wl_sum[v] += msg_vu
                    wl_xor[v] ⊻= _splitmix64(msg_vu ⊻ UInt64(0xe7037ed1a0b428db))
                    wl_deg[v] += 1
                end
            end
        end
        for v in 1:n
            wl_nxt[v] = _splitmix64(
                wl_cur[v] ⊻ _splitmix64(wl_sum[v]) ⊻
                _splitmix64(wl_xor[v] + UInt64(wl_deg[v]) * UInt64(0x9e3779b97f4a7c15)),
            )
        end
        for v in 1:n
            wl_cur[v] = wl_nxt[v]
        end
    end

    agg_sum = UInt64(0)
    agg_xor = UInt64(0)
    agg_mix = UInt64(0)
    @inbounds for v in 1:n
        hv = wl_cur[v]
        agg_sum += hv
        agg_xor ⊻= _splitmix64(hv ⊻ UInt64(0x3c79ac492ba7b653))
        agg_mix += _splitmix64(hv ⊻ UInt64(0x1c69b3f74ac4ae35))
    end
    meta =
        (UInt64(n) << 32) | UInt64(g.num_edges) ⊻
        (D ? UInt64(0x9e3779b97f4a7c15) : UInt64(0))
    return _splitmix64(agg_sum ⊻ _splitmix64(agg_xor) ⊻ _splitmix64(agg_mix ⊻ meta))
end

function _wl1_signature_hash(g::ColoredMultigraph{D})::UInt64 where {D}
    n = num_vertices(g)
    return _wl1_signature_hash!(
        Vector{UInt64}(undef, n),
        Vector{UInt64}(undef, n),
        Vector{UInt64}(undef, n),
        Vector{UInt64}(undef, n),
        Vector{Int}(undef, n),
        g,
    )
end

struct _CacheEntry{D,V}
    hash128::UInt128
    graph::ColoredMultigraph{D}
    val::V
end

mutable struct _CacheBucket{D,V}
    promoted::Bool
    entries::Vector{_CacheEntry{D,V}}
end

"""
    CanonicalCache{D,V}()
    CanonicalCache(::Type{ColoredMultigraph{D}}, ::Type{V})

Two-tier lazy isomorphism transposition table mapping [`ColoredMultigraph`](@ref)`{D}` keys (up
to isomorphism) to values of type `V`.

Tier 1 keys entries by a fast `O(n + m)` isomorphism-invariant 1-WL color-refinement signature.
On a new 1-WL hash miss, the raw graph is stored lazily without calling [`canonicalize!`](@ref).
Only when a second graph hits the same 1-WL hash bucket are stored occupants lazily promoted via
exact canonicalization to resolve isomorphism or 1-WL collisions (such as `Rook(4)` vs
`Shrikhande`).

Supports `haskey`, `getindex`, `setindex!`, `get`, `get!`, `length`, `empty!`, and
[`cache_stats`](@ref). A `CanonicalCache` owns a mutable [`CanonicalizationWorkspace`](@ref)
and scratch buffers, so it is not thread-safe and must be used from a single task at a time.
"""
mutable struct CanonicalCache{D,V}
    buckets::Dict{UInt64,_CacheBucket{D,V}}
    ws::CanonicalizationWorkspace
    wl_cur::Vector{UInt64}
    wl_nxt::Vector{UInt64}
    wl_sum::Vector{UInt64}
    wl_xor::Vector{UInt64}
    wl_deg::Vector{Int}
    count::Int
    hits::Int
    misses::Int
    wl1_shortcuts::Int
    full_canon_calls::Int
end

function CanonicalCache{D,V}() where {D,V}
    D isa Bool || throw(
        ArgumentError("First type parameter D of CanonicalCache{D,V} must be a Bool.")
    )
    return CanonicalCache{D,V}(
        Dict{UInt64,_CacheBucket{D,V}}(),
        CanonicalizationWorkspace(),
        UInt64[],
        UInt64[],
        UInt64[],
        UInt64[],
        Int[],
        0,
        0,
        0,
        0,
        0,
    )
end

function CanonicalCache(::Type{ColoredMultigraph{D}}, ::Type{V}) where {D,V}
    return CanonicalCache{D,V}()
end

function Base.show(io::IO, cache::CanonicalCache{D}) where {D}
    print(
        io,
        "CanonicalCache(",
        D ? "directed" : "undirected",
        ", length=",
        cache.count,
        ", hits=",
        cache.hits,
        ", misses=",
        cache.misses,
        ", wl1_shortcuts=",
        cache.wl1_shortcuts,
        ", full_canon_calls=",
        cache.full_canon_calls,
        ")",
    )
    return nothing
end

@inline function _cache_wl1_hash!(
    cache::CanonicalCache{D,V}, g::ColoredMultigraph{D}
)::UInt64 where {D,V}
    return _wl1_signature_hash!(
        cache.wl_cur, cache.wl_nxt, cache.wl_sum, cache.wl_xor, cache.wl_deg, g
    )
end

@inline function _cache_hash128!(
    cache::CanonicalCache{D,V}, g::ColoredMultigraph{D}
)::UInt128 where {D,V}
    cache.full_canon_calls += 1
    return canonical_hash128!(cache.ws, g)
end

function _promote_bucket!(
    cache::CanonicalCache{D,V}, bucket::_CacheBucket{D,V}
)::Nothing where {D,V}
    bucket.promoted && return nothing
    entry = @inbounds bucket.entries[1]
    h0 = _cache_hash128!(cache, entry.graph)
    @inbounds bucket.entries[1] = _CacheEntry{D,V}(h0, entry.graph, entry.val)
    bucket.promoted = true
    return nothing
end

function _find_in_entries!(
    cache::CanonicalCache{D,V},
    entries::Vector{_CacheEntry{D,V}},
    h128::UInt128,
    g::ColoredMultigraph{D},
)::Int where {D,V}
    @inbounds for idx in eachindex(entries)
        entry = entries[idx]
        if entry.hash128 == h128 && is_isomorphic!(cache.ws, g, entry.graph)
            return idx
        end
    end
    return 0
end

Base.length(cache::CanonicalCache)::Int = cache.count

function Base.empty!(cache::CanonicalCache{D,V})::CanonicalCache{D,V} where {D,V}
    empty!(cache.buckets)
    cache.count = 0
    cache.hits = 0
    cache.misses = 0
    cache.wl1_shortcuts = 0
    cache.full_canon_calls = 0
    return cache
end

"""
    cache_stats(cache::CanonicalCache) -> @NamedTuple{hits::Int, misses::Int, wl1_shortcuts::Int, full_canon_calls::Int}

Return lookup and canonicalization statistics for `cache`:
`(hits, misses, wl1_shortcuts, full_canon_calls)`.
"""
function cache_stats(
    cache::CanonicalCache
)::@NamedTuple{hits::Int, misses::Int, wl1_shortcuts::Int, full_canon_calls::Int}
    return (;
        hits=cache.hits,
        misses=cache.misses,
        wl1_shortcuts=cache.wl1_shortcuts,
        full_canon_calls=cache.full_canon_calls,
    )
end

function Base.haskey(cache::CanonicalCache{D,V}, g::ColoredMultigraph{D})::Bool where {D,V}
    sig = _cache_wl1_hash!(cache, g)
    bucket = get(cache.buckets, sig, nothing)
    if bucket === nothing
        cache.misses += 1
        cache.wl1_shortcuts += 1
        return false
    end
    if !bucket.promoted
        if (@inbounds bucket.entries[1].graph) == g
            cache.hits += 1
            cache.wl1_shortcuts += 1
            return true
        end
        _promote_bucket!(cache, bucket)
    end
    h128 = _cache_hash128!(cache, g)
    idx = _find_in_entries!(cache, bucket.entries, h128, g)
    if idx > 0
        cache.hits += 1
        return true
    else
        cache.misses += 1
        return false
    end
end

function Base.getindex(cache::CanonicalCache{D,V}, g::ColoredMultigraph{D})::V where {D,V}
    sig = _cache_wl1_hash!(cache, g)
    bucket = get(cache.buckets, sig, nothing)
    if bucket === nothing
        cache.misses += 1
        cache.wl1_shortcuts += 1
        throw(KeyError(g))
    end
    if !bucket.promoted
        if (@inbounds bucket.entries[1].graph) == g
            cache.hits += 1
            cache.wl1_shortcuts += 1
            return @inbounds bucket.entries[1].val
        end
        _promote_bucket!(cache, bucket)
    end
    h128 = _cache_hash128!(cache, g)
    idx = _find_in_entries!(cache, bucket.entries, h128, g)
    if idx > 0
        cache.hits += 1
        return @inbounds bucket.entries[idx].val
    else
        cache.misses += 1
        throw(KeyError(g))
    end
end

function Base.setindex!(
    cache::CanonicalCache{D,V}, val, g::ColoredMultigraph{D}
)::CanonicalCache{D,V} where {D,V}
    v_conv = convert(V, val)
    sig = _cache_wl1_hash!(cache, g)
    bucket = get(cache.buckets, sig, nothing)
    if bucket === nothing
        cache.buckets[sig] = _CacheBucket{D,V}(
            false, _CacheEntry{D,V}[_CacheEntry{D,V}(UInt128(0), g, v_conv)]
        )
        cache.count += 1
        cache.wl1_shortcuts += 1
        return cache
    end
    if !bucket.promoted
        if (@inbounds bucket.entries[1].graph) == g
            @inbounds bucket.entries[1] = _CacheEntry{D,V}(UInt128(0), g, v_conv)
            cache.wl1_shortcuts += 1
            return cache
        end
        _promote_bucket!(cache, bucket)
    end
    h128 = _cache_hash128!(cache, g)
    idx = _find_in_entries!(cache, bucket.entries, h128, g)
    if idx > 0
        existing = @inbounds bucket.entries[idx]
        @inbounds bucket.entries[idx] = _CacheEntry{D,V}(h128, existing.graph, v_conv)
    else
        push!(bucket.entries, _CacheEntry{D,V}(h128, g, v_conv))
        cache.count += 1
    end
    return cache
end

function Base.get(cache::CanonicalCache{D,V}, g::ColoredMultigraph{D}, default) where {D,V}
    sig = _cache_wl1_hash!(cache, g)
    bucket = get(cache.buckets, sig, nothing)
    if bucket === nothing
        cache.misses += 1
        cache.wl1_shortcuts += 1
        return default
    end
    if !bucket.promoted
        if (@inbounds bucket.entries[1].graph) == g
            cache.hits += 1
            cache.wl1_shortcuts += 1
            return @inbounds bucket.entries[1].val
        end
        _promote_bucket!(cache, bucket)
    end
    h128 = _cache_hash128!(cache, g)
    idx = _find_in_entries!(cache, bucket.entries, h128, g)
    if idx > 0
        cache.hits += 1
        return @inbounds bucket.entries[idx].val
    else
        cache.misses += 1
        return default
    end
end

function Base.get(
    f::F, cache::CanonicalCache{D,V}, g::ColoredMultigraph{D}
) where {F<:Union{Function,Type},D,V}
    sig = _cache_wl1_hash!(cache, g)
    bucket = get(cache.buckets, sig, nothing)
    if bucket === nothing
        cache.misses += 1
        cache.wl1_shortcuts += 1
        return f()
    end
    if !bucket.promoted
        if (@inbounds bucket.entries[1].graph) == g
            cache.hits += 1
            cache.wl1_shortcuts += 1
            return @inbounds bucket.entries[1].val
        end
        _promote_bucket!(cache, bucket)
    end
    h128 = _cache_hash128!(cache, g)
    idx = _find_in_entries!(cache, bucket.entries, h128, g)
    if idx > 0
        cache.hits += 1
        return @inbounds bucket.entries[idx].val
    else
        cache.misses += 1
        return f()
    end
end

function Base.get!(
    f::F, cache::CanonicalCache{D,V}, g::ColoredMultigraph{D}
)::V where {F<:Union{Function,Type},D,V}
    sig = _cache_wl1_hash!(cache, g)
    bucket = get(cache.buckets, sig, nothing)
    if bucket === nothing
        cache.misses += 1
        cache.wl1_shortcuts += 1
        v_conv = convert(V, f())
        bucket_after = get(cache.buckets, sig, nothing)
        if bucket_after === nothing
            cache.buckets[sig] = _CacheBucket{D,V}(
                false, _CacheEntry{D,V}[_CacheEntry{D,V}(UInt128(0), g, v_conv)]
            )
            cache.count += 1
            return v_conv
        end
        if !bucket_after.promoted
            if (@inbounds bucket_after.entries[1].graph) == g
                @inbounds bucket_after.entries[1] = _CacheEntry{D,V}(UInt128(0), g, v_conv)
                return v_conv
            end
            _promote_bucket!(cache, bucket_after)
        end
        h128 = _cache_hash128!(cache, g)
        idx = _find_in_entries!(cache, bucket_after.entries, h128, g)
        if idx > 0
            existing = @inbounds bucket_after.entries[idx]
            @inbounds bucket_after.entries[idx] = _CacheEntry{D,V}(
                h128, existing.graph, v_conv
            )
        else
            push!(bucket_after.entries, _CacheEntry{D,V}(h128, g, v_conv))
            cache.count += 1
        end
        return v_conv
    end
    if !bucket.promoted
        if (@inbounds bucket.entries[1].graph) == g
            cache.hits += 1
            cache.wl1_shortcuts += 1
            return @inbounds bucket.entries[1].val
        end
        _promote_bucket!(cache, bucket)
    end
    h128 = _cache_hash128!(cache, g)
    idx = _find_in_entries!(cache, bucket.entries, h128, g)
    if idx > 0
        cache.hits += 1
        return @inbounds bucket.entries[idx].val
    else
        cache.misses += 1
        v_conv = convert(V, f())
        bucket_after = get(cache.buckets, sig, nothing)
        if bucket_after === nothing
            cache.buckets[sig] = _CacheBucket{D,V}(
                true, _CacheEntry{D,V}[_CacheEntry{D,V}(h128, g, v_conv)]
            )
            cache.count += 1
            return v_conv
        end
        if !bucket_after.promoted
            _promote_bucket!(cache, bucket_after)
        end
        idx_after = _find_in_entries!(cache, bucket_after.entries, h128, g)
        if idx_after > 0
            existing = @inbounds bucket_after.entries[idx_after]
            @inbounds bucket_after.entries[idx_after] = _CacheEntry{D,V}(
                h128, existing.graph, v_conv
            )
        else
            push!(bucket_after.entries, _CacheEntry{D,V}(h128, g, v_conv))
            cache.count += 1
        end
        return v_conv
    end
end

function Base.get!(
    cache::CanonicalCache{D,V}, g::ColoredMultigraph{D}, default
)::V where {D,V}
    sig = _cache_wl1_hash!(cache, g)
    bucket = get(cache.buckets, sig, nothing)
    if bucket === nothing
        cache.misses += 1
        cache.wl1_shortcuts += 1
        v_conv = convert(V, default)
        cache.buckets[sig] = _CacheBucket{D,V}(
            false, _CacheEntry{D,V}[_CacheEntry{D,V}(UInt128(0), g, v_conv)]
        )
        cache.count += 1
        return v_conv
    end
    if !bucket.promoted
        if (@inbounds bucket.entries[1].graph) == g
            cache.hits += 1
            cache.wl1_shortcuts += 1
            return @inbounds bucket.entries[1].val
        end
        _promote_bucket!(cache, bucket)
    end
    h128 = _cache_hash128!(cache, g)
    idx = _find_in_entries!(cache, bucket.entries, h128, g)
    if idx > 0
        cache.hits += 1
        return @inbounds bucket.entries[idx].val
    else
        cache.misses += 1
        v_conv = convert(V, default)
        push!(bucket.entries, _CacheEntry{D,V}(h128, g, v_conv))
        cache.count += 1
        return v_conv
    end
end

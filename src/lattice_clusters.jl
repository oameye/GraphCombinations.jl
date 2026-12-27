# --- Periodic lattices and Redelmeier connected cluster enumeration ---

function _normalize_bond(
    src_sub::Int, dst_sub::Int, delta::NTuple{D,Int}, edge_color::Int
)::Tuple{Int,Int,NTuple{D,Int},Int} where {D}
    if src_sub > dst_sub
        return (dst_sub, src_sub, map(-, delta), edge_color)
    elseif src_sub == dst_sub
        for axis in 1:D
            offset = delta[axis]
            offset > 0 && return (src_sub, dst_sub, delta, edge_color)
            offset < 0 && return (dst_sub, src_sub, map(-, delta), edge_color)
        end
    end
    return (src_sub, dst_sub, delta, edge_color)
end

"""
    PeriodicLattice{D}(sublattice_colors, bonds)
    PeriodicLattice(sublattice_colors, bonds)
    PeriodicLattice(num_sublattices, bonds)

Translation-invariant `D`-dimensional lattice with `num_sublattices` sites per unit cell.

Each site is indexed by `(cell, sublattice)` with `cell::NTuple{D,Int}` and
`1 <= sublattice <= num_sublattices`. `sublattice_colors[s]` is the vertex color of sublattice `s`.
Each entry of `bonds` is `(src_sublattice, dst_sublattice, delta, edge_color)`, representing an
undirected bond of color `edge_color` between `(cell, src_sublattice)` and
`(cell .+ delta, dst_sublattice)` for every `cell` in `Z^D`. Reciprocal bond descriptions are
normalized and deduplicated.

Standard constructors: [`square_lattice`](@ref), [`triangular_lattice`](@ref),
[`honeycomb_lattice`](@ref), [`kagome_lattice`](@ref), and [`cubic_lattice`](@ref).
"""
struct PeriodicLattice{D}
    dim::Int
    num_sublattices::Int
    sublattice_colors::Vector{Int}
    bonds::Vector{Tuple{Int,Int,NTuple{D,Int},Int}}

    function PeriodicLattice{D}(
        dim::Int,
        num_sublattices::Int,
        sublattice_colors::Vector{Int},
        bonds::Vector{Tuple{Int,Int,NTuple{D,Int},Int}},
    ) where {D}
        (D isa Int && D >= 1) ||
            throw(ArgumentError("Lattice dimension D must be a positive Int; got $D."))
        dim == D || throw(ArgumentError("dim ($dim) must match type parameter D ($D)."))
        num_sublattices >= 1 || throw(
            ArgumentError("num_sublattices must be at least 1; got $num_sublattices.")
        )
        length(sublattice_colors) == num_sublattices || throw(
            ArgumentError(
                "sublattice_colors must have length $num_sublattices; got $(length(sublattice_colors)).",
            ),
        )
        normalized = Vector{Tuple{Int,Int,NTuple{D,Int},Int}}(undef, length(bonds))
        for idx in eachindex(bonds)
            src_sub, dst_sub, delta, edge_color = bonds[idx]
            1 <= src_sub <= num_sublattices || throw(
                ArgumentError(
                    "Bond source sublattice $src_sub is outside 1:$num_sublattices."
                ),
            )
            1 <= dst_sub <= num_sublattices || throw(
                ArgumentError(
                    "Bond target sublattice $dst_sub is outside 1:$num_sublattices."
                ),
            )
            if src_sub == dst_sub && all(iszero, delta)
                throw(
                    ArgumentError("Self-loop bonds are not allowed in a PeriodicLattice.")
                )
            end
            normalized[idx] = _normalize_bond(src_sub, dst_sub, delta, edge_color)
        end
        sort!(normalized)
        unique!(normalized)
        return new{D}(dim, num_sublattices, copy(sublattice_colors), normalized)
    end
end

function PeriodicLattice(
    sublattice_colors::AbstractVector{<:Integer},
    bonds::AbstractVector{Tuple{Int,Int,NTuple{D,Int},Int}},
) where {D}
    colors = collect(Int, sublattice_colors)
    return PeriodicLattice{D}(
        D, length(colors), colors, collect(Tuple{Int,Int,NTuple{D,Int},Int}, bonds)
    )
end

function PeriodicLattice(
    num_sublattices::Integer, bonds::AbstractVector{Tuple{Int,Int,NTuple{D,Int},Int}}
) where {D}
    num_sub = Int(num_sublattices)
    num_sub >= 1 ||
        throw(ArgumentError("num_sublattices must be at least 1; got $num_sub."))
    return PeriodicLattice(ones(Int, num_sub), bonds)
end

function Base.:(==)(a::PeriodicLattice{D}, b::PeriodicLattice{D}) where {D}
    return a.dim == b.dim &&
           a.num_sublattices == b.num_sublattices &&
           a.sublattice_colors == b.sublattice_colors &&
           a.bonds == b.bonds
end

function Base.hash(lat::PeriodicLattice{D}, h::UInt) where {D}
    h = hash(PeriodicLattice{D}, h)
    h = hash(lat.num_sublattices, h)
    h = hash(lat.sublattice_colors, h)
    return hash(lat.bonds, h)
end

function Base.show(io::IO, lat::PeriodicLattice{D}) where {D}
    print(
        io,
        "PeriodicLattice{",
        D,
        "}(",
        _count(lat.num_sublattices, "sublattice"),
        ", ",
        _count(length(lat.bonds), "bond"),
        ")",
    )
    return nothing
end

# --- Standard lattice constructors ---

"""
    square_lattice()

Return the 2D square lattice (`PeriodicLattice{2}`) with 1 site and 2 bonds per unit cell.
"""
function square_lattice()::PeriodicLattice{2}
    return PeriodicLattice([1], [(1, 1, (1, 0), 1), (1, 1, (0, 1), 1)])
end

"""
    triangular_lattice()

Return the 2D triangular lattice (`PeriodicLattice{2}`) with 1 site and 3 bonds per unit cell.
"""
function triangular_lattice()::PeriodicLattice{2}
    return PeriodicLattice([1], [(1, 1, (1, 0), 1), (1, 1, (0, 1), 1), (1, 1, (1, -1), 1)])
end

"""
    honeycomb_lattice(; edge_colored=false)

Return the 2D honeycomb lattice (`PeriodicLattice{2}`) with 2 sites and 3 bonds per unit cell.

When `edge_colored=true`, the three bond orientations of the hexagonal lattice carry distinct
edge colors `1`, `2`, and `3`.
"""
function honeycomb_lattice(; edge_colored::Bool=false)::PeriodicLattice{2}
    c1 = 1
    c2 = edge_colored ? 2 : 1
    c3 = edge_colored ? 3 : 1
    return PeriodicLattice(
        [1, 1], [(1, 2, (0, 0), c1), (1, 2, (1, 0), c2), (1, 2, (0, 1), c3)]
    )
end

"""
    kagome_lattice()

Return the 2D kagome lattice (`PeriodicLattice{2}`) with 3 sites and 6 bonds per unit cell.
"""
function kagome_lattice()::PeriodicLattice{2}
    return PeriodicLattice(
        [1, 1, 1],
        [
            (1, 2, (0, 0), 1),
            (2, 3, (0, 0), 1),
            (1, 3, (0, 0), 1),
            (2, 1, (1, 0), 1),
            (3, 1, (0, 1), 1),
            (3, 2, (-1, 1), 1),
        ],
    )
end

"""
    cubic_lattice()

Return the 3D simple cubic lattice (`PeriodicLattice{3}`) with 1 site and 3 bonds per unit cell.
"""
function cubic_lattice()::PeriodicLattice{3}
    return PeriodicLattice(
        [1], [(1, 1, (1, 0, 0), 1), (1, 1, (0, 1, 0), 1), (1, 1, (0, 0, 1), 1)]
    )
end

# --- LatticeCluster ---

"""
    LatticeCluster

One topological isomorphism class of connected lattice clusters returned by
[`enumerate_clusters`](@ref).

Fields:
- `graph::ColoredGraph`: canonical form of the cluster.
- `lattice_constant::BigInt`: exact number of distinct embeddings per unit cell (for a
  multi-sublattice lattice such as the honeycomb lattice with 2 sites per unit cell, divide by
  `lat.num_sublattices` to obtain embeddings per site).
- `automorphism_order::BigInt`: exact order of the automorphism group of `graph`.
"""
struct LatticeCluster
    graph::ColoredGraph
    lattice_constant::BigInt
    automorphism_order::BigInt
end

function Base.:(==)(a::LatticeCluster, b::LatticeCluster)
    return a.graph == b.graph &&
           a.lattice_constant == b.lattice_constant &&
           a.automorphism_order == b.automorphism_order
end

function Base.hash(c::LatticeCluster, h::UInt)
    h = hash(LatticeCluster, h)
    h = hash(c.graph, h)
    h = hash(c.lattice_constant, h)
    return hash(c.automorphism_order, h)
end

function Base.show(io::IO, c::LatticeCluster)
    print(
        io,
        "LatticeCluster(",
        c.graph,
        ", L=",
        c.lattice_constant,
        ", |Aut|=",
        c.automorphism_order,
        ")",
    )
    return nothing
end

# --- Boundary-free finite lattice ball ---

"""
    build_lattice_ball(lat::PeriodicLattice{D}, radius::Int) -> (graph::ColoredGraph, roots::Vector{Int})

Construct the exact finite [`ColoredGraph`](@ref) induced by all sites within graph distance
`radius` of the origin unit cell of `lat`, together with the vertex indices `roots` of the origin
unit cell's sublattice sites.

Vertices are ordered by canonical lexicographic order `(cell..., sublattice)`, which is invariant
under all lattice translations.
"""
function build_lattice_ball(
    lat::PeriodicLattice{D}, radius::Int
)::Tuple{ColoredGraph,Vector{Int}} where {D}
    radius >= 0 || throw(ArgumentError("radius must be non-negative; got $radius."))
    num_sub = lat.num_sublattices
    steps = [Tuple{NTuple{D,Int},Int,Int}[] for _ in 1:num_sub]
    for (src_sub, dst_sub, delta, edge_color) in lat.bonds
        push!(steps[src_sub], (delta, dst_sub, edge_color))
        push!(steps[dst_sub], (map(-, delta), src_sub, edge_color))
    end

    origin = ntuple(_ -> 0, Val(D))
    seen = Set{Tuple{NTuple{D,Int},Int}}()
    queue_sites = Tuple{NTuple{D,Int},Int}[]
    queue_dists = Int[]
    for sub in 1:num_sub
        key = (origin, sub)
        push!(seen, key)
        push!(queue_sites, key)
        push!(queue_dists, 0)
    end

    head = 1
    while head <= length(queue_sites)
        cell, sub = queue_sites[head]
        dist = queue_dists[head]
        head += 1
        dist == radius && continue
        for (delta, target_sub, _) in steps[sub]
            next_cell = ntuple(axis -> cell[axis] + delta[axis], Val(D))
            next_key = (next_cell, target_sub)
            if !(next_key in seen)
                push!(seen, next_key)
                push!(queue_sites, next_key)
                push!(queue_dists, dist + 1)
            end
        end
    end

    sort!(queue_sites)
    num_sites = length(queue_sites)
    site_to_idx = Dict{Tuple{NTuple{D,Int},Int},Int}()
    sizehint!(site_to_idx, num_sites)
    colors = Vector{Int}(undef, num_sites)
    @inbounds for idx in 1:num_sites
        site = queue_sites[idx]
        site_to_idx[site] = idx
        colors[idx] = lat.sublattice_colors[site[2]]
    end

    edges = NTuple{3,Int}[]
    for u in 1:num_sites
        cell, sub = queue_sites[u]
        for (delta, target_sub, edge_color) in steps[sub]
            next_cell = ntuple(axis -> cell[axis] + delta[axis], Val(D))
            v = get(site_to_idx, (next_cell, target_sub), 0)
            v > u && push!(edges, (u, v, edge_color))
        end
    end

    roots = Vector{Int}(undef, num_sub)
    @inbounds for sub in 1:num_sub
        roots[sub] = site_to_idx[(origin, sub)]
    end
    return ColoredGraph(colors, edges), roots
end

# --- Internal host adjacency and fast canonical cluster accumulator ---

struct _SiteHostAdj
    colors::Vector{Int}
    nbr_offsets::Vector{Int}
    nbrs::Vector{Int}
    pair_edge_offsets::Vector{Int}
    pair_edge_colors::Vector{Int}
    pair_edge_mults::Vector{Int}
    loop_offsets::Vector{Int}
    loop_colors::Vector{Int}
    loop_mults::Vector{Int}
end

function _build_site_host_adj(host::ColoredGraph)::_SiteHostAdj
    n = num_vertices(host)
    nbr_lists = [Int[] for _ in 1:n]
    edge_maps = [Dict{Int,Vector{Tuple{Int,Int}}}() for _ in 1:n]
    loop_lists = [Tuple{Int,Int}[] for _ in 1:n]

    for u in 1:n
        for idx in host.offsets[u]:(host.offsets[u + 1] - 1)
            v = host.targets[idx]
            col = host.edge_colors[idx]
            mult = host.multiplicities[idx]
            if u == v
                push!(loop_lists[u], (col, mult))
            else
                bucket_u = get!(Vector{Tuple{Int,Int}}, edge_maps[u], v)
                isempty(bucket_u) && push!(nbr_lists[u], v)
                push!(bucket_u, (col, mult))

                bucket_v = get!(Vector{Tuple{Int,Int}}, edge_maps[v], u)
                isempty(bucket_v) && push!(nbr_lists[v], u)
                push!(bucket_v, (col, mult))
            end
        end
    end

    nbr_offsets = Vector{Int}(undef, n + 1)
    nbrs = Int[]
    pair_edge_offsets = Int[1]
    pair_edge_colors = Int[]
    pair_edge_mults = Int[]
    loop_offsets = Vector{Int}(undef, n + 1)
    loop_colors = Int[]
    loop_mults = Int[]

    nbr_offsets[1] = 1
    loop_offsets[1] = 1
    for u in 1:n
        sort!(nbr_lists[u])
        for v in nbr_lists[u]
            push!(nbrs, v)
            entries = edge_maps[u][v]
            sort!(entries)
            for (col, mult) in entries
                push!(pair_edge_colors, col)
                push!(pair_edge_mults, mult)
            end
            push!(pair_edge_offsets, length(pair_edge_colors) + 1)
        end
        nbr_offsets[u + 1] = length(nbrs) + 1

        sort!(loop_lists[u])
        for (col, mult) in loop_lists[u]
            push!(loop_colors, col)
            push!(loop_mults, mult)
        end
        loop_offsets[u + 1] = length(loop_colors) + 1
    end

    return _SiteHostAdj(
        host.colors,
        nbr_offsets,
        nbrs,
        pair_edge_offsets,
        pair_edge_colors,
        pair_edge_mults,
        loop_offsets,
        loop_colors,
        loop_mults,
    )
end

struct _BondHostAdj
    colors::Vector{Int}
    edge_u::Vector{Int}
    edge_v::Vector{Int}
    edge_c::Vector{Int}
    inc_offsets::Vector{Int}
    inc_edges::Vector{Int}
end

function _build_bond_host_adj(host::ColoredGraph)::_BondHostAdj
    n = num_vertices(host)
    edge_u = Int[]
    edge_v = Int[]
    edge_c = Int[]
    inc_lists = [Int[] for _ in 1:n]

    for u in 1:n
        for idx in host.offsets[u]:(host.offsets[u + 1] - 1)
            v = host.targets[idx]
            col = host.edge_colors[idx]
            mult = host.multiplicities[idx]
            for _ in 1:mult
                push!(edge_u, u)
                push!(edge_v, v)
                push!(edge_c, col)
                eid = length(edge_u)
                push!(inc_lists[u], eid)
                u != v && push!(inc_lists[v], eid)
            end
        end
    end

    inc_offsets = Vector{Int}(undef, n + 1)
    inc_edges = Int[]
    inc_offsets[1] = 1
    for u in 1:n
        append!(inc_edges, inc_lists[u])
        inc_offsets[u + 1] = length(inc_edges) + 1
    end

    return _BondHostAdj(host.colors, edge_u, edge_v, edge_c, inc_offsets, inc_edges)
end

struct _ClusterAccumulator
    graphs::Vector{ColoredGraph}
    counts::Vector{BigInt}
    aut_orders::Vector{BigInt}
    buckets::Dict{UInt64,Vector{Int}}
    ws::CanonicalizationWorkspace
    builder::GraphBuilder{ColoredGraph}
    canon_colors::Vector{Int}
    canon_edges::Vector{NTuple{3,Int}}
end

function _ClusterAccumulator()
    return _ClusterAccumulator(
        ColoredGraph[],
        BigInt[],
        BigInt[],
        Dict{UInt64,Vector{Int}}(),
        CanonicalizationWorkspace(),
        GraphBuilder{ColoredGraph}(),
        Int[],
        NTuple{3,Int}[],
    )
end

@inline function _fnv1a_mix(h::UInt64, x::Int)::UInt64
    return (h ⊻ reinterpret(UInt64, Int64(x))) * UInt64(0x100000001b3)
end

function _matches_canonical_graph(
    g::ColoredGraph,
    nv::Int,
    ne::Int,
    canon_colors::Vector{Int},
    canon_edges::Vector{NTuple{3,Int}},
)::Bool
    num_vertices(g) == nv || return false
    num_edges(g) == ne || return false
    gcolors = g.colors
    @inbounds for i in 1:nv
        gcolors[i] == canon_colors[i] || return false
    end
    pos = 1
    offsets = g.offsets
    targets = g.targets
    ecolors = g.edge_colors
    mults = g.multiplicities
    @inbounds for u in 1:nv
        for idx in offsets[u]:(offsets[u + 1] - 1)
            v = targets[idx]
            col = ecolors[idx]
            mult = mults[idx]
            for _ in 1:mult
                pos <= ne || return false
                eu, ev, ec = canon_edges[pos]
                (eu == u && ev == v && ec == col) || return false
                pos += 1
            end
        end
    end
    return pos == ne + 1
end

function _hash_colored_graph(g::ColoredGraph)::UInt64
    nv = num_vertices(g)
    ne = num_edges(g)
    h = UInt64(0xcbf29ce484222325)
    h = _fnv1a_mix(h, nv)
    h = _fnv1a_mix(h, ne)
    @inbounds for i in 1:nv
        h = _fnv1a_mix(h, g.colors[i])
    end
    @inbounds for u in 1:nv
        for idx in g.offsets[u]:(g.offsets[u + 1] - 1)
            v = g.targets[idx]
            col = g.edge_colors[idx]
            mult = g.multiplicities[idx]
            for _ in 1:mult
                h = _fnv1a_mix(h, u)
                h = _fnv1a_mix(h, v)
                h = _fnv1a_mix(h, col)
            end
        end
    end
    return h
end

function _record_builder!(acc::_ClusterAccumulator)::Nothing
    builder = acc.builder
    c = canonicalize!(acc.ws, builder)
    nv = length(builder.colors)
    ne = length(builder.sources)
    perm = canonical_permutation(c)

    canon_colors = acc.canon_colors
    resize!(canon_colors, nv)
    @inbounds for i in 1:nv
        canon_colors[i] = builder.colors[perm[i]]
    end

    canon_edges = acc.canon_edges
    resize!(canon_edges, ne)
    @inbounds for idx in 1:ne
        ru = canonical_rank(c, builder.sources[idx])
        rv = canonical_rank(c, builder.targets[idx])
        u, v = ru <= rv ? (ru, rv) : (rv, ru)
        canon_edges[idx] = (u, v, builder.edge_colors[idx])
    end
    if ne > 1
        if ne <= 32
            sort!(canon_edges; alg=Base.Sort.InsertionSort)
        else
            sort!(canon_edges; alg=QuickSort)
        end
    end

    h = UInt64(0xcbf29ce484222325)
    h = _fnv1a_mix(h, nv)
    h = _fnv1a_mix(h, ne)
    @inbounds for i in 1:nv
        h = _fnv1a_mix(h, canon_colors[i])
    end
    @inbounds for idx in 1:ne
        eu, ev, ec = canon_edges[idx]
        h = _fnv1a_mix(h, eu)
        h = _fnv1a_mix(h, ev)
        h = _fnv1a_mix(h, ec)
    end

    bucket = get(acc.buckets, h, nothing)
    if bucket !== nothing
        @inbounds for cid in bucket
            if _matches_canonical_graph(acc.graphs[cid], nv, ne, canon_colors, canon_edges)
                acc.counts[cid] += 1
                return nothing
            end
        end
        canon_g = canonical_form(builder, c)
        push!(acc.graphs, canon_g)
        push!(acc.counts, BigInt(1))
        push!(acc.aut_orders, group_order(c))
        push!(bucket, length(acc.graphs))
    else
        canon_g = canonical_form(builder, c)
        push!(acc.graphs, canon_g)
        push!(acc.counts, BigInt(1))
        push!(acc.aut_orders, group_order(c))
        acc.buckets[h] = Int[length(acc.graphs)]
    end
    return nothing
end

function _merge_accumulators!(dst::_ClusterAccumulator, src::_ClusterAccumulator)::Nothing
    for idx in eachindex(src.graphs)
        g = src.graphs[idx]
        cnt = src.counts[idx]
        aut = src.aut_orders[idx]
        h = _hash_colored_graph(g)
        bucket = get(dst.buckets, h, nothing)
        if bucket !== nothing
            found = false
            for cid in bucket
                if dst.graphs[cid] == g
                    dst.counts[cid] += cnt
                    found = true
                    break
                end
            end
            if !found
                push!(dst.graphs, g)
                push!(dst.counts, copy(cnt))
                push!(dst.aut_orders, aut)
                push!(bucket, length(dst.graphs))
            end
        else
            push!(dst.graphs, g)
            push!(dst.counts, copy(cnt))
            push!(dst.aut_orders, aut)
            dst.buckets[h] = Int[length(dst.graphs)]
        end
    end
    return nothing
end

function _finalize_clusters(acc::_ClusterAccumulator)::Vector{LatticeCluster}
    m = length(acc.graphs)
    clusters = Vector{LatticeCluster}(undef, m)
    ws = acc.ws
    @inbounds for i in 1:m
        g = acc.graphs[i]
        cg = canonical_form(g, canonicalize!(ws, g))
        clusters[i] = LatticeCluster(cg, acc.counts[i], acc.aut_orders[i])
    end
    sort!(clusters; by=c -> (num_vertices(c.graph), num_edges(c.graph), c.graph))
    return clusters
end

# --- Redelmeier site-mode enumeration ---

function _emit_site_cluster!(
    acc::_ClusterAccumulator,
    adj::_SiteHostAdj,
    selected::Vector{Int},
    local_id::Vector{Int},
)::Nothing
    builder = acc.builder
    empty!(builder)
    k = length(selected)
    colors = adj.colors
    @inbounds for i in 1:k
        push_vertex!(builder, colors[selected[i]])
    end
    nbr_offsets = adj.nbr_offsets
    nbrs = adj.nbrs
    pe_off = adj.pair_edge_offsets
    pe_col = adj.pair_edge_colors
    pe_mult = adj.pair_edge_mults
    lo_off = adj.loop_offsets
    lo_col = adj.loop_colors
    lo_mult = adj.loop_mults
    @inbounds for i in 1:k
        u = selected[i]
        for lidx in lo_off[u]:(lo_off[u + 1] - 1)
            col = lo_col[lidx]
            for _ in 1:lo_mult[lidx]
                push!(builder, (i, i, col))
            end
        end
        for nidx in nbr_offsets[u]:(nbr_offsets[u + 1] - 1)
            v = nbrs[nidx]
            j = local_id[v]
            j > i || continue
            for eidx in pe_off[nidx]:(pe_off[nidx + 1] - 1)
                col = pe_col[eidx]
                for _ in 1:pe_mult[eidx]
                    push!(builder, (i, j, col))
                end
            end
        end
    end
    _record_builder!(acc)
    return nothing
end

function _redelmeier_site_dfs!(
    acc::_ClusterAccumulator,
    adj::_SiteHostAdj,
    rank::Vector{Int},
    root_rank::Int,
    max_size::Int,
    selected::Vector{Int},
    local_id::Vector{Int},
    seen::Vector{Bool},
    untried::Vector{Int},
    popped::Vector{Int},
)::Nothing
    popped_mark = length(popped)
    nbr_offsets = adj.nbr_offsets
    nbrs = adj.nbrs
    @inbounds while !isempty(untried)
        v = pop!(untried)
        push!(popped, v)
        push!(selected, v)
        local_id[v] = length(selected)

        _emit_site_cluster!(acc, adj, selected, local_id)

        if length(selected) < max_size
            untried_mark = length(untried)
            for nidx in nbr_offsets[v]:(nbr_offsets[v + 1] - 1)
                w = nbrs[nidx]
                if rank[w] > root_rank && !seen[w]
                    seen[w] = true
                    push!(untried, w)
                end
            end
            _redelmeier_site_dfs!(
                acc,
                adj,
                rank,
                root_rank,
                max_size,
                selected,
                local_id,
                seen,
                untried,
                popped,
            )
            while length(untried) > untried_mark
                w = pop!(untried)
                seen[w] = false
            end
        end

        pop!(selected)
        local_id[v] = 0
    end
    @inbounds while length(popped) > popped_mark
        push!(untried, pop!(popped))
    end
    return nothing
end

struct _SiteWorkItem
    root_rank::Int
    selected::Vector{Int}
    seen_list::Vector{Int}
    untried::Vector{Int}
end

function _collect_site_work!(
    acc::_ClusterAccumulator,
    work::Vector{_SiteWorkItem},
    adj::_SiteHostAdj,
    rank::Vector{Int},
    root_rank::Int,
    split_depth::Int,
    selected::Vector{Int},
    local_id::Vector{Int},
    seen::Vector{Bool},
    untried::Vector{Int},
    popped::Vector{Int},
)::Nothing
    popped_mark = length(popped)
    nbr_offsets = adj.nbr_offsets
    nbrs = adj.nbrs
    @inbounds while !isempty(untried)
        v = pop!(untried)
        push!(popped, v)
        push!(selected, v)
        local_id[v] = length(selected)

        _emit_site_cluster!(acc, adj, selected, local_id)

        untried_mark = length(untried)
        for nidx in nbr_offsets[v]:(nbr_offsets[v + 1] - 1)
            w = nbrs[nidx]
            if rank[w] > root_rank && !seen[w]
                seen[w] = true
                push!(untried, w)
            end
        end

        if length(selected) == split_depth
            if !isempty(untried)
                seen_list = Int[]
                for idx in eachindex(seen)
                    seen[idx] && push!(seen_list, idx)
                end
                push!(
                    work, _SiteWorkItem(root_rank, copy(selected), seen_list, copy(untried))
                )
            end
        else
            _collect_site_work!(
                acc,
                work,
                adj,
                rank,
                root_rank,
                split_depth,
                selected,
                local_id,
                seen,
                untried,
                popped,
            )
        end

        while length(untried) > untried_mark
            w = pop!(untried)
            seen[w] = false
        end

        pop!(selected)
        local_id[v] = 0
    end
    @inbounds while length(popped) > popped_mark
        push!(untried, pop!(popped))
    end
    return nothing
end

function _run_site_worker(
    work::Vector{_SiteWorkItem},
    worker_id::Int,
    num_workers::Int,
    adj::_SiteHostAdj,
    rank::Vector{Int},
    max_size::Int,
)::_ClusterAccumulator
    acc = _ClusterAccumulator()
    n = length(adj.colors)
    selected = Int[]
    local_id = zeros(Int, n)
    seen = fill(false, n)
    untried = Int[]
    popped = Int[]
    for idx in worker_id:num_workers:length(work)
        item = work[idx]
        empty!(selected)
        append!(selected, item.selected)
        for i in eachindex(selected)
            local_id[selected[i]] = i
        end
        for v in item.seen_list
            seen[v] = true
        end
        empty!(untried)
        append!(untried, item.untried)
        empty!(popped)

        _redelmeier_site_dfs!(
            acc,
            adj,
            rank,
            item.root_rank,
            max_size,
            selected,
            local_id,
            seen,
            untried,
            popped,
        )

        for v in item.selected
            local_id[v] = 0
        end
        for v in item.seen_list
            seen[v] = false
        end
    end
    return acc
end

function _enumerate_site_clusters_serial(
    adj::_SiteHostAdj, max_size::Int, roots::Vector{Int}, rank::Vector{Int}
)::Vector{LatticeCluster}
    n = length(adj.colors)
    main_acc = _ClusterAccumulator()
    selected = Int[]
    local_id = zeros(Int, n)
    seen = fill(false, n)
    untried = Int[]
    popped = Int[]
    for root in roots
        root_rank = rank[root]
        empty!(selected)
        push!(selected, root)
        local_id[root] = 1
        seen[root] = true

        _emit_site_cluster!(main_acc, adj, selected, local_id)

        if max_size > 1
            empty!(untried)
            for nidx in adj.nbr_offsets[root]:(adj.nbr_offsets[root + 1] - 1)
                w = adj.nbrs[nidx]
                if rank[w] > root_rank
                    seen[w] = true
                    push!(untried, w)
                end
            end
            empty!(popped)
            _redelmeier_site_dfs!(
                main_acc,
                adj,
                rank,
                root_rank,
                max_size,
                selected,
                local_id,
                seen,
                untried,
                popped,
            )
            for w in untried
                seen[w] = false
            end
        end

        local_id[root] = 0
        seen[root] = false
    end
    return _finalize_clusters(main_acc)
end

function _enumerate_site_clusters_threaded(
    adj::_SiteHostAdj, max_size::Int, roots::Vector{Int}, rank::Vector{Int}
)::Vector{LatticeCluster}
    n = length(adj.colors)
    main_acc = _ClusterAccumulator()
    selected = Int[]
    local_id = zeros(Int, n)
    seen = fill(false, n)
    untried = Int[]
    popped = Int[]
    split_depth = min(2, max_size - 1)
    work = _SiteWorkItem[]
    for root in roots
        root_rank = rank[root]
        empty!(selected)
        push!(selected, root)
        local_id[root] = 1
        seen[root] = true

        _emit_site_cluster!(main_acc, adj, selected, local_id)

        empty!(untried)
        for nidx in adj.nbr_offsets[root]:(adj.nbr_offsets[root + 1] - 1)
            w = adj.nbrs[nidx]
            if rank[w] > root_rank
                seen[w] = true
                push!(untried, w)
            end
        end
        empty!(popped)
        _collect_site_work!(
            main_acc,
            work,
            adj,
            rank,
            root_rank,
            split_depth,
            selected,
            local_id,
            seen,
            untried,
            popped,
        )
        for w in untried
            seen[w] = false
        end
        local_id[root] = 0
        seen[root] = false
    end

    if !isempty(work)
        num_workers = min(Threads.nthreads(), length(work))
        tasks = Vector{Task}(undef, num_workers)
        for wid in 1:num_workers
            tasks[wid] = Threads.@spawn _run_site_worker(
                work, wid, num_workers, adj, rank, max_size
            )
        end
        for wid in 1:num_workers
            worker_acc = fetch(tasks[wid])::_ClusterAccumulator
            _merge_accumulators!(main_acc, worker_acc)
        end
    end
    return _finalize_clusters(main_acc)
end

Base.@constprop :aggressive function _enumerate_site_clusters(
    host::ColoredGraph, max_size::Int, roots::Vector{Int}, rank::Vector{Int}, threads::Bool
)::Vector{LatticeCluster}
    max_size == 0 && return LatticeCluster[]
    adj = _build_site_host_adj(host)
    if threads && Threads.nthreads() > 1 && max_size >= 3
        return _enumerate_site_clusters_threaded(adj, max_size, roots, rank)
    end
    return _enumerate_site_clusters_serial(adj, max_size, roots, rank)
end

# --- Redelmeier bond-mode enumeration ---

function _emit_bond_cluster!(
    acc::_ClusterAccumulator,
    adj::_BondHostAdj,
    cluster_verts::Vector{Int},
    included_edges::Vector{Int},
    local_id::Vector{Int},
)::Nothing
    builder = acc.builder
    empty!(builder)
    colors = adj.colors
    @inbounds for v in cluster_verts
        push_vertex!(builder, colors[v])
    end
    edge_u = adj.edge_u
    edge_v = adj.edge_v
    edge_c = adj.edge_c
    @inbounds for eid in included_edges
        push!(builder, (local_id[edge_u[eid]], local_id[edge_v[eid]], edge_c[eid]))
    end
    _record_builder!(acc)
    return nothing
end

function _redelmeier_bond_dfs!(
    acc::_ClusterAccumulator,
    adj::_BondHostAdj,
    rank::Vector{Int},
    root_rank::Int,
    max_size::Int,
    cluster_verts::Vector{Int},
    included_edges::Vector{Int},
    local_id::Vector{Int},
    edge_seen::Vector{Bool},
    untried::Vector{Int},
    popped::Vector{Int},
)::Nothing
    popped_mark = length(popped)
    edge_u = adj.edge_u
    edge_v = adj.edge_v
    inc_offsets = adj.inc_offsets
    inc_edges = adj.inc_edges
    @inbounds while !isempty(untried)
        eid = pop!(untried)
        push!(popped, eid)
        push!(included_edges, eid)

        u = edge_u[eid]
        v = edge_v[eid]
        added_vert = 0
        if local_id[u] == 0
            push!(cluster_verts, u)
            local_id[u] = length(cluster_verts)
            added_vert = u
        elseif local_id[v] == 0
            push!(cluster_verts, v)
            local_id[v] = length(cluster_verts)
            added_vert = v
        end

        _emit_bond_cluster!(acc, adj, cluster_verts, included_edges, local_id)

        if length(included_edges) < max_size
            untried_mark = length(untried)
            if added_vert != 0
                for idx in inc_offsets[added_vert]:(inc_offsets[added_vert + 1] - 1)
                    eid2 = inc_edges[idx]
                    edge_seen[eid2] && continue
                    if rank[edge_u[eid2]] >= root_rank && rank[edge_v[eid2]] >= root_rank
                        edge_seen[eid2] = true
                        push!(untried, eid2)
                    end
                end
            end
            _redelmeier_bond_dfs!(
                acc,
                adj,
                rank,
                root_rank,
                max_size,
                cluster_verts,
                included_edges,
                local_id,
                edge_seen,
                untried,
                popped,
            )
            while length(untried) > untried_mark
                eid2 = pop!(untried)
                edge_seen[eid2] = false
            end
        end

        if added_vert != 0
            pop!(cluster_verts)
            local_id[added_vert] = 0
        end
        pop!(included_edges)
    end
    @inbounds while length(popped) > popped_mark
        push!(untried, pop!(popped))
    end
    return nothing
end

struct _BondWorkItem
    root_rank::Int
    cluster_verts::Vector{Int}
    included_edges::Vector{Int}
    edge_seen_list::Vector{Int}
    untried::Vector{Int}
end

function _collect_bond_work!(
    acc::_ClusterAccumulator,
    work::Vector{_BondWorkItem},
    adj::_BondHostAdj,
    rank::Vector{Int},
    root_rank::Int,
    split_depth::Int,
    cluster_verts::Vector{Int},
    included_edges::Vector{Int},
    local_id::Vector{Int},
    edge_seen::Vector{Bool},
    untried::Vector{Int},
    popped::Vector{Int},
)::Nothing
    popped_mark = length(popped)
    edge_u = adj.edge_u
    edge_v = adj.edge_v
    inc_offsets = adj.inc_offsets
    inc_edges = adj.inc_edges
    @inbounds while !isempty(untried)
        eid = pop!(untried)
        push!(popped, eid)
        push!(included_edges, eid)

        u = edge_u[eid]
        v = edge_v[eid]
        added_vert = 0
        if local_id[u] == 0
            push!(cluster_verts, u)
            local_id[u] = length(cluster_verts)
            added_vert = u
        elseif local_id[v] == 0
            push!(cluster_verts, v)
            local_id[v] = length(cluster_verts)
            added_vert = v
        end

        _emit_bond_cluster!(acc, adj, cluster_verts, included_edges, local_id)

        untried_mark = length(untried)
        if added_vert != 0
            for idx in inc_offsets[added_vert]:(inc_offsets[added_vert + 1] - 1)
                eid2 = inc_edges[idx]
                edge_seen[eid2] && continue
                if rank[edge_u[eid2]] >= root_rank && rank[edge_v[eid2]] >= root_rank
                    edge_seen[eid2] = true
                    push!(untried, eid2)
                end
            end
        end

        if length(included_edges) == split_depth
            if !isempty(untried)
                seen_list = Int[]
                for idx in eachindex(edge_seen)
                    edge_seen[idx] && push!(seen_list, idx)
                end
                push!(
                    work,
                    _BondWorkItem(
                        root_rank,
                        copy(cluster_verts),
                        copy(included_edges),
                        seen_list,
                        copy(untried),
                    ),
                )
            end
        else
            _collect_bond_work!(
                acc,
                work,
                adj,
                rank,
                root_rank,
                split_depth,
                cluster_verts,
                included_edges,
                local_id,
                edge_seen,
                untried,
                popped,
            )
        end

        while length(untried) > untried_mark
            eid2 = pop!(untried)
            edge_seen[eid2] = false
        end

        if added_vert != 0
            pop!(cluster_verts)
            local_id[added_vert] = 0
        end
        pop!(included_edges)
    end
    @inbounds while length(popped) > popped_mark
        push!(untried, pop!(popped))
    end
    return nothing
end

function _run_bond_worker(
    work::Vector{_BondWorkItem},
    worker_id::Int,
    num_workers::Int,
    adj::_BondHostAdj,
    rank::Vector{Int},
    max_size::Int,
)::_ClusterAccumulator
    acc = _ClusterAccumulator()
    n = length(adj.colors)
    m = length(adj.edge_u)
    cluster_verts = Int[]
    included_edges = Int[]
    local_id = zeros(Int, n)
    edge_seen = fill(false, m)
    untried = Int[]
    popped = Int[]
    for idx in worker_id:num_workers:length(work)
        item = work[idx]
        empty!(cluster_verts)
        append!(cluster_verts, item.cluster_verts)
        for i in eachindex(cluster_verts)
            local_id[cluster_verts[i]] = i
        end
        empty!(included_edges)
        append!(included_edges, item.included_edges)
        for eid in item.edge_seen_list
            edge_seen[eid] = true
        end
        empty!(untried)
        append!(untried, item.untried)
        empty!(popped)

        _redelmeier_bond_dfs!(
            acc,
            adj,
            rank,
            item.root_rank,
            max_size,
            cluster_verts,
            included_edges,
            local_id,
            edge_seen,
            untried,
            popped,
        )

        for v in item.cluster_verts
            local_id[v] = 0
        end
        for eid in item.edge_seen_list
            edge_seen[eid] = false
        end
    end
    return acc
end

function _enumerate_bond_clusters_serial(
    adj::_BondHostAdj, max_size::Int, roots::Vector{Int}, rank::Vector{Int}
)::Vector{LatticeCluster}
    n = length(adj.colors)
    m = length(adj.edge_u)
    main_acc = _ClusterAccumulator()
    cluster_verts = Int[]
    included_edges = Int[]
    local_id = zeros(Int, n)
    edge_seen = fill(false, m)
    untried = Int[]
    popped = Int[]
    for root in roots
        root_rank = rank[root]
        empty!(cluster_verts)
        push!(cluster_verts, root)
        local_id[root] = 1
        empty!(included_edges)

        _emit_bond_cluster!(main_acc, adj, cluster_verts, included_edges, local_id)

        if max_size > 0
            empty!(untried)
            for idx in adj.inc_offsets[root]:(adj.inc_offsets[root + 1] - 1)
                eid = adj.inc_edges[idx]
                if !edge_seen[eid] &&
                    rank[adj.edge_u[eid]] >= root_rank &&
                    rank[adj.edge_v[eid]] >= root_rank
                    edge_seen[eid] = true
                    push!(untried, eid)
                end
            end
            empty!(popped)
            _redelmeier_bond_dfs!(
                main_acc,
                adj,
                rank,
                root_rank,
                max_size,
                cluster_verts,
                included_edges,
                local_id,
                edge_seen,
                untried,
                popped,
            )
            for eid in untried
                edge_seen[eid] = false
            end
        end

        local_id[root] = 0
    end
    return _finalize_clusters(main_acc)
end

function _enumerate_bond_clusters_threaded(
    adj::_BondHostAdj, max_size::Int, roots::Vector{Int}, rank::Vector{Int}
)::Vector{LatticeCluster}
    n = length(adj.colors)
    m = length(adj.edge_u)
    main_acc = _ClusterAccumulator()
    cluster_verts = Int[]
    included_edges = Int[]
    local_id = zeros(Int, n)
    edge_seen = fill(false, m)
    untried = Int[]
    popped = Int[]
    split_depth = min(2, max_size - 1)
    work = _BondWorkItem[]
    for root in roots
        root_rank = rank[root]
        empty!(cluster_verts)
        push!(cluster_verts, root)
        local_id[root] = 1
        empty!(included_edges)

        _emit_bond_cluster!(main_acc, adj, cluster_verts, included_edges, local_id)

        empty!(untried)
        for idx in adj.inc_offsets[root]:(adj.inc_offsets[root + 1] - 1)
            eid = adj.inc_edges[idx]
            if !edge_seen[eid] &&
                rank[adj.edge_u[eid]] >= root_rank &&
                rank[adj.edge_v[eid]] >= root_rank
                edge_seen[eid] = true
                push!(untried, eid)
            end
        end
        empty!(popped)
        _collect_bond_work!(
            main_acc,
            work,
            adj,
            rank,
            root_rank,
            split_depth,
            cluster_verts,
            included_edges,
            local_id,
            edge_seen,
            untried,
            popped,
        )
        for eid in untried
            edge_seen[eid] = false
        end
        local_id[root] = 0
    end

    if !isempty(work)
        num_workers = min(Threads.nthreads(), length(work))
        tasks = Vector{Task}(undef, num_workers)
        for wid in 1:num_workers
            tasks[wid] = Threads.@spawn _run_bond_worker(
                work, wid, num_workers, adj, rank, max_size
            )
        end
        for wid in 1:num_workers
            worker_acc = fetch(tasks[wid])::_ClusterAccumulator
            _merge_accumulators!(main_acc, worker_acc)
        end
    end
    return _finalize_clusters(main_acc)
end

Base.@constprop :aggressive function _enumerate_bond_clusters(
    host::ColoredGraph, max_size::Int, roots::Vector{Int}, rank::Vector{Int}, threads::Bool
)::Vector{LatticeCluster}
    adj = _build_bond_host_adj(host)
    if threads && Threads.nthreads() > 1 && max_size >= 3
        return _enumerate_bond_clusters_threaded(adj, max_size, roots, rank)
    end
    return _enumerate_bond_clusters_serial(adj, max_size, roots, rank)
end

# --- Public enumeration entry points ---

function _validate_cluster_enumeration_args(
    n::Int,
    max_size::Int,
    roots::AbstractVector{<:Integer},
    mode::Symbol,
    vertex_order::AbstractVector{<:Integer},
)::Tuple{Vector{Int},Vector{Int}}
    (mode === :site || mode === :bond) ||
        throw(ArgumentError("mode must be :site or :bond."))
    max_size >= 0 || throw(ArgumentError("max_size must be non-negative; got $max_size."))
    length(vertex_order) == n || throw(
        ArgumentError("vertex_order must have length $n; got $(length(vertex_order)).")
    )
    rank = zeros(Int, n)
    for (pos, v_raw) in enumerate(vertex_order)
        v = Int(v_raw)
        (1 <= v <= n && rank[v] == 0) ||
            throw(ArgumentError("vertex_order must be a permutation of 1:$n."))
        rank[v] = pos
    end
    root_vec = Vector{Int}(undef, length(roots))
    seen_roots = fill(false, n)
    for (idx, r_raw) in enumerate(roots)
        r = Int(r_raw)
        1 <= r <= n || throw(ArgumentError("Root vertex $r is outside 1:$n."))
        seen_roots[r] && throw(ArgumentError("roots must not contain duplicate vertex $r."))
        seen_roots[r] = true
        root_vec[idx] = r
    end
    return root_vec, rank
end

"""
    enumerate_clusters(lat::PeriodicLattice, max_size::Int; mode=:site, threads=false) -> Vector{LatticeCluster}
    enumerate_clusters(host::ColoredGraph, max_size::Int; roots, mode=:site, vertex_order=1:num_vertices(host), threads=false) -> Vector{LatticeCluster}

Enumerate all topological isomorphism classes of connected clusters up to `max_size` using
Redelmeier's algorithm, deduplicated on the fly into [`LatticeCluster`](@ref) entries sorted by
`(num_vertices, num_edges, graph)`.

- In `:site` mode, enumerates connected vertex-induced clusters with `1:max_size` vertices.
- In `:bond` mode, enumerates connected edge-induced clusters with `0:max_size` edges (including
  the 0-edge single-site clusters needed for bond-mode poset Mobius inversion).
- For a [`PeriodicLattice`](@ref), `lattice_constant` is the exact number of translational
  equivalence classes of embeddings per unit cell (divide by `lat.num_sublattices` for embeddings
  per site).
- When `threads=true`, expands top-level Redelmeier subtrees across Julia threads with task-local
  workspaces and merges deterministically.

# Examples
```jldoctest
julia> clusters = enumerate_clusters(square_lattice(), 4);

julia> sum(c.lattice_constant for c in clusters if num_vertices(c.graph) == 4)
19
```
"""
Base.@constprop :aggressive function enumerate_clusters(
    host::ColoredGraph,
    max_size::Int;
    roots::AbstractVector{<:Integer},
    mode::Symbol=:site,
    vertex_order::AbstractVector{<:Integer}=1:num_vertices(host),
    threads::Bool=false,
)::Vector{LatticeCluster}
    root_vec, rank = _validate_cluster_enumeration_args(
        num_vertices(host), max_size, roots, mode, vertex_order
    )
    if mode === :site
        return _enumerate_site_clusters(host, max_size, root_vec, rank, threads)
    else
        return _enumerate_bond_clusters(host, max_size, root_vec, rank, threads)
    end
end

Base.@constprop :aggressive function enumerate_clusters(
    lat::PeriodicLattice{D}, max_size::Int; mode::Symbol=:site, threads::Bool=false
)::Vector{LatticeCluster} where {D}
    (mode === :site || mode === :bond) ||
        throw(ArgumentError("mode must be :site or :bond."))
    max_size >= 0 || throw(ArgumentError("max_size must be non-negative; got $max_size."))
    mode === :site && max_size == 0 && return LatticeCluster[]
    radius = mode === :site ? max(max_size - 1, 0) : max_size
    host, roots = build_lattice_ball(lat, radius)
    return enumerate_clusters(host, max_size; roots=roots, mode=mode, threads=threads)
end

# --- Physics pruning, irreducibility predicates and partial-state bounds ---

"""
    ParticleIrreducibility

Topological particle-irreducibility requirement for [`GraphConstraints`](@ref):
`AnyReducibility`, `OnePI` (1-particle irreducible), or `TwoPI` (2-particle irreducible).
"""
@enum ParticleIrreducibility AnyReducibility OnePI TwoPI

"""
    GraphConstraints(;
        connectivity=Connected,
        max_multiplicity=typemax(Int),
        allow_loops=true,
        tadpole_free=false,
        irreducibility=AnyReducibility,
        min_girth=0,
        max_degree=typemax(Int),
    )

Structural and physics constraints checked by [`satisfies_constraints`](@ref).

- `connectivity`: `Connected` or `AnyConnectivity`.
- `max_multiplicity`: maximum multiplicity allowed on any distinct edge entry.
- `allow_loops`: whether self-loops are permitted.
- `tadpole_free`: whether to forbid self-loops and bridges isolating a purely internal component.
- `irreducibility`: `AnyReducibility`, `OnePI`, or `TwoPI`.
- `min_girth`: minimum undirected cycle length (`0` disables the girth check).
- `max_degree`: maximum total vertex degree (`typemax(Int)` disables the degree bound).
"""
struct GraphConstraints
    connectivity::Connectivity
    max_multiplicity::Int
    allow_loops::Bool
    tadpole_free::Bool
    irreducibility::ParticleIrreducibility
    min_girth::Int
    max_degree::Int

    function GraphConstraints(
        connectivity::Connectivity,
        max_multiplicity::Int,
        allow_loops::Bool,
        tadpole_free::Bool,
        irreducibility::ParticleIrreducibility,
        min_girth::Int,
        max_degree::Int,
    )
        max_multiplicity >= 0 ||
            throw(ArgumentError("max_multiplicity must be non-negative."))
        min_girth >= 0 || throw(ArgumentError("min_girth must be non-negative."))
        max_degree >= 0 || throw(ArgumentError("max_degree must be non-negative."))
        return new(
            connectivity,
            max_multiplicity,
            allow_loops,
            tadpole_free,
            irreducibility,
            min_girth,
            max_degree,
        )
    end
end

function GraphConstraints(;
    connectivity::Connectivity=Connected,
    max_multiplicity::Integer=typemax(Int),
    allow_loops::Bool=true,
    tadpole_free::Bool=false,
    irreducibility::ParticleIrreducibility=AnyReducibility,
    min_girth::Integer=0,
    max_degree::Integer=typemax(Int),
)
    return GraphConstraints(
        connectivity,
        Int(max_multiplicity),
        allow_loops,
        tadpole_free,
        irreducibility,
        Int(min_girth),
        Int(max_degree),
    )
end

"""
    PruningScratch()

Reusable storage for linear-time irreducibility and constraint checks
([`is_tadpole_free`](@ref), [`is_1pi`](@ref), [`is_2pi`](@ref),
[`satisfies_constraints`](@ref)). After warmup on graphs of a given size, repeated calls allocate
nothing. A `PruningScratch` belongs to one task.
"""
mutable struct PruningScratch
    is_ext::Vector{Bool}
    is_attached::Vector{Bool}
    is_open::Vector{Bool}
    vmap::Vector{Int}
    deg::Vector{Int}
    nonloop_deg::Vector{Int}
    head::Vector{Int}
    cursor::Vector{Int}
    adj_to::Vector{Int}
    adj_mult::Vector{Int}
    adj_eid::Vector{Int}
    disc::Vector{Int}
    finish::Vector{Int}
    low::Vector{Int}
    parent::Vector{Int}
    parent_eid::Vector{Int}
    order::Vector{Int}
    stack::Vector{Int}
    sub_ext::Vector{Int}
    cover_count::Vector{Int}
    xor1::Vector{UInt64}
    xor2::Vector{UInt64}
    ht_keys::Vector{Int}
    comp::Vector{Int}
    block_deg::Vector{Int}
    block_rem::Vector{Int}
    visited::Vector{Bool}
    dist::Vector{Int}
end

function PruningScratch()
    return PruningScratch(
        Bool[],
        Bool[],
        Bool[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        UInt64[],
        UInt64[],
        Int[],
        Int[],
        Int[],
        Int[],
        Bool[],
        Int[],
    )
end

function _mark_externals!(
    scratch::PruningScratch, n::Int, external_vertices::AbstractVector{<:Integer}
)::Nothing
    is_ext = scratch.is_ext
    resize!(is_ext, n)
    fill!(is_ext, false)
    @inbounds for raw_v in external_vertices
        v = Int(raw_v)
        1 <= v <= n || throw(ArgumentError("External vertex $v is outside 1:$n."))
        is_ext[v] = true
    end
    return nothing
end

function _compute_degrees!(scratch::PruningScratch, g::ColoredMultigraph)::Nothing
    n = num_vertices(g)
    deg = scratch.deg
    resize!(deg, n)
    fill!(deg, 0)
    offsets = g.offsets
    targets = g.targets
    mults = g.multiplicities
    @inbounds for u in 1:n
        for idx in offsets[u]:(offsets[u + 1] - 1)
            v = targets[idx]
            m = mults[idx]
            deg[u] += m
            deg[v] += m
        end
    end
    return nothing
end

# Builds undirected non-loop CSR adjacency over mapped vertices `1:m` (skipping vertices with
# `vmap[v] == 0` and edges whose mapped endpoints coincide). Returns the number of distinct edge ids.
function _build_mapped_undirected_csr!(
    scratch::PruningScratch, g::ColoredMultigraph, m::Int
)::Int
    n = num_vertices(g)
    vmap = scratch.vmap
    head = scratch.head
    resize!(head, m + 1)
    fill!(head, 0)
    offsets = g.offsets
    targets = g.targets
    mults = g.multiplicities
    @inbounds for u in 1:n
        u2 = vmap[u]
        u2 == 0 && continue
        for idx in offsets[u]:(offsets[u + 1] - 1)
            v2 = vmap[targets[idx]]
            (v2 == 0 || u2 == v2) && continue
            head[u2 + 1] += 1
            head[v2 + 1] += 1
        end
    end
    @inbounds head[1] = 1
    @inbounds for v in 1:m
        head[v + 1] += head[v]
    end
    total_half = @inbounds head[m + 1] - 1
    adj_to = scratch.adj_to
    adj_mult = scratch.adj_mult
    adj_eid = scratch.adj_eid
    cursor = scratch.cursor
    resize!(adj_to, total_half)
    resize!(adj_mult, total_half)
    resize!(adj_eid, total_half)
    resize!(cursor, m)
    @inbounds for v in 1:m
        cursor[v] = head[v]
    end
    eid = 0
    @inbounds for u in 1:n
        u2 = vmap[u]
        u2 == 0 && continue
        for idx in offsets[u]:(offsets[u + 1] - 1)
            v2 = vmap[targets[idx]]
            (v2 == 0 || u2 == v2) && continue
            eid += 1
            mult = mults[idx]
            pu = cursor[u2]
            adj_to[pu] = v2
            adj_mult[pu] = mult
            adj_eid[pu] = eid
            cursor[u2] = pu + 1
            pv = cursor[v2]
            adj_to[pv] = u2
            adj_mult[pv] = mult
            adj_eid[pv] = eid
            cursor[v2] = pv + 1
        end
    end
    return eid
end

function _is_weakly_connected!(scratch::PruningScratch, g::ColoredMultigraph)::Bool
    n = num_vertices(g)
    n <= 1 && return true
    vmap = scratch.vmap
    resize!(vmap, n)
    @inbounds for v in 1:n
        vmap[v] = v
    end
    _build_mapped_undirected_csr!(scratch, g, n)
    visited = scratch.visited
    stack = scratch.stack
    head = scratch.head
    adj_to = scratch.adj_to
    resize!(visited, n)
    fill!(visited, false)
    resize!(stack, n)
    @inbounds visited[1] = true
    @inbounds stack[1] = 1
    top = 1
    seen = 1
    @inbounds while top > 0
        u = stack[top]
        top -= 1
        for idx in head[u]:(head[u + 1] - 1)
            v = adj_to[idx]
            if !visited[v]
                visited[v] = true
                seen += 1
                top += 1
                stack[top] = v
            end
        end
    end
    return seen == n
end

# Runs iterative DFS over the undirected CSR graph on `1:m`, populating `disc`, `finish`, `low`,
# `parent`, `parent_eid`, `order`, `cover_count`, `xor1`, `xor2`. If `all_components` is true,
# visits every component; otherwise visits only the component of vertex 1. Returns visited count.
function _dfs_cover_analysis!(
    scratch::PruningScratch, m::Int; all_components::Bool=false
)::Int
    disc = scratch.disc
    finish = scratch.finish
    low = scratch.low
    parent = scratch.parent
    parent_eid = scratch.parent_eid
    order = scratch.order
    stack = scratch.stack
    cursor = scratch.cursor
    cover_count = scratch.cover_count
    xor1 = scratch.xor1
    xor2 = scratch.xor2
    head = scratch.head
    adj_to = scratch.adj_to
    adj_mult = scratch.adj_mult
    adj_eid = scratch.adj_eid

    resize!(disc, m)
    resize!(finish, m)
    resize!(low, m)
    resize!(parent, m)
    resize!(parent_eid, m)
    resize!(order, m)
    resize!(stack, m)
    resize!(cursor, m)
    resize!(cover_count, m)
    resize!(xor1, m)
    resize!(xor2, m)

    fill!(disc, 0)
    fill!(finish, 0)
    fill!(low, 0)
    fill!(parent, 0)
    fill!(parent_eid, 0)
    fill!(cover_count, 0)
    fill!(xor1, UInt64(0))
    fill!(xor2, UInt64(0))
    @inbounds for v in 1:m
        cursor[v] = head[v]
    end

    timer = 0
    order_len = 0
    last_root = all_components ? m : 1
    @inbounds for root in 1:last_root
        disc[root] == 0 || continue
        timer += 1
        disc[root] = timer
        low[root] = timer
        order_len += 1
        order[order_len] = root
        stack[1] = root
        top = 1
        while top > 0
            u = stack[top]
            if cursor[u] < head[u + 1]
                idx = cursor[u]
                cursor[u] = idx + 1
                v = adj_to[idx]
                mult = adj_mult[idx]
                eid = adj_eid[idx]
                if disc[v] == 0
                    parent[v] = u
                    parent_eid[v] = eid
                    timer += 1
                    disc[v] = timer
                    low[v] = timer
                    order_len += 1
                    order[order_len] = v
                    if mult > 1
                        extra = min(mult - 1, 2)
                        cover_count[v] += extra
                        cover_count[u] -= extra
                        disc[u] < low[v] && (low[v] = disc[u])
                        for copy_idx in 1:extra
                            h1 = _splitmix64(
                                UInt64(eid) * 0x517cc1b727220a95 + UInt64(copy_idx)
                            )
                            h2 = _splitmix64(h1 ⊻ 0x94d049bb133111eb)
                            xor1[v] ⊻= h1
                            xor1[u] ⊻= h1
                            xor2[v] ⊻= h2
                            xor2[u] ⊻= h2
                        end
                    end
                    top += 1
                    stack[top] = v
                elseif eid == parent_eid[u]
                    continue
                elseif disc[v] < disc[u]
                    m_eff = min(mult, 3)
                    cover_count[u] += m_eff
                    cover_count[v] -= m_eff
                    disc[v] < low[u] && (low[u] = disc[v])
                    for copy_idx in 1:m_eff
                        h1 = _splitmix64(
                            UInt64(eid) * 0x517cc1b727220a95 + UInt64(copy_idx)
                        )
                        h2 = _splitmix64(h1 ⊻ 0x94d049bb133111eb)
                        xor1[u] ⊻= h1
                        xor1[v] ⊻= h1
                        xor2[u] ⊻= h2
                        xor2[v] ⊻= h2
                    end
                end
            else
                finish[u] = timer
                top -= 1
                p = parent[u]
                if p != 0
                    low[u] < low[p] && (low[p] = low[u])
                    cover_count[p] += cover_count[u]
                    xor1[p] ⊻= xor1[u]
                    xor2[p] ⊻= xor2[u]
                end
            end
        end
    end
    return order_len
end

function _is_connected_skipping_two!(
    scratch::PruningScratch, m::Int, skip_eid1::Int, skip_eid2::Int
)::Bool
    visited = scratch.visited
    stack = scratch.stack
    head = scratch.head
    adj_to = scratch.adj_to
    adj_mult = scratch.adj_mult
    adj_eid = scratch.adj_eid
    resize!(visited, m)
    fill!(visited, false)
    resize!(stack, m)
    @inbounds visited[1] = true
    @inbounds stack[1] = 1
    top = 1
    seen = 1
    @inbounds while top > 0
        u = stack[top]
        top -= 1
        for idx in head[u]:(head[u + 1] - 1)
            eid = adj_eid[idx]
            if (eid == skip_eid1 || eid == skip_eid2) && adj_mult[idx] == 1
                continue
            end
            v = adj_to[idx]
            if !visited[v]
                visited[v] = true
                seen += 1
                top += 1
                stack[top] = v
            end
        end
    end
    return seen == m
end

# Exact O(V + E) 3-edge-connectivity check on the undirected CSR graph in `scratch` over `1:m`.
function _is_3_edge_connected!(scratch::PruningScratch, m::Int)::Bool
    m <= 1 && return true
    visited_count = _dfs_cover_analysis!(scratch, m; all_components=false)
    visited_count == m || return false

    order = scratch.order
    disc = scratch.disc
    finish = scratch.finish
    parent = scratch.parent
    parent_eid = scratch.parent_eid
    cover_count = scratch.cover_count
    xor1 = scratch.xor1
    xor2 = scratch.xor2

    # Check bridges (cover_count == 0) and Type-1 2-edge cuts (cover_count == 1).
    @inbounds for idx in 2:m
        v = order[idx]
        cover_count[v] <= 1 && return false
    end

    # Check Type-2 2-edge cuts (two tree edges with identical covering back-edge sets).
    cap = 4
    while cap < 2 * m
        cap <<= 1
    end
    ht_keys = scratch.ht_keys
    resize!(ht_keys, cap)
    fill!(ht_keys, 0)
    mask = cap - 1

    @inbounds for idx in 2:m
        v = order[idx]
        cv = cover_count[v]
        x1 = xor1[v]
        x2 = xor2[v]
        slot = Int((x1 ⊻ x2 ⊻ UInt64(cv)) & UInt64(mask)) + 1
        while true
            u = ht_keys[slot]
            if u == 0
                ht_keys[slot] = v
                break
            end
            if cover_count[u] == cv && xor1[u] == x1 && xor2[u] == x2
                if disc[v] <= finish[u]
                    if !_is_connected_skipping_two!(
                        scratch, m, parent_eid[u], parent_eid[v]
                    )
                        return false
                    end
                end
            end
            slot = (slot & mask) + 1
        end
    end
    return true
end

# Populates `vmap[1:n]` for the amputated internal subgraph (stripping degree-1 external vertices)
# and `is_attached[1:n]` marking internal vertices attached to an external leg (or non-degree-1
# external vertices). Returns the number of internal vertices `m`.
function _prepare_internal_vertices!(
    scratch::PruningScratch,
    g::ColoredMultigraph,
    external_vertices::AbstractVector{<:Integer},
)::Int
    n = num_vertices(g)
    _mark_externals!(scratch, n, external_vertices)
    _compute_degrees!(scratch, g)
    is_ext = scratch.is_ext
    deg = scratch.deg
    is_attached = scratch.is_attached
    vmap = scratch.vmap
    resize!(is_attached, n)
    fill!(is_attached, false)
    resize!(vmap, n)

    # First identify which vertices are amputated degree-1 external stubs.
    @inbounds for v in 1:n
        if is_ext[v] && deg[v] == 1
            vmap[v] = 0
        else
            vmap[v] = 1
            is_ext[v] && (is_attached[v] = true)
        end
    end

    # Mark internal neighbors of amputated degree-1 external stubs.
    offsets = g.offsets
    targets = g.targets
    @inbounds for u in 1:n
        for idx in offsets[u]:(offsets[u + 1] - 1)
            v = targets[idx]
            if vmap[u] == 0 && vmap[v] != 0
                is_attached[v] = true
            elseif vmap[v] == 0 && vmap[u] != 0
                is_attached[u] = true
            end
        end
    end

    # Assign dense indices `1:m` to remaining internal vertices.
    m = 0
    @inbounds for v in 1:n
        if vmap[v] != 0
            m += 1
            vmap[v] = m
        end
    end
    return m
end

function _has_self_loop(g::ColoredMultigraph)::Bool
    n = num_vertices(g)
    offsets = g.offsets
    targets = g.targets
    @inbounds for u in 1:n
        for idx in offsets[u]:(offsets[u + 1] - 1)
            targets[idx] == u && return true
        end
    end
    return false
end

"""
    is_tadpole_free(g::ColoredMultigraph; external_vertices=Int[]) -> Bool
    is_tadpole_free(scratch::PruningScratch, g::ColoredMultigraph; external_vertices=Int[]) -> Bool

Return whether `g` is free of tadpoles: it contains no self-loops and no internal bridge isolating a
purely internal component with no attachment to `external_vertices`.

For vacuum diagrams (`isempty(external_vertices)`), every bridge isolates purely internal
components, so `is_tadpole_free` forbids both self-loops and bridges. Runs in `O(V + E)` time.
"""
function is_tadpole_free(
    scratch::PruningScratch,
    g::ColoredMultigraph;
    external_vertices::AbstractVector{<:Integer}=1:0,
)::Bool
    _has_self_loop(g) && return false
    n = num_vertices(g)
    n <= 1 && return true
    m = _prepare_internal_vertices!(scratch, g, external_vertices)
    m <= 1 && return true
    _build_mapped_undirected_csr!(scratch, g, m)
    _dfs_cover_analysis!(scratch, m; all_components=true)

    vmap = scratch.vmap
    is_attached = scratch.is_attached
    sub_ext = scratch.sub_ext
    resize!(sub_ext, m)
    fill!(sub_ext, 0)
    @inbounds for v in 1:n
        mv = vmap[v]
        if mv != 0 && is_attached[v]
            sub_ext[mv] = 1
        end
    end

    order = scratch.order
    parent = scratch.parent
    cover_count = scratch.cover_count
    comp = scratch.comp
    resize!(comp, m)

    # Propagate subtree external counts bottom-up and record component roots.
    @inbounds for idx in m:-1:1
        u = order[idx]
        p = parent[u]
        if p != 0
            sub_ext[p] += sub_ext[u]
        end
    end
    @inbounds for idx in 1:m
        u = order[idx]
        p = parent[u]
        comp[u] = p == 0 ? u : comp[p]
    end
    @inbounds for idx in 1:m
        u = order[idx]
        parent[u] == 0 && continue
        if cover_count[u] == 0
            total_ext = sub_ext[comp[u]]
            if sub_ext[u] == 0 || sub_ext[u] == total_ext
                return false
            end
        end
    end
    return true
end

function is_tadpole_free(
    g::ColoredMultigraph; external_vertices::AbstractVector{<:Integer}=1:0
)::Bool
    return is_tadpole_free(PruningScratch(), g; external_vertices)
end

"""
    is_1pi(g::ColoredMultigraph; external_vertices=Int[]) -> Bool
    is_1pi(scratch::PruningScratch, g::ColoredMultigraph; external_vertices=Int[]) -> Bool

Return whether `g` is 1-particle irreducible (1PI): `g` is weakly connected and its amputated
internal subgraph has no bridge. Runs in `O(V + E)` time.
"""
function is_1pi(
    scratch::PruningScratch,
    g::ColoredMultigraph;
    external_vertices::AbstractVector{<:Integer}=1:0,
)::Bool
    n = num_vertices(g)
    n <= 1 && return true
    _is_weakly_connected!(scratch, g) || return false
    m = _prepare_internal_vertices!(scratch, g, external_vertices)
    m <= 1 && return true
    _build_mapped_undirected_csr!(scratch, g, m)
    visited_count = _dfs_cover_analysis!(scratch, m; all_components=false)
    visited_count == m || return false
    order = scratch.order
    cover_count = scratch.cover_count
    @inbounds for idx in 2:m
        cover_count[order[idx]] == 0 && return false
    end
    return true
end

function is_1pi(
    g::ColoredMultigraph; external_vertices::AbstractVector{<:Integer}=1:0
)::Bool
    return is_1pi(PruningScratch(), g; external_vertices)
end

"""
    is_2pi(g::ColoredMultigraph; external_vertices=Int[]) -> Bool
    is_2pi(scratch::PruningScratch, g::ColoredMultigraph; external_vertices=Int[]) -> Bool

Return whether `g` is 2-particle irreducible (2PI): `g` is 1PI, and after contracting external
attachments into a single supervertex (when `external_vertices` is non-empty), no 1-edge or 2-edge
cut isolates a non-empty subset of internal vertices (3-edge-connected).

For vacuum diagrams (`isempty(external_vertices)`), a 1-vertex diagram such as the figure-8 has no
non-empty proper bipartition and is 2PI, while a 2-vertex double-scoop has a 2-edge cut and is 2PR.
Runs in `O(V + E)` time.
"""
function is_2pi(
    scratch::PruningScratch,
    g::ColoredMultigraph;
    external_vertices::AbstractVector{<:Integer}=1:0,
)::Bool
    is_1pi(scratch, g; external_vertices) || return false
    n = num_vertices(g)
    n <= 1 && return true

    # `_prepare_internal_vertices!` was already run by `is_1pi`; rebuild contracted map over
    # `vmap` and `is_attached`.
    vmap = scratch.vmap
    is_attached = scratch.is_attached
    has_attached = false
    @inbounds for v in 1:n
        if vmap[v] != 0 && is_attached[v]
            has_attached = true
            break
        end
    end

    m = 0
    if has_attached
        m = 1
        @inbounds for v in 1:n
            vmap[v] == 0 && continue
            if is_attached[v]
                vmap[v] = 1
            else
                m += 1
                vmap[v] = m
            end
        end
    else
        @inbounds for v in 1:n
            if vmap[v] != 0
                m += 1
                vmap[v] = m
            end
        end
    end

    m <= 1 && return true
    _build_mapped_undirected_csr!(scratch, g, m)
    return _is_3_edge_connected!(scratch, m)
end

function is_2pi(
    g::ColoredMultigraph; external_vertices::AbstractVector{<:Integer}=1:0
)::Bool
    return is_2pi(PruningScratch(), g; external_vertices)
end

# Undirected girth of `g`: 1 for a self-loop, 2 for parallel undirected edges, otherwise the length
# of the shortest simple cycle (or `typemax(Int)` if acyclic).
function _undirected_girth!(scratch::PruningScratch, g::ColoredMultigraph)::Int
    _has_self_loop(g) && return 1
    n = num_vertices(g)
    n <= 1 && return typemax(Int)
    vmap = scratch.vmap
    resize!(vmap, n)
    @inbounds for v in 1:n
        vmap[v] = v
    end
    _build_mapped_undirected_csr!(scratch, g, n)

    head = scratch.head
    adj_to = scratch.adj_to
    adj_mult = scratch.adj_mult
    dist = scratch.dist
    parent = scratch.parent
    stack = scratch.stack
    resize!(dist, n)
    resize!(parent, n)
    resize!(stack, n)

    # Check for parallel undirected edges (multiplicity >= 2 or repeated neighbor across entries).
    visited = scratch.visited
    resize!(visited, n)
    fill!(visited, false)
    @inbounds for u in 1:n
        lo = head[u]
        hi = head[u + 1] - 1
        for idx in lo:hi
            adj_mult[idx] >= 2 && return 2
            v = adj_to[idx]
            visited[v] && return 2
            visited[v] = true
        end
        for idx in lo:hi
            visited[adj_to[idx]] = false
        end
    end

    # Simple undirected graph: BFS from each vertex.
    best = typemax(Int)
    @inbounds for src in 1:n
        fill!(dist, -1)
        fill!(parent, 0)
        dist[src] = 0
        stack[1] = src
        qhead = 1
        qtail = 1
        while qhead <= qtail
            u = stack[qhead]
            qhead += 1
            du = dist[u]
            2 * du + 1 >= best && break
            for idx in head[u]:(head[u + 1] - 1)
                v = adj_to[idx]
                if dist[v] == -1
                    dist[v] = du + 1
                    parent[v] = u
                    qtail += 1
                    stack[qtail] = v
                elseif parent[u] != v
                    cycle_len = du + dist[v] + 1
                    cycle_len < best && (best = cycle_len)
                end
            end
        end
        best == 3 && return 3
    end
    return best
end

"""
    satisfies_constraints(g::ColoredMultigraph, c::GraphConstraints; external_vertices=Int[]) -> Bool
    satisfies_constraints(scratch::PruningScratch, g::ColoredMultigraph, c::GraphConstraints; external_vertices=Int[]) -> Bool

Return whether `g` satisfies all constraints specified in `c`.
"""
function satisfies_constraints(
    scratch::PruningScratch,
    g::ColoredMultigraph,
    c::GraphConstraints;
    external_vertices::AbstractVector{<:Integer}=1:0,
)::Bool
    if !c.allow_loops && _has_self_loop(g)
        return false
    end
    if c.max_multiplicity < typemax(Int)
        mults = g.multiplicities
        @inbounds for idx in eachindex(mults)
            mults[idx] > c.max_multiplicity && return false
        end
    end
    if c.max_degree < typemax(Int)
        _compute_degrees!(scratch, g)
        deg = scratch.deg
        @inbounds for v in 1:num_vertices(g)
            deg[v] > c.max_degree && return false
        end
    end
    if c.connectivity == Connected && !_is_weakly_connected!(scratch, g)
        return false
    end
    if c.tadpole_free && !is_tadpole_free(scratch, g; external_vertices)
        return false
    end
    if c.irreducibility == OnePI
        is_1pi(scratch, g; external_vertices) || return false
    elseif c.irreducibility == TwoPI
        is_2pi(scratch, g; external_vertices) || return false
    end
    if c.min_girth > 1
        _undirected_girth!(scratch, g) >= c.min_girth || return false
    end
    return true
end

function satisfies_constraints(
    g::ColoredMultigraph,
    c::GraphConstraints;
    external_vertices::AbstractVector{<:Integer}=1:0,
)::Bool
    return satisfies_constraints(PruningScratch(), g, c; external_vertices)
end

# --- Internal monotone partial-state pruning helpers (return `true` when proven infeasible) ---

# Returns `true` if no completion of the partial graph `g` using `remaining_degrees` open
# half-edges can be weakly connected. Sound and monotone: never falsely prunes a completable state.
function _prune_partial_connectivity(
    scratch::PruningScratch, g::ColoredMultigraph, remaining_degrees::AbstractVector{Int}
)::Bool
    n = num_vertices(g)
    length(remaining_degrees) == n ||
        throw(ArgumentError("remaining_degrees must have length $n."))
    n <= 1 && return false

    vmap = scratch.vmap
    resize!(vmap, n)
    @inbounds for v in 1:n
        vmap[v] = v
    end
    _build_mapped_undirected_csr!(scratch, g, n)

    visited = scratch.visited
    stack = scratch.stack
    head = scratch.head
    adj_to = scratch.adj_to
    resize!(visited, n)
    fill!(visited, false)
    resize!(stack, n)

    num_comps = 0
    zero_rem_comp = false
    total_rem = 0
    @inbounds for v in 1:n
        total_rem += remaining_degrees[v]
    end
    @inbounds for start in 1:n
        visited[start] && continue
        num_comps += 1
        visited[start] = true
        stack[1] = start
        top = 1
        comp_rem = 0
        while top > 0
            u = stack[top]
            top -= 1
            comp_rem += remaining_degrees[u]
            for idx in head[u]:(head[u + 1] - 1)
                v = adj_to[idx]
                if !visited[v]
                    visited[v] = true
                    top += 1
                    stack[top] = v
                end
            end
        end
        comp_rem == 0 && (zero_rem_comp = true)
    end
    num_comps <= 1 && return false
    zero_rem_comp && return true
    rem_edges = total_rem >> 1
    return rem_edges < num_comps - 1
end

# Identifies internal vertices for a partial graph (degree-1 external stubs have final degree
# `deg[v] + remaining_degrees[v] == 1`). Populates `vmap[1:n]` (0 for stubs, 1:m for internals)
# and `is_attached[1:n]`. Returns `(m, rem_ext_stubs)`.
function _prepare_partial_internal!(
    scratch::PruningScratch,
    g::ColoredMultigraph,
    remaining_degrees::AbstractVector{Int},
    external_vertices::AbstractVector{<:Integer},
)::Tuple{Int,Int}
    n = num_vertices(g)
    length(remaining_degrees) == n ||
        throw(ArgumentError("remaining_degrees must have length $n."))
    _mark_externals!(scratch, n, external_vertices)
    _compute_degrees!(scratch, g)
    is_ext = scratch.is_ext
    deg = scratch.deg
    is_attached = scratch.is_attached
    vmap = scratch.vmap
    resize!(is_attached, n)
    fill!(is_attached, false)
    resize!(vmap, n)

    rem_ext_stubs = 0
    @inbounds for v in 1:n
        if is_ext[v] && deg[v] + remaining_degrees[v] == 1
            vmap[v] = 0
            rem_ext_stubs += remaining_degrees[v]
        else
            vmap[v] = 1
            is_ext[v] && (is_attached[v] = true)
        end
    end

    offsets = g.offsets
    targets = g.targets
    @inbounds for u in 1:n
        for idx in offsets[u]:(offsets[u + 1] - 1)
            v = targets[idx]
            if vmap[u] == 0 && vmap[v] != 0
                is_attached[v] = true
            elseif vmap[v] == 0 && vmap[u] != 0
                is_attached[u] = true
            end
        end
    end

    m = 0
    @inbounds for v in 1:n
        if vmap[v] != 0
            m += 1
            vmap[v] = m
        end
    end
    return m, rem_ext_stubs
end

# Returns `true` if no completion of the partial graph `g` using `remaining_degrees` open
# half-edges can be 1PI. Uses open-supervertex contraction + Eswaran-Tarjan augmentation budget.
function _prune_partial_1pi(
    scratch::PruningScratch,
    g::ColoredMultigraph,
    remaining_degrees::AbstractVector{Int};
    external_vertices::AbstractVector{<:Integer}=1:0,
)::Bool
    _prune_partial_connectivity(scratch, g, remaining_degrees) && return true
    n = num_vertices(g)
    n <= 1 && return false

    m, rem_ext_stubs = _prepare_partial_internal!(
        scratch, g, remaining_degrees, external_vertices
    )
    m <= 1 && return false

    vmap = scratch.vmap
    # 1. Eswaran-Tarjan 2-edge-connectivity augmentation budget on the internal graph.
    _build_mapped_undirected_csr!(scratch, g, m)
    _dfs_cover_analysis!(scratch, m; all_components=true)

    order = scratch.order
    parent = scratch.parent
    cover_count = scratch.cover_count
    comp = scratch.comp
    block_deg = scratch.block_deg
    block_rem = scratch.block_rem
    resize!(comp, m)
    resize!(block_deg, m)
    resize!(block_rem, m)
    fill!(block_deg, 0)
    fill!(block_rem, 0)

    # Assign 2-edge-connected component (bridge-block) IDs in DFS discovery order.
    num_blocks = 0
    @inbounds for idx in 1:m
        u = order[idx]
        p = parent[u]
        if p == 0 || cover_count[u] == 0
            num_blocks += 1
            comp[u] = num_blocks
            if p != 0
                bp = comp[p]
                block_deg[bp] += 1
                block_deg[num_blocks] += 1
            end
        else
            comp[u] = comp[p]
        end
    end

    if num_blocks > 1
        rem_int_half = 0
        @inbounds for v in 1:n
            mv = vmap[v]
            mv == 0 && continue
            rv = remaining_degrees[v]
            rem_int_half += rv
            block_rem[comp[mv]] += rv
        end
        rem_int_half -= rem_ext_stubs
        rem_int_half < 0 && return true
        rem_int_edges = rem_int_half >> 1

        leaves = 0
        isolated = 0
        @inbounds for b in 1:num_blocks
            d = block_deg[b]
            if d == 0
                isolated += 1
                # An isolated bridge-block needs at least 2 open half-edges to avoid bridges.
                block_rem[b] < 2 && return true
            elseif d == 1
                leaves += 1
                # A leaf bridge-block needs at least 1 open half-edge to cover its bridge.
                block_rem[b] < 1 && return true
            end
        end
        min_needed = cld(leaves, 2) + isolated
        rem_int_edges < min_needed && return true
    end

    # 2. Open-supervertex contraction: fuse all open internal vertices into one supervertex.
    has_open = false
    @inbounds for v in 1:n
        if vmap[v] != 0 && remaining_degrees[v] > 0
            has_open = true
            break
        end
    end
    has_open || return num_blocks > 1

    m_open = 1
    @inbounds for v in 1:n
        vmap[v] == 0 && continue
        if remaining_degrees[v] > 0
            vmap[v] = 1
        else
            m_open += 1
            vmap[v] = m_open
        end
    end
    m_open <= 1 && return false
    _build_mapped_undirected_csr!(scratch, g, m_open)
    visited_count = _dfs_cover_analysis!(scratch, m_open; all_components=false)
    visited_count == m_open || return true
    @inbounds for idx in 2:m_open
        cover_count[order[idx]] == 0 && return true
    end
    return false
end

# Returns `true` if no completion of the partial graph `g` using `remaining_degrees` open
# half-edges can be 2PI. Contracts all externally attached and open internal vertices into a single
# supervertex and checks for unrepairable 1-edge or 2-edge cuts in O(V + E).
function _prune_partial_2pi(
    scratch::PruningScratch,
    g::ColoredMultigraph,
    remaining_degrees::AbstractVector{Int};
    external_vertices::AbstractVector{<:Integer}=1:0,
)::Bool
    _prune_partial_1pi(scratch, g, remaining_degrees; external_vertices) && return true
    n = num_vertices(g)
    n <= 1 && return false

    m, rem_ext_stubs = _prepare_partial_internal!(
        scratch, g, remaining_degrees, external_vertices
    )
    m <= 1 && return false

    vmap = scratch.vmap
    is_attached = scratch.is_attached

    # If no unplaced external stubs remain, every non-attached internal vertex must reach at least
    # 3 non-loop incident internal edges by completion.
    if rem_ext_stubs == 0
        nonloop_deg = scratch.nonloop_deg
        resize!(nonloop_deg, n)
        fill!(nonloop_deg, 0)
        offsets = g.offsets
        targets = g.targets
        mults = g.multiplicities
        @inbounds for u in 1:n
            vmap[u] == 0 && continue
            for idx in offsets[u]:(offsets[u + 1] - 1)
                v = targets[idx]
                (vmap[v] == 0 || u == v) && continue
                mult = mults[idx]
                nonloop_deg[u] += mult
                nonloop_deg[v] += mult
            end
        end
        @inbounds for v in 1:n
            vmap[v] == 0 && continue
            is_attached[v] && continue
            nonloop_deg[v] + remaining_degrees[v] < 3 && return true
        end
    end

    # Contract A ∪ O (externally attached or open internal vertices) into supervertex 1.
    has_super = false
    @inbounds for v in 1:n
        if vmap[v] != 0 && (is_attached[v] || remaining_degrees[v] > 0)
            has_super = true
            break
        end
    end

    m_super = 0
    if has_super
        m_super = 1
        @inbounds for v in 1:n
            vmap[v] == 0 && continue
            if is_attached[v] || remaining_degrees[v] > 0
                vmap[v] = 1
            else
                m_super += 1
                vmap[v] = m_super
            end
        end
    else
        @inbounds for v in 1:n
            if vmap[v] != 0
                m_super += 1
                vmap[v] = m_super
            end
        end
    end

    m_super <= 1 && return false
    _build_mapped_undirected_csr!(scratch, g, m_super)
    return !_is_3_edge_connected!(scratch, m_super)
end

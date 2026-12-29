# --- Graph structural constraints, edge-connectivity predicates, and partial-state bounds ---

"""
    Connectivity

Which graphs [`generate_graphs`](@ref) keeps: `Connected` or `AnyConnectivity`.

`Connected` keeps the weakly connected graphs and `AnyConnectivity` every graph. The graph without
vertices counts as connected.
"""
@enum Connectivity Connected AnyConnectivity

"""
    GraphConstraints(;
        min_edge_connectivity=0,
        connectivity=(min_edge_connectivity >= 1 ? Connected : AnyConnectivity),
        max_multiplicity=typemax(Int),
        allow_loops=true,
        bridge_free=false,
        min_girth=0,
        max_degree=typemax(Int),
    )
    GraphConstraints(connectivity::Connectivity; kwargs...)

Structural graph constraints checked by [`satisfies_constraints`](@ref) and accepted as a
positional bundle by [`generate_graphs`](@ref) and [`foreach_graph`](@ref).

- `connectivity`: `Connected` or `AnyConnectivity`. Defaults to `Connected` when
  `min_edge_connectivity >= 1`, and `AnyConnectivity` otherwise. Passing `AnyConnectivity` with
  `min_edge_connectivity >= 1` throws `ArgumentError`.
- `max_multiplicity`: maximum multiplicity allowed on any distinct edge entry.
- `allow_loops`: whether self-loops are permitted.
- `bridge_free`: whether to forbid self-loops and bridges isolating a component disjoint from
  `boundary_vertices`.
- `min_edge_connectivity`: required edge connectivity in `0:3` (`0` disables the check, `1`
  requires weak connectivity, `2` requires 2-edge-connectivity of the interior subgraph, and `3`
  requires 3-edge-connectivity after contracting boundary attachments).
- `min_girth`: minimum undirected cycle length (`0` disables the girth check).
- `max_degree`: maximum total vertex degree (`typemax(Int)` disables the degree bound).

# Examples

```jldoctest
julia> c = GraphConstraints(; allow_loops=false, min_edge_connectivity=2)
GraphConstraints(connectivity=Connected, allow_loops=false, min_edge_connectivity=2)

julia> satisfies_constraints(ColoredGraph(3, [1 => 2, 2 => 3, 3 => 1]), c)
true
```

See also [`satisfies_constraints`](@ref), [`Connectivity`](@ref), [`generate_graphs`](@ref).
"""
struct GraphConstraints
    connectivity::Connectivity
    max_multiplicity::Int
    allow_loops::Bool
    bridge_free::Bool
    min_edge_connectivity::Int
    min_girth::Int
    max_degree::Int

    function GraphConstraints(
        connectivity::Connectivity,
        max_multiplicity::Int,
        allow_loops::Bool,
        bridge_free::Bool,
        min_edge_connectivity::Int,
        min_girth::Int,
        max_degree::Int,
    )
        max_multiplicity >= 0 ||
            throw(ArgumentError("max_multiplicity must be non-negative."))
        0 <= min_edge_connectivity <= 3 || throw(
            ArgumentError(
                "min_edge_connectivity must be in 0:3; got $min_edge_connectivity."
            ),
        )
        !(min_edge_connectivity >= 1 && connectivity == AnyConnectivity) || throw(
            ArgumentError("min_edge_connectivity >= 1 requires connectivity = Connected."),
        )
        min_girth >= 0 || throw(ArgumentError("min_girth must be non-negative."))
        max_degree >= 0 || throw(ArgumentError("max_degree must be non-negative."))
        return new(
            connectivity,
            max_multiplicity,
            allow_loops,
            bridge_free,
            min_edge_connectivity,
            min_girth,
            max_degree,
        )
    end
end

function GraphConstraints(;
    min_edge_connectivity::Integer=0,
    connectivity::Connectivity=(min_edge_connectivity >= 1 ? Connected : AnyConnectivity),
    max_multiplicity::Integer=typemax(Int),
    allow_loops::Bool=true,
    bridge_free::Bool=false,
    min_girth::Integer=0,
    max_degree::Integer=typemax(Int),
)
    return GraphConstraints(
        connectivity,
        Int(max_multiplicity),
        allow_loops,
        bridge_free,
        Int(min_edge_connectivity),
        Int(min_girth),
        Int(max_degree),
    )
end

function GraphConstraints(
    connectivity::Connectivity;
    max_multiplicity::Integer=typemax(Int),
    allow_loops::Bool=true,
    bridge_free::Bool=false,
    min_edge_connectivity::Integer=0,
    min_girth::Integer=0,
    max_degree::Integer=typemax(Int),
)
    return GraphConstraints(
        connectivity,
        Int(max_multiplicity),
        allow_loops,
        bridge_free,
        Int(min_edge_connectivity),
        Int(min_girth),
        Int(max_degree),
    )
end

function Base.show(io::IO, c::GraphConstraints)
    print(io, "GraphConstraints(connectivity=", c.connectivity)
    c.max_multiplicity < typemax(Int) &&
        print(io, ", max_multiplicity=", c.max_multiplicity)
    !c.allow_loops && print(io, ", allow_loops=false")
    c.bridge_free && print(io, ", bridge_free=true")
    c.min_edge_connectivity > 0 &&
        print(io, ", min_edge_connectivity=", c.min_edge_connectivity)
    c.min_girth > 0 && print(io, ", min_girth=", c.min_girth)
    c.max_degree < typemax(Int) && print(io, ", max_degree=", c.max_degree)
    print(io, ")")
    return nothing
end

"""
    PruningScratch()

Create reusable scratch storage for linear-time edge-connectivity and constraint checks.

Used with [`is_bridge_free`](@ref), [`is_2edge_connected`](@ref),
[`is_3edge_connected`](@ref), and [`satisfies_constraints`](@ref). After warmup on graphs of a
given size, repeated calls allocate zero bytes. A `PruningScratch` belongs to one task.
"""
mutable struct PruningScratch
    is_bnd::Vector{Bool}
    is_attached::Vector{Bool}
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
    sub_bnd::Vector{Int}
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

function validate_boundary_vertices(
    n::Int, boundary_vertices::AbstractVector{<:Integer}
)::Nothing
    @inbounds for raw_v in boundary_vertices
        v = Int(raw_v)
        1 <= v <= n || throw(ArgumentError("Boundary vertex $v is outside 1:$n."))
    end
    return nothing
end

function mark_boundary!(
    scratch::PruningScratch, n::Int, boundary_vertices::AbstractVector{<:Integer}
)::Nothing
    is_bnd = scratch.is_bnd
    resize!(is_bnd, n)
    fill!(is_bnd, false)
    @inbounds for raw_v in boundary_vertices
        v = Int(raw_v)
        1 <= v <= n || throw(ArgumentError("Boundary vertex $v is outside 1:$n."))
        is_bnd[v] = true
    end
    return nothing
end

function compute_degrees!(scratch::PruningScratch, g::ColoredMultigraph)::Nothing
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
function build_mapped_undirected_csr!(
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

function is_weakly_connected!(scratch::PruningScratch, g::ColoredMultigraph)::Bool
    n = num_vertices(g)
    n <= 1 && return true
    vmap = scratch.vmap
    resize!(vmap, n)
    @inbounds for v in 1:n
        vmap[v] = v
    end
    build_mapped_undirected_csr!(scratch, g, n)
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

@inline function xor_cover_edge!(
    cover_count::Vector{Int},
    low::Vector{Int},
    disc::Vector{Int},
    xor1::Vector{UInt64},
    xor2::Vector{UInt64},
    lo_end::Int,
    hi_end::Int,
    eid::Int,
    m_eff::Int,
)::Nothing
    @inbounds begin
        cover_count[lo_end] += m_eff
        cover_count[hi_end] -= m_eff
        disc[hi_end] < low[lo_end] && (low[lo_end] = disc[hi_end])
        for copy_idx in 1:m_eff
            h1 = splitmix64(UInt64(eid) * 0x517cc1b727220a95 + UInt64(copy_idx))
            h2 = splitmix64(h1 ⊻ 0x94d049bb133111eb)
            xor1[lo_end] ⊻= h1
            xor1[hi_end] ⊻= h1
            xor2[lo_end] ⊻= h2
            xor2[hi_end] ⊻= h2
        end
    end
    return nothing
end

# Runs iterative DFS over the undirected CSR graph on `1:m`, populating `disc`, `finish`, `low`,
# `parent`, `parent_eid`, `order`, `cover_count`, `xor1`, `xor2`. If `all_components` is true,
# visits every component; otherwise visits only the component of vertex 1. Returns visited count.
function dfs_cover_analysis!(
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
                        xor_cover_edge!(
                            cover_count, low, disc, xor1, xor2, v, u, eid, min(mult - 1, 2)
                        )
                    end
                    top += 1
                    stack[top] = v
                elseif eid == parent_eid[u]
                    continue
                elseif disc[v] < disc[u]
                    xor_cover_edge!(
                        cover_count, low, disc, xor1, xor2, u, v, eid, min(mult, 3)
                    )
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

# Returns whether the undirected CSR graph on `1:m` in `scratch` is connected and bridgeless.
function dfs_is_bridgeless!(scratch::PruningScratch, m::Int)::Bool
    visited_count = dfs_cover_analysis!(scratch, m; all_components=false)
    visited_count == m || return false
    order = scratch.order
    cover_count = scratch.cover_count
    @inbounds for idx in 2:m
        cover_count[order[idx]] == 0 && return false
    end
    return true
end

function is_connected_skipping_two!(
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
function is_3_edge_connected!(scratch::PruningScratch, m::Int)::Bool
    m <= 1 && return true
    visited_count = dfs_cover_analysis!(scratch, m; all_components=false)
    visited_count == m || return false

    order = scratch.order
    disc = scratch.disc
    finish = scratch.finish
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
                    if !is_connected_skipping_two!(scratch, m, parent_eid[u], parent_eid[v])
                        return false
                    end
                end
            end
            slot = (slot & mask) + 1
        end
    end
    return true
end

# Marks interior neighbors of stripped degree-1 boundary leaves (`vmap[v] == 0`) and assigns
# dense indices `1:m` to remaining interior vertices. Returns `(m, has_bnd_bnd)` where
# `has_bnd_bnd` is true if any edge connects two stripped boundary leaves.
function finalize_interior_vertex_map!(
    scratch::PruningScratch, g::ColoredMultigraph
)::Tuple{Int,Bool}
    n = num_vertices(g)
    vmap = scratch.vmap
    is_attached = scratch.is_attached
    offsets = g.offsets
    targets = g.targets
    has_bnd_bnd = false
    @inbounds for u in 1:n
        for idx in offsets[u]:(offsets[u + 1] - 1)
            v = targets[idx]
            if vmap[u] == 0 && vmap[v] != 0
                is_attached[v] = true
            elseif vmap[v] == 0 && vmap[u] != 0
                is_attached[u] = true
            elseif vmap[u] == 0 && vmap[v] == 0
                has_bnd_bnd = true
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
    return m, has_bnd_bnd
end

# Contracts interior vertices (`vmap[v] != 0`) matching `mode` into supervertex `1`, renumbering
# remaining interior vertices `2:m_out` (or `1:m_out` if none match). Returns `(has_super, m_out)`.
@inline function is_super_vertex(
    ::Val{:attached}, is_attached::Vector{Bool}, ::AbstractVector{Int}, v::Int
)::Bool
    return @inbounds is_attached[v]
end
@inline function is_super_vertex(
    ::Val{:open}, ::Vector{Bool}, rem_deg::AbstractVector{Int}, v::Int
)::Bool
    return @inbounds rem_deg[v] > 0
end
@inline function is_super_vertex(
    ::Val{:attached_or_open},
    is_attached::Vector{Bool},
    rem_deg::AbstractVector{Int},
    v::Int,
)::Bool
    return @inbounds is_attached[v] || rem_deg[v] > 0
end

function contract_supervertex!(
    mode::Val{M},
    scratch::PruningScratch,
    n::Int,
    remaining_degrees::AbstractVector{Int}=1:0,
)::Tuple{Bool,Int} where {M}
    vmap = scratch.vmap
    is_attached = scratch.is_attached
    has_super = false
    @inbounds for v in 1:n
        if vmap[v] != 0 && is_super_vertex(mode, is_attached, remaining_degrees, v)
            has_super = true
            break
        end
    end
    m_out = has_super ? 1 : 0
    @inbounds for v in 1:n
        vmap[v] == 0 && continue
        if has_super && is_super_vertex(mode, is_attached, remaining_degrees, v)
            vmap[v] = 1
        else
            m_out += 1
            vmap[v] = m_out
        end
    end
    return has_super, m_out
end

# Populates `vmap[1:n]` for the interior subgraph (stripping degree-1 boundary leaves)
# and `is_attached[1:n]` marking interior vertices adjacent to a boundary leaf (or non-degree-1
# boundary vertices). Returns `(m, has_bnd_bnd)`.
function prepare_interior_vertices!(
    scratch::PruningScratch,
    g::ColoredMultigraph,
    boundary_vertices::AbstractVector{<:Integer},
)::Tuple{Int,Bool}
    n = num_vertices(g)
    mark_boundary!(scratch, n, boundary_vertices)
    compute_degrees!(scratch, g)
    is_bnd = scratch.is_bnd
    deg = scratch.deg
    is_attached = scratch.is_attached
    vmap = scratch.vmap
    resize!(is_attached, n)
    fill!(is_attached, false)
    resize!(vmap, n)

    @inbounds for v in 1:n
        if is_bnd[v] && deg[v] == 1
            vmap[v] = 0
        else
            vmap[v] = 1
            is_bnd[v] && (is_attached[v] = true)
        end
    end
    return finalize_interior_vertex_map!(scratch, g)
end

function has_self_loop(g::ColoredMultigraph)::Bool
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
    is_bridge_free(g::ColoredMultigraph; boundary_vertices=Int[]) -> Bool
    is_bridge_free(scratch::PruningScratch, g::ColoredMultigraph; boundary_vertices=Int[]) -> Bool

Return whether `g` is loopless and contains no interior bridge isolating a component disjoint from
`boundary_vertices`.

When `isempty(boundary_vertices)`, every bridge isolates components disjoint from the boundary, so
`is_bridge_free` forbids both self-loops and bridges. Runs in ``O(V + E)`` time.

# Examples

```jldoctest
julia> p3 = ColoredGraph(3, [1 => 2, 2 => 3]);

julia> is_bridge_free(p3), is_bridge_free(p3; boundary_vertices=[1, 3])
(false, true)
```

See also [`is_2edge_connected`](@ref), [`is_3edge_connected`](@ref),
[`satisfies_constraints`](@ref).
"""
function is_bridge_free(
    scratch::PruningScratch,
    g::ColoredMultigraph;
    boundary_vertices::AbstractVector{<:Integer}=1:0,
)::Bool
    n = num_vertices(g)
    validate_boundary_vertices(n, boundary_vertices)
    has_self_loop(g) && return false
    n <= 1 && return true
    m, _ = prepare_interior_vertices!(scratch, g, boundary_vertices)
    m <= 1 && return true
    build_mapped_undirected_csr!(scratch, g, m)
    dfs_cover_analysis!(scratch, m; all_components=true)

    vmap = scratch.vmap
    is_attached = scratch.is_attached
    sub_bnd = scratch.sub_bnd
    resize!(sub_bnd, m)
    fill!(sub_bnd, 0)
    @inbounds for v in 1:n
        mv = vmap[v]
        if mv != 0 && is_attached[v]
            sub_bnd[mv] = 1
        end
    end

    order = scratch.order
    parent = scratch.parent
    cover_count = scratch.cover_count
    comp = scratch.comp
    resize!(comp, m)

    # Propagate subtree boundary counts bottom-up and record component roots.
    @inbounds for idx in m:-1:1
        u = order[idx]
        p = parent[u]
        if p != 0
            sub_bnd[p] += sub_bnd[u]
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
            total_bnd = sub_bnd[comp[u]]
            if sub_bnd[u] == 0 || sub_bnd[u] == total_bnd
                return false
            end
        end
    end
    return true
end

function is_bridge_free(
    g::ColoredMultigraph; boundary_vertices::AbstractVector{<:Integer}=1:0
)::Bool
    return is_bridge_free(PruningScratch(), g; boundary_vertices)
end

"""
    is_2edge_connected(g::ColoredMultigraph; boundary_vertices=Int[]) -> Bool
    is_2edge_connected(scratch::PruningScratch, g::ColoredMultigraph; boundary_vertices=Int[]) -> Bool

Return whether `g` is weakly connected and its interior subgraph is 2-edge-connected.

Degree-1 vertices listed in `boundary_vertices` are stripped before checking that the remaining
interior subgraph has no bridge. Runs in ``O(V + E)`` time.

# Examples

```jldoctest
julia> c4 = ColoredGraph(4, [1 => 2, 2 => 3, 3 => 4, 4 => 1]);

julia> p4 = ColoredGraph(4, [1 => 2, 2 => 3, 3 => 4]);

julia> is_2edge_connected(c4), is_2edge_connected(p4)
(true, false)
```

See also [`is_bridge_free`](@ref), [`is_3edge_connected`](@ref),
[`satisfies_constraints`](@ref).
"""
function is_2edge_connected(
    scratch::PruningScratch,
    g::ColoredMultigraph;
    boundary_vertices::AbstractVector{<:Integer}=1:0,
)::Bool
    n = num_vertices(g)
    validate_boundary_vertices(n, boundary_vertices)
    n <= 1 && return true
    if isempty(boundary_vertices)
        vmap = scratch.vmap
        resize!(vmap, n)
        @inbounds for v in 1:n
            vmap[v] = v
        end
        build_mapped_undirected_csr!(scratch, g, n)
        return dfs_is_bridgeless!(scratch, n)
    end
    m, has_bnd_bnd = prepare_interior_vertices!(scratch, g, boundary_vertices)
    m == 0 && return n == 2
    has_bnd_bnd && return false
    m == 1 && return true
    build_mapped_undirected_csr!(scratch, g, m)
    return dfs_is_bridgeless!(scratch, m)
end

function is_2edge_connected(
    g::ColoredMultigraph; boundary_vertices::AbstractVector{<:Integer}=1:0
)::Bool
    return is_2edge_connected(PruningScratch(), g; boundary_vertices)
end

"""
    is_3edge_connected(g::ColoredMultigraph; boundary_vertices=Int[]) -> Bool
    is_3edge_connected(scratch::PruningScratch, g::ColoredMultigraph; boundary_vertices=Int[]) -> Bool

Return whether the interior subgraph of `g` is 3-edge-connected in ``O(V + E)`` time.

Checks that the interior subgraph is 2-edge-connected and that, after contracting all vertices
attached to `boundary_vertices` into a single supervertex (when `boundary_vertices` is non-empty),
no 1-edge or 2-edge cut isolates a non-empty subset of interior vertices. When
`isempty(boundary_vertices)`, a 1-vertex multigraph has no non-empty proper bipartition and is
vacuously 3-edge-connected.

# Examples

```jldoctest
julia> k4 = ColoredGraph(4, [i => j for i in 1:4 for j in (i + 1):4]);

julia> c4 = ColoredGraph(4, [1 => 2, 2 => 3, 3 => 4, 4 => 1]);

julia> is_3edge_connected(k4), is_3edge_connected(c4)
(true, false)
```

See also [`is_2edge_connected`](@ref), [`is_bridge_free`](@ref),
[`satisfies_constraints`](@ref).
"""
function is_3edge_connected(
    scratch::PruningScratch,
    g::ColoredMultigraph;
    boundary_vertices::AbstractVector{<:Integer}=1:0,
)::Bool
    n = num_vertices(g)
    validate_boundary_vertices(n, boundary_vertices)
    n <= 1 && return true
    if isempty(boundary_vertices)
        vmap = scratch.vmap
        resize!(vmap, n)
        @inbounds for v in 1:n
            vmap[v] = v
        end
        build_mapped_undirected_csr!(scratch, g, n)
        return is_3_edge_connected!(scratch, n)
    end
    m, has_bnd_bnd = prepare_interior_vertices!(scratch, g, boundary_vertices)
    m == 0 && return n == 2
    has_bnd_bnd && return false
    m == 1 && return true
    num_attached = 0
    vmap = scratch.vmap
    is_attached = scratch.is_attached
    @inbounds for v in 1:n
        if vmap[v] != 0 && is_attached[v]
            num_attached += 1
        end
    end
    if num_attached <= 1
        build_mapped_undirected_csr!(scratch, g, m)
        return is_3_edge_connected!(scratch, m)
    end
    build_mapped_undirected_csr!(scratch, g, m)
    dfs_is_bridgeless!(scratch, m) || return false
    _, m_c = contract_supervertex!(Val(:attached), scratch, n)
    m_c <= 1 && return true
    build_mapped_undirected_csr!(scratch, g, m_c)
    return is_3_edge_connected!(scratch, m_c)
end

function is_3edge_connected(
    g::ColoredMultigraph; boundary_vertices::AbstractVector{<:Integer}=1:0
)::Bool
    return is_3edge_connected(PruningScratch(), g; boundary_vertices)
end

# Undirected girth of `g`: 1 for a self-loop, 2 for parallel undirected edges, otherwise the length
# of the shortest simple cycle (or `typemax(Int)` if acyclic).
function undirected_girth!(scratch::PruningScratch, g::ColoredMultigraph)::Int
    has_self_loop(g) && return 1
    n = num_vertices(g)
    n <= 1 && return typemax(Int)
    vmap = scratch.vmap
    resize!(vmap, n)
    @inbounds for v in 1:n
        vmap[v] = v
    end
    build_mapped_undirected_csr!(scratch, g, n)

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
    satisfies_constraints(g::ColoredMultigraph, c::GraphConstraints; boundary_vertices=Int[]) -> Bool
    satisfies_constraints(scratch::PruningScratch, g::ColoredMultigraph, c::GraphConstraints; boundary_vertices=Int[]) -> Bool

Return whether `g` satisfies all constraints specified in `c`.

# Examples

```jldoctest
julia> c = GraphConstraints(; allow_loops=false, min_girth=4);

julia> c3 = ColoredGraph(3, [1 => 2, 2 => 3, 3 => 1]);

julia> c4 = ColoredGraph(4, [1 => 2, 2 => 3, 3 => 4, 4 => 1]);

julia> satisfies_constraints(c3, c), satisfies_constraints(c4, c)
(false, true)
```

See also [`GraphConstraints`](@ref), [`is_bridge_free`](@ref), [`is_2edge_connected`](@ref),
[`is_3edge_connected`](@ref).
"""
function satisfies_constraints(
    scratch::PruningScratch,
    g::ColoredMultigraph,
    c::GraphConstraints;
    boundary_vertices::AbstractVector{<:Integer}=1:0,
)::Bool
    if !c.allow_loops && has_self_loop(g)
        return false
    end
    if c.max_multiplicity < typemax(Int)
        mults = g.multiplicities
        @inbounds for idx in eachindex(mults)
            mults[idx] > c.max_multiplicity && return false
        end
    end
    if c.max_degree < typemax(Int)
        compute_degrees!(scratch, g)
        deg = scratch.deg
        @inbounds for v in 1:num_vertices(g)
            deg[v] > c.max_degree && return false
        end
    end
    if c.min_edge_connectivity < 2 &&
        (c.connectivity == Connected || c.min_edge_connectivity == 1) &&
        !is_weakly_connected!(scratch, g)
        return false
    end
    if c.bridge_free
        if c.min_edge_connectivity >= 2
            validate_boundary_vertices(num_vertices(g), boundary_vertices)
            has_self_loop(g) && return false
        else
            is_bridge_free(scratch, g; boundary_vertices) || return false
        end
    end
    if c.min_edge_connectivity == 2
        is_2edge_connected(scratch, g; boundary_vertices) || return false
    elseif c.min_edge_connectivity == 3
        is_3edge_connected(scratch, g; boundary_vertices) || return false
    end
    if c.min_girth > 1
        undirected_girth!(scratch, g) >= c.min_girth || return false
    end
    return true
end

function satisfies_constraints(
    g::ColoredMultigraph,
    c::GraphConstraints;
    boundary_vertices::AbstractVector{<:Integer}=1:0,
)::Bool
    return satisfies_constraints(PruningScratch(), g, c; boundary_vertices)
end

# --- Internal monotone partial-state pruning helpers (return `true` when proven infeasible) ---

# Returns `true` if no completion of the partial graph `g` using `remaining_degrees` open
# half-edges can be weakly connected. Sound and monotone: never falsely prunes a completable state.
function prune_partial_connectivity(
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
    build_mapped_undirected_csr!(scratch, g, n)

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

# Identifies interior vertices for a partial graph (degree-1 boundary leaves have final degree
# `deg[v] + remaining_degrees[v] == 1`). Populates `vmap[1:n]` (0 for boundary leaves, 1:m for
# interior vertices) and `is_attached[1:n]`. Returns `(m, rem_bnd_leaves)`.
function prepare_partial_interior!(
    scratch::PruningScratch,
    g::ColoredMultigraph,
    remaining_degrees::AbstractVector{Int},
    boundary_vertices::AbstractVector{<:Integer},
)::Tuple{Int,Int}
    n = num_vertices(g)
    length(remaining_degrees) == n ||
        throw(ArgumentError("remaining_degrees must have length $n."))
    mark_boundary!(scratch, n, boundary_vertices)
    compute_degrees!(scratch, g)
    is_bnd = scratch.is_bnd
    deg = scratch.deg
    is_attached = scratch.is_attached
    vmap = scratch.vmap
    resize!(is_attached, n)
    fill!(is_attached, false)
    resize!(vmap, n)

    rem_bnd_leaves = 0
    @inbounds for v in 1:n
        if is_bnd[v] && deg[v] + remaining_degrees[v] == 1
            vmap[v] = 0
            rem_bnd_leaves += remaining_degrees[v]
        else
            vmap[v] = 1
            is_bnd[v] && (is_attached[v] = true)
        end
    end
    m, _ = finalize_interior_vertex_map!(scratch, g)
    return m, rem_bnd_leaves
end

function prune_partial_2edge_connected_core!(
    scratch::PruningScratch,
    g::ColoredMultigraph,
    remaining_degrees::AbstractVector{Int},
    boundary_vertices::AbstractVector{<:Integer},
)::Tuple{Bool,Int,Int}
    prune_partial_connectivity(scratch, g, remaining_degrees) && return (true, 0, 0)
    n = num_vertices(g)
    n <= 1 && return (false, 0, 0)

    m, rem_bnd_leaves = prepare_partial_interior!(
        scratch, g, remaining_degrees, boundary_vertices
    )
    m <= 1 && return (false, m, rem_bnd_leaves)

    vmap = scratch.vmap
    # 1. Eswaran-Tarjan 2-edge-connectivity augmentation budget on the interior graph.
    build_mapped_undirected_csr!(scratch, g, m)
    dfs_cover_analysis!(scratch, m; all_components=true)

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
        rem_int_half -= rem_bnd_leaves
        rem_int_half < 0 && return (true, m, rem_bnd_leaves)
        rem_int_edges = rem_int_half >> 1

        leaves = 0
        isolated = 0
        @inbounds for b in 1:num_blocks
            d = block_deg[b]
            if d == 0
                isolated += 1
                # An isolated bridge-block needs at least 2 open half-edges to avoid bridges.
                block_rem[b] < 2 && return (true, m, rem_bnd_leaves)
            elseif d == 1
                leaves += 1
                # A leaf bridge-block needs at least 1 open half-edge to cover its bridge.
                block_rem[b] < 1 && return (true, m, rem_bnd_leaves)
            end
        end
        min_needed = cld(leaves, 2) + isolated
        rem_int_edges < min_needed && return (true, m, rem_bnd_leaves)
    end

    # 2. Open-supervertex contraction: fuse all open interior vertices into one supervertex.
    has_open, m_open = contract_supervertex!(Val(:open), scratch, n, remaining_degrees)
    has_open || return (num_blocks > 1, m, rem_bnd_leaves)
    m_open <= 1 && return (false, m, rem_bnd_leaves)
    build_mapped_undirected_csr!(scratch, g, m_open)
    return (!dfs_is_bridgeless!(scratch, m_open), m, rem_bnd_leaves)
end

# Returns `true` if no completion of the partial graph `g` using `remaining_degrees` open
# half-edges can be 2-edge-connected on its interior subgraph. Uses open-supervertex contraction
# and the Eswaran-Tarjan augmentation budget.
function prune_partial_2edge_connected(
    scratch::PruningScratch,
    g::ColoredMultigraph,
    remaining_degrees::AbstractVector{Int};
    boundary_vertices::AbstractVector{<:Integer}=1:0,
)::Bool
    pruned, _, _ = prune_partial_2edge_connected_core!(
        scratch, g, remaining_degrees, boundary_vertices
    )
    return pruned
end

# Returns `true` if no completion of the partial graph `g` using `remaining_degrees` open
# half-edges can be 3-edge-connected. Contracts all boundary-attached and open interior vertices
# into a single supervertex and checks for unrepairable 1-edge or 2-edge cuts in O(V + E).
function prune_partial_3edge_connected(
    scratch::PruningScratch,
    g::ColoredMultigraph,
    remaining_degrees::AbstractVector{Int};
    boundary_vertices::AbstractVector{<:Integer}=1:0,
)::Bool
    pruned, m, rem_bnd_leaves = prune_partial_2edge_connected_core!(
        scratch, g, remaining_degrees, boundary_vertices
    )
    pruned && return true
    n = num_vertices(g)
    (n <= 1 || m <= 1) && return false

    vmap = scratch.vmap
    is_attached = scratch.is_attached

    # If no unplaced boundary leaves remain, every non-attached interior vertex must reach at least
    # 3 non-loop incident interior edges by completion.
    if rem_bnd_leaves == 0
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

    # Contract A ∪ O (boundary-attached or open interior vertices) into supervertex 1.
    _, m_super = contract_supervertex!(
        Val(:attached_or_open), scratch, n, remaining_degrees
    )
    m_super <= 1 && return false
    build_mapped_undirected_csr!(scratch, g, m_super)
    return !is_3_edge_connected!(scratch, m_super)
end

# --- Vertex-augmentation canonical construction path (McKay 1998) ---

function _parse_edge_bounds(edges::Integer)::Tuple{Int,Int}
    value = Int(edges)
    value >= 0 || throw(ArgumentError("Edge counts must be non-negative."))
    return (value, value)
end

function _parse_edge_bounds(edges::AbstractUnitRange{<:Integer})::Tuple{Int,Int}
    lo = Int(first(edges))
    hi = Int(last(edges))
    if lo <= hi && lo < 0
        throw(ArgumentError("Edge counts must be non-negative."))
    end
    return (lo, hi)
end

function _validate_allowed_matrix(allowed::AbstractMatrix{Bool}, num_colors::Int)::BitMatrix
    matrix = BitMatrix(allowed)
    size(matrix) == (num_colors, num_colors) ||
        throw(ArgumentError("allowed must be a square matrix matching the color count."))
    matrix == transpose(matrix) || throw(ArgumentError("allowed must be symmetric."))
    return matrix
end

function _validate_shard(shard::Union{Nothing,Tuple{Int,Int}})::Tuple{Bool,Int,Int}
    shard === nothing && return (false, 0, 1)
    res, modulus = shard
    modulus >= 1 || throw(ArgumentError("shard modulus must be at least 1."))
    0 <= res < modulus || throw(ArgumentError("shard residue must satisfy 0 <= res < mod."))
    return (true, res, modulus)
end

function _validate_shard(shard::Tuple{Integer,Integer})::Tuple{Bool,Int,Int}
    return _validate_shard((Int(shard[1]), Int(shard[2])))
end

# --- Problem types ---

"""
    SimpleGraphs(n; colors, allowed, edges, min_degree, max_degree, min_girth, connectivity)

Generation problem of all undirected simple graphs on `n` vertices up to color-preserving
isomorphism.

`colors` assigns a color in `1:C` to each vertex (every color used; default all 1). `allowed` is
[`AllPairs`](@ref)`()` or a symmetric `C × C` boolean matrix saying which color pairs may be
joined. `edges` is an integer or unit range bounding [`num_edges`](@ref) (default all feasible
counts). `min_degree` and `max_degree` bound every vertex degree, `min_girth` sets the minimum
cycle length (at least 3, default 3), and `connectivity` is `Connected` (default) or
`AnyConnectivity`.

Enumerate graphs with [`foreach_graph`](@ref) or collect canonical representatives with
[`generate_graphs`](@ref). Invalid input raises `ArgumentError`.

# Examples
```jldoctest
julia> length(generate_graphs(SimpleGraphs(5)))
21

julia> length(generate_graphs(SimpleGraphs(5; min_girth=4)))
6
```
"""
struct SimpleGraphs{A<:Union{AllPairs,BitMatrix}}
    n::Int
    colors::Vector{Int}
    allowed::A
    min_edges::Int
    max_edges::Int
    min_degree::Int
    max_degree::Int
    min_girth::Int
    connectivity::Connectivity
end

function SimpleGraphs(
    n::Integer;
    colors::AbstractVector{<:Integer}=ones(Int, max(0, Int(n))),
    allowed::Union{AllPairs,AbstractMatrix{Bool}}=AllPairs(),
    edges::Union{Integer,AbstractUnitRange{<:Integer}}=0:div(
        max(0, Int(n)) * max(0, Int(n) - 1), 2
    ),
    min_degree::Integer=0,
    max_degree::Integer=max(0, Int(n) - 1),
    min_girth::Integer=3,
    connectivity::Connectivity=Connected,
)
    n_int = Int(n)
    n_int >= 0 || throw(ArgumentError("The vertex count must be non-negative."))
    color_vec = collect(Int, colors)
    num_colors = _check_problem_colors(color_vec, n_int)
    min_e, max_e = _parse_edge_bounds(edges)
    min_d = Int(min_degree)
    max_d = Int(max_degree)
    min_d >= 0 || throw(ArgumentError("min_degree must be non-negative."))
    max_d >= 0 || throw(ArgumentError("max_degree must be non-negative."))
    girth = Int(min_girth)
    girth >= 3 || throw(ArgumentError("min_girth must be at least 3."))
    if allowed isa AllPairs
        return SimpleGraphs{AllPairs}(
            n_int, color_vec, AllPairs(), min_e, max_e, min_d, max_d, girth, connectivity
        )
    end
    matrix = _validate_allowed_matrix(allowed, num_colors)
    return SimpleGraphs{BitMatrix}(
        n_int, color_vec, matrix, min_e, max_e, min_d, max_d, girth, connectivity
    )
end

vertex_colors(p::SimpleGraphs)::Vector{Int} = copy(p.colors)
function allowed_pairs(p::SimpleGraphs{AllPairs})::BitMatrix
    num_colors = isempty(p.colors) ? 0 : maximum(p.colors)
    return trues(num_colors, num_colors)
end
allowed_pairs(p::SimpleGraphs{BitMatrix})::BitMatrix = copy(p.allowed)

"""
    BipartiteGraphs(n1, n2; edges, min_degree, max_degree, min_girth, connectivity)

Construct a [`SimpleGraphs`](@ref)`{BitMatrix}` problem for bipartite graphs with parts of sizes
`n1` (color 1) and `n2` (color 2), preserving the two color classes.

`edges` defaults to `0:(n1 * n2)`, `max_degree` to `max(n1, n2)`, `min_girth` to 4, and
`connectivity` to `Connected`. Invalid input raises `ArgumentError`.

# Examples
```jldoctest
julia> length(generate_graphs(BipartiteGraphs(2, 3)))
4
```
"""
function BipartiteGraphs(
    n1::Integer,
    n2::Integer;
    edges::Union{Integer,AbstractUnitRange{<:Integer}}=0:(max(0, Int(n1)) * max(0, Int(n2))),
    min_degree::Integer=0,
    max_degree::Integer=max(0, Int(n1), Int(n2)),
    min_girth::Integer=4,
    connectivity::Connectivity=Connected,
)::SimpleGraphs{BitMatrix}
    a = Int(n1)
    b = Int(n2)
    (a >= 0 && b >= 0) || throw(ArgumentError("Part sizes must be non-negative."))
    total = a + b
    if a > 0 && b > 0
        color_vec = Vector{Int}(undef, total)
        @inbounds for idx in 1:a
            color_vec[idx] = 1
        end
        @inbounds for idx in (a + 1):total
            color_vec[idx] = 2
        end
        matrix = BitMatrix(Bool[false true; true false])
    elseif total > 0
        color_vec = ones(Int, total)
        matrix = falses(1, 1)
    else
        color_vec = Int[]
        matrix = falses(0, 0)
    end
    return SimpleGraphs(
        total;
        colors=color_vec,
        allowed=matrix,
        edges=edges,
        min_degree=min_degree,
        max_degree=max_degree,
        min_girth=min_girth,
        connectivity=connectivity,
    )
end

"""
    Multigraphs(n; colors, allowed, edges, max_multiplicity, allow_loops, min_degree, max_degree, connectivity)

Generation problem of all undirected multigraphs on `n` vertices up to color-preserving
isomorphism.

`colors` assigns a color in `1:C` to each vertex (every color used; default all 1). `allowed` is
[`AllPairs`](@ref)`()` or a symmetric `C × C` boolean matrix. Each distinct non-loop edge has
multiplicity in `1:max_multiplicity` (default `max_multiplicity = 2`). When `allow_loops = true`
(default `false`), each vertex `v` whose color allows self-edges (`allowed[c, c]`) may carry
`0:max_multiplicity` self-loops; each loop adds 1 to [`num_edges`](@ref) and 2 to the vertex
degree. `edges`, `min_degree`, `max_degree`, and `connectivity` bound total edge count, vertex
degrees, and connectivity.

Enumerate graphs with [`foreach_graph`](@ref) or collect canonical representatives with
[`generate_graphs`](@ref). Invalid input raises `ArgumentError`.

# Examples
```jldoctest
julia> length(generate_graphs(Multigraphs(3; edges=3, max_multiplicity=2)))
2
```
"""
struct Multigraphs{A<:Union{AllPairs,BitMatrix}}
    n::Int
    colors::Vector{Int}
    allowed::A
    min_edges::Int
    max_edges::Int
    max_multiplicity::Int
    allow_loops::Bool
    min_degree::Int
    max_degree::Int
    connectivity::Connectivity
end

function Multigraphs(
    n::Integer;
    colors::AbstractVector{<:Integer}=ones(Int, max(0, Int(n))),
    allowed::Union{AllPairs,AbstractMatrix{Bool}}=AllPairs(),
    max_multiplicity::Integer=2,
    allow_loops::Bool=false,
    edges::Union{Integer,AbstractUnitRange{<:Integer}}=0:(max(1, Int(max_multiplicity)) * (div(max(0, Int(n)) * max(0, Int(n) - 1), 2) + (if allow_loops
        max(0, Int(n))
    else
        0
    end))),
    min_degree::Integer=0,
    max_degree::Integer=max(1, Int(max_multiplicity)) *
                        (max(0, Int(n) - 1) + (allow_loops ? 2 : 0)),
    connectivity::Connectivity=Connected,
)
    n_int = Int(n)
    n_int >= 0 || throw(ArgumentError("The vertex count must be non-negative."))
    mult_cap = Int(max_multiplicity)
    mult_cap >= 1 || throw(ArgumentError("max_multiplicity must be at least 1."))
    color_vec = collect(Int, colors)
    num_colors = _check_problem_colors(color_vec, n_int)
    min_e, max_e = _parse_edge_bounds(edges)
    min_d = Int(min_degree)
    max_d = Int(max_degree)
    min_d >= 0 || throw(ArgumentError("min_degree must be non-negative."))
    max_d >= 0 || throw(ArgumentError("max_degree must be non-negative."))
    if allowed isa AllPairs
        return Multigraphs{AllPairs}(
            n_int,
            color_vec,
            AllPairs(),
            min_e,
            max_e,
            mult_cap,
            allow_loops,
            min_d,
            max_d,
            connectivity,
        )
    end
    matrix = _validate_allowed_matrix(allowed, num_colors)
    return Multigraphs{BitMatrix}(
        n_int,
        color_vec,
        matrix,
        min_e,
        max_e,
        mult_cap,
        allow_loops,
        min_d,
        max_d,
        connectivity,
    )
end

vertex_colors(p::Multigraphs)::Vector{Int} = copy(p.colors)
function allowed_pairs(p::Multigraphs{AllPairs})::BitMatrix
    num_colors = isempty(p.colors) ? 0 : maximum(p.colors)
    return trues(num_colors, num_colors)
end
allowed_pairs(p::Multigraphs{BitMatrix})::BitMatrix = copy(p.allowed)

# --- Precomputed hereditary plan for SimpleGraphs ---

struct _SimpleCCPPlan
    n::Int
    colors::Vector{Int}
    allowed::BitMatrix
    min_edges::Int
    max_edges::Int
    min_degree::Int
    max_degree::Int
    min_girth::Int
    connectivity::Connectivity
    connected_mode::Bool
    min_edges_at::Vector{Int}
    future_allowed::Matrix{Int}
    max_comp_merges::Vector{Int}
    same_color_mask::Vector{UInt64}
    allowed_prev_mask::Vector{UInt64}
    k_split::Int
end

function _choose_split_depth(n::Int)::Int
    n <= 4 && return n
    n == 5 && return 4
    n == 6 && return 5
    return n - 2
end

function _build_simple_plan(p::SimpleGraphs)::Tuple{Bool,_SimpleCCPPlan}
    n = p.n
    sorted_colors = sort(p.colors)
    num_colors = isempty(sorted_colors) ? 0 : sorted_colors[end]
    allowed = if p.allowed isa AllPairs
        trues(num_colors, num_colors)
    else
        copy(p.allowed)
    end
    max_possible_edges = div(n * max(0, n - 1), 2)
    eff_max_degree = min(p.max_degree, max(0, n - 1))
    eff_min_degree =
        (p.connectivity == Connected && n >= 2) ? max(p.min_degree, 1) : p.min_degree
    eff_min_edges = max(p.min_edges, cld(n * eff_min_degree, 2))
    if p.connectivity == Connected && n >= 2
        eff_min_edges = max(eff_min_edges, n - 1)
    end
    eff_max_edges = min(p.max_edges, max_possible_edges, div(n * eff_max_degree, 2))

    connected_mode = (p.connectivity == Connected) && (num_colors <= 1)

    d_max = Vector{Int}(undef, n)
    @inbounds for k in 1:n
        ck = sorted_colors[k]
        avail = 0
        for u in 1:(k - 1)
            allowed[sorted_colors[u], ck] && (avail += 1)
        end
        d_max[k] = min(eff_max_degree, avail)
    end

    min_edges_at = Vector{Int}(undef, n)
    max_comp_merges = Vector{Int}(undef, n)
    if n > 0
        rem_edges = 0
        rem_merges = 0
        @inbounds for k in n:-1:1
            min_edges_at[k] = eff_min_edges - rem_edges
            max_comp_merges[k] = rem_merges
            rem_edges += d_max[k]
            rem_merges += max(0, d_max[k] - 1)
        end
    end

    future_allowed = zeros(Int, n, num_colors)
    @inbounds for k in (n - 1):-1:1
        cnxt = sorted_colors[k + 1]
        for c in 1:num_colors
            future_allowed[k, c] = future_allowed[k + 1, c] + (allowed[c, cnxt] ? 1 : 0)
        end
    end

    same_color_mask = zeros(UInt64, n)
    allowed_prev_mask = zeros(UInt64, n)
    if n <= 64
        @inbounds for k in 1:n
            ck = sorted_colors[k]
            sm = UInt64(0)
            am = UInt64(0)
            for u in 1:(k - 1)
                cu = sorted_colors[u]
                bit = UInt64(1) << (u - 1)
                cu == ck && (sm |= bit)
                allowed[cu, ck] && (am |= bit)
            end
            same_color_mask[k] = sm
            allowed_prev_mask[k] = am
        end
    end

    k_split = _choose_split_depth(n)
    plan = _SimpleCCPPlan(
        n,
        sorted_colors,
        allowed,
        eff_min_edges,
        eff_max_edges,
        eff_min_degree,
        eff_max_degree,
        p.min_girth,
        p.connectivity,
        connected_mode,
        min_edges_at,
        future_allowed,
        max_comp_merges,
        same_color_mask,
        allowed_prev_mask,
        k_split,
    )

    feasible = eff_min_edges <= eff_max_edges && eff_min_degree <= eff_max_degree
    if feasible && n > 0
        feasible =
            (min_edges_at[1] <= 0) &&
            (future_allowed[1, sorted_colors[1]] >= eff_min_degree)
    end
    return (feasible, plan)
end

# --- Fast bitset graph utilities (n <= 64) ---

function _colored_graph_from_adj64(
    adj::Vector{UInt64}, colors::Vector{Int}, n::Int, num_edges::Int
)::ColoredGraph
    offsets = Vector{Int}(undef, n + 1)
    targets = Vector{Int}(undef, num_edges)
    edge_colors = ones(Int, num_edges)
    multiplicities = ones(Int, num_edges)
    pos = 1
    @inbounds for u in 1:n
        offsets[u] = pos
        upper = u < 64 ? (adj[u] & (~UInt64(0) << u)) : UInt64(0)
        while !iszero(upper)
            v = trailing_zeros(upper) + 1
            upper &= upper - UInt64(1)
            targets[pos] = v
            pos += 1
        end
    end
    @inbounds offsets[n + 1] = pos
    return ColoredGraph(
        copy(colors), offsets, targets, edge_colors, multiplicities, num_edges
    )
end

@inline function _is_connected_without64(adj::Vector{UInt64}, k::Int, skip::Int)::Bool
    k <= 2 && return true
    skip_bit = UInt64(1) << (skip - 1)
    target = (_pb_all_mask(UInt64, k)) & ~skip_bit
    start = skip == 1 ? 2 : 1
    visited = UInt64(1) << (start - 1)
    frontier = visited
    @inbounds while !iszero(frontier)
        next_front = UInt64(0)
        fw = frontier
        while !iszero(fw)
            v = trailing_zeros(fw) + 1
            fw &= fw - UInt64(1)
            next_front |= adj[v]
        end
        frontier = (next_front & target) & ~visited
        visited |= frontier
        visited == target && return true
    end
    return visited == target
end

@inline function _count_components64(adj::Vector{UInt64}, k::Int)::Int
    k == 0 && return 0
    remaining = _pb_all_mask(UInt64, k)
    count = 0
    @inbounds while !iszero(remaining)
        count += 1
        start_bit = remaining & (~remaining + UInt64(1))
        visited = start_bit
        frontier = start_bit
        while !iszero(frontier)
            next_front = UInt64(0)
            fw = frontier
            while !iszero(fw)
                v = trailing_zeros(fw) + 1
                fw &= fw - UInt64(1)
                next_front |= adj[v]
            end
            frontier = (next_front & remaining) & ~visited
            visited |= frontier
        end
        remaining &= ~visited
    end
    return count
end

@inline function _local_vertex_score64(
    adj::Vector{UInt64}, deg::Vector{Int}, colors::Vector{Int}, v::Int
)::UInt64
    s1 = UInt64(0)
    s2 = UInt64(0)
    sc = UInt64(0)
    nb = @inbounds adj[v]
    @inbounds while !iszero(nb)
        w = trailing_zeros(nb) + 1
        nb &= nb - UInt64(1)
        dw = UInt64(deg[w])
        s1 += dw
        s2 += dw * dw
        sc += UInt64(colors[w]) * (dw + UInt64(1))
    end
    return (s1 << 42) | ((s2 & UInt64(0x1fffff)) << 21) | (sc & UInt64(0x1fffff))
end

@inline function _apply_perm_mask64(mask::UInt64, perm::Vector{Int})::UInt64
    out = UInt64(0)
    m = mask
    @inbounds while !iszero(m)
        v = trailing_zeros(m) + 1
        m &= m - UInt64(1)
        out |= UInt64(1) << (perm[v] - 1)
    end
    return out
end

# --- Workspace for n <= 64 vertex-augmentation CCP ---

mutable struct _CCPWorkspace64
    canon_ws::CanonicalizationWorkspace
    adj::Vector{UInt64}
    deg::Vector{Int}
    forbid_levels::Vector{Vector{UInt64}}
    twin_tail_levels::Vector{Vector{UInt64}}
    twin_class_masks::Vector{Vector{UInt64}}
    twin_prefix_offsets::Vector{Vector{Int}}
    twin_prefix_table::Vector{Vector{UInt64}}
    twin_id::Vector{Int}
    twin_rep::Vector{Int}
    quotient_gens_levels::Vector{Vector{Vector{Int}}}
    orbit_queue::Vector{UInt64}
    orbit_seen::Set{UInt64}
    disc::Vector{Int}
    low::Vector{Int}
    tparent::Vector{Int}
    titer::Vector{UInt64}
    tstack::Vector{Int}
    tchild_count::Vector{Int}
    cand_r1::Vector{Int}
    cand_r2::Vector{Int}
    frontier_counter::Int
end

function _CCPWorkspace64(n::Int)
    cap = max(n, 2)
    canon_ws = CanonicalizationWorkspace()
    _reserve!(canon_ws, cap)
    _ensure_packed64!(canon_ws.kernels[1])
    forbid_levels = Vector{Vector{UInt64}}(undef, cap)
    twin_tail_levels = Vector{Vector{UInt64}}(undef, cap)
    twin_class_masks = Vector{Vector{UInt64}}(undef, cap)
    twin_prefix_offsets = Vector{Vector{Int}}(undef, cap)
    twin_prefix_table = Vector{Vector{UInt64}}(undef, cap)
    quotient_gens_levels = Vector{Vector{Vector{Int}}}(undef, cap)
    @inbounds for i in 1:cap
        forbid_levels[i] = zeros(UInt64, cap)
        twin_tail_levels[i] = zeros(UInt64, cap)
        twin_class_masks[i] = UInt64[]
        twin_prefix_offsets[i] = Int[]
        twin_prefix_table[i] = UInt64[]
        quotient_gens_levels[i] = Vector{Vector{Int}}()
    end
    return _CCPWorkspace64(
        canon_ws,
        zeros(UInt64, cap),
        zeros(Int, cap),
        forbid_levels,
        twin_tail_levels,
        twin_class_masks,
        twin_prefix_offsets,
        twin_prefix_table,
        zeros(Int, cap),
        zeros(Int, cap),
        quotient_gens_levels,
        UInt64[],
        Set{UInt64}(),
        zeros(Int, cap),
        zeros(Int, cap),
        zeros(Int, cap),
        zeros(UInt64, cap),
        zeros(Int, cap),
        zeros(Int, cap),
        Int[],
        Int[],
        0,
    )
end

# Iterative Tarjan articulation-point detector returning the bitmask of non-cut-vertices.
function _noncut_mask_tarjan64!(ws::_CCPWorkspace64, k::Int)::UInt64
    k <= 2 && return _pb_all_mask(UInt64, k)
    adj = ws.adj
    disc = ws.disc
    low = ws.low
    tparent = ws.tparent
    titer = ws.titer
    tstack = ws.tstack
    tchild_count = ws.tchild_count
    @inbounds for v in 1:k
        disc[v] = 0
        tparent[v] = 0
        tchild_count[v] = 0
    end
    cut_mask = UInt64(0)
    timer = 1
    @inbounds begin
        disc[1] = 1
        low[1] = 1
        titer[1] = adj[1]
        tstack[1] = 1
    end
    top = 1
    @inbounds while top > 0
        u = tstack[top]
        rem = titer[u]
        if !iszero(rem)
            v = trailing_zeros(rem) + 1
            titer[u] = rem & (rem - UInt64(1))
            if disc[v] == 0
                tparent[v] = u
                tchild_count[u] += 1
                timer += 1
                disc[v] = timer
                low[v] = timer
                titer[v] = adj[v]
                top += 1
                tstack[top] = v
            elseif v != tparent[u]
                dv = disc[v]
                dv < low[u] && (low[u] = dv)
            end
        else
            top -= 1
            p = tparent[u]
            if p != 0
                lu = low[u]
                lu < low[p] && (low[p] = lu)
                if p != 1 && lu >= disc[p]
                    cut_mask |= UInt64(1) << (p - 1)
                end
            end
        end
    end
    @inbounds if tchild_count[1] > 1
        cut_mask |= UInt64(1)
    end
    return _pb_all_mask(UInt64, k) & ~cut_mask
end

function _packed_canon_and_aut64!(
    ws::_CCPWorkspace64,
    k::Int,
    colors::Vector{Int},
    find_canonical::Bool,
    record_gens::Bool,
)::Int
    kernel = ws.canon_ws.kernels[1]
    buffer = ws.canon_ws.buffers[1]
    general = kernel.general
    p64 = _ensure_packed64!(kernel)
    out_rows = p64.out_rows
    adj = ws.adj
    deg = ws.deg
    max_deg = 0
    @inbounds for v in 1:k
        out_rows[v] = adj[v]
        dv = deg[v]
        dv > max_deg && (max_deg = dv)
    end
    p64.symmetric = true
    p64.max_out_degree = max_deg
    p64.n = k

    general.recording = record_gens
    general.find_canonical = find_canonical
    general.known_twin_free = false
    record_gens && _clear_recorded!(general)
    try
        _canonicalize_directed_packed!(buffer, general, p64, k, view(colors, 1:k))
    finally
        general.recording = false
        general.find_canonical = true
        general.known_twin_free = false
    end
    return buffer.automorphism_order
end

function _extract_gens_from_ws64(
    ws::_CCPWorkspace64, k::Int, order::Int
)::Vector{Vector{Int}}
    isone(order) && return Vector{Vector{Int}}()
    general = ws.canon_ws.kernels[1].general
    rec_off = general.recorded_offsets
    rec_dom = general.recorded_domain
    rec_img = general.recorded_images
    ngens = length(rec_off) - 1
    ngens <= 0 && return Vector{Vector{Int}}()
    out = Vector{Vector{Int}}()
    sizehint!(out, ngens)
    @inbounds for gidx in 1:ngens
        lo = rec_off[gidx]
        hi = rec_off[gidx + 1] - 1
        hi < lo && continue
        p = collect(1:k)
        moved = false
        for idx in lo:hi
            u = Int(rec_dom[idx])
            v = Int(rec_img[idx])
            if 1 <= u <= k && u != v
                p[u] = v
                moved = true
            end
        end
        moved && push!(out, p)
    end
    return out
end

# Compute twin equivalence classes on vertices 1:m and quotient generators modulo the normal
# twin-permutation subgroup.
function _prepare_twins_and_quotient64!(
    ws::_CCPWorkspace64, k::Int, m::Int, colors::Vector{Int}, gens::Vector{Vector{Int}}
)::Int
    tail_masks = ws.twin_tail_levels[k]
    c_masks = ws.twin_class_masks[k]
    p_offsets = ws.twin_prefix_offsets[k]
    p_table = ws.twin_prefix_table[k]
    q_gens = ws.quotient_gens_levels[k]
    empty!(c_masks)
    empty!(p_offsets)
    empty!(p_table)
    empty!(q_gens)
    @inbounds for u in 1:m
        tail_masks[u] = UInt64(0)
    end
    isempty(gens) && return 0

    adj = ws.adj
    twin_id = ws.twin_id
    twin_rep = ws.twin_rep
    num_classes = 0
    @inbounds for u in 1:m
        au = adj[u]
        au_closed = au | (UInt64(1) << (u - 1))
        cu = colors[u]
        found = 0
        for cid in 1:num_classes
            r = twin_rep[cid]
            colors[r] == cu || continue
            ar = adj[r]
            if au == ar || au_closed == (ar | (UInt64(1) << (r - 1)))
                found = cid
                break
            end
        end
        if found == 0
            num_classes += 1
            twin_rep[num_classes] = u
            twin_id[u] = num_classes
        else
            twin_id[u] = found
        end
    end

    # Build tail masks and non-trivial twin class normalization tables.
    n_nontrivial = 0
    @inbounds for cid in 1:num_classes
        cmask = UInt64(0)
        cnt = 0
        for u in 1:m
            if twin_id[u] == cid
                cmask |= UInt64(1) << (u - 1)
                cnt += 1
            end
        end
        cnt >= 2 || continue
        n_nontrivial += 1
        push!(c_masks, cmask)
        push!(p_offsets, length(p_table))
        prefix = UInt64(0)
        rem = cmask
        while !iszero(rem)
            v = trailing_zeros(rem) + 1
            v_bit = UInt64(1) << (v - 1)
            rem &= ~v_bit
            tail_masks[v] = rem
            prefix |= v_bit
            push!(p_table, prefix)
        end
    end

    # Keep only generators that move at least one vertex across distinct twin classes.
    @inbounds for g in gens
        crosses = false
        for u in 1:m
            if twin_id[g[u]] != twin_id[u]
                crosses = true
                break
            end
        end
        crosses && push!(q_gens, g)
    end
    return n_nontrivial
end

@inline function _twin_normalize64(
    mask::UInt64,
    n_nontrivial::Int,
    c_masks::Vector{UInt64},
    p_offsets::Vector{Int},
    p_table::Vector{UInt64},
)::UInt64
    out = mask
    @inbounds for ci in 1:n_nontrivial
        cm = c_masks[ci]
        sub = out & cm
        if !iszero(sub)
            r = count_ones(sub)
            out = (out & ~cm) | p_table[p_offsets[ci] + r]
        end
    end
    return out
end

function _is_orbit_min_subset64!(
    ws::_CCPWorkspace64, subset::UInt64, k::Int, n_nontrivial::Int
)::Bool
    q_gens = ws.quotient_gens_levels[k]
    isempty(q_gens) && return true
    c_masks = ws.twin_class_masks[k]
    p_offsets = ws.twin_prefix_offsets[k]
    p_table = ws.twin_prefix_table[k]

    # Quick single-step check against generators before touching the BFS set.
    @inbounds for g in q_gens
        nxt = _apply_perm_mask64(subset, g)
        if n_nontrivial > 0
            nxt = _twin_normalize64(nxt, n_nontrivial, c_masks, p_offsets, p_table)
        end
        nxt < subset && return false
    end

    queue = ws.orbit_queue
    seen = ws.orbit_seen
    empty!(queue)
    empty!(seen)
    push!(queue, subset)
    push!(seen, subset)
    head = 1
    @inbounds while head <= length(queue)
        cur = queue[head]
        head += 1
        for g in q_gens
            nxt = _apply_perm_mask64(cur, g)
            if n_nontrivial > 0
                nxt = _twin_normalize64(nxt, n_nontrivial, c_masks, p_offsets, p_table)
            end
            nxt < subset && return false
            if !(nxt in seen)
                push!(seen, nxt)
                push!(queue, nxt)
            end
        end
    end
    return true
end

function _precompute_girth_forbid64!(ws::_CCPWorkspace64, k::Int, m::Int, min_girth::Int)
    forbid = ws.forbid_levels[k]
    adj = ws.adj
    if min_girth <= 3
        @inbounds for u in 1:m
            forbid[u] = UInt64(0)
        end
        return nothing
    elseif min_girth == 4
        @inbounds for u in 1:m
            forbid[u] = adj[u]
        end
        return nothing
    end
    # General girth g >= 5: forbid all vertices within BFS distance <= g - 3 of u.
    max_dist = min_girth - 3
    @inbounds for u in 1:m
        visited = UInt64(1) << (u - 1)
        frontier = adj[u]
        visited |= frontier
        step = 1
        while step < max_dist && !iszero(frontier)
            next_front = UInt64(0)
            fw = frontier
            while !iszero(fw)
                w = trailing_zeros(fw) + 1
                fw &= fw - UInt64(1)
                next_front |= adj[w]
            end
            frontier = next_front & ~visited
            visited |= frontier
            step += 1
        end
        forbid[u] = visited & ~(UInt64(1) << (u - 1))
    end
    return nothing
end

# --- Frontier snapshots for deterministic multi-threading ---

struct _FrontierNode64
    k::Int
    num_edges::Int
    nc_mask::UInt64
    adj::Vector{UInt64}
    deg::Vector{Int}
    gens::Vector{Vector{Int}}
    has_aut::Bool
    aut_order::Int
end

# --- Leaf handlers (concrete functor structs for strict type stability) ---

struct _EmitSimpleCallback{F}
    f::F
end

@inline function (cb::_EmitSimpleCallback)(
    ws::_CCPWorkspace64,
    plan::_SimpleCCPPlan,
    num_edges::Int,
    ::Bool,
    ::Int,
    ::Vector{Vector{Int}},
)::Nothing
    g = _colored_graph_from_adj64(ws.adj, plan.colors, plan.n, num_edges)
    cb.f(canonical_form(g, canonicalize!(ws.canon_ws, g)))
    return nothing
end

struct _CollectSimpleCanonical
    out::Vector{ColoredGraph}
end

@inline function (cb::_CollectSimpleCanonical)(
    ws::_CCPWorkspace64,
    plan::_SimpleCCPPlan,
    num_edges::Int,
    ::Bool,
    ::Int,
    ::Vector{Vector{Int}},
)::Nothing
    g = _colored_graph_from_adj64(ws.adj, plan.colors, plan.n, num_edges)
    push!(cb.out, canonical_form(g, canonicalize!(ws.canon_ws, g)))
    return nothing
end

struct _FrontierCollector64
    nodes::Vector{_FrontierNode64}
end

# --- Core recursive McKay CCP search (n <= 64) ---

function _test_and_recurse64!(
    ws::_CCPWorkspace64,
    plan::_SimpleCCPPlan,
    k::Int,
    subset::UInt64,
    d::Int,
    cur_edges::Int,
    nc_X::UInt64,
    n_nontrivial::Int,
    has_shard::Bool,
    shard_res::Int,
    shard_mod::Int,
    collect_frontier::Bool,
    frontier_sink::Union{Nothing,_FrontierCollector64},
    leaf_cb::CB,
    need_leaf_aut::Bool,
)::Nothing where {CB}
    # Step 1: Parent-automorphism orbit deduplication.
    _is_orbit_min_subset64!(ws, subset, k, n_nontrivial) || return nothing

    m = k - 1
    adj = ws.adj
    deg = ws.deg
    colors = plan.colors
    bit_k = UInt64(1) << (k - 1)
    new_edges = cur_edges + d

    # Step 2: Apply vertex k with neighborhood `subset`.
    @inbounds begin
        adj[k] = subset
        deg[k] = d
        rem = subset
        while !iszero(rem)
            u = trailing_zeros(rem) + 1
            rem &= rem - UInt64(1)
            adj[u] |= bit_k
            deg[u] += 1
        end
    end

    # Step 3: Connectivity feasibility for multi-colored Connected graphs.
    accepted = true
    if plan.connectivity == Connected && !plan.connected_mode
        ncomp = _count_components64(adj, k)
        if ncomp - 1 > @inbounds plan.max_comp_merges[k]
            accepted = false
        end
    end

    # Step 4: Tiered McKay canonical deletion test (Tier 0a -> Tier 0b -> Tier 1/2).
    has_aut = false
    aut_order = 1
    gens_Y = Vector{Vector{Int}}()

    if accepted
        cand_r1 = ws.cand_r1
        empty!(cand_r1)
        if plan.connected_mode
            if k == 2
                push!(cand_r1, 1)
                push!(cand_r1, 2)
            else
                known_nc = d >= 2 ? nc_X : (nc_X & ~subset)
                rem_nc = known_nc
                @inbounds while !iszero(rem_nc)
                    v = trailing_zeros(rem_nc) + 1
                    rem_nc &= rem_nc - UInt64(1)
                    dv = deg[v]
                    if dv > d
                        accepted = false
                        break
                    elseif dv == d
                        push!(cand_r1, v)
                    end
                end
                if accepted
                    # Check vertices that were cut-vertices of X; only those with deg >= d matter.
                    cut_X = _pb_all_mask(UInt64, m) & ~nc_X
                    @inbounds while !iszero(cut_X)
                        u = trailing_zeros(cut_X) + 1
                        cut_X &= cut_X - UInt64(1)
                        du = deg[u]
                        du < d && continue
                        if _is_connected_without64(adj, k, u)
                            if du > d
                                accepted = false
                                break
                            else
                                push!(cand_r1, u)
                            end
                        end
                    end
                end
                accepted && push!(cand_r1, k)
            end
        else
            rem_same = @inbounds plan.same_color_mask[k]
            @inbounds while !iszero(rem_same)
                v = trailing_zeros(rem_same) + 1
                rem_same &= rem_same - UInt64(1)
                dv = deg[v]
                if dv > d
                    accepted = false
                    break
                elseif dv == d
                    push!(cand_r1, v)
                end
            end
            accepted && push!(cand_r1, k)
        end

        # Tier 0b: Neighbor-degree local invariant on ties in R_1(Y).
        if accepted && length(cand_r1) > 1
            cand_r2 = ws.cand_r2
            empty!(cand_r2)
            score_k = _local_vertex_score64(adj, deg, colors, k)
            @inbounds for idx in 1:(length(cand_r1) - 1)
                v = cand_r1[idx]
                sv = _local_vertex_score64(adj, deg, colors, v)
                if sv > score_k
                    accepted = false
                    break
                elseif sv == score_k
                    push!(cand_r2, v)
                end
            end
            if accepted && !isempty(cand_r2)
                push!(cand_r2, k)
                # Tier 1/2: Exact canonicalization + automorphism orbit test.
                # Recording mode guarantees `orbit_parent` is populated for every vertex.
                record_now = (k < plan.n) || need_leaf_aut
                aut_order = _packed_canon_and_aut64!(ws, k, colors, true, true)
                has_aut = true
                buffer = ws.canon_ws.buffers[1]
                general = ws.canon_ws.kernels[1].general
                best_rank = -1
                best_v = 0
                @inbounds for v in cand_r2
                    rk = buffer.old_to_canonical[v]
                    if rk > best_rank
                        best_rank = rk
                        best_v = v
                    end
                end
                if isone(aut_order)
                    accepted = (best_v == k)
                else
                    accepted =
                        _directed_orbit_root(general, best_v) ==
                        _directed_orbit_root(general, k)
                end
                if accepted && record_now
                    gens_Y = _extract_gens_from_ws64(ws, k, aut_order)
                end
            end
        end
    end

    # Step 5: Handle accepted child Y.
    if accepted
        pass_shard = true
        if k == plan.k_split
            idx = ws.frontier_counter
            ws.frontier_counter = idx + 1
            if has_shard && (idx % shard_mod != shard_res)
                pass_shard = false
            end
        end

        if pass_shard
            if collect_frontier && k == plan.k_split
                nc_Y = if (plan.connected_mode && k < plan.n)
                    _noncut_mask_tarjan64!(ws, k)
                else
                    UInt64(0)
                end
                if k < plan.n && !has_aut
                    aut_order = _packed_canon_and_aut64!(ws, k, colors, false, true)
                    gens_Y = _extract_gens_from_ws64(ws, k, aut_order)
                    has_aut = true
                end
                if frontier_sink !== nothing
                    push!(
                        frontier_sink.nodes,
                        _FrontierNode64(
                            k,
                            new_edges,
                            nc_Y,
                            adj[1:k],
                            deg[1:k],
                            gens_Y,
                            has_aut,
                            aut_order,
                        ),
                    )
                end
            elseif k == plan.n
                leaf_cb(ws, plan, new_edges, has_aut, aut_order, gens_Y)
            else
                nc_Y = plan.connected_mode ? _noncut_mask_tarjan64!(ws, k) : UInt64(0)
                if !has_aut
                    aut_order = _packed_canon_and_aut64!(ws, k, colors, false, true)
                    gens_Y = _extract_gens_from_ws64(ws, k, aut_order)
                end
                _expand_node64!(
                    ws,
                    plan,
                    k + 1,
                    new_edges,
                    nc_Y,
                    gens_Y,
                    has_shard,
                    shard_res,
                    shard_mod,
                    collect_frontier,
                    frontier_sink,
                    leaf_cb,
                    need_leaf_aut,
                )
            end
        end
    end

    # Step 6: Undo vertex k cleanly.
    @inbounds begin
        adj[k] = UInt64(0)
        deg[k] = 0
        rem = subset
        while !iszero(rem)
            u = trailing_zeros(rem) + 1
            rem &= rem - UInt64(1)
            adj[u] &= ~bit_k
            deg[u] -= 1
        end
    end
    return nothing
end

function _choose_subsets64!(
    ws::_CCPWorkspace64,
    plan::_SimpleCCPPlan,
    k::Int,
    need::Int,
    avail::UInt64,
    chosen::UInt64,
    target_d::Int,
    cur_edges::Int,
    nc_X::UInt64,
    n_nontrivial::Int,
    base_deficit::Int,
    under_min_mask::UInt64,
    has_shard::Bool,
    shard_res::Int,
    shard_mod::Int,
    collect_frontier::Bool,
    frontier_sink::Union{Nothing,_FrontierCollector64},
    leaf_cb::CB,
    need_leaf_aut::Bool,
)::Nothing where {CB}
    if need == 0
        # Hereditary min_degree deficit check: |E(Y)| + E_needed(Y) <= max_edges.
        if base_deficit > 0 || target_d < plan.min_degree
            new_deficit =
                base_deficit - count_ones(chosen & under_min_mask) +
                max(0, plan.min_degree - target_d)
            cur_edges + target_d + new_deficit <= plan.max_edges || return nothing
        end
        _test_and_recurse64!(
            ws,
            plan,
            k,
            chosen,
            target_d,
            cur_edges,
            nc_X,
            n_nontrivial,
            has_shard,
            shard_res,
            shard_mod,
            collect_frontier,
            frontier_sink,
            leaf_cb,
            need_leaf_aut,
        )
        return nothing
    end
    count_ones(avail) < need && return nothing

    forbid = ws.forbid_levels[k]
    twin_tail = ws.twin_tail_levels[k]
    rem = avail
    @inbounds while count_ones(rem) >= need
        u = trailing_zeros(rem) + 1
        u_bit = UInt64(1) << (u - 1)
        rem &= ~u_bit
        # Branch 1: include u in subset (exclude girth conflicts).
        next_avail = plan.min_girth >= 4 ? (rem & ~forbid[u]) : rem
        _choose_subsets64!(
            ws,
            plan,
            k,
            need - 1,
            next_avail,
            chosen | u_bit,
            target_d,
            cur_edges,
            nc_X,
            n_nontrivial,
            base_deficit,
            under_min_mask,
            has_shard,
            shard_res,
            shard_mod,
            collect_frontier,
            frontier_sink,
            leaf_cb,
            need_leaf_aut,
        )
        # Branch 2: exclude u -> skip all later vertices in the same twin class.
        if n_nontrivial > 0
            rem &= ~twin_tail[u]
        end
    end
    return nothing
end

function _expand_node64!(
    ws::_CCPWorkspace64,
    plan::_SimpleCCPPlan,
    k::Int,
    cur_edges::Int,
    nc_X::UInt64,
    gens_X::Vector{Vector{Int}},
    has_shard::Bool,
    shard_res::Int,
    shard_mod::Int,
    collect_frontier::Bool,
    frontier_sink::Union{Nothing,_FrontierCollector64},
    leaf_cb::CB,
    need_leaf_aut::Bool,
)::Nothing where {CB}
    m = k - 1
    deg = ws.deg
    colors = plan.colors

    # Eligible neighbors in 1:m.
    allowed_prev = @inbounds plan.allowed_prev_mask[k]
    base_avail = UInt64(0)
    mandatory_mask = UInt64(0)
    base_deficit = 0
    under_min_mask = UInt64(0)
    max_d = plan.max_degree
    min_d = plan.min_degree
    @inbounds for u in 1:m
        du = deg[u]
        u_bit = UInt64(1) << (u - 1)
        can_conn = !iszero(allowed_prev & u_bit) && (du < max_d)
        can_conn && (base_avail |= u_bit)
        if min_d > 0
            if du < min_d
                base_deficit += (min_d - du)
                under_min_mask |= u_bit
            end
            rem_cap = plan.future_allowed[k, colors[u]]
            if du + rem_cap < min_d
                if du + rem_cap == min_d - 1 && can_conn
                    mandatory_mask |= u_bit
                else
                    return nothing
                end
            end
        end
    end

    # Feasible degree range for new vertex k.
    d_lo = max(
        0,
        @inbounds(plan.min_edges_at[k]) - cur_edges,
        min_d - @inbounds(plan.future_allowed[k, colors[k]]),
    )
    if plan.connected_mode && k >= 2
        d_lo = max(d_lo, 1)
    end
    d_hi = min(max_d, plan.max_edges - cur_edges, count_ones(base_avail))
    d_lo > d_hi && return nothing

    n_mand = count_ones(mandatory_mask)
    n_mand > d_hi && return nothing

    # Precompute girth forbid masks and twin quotient structure.
    if plan.min_girth >= 4
        _precompute_girth_forbid64!(ws, k, m, plan.min_girth)
    end
    forbid_mand = UInt64(0)
    if !iszero(mandatory_mask) && plan.min_girth >= 4
        forbid = ws.forbid_levels[k]
        rem = mandatory_mask
        @inbounds while !iszero(rem)
            u = trailing_zeros(rem) + 1
            rem &= rem - UInt64(1)
            !iszero(forbid[u] & mandatory_mask) && return nothing
            forbid_mand |= forbid[u]
        end
    end

    n_nontrivial = _prepare_twins_and_quotient64!(ws, k, m, colors, gens_X)
    opt_base = (base_avail & ~mandatory_mask) & ~forbid_mand

    # Apply exact max-degree pre-filter from R(Y).
    if plan.connected_mode && k >= 3
        m1 = -1
        m2 = -1
        max_nc_mask = UInt64(0)
        rem_nc = nc_X
        @inbounds while !iszero(rem_nc)
            v = trailing_zeros(rem_nc) + 1
            rem_nc &= rem_nc - UInt64(1)
            dv = deg[v]
            if dv > m1
                m2 = m1
                m1 = dv
                max_nc_mask = UInt64(1) << (v - 1)
            elseif dv == m1
                m2 = m1
                max_nc_mask |= UInt64(1) << (v - 1)
            elseif dv > m2
                m2 = dv
            end
        end
        # Special case d == 1: only possible if m2 <= 1.
        if d_lo <= 1 <= d_hi && n_mand <= 1 && m2 <= 1
            if m1 >= 2
                # Unique possible neighbor is the single vertex in max_nc_mask.
                if iszero(mandatory_mask)
                    cand1 = opt_base & max_nc_mask
                    !iszero(cand1) && _choose_subsets64!(
                        ws,
                        plan,
                        k,
                        1,
                        cand1,
                        UInt64(0),
                        1,
                        cur_edges,
                        nc_X,
                        n_nontrivial,
                        base_deficit,
                        under_min_mask,
                        has_shard,
                        shard_res,
                        shard_mod,
                        collect_frontier,
                        frontier_sink,
                        leaf_cb,
                        need_leaf_aut,
                    )
                elseif mandatory_mask == max_nc_mask
                    _choose_subsets64!(
                        ws,
                        plan,
                        k,
                        0,
                        UInt64(0),
                        mandatory_mask,
                        1,
                        cur_edges,
                        nc_X,
                        n_nontrivial,
                        base_deficit,
                        under_min_mask,
                        has_shard,
                        shard_res,
                        shard_mod,
                        collect_frontier,
                        frontier_sink,
                        leaf_cb,
                        need_leaf_aut,
                    )
                end
            else
                _choose_subsets64!(
                    ws,
                    plan,
                    k,
                    1 - n_mand,
                    opt_base,
                    mandatory_mask,
                    1,
                    cur_edges,
                    nc_X,
                    n_nontrivial,
                    base_deficit,
                    under_min_mask,
                    has_shard,
                    shard_res,
                    shard_mod,
                    collect_frontier,
                    frontier_sink,
                    leaf_cb,
                    need_leaf_aut,
                )
            end
        end
        # General case d >= 2: must have d >= m1, and for d == m1 avoid max_nc_mask.
        d_start = max(d_lo, 2, m1, n_mand)
        for target_d in d_start:d_hi
            if target_d == m1
                !iszero(mandatory_mask & max_nc_mask) && continue
                avail = opt_base & ~max_nc_mask
            else
                avail = opt_base
            end
            _choose_subsets64!(
                ws,
                plan,
                k,
                target_d - n_mand,
                avail,
                mandatory_mask,
                target_d,
                cur_edges,
                nc_X,
                n_nontrivial,
                base_deficit,
                under_min_mask,
                has_shard,
                shard_res,
                shard_mod,
                collect_frontier,
                frontier_sink,
                leaf_cb,
                need_leaf_aut,
            )
        end
    else
        same_mask = @inbounds plan.same_color_mask[k]
        m1 = 0
        max_same_mask = UInt64(0)
        if !iszero(same_mask)
            m1 = -1
            rem_s = same_mask
            @inbounds while !iszero(rem_s)
                v = trailing_zeros(rem_s) + 1
                rem_s &= rem_s - UInt64(1)
                dv = deg[v]
                if dv > m1
                    m1 = dv
                    max_same_mask = UInt64(1) << (v - 1)
                elseif dv == m1
                    max_same_mask |= UInt64(1) << (v - 1)
                end
            end
        end
        d_start = max(d_lo, m1, n_mand)
        for target_d in d_start:d_hi
            if !iszero(same_mask) && target_d == m1
                !iszero(mandatory_mask & max_same_mask) && continue
                avail = opt_base & ~max_same_mask
            else
                avail = opt_base
            end
            _choose_subsets64!(
                ws,
                plan,
                k,
                target_d - n_mand,
                avail,
                mandatory_mask,
                target_d,
                cur_edges,
                nc_X,
                n_nontrivial,
                base_deficit,
                under_min_mask,
                has_shard,
                shard_res,
                shard_mod,
                collect_frontier,
                frontier_sink,
                leaf_cb,
                need_leaf_aut,
            )
        end
    end
    return nothing
end

# --- General fallback for n > 64 ---

function _colored_graph_from_adj_gen(
    adj::Vector{Vector{Int}}, colors::Vector{Int}, n::Int, num_edges::Int
)::ColoredGraph
    offsets = Vector{Int}(undef, n + 1)
    targets = Vector{Int}(undef, num_edges)
    edge_colors = ones(Int, num_edges)
    multiplicities = ones(Int, num_edges)
    pos = 1
    @inbounds for u in 1:n
        offsets[u] = pos
        for v in adj[u]
            if v > u
                targets[pos] = v
                pos += 1
            end
        end
        hi = pos - 1
        lo = offsets[u]
        if hi > lo
            for i in (lo + 1):hi
                x = targets[i]
                j = i - 1
                while j >= lo && targets[j] > x
                    targets[j + 1] = targets[j]
                    j -= 1
                end
                targets[j + 1] = x
            end
        end
    end
    @inbounds offsets[n + 1] = pos
    return ColoredGraph(
        copy(colors), offsets, targets, edge_colors, multiplicities, num_edges
    )
end

function _is_connected_without_gen(adj::Vector{Vector{Int}}, k::Int, skip::Int)::Bool
    k <= 2 && return true
    visited = falses(k)
    visited[skip] = true
    start = skip == 1 ? 2 : 1
    queue = Int[start]
    visited[start] = true
    head = 1
    seen = 1
    @inbounds while head <= length(queue)
        u = queue[head]
        head += 1
        for v in adj[u]
            if !visited[v]
                visited[v] = true
                seen += 1
                push!(queue, v)
            end
        end
    end
    return seen == k - 1
end

function _count_components_gen(adj::Vector{Vector{Int}}, k::Int)::Int
    visited = falses(k)
    queue = Int[]
    count = 0
    @inbounds for s in 1:k
        visited[s] && continue
        count += 1
        visited[s] = true
        empty!(queue)
        push!(queue, s)
        head = 1
        while head <= length(queue)
            u = queue[head]
            head += 1
            for v in adj[u]
                if !visited[v]
                    visited[v] = true
                    push!(queue, v)
                end
            end
        end
    end
    return count
end

function _girth_ok_gen(
    adj::Vector{Vector{Int}}, k::Int, chosen::Vector{Int}, u::Int, min_girth::Int
)::Bool
    min_girth <= 3 && return true
    isempty(chosen) && return true
    max_dist = min_girth - 3
    dist = fill(-1, k)
    dist[u] = 0
    queue = Int[u]
    head = 1
    @inbounds while head <= length(queue)
        cur = queue[head]
        head += 1
        dc = dist[cur]
        dc >= max_dist && continue
        for w in adj[cur]
            if dist[w] == -1
                dist[w] = dc + 1
                push!(queue, w)
            end
        end
    end
    @inbounds for v in chosen
        dist[v] != -1 && return false
    end
    return true
end

function _is_orbit_min_subset_gen(subset::Vector{Int}, gens::Vector{Vector{Int}})::Bool
    isempty(gens) && return true
    start = sort(subset)
    queue = Vector{Vector{Int}}([start])
    seen = Set{Vector{Int}}([start])
    head = 1
    buf = Vector{Int}(undef, length(start))
    while head <= length(queue)
        cur = queue[head]
        head += 1
        for g in gens
            @inbounds for i in eachindex(cur)
                buf[i] = g[cur[i]]
            end
            sort!(buf)
            if isless(buf, start)
                return false
            end
            nxt = copy(buf)
            if !(nxt in seen)
                push!(seen, nxt)
                push!(queue, nxt)
            end
        end
    end
    return true
end

mutable struct _CCPStateGen
    canon_ws::CanonicalizationWorkspace
    adj::Vector{Vector{Int}}
    deg::Vector{Int}
    frontier_counter::Int
end

function _expand_gen!(
    st::_CCPStateGen,
    plan::_SimpleCCPPlan,
    k::Int,
    cur_edges::Int,
    gens_X::Vector{Vector{Int}},
    has_shard::Bool,
    shard_res::Int,
    shard_mod::Int,
    leaf_cb::CB,
)::Nothing where {CB}
    m = k - 1
    deg = st.deg
    colors = plan.colors
    ck = colors[k]
    avail = Int[]
    mandatory = Int[]
    for u in 1:m
        can_conn = plan.allowed[colors[u], ck] && deg[u] < plan.max_degree
        can_conn && push!(avail, u)
        if plan.min_degree > 0
            rem_cap = plan.future_allowed[k, colors[u]]
            if deg[u] + rem_cap < plan.min_degree
                if deg[u] + rem_cap == plan.min_degree - 1 && can_conn
                    push!(mandatory, u)
                else
                    return nothing
                end
            end
        end
    end
    d_lo = max(
        0, plan.min_edges_at[k] - cur_edges, plan.min_degree - plan.future_allowed[k, ck]
    )
    plan.connected_mode && k >= 2 && (d_lo = max(d_lo, 1))
    d_hi = min(plan.max_degree, plan.max_edges - cur_edges, length(avail))
    d_lo > d_hi && return nothing
    length(mandatory) > d_hi && return nothing
    if plan.min_girth >= 4 && length(mandatory) >= 2
        prefix = Int[mandatory[1]]
        for idx in 2:length(mandatory)
            u = mandatory[idx]
            _girth_ok_gen(st.adj, m, prefix, u, plan.min_girth) || return nothing
            push!(prefix, u)
        end
    end
    mand_set = Set{Int}(mandatory)
    opt = Int[u for u in avail if !(u in mand_set)]

    chosen = copy(mandatory)
    for target_d in max(d_lo, length(mandatory)):d_hi
        _choose_gen!(
            st,
            plan,
            k,
            target_d - length(mandatory),
            1,
            opt,
            chosen,
            target_d,
            cur_edges,
            gens_X,
            has_shard,
            shard_res,
            shard_mod,
            leaf_cb,
        )
    end
    return nothing
end

function _choose_gen!(
    st::_CCPStateGen,
    plan::_SimpleCCPPlan,
    k::Int,
    need::Int,
    start_idx::Int,
    opt::Vector{Int},
    chosen::Vector{Int},
    target_d::Int,
    cur_edges::Int,
    gens_X::Vector{Vector{Int}},
    has_shard::Bool,
    shard_res::Int,
    shard_mod::Int,
    leaf_cb::CB,
)::Nothing where {CB}
    if need == 0
        _is_orbit_min_subset_gen(chosen, gens_X) || return nothing
        adj = st.adj
        deg = st.deg
        new_edges = cur_edges + target_d
        for u in chosen
            push!(adj[u], k)
            push!(adj[k], u)
            deg[u] += 1
        end
        deg[k] = target_d

        accepted = true
        if plan.connectivity == Connected && !plan.connected_mode
            if _count_components_gen(adj, k) - 1 > plan.max_comp_merges[k]
                accepted = false
            end
        end
        if accepted
            r1 = Int[]
            if plan.connected_mode
                for v in 1:k
                    if v == k || _is_connected_without_gen(adj, k, v)
                        if deg[v] > target_d
                            accepted = false
                            break
                        elseif deg[v] == target_d
                            push!(r1, v)
                        end
                    end
                end
            else
                ck = plan.colors[k]
                for v in 1:k
                    plan.colors[v] == ck || continue
                    if deg[v] > target_d
                        accepted = false
                        break
                    elseif deg[v] == target_d
                        push!(r1, v)
                    end
                end
            end
            if accepted && length(r1) > 1
                g_sub = _colored_graph_from_adj_gen(adj, plan.colors[1:k], k, new_edges)
                c = canonicalize!(st.canon_ws, g_sub)
                best_rank = -1
                best_v = 0
                for v in r1
                    rk = canonical_rank(c, v)
                    if rk > best_rank
                        best_rank = rk
                        best_v = v
                    end
                end
                if has_trivial_automorphisms(c)
                    accepted = (best_v == k)
                else
                    G = automorphism_group(g_sub)
                    orb = orbits(G)
                    accepted = (orb[best_v] == orb[k])
                end
            end
        end

        if accepted
            pass_shard = true
            if k == plan.k_split
                idx = st.frontier_counter
                st.frontier_counter = idx + 1
                if has_shard && (idx % shard_mod != shard_res)
                    pass_shard = false
                end
            end
            if pass_shard
                if k == plan.n
                    g_leaf = _colored_graph_from_adj_gen(
                        adj, plan.colors, plan.n, new_edges
                    )
                    leaf_cb(st.canon_ws, g_leaf)
                else
                    g_sub = _colored_graph_from_adj_gen(adj, plan.colors[1:k], k, new_edges)
                    G = automorphism_group!(st.canon_ws, g_sub)
                    gens_Y = if has_trivial_automorphisms(G)
                        Vector{Vector{Int}}()
                    else
                        Vector{Int}[collect(Int, gen) for gen in generators(G)]
                    end
                    _expand_gen!(
                        st,
                        plan,
                        k + 1,
                        new_edges,
                        gens_Y,
                        has_shard,
                        shard_res,
                        shard_mod,
                        leaf_cb,
                    )
                end
            end
        end

        for u in chosen
            pop!(adj[u])
            deg[u] -= 1
        end
        empty!(adj[k])
        deg[k] = 0
        return nothing
    end
    length(opt) - start_idx + 1 < need && return nothing
    for idx in start_idx:(length(opt) - need + 1)
        u = opt[idx]
        if _girth_ok_gen(st.adj, k - 1, chosen, u, plan.min_girth)
            push!(chosen, u)
            _choose_gen!(
                st,
                plan,
                k,
                need - 1,
                idx + 1,
                opt,
                chosen,
                target_d,
                cur_edges,
                gens_X,
                has_shard,
                shard_res,
                shard_mod,
                leaf_cb,
            )
            pop!(chosen)
        end
    end
    return nothing
end

# --- Top-level SimpleGraphs execution (serial vs threaded strictly separated) ---

function _run_simple_small_n!(
    plan::_SimpleCCPPlan, has_shard::Bool, shard_res::Int, emit::F
)::Nothing where {F}
    if plan.n == 0
        if plan.min_edges <= 0 <= plan.max_edges && (!has_shard || shard_res == 0)
            emit(ColoredGraph(Int[], Tuple{Int,Int}[]))
        end
    elseif plan.n == 1
        if plan.min_edges <= 0 <= plan.max_edges &&
            plan.min_degree <= 0 <= plan.max_degree &&
            (!has_shard || shard_res == 0)
            emit(ColoredGraph(copy(plan.colors), Tuple{Int,Int}[]))
        end
    end
    return nothing
end

function _run_simple_serial_core!(
    plan::_SimpleCCPPlan,
    has_shard::Bool,
    shard_res::Int,
    shard_mod::Int,
    leaf_cb64::CB64,
    leaf_cb_gen::CBG,
    small_emit::SF,
    need_leaf_aut::Bool,
)::Nothing where {CB64,CBG,SF}
    if plan.n <= 1
        _run_simple_small_n!(plan, has_shard, shard_res, small_emit)
        return nothing
    end
    if plan.n <= 64
        ws = _CCPWorkspace64(plan.n)
        _expand_node64!(
            ws,
            plan,
            2,
            0,
            UInt64(1),
            Vector{Vector{Int}}(),
            has_shard,
            shard_res,
            shard_mod,
            false,
            nothing,
            leaf_cb64,
            need_leaf_aut,
        )
    else
        st = _CCPStateGen(
            CanonicalizationWorkspace(), [Int[] for _ in 1:plan.n], zeros(Int, plan.n), 0
        )
        _expand_gen!(
            st,
            plan,
            2,
            0,
            Vector{Vector{Int}}(),
            has_shard,
            shard_res,
            shard_mod,
            leaf_cb_gen,
        )
    end
    return nothing
end

struct _GenEmitCallback{F}
    f::F
end
@inline function (cb::_GenEmitCallback)(
    ws::CanonicalizationWorkspace, g::ColoredGraph
)::Nothing
    cb.f(canonical_form(g, canonicalize!(ws, g)))
    return nothing
end

struct _GenCollectCanonical
    out::Vector{ColoredGraph}
end
@inline function (cb::_GenCollectCanonical)(
    ws::CanonicalizationWorkspace, g::ColoredGraph
)::Nothing
    push!(cb.out, canonical_form(g, canonicalize!(ws, g)))
    return nothing
end

function _foreach_simple_serial(
    f::F, p::SimpleGraphs, has_shard::Bool, shard_res::Int, shard_mod::Int
)::Nothing where {F}
    feasible, plan = _build_simple_plan(p)
    feasible || return nothing
    _run_simple_serial_core!(
        plan,
        has_shard,
        shard_res,
        shard_mod,
        _EmitSimpleCallback(f),
        _GenEmitCallback(f),
        f,
        false,
    )
    return nothing
end

struct _NoopLeafCallback end
@inline function (::_NoopLeafCallback)(
    ::_CCPWorkspace64, ::_SimpleCCPPlan, ::Int, ::Bool, ::Int, ::Vector{Vector{Int}}
)::Nothing
    return nothing
end

struct _NoopSmallEmit end
@inline (::_NoopSmallEmit)(::ColoredGraph)::Nothing = nothing

struct _CollectSimpleSmall
    out::Vector{ColoredGraph}
end
@inline function (cb::_CollectSimpleSmall)(g::ColoredGraph)::Nothing
    push!(cb.out, canonical_form(g))
    return nothing
end

function _generate_simple_serial(
    p::SimpleGraphs, has_shard::Bool, shard_res::Int, shard_mod::Int
)::Vector{ColoredGraph}
    feasible, plan = _build_simple_plan(p)
    out = ColoredGraph[]
    feasible || return out
    _run_simple_serial_core!(
        plan,
        has_shard,
        shard_res,
        shard_mod,
        _CollectSimpleCanonical(out),
        _GenCollectCanonical(out),
        _CollectSimpleSmall(out),
        false,
    )
    return sort!(out)
end

function _collect_frontier64(
    plan::_SimpleCCPPlan,
    has_shard::Bool,
    shard_res::Int,
    shard_mod::Int,
    need_leaf_aut::Bool,
)::Vector{_FrontierNode64}
    ws = _CCPWorkspace64(plan.n)
    sink = _FrontierCollector64(_FrontierNode64[])
    _expand_node64!(
        ws,
        plan,
        2,
        0,
        UInt64(1),
        Vector{Vector{Int}}(),
        has_shard,
        shard_res,
        shard_mod,
        true,
        sink,
        _NoopLeafCallback(),
        need_leaf_aut,
    )
    return sink.nodes
end

function _run_frontier_slice64!(
    plan::_SimpleCCPPlan,
    nodes::Vector{_FrontierNode64},
    lo::Int,
    hi::Int,
    leaf_cb::CB,
    need_leaf_aut::Bool,
)::Nothing where {CB}
    ws = _CCPWorkspace64(plan.n)
    @inbounds for idx in lo:hi
        node = nodes[idx]
        k = node.k
        for v in 1:plan.n
            ws.adj[v] = v <= k ? node.adj[v] : UInt64(0)
            ws.deg[v] = v <= k ? node.deg[v] : 0
        end
        if k == plan.n
            leaf_cb(ws, plan, node.num_edges, node.has_aut, node.aut_order, node.gens)
        else
            _expand_node64!(
                ws,
                plan,
                k + 1,
                node.num_edges,
                node.nc_mask,
                node.gens,
                false,
                0,
                1,
                false,
                nothing,
                leaf_cb,
                need_leaf_aut,
            )
        end
    end
    return nothing
end

function _foreach_simple_threaded(
    f::F, p::SimpleGraphs, has_shard::Bool, shard_res::Int, shard_mod::Int
)::Nothing where {F}
    feasible, plan = _build_simple_plan(p)
    feasible || return nothing
    if plan.n <= 1 || plan.n > 64 || Base.Threads.nthreads() <= 1
        _foreach_simple_serial(f, p, has_shard, shard_res, shard_mod)
        return nothing
    end
    nodes = _collect_frontier64(plan, has_shard, shard_res, shard_mod, false)
    total = length(nodes)
    total == 0 && return nothing
    nt = min(Base.Threads.nthreads(), total)
    if nt <= 1
        _run_frontier_slice64!(plan, nodes, 1, total, _EmitSimpleCallback(f), false)
        return nothing
    end
    tasks = Vector{Task}(undef, nt)
    cb = _EmitSimpleCallback(f)
    for tid in 1:nt
        lo = div((tid - 1) * total, nt) + 1
        hi = div(tid * total, nt)
        tasks[tid] = Base.Threads.@spawn _run_frontier_slice64!(
            plan, nodes, lo, hi, cb, false
        )
    end
    for tid in 1:nt
        wait(tasks[tid])
    end
    return nothing
end

function _generate_simple_threaded(
    p::SimpleGraphs, has_shard::Bool, shard_res::Int, shard_mod::Int
)::Vector{ColoredGraph}
    feasible, plan = _build_simple_plan(p)
    feasible || return ColoredGraph[]
    if plan.n <= 1 || plan.n > 64 || Base.Threads.nthreads() <= 1
        return _generate_simple_serial(p, has_shard, shard_res, shard_mod)
    end
    nodes = _collect_frontier64(plan, has_shard, shard_res, shard_mod, false)
    total = length(nodes)
    total == 0 && return ColoredGraph[]
    nt = min(Base.Threads.nthreads(), total)
    buckets = [ColoredGraph[] for _ in 1:nt]
    if nt <= 1
        _run_frontier_slice64!(
            plan, nodes, 1, total, _CollectSimpleCanonical(buckets[1]), false
        )
        return sort!(buckets[1])
    end
    tasks = Vector{Task}(undef, nt)
    for tid in 1:nt
        lo = div((tid - 1) * total, nt) + 1
        hi = div(tid * total, nt)
        bucket = buckets[tid]
        tasks[tid] = Base.Threads.@spawn _run_frontier_slice64!(
            plan, nodes, lo, hi, _CollectSimpleCanonical(bucket), false
        )
    end
    for tid in 1:nt
        wait(tasks[tid])
    end
    total_graphs = sum(length, buckets; init=0)
    out = Vector{ColoredGraph}(undef, total_graphs)
    pos = 1
    for tid in 1:nt
        b = buckets[tid]
        nb = length(b)
        if nb > 0
            copyto!(out, pos, b, 1, nb)
            pos += nb
        end
    end
    return sort!(out)
end

# --- Stage 2: Multigraphs decoration modulo Aut(G_simple) ---

struct _MultigraphPlan
    n::Int
    colors::Vector{Int}
    allowed::BitMatrix
    min_edges::Int
    max_edges::Int
    max_multiplicity::Int
    allow_loops::Bool
    min_degree::Int
    max_degree::Int
    connectivity::Connectivity
    loop_eligible::Vector{Bool}
    simple_problem::SimpleGraphs{BitMatrix}
end

function _build_multigraph_plan(p::Multigraphs)::Tuple{Bool,_MultigraphPlan}
    n = p.n
    sorted_colors = sort(p.colors)
    num_colors = isempty(sorted_colors) ? 0 : sorted_colors[end]
    allowed = p.allowed isa AllPairs ? trues(num_colors, num_colors) : copy(p.allowed)
    loop_eligible = Bool[
        p.allow_loops && allowed[sorted_colors[v], sorted_colors[v]] for v in 1:n
    ]
    num_loop_verts = count(loop_eligible)
    mult_cap = p.max_multiplicity
    max_loop_edges = mult_cap * num_loop_edges_cap(num_loop_verts)
    simple_min_edges = max(0, cld(p.min_edges - max_loop_edges, mult_cap))
    if p.connectivity == Connected && n >= 2
        simple_min_edges = max(simple_min_edges, n - 1)
    end
    simple_max_edges = min(p.max_edges, div(n * max(0, n - 1), 2))
    loop_deg_cap = num_loop_verts > 0 ? 2 * mult_cap : 0
    simple_min_degree = max(0, cld(p.min_degree - loop_deg_cap, mult_cap))
    simple_max_degree = min(p.max_degree, max(0, n - 1))

    feasible =
        p.min_edges <= p.max_edges &&
        p.min_degree <= p.max_degree &&
        simple_min_edges <= simple_max_edges &&
        simple_min_degree <= simple_max_degree

    simple_p = SimpleGraphs{BitMatrix}(
        n,
        sorted_colors,
        allowed,
        simple_min_edges,
        simple_max_edges,
        simple_min_degree,
        simple_max_degree,
        3,
        p.connectivity,
    )
    mplan = _MultigraphPlan(
        n,
        sorted_colors,
        allowed,
        p.min_edges,
        p.max_edges,
        mult_cap,
        p.allow_loops,
        p.min_degree,
        p.max_degree,
        p.connectivity,
        loop_eligible,
        simple_p,
    )
    return (feasible, mplan)
end

@inline num_loop_edges_cap(num_loop_verts::Int)::Int = num_loop_verts

function _colored_multigraph_from_slots(
    n::Int,
    colors::Vector{Int},
    edge_u::Vector{Int},
    edge_v::Vector{Int},
    loop_verts::Vector{Int},
    slot_vals::Vector{Int},
    total_edges::Int,
)::ColoredGraph
    m = length(edge_u)
    l = length(loop_verts)
    row_counts = zeros(Int, n)
    @inbounds for i in 1:m
        row_counts[edge_u[i]] += 1
    end
    @inbounds for j in 1:l
        slot_vals[m + j] > 0 && (row_counts[loop_verts[j]] += 1)
    end
    offsets = Vector{Int}(undef, n + 1)
    offsets[1] = 1
    @inbounds for v in 1:n
        offsets[v + 1] = offsets[v] + row_counts[v]
    end
    distinct = offsets[n + 1] - 1
    targets = Vector{Int}(undef, distinct)
    edge_colors = ones(Int, distinct)
    multiplicities = Vector{Int}(undef, distinct)
    cursor = copy(view(offsets, 1:n))
    # Loops (v, v) always have target == v < all non-loop targets u < v, so write them first!
    @inbounds for j in 1:l
        val = slot_vals[m + j]
        val > 0 || continue
        v = loop_verts[j]
        pos = cursor[v]
        targets[pos] = v
        multiplicities[pos] = val
        cursor[v] = pos + 1
    end
    # Edges (edge_u[i], edge_v[i]) are already ordered by increasing (u, v).
    @inbounds for i in 1:m
        u = edge_u[i]
        pos = cursor[u]
        targets[pos] = edge_v[i]
        multiplicities[pos] = slot_vals[i]
        cursor[u] = pos + 1
    end
    return ColoredGraph(
        copy(colors), offsets, targets, edge_colors, multiplicities, total_edges
    )
end

function _is_lex_min_decoration(
    vals::Vector{Int}, n_active::Int, slot_gens::Vector{Vector{Int}}
)::Bool
    isempty(slot_gens) && return true
    buf = Vector{Int}(undef, n_active)
    @inbounds for g in slot_gens
        for i in 1:n_active
            buf[g[i]] = vals[i]
        end
        for i in 1:n_active
            bi = buf[i]
            vi = vals[i]
            bi != vi && (bi < vi && return false; break)
        end
    end
    start = vals[1:n_active]
    queue = Vector{Vector{Int}}([start])
    seen = Set{Vector{Int}}([start])
    head = 1
    while head <= length(queue)
        cur = queue[head]
        head += 1
        @inbounds for g in slot_gens
            for i in 1:n_active
                buf[g[i]] = cur[i]
            end
            for i in 1:n_active
                bi = buf[i]
                vi = start[i]
                bi != vi && (bi < vi && return false; break)
            end
            nxt = copy(buf)
            if !(nxt in seen)
                push!(seen, nxt)
                push!(queue, nxt)
            end
        end
    end
    return true
end

function _decorate_simple_skeleton!(
    canon_ws::CanonicalizationWorkspace,
    mplan::_MultigraphPlan,
    edge_u::Vector{Int},
    edge_v::Vector{Int},
    simple_deg::Vector{Int},
    v_gens::Vector{Vector{Int}},
    emit_graph::F,
    canonicalize_output::Bool,
)::Nothing where {F}
    n = mplan.n
    m = length(edge_u)
    colors = mplan.colors
    mult_cap = mplan.max_multiplicity
    min_e = mplan.min_edges
    max_e = mplan.max_edges
    min_d = mplan.min_degree
    max_d = mplan.max_degree

    # Partition loop-eligible vertices into active (non-isolated) and isolated (symmetric within color).
    active_loops = Int[]
    iso_loops = Int[]
    @inbounds for v in 1:n
        mplan.loop_eligible[v] || continue
        if simple_deg[v] > 0
            push!(active_loops, v)
        else
            push!(iso_loops, v)
        end
    end
    loop_verts = vcat(active_loops, iso_loops)
    n_active_loops = length(active_loops)
    n_iso_loops = length(iso_loops)
    n_active = m + n_active_loops
    total_slots = m + length(loop_verts)

    # Check immediate degree / edge feasibility on this skeleton.
    @inbounds for v in 1:n
        simple_deg[v] > max_d && return nothing
        max_v_deg = simple_deg[v] * mult_cap + (mplan.loop_eligible[v] ? 2 * mult_cap : 0)
        max_v_deg < min_d && return nothing
    end
    max_total_edges = m * mult_cap + length(loop_verts) * mult_cap
    (m > max_e || max_total_edges < min_e) && return nothing

    # Build induced slot permutations on 1:n_active (zero cost when v_gens is empty!).
    slot_gens = Vector{Vector{Int}}()
    trans_prev = zeros(Int, total_slots)
    if !isempty(v_gens) && n_active > 0
        edge_lookup = Dict{Tuple{Int,Int},Int}()
        sizehint!(edge_lookup, m)
        @inbounds for i in 1:m
            edge_lookup[(edge_u[i], edge_v[i])] = i
        end
        loop_lookup = zeros(Int, n)
        @inbounds for j in 1:n_active_loops
            loop_lookup[active_loops[j]] = m + j
        end
        for g in v_gens
            sg = Vector{Int}(undef, n_active)
            is_id = true
            @inbounds for i in 1:m
                gu = g[edge_u[i]]
                gv = g[edge_v[i]]
                key = gu < gv ? (gu, gv) : (gv, gu)
                img = edge_lookup[key]
                sg[i] = img
                img != i && (is_id = false)
            end
            @inbounds for j in 1:n_active_loops
                img = loop_lookup[g[active_loops[j]]]
                sg[m + j] = img
                img != m + j && (is_id = false)
            end
            is_id && continue
            push!(slot_gens, sg)
            # Detect pure transpositions (a, b) with a < b for instant backtracking pruning.
            moved_a = 0
            moved_b = 0
            moved_count = 0
            @inbounds for i in 1:n_active
                if sg[i] != i
                    moved_count += 1
                    if moved_count == 1
                        moved_a = i
                    elseif moved_count == 2
                        moved_b = i
                    end
                end
            end
            if moved_count == 2 && sg[moved_a] == moved_b && sg[moved_b] == moved_a
                if trans_prev[moved_b] == 0 || moved_a > trans_prev[moved_b]
                    trans_prev[moved_b] = moved_a
                end
            end
        end
    end
    # Isolated loop vertices of identical color are completely symmetric: enforce non-decreasing!
    @inbounds for idx in 2:n_iso_loops
        v_prev = iso_loops[idx - 1]
        v_cur = iso_loops[idx]
        if colors[v_prev] == colors[v_cur]
            trans_prev[n_active + idx] = n_active + idx - 1
        end
    end

    # Precompute suffix edge and vertex-degree capacities for tight backtracking pruning.
    rem_edges_cap = zeros(Int, total_slots + 1)
    rem_deg_cap = zeros(Int, total_slots + 1, n)
    @inbounds for idx in total_slots:-1:1
        for v in 1:n
            rem_deg_cap[idx, v] = rem_deg_cap[idx + 1, v]
        end
        if idx <= m
            extra = mult_cap - 1
            rem_edges_cap[idx] = rem_edges_cap[idx + 1] + extra
            rem_deg_cap[idx, edge_u[idx]] += extra
            rem_deg_cap[idx, edge_v[idx]] += extra
        else
            rem_edges_cap[idx] = rem_edges_cap[idx + 1] + mult_cap
            rem_deg_cap[idx, loop_verts[idx - m]] += 2 * mult_cap
        end
    end

    cur_deg = copy(simple_deg)
    slot_vals = zeros(Int, total_slots)
    _backtrack_multigraph_slots!(
        canon_ws,
        mplan,
        1,
        m,
        n_active,
        total_slots,
        m,
        edge_u,
        edge_v,
        loop_verts,
        cur_deg,
        slot_vals,
        rem_edges_cap,
        rem_deg_cap,
        trans_prev,
        slot_gens,
        emit_graph,
        canonicalize_output,
    )
    return nothing
end

function _backtrack_multigraph_slots!(
    canon_ws::CanonicalizationWorkspace,
    mplan::_MultigraphPlan,
    idx::Int,
    m::Int,
    n_active::Int,
    total_slots::Int,
    cur_edges::Int,
    edge_u::Vector{Int},
    edge_v::Vector{Int},
    loop_verts::Vector{Int},
    cur_deg::Vector{Int},
    slot_vals::Vector{Int},
    rem_edges_cap::Vector{Int},
    rem_deg_cap::Matrix{Int},
    trans_prev::Vector{Int},
    slot_gens::Vector{Vector{Int}},
    emit_graph::F,
    canonicalize_output::Bool,
)::Nothing where {F}
    if idx > total_slots
        mplan.min_edges <= cur_edges <= mplan.max_edges || return nothing
        _is_lex_min_decoration(slot_vals, n_active, slot_gens) || return nothing
        g = _colored_multigraph_from_slots(
            mplan.n, mplan.colors, edge_u, edge_v, loop_verts, slot_vals, cur_edges
        )
        if canonicalize_output
            emit_graph(canonical_form(g, canonicalize!(canon_ws, g)))
        else
            emit_graph(g)
        end
        return nothing
    end

    min_e = mplan.min_edges
    max_e = mplan.max_edges
    min_d = mplan.min_degree
    max_d = mplan.max_degree
    mult_cap = mplan.max_multiplicity
    rem_e_after = @inbounds rem_edges_cap[idx + 1]
    prev_slot = @inbounds trans_prev[idx]

    if idx <= m
        u = @inbounds edge_u[idx]
        v = @inbounds edge_v[idx]
        du = @inbounds cur_deg[u]
        dv = @inbounds cur_deg[v]
        rem_u = @inbounds rem_deg_cap[idx + 1, u]
        rem_v = @inbounds rem_deg_cap[idx + 1, v]
        lo = max(
            1,
            min_e - cur_edges - rem_e_after + 1,
            min_d - du - rem_u + 1,
            min_d - dv - rem_v + 1,
        )
        if prev_slot > 0
            lo = max(lo, @inbounds slot_vals[prev_slot])
        end
        hi = min(mult_cap, max_e - cur_edges + 1, max_d - du + 1, max_d - dv + 1)
        @inbounds for val in lo:hi
            delta = val - 1
            slot_vals[idx] = val
            cur_deg[u] = du + delta
            cur_deg[v] = dv + delta
            _backtrack_multigraph_slots!(
                canon_ws,
                mplan,
                idx + 1,
                m,
                n_active,
                total_slots,
                cur_edges + delta,
                edge_u,
                edge_v,
                loop_verts,
                cur_deg,
                slot_vals,
                rem_edges_cap,
                rem_deg_cap,
                trans_prev,
                slot_gens,
                emit_graph,
                canonicalize_output,
            )
        end
        @inbounds begin
            cur_deg[u] = du
            cur_deg[v] = dv
        end
    else
        w = @inbounds loop_verts[idx - m]
        dw = @inbounds cur_deg[w]
        rem_w = @inbounds rem_deg_cap[idx + 1, w]
        lo = max(0, min_e - cur_edges - rem_e_after, cld(max(0, min_d - dw - rem_w), 2))
        if prev_slot > 0
            lo = max(lo, @inbounds slot_vals[prev_slot])
        end
        hi = min(mult_cap, max_e - cur_edges, div(max_d - dw, 2))
        @inbounds for val in lo:hi
            slot_vals[idx] = val
            cur_deg[w] = dw + 2 * val
            _backtrack_multigraph_slots!(
                canon_ws,
                mplan,
                idx + 1,
                m,
                n_active,
                total_slots,
                cur_edges + val,
                edge_u,
                edge_v,
                loop_verts,
                cur_deg,
                slot_vals,
                rem_edges_cap,
                rem_deg_cap,
                trans_prev,
                slot_gens,
                emit_graph,
                canonicalize_output,
            )
        end
        @inbounds cur_deg[w] = dw
    end
    return nothing
end

# Leaf callbacks connecting Stage 1 (SimpleGraphs CCP) to Stage 2 (Multigraphs decoration).

struct _MultigraphLeafCallback64{F}
    mplan::_MultigraphPlan
    emit::F
    canonicalize_output::Bool
end

function (cb::_MultigraphLeafCallback64)(
    ws::_CCPWorkspace64,
    plan::_SimpleCCPPlan,
    num_edges::Int,
    has_aut::Bool,
    aut_order::Int,
    gens::Vector{Vector{Int}},
)::Nothing
    n = plan.n
    v_gens = if has_aut
        isone(aut_order) ? Vector{Vector{Int}}() : gens
    else
        ord = _packed_canon_and_aut64!(ws, n, plan.colors, false, true)
        _extract_gens_from_ws64(ws, n, ord)
    end
    edge_u = Vector{Int}(undef, num_edges)
    edge_v = Vector{Int}(undef, num_edges)
    pos = 1
    adj = ws.adj
    @inbounds for u in 1:n
        upper = u < 64 ? (adj[u] & (~UInt64(0) << u)) : UInt64(0)
        while !iszero(upper)
            v = trailing_zeros(upper) + 1
            upper &= upper - UInt64(1)
            edge_u[pos] = u
            edge_v[pos] = v
            pos += 1
        end
    end
    simple_deg = ws.deg[1:n]
    _decorate_simple_skeleton!(
        ws.canon_ws,
        cb.mplan,
        edge_u,
        edge_v,
        simple_deg,
        v_gens,
        cb.emit,
        cb.canonicalize_output,
    )
    return nothing
end

struct _MultigraphLeafCallbackGen{F}
    mplan::_MultigraphPlan
    emit::F
    canonicalize_output::Bool
end

function (cb::_MultigraphLeafCallbackGen)(
    canon_ws::CanonicalizationWorkspace, g::ColoredGraph
)::Nothing
    n = num_vertices(g)
    G = automorphism_group!(canon_ws, g)
    v_gens = if has_trivial_automorphisms(G)
        Vector{Vector{Int}}()
    else
        Vector{Int}[collect(Int, gen) for gen in generators(G)]
    end
    entries = edge_entries(g)
    m = length(entries)
    edge_u = Vector{Int}(undef, m)
    edge_v = Vector{Int}(undef, m)
    simple_deg = zeros(Int, n)
    @inbounds for i in 1:m
        e = entries[i]
        edge_u[i] = e.src
        edge_v[i] = e.dst
        simple_deg[e.src] += 1
        simple_deg[e.dst] += 1
    end
    _decorate_simple_skeleton!(
        canon_ws,
        cb.mplan,
        edge_u,
        edge_v,
        simple_deg,
        v_gens,
        cb.emit,
        cb.canonicalize_output,
    )
    return nothing
end

function _decorate_small_multigraph!(
    mplan::_MultigraphPlan,
    has_shard::Bool,
    shard_res::Int,
    emit::F,
    canonicalize_output::Bool,
)::Nothing where {F}
    (!has_shard || shard_res == 0) || return nothing
    if mplan.n == 0
        if mplan.min_edges <= 0 <= mplan.max_edges
            emit(ColoredGraph(Int[], Tuple{Int,Int}[]))
        end
    elseif mplan.n == 1
        ws = CanonicalizationWorkspace()
        _decorate_simple_skeleton!(
            ws, mplan, Int[], Int[], [0], Vector{Vector{Int}}(), emit, canonicalize_output
        )
    end
    return nothing
end

function _foreach_multigraph_serial(
    f::F, p::Multigraphs, has_shard::Bool, shard_res::Int, shard_mod::Int
)::Nothing where {F}
    mfeasible, mplan = _build_multigraph_plan(p)
    mfeasible || return nothing
    if mplan.n <= 1
        _decorate_small_multigraph!(mplan, has_shard, shard_res, f, true)
        return nothing
    end
    sfeasible, splan = _build_simple_plan(mplan.simple_problem)
    sfeasible || return nothing
    _run_simple_serial_core!(
        splan,
        has_shard,
        shard_res,
        shard_mod,
        _MultigraphLeafCallback64(mplan, f, true),
        _MultigraphLeafCallbackGen(mplan, f, true),
        _NoopSmallEmit(),
        true,
    )
    return nothing
end

struct _PushGraph
    out::Vector{ColoredGraph}
end
@inline function (p::_PushGraph)(g::ColoredGraph)::Nothing
    push!(p.out, g)
    return nothing
end

function _generate_multigraph_serial(
    p::Multigraphs, has_shard::Bool, shard_res::Int, shard_mod::Int
)::Vector{ColoredGraph}
    out = ColoredGraph[]
    mfeasible, mplan = _build_multigraph_plan(p)
    mfeasible || return out
    if mplan.n <= 1
        _decorate_small_multigraph!(mplan, has_shard, shard_res, _PushGraph(out), true)
        return sort!(out)
    end
    sfeasible, splan = _build_simple_plan(mplan.simple_problem)
    sfeasible || return out
    _run_simple_serial_core!(
        splan,
        has_shard,
        shard_res,
        shard_mod,
        _MultigraphLeafCallback64(mplan, _PushGraph(out), true),
        _MultigraphLeafCallbackGen(mplan, _PushGraph(out), true),
        _NoopSmallEmit(),
        true,
    )
    return sort!(out)
end

function _foreach_multigraph_threaded(
    f::F, p::Multigraphs, has_shard::Bool, shard_res::Int, shard_mod::Int
)::Nothing where {F}
    mfeasible, mplan = _build_multigraph_plan(p)
    mfeasible || return nothing
    if mplan.n <= 1 || mplan.n > 64 || Base.Threads.nthreads() <= 1
        _foreach_multigraph_serial(f, p, has_shard, shard_res, shard_mod)
        return nothing
    end
    sfeasible, splan = _build_simple_plan(mplan.simple_problem)
    sfeasible || return nothing
    nodes = _collect_frontier64(splan, has_shard, shard_res, shard_mod, true)
    total = length(nodes)
    total == 0 && return nothing
    nt = min(Base.Threads.nthreads(), total)
    cb = _MultigraphLeafCallback64(mplan, f, true)
    if nt <= 1
        _run_frontier_slice64!(splan, nodes, 1, total, cb, true)
        return nothing
    end
    tasks = Vector{Task}(undef, nt)
    for tid in 1:nt
        lo = div((tid - 1) * total, nt) + 1
        hi = div(tid * total, nt)
        tasks[tid] = Base.Threads.@spawn _run_frontier_slice64!(
            splan, nodes, lo, hi, cb, true
        )
    end
    for tid in 1:nt
        wait(tasks[tid])
    end
    return nothing
end

function _generate_multigraph_threaded(
    p::Multigraphs, has_shard::Bool, shard_res::Int, shard_mod::Int
)::Vector{ColoredGraph}
    mfeasible, mplan = _build_multigraph_plan(p)
    mfeasible || return ColoredGraph[]
    if mplan.n <= 1 || mplan.n > 64 || Base.Threads.nthreads() <= 1
        return _generate_multigraph_serial(p, has_shard, shard_res, shard_mod)
    end
    sfeasible, splan = _build_simple_plan(mplan.simple_problem)
    sfeasible || return ColoredGraph[]
    nodes = _collect_frontier64(splan, has_shard, shard_res, shard_mod, true)
    total = length(nodes)
    total == 0 && return ColoredGraph[]
    nt = min(Base.Threads.nthreads(), total)
    buckets = [ColoredGraph[] for _ in 1:nt]
    if nt <= 1
        _run_frontier_slice64!(
            splan,
            nodes,
            1,
            total,
            _MultigraphLeafCallback64(mplan, _PushGraph(buckets[1]), true),
            true,
        )
        return sort!(buckets[1])
    end
    tasks = Vector{Task}(undef, nt)
    for tid in 1:nt
        lo = div((tid - 1) * total, nt) + 1
        hi = div(tid * total, nt)
        bucket = buckets[tid]
        tasks[tid] = Base.Threads.@spawn _run_frontier_slice64!(
            splan,
            nodes,
            lo,
            hi,
            _MultigraphLeafCallback64(mplan, _PushGraph(bucket), true),
            true,
        )
    end
    for tid in 1:nt
        wait(tasks[tid])
    end
    total_graphs = sum(length, buckets; init=0)
    out = Vector{ColoredGraph}(undef, total_graphs)
    pos = 1
    for tid in 1:nt
        b = buckets[tid]
        nb = length(b)
        if nb > 0
            copyto!(out, pos, b, 1, nb)
            pos += nb
        end
    end
    return sort!(out)
end

# --- Public entry points (Base.@constprop :aggressive keeps threads=false trim-safe) ---

"""
    foreach_graph(f, problem; threads=false, shard=nothing)
    foreach_graph(
        f,
        problem,
        connectivity=Connected[,
        transport=Multiplicities()];
        constraints=nothing,
        max_multiplicity=nothing,
        allow_loops=nothing,
        bridge_free=nothing,
        min_edge_connectivity=nothing,
        min_girth=nothing,
        max_degree=nothing,
        boundary_vertices=nothing,
        threads=false,
        shard=nothing,
    )

Stream every isomorphism class of `problem` directly to the callback `f` without storing all
generated graphs.

- For [`SimpleGraphs`](@ref), [`BipartiteGraphs`](@ref), and [`Multigraphs`](@ref), `f` is
  called with a canonical [`ColoredGraph`](@ref) representative of each class via McKay
  vertex-augmentation canonical construction paths in `O(depth)` memory. Setting
  `threads = true` parallelizes independent subtrees across Julia threads (`f` must then be
  thread-safe).
- For [`DegreeHistogram`](@ref), [`DegreeSequence`](@ref), and [`PortMatching`](@ref), `f` is
  called with each [`GeneratedGraph`](@ref) via McKay edge-augmentation canonical construction
  paths in `O(E)` memory (or the frontier-DAG backend for arbitrary custom
  [`AbstractTransport`](@ref)s). Optional structural constraints may be passed as a
  [`GraphConstraints`](@ref) object or via the keyword shortcuts `max_multiplicity`,
  `allow_loops`, `bridge_free`, `min_edge_connectivity`, `min_girth`, and `max_degree`, and are
  pruned in-flight during search. When `boundary_vertices` is `nothing`, degree-1 vertices with
  a unique vertex color are treated as boundary leaves. Setting `threads = true` distributes
  deterministic frontier subtrees across worker threads with task-local workspaces and invokes
  `f` on the main thread in a deterministic order across runs.

In all modes, setting `shard = (res, mod)` with `0 <= res < mod` restricts traversal to a
deterministic disjoint partition of the search tree whose union over `res = 0:(mod - 1)` covers
every class once.

See also [`generate_graphs`](@ref), [`GraphConstraints`](@ref).
"""
Base.@constprop :aggressive function foreach_graph(
    f::F,
    problem::SimpleGraphs;
    threads::Bool=false,
    shard::Union{Nothing,Tuple{Integer,Integer}}=nothing,
)::Nothing where {F}
    has_shard, shard_res, shard_mod = _validate_shard(shard)
    if threads
        _foreach_simple_threaded(f, problem, has_shard, shard_res, shard_mod)
    else
        _foreach_simple_serial(f, problem, has_shard, shard_res, shard_mod)
    end
    return nothing
end

Base.@constprop :aggressive function foreach_graph(
    f::F,
    problem::Multigraphs;
    threads::Bool=false,
    shard::Union{Nothing,Tuple{Integer,Integer}}=nothing,
)::Nothing where {F}
    has_shard, shard_res, shard_mod = _validate_shard(shard)
    if threads
        _foreach_multigraph_threaded(f, problem, has_shard, shard_res, shard_mod)
    else
        _foreach_multigraph_serial(f, problem, has_shard, shard_res, shard_mod)
    end
    return nothing
end

Base.@constprop :aggressive function generate_graphs(
    problem::SimpleGraphs;
    threads::Bool=false,
    shard::Union{Nothing,Tuple{Integer,Integer}}=nothing,
)::Vector{ColoredGraph}
    has_shard, shard_res, shard_mod = _validate_shard(shard)
    if threads
        return _generate_simple_threaded(problem, has_shard, shard_res, shard_mod)
    else
        return _generate_simple_serial(problem, has_shard, shard_res, shard_mod)
    end
end

Base.@constprop :aggressive function generate_graphs(
    problem::Multigraphs;
    threads::Bool=false,
    shard::Union{Nothing,Tuple{Integer,Integer}}=nothing,
)::Vector{ColoredGraph}
    has_shard, shard_res, shard_mod = _validate_shard(shard)
    if threads
        return _generate_multigraph_threaded(problem, has_shard, shard_res, shard_mod)
    else
        return _generate_multigraph_serial(problem, has_shard, shard_res, shard_mod)
    end
end

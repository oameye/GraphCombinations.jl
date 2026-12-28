# --- McKay (1998) Edge-Augmentation Canonical Construction Path ---

const EMPTY_INT_MATRIX = Matrix{Int}(undef, 0, 0)
const EMPTY_BIT_MATRIX = BitMatrix(undef, 0, 0)
const EMPTY_BIT_ARRAY4 = BitArray{4}(undef, 0, 0, 0, 0)
const EMPTY_BIT_ARRAY3 = BitArray{3}(undef, 0, 0, 0)

function parse_shard(shard::Tuple{Integer,Integer})::Tuple{Int,Int}
    res = Int(shard[1])
    mod_val = Int(shard[2])
    mod_val >= 1 || throw(ArgumentError("shard modulus must be >= 1; got $mod_val."))
    0 <= res < mod_val || throw(
        ArgumentError("shard residue must satisfy 0 <= res < mod; got ($res, $mod_val)."),
    )
    return mod_val == 1 ? (0, 0) : (res, mod_val)
end

function resolve_constraints(
    connectivity::Connectivity,
    constraints::GraphConstraints,
    max_multiplicity::Integer,
    allow_loops::Bool,
    bridge_free::Bool,
    min_edge_connectivity::Integer,
    min_girth::Integer,
    max_degree::Integer,
)::Tuple{GraphConstraints,Bool}
    eff_min_ec = Int(min_edge_connectivity)
    eff_conn =
        if (
            connectivity == Connected ||
            constraints.connectivity == Connected ||
            eff_min_ec >= 1
        )
            Connected
        else
            AnyConnectivity
        end
    resolved = GraphConstraints(;
        connectivity=eff_conn,
        max_multiplicity=Int(max_multiplicity),
        allow_loops=allow_loops,
        bridge_free=bridge_free,
        min_edge_connectivity=eff_min_ec,
        min_girth=Int(min_girth),
        max_degree=Int(max_degree),
    )
    is_nontrivial =
        resolved.max_multiplicity < typemax(Int) ||
        !resolved.allow_loops ||
        resolved.bridge_free ||
        resolved.min_edge_connectivity >= 2 ||
        resolved.min_girth > 1 ||
        resolved.max_degree < typemax(Int)
    return resolved, is_nontrivial
end

struct AutoBoundary end

function resolve_boundary_vertices(
    colors::Vector{Int}, target_deg::Vector{Int}, ::Vector{Int}, ::Int, ::AutoBoundary
)::Vector{Int}
    n = length(colors)
    color_counts = zeros(Int, isempty(colors) ? 0 : maximum(colors))
    @inbounds for v in 1:n
        color_counts[colors[v]] += 1
    end
    bnd = Int[]
    @inbounds for v in 1:n
        if target_deg[v] == 1 && color_counts[colors[v]] == 1
            push!(bnd, v)
        end
    end
    return bnd
end

function resolve_boundary_vertices(
    colors::Vector{Int},
    ::Vector{Int},
    kappa::Vector{Int},
    num_kappa::Int,
    boundary_vertices::AbstractVector{<:Integer},
)::Vector{Int}
    n = length(colors)
    is_bnd = fill(false, n)
    bnd = Int[]
    @inbounds for raw_v in boundary_vertices
        v = Int(raw_v)
        1 <= v <= n || throw(ArgumentError("Boundary vertex $v is outside 1:$n."))
        if !is_bnd[v]
            is_bnd[v] = true
            push!(bnd, v)
        end
    end
    sort!(bnd)
    # Verify H_prob invariance: every vertex in the same kappa-class must agree on is_bnd.
    class_state = zeros(Int8, num_kappa)
    @inbounds for v in 1:n
        k = kappa[v]
        st = is_bnd[v] ? Int8(1) : Int8(-1)
        prev = class_state[k]
        if prev == 0
            class_state[k] = st
        elseif prev != st
            throw(
                ArgumentError(
                    "boundary_vertices must be invariant under the problem's vertex symmetries.",
                ),
            )
        end
    end
    return bnd
end

function group_kappa_classes(
    kappa::Vector{Int}, num_kappa::Int
)::Tuple{Vector{Int},Vector{Int}}
    n = length(kappa)
    offsets = zeros(Int, num_kappa + 1)
    @inbounds for v in 1:n
        offsets[kappa[v] + 1] += 1
    end
    @inbounds offsets[1] = 1
    @inbounds for k in 1:num_kappa
        offsets[k + 1] += offsets[k]
    end
    members = Vector{Int}(undef, n)
    cursor = copy(offsets)
    @inbounds for v in 1:n
        k = kappa[v]
        pos = cursor[k]
        members[pos] = v
        cursor[k] = pos + 1
    end
    return offsets, members
end

function select_root_vertex(
    connectivity::Connectivity,
    kappa_offsets::Vector{Int},
    kappa_members::Vector{Int},
    target_deg::Vector{Int},
    num_kappa::Int,
)::Int
    connectivity == Connected || return 0
    best_v = 0
    best_deg = typemax(Int)
    @inbounds for k in 1:num_kappa
        lo = kappa_offsets[k]
        if kappa_offsets[k + 1] - lo == 1
            v = kappa_members[lo]
            dv = target_deg[v]
            if dv < best_deg || (dv == best_deg && v < best_v)
                best_deg = dv
                best_v = v
            end
        end
    end
    return best_v
end

# Immutable problem specification for McKay edge-augmentation CCP.
struct EdgeProblemSpec{D}
    n::Int
    total_edges::Int
    num_edge_colors::Int
    ns::Int
    nt::Int
    problem_colors::Vector{Int}
    kappa::Vector{Int}
    num_kappa::Int
    kappa_offsets::Vector{Int}
    kappa_members::Vector{Int}
    target_deg::Vector{Int}
    target_src::Matrix{Int}
    target_tgt::Matrix{Int}
    allowed_undir::BitMatrix
    allowed_dir::BitArray{4}
    loops_dir::BitArray{3}
    connectivity::Connectivity
    root_vertex::Int
    constraints::GraphConstraints
    has_constraints::Bool
    eff_allow_loops::Bool
    eff_max_mult::Int
    forbid_parallel_pairs::Bool
    boundary_vertices::Vector{Int}
    combinatoric::BigInt
end

function build_undirected_spec(
    p::DegreeSequence, c::GraphConstraints, has_constraints::Bool, boundary_vertices::B
)::EdgeProblemSpec{false} where {B}
    n = length(p.degrees)
    total_deg = sum(p.degrees; init=0)
    total_edges = isodd(total_deg) ? -1 : (total_deg >> 1)

    # Static composite vertex color kappa(v) encoding (problem_color[v], target_deg[v]).
    key_map = Dict{Tuple{Int,Int},Int}()
    kappa = Vector{Int}(undef, n)
    num_kappa = 0
    @inbounds for v in 1:n
        key = (p.colors[v], p.degrees[v])
        k = get(key_map, key, 0)
        if k == 0
            num_kappa += 1
            key_map[key] = num_kappa
            k = num_kappa
        end
        kappa[v] = k
    end
    kappa_offsets, kappa_members = group_kappa_classes(kappa, num_kappa)
    bnd = resolve_boundary_vertices(
        p.colors, p.degrees, kappa, num_kappa, boundary_vertices
    )
    root_v = select_root_vertex(
        c.connectivity, kappa_offsets, kappa_members, p.degrees, num_kappa
    )
    eff_allow_loops = c.allow_loops && !c.bridge_free && c.min_girth <= 1
    eff_max_mult = c.min_girth >= 3 ? min(c.max_multiplicity, 1) : c.max_multiplicity
    forbid_parallel = c.min_girth >= 3
    return EdgeProblemSpec{false}(
        n,
        total_edges,
        1,
        1,
        1,
        p.colors,
        kappa,
        num_kappa,
        kappa_offsets,
        kappa_members,
        p.degrees,
        EMPTY_INT_MATRIX,
        EMPTY_INT_MATRIX,
        p.allowed,
        EMPTY_BIT_ARRAY4,
        EMPTY_BIT_ARRAY3,
        c.connectivity,
        root_v,
        c,
        has_constraints,
        eff_allow_loops,
        eff_max_mult,
        forbid_parallel,
        bnd,
        combinatoric_factor(p),
    )
end

function build_directed_spec(
    p::PortMatching, c::GraphConstraints, has_constraints::Bool, boundary_vertices::B
)::EdgeProblemSpec{true} where {B}
    sources = p.problem.source_ports
    targets = p.problem.target_ports
    n = length(p.colors)
    ns = size(sources, 2)
    nt = size(targets, 2)
    sum_s = sum(sources; init=0)
    sum_t = sum(targets; init=0)
    total_edges = sum_s == sum_t ? sum_s : -1
    num_edge_colors = ns * nt

    target_deg = Vector{Int}(undef, n)
    key_map = Dict{Tuple{Int,Vector{Int},Vector{Int}},Int}()
    kappa = Vector{Int}(undef, n)
    num_kappa = 0
    @inbounds for v in 1:n
        srow = Int[sources[v, a] for a in 1:ns]
        trow = Int[targets[v, b] for b in 1:nt]
        target_deg[v] = sum(srow; init=0) + sum(trow; init=0)
        key = (p.colors[v], srow, trow)
        k = get(key_map, key, 0)
        if k == 0
            num_kappa += 1
            key_map[key] = num_kappa
            k = num_kappa
        end
        kappa[v] = k
    end
    kappa_offsets, kappa_members = group_kappa_classes(kappa, num_kappa)
    bnd = resolve_boundary_vertices(
        p.colors, target_deg, kappa, num_kappa, boundary_vertices
    )
    root_v = select_root_vertex(
        c.connectivity, kappa_offsets, kappa_members, target_deg, num_kappa
    )
    eff_allow_loops = c.allow_loops && !c.bridge_free && c.min_girth <= 1
    eff_max_mult = c.min_girth >= 3 ? min(c.max_multiplicity, 1) : c.max_multiplicity
    forbid_parallel = c.min_girth >= 3
    return EdgeProblemSpec{true}(
        n,
        total_edges,
        num_edge_colors,
        ns,
        nt,
        p.colors,
        kappa,
        num_kappa,
        kappa_offsets,
        kappa_members,
        target_deg,
        sources,
        targets,
        EMPTY_BIT_MATRIX,
        p.allowed,
        p.loops,
        c.connectivity,
        root_v,
        c,
        has_constraints,
        eff_allow_loops,
        eff_max_mult,
        forbid_parallel,
        bnd,
        combinatoric_factor(p),
    )
end

# --- Concrete emitters for static dispatch at accepted leaves ---

struct UndirectedEmitter end
struct PortMultiplicityEmitter end

struct MatchingSignsEmitter
    src_slot::Matrix{Int}
    tgt_slot::Matrix{Int}
end

struct PrunedPortEmitter{R}
    rule::R
end

@inline has_edge_keep(::Any)::Bool = false
@inline has_edge_keep(::PrunedPortEmitter)::Bool = true

@inline result_type(::UndirectedEmitter) = GeneratedGraph{ColoredGraph,BigInt}
@inline result_type(::PortMultiplicityEmitter) = GeneratedGraph{ColoredDiGraph,BigInt}
@inline result_type(::MatchingSignsEmitter) = GeneratedGraph{ColoredDiGraph,BigInt}
@inline result_type(::PrunedPortEmitter) = GeneratedGraph{ColoredDiGraph,BigInt}

# --- Reusable task-local workspace for McKay edge-augmentation CCP ---

mutable struct AugmentationWorkspace{D}
    # Dynamic edge entries (1:num_dist); for undirected always e_src[i] <= e_dst[i].
    e_src::Vector{Int}
    e_dst::Vector{Int}
    e_col::Vector{Int}
    e_mult::Vector{Int}
    num_dist::Int
    num_edges::Int
    edge_lookup::Vector{Int}
    use_lookup::Bool
    lookup_stride_v::Int
    lookup_stride_u::Int

    # Dynamic per-vertex state (length n).
    deg::Vector{Int}
    out_deg::Vector{Int}
    in_deg::Vector{Int}
    rem_deg::Vector{Int}
    rem_src::Matrix{Int}
    rem_tgt::Matrix{Int}
    active::Vector{Bool}
    active_list::Vector{Int}
    active_pos::Vector{Int}
    active_rem_deg::Int

    # Removable-edge / Tarjan bridge scratch.
    removable::Vector{Bool}
    tarjan_head::Vector{Int}
    tarjan_cur::Vector{Int}
    tarjan_to::Vector{Int}
    tarjan_mult::Vector{Int}
    tarjan_eid::Vector{Int}
    tarjan_disc::Vector{Int}
    tarjan_low::Vector{Int}
    tarjan_par::Vector{Int}
    tarjan_par_eid::Vector{Int}
    tarjan_stack::Vector{Int}
    edge_is_bridge::Vector{Bool}
    pair_key::Vector{Int}
    pair_edge_id::Vector{Int}

    # Tier 0 / Tier 1 / Tier 2 scratch.
    tied_edges::Vector{Int}
    tied_next::Vector{Int}
    nb_sig::Vector{UInt64}
    orb_queue::Vector{Int}
    orb_seen::Vector{Int}
    orb_stamp::Int

    # Active-subgraph CSR buffers (0 B after warmup).
    act_colors::Vector{Int}
    act_offsets::Vector{Int}
    act_targets::Vector{Int}
    act_ec::Vector{Int}
    act_mult::Vector{Int}
    act_cursor::Vector{Int}

    # Full-graph CSR buffers (for in-flight constraint pruning & leaves).
    full_offsets::Vector{Int}
    full_targets::Vector{Int}
    full_ec::Vector{Int}
    full_mult::Vector{Int}
    full_cursor::Vector{Int}

    # Candidate stack across DFS depths.
    cand_u::Vector{Int}
    cand_v::Vector{Int}
    cand_c::Vector{Int}

    # Orbit-pruning scratch for active/untouched pairs.
    pair_seen::Vector{Int}
    pair_stamp::Int
    pair_queue::Vector{Int}
    first_untouched::Vector{Int}
    second_untouched::Vector{Int}

    # Port-matching scratch (for PrunedMultiplicities and MatchingSigns).
    port_edges_buf::Vector{ColoredPortEdge}
    sign_perm::Vector{Int}
    sign_seen::Vector{Bool}

    # Task-local canonicalization and constraint-pruning workspaces.
    canon_ws::CanonicalizationWorkspace
    pruning_scratch::PruningScratch
end

function AugmentationWorkspace(spec::EdgeProblemSpec{D}) where {D}
    n = spec.n
    total_e = max(spec.total_edges, 0)
    ce = max(spec.num_edge_colors, 1)
    max_slots = n * n * ce
    use_lookup = max_slots <= 16384 && n > 0
    edge_lookup = use_lookup ? zeros(Int, max_slots) : Int[]

    deg = zeros(Int, n)
    out_deg = zeros(Int, n)
    in_deg = zeros(Int, n)
    rem_deg = copy(spec.target_deg)
    rem_src = D ? copy(spec.target_src) : EMPTY_INT_MATRIX
    rem_tgt = D ? copy(spec.target_tgt) : EMPTY_INT_MATRIX
    active = fill(false, n)
    active_list = Int[]
    sizehint!(active_list, n)
    active_pos = zeros(Int, n)
    active_rem_deg = 0
    if spec.root_vertex > 0
        rv = spec.root_vertex
        active[rv] = true
        push!(active_list, rv)
        active_pos[rv] = 1
        active_rem_deg = rem_deg[rv]
    end

    ws = AugmentationWorkspace{D}(
        Vector{Int}(undef, total_e),
        Vector{Int}(undef, total_e),
        Vector{Int}(undef, total_e),
        Vector{Int}(undef, total_e),
        0,
        0,
        edge_lookup,
        use_lookup,
        ce,
        n * ce,
        deg,
        out_deg,
        in_deg,
        rem_deg,
        rem_src,
        rem_tgt,
        active,
        active_list,
        active_pos,
        active_rem_deg,
        Vector{Bool}(undef, total_e),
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
        Bool[],
        Int[],
        Int[],
        Int[],
        Int[],
        Vector{UInt64}(undef, n),
        Int[],
        zeros(Int, max(total_e, 1)),
        0,
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Vector{Int}(undef, n + 1),
        Int[],
        Int[],
        Int[],
        Vector{Int}(undef, n),
        Int[],
        Int[],
        Int[],
        Int[],
        0,
        Int[],
        Vector{Int}(undef, spec.num_kappa),
        Vector{Int}(undef, spec.num_kappa),
        ColoredPortEdge[],
        Vector{Int}(undef, total_e),
        Vector{Bool}(undef, total_e),
        CanonicalizationWorkspace(),
        PruningScratch(),
    )
    return ws
end

function reset_workspace!(ws::AugmentationWorkspace{D}, spec::EdgeProblemSpec{D}) where {D}
    if ws.use_lookup
        @inbounds for i in 1:ws.num_dist
            key =
                (ws.e_src[i] - 1) * ws.lookup_stride_u +
                (ws.e_dst[i] - 1) * ws.lookup_stride_v +
                ws.e_col[i]
            ws.edge_lookup[key] = 0
        end
    end
    ws.num_dist = 0
    ws.num_edges = 0
    fill!(ws.deg, 0)
    fill!(ws.out_deg, 0)
    fill!(ws.in_deg, 0)
    copyto!(ws.rem_deg, spec.target_deg)
    if D
        copyto!(ws.rem_src, spec.target_src)
        copyto!(ws.rem_tgt, spec.target_tgt)
    end
    fill!(ws.active, false)
    empty!(ws.active_list)
    fill!(ws.active_pos, 0)
    ws.active_rem_deg = 0
    if spec.root_vertex > 0
        rv = spec.root_vertex
        @inbounds begin
            ws.active[rv] = true
            push!(ws.active_list, rv)
            ws.active_pos[rv] = 1
            ws.active_rem_deg = ws.rem_deg[rv]
        end
    end
    empty!(ws.cand_u)
    empty!(ws.cand_v)
    empty!(ws.cand_c)
    empty!(ws.port_edges_buf)
    return nothing
end

# --- O(1) Edge lookup, push, and undo ---

@inline function lookup_edge(
    ws::AugmentationWorkspace{D}, u::Int, v::Int, gamma::Int
)::Int where {D}
    src, dst = (!D && u > v) ? (v, u) : (u, v)
    if ws.use_lookup
        key = (src - 1) * ws.lookup_stride_u + (dst - 1) * ws.lookup_stride_v + gamma
        return @inbounds ws.edge_lookup[key]
    end
    e_src = ws.e_src
    e_dst = ws.e_dst
    e_col = ws.e_col
    @inbounds for i in 1:ws.num_dist
        if e_src[i] == src && e_dst[i] == dst && e_col[i] == gamma
            return i
        end
    end
    return 0
end

@inline function has_any_pair_edge(
    ws::AugmentationWorkspace{D}, u::Int, v::Int
)::Bool where {D}
    e_src = ws.e_src
    e_dst = ws.e_dst
    @inbounds for i in 1:ws.num_dist
        a = e_src[i]
        b = e_dst[i]
        if (a == u && b == v) || (a == v && b == u)
            return true
        end
    end
    return false
end

@inline function push_augmentation_edge!(
    ws::AugmentationWorkspace{D}, spec::EdgeProblemSpec{D}, u::Int, v::Int, gamma::Int
)::Tuple{Int,Bool,Bool,Bool} where {D}
    src, dst = (!D && u > v) ? (v, u) : (u, v)
    idx = lookup_edge(ws, src, dst, gamma)
    is_new = idx == 0
    @inbounds if is_new
        idx = ws.num_dist + 1
        ws.num_dist = idx
        ws.e_src[idx] = src
        ws.e_dst[idx] = dst
        ws.e_col[idx] = gamma
        ws.e_mult[idx] = 1
        if ws.use_lookup
            key = (src - 1) * ws.lookup_stride_u + (dst - 1) * ws.lookup_stride_v + gamma
            ws.edge_lookup[key] = idx
        end
    else
        ws.e_mult[idx] += 1
    end
    ws.num_edges += 1

    pushed_u = false
    pushed_v = false
    @inbounds begin
        if !ws.active[src]
            ws.active[src] = true
            push!(ws.active_list, src)
            ws.active_pos[src] = length(ws.active_list)
            ws.active_rem_deg += ws.rem_deg[src]
            pushed_u = true
        end
        if !ws.active[dst]
            ws.active[dst] = true
            push!(ws.active_list, dst)
            ws.active_pos[dst] = length(ws.active_list)
            ws.active_rem_deg += ws.rem_deg[dst]
            pushed_v = true
        end
        ws.deg[src] += 1
        ws.deg[dst] += 1
        ws.rem_deg[src] -= 1
        ws.rem_deg[dst] -= 1
        ws.active_rem_deg -= 2
        if D
            ws.out_deg[src] += 1
            ws.in_deg[dst] += 1
            sc = mod1(gamma, spec.ns)
            tc = div(gamma - 1, spec.ns) + 1
            ws.rem_src[src, sc] -= 1
            ws.rem_tgt[dst, tc] -= 1
        end
    end
    return (idx, is_new, pushed_u, pushed_v)
end

@inline function pop_augmentation_edge!(
    ws::AugmentationWorkspace{D},
    spec::EdgeProblemSpec{D},
    u::Int,
    v::Int,
    gamma::Int,
    idx::Int,
    is_new::Bool,
    pushed_u::Bool,
    pushed_v::Bool,
)::Nothing where {D}
    src, dst = (!D && u > v) ? (v, u) : (u, v)
    @inbounds begin
        if D
            ws.out_deg[src] -= 1
            ws.in_deg[dst] -= 1
            sc = mod1(gamma, spec.ns)
            tc = div(gamma - 1, spec.ns) + 1
            ws.rem_src[src, sc] += 1
            ws.rem_tgt[dst, tc] += 1
        end
        ws.active_rem_deg += 2
        ws.rem_deg[src] += 1
        ws.rem_deg[dst] += 1
        ws.deg[src] -= 1
        ws.deg[dst] -= 1
        if pushed_v
            ws.active_rem_deg -= ws.rem_deg[dst]
            ws.active[dst] = false
            ws.active_pos[dst] = 0
            pop!(ws.active_list)
        end
        if pushed_u
            ws.active_rem_deg -= ws.rem_deg[src]
            ws.active[src] = false
            ws.active_pos[src] = 0
            pop!(ws.active_list)
        end
        ws.num_edges -= 1
        if is_new
            if ws.use_lookup
                key =
                    (src - 1) * ws.lookup_stride_u + (dst - 1) * ws.lookup_stride_v + gamma
                ws.edge_lookup[key] = 0
            end
            ws.num_dist -= 1
        else
            ws.e_mult[idx] -= 1
        end
    end
    return nothing
end

# --- Exact Removable Edge Set R(Y) via iterative Tarjan bridge detection ---

function compute_removable_edges!(
    ws::AugmentationWorkspace{D}, spec::EdgeProblemSpec{D}
)::Nothing where {D}
    num_dist = ws.num_dist
    removable = ws.removable
    if spec.connectivity == AnyConnectivity || ws.num_edges == 1
        @inbounds for i in 1:num_dist
            removable[i] = true
        end
        return nothing
    end

    na = length(ws.active_list)
    active_pos = ws.active_pos
    e_src = ws.e_src
    e_dst = ws.e_dst
    e_mult = ws.e_mult

    # Deduplicate non-loop unordered active pairs {a, b} (a < b) and sum their multiplicities.
    head = ws.tarjan_head
    cur = ws.tarjan_cur
    resize!(head, na + 1)
    fill!(head, 0)

    # First count non-loop edge entries per active vertex to size pair list.
    num_nonloop = 0
    @inbounds for i in 1:num_dist
        if e_src[i] != e_dst[i]
            num_nonloop += 1
        end
    end
    if num_nonloop == 0
        @inbounds for i in 1:num_dist
            removable[i] = true
        end
        return nothing
    end

    # Collect (pair_key = (a - 1) * na + b, edge_idx) for non-loop entries and sort to merge parallel colors/directions.
    pair_key = ws.pair_key
    pair_edge_id = ws.pair_edge_id
    resize!(pair_key, num_nonloop)
    resize!(pair_edge_id, num_nonloop)
    pos = 0
    @inbounds for i in 1:num_dist
        u = e_src[i]
        v = e_dst[i]
        u == v && continue
        au = active_pos[u]
        av = active_pos[v]
        a, b = au < av ? (au, av) : (av, au)
        pos += 1
        pair_key[pos] = (a - 1) * na + b
        pair_edge_id[pos] = i
    end
    # Insertion sort on small num_nonloop (typical <= 25), fallback to paired quicksort via simple heapsort if larger.
    @inbounds if num_nonloop > 1
        for i in 2:num_nonloop
            k = pair_key[i]
            eid = pair_edge_id[i]
            j = i - 1
            while j >= 1 && pair_key[j] > k
                pair_key[j + 1] = pair_key[j]
                pair_edge_id[j + 1] = pair_edge_id[j]
                j -= 1
            end
            pair_key[j + 1] = k
            pair_edge_id[j + 1] = eid
        end
    end

    # Count unique unordered pairs and build undirected CSR over 1:na.
    num_pairs = 0
    prev_k = -1
    @inbounds for idx in 1:num_nonloop
        k = pair_key[idx]
        if k != prev_k
            num_pairs += 1
            prev_k = k
            a = div(k - 1, na) + 1
            b = k - (a - 1) * na
            head[a + 1] += 1
            head[b + 1] += 1
        end
    end
    @inbounds head[1] = 1
    @inbounds for a in 1:na
        head[a + 1] += head[a]
    end
    total_half = @inbounds head[na + 1] - 1
    to = ws.tarjan_to
    tmult = ws.tarjan_mult
    teid = ws.tarjan_eid
    resize!(to, total_half)
    resize!(tmult, total_half)
    resize!(teid, total_half)
    resize!(cur, na)
    @inbounds for a in 1:na
        cur[a] = head[a]
    end

    # Track bridge flag per unique pair (1:num_pairs) and map each edge entry back to its pair_id.
    edge_is_bridge = ws.edge_is_bridge
    resize!(edge_is_bridge, num_dist)
    fill!(edge_is_bridge, false)

    pair_id = 0
    idx = 1
    @inbounds while idx <= num_nonloop
        k = pair_key[idx]
        a = div(k - 1, na) + 1
        b = k - (a - 1) * na
        tot_m = 0
        first_eid = pair_edge_id[idx]
        while idx <= num_nonloop && pair_key[idx] == k
            tot_m += e_mult[pair_edge_id[idx]]
            idx += 1
        end
        pair_id += 1
        # Store unique edge entry index if tot_m == 1, else 0 (multi-edge is never a bridge).
        eff_eid = tot_m == 1 ? first_eid : 0
        pa = cur[a]
        to[pa] = b
        tmult[pa] = tot_m
        teid[pa] = eff_eid
        cur[a] = pa + 1
        pb = cur[b]
        to[pb] = a
        tmult[pb] = tot_m
        teid[pb] = eff_eid
        cur[b] = pb + 1
    end

    # Iterative Tarjan bridge-finding DFS starting at active vertex 1.
    disc = ws.tarjan_disc
    low = ws.tarjan_low
    par = ws.tarjan_par
    par_eid = ws.tarjan_par_eid
    stack = ws.tarjan_stack
    resize!(disc, na)
    resize!(low, na)
    resize!(par, na)
    resize!(par_eid, na)
    resize!(stack, na)
    fill!(disc, 0)
    fill!(low, 0)
    fill!(par, 0)
    fill!(par_eid, 0)
    @inbounds for a in 1:na
        cur[a] = head[a]
    end

    timer = 1
    @inbounds begin
        disc[1] = 1
        low[1] = 1
        stack[1] = 1
    end
    top = 1
    @inbounds while top > 0
        u = stack[top]
        if cur[u] < head[u + 1]
            p_idx = cur[u]
            cur[u] = p_idx + 1
            v = to[p_idx]
            eff_eid = teid[p_idx]
            if disc[v] == 0
                par[v] = u
                par_eid[v] = eff_eid
                timer += 1
                disc[v] = timer
                low[v] = timer
                if tmult[p_idx] > 1 && disc[u] < low[v]
                    low[v] = disc[u]
                end
                top += 1
                stack[top] = v
            elseif v == par[u]
                continue
            elseif disc[v] < low[u]
                low[u] = disc[v]
            end
        else
            top -= 1
            p = par[u]
            if p != 0
                if low[u] < low[p]
                    low[p] = low[u]
                end
                if low[u] > disc[p]
                    eid = par_eid[u]
                    eid > 0 && (edge_is_bridge[eid] = true)
                end
            end
        end
    end

    # Populate exact removable flags.
    root_v = spec.root_vertex
    deg = ws.deg
    @inbounds for i in 1:num_dist
        if !edge_is_bridge[i]
            removable[i] = true
        else
            u = e_src[i]
            v = e_dst[i]
            removable[i] = (deg[u] == 1 && u != root_v) || (deg[v] == 1 && v != root_v)
        end
    end
    return nothing
end

# --- Tier 0 & Tier 1 Local Invariant Fast-Accept / Fast-Reject Cascade ---

@inline function tier1_invariant_undirected(
    ws::AugmentationWorkspace, spec::EdgeProblemSpec, idx::Int
)::NTuple{8,Int}
    @inbounds begin
        u = ws.e_src[idx]
        v = ws.e_dst[idx]
        m = ws.e_mult[idx]
        gamma = ws.e_col[idx]
        is_loop = u == v ? 1 : 0
        du = ws.deg[u]
        dv = ws.deg[v]
        ku = spec.kappa[u]
        kv = spec.kappa[v]
        if du < dv || (du == dv && ku <= kv)
            lo_d, lo_k = du, ku
            hi_d, hi_k = dv, kv
        else
            lo_d, lo_k = dv, kv
            hi_d, hi_k = du, ku
        end
        is_leaf = lo_d == 1 ? 1 : 0
        return (is_loop, is_leaf, m, -lo_d, -hi_d, lo_k, hi_k, gamma)
    end
end

@inline function tier1_invariant_directed(
    ws::AugmentationWorkspace, spec::EdgeProblemSpec, idx::Int
)::NTuple{10,Int}
    @inbounds begin
        u = ws.e_src[idx]
        v = ws.e_dst[idx]
        m = ws.e_mult[idx]
        gamma = ws.e_col[idx]
        is_loop = u == v ? 1 : 0
        du = ws.deg[u]
        dv = ws.deg[v]
        is_leaf = (du == 1 || dv == 1) ? 1 : 0
        return (
            is_loop,
            is_leaf,
            m,
            -ws.out_deg[u],
            -ws.in_deg[u],
            -ws.out_deg[v],
            -ws.in_deg[v],
            spec.kappa[u],
            spec.kappa[v],
            gamma,
        )
    end
end

@inline function tier1_invariant(
    ::Val{false}, ws::AugmentationWorkspace, spec::EdgeProblemSpec, idx::Int
)
    return tier1_invariant_undirected(ws, spec, idx)
end

@inline function tier1_invariant(
    ::Val{true}, ws::AugmentationWorkspace, spec::EdgeProblemSpec, idx::Int
)
    return tier1_invariant_directed(ws, spec, idx)
end

@inline function mix_edge_signature(a::Int, b::Int, c::Int, d::Int, e::Int)::UInt64
    h = UInt64(0x9e3779b97f4a7c15)
    h = splitmix64(h ⊻ UInt64(a + 1))
    h = splitmix64(h ⊻ (UInt64(b + 1) * 0x517cc1b727220a95))
    h = splitmix64(h ⊻ (UInt64(c + 1) * 0x94d049bb133111eb))
    h = splitmix64(h ⊻ (UInt64(d + 1) * 0xbf58476d1ce4e5b9))
    return splitmix64(h ⊻ UInt64(e + 1))
end

# Returns:
#   0  -> FAST REJECT (Tier 0 or Tier 1)
#   1  -> FAST ACCEPT (unique strict maximizer at Tier 0 or Tier 1)
#  -1  -> UNRESOLVED TIE (ws.tied_edges contains all tied removable edge indices, including new_idx)
function fast_tier01_test!(
    ws::AugmentationWorkspace{D}, spec::EdgeProblemSpec{D}, new_idx::Int
)::Int where {D}
    compute_removable_edges!(ws, spec)

    num_dist = ws.num_dist
    removable = ws.removable
    tied = ws.tied_edges
    empty!(tied)

    # Tier 0: O(E) local endpoint + multiplicity + color invariant.
    v_new = tier1_invariant(Val(D), ws, spec, new_idx)
    @inbounds for idx in 1:num_dist
        removable[idx] || continue
        idx == new_idx && continue
        v_cur = tier1_invariant(Val(D), ws, spec, idx)
        if v_cur > v_new
            return 0
        elseif v_cur == v_new
            push!(tied, idx)
        end
    end
    isempty(tied) && return 1
    push!(tied, new_idx)

    # Tier 1: O(|A| + |E|) 1-hop neighborhood multiset signature tie-breaker.
    nb_sig = ws.nb_sig
    active_list = ws.active_list
    @inbounds for v in active_list
        nb_sig[v] = UInt64(0)
    end
    e_src = ws.e_src
    e_dst = ws.e_dst
    e_col = ws.e_col
    e_mult = ws.e_mult
    deg = ws.deg
    kappa = spec.kappa
    if !D
        @inbounds for i in 1:num_dist
            u = e_src[i]
            v = e_dst[i]
            c = e_col[i]
            m = e_mult[i]
            lp = u == v ? 1 : 0
            nb_sig[u] += mix_edge_signature(deg[v], kappa[v], c, m, lp)
            if u != v
                nb_sig[v] += mix_edge_signature(deg[u], kappa[u], c, m, 0)
            end
        end
    else
        out_deg = ws.out_deg
        in_deg = ws.in_deg
        @inbounds for i in 1:num_dist
            u = e_src[i]
            v = e_dst[i]
            c = e_col[i]
            m = e_mult[i]
            lp = u == v ? 1 : 0
            hu = mix_edge_signature(
                out_deg[v] * 1024 + in_deg[v], kappa[v], c, m, lp * 2 + 1
            )
            hv = mix_edge_signature(
                out_deg[u] * 1024 + in_deg[u], kappa[u], c, m, lp * 2 + 2
            )
            nb_sig[u] += hu
            nb_sig[v] += hv
        end
    end

    su = @inbounds nb_sig[e_src[new_idx]]
    sv = @inbounds nb_sig[e_dst[new_idx]]
    new_t1 = (!D && su > sv) ? (sv, su) : (su, sv)

    tied_next = ws.tied_next
    empty!(tied_next)
    @inbounds for idx in tied
        idx == new_idx && continue
        au = nb_sig[e_src[idx]]
        av = nb_sig[e_dst[idx]]
        cur_t1 = (!D && au > av) ? (av, au) : (au, av)
        if cur_t1 > new_t1
            return 0
        elseif cur_t1 == new_t1
            push!(tied_next, idx)
        end
    end
    isempty(tied_next) && return 1
    push!(tied_next, new_idx)
    resize!(tied, length(tied_next))
    copyto!(tied, tied_next)
    return -1
end

# --- Zero-allocation CSR builders for active subgraph and full graph ---

function sort_csr_rows!(
    offsets::Vector{Int}, targets::Vector{Int}, ec::Vector{Int}, mult::Vector{Int}, n::Int
)::Nothing
    @inbounds for u in 1:n
        lo = offsets[u]
        hi = offsets[u + 1] - 1
        for i in (lo + 1):hi
            t = targets[i]
            c = ec[i]
            m = mult[i]
            j = i - 1
            while j >= lo && (targets[j] > t || (targets[j] == t && ec[j] > c))
                targets[j + 1] = targets[j]
                ec[j + 1] = ec[j]
                mult[j + 1] = mult[j]
                j -= 1
            end
            targets[j + 1] = t
            ec[j + 1] = c
            mult[j + 1] = m
        end
    end
    return nothing
end

function build_active_graph!(
    ws::AugmentationWorkspace{D}, spec::EdgeProblemSpec{D}
)::ColoredMultigraph{D} where {D}
    active_list = ws.active_list
    active_pos = ws.active_pos
    na = length(active_list)
    num_dist = ws.num_dist

    act_colors = ws.act_colors
    act_offsets = ws.act_offsets
    act_targets = ws.act_targets
    act_ec = ws.act_ec
    act_mult = ws.act_mult
    act_cursor = ws.act_cursor

    resize!(act_colors, na)
    resize!(act_offsets, na + 1)
    resize!(act_targets, num_dist)
    resize!(act_ec, num_dist)
    resize!(act_mult, num_dist)
    resize!(act_cursor, na)

    kappa = spec.kappa
    @inbounds for a in 1:na
        act_colors[a] = kappa[active_list[a]]
    end
    fill!(act_offsets, 0)

    e_src = ws.e_src
    e_dst = ws.e_dst
    e_col = ws.e_col
    e_mult = ws.e_mult
    @inbounds for i in 1:num_dist
        au = active_pos[e_src[i]]
        av = active_pos[e_dst[i]]
        src = (!D && au > av) ? av : au
        act_offsets[src + 1] += 1
    end
    @inbounds act_offsets[1] = 1
    @inbounds for a in 1:na
        act_offsets[a + 1] += act_offsets[a]
        act_cursor[a] = act_offsets[a]
    end
    @inbounds for i in 1:num_dist
        au = active_pos[e_src[i]]
        av = active_pos[e_dst[i]]
        src, dst = (!D && au > av) ? (av, au) : (au, av)
        p = act_cursor[src]
        act_targets[p] = dst
        act_ec[p] = e_col[i]
        act_mult[p] = e_mult[i]
        act_cursor[src] = p + 1
    end
    sort_csr_rows!(act_offsets, act_targets, act_ec, act_mult, na)
    return ColoredMultigraph{D}(
        act_colors, act_offsets, act_targets, act_ec, act_mult, ws.num_edges
    )
end

function build_full_graph!(
    ws::AugmentationWorkspace{D}, spec::EdgeProblemSpec{D}; sorted::Bool=false
)::ColoredMultigraph{D} where {D}
    n = spec.n
    num_dist = ws.num_dist
    full_offsets = ws.full_offsets
    full_targets = ws.full_targets
    full_ec = ws.full_ec
    full_mult = ws.full_mult
    full_cursor = ws.full_cursor

    resize!(full_targets, num_dist)
    resize!(full_ec, num_dist)
    resize!(full_mult, num_dist)
    fill!(full_offsets, 0)

    e_src = ws.e_src
    e_dst = ws.e_dst
    e_col = ws.e_col
    e_mult = ws.e_mult
    @inbounds for i in 1:num_dist
        full_offsets[e_src[i] + 1] += 1
    end
    @inbounds full_offsets[1] = 1
    @inbounds for v in 1:n
        full_offsets[v + 1] += full_offsets[v]
        full_cursor[v] = full_offsets[v]
    end
    @inbounds for i in 1:num_dist
        u = e_src[i]
        p = full_cursor[u]
        full_targets[p] = e_dst[i]
        full_ec[p] = e_col[i]
        full_mult[p] = e_mult[i]
        full_cursor[u] = p + 1
    end
    sorted && sort_csr_rows!(full_offsets, full_targets, full_ec, full_mult, n)
    return ColoredMultigraph{D}(
        spec.problem_colors, full_offsets, full_targets, full_ec, full_mult, ws.num_edges
    )
end

# --- Tier 2: Exact canonicalization + AutomorphismGroup orbit test ---

# Returns `(accepted::Bool, G_Y)` where `G_Y` views `ws.canon_ws.aut`.
function tier2_canonical_test!(
    ws::AugmentationWorkspace{D}, spec::EdgeProblemSpec{D}, new_idx::Int
) where {D}
    y_active = build_active_graph!(ws, spec)
    c_y, G_y = canonicalize_with_group!(ws.canon_ws, y_active)

    tied = ws.tied_edges
    active_pos = ws.active_pos
    e_src = ws.e_src
    e_dst = ws.e_dst
    e_col = ws.e_col

    best_idx = 0
    best_code = (0, 0, 0)
    @inbounds for idx in tied
        ru = canonical_rank(c_y, active_pos[e_src[idx]])
        rv = canonical_rank(c_y, active_pos[e_dst[idx]])
        code = (!D && ru > rv) ? (rv, ru, e_col[idx]) : (ru, rv, e_col[idx])
        if best_idx == 0 || code > best_code
            best_idx = idx
            best_code = code
        end
    end
    best_idx == new_idx && return (true, G_y)
    has_trivial_automorphisms(G_y) && return (false, G_y)

    # Quick vertex-orbit filter before running edge-orbit BFS.
    orbs = orbits(G_y)
    au_new = @inbounds active_pos[e_src[new_idx]]
    av_new = @inbounds active_pos[e_dst[new_idx]]
    au_best = @inbounds active_pos[e_src[best_idx]]
    av_best = @inbounds active_pos[e_dst[best_idx]]
    if D
        @inbounds (orbs[au_new] == orbs[au_best] && orbs[av_new] == orbs[av_best]) ||
            return (false, G_y)
    else
        @inbounds (
            (orbs[au_new] == orbs[au_best] && orbs[av_new] == orbs[av_best]) ||
            (orbs[au_new] == orbs[av_best] && orbs[av_new] == orbs[au_best])
        ) || return (false, G_y)
    end

    # Exact edge-orbit BFS starting from best_idx using sparse generators of G_y.
    num_dist = ws.num_dist
    orb_seen = ws.orb_seen
    old_orb_len = length(orb_seen)
    if old_orb_len < num_dist
        resize!(orb_seen, num_dist)
        @inbounds for i in (old_orb_len + 1):num_dist
            orb_seen[i] = 0
        end
    end
    ws.orb_stamp += 1
    if ws.orb_stamp == typemax(Int)
        fill!(orb_seen, 0)
        ws.orb_stamp = 1
    end
    stamp = ws.orb_stamp
    queue = ws.orb_queue
    empty!(queue)
    @inbounds orb_seen[best_idx] = stamp
    push!(queue, best_idx)

    gens = sparse_generators(G_y)
    ng = length(gens)
    active_list = ws.active_list
    head = 1
    @inbounds while head <= length(queue)
        cur_idx = queue[head]
        head += 1
        au = active_pos[e_src[cur_idx]]
        av = active_pos[e_dst[cur_idx]]
        gamma = e_col[cur_idx]
        for k in 1:ng
            gen = gens[k]
            au2 = gen[au]
            av2 = gen[av]
            u2 = active_list[au2]
            v2 = active_list[av2]
            nxt_idx = lookup_edge(ws, u2, v2, gamma)
            if nxt_idx == new_idx
                return (true, G_y)
            elseif nxt_idx > 0 && orb_seen[nxt_idx] != stamp
                orb_seen[nxt_idx] = stamp
                push!(queue, nxt_idx)
            end
        end
    end
    return (false, G_y)
end

# --- In-flight monotone structural constraint pruning ---

# Sound partial bridge-free check when boundary_vertices is non-empty:
# fuses all boundary-attached and open interior vertices into supervertex 1; any bridge
# isolating a closed unattached interior subtree is permanently unrepairable.
function prune_partial_bridge_free(
    scratch::PruningScratch,
    g::ColoredMultigraph,
    remaining_degrees::Vector{Int},
    boundary_vertices::Vector{Int},
)::Bool
    n = num_vertices(g)
    n <= 1 && return false
    m, _ = prepare_partial_interior!(scratch, g, remaining_degrees, boundary_vertices)
    m <= 1 && return false
    has_super, m_super = contract_supervertex!(
        Val(:attached_or_open), scratch, n, remaining_degrees
    )
    (has_super && m_super > 1) || return false
    build_mapped_undirected_csr!(scratch, g, m_super)
    return !dfs_is_bridgeless!(scratch, m_super)
end

function in_flight_prune!(
    ws::AugmentationWorkspace{D}, spec::EdgeProblemSpec{D}
)::Bool where {D}
    c = spec.constraints
    min_ec = c.min_edge_connectivity
    need_2ec =
        min_ec == 2 ||
        (c.bridge_free && isempty(spec.boundary_vertices) && spec.connectivity == Connected)
    need_3ec = min_ec == 3
    need_bridge_free =
        c.bridge_free &&
        !isempty(spec.boundary_vertices) &&
        min_ec < 2 &&
        spec.connectivity == Connected
    need_girth = c.min_girth >= 4
    (need_2ec || need_3ec || need_bridge_free || need_girth) || return false

    g_full = build_full_graph!(ws, spec; sorted=false)
    scratch = ws.pruning_scratch
    if need_3ec
        prune_partial_3edge_connected(
            scratch, g_full, ws.rem_deg; boundary_vertices=spec.boundary_vertices
        ) && return true
    elseif need_2ec
        prune_partial_2edge_connected(
            scratch, g_full, ws.rem_deg; boundary_vertices=spec.boundary_vertices
        ) && return true
    elseif need_bridge_free
        prune_partial_bridge_free(scratch, g_full, ws.rem_deg, spec.boundary_vertices) &&
            return true
    end
    if need_girth
        undirected_girth!(scratch, g_full) < c.min_girth && return true
    end
    return false
end

# --- Orbit-pruned candidate edge generation at parent X ---

@inline function emit_admissible_edges!(
    ::Val{false}, ws::AugmentationWorkspace, spec::EdgeProblemSpec, u::Int, v::Int
)::Nothing
    if u == v
        spec.eff_allow_loops || return nothing
        @inbounds ws.rem_deg[u] >= 2 || return nothing
    else
        @inbounds (ws.rem_deg[u] >= 1 && ws.rem_deg[v] >= 1) || return nothing
    end
    @inbounds spec.allowed_undir[spec.problem_colors[u], spec.problem_colors[v]] ||
        return nothing
    src, dst = u <= v ? (u, v) : (v, u)
    if spec.eff_max_mult < typemax(Int)
        idx = lookup_edge(ws, src, dst, 1)
        idx > 0 && @inbounds(ws.e_mult[idx] >= spec.eff_max_mult) && return nothing
    end
    push!(ws.cand_u, src)
    push!(ws.cand_v, dst)
    push!(ws.cand_c, 1)
    return nothing
end

@inline function emit_admissible_edges!(
    ::Val{true}, ws::AugmentationWorkspace, spec::EdgeProblemSpec, u::Int, v::Int
)::Nothing
    if u == v
        spec.eff_allow_loops || return nothing
        @inbounds ws.rem_deg[u] >= 2 || return nothing
    else
        @inbounds (ws.rem_deg[u] >= 1 && ws.rem_deg[v] >= 1) || return nothing
        if spec.forbid_parallel_pairs && has_any_pair_edge(ws, u, v)
            return nothing
        end
    end
    cu = @inbounds spec.problem_colors[u]
    cv = @inbounds spec.problem_colors[v]
    ns = spec.ns
    nt = spec.nt
    rem_src = ws.rem_src
    rem_tgt = ws.rem_tgt
    is_loop = u == v
    @inbounds for sc in 1:ns
        rem_src[u, sc] > 0 || continue
        for tc in 1:nt
            rem_tgt[v, tc] > 0 || continue
            ok = if is_loop
                spec.loops_dir[cu, sc, tc]
            else
                spec.allowed_dir[cu, sc, cv, tc]
            end
            ok || continue
            gamma = sc + (tc - 1) * ns
            if spec.eff_max_mult < typemax(Int)
                idx = lookup_edge(ws, u, v, gamma)
                idx > 0 && ws.e_mult[idx] >= spec.eff_max_mult && continue
            end
            push!(ws.cand_u, u)
            push!(ws.cand_v, v)
            push!(ws.cand_c, gamma)
        end
    end
    return nothing
end

function compute_untouched_representatives!(
    ws::AugmentationWorkspace{D}, spec::EdgeProblemSpec{D}
)::Nothing where {D}
    first_u = ws.first_untouched
    second_u = ws.second_untouched
    active = ws.active
    koff = spec.kappa_offsets
    kmem = spec.kappa_members
    @inbounds for k in 1:spec.num_kappa
        f1 = 0
        f2 = 0
        for idx in koff[k]:(koff[k + 1] - 1)
            v = kmem[idx]
            active[v] && continue
            if f1 == 0
                f1 = v
            else
                f2 = v
                break
            end
        end
        first_u[k] = f1
        second_u[k] = f2
    end
    return nothing
end

function generate_candidates!(
    ws::AugmentationWorkspace{D}, spec::EdgeProblemSpec{D}, G_x::AutomorphismGroup
)::Nothing where {D}
    active_list = ws.active_list
    na = length(active_list)
    trivial = has_trivial_automorphisms(G_x)
    vorbs = orbits(G_x)

    # Case 1: Both endpoints active (u, v in A(X)).
    if na > 0
        if trivial
            @inbounds for au in 1:na
                u = active_list[au]
                ws.rem_deg[u] > 0 || continue
                av_start = D ? 1 : au
                for av in av_start:na
                    v = active_list[av]
                    ws.rem_deg[v] > 0 || continue
                    emit_admissible_edges!(Val(D), ws, spec, u, v)
                end
            end
        else
            needed = na * na
            pair_seen = ws.pair_seen
            old_pair_len = length(pair_seen)
            if old_pair_len < needed
                resize!(pair_seen, needed)
                @inbounds for i in (old_pair_len + 1):needed
                    pair_seen[i] = 0
                end
            end
            ws.pair_stamp += 1
            if ws.pair_stamp == typemax(Int)
                fill!(pair_seen, 0)
                ws.pair_stamp = 1
            end
            stamp = ws.pair_stamp
            pqueue = ws.pair_queue
            gens = sparse_generators(G_x)
            ng = length(gens)

            @inbounds for au in 1:na
                u = active_list[au]
                ws.rem_deg[u] > 0 || continue
                av_start = D ? 1 : au
                for av in av_start:na
                    v = active_list[av]
                    ws.rem_deg[v] > 0 || continue
                    code0 = (au - 1) * na + av
                    pair_seen[code0] == stamp && continue

                    # Mark entire G_x-orbit of pair (au, av) in pair_seen.
                    pair_seen[code0] = stamp
                    empty!(pqueue)
                    push!(pqueue, code0)
                    qhead = 1
                    while qhead <= length(pqueue)
                        code = pqueue[qhead]
                        qhead += 1
                        a1 = div(code - 1, na) + 1
                        b1 = code - (a1 - 1) * na
                        for k in 1:ng
                            gen = gens[k]
                            a2 = gen[a1]
                            b2 = gen[b1]
                            if !D && a2 > b2
                                a2, b2 = b2, a2
                            end
                            code2 = (a2 - 1) * na + b2
                            if pair_seen[code2] != stamp
                                pair_seen[code2] = stamp
                                push!(pqueue, code2)
                            end
                        end
                    end
                    emit_admissible_edges!(Val(D), ws, spec, u, v)
                end
            end
        end
    end

    # Compute first/second untouched vertex per kappa-class.
    compute_untouched_representatives!(ws, spec)
    first_u = ws.first_untouched
    second_u = ws.second_untouched

    # Case 2: One endpoint active (u in A(X)), one endpoint untouched (v not in A(X)).
    if na > 0
        @inbounds for au in 1:na
            (!trivial && vorbs[au] != au) && continue
            u = active_list[au]
            ws.rem_deg[u] > 0 || continue
            for k in 1:spec.num_kappa
                v = first_u[k]
                v == 0 && continue
                ws.rem_deg[v] > 0 || continue
                emit_admissible_edges!(Val(D), ws, spec, u, v)
                if D
                    emit_admissible_edges!(Val(D), ws, spec, v, u)
                end
            end
        end
    end

    # Case 3: Both endpoints untouched (allowed in AnyConnectivity, or at depth 0 with no fixed root).
    if spec.connectivity == AnyConnectivity || (ws.num_edges == 0 && spec.root_vertex == 0)
        @inbounds for k1 in 1:spec.num_kappa
            u1 = first_u[k1]
            u1 == 0 && continue
            ws.rem_deg[u1] > 0 || continue
            # Self-loop on u1.
            emit_admissible_edges!(Val(D), ws, spec, u1, u1)
            # Same-class pair (u1, u2).
            u2 = second_u[k1]
            if u2 != 0 && ws.rem_deg[u2] > 0
                emit_admissible_edges!(Val(D), ws, spec, u1, u2)
            end
            # Cross-class pair (u1, v1).
            k2_start = D ? 1 : (k1 + 1)
            for k2 in k2_start:spec.num_kappa
                k2 == k1 && continue
                v1 = first_u[k2]
                v1 == 0 && continue
                ws.rem_deg[v1] > 0 || continue
                emit_admissible_edges!(Val(D), ws, spec, u1, v1)
            end
        end
    end
    return nothing
end

# --- Exact Leaf Weight Computation and Emission ---

function symmetry_factor_from_canonicalization(
    g::ColoredMultigraph{D}, c::Canonicalization
)::BigInt where {D}
    factor = group_order(c)
    offsets = g.offsets
    targets = g.targets
    mults = g.multiplicities
    @inbounds for u in 1:num_vertices(g)
        for idx in offsets[u]:(offsets[u + 1] - 1)
            m = mults[idx]
            m > 1 && (factor *= factorial(big(m)))
            if !D && targets[idx] == u
                factor <<= m
            end
        end
    end
    return factor
end

function materialize_port_edges(
    ws::AugmentationWorkspace{true}, spec::EdgeProblemSpec{true}
)::Vector{ColoredPortEdge}
    pedges = Vector{ColoredPortEdge}(undef, spec.total_edges)
    pos = 0
    ns = spec.ns
    e_src = ws.e_src
    e_dst = ws.e_dst
    e_col = ws.e_col
    e_mult = ws.e_mult
    @inbounds for i in 1:ws.num_dist
        u = e_src[i]
        v = e_dst[i]
        gamma = e_col[i]
        sc = mod1(gamma, ns)
        tc = div(gamma - 1, ns) + 1
        edge = ColoredPortEdge(u, v, sc, tc)
        for _ in 1:e_mult[i]
            pos += 1
            pedges[pos] = edge
        end
    end
    return pedges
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

@inline function build_leaf_result(
    ::UndirectedEmitter,
    ::AugmentationWorkspace{false},
    ::EdgeProblemSpec{false},
    canon_g::ColoredGraph,
    mult::BigInt,
)
    return GeneratedGraph{ColoredGraph,BigInt}(canon_g, mult, ColoredPortEdge[])
end

@inline function build_leaf_result(
    ::Union{PortMultiplicityEmitter,PrunedPortEmitter},
    ws::AugmentationWorkspace{true},
    spec::EdgeProblemSpec{true},
    canon_g::ColoredDiGraph,
    mult::BigInt,
)
    return GeneratedGraph{ColoredDiGraph,BigInt}(
        canon_g, mult, materialize_port_edges(ws, spec)
    )
end

@inline function build_leaf_result(
    emitter::MatchingSignsEmitter,
    ws::AugmentationWorkspace{true},
    spec::EdgeProblemSpec{true},
    canon_g::ColoredDiGraph,
    mult::BigInt,
)
    sgn = matching_sign_at_leaf(ws, spec, emitter)
    return GeneratedGraph{ColoredDiGraph,BigInt}(
        canon_g, sgn < 0 ? -mult : mult, materialize_port_edges(ws, spec)
    )
end

function emit_leaf!(
    sink::F, ws::AugmentationWorkspace{D}, spec::EdgeProblemSpec{D}, emitter::E
)::Nothing where {F,D,E}
    g_leaf = build_full_graph!(ws, spec; sorted=true)
    if spec.has_constraints
        satisfies_constraints(
            ws.pruning_scratch,
            g_leaf,
            spec.constraints;
            boundary_vertices=spec.boundary_vertices,
        ) || return nothing
    end
    c_leaf = canonicalize!(ws.canon_ws, g_leaf)
    canon_g = canonical_form(g_leaf, c_leaf)
    sym_f = symmetry_factor_from_canonicalization(g_leaf, c_leaf)
    mult, remainder = divrem(spec.combinatoric, sym_f)
    iszero(remainder) ||
        error("Internal error: symmetry factor does not divide combinatoric factor.")
    sink(build_leaf_result(emitter, ws, spec, canon_g, mult))
    return nothing
end

# --- Recursive McKay Edge-Augmentation DFS ---

@inline function check_pruned_keep(
    ws::AugmentationWorkspace{D},
    spec::EdgeProblemSpec{D},
    emitter,
    u::Int,
    v::Int,
    gamma::Int,
)::Bool where {D}
    return true
end

@inline function check_pruned_keep(
    ws::AugmentationWorkspace{true},
    spec::EdgeProblemSpec{true},
    emitter::PrunedPortEmitter,
    u::Int,
    v::Int,
    gamma::Int,
)::Bool
    sc = mod1(gamma, spec.ns)
    tc = div(gamma - 1, spec.ns) + 1
    edge = ColoredPortEdge(u, v, sc, tc)
    push!(ws.port_edges_buf, edge)
    state = ColoredPortState(PortMatchingState(ws.port_edges_buf, ws.rem_src, ws.rem_tgt))
    return keep(emitter.rule, state, edge)
end

@inline function undo_pruned_keep!(ws::AugmentationWorkspace, emitter)::Nothing
    return nothing
end

@inline function undo_pruned_keep!(
    ws::AugmentationWorkspace{true}, ::PrunedPortEmitter
)::Nothing
    pop!(ws.port_edges_buf)
    return nothing
end

function augmentation_expand!(
    sink::F,
    ws::AugmentationWorkspace{D},
    spec::EdgeProblemSpec{D},
    emitter::E,
    G_parent::AutomorphismGroup,
)::Nothing where {F,D,E}
    cand_start = length(ws.cand_u) + 1
    generate_candidates!(ws, spec, G_parent)
    cand_end = length(ws.cand_u)

    total_edges = spec.total_edges
    n = spec.n
    is_conn = spec.connectivity == Connected

    @inbounds for ci in cand_start:cand_end
        u = ws.cand_u[ci]
        v = ws.cand_v[ci]
        gamma = ws.cand_c[ci]
        idx, is_new, pushed_u, pushed_v = push_augmentation_edge!(ws, spec, u, v, gamma)

        keep_ok = check_pruned_keep(ws, spec, emitter, u, v, gamma)
        if keep_ok
            # O(1) active-subgraph connectivity feasibility bound.
            feasible = true
            if is_conn
                rem_e = total_edges - ws.num_edges
                na = length(ws.active_list)
                if rem_e < n - na || (na < n && ws.active_rem_deg == 0)
                    feasible = false
                end
            end

            if feasible
                t01 = fast_tier01_test!(ws, spec, idx)
                if t01 != 0
                    if ws.num_edges == total_edges
                        if t01 == 1
                            emit_leaf!(sink, ws, spec, emitter)
                        else
                            accepted, _ = tier2_canonical_test!(ws, spec, idx)
                            accepted && emit_leaf!(sink, ws, spec, emitter)
                        end
                    else
                        if !in_flight_prune!(ws, spec)
                            if t01 == -1
                                accepted, G_child = tier2_canonical_test!(ws, spec, idx)
                                if accepted
                                    augmentation_expand!(sink, ws, spec, emitter, G_child)
                                end
                            else
                                y_active = build_active_graph!(ws, spec)
                                G_child = automorphism_group!(ws.canon_ws, y_active)
                                augmentation_expand!(sink, ws, spec, emitter, G_child)
                            end
                        end
                    end
                end
            end
        end

        undo_pruned_keep!(ws, emitter)
        pop_augmentation_edge!(ws, spec, u, v, gamma, idx, is_new, pushed_u, pushed_v)
    end

    resize!(ws.cand_u, cand_start - 1)
    resize!(ws.cand_v, cand_start - 1)
    resize!(ws.cand_c, cand_start - 1)
    return nothing
end

# --- Deterministic Depth-k Frontier Snapshots for Sharding & Threading ---

struct FrontierNode
    edges::Vector{NTuple{3,Int}}
end

function collect_frontier_expand!(
    frontier::Vector{FrontierNode},
    path::Vector{NTuple{3,Int}},
    split_depth::Int,
    ws::AugmentationWorkspace{D},
    spec::EdgeProblemSpec{D},
    emitter::E,
    G_parent::AutomorphismGroup,
)::Nothing where {D,E}
    cand_start = length(ws.cand_u) + 1
    generate_candidates!(ws, spec, G_parent)
    cand_end = length(ws.cand_u)

    total_edges = spec.total_edges
    n = spec.n
    is_conn = spec.connectivity == Connected

    @inbounds for ci in cand_start:cand_end
        u = ws.cand_u[ci]
        v = ws.cand_v[ci]
        gamma = ws.cand_c[ci]
        idx, is_new, pushed_u, pushed_v = push_augmentation_edge!(ws, spec, u, v, gamma)

        keep_ok = check_pruned_keep(ws, spec, emitter, u, v, gamma)
        if keep_ok
            feasible = true
            if is_conn
                rem_e = total_edges - ws.num_edges
                na = length(ws.active_list)
                if rem_e < n - na || (na < n && ws.active_rem_deg == 0)
                    feasible = false
                end
            end

            if feasible
                t01 = fast_tier01_test!(ws, spec, idx)
                if t01 != 0
                    if ws.num_edges == split_depth
                        accepted = true
                        if t01 == -1
                            accepted, _ = tier2_canonical_test!(ws, spec, idx)
                        end
                        if accepted &&
                            (ws.num_edges == total_edges || !in_flight_prune!(ws, spec))
                            push!(path, (u, v, gamma))
                            push!(frontier, FrontierNode(copy(path)))
                            pop!(path)
                        end
                    else
                        if !in_flight_prune!(ws, spec)
                            if t01 == -1
                                accepted, G_child = tier2_canonical_test!(ws, spec, idx)
                                if accepted
                                    push!(path, (u, v, gamma))
                                    collect_frontier_expand!(
                                        frontier,
                                        path,
                                        split_depth,
                                        ws,
                                        spec,
                                        emitter,
                                        G_child,
                                    )
                                    pop!(path)
                                end
                            else
                                y_active = build_active_graph!(ws, spec)
                                G_child = automorphism_group!(ws.canon_ws, y_active)
                                push!(path, (u, v, gamma))
                                collect_frontier_expand!(
                                    frontier, path, split_depth, ws, spec, emitter, G_child
                                )
                                pop!(path)
                            end
                        end
                    end
                end
            end
        end

        undo_pruned_keep!(ws, emitter)
        pop_augmentation_edge!(ws, spec, u, v, gamma, idx, is_new, pushed_u, pushed_v)
    end

    resize!(ws.cand_u, cand_start - 1)
    resize!(ws.cand_v, cand_start - 1)
    resize!(ws.cand_c, cand_start - 1)
    return nothing
end

function replay_and_expand!(
    sink::F,
    node::FrontierNode,
    ws::AugmentationWorkspace{D},
    spec::EdgeProblemSpec{D},
    emitter::E,
)::Nothing where {F,D,E}
    reset_workspace!(ws, spec)
    edges = node.edges
    @inbounds for k in eachindex(edges)
        u, v, gamma = edges[k]
        push_augmentation_edge!(ws, spec, u, v, gamma)
        if has_edge_keep(emitter)
            sc = mod1(gamma, spec.ns)
            tc = div(gamma - 1, spec.ns) + 1
            push!(ws.port_edges_buf, ColoredPortEdge(u, v, sc, tc))
        end
    end
    if ws.num_edges == spec.total_edges
        emit_leaf!(sink, ws, spec, emitter)
    else
        y_active = build_active_graph!(ws, spec)
        G_node = automorphism_group!(ws.canon_ws, y_active)
        augmentation_expand!(sink, ws, spec, emitter, G_node)
    end
    return nothing
end

function augmentation_edge_choose_split_depth(total_edges::Int)::Int
    total_edges <= 2 && return total_edges
    return min(max(2, div(total_edges, 3)), min(total_edges - 1, 4))
end

function collect_frontier(
    spec::EdgeProblemSpec{D}, emitter::E
)::Vector{FrontierNode} where {D,E}
    ws = AugmentationWorkspace(spec)
    frontier = FrontierNode[]
    path = NTuple{3,Int}[]
    split_depth = augmentation_edge_choose_split_depth(spec.total_edges)
    y_active = build_active_graph!(ws, spec)
    G_root = automorphism_group!(ws.canon_ws, y_active)
    collect_frontier_expand!(frontier, path, split_depth, ws, spec, emitter, G_root)
    return frontier
end

# --- Serial vs Threaded Dispatch (--trim=safe clean) ---

function run_augmentation_worker(
    ::Type{R},
    frontier::Vector{FrontierNode},
    indices::Vector{Int},
    worker_id::Int,
    num_workers::Int,
    spec::EdgeProblemSpec{D},
    emitter::E,
)::Vector{R} where {R,D,E}
    ws = AugmentationWorkspace(spec)
    local_out = R[]
    sink = Base.Fix1(push!, local_out)
    for pos in worker_id:num_workers:length(indices)
        replay_and_expand!(sink, frontier[indices[pos]], ws, spec, emitter)
    end
    return local_out
end

function run_augmentation_serial!(
    sink::F, spec::EdgeProblemSpec{D}, emitter::E, shard_res::Int, shard_mod::Int
)::Nothing where {F,D,E}
    if shard_mod == 0
        ws = AugmentationWorkspace(spec)
        y_active = build_active_graph!(ws, spec)
        G_root = automorphism_group!(ws.canon_ws, y_active)
        augmentation_expand!(sink, ws, spec, emitter, G_root)
    else
        frontier = collect_frontier(spec, emitter)
        ws = AugmentationWorkspace(spec)
        for idx in eachindex(frontier)
            mod(idx - 1, shard_mod) == shard_res || continue
            replay_and_expand!(sink, frontier[idx], ws, spec, emitter)
        end
    end
    return nothing
end

function run_augmentation_threaded!(
    sink::F, ::Type{R}, spec::EdgeProblemSpec{D}, emitter::E, shard_res::Int, shard_mod::Int
)::Nothing where {F,R,D,E}
    frontier = collect_frontier(spec, emitter)
    indices = if shard_mod == 0
        collect(1:length(frontier))
    else
        Int[idx for idx in eachindex(frontier) if mod(idx - 1, shard_mod) == shard_res]
    end
    isempty(indices) && return nothing

    num_workers = min(Threads.nthreads(), length(indices))
    if num_workers <= 1
        ws = AugmentationWorkspace(spec)
        for idx in indices
            replay_and_expand!(sink, frontier[idx], ws, spec, emitter)
        end
        return nothing
    end

    tasks = Vector{Task}(undef, num_workers)
    for wid in 1:num_workers
        tasks[wid] = Threads.@spawn run_augmentation_worker(
            R, frontier, indices, wid, num_workers, spec, emitter
        )
    end
    merged = R[]
    for wid in 1:num_workers
        chunk = fetch(tasks[wid])::Vector{R}
        append!(merged, chunk)
    end
    sort!(merged; by=r -> r.graph)
    for r in merged
        sink(r)
    end
    return nothing
end

function check_problem_feasible(spec::EdgeProblemSpec)::Bool
    spec.total_edges < 0 && return false
    if spec.constraints.max_degree < typemax(Int)
        @inbounds for d in spec.target_deg
            d > spec.constraints.max_degree && return false
        end
    end
    if spec.connectivity == Connected && spec.n >= 2
        spec.total_edges < spec.n - 1 && return false
        @inbounds for d in spec.target_deg
            d == 0 && return false
        end
    end
    return true
end

function emit_edgeless_augmentation!(
    sink::F, spec::EdgeProblemSpec{D}, emitter::E, shard_res::Int, shard_mod::Int
)::Nothing where {F,D,E}
    shard_mod > 0 && shard_res != 0 && return nothing
    spec.connectivity == Connected && spec.n > 1 && return nothing
    ws = AugmentationWorkspace(spec)
    emit_leaf!(sink, ws, spec, emitter)
    return nothing
end

Base.@constprop :aggressive function run_augmentation!(
    sink::F,
    spec::EdgeProblemSpec{D},
    emitter::E,
    threads::Bool,
    shard_res::Int,
    shard_mod::Int,
)::Nothing where {F,D,E}
    check_problem_feasible(spec) || return nothing
    if spec.total_edges == 0
        emit_edgeless_augmentation!(sink, spec, emitter, shard_res, shard_mod)
        return nothing
    end
    R = result_type(emitter)
    if threads && Threads.nthreads() > 1 && spec.total_edges >= 2
        run_augmentation_threaded!(sink, R, spec, emitter, shard_res, shard_mod)
    else
        run_augmentation_serial!(sink, spec, emitter, shard_res, shard_mod)
    end
    return nothing
end

# --- MatchingSigns algebraic character fast path ---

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

# --- Public API: foreach_graph and generate_graphs ---

Base.@constprop :aggressive function foreach_graph(
    f::F,
    p::DegreeSequence,
    connectivity::Connectivity=Connected;
    constraints::GraphConstraints=GraphConstraints(; connectivity),
    max_multiplicity::Integer=constraints.max_multiplicity,
    allow_loops::Bool=constraints.allow_loops,
    bridge_free::Bool=constraints.bridge_free,
    min_edge_connectivity::Integer=constraints.min_edge_connectivity,
    min_girth::Integer=constraints.min_girth,
    max_degree::Integer=constraints.max_degree,
    boundary_vertices=AutoBoundary(),
    threads::Bool=false,
    shard::Tuple{Integer,Integer}=(0, 1),
)::Nothing where {F}
    shard_res, shard_mod = parse_shard(shard)
    resolved_c, has_c = resolve_constraints(
        connectivity,
        constraints,
        max_multiplicity,
        allow_loops,
        bridge_free,
        min_edge_connectivity,
        min_girth,
        max_degree,
    )
    spec = build_undirected_spec(p, resolved_c, has_c, boundary_vertices)
    run_augmentation!(f, spec, UndirectedEmitter(), threads, shard_res, shard_mod)
    return nothing
end

Base.@constprop :aggressive function foreach_graph(
    f::F,
    p::DegreeHistogram,
    connectivity::Connectivity=Connected;
    constraints::GraphConstraints=GraphConstraints(; connectivity),
    max_multiplicity::Integer=constraints.max_multiplicity,
    allow_loops::Bool=constraints.allow_loops,
    bridge_free::Bool=constraints.bridge_free,
    min_edge_connectivity::Integer=constraints.min_edge_connectivity,
    min_girth::Integer=constraints.min_girth,
    max_degree::Integer=constraints.max_degree,
    boundary_vertices=AutoBoundary(),
    threads::Bool=false,
    shard::Tuple{Integer,Integer}=(0, 1),
)::Nothing where {F}
    return foreach_graph(
        f,
        to_degree_sequence(p),
        connectivity;
        constraints,
        max_multiplicity,
        allow_loops,
        bridge_free,
        min_edge_connectivity,
        min_girth,
        max_degree,
        boundary_vertices,
        threads,
        shard,
    )
end

Base.@constprop :aggressive function run_port_transport!(
    f::F,
    ::PortMatching,
    spec::EdgeProblemSpec{true},
    ::GraphConstraints,
    ::Bool,
    ::Multiplicities,
    threads::Bool,
    shard_res::Int,
    shard_mod::Int,
)::Nothing where {F}
    run_augmentation!(f, spec, PortMultiplicityEmitter(), threads, shard_res, shard_mod)
    return nothing
end

Base.@constprop :aggressive function run_port_transport!(
    f::F,
    ::PortMatching,
    spec::EdgeProblemSpec{true},
    ::GraphConstraints,
    ::Bool,
    transport::PrunedMultiplicities,
    threads::Bool,
    shard_res::Int,
    shard_mod::Int,
)::Nothing where {F}
    run_augmentation!(
        f, spec, PrunedPortEmitter(transport.rule), threads, shard_res, shard_mod
    )
    return nothing
end

Base.@constprop :aggressive function run_port_transport!(
    f::F,
    p::PortMatching,
    spec::EdgeProblemSpec{true},
    ::GraphConstraints,
    ::Bool,
    transport::MatchingSigns,
    threads::Bool,
    shard_res::Int,
    shard_mod::Int,
)::Nothing where {F}
    nonzero, emitter = prepare_matching_signs(p, transport, spec)
    nonzero || return nothing
    run_augmentation!(f, spec, emitter, threads, shard_res, shard_mod)
    return nothing
end

# Arbitrary custom AbstractTransport{W}: retain frontier-DAG backend unchanged.
function run_port_transport!(
    f::F,
    p::PortMatching,
    spec::EdgeProblemSpec{true},
    resolved_c::GraphConstraints,
    has_c::Bool,
    transport::AbstractTransport,
    ::Bool,
    shard_res::Int,
    shard_mod::Int,
)::Nothing where {F}
    raw, _ = port_matchings(p, transport)
    results = port_results(p, resolved_c.connectivity, raw)
    if has_c
        scratch = PruningScratch()
        filtered = similar(results, 0)
        for r in results
            g_orig = port_graph(p, r.port_edges)
            if satisfies_constraints(
                scratch, g_orig, resolved_c; boundary_vertices=spec.boundary_vertices
            )
                push!(filtered, r)
            end
        end
        results = filtered
    end
    for idx in eachindex(results)
        if shard_mod == 0 || mod(idx - 1, shard_mod) == shard_res
            f(results[idx])
        end
    end
    return nothing
end

Base.@constprop :aggressive function foreach_graph(
    f::F,
    p::PortMatching,
    connectivity::Connectivity=Connected,
    transport::AbstractTransport=Multiplicities();
    constraints::GraphConstraints=GraphConstraints(; connectivity),
    max_multiplicity::Integer=constraints.max_multiplicity,
    allow_loops::Bool=constraints.allow_loops,
    bridge_free::Bool=constraints.bridge_free,
    min_edge_connectivity::Integer=constraints.min_edge_connectivity,
    min_girth::Integer=constraints.min_girth,
    max_degree::Integer=constraints.max_degree,
    boundary_vertices=AutoBoundary(),
    threads::Bool=false,
    shard::Tuple{Integer,Integer}=(0, 1),
)::Nothing where {F}
    shard_res, shard_mod = parse_shard(shard)
    resolved_c, has_c = resolve_constraints(
        connectivity,
        constraints,
        max_multiplicity,
        allow_loops,
        bridge_free,
        min_edge_connectivity,
        min_girth,
        max_degree,
    )
    spec = build_directed_spec(p, resolved_c, has_c, boundary_vertices)
    run_port_transport!(
        f, p, spec, resolved_c, has_c, transport, threads, shard_res, shard_mod
    )
    return nothing
end

"""
    generate_graphs(
        problem,
        connectivity=Connected[,
        transport=Multiplicities()];
        constraints=GraphConstraints(; connectivity),
        max_multiplicity=constraints.max_multiplicity,
        allow_loops=constraints.allow_loops,
        bridge_free=constraints.bridge_free,
        min_edge_connectivity=constraints.min_edge_connectivity,
        min_girth=constraints.min_girth,
        max_degree=constraints.max_degree,
        boundary_vertices=AutoBoundary(),
        threads=false,
        shard=(0, 1),
    )

Return one representative of every isomorphism class of graphs of `problem`, as a `Vector` of
[`GeneratedGraph`](@ref)s sorted by `graph`.

`problem` is a [`DegreeHistogram`](@ref), a [`DegreeSequence`](@ref) or a [`PortMatching`](@ref),
and `connectivity` a [`Connectivity`](@ref). Isomorphisms preserve vertex colors. Representatives,
their order and their weights are deterministic and exact. A `PortMatching` takes an
[`AbstractTransport`](@ref) for custom weights and pruning, by default
[`Multiplicities`](@ref)`()`.

Optional structural constraints may be supplied via `constraints::GraphConstraints` or
the keyword shortcuts `max_multiplicity`, `allow_loops`, `bridge_free`, `min_edge_connectivity`,
`min_girth`, and `max_degree`. Pass `threads=true` for deterministic multithreaded traversal, or
`shard=(res, mod)` for deterministic disjoint sharding.

# Examples
```jldoctest
julia> length(generate_graphs(DegreeHistogram([2, 0, 0, 2]), Connected))
3
```
"""
Base.@constprop :aggressive function generate_graphs(
    p::DegreeSequence,
    connectivity::Connectivity=Connected;
    constraints::GraphConstraints=GraphConstraints(; connectivity),
    max_multiplicity::Integer=constraints.max_multiplicity,
    allow_loops::Bool=constraints.allow_loops,
    bridge_free::Bool=constraints.bridge_free,
    min_edge_connectivity::Integer=constraints.min_edge_connectivity,
    min_girth::Integer=constraints.min_girth,
    max_degree::Integer=constraints.max_degree,
    boundary_vertices=AutoBoundary(),
    threads::Bool=false,
    shard::Tuple{Integer,Integer}=(0, 1),
)::Vector{GeneratedGraph{ColoredGraph,BigInt}}
    results = GeneratedGraph{ColoredGraph,BigInt}[]
    foreach_graph(
        Base.Fix1(push!, results),
        p,
        connectivity;
        constraints,
        max_multiplicity,
        allow_loops,
        bridge_free,
        min_edge_connectivity,
        min_girth,
        max_degree,
        boundary_vertices,
        threads,
        shard,
    )
    return sort!(results; by=r -> r.graph)
end

Base.@constprop :aggressive function generate_graphs(
    p::DegreeHistogram,
    connectivity::Connectivity=Connected;
    constraints::GraphConstraints=GraphConstraints(; connectivity),
    max_multiplicity::Integer=constraints.max_multiplicity,
    allow_loops::Bool=constraints.allow_loops,
    bridge_free::Bool=constraints.bridge_free,
    min_edge_connectivity::Integer=constraints.min_edge_connectivity,
    min_girth::Integer=constraints.min_girth,
    max_degree::Integer=constraints.max_degree,
    boundary_vertices=AutoBoundary(),
    threads::Bool=false,
    shard::Tuple{Integer,Integer}=(0, 1),
)::Vector{GeneratedGraph{ColoredGraph,BigInt}}
    return generate_graphs(
        to_degree_sequence(p),
        connectivity;
        constraints,
        max_multiplicity,
        allow_loops,
        bridge_free,
        min_edge_connectivity,
        min_girth,
        max_degree,
        boundary_vertices,
        threads,
        shard,
    )
end

Base.@constprop :aggressive function generate_graphs(
    p::PortMatching,
    connectivity::Connectivity=Connected,
    transport::AbstractTransport{W}=Multiplicities();
    constraints::GraphConstraints=GraphConstraints(; connectivity),
    max_multiplicity::Integer=constraints.max_multiplicity,
    allow_loops::Bool=constraints.allow_loops,
    bridge_free::Bool=constraints.bridge_free,
    min_edge_connectivity::Integer=constraints.min_edge_connectivity,
    min_girth::Integer=constraints.min_girth,
    max_degree::Integer=constraints.max_degree,
    boundary_vertices=AutoBoundary(),
    threads::Bool=false,
    shard::Tuple{Integer,Integer}=(0, 1),
)::Vector{GeneratedGraph{ColoredDiGraph,W}} where {W}
    results = GeneratedGraph{ColoredDiGraph,W}[]
    foreach_graph(
        Base.Fix1(push!, results),
        p,
        connectivity,
        transport;
        constraints,
        max_multiplicity,
        allow_loops,
        bridge_free,
        min_edge_connectivity,
        min_girth,
        max_degree,
        boundary_vertices,
        threads,
        shard,
    )
    return sort!(results; by=r -> r.graph)
end

# --- McKay (1998) Edge-Augmentation Canonical Construction Path ---

const EMPTY_INT_VECTOR = Int[]
const EMPTY_BIT_VECTOR = BitVector()
const EMPTY_INT_MATRIX = Matrix{Int}(undef, 0, 0)
const EMPTY_BIT_MATRIX = BitMatrix(undef, 0, 0)
const EMPTY_BIT_ARRAY4 = BitArray{4}(undef, 0, 0, 0, 0)
const EMPTY_BIT_ARRAY3 = BitArray{3}(undef, 0, 0, 0)

@inline function has_nontrivial_constraints(c::GraphConstraints)::Bool
    return c.max_multiplicity < typemax(Int) ||
           !c.allow_loops ||
           c.bridge_free ||
           c.min_edge_connectivity >= 2 ||
           c.min_girth > 1 ||
           c.max_degree < typemax(Int)
end

"""
    AutoBoundary()

Sentinel value for `boundary_vertices` in [`generate_graphs`](@ref) and
[`foreach_graph`](@ref) that automatically treats every degree-1 vertex with a unique vertex
color as a boundary leaf.
"""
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
# D = false, M = false: undirected single-color DegreeSequence.
# D = true,  M = false: bipartite directed PortMatching.
# D = true,  M = true : general mixed/undirected colored-port UndirectedPortMatching.
struct EdgeProblemSpec{D,M}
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
    pair_p1::Vector{Int}
    pair_p2::Vector{Int}
    pair_is_sym::BitVector
    pair_color_mat::Matrix{Int}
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
)::EdgeProblemSpec{false,false} where {B}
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
    return EdgeProblemSpec{false,false}(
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
        EMPTY_INT_VECTOR,
        EMPTY_INT_VECTOR,
        EMPTY_BIT_VECTOR,
        EMPTY_INT_MATRIX,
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
)::EdgeProblemSpec{true,false} where {B}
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
    return EdgeProblemSpec{true,false}(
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
        EMPTY_INT_VECTOR,
        EMPTY_INT_VECTOR,
        EMPTY_BIT_VECTOR,
        EMPTY_INT_MATRIX,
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

function build_mixed_port_spec(
    p::UndirectedPortMatching,
    c::GraphConstraints,
    has_constraints::Bool,
    boundary_vertices::B,
)::EdgeProblemSpec{true,true} where {B}
    ports = p.ports
    n, np = size(ports)
    total_deg = sum(ports; init=0)
    total_edges = isodd(total_deg) ? -1 : (total_deg >> 1)
    num_edge_colors = (np * (np + 1)) >> 1

    pair_p1 = Vector{Int}(undef, num_edge_colors)
    pair_p2 = Vector{Int}(undef, num_edge_colors)
    pair_is_sym = BitVector(undef, num_edge_colors)
    pair_color_mat = zeros(Int, np, np)
    gamma = 0
    @inbounds for p1 in 1:np, p2 in p1:np
        gamma += 1
        pair_p1[gamma] = p1
        pair_p2[gamma] = p2
        pair_is_sym[gamma] = (p1 == p2)
        pair_color_mat[p1, p2] = gamma
        pair_color_mat[p2, p1] = gamma
    end

    target_deg = Vector{Int}(undef, n)
    key_map = Dict{Tuple{Int,Vector{Int}},Int}()
    kappa = Vector{Int}(undef, n)
    num_kappa = 0
    @inbounds for v in 1:n
        row = Int[ports[v, a] for a in 1:np]
        target_deg[v] = sum(row; init=0)
        key = (p.colors[v], row)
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
    return EdgeProblemSpec{true,true}(
        n,
        total_edges,
        num_edge_colors,
        np,
        np,
        p.colors,
        kappa,
        num_kappa,
        kappa_offsets,
        kappa_members,
        target_deg,
        ports,
        EMPTY_INT_MATRIX,
        EMPTY_BIT_MATRIX,
        p.allowed,
        p.loops,
        pair_p1,
        pair_p2,
        pair_is_sym,
        pair_color_mat,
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

struct PrunedPortEmitter{R}
    rule::R
end

struct MixedPortMultiplicityEmitter end

struct PrunedMixedPortEmitter{R}
    rule::R
end

@inline has_edge_keep(::Any)::Bool = false
@inline has_edge_keep(::PrunedPortEmitter)::Bool = true
@inline has_edge_keep(::PrunedMixedPortEmitter)::Bool = true

@inline result_type(::UndirectedEmitter) = GeneratedGraph{ColoredGraph,BigInt}
@inline result_type(::PortMultiplicityEmitter) = GeneratedGraph{ColoredDiGraph,BigInt}
@inline result_type(::PrunedPortEmitter) = GeneratedGraph{ColoredDiGraph,BigInt}
@inline result_type(::MixedPortMultiplicityEmitter) = GeneratedGraph{ColoredDiGraph,BigInt}
@inline result_type(::PrunedMixedPortEmitter) = GeneratedGraph{ColoredDiGraph,BigInt}

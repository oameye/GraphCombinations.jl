# --- Vertex-augmentation canonical construction path (McKay 1998) ---

function parse_edge_bounds(edges::Integer)::Tuple{Int,Int}
    value = Int(edges)
    value >= 0 || throw(ArgumentError("Edge counts must be non-negative."))
    return (value, value)
end

function parse_edge_bounds(edges::AbstractUnitRange{<:Integer})::Tuple{Int,Int}
    lo = Int(first(edges))
    hi = Int(last(edges))
    if lo <= hi && lo < 0
        throw(ArgumentError("Edge counts must be non-negative."))
    end
    return (lo, hi)
end

function validate_allowed_matrix(allowed::AbstractMatrix{Bool}, num_colors::Int)::BitMatrix
    matrix = BitMatrix(allowed)
    size(matrix) == (num_colors, num_colors) ||
        throw(ArgumentError("allowed must be a square matrix matching the color count."))
    matrix == transpose(matrix) || throw(ArgumentError("allowed must be symmetric."))
    return matrix
end

struct NoForbidden end

normalize_forbidden_item(item::EmbeddingPattern{false})::EmbeddingPattern{false} = item
normalize_forbidden_item(item::ColoredGraph)::EmbeddingPattern{false} =
    EmbeddingPattern(item; induced=true)
function normalize_forbidden_item(item)::EmbeddingPattern{false}
    if item isa EmbeddingPattern{true} || item isa ColoredDiGraph
        throw(ArgumentError("forbidden patterns for SimpleGraphs must be undirected."))
    end
    return throw(
        ArgumentError(
            "Each element of forbidden must be an undirected ColoredGraph or EmbeddingPattern{false}.",
        ),
    )
end

normalize_forbidden_patterns(::NoForbidden)::NoForbidden = NoForbidden()

function normalize_forbidden_patterns(
    ::Union{ColoredMultigraph,EmbeddingPattern}
)::Vector{EmbeddingPattern{false}}
    return throw(
        ArgumentError(
            "forbidden must be a collection of ColoredGraph or EmbeddingPattern values, e.g. [pattern].",
        ),
    )
end

function normalize_forbidden_patterns(forbidden::Tuple)::Vector{EmbeddingPattern{false}}
    normalized = map(normalize_forbidden_item, forbidden)
    out = Vector{EmbeddingPattern{false}}(undef, length(normalized))
    @inbounds for i in eachindex(normalized)
        out[i] = normalized[i]
    end
    return out
end

function normalize_forbidden_patterns(forbidden)::Vector{EmbeddingPattern{false}}
    out = EmbeddingPattern{false}[]
    for item in forbidden
        push!(out, normalize_forbidden_item(item))
    end
    return out
end

# --- Problem types ---

"""
    SimpleGraphs(n; colors, allowed, edges, min_degree, max_degree, min_girth, connectivity, forbidden)

Generation problem of all undirected simple graphs on `n` vertices up to color-preserving
isomorphism.

`colors` assigns a color in `1:C` to each vertex (every color used; default all 1). `allowed` is
[`AllPairs`](@ref)`()` or a symmetric ``C \\times C`` boolean matrix saying which color pairs may be
joined. `edges` is an integer or unit range bounding [`num_edges`](@ref) (default all feasible
counts). `min_degree` and `max_degree` bound every vertex degree, `min_girth` sets the minimum
cycle length (at least 3, default 3), `connectivity` is `Connected` (default) or
`AnyConnectivity`, and `forbidden` is an iterable of undirected [`ColoredGraph`](@ref)s (treated
as induced forbidden subgraphs) or [`EmbeddingPattern`](@ref)`{false}`s pruned hereditarily
in-flight during generation.

Enumerate graphs with [`foreach_graph`](@ref) or collect canonical representatives with
[`generate_graphs`](@ref). Invalid input raises `ArgumentError`.

# Examples
```jldoctest
julia> length(generate_graphs(SimpleGraphs(5)))
21

julia> length(generate_graphs(SimpleGraphs(5; min_girth=4)))
6

julia> c4 = ColoredGraph(4, [1 => 2, 2 => 3, 3 => 4, 4 => 1]);

julia> length(generate_graphs(SimpleGraphs(6; forbidden=[EmbeddingPattern(c4; induced=false)])))
19
```

See also [`BipartiteGraphs`](@ref), [`Multigraphs`](@ref), [`EdgeColoredGraphs`](@ref),
[`SimpleDiGraphs`](@ref), [`generate_graphs`](@ref), [`foreach_graph`](@ref).
"""
struct SimpleGraphs{
    A<:Union{AllPairs,BitMatrix},F<:Union{NoForbidden,Vector{EmbeddingPattern{false}}}
}
    n::Int
    colors::Vector{Int}
    allowed::A
    min_edges::Int
    max_edges::Int
    min_degree::Int
    max_degree::Int
    min_girth::Int
    connectivity::Connectivity
    forbidden::F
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
    forbidden=NoForbidden(),
)
    n_int = Int(n)
    n_int >= 0 || throw(ArgumentError("The vertex count must be non-negative."))
    color_vec = collect(Int, colors)
    num_colors = check_problem_colors(color_vec, n_int)
    min_e, max_e = parse_edge_bounds(edges)
    min_d = Int(min_degree)
    max_d = Int(max_degree)
    min_d >= 0 || throw(ArgumentError("min_degree must be non-negative."))
    max_d >= 0 || throw(ArgumentError("max_degree must be non-negative."))
    girth = Int(min_girth)
    girth >= 3 || throw(ArgumentError("min_girth must be at least 3."))
    forbidden_val = normalize_forbidden_patterns(forbidden)
    if allowed isa AllPairs
        return SimpleGraphs(
            n_int,
            color_vec,
            AllPairs(),
            min_e,
            max_e,
            min_d,
            max_d,
            girth,
            connectivity,
            forbidden_val,
        )
    end
    matrix = validate_allowed_matrix(allowed, num_colors)
    return SimpleGraphs(
        n_int,
        color_vec,
        matrix,
        min_e,
        max_e,
        min_d,
        max_d,
        girth,
        connectivity,
        forbidden_val,
    )
end

vertex_colors(p::SimpleGraphs)::Vector{Int} = copy(p.colors)
function allowed_pairs(p::SimpleGraphs{AllPairs})::BitMatrix
    num_colors = isempty(p.colors) ? 0 : maximum(p.colors)
    return trues(num_colors, num_colors)
end
allowed_pairs(p::SimpleGraphs{BitMatrix})::BitMatrix = copy(p.allowed)

"""
    BipartiteGraphs(n1, n2; edges, min_degree, max_degree, min_girth, connectivity, forbidden)

Construct a [`SimpleGraphs`](@ref) problem for bipartite graphs with parts of sizes
`n1` (color 1) and `n2` (color 2), preserving the two color classes.

`edges` defaults to `0:(n1 * n2)`, `max_degree` to `max(n1, n2)`, `min_girth` to 4,
`connectivity` to `Connected`, and `forbidden` accepts undirected [`ColoredGraph`](@ref)s or
[`EmbeddingPattern`](@ref)`{false}`s. Invalid input raises `ArgumentError`.

# Examples
```jldoctest
julia> length(generate_graphs(BipartiteGraphs(2, 3)))
4
```

See also [`SimpleGraphs`](@ref), [`generate_graphs`](@ref), [`foreach_graph`](@ref).
"""
function BipartiteGraphs(
    n1::Integer,
    n2::Integer;
    edges::Union{Integer,AbstractUnitRange{<:Integer}}=0:(max(0, Int(n1)) * max(0, Int(n2))),
    min_degree::Integer=0,
    max_degree::Integer=max(0, Int(n1), Int(n2)),
    min_girth::Integer=4,
    connectivity::Connectivity=Connected,
    forbidden=NoForbidden(),
)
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
        forbidden=forbidden,
    )
end

"""
    Multigraphs(n; colors, allowed, edges, max_multiplicity, allow_loops, min_degree, max_degree, connectivity)

Generation problem of all undirected multigraphs on `n` vertices up to color-preserving
isomorphism.

`colors` assigns a color in `1:C` to each vertex (every color used; default all 1). `allowed` is
[`AllPairs`](@ref)`()` or a symmetric ``C \\times C`` boolean matrix. Each distinct non-loop edge has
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
    num_colors = check_problem_colors(color_vec, n_int)
    min_e, max_e = parse_edge_bounds(edges)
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
    matrix = validate_allowed_matrix(allowed, num_colors)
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

struct CompiledForbidden
    pinned::Vector{PinnedForbiddenPattern}
    raw::Vector{EmbeddingPattern{false}}
end

struct SimpleAugmentationPlan{F<:Union{NoForbidden,CompiledForbidden}}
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
    forbidden::F
end

function compile_plan_forbidden(
    ::NoForbidden, ::Int, ::Vector{Int}, ::Int, ::BitMatrix, min_girth::Int
)::Tuple{Bool,Int,NoForbidden}
    return (true, min_girth, NoForbidden())
end

function compile_plan_forbidden(
    patterns::Vector{EmbeddingPattern{false}},
    n::Int,
    sorted_colors::Vector{Int},
    num_colors::Int,
    allowed::BitMatrix,
    min_girth::Int,
)::Tuple{Bool,Int,CompiledForbidden}
    host_color_counts = zeros(Int, num_colors)
    @inbounds for c in sorted_colors
        host_color_counts[c] += 1
    end
    eff_min_girth = min_girth
    feasible = true
    pinned = PinnedForbiddenPattern[]
    raw = EmbeddingPattern{false}[]
    for pat in patterns
        pk = num_vertices(pat.pattern)
        if pk == 0
            feasible = false
            break
        end
        if any(pat.step_has_loop) ||
            !pat.unit_multiplicities ||
            (
                !isempty(pat.pattern.edge_colors) &&
                (!pat.uniform_colors || @inbounds(pat.pattern.edge_colors[1]) != 1)
            )
            continue
        end
        if pk == 1
            c1 = @inbounds pat.pattern.colors[1]
            if 1 <= c1 <= num_colors
                feasible = false
                break
            end
            continue
        end
        pk > n && continue
        pattern_colors_compatible(pat.pattern.colors, host_color_counts, num_colors) ||
            continue
        pattern_edges_allowed(pat.pattern, allowed) || continue
        if pk == 3 &&
            num_edges(pat.pattern) == 3 &&
            num_colors <= 1 &&
            all(==(1), pat.pattern.colors)
            eff_min_girth = max(eff_min_girth, 4)
            continue
        end
        if n <= 64
            push!(pinned, PinnedForbiddenPattern(pat))
        else
            push!(raw, pat)
        end
    end
    length(pinned) > 1 && sort!(pinned; by=pfp -> pfp.k)
    length(raw) > 1 && sort!(raw; by=pat -> num_vertices(pat.pattern))
    return (feasible, eff_min_girth, CompiledForbidden(pinned, raw))
end

function choose_split_depth(n::Int)::Int
    n <= 4 && return n
    n == 5 && return 4
    n == 6 && return 5
    return n - 2
end

function pattern_colors_compatible(
    pat_colors::Vector{Int}, host_color_counts::Vector{Int}, num_colors::Int
)::Bool
    num_colors == 0 && return false
    needed = zeros(Int, num_colors)
    @inbounds for c in pat_colors
        (1 <= c <= num_colors) || return false
        needed[c] += 1
        needed[c] > host_color_counts[c] && return false
    end
    return true
end

function pattern_edges_allowed(g::ColoredGraph, allowed::BitMatrix)::Bool
    pcolors = g.colors
    offsets = g.offsets
    targets = g.targets
    @inbounds for u in 1:num_vertices(g)
        cu = pcolors[u]
        for idx in offsets[u]:(offsets[u + 1] - 1)
            allowed[cu, pcolors[targets[idx]]] || return false
        end
    end
    return true
end

function build_simple_plan(p::SimpleGraphs)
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
    feasible_forbidden, eff_min_girth, compiled_forbidden = compile_plan_forbidden(
        p.forbidden, n, sorted_colors, num_colors, allowed, p.min_girth
    )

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

    k_split = choose_split_depth(n)
    plan = SimpleAugmentationPlan(
        n,
        sorted_colors,
        allowed,
        eff_min_edges,
        eff_max_edges,
        eff_min_degree,
        eff_max_degree,
        eff_min_girth,
        p.connectivity,
        connected_mode,
        min_edges_at,
        future_allowed,
        max_comp_merges,
        same_color_mask,
        allowed_prev_mask,
        k_split,
        compiled_forbidden,
    )

    feasible =
        feasible_forbidden &&
        eff_min_edges <= eff_max_edges &&
        eff_min_degree <= eff_max_degree
    if feasible && n > 0
        feasible =
            (min_edges_at[1] <= 0) &&
            (future_allowed[1, sorted_colors[1]] >= eff_min_degree)
    end
    return (feasible, plan)
end

struct PushGraph{G}
    out::Vector{G}
end
@inline function (p::PushGraph{G})(g::G)::Nothing where {G}
    push!(p.out, g)
    return nothing
end

module GraphsExt

using Graphs: Graphs
import GraphCombinations as GC

# --- Conversions between ColoredMultigraph and Graphs.jl ---

function graph_edges(g::Graphs.AbstractGraph)
    return Pair{Int,Int}[Int(Graphs.src(e)) => Int(Graphs.dst(e)) for e in Graphs.edges(g)]
end

function GC.ColoredGraph(
    g::Graphs.AbstractGraph, colors::AbstractVector{<:Integer}=ones(Int, Graphs.nv(g))
)
    Graphs.is_directed(g) &&
        throw(ArgumentError("A directed Graphs.jl graph cannot become a ColoredGraph."))
    length(colors) == Int(Graphs.nv(g)) ||
        throw(ArgumentError("There must be one color per vertex."))
    return GC.ColoredGraph(colors, graph_edges(g))
end

function GC.ColoredDiGraph(
    g::Graphs.AbstractGraph, colors::AbstractVector{<:Integer}=ones(Int, Graphs.nv(g))
)
    length(colors) == Int(Graphs.nv(g)) ||
        throw(ArgumentError("There must be one color per vertex."))
    edges = graph_edges(g)
    Graphs.is_directed(g) || append!(edges, [v => u for (u, v) in edges if u != v])
    return GC.ColoredDiGraph(colors, edges)
end

function simple_edges(g::GC.ColoredMultigraph)
    entries = GC.edge_entries(g)
    all(e -> e.multiplicity == 1 && e.color == 1, entries) || throw(
        ArgumentError(
            "Only graphs without multi-edges and with edge color 1 convert to Graphs.jl.",
        ),
    )
    return entries
end

function Graphs.SimpleGraph(g::GC.ColoredGraph)
    simple = Graphs.SimpleGraph(GC.num_vertices(g))
    foreach(e -> Graphs.add_edge!(simple, e.src, e.dst), simple_edges(g))
    return simple
end

function Graphs.SimpleDiGraph(g::GC.ColoredDiGraph)
    simple = Graphs.SimpleDiGraph(GC.num_vertices(g))
    foreach(e -> Graphs.add_edge!(simple, e.src, e.dst), simple_edges(g))
    return simple
end

# --- Direct zero-allocation verbs on Graphs.SimpleGraph and Graphs.SimpleDiGraph ---

struct IsomorphismOutVerb
    out::Vector{Int}
end
@inline (v::IsomorphismOutVerb)(ws, g, h)::Bool = GC.isomorphism!(v.out, ws, g, h)

for (G, D) in ((Graphs.SimpleGraph, false), (Graphs.SimpleDiGraph, true))
    @eval begin
        function GC.canonicalize!(ws::GC.CanonicalizationWorkspace, g::$G)
            return GC.run_simple_adjacency_list!(
                GC.canonicalize!,
                ws,
                g.fadjlist,
                Int(Graphs.nv(g)),
                Int(Graphs.ne(g)),
                Val($D),
            )
        end
        function GC.canonicalize!(
            ws::GC.CanonicalizationWorkspace, g::$G, colors::AbstractVector{<:Integer}
        )
            return GC.run_simple_adjacency_list!(
                GC.canonicalize!,
                ws,
                g.fadjlist,
                Int(Graphs.nv(g)),
                Int(Graphs.ne(g)),
                colors,
                Val($D),
            )
        end
        function GC.canonicalize(g::$G)
            return copy(GC.canonicalize!(GC.CanonicalizationWorkspace(), g))
        end
        function GC.canonicalize(g::$G, colors::AbstractVector{<:Integer})
            return copy(GC.canonicalize!(GC.CanonicalizationWorkspace(), g, colors))
        end

        function GC.canonical_form(g::$G{T}, c::GC.Canonicalization) where {T}
            n = Int(Graphs.nv(g))
            length(GC.canonical_permutation(c)) == n || throw(
                ArgumentError("Canonicalization length must match the graph vertex count."),
            )
            out = $G{T}(n)
            @inbounds for u in 1:n
                ru = T(GC.canonical_rank(c, u))
                for v in g.fadjlist[u]
                    vi = Int(v)
                    ($D || vi >= u) &&
                        Graphs.add_edge!(out, ru, T(GC.canonical_rank(c, vi)))
                end
            end
            return out
        end
        function GC.canonical_form(g::$G)
            return GC.canonical_form(g, GC.canonicalize!(GC.CanonicalizationWorkspace(), g))
        end
        function GC.canonical_form(g::$G, colors::AbstractVector{<:Integer})
            return GC.canonical_form(
                g, GC.canonicalize!(GC.CanonicalizationWorkspace(), g, colors)
            )
        end

        function GC.canonical_hash128!(ws::GC.CanonicalizationWorkspace, g::$G)::UInt128
            return GC.run_simple_adjacency_list!(
                GC.canonical_hash128!,
                ws,
                g.fadjlist,
                Int(Graphs.nv(g)),
                Int(Graphs.ne(g)),
                Val($D),
            )
        end
        function GC.canonical_hash128!(
            ws::GC.CanonicalizationWorkspace, g::$G, colors::AbstractVector{<:Integer}
        )::UInt128
            return GC.run_simple_adjacency_list!(
                GC.canonical_hash128!,
                ws,
                g.fadjlist,
                Int(Graphs.nv(g)),
                Int(Graphs.ne(g)),
                colors,
                Val($D),
            )
        end
        function GC.canonical_hash128(g::$G)::UInt128
            return GC.canonical_hash128!(GC.CanonicalizationWorkspace(), g)
        end
        function GC.canonical_hash128(g::$G, colors::AbstractVector{<:Integer})::UInt128
            return GC.canonical_hash128!(GC.CanonicalizationWorkspace(), g, colors)
        end

        function GC.is_isomorphic!(ws::GC.CanonicalizationWorkspace, g::$G, h::$G)::Bool
            return GC.run_pair_simple_adjacency_list!(
                GC.is_isomorphic!,
                ws,
                g.fadjlist,
                Int(Graphs.nv(g)),
                Int(Graphs.ne(g)),
                h.fadjlist,
                Int(Graphs.nv(h)),
                Int(Graphs.ne(h)),
                Val($D),
            )
        end
        function GC.is_isomorphic!(
            ws::GC.CanonicalizationWorkspace,
            g::$G,
            cg::AbstractVector{<:Integer},
            h::$G,
            ch::AbstractVector{<:Integer},
        )::Bool
            return GC.run_pair_simple_adjacency_list!(
                GC.is_isomorphic!,
                ws,
                g.fadjlist,
                Int(Graphs.nv(g)),
                Int(Graphs.ne(g)),
                cg,
                h.fadjlist,
                Int(Graphs.nv(h)),
                Int(Graphs.ne(h)),
                ch,
                Val($D),
            )
        end
        GC.is_isomorphic(g::$G, h::$G)::Bool =
            GC.is_isomorphic!(GC.CanonicalizationWorkspace(), g, h)
        function GC.is_isomorphic(
            g::$G, cg::AbstractVector{<:Integer}, h::$G, ch::AbstractVector{<:Integer}
        )::Bool
            return GC.is_isomorphic!(GC.CanonicalizationWorkspace(), g, cg, h, ch)
        end

        function GC.isomorphism!(
            out::Vector{Int}, ws::GC.CanonicalizationWorkspace, g::$G, h::$G
        )::Bool
            return GC.run_pair_simple_adjacency_list!(
                IsomorphismOutVerb(out),
                ws,
                g.fadjlist,
                Int(Graphs.nv(g)),
                Int(Graphs.ne(g)),
                h.fadjlist,
                Int(Graphs.nv(h)),
                Int(Graphs.ne(h)),
                Val($D),
            )
        end
        function GC.isomorphism!(
            out::Vector{Int},
            ws::GC.CanonicalizationWorkspace,
            g::$G,
            cg::AbstractVector{<:Integer},
            h::$G,
            ch::AbstractVector{<:Integer},
        )::Bool
            return GC.run_pair_simple_adjacency_list!(
                IsomorphismOutVerb(out),
                ws,
                g.fadjlist,
                Int(Graphs.nv(g)),
                Int(Graphs.ne(g)),
                cg,
                h.fadjlist,
                Int(Graphs.nv(h)),
                Int(Graphs.ne(h)),
                ch,
                Val($D),
            )
        end

        function GC.isomorphism(g::$G, h::$G)::Tuple{Bool,Vector{Int}}
            out = Int[]
            ok = GC.isomorphism!(out, GC.CanonicalizationWorkspace(), g, h)
            return (ok, out)
        end
        function GC.isomorphism(
            g::$G, cg::AbstractVector{<:Integer}, h::$G, ch::AbstractVector{<:Integer}
        )::Tuple{Bool,Vector{Int}}
            out = Int[]
            ok = GC.isomorphism!(out, GC.CanonicalizationWorkspace(), g, cg, h, ch)
            return (ok, out)
        end

        function GC.automorphism_group!(ws::GC.CanonicalizationWorkspace, g::$G)
            return GC.run_simple_adjacency_list!(
                GC.automorphism_group!,
                ws,
                g.fadjlist,
                Int(Graphs.nv(g)),
                Int(Graphs.ne(g)),
                Val($D),
            )
        end
        function GC.automorphism_group!(
            ws::GC.CanonicalizationWorkspace, g::$G, colors::AbstractVector{<:Integer}
        )
            return GC.run_simple_adjacency_list!(
                GC.automorphism_group!,
                ws,
                g.fadjlist,
                Int(Graphs.nv(g)),
                Int(Graphs.ne(g)),
                colors,
                Val($D),
            )
        end
        function GC.automorphism_group(g::$G)
            return copy(GC.automorphism_group!(GC.CanonicalizationWorkspace(), g))
        end
        function GC.automorphism_group(g::$G, colors::AbstractVector{<:Integer})
            return copy(GC.automorphism_group!(GC.CanonicalizationWorkspace(), g, colors))
        end

        function GC.canonicalize_with_group!(ws::GC.CanonicalizationWorkspace, g::$G)
            return GC.run_simple_adjacency_list!(
                GC.canonicalize_with_group!,
                ws,
                g.fadjlist,
                Int(Graphs.nv(g)),
                Int(Graphs.ne(g)),
                Val($D),
            )
        end
        function GC.canonicalize_with_group!(
            ws::GC.CanonicalizationWorkspace, g::$G, colors::AbstractVector{<:Integer}
        )
            return GC.run_simple_adjacency_list!(
                GC.canonicalize_with_group!,
                ws,
                g.fadjlist,
                Int(Graphs.nv(g)),
                Int(Graphs.ne(g)),
                colors,
                Val($D),
            )
        end
        function GC.canonicalize_with_group(g::$G)
            c, G_aut = GC.canonicalize_with_group!(GC.CanonicalizationWorkspace(), g)
            return (copy(c), copy(G_aut))
        end
        function GC.canonicalize_with_group(g::$G, colors::AbstractVector{<:Integer})
            c, G_aut = GC.canonicalize_with_group!(
                GC.CanonicalizationWorkspace(), g, colors
            )
            return (copy(c), copy(G_aut))
        end
    end
end

# --- Generic fallbacks for custom Graphs.AbstractGraph subtypes ---

@inline function to_colored_multigraph(g::Graphs.AbstractGraph)
    return Graphs.is_directed(g) ? GC.ColoredDiGraph(g) : GC.ColoredGraph(g)
end

@inline function to_colored_multigraph(
    g::Graphs.AbstractGraph, colors::AbstractVector{<:Integer}
)
    return Graphs.is_directed(g) ? GC.ColoredDiGraph(g, colors) : GC.ColoredGraph(g, colors)
end

GC.canonicalize(g::Graphs.AbstractGraph) = GC.canonicalize(to_colored_multigraph(g))
function GC.canonicalize(g::Graphs.AbstractGraph, colors::AbstractVector{<:Integer})
    return GC.canonicalize(to_colored_multigraph(g, colors))
end

function GC.canonical_hash128(g::Graphs.AbstractGraph)::UInt128
    return GC.canonical_hash128(to_colored_multigraph(g))
end
function GC.canonical_hash128(
    g::Graphs.AbstractGraph, colors::AbstractVector{<:Integer}
)::UInt128
    return GC.canonical_hash128(to_colored_multigraph(g, colors))
end

function GC.automorphism_group(g::Graphs.AbstractGraph)
    return GC.automorphism_group(to_colored_multigraph(g))
end
function GC.automorphism_group(g::Graphs.AbstractGraph, colors::AbstractVector{<:Integer})
    return GC.automorphism_group(to_colored_multigraph(g, colors))
end

function GC.canonicalize_with_group(g::Graphs.AbstractGraph)
    return GC.canonicalize_with_group(to_colored_multigraph(g))
end
function GC.canonicalize_with_group(
    g::Graphs.AbstractGraph, colors::AbstractVector{<:Integer}
)
    return GC.canonicalize_with_group(to_colored_multigraph(g, colors))
end

function GC.is_isomorphic(g::Graphs.AbstractGraph, h::Graphs.AbstractGraph)::Bool
    return GC.is_isomorphic(to_colored_multigraph(g), to_colored_multigraph(h))
end
function GC.is_isomorphic(
    g::Graphs.AbstractGraph,
    cg::AbstractVector{<:Integer},
    h::Graphs.AbstractGraph,
    ch::AbstractVector{<:Integer},
)::Bool
    return GC.is_isomorphic(to_colored_multigraph(g, cg), to_colored_multigraph(h, ch))
end

function GC.isomorphism(
    g::Graphs.AbstractGraph, h::Graphs.AbstractGraph
)::Tuple{Bool,Vector{Int}}
    return GC.isomorphism(to_colored_multigraph(g), to_colored_multigraph(h))
end
function GC.isomorphism(
    g::Graphs.AbstractGraph,
    cg::AbstractVector{<:Integer},
    h::Graphs.AbstractGraph,
    ch::AbstractVector{<:Integer},
)::Tuple{Bool,Vector{Int}}
    return GC.isomorphism(to_colored_multigraph(g, cg), to_colored_multigraph(h, ch))
end

@inline function check_simple_pair_colors(
    g::Graphs.AbstractSimpleGraph,
    cg::AbstractVector{<:Integer},
    h::Graphs.AbstractSimpleGraph,
    ch::AbstractVector{<:Integer},
)::Nothing
    length(cg) == Int(Graphs.nv(g)) ||
        throw(ArgumentError("There must be one color per vertex."))
    length(ch) == Int(Graphs.nv(h)) ||
        throw(ArgumentError("There must be one color per vertex."))
    return nothing
end

for (G1, G2) in
    ((Graphs.SimpleGraph, Graphs.SimpleDiGraph), (Graphs.SimpleDiGraph, Graphs.SimpleGraph))
    @eval begin
        function GC.is_isomorphic!(::GC.CanonicalizationWorkspace, ::$G1, ::$G2)::Bool
            return false
        end
        function GC.is_isomorphic!(
            ::GC.CanonicalizationWorkspace,
            g::$G1,
            cg::AbstractVector{<:Integer},
            h::$G2,
            ch::AbstractVector{<:Integer},
        )::Bool
            check_simple_pair_colors(g, cg, h, ch)
            return false
        end
        GC.is_isomorphic(::$G1, ::$G2)::Bool = false
        function GC.is_isomorphic(
            g::$G1, cg::AbstractVector{<:Integer}, h::$G2, ch::AbstractVector{<:Integer}
        )::Bool
            check_simple_pair_colors(g, cg, h, ch)
            return false
        end
        function GC.isomorphism!(
            ::Vector{Int}, ::GC.CanonicalizationWorkspace, ::$G1, ::$G2
        )::Bool
            return false
        end
        function GC.isomorphism!(
            ::Vector{Int},
            ::GC.CanonicalizationWorkspace,
            g::$G1,
            cg::AbstractVector{<:Integer},
            h::$G2,
            ch::AbstractVector{<:Integer},
        )::Bool
            check_simple_pair_colors(g, cg, h, ch)
            return false
        end
        GC.isomorphism(::$G1, ::$G2)::Tuple{Bool,Vector{Int}} = (false, Int[])
        function GC.isomorphism(
            g::$G1, cg::AbstractVector{<:Integer}, h::$G2, ch::AbstractVector{<:Integer}
        )::Tuple{Bool,Vector{Int}}
            check_simple_pair_colors(g, cg, h, ch)
            return (false, Int[])
        end
    end
end

# --- Subgraph embeddings on Graphs.AbstractGraph ---

@inline function check_same_directedness(
    pattern::Graphs.AbstractGraph, host::Graphs.AbstractGraph
)::Nothing
    Graphs.is_directed(pattern) == Graphs.is_directed(host) || throw(
        ArgumentError("Pattern and host must both be directed or both be undirected.")
    )
    return nothing
end

function GC.count_embeddings(
    pattern::Graphs.AbstractGraph, host::Graphs.AbstractGraph; kwargs...
)::BigInt
    check_same_directedness(pattern, host)
    return GC.count_embeddings(
        to_colored_multigraph(pattern), to_colored_multigraph(host); kwargs...
    )
end
function GC.count_embeddings(
    pattern::Graphs.AbstractGraph,
    pcolors::AbstractVector{<:Integer},
    host::Graphs.AbstractGraph,
    hcolors::AbstractVector{<:Integer};
    kwargs...,
)::BigInt
    check_same_directedness(pattern, host)
    return GC.count_embeddings(
        to_colored_multigraph(pattern, pcolors),
        to_colored_multigraph(host, hcolors);
        kwargs...,
    )
end

function GC.has_embedding(
    pattern::Graphs.AbstractGraph, host::Graphs.AbstractGraph; kwargs...
)::Bool
    check_same_directedness(pattern, host)
    return GC.has_embedding(
        to_colored_multigraph(pattern), to_colored_multigraph(host); kwargs...
    )
end
function GC.has_embedding(
    pattern::Graphs.AbstractGraph,
    pcolors::AbstractVector{<:Integer},
    host::Graphs.AbstractGraph,
    hcolors::AbstractVector{<:Integer};
    kwargs...,
)::Bool
    check_same_directedness(pattern, host)
    return GC.has_embedding(
        to_colored_multigraph(pattern, pcolors),
        to_colored_multigraph(host, hcolors);
        kwargs...,
    )
end

function GC.find_embedding(
    pattern::Graphs.AbstractGraph, host::Graphs.AbstractGraph; kwargs...
)::Tuple{Bool,Vector{Int}}
    check_same_directedness(pattern, host)
    return GC.find_embedding(
        to_colored_multigraph(pattern), to_colored_multigraph(host); kwargs...
    )
end
function GC.find_embedding(
    pattern::Graphs.AbstractGraph,
    pcolors::AbstractVector{<:Integer},
    host::Graphs.AbstractGraph,
    hcolors::AbstractVector{<:Integer};
    kwargs...,
)::Tuple{Bool,Vector{Int}}
    check_same_directedness(pattern, host)
    return GC.find_embedding(
        to_colored_multigraph(pattern, pcolors),
        to_colored_multigraph(host, hcolors);
        kwargs...,
    )
end

function GC.foreach_embedding(
    f, pattern::Graphs.AbstractGraph, host::Graphs.AbstractGraph; kwargs...
)::Nothing
    check_same_directedness(pattern, host)
    GC.foreach_embedding(
        f, to_colored_multigraph(pattern), to_colored_multigraph(host); kwargs...
    )
    return nothing
end
function GC.foreach_embedding(
    f,
    pattern::Graphs.AbstractGraph,
    pcolors::AbstractVector{<:Integer},
    host::Graphs.AbstractGraph,
    hcolors::AbstractVector{<:Integer};
    kwargs...,
)::Nothing
    check_same_directedness(pattern, host)
    GC.foreach_embedding(
        f,
        to_colored_multigraph(pattern, pcolors),
        to_colored_multigraph(host, hcolors);
        kwargs...,
    )
    return nothing
end

# --- Graphs.Experimental.IsomorphismAlgorithm backend ---

struct GraphsIsomorphismAlgorithm <: Graphs.Experimental.IsomorphismAlgorithm end

GC.GraphCombinationsAlg() = GraphsIsomorphismAlgorithm()

struct SwappedVertexRelation{F,T1,T2}
    f::F
end

@inline function (r::SwappedVertexRelation{F,T1,T2})(pu::Int, hu::Int)::Bool where {F,T1,T2}
    return Bool(r.f(T1(hu), T2(pu)))
end

@inline adapt_vertex_relation(::Nothing, ::Graphs.AbstractGraph, ::Graphs.AbstractGraph) =
    GC.DefaultVertexRelation()

@inline function adapt_vertex_relation(
    f, g1::Graphs.AbstractGraph, g2::Graphs.AbstractGraph
)
    return SwappedVertexRelation{typeof(f),eltype(g1),eltype(g2)}(f)
end

struct GraphsEdgeRelation{F,T1,T2,E1,E2,D}
    f::F
end

@inline function (r::GraphsEdgeRelation{F,T1,T2,E1,E2,true})(
    pu::Int, pv::Int, hu::Int, hv::Int
)::Bool where {F,T1,T2,E1,E2}
    return Bool(r.f(E1(T1(hu), T1(hv)), E2(T2(pu), T2(pv))))
end

@inline function (r::GraphsEdgeRelation{F,T1,T2,E1,E2,false})(
    pu::Int, pv::Int, hu::Int, hv::Int
)::Bool where {F,T1,T2,E1,E2}
    if pu == pv
        return Bool(r.f(E1(T1(hu), T1(hu)), E2(T2(pu), T2(pu))))
    end
    return Bool(r.f(E1(T1(hu), T1(hv)), E2(T2(pu), T2(pv)))) &&
           Bool(r.f(E1(T1(hv), T1(hu)), E2(T2(pv), T2(pu))))
end

@inline adapt_edge_relation(::Nothing, ::Graphs.AbstractGraph, ::Graphs.AbstractGraph) =
    GC.DefaultEdgeRelation()

@inline function adapt_edge_relation(f, g1::Graphs.AbstractGraph, g2::Graphs.AbstractGraph)
    T1 = eltype(g1)
    T2 = eltype(g2)
    E1 = Graphs.edgetype(g1)
    E2 = Graphs.edgetype(g2)
    return GraphsEdgeRelation{typeof(f),T1,T2,E1,E2,Graphs.is_directed(g1)}(f)
end

@inline function empty_isomorph_channel(
    g1::Graphs.AbstractGraph, g2::Graphs.AbstractGraph
)::Channel{Vector{Tuple{eltype(g1),eltype(g2)}}}
    ch = Channel{Vector{Tuple{eltype(g1),eltype(g2)}}}(0)
    close(ch)
    return ch
end

function stream_graphs_embeddings(
    g1::Graphs.AbstractGraph,
    g2::Graphs.AbstractGraph,
    ::Val{Induced},
    vertex_relation,
    edge_relation,
)::Channel{Vector{Tuple{eltype(g1),eltype(g2)}}} where {Induced}
    if Graphs.nv(g1) < Graphs.nv(g2) || Graphs.ne(g1) < Graphs.ne(g2)
        return empty_isomorph_channel(g1, g2)
    end
    T1 = eltype(g1)
    T2 = eltype(g2)
    PairVec = Vector{Tuple{T1,T2}}
    vrel = adapt_vertex_relation(vertex_relation, g1, g2)
    erel = adapt_edge_relation(edge_relation, g1, g2)
    return Channel{PairVec}() do ch
        GC.foreach_embedding(
            g2, g1; induced=Induced, labeled=true, vertex_relation=vrel, edge_relation=erel
        ) do mapping
            n2 = length(mapping)
            pairs = PairVec(undef, n2)
            @inbounds for v in 1:n2
                pairs[v] = (T1(mapping[v]), T2(v))
            end
            put!(ch, pairs)
            return nothing
        end
    end
end

function Graphs.Experimental.has_isomorph(
    g1::Graphs.AbstractGraph,
    g2::Graphs.AbstractGraph,
    ::GraphsIsomorphismAlgorithm;
    vertex_relation=nothing,
    edge_relation=nothing,
)::Bool
    Graphs.is_directed(g1) == Graphs.is_directed(g2) || return false
    if Graphs.nv(g1) != Graphs.nv(g2) || Graphs.ne(g1) != Graphs.ne(g2)
        return false
    end
    if vertex_relation === nothing && edge_relation === nothing
        return GC.is_isomorphic(g1, g2)
    end
    return GC.has_embedding(
        g2,
        g1;
        induced=true,
        vertex_relation=adapt_vertex_relation(vertex_relation, g1, g2),
        edge_relation=adapt_edge_relation(edge_relation, g1, g2),
    )
end

function Graphs.Experimental.count_isomorph(
    g1::Graphs.AbstractGraph,
    g2::Graphs.AbstractGraph,
    ::GraphsIsomorphismAlgorithm;
    vertex_relation=nothing,
    edge_relation=nothing,
)::Int
    Graphs.is_directed(g1) == Graphs.is_directed(g2) || return 0
    if Graphs.nv(g1) != Graphs.nv(g2) || Graphs.ne(g1) != Graphs.ne(g2)
        return 0
    end
    if vertex_relation === nothing && edge_relation === nothing
        GC.is_isomorphic(g1, g2) || return 0
        return GC.group_order(Int, GC.automorphism_group(g2))
    end
    return Int(
        GC.count_embeddings(
            g2,
            g1;
            induced=true,
            labeled=true,
            vertex_relation=adapt_vertex_relation(vertex_relation, g1, g2),
            edge_relation=adapt_edge_relation(edge_relation, g1, g2),
        ),
    )
end

function Graphs.Experimental.all_isomorph(
    g1::Graphs.AbstractGraph,
    g2::Graphs.AbstractGraph,
    ::GraphsIsomorphismAlgorithm;
    vertex_relation=nothing,
    edge_relation=nothing,
)::Channel{Vector{Tuple{eltype(g1),eltype(g2)}}}
    if Graphs.is_directed(g1) != Graphs.is_directed(g2) ||
        Graphs.nv(g1) != Graphs.nv(g2) ||
        Graphs.ne(g1) != Graphs.ne(g2)
        return empty_isomorph_channel(g1, g2)
    end
    if vertex_relation === nothing && edge_relation === nothing && !GC.is_isomorphic(g1, g2)
        return empty_isomorph_channel(g1, g2)
    end
    return stream_graphs_embeddings(g1, g2, Val(true), vertex_relation, edge_relation)
end

function Graphs.Experimental.has_subgraphisomorph(
    g1::Graphs.AbstractGraph,
    g2::Graphs.AbstractGraph,
    ::GraphsIsomorphismAlgorithm;
    vertex_relation=nothing,
    edge_relation=nothing,
)::Bool
    check_same_directedness(g2, g1)
    if Graphs.nv(g1) < Graphs.nv(g2) || Graphs.ne(g1) < Graphs.ne(g2)
        return false
    end
    return GC.has_embedding(
        g2,
        g1;
        induced=false,
        vertex_relation=adapt_vertex_relation(vertex_relation, g1, g2),
        edge_relation=adapt_edge_relation(edge_relation, g1, g2),
    )
end

function Graphs.Experimental.count_subgraphisomorph(
    g1::Graphs.AbstractGraph,
    g2::Graphs.AbstractGraph,
    ::GraphsIsomorphismAlgorithm;
    vertex_relation=nothing,
    edge_relation=nothing,
)::Int
    check_same_directedness(g2, g1)
    if Graphs.nv(g1) < Graphs.nv(g2) || Graphs.ne(g1) < Graphs.ne(g2)
        return 0
    end
    return Int(
        GC.count_embeddings(
            g2,
            g1;
            induced=false,
            labeled=true,
            vertex_relation=adapt_vertex_relation(vertex_relation, g1, g2),
            edge_relation=adapt_edge_relation(edge_relation, g1, g2),
        ),
    )
end

function Graphs.Experimental.all_subgraphisomorph(
    g1::Graphs.AbstractGraph,
    g2::Graphs.AbstractGraph,
    ::GraphsIsomorphismAlgorithm;
    vertex_relation=nothing,
    edge_relation=nothing,
)::Channel{Vector{Tuple{eltype(g1),eltype(g2)}}}
    check_same_directedness(g2, g1)
    return stream_graphs_embeddings(g1, g2, Val(false), vertex_relation, edge_relation)
end

function Graphs.Experimental.has_induced_subgraphisomorph(
    g1::Graphs.AbstractGraph,
    g2::Graphs.AbstractGraph,
    ::GraphsIsomorphismAlgorithm;
    vertex_relation=nothing,
    edge_relation=nothing,
)::Bool
    check_same_directedness(g2, g1)
    if Graphs.nv(g1) < Graphs.nv(g2) || Graphs.ne(g1) < Graphs.ne(g2)
        return false
    end
    return GC.has_embedding(
        g2,
        g1;
        induced=true,
        vertex_relation=adapt_vertex_relation(vertex_relation, g1, g2),
        edge_relation=adapt_edge_relation(edge_relation, g1, g2),
    )
end

function Graphs.Experimental.count_induced_subgraphisomorph(
    g1::Graphs.AbstractGraph,
    g2::Graphs.AbstractGraph,
    ::GraphsIsomorphismAlgorithm;
    vertex_relation=nothing,
    edge_relation=nothing,
)::Int
    check_same_directedness(g2, g1)
    if Graphs.nv(g1) < Graphs.nv(g2) || Graphs.ne(g1) < Graphs.ne(g2)
        return 0
    end
    return Int(
        GC.count_embeddings(
            g2,
            g1;
            induced=true,
            labeled=true,
            vertex_relation=adapt_vertex_relation(vertex_relation, g1, g2),
            edge_relation=adapt_edge_relation(edge_relation, g1, g2),
        ),
    )
end

function Graphs.Experimental.all_induced_subgraphisomorph(
    g1::Graphs.AbstractGraph,
    g2::Graphs.AbstractGraph,
    ::GraphsIsomorphismAlgorithm;
    vertex_relation=nothing,
    edge_relation=nothing,
)::Channel{Vector{Tuple{eltype(g1),eltype(g2)}}}
    check_same_directedness(g2, g1)
    return stream_graphs_embeddings(g1, g2, Val(true), vertex_relation, edge_relation)
end

end

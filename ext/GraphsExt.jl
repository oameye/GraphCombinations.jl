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
    return GC.ColoredGraph(colors, graph_edges(g))
end

function GC.ColoredDiGraph(
    g::Graphs.AbstractGraph, colors::AbstractVector{<:Integer}=ones(Int, Graphs.nv(g))
)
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

struct VerifyNeedMapVerb end
@inline (::VerifyNeedMapVerb)(ws, g, h)::Bool = GC.verify_isomorphic!(ws, g, h, true)

for (G, D) in ((Graphs.SimpleGraph, false), (Graphs.SimpleDiGraph, true))
    @eval begin
        function GC.canonicalize!(ws::GC.CanonicalizationWorkspace, g::$G)
            return GC.run_simple_adjacency_list!(
                GC.canonicalize!,
                ws,
                g.fadjlist,
                Int(Graphs.nv(g)),
                Int(Graphs.ne(g)),
                GC.UniformColors(),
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

        function GC.canonical_form(g::$G{T}, c::GC.Canonicalization) where {T}
            n = Int(Graphs.nv(g))
            length(c.rank) == n || throw(
                ArgumentError("Canonicalization length must match the graph vertex count."),
            )
            out = $G{T}(n)
            rank = c.rank
            @inbounds for u in 1:n
                ru = T(rank[u])
                for v in g.fadjlist[u]
                    vi = Int(v)
                    ($D || vi >= u) && Graphs.add_edge!(out, ru, T(rank[vi]))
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
                GC.UniformColors(),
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

        function GC.is_isomorphic!(ws::GC.CanonicalizationWorkspace, g::$G, h::$G)::Bool
            return GC.run_pair_simple_adjacency_list!(
                GC.is_isomorphic!,
                ws,
                g.fadjlist,
                Int(Graphs.nv(g)),
                Int(Graphs.ne(g)),
                GC.UniformColors(),
                h.fadjlist,
                Int(Graphs.nv(h)),
                Int(Graphs.ne(h)),
                GC.UniformColors(),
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
                GC.UniformColors(),
                h.fadjlist,
                Int(Graphs.nv(h)),
                Int(Graphs.ne(h)),
                GC.UniformColors(),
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

        function GC.isomorphism!(
            ws::GC.CanonicalizationWorkspace, g::$G, h::$G
        )::Vector{Int}
            n = Int(Graphs.nv(g))
            GC.run_pair_simple_adjacency_list!(
                VerifyNeedMapVerb(),
                ws,
                g.fadjlist,
                n,
                Int(Graphs.ne(g)),
                GC.UniformColors(),
                h.fadjlist,
                Int(Graphs.nv(h)),
                Int(Graphs.ne(h)),
                GC.UniformColors(),
                Val($D),
            ) || return Int[]
            return GC.extract_isomorphism(ws, n)
        end
        function GC.isomorphism!(
            ws::GC.CanonicalizationWorkspace,
            g::$G,
            cg::AbstractVector{<:Integer},
            h::$G,
            ch::AbstractVector{<:Integer},
        )::Vector{Int}
            n = Int(Graphs.nv(g))
            GC.run_pair_simple_adjacency_list!(
                VerifyNeedMapVerb(),
                ws,
                g.fadjlist,
                n,
                Int(Graphs.ne(g)),
                cg,
                h.fadjlist,
                Int(Graphs.nv(h)),
                Int(Graphs.ne(h)),
                ch,
                Val($D),
            ) || return Int[]
            return GC.extract_isomorphism(ws, n)
        end
        function GC.isomorphism(g::$G, h::$G)::Vector{Int}
            return GC.isomorphism!(GC.CanonicalizationWorkspace(), g, h)
        end
        function GC.isomorphism(
            g::$G, cg::AbstractVector{<:Integer}, h::$G, ch::AbstractVector{<:Integer}
        )::Vector{Int}
            return GC.isomorphism!(GC.CanonicalizationWorkspace(), g, cg, h, ch)
        end

        function GC.automorphism_group!(ws::GC.CanonicalizationWorkspace, g::$G)
            return GC.run_simple_adjacency_list!(
                GC.automorphism_group!,
                ws,
                g.fadjlist,
                Int(Graphs.nv(g)),
                Int(Graphs.ne(g)),
                GC.UniformColors(),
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

        function GC.canonicalize_with_group!(ws::GC.CanonicalizationWorkspace, g::$G)
            return GC.run_simple_adjacency_list!(
                GC.canonicalize_with_group!,
                ws,
                g.fadjlist,
                Int(Graphs.nv(g)),
                Int(Graphs.ne(g)),
                GC.UniformColors(),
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
    end
end

function GC.canonicalize(g::Graphs.AbstractSimpleGraph)
    return copy(GC.canonicalize!(GC.CanonicalizationWorkspace(), g))
end

function GC.canonicalize(g::Graphs.AbstractSimpleGraph, colors::AbstractVector{<:Integer})
    return copy(GC.canonicalize!(GC.CanonicalizationWorkspace(), g, colors))
end

function GC.canonical_hash128(g::Graphs.AbstractSimpleGraph)::UInt128
    return GC.canonical_hash128!(GC.CanonicalizationWorkspace(), g)
end

function GC.canonical_hash128(
    g::Graphs.AbstractSimpleGraph, colors::AbstractVector{<:Integer}
)::UInt128
    return GC.canonical_hash128!(GC.CanonicalizationWorkspace(), g, colors)
end

function GC.automorphism_group(g::Graphs.AbstractSimpleGraph)
    return copy(GC.automorphism_group!(GC.CanonicalizationWorkspace(), g))
end

function GC.automorphism_group(
    g::Graphs.AbstractSimpleGraph, colors::AbstractVector{<:Integer}
)
    return copy(GC.automorphism_group!(GC.CanonicalizationWorkspace(), g, colors))
end

function GC.canonicalize_with_group(g::Graphs.AbstractSimpleGraph)
    c, G = GC.canonicalize_with_group!(GC.CanonicalizationWorkspace(), g)
    return (copy(c), copy(G))
end

function GC.canonicalize_with_group(
    g::Graphs.AbstractSimpleGraph, colors::AbstractVector{<:Integer}
)
    c, G = GC.canonicalize_with_group!(GC.CanonicalizationWorkspace(), g, colors)
    return (copy(c), copy(G))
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
        function GC.isomorphism!(::GC.CanonicalizationWorkspace, ::$G1, ::$G2)::Vector{Int}
            return Int[]
        end
        function GC.isomorphism!(
            ::GC.CanonicalizationWorkspace,
            g::$G1,
            cg::AbstractVector{<:Integer},
            h::$G2,
            ch::AbstractVector{<:Integer},
        )::Vector{Int}
            check_simple_pair_colors(g, cg, h, ch)
            return Int[]
        end
        GC.isomorphism(::$G1, ::$G2)::Vector{Int} = Int[]
        function GC.isomorphism(
            g::$G1, cg::AbstractVector{<:Integer}, h::$G2, ch::AbstractVector{<:Integer}
        )::Vector{Int}
            check_simple_pair_colors(g, cg, h, ch)
            return Int[]
        end
    end
end

end

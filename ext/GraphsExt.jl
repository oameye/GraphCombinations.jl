module GraphsExt

using Graphs: Graphs
import GraphCombinations as GC

# --- Conversions between ColoredMultigraph and Graphs.jl ---

function _graph_edges(g::Graphs.AbstractGraph)
    return Pair{Int,Int}[Int(Graphs.src(e)) => Int(Graphs.dst(e)) for e in Graphs.edges(g)]
end

function GC.ColoredGraph(
    g::Graphs.AbstractGraph, colors::AbstractVector{<:Integer}=ones(Int, Graphs.nv(g))
)
    Graphs.is_directed(g) &&
        throw(ArgumentError("A directed Graphs.jl graph cannot become a ColoredGraph."))
    return GC.ColoredGraph(colors, _graph_edges(g))
end

function GC.ColoredDiGraph(
    g::Graphs.AbstractGraph, colors::AbstractVector{<:Integer}=ones(Int, Graphs.nv(g))
)
    edges = _graph_edges(g)
    Graphs.is_directed(g) || append!(edges, [v => u for (u, v) in edges if u != v])
    return GC.ColoredDiGraph(colors, edges)
end

function _simple_edges(g::GC.ColoredMultigraph)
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
    foreach(e -> Graphs.add_edge!(simple, e.src, e.dst), _simple_edges(g))
    return simple
end

function Graphs.SimpleDiGraph(g::GC.ColoredDiGraph)
    simple = Graphs.SimpleDiGraph(GC.num_vertices(g))
    foreach(e -> Graphs.add_edge!(simple, e.src, e.dst), _simple_edges(g))
    return simple
end

# --- Direct zero-allocation verbs on Graphs.SimpleGraph and Graphs.SimpleDiGraph ---

function GC.canonicalize!(ws::GC.CanonicalizationWorkspace, g::Graphs.SimpleGraph)
    return GC._canonicalize_simple_adjlist!(
        ws, g.fadjlist, Int(Graphs.nv(g)), Int(Graphs.ne(g)), nothing, Val(false)
    )
end

function GC.canonicalize!(
    ws::GC.CanonicalizationWorkspace,
    g::Graphs.SimpleGraph,
    colors::AbstractVector{<:Integer},
)
    return GC._canonicalize_simple_adjlist!(
        ws, g.fadjlist, Int(Graphs.nv(g)), Int(Graphs.ne(g)), colors, Val(false)
    )
end

function GC.canonicalize!(ws::GC.CanonicalizationWorkspace, g::Graphs.SimpleDiGraph)
    return GC._canonicalize_simple_adjlist!(
        ws, g.fadjlist, Int(Graphs.nv(g)), Int(Graphs.ne(g)), nothing, Val(true)
    )
end

function GC.canonicalize!(
    ws::GC.CanonicalizationWorkspace,
    g::Graphs.SimpleDiGraph,
    colors::AbstractVector{<:Integer},
)
    return GC._canonicalize_simple_adjlist!(
        ws, g.fadjlist, Int(Graphs.nv(g)), Int(Graphs.ne(g)), colors, Val(true)
    )
end

function GC.canonicalize(g::Graphs.AbstractSimpleGraph)
    return copy(GC.canonicalize!(GC.CanonicalizationWorkspace(), g))
end

function GC.canonicalize(g::Graphs.AbstractSimpleGraph, colors::AbstractVector{<:Integer})
    return copy(GC.canonicalize!(GC.CanonicalizationWorkspace(), g, colors))
end

function GC.canonical_form(g::Graphs.SimpleGraph{T}, c::GC.Canonicalization) where {T}
    n = Int(Graphs.nv(g))
    length(c.rank) == n ||
        throw(ArgumentError("Canonicalization length must match the graph vertex count."))
    out = Graphs.SimpleGraph{T}(n)
    rank = c.rank
    @inbounds for u in 1:n
        ru = T(rank[u])
        for v in g.fadjlist[u]
            vi = Int(v)
            vi >= u && Graphs.add_edge!(out, ru, T(rank[vi]))
        end
    end
    return out
end

function GC.canonical_form(g::Graphs.SimpleDiGraph{T}, c::GC.Canonicalization) where {T}
    n = Int(Graphs.nv(g))
    length(c.rank) == n ||
        throw(ArgumentError("Canonicalization length must match the graph vertex count."))
    out = Graphs.SimpleDiGraph{T}(n)
    rank = c.rank
    @inbounds for u in 1:n
        ru = T(rank[u])
        for v in g.fadjlist[u]
            Graphs.add_edge!(out, ru, T(rank[Int(v)]))
        end
    end
    return out
end

function GC.canonical_form(g::Graphs.SimpleGraph)
    ws = GC.CanonicalizationWorkspace()
    return GC.canonical_form(g, GC.canonicalize!(ws, g))
end

function GC.canonical_form(g::Graphs.SimpleGraph, colors::AbstractVector{<:Integer})
    ws = GC.CanonicalizationWorkspace()
    return GC.canonical_form(g, GC.canonicalize!(ws, g, colors))
end

function GC.canonical_form(g::Graphs.SimpleDiGraph)
    ws = GC.CanonicalizationWorkspace()
    return GC.canonical_form(g, GC.canonicalize!(ws, g))
end

function GC.canonical_form(g::Graphs.SimpleDiGraph, colors::AbstractVector{<:Integer})
    ws = GC.CanonicalizationWorkspace()
    return GC.canonical_form(g, GC.canonicalize!(ws, g, colors))
end

function GC.canonical_hash128!(
    ws::GC.CanonicalizationWorkspace, g::Graphs.SimpleGraph
)::UInt128
    return GC._canonical_hash128_simple_adjlist!(
        ws, g.fadjlist, Int(Graphs.nv(g)), Int(Graphs.ne(g)), nothing, Val(false)
    )
end

function GC.canonical_hash128!(
    ws::GC.CanonicalizationWorkspace,
    g::Graphs.SimpleGraph,
    colors::AbstractVector{<:Integer},
)::UInt128
    return GC._canonical_hash128_simple_adjlist!(
        ws, g.fadjlist, Int(Graphs.nv(g)), Int(Graphs.ne(g)), colors, Val(false)
    )
end

function GC.canonical_hash128!(
    ws::GC.CanonicalizationWorkspace, g::Graphs.SimpleDiGraph
)::UInt128
    return GC._canonical_hash128_simple_adjlist!(
        ws, g.fadjlist, Int(Graphs.nv(g)), Int(Graphs.ne(g)), nothing, Val(true)
    )
end

function GC.canonical_hash128!(
    ws::GC.CanonicalizationWorkspace,
    g::Graphs.SimpleDiGraph,
    colors::AbstractVector{<:Integer},
)::UInt128
    return GC._canonical_hash128_simple_adjlist!(
        ws, g.fadjlist, Int(Graphs.nv(g)), Int(Graphs.ne(g)), colors, Val(true)
    )
end

function GC.canonical_hash128(g::Graphs.AbstractSimpleGraph)::UInt128
    return GC.canonical_hash128!(GC.CanonicalizationWorkspace(), g)
end

function GC.canonical_hash128(
    g::Graphs.AbstractSimpleGraph, colors::AbstractVector{<:Integer}
)::UInt128
    return GC.canonical_hash128!(GC.CanonicalizationWorkspace(), g, colors)
end

function GC.is_isomorphic!(
    ws::GC.CanonicalizationWorkspace, g::Graphs.SimpleGraph, h::Graphs.SimpleGraph
)::Bool
    return GC._is_isomorphic_simple_adjlist!(
        ws,
        g.fadjlist,
        Int(Graphs.nv(g)),
        Int(Graphs.ne(g)),
        nothing,
        h.fadjlist,
        Int(Graphs.nv(h)),
        Int(Graphs.ne(h)),
        nothing,
        Val(false),
    )
end

function GC.is_isomorphic!(
    ws::GC.CanonicalizationWorkspace,
    g::Graphs.SimpleGraph,
    cg::AbstractVector{<:Integer},
    h::Graphs.SimpleGraph,
    ch::AbstractVector{<:Integer},
)::Bool
    return GC._is_isomorphic_simple_adjlist!(
        ws,
        g.fadjlist,
        Int(Graphs.nv(g)),
        Int(Graphs.ne(g)),
        cg,
        h.fadjlist,
        Int(Graphs.nv(h)),
        Int(Graphs.ne(h)),
        ch,
        Val(false),
    )
end

function GC.is_isomorphic!(
    ws::GC.CanonicalizationWorkspace, g::Graphs.SimpleDiGraph, h::Graphs.SimpleDiGraph
)::Bool
    return GC._is_isomorphic_simple_adjlist!(
        ws,
        g.fadjlist,
        Int(Graphs.nv(g)),
        Int(Graphs.ne(g)),
        nothing,
        h.fadjlist,
        Int(Graphs.nv(h)),
        Int(Graphs.ne(h)),
        nothing,
        Val(true),
    )
end

function GC.is_isomorphic!(
    ws::GC.CanonicalizationWorkspace,
    g::Graphs.SimpleDiGraph,
    cg::AbstractVector{<:Integer},
    h::Graphs.SimpleDiGraph,
    ch::AbstractVector{<:Integer},
)::Bool
    return GC._is_isomorphic_simple_adjlist!(
        ws,
        g.fadjlist,
        Int(Graphs.nv(g)),
        Int(Graphs.ne(g)),
        cg,
        h.fadjlist,
        Int(Graphs.nv(h)),
        Int(Graphs.ne(h)),
        ch,
        Val(true),
    )
end

function GC.is_isomorphic(g::Graphs.SimpleGraph, h::Graphs.SimpleGraph)::Bool
    return GC.is_isomorphic!(GC.CanonicalizationWorkspace(), g, h)
end

function GC.is_isomorphic(
    g::Graphs.SimpleGraph,
    cg::AbstractVector{<:Integer},
    h::Graphs.SimpleGraph,
    ch::AbstractVector{<:Integer},
)::Bool
    return GC.is_isomorphic!(GC.CanonicalizationWorkspace(), g, cg, h, ch)
end

function GC.is_isomorphic(g::Graphs.SimpleDiGraph, h::Graphs.SimpleDiGraph)::Bool
    return GC.is_isomorphic!(GC.CanonicalizationWorkspace(), g, h)
end

function GC.is_isomorphic(
    g::Graphs.SimpleDiGraph,
    cg::AbstractVector{<:Integer},
    h::Graphs.SimpleDiGraph,
    ch::AbstractVector{<:Integer},
)::Bool
    return GC.is_isomorphic!(GC.CanonicalizationWorkspace(), g, cg, h, ch)
end

function GC.isomorphism!(
    out::Vector{Int},
    ws::GC.CanonicalizationWorkspace,
    g::Graphs.SimpleGraph,
    h::Graphs.SimpleGraph,
)::Bool
    return GC._isomorphism_simple_adjlist!(
        out,
        ws,
        g.fadjlist,
        Int(Graphs.nv(g)),
        Int(Graphs.ne(g)),
        nothing,
        h.fadjlist,
        Int(Graphs.nv(h)),
        Int(Graphs.ne(h)),
        nothing,
        Val(false),
    )
end

function GC.isomorphism!(
    out::Vector{Int},
    ws::GC.CanonicalizationWorkspace,
    g::Graphs.SimpleGraph,
    cg::AbstractVector{<:Integer},
    h::Graphs.SimpleGraph,
    ch::AbstractVector{<:Integer},
)::Bool
    return GC._isomorphism_simple_adjlist!(
        out,
        ws,
        g.fadjlist,
        Int(Graphs.nv(g)),
        Int(Graphs.ne(g)),
        cg,
        h.fadjlist,
        Int(Graphs.nv(h)),
        Int(Graphs.ne(h)),
        ch,
        Val(false),
    )
end

function GC.isomorphism!(
    out::Vector{Int},
    ws::GC.CanonicalizationWorkspace,
    g::Graphs.SimpleDiGraph,
    h::Graphs.SimpleDiGraph,
)::Bool
    return GC._isomorphism_simple_adjlist!(
        out,
        ws,
        g.fadjlist,
        Int(Graphs.nv(g)),
        Int(Graphs.ne(g)),
        nothing,
        h.fadjlist,
        Int(Graphs.nv(h)),
        Int(Graphs.ne(h)),
        nothing,
        Val(true),
    )
end

function GC.isomorphism!(
    out::Vector{Int},
    ws::GC.CanonicalizationWorkspace,
    g::Graphs.SimpleDiGraph,
    cg::AbstractVector{<:Integer},
    h::Graphs.SimpleDiGraph,
    ch::AbstractVector{<:Integer},
)::Bool
    return GC._isomorphism_simple_adjlist!(
        out,
        ws,
        g.fadjlist,
        Int(Graphs.nv(g)),
        Int(Graphs.ne(g)),
        cg,
        h.fadjlist,
        Int(Graphs.nv(h)),
        Int(Graphs.ne(h)),
        ch,
        Val(true),
    )
end

function GC.isomorphism!(
    ws::GC.CanonicalizationWorkspace, g::Graphs.SimpleGraph, h::Graphs.SimpleGraph
)::Union{Nothing,Vector{Int}}
    n = Int(Graphs.nv(g))
    GC._verify_isomorphic_simple_adjlist!(
        ws,
        g.fadjlist,
        n,
        Int(Graphs.ne(g)),
        nothing,
        h.fadjlist,
        Int(Graphs.nv(h)),
        Int(Graphs.ne(h)),
        nothing,
        Val(false),
        true,
    ) || return nothing
    return GC._extract_isomorphism(ws, n)
end

function GC.isomorphism!(
    ws::GC.CanonicalizationWorkspace,
    g::Graphs.SimpleGraph,
    cg::AbstractVector{<:Integer},
    h::Graphs.SimpleGraph,
    ch::AbstractVector{<:Integer},
)::Union{Nothing,Vector{Int}}
    n = Int(Graphs.nv(g))
    GC._verify_isomorphic_simple_adjlist!(
        ws,
        g.fadjlist,
        n,
        Int(Graphs.ne(g)),
        cg,
        h.fadjlist,
        Int(Graphs.nv(h)),
        Int(Graphs.ne(h)),
        ch,
        Val(false),
        true,
    ) || return nothing
    return GC._extract_isomorphism(ws, n)
end

function GC.isomorphism!(
    ws::GC.CanonicalizationWorkspace, g::Graphs.SimpleDiGraph, h::Graphs.SimpleDiGraph
)::Union{Nothing,Vector{Int}}
    n = Int(Graphs.nv(g))
    GC._verify_isomorphic_simple_adjlist!(
        ws,
        g.fadjlist,
        n,
        Int(Graphs.ne(g)),
        nothing,
        h.fadjlist,
        Int(Graphs.nv(h)),
        Int(Graphs.ne(h)),
        nothing,
        Val(true),
        true,
    ) || return nothing
    return GC._extract_isomorphism(ws, n)
end

function GC.isomorphism!(
    ws::GC.CanonicalizationWorkspace,
    g::Graphs.SimpleDiGraph,
    cg::AbstractVector{<:Integer},
    h::Graphs.SimpleDiGraph,
    ch::AbstractVector{<:Integer},
)::Union{Nothing,Vector{Int}}
    n = Int(Graphs.nv(g))
    GC._verify_isomorphic_simple_adjlist!(
        ws,
        g.fadjlist,
        n,
        Int(Graphs.ne(g)),
        cg,
        h.fadjlist,
        Int(Graphs.nv(h)),
        Int(Graphs.ne(h)),
        ch,
        Val(true),
        true,
    ) || return nothing
    return GC._extract_isomorphism(ws, n)
end

function GC.isomorphism(
    g::Graphs.SimpleGraph, h::Graphs.SimpleGraph
)::Union{Nothing,Vector{Int}}
    return GC.isomorphism!(GC.CanonicalizationWorkspace(), g, h)
end

function GC.isomorphism(
    g::Graphs.SimpleGraph,
    cg::AbstractVector{<:Integer},
    h::Graphs.SimpleGraph,
    ch::AbstractVector{<:Integer},
)::Union{Nothing,Vector{Int}}
    return GC.isomorphism!(GC.CanonicalizationWorkspace(), g, cg, h, ch)
end

function GC.isomorphism(
    g::Graphs.SimpleDiGraph, h::Graphs.SimpleDiGraph
)::Union{Nothing,Vector{Int}}
    return GC.isomorphism!(GC.CanonicalizationWorkspace(), g, h)
end

function GC.isomorphism(
    g::Graphs.SimpleDiGraph,
    cg::AbstractVector{<:Integer},
    h::Graphs.SimpleDiGraph,
    ch::AbstractVector{<:Integer},
)::Union{Nothing,Vector{Int}}
    return GC.isomorphism!(GC.CanonicalizationWorkspace(), g, cg, h, ch)
end

@inline function _check_simple_pair_colors(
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
            _check_simple_pair_colors(g, cg, h, ch)
            return false
        end
        GC.is_isomorphic(::$G1, ::$G2)::Bool = false
        function GC.is_isomorphic(
            g::$G1, cg::AbstractVector{<:Integer}, h::$G2, ch::AbstractVector{<:Integer}
        )::Bool
            _check_simple_pair_colors(g, cg, h, ch)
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
            _check_simple_pair_colors(g, cg, h, ch)
            return false
        end
        function GC.isomorphism!(::GC.CanonicalizationWorkspace, ::$G1, ::$G2)::Nothing
            return nothing
        end
        function GC.isomorphism!(
            ::GC.CanonicalizationWorkspace,
            g::$G1,
            cg::AbstractVector{<:Integer},
            h::$G2,
            ch::AbstractVector{<:Integer},
        )::Nothing
            _check_simple_pair_colors(g, cg, h, ch)
            return nothing
        end
        GC.isomorphism(::$G1, ::$G2)::Nothing = nothing
        function GC.isomorphism(
            g::$G1, cg::AbstractVector{<:Integer}, h::$G2, ch::AbstractVector{<:Integer}
        )::Nothing
            _check_simple_pair_colors(g, cg, h, ch)
            return nothing
        end
    end
end

function GC.automorphism_group!(ws::GC.CanonicalizationWorkspace, g::Graphs.SimpleGraph)
    return GC._automorphism_group_simple_adjlist!(
        ws, g.fadjlist, Int(Graphs.nv(g)), Int(Graphs.ne(g)), nothing, Val(false)
    )
end

function GC.automorphism_group!(
    ws::GC.CanonicalizationWorkspace,
    g::Graphs.SimpleGraph,
    colors::AbstractVector{<:Integer},
)
    return GC._automorphism_group_simple_adjlist!(
        ws, g.fadjlist, Int(Graphs.nv(g)), Int(Graphs.ne(g)), colors, Val(false)
    )
end

function GC.automorphism_group!(ws::GC.CanonicalizationWorkspace, g::Graphs.SimpleDiGraph)
    return GC._automorphism_group_simple_adjlist!(
        ws, g.fadjlist, Int(Graphs.nv(g)), Int(Graphs.ne(g)), nothing, Val(true)
    )
end

function GC.automorphism_group!(
    ws::GC.CanonicalizationWorkspace,
    g::Graphs.SimpleDiGraph,
    colors::AbstractVector{<:Integer},
)
    return GC._automorphism_group_simple_adjlist!(
        ws, g.fadjlist, Int(Graphs.nv(g)), Int(Graphs.ne(g)), colors, Val(true)
    )
end

function GC.automorphism_group(g::Graphs.AbstractSimpleGraph)
    return copy(GC.automorphism_group!(GC.CanonicalizationWorkspace(), g))
end

function GC.automorphism_group(
    g::Graphs.AbstractSimpleGraph, colors::AbstractVector{<:Integer}
)
    return copy(GC.automorphism_group!(GC.CanonicalizationWorkspace(), g, colors))
end

function GC.canonicalize_with_group!(
    ws::GC.CanonicalizationWorkspace, g::Graphs.SimpleGraph
)
    return GC._canonicalize_with_group_simple_adjlist!(
        ws, g.fadjlist, Int(Graphs.nv(g)), Int(Graphs.ne(g)), nothing, Val(false)
    )
end

function GC.canonicalize_with_group!(
    ws::GC.CanonicalizationWorkspace,
    g::Graphs.SimpleGraph,
    colors::AbstractVector{<:Integer},
)
    return GC._canonicalize_with_group_simple_adjlist!(
        ws, g.fadjlist, Int(Graphs.nv(g)), Int(Graphs.ne(g)), colors, Val(false)
    )
end

function GC.canonicalize_with_group!(
    ws::GC.CanonicalizationWorkspace, g::Graphs.SimpleDiGraph
)
    return GC._canonicalize_with_group_simple_adjlist!(
        ws, g.fadjlist, Int(Graphs.nv(g)), Int(Graphs.ne(g)), nothing, Val(true)
    )
end

function GC.canonicalize_with_group!(
    ws::GC.CanonicalizationWorkspace,
    g::Graphs.SimpleDiGraph,
    colors::AbstractVector{<:Integer},
)
    return GC._canonicalize_with_group_simple_adjlist!(
        ws, g.fadjlist, Int(Graphs.nv(g)), Int(Graphs.ne(g)), colors, Val(true)
    )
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

end

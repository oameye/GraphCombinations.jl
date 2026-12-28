# --- Zero-allocation simple adjacency-list hooks (used by GraphsExt) ---

struct UniformColors end

@inline function fill_simple_colors!(scolors::Vector{Int}, n::Int, ::UniformColors)::Nothing
    length(scolors) != n && resize!(scolors, n)
    fill!(scolors, 1)
    return nothing
end

@inline function fill_simple_colors!(
    scolors::Vector{Int}, n::Int, colors::AbstractVector{<:Integer}
)::Nothing
    length(colors) == n || throw(ArgumentError("There must be one color per vertex."))
    length(scolors) != n && resize!(scolors, n)
    @inbounds for i in 1:n
        scolors[i] = Int(colors[i])
    end
    return nothing
end

@inline check_simple_color_length(::UniformColors, ::Int)::Nothing = nothing

@inline function check_simple_color_length(
    colors::AbstractVector{<:Integer}, n::Int
)::Nothing
    length(colors) == n || throw(ArgumentError("There must be one color per vertex."))
    return nothing
end

function load_simple_adjacency_list!(
    sa::SimpleAdjScratch, fadjlist::F, n::Int, num_edges::Int, colors::C, ::Val{D}
)::ColoredMultigraph{D} where {F<:AbstractVector{<:AbstractVector{<:Integer}},C,D}
    scolors = sa.colors
    fill_simple_colors!(scolors, n, colors)

    offsets = sa.offsets
    length(offsets) != n + 1 && resize!(offsets, n + 1)
    targets = sa.targets
    length(targets) < num_edges && resize!(targets, num_edges)

    pos = 0
    @inbounds for u in 1:n
        row_start = pos + 1
        offsets[u] = row_start
        nbrs = fadjlist[u]
        prev_v = 0
        unsorted = false
        for j in eachindex(nbrs)
            v = Int(nbrs[j])
            if D || v >= u
                pos += 1
                if pos > length(targets)
                    resize!(targets, max(pos, 2 * length(targets)))
                end
                targets[pos] = v
                if v < prev_v
                    unsorted = true
                end
                prev_v = v
            end
        end
        unsorted && heapsort_range!(targets, row_start, pos)
    end
    @inbounds offsets[n + 1] = pos + 1
    length(targets) != pos && resize!(targets, pos)

    ec = sa.edge_colors
    mults = sa.multiplicities
    old_ec = length(ec)
    if old_ec != pos
        resize!(ec, pos)
        resize!(mults, pos)
        if pos > old_ec
            @inbounds for i in (old_ec + 1):pos
                ec[i] = 1
                mults[i] = 1
            end
        end
    end

    return ColoredMultigraph{D}(scolors, offsets, targets, ec, mults, pos)
end

@inline function run_simple_adjacency_list!(
    verb::V,
    ws::CanonicalizationWorkspace,
    fadjlist::F,
    n::Int,
    num_edges::Int,
    colors::C,
    directed::Val{D},
) where {V,F<:AbstractVector{<:AbstractVector{<:Integer}},C,D}
    g_view = load_simple_adjacency_list!(ws.adj_a, fadjlist, n, num_edges, colors, directed)
    return verb(ws, g_view)
end

@inline function run_pair_simple_adjacency_list!(
    verb::V,
    ws::CanonicalizationWorkspace,
    fadj1::F1,
    n1::Int,
    m1::Int,
    c1::C1,
    fadj2::F2,
    n2::Int,
    m2::Int,
    c2::C2,
    directed::Val{D},
)::Bool where {
    V,
    F1<:AbstractVector{<:AbstractVector{<:Integer}},
    C1,
    F2<:AbstractVector{<:AbstractVector{<:Integer}},
    C2,
    D,
}
    check_simple_color_length(c1, n1)
    check_simple_color_length(c2, n2)
    (n1 == n2 && m1 == m2) || return false
    g_view = load_simple_adjacency_list!(ws.adj_a, fadj1, n1, m1, c1, directed)
    h_view = load_simple_adjacency_list!(ws.adj_b, fadj2, n2, m2, c2, directed)
    return verb(ws, g_view, h_view)
end

function extract_isomorphism(ws::CanonicalizationWorkspace, n::Int)::Vector{Int}
    out = Vector{Int}(undef, n)
    phi = ws.hash.colors_a
    @inbounds for u in 1:n
        out[phi[u]] = u
    end
    return out
end

# --- Loaders and canonicalization driver ---

function packed_load_rows!(
    p::Packed64RefinementScratch,
    offsets::Vector{Int},
    targets::Vector{Int},
    n::Int,
    directed::Bool,
)::Nothing
    out_rows = p.out_rows
    in_rows = p.in_rows
    @inbounds for v in 1:n
        out_rows[v] = UInt64(0)
    end
    if directed
        @inbounds for v in 1:n
            in_rows[v] = UInt64(0)
        end
    end
    @inbounds for u in 1:n
        u_bit = UInt64(1) << (u - 1)
        row = directed ? UInt64(0) : out_rows[u]
        for idx in offsets[u]:(offsets[u + 1] - 1)
            v = targets[idx]
            row |= UInt64(1) << (v - 1)
            if directed
                in_rows[v] |= u_bit
            else
                u != v && (out_rows[v] |= u_bit)
            end
        end
        out_rows[u] = row
    end
    return nothing
end

function packed_load_rows!(
    p::Packed128RefinementScratch,
    offsets::Vector{Int},
    targets::Vector{Int},
    n::Int,
    directed::Bool,
)::Nothing
    out_rows = p.out_rows
    in_rows = p.in_rows
    if directed
        @inbounds for v in 1:n
            in_rows[v] = UInt128(0)
        end
    else
        @inbounds for v in 1:n
            out_rows[v] = UInt128(0)
        end
    end
    if !directed
        @inbounds for u in 1:min(n, 64)
            u_bit = UInt128(UInt64(1) << (u - 1))
            idx = offsets[u]
            hi = offsets[u + 1] - 1
            row_lo = UInt64(0)
            while idx <= hi
                v = targets[idx]
                v > 64 && break
                row_lo |= UInt64(1) << (v - 1)
                u != v && (out_rows[v] |= u_bit)
                idx += 1
            end
            row_hi = UInt64(0)
            while idx <= hi
                v = targets[idx]
                row_hi |= UInt64(1) << (v - 65)
                out_rows[v] |= u_bit
                idx += 1
            end
            out_rows[u] |= UInt128(row_lo) | (UInt128(row_hi) << 64)
        end
        @inbounds for u in 65:n
            u_bit = UInt128(UInt64(1) << (u - 65)) << 64
            row_hi = UInt64(0)
            for idx in offsets[u]:(offsets[u + 1] - 1)
                v = targets[idx]
                row_hi |= UInt64(1) << (v - 65)
                u != v && (out_rows[v] |= u_bit)
            end
            out_rows[u] |= UInt128(row_hi) << 64
        end
    else
        @inbounds for u in 1:n
            u_bit = packed_bit(UInt128, u)
            idx = offsets[u]
            hi = offsets[u + 1] - 1
            row_lo = UInt64(0)
            while idx <= hi
                v = targets[idx]
                v > 64 && break
                row_lo |= UInt64(1) << (v - 1)
                in_rows[v] |= u_bit
                idx += 1
            end
            row_hi = UInt64(0)
            while idx <= hi
                v = targets[idx]
                row_hi |= UInt64(1) << (v - 65)
                in_rows[v] |= u_bit
                idx += 1
            end
            out_rows[u] = UInt128(row_lo) | (UInt128(row_hi) << 64)
        end
    end
    return nothing
end

function packed_load_rows!(
    p::PackedRefinementScratch{N,NTuple{N,UInt64},I},
    offsets::Vector{Int},
    targets::Vector{Int},
    n::Int,
    directed::Bool,
)::Nothing where {N,I<:Unsigned}
    out_u64 = reinterpret(UInt64, p.out_rows)
    in_u64 = reinterpret(UInt64, p.in_rows)
    fill!(view(out_u64, 1:(N * n)), UInt64(0))
    directed && fill!(view(in_u64, 1:(N * n)), UInt64(0))
    if !directed
        @inbounds for u in 1:n
            u0 = u - 1
            u_base = u0 * N
            u_word = (u0 >> 6) + 1
            u_mask = UInt64(1) << (u0 & 63)
            for idx in offsets[u]:(offsets[u + 1] - 1)
                v0 = targets[idx] - 1
                out_u64[u_base + (v0 >> 6) + 1] |= UInt64(1) << (v0 & 63)
                u0 != v0 && (out_u64[v0 * N + u_word] |= u_mask)
            end
        end
    else
        @inbounds for u in 1:n
            u0 = u - 1
            u_base = u0 * N
            u_word = (u0 >> 6) + 1
            u_mask = UInt64(1) << (u0 & 63)
            for idx in offsets[u]:(offsets[u + 1] - 1)
                v0 = targets[idx] - 1
                out_u64[u_base + (v0 >> 6) + 1] |= UInt64(1) << (v0 & 63)
                in_u64[v0 * N + u_word] |= u_mask
            end
        end
    end
    return nothing
end

@noinline function packed_finalize_connected!(
    p::PackedRefinementScratch{N,W,I}, n::Int, directed::Bool
)::Bool where {N,W,I<:Unsigned}
    out_rows = p.out_rows
    in_rows = p.in_rows
    all_mask = packed_all_mask(W, n)
    z = packed_zero(W)
    visited = packed_bit0(W, 0)
    frontier = visited
    @inbounds while !packed_is_zero(frontier)
        next = z
        for wi in 0:(N - 1)
            fw = packed_word(frontier, wi)
            vbase = wi * 64 + 1
            while !iszero(fw)
                v = trailing_zeros(fw) + vbase
                fw &= fw - UInt64(1)
                next = packed_or(
                    next, directed ? packed_or(out_rows[v], in_rows[v]) : out_rows[v]
                )
            end
        end
        frontier = packed_andnot(next, visited)
        visited = packed_or(visited, frontier)
        visited == all_mask && break
    end
    visited == all_mask || return false

    max_deg = 0
    sym = true
    @inbounds for v in 1:n
        d = packed_popcount(out_rows[v])
        d > max_deg && (max_deg = d)
        if directed && sym && out_rows[v] != in_rows[v]
            sym = false
        end
    end
    p.symmetric = !directed || sym
    p.max_out_degree = max_deg
    p.n = n
    return true
end

# Loads one simple single-edge-color weak component directly into `p` in O(sz + m_c).
function packed_load_component!(
    p::PackedRefinementScratch{N,W,I},
    offsets::Vector{Int},
    targets::Vector{Int},
    verts::Vector{Int},
    first_v::Int,
    sz::Int,
    local_index::Vector{Int},
    directed::Bool,
)::Nothing where {N,W,I<:Unsigned}
    out_rows = p.out_rows
    in_rows = p.in_rows
    z = packed_zero(W)
    @inbounds for i in 1:sz
        out_rows[i] = z
    end
    if directed
        @inbounds for i in 1:sz
            in_rows[i] = z
        end
    end
    out_v = packed_word_view(out_rows)
    in_v = packed_word_view(in_rows)
    @inbounds for i in 1:sz
        u = verts[first_v + i - 1]
        i0 = i - 1
        iw = i0 >> 6
        it = i0 & 63
        for idx in offsets[u]:(offsets[u + 1] - 1)
            lv = local_index[targets[idx]]
            lv0 = lv - 1
            packed_or_word_bit!(out_v, i, lv0 >> 6, lv0 & 63, Val(N))
            if !directed
                lv != i && packed_or_word_bit!(out_v, lv, iw, it, Val(N))
            else
                packed_or_word_bit!(in_v, lv, iw, it, Val(N))
            end
        end
    end
    max_deg = 0
    sym = true
    @inbounds for i in 1:sz
        d = packed_popcount(out_rows[i])
        d > max_deg && (max_deg = d)
        if directed && sym && out_rows[i] != in_rows[i]
            sym = false
        end
    end
    p.symmetric = !directed || sym
    p.max_out_degree = max_deg
    p.n = sz
    return nothing
end

@inline function packed_load_component!(
    p::PackedRefinementScratch{N,W,I},
    g::ColoredMultigraph{D},
    verts::Vector{Int},
    first_v::Int,
    sz::Int,
    local_index::Vector{Int},
)::Nothing where {N,W,I<:Unsigned,D}
    return packed_load_component!(
        p, g.offsets, g.targets, verts, first_v, sz, local_index, D
    )
end

# Fast Path 1 for GraphBuilder (`2 <= n <= 128`, simple uniform edge color, no self-loops,
# connected): direct O(m) scan into `Packed64`/`Packed128` + word-level BFS connectivity check.
# Returns 1 if loaded and connected; 0 if non-uniform, multi-edge, self-loop, or disconnected.
function packed_load_builder!(
    p::PackedRefinementScratch{N,W,I}, b::GraphBuilder{ColoredMultigraph{D}}, n::Int
)::Int where {N,W,I<:Unsigned,D}
    m = length(b.sources)
    m >= n - 1 || return 0
    out_rows = p.out_rows
    in_rows = p.in_rows
    z = packed_zero(W)
    @inbounds for v in 1:n
        out_rows[v] = z
    end
    if D
        @inbounds for v in 1:n
            in_rows[v] = z
        end
    end
    bsrc = b.sources
    bdst = b.targets
    bec = b.edge_colors
    first_c = @inbounds bec[1]
    @inbounds for k in 1:m
        u = bsrc[k]
        v = bdst[k]
        (bec[k] != first_c || u == v) && return 0
        vbit = packed_bit(W, v)
        row_u = out_rows[u]
        !packed_is_zero(packed_and(row_u, vbit)) && return 0
        out_rows[u] = packed_or(row_u, vbit)
        ubit = packed_bit(W, u)
        if !D
            out_rows[v] = packed_or(out_rows[v], ubit)
        else
            in_rows[v] = packed_or(in_rows[v], ubit)
        end
    end
    return packed_finalize_connected!(p, n, D) ? 1 : 0
end

function canonicalize_directed_packed!(
    buffer::DirectedCanonicalizationBuffer,
    workspace::DirectedCanonicalizationWorkspace,
    p::PackedRefinementScratch{N,W,I},
    n::Int,
    vertex_colors::AbstractVector{<:Integer},
)::DirectedCanonicalizationBuffer where {N,W,I<:Unsigned}
    @inbounds for v in 1:n
        workspace.colors[v] = Int(vertex_colors[v])
    end
    start_directed_workspace_search!(workspace, n)
    directed_workspace_initialize_colors!(workspace, n)
    search_directed_partition_workspace!(
        DirectedPackedRefine(p), workspace, PackedGraphRef(n), 1, true, 0
    )
    workspace.has_best ||
        error("Internal error: directed canonical search produced no candidate.")
    return write_directed_buffer!(
        buffer, n, workspace.best_inverse_mapping, directed_reported_order(workspace)
    )
end

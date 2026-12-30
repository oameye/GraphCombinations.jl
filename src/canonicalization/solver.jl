# --- Kernel search-flag helper and packed64 symmetric solver seam ---

@inline function enter_kernel_search_flags!(
    general::DirectedCanonicalizationWorkspace,
    record::Bool,
    find_canonical::Bool,
    known_twin_free::Bool,
)::Nothing
    general.find_canonical = find_canonical
    if record
        general.recording = true
        clear_recorded!(general)
    end
    general.known_twin_free = known_twin_free
    return nothing
end

@inline function exit_kernel_search_flags!(
    general::DirectedCanonicalizationWorkspace, record::Bool
)::Nothing
    if record
        general.recording = false
    end
    general.find_canonical = true
    general.known_twin_free = false
    return nothing
end

function solve_bundles_packed!(
    buffer::DirectedCanonicalizationBuffer,
    kernel::DirectedSimpleCanonicalizationWorkspace,
    general::DirectedCanonicalizationWorkspace,
    eb::EdgeBundleScratch,
    directed::Bool,
    n::Int,
    b::Int,
    N_layered::Int,
)::Nothing
    if N_layered <= 64
        p64 = ensure_packed64!(kernel)
        packed_load_layered!(p64, eb, directed, n, b)
        canonicalize_directed_packed!(buffer, general, p64, N_layered, eb.layered_colors)
    elseif N_layered <= 128
        p128 = ensure_packed128!(kernel)
        packed_load_layered!(p128, eb, directed, n, b)
        canonicalize_directed_packed!(buffer, general, p128, N_layered, eb.layered_colors)
    elseif N_layered <= 256
        p256 = ensure_packed256!(kernel)
        packed_load_layered!(p256, eb, directed, n, b)
        canonicalize_directed_packed!(buffer, general, p256, N_layered, eb.layered_colors)
    else
        p512 = ensure_packed512!(kernel)
        packed_load_layered!(p512, eb, directed, n, b)
        canonicalize_directed_packed!(buffer, general, p512, N_layered, eb.layered_colors)
    end
    return nothing
end

function solve_component_simple_kernel!(
    buffer::DirectedCanonicalizationBuffer,
    kernel::DirectedSimpleCanonicalizationWorkspace,
    general::DirectedCanonicalizationWorkspace,
    g::ColoredMultigraph{D},
    verts::Vector{Int},
    first_v::Int,
    sz::Int,
    lidx::Vector{Int},
    colors::Vector{Int},
    comp_edges::Int,
    ::Val{D},
)::Nothing where {D}
    if should_use_packed(sz, comp_edges, Val(D))
        if sz <= 64
            p64 = ensure_packed64!(kernel)
            packed_load_component!(p64, g, verts, first_v, sz, lidx)
            canonicalize_directed_packed!(buffer, general, p64, sz, colors)
        elseif sz <= 128
            p128 = ensure_packed128!(kernel)
            packed_load_component!(p128, g, verts, first_v, sz, lidx)
            canonicalize_directed_packed!(buffer, general, p128, sz, colors)
        elseif sz <= 256
            p256 = ensure_packed256!(kernel)
            packed_load_component!(p256, g, verts, first_v, sz, lidx)
            canonicalize_directed_packed!(buffer, general, p256, sz, colors)
        else
            p512 = ensure_packed512!(kernel)
            packed_load_component!(p512, g, verts, first_v, sz, lidx)
            canonicalize_directed_packed!(buffer, general, p512, sz, colors)
        end
    else
        queue = ensure_queue!(kernel)
        directed_rows_from_component!(queue.rows, queue.cursor, g, verts, first_v, sz, lidx)
        canonicalize_directed_queue!(
            buffer, kernel, queue.rows, colors; compute_inverse=false
        )
    end
    return nothing
end

@inline function run_packed64_kernel!(
    ws::CanonicalizationWorkspace,
    p64,
    k::Int,
    colors::AbstractVector{Int},
    find_canonical::Bool,
    record_gens::Bool,
)::Int
    kernel = ws.kernels[1]
    buffer = ws.buffers[1]
    general = kernel.general
    enter_kernel_search_flags!(general, record_gens, find_canonical, false)
    try
        canonicalize_directed_packed!(buffer, general, p64, k, colors)
    finally
        exit_kernel_search_flags!(general, record_gens)
    end
    return buffer.automorphism_order
end

# Internal seam for symmetric n <= 64 bitset graphs (used by vertex_ccp_64.jl).
function solve_packed64_symmetric!(
    ws::CanonicalizationWorkspace,
    adj::Vector{UInt64},
    deg::Vector{Int},
    k::Int,
    colors::AbstractVector{Int};
    find_canonical::Bool=true,
    record_gens::Bool=true,
)::Int
    k > ws.capacity && reserve!(ws, k)
    p64 = ensure_packed64!(ws.kernels[1])
    out_rows = p64.out_rows
    max_deg = 0
    @inbounds for v in 1:k
        out_rows[v] = adj[v]
        dv = deg[v]
        dv > max_deg && (max_deg = dv)
    end
    p64.symmetric = true
    p64.max_out_degree = max_deg
    p64.n = k
    return run_packed64_kernel!(ws, p64, k, colors, find_canonical, record_gens)
end

# Internal seam for directed n <= 64 bitset graphs (used by tournament_ccp.jl).
function solve_packed64_directed!(
    ws::CanonicalizationWorkspace,
    out_adj::Vector{UInt64},
    in_adj::Vector{UInt64},
    out_deg::Vector{Int},
    k::Int,
    colors::AbstractVector{Int};
    find_canonical::Bool=true,
    record_gens::Bool=true,
)::Int
    k > ws.capacity && reserve!(ws, k)
    p64 = ensure_packed64!(ws.kernels[1])
    out_rows = p64.out_rows
    in_rows = p64.in_rows
    max_deg = 0
    sym = true
    @inbounds for v in 1:k
        ov = out_adj[v]
        iv = in_adj[v]
        out_rows[v] = ov
        in_rows[v] = iv
        dv = out_deg[v]
        dv > max_deg && (max_deg = dv)
        sym && ov != iv && (sym = false)
    end
    p64.symmetric = sym
    p64.max_out_degree = max_deg
    p64.n = k
    return run_packed64_kernel!(ws, p64, k, colors, find_canonical, record_gens)
end

@inline function packed64_canonical_rank(ws::CanonicalizationWorkspace, v::Int)::Int
    return @inbounds ws.buffers[1].old_to_canonical[v]
end

@inline function packed64_same_orbit(ws::CanonicalizationWorkspace, u::Int, v::Int)::Bool
    general = ws.kernels[1].general
    return directed_orbit_root(general, u) == directed_orbit_root(general, v)
end

function extract_recorded_dense_generators(
    ws::CanonicalizationWorkspace, k::Int, order::Int
)::Vector{Vector{Int}}
    isone(order) && return Vector{Vector{Int}}()
    general = ws.kernels[1].general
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

# --- Native two-tier solver for edge-colored / multigraph connected graphs ---

# Solves the connected graph currently compressed in `ws.bundles` (on `1:n`, with self-loops
# absorbed into `eff_colors` and canonical non-loop bundle IDs `1:L`).
# - Tier 1 (`b * n <= 512`, `b = ceil(log2(L + 1))`): McKay-Piperno bit-layering directly
#   into `Packed64/128/256/512` with overflow-safe vertex colors.
# - Tier 2 (`b * n > 512`): native edge-colored sparse queue refinement on `n` vertices.
# Returns the vertex count passed to the kernel (`b * n` for Tier 1, `n` for Tier 2).
function solve_bundles!(
    ws::CanonicalizationWorkspace,
    directed::Bool,
    n::Int;
    record::Bool=false,
    find_canonical::Bool=true,
)::Int
    eb = ws.bundles
    L = eb.num_bundles
    b = L <= 1 ? 1 : 64 - leading_zeros(UInt64(L))
    N_layered = b * n
    if N_layered <= 512
        reserve!(ws, N_layered)
        kernel = ws.kernels[1]
        buffer = ws.buffers[1]
        general = kernel.general
        enter_kernel_search_flags!(general, record, find_canonical, false)
        try
            solve_bundles_packed!(buffer, kernel, general, eb, directed, n, b, N_layered)
        finally
            exit_kernel_search_flags!(general, record)
        end
        return N_layered
    else
        reserve!(ws, n)
        kernel = ws.kernels[1]
        buffer = ws.buffers[1]
        general = kernel.general
        queue = ensure_queue!(kernel)
        directed_rows_from_bundles!(queue.rows, queue.cursor, eb, directed, n)
        enter_kernel_search_flags!(general, record, find_canonical, false)
        try
            canonicalize_directed_queue!(
                buffer,
                kernel,
                queue.rows,
                eb.eff_colors;
                compute_inverse=find_canonical,
                root_ready=false,
            )
        finally
            exit_kernel_search_flags!(general, record)
        end
        return n
    end
end

@noinline function components_emit_certificate_and_automorphisms!(
    ws::CanonicalizationWorkspace,
    g::ColoredMultigraph{D},
    c::Int,
    first_v::Int,
    sz::Int,
    is_uniform_g::Bool,
    is_simple_g::Bool,
    is_unique_size::Bool,
    compute_aut::Bool,
    was_structural::Bool,
    struct_order::Int,
    cert_mask::UInt64,
)::Nothing where {D}
    structural = ws.structural
    aut = ws.aut
    general = ws.kernels[1].general
    cs = ws.components
    gcolors = g.colors
    offsets = g.offsets
    targets = g.targets
    g_ec = g.edge_colors
    mults = g.multiplicities
    verts = cs.vertices
    lidx = cs.local_index
    certificates = cs.certificates
    cert_start = length(certificates) + 1
    @inbounds cs.certificate_offsets[c] = cert_start
    push!(certificates, sz)
    if !is_unique_size
        if is_uniform_g && is_simple_g
            if sz == 1
                u = @inbounds cs.canonical[first_v]
                push!(certificates, @inbounds gcolors[u])
                lo = @inbounds offsets[u]
                hi = @inbounds offsets[u + 1] - 1
                if lo > hi
                    push!(certificates, 0)
                else
                    cnt = 0
                    @inbounds for idx in lo:hi
                        cnt += mults[idx]
                    end
                    push!(certificates, cnt)
                    for _ in 1:cnt
                        push!(certificates, 1)
                    end
                end
            else
                @inbounds for i in 1:sz
                    push!(certificates, gcolors[cs.canonical[first_v + i - 1]])
                end
                @inbounds for i in 1:sz
                    lidx[cs.canonical[first_v + i - 1]] = i
                end
                count_slot = length(certificates) + 1
                push!(certificates, 0)
                first_edge = length(certificates) + 1
                @inbounds for i in 1:sz
                    u = verts[first_v + i - 1]
                    cu = lidx[u]
                    for idx in offsets[u]:(offsets[u + 1] - 1)
                        v = targets[idx]
                        cv = lidx[v]
                        m = mults[idx]
                        code1 = (cu - 1) * sz + cv
                        code2 = (cv - 1) * sz + cu
                        for _ in 1:m
                            push!(certificates, code1)
                            (!D && u != v) && push!(certificates, code2)
                        end
                    end
                end
                @inbounds certificates[count_slot] = length(certificates) - first_edge + 1
                heapsort_range!(certificates, first_edge, length(certificates))
            end
        else
            if sz == 1
                u = @inbounds cs.canonical[first_v]
                push!(certificates, @inbounds gcolors[u])
                lo = @inbounds offsets[u]
                hi = @inbounds offsets[u + 1] - 1
                push!(certificates, hi - lo + 1)
                @inbounds for idx in lo:hi
                    push!(certificates, g_ec[idx])
                    push!(certificates, mults[idx])
                end
            else
                @inbounds for i in 1:sz
                    push!(certificates, gcolors[cs.canonical[first_v + i - 1]])
                end
                @inbounds for i in 1:sz
                    lidx[cs.canonical[first_v + i - 1]] = i
                end
                ccodes = cs.cert_codes
                cec = cs.cert_ec
                cmult = cs.cert_mult
                empty!(ccodes)
                empty!(cec)
                empty!(cmult)
                @inbounds for i in 1:sz
                    u = verts[first_v + i - 1]
                    cu = lidx[u]
                    for idx in offsets[u]:(offsets[u + 1] - 1)
                        cv = lidx[targets[idx]]
                        code = if D || cu <= cv
                            (cu - 1) * sz + cv
                        else
                            (cv - 1) * sz + cu
                        end
                        push!(ccodes, code)
                        push!(cec, g_ec[idx])
                        push!(cmult, mults[idx])
                    end
                end
                ne = length(ccodes)
                cidx = cs.cert_idx
                resize!(cidx, ne)
                @inbounds for k in 1:ne
                    cidx[k] = k
                end
                heapsort_range!(cidx, 1, ne, CertificateEdgeLess(ccodes, cec))
                push!(certificates, ne)
                @inbounds for k in 1:ne
                    j = cidx[k]
                    push!(certificates, ccodes[j])
                    push!(certificates, cec[j])
                    push!(certificates, cmult[j])
                end
            end
        end
    end
    cert_end = length(certificates)
    @inbounds cs.certificate_offsets[c + 1] = cert_end + 1

    if compute_aut && sz >= 2
        need_gens = true
        if !is_unique_size
            h = UInt64(0xcbf29ce484222325)
            @inbounds for idx in cert_start:cert_end
                h = (h ⊻ reinterpret(UInt64, certificates[idx])) * UInt64(0x100000001b3)
            end
            need_gens = certificate_hash_table_insert_new!(cs, c, h, cert_mask)
        end
        if need_gens
            if was_structural
                if struct_order != 1
                    emit_structural_component_automorphisms!(
                        structural, aut, verts, first_v
                    )
                end
            else
                automorphism_push_lifted_recorded!(aut, general, verts, first_v, sz)
            end
        end
    end
    return nothing
end

# Unified component decomposition for arbitrary ColoredMultigraph{D} (uniform or multi-edge-
# color, simple or multigraph, with or without self-loops). Emits exact canonical certificates
# carrying original `(edge_color, multiplicity)` values whenever the graph has multiple edge
# colors, computes wreath swaps and deduplicated component generators when `compute_aut=true`,
# and runs in 0 B warmed allocations.
function components_core!(
    ws::CanonicalizationWorkspace,
    g::ColoredMultigraph{D},
    n::Int,
    count::Int;
    compute_canon::Bool=true,
    compute_aut::Bool=false,
    twin_free::Bool=false,
)::Int where {D}
    reserve!(ws, n)
    cs = ws.components
    component = cs.component
    gcolors = g.colors
    is_uniform_g = uniform_edge_colors(g)
    is_simple_g = all_unit_multiplicities(g.multiplicities)
    group_by_component!(cs.vertex_offsets, cs.vertices, 1:n, v -> component[v], count)
    resize!(cs.local_index, n)
    @inbounds for c in 1:count
        first_v = cs.vertex_offsets[c]
        last_v = cs.vertex_offsets[c + 1] - 1
        for i in first_v:last_v
            cs.local_index[cs.vertices[i]] = i - first_v + 1
        end
    end
    # Count how many components share each size; unique-size components need no edge sort.
    size_counts = cs.size_counts
    resize!(size_counts, n)
    fill!(size_counts, 0)
    @inbounds for c in 1:count
        sz = cs.vertex_offsets[c + 1] - cs.vertex_offsets[c]
        size_counts[sz] += 1
    end

    resize!(cs.canonical, n)
    resize!(cs.certificate_offsets, count + 1)
    empty!(cs.certificates)
    empty!(cs.factors)
    cert_mask = UInt64(0)
    if compute_aut
        automorphism_reset!(ws.aut, n)
        cert_mask = certificate_hash_table_reset!(cs, count)
    end
    offsets = g.offsets
    verts = cs.vertices
    lidx = cs.local_index

    for c in 1:count
        first_v = @inbounds cs.vertex_offsets[c]
        sz = @inbounds cs.vertex_offsets[c + 1] - first_v
        is_unique_size = @inbounds size_counts[sz] == 1
        need_comp_canon = compute_canon || !is_unique_size
        was_structural = false
        struct_order = -1
        total_c = sz
        if sz == 1
            @inbounds cs.canonical[first_v] = verts[first_v]
        else
            comp_simple_uniform, comp_edges = if is_uniform_g && is_simple_g
                ec_cnt = 0
                @inbounds for i in 1:sz
                    u = verts[first_v + i - 1]
                    ec_cnt += offsets[u + 1] - offsets[u]
                end
                (true, ec_cnt)
            else
                component_is_simple_uniform(g, verts, first_v, sz)
            end

            if comp_simple_uniform
                resize!(cs.colors, sz)
                @inbounds for i in 1:sz
                    cs.colors[i] = gcolors[verts[first_v + i - 1]]
                end
                kernel = ws.kernels[1]
                buffer = ws.buffers[1]
                general = kernel.general
                struct_order = try_canonicalize_structural_component!(
                    ws.structural,
                    buffer,
                    general.order_factors,
                    g,
                    verts,
                    first_v,
                    sz,
                    lidx,
                    cs.colors;
                    need_canon=need_comp_canon,
                    save_aut=compute_aut,
                )
                if struct_order >= 0
                    was_structural = true
                else
                    enter_kernel_search_flags!(
                        general, compute_aut, need_comp_canon, twin_free
                    )
                    try
                        solve_component_simple_kernel!(
                            buffer,
                            kernel,
                            general,
                            g,
                            verts,
                            first_v,
                            sz,
                            lidx,
                            cs.colors,
                            comp_edges,
                            Val(D),
                        )
                    finally
                        exit_kernel_search_flags!(general, compute_aut)
                    end
                end
            else
                bundle_load_component!(ws.bundles, g, verts, first_v, sz, lidx)
                total_c = solve_bundles!(
                    ws, D, sz; record=compute_aut, find_canonical=need_comp_canon
                )
            end

            buffer = ws.buffers[1]
            general = ws.kernels[1].general
            if need_comp_canon
                @inbounds for i in 1:sz
                    cs.canonical[first_v + i - 1] = verts[first_v + buffer.canonical_to_old[i] - 1]
                end
            end
            if iszero(buffer.automorphism_order)
                append!(cs.factors, view(general.order_factors, 1:(total_c + 1)))
            else
                push!(cs.factors, buffer.automorphism_order)
            end
        end

        components_emit_certificate_and_automorphisms!(
            ws,
            g,
            c,
            first_v,
            sz,
            is_uniform_g,
            is_simple_g,
            is_unique_size,
            compute_aut,
            was_structural,
            struct_order,
            cert_mask,
        )
    end
    return components_finalize_order_and_permutation!(
        cs, ws.aut, gcolors, n, count, compute_canon, compute_aut
    )
end

const FLAG_TWIN_FREE = UInt8(1)
const FLAG_ALLOW_TWINS = UInt8(2)
const FLAG_ALLOW_PEEL = UInt8(4)
const FLAG_ALLOW_STRIP = UInt8(8)
const FLAG_ALL_PREPROCESSING = FLAG_ALLOW_TWINS | FLAG_ALLOW_PEEL | FLAG_ALLOW_STRIP

@inline function should_use_packed(n::Int, num_edges::Int, ::Val{D})::Bool where {D}
    return n <= 128 ||
           (n <= 256 && (D || 2 * num_edges > 4 * n)) ||
           (n <= 512 && (D ? num_edges > 8 * n : 2 * num_edges > 12 * n))
end

@inline function finish_kernel_result!(
    ws::CanonicalizationWorkspace, n::Int, total::Int, record::Bool, find_canonical::Bool
)::Nothing
    if record
        order = automorphism_from_general!(ws.aut, ws.kernels[1].general, n, total)
        if find_canonical
            set_result!(ws, SLOT_BUFFER, order, length(ws.aut.factors))
        else
            ws.res_order = order
        end
    else
        set_result!(ws, SLOT_BUFFER, ws.buffers[1].automorphism_order, total + 1)
    end
    return nothing
end

function solve_twocore!(
    ws::CanonicalizationWorkspace,
    frame::GraphFrame,
    depth::Int,
    ::Val{NEED_CANON},
    ::Val{NEED_AUT},
)::Nothing where {NEED_CANON,NEED_AUT}
    tc = ws.twocore
    n = frame.n
    n_core = frame.aux
    kgraph = twocore_graph(tc)
    subframe = load_frame!(
        ws, depth + 1, kgraph, n_core, frame.flags & ~(FLAG_TWIN_FREE | FLAG_ALLOW_PEEL)
    )
    solve_dispatch!(ws, subframe, depth + 1, Val(false), Val(NEED_CANON), Val(NEED_AUT))
    if NEED_CANON && NEED_AUT
        twocore_lift_canonicalization!(
            tc,
            frame.colors,
            n,
            n_core,
            view(result_permutation_vector(ws), 1:n_core),
            ws.res_order,
            view(ws.aut.factors, 1:length(ws.aut.factors)),
        )
        order = twocore_lift_automorphisms!(tc, ws.aut, n, n_core, ws.res_order)
        set_result!(ws, SLOT_TWOCORE, order, length(ws.aut.factors))
    elseif NEED_AUT
        ws.res_order = twocore_lift_automorphisms!(tc, ws.aut, n, n_core, ws.res_order)
    else
        order = twocore_lift_canonicalization!(
            tc,
            frame.colors,
            n,
            n_core,
            view(result_permutation_vector(ws), 1:n_core),
            ws.res_order,
            view(result_factors_vector(ws), 1:ws.res_fac_len),
        )
        set_result!(ws, SLOT_TWOCORE, order, length(tc.factors))
    end
    return nothing
end

@noinline function solve_connected_simple_uniform!(
    ws::CanonicalizationWorkspace,
    frame::GraphFrame,
    depth::Int,
    ::Val{D},
    ::Val{NEED_CANON},
    ::Val{NEED_AUT},
)::Nothing where {D,NEED_CANON,NEED_AUT}
    g = frame_graph(frame, Val(D))
    n = frame.n
    flags = frame.flags
    if NEED_CANON
        ss = ws.structural
        struct_order = try_canonicalize_structural_connected!(
            ss, g, n; need_canon=true, save_aut=NEED_AUT
        )
        if struct_order >= 0
            if NEED_AUT
                automorphism_from_structural!(ws, n, struct_order)
                set_result!(ws, SLOT_STRUCTURAL, struct_order, length(ws.aut.factors))
            else
                set_result!(ws, SLOT_STRUCTURAL, struct_order, length(ss.factors))
            end
            return nothing
        end
    end
    if !D && !iszero(flags & FLAG_ALLOW_PEEL) && n >= 19 && g.num_edges >= n
        n_core = try_peel_twocore!(ws.twocore, g, n)
        if n_core > 0
            frame.aux = n_core
            return solve_twocore!(ws, frame, depth, Val(NEED_CANON), Val(NEED_AUT))
        end
    end
    reserve!(ws, n)
    kernel, buffer = ws.kernels[1], ws.buffers[1]
    general = kernel.general
    queue = ensure_queue!(kernel)
    directed_rows_from_multigraph!(queue.rows, queue.cursor, g)
    root_ready = false
    if !iszero(flags & FLAG_ALLOW_STRIP) && n > 512
        @inbounds for v in 1:n
            general.colors[v] = g.colors[v]
        end
        start_directed_workspace_search!(general, n)
        directed_workspace_initialize_colors!(general, n)
        queue_refine!(general, queue, queue.rows, n, 1, 0, true, false)
        n_R = strip_count_nonsingletons(queue, n)
        if iszero(n_R)
            if NEED_CANON
                copyto!(buffer.canonical_to_old, 1, queue.lab, 1, n)
                @inbounds for p in 1:n
                    buffer.old_to_canonical[queue.lab[p]] = p
                end
                buffer.automorphism_order = 1
            end
            if NEED_AUT
                automorphism_reset!(ws.aut, n)
                @inbounds for v in 1:n
                    ws.aut.orbits[v] = v
                end
            end
            if NEED_CANON
                set_result!(ws, SLOT_BUFFER, 1, 0)
            else
                ws.res_order = 1
            end
            return nothing
        end
        n_S = n - n_R
        if n_S > 0 && (n_R <= 512 || n_S >= max(32, n >> 2))
            st = ws.strip
            gR = strip_extract_subgraph!(st, queue, g, n, n_R; save_canon=NEED_CANON)
            subframe = load_frame!(
                ws, depth + 1, gR, n_R, flags & ~(FLAG_TWIN_FREE | FLAG_ALLOW_STRIP)
            )
            solve_dispatch!(ws, subframe, depth + 1, Val(D), Val(NEED_CANON), Val(NEED_AUT))
            if NEED_CANON && NEED_AUT
                strip_lift_canonicalization!(
                    st,
                    n,
                    n_R,
                    view(result_permutation_vector(ws), 1:n_R),
                    ws.res_order,
                    view(ws.aut.factors, 1:length(ws.aut.factors)),
                )
                strip_lift_automorphisms!(st, ws.aut, n, n_R)
                set_result!(ws, SLOT_STRIP, ws.res_order, length(ws.aut.factors))
            elseif NEED_AUT
                strip_lift_automorphisms!(st, ws.aut, n, n_R)
            else
                order = strip_lift_canonicalization!(
                    st,
                    n,
                    n_R,
                    view(result_permutation_vector(ws), 1:n_R),
                    ws.res_order,
                    view(result_factors_vector(ws), 1:ws.res_fac_len),
                )
                set_result!(ws, SLOT_STRIP, order, length(st.factors))
            end
            return nothing
        end
        root_ready = true
    end
    if NEED_AUT && root_ready
        @inbounds for level in 1:(n + 1)
            general.order_factors[level] = 1
        end
        @inbounds for vertex in 1:n
            general.orbit_parent[vertex] = vertex
        end
    end
    enter_kernel_search_flags!(
        general, NEED_AUT, NEED_CANON, !iszero(flags & FLAG_TWIN_FREE)
    )
    try
        canonicalize_directed_queue!(
            buffer,
            kernel,
            queue.rows,
            g.colors;
            compute_inverse=NEED_CANON,
            root_ready=root_ready,
        )
    finally
        exit_kernel_search_flags!(general, NEED_AUT)
    end
    finish_kernel_result!(ws, n, n, NEED_AUT, NEED_CANON)
    return nothing
end

@inline function frame_uniform_simple(f::GraphFrame)::Bool
    ec = f.edge_colors
    m = length(ec)
    if m > 1
        c0 = @inbounds ec[1]
        @inbounds for i in 2:m
            ec[i] == c0 || return false
        end
    end
    return all_unit_multiplicities(f.multiplicities)
end

@inline function run_packed!(
    ws::CanonicalizationWorkspace,
    p::PackedRefinementScratch{N,W,I},
    frame::GraphFrame,
    n::Int,
    flags::UInt8,
    directed::Bool,
    record::Bool,
    find_canonical::Bool,
)::Nothing where {N,W,I<:Unsigned}
    if find_canonical && !directed && (frame.num_edges == n - 1 || frame.num_edges == n)
        ss = ws.structural
        g_u = frame_graph(frame, Val(false))
        struct_order = try_canonicalize_structural_connected!(
            ss, g_u, n; need_canon=true, save_aut=record
        )
        if struct_order >= 0
            if record
                automorphism_from_structural!(ws, n, struct_order)
                set_result!(ws, SLOT_STRUCTURAL, struct_order, length(ws.aut.factors))
            else
                set_result!(ws, SLOT_STRUCTURAL, struct_order, length(ss.factors))
            end
            return nothing
        end
    end
    general = ws.kernels[1].general
    buffer = ws.buffers[1]
    enter_kernel_search_flags!(
        general, record, find_canonical, !iszero(flags & FLAG_TWIN_FREE)
    )
    try
        canonicalize_directed_packed!(buffer, general, p, n, frame.colors)
    finally
        exit_kernel_search_flags!(general, record)
    end
    finish_kernel_result!(ws, n, n, record, find_canonical)
    return nothing
end

# Packed-dispatch status codes returned by `dispatch_packed!` so the parametric
# packed helper never participates in polymorphic recursion across `{N,W,I}` widths.
const PACKED_UNHANDLED = 0
const PACKED_SOLVED = 1
const PACKED_TWINS = 2
const PACKED_TWOCORE = 3

@noinline function dispatch_packed!(
    ws::CanonicalizationWorkspace,
    frame::GraphFrame,
    p::PackedRefinementScratch{N,W,I},
    directed::Bool,
    record::Bool,
    find_canonical::Bool,
)::Int where {N,W,I<:Unsigned}
    n = frame.n
    flags = frame.flags
    can_peel =
        !directed && !iszero(flags & FLAG_ALLOW_PEEL) && n >= 19 && frame.num_edges >= n
    frame_uniform_simple(frame) || return PACKED_UNHANDLED
    packed_load_rows!(p, frame.offsets, frame.targets, n, directed)
    packed_finalize_connected!(p, n, directed) || return PACKED_UNHANDLED
    if find_canonical &&
        N > 1 &&
        !iszero(flags & FLAG_ALLOW_TWINS) &&
        iszero(flags & FLAG_TWIN_FREE)
        if packed_has_twins!(ws.twins, p, frame.colors, n, directed)
            q = detect_twins!(
                ws.twins, frame.colors, frame.offsets, frame.targets, n, directed
            )
            if n - q >= max(16, n >> 4)
                frame.aux = q
                return PACKED_TWINS
            end
        else
            flags |= FLAG_TWIN_FREE
        end
    end
    if can_peel && packed_has_degree1(p, n)
        n_core = try_peel_twocore!(ws.twocore, frame_graph(frame, Val(false)), n)
        if n_core > 0
            frame.aux = n_core
            return PACKED_TWOCORE
        end
    end
    run_packed!(ws, p, frame, n, flags, directed, record, find_canonical)
    return PACKED_SOLVED
end

function solve_no_twins!(
    ws::CanonicalizationWorkspace,
    frame::GraphFrame,
    depth::Int,
    ::Val{D},
    ::Val{NEED_CANON},
    ::Val{NEED_AUT},
)::Nothing where {D,NEED_CANON,NEED_AUT}
    g = frame_graph(frame, Val(D))
    n = frame.n
    flags = frame.flags
    twin_free = !iszero(flags & FLAG_TWIN_FREE)
    if should_use_packed(n, g.num_edges, Val(D))
        reserve!(ws, n)
        kernel = ws.kernels[1]
        outcome = if n <= 64
            dispatch_packed!(ws, frame, ensure_packed64!(kernel), D, NEED_AUT, NEED_CANON)
        elseif n <= 128
            dispatch_packed!(ws, frame, ensure_packed128!(kernel), D, NEED_AUT, NEED_CANON)
        elseif n <= 256
            dispatch_packed!(ws, frame, ensure_packed256!(kernel), D, NEED_AUT, NEED_CANON)
        else
            dispatch_packed!(ws, frame, ensure_packed512!(kernel), D, NEED_AUT, NEED_CANON)
        end
        if outcome == PACKED_SOLVED
            return nothing
        elseif NEED_CANON && outcome == PACKED_TWINS
            return solve_twin_quotient!(
                ws, frame, depth, 1, Val(D), Val(NEED_CANON), Val(NEED_AUT)
            )
        elseif outcome == PACKED_TWOCORE
            return solve_twocore!(ws, frame, depth, Val(NEED_CANON), Val(NEED_AUT))
        end
    end
    count = weak_components_multigraph!(ws.components, g)
    if count > 1
        order = components_core!(
            ws,
            g,
            n,
            count;
            compute_canon=NEED_CANON,
            compute_aut=NEED_AUT,
            twin_free=twin_free,
        )
        if NEED_CANON
            fac_len = NEED_AUT ? length(ws.aut.factors) : length(ws.components.factors)
            set_result!(ws, SLOT_COMPONENTS, order, fac_len)
        else
            ws.res_order = order
        end
        return nothing
    end
    if uniform_edge_colors(g) && all_unit_multiplicities(g.multiplicities)
        return solve_connected_simple_uniform!(
            ws, frame, depth, Val(D), Val(NEED_CANON), Val(NEED_AUT)
        )
    end
    bundle_load_graph!(ws.bundles, g, n)
    total = solve_bundles!(ws, D, n; record=NEED_AUT, find_canonical=NEED_CANON)
    finish_kernel_result!(ws, n, total, NEED_AUT, NEED_CANON)
    return nothing
end

function solve_twin_quotient!(
    ws::CanonicalizationWorkspace,
    frame::GraphFrame,
    depth::Int,
    tw_depth::Int,
    ::Val{D},
    ::Val{NEED_CANON},
    ::Val{NEED_AUT},
)::Nothing where {D,NEED_CANON,NEED_AUT}
    n = frame.n
    q = frame.aux
    tw = ws.twins
    if NEED_CANON
        perm = tw.perm
        rank = tw.rank
        resize!(perm, n)
        resize!(rank, n)
    end
    if q == 1
        if NEED_CANON
            @inbounds for v in 1:n
                tw.perm[v] = v
                tw.rank[v] = v
            end
        end
        if NEED_AUT
            order = twin_fill_symmetric_group!(ws.aut, n)
            if NEED_CANON
                set_result!(ws, SLOT_TWINS, order, length(ws.aut.factors))
            else
                ws.res_order = order
            end
        else
            factors = tw.factors
            empty!(factors)
            order = 1
            for k in 2:n
                order = multiply_order_factor!(factors, order, k)
            end
            set_result!(ws, SLOT_TWINS, order, length(factors))
        end
        return nothing
    end

    if NEED_AUT
        twin_save_partition!(ensure_twin_level!(tw, tw_depth), tw, n, q)
    end
    qgraph = build_twin_quotient!(tw, Val(D), q)
    sub_flags = frame.flags & ~(FLAG_TWIN_FREE | FLAG_ALLOW_TWINS)
    if !NEED_CANON && NEED_AUT && q >= 65
        q2 = detect_twins!(tw, qgraph, q)
        if q2 < q
            subframe = load_frame!(ws, depth + 1, qgraph, q, frame.flags)
            subframe.aux = q2
            solve_twin_quotient!(
                ws, subframe, depth + 1, tw_depth + 1, Val(D), Val(false), Val(true)
            )
        else
            subframe = load_frame!(ws, depth + 1, qgraph, q, sub_flags | FLAG_TWIN_FREE)
            solve_dispatch!(ws, subframe, depth + 1, Val(D), Val(false), Val(true))
        end
    else
        subframe = load_frame!(ws, depth + 1, qgraph, q, sub_flags)
        solve_dispatch!(ws, subframe, depth + 1, Val(D), Val(NEED_CANON), Val(NEED_AUT))
    end

    if NEED_CANON
        q_perm = result_permutation_vector(ws)
        coff = NEED_AUT ? (@inbounds tw.levels[tw_depth].class_offsets) : tw.class_offsets
        cmem = NEED_AUT ? (@inbounds tw.levels[tw_depth].class_members) : tw.class_members
        pos = 0
        @inbounds for qp in 1:q
            c = q_perm[qp]
            for idx in coff[c]:(coff[c + 1] - 1)
                v = cmem[idx]
                pos += 1
                tw.perm[pos] = v
                tw.rank[v] = pos
            end
        end
    end

    if NEED_AUT
        order = twin_lift_automorphisms!(
            ws.aut, ws.twins, n, q, @inbounds(tw.levels[tw_depth]), ws.res_order
        )
        if NEED_CANON
            set_result!(ws, SLOT_TWINS, order, length(ws.aut.factors))
        else
            ws.res_order = order
        end
    else
        factors = tw.factors
        empty!(factors)
        order = ws.res_order
        seed_order_factors!(
            factors, order, view(result_factors_vector(ws), 1:ws.res_fac_len)
        )
        csize = tw.class_size
        @inbounds for c in 1:q
            sz = csize[c]
            sz >= 2 || continue
            for k in 2:sz
                order = multiply_order_factor!(factors, order, k)
            end
        end
        set_result!(ws, SLOT_TWINS, order, length(factors))
    end
    return nothing
end

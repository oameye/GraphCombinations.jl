# --- Canonicalization of colored multigraphs ---

# Scratch for canonicalizing the weak components of a disconnected graph separately.
struct ComponentScratch
    parent::Vector{Int}         # union-find over vertices
    component::Vector{Int}      # component of each vertex
    vertex_offsets::Vector{Int} # vertices of component c: vertices[vertex_offsets[c]:...]
    vertices::Vector{Int}
    local_index::Vector{Int}    # position of a vertex within its component
    colors::Vector{Int}         # one component's vertex colors
    canonical::Vector{Int}      # each component's vertices in canonical order
    certificate_offsets::Vector{Int}
    certificates::Vector{Int}
    order::Vector{Int}          # components sorted by certificate
    factors::Vector{Int}
    permutation::Vector{Int}
    rank::Vector{Int}
    position::Vector{Int}
    size_counts::Vector{Int}
    # Scratch for sorting canonical edge triples of multi-edge-color components.
    cert_codes::Vector{Int}
    cert_ec::Vector{Int}
    cert_mult::Vector{Int}
    cert_idx::Vector{Int}
    # Reusable hash table for deduplicating component certificates without allocating.
    cert_ht_head::Vector{Int}
    cert_ht_next::Vector{Int}
    cert_ht_hash::Vector{UInt64}
    cert_ht_used::Vector{Int}
end

function ComponentScratch()
    return ComponentScratch((Int[] for _ in 1:19)..., Int[], Int[], UInt64[], Int[])
end

function certificate_hash_table_reset!(cs::ComponentScratch, count::Int)::UInt64
    ht_size = 1 << (64 - leading_zeros(max(2 * count - 1, 15)))
    head = cs.cert_ht_head
    if length(head) < ht_size
        resize!(head, ht_size)
        fill!(head, 0)
    else
        @inbounds for slot in cs.cert_ht_used
            head[slot] = 0
        end
    end
    empty!(cs.cert_ht_used)
    length(cs.cert_ht_next) < count && resize!(cs.cert_ht_next, count)
    length(cs.cert_ht_hash) < count && resize!(cs.cert_ht_hash, count)
    return UInt64(length(head) - 1)
end

function certificate_hash_table_insert_new!(
    cs::ComponentScratch, c::Int, h::UInt64, mask::UInt64
)::Bool
    slot = Int(h & mask) + 1
    head = @inbounds cs.cert_ht_head[slot]
    c0 = head
    @inbounds while !iszero(c0)
        if cs.cert_ht_hash[c0] == h && certificate_equal_sized(cs, c0, c)
            return false
        end
        c0 = cs.cert_ht_next[c0]
    end
    iszero(head) && push!(cs.cert_ht_used, slot)
    @inbounds begin
        cs.cert_ht_next[c] = head
        cs.cert_ht_head[slot] = c
        cs.cert_ht_hash[c] = h
    end
    return true
end

# Scratch for zero-allocation 128-bit canonical hashing and 5-stage isomorphism testing.

# --- Disconnected graphs ---

# Groups `items` by the component `key(item)` into `flat`, with the items of component `c`
# at `flat[offsets[c]:(offsets[c + 1] - 1)]` in increasing order.
function group_by_component!(offsets, flat, items, key::F, count::Int) where {F}
    resize!(offsets, count + 1)
    fill!(offsets, 0)
    @inbounds for item in items
        offsets[key(item) + 1] += 1
    end
    @inbounds offsets[1] = 1
    @inbounds for c in 1:count
        offsets[c + 1] += offsets[c]
    end
    resize!(flat, length(items))
    @inbounds for item in items
        c = key(item)
        p = offsets[c]
        flat[p] = item
        offsets[c] = p + 1
    end
    @inbounds for c in count:-1:1
        offsets[c + 1] = offsets[c]
    end
    @inbounds offsets[1] = 1
    return nothing
end

struct ColorPositionLess
    colors::Vector{Int}
    position::Vector{Int}
end

@inline function (lt::ColorPositionLess)(a::Int, b::Int)::Bool
    @inbounds begin
        ca, cb = lt.colors[a], lt.colors[b]
        return ca != cb ? ca < cb : lt.position[a] < lt.position[b]
    end
end

struct CertificateEdgeLess
    codes::Vector{Int}
    ec::Vector{Int}
end

@inline function (lt::CertificateEdgeLess)(a::Int, b::Int)::Bool
    @inbounds begin
        ca, cb = lt.codes[a], lt.codes[b]
        return ca != cb ? ca < cb : lt.ec[a] < lt.ec[b]
    end
end

struct CertificateOrderLess
    cs::ComponentScratch
end

@inline (lt::CertificateOrderLess)(a::Int, b::Int)::Bool =
    certificate_less_sized(lt.cs, a, b)

function certificate_range(cs::ComponentScratch, c::Int)
    return cs.certificate_offsets[c]:(cs.certificate_offsets[c + 1] - 1)
end

function certificate_less_sized(cs::ComponentScratch, a::Int, b::Int)::Bool
    ra, rb = certificate_range(cs, a), certificate_range(cs, b)
    sa = @inbounds cs.certificates[first(ra)]
    sb = @inbounds cs.certificates[first(rb)]
    sa == sb || return sa < sb
    length(ra) == length(rb) || return length(ra) < length(rb)
    @inbounds for (i, j) in zip(ra, rb)
        x, y = cs.certificates[i], cs.certificates[j]
        x == y || return x < y
    end
    return false
end

function certificate_equal_sized(cs::ComponentScratch, a::Int, b::Int)::Bool
    return !certificate_less_sized(cs, a, b) && !certificate_less_sized(cs, b, a)
end

@inline function uniform_edge_colors(g::ColoredMultigraph)::Bool
    ec = g.edge_colors
    m = length(ec)
    m <= 1 && return true
    first_c = @inbounds ec[1]
    acc = 0
    @inbounds @simd for i in 2:m
        acc |= ec[i] ⊻ first_c
    end
    return iszero(acc)
end

function weak_components_multigraph!(cs::ComponentScratch, g::ColoredMultigraph)::Int
    n = length(g.colors)
    n <= 1 && return n
    parent = cs.parent
    resize!(parent, n)
    @inbounds for v in 1:n
        parent[v] = v
    end
    unions = 0
    offsets = g.offsets
    targets = g.targets
    @inbounds for u in 1:n
        lo = offsets[u]
        hi = offsets[u + 1] - 1
        lo > hi && continue
        a = find_root(parent, u)
        for idx in lo:hi
            v = targets[idx]
            pv = parent[v]
            pv == a && continue
            if pv == v && a < v
                parent[v] = a
                (unions += 1) == n - 1 && return 1
                continue
            end
            b = find_root(parent, pv)
            a == b && continue
            if a < b
                parent[b] = a
            else
                parent[a] = b
                a = b
            end
            (unions += 1) == n - 1 && return 1
        end
    end
    count = 0
    component = cs.component
    resize!(component, n)
    # Every union sets `parent[larger] = smaller`, so `parent[v] <= v` holds for all `v`.
    # Scanning `1:n` in order therefore labels every component in one lookup with no traversal.
    @inbounds for v in 1:n
        p = parent[v]
        component[v] = p == v ? (count += 1) : component[p]
    end
    return count
end

# Checks whether component `c` has uniform edge colors and all unit multiplicities, and
# returns `(is_simple_uniform, edge_entry_count)`.
function component_is_simple_uniform(
    g::ColoredMultigraph, verts::Vector{Int}, first_v::Int, sz::Int
)::Tuple{Bool,Int}
    offsets = g.offsets
    ec = g.edge_colors
    mults = g.multiplicities
    have_ec = false
    first_c = 0
    simple_uniform = true
    edge_count = 0
    @inbounds for i in 1:sz
        u = verts[first_v + i - 1]
        lo = offsets[u]
        hi = offsets[u + 1] - 1
        edge_count += hi - lo + 1
        simple_uniform || continue
        for idx in lo:hi
            if mults[idx] != 1
                simple_uniform = false
                break
            end
            c = ec[idx]
            if !have_ec
                first_c = c
                have_ec = true
            elseif c != first_c
                simple_uniform = false
                break
            end
        end
    end
    return (simple_uniform, edge_count)
end

@noinline function components_finalize_order_and_permutation!(
    cs::ComponentScratch,
    aut::AutomorphismScratch,
    gcolors::Vector{Int},
    n::Int,
    count::Int,
    compute_canon::Bool,
    compute_aut::Bool,
)::Int
    @inbounds cs.certificate_offsets[count + 1] = length(cs.certificates) + 1
    resize!(cs.order, count)
    @inbounds for c in 1:count
        cs.order[c] = c
    end
    heapsort_range!(cs.order, 1, count, CertificateOrderLess(cs))

    if compute_aut
        ord = cs.order
        voff = cs.vertex_offsets
        canon = cs.canonical
        i1 = 1
        @inbounds while i1 <= count
            c1 = ord[i1]
            i2 = i1
            while i2 < count && certificate_equal_sized(cs, ord[i2], ord[i2 + 1])
                i2 += 1
            end
            m = i2 - i1 + 1
            if m >= 2
                for k in 2:m
                    push!(cs.factors, k)
                end
                sz = voff[c1 + 1] - voff[c1]
                c2 = ord[i1 + 1]
                off1 = voff[c1]
                off2 = voff[c2]
                if sz == 1
                    automorphism_push_transposition!(aut, canon[off1], canon[off2])
                else
                    need = 2 * sz
                    if length(aut.tmp_dom) < need
                        resize!(aut.tmp_dom, need)
                        resize!(aut.tmp_img, need)
                    end
                    pos = 0
                    for r in 0:(sz - 1)
                        a = Int32(canon[off1 + r])
                        b = Int32(canon[off2 + r])
                        pos += 1
                        aut.tmp_dom[pos] = a
                        aut.tmp_img[pos] = b
                        pos += 1
                        aut.tmp_dom[pos] = b
                        aut.tmp_img[pos] = a
                    end
                    automorphism_push_unsorted_generator!(aut, need)
                end
                if m >= 3
                    need_c = m * sz
                    if length(aut.tmp_dom) < need_c
                        resize!(aut.tmp_dom, need_c)
                        resize!(aut.tmp_img, need_c)
                    end
                    pos = 0
                    for j in 0:(m - 1)
                        ca = ord[i1 + j]
                        cb = ord[i1 + (j + 1 == m ? 0 : j + 1)]
                        oa = voff[ca]
                        ob = voff[cb]
                        for r in 0:(sz - 1)
                            pos += 1
                            aut.tmp_dom[pos] = Int32(canon[oa + r])
                            aut.tmp_img[pos] = Int32(canon[ob + r])
                        end
                    end
                    automorphism_push_unsorted_generator!(aut, need_c)
                end
            end
            i1 = i2 + 1
        end
    else
        run = 1
        for i in 2:count
            run = certificate_equal_sized(cs, cs.order[i - 1], cs.order[i]) ? run + 1 : 1
            run > 1 && push!(cs.factors, run)
        end
    end

    order = 1
    for factor in cs.factors
        order, overflowed = Base.mul_with_overflow(order, factor)
        overflowed && (order=0; break)
    end

    if compute_aut
        if iszero(order)
            @inbounds for f in cs.factors
                f > 1 && push!(aut.factors, f)
            end
        end
        automorphism_compute_orbits!(aut, n)
    end

    if compute_canon
        resize!(cs.permutation, n)
        resize!(cs.rank, n)
        uniform_colors = true
        first_c = @inbounds gcolors[1]
        @inbounds for v in 2:n
            if gcolors[v] != first_c
                uniform_colors = false
                break
            end
        end
        if uniform_colors
            k = 0
            @inbounds for c in cs.order
                for i in cs.vertex_offsets[c]:(cs.vertex_offsets[c + 1] - 1)
                    k += 1
                    v = cs.canonical[i]
                    cs.permutation[k] = v
                    cs.rank[v] = k
                end
            end
        else
            resize!(cs.position, n)
            k = 0
            @inbounds for c in cs.order
                for i in cs.vertex_offsets[c]:(cs.vertex_offsets[c + 1] - 1)
                    k += 1
                    v = cs.canonical[i]
                    cs.permutation[k] = v
                    cs.position[v] = k
                end
            end
            heapsort_range!(cs.permutation, 1, n, ColorPositionLess(gcolors, cs.position))
            @inbounds for i in 1:n
                cs.rank[cs.permutation[i]] = i
            end
        end
    end
    return order
end

@noinline function components_emit_certificate_and_automorphisms!(
    structural::StructuralScratch,
    aut::AutomorphismScratch,
    general::DirectedCanonicalizationWorkspace,
    cs::ComponentScratch,
    gcolors::Vector{Int},
    offsets::Vector{Int},
    targets::Vector{Int},
    g_ec::Vector{Int},
    mults::Vector{Int},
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
    directed::Bool,
)::Nothing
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
                            (!directed && u != v) && push!(certificates, code2)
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
                        code = if directed || cu <= cv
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

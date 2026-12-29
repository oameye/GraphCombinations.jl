# --- Compiled subgraph embedding patterns and reusable search workspaces ---

"""
    EmbeddingPattern(pattern::ColoredMultigraph{D}; induced=true, labeled=false)

Precompile `pattern` once for repeated subgraph matching against many host graphs.

Precomputes the pattern CSR adjacency, RI matching order, back-edge tables, and (when
`labeled=false`) Grochow-Kellis BSGS symmetry-breaking constraints so repeated calls to
[`has_embedding`](@ref), [`find_embedding`](@ref), [`count_embeddings`](@ref), and
[`foreach_embedding`](@ref) (or their mutating `!` counterparts with an
[`EmbeddingWorkspace`](@ref)) skip all per-pattern setup. An `EmbeddingPattern` is immutable
and safe to share across threads.

# Examples

```jldoctest
julia> pat = EmbeddingPattern(ColoredGraph(3, [1 => 2, 2 => 3, 3 => 1]));

julia> ws = EmbeddingWorkspace();

julia> k4 = ColoredGraph(4, [i => j for i in 1:4 for j in (i + 1):4]);

julia> has_embedding!(ws, pat, k4), count_embeddings!(ws, pat, k4)
(true, 4)
```

See also [`EmbeddingWorkspace`](@ref), [`has_embedding!`](@ref), [`find_embedding!`](@ref),
[`count_embeddings!`](@ref), [`foreach_embedding!`](@ref).
"""
struct EmbeddingPattern{D}
    pattern::ColoredMultigraph{D}
    induced::Bool
    labeled::Bool
    pat_csr::EmbeddingGraphCSR
    uniform_colors::Bool
    unit_multiplicities::Bool
    out_col_tbl::Vector{Dict{Int,Int}}
    in_col_tbl::Vector{Dict{Int,Int}}
    order::Vector{Int}
    sym::SymmetryConstraints
    step_colors::Vector{Int}
    step_out_deg::Vector{Int}
    step_in_deg::Vector{Int}
    step_has_loop::BitVector
    back::BackEdgeTables
end

function EmbeddingPattern(
    pattern::ColoredMultigraph{D}; induced::Bool=true, labeled::Bool=false
)::EmbeddingPattern{D} where {D}
    k = num_vertices(pattern)
    pat_csr = build_embedding_csr(pattern)
    uniform_colors = uniform_edge_colors(pattern)
    unit_mults = all_unit_multiplicities(pattern.multiplicities)
    has_edges = !isempty(pattern.edge_colors)

    out_col_tbl = (k > 1 && has_edges) ? build_out_color_table(pat_csr) : Dict{Int,Int}[]
    in_col_tbl = (k > 1 && has_edges && D) ? build_in_color_table(pat_csr) : Dict{Int,Int}[]

    order, pos = if k <= 1
        (collect(1:k), collect(1:k))
    else
        ri_matching_order(pat_csr, Val(D), ones(Int, k))
    end
    sym = if !labeled && k > 1
        compute_symmetry_constraints(pattern, order, pos)
    else
        trivial_symmetry_constraints(k)
    end

    step_colors = Vector{Int}(undef, k)
    step_out_deg = Vector{Int}(undef, k)
    step_in_deg = Vector{Int}(undef, k)
    step_has_loop = falses(k)
    @inbounds for step in 1:k
        u = order[step]
        step_colors[step] = pat_csr.colors[u]
        step_out_deg[step] = pat_csr.out_deg_distinct[u]
        step_in_deg[step] = D ? pat_csr.in_deg_distinct[u] : 0
        step_has_loop[step] = pat_csr.loop_offsets[u] < pat_csr.loop_offsets[u + 1]
    end

    back = if induced
        build_back_edge_tables(pat_csr, order, Val(D), Val(true), Val(true))
    else
        build_back_edge_tables(pat_csr, order, Val(D), Val(false), Val(true))
    end

    return EmbeddingPattern{D}(
        pattern,
        induced,
        labeled,
        pat_csr,
        uniform_colors,
        unit_mults,
        out_col_tbl,
        in_col_tbl,
        order,
        sym,
        step_colors,
        step_out_deg,
        step_in_deg,
        step_has_loop,
        back,
    )
end

function Base.show(io::IO, pat::EmbeddingPattern{D}) where {D}
    kind = pat.induced ? "induced" : "monomorphic"
    mode = pat.labeled ? "labeled" : "unlabeled"
    return print(io, "EmbeddingPattern(", pat.pattern, "; ", kind, ", ", mode, ")")
end

struct BitsetScratch{U<:Unsigned}
    out_adj::Vector{U}
    in_adj::Vector{U}
    domain_mask::Vector{U}
end

BitsetScratch{U}() where {U<:Unsigned} = BitsetScratch{U}(U[], U[], U[])

"""
    EmbeddingWorkspace()

Reusable scratch storage for hot-loop subgraph embedding queries with
[`EmbeddingPattern`](@ref).

Pass a task-owned `EmbeddingWorkspace` to [`has_embedding!`](@ref),
[`find_embedding!`](@ref), [`count_embeddings!`](@ref), or [`foreach_embedding!`](@ref).
For simple single-edge-color hosts up to 128 vertices, repeated calls after warmup allocate
zero bytes for `has_embedding!`, `find_embedding!`, and `foreach_embedding!` (and only the
returned `BigInt` for `count_embeddings!`). Do not share one `EmbeddingWorkspace`
concurrently across tasks.

See also [`EmbeddingPattern`](@ref), [`has_embedding!`](@ref), [`find_embedding!`](@ref),
[`count_embeddings!`](@ref), [`foreach_embedding!`](@ref).
"""
mutable struct EmbeddingWorkspace
    state::EmbeddingSearchState
    bitset64::BitsetScratch{UInt64}
    bitset128::BitsetScratch{UInt128}
    matched_host::Vector{Int}
    callback_mapping::Vector{Int}
end

function EmbeddingWorkspace()
    return EmbeddingWorkspace(
        EmbeddingSearchState(0, typemax(UInt64)),
        BitsetScratch{UInt64}(),
        BitsetScratch{UInt128}(),
        Int[],
        Int[],
    )
end

# --- Zero-allocation bitset path for simple single-edge-color hosts (n_host <= 128) ---

function run_prepared_bitset!(
    sink::S,
    ws::EmbeddingWorkspace,
    pat::EmbeddingPattern{D},
    host::ColoredMultigraph{D},
    buf::BitsetScratch{U},
    ::Val{Induced},
    unlimited::Bool,
    has_timeout::Bool,
)::Nothing where {S,D,U<:Unsigned,Induced}
    k = num_vertices(pat.pattern)
    n_host = num_vertices(host)

    out_adj = buf.out_adj
    in_adj = buf.in_adj
    domain_mask = buf.domain_mask
    length(out_adj) < n_host && resize!(out_adj, n_host)
    D && length(in_adj) < n_host && resize!(in_adj, n_host)
    length(domain_mask) < k && resize!(domain_mask, k)
    length(ws.matched_host) < k && resize!(ws.matched_host, k)

    @inbounds for u in 1:n_host
        out_adj[u] = U(0)
        D && (in_adj[u] = U(0))
    end

    loop_mask = U(0)
    goff = host.offsets
    gtgt = host.targets
    @inbounds for u in 1:n_host
        u_bit = U(1) << (u - 1)
        for idx in goff[u]:(goff[u + 1] - 1)
            v = gtgt[idx]
            if u == v
                loop_mask |= u_bit
            else
                v_bit = U(1) << (v - 1)
                out_adj[u] |= v_bit
                if D
                    in_adj[v] |= u_bit
                else
                    out_adj[v] |= u_bit
                end
            end
        end
    end

    hcolors = host.colors
    step_colors = pat.step_colors
    step_out_deg = pat.step_out_deg
    step_in_deg = pat.step_in_deg
    step_has_loop = pat.step_has_loop
    ub_margin = pat.sym.ub_margin
    union_mask = U(0)

    @inbounds for step in 1:k
        max_h = n_host - ub_margin[step]
        max_h <= 0 && return nothing
        ploop = step_has_loop[step]
        ploop && iszero(loop_mask) && return nothing
        pc = step_colors[step]
        po = step_out_deg[step]
        pi = D ? step_in_deg[step] : 0
        mask = U(0)
        for h in 1:max_h
            hcolors[h] == pc || continue
            count_ones(out_adj[h]) >= po || continue
            D && count_ones(in_adj[h]) < pi && continue
            mask |= U(1) << (h - 1)
        end
        if ploop
            mask &= loop_mask
        elseif Induced
            mask &= ~loop_mask
        end
        iszero(mask) && return nothing
        domain_mask[step] = mask
        union_mask |= mask
    end
    count_ones(union_mask) < k && return nothing

    plan = BitsetPlan{U}(
        k,
        n_host,
        pat.order,
        out_adj,
        in_adj,
        domain_mask,
        pat.sym.lb_offsets,
        pat.sym.lb_sources,
        pat.back,
    )
    dispatch_bitset_dfs!(
        sink, ws.state, plan, ws.matched_host, Val(D), Val(Induced), unlimited, has_timeout
    )
    return nothing
end

# --- General CSR path reusing precompiled pattern structures ---

function run_prepared_general!(
    sink::S,
    ws::EmbeddingWorkspace,
    pat::EmbeddingPattern{D},
    host::ColoredMultigraph{D},
    host_uniform::Bool,
    ::Val{Induced},
    unlimited::Bool,
    has_timeout::Bool,
)::Nothing where {S,D,Induced}
    pat_csr = pat.pat_csr
    k = pat_csr.n
    n_host = num_vertices(host)
    host_csr = build_embedding_csr(host)

    if k == 1
        mh1 = ws.matched_host
        length(mh1) < 1 && resize!(mh1, 1)
        @inbounds mh1[1] = 0
        for h in 1:n_host
            has_timeout && check_timeout!(ws.state, Val(true)) && break
            vertex_compatible(DefaultVertexRelation(), pat_csr, host_csr, 1, h) || continue
            loop_compatible(DefaultEdgeRelation(), pat_csr, host_csr, 1, h, Val(Induced)) ||
                continue
            if unlimited
                record_leaf_single!(sink, ws.state, pat.order, mh1, h, Val(true))
            else
                record_leaf_single!(sink, ws.state, pat.order, mh1, h, Val(false))
            end
            ws.state.stopped && break
        end
        return nothing
    end

    need_color_tables =
        !isempty(pat.pattern.edge_colors) && !(pat.uniform_colors && host_uniform)
    h_out_col_tbl = need_color_tables ? build_out_color_table(host_csr) : Dict{Int,Int}[]
    h_in_col_tbl =
        (need_color_tables && D) ? build_in_color_table(host_csr) : Dict{Int,Int}[]

    domain_lists = Vector{Vector{Int}}(undef, k)
    in_domain = falses(n_host, k)
    max_host = Vector{Int}(undef, k)

    for step in 1:k
        u = pat.order[step]
        mh = n_host - pat.sym.ub_margin[step]
        max_host[step] = mh
        mh <= 0 && return nothing
        p_odeg = pat_csr.out_deg_distinct[u]
        p_omult = pat_csr.out_mult_sum[u]
        p_ideg = D ? pat_csr.in_deg_distinct[u] : 0
        p_imult = D ? pat_csr.in_mult_sum[u] : 0
        dom = Int[]
        for h in 1:mh
            vertex_compatible(DefaultVertexRelation(), pat_csr, host_csr, u, h) || continue
            host_csr.out_deg_distinct[h] >= p_odeg || continue
            host_csr.out_mult_sum[h] >= p_omult || continue
            if D
                host_csr.in_deg_distinct[h] >= p_ideg || continue
                host_csr.in_mult_sum[h] >= p_imult || continue
            end
            loop_compatible(DefaultEdgeRelation(), pat_csr, host_csr, u, h, Val(Induced)) ||
                continue
            if need_color_tables
                color_multiplicity_compatible(h_out_col_tbl[h], pat.out_col_tbl[u]) ||
                    continue
                if D
                    color_multiplicity_compatible(h_in_col_tbl[h], pat.in_col_tbl[u]) ||
                        continue
                end
            end
            push!(dom, h)
            in_domain[h, step] = true
        end
        isempty(dom) && return nothing
        domain_lists[step] = dom
    end
    domains_cover_at_least_k(domain_lists, k, n_host) || return nothing

    plan = GeneralPlan{DefaultEdgeRelation}(
        k,
        pat.order,
        pat_csr,
        host_csr,
        DefaultEdgeRelation(),
        domain_lists,
        in_domain,
        max_host,
        pat.sym.lb_offsets,
        pat.sym.lb_sources,
        pat.back,
    )
    length(ws.matched_host) < k && resize!(ws.matched_host, k)
    used = fill(false, n_host)
    dispatch_general_dfs!(
        sink,
        ws.state,
        plan,
        ws.matched_host,
        used,
        Val(D),
        Val(Induced),
        unlimited,
        has_timeout,
    )
    return nothing
end

# --- Unified prepared search driver ---

function dispatch_prepared_search!(
    sink::S,
    ws::EmbeddingWorkspace,
    pat::EmbeddingPattern{D},
    host::ColoredMultigraph{D},
    host_uniform::Bool,
    use_bitset::Bool,
    ::Val{Induced},
    unlimited::Bool,
    has_timeout::Bool,
)::Nothing where {S,D,Induced}
    if use_bitset
        if num_vertices(host) <= 64
            run_prepared_bitset!(
                sink, ws, pat, host, ws.bitset64, Val(Induced), unlimited, has_timeout
            )
        else
            run_prepared_bitset!(
                sink, ws, pat, host, ws.bitset128, Val(Induced), unlimited, has_timeout
            )
        end
        return nothing
    end
    run_prepared_general!(
        sink, ws, pat, host, host_uniform, Val(Induced), unlimited, has_timeout
    )
    return nothing
end

function run_prepared_embeddings!(
    sink::S,
    ws::EmbeddingWorkspace,
    pat::EmbeddingPattern{D},
    host::ColoredMultigraph{D},
    max_matches::Int,
    timeout::Real,
)::EmbeddingSearchState where {S,D}
    max_matches >= 0 || throw(ArgumentError("max_matches must be non-negative."))
    deadline_ns, has_timeout = compute_deadline_ns(timeout)
    state = ws.state
    reset_search_state!(state, max_matches, deadline_ns)
    state.stopped && return state

    k = num_vertices(pat.pattern)
    n_host = num_vertices(host)
    if k == 0
        record_empty_pattern!(sink, state)
        return state
    end

    k > n_host && return state
    num_edges(pat.pattern) > num_edges(host) && return state

    host_uniform = pat.uniform_colors && uniform_edge_colors(host)
    if host_uniform && !isempty(pat.pattern.edge_colors) && !isempty(host.edge_colors)
        if @inbounds(pat.pattern.edge_colors[1]) != @inbounds(host.edge_colors[1])
            return state
        end
    end

    use_bitset =
        n_host <= 128 &&
        host_uniform &&
        pat.unit_multiplicities &&
        all_unit_multiplicities(host.multiplicities)

    unlimited = (max_matches == typemax(Int))
    if pat.induced
        dispatch_prepared_search!(
            sink, ws, pat, host, host_uniform, use_bitset, Val(true), unlimited, has_timeout
        )
    else
        dispatch_prepared_search!(
            sink,
            ws,
            pat,
            host,
            host_uniform,
            use_bitset,
            Val(false),
            unlimited,
            has_timeout,
        )
    end
    return state
end

# --- Public verbs for EmbeddingPattern and EmbeddingWorkspace ---

"""
    has_embedding!(ws::EmbeddingWorkspace, pat::EmbeddingPattern{D}, host::ColoredMultigraph{D}; timeout=Inf) -> Bool

Test whether the precompiled [`EmbeddingPattern`](@ref) `pat` embeds into `host`, reusing
`ws` for scratch buffers.

For simple single-edge-color hosts with at most 128 vertices, repeated calls after warmup
allocate zero bytes.

See also [`has_embedding`](@ref), [`EmbeddingPattern`](@ref), [`EmbeddingWorkspace`](@ref).
"""
function has_embedding!(
    ws::EmbeddingWorkspace,
    pat::EmbeddingPattern{D},
    host::ColoredMultigraph{D};
    timeout::Real=Inf,
)::Bool where {D}
    state = run_prepared_embeddings!(DecisionSink(), ws, pat, host, 1, timeout)
    return state.matches_found > 0
end

function has_embedding(
    pat::EmbeddingPattern{D}, host::ColoredMultigraph{D}; timeout::Real=Inf
)::Bool where {D}
    return has_embedding!(EmbeddingWorkspace(), pat, host; timeout)
end

"""
    find_embedding!(out::Vector{Int}, ws::EmbeddingWorkspace, pat::EmbeddingPattern{D}, host::ColoredMultigraph{D}; timeout=Inf) -> Bool

Find one embedding of the precompiled [`EmbeddingPattern`](@ref) `pat` into `host`, writing
the vertex mapping into `out` and returning `true` on success (or leaving `out` unchanged
and returning `false` if none exists).

After warmup with `length(out) == num_vertices(pat.pattern)`, repeated calls on simple
single-edge-color hosts up to 128 vertices allocate zero bytes.

See also [`find_embedding`](@ref), [`EmbeddingPattern`](@ref), [`EmbeddingWorkspace`](@ref).
"""
function find_embedding!(
    out::Vector{Int},
    ws::EmbeddingWorkspace,
    pat::EmbeddingPattern{D},
    host::ColoredMultigraph{D};
    timeout::Real=Inf,
)::Bool where {D}
    state = run_prepared_embeddings!(FirstMatchSink(out), ws, pat, host, 1, timeout)
    return state.matches_found > 0
end

function find_embedding(
    pat::EmbeddingPattern{D}, host::ColoredMultigraph{D}; timeout::Real=Inf
)::Tuple{Bool,Vector{Int}} where {D}
    out = Int[]
    ok = find_embedding!(out, EmbeddingWorkspace(), pat, host; timeout)
    return (ok, out)
end

"""
    count_embeddings!(ws::EmbeddingWorkspace, pat::EmbeddingPattern{D}, host::ColoredMultigraph{D}; max_matches=typemax(Int), timeout=Inf) -> BigInt

Count embeddings of the precompiled [`EmbeddingPattern`](@ref) `pat` into `host`, reusing
`ws` for scratch buffers.

Respects the `induced` and `labeled` flags set when constructing `pat`.

See also [`count_embeddings`](@ref), [`EmbeddingPattern`](@ref), [`EmbeddingWorkspace`](@ref).
"""
function count_embeddings!(
    ws::EmbeddingWorkspace,
    pat::EmbeddingPattern{D},
    host::ColoredMultigraph{D};
    max_matches::Int=typemax(Int),
    timeout::Real=Inf,
)::BigInt where {D}
    state = run_prepared_embeddings!(CountSink(), ws, pat, host, max_matches, timeout)
    return counter_value(state.count)
end

function count_embeddings(
    pat::EmbeddingPattern{D},
    host::ColoredMultigraph{D};
    max_matches::Int=typemax(Int),
    timeout::Real=Inf,
)::BigInt where {D}
    return count_embeddings!(EmbeddingWorkspace(), pat, host; max_matches, timeout)
end

"""
    foreach_embedding!(ws::EmbeddingWorkspace, f, pat::EmbeddingPattern{D}, host::ColoredMultigraph{D}; max_matches=typemax(Int), timeout=Inf) -> Nothing

Stream embeddings of the precompiled [`EmbeddingPattern`](@ref) `pat` into `host`, calling
`f(mapping)` for each match while reusing `ws` for scratch buffers and `mapping`.

Copy `mapping` inside `f` if you retain it. Respects the `induced` and `labeled` flags set
when constructing `pat`.

See also [`foreach_embedding`](@ref), [`EmbeddingPattern`](@ref), [`EmbeddingWorkspace`](@ref).
"""
function foreach_embedding!(
    ws::EmbeddingWorkspace,
    f::F,
    pat::EmbeddingPattern{D},
    host::ColoredMultigraph{D};
    max_matches::Int=typemax(Int),
    timeout::Real=Inf,
)::Nothing where {F,D}
    k = num_vertices(pat.pattern)
    length(ws.callback_mapping) != k && resize!(ws.callback_mapping, k)
    run_prepared_embeddings!(
        CallbackSink(f, ws.callback_mapping), ws, pat, host, max_matches, timeout
    )
    return nothing
end

function foreach_embedding(
    f::F,
    pat::EmbeddingPattern{D},
    host::ColoredMultigraph{D};
    max_matches::Int=typemax(Int),
    timeout::Real=Inf,
)::Nothing where {F,D}
    return foreach_embedding!(EmbeddingWorkspace(), f, pat, host; max_matches, timeout)
end

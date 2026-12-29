# --- Two-Tier Lazy CanonicalCache{D,V} ---

const WL1_ROUNDS = 3

@inline function wl1_accumulate!(
    wl_sum::Vector{UInt64},
    wl_xor::Vector{UInt64},
    wl_deg::Vector{Int},
    u::Int,
    msg::UInt64,
    xor_salt::UInt64,
)::Nothing
    @inbounds begin
        wl_sum[u] += msg
        wl_xor[u] ⊻= splitmix64(msg ⊻ xor_salt)
        wl_deg[u] += 1
    end
    return nothing
end

function wl1_signature_hash!(
    wl_cur::Vector{UInt64},
    wl_nxt::Vector{UInt64},
    wl_sum::Vector{UInt64},
    wl_xor::Vector{UInt64},
    wl_deg::Vector{Int},
    g::ColoredMultigraph{D},
)::UInt64 where {D}
    n = num_vertices(g)
    if n == 0
        return D ? UInt64(0x6a09e667f3bcc909) : UInt64(0x243f6a8885a308d3)
    end
    length(wl_cur) < n && resize!(wl_cur, n)
    length(wl_nxt) < n && resize!(wl_nxt, n)
    length(wl_sum) < n && resize!(wl_sum, n)
    length(wl_xor) < n && resize!(wl_xor, n)
    length(wl_deg) < n && resize!(wl_deg, n)

    gcolors = g.colors
    @inbounds for v in 1:n
        wl_cur[v] = splitmix64(
            reinterpret(UInt64, Int64(gcolors[v])) ⊻ UInt64(0x9e3779b97f4a7c15)
        )
    end

    offsets = g.offsets
    targets = g.targets
    ecolors = g.edge_colors
    mults = g.multiplicities
    @inbounds for _ in 1:WL1_ROUNDS
        for v in 1:n
            wl_sum[v] = UInt64(0)
            wl_xor[v] = UInt64(0)
            wl_deg[v] = 0
        end
        for u in 1:n
            hu = wl_cur[u]
            for idx in offsets[u]:(offsets[u + 1] - 1)
                v = targets[idx]
                ec_tag = splitmix64(
                    reinterpret(UInt64, Int64(ecolors[idx])) ⊻ UInt64(0x517cc1b727220a95)
                )
                m_tag = splitmix64(UInt64(mults[idx]) ⊻ UInt64(0x94d049bb133111eb))
                etag = splitmix64(ec_tag ⊻ m_tag)
                if u == v
                    msg = splitmix64(hu ⊻ etag ⊻ UInt64(0xd1b54a32d192ed03))
                    wl1_accumulate!(
                        wl_sum, wl_xor, wl_deg, u, msg, UInt64(0x6c62272e07bb0142)
                    )
                elseif D
                    hv = wl_cur[v]
                    wl1_accumulate!(
                        wl_sum,
                        wl_xor,
                        wl_deg,
                        u,
                        splitmix64(hv ⊻ etag ⊻ UInt64(0xa0761d6478bd642f)),
                        UInt64(0xe7037ed1a0b428db),
                    )
                    wl1_accumulate!(
                        wl_sum,
                        wl_xor,
                        wl_deg,
                        v,
                        splitmix64(hu ⊻ etag ⊻ UInt64(0x8ebc6af09c88c6e3)),
                        UInt64(0x589965cc75374cc3),
                    )
                else
                    hv = wl_cur[v]
                    wl1_accumulate!(
                        wl_sum,
                        wl_xor,
                        wl_deg,
                        u,
                        splitmix64(hv ⊻ etag ⊻ UInt64(0xa0761d6478bd642f)),
                        UInt64(0xe7037ed1a0b428db),
                    )
                    wl1_accumulate!(
                        wl_sum,
                        wl_xor,
                        wl_deg,
                        v,
                        splitmix64(hu ⊻ etag ⊻ UInt64(0xa0761d6478bd642f)),
                        UInt64(0xe7037ed1a0b428db),
                    )
                end
            end
        end
        for v in 1:n
            wl_nxt[v] = splitmix64(
                wl_cur[v] ⊻ splitmix64(wl_sum[v]) ⊻
                splitmix64(wl_xor[v] + UInt64(wl_deg[v]) * UInt64(0x9e3779b97f4a7c15)),
            )
        end
        wl_cur, wl_nxt = wl_nxt, wl_cur
    end

    agg_sum = UInt64(0)
    agg_xor = UInt64(0)
    agg_mix = UInt64(0)
    @inbounds for v in 1:n
        hv = wl_cur[v]
        agg_sum += hv
        agg_xor ⊻= splitmix64(hv ⊻ UInt64(0x3c79ac492ba7b653))
        agg_mix += splitmix64(hv ⊻ UInt64(0x1c69b3f74ac4ae35))
    end
    meta =
        (UInt64(n) << 32) | UInt64(g.num_edges) ⊻
        (D ? UInt64(0x9e3779b97f4a7c15) : UInt64(0))
    return splitmix64(agg_sum ⊻ splitmix64(agg_xor) ⊻ splitmix64(agg_mix ⊻ meta))
end

function wl1_signature_hash(g::ColoredMultigraph{D})::UInt64 where {D}
    n = num_vertices(g)
    return wl1_signature_hash!(
        Vector{UInt64}(undef, n),
        Vector{UInt64}(undef, n),
        Vector{UInt64}(undef, n),
        Vector{UInt64}(undef, n),
        Vector{Int}(undef, n),
        g,
    )
end

struct CacheEntry{D,V}
    hash128::UInt128
    graph::ColoredMultigraph{D}
    val::V
end

mutable struct CacheBucket{D,V}
    promoted::Bool
    entries::Vector{CacheEntry{D,V}}
end

"""
    CanonicalCache{D,V}()
    CanonicalCache(::Type{ColoredMultigraph{D}}, ::Type{V})

Two-tier lazy isomorphism transposition table mapping [`ColoredMultigraph`](@ref)`{D}` keys (up
to isomorphism) to values of type `V`.

Tier 1 keys entries by a fast `O(n + m)` isomorphism-invariant 1-WL color-refinement signature.
On a new 1-WL hash miss, the raw graph is stored lazily without calling [`canonicalize!`](@ref).
Only when a second graph hits the same 1-WL hash bucket are stored occupants lazily promoted via
exact canonicalization to resolve isomorphism or 1-WL collisions (such as `Rook(4)` vs
`Shrikhande`).

Supports `haskey`, `getindex`, `setindex!`, `get`, `get!`, `length`, `empty!`, and
[`cache_stats`](@ref). A `CanonicalCache` owns a mutable [`CanonicalizationWorkspace`](@ref)
and scratch buffers, so it is not thread-safe and must be used from a single task at a time.

# Examples

```jldoctest
julia> cache = CanonicalCache(ColoredGraph, Int);

julia> g = ColoredGraph(4, [1 => 2, 2 => 3, 3 => 4, 4 => 1]);

julia> cache[g] = 42;

julia> cache[relabel(g, [3, 1, 4, 2])], length(cache)
(42, 1)
```

See also [`cache_stats`](@ref), [`CacheStats`](@ref), [`canonical_hash128`](@ref),
[`canonical_form`](@ref).
"""
mutable struct CanonicalCache{D,V}
    buckets::Dict{UInt64,CacheBucket{D,V}}
    empty_bucket::CacheBucket{D,V}
    ws::CanonicalizationWorkspace
    wl_cur::Vector{UInt64}
    wl_nxt::Vector{UInt64}
    wl_sum::Vector{UInt64}
    wl_xor::Vector{UInt64}
    wl_deg::Vector{Int}
    count::Int
    hits::Int
    misses::Int
    wl1_shortcuts::Int
    full_canon_calls::Int
end

function CanonicalCache{D,V}() where {D,V}
    D isa Bool || throw(
        ArgumentError("First type parameter D of CanonicalCache{D,V} must be a Bool.")
    )
    return CanonicalCache{D,V}(
        Dict{UInt64,CacheBucket{D,V}}(),
        CacheBucket{D,V}(false, CacheEntry{D,V}[]),
        CanonicalizationWorkspace(),
        UInt64[],
        UInt64[],
        UInt64[],
        UInt64[],
        Int[],
        0,
        0,
        0,
        0,
        0,
    )
end

function CanonicalCache(::Type{ColoredMultigraph{D}}, ::Type{V}) where {D,V}
    return CanonicalCache{D,V}()
end

function Base.show(io::IO, cache::CanonicalCache{D}) where {D}
    print(
        io,
        "CanonicalCache(",
        D ? "directed" : "undirected",
        ", length=",
        cache.count,
        ", hits=",
        cache.hits,
        ", misses=",
        cache.misses,
        ", wl1_shortcuts=",
        cache.wl1_shortcuts,
        ", full_canon_calls=",
        cache.full_canon_calls,
        ")",
    )
    return nothing
end

@inline function cache_wl1_hash!(
    cache::CanonicalCache{D,V}, g::ColoredMultigraph{D}
)::UInt64 where {D,V}
    return wl1_signature_hash!(
        cache.wl_cur, cache.wl_nxt, cache.wl_sum, cache.wl_xor, cache.wl_deg, g
    )
end

function canonical_matches_graph(
    g::ColoredMultigraph{D}, rank::AbstractVector{Int}, canon_g::ColoredMultigraph{D}
)::Bool where {D}
    n = num_vertices(g)
    num_vertices(canon_g) == n || return false
    g.num_edges == canon_g.num_edges || return false
    length(g.targets) == length(canon_g.targets) || return false
    gcolors = g.colors
    ccolors = canon_g.colors
    @inbounds for u in 1:n
        gcolors[u] == ccolors[rank[u]] || return false
    end
    goff = g.offsets
    gtgt = g.targets
    gec = g.edge_colors
    gmult = g.multiplicities
    cmult = canon_g.multiplicities
    @inbounds for u in 1:n
        ru = rank[u]
        for idx in goff[u]:(goff[u + 1] - 1)
            rv = rank[gtgt[idx]]
            a, b = (D || ru <= rv) ? (ru, rv) : (rv, ru)
            found = find_edge_entry_index(canon_g, a, b, gec[idx])
            (iszero(found) || cmult[found] != gmult[idx]) && return false
        end
    end
    return true
end

function promote_bucket!(
    cache::CanonicalCache{D,V}, bucket::CacheBucket{D,V}
)::Nothing where {D,V}
    bucket.promoted && return nothing
    entry = @inbounds bucket.entries[1]
    c = canonicalize!(cache.ws, entry.graph)
    cache.full_canon_calls += 1
    h0 = canonical_hash128!(cache.ws, entry.graph, c)
    canon0 = canonical_form(entry.graph, c)
    @inbounds bucket.entries[1] = CacheEntry{D,V}(h0, canon0, entry.val)
    bucket.promoted = true
    return nothing
end

function find_in_entries_by_rank(
    entries::Vector{CacheEntry{D,V}},
    h128::UInt128,
    g::ColoredMultigraph{D},
    rank::AbstractVector{Int},
)::Int where {D,V}
    @inbounds for idx in eachindex(entries)
        entry = entries[idx]
        if entry.hash128 == h128 && canonical_matches_graph(g, rank, entry.graph)
            return idx
        end
    end
    return 0
end

function find_in_entries_canonical(
    entries::Vector{CacheEntry{D,V}}, h128::UInt128, canon_g::ColoredMultigraph{D}
)::Int where {D,V}
    @inbounds for idx in eachindex(entries)
        entry = entries[idx]
        if entry.hash128 == h128 && entry.graph == canon_g
            return idx
        end
    end
    return 0
end

Base.length(cache::CanonicalCache)::Int = cache.count

function Base.empty!(cache::CanonicalCache{D,V})::CanonicalCache{D,V} where {D,V}
    empty!(cache.buckets)
    cache.count = 0
    cache.hits = 0
    cache.misses = 0
    cache.wl1_shortcuts = 0
    cache.full_canon_calls = 0
    return cache
end

"""
    CacheStats

Lookup and canonicalization statistics returned by [`cache_stats`](@ref).

Fields:
- `hits::Int`: number of cache hits.
- `misses::Int`: number of cache misses.
- `wl1_shortcuts::Int`: operations resolved by Tier-1 1-WL hashing without canonicalization.
- `full_canon_calls::Int`: total exact canonicalization calls performed by the cache.
"""
struct CacheStats
    hits::Int
    misses::Int
    wl1_shortcuts::Int
    full_canon_calls::Int
end

function Base.show(io::IO, s::CacheStats)
    print(
        io,
        "CacheStats(hits=",
        s.hits,
        ", misses=",
        s.misses,
        ", wl1_shortcuts=",
        s.wl1_shortcuts,
        ", full_canon_calls=",
        s.full_canon_calls,
        ")",
    )
    return nothing
end

"""
    cache_stats(cache::CanonicalCache) -> CacheStats

Return lookup and canonicalization statistics for `cache` as a [`CacheStats`](@ref).
"""
function cache_stats(cache::CanonicalCache)::CacheStats
    return CacheStats(cache.hits, cache.misses, cache.wl1_shortcuts, cache.full_canon_calls)
end

# Two-tier lookup returning `(sig, bucket, idx, h128, tier1_miss)`.
# `idx > 0` means hit at `bucket.entries[idx]`; `idx == 0` means miss (`tier1_miss == true` when
# no bucket exists for `sig`, otherwise `h128` is computed, `bucket` is promoted, and
# `result_canonical_view(cache.ws, num_vertices(g))` holds `g`'s canonicalization).
@inline function cache_lookup!(
    cache::CanonicalCache{D,V}, g::ColoredMultigraph{D}
)::Tuple{UInt64,CacheBucket{D,V},Int,UInt128,Bool} where {D,V}
    sig = cache_wl1_hash!(cache, g)
    empty_b = cache.empty_bucket
    bucket = get(cache.buckets, sig, empty_b)
    if bucket === empty_b
        cache.misses += 1
        cache.wl1_shortcuts += 1
        return sig, empty_b, 0, UInt128(0), true
    end
    if !bucket.promoted
        if (@inbounds bucket.entries[1].graph) == g
            cache.hits += 1
            cache.wl1_shortcuts += 1
            return sig, bucket, 1, UInt128(0), false
        end
        promote_bucket!(cache, bucket)
    end
    c = canonicalize!(cache.ws, g)
    cache.full_canon_calls += 1
    h128 = canonical_hash128!(cache.ws, g, c)
    idx = find_in_entries_by_rank(bucket.entries, h128, g, c.rank)
    if idx > 0
        cache.hits += 1
    else
        cache.misses += 1
    end
    return sig, bucket, idx, h128, false
end

function cache_upsert_raw!(
    cache::CanonicalCache{D,V},
    sig::UInt64,
    g::ColoredMultigraph{D},
    v_conv::V,
    count_shortcut::Bool,
)::Nothing where {D,V}
    empty_b = cache.empty_bucket
    bucket = get(cache.buckets, sig, empty_b)
    if bucket === empty_b
        cache.buckets[sig] = CacheBucket{D,V}(
            false, CacheEntry{D,V}[CacheEntry{D,V}(UInt128(0), g, v_conv)]
        )
        cache.count += 1
        count_shortcut && (cache.wl1_shortcuts += 1)
        return nothing
    end
    if !bucket.promoted
        if (@inbounds bucket.entries[1].graph) == g
            @inbounds bucket.entries[1] = CacheEntry{D,V}(UInt128(0), g, v_conv)
            count_shortcut && (cache.wl1_shortcuts += 1)
            return nothing
        end
        promote_bucket!(cache, bucket)
    end
    c = canonicalize!(cache.ws, g)
    cache.full_canon_calls += 1
    h128 = canonical_hash128!(cache.ws, g, c)
    idx = find_in_entries_by_rank(bucket.entries, h128, g, c.rank)
    if idx > 0
        existing = @inbounds bucket.entries[idx]
        @inbounds bucket.entries[idx] = CacheEntry{D,V}(h128, existing.graph, v_conv)
    else
        canon_g = canonical_form(g, c)
        push!(bucket.entries, CacheEntry{D,V}(h128, canon_g, v_conv))
        cache.count += 1
    end
    return nothing
end

function cache_upsert_canonical!(
    cache::CanonicalCache{D,V},
    sig::UInt64,
    canon_g::ColoredMultigraph{D},
    h128::UInt128,
    v_conv::V,
)::Nothing where {D,V}
    empty_b = cache.empty_bucket
    bucket = get(cache.buckets, sig, empty_b)
    if bucket === empty_b
        cache.buckets[sig] = CacheBucket{D,V}(
            true, CacheEntry{D,V}[CacheEntry{D,V}(h128, canon_g, v_conv)]
        )
        cache.count += 1
        return nothing
    end
    if !bucket.promoted
        promote_bucket!(cache, bucket)
    end
    idx = find_in_entries_canonical(bucket.entries, h128, canon_g)
    if idx > 0
        existing = @inbounds bucket.entries[idx]
        @inbounds bucket.entries[idx] = CacheEntry{D,V}(h128, existing.graph, v_conv)
    else
        push!(bucket.entries, CacheEntry{D,V}(h128, canon_g, v_conv))
        cache.count += 1
    end
    return nothing
end

function Base.haskey(cache::CanonicalCache{D,V}, g::ColoredMultigraph{D})::Bool where {D,V}
    _, _, idx, _, _ = cache_lookup!(cache, g)
    return idx > 0
end

function Base.getindex(cache::CanonicalCache{D,V}, g::ColoredMultigraph{D})::V where {D,V}
    _, bucket, idx, _, _ = cache_lookup!(cache, g)
    idx > 0 && return @inbounds bucket.entries[idx].val
    return throw(KeyError(g))
end

function Base.setindex!(
    cache::CanonicalCache{D,V}, val, g::ColoredMultigraph{D}
)::CanonicalCache{D,V} where {D,V}
    v_conv = convert(V, val)
    sig = cache_wl1_hash!(cache, g)
    cache_upsert_raw!(cache, sig, g, v_conv, true)
    return cache
end

function Base.get(cache::CanonicalCache{D,V}, g::ColoredMultigraph{D}, default) where {D,V}
    _, bucket, idx, _, _ = cache_lookup!(cache, g)
    idx > 0 && return @inbounds bucket.entries[idx].val
    return default
end

function Base.get(
    f::F, cache::CanonicalCache{D,V}, g::ColoredMultigraph{D}
) where {F<:Union{Function,Type},D,V}
    _, bucket, idx, _, _ = cache_lookup!(cache, g)
    idx > 0 && return @inbounds bucket.entries[idx].val
    return f()
end

function Base.get!(
    f::F, cache::CanonicalCache{D,V}, g::ColoredMultigraph{D}
)::V where {F<:Union{Function,Type},D,V}
    sig, bucket, idx, h128, tier1_miss = cache_lookup!(cache, g)
    idx > 0 && return @inbounds bucket.entries[idx].val
    if tier1_miss
        v_conv = convert(V, f())
        cache_upsert_raw!(cache, sig, g, v_conv, false)
        return v_conv
    end
    # Materialize canonical_form before calling `f()`, as `f()` may re-enter `cache`
    # and overwrite `cache.ws`.
    canon_g = canonical_form(g, result_canonical_view(cache.ws, num_vertices(g)))
    v_conv = convert(V, f())
    cache_upsert_canonical!(cache, sig, canon_g, h128, v_conv)
    return v_conv
end

function Base.get!(
    cache::CanonicalCache{D,V}, g::ColoredMultigraph{D}, default
)::V where {D,V}
    sig, bucket, idx, h128, tier1_miss = cache_lookup!(cache, g)
    idx > 0 && return @inbounds bucket.entries[idx].val
    v_conv = convert(V, default)
    if tier1_miss
        cache.buckets[sig] = CacheBucket{D,V}(
            false, CacheEntry{D,V}[CacheEntry{D,V}(UInt128(0), g, v_conv)]
        )
    else
        canon_g = canonical_form(g, result_canonical_view(cache.ws, num_vertices(g)))
        push!(bucket.entries, CacheEntry{D,V}(h128, canon_g, v_conv))
    end
    cache.count += 1
    return v_conv
end

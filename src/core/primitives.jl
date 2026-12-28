# --- Core zero-allocation primitives ---

@inline function splitmix64(x::UInt64)::UInt64
    z = x + 0x9e3779b97f4a7c15
    z = (z ⊻ (z >> 30)) * 0xbf58476d1ce4e5b9
    z = (z ⊻ (z >> 27)) * 0x94d049bb133111eb
    return z ⊻ (z >> 31)
end

@inline function find_root(parent::Vector{Int}, v::Int)::Int
    @inbounds while parent[v] != v
        p = parent[v]
        parent[v] = parent[p]
        v = p
    end
    return v
end

@inline function find_root_offset(parent::Vector{Int}, off::Int, v::Int)::Int
    r = v
    @inbounds while parent[off + r] != r
        r = parent[off + r]
    end
    @inbounds while parent[off + v] != r
        nxt = parent[off + v]
        parent[off + v] = r
        v = nxt
    end
    return r
end

@inline function union_min_root!(parent::Vector{Int}, a::Int, b::Int)::Nothing
    @inbounds parent[a] == parent[b] && return nothing
    ra = find_root(parent, a)
    rb = find_root(parent, b)
    @inbounds if ra < rb
        parent[rb] = ra
    elseif rb < ra
        parent[ra] = rb
    end
    return nothing
end

struct KeyVectorLess
    keys::Vector{Int}
end
@inline (lt::KeyVectorLess)(a::Int, b::Int)::Bool = @inbounds lt.keys[a] < lt.keys[b]

@inline function lexless_int_vectors(a::Vector{Int}, b::Vector{Int})::Bool
    @inbounds for i in eachindex(a, b)
        ai = a[i]
        bi = b[i]
        ai < bi && return true
        bi < ai && return false
    end
    return length(a) < length(b)
end

function next_permutation!(p::Vector{Int})::Bool
    length(p) < 2 && return false

    i = length(p) - 1
    while i >= 1 && p[i] >= p[i + 1]
        i -= 1
    end
    i == 0 && return false

    j = length(p)
    while p[j] <= p[i]
        j -= 1
    end
    p[i], p[j] = p[j], p[i]

    lo = i + 1
    hi = length(p)
    while lo < hi
        p[lo], p[hi] = p[hi], p[lo]
        lo += 1
        hi -= 1
    end
    return true
end

struct IdentityVertexMap end
@inline map_vertex(::IdentityVertexMap, v::Int)::Int = v
@inline local_vertex(::IdentityVertexMap, v::Int)::Int = v

struct ComponentVertexMap
    verts::Vector{Int}
    first_v::Int
    local_index::Vector{Int}
end
@inline map_vertex(m::ComponentVertexMap, v::Int)::Int =
    @inbounds m.verts[m.first_v + v - 1]
@inline local_vertex(m::ComponentVertexMap, v::Int)::Int = @inbounds m.local_index[v]

# Zero-cost bitstype-element adapters for sorting 2 or 3 parallel vectors with `heapsort_range!`.
struct PairedSlice{A,B}
    a::Vector{A}
    b::Vector{B}
end
Base.@propagate_inbounds Base.getindex(p::PairedSlice, i::Int) = (p.a[i], p.b[i])
Base.@propagate_inbounds function Base.setindex!(
    p::PairedSlice{A,B}, val::Tuple{A,B}, i::Int
) where {A,B}
    p.a[i] = val[1]
    p.b[i] = val[2]
    return val
end

struct TripleSlice{A,B,C}
    a::Vector{A}
    b::Vector{B}
    c::Vector{C}
end
Base.@propagate_inbounds Base.getindex(t::TripleSlice, i::Int) = (t.a[i], t.b[i], t.c[i])
Base.@propagate_inbounds function Base.setindex!(
    t::TripleSlice{A,B,C}, val::Tuple{A,B,C}, i::Int
) where {A,B,C}
    t.a[i] = val[1]
    t.b[i] = val[2]
    t.c[i] = val[3]
    return val
end

# In-place O(n log n) worst-case, zero-allocation sort for `v[lo:hi]` ordered by `lt`:
# insertion sort for `<= 16` elements, heapsort otherwise.
@inline function heapsort_range!(v::V, lo::Int, hi::Int, lt::F)::Nothing where {V,F}
    n = hi - lo + 1
    n <= 1 && return nothing
    if n <= 16
        @inbounds for i in (lo + 1):hi
            val = v[i]
            j = i - 1
            while j >= lo && lt(val, v[j])
                v[j + 1] = v[j]
                j -= 1
            end
            v[j + 1] = val
        end
        return nothing
    end
    base = lo - 1
    @inbounds for start in (n >> 1):-1:1
        root = start
        val = v[base + root]
        while true
            child = root << 1
            child > n && break
            if child < n && lt(v[base + child], v[base + child + 1])
                child += 1
            end
            if lt(val, v[base + child])
                v[base + root] = v[base + child]
                root = child
            else
                break
            end
        end
        v[base + root] = val
    end
    @inbounds for last in n:-1:2
        val = v[base + last]
        v[base + last] = v[base + 1]
        root = 1
        lim = last - 1
        while true
            child = root << 1
            child > lim && break
            if child < lim && lt(v[base + child], v[base + child + 1])
                child += 1
            end
            if lt(val, v[base + child])
                v[base + root] = v[base + child]
                root = child
            else
                break
            end
        end
        v[base + root] = val
    end
    return nothing
end

@inline function heapsort_range!(v::V, lo::Int, hi::Int)::Nothing where {V}
    return heapsort_range!(v, lo, hi, <)
end

@inline function first_less(x, y)::Bool
    return x[1] < y[1]
end

@inline function pair_key_less(x, y)::Bool
    return x[1] < y[1] || (x[1] == y[1] && x[2] < y[2])
end

@inline function append_inverse_coset_word!(
    word_ids::Vector{Int32},
    sgen::Vector{Int32},
    sprev::Vector{Int32},
    off::Int,
    target_pt::Int,
    base_pt::Int,
    wlen::Int,
)::Int
    cur = target_pt
    @inbounds while cur != base_pt
        step = -sgen[off + cur]
        if wlen > 0 && word_ids[wlen] == -step
            wlen -= 1
        else
            wlen += 1
            if wlen > length(word_ids)
                resize!(word_ids, max(16, 2 * length(word_ids)))
            end
            word_ids[wlen] = step
        end
        cur = Int(sprev[off + cur])
    end
    return wlen
end

@inline function seed_order_factors!(
    factors::Vector{Int}, order::Int, prev_factors::AbstractVector{Int}
)::Nothing
    if iszero(order)
        @inbounds for f in prev_factors
            f > 1 && push!(factors, f)
        end
    elseif order > 1
        push!(factors, order)
    end
    return nothing
end

@inline function multiply_order_factor!(factors::Vector{Int}, order::Int, f::Int)::Int
    f > 1 || return order
    push!(factors, f)
    if !iszero(order)
        order, overflowed = Base.mul_with_overflow(order, f)
        overflowed && (order = 0)
    end
    return order
end

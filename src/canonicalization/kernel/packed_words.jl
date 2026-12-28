# --- Parametric packed bitset McKay-DFS refinement kernel (N = 1, 2, 4, 8 words) ---

struct PackedGraphRef
    num_vertices::Int
end

const Bit256 = NTuple{4,UInt64}
const Bit512 = NTuple{8,UInt64}

mutable struct PackedRefinementScratch{N,W,I<:Unsigned}
    out_rows::Vector{W}
    in_rows::Vector{W}
    symmetric::Bool
    max_out_degree::Int
    n::Int
    cap::Int
    stack_depth::Int
    # Ordered partition: bit `start - 1` of `cell_starts` marks a cell starting at `start`;
    # `start_masks[start]` holds its members; `non_singletons` marks cells of size >= 2;
    # `non_singleton_vertices` is the union of all non-singleton cells.
    cell_starts::W
    non_singletons::W
    non_singleton_vertices::W
    queued::W
    queued_singletons::W
    start_masks::Vector{W}
    # 0-based cell start (`start - 1`) for each vertex.
    vertex_start::Vector{I}
    # Backtracking stacks indexed by search depth (grown lazily) and split undo log (1..cap).
    cell_starts_stack::Vector{W}
    non_singletons_stack::Vector{W}
    ns_verts_stack::Vector{W}
    cells_stack::Vector{Int}
    undo_mark::Vector{Int}
    vertex_start_stack::Vector{I}
    # 0-based start (`start - 1`) so `start == 256` fits in `UInt8` and `512` in `UInt16`.
    undo_start::Vector{I}
    undo_mask::Vector{W}
    undo_top::Int
    num_cells::Int
    # Scratch for multi-vertex splitting, touched-start gathering, and leaf comparison.
    keys::Vector{Int}
    order::Vector{Int}
    frag_masks::Vector{W}
    bucket_masks::Vector{W}
    perm::Vector{Int}
    cur_pos::Vector{Int}
    ref_pos::Vector{Int}
    word_buf::Vector{UInt64}
    row_cur::Vector{UInt64}
    row_ref::Vector{UInt64}
    target::Int
    code::Int
end

const Packed64RefinementScratch = PackedRefinementScratch{1,UInt64,UInt8}
const Packed128RefinementScratch = PackedRefinementScratch{2,UInt128,UInt8}
const Packed256RefinementScratch = PackedRefinementScratch{4,Bit256,UInt8}
const Packed512RefinementScratch = PackedRefinementScratch{8,Bit512,UInt16}

struct DirectedPackedRefine{N,W,I<:Unsigned}
    p::PackedRefinementScratch{N,W,I}
end

# --- Width-specialized bitset primitives ---

@inline packed_num_words(::Type{UInt64}) = Val(1)
@inline packed_num_words(::Type{UInt128}) = Val(2)
@inline packed_num_words(::Type{NTuple{N,UInt64}}) where {N} = Val(N)

@inline packed_zero(::Type{UInt64})::UInt64 = UInt64(0)
@inline packed_zero(::Type{UInt128})::UInt128 = UInt128(0)
@inline function packed_zero(::Type{NTuple{N,UInt64}})::NTuple{N,UInt64} where {N}
    return ntuple(_ -> UInt64(0), Val(N))
end

@inline packed_reduce_or(w::UInt64)::UInt64 = w
@inline function packed_reduce_or(w::UInt64, rest::Vararg{UInt64,M})::UInt64 where {M}
    return w | packed_reduce_or(rest...)
end

@inline packed_is_zero(a::UInt64)::Bool = iszero(a)
@inline packed_is_zero(a::UInt128)::Bool = iszero(a)
@inline packed_is_zero(a::NTuple{N,UInt64}) where {N} = iszero(packed_reduce_or(a...))

@inline packed_and(a::UInt64, b::UInt64)::UInt64 = a & b
@inline packed_and(a::UInt128, b::UInt128)::UInt128 = a & b
@inline function packed_and(
    a::NTuple{N,UInt64}, b::NTuple{N,UInt64}
)::NTuple{N,UInt64} where {N}
    return ntuple(i -> @inbounds(a[i] & b[i]), Val(N))
end

@inline packed_or(a::UInt64, b::UInt64)::UInt64 = a | b
@inline packed_or(a::UInt128, b::UInt128)::UInt128 = a | b
@inline function packed_or(
    a::NTuple{N,UInt64}, b::NTuple{N,UInt64}
)::NTuple{N,UInt64} where {N}
    return ntuple(i -> @inbounds(a[i] | b[i]), Val(N))
end

@inline packed_xor(a::UInt64, b::UInt64)::UInt64 = a ⊻ b
@inline packed_xor(a::UInt128, b::UInt128)::UInt128 = a ⊻ b
@inline function packed_xor(
    a::NTuple{N,UInt64}, b::NTuple{N,UInt64}
)::NTuple{N,UInt64} where {N}
    return ntuple(i -> @inbounds(a[i] ⊻ b[i]), Val(N))
end

@inline packed_not(a::UInt64)::UInt64 = ~a
@inline packed_not(a::UInt128)::UInt128 = ~a
@inline function packed_not(a::NTuple{N,UInt64})::NTuple{N,UInt64} where {N}
    return ntuple(i -> @inbounds(~a[i]), Val(N))
end

@inline packed_andnot(a::UInt64, b::UInt64)::UInt64 = a & ~b
@inline packed_andnot(a::UInt128, b::UInt128)::UInt128 = a & ~b
@inline function packed_andnot(
    a::NTuple{N,UInt64}, b::NTuple{N,UInt64}
)::NTuple{N,UInt64} where {N}
    return ntuple(i -> @inbounds(a[i] & ~b[i]), Val(N))
end

@inline packed_sum_popcount(w::UInt64)::Int = count_ones(w)
@inline function packed_sum_popcount(w::UInt64, rest::Vararg{UInt64,M})::Int where {M}
    return count_ones(w) + packed_sum_popcount(rest...)
end

@inline packed_popcount(a::UInt64)::Int = count_ones(a)
@inline packed_popcount(a::UInt128)::Int = count_ones(a)
@inline packed_popcount(a::NTuple{N,UInt64}) where {N} = packed_sum_popcount(a...)

# True iff nonzero mask `a` has exactly one set bit.
@inline packed_is_single_nonzero(a::UInt64)::Bool = iszero(a & (a - UInt64(1)))
@inline packed_is_single_nonzero(a::UInt128)::Bool = iszero(a & (a - UInt128(1)))
@inline packed_is_single_nonzero(a::NTuple{N,UInt64}) where {N} = packed_popcount(a) == 1

@inline function packed_has_degree1(
    p::PackedRefinementScratch{N,W,I}, n::Int
)::Bool where {N,W,I}
    rows = p.out_rows
    @inbounds for v in 1:n
        r = rows[v]
        if !packed_is_zero(r) && packed_is_single_nonzero(r)
            return true
        end
    end
    return false
end

# Single-bit mask for 0-based `idx`.
@inline packed_bit0(::Type{UInt64}, idx::Int)::UInt64 = UInt64(1) << (idx & 63)

@inline function packed_bit0(::Type{UInt128}, idx::Int)::UInt128
    bit = UInt64(1) << (idx & 63)
    lo = ifelse(idx < 64, bit, UInt64(0))
    hi = ifelse(idx < 64, UInt64(0), bit)
    return (UInt128(hi) << 64) | UInt128(lo)
end

@inline function packed_bit0(::Type{NTuple{N,UInt64}}, idx::Int)::NTuple{N,UInt64} where {N}
    w = idx >> 6
    bit = UInt64(1) << (idx & 63)
    return ntuple(i -> ifelse(w == i - 1, bit, UInt64(0)), Val(N))
end

# Single-bit mask for 1-based `v`.
@inline packed_bit(::Type{UInt64}, v::Int)::UInt64 = packed_bit0(UInt64, (v - 1) & 63)
@inline packed_bit(::Type{UInt128}, v::Int)::UInt128 = packed_bit0(UInt128, (v - 1) & 127)
@inline function packed_bit(::Type{NTuple{N,UInt64}}, v::Int)::NTuple{N,UInt64} where {N}
    return packed_bit0(NTuple{N,UInt64}, (v - 1) & (64 * N - 1))
end

# Lowest set bit index (1-based) of nonzero mask `m`.
@inline packed_first_bit(m::UInt64)::Int = trailing_zeros(m) + 1

@inline function packed_first_bit(m::UInt128)::Int
    lo = m % UInt64
    return iszero(lo) ? trailing_zeros((m >> 64) % UInt64) + 65 : trailing_zeros(lo) + 1
end

@inline packed_first_bit_recursive(base::Int, w::UInt64)::Int = trailing_zeros(w) + base
@inline function packed_first_bit_recursive(
    base::Int, w::UInt64, rest::Vararg{UInt64,M}
)::Int where {M}
    !iszero(w) && return trailing_zeros(w) + base
    return packed_first_bit_recursive(base + 64, rest...)
end
@inline packed_first_bit(m::NTuple{N,UInt64}) where {N} =
    packed_first_bit_recursive(1, m...)

@inline packed_clear_first_bit(m::UInt64)::UInt64 = m & (m - UInt64(1))
@inline packed_clear_first_bit(m::UInt128)::UInt128 = m & (m - UInt128(1))

@inline packed_clear_first_bit_recursive(w::UInt64) = (w & (w - UInt64(1)),)
@inline function packed_clear_first_bit_recursive(
    w::UInt64, rest::Vararg{UInt64,M}
) where {M}
    !iszero(w) && return (w & (w - UInt64(1)), rest...)
    return (w, packed_clear_first_bit_recursive(rest...)...)
end
@inline function packed_clear_first_bit(m::NTuple{N,UInt64})::NTuple{N,UInt64} where {N}
    return packed_clear_first_bit_recursive(m...)
end

@inline function packed_word_mask(n::Int, lo::Int)::UInt64
    if n >= lo + 64
        return typemax(UInt64)
    elseif n <= lo
        return UInt64(0)
    else
        return (UInt64(1) << (n - lo)) - UInt64(1)
    end
end

@inline function packed_all_mask(::Type{UInt64}, n::Int)::UInt64
    return n == 64 ? typemax(UInt64) : (UInt64(1) << n) - UInt64(1)
end

@inline function packed_all_mask(::Type{UInt128}, n::Int)::UInt128
    return n == 128 ? typemax(UInt128) : (UInt128(1) << n) - UInt128(1)
end

@inline function packed_all_mask(
    ::Type{NTuple{N,UInt64}}, n::Int
)::NTuple{N,UInt64} where {N}
    return ntuple(i -> packed_word_mask(n, (i - 1) << 6), Val(N))
end

# 0-based word extraction for loops `for wi in 0:(N - 1)`.
@inline packed_word(m::UInt64, ::Int)::UInt64 = m
@inline packed_word(m::UInt128, wi::Int)::UInt64 =
    wi == 0 ? (m % UInt64) : ((m >> 64) % UInt64)
@inline packed_word(m::NTuple{N,UInt64}, wi::Int) where {N} = @inbounds m[wi + 1]

# Word-level bit update for `Vector{W}` buckets/fragments without full-tuple reload for N >= 4.
@inline packed_word_view(v::Vector{UInt64}) = v
@inline packed_word_view(v::Vector{UInt128}) = v
@inline packed_word_view(v::Vector{NTuple{N,UInt64}}) where {N} = reinterpret(UInt64, v)

@inline function packed_or_word_bit!(
    v::Vector{UInt64}, idx::Int, ::Int, tz::Int, ::Val{1}
)::Nothing
    @inbounds v[idx] |= UInt64(1) << tz
    return nothing
end

@inline function packed_or_word_bit!(
    v::Vector{UInt128}, idx::Int, wi::Int, tz::Int, ::Val{2}
)::Nothing
    @inbounds v[idx] |=
        wi == 0 ? UInt128(UInt64(1) << tz) : (UInt128(UInt64(1) << tz) << 64)
    return nothing
end

@inline function packed_or_word_bit!(
    v::AbstractVector{UInt64}, idx::Int, wi::Int, tz::Int, ::Val{N}
)::Nothing where {N}
    @inbounds v[(idx - 1) * N + wi + 1] |= UInt64(1) << tz
    return nothing
end

@inline packed_reduce_xor(w::UInt64)::UInt64 = w
@inline function packed_reduce_xor(w::UInt64, rest::Vararg{UInt64,M})::UInt64 where {M}
    return w ⊻ packed_reduce_xor(rest...)
end

@inline packed_xor_words(a::UInt64)::UInt64 = a
@inline packed_xor_words(a::UInt128)::UInt64 = (a % UInt64) ⊻ ((a >> 64) % UInt64)
@inline packed_xor_words(a::NTuple{N,UInt64}) where {N} = packed_reduce_xor(a...)

@inline packed_hash_recursive(h::UInt64, w::UInt64)::UInt64 = (h ⊻ w) * 0x100000001b3
@inline function packed_hash_recursive(
    h::UInt64, w::UInt64, rest::Vararg{UInt64,M}
)::UInt64 where {M}
    return packed_hash_recursive((h ⊻ w) * 0x100000001b3, rest...)
end

@inline packed_hash_words(h::UInt64, a::UInt64)::UInt64 = (h ⊻ a) * 0x100000001b3

@inline function packed_hash_words(h::UInt64, a::UInt128)::UInt64
    h = (h ⊻ (a % UInt64)) * 0x100000001b3
    return (h ⊻ ((a >> 64) % UInt64)) * 0x100000001b3
end

@inline packed_hash_words(h::UInt64, a::NTuple{N,UInt64}) where {N} =
    packed_hash_recursive(h, a...)

@inline packed_best_cell_limit(::Val{1})::Int = 64
@inline packed_best_cell_limit(::Val{2})::Int = 64
@inline packed_best_cell_limit(::Val{4})::Int = 32
@inline packed_best_cell_limit(::Val{8})::Int = 32

# --- Scratch constructor and lazy depth stack ---

function PackedRefinementScratch{N,W,I}(capacity::Integer) where {N,W,I<:Unsigned}
    max_cap = 64 * N
    min_cap = N == 1 ? 0 : 32 * N
    c = Int(capacity)
    cap = c > min_cap ? min(c, max_cap) : 0
    z = packed_zero(W)
    if iszero(cap)
        return PackedRefinementScratch{N,W,I}(
            W[],
            W[],
            true,
            0,
            0,
            0,
            0,
            z,
            z,
            z,
            z,
            z,
            W[],
            I[],
            W[],
            W[],
            W[],
            Int[],
            Int[],
            I[],
            I[],
            W[],
            0,
            0,
            Int[],
            Int[],
            W[],
            W[],
            Int[],
            Int[],
            Int[],
            UInt64[],
            UInt64[],
            UInt64[],
            0,
            0,
        )
    end
    init_depth = N == 1 ? cap + 2 : min(cap + 2, 16)
    return PackedRefinementScratch{N,W,I}(
        allocate_fill(z, cap),
        allocate_fill(z, cap),
        true,
        0,
        0,
        cap,
        init_depth,
        z,
        z,
        z,
        z,
        z,
        allocate_fill(z, cap),
        allocate_zeros(I, cap),
        allocate_fill(z, init_depth),
        allocate_fill(z, init_depth),
        allocate_fill(z, init_depth),
        allocate_zeros(Int, init_depth),
        allocate_zeros(Int, init_depth),
        allocate_zeros(I, cap * init_depth),
        allocate_zeros(I, cap),
        allocate_fill(z, cap),
        0,
        0,
        allocate_zeros(Int, cap),
        allocate_zeros(Int, cap),
        allocate_fill(z, cap),
        allocate_fill(z, cap + 1),
        allocate_zeros(Int, cap),
        allocate_zeros(Int, cap),
        allocate_zeros(Int, cap),
        N >= 4 ? allocate_zeros(UInt64, N) : UInt64[],
        N >= 4 ? allocate_zeros(UInt64, N) : UInt64[],
        N >= 4 ? allocate_zeros(UInt64, N) : UInt64[],
        0,
        0,
    )
end

function packed_ensure_depth!(
    p::PackedRefinementScratch{N,W,I}, depth::Int
)::Nothing where {N,W,I<:Unsigned}
    depth <= p.stack_depth && return nothing
    new_depth = min(p.cap + 2, max(depth + 8, p.stack_depth * 2))
    old = p.stack_depth
    z = packed_zero(W)
    resize!(p.cell_starts_stack, new_depth)
    resize!(p.non_singletons_stack, new_depth)
    resize!(p.ns_verts_stack, new_depth)
    resize!(p.cells_stack, new_depth)
    resize!(p.undo_mark, new_depth)
    resize!(p.vertex_start_stack, p.cap * new_depth)
    @inbounds for d in (old + 1):new_depth
        p.cell_starts_stack[d] = z
        p.non_singletons_stack[d] = z
        p.ns_verts_stack[d] = z
        p.cells_stack[d] = 0
        p.undo_mark[d] = 0
    end
    p.stack_depth = new_depth
    return nothing
end

# --- Width-specialized vertex-start and key-filter helpers ---

@inline function packed_set_vertex_start!(
    vertex_start::Vector{I}, mask::W, start0::I
)::Nothing where {W,I<:Unsigned}
    return packed_set_vertex_start!(vertex_start, mask, start0, packed_num_words(W))
end

@inline function packed_set_vertex_start!(
    vertex_start::Vector{I}, mask::W, start0::I, ::Val{N}
)::Nothing where {N,W,I<:Unsigned}
    @inbounds for wi in 0:(N - 1)
        w = packed_word(mask, wi)
        base = wi * 64 + 1
        while !iszero(w)
            vertex_start[trailing_zeros(w) + base] = start0
            w &= w - UInt64(1)
        end
    end
    return nothing
end

@inline function packed_touched_starts(
    p::PackedRefinementScratch{N,W,I}, touched::W
)::W where {N,W<:Unsigned,I<:Unsigned}
    vertex_start = p.vertex_start
    starts = packed_zero(W)
    @inbounds for wi in 0:(N - 1)
        w = packed_word(touched, wi)
        base = wi * 64 + 1
        while !iszero(w)
            starts |= packed_bit0(W, Int(vertex_start[trailing_zeros(w) + base]))
            w &= w - UInt64(1)
        end
    end
    return starts
end

@inline function packed_touched_starts(
    p::PackedRefinementScratch{N,NTuple{N,UInt64},I}, touched::NTuple{N,UInt64}
)::NTuple{N,UInt64} where {N,I<:Unsigned}
    vertex_start = p.vertex_start
    word_buf = p.word_buf
    @inbounds begin
        for wi in 1:N
            word_buf[wi] = UInt64(0)
        end
        for wi in 0:(N - 1)
            w = touched[wi + 1]
            base = wi * 64 + 1
            while !iszero(w)
                idx = Int(vertex_start[trailing_zeros(w) + base])
                w &= w - UInt64(1)
                word_buf[(idx >> 6) + 1] |= UInt64(1) << (idx & 63)
            end
        end
        return ntuple(i -> @inbounds(word_buf[i]), Val(N))
    end
end

@inline function packed_filter_word(
    keys::Vector{Int}, w::UInt64, base::Int, target_key::Int
)::UInt64
    lw = UInt64(0)
    @inbounds while !iszero(w)
        tz = trailing_zeros(w)
        w &= w - UInt64(1)
        keys[tz + base] == target_key && (lw |= UInt64(1) << tz)
    end
    return lw
end

@noinline function packed_filter_key(
    p::PackedRefinementScratch{1,UInt64,I}, mask::UInt64, target_key::Int
)::UInt64 where {I<:Unsigned}
    return packed_filter_word(p.keys, mask, 1, target_key)
end

@noinline function packed_filter_key(
    p::PackedRefinementScratch{2,UInt128,I}, mask::UInt128, target_key::Int
)::UInt128 where {I<:Unsigned}
    lo = packed_filter_word(p.keys, mask % UInt64, 1, target_key)
    hi = packed_filter_word(p.keys, (mask >> 64) % UInt64, 65, target_key)
    return UInt128(lo) | (UInt128(hi) << 64)
end

@noinline function packed_filter_key(
    p::PackedRefinementScratch{N,NTuple{N,UInt64},I},
    mask::NTuple{N,UInt64},
    target_key::Int,
)::NTuple{N,UInt64} where {N,I<:Unsigned}
    keys = p.keys
    return ntuple(
        i -> packed_filter_word(keys, @inbounds(mask[i]), (i - 1) * 64 + 1, target_key),
        Val(N),
    )
end

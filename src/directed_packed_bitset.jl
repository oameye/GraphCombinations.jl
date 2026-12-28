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

# --- Parametric partition splitting and refinement ---

@inline function packed_apply_fragments!(
    p::PackedRefinementScratch{N,W,I}, start::Int, old_mask::W, fragments::Int
)::Int where {N,W,I<:Unsigned}
    top = p.undo_top + 1
    @inbounds p.undo_start[top] = I(start - 1)
    @inbounds p.undo_mask[top] = old_mask
    p.undo_top = top

    start_bit = packed_bit(W, start)
    cell_starts = p.cell_starts
    queued = p.queued
    queued_singletons = p.queued_singletons
    was_queued = !packed_is_zero(packed_and(queued, start_bit))
    non_singletons = packed_andnot(p.non_singletons, start_bit)
    ns_verts = p.non_singleton_vertices
    start_masks = p.start_masks
    vstart = p.vertex_start
    frag_masks = p.frag_masks
    largest_start = start
    largest_size = 0
    frag_start = start
    @inbounds for i in 1:fragments
        m = frag_masks[i]
        sz = packed_popcount(m)
        fbit = packed_bit(W, frag_start)
        i > 1 && (cell_starts = packed_or(cell_starts, fbit))
        start_masks[frag_start] = m
        if sz == 1
            ns_verts = packed_andnot(ns_verts, m)
            i > 1 && (vstart[packed_first_bit(m)] = I(frag_start - 1))
            queued_singletons = packed_or(queued_singletons, fbit)
        else
            non_singletons = packed_or(non_singletons, fbit)
            if i > 1
                packed_set_vertex_start!(vstart, m, I(frag_start - 1))
            end
        end
        queued = packed_or(queued, fbit)
        if sz > largest_size
            largest_size = sz
            largest_start = frag_start
        end
        frag_start += sz
    end
    if !was_queued
        lbit = packed_bit(W, largest_start)
        queued = packed_andnot(queued, lbit)
        queued_singletons = packed_andnot(queued_singletons, lbit)
    end
    p.cell_starts = cell_starts
    p.non_singletons = non_singletons
    p.non_singleton_vertices = ns_verts
    p.queued = queued
    p.queued_singletons = queued_singletons
    return fragments - 1
end

@inline function packed_apply_2way!(
    p::PackedRefinementScratch{N,W,I}, start::Int, cell::W, miss::W, hit::W
)::Int where {N,W,I<:Unsigned}
    top = p.undo_top + 1
    @inbounds p.undo_start[top] = I(start - 1)
    @inbounds p.undo_mask[top] = cell
    p.undo_top = top

    miss_sz = packed_popcount(miss)
    hit_sz = packed_popcount(hit)
    mid = start + miss_sz
    start_bit = packed_bit(W, start)
    mid_bit = packed_bit(W, mid)
    queued = p.queued
    was_queued = !packed_is_zero(packed_and(queued, start_bit))

    @inbounds p.start_masks[start] = miss
    @inbounds p.start_masks[mid] = hit
    p.cell_starts = packed_or(p.cell_starts, mid_bit)
    if miss_sz == 1
        p.non_singletons = packed_andnot(p.non_singletons, start_bit)
        p.non_singleton_vertices = packed_andnot(p.non_singleton_vertices, miss)
    end
    if hit_sz == 1
        p.non_singleton_vertices = packed_andnot(p.non_singleton_vertices, hit)
        @inbounds p.vertex_start[packed_first_bit(hit)] = I(mid - 1)
    else
        p.non_singletons = packed_or(p.non_singletons, mid_bit)
        packed_set_vertex_start!(p.vertex_start, hit, I(mid - 1))
    end
    if was_queued
        miss_sz == 1 && (p.queued_singletons = packed_or(p.queued_singletons, start_bit))
        p.queued = packed_or(queued, mid_bit)
        hit_sz == 1 && (p.queued_singletons = packed_or(p.queued_singletons, mid_bit))
    elseif miss_sz < hit_sz
        p.queued = packed_or(queued, start_bit)
        miss_sz == 1 && (p.queued_singletons = packed_or(p.queued_singletons, start_bit))
    else
        p.queued = packed_or(queued, mid_bit)
        hit_sz == 1 && (p.queued_singletons = packed_or(p.queued_singletons, mid_bit))
    end
    return 1
end

@inline function packed_split_cell_undirected!(
    p::PackedRefinementScratch{N,W,I}, start::Int, nbrs::W
)::Int where {N,W,I<:Unsigned}
    cell = @inbounds p.start_masks[start]
    hit = packed_and(cell, nbrs)
    packed_is_zero(hit) && return 0
    miss = packed_andnot(cell, hit)
    packed_is_zero(miss) && return 0
    return packed_apply_2way!(p, start, cell, miss, hit)
end

function packed_split_singleton_undirected!(
    p::PackedRefinementScratch{N,W,I}, splitter_start::Int
)::Int where {N,W,I<:Unsigned}
    v = packed_first_bit(@inbounds p.start_masks[splitter_start])
    nbrs = @inbounds p.out_rows[v]
    touched = packed_and(nbrs, p.non_singleton_vertices)
    packed_is_zero(touched) && return 0
    ns = p.non_singletons
    cand = if packed_popcount(ns) <= packed_popcount(touched)
        ns
    else
        packed_touched_starts(p, touched)
    end
    new_cells = 0
    for wi in 0:(N - 1)
        w = packed_word(cand, wi)
        base = wi * 64 + 1
        while !iszero(w)
            new_cells += packed_split_cell_undirected!(p, trailing_zeros(w) + base, nbrs)
            w &= w - UInt64(1)
        end
    end
    return new_cells
end

@noinline function packed_split_cell_directed!(
    p::PackedRefinementScratch{N,W,I}, start::Int, to_v::W, from_v::W
)::Int where {N,W,I<:Unsigned}
    cell = @inbounds p.start_masks[start]
    h_to = packed_and(cell, to_v)
    h_from = packed_and(cell, from_v)
    if packed_is_zero(h_to)
        packed_is_zero(h_from) && return 0
        miss = packed_andnot(cell, h_from)
        packed_is_zero(miss) && return 0
        return packed_apply_2way!(p, start, cell, miss, h_from)
    elseif packed_is_zero(h_from)
        miss = packed_andnot(cell, h_to)
        packed_is_zero(miss) && return 0
        return packed_apply_2way!(p, start, cell, miss, h_to)
    end
    m0 = packed_andnot(packed_andnot(cell, to_v), from_v)
    m1 = packed_andnot(h_from, h_to)
    m2 = packed_andnot(h_to, h_from)
    m3 = packed_and(h_to, h_from)
    fragments = 0
    @inbounds begin
        if !packed_is_zero(m0)
            fragments += 1
            p.frag_masks[fragments] = m0
        end
        if !packed_is_zero(m1)
            fragments += 1
            p.frag_masks[fragments] = m1
        end
        if !packed_is_zero(m2)
            fragments += 1
            p.frag_masks[fragments] = m2
        end
        if !packed_is_zero(m3)
            fragments += 1
            p.frag_masks[fragments] = m3
        end
    end
    fragments > 1 || return 0
    if fragments == 2
        return @inbounds packed_apply_2way!(
            p, start, cell, p.frag_masks[1], p.frag_masks[2]
        )
    end
    return packed_apply_fragments!(p, start, cell, fragments)
end

function packed_split_singleton_directed!(
    p::PackedRefinementScratch{N,W,I}, splitter_start::Int
)::Int where {N,W,I<:Unsigned}
    v = packed_first_bit(@inbounds p.start_masks[splitter_start])
    @inbounds begin
        to_v = p.in_rows[v]
        from_v = p.out_rows[v]
    end
    touched = packed_and(packed_or(to_v, from_v), p.non_singleton_vertices)
    packed_is_zero(touched) && return 0
    ns = p.non_singletons
    cand = if packed_popcount(ns) <= packed_popcount(touched)
        ns
    else
        packed_touched_starts(p, touched)
    end
    new_cells = 0
    for wi in 0:(N - 1)
        w = packed_word(cand, wi)
        base = wi * 64 + 1
        while !iszero(w)
            new_cells += packed_split_cell_directed!(
                p, trailing_zeros(w) + base, to_v, from_v
            )
            w &= w - UInt64(1)
        end
    end
    return new_cells
end

@noinline function packed_split_cell_multi_directed!(
    p::PackedRefinementScratch{N,W,I},
    start::Int,
    cell::W,
    touched_cell::W,
    untouched::W,
    splitter::W,
    n::Int,
)::Int where {N,W,I<:Unsigned}
    out_rows = p.out_rows
    in_rows = p.in_rows
    z = packed_zero(W)
    keys = p.keys
    k1 = packed_is_zero(untouched) ? -1 : 0
    k2 = -1
    more_than_two = false
    min_k = packed_is_zero(untouched) ? typemax(Int) : 0
    @inbounds for wi in 0:(N - 1)
        w = packed_word(touched_cell, wi)
        base = wi * 64 + 1
        while !iszero(w)
            u = trailing_zeros(w) + base
            w &= w - UInt64(1)
            k =
                (packed_popcount(packed_and(out_rows[u], splitter)) << 10) |
                packed_popcount(packed_and(in_rows[u], splitter))
            keys[u] = k
            min_k = min(min_k, k)
            if k != k1 && k != k2
                if k1 < 0
                    k1 = k
                elseif k2 < 0
                    k2 = k
                else
                    more_than_two = true
                end
            end
        end
    end
    k2 < 0 && return 0

    if !more_than_two
        if !packed_is_zero(untouched)
            return packed_apply_2way!(p, start, cell, untouched, touched_cell)
        else
            low = packed_filter_key(p, touched_cell, min_k)
            return packed_apply_2way!(p, start, cell, low, packed_andnot(cell, low))
        end
    end

    buckets = p.bucket_masks
    buckets_view = packed_word_view(buckets)
    min_out = packed_is_zero(untouched) ? n : 0
    max_out = 0
    @inbounds if !packed_is_zero(untouched)
        buckets[1] = untouched
    end
    @inbounds for wi in 0:(N - 1)
        w = packed_word(touched_cell, wi)
        base = wi * 64 + 1
        while !iszero(w)
            tz = trailing_zeros(w)
            w &= w - UInt64(1)
            ok = keys[tz + base] >> 10
            min_out = min(min_out, ok)
            max_out = max(max_out, ok)
            packed_or_word_bit!(buckets_view, ok + 1, wi, tz, Val(N))
        end
    end
    order = p.order
    frag_masks = p.frag_masks
    frag_view = packed_word_view(frag_masks)
    fragments = 0
    @inbounds for ok in min_out:max_out
        m = buckets[ok + 1]
        packed_is_zero(m) && continue
        buckets[ok + 1] = z
        if packed_is_single_nonzero(m)
            fragments += 1
            frag_masks[fragments] = m
            continue
        end
        m_zero = ok == 0 ? packed_and(m, untouched) : z
        if !packed_is_zero(m_zero)
            fragments += 1
            frag_masks[fragments] = m_zero
            m = packed_andnot(m, m_zero)
            packed_is_zero(m) && continue
            if packed_is_single_nonzero(m)
                fragments += 1
                frag_masks[fragments] = m
                continue
            end
        end
        min_ik = typemax(Int)
        max_ik = 0
        for wi in 0:(N - 1)
            bw = packed_word(m, wi)
            base = wi * 64 + 1
            while !iszero(bw)
                u = trailing_zeros(bw) + base
                bw &= bw - UInt64(1)
                ik = keys[u] & 1023
                ik < min_ik && (min_ik = ik)
                ik > max_ik && (max_ik = ik)
            end
        end
        if min_ik == max_ik
            fragments += 1
            frag_masks[fragments] = m
            continue
        end
        ik_span = max_ik - min_ik + 1
        if fragments + ik_span <= n
            for slot in (fragments + 1):(fragments + ik_span)
                frag_masks[slot] = z
            end
            for wi in 0:(N - 1)
                bw = packed_word(m, wi)
                base = wi * 64 + 1
                while !iszero(bw)
                    tz = trailing_zeros(bw)
                    bw &= bw - UInt64(1)
                    ik = keys[tz + base] & 1023
                    packed_or_word_bit!(
                        frag_view, fragments + ik - min_ik + 1, wi, tz, Val(N)
                    )
                end
            end
            dst = fragments
            for slot in (fragments + 1):(fragments + ik_span)
                fm = frag_masks[slot]
                if !packed_is_zero(fm)
                    dst += 1
                    dst != slot && (frag_masks[dst] = fm)
                end
            end
            fragments = dst
        else
            cnt = 0
            for wi in 0:(N - 1)
                bw = packed_word(m, wi)
                base = wi * 64 + 1
                while !iszero(bw)
                    u = trailing_zeros(bw) + base
                    bw &= bw - UInt64(1)
                    ku = keys[u]
                    idx = cnt
                    while idx > 0 && keys[order[idx]] > ku
                        order[idx + 1] = order[idx]
                        idx -= 1
                    end
                    order[idx + 1] = u
                    cnt += 1
                end
            end
            prev_k = -1
            for i in 1:cnt
                u = order[i]
                ku = keys[u]
                if ku != prev_k
                    fragments += 1
                    frag_masks[fragments] = z
                    prev_k = ku
                end
                u0 = u - 1
                packed_or_word_bit!(frag_view, fragments, u0 >> 6, u0 & 63, Val(N))
            end
        end
    end
    return packed_apply_fragments!(p, start, cell, fragments)
end

@inline function packed_split_cell_multi!(
    p::PackedRefinementScratch{N,W,I}, start::Int, splitter::W, touched::W, n::Int
)::Int where {N,W,I<:Unsigned}
    cell = @inbounds p.start_masks[start]
    touched_cell = packed_and(cell, touched)
    packed_is_zero(touched_cell) && return 0
    untouched = packed_andnot(cell, touched_cell)
    if !p.symmetric
        return packed_split_cell_multi_directed!(
            p, start, cell, touched_cell, untouched, splitter, n
        )
    end
    out_rows = p.out_rows
    z = packed_zero(W)
    buckets = p.bucket_masks
    buckets_view = packed_word_view(buckets)
    min_k = typemax(Int)
    max_k = 0
    if !packed_is_zero(untouched)
        @inbounds buckets[1] = untouched
        min_k = 0
    end
    @inbounds for wi in 0:(N - 1)
        w = packed_word(touched_cell, wi)
        base = wi * 64 + 1
        while !iszero(w)
            tz = trailing_zeros(w)
            w &= w - UInt64(1)
            k = packed_popcount(packed_and(out_rows[tz + base], splitter))
            min_k = min(min_k, k)
            max_k = max(max_k, k)
            packed_or_word_bit!(buckets_view, k + 1, wi, tz, Val(N))
        end
    end
    if min_k == max_k
        @inbounds buckets[min_k + 1] = z
        return 0
    end
    fragments = 0
    @inbounds for k in min_k:max_k
        bm = buckets[k + 1]
        packed_is_zero(bm) && continue
        buckets[k + 1] = z
        fragments += 1
        p.frag_masks[fragments] = bm
    end
    if fragments == 2
        return @inbounds packed_apply_2way!(
            p, start, cell, p.frag_masks[1], p.frag_masks[2]
        )
    end
    return packed_apply_fragments!(p, start, cell, fragments)
end

@inline function packed_apply_kway_cell!(
    p::PackedRefinementScratch{N,W,I}, start::Int, u_all::W, cnts::Vararg{W,K}
)::Int where {N,W,I<:Unsigned,K}
    cell = @inbounds p.start_masks[start]
    m0 = packed_andnot(cell, u_all)
    m0 == cell && return 0
    frags = 0
    @inbounds begin
        if !packed_is_zero(m0)
            frags += 1
            p.frag_masks[frags] = m0
        end
        for ci in cnts
            mi = packed_and(cell, ci)
            mi == cell && return 0
            if !packed_is_zero(mi)
                frags += 1
                p.frag_masks[frags] = mi
            end
        end
    end
    frags <= 1 && return 0
    if frags == 2
        return @inbounds packed_apply_2way!(
            p, start, cell, p.frag_masks[1], p.frag_masks[2]
        )
    end
    return packed_apply_fragments!(p, start, cell, frags)
end

@inline function packed_split_undirected_k!(
    p::PackedRefinementScratch{N,W,I}, u_all::W, cnts::Vararg{W,K}
)::Int where {N,W,I<:Unsigned,K}
    touched = packed_and(u_all, p.non_singleton_vertices)
    packed_is_zero(touched) && return 0
    ns = p.non_singletons
    cand = if packed_popcount(ns) <= packed_popcount(touched)
        ns
    else
        packed_touched_starts(p, touched)
    end
    new_cells = 0
    for wi in 0:(N - 1)
        w = packed_word(cand, wi)
        base = wi * 64 + 1
        while !iszero(w)
            new_cells += packed_apply_kway_cell!(
                p, trailing_zeros(w) + base, u_all, cnts...
            )
            w &= w - UInt64(1)
        end
    end
    return new_cells
end

function packed_split_undirected2!(
    p::PackedRefinementScratch{N,W,I}, splitter_start::Int
)::Int where {N,W,I<:Unsigned}
    splitter = @inbounds p.start_masks[splitter_start]
    out_rows = p.out_rows
    v1 = packed_first_bit(splitter)
    v2 = packed_first_bit(packed_clear_first_bit(splitter))
    @inbounds begin
        a = out_rows[v1]
        b = out_rows[v2]
    end
    return packed_split_undirected_k!(
        p, packed_or(a, b), packed_xor(a, b), packed_and(a, b)
    )
end

function packed_split_undirected3!(
    p::PackedRefinementScratch{N,W,I}, splitter_start::Int
)::Int where {N,W,I<:Unsigned}
    s = @inbounds p.start_masks[splitter_start]
    out_rows = p.out_rows
    v1 = packed_first_bit(s)
    s = packed_clear_first_bit(s)
    v2 = packed_first_bit(s)
    s = packed_clear_first_bit(s)
    v3 = packed_first_bit(s)
    @inbounds begin
        a = out_rows[v1]
        b = out_rows[v2]
        c = out_rows[v3]
    end
    ab = packed_xor(a, b)
    s0 = packed_xor(ab, c)
    s1 = packed_or(packed_and(a, b), packed_and(c, ab))
    return packed_split_undirected_k!(
        p,
        packed_or(s0, s1),
        packed_andnot(s0, s1),
        packed_andnot(s1, s0),
        packed_and(s0, s1),
    )
end

function packed_split_undirected4!(
    p::PackedRefinementScratch{N,W,I}, splitter_start::Int
)::Int where {N,W,I<:Unsigned}
    s = @inbounds p.start_masks[splitter_start]
    out_rows = p.out_rows
    v1 = packed_first_bit(s)
    s = packed_clear_first_bit(s)
    v2 = packed_first_bit(s)
    s = packed_clear_first_bit(s)
    v3 = packed_first_bit(s)
    s = packed_clear_first_bit(s)
    v4 = packed_first_bit(s)
    @inbounds begin
        a = out_rows[v1]
        b = out_rows[v2]
        c = out_rows[v3]
        d = out_rows[v4]
    end
    x0 = packed_xor(a, b)
    c0 = packed_and(a, b)
    x1 = packed_xor(c, d)
    c1 = packed_and(c, d)
    b0 = packed_xor(x0, x1)
    t1 = packed_and(x0, x1)
    b1 = packed_xor(packed_xor(c0, c1), t1)
    b2 = packed_or(packed_and(c0, c1), packed_and(t1, packed_or(c0, c1)))
    return packed_split_undirected_k!(
        p,
        packed_or(packed_or(b0, b1), b2),
        packed_andnot(b0, b1),
        packed_andnot(b1, b0),
        packed_and(b0, b1),
        b2,
    )
end

function packed_split_multi!(
    p::PackedRefinementScratch{N,W,I}, splitter_start::Int, n::Int
)::Int where {N,W,I<:Unsigned}
    splitter = @inbounds p.start_masks[splitter_start]
    sz = packed_popcount(splitter)
    if p.symmetric && sz <= 4
        if sz == 2
            return packed_split_undirected2!(p, splitter_start)
        elseif sz == 3
            return packed_split_undirected3!(p, splitter_start)
        else
            return packed_split_undirected4!(p, splitter_start)
        end
    end
    ns = p.non_singletons
    if sz * p.max_out_degree <= 2 * n
        nbrs = packed_zero(W)
        symmetric = p.symmetric
        @inbounds for wi in 0:(N - 1)
            w = packed_word(splitter, wi)
            base = wi * 64 + 1
            while !iszero(w)
                v = trailing_zeros(w) + base
                w &= w - UInt64(1)
                nbrs = packed_or(
                    nbrs, symmetric ? p.out_rows[v] : packed_or(p.out_rows[v], p.in_rows[v])
                )
            end
        end
        touched = packed_and(nbrs, p.non_singleton_vertices)
        packed_is_zero(touched) && return 0
        cand = if packed_popcount(ns) <= packed_popcount(touched)
            ns
        else
            packed_touched_starts(p, touched)
        end
    else
        touched = p.non_singleton_vertices
        cand = ns
    end
    new_cells = 0
    for wi in 0:(N - 1)
        w = packed_word(cand, wi)
        base = wi * 64 + 1
        while !iszero(w)
            new_cells += packed_split_cell_multi!(
                p, trailing_zeros(w) + base, splitter, touched, n
            )
            w &= w - UInt64(1)
        end
    end
    return new_cells
end

function packed_best_cell(p::PackedRefinementScratch{N,W,I})::Int where {N,W,I<:Unsigned}
    ns = p.non_singletons
    ns_count = packed_popcount(ns)
    max_possible = min(ns_count, p.max_out_degree)
    ns_verts = p.non_singleton_vertices
    start_masks = p.start_masks
    out_rows = p.out_rows
    best = 0
    best_count = -1
    best_size = typemax(Int)
    @inbounds for wi in 0:(N - 1)
        w = packed_word(ns, wi)
        base = wi * 64 + 1
        while !iszero(w)
            start = trailing_zeros(w) + base
            w &= w - UInt64(1)
            smask = start_masks[start]
            sz = packed_popcount(smask)
            v = packed_first_bit(smask)
            nbrs = out_rows[v]
            touched = packed_and(nbrs, ns_verts)
            t_cnt = packed_popcount(touched)
            t_cnt < best_count + Int(sz >= best_size) && continue
            cand = ns_count <= t_cnt ? ns : packed_touched_starts(p, touched)
            cnt = 0
            for ci in 0:(N - 1)
                cw = packed_word(cand, ci)
                cbase = ci * 64 + 1
                while !iszero(cw)
                    c = start_masks[trailing_zeros(cw) + cbase]
                    cw &= cw - UInt64(1)
                    h = packed_and(c, nbrs)
                    cnt += !packed_is_zero(h) && h != c
                end
            end
            if cnt > best_count || (cnt == best_count && sz < best_size)
                best_count = cnt
                best_size = sz
                best = start
                best_count >= max_possible && best_size == 2 && return best
            end
        end
    end
    return best
end

@noinline function packed_refine_init!(
    workspace::DirectedCanonicalizationWorkspace,
    p::PackedRefinementScratch{N,W,I},
    n::Int,
    depth::Int,
)::Nothing where {N,W,I<:Unsigned}
    z = packed_zero(W)
    root_colors = workspace.root_colors
    num_colors = 0
    @inbounds for v in 1:n
        num_colors = max(num_colors, root_colors[v])
    end
    if num_colors == 1
        @inbounds p.frag_masks[1] = packed_all_mask(W, n)
    else
        @inbounds for c in 1:num_colors
            p.frag_masks[c] = z
        end
        frag_view = packed_word_view(p.frag_masks)
        @inbounds for v in 1:n
            c = root_colors[v]
            v0 = v - 1
            packed_or_word_bit!(frag_view, c, v0 >> 6, v0 & 63, Val(N))
        end
    end
    cell_starts = z
    non_singletons = z
    ns_verts = z
    queued = z
    queued_singletons = z
    pos = 1
    @inbounds for c in 1:num_colors
        m = p.frag_masks[c]
        sz = packed_popcount(m)
        sbit = packed_bit(W, pos)
        cell_starts = packed_or(cell_starts, sbit)
        queued = packed_or(queued, sbit)
        p.start_masks[pos] = m
        if sz == 1
            queued_singletons = packed_or(queued_singletons, sbit)
            p.vertex_start[packed_first_bit(m)] = I(pos - 1)
        else
            non_singletons = packed_or(non_singletons, sbit)
            ns_verts = packed_or(ns_verts, m)
            packed_set_vertex_start!(p.vertex_start, m, I(pos - 1))
        end
        pos += sz
    end
    p.cell_starts = cell_starts
    p.non_singletons = non_singletons
    p.non_singleton_vertices = ns_verts
    if num_colors == 1 && n > 1
        out_rows = p.out_rows
        in_rows = p.in_rows
        sym = p.symmetric
        d0_out = packed_popcount(@inbounds out_rows[1])
        d0_in = sym ? 0 : packed_popcount(@inbounds in_rows[1])
        regular = true
        @inbounds for v in 2:n
            if packed_popcount(out_rows[v]) != d0_out ||
                (!sym && packed_popcount(in_rows[v]) != d0_in)
                regular = false
                break
            end
        end
        if regular
            queued = z
            queued_singletons = z
        end
    end
    p.queued = queued
    p.queued_singletons = queued_singletons
    p.undo_top = 0
    p.num_cells = num_colors
    return nothing
end

function packed_refine!(
    workspace::DirectedCanonicalizationWorkspace,
    p::PackedRefinementScratch{N,W,I},
    n::Int,
    depth::Int,
    target_start::Int,
    compute_target::Bool=true,
    record_trace::Bool=compute_target,
    probe_vs_best::Bool=false,
)::Nothing where {N,W,I<:Unsigned}
    if depth == 1 || iszero(target_start)
        packed_refine_init!(workspace, p, n, depth)
    else
        packed_ensure_depth!(p, depth)
        @inbounds begin
            p.undo_mark[depth] = p.undo_top
            p.cell_starts_stack[depth] = p.cell_starts
            p.non_singletons_stack[depth] = p.non_singletons
            p.ns_verts_stack[depth] = p.non_singleton_vertices
            p.cells_stack[depth] = p.num_cells
            copyto!(p.vertex_start_stack, (depth - 1) * p.cap + 1, p.vertex_start, 1, n)
            chosen = workspace.current_path[depth - 1]
            old_mask = p.start_masks[target_start]
            top = p.undo_top + 1
            p.undo_start[top] = I(target_start - 1)
            p.undo_mask[top] = old_mask
            p.undo_top = top

            v_bit = packed_bit(W, chosen)
            rest = packed_andnot(old_mask, v_bit)
            next_start = target_start + 1
            t_bit = packed_bit(W, target_start)
            n_bit = packed_bit(W, next_start)
            p.start_masks[target_start] = v_bit
            p.start_masks[next_start] = rest
            p.cell_starts = packed_or(p.cell_starts, n_bit)
            p.non_singletons = packed_andnot(p.non_singletons, t_bit)
            p.non_singleton_vertices = packed_andnot(p.non_singleton_vertices, v_bit)
            if packed_is_single_nonzero(rest)
                p.non_singleton_vertices = packed_andnot(p.non_singleton_vertices, rest)
                p.vertex_start[packed_first_bit(rest)] = I(next_start - 1)
            else
                p.non_singletons = packed_or(p.non_singletons, n_bit)
                packed_set_vertex_start!(p.vertex_start, rest, I(next_start - 1))
            end
            p.queued = t_bit
            p.queued_singletons = t_bit
            p.num_cells += 1
        end
    end

    symmetric = p.symmetric
    trace = UInt64(0xcbf29ce484222325)
    do_trace = record_trace && 2 <= depth <= TRACE_MAX_DEPTH && !iszero(target_start)
    use_trace = do_trace && (workspace.has_best || probe_vs_best)
    find_canon = workspace.find_canonical
    eq_first = use_trace && !probe_vs_best && @inbounds workspace.equal_first[depth - 1]
    vs_best = if probe_vs_best
        0
    elseif use_trace && find_canon
        @inbounds workspace.versus_best[depth - 1]
    else
        1
    end
    first_len =
        use_trace && !probe_vs_best ? (@inbounds workspace.first_trace_len[depth]) : 0
    cur_trace = workspace.cur_trace
    first_trace = workspace.first_trace
    best_trace = workspace.best_trace
    step_idx = 0
    aborted = false
    while !packed_is_zero(p.non_singletons)
        qs = p.queued_singletons
        if !packed_is_zero(qs)
            start = packed_first_bit(qs)
            sbit = packed_bit(W, start)
            p.queued_singletons = packed_andnot(qs, sbit)
            p.queued = packed_andnot(p.queued, sbit)
            delta = if symmetric
                packed_split_singleton_undirected!(p, start)
            else
                packed_split_singleton_directed!(p, start)
            end
        else
            q = p.queued
            packed_is_zero(q) && break
            start = packed_first_bit(q)
            p.queued = packed_andnot(q, packed_bit(W, start))
            delta = packed_split_multi!(p, start, n)
        end
        p.num_cells += delta
        if delta > 0
            trace =
                (trace ⊻ (start % UInt64) ⊻ packed_xor_words(p.cell_starts)) * 0x100000001b3
            if do_trace && step_idx < TRACE_MAX_STEPS - 1
                step_idx += 1
                step_sig =
                    (UInt64(1) << 63) | ((p.num_cells % UInt64) << 42) |
                    (trace & ((UInt64(1) << 42) - UInt64(1)))
                @inbounds cur_trace[step_idx, depth] = step_sig
                if use_trace
                    if eq_first && (
                        step_idx > first_len ||
                        @inbounds(first_trace[step_idx, depth]) != step_sig
                    )
                        eq_first = false
                    end
                    if iszero(vs_best)
                        bt = @inbounds best_trace[step_idx, depth]
                        if step_sig != bt
                            vs_best = step_sig > bt ? -1 : 1
                        end
                    end
                    if !eq_first && vs_best > 0
                        aborted = true
                        break
                    end
                end
            end
        end
    end

    if aborted
        workspace.trace_active = true
        workspace.trace_aborted = true
        p.target = 0
        workspace.refinement_rounds += 1
        return nothing
    end

    ns = p.non_singletons
    if packed_is_zero(ns)
        p.target = 0
        h = (trace ⊻ (n % UInt64)) * 0x100000001b3
        code_u = ((n % UInt64) << 42) | (h & ((UInt64(1) << 42) - UInt64(1)))
        p.code = reinterpret(Int, code_u)
    else
        h = packed_hash_words(trace, p.cell_starts)
        h = (h ⊻ (p.num_cells % UInt64)) * 0x100000001b3
        code_u = ((p.num_cells % UInt64) << 42) | (h & ((UInt64(1) << 42) - UInt64(1)))
        p.code = reinterpret(Int, code_u)
    end
    if do_trace
        step_idx += 1
        @inbounds cur_trace[step_idx, depth] = code_u
        @inbounds workspace.cur_trace_len[depth] = step_idx
        if use_trace
            if eq_first &&
                (step_idx != first_len || @inbounds(first_trace[step_idx, depth]) != code_u)
                eq_first = false
            end
            if iszero(vs_best)
                bt = @inbounds best_trace[step_idx, depth]
                if code_u != bt
                    vs_best = code_u > bt ? -1 : 1
                end
            end
            if !eq_first && vs_best > 0
                workspace.trace_active = true
                workspace.trace_aborted = true
                p.target = 0
                workspace.refinement_rounds += 1
                return nothing
            end
        end
        workspace.trace_active = true
        workspace.trace_aborted = false
        workspace.trace_eq_first = eq_first
        workspace.trace_vs_best = vs_best
    end
    if !packed_is_zero(ns)
        target = if !compute_target
            0
        elseif depth <= 100 &&
            !packed_is_single_nonzero(ns) &&
            packed_popcount(ns) <= packed_best_cell_limit(Val(N))
            packed_best_cell(p)
        else
            best = 0
            best_sz = typemax(Int)
            @inbounds for wi in 0:(N - 1)
                w = packed_word(ns, wi)
                base = wi * 64 + 1
                while !iszero(w)
                    start = trailing_zeros(w) + base
                    w &= w - UInt64(1)
                    sz = packed_popcount(p.start_masks[start])
                    if sz < best_sz
                        best = start
                        best_sz = sz
                        sz == 2 && break
                    end
                end
                best_sz == 2 && break
            end
            best
        end
        p.target = target
    end
    workspace.refinement_rounds += 1
    return nothing
end

# --- Width-specialized automorphism verification and leaf comparison ---

function packed_is_automorphism(
    p::PackedRefinementScratch{N,W,I}, current::Vector{Int}, reference::Vector{Int}, n::Int
)::Bool where {N,W<:Unsigned,I<:Unsigned}
    perm = p.perm
    perm_bit = p.frag_masks
    fixed_mask = packed_zero(W)
    @inbounds for pos in 1:n
        src = current[pos]
        dst = reference[pos]
        perm[src] = dst
        dbit = packed_bit(W, dst)
        perm_bit[src] = dbit
        src == dst && (fixed_mask |= dbit)
    end
    all_mask = packed_all_mask(W, n)
    moved_mask = all_mask & ~fixed_mask
    out_rows = p.out_rows
    if p.symmetric
        @inbounds for wi in 0:(N - 1)
            ms = packed_word(moved_mask, wi)
            sbase = wi * 64 + 1
            while !iszero(ms)
                tz = trailing_zeros(ms)
                source = tz + sbase
                ms &= ms - UInt64(1)
                image = perm[source]
                row_s = out_rows[source]
                row_i = out_rows[image]
                count_ones(row_s) == count_ones(row_i) || return false
                (row_s & fixed_mask) == (row_i & fixed_mask) || return false
                upper = ~((UInt64(1) << tz) - UInt64(1))
                mw = packed_word(row_s, wi) & packed_word(moved_mask, wi) & upper
                while !iszero(mw)
                    t = trailing_zeros(mw) + sbase
                    mw &= mw - UInt64(1)
                    iszero(row_i & perm_bit[t]) && return false
                end
                for ti in (wi + 1):(N - 1)
                    mw2 = packed_word(row_s, ti) & packed_word(moved_mask, ti)
                    tbase = ti * 64 + 1
                    while !iszero(mw2)
                        t = trailing_zeros(mw2) + tbase
                        mw2 &= mw2 - UInt64(1)
                        iszero(row_i & perm_bit[t]) && return false
                    end
                end
            end
        end
    else
        in_rows = p.in_rows
        @inbounds for wi in 0:(N - 1)
            ms = packed_word(moved_mask, wi)
            sbase = wi * 64 + 1
            while !iszero(ms)
                source = trailing_zeros(ms) + sbase
                ms &= ms - UInt64(1)
                image = perm[source]
                row_s = out_rows[source]
                row_i = out_rows[image]
                count_ones(row_s) == count_ones(row_i) || return false
                (row_s & fixed_mask) == (row_i & fixed_mask) || return false
                (in_rows[source] & fixed_mask) == (in_rows[image] & fixed_mask) ||
                    return false
                for ti in 0:(N - 1)
                    mw = packed_word(row_s, ti) & packed_word(moved_mask, ti)
                    tbase = ti * 64 + 1
                    while !iszero(mw)
                        t = trailing_zeros(mw) + tbase
                        mw &= mw - UInt64(1)
                        iszero(row_i & perm_bit[t]) && return false
                    end
                end
            end
        end
    end
    return true
end

@inline function packed_build_permutation_fixed!(
    p::PackedRefinementScratch{N,NTuple{N,UInt64},I},
    current::Vector{Int},
    reference::Vector{Int},
    n::Int,
)::NTuple{N,UInt64} where {N,I<:Unsigned}
    perm = p.perm
    perm_word = p.cur_pos
    perm_mask = p.keys
    wb = p.word_buf
    @inbounds begin
        for wi in 1:N
            wb[wi] = UInt64(0)
        end
        for pos in 1:n
            src = current[pos]
            dst = reference[pos]
            perm[src] = dst
            d0 = dst - 1
            w = (d0 >> 6) + 1
            b = UInt64(1) << (d0 & 63)
            perm_word[src] = w
            perm_mask[src] = reinterpret(Int, b)
            src == dst && (wb[w] |= b)
        end
        return ntuple(i -> @inbounds(wb[i]), Val(N))
    end
end

@inline function packed_is_automorphism_words(
    p::PackedRefinementScratch{N,W,I}, fixed_mask::W, all_mask::W
)::Bool where {N,W,I<:Unsigned}
    perm = p.perm
    perm_word = p.cur_pos
    perm_mask = p.keys
    moved_mask = packed_andnot(all_mask, fixed_mask)
    out_rows = p.out_rows
    if p.symmetric
        @inbounds for wi in 0:(N - 1)
            ms = moved_mask[wi + 1]
            sbase = wi * 64 + 1
            while !iszero(ms)
                tz = trailing_zeros(ms)
                source = tz + sbase
                ms &= ms - UInt64(1)
                image = perm[source]
                row_s = out_rows[source]
                row_i = out_rows[image]
                packed_popcount(row_s) == packed_popcount(row_i) || return false
                packed_and(row_s, fixed_mask) == packed_and(row_i, fixed_mask) ||
                    return false
                upper = ~((UInt64(1) << tz) - UInt64(1))
                mw = row_s[wi + 1] & moved_mask[wi + 1] & upper
                while !iszero(mw)
                    t = trailing_zeros(mw) + sbase
                    mw &= mw - UInt64(1)
                    iszero(row_i[perm_word[t]] & reinterpret(UInt64, perm_mask[t])) &&
                        return false
                end
                for ti in (wi + 1):(N - 1)
                    mw2 = row_s[ti + 1] & moved_mask[ti + 1]
                    tbase = ti * 64 + 1
                    while !iszero(mw2)
                        t = trailing_zeros(mw2) + tbase
                        mw2 &= mw2 - UInt64(1)
                        iszero(row_i[perm_word[t]] & reinterpret(UInt64, perm_mask[t])) &&
                            return false
                    end
                end
            end
        end
    else
        in_rows = p.in_rows
        @inbounds for wi in 0:(N - 1)
            ms = moved_mask[wi + 1]
            sbase = wi * 64 + 1
            while !iszero(ms)
                source = trailing_zeros(ms) + sbase
                ms &= ms - UInt64(1)
                image = perm[source]
                row_s = out_rows[source]
                row_i = out_rows[image]
                packed_popcount(row_s) == packed_popcount(row_i) || return false
                packed_and(row_s, fixed_mask) == packed_and(row_i, fixed_mask) ||
                    return false
                packed_and(in_rows[source], fixed_mask) ==
                packed_and(in_rows[image], fixed_mask) || return false
                for ti in 0:(N - 1)
                    mw = row_s[ti + 1] & moved_mask[ti + 1]
                    tbase = ti * 64 + 1
                    while !iszero(mw)
                        t = trailing_zeros(mw) + tbase
                        mw &= mw - UInt64(1)
                        iszero(row_i[perm_word[t]] & reinterpret(UInt64, perm_mask[t])) &&
                            return false
                    end
                end
            end
        end
    end
    return true
end

function packed_is_automorphism(
    p::PackedRefinementScratch{N,NTuple{N,UInt64},I},
    current::Vector{Int},
    reference::Vector{Int},
    n::Int,
)::Bool where {N,I<:Unsigned}
    fixed_mask = packed_build_permutation_fixed!(p, current, reference, n)
    return packed_is_automorphism_words(p, fixed_mask, packed_all_mask(NTuple{N,UInt64}, n))
end

function packed_leaf_compare(
    p::PackedRefinementScratch{N,W,I}, current::Vector{Int}, reference::Vector{Int}, n::Int
)::Int where {N,W<:Unsigned,I<:Unsigned}
    cur_pos = p.cur_pos
    ref_pos = p.ref_pos
    @inbounds for pos in 1:n
        cur_pos[current[pos]] = pos
        ref_pos[reference[pos]] = pos
    end
    out_rows = p.out_rows
    @inbounds for i in 1:n
        rc = out_rows[current[i]]
        rr = out_rows[reference[i]]
        cm = packed_zero(W)
        for wi in 0:(N - 1)
            w = packed_word(rc, wi)
            vbase = wi * 64 + 1
            while !iszero(w)
                cm |= packed_bit(W, cur_pos[trailing_zeros(w) + vbase])
                w &= w - UInt64(1)
            end
        end
        rm = packed_zero(W)
        for wi in 0:(N - 1)
            w = packed_word(rr, wi)
            vbase = wi * 64 + 1
            while !iszero(w)
                rm |= packed_bit(W, ref_pos[trailing_zeros(w) + vbase])
                w &= w - UInt64(1)
            end
        end
        diff = cm ⊻ rm
        iszero(diff) && continue
        col = packed_first_bit(diff)
        return iszero(cm & packed_bit(W, col)) ? -1 : 1
    end
    return 0
end

function packed_leaf_compare(
    p::PackedRefinementScratch{N,NTuple{N,UInt64},I},
    current::Vector{Int},
    reference::Vector{Int},
    n::Int,
)::Int where {N,I<:Unsigned}
    cur_pos = p.cur_pos
    ref_pos = p.ref_pos
    @inbounds for pos in 1:n
        cur_pos[current[pos]] = pos
        ref_pos[reference[pos]] = pos
    end
    out_rows = p.out_rows
    row_cur = p.row_cur
    row_ref = p.row_ref
    @inbounds for i in 1:n
        rc = out_rows[current[i]]
        rr = out_rows[reference[i]]
        for wi in 1:N
            row_cur[wi] = UInt64(0)
            row_ref[wi] = UInt64(0)
        end
        for wi in 0:(N - 1)
            w = rc[wi + 1]
            vbase = wi * 64 + 1
            while !iszero(w)
                c0 = cur_pos[trailing_zeros(w) + vbase] - 1
                w &= w - UInt64(1)
                row_cur[(c0 >> 6) + 1] |= UInt64(1) << (c0 & 63)
            end
        end
        for wi in 0:(N - 1)
            w = rr[wi + 1]
            vbase = wi * 64 + 1
            while !iszero(w)
                c0 = ref_pos[trailing_zeros(w) + vbase] - 1
                w &= w - UInt64(1)
                row_ref[(c0 >> 6) + 1] |= UInt64(1) << (c0 & 63)
            end
        end
        for wi in 1:N
            d = row_cur[wi] ⊻ row_ref[wi]
            if !iszero(d)
                return iszero(row_cur[wi] & (UInt64(1) << trailing_zeros(d))) ? -1 : 1
            end
        end
    end
    return 0
end

# --- Search engine hooks for `DirectedPackedRefine` ---

directed_node_codes(::DirectedPackedRefine)::Bool = true
@inline directed_supports_walks(::DirectedPackedRefine)::Bool = true

@inline function directed_walk_step!(
    refine::DirectedPackedRefine{N,W,I},
    workspace::DirectedCanonicalizationWorkspace,
    graph::G,
    child_depth::Int,
    target_start::Int,
)::Tuple{Int,Bool} where {N,W,I<:Unsigned,G}
    p = refine.p
    packed_refine!(
        workspace, p, graph.num_vertices, child_depth, target_start, false, false
    )
    return (p.code, packed_is_zero(p.non_singletons))
end

@inline function directed_probe_trace!(
    refine::DirectedPackedRefine{N,W,I},
    workspace::DirectedCanonicalizationWorkspace,
    graph::G,
    child_depth::Int,
    target_start::Int,
    abort_vs_best::Bool,
)::Nothing where {N,W,I<:Unsigned,G}
    packed_refine!(
        workspace,
        refine.p,
        graph.num_vertices,
        child_depth,
        target_start,
        false,
        true,
        abort_vs_best,
    )
    return nothing
end

@inline function directed_walk_cell_size(
    refine::DirectedPackedRefine{N,W,I}, target_start::Int
)::Int where {N,W,I<:Unsigned}
    p = refine.p
    packed_is_zero(packed_and(p.cell_starts, packed_bit(W, target_start))) && return 0
    return packed_popcount(@inbounds p.start_masks[target_start])
end

@inline function directed_walk_pick_member(
    refine::DirectedPackedRefine{N,W,I}, target_start::Int, k::Int
)::Int where {N,W,I<:Unsigned}
    m = @inbounds refine.p.start_masks[target_start]
    rem = k
    for wi in 0:(N - 1)
        w = packed_word(m, wi)
        c = count_ones(w)
        if rem <= c
            for _ in 1:(rem - 1)
                w &= w - UInt64(1)
            end
            return trailing_zeros(w) + wi * 64 + 1
        end
        rem -= c
    end
    return packed_first_bit(m)
end

@inline function directed_walk_is_automorphism(
    refine::DirectedPackedRefine{N,W,I},
    workspace::DirectedCanonicalizationWorkspace,
    ::G,
    n::Int,
    reference::Vector{Int},
)::Bool where {N,W,I<:Unsigned,G}
    return packed_is_automorphism(refine.p, workspace.inverse_mapping, reference, n)
end

@inline function (refine::DirectedPackedRefine{N,W,I})(
    workspace::DirectedCanonicalizationWorkspace, graph::G, depth::Int, singleton_color::Int
)::Nothing where {N,W,I<:Unsigned,G}
    packed_refine!(workspace, refine.p, graph.num_vertices, depth, singleton_color)
    return nothing
end

@inline function directed_target(
    refine::DirectedPackedRefine, ::DirectedCanonicalizationWorkspace, ::G, ::Int
)::Int where {G}
    return refine.p.target
end

@inline function directed_node_code(
    refine::DirectedPackedRefine, ::DirectedCanonicalizationWorkspace, ::G, ::Int
)::Int where {G}
    return refine.p.code
end

@inline function directed_leaf_inverse!(
    refine::DirectedPackedRefine,
    workspace::DirectedCanonicalizationWorkspace,
    n::Int,
    ::Int,
)::Nothing
    masks = refine.p.start_masks
    inv = workspace.inverse_mapping
    @inbounds for pos in 1:n
        inv[pos] = packed_first_bit(masks[pos])
    end
    return nothing
end

@inline function directed_prepare_child!(
    ::DirectedPackedRefine,
    ::DirectedCanonicalizationWorkspace,
    ::Int,
    ::Int,
    ::Int,
    ::Int,
    ::Int,
)::Nothing
    return nothing
end

@inline function directed_restore_parent!(
    refine::DirectedPackedRefine, ::DirectedCanonicalizationWorkspace, child_depth::Int
)::Nothing
    p = refine.p
    @inbounds begin
        mark = p.undo_mark[child_depth]
        top = p.undo_top
        while top > mark
            p.start_masks[Int(p.undo_start[top]) + 1] = p.undo_mask[top]
            top -= 1
        end
        p.undo_top = mark
        p.cell_starts = p.cell_starts_stack[child_depth]
        p.non_singletons = p.non_singletons_stack[child_depth]
        p.non_singleton_vertices = p.ns_verts_stack[child_depth]
        p.num_cells = p.cells_stack[child_depth]
        copyto!(p.vertex_start, 1, p.vertex_start_stack, (child_depth - 1) * p.cap + 1, p.n)
    end
    return nothing
end

function directed_target_members!(
    refine::DirectedPackedRefine{N,W,I},
    workspace::DirectedCanonicalizationWorkspace,
    ::G,
    depth::Int,
    target_start::Int,
)::Int where {N,W,I<:Unsigned,G}
    mask = @inbounds refine.p.start_masks[target_start]
    base = @inbounds workspace.target_offsets[depth]
    total = packed_popcount(mask)
    ensure_target_capacity!(workspace, base + total)
    count = 0
    @inbounds for wi in 0:(N - 1)
        w = packed_word(mask, wi)
        vbase = wi * 64 + 1
        while !iszero(w)
            count += 1
            workspace.target_members[base + count] = trailing_zeros(w) + vbase
            w &= w - UInt64(1)
        end
    end
    @inbounds workspace.target_offsets[depth + 1] = base + count
    return count
end

function directed_leaf_hash(
    refine::DirectedPackedRefine{N,W,I},
    workspace::DirectedCanonicalizationWorkspace,
    graph::G,
)::UInt64 where {N,W,I<:Unsigned,G}
    p = refine.p
    n = graph.num_vertices
    inv = workspace.inverse_mapping
    pos = workspace.refined_colors
    @inbounds for c in 1:n
        pos[inv[c]] = c
    end
    h = UInt64(0xcbf29ce484222325)
    @inbounds for c in 1:n
        row = p.out_rows[inv[c]]
        s = UInt64(0)
        x = UInt64(0)
        for wi in 0:(N - 1)
            w = packed_word(row, wi)
            vbase = wi * 64 + 1
            while !iszero(w)
                v = trailing_zeros(w) + vbase
                w &= w - UInt64(1)
                k = (pos[v] % UInt64) * 0x9e3779b97f4a7c15
                s += k
                x ⊻= k
            end
        end
        h = (h ⊻ s ⊻ (x << 1)) * 0x100000001b3
    end
    return iszero(h) ? UInt64(1) : h
end

@inline function directed_twins(
    refine::DirectedPackedRefine{N,W,I}, ::G, left::Int, right::Int
)::Bool where {N,W,I<:Unsigned,G}
    left == right && return true
    p = refine.p
    lb = packed_bit(W, left)
    rb = packed_bit(W, right)
    @inbounds begin
        out_l = p.out_rows[left]
        out_r = p.out_rows[right]
        packed_is_zero(packed_and(out_l, lb)) == packed_is_zero(packed_and(out_r, rb)) ||
            return false
        packed_is_zero(packed_and(out_l, rb)) == packed_is_zero(packed_and(out_r, lb)) ||
            return false
        mask = packed_not(packed_or(lb, rb))
        packed_and(out_l, mask) == packed_and(out_r, mask) || return false
        if !p.symmetric
            in_l = p.in_rows[left]
            in_r = p.in_rows[right]
            packed_and(in_l, mask) == packed_and(in_r, mask) || return false
        end
    end
    return true
end

function directed_leaf_compare(
    refine::DirectedPackedRefine,
    workspace::DirectedCanonicalizationWorkspace,
    graph::G,
    ::Int,
    reference::Vector{Int},
)::Int where {G}
    p = refine.p
    n = graph.num_vertices
    current = workspace.inverse_mapping
    packed_is_automorphism(p, current, reference, n) && return 0
    return packed_leaf_compare(p, current, reference, n)
end

# --- Loaders and canonicalization driver ---

function packed_prepare_sparse!(
    p::Packed64RefinementScratch, rows::DirectedSparseRows, n::Int
)::Nothing
    out_rows = p.out_rows
    in_rows = p.in_rows
    out_offsets = rows.out_offsets
    out_targets = rows.out_targets
    if !rows.symmetric
        @inbounds for v in 1:n
            in_rows[v] = UInt64(0)
        end
    end
    max_deg = 0
    @inbounds for u in 1:n
        row = UInt64(0)
        lo = out_offsets[u]
        hi = out_offsets[u + 1] - 1
        deg = hi - lo + 1
        deg > max_deg && (max_deg = deg)
        if rows.symmetric
            for edge in lo:hi
                row |= UInt64(1) << (out_targets[edge] - 1)
            end
        else
            u_bit = UInt64(1) << (u - 1)
            for edge in lo:hi
                v = out_targets[edge]
                row |= UInt64(1) << (v - 1)
                in_rows[v] |= u_bit
            end
        end
        out_rows[u] = row
    end
    p.symmetric = rows.symmetric
    p.max_out_degree = max_deg
    p.n = n
    return nothing
end

function packed_prepare_sparse!(
    p::Packed128RefinementScratch, rows::DirectedSparseRows, n::Int
)::Nothing
    p.symmetric = rows.symmetric
    p.max_out_degree = rows.max_out_degree
    p.n = n
    if rows.bits_ready && rows.words == 2
        @inbounds for v in 1:n
            off = (v - 1) * 2
            p.out_rows[v] =
                UInt128(rows.out_bits[off + 1]) | (UInt128(rows.out_bits[off + 2]) << 64)
        end
        if !rows.symmetric
            @inbounds for v in 1:n
                off = (v - 1) * 2
                p.in_rows[v] =
                    UInt128(rows.in_bits[off + 1]) | (UInt128(rows.in_bits[off + 2]) << 64)
            end
        end
    else
        @inbounds for v in 1:n
            m = UInt128(0)
            for edge in rows.out_offsets[v]:(rows.out_offsets[v + 1] - 1)
                m |= packed_bit(UInt128, rows.out_targets[edge])
            end
            p.out_rows[v] = m
        end
        if !rows.symmetric
            @inbounds for v in 1:n
                m = UInt128(0)
                for edge in rows.in_offsets[v]:(rows.in_offsets[v + 1] - 1)
                    m |= packed_bit(UInt128, rows.in_sources[edge])
                end
                p.in_rows[v] = m
            end
        end
    end
    return nothing
end

@inline function packed_pack_bits(
    ::Type{NTuple{N,UInt64}}, bits::Vector{UInt64}, off::Int
)::NTuple{N,UInt64} where {N}
    return ntuple(i -> @inbounds(bits[off + i]), Val(N))
end

function packed_prepare_sparse!(
    p::PackedRefinementScratch{N,NTuple{N,UInt64},I}, rows::DirectedSparseRows, n::Int
)::Nothing where {N,I<:Unsigned}
    W = NTuple{N,UInt64}
    p.symmetric = rows.symmetric
    p.max_out_degree = rows.max_out_degree
    p.n = n
    out_rows = p.out_rows
    in_rows = p.in_rows
    if rows.bits_ready && rows.words == N
        ob = rows.out_bits
        @inbounds for v in 1:n
            out_rows[v] = packed_pack_bits(W, ob, (v - 1) * N)
        end
        if !rows.symmetric
            ib = rows.in_bits
            @inbounds for v in 1:n
                in_rows[v] = packed_pack_bits(W, ib, (v - 1) * N)
            end
        end
    else
        out_u64 = reinterpret(UInt64, out_rows)
        fill!(view(out_u64, 1:(N * n)), UInt64(0))
        @inbounds for v in 1:n
            base = (v - 1) * N
            for edge in rows.out_offsets[v]:(rows.out_offsets[v + 1] - 1)
                t0 = rows.out_targets[edge] - 1
                out_u64[base + (t0 >> 6) + 1] |= UInt64(1) << (t0 & 63)
            end
        end
        if !rows.symmetric
            in_u64 = reinterpret(UInt64, in_rows)
            fill!(view(in_u64, 1:(N * n)), UInt64(0))
            @inbounds for v in 1:n
                base = (v - 1) * N
                for edge in rows.in_offsets[v]:(rows.in_offsets[v + 1] - 1)
                    s0 = rows.in_sources[edge] - 1
                    in_u64[base + (s0 >> 6) + 1] |= UInt64(1) << (s0 & 63)
                end
            end
        end
    end
    return nothing
end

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

function write_directed_buffer_packed!(
    buffer::DirectedCanonicalizationBuffer,
    ::PackedRefinementScratch{N,W,I},
    n::Int,
    inverse_mapping::Vector{Int},
    automorphism_order::Int,
)::DirectedCanonicalizationBuffer where {N,W,I<:Unsigned}
    @inbounds for rank in 1:n
        old_v = inverse_mapping[rank]
        buffer.canonical_to_old[rank] = old_v
        buffer.old_to_canonical[old_v] = rank
    end
    buffer.automorphism_order = automorphism_order
    buffer.num_vertices = n
    return buffer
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
    return write_directed_buffer_packed!(
        buffer, p, n, workspace.best_inverse_mapping, directed_reported_order(workspace)
    )
end

# --- Parametric packed bitset McKay-DFS refinement kernel (N = 1, 2, 4, 8 words) ---

struct _PackedGraphRef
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

struct _DirectedPackedRefine{N,W,I<:Unsigned}
    p::PackedRefinementScratch{N,W,I}
end

# --- Width-specialized bitset primitives ---

@inline _pb_zero(::Type{UInt64})::UInt64 = UInt64(0)
@inline _pb_zero(::Type{UInt128})::UInt128 = UInt128(0)
@inline _pb_zero(::Type{Bit256})::Bit256 = (UInt64(0), UInt64(0), UInt64(0), UInt64(0))
@inline _pb_zero(::Type{Bit512})::Bit512 =
    (UInt64(0), UInt64(0), UInt64(0), UInt64(0), UInt64(0), UInt64(0), UInt64(0), UInt64(0))

@inline _pb_iszero(a::UInt64)::Bool = iszero(a)
@inline _pb_iszero(a::UInt128)::Bool = iszero(a)
@inline _pb_iszero(a::Bit256)::Bool = iszero(a[1] | a[2] | a[3] | a[4])
@inline _pb_iszero(a::Bit512)::Bool =
    iszero((a[1] | a[2] | a[3] | a[4]) | (a[5] | a[6] | a[7] | a[8]))

@inline _pb_and(a::UInt64, b::UInt64)::UInt64 = a & b
@inline _pb_and(a::UInt128, b::UInt128)::UInt128 = a & b
@inline _pb_and(a::Bit256, b::Bit256)::Bit256 =
    (a[1] & b[1], a[2] & b[2], a[3] & b[3], a[4] & b[4])
@inline _pb_and(a::Bit512, b::Bit512)::Bit512 = (
    a[1] & b[1],
    a[2] & b[2],
    a[3] & b[3],
    a[4] & b[4],
    a[5] & b[5],
    a[6] & b[6],
    a[7] & b[7],
    a[8] & b[8],
)

@inline _pb_or(a::UInt64, b::UInt64)::UInt64 = a | b
@inline _pb_or(a::UInt128, b::UInt128)::UInt128 = a | b
@inline _pb_or(a::Bit256, b::Bit256)::Bit256 =
    (a[1] | b[1], a[2] | b[2], a[3] | b[3], a[4] | b[4])
@inline _pb_or(a::Bit512, b::Bit512)::Bit512 = (
    a[1] | b[1],
    a[2] | b[2],
    a[3] | b[3],
    a[4] | b[4],
    a[5] | b[5],
    a[6] | b[6],
    a[7] | b[7],
    a[8] | b[8],
)

@inline _pb_xor(a::UInt64, b::UInt64)::UInt64 = a ⊻ b
@inline _pb_xor(a::UInt128, b::UInt128)::UInt128 = a ⊻ b
@inline _pb_xor(a::Bit256, b::Bit256)::Bit256 =
    (a[1] ⊻ b[1], a[2] ⊻ b[2], a[3] ⊻ b[3], a[4] ⊻ b[4])
@inline _pb_xor(a::Bit512, b::Bit512)::Bit512 = (
    a[1] ⊻ b[1],
    a[2] ⊻ b[2],
    a[3] ⊻ b[3],
    a[4] ⊻ b[4],
    a[5] ⊻ b[5],
    a[6] ⊻ b[6],
    a[7] ⊻ b[7],
    a[8] ⊻ b[8],
)

@inline _pb_not(a::UInt64)::UInt64 = ~a
@inline _pb_not(a::UInt128)::UInt128 = ~a
@inline _pb_not(a::Bit256)::Bit256 = (~a[1], ~a[2], ~a[3], ~a[4])
@inline _pb_not(a::Bit512)::Bit512 =
    (~a[1], ~a[2], ~a[3], ~a[4], ~a[5], ~a[6], ~a[7], ~a[8])

@inline _pb_andnot(a::UInt64, b::UInt64)::UInt64 = a & ~b
@inline _pb_andnot(a::UInt128, b::UInt128)::UInt128 = a & ~b
@inline _pb_andnot(a::Bit256, b::Bit256)::Bit256 =
    (a[1] & ~b[1], a[2] & ~b[2], a[3] & ~b[3], a[4] & ~b[4])
@inline _pb_andnot(a::Bit512, b::Bit512)::Bit512 = (
    a[1] & ~b[1],
    a[2] & ~b[2],
    a[3] & ~b[3],
    a[4] & ~b[4],
    a[5] & ~b[5],
    a[6] & ~b[6],
    a[7] & ~b[7],
    a[8] & ~b[8],
)

@inline _pb_popcnt(a::UInt64)::Int = count_ones(a)
@inline _pb_popcnt(a::UInt128)::Int = count_ones(a)
@inline _pb_popcnt(a::Bit256)::Int =
    count_ones(a[1]) + count_ones(a[2]) + count_ones(a[3]) + count_ones(a[4])
@inline _pb_popcnt(a::Bit512)::Int =
    (count_ones(a[1]) + count_ones(a[2]) + count_ones(a[3]) + count_ones(a[4])) +
    (count_ones(a[5]) + count_ones(a[6]) + count_ones(a[7]) + count_ones(a[8]))

# True iff nonzero mask `a` has exactly one set bit.
@inline _pb_issingle_nz(a::UInt64)::Bool = iszero(a & (a - UInt64(1)))
@inline _pb_issingle_nz(a::UInt128)::Bool = iszero(a & (a - UInt128(1)))
@inline _pb_issingle_nz(a::Bit256)::Bool = _pb_popcnt(a) == 1
@inline _pb_issingle_nz(a::Bit512)::Bool = _pb_popcnt(a) == 1

@inline function _pb_has_deg1(p::PackedRefinementScratch{N,W,I}, n::Int)::Bool where {N,W,I}
    rows = p.out_rows
    @inbounds for v in 1:n
        r = rows[v]
        if !_pb_iszero(r) && _pb_issingle_nz(r)
            return true
        end
    end
    return false
end

# Single-bit mask for 0-based `idx`.
@inline _pb_bit0(::Type{UInt64}, idx::Int)::UInt64 = UInt64(1) << (idx & 63)

@inline function _pb_bit0(::Type{UInt128}, idx::Int)::UInt128
    bit = UInt64(1) << (idx & 63)
    lo = ifelse(idx < 64, bit, UInt64(0))
    hi = ifelse(idx < 64, UInt64(0), bit)
    return (UInt128(hi) << 64) | UInt128(lo)
end

@inline function _pb_bit0(::Type{Bit256}, idx::Int)::Bit256
    w = idx >> 6
    bit = UInt64(1) << (idx & 63)
    return (
        ifelse(w == 0, bit, UInt64(0)),
        ifelse(w == 1, bit, UInt64(0)),
        ifelse(w == 2, bit, UInt64(0)),
        ifelse(w == 3, bit, UInt64(0)),
    )
end

@inline function _pb_bit0(::Type{Bit512}, idx::Int)::Bit512
    w = idx >> 6
    bit = UInt64(1) << (idx & 63)
    return (
        ifelse(w == 0, bit, UInt64(0)),
        ifelse(w == 1, bit, UInt64(0)),
        ifelse(w == 2, bit, UInt64(0)),
        ifelse(w == 3, bit, UInt64(0)),
        ifelse(w == 4, bit, UInt64(0)),
        ifelse(w == 5, bit, UInt64(0)),
        ifelse(w == 6, bit, UInt64(0)),
        ifelse(w == 7, bit, UInt64(0)),
    )
end

# Single-bit mask for 1-based `v`.
@inline _pb_bit(::Type{UInt64}, v::Int)::UInt64 = _pb_bit0(UInt64, (v - 1) & 63)
@inline _pb_bit(::Type{UInt128}, v::Int)::UInt128 = _pb_bit0(UInt128, (v - 1) & 127)
@inline _pb_bit(::Type{Bit256}, v::Int)::Bit256 = _pb_bit0(Bit256, (v - 1) & 255)
@inline _pb_bit(::Type{Bit512}, v::Int)::Bit512 = _pb_bit0(Bit512, (v - 1) & 511)

# Lowest set bit index (1-based) of nonzero mask `m`.
@inline _pb_first_bit(m::UInt64)::Int = trailing_zeros(m) + 1

@inline function _pb_first_bit(m::UInt128)::Int
    lo = m % UInt64
    return iszero(lo) ? trailing_zeros((m >> 64) % UInt64) + 65 : trailing_zeros(lo) + 1
end

@inline function _pb_first_bit(m::Bit256)::Int
    !iszero(m[1]) && return trailing_zeros(m[1]) + 1
    !iszero(m[2]) && return trailing_zeros(m[2]) + 65
    !iszero(m[3]) && return trailing_zeros(m[3]) + 129
    return trailing_zeros(m[4]) + 193
end

@inline function _pb_first_bit(m::Bit512)::Int
    !iszero(m[1]) && return trailing_zeros(m[1]) + 1
    !iszero(m[2]) && return trailing_zeros(m[2]) + 65
    !iszero(m[3]) && return trailing_zeros(m[3]) + 129
    !iszero(m[4]) && return trailing_zeros(m[4]) + 193
    !iszero(m[5]) && return trailing_zeros(m[5]) + 257
    !iszero(m[6]) && return trailing_zeros(m[6]) + 321
    !iszero(m[7]) && return trailing_zeros(m[7]) + 385
    return trailing_zeros(m[8]) + 449
end

@inline _pb_clear_first_bit(m::UInt64)::UInt64 = m & (m - UInt64(1))
@inline _pb_clear_first_bit(m::UInt128)::UInt128 = m & (m - UInt128(1))

@inline function _pb_clear_first_bit(m::Bit256)::Bit256
    !iszero(m[1]) && return (m[1] & (m[1] - UInt64(1)), m[2], m[3], m[4])
    !iszero(m[2]) && return (m[1], m[2] & (m[2] - UInt64(1)), m[3], m[4])
    !iszero(m[3]) && return (m[1], m[2], m[3] & (m[3] - UInt64(1)), m[4])
    return (m[1], m[2], m[3], m[4] & (m[4] - UInt64(1)))
end

@inline function _pb_clear_first_bit(m::Bit512)::Bit512
    !iszero(m[1]) &&
        return (m[1] & (m[1] - UInt64(1)), m[2], m[3], m[4], m[5], m[6], m[7], m[8])
    !iszero(m[2]) &&
        return (m[1], m[2] & (m[2] - UInt64(1)), m[3], m[4], m[5], m[6], m[7], m[8])
    !iszero(m[3]) &&
        return (m[1], m[2], m[3] & (m[3] - UInt64(1)), m[4], m[5], m[6], m[7], m[8])
    !iszero(m[4]) &&
        return (m[1], m[2], m[3], m[4] & (m[4] - UInt64(1)), m[5], m[6], m[7], m[8])
    !iszero(m[5]) &&
        return (m[1], m[2], m[3], m[4], m[5] & (m[5] - UInt64(1)), m[6], m[7], m[8])
    !iszero(m[6]) &&
        return (m[1], m[2], m[3], m[4], m[5], m[6] & (m[6] - UInt64(1)), m[7], m[8])
    !iszero(m[7]) &&
        return (m[1], m[2], m[3], m[4], m[5], m[6], m[7] & (m[7] - UInt64(1)), m[8])
    return (m[1], m[2], m[3], m[4], m[5], m[6], m[7], m[8] & (m[8] - UInt64(1)))
end

@inline function _pb_word_mask(n::Int, lo::Int)::UInt64
    if n >= lo + 64
        return typemax(UInt64)
    elseif n <= lo
        return UInt64(0)
    else
        return (UInt64(1) << (n - lo)) - UInt64(1)
    end
end

@inline function _pb_all_mask(::Type{UInt64}, n::Int)::UInt64
    return n == 64 ? typemax(UInt64) : (UInt64(1) << n) - UInt64(1)
end

@inline function _pb_all_mask(::Type{UInt128}, n::Int)::UInt128
    return n == 128 ? typemax(UInt128) : (UInt128(1) << n) - UInt128(1)
end

@inline function _pb_all_mask(::Type{Bit256}, n::Int)::Bit256
    return (
        _pb_word_mask(n, 0),
        _pb_word_mask(n, 64),
        _pb_word_mask(n, 128),
        _pb_word_mask(n, 192),
    )
end

@inline function _pb_all_mask(::Type{Bit512}, n::Int)::Bit512
    return (
        _pb_word_mask(n, 0),
        _pb_word_mask(n, 64),
        _pb_word_mask(n, 128),
        _pb_word_mask(n, 192),
        _pb_word_mask(n, 256),
        _pb_word_mask(n, 320),
        _pb_word_mask(n, 384),
        _pb_word_mask(n, 448),
    )
end

# 0-based word extraction for loops `for wi in 0:(N - 1)`.
@inline _pb_word(m::UInt64, ::Int)::UInt64 = m
@inline _pb_word(m::UInt128, wi::Int)::UInt64 =
    wi == 0 ? (m % UInt64) : ((m >> 64) % UInt64)
@inline _pb_word(m::Bit256, wi::Int)::UInt64 = @inbounds m[wi + 1]
@inline _pb_word(m::Bit512, wi::Int)::UInt64 = @inbounds m[wi + 1]

# Word-level bit update for `Vector{W}` buckets/fragments without full-tuple reload for N >= 4.
@inline _pb_word_view(v::Vector{UInt64}) = v
@inline _pb_word_view(v::Vector{UInt128}) = v
@inline _pb_word_view(v::Vector{Bit256}) = reinterpret(UInt64, v)
@inline _pb_word_view(v::Vector{Bit512}) = reinterpret(UInt64, v)

@inline function _pb_or_word_bit!(
    v::Vector{UInt64}, idx::Int, ::Int, tz::Int, ::Val{1}
)::Nothing
    @inbounds v[idx] |= UInt64(1) << tz
    return nothing
end

@inline function _pb_or_word_bit!(
    v::Vector{UInt128}, idx::Int, wi::Int, tz::Int, ::Val{2}
)::Nothing
    @inbounds v[idx] |=
        wi == 0 ? UInt128(UInt64(1) << tz) : (UInt128(UInt64(1) << tz) << 64)
    return nothing
end

@inline function _pb_or_word_bit!(
    v::AbstractVector{UInt64}, idx::Int, wi::Int, tz::Int, ::Val{N}
)::Nothing where {N}
    @inbounds v[(idx - 1) * N + wi + 1] |= UInt64(1) << tz
    return nothing
end

@inline _pb_xor_words(a::UInt64)::UInt64 = a
@inline _pb_xor_words(a::UInt128)::UInt64 = (a % UInt64) ⊻ ((a >> 64) % UInt64)
@inline _pb_xor_words(a::Bit256)::UInt64 = a[1] ⊻ a[2] ⊻ a[3] ⊻ a[4]
@inline _pb_xor_words(a::Bit512)::UInt64 =
    (a[1] ⊻ a[2] ⊻ a[3] ⊻ a[4]) ⊻ (a[5] ⊻ a[6] ⊻ a[7] ⊻ a[8])

@inline _pb_hash_words(h::UInt64, a::UInt64)::UInt64 = (h ⊻ a) * 0x100000001b3

@inline function _pb_hash_words(h::UInt64, a::UInt128)::UInt64
    h = (h ⊻ (a % UInt64)) * 0x100000001b3
    return (h ⊻ ((a >> 64) % UInt64)) * 0x100000001b3
end

@inline function _pb_hash_words(h::UInt64, a::Bit256)::UInt64
    h = (h ⊻ a[1]) * 0x100000001b3
    h = (h ⊻ a[2]) * 0x100000001b3
    h = (h ⊻ a[3]) * 0x100000001b3
    return (h ⊻ a[4]) * 0x100000001b3
end

@inline function _pb_hash_words(h::UInt64, a::Bit512)::UInt64
    h = (h ⊻ a[1]) * 0x100000001b3
    h = (h ⊻ a[2]) * 0x100000001b3
    h = (h ⊻ a[3]) * 0x100000001b3
    h = (h ⊻ a[4]) * 0x100000001b3
    h = (h ⊻ a[5]) * 0x100000001b3
    h = (h ⊻ a[6]) * 0x100000001b3
    h = (h ⊻ a[7]) * 0x100000001b3
    return (h ⊻ a[8]) * 0x100000001b3
end

@inline _pb_best_cell_limit(::Val{1})::Int = 64
@inline _pb_best_cell_limit(::Val{2})::Int = 64
@inline _pb_best_cell_limit(::Val{4})::Int = 32
@inline _pb_best_cell_limit(::Val{8})::Int = 32

# --- Scratch constructor and lazy depth stack ---

function PackedRefinementScratch{N,W,I}(capacity::Integer) where {N,W,I<:Unsigned}
    max_cap = 64 * N
    min_cap = N == 1 ? 0 : 32 * N
    c = Int(capacity)
    cap = c > min_cap ? min(c, max_cap) : 0
    z = _pb_zero(W)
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
        fill(z, cap),
        fill(z, cap),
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
        fill(z, cap),
        zeros(I, cap),
        fill(z, init_depth),
        fill(z, init_depth),
        fill(z, init_depth),
        zeros(Int, init_depth),
        zeros(Int, init_depth),
        zeros(I, cap * init_depth),
        zeros(I, cap),
        fill(z, cap),
        0,
        0,
        zeros(Int, cap),
        zeros(Int, cap),
        fill(z, cap),
        fill(z, cap + 1),
        zeros(Int, cap),
        zeros(Int, cap),
        zeros(Int, cap),
        N == 8 ? zeros(UInt64, 8) : UInt64[],
        N == 8 ? zeros(UInt64, 8) : UInt64[],
        N == 8 ? zeros(UInt64, 8) : UInt64[],
        0,
        0,
    )
end

function _pb_ensure_depth!(
    p::PackedRefinementScratch{N,W,I}, depth::Int
)::Nothing where {N,W,I<:Unsigned}
    depth <= p.stack_depth && return nothing
    new_depth = min(p.cap + 2, max(depth + 8, p.stack_depth * 2))
    old = p.stack_depth
    z = _pb_zero(W)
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

@inline function _pb_set_vertex_start!(
    vertex_start::Vector{I}, mask::UInt64, start0::I
)::Nothing where {I<:Unsigned}
    @inbounds while !iszero(mask)
        vertex_start[trailing_zeros(mask) + 1] = start0
        mask &= mask - UInt64(1)
    end
    return nothing
end

@inline function _pb_set_vertex_start!(
    vertex_start::Vector{I}, mask::UInt128, start0::I
)::Nothing where {I<:Unsigned}
    lo = mask % UInt64
    @inbounds while !iszero(lo)
        vertex_start[trailing_zeros(lo) + 1] = start0
        lo &= lo - UInt64(1)
    end
    hi = (mask >> 64) % UInt64
    @inbounds while !iszero(hi)
        vertex_start[trailing_zeros(hi) + 65] = start0
        hi &= hi - UInt64(1)
    end
    return nothing
end

@inline function _pb_set_vertex_start!(
    vertex_start::Vector{I}, mask::Bit256, start0::I
)::Nothing where {I<:Unsigned}
    w1, w2, w3, w4 = mask
    @inbounds while !iszero(w1)
        vertex_start[trailing_zeros(w1) + 1] = start0
        w1 &= w1 - UInt64(1)
    end
    @inbounds while !iszero(w2)
        vertex_start[trailing_zeros(w2) + 65] = start0
        w2 &= w2 - UInt64(1)
    end
    @inbounds while !iszero(w3)
        vertex_start[trailing_zeros(w3) + 129] = start0
        w3 &= w3 - UInt64(1)
    end
    @inbounds while !iszero(w4)
        vertex_start[trailing_zeros(w4) + 193] = start0
        w4 &= w4 - UInt64(1)
    end
    return nothing
end

@inline function _pb_set_vertex_start!(
    vertex_start::Vector{I}, mask::Bit512, start0::I
)::Nothing where {I<:Unsigned}
    @inbounds for wi in 0:7
        w = mask[wi + 1]
        base = wi * 64 + 1
        while !iszero(w)
            vertex_start[trailing_zeros(w) + base] = start0
            w &= w - UInt64(1)
        end
    end
    return nothing
end

@inline function _pb_touched_starts(
    p::PackedRefinementScratch{1,UInt64,I}, touched::UInt64
)::UInt64 where {I<:Unsigned}
    vertex_start = p.vertex_start
    starts = UInt64(0)
    @inbounds while !iszero(touched)
        starts |= UInt64(1) << (vertex_start[trailing_zeros(touched) + 1] & 63)
        touched &= touched - UInt64(1)
    end
    return starts
end

@inline function _pb_touched_starts(
    p::PackedRefinementScratch{2,UInt128,I}, touched::UInt128
)::UInt128 where {I<:Unsigned}
    vertex_start = p.vertex_start
    starts = UInt128(0)
    lo = touched % UInt64
    @inbounds while !iszero(lo)
        starts |= _pb_bit0(UInt128, Int(vertex_start[trailing_zeros(lo) + 1]))
        lo &= lo - UInt64(1)
    end
    hi = (touched >> 64) % UInt64
    @inbounds while !iszero(hi)
        starts |= _pb_bit0(UInt128, Int(vertex_start[trailing_zeros(hi) + 65]))
        hi &= hi - UInt64(1)
    end
    return starts
end

@inline function _pb_touched_starts(
    p::PackedRefinementScratch{4,Bit256,I}, touched::Bit256
)::Bit256 where {I<:Unsigned}
    vertex_start = p.vertex_start
    s1 = UInt64(0)
    s2 = UInt64(0)
    s3 = UInt64(0)
    s4 = UInt64(0)
    w1, w2, w3, w4 = touched
    @inbounds while !iszero(w1)
        idx = Int(vertex_start[trailing_zeros(w1) + 1])
        w1 &= w1 - UInt64(1)
        b = UInt64(1) << (idx & 63)
        q = idx >> 6
        s1 |= ifelse(q == 0, b, UInt64(0))
        s2 |= ifelse(q == 1, b, UInt64(0))
        s3 |= ifelse(q == 2, b, UInt64(0))
        s4 |= ifelse(q == 3, b, UInt64(0))
    end
    @inbounds while !iszero(w2)
        idx = Int(vertex_start[trailing_zeros(w2) + 65])
        w2 &= w2 - UInt64(1)
        b = UInt64(1) << (idx & 63)
        q = idx >> 6
        s1 |= ifelse(q == 0, b, UInt64(0))
        s2 |= ifelse(q == 1, b, UInt64(0))
        s3 |= ifelse(q == 2, b, UInt64(0))
        s4 |= ifelse(q == 3, b, UInt64(0))
    end
    @inbounds while !iszero(w3)
        idx = Int(vertex_start[trailing_zeros(w3) + 129])
        w3 &= w3 - UInt64(1)
        b = UInt64(1) << (idx & 63)
        q = idx >> 6
        s1 |= ifelse(q == 0, b, UInt64(0))
        s2 |= ifelse(q == 1, b, UInt64(0))
        s3 |= ifelse(q == 2, b, UInt64(0))
        s4 |= ifelse(q == 3, b, UInt64(0))
    end
    @inbounds while !iszero(w4)
        idx = Int(vertex_start[trailing_zeros(w4) + 193])
        w4 &= w4 - UInt64(1)
        b = UInt64(1) << (idx & 63)
        q = idx >> 6
        s1 |= ifelse(q == 0, b, UInt64(0))
        s2 |= ifelse(q == 1, b, UInt64(0))
        s3 |= ifelse(q == 2, b, UInt64(0))
        s4 |= ifelse(q == 3, b, UInt64(0))
    end
    return (s1, s2, s3, s4)
end

@inline function _pb_touched_starts(
    p::PackedRefinementScratch{8,Bit512,I}, touched::Bit512
)::Bit512 where {I<:Unsigned}
    vertex_start = p.vertex_start
    word_buf = p.word_buf
    @inbounds begin
        word_buf[1] = UInt64(0)
        word_buf[2] = UInt64(0)
        word_buf[3] = UInt64(0)
        word_buf[4] = UInt64(0)
        word_buf[5] = UInt64(0)
        word_buf[6] = UInt64(0)
        word_buf[7] = UInt64(0)
        word_buf[8] = UInt64(0)
        for wi in 0:7
            w = touched[wi + 1]
            base = wi * 64 + 1
            while !iszero(w)
                idx = Int(vertex_start[trailing_zeros(w) + base])
                w &= w - UInt64(1)
                word_buf[(idx >> 6) + 1] |= UInt64(1) << (idx & 63)
            end
        end
        return (
            word_buf[1],
            word_buf[2],
            word_buf[3],
            word_buf[4],
            word_buf[5],
            word_buf[6],
            word_buf[7],
            word_buf[8],
        )
    end
end

@inline function _pb_filter_key(
    p::PackedRefinementScratch{1,UInt64,I}, mask::UInt64, target_key::Int
)::UInt64 where {I<:Unsigned}
    keys = p.keys
    low = UInt64(0)
    @inbounds while !iszero(mask)
        tz = trailing_zeros(mask)
        mask &= mask - UInt64(1)
        keys[tz + 1] == target_key && (low |= UInt64(1) << tz)
    end
    return low
end

@inline function _pb_filter_key(
    p::PackedRefinementScratch{2,UInt128,I}, mask::UInt128, target_key::Int
)::UInt128 where {I<:Unsigned}
    keys = p.keys
    low = UInt128(0)
    lo = mask % UInt64
    @inbounds while !iszero(lo)
        tz = trailing_zeros(lo)
        lo &= lo - UInt64(1)
        keys[tz + 1] == target_key && (low |= UInt128(UInt64(1) << tz))
    end
    hi = (mask >> 64) % UInt64
    @inbounds while !iszero(hi)
        tz = trailing_zeros(hi)
        hi &= hi - UInt64(1)
        keys[tz + 65] == target_key && (low |= UInt128(UInt64(1) << tz) << 64)
    end
    return low
end

@inline function _pb_filter_key(
    p::PackedRefinementScratch{4,Bit256,I}, mask::Bit256, target_key::Int
)::Bit256 where {I<:Unsigned}
    keys = p.keys
    l1 = UInt64(0)
    l2 = UInt64(0)
    l3 = UInt64(0)
    l4 = UInt64(0)
    w1, w2, w3, w4 = mask
    @inbounds while !iszero(w1)
        tz = trailing_zeros(w1)
        w1 &= w1 - UInt64(1)
        keys[tz + 1] == target_key && (l1 |= UInt64(1) << tz)
    end
    @inbounds while !iszero(w2)
        tz = trailing_zeros(w2)
        w2 &= w2 - UInt64(1)
        keys[tz + 65] == target_key && (l2 |= UInt64(1) << tz)
    end
    @inbounds while !iszero(w3)
        tz = trailing_zeros(w3)
        w3 &= w3 - UInt64(1)
        keys[tz + 129] == target_key && (l3 |= UInt64(1) << tz)
    end
    @inbounds while !iszero(w4)
        tz = trailing_zeros(w4)
        w4 &= w4 - UInt64(1)
        keys[tz + 193] == target_key && (l4 |= UInt64(1) << tz)
    end
    return (l1, l2, l3, l4)
end

@inline function _pb_filter_key(
    p::PackedRefinementScratch{8,Bit512,I}, mask::Bit512, target_key::Int
)::Bit512 where {I<:Unsigned}
    keys = p.keys
    wb = p.word_buf
    @inbounds for wi in 0:7
        lw = UInt64(0)
        w = mask[wi + 1]
        base = wi * 64 + 1
        while !iszero(w)
            tz = trailing_zeros(w)
            w &= w - UInt64(1)
            keys[tz + base] == target_key && (lw |= UInt64(1) << tz)
        end
        wb[wi + 1] = lw
    end
    return @inbounds (wb[1], wb[2], wb[3], wb[4], wb[5], wb[6], wb[7], wb[8])
end

# --- Parametric partition splitting and refinement ---

@inline function _pb_apply_fragments!(
    p::PackedRefinementScratch{N,W,I}, start::Int, old_mask::W, fragments::Int
)::Int where {N,W,I<:Unsigned}
    top = p.undo_top + 1
    @inbounds p.undo_start[top] = I(start - 1)
    @inbounds p.undo_mask[top] = old_mask
    p.undo_top = top

    start_bit = _pb_bit(W, start)
    cell_starts = p.cell_starts
    queued = p.queued
    queued_singletons = p.queued_singletons
    was_queued = !_pb_iszero(_pb_and(queued, start_bit))
    non_singletons = _pb_andnot(p.non_singletons, start_bit)
    ns_verts = p.non_singleton_vertices
    start_masks = p.start_masks
    vstart = p.vertex_start
    frag_masks = p.frag_masks
    largest_start = start
    largest_size = 0
    frag_start = start
    @inbounds for i in 1:fragments
        m = frag_masks[i]
        sz = _pb_popcnt(m)
        fbit = _pb_bit(W, frag_start)
        i > 1 && (cell_starts = _pb_or(cell_starts, fbit))
        start_masks[frag_start] = m
        if sz == 1
            ns_verts = _pb_andnot(ns_verts, m)
            i > 1 && (vstart[_pb_first_bit(m)] = I(frag_start - 1))
            queued_singletons = _pb_or(queued_singletons, fbit)
        else
            non_singletons = _pb_or(non_singletons, fbit)
            if i > 1
                _pb_set_vertex_start!(vstart, m, I(frag_start - 1))
            end
        end
        queued = _pb_or(queued, fbit)
        if sz > largest_size
            largest_size = sz
            largest_start = frag_start
        end
        frag_start += sz
    end
    if !was_queued
        lbit = _pb_bit(W, largest_start)
        queued = _pb_andnot(queued, lbit)
        queued_singletons = _pb_andnot(queued_singletons, lbit)
    end
    p.cell_starts = cell_starts
    p.non_singletons = non_singletons
    p.non_singleton_vertices = ns_verts
    p.queued = queued
    p.queued_singletons = queued_singletons
    return fragments - 1
end

@inline function _pb_apply_2way!(
    p::PackedRefinementScratch{N,W,I}, start::Int, cell::W, miss::W, hit::W
)::Int where {N,W,I<:Unsigned}
    top = p.undo_top + 1
    @inbounds p.undo_start[top] = I(start - 1)
    @inbounds p.undo_mask[top] = cell
    p.undo_top = top

    miss_sz = _pb_popcnt(miss)
    hit_sz = _pb_popcnt(hit)
    mid = start + miss_sz
    start_bit = _pb_bit(W, start)
    mid_bit = _pb_bit(W, mid)
    queued = p.queued
    was_queued = !_pb_iszero(_pb_and(queued, start_bit))

    @inbounds p.start_masks[start] = miss
    @inbounds p.start_masks[mid] = hit
    p.cell_starts = _pb_or(p.cell_starts, mid_bit)
    if miss_sz == 1
        p.non_singletons = _pb_andnot(p.non_singletons, start_bit)
        p.non_singleton_vertices = _pb_andnot(p.non_singleton_vertices, miss)
    end
    if hit_sz == 1
        p.non_singleton_vertices = _pb_andnot(p.non_singleton_vertices, hit)
        @inbounds p.vertex_start[_pb_first_bit(hit)] = I(mid - 1)
    else
        p.non_singletons = _pb_or(p.non_singletons, mid_bit)
        _pb_set_vertex_start!(p.vertex_start, hit, I(mid - 1))
    end
    if was_queued
        miss_sz == 1 && (p.queued_singletons = _pb_or(p.queued_singletons, start_bit))
        p.queued = _pb_or(queued, mid_bit)
        hit_sz == 1 && (p.queued_singletons = _pb_or(p.queued_singletons, mid_bit))
    elseif miss_sz < hit_sz
        p.queued = _pb_or(queued, start_bit)
        miss_sz == 1 && (p.queued_singletons = _pb_or(p.queued_singletons, start_bit))
    else
        p.queued = _pb_or(queued, mid_bit)
        hit_sz == 1 && (p.queued_singletons = _pb_or(p.queued_singletons, mid_bit))
    end
    return 1
end

@inline function _pb_split_cell_sym!(
    p::PackedRefinementScratch{N,W,I}, start::Int, nbrs::W
)::Int where {N,W,I<:Unsigned}
    cell = @inbounds p.start_masks[start]
    hit = _pb_and(cell, nbrs)
    _pb_iszero(hit) && return 0
    miss = _pb_andnot(cell, hit)
    _pb_iszero(miss) && return 0
    return _pb_apply_2way!(p, start, cell, miss, hit)
end

function _pb_split_singleton_sym!(
    p::PackedRefinementScratch{N,W,I}, splitter_start::Int
)::Int where {N,W,I<:Unsigned}
    v = _pb_first_bit(@inbounds p.start_masks[splitter_start])
    nbrs = @inbounds p.out_rows[v]
    touched = _pb_and(nbrs, p.non_singleton_vertices)
    _pb_iszero(touched) && return 0
    ns = p.non_singletons
    cand = if _pb_popcnt(ns) <= _pb_popcnt(touched)
        ns
    else
        _pb_touched_starts(p, touched)
    end
    new_cells = 0
    for wi in 0:(N - 1)
        w = _pb_word(cand, wi)
        base = wi * 64 + 1
        while !iszero(w)
            new_cells += _pb_split_cell_sym!(p, trailing_zeros(w) + base, nbrs)
            w &= w - UInt64(1)
        end
    end
    return new_cells
end

@inline function _pb_split_cell_dir!(
    p::PackedRefinementScratch{N,W,I}, start::Int, to_v::W, from_v::W
)::Int where {N,W,I<:Unsigned}
    cell = @inbounds p.start_masks[start]
    h_to = _pb_and(cell, to_v)
    h_from = _pb_and(cell, from_v)
    if _pb_iszero(h_to)
        _pb_iszero(h_from) && return 0
        miss = _pb_andnot(cell, h_from)
        _pb_iszero(miss) && return 0
        return _pb_apply_2way!(p, start, cell, miss, h_from)
    elseif _pb_iszero(h_from)
        miss = _pb_andnot(cell, h_to)
        _pb_iszero(miss) && return 0
        return _pb_apply_2way!(p, start, cell, miss, h_to)
    end
    m0 = _pb_andnot(_pb_andnot(cell, to_v), from_v)
    m1 = _pb_andnot(h_from, h_to)
    m2 = _pb_andnot(h_to, h_from)
    m3 = _pb_and(h_to, h_from)
    fragments = 0
    @inbounds begin
        if !_pb_iszero(m0)
            fragments += 1
            p.frag_masks[fragments] = m0
        end
        if !_pb_iszero(m1)
            fragments += 1
            p.frag_masks[fragments] = m1
        end
        if !_pb_iszero(m2)
            fragments += 1
            p.frag_masks[fragments] = m2
        end
        if !_pb_iszero(m3)
            fragments += 1
            p.frag_masks[fragments] = m3
        end
    end
    fragments > 1 || return 0
    if fragments == 2
        return @inbounds _pb_apply_2way!(p, start, cell, p.frag_masks[1], p.frag_masks[2])
    end
    return _pb_apply_fragments!(p, start, cell, fragments)
end

function _pb_split_singleton_dir!(
    p::PackedRefinementScratch{N,W,I}, splitter_start::Int
)::Int where {N,W,I<:Unsigned}
    v = _pb_first_bit(@inbounds p.start_masks[splitter_start])
    @inbounds begin
        to_v = p.in_rows[v]
        from_v = p.out_rows[v]
    end
    touched = _pb_and(_pb_or(to_v, from_v), p.non_singleton_vertices)
    _pb_iszero(touched) && return 0
    ns = p.non_singletons
    cand = if _pb_popcnt(ns) <= _pb_popcnt(touched)
        ns
    else
        _pb_touched_starts(p, touched)
    end
    new_cells = 0
    for wi in 0:(N - 1)
        w = _pb_word(cand, wi)
        base = wi * 64 + 1
        while !iszero(w)
            new_cells += _pb_split_cell_dir!(p, trailing_zeros(w) + base, to_v, from_v)
            w &= w - UInt64(1)
        end
    end
    return new_cells
end

@inline function _pb_split_cell_multi!(
    p::PackedRefinementScratch{N,W,I}, start::Int, splitter::W, touched::W, n::Int
)::Int where {N,W,I<:Unsigned}
    cell = @inbounds p.start_masks[start]
    touched_cell = _pb_and(cell, touched)
    _pb_iszero(touched_cell) && return 0
    untouched = _pb_andnot(cell, touched_cell)
    out_rows = p.out_rows
    z = _pb_zero(W)

    if p.symmetric
        buckets = p.bucket_masks
        buckets_view = _pb_word_view(buckets)
        min_k = typemax(Int)
        max_k = 0
        if !_pb_iszero(untouched)
            @inbounds buckets[1] = untouched
            min_k = 0
        end
        @inbounds for wi in 0:(N - 1)
            w = _pb_word(touched_cell, wi)
            base = wi * 64 + 1
            while !iszero(w)
                tz = trailing_zeros(w)
                w &= w - UInt64(1)
                k = _pb_popcnt(_pb_and(out_rows[tz + base], splitter))
                min_k = min(min_k, k)
                max_k = max(max_k, k)
                _pb_or_word_bit!(buckets_view, k + 1, wi, tz, Val(N))
            end
        end
        if min_k == max_k
            @inbounds buckets[min_k + 1] = z
            return 0
        end
        fragments = 0
        @inbounds for k in min_k:max_k
            bm = buckets[k + 1]
            _pb_iszero(bm) && continue
            buckets[k + 1] = z
            fragments += 1
            p.frag_masks[fragments] = bm
        end
        if fragments == 2
            return @inbounds _pb_apply_2way!(
                p, start, cell, p.frag_masks[1], p.frag_masks[2]
            )
        end
        return _pb_apply_fragments!(p, start, cell, fragments)
    end

    in_rows = p.in_rows
    keys = p.keys
    k1 = _pb_iszero(untouched) ? -1 : 0
    k2 = -1
    more_than_two = false
    min_k = _pb_iszero(untouched) ? typemax(Int) : 0
    @inbounds for wi in 0:(N - 1)
        w = _pb_word(touched_cell, wi)
        base = wi * 64 + 1
        while !iszero(w)
            u = trailing_zeros(w) + base
            w &= w - UInt64(1)
            k =
                (_pb_popcnt(_pb_and(out_rows[u], splitter)) << 10) |
                _pb_popcnt(_pb_and(in_rows[u], splitter))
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
        if !_pb_iszero(untouched)
            return _pb_apply_2way!(p, start, cell, untouched, touched_cell)
        else
            low = _pb_filter_key(p, touched_cell, min_k)
            return _pb_apply_2way!(p, start, cell, low, _pb_andnot(cell, low))
        end
    end

    buckets = p.bucket_masks
    buckets_view = _pb_word_view(buckets)
    min_out = _pb_iszero(untouched) ? n : 0
    max_out = 0
    @inbounds if !_pb_iszero(untouched)
        buckets[1] = untouched
    end
    @inbounds for wi in 0:(N - 1)
        w = _pb_word(touched_cell, wi)
        base = wi * 64 + 1
        while !iszero(w)
            tz = trailing_zeros(w)
            w &= w - UInt64(1)
            ok = keys[tz + base] >> 10
            min_out = min(min_out, ok)
            max_out = max(max_out, ok)
            _pb_or_word_bit!(buckets_view, ok + 1, wi, tz, Val(N))
        end
    end
    order = p.order
    frag_masks = p.frag_masks
    frag_view = _pb_word_view(frag_masks)
    fragments = 0
    @inbounds for ok in min_out:max_out
        m = buckets[ok + 1]
        _pb_iszero(m) && continue
        buckets[ok + 1] = z
        if _pb_issingle_nz(m)
            fragments += 1
            frag_masks[fragments] = m
            continue
        end
        m_zero = ok == 0 ? _pb_and(m, untouched) : z
        if !_pb_iszero(m_zero)
            fragments += 1
            frag_masks[fragments] = m_zero
            m = _pb_andnot(m, m_zero)
            _pb_iszero(m) && continue
            if _pb_issingle_nz(m)
                fragments += 1
                frag_masks[fragments] = m
                continue
            end
        end
        min_ik = typemax(Int)
        max_ik = 0
        for wi in 0:(N - 1)
            bw = _pb_word(m, wi)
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
                bw = _pb_word(m, wi)
                base = wi * 64 + 1
                while !iszero(bw)
                    tz = trailing_zeros(bw)
                    bw &= bw - UInt64(1)
                    ik = keys[tz + base] & 1023
                    _pb_or_word_bit!(frag_view, fragments + ik - min_ik + 1, wi, tz, Val(N))
                end
            end
            dst = fragments
            for slot in (fragments + 1):(fragments + ik_span)
                fm = frag_masks[slot]
                if !_pb_iszero(fm)
                    dst += 1
                    dst != slot && (frag_masks[dst] = fm)
                end
            end
            fragments = dst
        else
            cnt = 0
            for wi in 0:(N - 1)
                bw = _pb_word(m, wi)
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
                _pb_or_word_bit!(frag_view, fragments, u0 >> 6, u0 & 63, Val(N))
            end
        end
    end
    return _pb_apply_fragments!(p, start, cell, fragments)
end

@inline function _pb_apply_3way_cell!(
    p::PackedRefinementScratch{N,W,I}, start::Int, u_all::W, cnt1::W, cnt2::W
)::Int where {N,W,I<:Unsigned}
    cell = @inbounds p.start_masks[start]
    m1 = _pb_and(cell, cnt1)
    m1 == cell && return 0
    m0 = _pb_andnot(cell, u_all)
    if _pb_iszero(m0)
        _pb_iszero(m1) && return 0
        return _pb_apply_2way!(p, start, cell, m1, _pb_andnot(cell, m1))
    end
    m0 == cell && return 0
    if _pb_iszero(m1)
        return _pb_apply_2way!(p, start, cell, m0, _pb_andnot(cell, m0))
    end
    m2 = _pb_and(cell, cnt2)
    if _pb_iszero(m2)
        return _pb_apply_2way!(p, start, cell, m0, m1)
    end
    @inbounds begin
        p.frag_masks[1] = m0
        p.frag_masks[2] = m1
        p.frag_masks[3] = m2
    end
    return _pb_apply_fragments!(p, start, cell, 3)
end

@inline function _pb_apply_4way_cell!(
    p::PackedRefinementScratch{N,W,I}, start::Int, u_all::W, cnt1::W, cnt2::W, cnt3::W
)::Int where {N,W,I<:Unsigned}
    cell = @inbounds p.start_masks[start]
    m0 = _pb_andnot(cell, u_all)
    m0 == cell && return 0
    m1 = _pb_and(cell, cnt1)
    m1 == cell && return 0
    m2 = _pb_and(cell, cnt2)
    m2 == cell && return 0
    m3 = _pb_and(cell, cnt3)
    m3 == cell && return 0
    frags = 0
    @inbounds begin
        if !_pb_iszero(m0)
            frags += 1
            p.frag_masks[frags] = m0
        end
        if !_pb_iszero(m1)
            frags += 1
            p.frag_masks[frags] = m1
        end
        if !_pb_iszero(m2)
            frags += 1
            p.frag_masks[frags] = m2
        end
        if !_pb_iszero(m3)
            frags += 1
            p.frag_masks[frags] = m3
        end
    end
    if frags == 2
        return @inbounds _pb_apply_2way!(p, start, cell, p.frag_masks[1], p.frag_masks[2])
    end
    return _pb_apply_fragments!(p, start, cell, frags)
end

@inline function _pb_apply_5way_cell!(
    p::PackedRefinementScratch{N,W,I},
    start::Int,
    u_all::W,
    cnt1::W,
    cnt2::W,
    cnt3::W,
    cnt4::W,
)::Int where {N,W,I<:Unsigned}
    cell = @inbounds p.start_masks[start]
    m0 = _pb_andnot(cell, u_all)
    m0 == cell && return 0
    m1 = _pb_and(cell, cnt1)
    m1 == cell && return 0
    m2 = _pb_and(cell, cnt2)
    m2 == cell && return 0
    m3 = _pb_and(cell, cnt3)
    m3 == cell && return 0
    m4 = _pb_and(cell, cnt4)
    m4 == cell && return 0
    frags = 0
    @inbounds begin
        if !_pb_iszero(m0)
            frags += 1
            p.frag_masks[frags] = m0
        end
        if !_pb_iszero(m1)
            frags += 1
            p.frag_masks[frags] = m1
        end
        if !_pb_iszero(m2)
            frags += 1
            p.frag_masks[frags] = m2
        end
        if !_pb_iszero(m3)
            frags += 1
            p.frag_masks[frags] = m3
        end
        if !_pb_iszero(m4)
            frags += 1
            p.frag_masks[frags] = m4
        end
    end
    if frags == 2
        return @inbounds _pb_apply_2way!(p, start, cell, p.frag_masks[1], p.frag_masks[2])
    end
    return _pb_apply_fragments!(p, start, cell, frags)
end

function _pb_split_multi!(
    p::PackedRefinementScratch{N,W,I}, splitter_start::Int, n::Int
)::Int where {N,W,I<:Unsigned}
    splitter = @inbounds p.start_masks[splitter_start]
    ns = p.non_singletons
    sz = _pb_popcnt(splitter)
    if p.symmetric && sz <= 4
        out_rows = p.out_rows
        if sz == 2
            v1 = _pb_first_bit(splitter)
            v2 = _pb_first_bit(_pb_clear_first_bit(splitter))
            @inbounds begin
                a = out_rows[v1]
                b = out_rows[v2]
            end
            u_all = _pb_or(a, b)
            touched = _pb_and(u_all, p.non_singleton_vertices)
            _pb_iszero(touched) && return 0
            cand = if _pb_popcnt(ns) <= _pb_popcnt(touched)
                ns
            else
                _pb_touched_starts(p, touched)
            end
            cnt1 = _pb_xor(a, b)
            cnt2 = _pb_and(a, b)
            new_cells = 0
            for wi in 0:(N - 1)
                w = _pb_word(cand, wi)
                base = wi * 64 + 1
                while !iszero(w)
                    new_cells += _pb_apply_3way_cell!(
                        p, trailing_zeros(w) + base, u_all, cnt1, cnt2
                    )
                    w &= w - UInt64(1)
                end
            end
            return new_cells
        elseif sz == 3
            s = splitter
            v1 = _pb_first_bit(s)
            s = _pb_clear_first_bit(s)
            v2 = _pb_first_bit(s)
            s = _pb_clear_first_bit(s)
            v3 = _pb_first_bit(s)
            @inbounds begin
                a = out_rows[v1]
                b = out_rows[v2]
                c = out_rows[v3]
            end
            ab = _pb_xor(a, b)
            s0 = _pb_xor(ab, c)
            s1 = _pb_or(_pb_and(a, b), _pb_and(c, ab))
            u_all = _pb_or(s0, s1)
            touched = _pb_and(u_all, p.non_singleton_vertices)
            _pb_iszero(touched) && return 0
            cand = if _pb_popcnt(ns) <= _pb_popcnt(touched)
                ns
            else
                _pb_touched_starts(p, touched)
            end
            cnt1 = _pb_andnot(s0, s1)
            cnt2 = _pb_andnot(s1, s0)
            cnt3 = _pb_and(s0, s1)
            new_cells = 0
            for wi in 0:(N - 1)
                w = _pb_word(cand, wi)
                base = wi * 64 + 1
                while !iszero(w)
                    new_cells += _pb_apply_4way_cell!(
                        p, trailing_zeros(w) + base, u_all, cnt1, cnt2, cnt3
                    )
                    w &= w - UInt64(1)
                end
            end
            return new_cells
        else
            s = splitter
            v1 = _pb_first_bit(s)
            s = _pb_clear_first_bit(s)
            v2 = _pb_first_bit(s)
            s = _pb_clear_first_bit(s)
            v3 = _pb_first_bit(s)
            s = _pb_clear_first_bit(s)
            v4 = _pb_first_bit(s)
            @inbounds begin
                a = out_rows[v1]
                b = out_rows[v2]
                c = out_rows[v3]
                d = out_rows[v4]
            end
            x0 = _pb_xor(a, b)
            c0 = _pb_and(a, b)
            x1 = _pb_xor(c, d)
            c1 = _pb_and(c, d)
            b0 = _pb_xor(x0, x1)
            t1 = _pb_and(x0, x1)
            b1 = _pb_xor(_pb_xor(c0, c1), t1)
            b2 = _pb_or(_pb_and(c0, c1), _pb_and(t1, _pb_or(c0, c1)))
            u_all = _pb_or(_pb_or(b0, b1), b2)
            touched = _pb_and(u_all, p.non_singleton_vertices)
            _pb_iszero(touched) && return 0
            cand = if _pb_popcnt(ns) <= _pb_popcnt(touched)
                ns
            else
                _pb_touched_starts(p, touched)
            end
            cnt1 = _pb_andnot(b0, b1)
            cnt2 = _pb_andnot(b1, b0)
            cnt3 = _pb_and(b0, b1)
            new_cells = 0
            for wi in 0:(N - 1)
                w = _pb_word(cand, wi)
                base = wi * 64 + 1
                while !iszero(w)
                    new_cells += _pb_apply_5way_cell!(
                        p, trailing_zeros(w) + base, u_all, cnt1, cnt2, cnt3, b2
                    )
                    w &= w - UInt64(1)
                end
            end
            return new_cells
        end
    end

    if sz * p.max_out_degree <= 2 * n
        nbrs = _pb_zero(W)
        symmetric = p.symmetric
        @inbounds for wi in 0:(N - 1)
            w = _pb_word(splitter, wi)
            base = wi * 64 + 1
            while !iszero(w)
                v = trailing_zeros(w) + base
                w &= w - UInt64(1)
                nbrs = _pb_or(
                    nbrs, symmetric ? p.out_rows[v] : _pb_or(p.out_rows[v], p.in_rows[v])
                )
            end
        end
        touched = _pb_and(nbrs, p.non_singleton_vertices)
        _pb_iszero(touched) && return 0
        cand = if _pb_popcnt(ns) <= _pb_popcnt(touched)
            ns
        else
            _pb_touched_starts(p, touched)
        end
    else
        touched = p.non_singleton_vertices
        cand = ns
    end
    new_cells = 0
    for wi in 0:(N - 1)
        w = _pb_word(cand, wi)
        base = wi * 64 + 1
        while !iszero(w)
            new_cells += _pb_split_cell_multi!(
                p, trailing_zeros(w) + base, splitter, touched, n
            )
            w &= w - UInt64(1)
        end
    end
    return new_cells
end

function _pb_best_cell(p::PackedRefinementScratch{N,W,I})::Int where {N,W,I<:Unsigned}
    ns = p.non_singletons
    ns_count = _pb_popcnt(ns)
    max_possible = min(ns_count, p.max_out_degree)
    ns_verts = p.non_singleton_vertices
    start_masks = p.start_masks
    out_rows = p.out_rows
    best = 0
    best_count = -1
    best_size = typemax(Int)
    @inbounds for wi in 0:(N - 1)
        w = _pb_word(ns, wi)
        base = wi * 64 + 1
        while !iszero(w)
            start = trailing_zeros(w) + base
            w &= w - UInt64(1)
            smask = start_masks[start]
            sz = _pb_popcnt(smask)
            v = _pb_first_bit(smask)
            nbrs = out_rows[v]
            touched = _pb_and(nbrs, ns_verts)
            t_cnt = _pb_popcnt(touched)
            t_cnt < best_count + Int(sz >= best_size) && continue
            cand = ns_count <= t_cnt ? ns : _pb_touched_starts(p, touched)
            cnt = 0
            for ci in 0:(N - 1)
                cw = _pb_word(cand, ci)
                cbase = ci * 64 + 1
                while !iszero(cw)
                    c = start_masks[trailing_zeros(cw) + cbase]
                    cw &= cw - UInt64(1)
                    h = _pb_and(c, nbrs)
                    cnt += !_pb_iszero(h) && h != c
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

function _pb_refine!(
    workspace::DirectedCanonicalizationWorkspace,
    p::PackedRefinementScratch{N,W,I},
    n::Int,
    depth::Int,
    target_start::Int,
    compute_target::Bool=true,
    record_trace::Bool=compute_target,
    probe_vs_best::Bool=false,
)::Nothing where {N,W,I<:Unsigned}
    z = _pb_zero(W)
    if depth == 1 || iszero(target_start)
        color_stack = workspace.color_stack
        num_colors = 0
        @inbounds for v in 1:n
            num_colors = max(num_colors, color_stack[v, depth])
        end
        if num_colors == 1
            @inbounds p.frag_masks[1] = _pb_all_mask(W, n)
        else
            @inbounds for c in 1:num_colors
                p.frag_masks[c] = z
            end
            frag_view = _pb_word_view(p.frag_masks)
            @inbounds for v in 1:n
                c = color_stack[v, depth]
                v0 = v - 1
                _pb_or_word_bit!(frag_view, c, v0 >> 6, v0 & 63, Val(N))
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
            sz = _pb_popcnt(m)
            sbit = _pb_bit(W, pos)
            cell_starts = _pb_or(cell_starts, sbit)
            queued = _pb_or(queued, sbit)
            p.start_masks[pos] = m
            if sz == 1
                queued_singletons = _pb_or(queued_singletons, sbit)
                p.vertex_start[_pb_first_bit(m)] = I(pos - 1)
            else
                non_singletons = _pb_or(non_singletons, sbit)
                ns_verts = _pb_or(ns_verts, m)
                _pb_set_vertex_start!(p.vertex_start, m, I(pos - 1))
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
            d0_out = _pb_popcnt(@inbounds out_rows[1])
            d0_in = sym ? 0 : _pb_popcnt(@inbounds in_rows[1])
            regular = true
            @inbounds for v in 2:n
                if _pb_popcnt(out_rows[v]) != d0_out ||
                    (!sym && _pb_popcnt(in_rows[v]) != d0_in)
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
    else
        _pb_ensure_depth!(p, depth)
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

            v_bit = _pb_bit(W, chosen)
            rest = _pb_andnot(old_mask, v_bit)
            next_start = target_start + 1
            t_bit = _pb_bit(W, target_start)
            n_bit = _pb_bit(W, next_start)
            p.start_masks[target_start] = v_bit
            p.start_masks[next_start] = rest
            p.cell_starts = _pb_or(p.cell_starts, n_bit)
            p.non_singletons = _pb_andnot(p.non_singletons, t_bit)
            p.non_singleton_vertices = _pb_andnot(p.non_singleton_vertices, v_bit)
            if _pb_issingle_nz(rest)
                p.non_singleton_vertices = _pb_andnot(p.non_singleton_vertices, rest)
                p.vertex_start[_pb_first_bit(rest)] = I(next_start - 1)
            else
                p.non_singletons = _pb_or(p.non_singletons, n_bit)
                _pb_set_vertex_start!(p.vertex_start, rest, I(next_start - 1))
            end
            p.queued = t_bit
            p.queued_singletons = t_bit
            p.num_cells += 1
        end
    end

    symmetric = p.symmetric
    trace = UInt64(0xcbf29ce484222325)
    do_trace = record_trace && 2 <= depth <= _TRACE_MAX_DEPTH && !iszero(target_start)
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
    while !_pb_iszero(p.non_singletons)
        qs = p.queued_singletons
        if !_pb_iszero(qs)
            start = _pb_first_bit(qs)
            sbit = _pb_bit(W, start)
            p.queued_singletons = _pb_andnot(qs, sbit)
            p.queued = _pb_andnot(p.queued, sbit)
            delta = if symmetric
                _pb_split_singleton_sym!(p, start)
            else
                _pb_split_singleton_dir!(p, start)
            end
        else
            q = p.queued
            _pb_iszero(q) && break
            start = _pb_first_bit(q)
            p.queued = _pb_andnot(q, _pb_bit(W, start))
            delta = _pb_split_multi!(p, start, n)
        end
        p.num_cells += delta
        if delta > 0
            trace =
                (trace ⊻ (start % UInt64) ⊻ _pb_xor_words(p.cell_starts)) * 0x100000001b3
            if do_trace && step_idx < _TRACE_MAX_STEPS - 1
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
    if _pb_iszero(ns)
        p.target = 0
        h = (trace ⊻ (n % UInt64)) * 0x100000001b3
        code_u = ((n % UInt64) << 42) | (h & ((UInt64(1) << 42) - UInt64(1)))
        p.code = reinterpret(Int, code_u)
    else
        h = _pb_hash_words(trace, p.cell_starts)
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
    if !_pb_iszero(ns)
        target = if !compute_target
            0
        elseif depth <= 100 &&
            !_pb_issingle_nz(ns) &&
            _pb_popcnt(ns) <= _pb_best_cell_limit(Val(N))
            _pb_best_cell(p)
        else
            best = 0
            best_sz = typemax(Int)
            @inbounds for wi in 0:(N - 1)
                w = _pb_word(ns, wi)
                base = wi * 64 + 1
                while !iszero(w)
                    start = trailing_zeros(w) + base
                    w &= w - UInt64(1)
                    sz = _pb_popcnt(p.start_masks[start])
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

function _pb_is_automorphism(
    p::PackedRefinementScratch{1,UInt64,I},
    current::Vector{Int},
    reference::Vector{Int},
    n::Int,
)::Bool where {I<:Unsigned}
    perm = p.perm
    perm_bit = p.frag_masks
    fixed_mask = UInt64(0)
    @inbounds for pos in 1:n
        src = current[pos]
        dst = reference[pos]
        perm[src] = dst
        dbit = _pb_bit(UInt64, dst)
        perm_bit[src] = dbit
        src == dst && (fixed_mask |= dbit)
    end
    all_mask = _pb_all_mask(UInt64, n)
    moved_mask = all_mask & ~fixed_mask
    out_rows = p.out_rows
    if p.symmetric
        ms = moved_mask
        @inbounds while !iszero(ms)
            tz = trailing_zeros(ms)
            source = tz + 1
            ms &= ms - UInt64(1)
            image = perm[source]
            row_s = out_rows[source]
            row_i = out_rows[image]
            count_ones(row_s) == count_ones(row_i) || return false
            (row_s & fixed_mask) == (row_i & fixed_mask) || return false
            upper = ~((UInt64(1) << tz) - UInt64(1))
            moved = row_s & moved_mask & upper
            while !iszero(moved)
                t = trailing_zeros(moved) + 1
                moved &= moved - UInt64(1)
                iszero(row_i & perm_bit[t]) && return false
            end
        end
    else
        in_rows = p.in_rows
        ms = moved_mask
        @inbounds while !iszero(ms)
            source = trailing_zeros(ms) + 1
            ms &= ms - UInt64(1)
            image = perm[source]
            row_s = out_rows[source]
            row_i = out_rows[image]
            count_ones(row_s) == count_ones(row_i) || return false
            (row_s & fixed_mask) == (row_i & fixed_mask) || return false
            (in_rows[source] & fixed_mask) == (in_rows[image] & fixed_mask) || return false
            moved = row_s & moved_mask
            while !iszero(moved)
                t = trailing_zeros(moved) + 1
                moved &= moved - UInt64(1)
                iszero(row_i & perm_bit[t]) && return false
            end
        end
    end
    return true
end

function _pb_is_automorphism(
    p::PackedRefinementScratch{2,UInt128,I},
    current::Vector{Int},
    reference::Vector{Int},
    n::Int,
)::Bool where {I<:Unsigned}
    perm = p.perm
    perm_bit = p.frag_masks
    fixed_mask = UInt128(0)
    @inbounds for pos in 1:n
        src = current[pos]
        dst = reference[pos]
        perm[src] = dst
        dbit = _pb_bit(UInt128, dst)
        perm_bit[src] = dbit
        src == dst && (fixed_mask |= dbit)
    end
    all_mask = _pb_all_mask(UInt128, n)
    moved_mask = all_mask & ~fixed_mask
    moved_lo_mask = moved_mask % UInt64
    moved_hi_mask = (moved_mask >> 64) % UInt64
    out_rows = p.out_rows
    if p.symmetric
        ms_lo = moved_lo_mask
        @inbounds while !iszero(ms_lo)
            tz = trailing_zeros(ms_lo)
            source = tz + 1
            ms_lo &= ms_lo - UInt64(1)
            image = perm[source]
            row_s = out_rows[source]
            row_i = out_rows[image]
            count_ones(row_s) == count_ones(row_i) || return false
            (row_s & fixed_mask) == (row_i & fixed_mask) || return false
            upper_lo = ~((UInt64(1) << tz) - UInt64(1))
            lo = (row_s % UInt64) & moved_lo_mask & upper_lo
            while !iszero(lo)
                t = trailing_zeros(lo) + 1
                lo &= lo - UInt64(1)
                iszero(row_i & perm_bit[t]) && return false
            end
            hi = ((row_s >> 64) % UInt64) & moved_hi_mask
            while !iszero(hi)
                t = trailing_zeros(hi) + 65
                hi &= hi - UInt64(1)
                iszero(row_i & perm_bit[t]) && return false
            end
        end
        ms_hi = moved_hi_mask
        @inbounds while !iszero(ms_hi)
            tz = trailing_zeros(ms_hi)
            source = tz + 65
            ms_hi &= ms_hi - UInt64(1)
            image = perm[source]
            row_s = out_rows[source]
            row_i = out_rows[image]
            count_ones(row_s) == count_ones(row_i) || return false
            (row_s & fixed_mask) == (row_i & fixed_mask) || return false
            upper_hi = ~((UInt64(1) << tz) - UInt64(1))
            hi = ((row_s >> 64) % UInt64) & moved_hi_mask & upper_hi
            while !iszero(hi)
                t = trailing_zeros(hi) + 65
                hi &= hi - UInt64(1)
                iszero(row_i & perm_bit[t]) && return false
            end
        end
    else
        in_rows = p.in_rows
        ms_lo = moved_lo_mask
        @inbounds while !iszero(ms_lo)
            source = trailing_zeros(ms_lo) + 1
            ms_lo &= ms_lo - UInt64(1)
            image = perm[source]
            row_s = out_rows[source]
            row_i = out_rows[image]
            count_ones(row_s) == count_ones(row_i) || return false
            (row_s & fixed_mask) == (row_i & fixed_mask) || return false
            (in_rows[source] & fixed_mask) == (in_rows[image] & fixed_mask) || return false
            lo = (row_s % UInt64) & moved_lo_mask
            while !iszero(lo)
                t = trailing_zeros(lo) + 1
                lo &= lo - UInt64(1)
                iszero(row_i & perm_bit[t]) && return false
            end
            hi = ((row_s >> 64) % UInt64) & moved_hi_mask
            while !iszero(hi)
                t = trailing_zeros(hi) + 65
                hi &= hi - UInt64(1)
                iszero(row_i & perm_bit[t]) && return false
            end
        end
        ms_hi = moved_hi_mask
        @inbounds while !iszero(ms_hi)
            source = trailing_zeros(ms_hi) + 65
            ms_hi &= ms_hi - UInt64(1)
            image = perm[source]
            row_s = out_rows[source]
            row_i = out_rows[image]
            count_ones(row_s) == count_ones(row_i) || return false
            (row_s & fixed_mask) == (row_i & fixed_mask) || return false
            (in_rows[source] & fixed_mask) == (in_rows[image] & fixed_mask) || return false
            lo = (row_s % UInt64) & moved_lo_mask
            while !iszero(lo)
                t = trailing_zeros(lo) + 1
                lo &= lo - UInt64(1)
                iszero(row_i & perm_bit[t]) && return false
            end
            hi = ((row_s >> 64) % UInt64) & moved_hi_mask
            while !iszero(hi)
                t = trailing_zeros(hi) + 65
                hi &= hi - UInt64(1)
                iszero(row_i & perm_bit[t]) && return false
            end
        end
    end
    return true
end

@inline function _pb_build_perm_fixed!(
    p::PackedRefinementScratch{4,Bit256,I},
    current::Vector{Int},
    reference::Vector{Int},
    n::Int,
)::Bit256 where {I<:Unsigned}
    perm = p.perm
    perm_word = p.cur_pos
    perm_mask = p.keys
    f1 = UInt64(0)
    f2 = UInt64(0)
    f3 = UInt64(0)
    f4 = UInt64(0)
    @inbounds for pos in 1:n
        src = current[pos]
        dst = reference[pos]
        perm[src] = dst
        d0 = dst - 1
        w = (d0 >> 6) + 1
        b = UInt64(1) << (d0 & 63)
        perm_word[src] = w
        perm_mask[src] = reinterpret(Int, b)
        if src == dst
            f1 |= ifelse(w == 1, b, UInt64(0))
            f2 |= ifelse(w == 2, b, UInt64(0))
            f3 |= ifelse(w == 3, b, UInt64(0))
            f4 |= ifelse(w == 4, b, UInt64(0))
        end
    end
    return (f1, f2, f3, f4)
end

@inline function _pb_build_perm_fixed!(
    p::PackedRefinementScratch{8,Bit512,I},
    current::Vector{Int},
    reference::Vector{Int},
    n::Int,
)::Bit512 where {I<:Unsigned}
    perm = p.perm
    perm_word = p.cur_pos
    perm_mask = p.keys
    wb = p.word_buf
    @inbounds begin
        for wi in 1:8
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
        return (wb[1], wb[2], wb[3], wb[4], wb[5], wb[6], wb[7], wb[8])
    end
end

@inline function _pb_is_automorphism_words(
    p::PackedRefinementScratch{N,W,I}, fixed_mask::W, all_mask::W
)::Bool where {N,W,I<:Unsigned}
    perm = p.perm
    perm_word = p.cur_pos
    perm_mask = p.keys
    moved_mask = _pb_andnot(all_mask, fixed_mask)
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
                _pb_popcnt(row_s) == _pb_popcnt(row_i) || return false
                _pb_and(row_s, fixed_mask) == _pb_and(row_i, fixed_mask) || return false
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
                _pb_popcnt(row_s) == _pb_popcnt(row_i) || return false
                _pb_and(row_s, fixed_mask) == _pb_and(row_i, fixed_mask) || return false
                _pb_and(in_rows[source], fixed_mask) ==
                _pb_and(in_rows[image], fixed_mask) || return false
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

function _pb_is_automorphism(
    p::PackedRefinementScratch{4,Bit256,I},
    current::Vector{Int},
    reference::Vector{Int},
    n::Int,
)::Bool where {I<:Unsigned}
    fixed_mask = _pb_build_perm_fixed!(p, current, reference, n)
    return _pb_is_automorphism_words(p, fixed_mask, _pb_all_mask(Bit256, n))
end

function _pb_is_automorphism(
    p::PackedRefinementScratch{8,Bit512,I},
    current::Vector{Int},
    reference::Vector{Int},
    n::Int,
)::Bool where {I<:Unsigned}
    fixed_mask = _pb_build_perm_fixed!(p, current, reference, n)
    return _pb_is_automorphism_words(p, fixed_mask, _pb_all_mask(Bit512, n))
end

function _pb_leaf_compare(
    p::PackedRefinementScratch{1,UInt64,I},
    current::Vector{Int},
    reference::Vector{Int},
    n::Int,
)::Int where {I<:Unsigned}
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
        cm = UInt64(0)
        while !iszero(rc)
            cm |= _pb_bit(UInt64, cur_pos[trailing_zeros(rc) + 1])
            rc &= rc - UInt64(1)
        end
        rm = UInt64(0)
        while !iszero(rr)
            rm |= _pb_bit(UInt64, ref_pos[trailing_zeros(rr) + 1])
            rr &= rr - UInt64(1)
        end
        diff = cm ⊻ rm
        iszero(diff) && continue
        col_bit = UInt64(1) << trailing_zeros(diff)
        return iszero(cm & col_bit) ? -1 : 1
    end
    return 0
end

function _pb_leaf_compare(
    p::PackedRefinementScratch{2,UInt128,I},
    current::Vector{Int},
    reference::Vector{Int},
    n::Int,
)::Int where {I<:Unsigned}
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
        cm = UInt128(0)
        lo = rc % UInt64
        while !iszero(lo)
            cm |= _pb_bit(UInt128, cur_pos[trailing_zeros(lo) + 1])
            lo &= lo - UInt64(1)
        end
        hi = (rc >> 64) % UInt64
        while !iszero(hi)
            cm |= _pb_bit(UInt128, cur_pos[trailing_zeros(hi) + 65])
            hi &= hi - UInt64(1)
        end
        rm = UInt128(0)
        lo2 = rr % UInt64
        while !iszero(lo2)
            rm |= _pb_bit(UInt128, ref_pos[trailing_zeros(lo2) + 1])
            lo2 &= lo2 - UInt64(1)
        end
        hi2 = (rr >> 64) % UInt64
        while !iszero(hi2)
            rm |= _pb_bit(UInt128, ref_pos[trailing_zeros(hi2) + 65])
            hi2 &= hi2 - UInt64(1)
        end
        diff = cm ⊻ rm
        iszero(diff) && continue
        col = _pb_first_bit(diff)
        return iszero(cm & _pb_bit(UInt128, col)) ? -1 : 1
    end
    return 0
end

function _pb_leaf_compare(
    p::PackedRefinementScratch{4,Bit256,I},
    current::Vector{Int},
    reference::Vector{Int},
    n::Int,
)::Int where {I<:Unsigned}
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
        cm1 = UInt64(0)
        cm2 = UInt64(0)
        cm3 = UInt64(0)
        cm4 = UInt64(0)
        for wi in 0:3
            w = rc[wi + 1]
            vbase = wi * 64 + 1
            while !iszero(w)
                c0 = cur_pos[trailing_zeros(w) + vbase] - 1
                w &= w - UInt64(1)
                b = UInt64(1) << (c0 & 63)
                q = c0 >> 6
                cm1 |= ifelse(q == 0, b, UInt64(0))
                cm2 |= ifelse(q == 1, b, UInt64(0))
                cm3 |= ifelse(q == 2, b, UInt64(0))
                cm4 |= ifelse(q == 3, b, UInt64(0))
            end
        end
        rm1 = UInt64(0)
        rm2 = UInt64(0)
        rm3 = UInt64(0)
        rm4 = UInt64(0)
        for wi in 0:3
            w = rr[wi + 1]
            vbase = wi * 64 + 1
            while !iszero(w)
                c0 = ref_pos[trailing_zeros(w) + vbase] - 1
                w &= w - UInt64(1)
                b = UInt64(1) << (c0 & 63)
                q = c0 >> 6
                rm1 |= ifelse(q == 0, b, UInt64(0))
                rm2 |= ifelse(q == 1, b, UInt64(0))
                rm3 |= ifelse(q == 2, b, UInt64(0))
                rm4 |= ifelse(q == 3, b, UInt64(0))
            end
        end
        d1 = cm1 ⊻ rm1
        if !iszero(d1)
            return iszero(cm1 & (UInt64(1) << trailing_zeros(d1))) ? -1 : 1
        end
        d2 = cm2 ⊻ rm2
        if !iszero(d2)
            return iszero(cm2 & (UInt64(1) << trailing_zeros(d2))) ? -1 : 1
        end
        d3 = cm3 ⊻ rm3
        if !iszero(d3)
            return iszero(cm3 & (UInt64(1) << trailing_zeros(d3))) ? -1 : 1
        end
        d4 = cm4 ⊻ rm4
        if !iszero(d4)
            return iszero(cm4 & (UInt64(1) << trailing_zeros(d4))) ? -1 : 1
        end
    end
    return 0
end

function _pb_leaf_compare(
    p::PackedRefinementScratch{8,Bit512,I},
    current::Vector{Int},
    reference::Vector{Int},
    n::Int,
)::Int where {I<:Unsigned}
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
        for wi in 1:8
            row_cur[wi] = UInt64(0)
            row_ref[wi] = UInt64(0)
        end
        for wi in 0:7
            w = rc[wi + 1]
            vbase = wi * 64 + 1
            while !iszero(w)
                c0 = cur_pos[trailing_zeros(w) + vbase] - 1
                w &= w - UInt64(1)
                row_cur[(c0 >> 6) + 1] |= UInt64(1) << (c0 & 63)
            end
        end
        for wi in 0:7
            w = rr[wi + 1]
            vbase = wi * 64 + 1
            while !iszero(w)
                c0 = ref_pos[trailing_zeros(w) + vbase] - 1
                w &= w - UInt64(1)
                row_ref[(c0 >> 6) + 1] |= UInt64(1) << (c0 & 63)
            end
        end
        for wi in 1:8
            d = row_cur[wi] ⊻ row_ref[wi]
            if !iszero(d)
                return iszero(row_cur[wi] & (UInt64(1) << trailing_zeros(d))) ? -1 : 1
            end
        end
    end
    return 0
end

# --- Search engine hooks for `_DirectedPackedRefine` ---

_directed_node_codes(::_DirectedPackedRefine)::Bool = true
@inline _directed_supports_walks(::_DirectedPackedRefine)::Bool = true

@inline function _directed_walk_step!(
    refine::_DirectedPackedRefine{N,W,I},
    workspace::DirectedCanonicalizationWorkspace,
    graph::G,
    child_depth::Int,
    target_start::Int,
)::Tuple{Int,Bool} where {N,W,I<:Unsigned,G}
    p = refine.p
    _pb_refine!(workspace, p, graph.num_vertices, child_depth, target_start, false, false)
    return (p.code, _pb_iszero(p.non_singletons))
end

@inline function _directed_probe_trace!(
    refine::_DirectedPackedRefine{N,W,I},
    workspace::DirectedCanonicalizationWorkspace,
    graph::G,
    child_depth::Int,
    target_start::Int,
    abort_vs_best::Bool,
)::Nothing where {N,W,I<:Unsigned,G}
    _pb_refine!(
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

@inline function _directed_walk_cell_size(
    refine::_DirectedPackedRefine{N,W,I}, target_start::Int
)::Int where {N,W,I<:Unsigned}
    p = refine.p
    _pb_iszero(_pb_and(p.cell_starts, _pb_bit(W, target_start))) && return 0
    return _pb_popcnt(@inbounds p.start_masks[target_start])
end

@inline function _directed_walk_pick_member(
    refine::_DirectedPackedRefine{N,W,I}, target_start::Int, k::Int
)::Int where {N,W,I<:Unsigned}
    m = @inbounds refine.p.start_masks[target_start]
    rem = k
    for wi in 0:(N - 1)
        w = _pb_word(m, wi)
        c = count_ones(w)
        if rem <= c
            for _ in 1:(rem - 1)
                w &= w - UInt64(1)
            end
            return trailing_zeros(w) + wi * 64 + 1
        end
        rem -= c
    end
    return _pb_first_bit(m)
end

@inline function _directed_walk_is_automorphism(
    refine::_DirectedPackedRefine{N,W,I},
    workspace::DirectedCanonicalizationWorkspace,
    ::G,
    n::Int,
    reference::Vector{Int},
)::Bool where {N,W,I<:Unsigned,G}
    return _pb_is_automorphism(refine.p, workspace.inverse_mapping, reference, n)
end

@inline function (refine::_DirectedPackedRefine{N,W,I})(
    workspace::DirectedCanonicalizationWorkspace, graph::G, depth::Int, singleton_color::Int
)::Nothing where {N,W,I<:Unsigned,G}
    _pb_refine!(workspace, refine.p, graph.num_vertices, depth, singleton_color)
    return nothing
end

@inline function _directed_target(
    refine::_DirectedPackedRefine, ::DirectedCanonicalizationWorkspace, ::G, ::Int
)::Int where {G}
    return refine.p.target
end

@inline function _directed_node_code(
    refine::_DirectedPackedRefine, ::DirectedCanonicalizationWorkspace, ::G, ::Int
)::Int where {G}
    return refine.p.code
end

@inline function _directed_leaf_inverse!(
    refine::_DirectedPackedRefine,
    workspace::DirectedCanonicalizationWorkspace,
    n::Int,
    ::Int,
)::Nothing
    masks = refine.p.start_masks
    inv = workspace.inverse_mapping
    @inbounds for pos in 1:n
        inv[pos] = _pb_first_bit(masks[pos])
    end
    return nothing
end

@inline function _directed_prepare_child!(
    ::_DirectedPackedRefine,
    ::DirectedCanonicalizationWorkspace,
    ::Int,
    ::Int,
    ::Int,
    ::Int,
    ::Int,
)::Nothing
    return nothing
end

@inline function _directed_restore_parent!(
    refine::_DirectedPackedRefine, ::DirectedCanonicalizationWorkspace, child_depth::Int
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

function _directed_target_members!(
    refine::_DirectedPackedRefine{N,W,I},
    workspace::DirectedCanonicalizationWorkspace,
    ::G,
    depth::Int,
    target_start::Int,
)::Int where {N,W,I<:Unsigned,G}
    mask = @inbounds refine.p.start_masks[target_start]
    base = @inbounds workspace.target_offsets[depth]
    total = _pb_popcnt(mask)
    _ensure_target_capacity!(workspace, base + total)
    count = 0
    @inbounds for wi in 0:(N - 1)
        w = _pb_word(mask, wi)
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

function _directed_leaf_hash(
    refine::_DirectedPackedRefine{N,W,I},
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
            w = _pb_word(row, wi)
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

@inline function _directed_twins(
    refine::_DirectedPackedRefine{N,W,I}, ::G, left::Int, right::Int
)::Bool where {N,W,I<:Unsigned,G}
    left == right && return true
    p = refine.p
    lb = _pb_bit(W, left)
    rb = _pb_bit(W, right)
    @inbounds begin
        out_l = p.out_rows[left]
        out_r = p.out_rows[right]
        _pb_iszero(_pb_and(out_l, lb)) == _pb_iszero(_pb_and(out_r, rb)) || return false
        _pb_iszero(_pb_and(out_l, rb)) == _pb_iszero(_pb_and(out_r, lb)) || return false
        mask = _pb_not(_pb_or(lb, rb))
        _pb_and(out_l, mask) == _pb_and(out_r, mask) || return false
        if !p.symmetric
            in_l = p.in_rows[left]
            in_r = p.in_rows[right]
            _pb_and(in_l, mask) == _pb_and(in_r, mask) || return false
        end
    end
    return true
end

function _directed_leaf_compare(
    refine::_DirectedPackedRefine,
    workspace::DirectedCanonicalizationWorkspace,
    graph::G,
    ::Int,
    reference::Vector{Int},
)::Int where {G}
    p = refine.p
    n = graph.num_vertices
    current = workspace.inverse_mapping
    _pb_is_automorphism(p, current, reference, n) && return 0
    return _pb_leaf_compare(p, current, reference, n)
end

# --- Loaders and canonicalization driver ---

function _pb_prepare_dense!(p::Packed64RefinementScratch, graph::DirectedGCGraph)::Bool
    n = graph.num_vertices
    n <= 64 || return false
    mults = graph.multiplicities
    out_rows = p.out_rows
    in_rows = p.in_rows
    @inbounds for v in 1:n
        out_rows[v] = UInt64(0)
        in_rows[v] = UInt64(0)
    end
    max_deg = 0
    @inbounds for u in 1:n
        u_bit = UInt64(1) << (u - 1)
        off = (u - 1) * n
        row = UInt64(0)
        deg = 0
        for v in 1:n
            w = mults[off + v]
            iszero(w) && continue
            w == 1 || return false
            row |= UInt64(1) << (v - 1)
            in_rows[v] |= u_bit
            deg += 1
        end
        out_rows[u] = row
        deg > max_deg && (max_deg = deg)
    end
    sym = true
    @inbounds for v in 1:n
        if out_rows[v] != in_rows[v]
            sym = false
            break
        end
    end
    p.symmetric = sym
    p.max_out_degree = max_deg
    p.n = n
    return true
end

function _pb_prepare_sparse!(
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

function _pb_prepare_sparse!(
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
                m |= _pb_bit(UInt128, rows.out_targets[edge])
            end
            p.out_rows[v] = m
        end
        if !rows.symmetric
            @inbounds for v in 1:n
                m = UInt128(0)
                for edge in rows.in_offsets[v]:(rows.in_offsets[v + 1] - 1)
                    m |= _pb_bit(UInt128, rows.in_sources[edge])
                end
                p.in_rows[v] = m
            end
        end
    end
    return nothing
end

@inline function _pb_pack_bits(::Type{Bit256}, bits::Vector{UInt64}, off::Int)::Bit256
    return @inbounds (bits[off + 1], bits[off + 2], bits[off + 3], bits[off + 4])
end

@inline function _pb_pack_bits(::Type{Bit512}, bits::Vector{UInt64}, off::Int)::Bit512
    return @inbounds (
        bits[off + 1],
        bits[off + 2],
        bits[off + 3],
        bits[off + 4],
        bits[off + 5],
        bits[off + 6],
        bits[off + 7],
        bits[off + 8],
    )
end

function _pb_prepare_sparse!(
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
            out_rows[v] = _pb_pack_bits(W, ob, (v - 1) * N)
        end
        if !rows.symmetric
            ib = rows.in_bits
            @inbounds for v in 1:n
                in_rows[v] = _pb_pack_bits(W, ib, (v - 1) * N)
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

function _pb_load_rows!(
    p::Packed64RefinementScratch, g::ColoredMultigraph{D}, n::Int
)::Nothing where {D}
    out_rows = p.out_rows
    in_rows = p.in_rows
    @inbounds for v in 1:n
        out_rows[v] = UInt64(0)
    end
    if D
        @inbounds for v in 1:n
            in_rows[v] = UInt64(0)
        end
    end
    offsets = g.offsets
    targets = g.targets
    @inbounds for u in 1:n
        u_bit = UInt64(1) << (u - 1)
        row = D ? UInt64(0) : out_rows[u]
        for idx in offsets[u]:(offsets[u + 1] - 1)
            v = targets[idx]
            row |= UInt64(1) << (v - 1)
            if D
                in_rows[v] |= u_bit
            else
                u != v && (out_rows[v] |= u_bit)
            end
        end
        out_rows[u] = row
    end
    return nothing
end

function _pb_load_rows!(
    p::Packed128RefinementScratch, g::ColoredMultigraph{D}, n::Int
)::Nothing where {D}
    out_rows = p.out_rows
    in_rows = p.in_rows
    if D
        @inbounds for v in 1:n
            in_rows[v] = UInt128(0)
        end
    else
        @inbounds for v in 1:n
            out_rows[v] = UInt128(0)
        end
    end
    offsets = g.offsets
    targets = g.targets
    if !D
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
            u_bit = _pb_bit(UInt128, u)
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

function _pb_load_rows!(
    p::Packed256RefinementScratch, g::ColoredMultigraph{D}, n::Int
)::Nothing where {D}
    out_rows = p.out_rows
    in_rows = p.in_rows
    z = _pb_zero(Bit256)
    if D
        @inbounds for v in 1:n
            in_rows[v] = z
        end
    else
        @inbounds for v in 1:n
            out_rows[v] = z
        end
    end
    out_u64 = reinterpret(UInt64, out_rows)
    in_u64 = reinterpret(UInt64, in_rows)
    offsets = g.offsets
    targets = g.targets
    if !D
        @inbounds for u in 1:n
            u0 = u - 1
            u_word = (u0 >> 6) + 1
            u_mask = UInt64(1) << (u0 & 63)
            idx = offsets[u]
            hi = offsets[u + 1] - 1
            r1 = UInt64(0)
            while idx <= hi
                v = targets[idx]
                v > 64 && break
                r1 |= UInt64(1) << (v - 1)
                u != v && (out_u64[(v - 1) * 4 + u_word] |= u_mask)
                idx += 1
            end
            r2 = UInt64(0)
            while idx <= hi
                v = targets[idx]
                v > 128 && break
                r2 |= UInt64(1) << (v - 65)
                u != v && (out_u64[(v - 1) * 4 + u_word] |= u_mask)
                idx += 1
            end
            r3 = UInt64(0)
            while idx <= hi
                v = targets[idx]
                v > 192 && break
                r3 |= UInt64(1) << (v - 129)
                u != v && (out_u64[(v - 1) * 4 + u_word] |= u_mask)
                idx += 1
            end
            r4 = UInt64(0)
            while idx <= hi
                v = targets[idx]
                r4 |= UInt64(1) << (v - 193)
                u != v && (out_u64[(v - 1) * 4 + u_word] |= u_mask)
                idx += 1
            end
            old = out_rows[u]
            out_rows[u] = (old[1] | r1, old[2] | r2, old[3] | r3, old[4] | r4)
        end
    else
        @inbounds for u in 1:n
            u0 = u - 1
            u_word = (u0 >> 6) + 1
            u_mask = UInt64(1) << (u0 & 63)
            idx = offsets[u]
            hi = offsets[u + 1] - 1
            r1 = UInt64(0)
            while idx <= hi
                v = targets[idx]
                v > 64 && break
                r1 |= UInt64(1) << (v - 1)
                in_u64[(v - 1) * 4 + u_word] |= u_mask
                idx += 1
            end
            r2 = UInt64(0)
            while idx <= hi
                v = targets[idx]
                v > 128 && break
                r2 |= UInt64(1) << (v - 65)
                in_u64[(v - 1) * 4 + u_word] |= u_mask
                idx += 1
            end
            r3 = UInt64(0)
            while idx <= hi
                v = targets[idx]
                v > 192 && break
                r3 |= UInt64(1) << (v - 129)
                in_u64[(v - 1) * 4 + u_word] |= u_mask
                idx += 1
            end
            r4 = UInt64(0)
            while idx <= hi
                v = targets[idx]
                r4 |= UInt64(1) << (v - 193)
                in_u64[(v - 1) * 4 + u_word] |= u_mask
                idx += 1
            end
            out_rows[u] = (r1, r2, r3, r4)
        end
    end
    return nothing
end

function _pb_load_rows!(
    p::Packed512RefinementScratch, g::ColoredMultigraph{D}, n::Int
)::Nothing where {D}
    out_rows = p.out_rows
    in_rows = p.in_rows
    out_u64 = reinterpret(UInt64, out_rows)
    in_u64 = reinterpret(UInt64, in_rows)
    fill!(view(out_u64, 1:(8 * n)), UInt64(0))
    D && fill!(view(in_u64, 1:(8 * n)), UInt64(0))
    offsets = g.offsets
    targets = g.targets
    if !D
        @inbounds for u in 1:n
            u0 = u - 1
            u_base = u0 * 8
            u_word = (u0 >> 6) + 1
            u_mask = UInt64(1) << (u0 & 63)
            for idx in offsets[u]:(offsets[u + 1] - 1)
                v0 = targets[idx] - 1
                out_u64[u_base + (v0 >> 6) + 1] |= UInt64(1) << (v0 & 63)
                u0 != v0 && (out_u64[v0 * 8 + u_word] |= u_mask)
            end
        end
    else
        @inbounds for u in 1:n
            u0 = u - 1
            u_base = u0 * 8
            u_word = (u0 >> 6) + 1
            u_mask = UInt64(1) << (u0 & 63)
            for idx in offsets[u]:(offsets[u + 1] - 1)
                v0 = targets[idx] - 1
                out_u64[u_base + (v0 >> 6) + 1] |= UInt64(1) << (v0 & 63)
                in_u64[v0 * 8 + u_word] |= u_mask
            end
        end
    end
    return nothing
end

# Directly loads a ColoredMultigraph into `p` and checks connectivity via O(diam) bitset BFS.
# Returns: 1 = connected simple uniform loaded; 0 = disconnected simple uniform;
# -1 = non-uniform edge colors or multi-edges (caller falls back to general path).
function _pb_load_multigraph!(
    p::PackedRefinementScratch{N,W,I}, g::ColoredMultigraph{D}, n::Int
)::Int where {N,W,I<:Unsigned,D}
    (_uniform_edge_colors(g) && _all_unit_multiplicities(g.multiplicities)) || return -1
    _pb_load_rows!(p, g, n)
    out_rows = p.out_rows
    in_rows = p.in_rows
    all_mask = _pb_all_mask(W, n)
    z = _pb_zero(W)
    visited = _pb_bit0(W, 0)
    frontier = visited
    @inbounds while !_pb_iszero(frontier)
        next = z
        for wi in 0:(N - 1)
            fw = _pb_word(frontier, wi)
            vbase = wi * 64 + 1
            while !iszero(fw)
                v = trailing_zeros(fw) + vbase
                fw &= fw - UInt64(1)
                next = _pb_or(next, D ? _pb_or(out_rows[v], in_rows[v]) : out_rows[v])
            end
        end
        frontier = _pb_andnot(next, visited)
        visited = _pb_or(visited, frontier)
        visited == all_mask && break
    end
    visited == all_mask || return 0

    max_deg = 0
    sym = true
    if D
        offsets = g.offsets
        @inbounds for v in 1:n
            d = offsets[v + 1] - offsets[v]
            d > max_deg && (max_deg = d)
            if sym && out_rows[v] != in_rows[v]
                sym = false
            end
        end
    else
        @inbounds for v in 1:n
            d = _pb_popcnt(out_rows[v])
            d > max_deg && (max_deg = d)
        end
    end
    p.symmetric = !D || sym
    p.max_out_degree = max_deg
    p.n = n
    return 1
end

# Loads one simple single-edge-color weak component directly into `p` in O(sz + m_c).
function _pb_load_component!(
    p::PackedRefinementScratch{N,W,I},
    g::ColoredMultigraph{D},
    verts::Vector{Int},
    first_v::Int,
    sz::Int,
    local_index::Vector{Int},
)::Nothing where {N,W,I<:Unsigned,D}
    out_rows = p.out_rows
    in_rows = p.in_rows
    z = _pb_zero(W)
    @inbounds for i in 1:sz
        out_rows[i] = z
    end
    if D
        @inbounds for i in 1:sz
            in_rows[i] = z
        end
    end
    out_v = _pb_word_view(out_rows)
    in_v = _pb_word_view(in_rows)
    offsets = g.offsets
    targets = g.targets
    @inbounds for i in 1:sz
        u = verts[first_v + i - 1]
        i0 = i - 1
        iw = i0 >> 6
        it = i0 & 63
        for idx in offsets[u]:(offsets[u + 1] - 1)
            lv = local_index[targets[idx]]
            lv0 = lv - 1
            _pb_or_word_bit!(out_v, i, lv0 >> 6, lv0 & 63, Val(N))
            if !D
                lv != i && _pb_or_word_bit!(out_v, lv, iw, it, Val(N))
            else
                _pb_or_word_bit!(in_v, lv, iw, it, Val(N))
            end
        end
    end
    max_deg = 0
    sym = true
    @inbounds for i in 1:sz
        d = _pb_popcnt(out_rows[i])
        d > max_deg && (max_deg = d)
        if D && sym && out_rows[i] != in_rows[i]
            sym = false
        end
    end
    p.symmetric = !D || sym
    p.max_out_degree = max_deg
    p.n = sz
    return nothing
end

# Fast Path 1 for GraphBuilder (`2 <= n <= 128`, simple uniform edge color, no self-loops,
# connected): direct O(m) scan into `Packed64`/`Packed128` + word-level BFS connectivity check.
# Returns 1 if loaded and connected; 0 if non-uniform, multi-edge, self-loop, or disconnected.
function _pb_load_builder!(
    p::PackedRefinementScratch{N,W,I}, b::GraphBuilder{ColoredMultigraph{D}}, n::Int
)::Int where {N,W,I<:Unsigned,D}
    m = length(b.sources)
    m >= n - 1 || return 0
    out_rows = p.out_rows
    in_rows = p.in_rows
    z = _pb_zero(W)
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
        vbit = _pb_bit(W, v)
        row_u = out_rows[u]
        !_pb_iszero(_pb_and(row_u, vbit)) && return 0
        out_rows[u] = _pb_or(row_u, vbit)
        ubit = _pb_bit(W, u)
        if !D
            out_rows[v] = _pb_or(out_rows[v], ubit)
        else
            in_rows[v] = _pb_or(in_rows[v], ubit)
        end
    end
    all_mask = _pb_all_mask(W, n)
    visited = _pb_bit0(W, 0)
    frontier = visited
    @inbounds while !_pb_iszero(frontier)
        next = z
        for wi in 0:(N - 1)
            fw = _pb_word(frontier, wi)
            vbase = wi * 64 + 1
            while !iszero(fw)
                v = trailing_zeros(fw) + vbase
                fw &= fw - UInt64(1)
                next = _pb_or(next, D ? _pb_or(out_rows[v], in_rows[v]) : out_rows[v])
            end
        end
        frontier = _pb_andnot(next, visited)
        visited = _pb_or(visited, frontier)
        visited == all_mask && break
    end
    visited == all_mask || return 0

    max_deg = 0
    sym = true
    @inbounds for v in 1:n
        d = _pb_popcnt(out_rows[v])
        d > max_deg && (max_deg = d)
        if D && sym && out_rows[v] != in_rows[v]
            sym = false
        end
    end
    p.symmetric = !D || sym
    p.max_out_degree = max_deg
    p.n = n
    return 1
end

function _write_directed_buffer_packed!(
    buffer::DirectedCanonicalizationBuffer,
    p::PackedRefinementScratch{N,W,I},
    n::Int,
    inverse_mapping::Vector{Int},
    automorphism_order::Int,
)::DirectedCanonicalizationBuffer where {N,W,I<:Unsigned}
    @inbounds for rank in 1:n
        old_v = inverse_mapping[rank]
        buffer.canonical_to_old[rank] = old_v
        buffer.old_to_canonical[old_v] = rank
    end
    if !isempty(buffer.canonical_multiplicities)
        fill!(view(buffer.canonical_multiplicities, 1:(n * n)), 0)
        out_rows = p.out_rows
        old_to_can = buffer.old_to_canonical
        @inbounds for rank in 1:n
            off = (rank - 1) * n
            row = out_rows[inverse_mapping[rank]]
            for wi in 0:(N - 1)
                w = _pb_word(row, wi)
                vbase = wi * 64 + 1
                while !iszero(w)
                    v = trailing_zeros(w) + vbase
                    w &= w - UInt64(1)
                    buffer.canonical_multiplicities[off + old_to_can[v]] = 1
                end
            end
        end
    end
    buffer.automorphism_order = automorphism_order
    buffer.num_vertices = n
    return buffer
end

function _canonicalize_directed_packed!(
    buffer::DirectedCanonicalizationBuffer,
    workspace::DirectedCanonicalizationWorkspace,
    p::PackedRefinementScratch{N,W,I},
    n::Int,
    vertex_colors::AbstractVector{<:Integer},
)::DirectedCanonicalizationBuffer where {N,W,I<:Unsigned}
    @inbounds for v in 1:n
        workspace.colors[v] = Int(vertex_colors[v])
    end
    _start_directed_workspace_search!(workspace, n)
    _directed_workspace_initialize_colors!(workspace, n)
    _search_directed_partition_workspace!(
        _DirectedPackedRefine(p), workspace, _PackedGraphRef(n), 1, true, 0
    )
    workspace.has_best ||
        error("Internal error: directed canonical search produced no candidate.")
    return _write_directed_buffer_packed!(
        buffer, p, n, workspace.best_inverse_mapping, _directed_reported_order(workspace)
    )
end

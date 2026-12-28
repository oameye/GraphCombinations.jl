# --- Exact O(n) canonicalization for simple trees and simple cycles ---
#
# Both routes are chosen strictly from isomorphism-invariant properties of a connected
# single-edge-color simple graph (or weak component):
#   - Undirected simple cycle: connected, loop-free, simple, n >= 3, m == n, all deg == 2.
#   - Directed simple cycle: connected, loop-free, simple, n >= 2, m == n, out == in == 1.
#   - Undirected simple tree: connected, loop-free, simple, n >= 2, m == n - 1.
#
# Every route produces an exact canonical vertex permutation grouped by increasing vertex
# color, its inverse rank, and exact `order_factors` for `group_order`.

mutable struct StructuralScratch
    # Adjacency / degree buffers (undirected tree/cycle: deg[v] and flat neighbor CSR)
    deg::Vector{Int}
    adj_offsets::Vector{Int}
    adj_targets::Vector{Int}
    # Cycle buffers
    cyc::Vector{Int}
    seq::Vector{Int}
    seq2::Vector{Int}
    fail::Vector{Int}
    # Tree center / BFS / AHU buffers
    queue::Vector{Int}
    parent::Vector{Int}
    depth::Vector{Int}
    level_offsets::Vector{Int}
    child_offsets::Vector{Int}
    children::Vector{Int}
    node_id::Vector{Int}
    sig_offsets::Vector{Int}
    sig_data::Vector{Int}
    # Output / stable color sort scratch
    ord::Vector{Int}
    rank::Vector{Int}
    tmp::Vector{Int}
    factors::Vector{Int}
    # Preorder / subtree sizes saved for zero-alloc CSR automorphism generation
    pre_ord::Vector{Int}
    pre_pos::Vector{Int}
    sub_size::Vector{Int}
    # Scalar metadata from the last structural pass (1 = tree, 2 = undir cycle, 3 = dir cycle)
    last_kind::Int
    last_n::Int
    cyc_period::Int
    cyc_r_fwd::Int
    cyc_r_rev::Int
    cyc_palindromic::Bool
    cyc_uniform::Bool
    tree_c1::Int
    tree_c2::Int
    tree_bicentered::Bool
end

function StructuralScratch()
    return StructuralScratch(
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        0,
        0,
        1,
        1,
        1,
        false,
        false,
        0,
        0,
        false,
    )
end

# Stable bottom-up merge sort of `ord[1:n]` by `colors[v]` ascending, using `tmp[1:n]`.
function _stable_sort_by_color!(
    ord::Vector{Int}, tmp::Vector{Int}, colors::AbstractVector{Int}, n::Int
)::Nothing
    resize!(tmp, n)
    # Insertion sort blocks of 16
    @inbounds for block_start in 1:16:n
        block_end = min(block_start + 15, n)
        for i in (block_start + 1):block_end
            v = ord[i]
            cv = colors[v]
            j = i - 1
            while j >= block_start && colors[ord[j]] > cv
                ord[j + 1] = ord[j]
                j -= 1
            end
            ord[j + 1] = v
        end
    end
    width = 16
    src = ord
    dst = tmp
    @inbounds while width < n
        for left in 1:(2 * width):n
            mid = min(left + width - 1, n)
            right = min(left + 2 * width - 1, n)
            i = left
            j = mid + 1
            k = left
            while i <= mid && j <= right
                if colors[src[i]] <= colors[src[j]]
                    dst[k] = src[i]
                    i += 1
                else
                    dst[k] = src[j]
                    j += 1
                end
                k += 1
            end
            while i <= mid
                dst[k] = src[i]
                i += 1
                k += 1
            end
            while j <= right
                dst[k] = src[j]
                j += 1
                k += 1
            end
        end
        src, dst = dst, src
        width <<= 1
    end
    if src !== ord
        copyto!(ord, 1, src, 1, n)
    end
    return nothing
end

# Booth's O(n) lexicographically minimal rotation of `seq[1:n]`, returning 1-based start.
function _booth_min_rotation(
    seq::Vector{Int}, seq2::Vector{Int}, fail::Vector{Int}, n::Int
)::Int
    two_n = 2 * n
    resize!(seq2, two_n)
    resize!(fail, two_n)
    @inbounds for i in 1:n
        v = seq[i]
        seq2[i] = v
        seq2[i + n] = v
    end
    @inbounds for i in 1:two_n
        fail[i] = -1
    end
    k = 0
    @inbounds for j in 1:(two_n - 1)
        sj = seq2[j + 1]
        i = fail[j - k]
        while i != -1 && sj != seq2[k + i + 2]
            if sj < seq2[k + i + 2]
                k = j - i - 1
            end
            i = fail[i + 1]
        end
        if sj != seq2[k + i + 2]
            if sj < seq2[k + 1]
                k = j
            end
            fail[j - k + 1] = -1
        else
            fail[j - k + 1] = i + 1
        end
    end
    return (k >= n ? k - n : k) + 1
end

# KMP O(n) minimal exact period of `seq[1:n]`.
function _kmp_period(seq::Vector{Int}, pi::Vector{Int}, n::Int)::Int
    resize!(pi, n)
    @inbounds pi[1] = 0
    k = 0
    @inbounds for i in 2:n
        si = seq[i]
        while k > 0 && seq[k + 1] != si
            k = pi[k]
        end
        seq[k + 1] == si && (k += 1)
        pi[i] = k
    end
    p = n - @inbounds pi[n]
    return n % p == 0 ? p : n
end

# Canonicalizes a cycle whose vertices in cyclic order are in `ss.cyc[1:n]`.
# Writes `ord[1:n]` (grouped by increasing `colors`) when `need_canon=true`, saves cycle
# symmetry metadata when `save_aut=true`, fills `ss.factors`, and returns `order`.
function _canonicalize_cycle_order!(
    ss::StructuralScratch,
    colors::AbstractVector{Int},
    n::Int,
    undirected::Bool;
    need_canon::Bool=true,
    save_aut::Bool=false,
)::Int
    cyc = ss.cyc
    seq = ss.seq
    ord = ss.ord
    resize!(seq, n)
    need_canon && resize!(ord, n)
    c1 = @inbounds colors[cyc[1]]
    uniform = true
    @inbounds for i in 1:n
        ci = colors[cyc[i]]
        seq[i] = ci
        uniform &= (ci == c1)
    end
    empty!(ss.factors)
    if uniform
        need_canon && copyto!(ord, 1, cyc, 1, n)
        if save_aut
            ss.last_kind = undirected ? 2 : 3
            ss.last_n = n
            ss.cyc_uniform = true
            ss.cyc_period = 1
            ss.cyc_r_fwd = 1
            ss.cyc_r_rev = 1
            ss.cyc_palindromic = undirected
        end
        order = undirected ? 2 * n : n
        push!(ss.factors, order)
        return order
    end
    period = _kmp_period(seq, ss.fail, n)
    rot_order = div(n, period)
    if !undirected
        if need_canon
            r_fwd = _booth_min_rotation(seq, ss.seq2, ss.fail, n)
            @inbounds for k in 1:n
                idx = r_fwd + k - 1
                idx > n && (idx -= n)
                ord[k] = cyc[idx]
            end
            _stable_sort_by_color!(ord, ss.tmp, colors, n)
        end
        if save_aut
            ss.last_kind = 3
            ss.last_n = n
            ss.cyc_uniform = false
            ss.cyc_period = period
            ss.cyc_r_fwd = 1
            ss.cyc_r_rev = 1
            ss.cyc_palindromic = false
        end
        push!(ss.factors, rot_order)
        return rot_order
    end
    r_fwd = _booth_min_rotation(seq, ss.seq2, ss.fail, n)
    # Reverse color sequence into `ss.queue` (reused as reversed color buffer)
    rev = ss.queue
    resize!(rev, n)
    @inbounds for k in 1:n
        rev[k] = seq[n - k + 1]
    end
    r_rev = _booth_min_rotation(rev, ss.seq2, ss.fail, n)
    cmp = 0
    @inbounds for k in 0:(n - 1)
        ifwd = r_fwd + k
        ifwd > n && (ifwd -= n)
        irev = r_rev + k
        irev > n && (irev -= n)
        a = seq[ifwd]
        b = rev[irev]
        if a != b
            cmp = a < b ? -1 : 1
            break
        end
    end
    if need_canon
        if cmp <= 0
            @inbounds for k in 1:n
                idx = r_fwd + k - 1
                idx > n && (idx -= n)
                ord[k] = cyc[idx]
            end
        else
            # Reversed index `r_rev` starts at cyclic vertex `n - r_rev + 1` walking backward.
            @inbounds for k in 1:n
                idx = n - r_rev + 2 - k
                idx <= 0 && (idx += n)
                ord[k] = cyc[idx]
            end
        end
        _stable_sort_by_color!(ord, ss.tmp, colors, n)
    end
    if save_aut
        ss.last_kind = 2
        ss.last_n = n
        ss.cyc_uniform = false
        ss.cyc_period = period
        ss.cyc_r_fwd = r_fwd
        ss.cyc_r_rev = r_rev
        ss.cyc_palindromic = iszero(cmp)
    end
    order = iszero(cmp) ? 2 * rot_order : rot_order
    push!(ss.factors, order)
    return order
end

# Signature comparison for AHU tree level sorting.
@inline function _tree_sig_less(
    sig_offsets::Vector{Int}, sig_data::Vector{Int}, a::Int, b::Int
)::Bool
    oa = @inbounds sig_offsets[a]
    ob = @inbounds sig_offsets[b]
    # First entry is color, second is child count (total length = 2 + child_count).
    ca = @inbounds sig_data[oa]
    cb = @inbounds sig_data[ob]
    ca == cb || return ca < cb
    ka = @inbounds sig_data[oa + 1]
    kb = @inbounds sig_data[ob + 1]
    ka == kb || return ka < kb
    @inbounds for i in 1:ka
        xa = sig_data[oa + 1 + i]
        xb = sig_data[ob + 1 + i]
        xa == xb || return xa < xb
    end
    return false
end

@inline function _tree_sig_equal(
    sig_offsets::Vector{Int}, sig_data::Vector{Int}, a::Int, b::Int
)::Bool
    oa = @inbounds sig_offsets[a]
    ob = @inbounds sig_offsets[b]
    @inbounds sig_data[oa] == sig_data[ob] || return false
    ka = @inbounds sig_data[oa + 1]
    @inbounds sig_data[ob + 1] == ka || return false
    @inbounds for i in 1:ka
        sig_data[oa + 1 + i] == sig_data[ob + 1 + i] || return false
    end
    return true
end

# Zero-allocation in-place introsort (insertion + heapsort/quicksort) for AHU tree nodes.
function _sort_tree_nodes!(
    nodes::Vector{Int}, lo::Int, hi::Int, sig_offsets::Vector{Int}, sig_data::Vector{Int}
)::Nothing
    @inbounds while hi - lo > 16
        mid = lo + ((hi - lo) >> 1)
        # Median-of-three pivot
        if _tree_sig_less(sig_offsets, sig_data, nodes[mid], nodes[lo])
            nodes[lo], nodes[mid] = nodes[mid], nodes[lo]
        end
        if _tree_sig_less(sig_offsets, sig_data, nodes[hi], nodes[lo])
            nodes[lo], nodes[hi] = nodes[hi], nodes[lo]
        end
        if _tree_sig_less(sig_offsets, sig_data, nodes[hi], nodes[mid])
            nodes[mid], nodes[hi] = nodes[hi], nodes[mid]
        end
        pivot = nodes[mid]
        # Three-way partition stays O(n) on identical subtrees (e.g. binary trees).
        lt = lo
        gt = hi
        i = lo
        while i <= gt
            ni = nodes[i]
            if _tree_sig_less(sig_offsets, sig_data, ni, pivot)
                nodes[lt], nodes[i] = ni, nodes[lt]
                lt += 1
                i += 1
            elseif _tree_sig_less(sig_offsets, sig_data, pivot, ni)
                nodes[i], nodes[gt] = nodes[gt], ni
                gt -= 1
            else
                i += 1
            end
        end
        if lt - lo < hi - gt
            lt - 1 > lo && _sort_tree_nodes!(nodes, lo, lt - 1, sig_offsets, sig_data)
            lo = gt + 1
        else
            hi > gt + 1 && _sort_tree_nodes!(nodes, gt + 1, hi, sig_offsets, sig_data)
            hi = lt - 1
        end
    end
    @inbounds for i in (lo + 1):hi
        v = nodes[i]
        j = i - 1
        while j >= lo && _tree_sig_less(sig_offsets, sig_data, v, nodes[j])
            nodes[j + 1] = nodes[j]
            j -= 1
        end
        nodes[j + 1] = v
    end
    return nothing
end

# Zero-allocation sort of a vertex's children by `node_id[c]` ascending.
function _sort_children_by_id!(
    children::Vector{Int}, lo::Int, hi::Int, node_id::Vector{Int}
)::Nothing
    @inbounds while hi - lo > 16
        mid = lo + ((hi - lo) >> 1)
        a, b, c = node_id[children[lo]], node_id[children[mid]], node_id[children[hi]]
        if b < a
            children[lo], children[mid] = children[mid], children[lo]
            a, b = b, a
        end
        if c < a
            children[lo], children[hi] = children[hi], children[lo]
            a, c = c, a
        end
        if c < b
            children[mid], children[hi] = children[hi], children[mid]
            b = c
        end
        pivot = b
        lt = lo
        gt = hi
        i = lo
        while i <= gt
            ci = children[i]
            vi = node_id[ci]
            if vi < pivot
                children[lt], children[i] = ci, children[lt]
                lt += 1
                i += 1
            elseif vi > pivot
                children[i], children[gt] = children[gt], ci
                gt -= 1
            else
                i += 1
            end
        end
        if lt - lo < hi - gt
            lt - 1 > lo && _sort_children_by_id!(children, lo, lt - 1, node_id)
            lo = gt + 1
        else
            hi > gt + 1 && _sort_children_by_id!(children, gt + 1, hi, node_id)
            hi = lt - 1
        end
    end
    @inbounds for i in (lo + 1):hi
        v = children[i]
        iv = node_id[v]
        j = i - 1
        while j >= lo && node_id[children[j]] > iv
            children[j + 1] = children[j]
            j -= 1
        end
        children[j + 1] = v
    end
    return nothing
end

# Canonicalizes a connected simple undirected tree on 1:n whose symmetric adjacency is
# already in `ss.adj_offsets[1:(n+1)]` and `ss.adj_targets[1:(2n-2)]`, and degrees in
# `ss.deg[1:n]`. Writes `ss.ord[1:n]` (grouped by `colors`) when `need_canon=true`, saves
# subtree sizes and DFS preorder when `save_aut=true`, fills `ss.factors`, returns `order`.
function _canonicalize_tree_adj!(
    ss::StructuralScratch,
    colors::AbstractVector{Int},
    n::Int;
    need_canon::Bool=true,
    save_aut::Bool=false,
)::Int
    deg = ss.deg
    adj_off = ss.adj_offsets
    adj_tgt = ss.adj_targets
    queue = ss.queue
    resize!(queue, n)

    # 1. Leaf-peeling to find the unique center (or unique pair of adjacent centers).
    head = 1
    tail = 0
    @inbounds for v in 1:n
        if deg[v] <= 1
            tail += 1
            queue[tail] = v
        end
    end
    remaining = n
    @inbounds while remaining > 2
        layer_end = tail
        head > layer_end && return -1
        remaining -= (layer_end - head + 1)
        while head <= layer_end
            u = queue[head]
            head += 1
            for e in adj_off[u]:(adj_off[u + 1] - 1)
                w = adj_tgt[e]
                deg[w] -= 1
                if deg[w] == 1
                    tail += 1
                    queue[tail] = w
                end
            end
        end
    end
    (remaining == 1 ? head <= tail : head + 1 <= tail) || return -1
    c1 = @inbounds queue[head]
    bicentered = (remaining == 2)
    c2 = bicentered ? (@inbounds queue[head + 1]) : 0

    # 2. Rooted BFS from center(s) to get parent, depth, level order, and children CSR.
    parent = ss.parent
    depth = ss.depth
    child_off = ss.child_offsets
    children = ss.children
    resize!(parent, n)
    resize!(depth, n)
    resize!(child_off, n + 1)
    resize!(children, n)
    @inbounds for v in 1:n
        parent[v] = 0
        depth[v] = -1
        child_off[v] = 0
    end
    @inbounds child_off[n + 1] = 0

    if bicentered
        @inbounds begin
            parent[c1] = c2
            parent[c2] = c1
            depth[c1] = 0
            depth[c2] = 0
            queue[1] = c1
            queue[2] = c2
        end
        qtail = 2
    else
        @inbounds begin
            parent[c1] = c1
            depth[c1] = 0
            queue[1] = c1
        end
        qtail = 1
    end
    qhead = 1
    max_depth = 0
    @inbounds while qhead <= qtail
        u = queue[qhead]
        qhead += 1
        du = depth[u]
        pu = parent[u]
        c_cnt = 0
        for e in adj_off[u]:(adj_off[u + 1] - 1)
            w = adj_tgt[e]
            w == pu && continue
            parent[w] = u
            dw = du + 1
            depth[w] = dw
            dw > max_depth && (max_depth = dw)
            qtail += 1
            queue[qtail] = w
            c_cnt += 1
        end
        child_off[u + 1] = c_cnt
    end
    qtail == n || return -1

    # Prefix-sum child offsets and fill children list in BFS order.
    @inbounds child_off[1] = 1
    @inbounds for v in 1:n
        child_off[v + 1] += child_off[v]
    end
    # Reuse `deg` as write cursor for children.
    @inbounds for v in 1:n
        deg[v] = child_off[v]
    end
    @inbounds for i in (bicentered ? 3 : 2):n
        w = queue[i]
        pu = parent[w]
        slot = deg[pu]
        children[slot] = w
        deg[pu] = slot + 1
    end

    # Level boundaries in `queue[1:n]` (BFS visits vertices in non-decreasing depth).
    level_off = ss.level_offsets
    resize!(level_off, max_depth + 2)
    @inbounds for d in 1:(max_depth + 2)
        level_off[d] = 0
    end
    @inbounds for i in 1:n
        level_off[depth[queue[i]] + 2] += 1
    end
    @inbounds level_off[1] = 1
    @inbounds for d in 1:(max_depth + 1)
        level_off[d + 1] += level_off[d]
    end

    # 3. Bottom-up AHU canonical IDs and exact symmetry factors.
    node_id = ss.node_id
    sig_off = ss.sig_offsets
    sig_data = ss.sig_data
    resize!(node_id, n)
    resize!(sig_off, n)
    empty!(ss.factors)

    @inbounds for d in max_depth:-1:0
        lo = level_off[d + 1]
        hi = level_off[d + 2] - 1
        empty!(sig_data)
        for idx in lo:hi
            u = queue[idx]
            c_lo = child_off[u]
            c_hi = child_off[u + 1] - 1
            k = c_hi - c_lo + 1
            if k > 1
                _sort_children_by_id!(children, c_lo, c_hi, node_id)
                run = 1
                prev = node_id[children[c_lo]]
                for j in (c_lo + 1):c_hi
                    cur = node_id[children[j]]
                    if cur == prev
                        run += 1
                        push!(ss.factors, run)
                    else
                        prev = cur
                        run = 1
                    end
                end
            end
            sig_off[u] = length(sig_data) + 1
            push!(sig_data, colors[u])
            push!(sig_data, k)
            for j in c_lo:c_hi
                push!(sig_data, node_id[children[j]])
            end
        end
        if hi > lo
            _sort_tree_nodes!(queue, lo, hi, sig_off, sig_data)
        end
        next_id = 1
        node_id[queue[lo]] = 1
        for idx in (lo + 1):hi
            u = queue[idx]
            prev = queue[idx - 1]
            if !_tree_sig_equal(sig_off, sig_data, prev, u)
                next_id += 1
            end
            node_id[u] = next_id
        end
    end

    if bicentered
        id1 = @inbounds node_id[c1]
        id2 = @inbounds node_id[c2]
        if id1 == id2
            push!(ss.factors, 2)
        elseif id2 < id1
            c1, c2 = c2, c1
        end
    end

    # 4. Top-down iterative canonical DFS (reusing `queue` as explicit stack).
    if save_aut
        sub_size = ss.sub_size
        resize!(sub_size, n)
        @inbounds for v in 1:n
            sub_size[v] = 1
        end
        @inbounds for d in max_depth:-1:1
            lo = level_off[d + 1]
            hi = level_off[d + 2] - 1
            for idx in lo:hi
                v = queue[idx]
                sub_size[parent[v]] += sub_size[v]
            end
        end
        pre_ord = ss.pre_ord
        pre_pos = ss.pre_pos
        resize!(pre_ord, n)
        resize!(pre_pos, n)
        top = 0
        if bicentered
            top += 1
            @inbounds queue[top] = c2
        end
        top += 1
        @inbounds queue[top] = c1
        pos = 0
        @inbounds while top > 0
            u = queue[top]
            top -= 1
            pos += 1
            pre_ord[pos] = u
            pre_pos[u] = pos
            c_lo = child_off[u]
            c_hi = child_off[u + 1] - 1
            for j in c_hi:-1:c_lo
                top += 1
                queue[top] = children[j]
            end
        end
        ss.last_kind = 1
        ss.last_n = n
        ss.tree_c1 = c1
        ss.tree_c2 = c2
        ss.tree_bicentered = bicentered
        if need_canon
            ord = ss.ord
            resize!(ord, n)
            copyto!(ord, 1, pre_ord, 1, n)
        end
    elseif need_canon
        ord = ss.ord
        resize!(ord, n)
        top = 0
        if bicentered
            top += 1
            @inbounds queue[top] = c2
        end
        top += 1
        @inbounds queue[top] = c1
        pos = 0
        @inbounds while top > 0
            u = queue[top]
            top -= 1
            pos += 1
            ord[pos] = u
            c_lo = child_off[u]
            c_hi = child_off[u + 1] - 1
            for j in c_hi:-1:c_lo
                top += 1
                queue[top] = children[j]
            end
        end
    end

    # 5. Group canonical positions by increasing vertex color (if non-uniform).
    if need_canon
        ord = ss.ord
        c_first = @inbounds colors[1]
        uniform = true
        @inbounds for v in 2:n
            if colors[v] != c_first
                uniform = false
                break
            end
        end
        uniform || _stable_sort_by_color!(ord, ss.tmp, colors, n)
    end

    order = 1
    @inbounds for f in ss.factors
        order, overflowed = Base.mul_with_overflow(order, f)
        if overflowed
            order = 0
            break
        end
    end
    return order
end

# Try exact O(n) tree or cycle canonicalization on a connected single-edge-color
# `ColoredMultigraph{D}` (`n >= 2`). Returns `-1` if the graph is neither a simple tree nor
# a simple cycle; otherwise writes `ss.ord[1:n]`, `ss.rank[1:n]` (when `need_canon=true`),
# saves symmetry state (when `save_aut=true`), writes `ss.factors`, and returns `order`
# (`>= 0`, where `0` means `> typemax(Int)` with exact `ss.factors`).
function _try_canonicalize_structural_connected!(
    ss::StructuralScratch,
    g::ColoredMultigraph{D},
    n::Int;
    need_canon::Bool=true,
    save_aut::Bool=false,
)::Int where {D}
    m = @inbounds g.offsets[n + 1] - 1
    if !D
        (m == n - 1 || (n >= 3 && m == n)) || return -1
    else
        m == n || return -1
    end
    offsets = g.offsets
    targets = g.targets
    mults = g.multiplicities
    # Verify simple & loop-free while computing degrees.
    deg = ss.deg
    resize!(deg, n)
    @inbounds for v in 1:n
        deg[v] = 0
    end
    if !D
        @inbounds for u in 1:n
            for idx in offsets[u]:(offsets[u + 1] - 1)
                mults[idx] == 1 || return -1
                v = targets[idx]
                u == v && return -1
                deg[u] += 1
                deg[v] += 1
            end
        end
        if m == n
            # Undirected simple cycle iff every vertex has degree 2.
            @inbounds for v in 1:n
                deg[v] == 2 || return -1
            end
            # Build 2-neighbor slots in `adj_targets[1:2n]` (2 slots per vertex).
            adj_tgt = ss.adj_targets
            resize!(adj_tgt, 2 * n)
            @inbounds for v in 1:n
                deg[v] = 0
            end
            @inbounds for u in 1:n
                for idx in offsets[u]:(offsets[u + 1] - 1)
                    v = targets[idx]
                    du = deg[u] + 1
                    deg[u] = du
                    adj_tgt[2 * (u - 1) + du] = v
                    dv = deg[v] + 1
                    deg[v] = dv
                    adj_tgt[2 * (v - 1) + dv] = u
                end
            end
            cyc = ss.cyc
            resize!(cyc, n)
            prev = 0
            cur = 1
            @inbounds for i in 1:n
                i > 1 && cur == 1 && return -1
                cyc[i] = cur
                a = adj_tgt[2 * (cur - 1) + 1]
                b = adj_tgt[2 * (cur - 1) + 2]
                nxt = (a == prev) ? b : a
                prev = cur
                cur = nxt
            end
            order = _canonicalize_cycle_order!(
                ss, g.colors, n, true; need_canon=need_canon, save_aut=save_aut
            )
        else
            # Connected simple undirected graph with m == n - 1 is always a tree.
            adj_off = ss.adj_offsets
            adj_tgt = ss.adj_targets
            resize!(adj_off, n + 1)
            resize!(adj_tgt, 2 * m)
            @inbounds adj_off[1] = 1
            @inbounds for v in 1:n
                adj_off[v + 1] = adj_off[v] + deg[v]
            end
            cursor = ss.tmp
            resize!(cursor, n)
            @inbounds for v in 1:n
                cursor[v] = adj_off[v]
            end
            @inbounds for u in 1:n
                for idx in offsets[u]:(offsets[u + 1] - 1)
                    v = targets[idx]
                    su = cursor[u]
                    adj_tgt[su] = v
                    cursor[u] = su + 1
                    sv = cursor[v]
                    adj_tgt[sv] = u
                    cursor[v] = sv + 1
                end
            end
            order = _canonicalize_tree_adj!(
                ss, g.colors, n; need_canon=need_canon, save_aut=save_aut
            )
            order < 0 && return -1
        end
    else
        # Directed simple cycle iff every vertex has out_deg == 1 and in_deg == 1.
        @inbounds for u in 1:n
            offsets[u + 1] - offsets[u] == 1 || return -1
            idx = offsets[u]
            mults[idx] == 1 || return -1
            v = targets[idx]
            u == v && return -1
            deg[v] += 1
        end
        @inbounds for v in 1:n
            deg[v] == 1 || return -1
        end
        cyc = ss.cyc
        resize!(cyc, n)
        cur = 1
        @inbounds for i in 1:n
            i > 1 && cur == 1 && return -1
            cyc[i] = cur
            cur = targets[offsets[cur]]
        end
        order = _canonicalize_cycle_order!(
            ss, g.colors, n, false; need_canon=need_canon, save_aut=save_aut
        )
    end

    # Compute inverse rank in `ss.rank[1:n]`.
    if need_canon
        ord = ss.ord
        rank = ss.rank
        resize!(rank, n)
        @inbounds for pos in 1:n
            rank[ord[pos]] = pos
        end
    end
    return order
end

# Same O(n) tree/cycle detector for one weak component of a single-edge-color graph.
function _try_canonicalize_structural_component!(
    ss::StructuralScratch,
    buffer::DirectedCanonicalizationBuffer,
    order_factors::Vector{Int},
    g::ColoredMultigraph{D},
    comp_vertices::Vector{Int},
    first_v::Int,
    sz::Int,
    local_index::Vector{Int},
    comp_colors::Vector{Int};
    need_canon::Bool=true,
    save_aut::Bool=false,
)::Int where {D}
    offsets = g.offsets
    targets = g.targets
    mults = g.multiplicities
    m = 0
    @inbounds for i in 1:sz
        u = comp_vertices[first_v + i - 1]
        m += offsets[u + 1] - offsets[u]
        m > sz && return -1
    end
    if !D
        (m == sz - 1 || (sz >= 3 && m == sz)) || return -1
    else
        m == sz || return -1
    end
    deg = ss.deg
    resize!(deg, sz)
    @inbounds for i in 1:sz
        deg[i] = 0
    end
    if !D
        @inbounds for i in 1:sz
            u = comp_vertices[first_v + i - 1]
            for idx in offsets[u]:(offsets[u + 1] - 1)
                mults[idx] == 1 || return -1
                lv = local_index[targets[idx]]
                i == lv && return -1
                deg[i] += 1
                deg[lv] += 1
            end
        end
        if m == sz
            @inbounds for i in 1:sz
                deg[i] == 2 || return -1
            end
            adj_tgt = ss.adj_targets
            resize!(adj_tgt, 2 * sz)
            @inbounds for i in 1:sz
                deg[i] = 0
            end
            @inbounds for i in 1:sz
                u = comp_vertices[first_v + i - 1]
                for idx in offsets[u]:(offsets[u + 1] - 1)
                    lv = local_index[targets[idx]]
                    di = deg[i] + 1
                    deg[i] = di
                    adj_tgt[2 * (i - 1) + di] = lv
                    dv = deg[lv] + 1
                    deg[lv] = dv
                    adj_tgt[2 * (lv - 1) + dv] = i
                end
            end
            cyc = ss.cyc
            resize!(cyc, sz)
            prev = 0
            cur = 1
            @inbounds for i in 1:sz
                cyc[i] = cur
                a = adj_tgt[2 * (cur - 1) + 1]
                b = adj_tgt[2 * (cur - 1) + 2]
                nxt = (a == prev) ? b : a
                prev = cur
                cur = nxt
            end
            order = _canonicalize_cycle_order!(
                ss, comp_colors, sz, true; need_canon=need_canon, save_aut=save_aut
            )
        else
            adj_off = ss.adj_offsets
            adj_tgt = ss.adj_targets
            resize!(adj_off, sz + 1)
            resize!(adj_tgt, 2 * m)
            @inbounds adj_off[1] = 1
            @inbounds for i in 1:sz
                adj_off[i + 1] = adj_off[i] + deg[i]
            end
            cursor = ss.tmp
            resize!(cursor, sz)
            @inbounds for i in 1:sz
                cursor[i] = adj_off[i]
            end
            @inbounds for i in 1:sz
                u = comp_vertices[first_v + i - 1]
                for idx in offsets[u]:(offsets[u + 1] - 1)
                    lv = local_index[targets[idx]]
                    su = cursor[i]
                    adj_tgt[su] = lv
                    cursor[i] = su + 1
                    sv = cursor[lv]
                    adj_tgt[sv] = i
                    cursor[lv] = sv + 1
                end
            end
            order = _canonicalize_tree_adj!(
                ss, comp_colors, sz; need_canon=need_canon, save_aut=save_aut
            )
        end
    else
        # Directed simple cycle
        adj_tgt = ss.adj_targets
        resize!(adj_tgt, sz)
        @inbounds for i in 1:sz
            u = comp_vertices[first_v + i - 1]
            offsets[u + 1] - offsets[u] == 1 || return -1
            idx = offsets[u]
            mults[idx] == 1 || return -1
            lv = local_index[targets[idx]]
            i == lv && return -1
            deg[lv] += 1
            adj_tgt[i] = lv
        end
        @inbounds for i in 1:sz
            deg[i] == 1 || return -1
        end
        cyc = ss.cyc
        resize!(cyc, sz)
        cur = 1
        @inbounds for i in 1:sz
            cyc[i] = cur
            cur = adj_tgt[cur]
        end
        order = _canonicalize_cycle_order!(
            ss, comp_colors, sz, false; need_canon=need_canon, save_aut=save_aut
        )
    end

    if need_canon
        ord = ss.ord
        copyto!(buffer.canonical_to_old, 1, ord, 1, sz)
        @inbounds for pos in 1:sz
            buffer.old_to_canonical[ord[pos]] = pos
        end
    end
    buffer.automorphism_order = order
    buffer.num_vertices = sz
    if iszero(order)
        @inbounds for i in 1:(sz + 1)
            order_factors[i] = 1
        end
        nf = length(ss.factors)
        nf <= sz + 1 || resize!(order_factors, nf)
        copyto!(order_factors, 1, ss.factors, 1, nf)
    end
    return order
end

# --- Zero-allocation sparse-support generator emission for trees and cycles ---

struct _IdentityVertexMap end
@inline _map_vertex(::_IdentityVertexMap, v::Int)::Int = v

struct _ComponentVertexMap
    verts::Vector{Int}
    first_v::Int
end
@inline _map_vertex(m::_ComponentVertexMap, v::Int)::Int =
    @inbounds m.verts[m.first_v + v - 1]

# Emits minimal sparse-support wreath/cycle generators from the saved state in `ss` directly
# into `aut` without allocating on warmed calls.
function _emit_structural_aut!(
    ss::StructuralScratch, aut::AutomorphismScratch, vmap::M
)::Nothing where {M}
    kind = ss.last_kind
    n = ss.last_n
    if kind == 2 || kind == 3
        cyc = ss.cyc
        undirected = (kind == 2)
        tmp_dom = aut.tmp_dom
        tmp_img = aut.tmp_img
        if length(tmp_dom) < n
            resize!(tmp_dom, n)
            resize!(tmp_img, n)
        end
        if ss.cyc_uniform
            @inbounds for i in 1:n
                nxt = i == n ? 1 : i + 1
                tmp_dom[i] = Int32(_map_vertex(vmap, cyc[i]))
                tmp_img[i] = Int32(_map_vertex(vmap, cyc[nxt]))
            end
            _aut_push_unsorted_gen!(aut, n)
            if undirected && n >= 3
                s = 0
                @inbounds for i in 1:n
                    j = n + 1 - i
                    i == j && continue
                    s += 1
                    tmp_dom[s] = Int32(_map_vertex(vmap, cyc[i]))
                    tmp_img[s] = Int32(_map_vertex(vmap, cyc[j]))
                end
                s > 0 && _aut_push_unsorted_gen!(aut, s)
            end
        else
            period = ss.cyc_period
            if period < n
                @inbounds for i in 1:n
                    nxt = i + period
                    nxt > n && (nxt -= n)
                    tmp_dom[i] = Int32(_map_vertex(vmap, cyc[i]))
                    tmp_img[i] = Int32(_map_vertex(vmap, cyc[nxt]))
                end
                _aut_push_unsorted_gen!(aut, n)
            end
            if undirected && ss.cyc_palindromic
                r_fwd = ss.cyc_r_fwd
                r_rev = ss.cyc_r_rev
                s = 0
                @inbounds for k in 0:(n - 1)
                    ifwd = r_fwd + k
                    ifwd > n && (ifwd -= n)
                    ibwd = n - r_rev + 1 - k
                    ibwd <= 0 && (ibwd += n)
                    ifwd == ibwd && continue
                    s += 1
                    tmp_dom[s] = Int32(_map_vertex(vmap, cyc[ifwd]))
                    tmp_img[s] = Int32(_map_vertex(vmap, cyc[ibwd]))
                end
                s > 0 && _aut_push_unsorted_gen!(aut, s)
            end
        end
        return nothing
    elseif kind == 1
        c1 = ss.tree_c1
        c2 = ss.tree_c2
        bicentered = ss.tree_bicentered
        node_id = ss.node_id
        sub_size = ss.sub_size
        pre_ord = ss.pre_ord
        pre_pos = ss.pre_pos
        child_off = ss.child_offsets
        children = ss.children
        queue = ss.queue
        tmp_dom = aut.tmp_dom
        tmp_img = aut.tmp_img

        wtop = 0
        if bicentered && @inbounds node_id[c1] == node_id[c2]
            s = @inbounds sub_size[c1]
            p1 = @inbounds pre_pos[c1]
            p2 = @inbounds pre_pos[c2]
            if s == 1
                a = _map_vertex(vmap, @inbounds pre_ord[p1])
                b = _map_vertex(vmap, @inbounds pre_ord[p2])
                _aut_push_transposition!(aut, a, b)
            else
                need = 2 * s
                if length(tmp_dom) < need
                    resize!(tmp_dom, need)
                    resize!(tmp_img, need)
                end
                pos = 0
                @inbounds for r in 0:(s - 1)
                    a = Int32(_map_vertex(vmap, pre_ord[p1 + r]))
                    b = Int32(_map_vertex(vmap, pre_ord[p2 + r]))
                    pos += 1
                    tmp_dom[pos] = a
                    tmp_img[pos] = b
                    pos += 1
                    tmp_dom[pos] = b
                    tmp_img[pos] = a
                end
                _aut_push_unsorted_gen!(aut, need)
            end
            wtop = 1
            @inbounds queue[1] = c1
        else
            wtop = 1
            @inbounds queue[1] = c1
            if bicentered
                wtop = 2
                @inbounds queue[2] = c2
            end
        end

        @inbounds while wtop > 0
            u = queue[wtop]
            wtop -= 1
            c_lo = child_off[u]
            c_hi = child_off[u + 1] - 1
            j1 = c_lo
            while j1 <= c_hi
                v1 = children[j1]
                id1 = node_id[v1]
                j2 = j1
                while j2 < c_hi && node_id[children[j2 + 1]] == id1
                    j2 += 1
                end
                k = j2 - j1 + 1
                # Recurse into representative `v1` only; `S_k` conjugates its generators to the rest.
                wtop += 1
                queue[wtop] = v1
                if k >= 2
                    s = sub_size[v1]
                    v2 = children[j1 + 1]
                    p1 = pre_pos[v1]
                    p2 = pre_pos[v2]
                    if s == 1
                        a = _map_vertex(vmap, pre_ord[p1])
                        b = _map_vertex(vmap, pre_ord[p2])
                        _aut_push_transposition!(aut, a, b)
                    else
                        need = 2 * s
                        if length(tmp_dom) < need
                            resize!(tmp_dom, need)
                            resize!(tmp_img, need)
                        end
                        pos = 0
                        for r in 0:(s - 1)
                            a = Int32(_map_vertex(vmap, pre_ord[p1 + r]))
                            b = Int32(_map_vertex(vmap, pre_ord[p2 + r]))
                            pos += 1
                            tmp_dom[pos] = a
                            tmp_img[pos] = b
                            pos += 1
                            tmp_dom[pos] = b
                            tmp_img[pos] = a
                        end
                        _aut_push_unsorted_gen!(aut, need)
                    end
                    if k >= 3
                        need = k * s
                        if length(tmp_dom) < need
                            resize!(tmp_dom, need)
                            resize!(tmp_img, need)
                        end
                        pos = 0
                        for j in 0:(k - 1)
                            va = children[j1 + j]
                            vb = children[j1 + (j + 1 == k ? 0 : j + 1)]
                            pa = pre_pos[va]
                            pb = pre_pos[vb]
                            for r in 0:(s - 1)
                                pos += 1
                                tmp_dom[pos] = Int32(_map_vertex(vmap, pre_ord[pa + r]))
                                tmp_img[pos] = Int32(_map_vertex(vmap, pre_ord[pb + r]))
                            end
                        end
                        _aut_push_unsorted_gen!(aut, need)
                    end
                end
                j1 = j2 + 1
            end
        end
    end
    return nothing
end

@inline function _emit_structural_aut!(
    ss::StructuralScratch, aut::AutomorphismScratch
)::Nothing
    return _emit_structural_aut!(ss, aut, _IdentityVertexMap())
end

@inline function _emit_structural_component_aut!(
    ss::StructuralScratch, aut::AutomorphismScratch, verts::Vector{Int}, first_v::Int
)::Nothing
    return _emit_structural_aut!(ss, aut, _ComponentVertexMap(verts, first_v))
end

# --- Exact O(n + m) 2-core degree-1 tree appendage peeling ---
#
# Any connected, simple, loop-free, uniform-edge-color undirected graph G with m >= n
# uniquely decomposes into its non-empty 2-core K (|K| >= 3, min degree >= 2) and a rooted
# colored tree T_r attached to each r in K. Bottom-up AHU encodes each T_r into a dense
# monotone vertex color on K; solving K and lifting gives exact canonicalization and exact
# AutomorphismGroup with zero warmed allocations.

mutable struct TwoCoreScratch
    deg::Vector{Int}
    adj_offsets::Vector{Int}
    adj_targets::Vector{Int}
    queue::Vector{Int}
    peeled::Vector{UInt8}
    parent::Vector{Int}
    height::Vector{Int}
    child_offsets::Vector{Int}
    children::Vector{Int}
    level_offsets::Vector{Int}
    level_nodes::Vector{Int}
    node_id::Vector{Int}
    sig_offsets::Vector{Int}
    sig_data::Vector{Int}
    sub_size::Vector{Int}
    pre_ord::Vector{Int}
    pre_pos::Vector{Int}
    tree_factors::Vector{Int}
    # Core CSR storage (reused across calls for 0 B warmed allocations).
    core_verts::Vector{Int}
    core_idx::Vector{Int}
    core_order::Vector{Int}
    k_colors::Vector{Int}
    k_offsets::Vector{Int}
    k_targets::Vector{Int}
    k_edge_colors::Vector{Int}
    k_mults::Vector{Int}
    # Output / lifting buffers.
    perm::Vector{Int}
    rank::Vector{Int}
    tmp::Vector{Int}
    factors::Vector{Int}
    k_gen_offsets::Vector{Int}
    k_gen_domain::Vector{Int32}
    k_gen_images::Vector{Int32}
    k_orbits::Vector{Int}
    k_factors::Vector{Int}
end

function TwoCoreScratch()
    return TwoCoreScratch(
        Int[],
        Int[],
        Int[],
        Int[],
        UInt8[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[],
        Int[1],
        Int32[],
        Int32[],
        Int[],
        Int[],
    )
end

# Peels all degree-1 tree appendages from a connected, simple, uniform-edge-color undirected
# graph `g` with `m >= n`. Returns `0` immediately if `n < 19`, `g` has a self-loop, no
# degree-1 vertex exists, or the canonical threshold `n - |K| >= max(16, n >> 4)` is not met.
# Otherwise populates `tc` with the 2-core CSR `K` and AHU tree metadata and returns `|K|`.
function _try_peel_twocore!(tc::TwoCoreScratch, g::ColoredMultigraph{false}, n::Int)::Int
    (n >= 19 && g.num_edges >= n) || return 0
    offsets = g.offsets
    targets = g.targets
    deg = tc.deg
    resize!(deg, n)
    @inbounds for v in 1:n
        deg[v] = 0
    end
    @inbounds for u in 1:n
        for idx in offsets[u]:(offsets[u + 1] - 1)
            v = targets[idx]
            u == v && return 0
            deg[u] += 1
            deg[v] += 1
        end
    end

    queue = tc.queue
    resize!(queue, n)
    qtail = 0
    @inbounds for v in 1:n
        if deg[v] == 1
            qtail += 1
            queue[qtail] = v
        end
    end
    iszero(qtail) && return 0

    # Build full symmetric adjacency CSR.
    m = g.num_edges
    adj_off = tc.adj_offsets
    adj_tgt = tc.adj_targets
    resize!(adj_off, n + 1)
    resize!(adj_tgt, 2 * m)
    @inbounds adj_off[1] = 1
    @inbounds for v in 1:n
        adj_off[v + 1] = adj_off[v] + deg[v]
    end
    cursor = tc.tmp
    resize!(cursor, n)
    @inbounds for v in 1:n
        cursor[v] = adj_off[v]
    end
    @inbounds for u in 1:n
        for idx in offsets[u]:(offsets[u + 1] - 1)
            v = targets[idx]
            su = cursor[u]
            adj_tgt[su] = v
            cursor[u] = su + 1
            sv = cursor[v]
            adj_tgt[sv] = u
            cursor[v] = sv + 1
        end
    end

    # Iterative leaf peeling.
    peeled = tc.peeled
    parent = tc.parent
    height = tc.height
    resize!(peeled, n)
    resize!(parent, n)
    resize!(height, n)
    @inbounds for v in 1:n
        peeled[v] = 0x00
        parent[v] = 0
        height[v] = 1
    end
    qhead = 1
    max_h = 0
    @inbounds while qhead <= qtail
        u = queue[qhead]
        qhead += 1
        peeled[u] = 0x01
        hu = height[u]
        hu > max_h && (max_h = hu)
        p = 0
        for e in adj_off[u]:(adj_off[u + 1] - 1)
            w = adj_tgt[e]
            if iszero(peeled[w])
                p = w
                break
            end
        end
        iszero(p) && return 0
        parent[u] = p
        hp = hu + 1
        hp > height[p] && (height[p] = hp)
        deg[p] -= 1
        if deg[p] == 1
            qtail += 1
            queue[qtail] = p
        end
    end

    n_peeled = qtail
    n_core = n - n_peeled
    (n_core >= 3 && n_peeled >= max(16, n >> 4)) || return 0

    # Build child CSR for all 1:n (peeled nodes and core roots).
    child_off = tc.child_offsets
    children = tc.children
    resize!(child_off, n + 1)
    resize!(children, n_peeled)
    @inbounds for v in 1:(n + 1)
        child_off[v] = 0
    end
    @inbounds for i in 1:n_peeled
        child_off[parent[queue[i]] + 1] += 1
    end
    @inbounds child_off[1] = 1
    @inbounds for v in 1:n
        child_off[v + 1] += child_off[v]
        cursor[v] = child_off[v]
    end
    @inbounds for i in 1:n_peeled
        u = queue[i]
        p = parent[u]
        slot = cursor[p]
        children[slot] = u
        cursor[p] = slot + 1
    end

    # Group peeled vertices by height 1..max_h.
    level_off = tc.level_offsets
    level_nodes = tc.level_nodes
    resize!(level_off, max_h + 2)
    resize!(level_nodes, n_peeled)
    @inbounds for h in 1:(max_h + 2)
        level_off[h] = 0
    end
    @inbounds for i in 1:n_peeled
        level_off[height[queue[i]] + 1] += 1
    end
    @inbounds level_off[1] = 1
    @inbounds for h in 1:max_h
        level_off[h + 1] += level_off[h]
    end
    # Use `deg` as per-height write cursor (`max_h <= n`).
    @inbounds for h in 1:max_h
        deg[h] = level_off[h]
    end
    @inbounds for i in 1:n_peeled
        u = queue[i]
        hu = height[u]
        slot = deg[hu]
        level_nodes[slot] = u
        deg[hu] = slot + 1
    end

    # Bottom-up AHU over heights 1..max_h with globally monotone IDs across heights.
    colors = g.colors
    node_id = tc.node_id
    sig_off = tc.sig_offsets
    sig_data = tc.sig_data
    resize!(node_id, n)
    resize!(sig_off, n)
    empty!(tc.tree_factors)

    next_id = 0
    @inbounds for h in 1:max_h
        lo = level_off[h]
        hi = level_off[h + 1] - 1
        lo > hi && continue
        empty!(sig_data)
        for idx in lo:hi
            u = level_nodes[idx]
            c_lo = child_off[u]
            c_hi = child_off[u + 1] - 1
            k = c_hi - c_lo + 1
            if k > 1
                _sort_children_by_id!(children, c_lo, c_hi, node_id)
                run = 1
                prev = node_id[children[c_lo]]
                for j in (c_lo + 1):c_hi
                    cur = node_id[children[j]]
                    if cur == prev
                        run += 1
                        push!(tc.tree_factors, run)
                    else
                        prev = cur
                        run = 1
                    end
                end
            end
            sig_off[u] = length(sig_data) + 1
            push!(sig_data, colors[u])
            push!(sig_data, k)
            for j in c_lo:c_hi
                push!(sig_data, node_id[children[j]])
            end
        end
        hi > lo && _sort_tree_nodes!(level_nodes, lo, hi, sig_off, sig_data)
        next_id += 1
        node_id[level_nodes[lo]] = next_id
        for idx in (lo + 1):hi
            u = level_nodes[idx]
            prev = level_nodes[idx - 1]
            if !_tree_sig_equal(sig_off, sig_data, prev, u)
                next_id += 1
            end
            node_id[u] = next_id
        end
    end

    # Collect core vertices in ascending order, sort children of core roots, build core colors.
    core_verts = tc.core_verts
    core_idx = tc.core_idx
    core_order = tc.core_order
    resize!(core_verts, n_core)
    resize!(core_idx, n)
    resize!(core_order, n_core)
    ci = 0
    empty!(sig_data)
    @inbounds for v in 1:n
        if iszero(peeled[v])
            ci += 1
            core_verts[ci] = v
            core_idx[v] = ci
            core_order[ci] = v
            c_lo = child_off[v]
            c_hi = child_off[v + 1] - 1
            k = c_hi - c_lo + 1
            if k > 1
                _sort_children_by_id!(children, c_lo, c_hi, node_id)
                run = 1
                prev = node_id[children[c_lo]]
                for j in (c_lo + 1):c_hi
                    cur = node_id[children[j]]
                    if cur == prev
                        run += 1
                        push!(tc.tree_factors, run)
                    else
                        prev = cur
                        run = 1
                    end
                end
            end
            sig_off[v] = length(sig_data) + 1
            push!(sig_data, colors[v])
            push!(sig_data, k)
            for j in c_lo:c_hi
                push!(sig_data, node_id[children[j]])
            end
        else
            core_idx[v] = 0
        end
    end
    n_core > 1 && _sort_tree_nodes!(core_order, 1, n_core, sig_off, sig_data)

    k_colors = tc.k_colors
    resize!(k_colors, n_core)
    rank = 1
    @inbounds begin
        prev = core_order[1]
        k_colors[core_idx[prev]] = 1
        for i in 2:n_core
            cur = core_order[i]
            if !_tree_sig_equal(sig_off, sig_data, prev, cur)
                rank += 1
            end
            k_colors[core_idx[cur]] = rank
            prev = cur
        end
    end

    # Compute subtree sizes bottom-up (queue[1:n_peeled] is in topological leaf-to-root order).
    sub_size = tc.sub_size
    resize!(sub_size, n)
    @inbounds for v in 1:n
        sub_size[v] = 1
    end
    @inbounds for i in 1:n_peeled
        u = queue[i]
        sub_size[parent[u]] += sub_size[u]
    end

    # Precompute canonical AHU DFS preorder per core root (reusing `queue` as explicit stack).
    pre_ord = tc.pre_ord
    pre_pos = tc.pre_pos
    resize!(pre_ord, n)
    resize!(pre_pos, n)
    pos = 0
    @inbounds for i in 1:n_core
        r = core_verts[i]
        top = 1
        queue[1] = r
        while top > 0
            u = queue[top]
            top -= 1
            pos += 1
            pre_ord[pos] = u
            pre_pos[u] = pos
            c_lo = child_off[u]
            c_hi = child_off[u + 1] - 1
            for j in c_hi:-1:c_lo
                top += 1
                queue[top] = children[j]
            end
        end
    end

    # Materialize core graph K into CSR buffers (core_verts is ascending, so targets stay sorted).
    k_offsets = tc.k_offsets
    k_targets = tc.k_targets
    resize!(k_offsets, n_core + 1)
    empty!(k_targets)
    @inbounds for i in 1:n_core
        k_offsets[i] = length(k_targets) + 1
        u = core_verts[i]
        for idx in offsets[u]:(offsets[u + 1] - 1)
            j = core_idx[targets[idx]]
            iszero(j) || push!(k_targets, j)
        end
    end
    k_m = length(k_targets)
    @inbounds k_offsets[n_core + 1] = k_m + 1
    old_ec = length(tc.k_edge_colors)
    if old_ec != k_m
        resize!(tc.k_edge_colors, k_m)
        resize!(tc.k_mults, k_m)
        if k_m > old_ec
            @inbounds for idx in (old_ec + 1):k_m
                tc.k_edge_colors[idx] = 1
                tc.k_mults[idx] = 1
            end
        end
    end
    return n_core
end

@inline function _twocore_graph(tc::TwoCoreScratch)::ColoredMultigraph{false}
    return ColoredMultigraph{false}(
        tc.k_colors,
        tc.k_offsets,
        tc.k_targets,
        tc.k_edge_colors,
        tc.k_mults,
        length(tc.k_targets),
    )
end

# Lifts canonical permutation and order from 2-core K back to the full graph G.
function _twocore_lift_canon!(
    tc::TwoCoreScratch,
    colors::AbstractVector{Int},
    n::Int,
    n_core::Int,
    cK_perm::AbstractVector{Int},
    cK_order::Int,
    cK_factors::AbstractVector{Int},
)::Int
    perm = tc.perm
    rank = tc.rank
    resize!(perm, n)
    resize!(rank, n)
    core_verts = tc.core_verts
    pre_ord = tc.pre_ord
    pre_pos = tc.pre_pos
    sub_size = tc.sub_size

    pos = 0
    @inbounds for qp in 1:n_core
        r = core_verts[cK_perm[qp]]
        pr = pre_pos[r]
        sz = sub_size[r]
        for t in 0:(sz - 1)
            pos += 1
            perm[pos] = pre_ord[pr + t]
        end
    end

    c1 = @inbounds colors[1]
    uniform = true
    @inbounds for v in 2:n
        if colors[v] != c1
            uniform = false
            break
        end
    end
    uniform || _stable_sort_by_color!(perm, tc.tmp, colors, n)
    @inbounds for p in 1:n
        rank[perm[p]] = p
    end

    factors = tc.factors
    empty!(factors)
    order = cK_order
    if iszero(order)
        @inbounds for f in cK_factors
            f > 1 && push!(factors, f)
        end
    elseif order > 1
        push!(factors, order)
    end
    @inbounds for f in tc.tree_factors
        f > 1 || continue
        push!(factors, f)
        if !iszero(order)
            order, overflowed = Base.mul_with_overflow(order, f)
            overflowed && (order = 0)
        end
    end
    iszero(order) || empty!(factors)
    return order
end

# Lifts AutomorphismGroup of 2-core K currently in `ws.aut` back to the full graph G,
# writing lifted CSR generators, exact orbits, and exact order factors into `ws.aut`.
function _twocore_lift_aut!(
    tc::TwoCoreScratch, aut::AutomorphismScratch, n::Int, n_core::Int, GK_order::Int
)::Int
    # Snapshot K's CSR generators, orbits, and overflow factors.
    ngo = length(aut.gen_offsets)
    ngd = length(aut.gen_domain)
    resize!(tc.k_gen_offsets, ngo)
    copyto!(tc.k_gen_offsets, 1, aut.gen_offsets, 1, ngo)
    resize!(tc.k_gen_domain, ngd)
    ngd > 0 && copyto!(tc.k_gen_domain, 1, aut.gen_domain, 1, ngd)
    resize!(tc.k_gen_images, ngd)
    ngd > 0 && copyto!(tc.k_gen_images, 1, aut.gen_images, 1, ngd)
    resize!(tc.k_orbits, n_core)
    copyto!(tc.k_orbits, 1, aut.orbits, 1, n_core)
    nkf = length(aut.factors)
    resize!(tc.k_factors, nkf)
    nkf > 0 && copyto!(tc.k_factors, 1, aut.factors, 1, nkf)

    _aut_reset!(aut, n)
    core_verts = tc.core_verts
    pre_ord = tc.pre_ord
    pre_pos = tc.pre_pos
    sub_size = tc.sub_size
    k_off = tc.k_gen_offsets
    k_dom = tc.k_gen_domain
    k_img = tc.k_gen_images
    k_orbits = tc.k_orbits
    ng = ngo - 1

    # 1. Lift each generator of Aut(K) blockwise across attached AHU-ordered subtrees.
    @inbounds for g_idx in 1:ng
        lo = k_off[g_idx]
        hi = k_off[g_idx + 1] - 1
        total_s = 0
        for j in lo:hi
            total_s += sub_size[core_verts[Int(k_dom[j])]]
        end
        if length(aut.tmp_dom) < total_s
            resize!(aut.tmp_dom, total_s)
            resize!(aut.tmp_img, total_s)
        end
        pos = 0
        for j in lo:hi
            r1 = core_verts[Int(k_dom[j])]
            r2 = core_verts[Int(k_img[j])]
            p1 = pre_pos[r1]
            p2 = pre_pos[r2]
            sz = sub_size[r1]
            for t in 0:(sz - 1)
                pos += 1
                aut.tmp_dom[pos] = Int32(pre_ord[p1 + t])
                aut.tmp_img[pos] = Int32(pre_ord[p2 + t])
            end
        end
        _aut_push_unsorted_gen!(aut, total_s)
    end

    # 2. Emit internal tree wreath generators once per Aut(K)-orbit of core vertices.
    node_id = tc.node_id
    child_off = tc.child_offsets
    children = tc.children
    stack = tc.queue
    @inbounds for i in 1:n_core
        k_orbits[i] == i || continue
        r = core_verts[i]
        sub_size[r] > 1 || continue
        wtop = 1
        stack[1] = r
        while wtop > 0
            u = stack[wtop]
            wtop -= 1
            c_lo = child_off[u]
            c_hi = child_off[u + 1] - 1
            j1 = c_lo
            while j1 <= c_hi
                v1 = children[j1]
                id1 = node_id[v1]
                j2 = j1
                while j2 < c_hi && node_id[children[j2 + 1]] == id1
                    j2 += 1
                end
                k = j2 - j1 + 1
                # Recurse into representative `v1` only; S_k conjugates it to siblings.
                wtop += 1
                stack[wtop] = v1
                if k >= 2
                    s = sub_size[v1]
                    v2 = children[j1 + 1]
                    p1 = pre_pos[v1]
                    p2 = pre_pos[v2]
                    if s == 1
                        _aut_push_transposition!(aut, pre_ord[p1], pre_ord[p2])
                    else
                        need = 2 * s
                        if length(aut.tmp_dom) < need
                            resize!(aut.tmp_dom, need)
                            resize!(aut.tmp_img, need)
                        end
                        pos = 0
                        for t in 0:(s - 1)
                            a = Int32(pre_ord[p1 + t])
                            b = Int32(pre_ord[p2 + t])
                            pos += 1
                            aut.tmp_dom[pos] = a
                            aut.tmp_img[pos] = b
                            pos += 1
                            aut.tmp_dom[pos] = b
                            aut.tmp_img[pos] = a
                        end
                        _aut_push_unsorted_gen!(aut, need)
                    end
                    if k >= 3
                        need = k * s
                        if length(aut.tmp_dom) < need
                            resize!(aut.tmp_dom, need)
                            resize!(aut.tmp_img, need)
                        end
                        pos = 0
                        for j in 0:(k - 1)
                            va = children[j1 + j]
                            vb = children[j1 + (j + 1 == k ? 0 : j + 1)]
                            pa = pre_pos[va]
                            pb = pre_pos[vb]
                            for t in 0:(s - 1)
                                pos += 1
                                aut.tmp_dom[pos] = Int32(pre_ord[pa + t])
                                aut.tmp_img[pos] = Int32(pre_ord[pb + t])
                            end
                        end
                        _aut_push_unsorted_gen!(aut, need)
                    end
                end
                j1 = j2 + 1
            end
        end
    end

    _aut_compute_orbits!(aut, n)

    order = GK_order
    if iszero(order)
        @inbounds for f in tc.k_factors
            f > 1 && push!(aut.factors, f)
        end
    elseif order > 1
        push!(aut.factors, order)
    end
    @inbounds for f in tc.tree_factors
        f > 1 || continue
        push!(aut.factors, f)
        if !iszero(order)
            order, overflowed = Base.mul_with_overflow(order, f)
            overflowed && (order = 0)
        end
    end
    iszero(order) || empty!(aut.factors)
    return order
end

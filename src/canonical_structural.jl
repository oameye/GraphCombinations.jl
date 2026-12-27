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

struct StructuralScratch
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
end

StructuralScratch() = StructuralScratch((Int[] for _ in 1:20)...)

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
# Writes `ord[1:n]` (grouped by increasing `colors`), fills `ss.factors`, returns `order`.
function _canonicalize_cycle_order!(
    ss::StructuralScratch, colors::AbstractVector{Int}, n::Int, undirected::Bool
)::Int
    cyc = ss.cyc
    seq = ss.seq
    ord = ss.ord
    resize!(seq, n)
    resize!(ord, n)
    c1 = @inbounds colors[cyc[1]]
    uniform = true
    @inbounds for i in 1:n
        ci = colors[cyc[i]]
        seq[i] = ci
        uniform &= (ci == c1)
    end
    empty!(ss.factors)
    if uniform
        copyto!(ord, 1, cyc, 1, n)
        order = undirected ? 2 * n : n
        push!(ss.factors, order)
        return order
    end
    period = _kmp_period(seq, ss.fail, n)
    r_fwd = _booth_min_rotation(seq, ss.seq2, ss.fail, n)
    rot_order = div(n, period)
    if !undirected
        @inbounds for k in 1:n
            idx = r_fwd + k - 1
            idx > n && (idx -= n)
            ord[k] = cyc[idx]
        end
        _stable_sort_by_color!(ord, ss.tmp, colors, n)
        push!(ss.factors, rot_order)
        return rot_order
    end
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
# `ss.deg[1:n]`. Writes `ss.ord[1:n]` (grouped by `colors`), `ss.factors`, returns `order`.
function _canonicalize_tree_adj!(
    ss::StructuralScratch, colors::AbstractVector{Int}, n::Int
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

    # 5. Group canonical positions by increasing vertex color (if non-uniform).
    c_first = @inbounds colors[1]
    uniform = true
    @inbounds for v in 2:n
        if colors[v] != c_first
            uniform = false
            break
        end
    end
    uniform || _stable_sort_by_color!(ord, ss.tmp, colors, n)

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
# a simple cycle; otherwise writes `ss.ord[1:n]`, `ss.rank[1:n]`, and `ss.factors`, and
# returns `order` (`>= 0`, where `0` means `> typemax(Int)` with exact `ss.factors`).
function _try_canonicalize_structural_connected!(
    ss::StructuralScratch, g::ColoredMultigraph{D}, n::Int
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
            order = _canonicalize_cycle_order!(ss, g.colors, n, true)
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
            order = _canonicalize_tree_adj!(ss, g.colors, n)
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
        order = _canonicalize_cycle_order!(ss, g.colors, n, false)
    end

    # Compute inverse rank in `ss.rank[1:n]`.
    ord = ss.ord
    rank = ss.rank
    resize!(rank, n)
    @inbounds for pos in 1:n
        rank[ord[pos]] = pos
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
    comp_colors::Vector{Int},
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
            order = _canonicalize_cycle_order!(ss, comp_colors, sz, true)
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
            order = _canonicalize_tree_adj!(ss, comp_colors, sz)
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
        order = _canonicalize_cycle_order!(ss, comp_colors, sz, false)
    end

    ord = ss.ord
    copyto!(buffer.canonical_to_old, 1, ord, 1, sz)
    @inbounds for pos in 1:sz
        buffer.old_to_canonical[ord[pos]] = pos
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

# --- O(n) exact automorphism-group generator extraction for simple trees and cycles ---

function _cycle_automorphism_generators(
    ss::StructuralScratch, colors::AbstractVector{Int}, n::Int, undirected::Bool
)::Tuple{Int,Vector{Int},Vector{Vector{Int}}}
    cyc = ss.cyc
    seq = ss.seq
    resize!(seq, n)
    c1 = @inbounds colors[cyc[1]]
    uniform = true
    @inbounds for i in 1:n
        ci = colors[cyc[i]]
        seq[i] = ci
        uniform &= (ci == c1)
    end
    gens = Vector{Vector{Int}}()
    if uniform
        g_rot = Vector{Int}(undef, n)
        @inbounds for i in 1:n
            nxt = i == n ? 1 : i + 1
            g_rot[cyc[i]] = cyc[nxt]
        end
        push!(gens, g_rot)
        if undirected && n >= 3
            g_ref = Vector{Int}(undef, n)
            @inbounds for i in 1:n
                g_ref[cyc[i]] = cyc[n + 1 - i]
            end
            push!(gens, g_ref)
            order = 2 * n
        else
            order = n
        end
        return (order, Int[order], gens)
    end

    period = _kmp_period(seq, ss.fail, n)
    rot_order = div(n, period)
    if rot_order > 1
        g_rot = Vector{Int}(undef, n)
        @inbounds for i in 1:n
            nxt = i + period
            nxt > n && (nxt -= n)
            g_rot[cyc[i]] = cyc[nxt]
        end
        push!(gens, g_rot)
    end
    if !undirected
        return (rot_order, rot_order > 1 ? Int[rot_order] : Int[], gens)
    end

    r_fwd = _booth_min_rotation(seq, ss.seq2, ss.fail, n)
    rev = ss.queue
    resize!(rev, n)
    @inbounds for k in 1:n
        rev[k] = seq[n - k + 1]
    end
    r_rev = _booth_min_rotation(rev, ss.seq2, ss.fail, n)
    palindromic = true
    @inbounds for k in 0:(n - 1)
        ifwd = r_fwd + k
        ifwd > n && (ifwd -= n)
        irev = r_rev + k
        irev > n && (irev -= n)
        if seq[ifwd] != rev[irev]
            palindromic = false
            break
        end
    end
    order = rot_order
    if palindromic
        g_ref = Vector{Int}(undef, n)
        @inbounds for k in 0:(n - 1)
            ifwd = r_fwd + k
            ifwd > n && (ifwd -= n)
            ibwd = n - r_rev + 1 - k
            ibwd <= 0 && (ibwd += n)
            g_ref[cyc[ifwd]] = cyc[ibwd]
        end
        # Guard against n == 2 or degenerate identity (for n >= 3 a cycle reflection moves vertices).
        is_id = true
        @inbounds for v in 1:n
            if g_ref[v] != v
                is_id = false
                break
            end
        end
        is_id || push!(gens, g_ref)
        order = 2 * rot_order
    end
    return (order, order > 1 ? Int[order] : Int[], gens)
end

function _tree_automorphism_generators(
    ss::StructuralScratch, colors::AbstractVector{Int}, n::Int
)::Union{Nothing,Tuple{Int,Vector{Int},Vector{Vector{Int}}}}
    deg = ss.deg
    adj_off = ss.adj_offsets
    adj_tgt = ss.adj_targets
    queue = ss.queue
    resize!(queue, n)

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
        head > layer_end && return nothing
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
    (remaining == 1 ? head <= tail : head + 1 <= tail) || return nothing
    c1 = @inbounds queue[head]
    bicentered = (remaining == 2)
    c2 = bicentered ? (@inbounds queue[head + 1]) : 0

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
    qtail == n || return nothing

    @inbounds child_off[1] = 1
    @inbounds for v in 1:n
        child_off[v + 1] += child_off[v]
    end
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

    if bicentered && @inbounds node_id[c1] == node_id[c2]
        push!(ss.factors, 2)
    end

    # Compute subtree sizes bottom-up using `deg` as `sub_size`.
    sub_size = deg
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

    # Iterative canonical DFS preorder into `pre_ord`, recording `pre_pos[v]` and `sub_end[v]`.
    pre_ord = ss.ord
    pre_pos = ss.rank
    sub_end = ss.tmp
    resize!(pre_ord, n)
    resize!(pre_pos, n)
    resize!(sub_end, n)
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
        sub_end[u] = pos + sub_size[u] - 1
        c_lo = child_off[u]
        c_hi = child_off[u + 1] - 1
        for j in c_hi:-1:c_lo
            top += 1
            queue[top] = children[j]
        end
    end

    # Extract minimal wreath generating set (only recurse into one representative per run).
    gens = Vector{Vector{Int}}()
    wtop = 0
    if bicentered && @inbounds node_id[c1] == node_id[c2]
        s = @inbounds sub_size[c1]
        p = collect(1:n)
        p1 = @inbounds pre_pos[c1]
        p2 = @inbounds pre_pos[c2]
        @inbounds for r in 0:(s - 1)
            a = pre_ord[p1 + r]
            b = pre_ord[p2 + r]
            p[a] = b
            p[b] = a
        end
        push!(gens, p)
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
                p = collect(1:n)
                p1 = pre_pos[v1]
                p2 = pre_pos[v2]
                for r in 0:(s - 1)
                    a = pre_ord[p1 + r]
                    b = pre_ord[p2 + r]
                    p[a] = b
                    p[b] = a
                end
                push!(gens, p)
                if k >= 3
                    pc = collect(1:n)
                    for j in 0:(k - 1)
                        va = children[j1 + j]
                        vb = children[j1 + (j + 1 == k ? 0 : j + 1)]
                        pa = pre_pos[va]
                        pb = pre_pos[vb]
                        for r in 0:(s - 1)
                            pc[pre_ord[pa + r]] = pre_ord[pb + r]
                        end
                    end
                    push!(gens, pc)
                end
            end
            j1 = j2 + 1
        end
    end

    order = 1
    @inbounds for f in ss.factors
        order, overflowed = Base.mul_with_overflow(order, f)
        if overflowed
            order = 0
            break
        end
    end
    return (order, collect(ss.factors), gens)
end

function _try_automorphism_group_structural_raw(
    ss::StructuralScratch, g::ColoredMultigraph{D}, n::Int
)::Union{Nothing,Tuple{Int,Vector{Int},Vector{Vector{Int}}}} where {D}
    m = @inbounds g.offsets[n + 1] - 1
    if !D
        (m == n - 1 || (n >= 3 && m == n)) || return nothing
    else
        m == n || return nothing
    end
    offsets = g.offsets
    targets = g.targets
    mults = g.multiplicities
    deg = ss.deg
    resize!(deg, n)
    @inbounds for v in 1:n
        deg[v] = 0
    end
    if !D
        @inbounds for u in 1:n
            for idx in offsets[u]:(offsets[u + 1] - 1)
                mults[idx] == 1 || return nothing
                v = targets[idx]
                u == v && return nothing
                deg[u] += 1
                deg[v] += 1
            end
        end
        if m == n
            @inbounds for v in 1:n
                deg[v] == 2 || return nothing
            end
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
                i > 1 && cur == 1 && return nothing
                cyc[i] = cur
                a = adj_tgt[2 * (cur - 1) + 1]
                b = adj_tgt[2 * (cur - 1) + 2]
                nxt = (a == prev) ? b : a
                prev = cur
                cur = nxt
            end
            return _cycle_automorphism_generators(ss, g.colors, n, true)
        else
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
            return _tree_automorphism_generators(ss, g.colors, n)
        end
    else
        @inbounds for u in 1:n
            offsets[u + 1] - offsets[u] == 1 || return nothing
            idx = offsets[u]
            mults[idx] == 1 || return nothing
            v = targets[idx]
            u == v && return nothing
            deg[v] += 1
        end
        @inbounds for v in 1:n
            deg[v] == 1 || return nothing
        end
        cyc = ss.cyc
        resize!(cyc, n)
        cur = 1
        @inbounds for i in 1:n
            i > 1 && cur == 1 && return nothing
            cyc[i] = cur
            cur = targets[offsets[cur]]
        end
        return _cycle_automorphism_generators(ss, g.colors, n, false)
    end
end

using Random: AbstractRNG, MersenneTwister, randperm

"""
    BenchmarkGraph

Simple colored graph specification used by the multi-solver benchmark suite.
Vertices are 1-based (`1:n`), `colors` has length `n`, and optional `edge_colors`
(empty for uniform edge color 1) has length `length(edges)`.
"""
struct BenchmarkGraph
    name::String
    n::Int
    directed::Bool
    edges::Vector{Pair{Int,Int}}
    colors::Vector{Int}
    family::Symbol
    edge_colors::Vector{Int}
end

function BenchmarkGraph(
    name::String,
    n::Int,
    directed::Bool,
    edges::Vector{Pair{Int,Int}},
    colors::Vector{Int},
    family::Symbol,
)
    return BenchmarkGraph(name, n, directed, edges, colors, family, Int[])
end

"""
    relabel_random(g::BenchmarkGraph, rng::AbstractRNG) -> BenchmarkGraph

Return an isomorphic copy of `g` with vertices randomly permuted using `rng`.
"""
function relabel_random(g::BenchmarkGraph, rng::AbstractRNG)
    n = g.n
    perm = randperm(rng, n)
    new_colors = Vector{Int}(undef, n)
    @inbounds for u in 1:n
        new_colors[perm[u]] = g.colors[u]
    end
    new_edges = Vector{Pair{Int,Int}}(undef, length(g.edges))
    @inbounds for (i, (u, v)) in enumerate(g.edges)
        a = perm[u]
        b = perm[v]
        if !g.directed && a > b
            new_edges[i] = b => a
        else
            new_edges[i] = a => b
        end
    end
    if isempty(g.edge_colors)
        sort!(new_edges)
        return BenchmarkGraph(g.name, n, g.directed, new_edges, new_colors, g.family)
    end
    order = sortperm(new_edges)
    return BenchmarkGraph(
        g.name, n, g.directed, new_edges[order], new_colors, g.family, g.edge_colors[order]
    )
end

# ---------------------------------------------------------------------------
# Graph family constructors
# ---------------------------------------------------------------------------

function _g_petersen()
    e = Pair{Int,Int}[]
    for v in 1:5
        push!(e, v => mod1(v + 1, 5), v => (5 + v), (5 + v) => (5 + mod1(v + 2, 5)))
    end
    return BenchmarkGraph("petersen", 10, false, e, ones(Int, 10), :small)
end

function _g_paley(p::Int, fam::Symbol)
    res = Set(mod(x * x, p) for x in 1:(p - 1))
    e = [u => v for u in 1:p for v in (u + 1):p if mod(v - u, p) in res]
    return BenchmarkGraph("paley-$p", p, false, e, ones(Int, p), fam)
end

function _g_rook(s::Int, fam::Symbol)
    idx(r, c) = (r - 1) * s + c
    e = Pair{Int,Int}[]
    for r in 1:s, c in 1:s
        for c2 in (c + 1):s
            push!(e, idx(r, c) => idx(r, c2))
        end
        for r2 in (r + 1):s
            push!(e, idx(r, c) => idx(r2, c))
        end
    end
    n = s * s
    return BenchmarkGraph("rook-$s", n, false, e, ones(Int, n), fam)
end

function _g_shrikhande()
    idx(x, y) = mod(x, 4) * 4 + mod(y, 4) + 1
    e = Pair{Int,Int}[]
    for x in 0:3, y in 0:3, (dx, dy) in ((1, 0), (0, 1), (1, 1))
        push!(e, idx(x, y) => idx(x + dx, y + dy))
    end
    return BenchmarkGraph("shrikhande", 16, false, e, ones(Int, 16), :small)
end

function _g_cycle(n::Int)
    e = [v => mod1(v + 1, n) for v in 1:n]
    fam = n <= 64 ? :small : (n <= 128 ? :med : :sparse)
    return BenchmarkGraph("cycle-$n", n, false, e, ones(Int, n), fam)
end

function _g_hypercube(d::Int, fam::Symbol)
    n = 1 << d
    e = Pair{Int,Int}[]
    for v in 0:(n - 1), b in 0:(d - 1)
        nb = v ⊻ (1 << b)
        v < nb && push!(e, (v + 1) => (nb + 1))
    end
    return BenchmarkGraph("hypercube-$d", n, false, e, ones(Int, n), fam)
end

function _g_johnson(m::Int, k::Int, fam::Symbol)
    subs = Vector{Vector{Int}}()
    function gen(start::Int, cur::Vector{Int})
        if length(cur) == k
            push!(subs, copy(cur))
            return nothing
        end
        for x in start:(m - (k - length(cur)) + 1)
            push!(cur, x)
            gen(x + 1, cur)
            pop!(cur)
        end
        return nothing
    end
    gen(1, Int[])
    n = length(subs)
    masks = [sum(1 << (x - 1) for x in s) for s in subs]
    e = Pair{Int,Int}[]
    for i in 1:n, j in (i + 1):n
        if count_ones(masks[i] & masks[j]) == k - 1
            push!(e, i => j)
        end
    end
    return BenchmarkGraph("johnson-$m-$k", n, false, e, ones(Int, n), fam)
end

function _g_triangular(n0::Int, fam::Symbol)
    verts = NTuple{2,Int}[]
    for a in 1:n0, b in (a + 1):n0
        push!(verts, (a, b))
    end
    nv = length(verts)
    e = Pair{Int,Int}[]
    for i in 1:nv, j in (i + 1):nv
        a, b = verts[i], verts[j]
        if a[1] == b[1] || a[1] == b[2] || a[2] == b[1] || a[2] == b[2]
            push!(e, i => j)
        end
    end
    return BenchmarkGraph("triangular-$n0", nv, false, e, ones(Int, nv), fam)
end

function _g_hadamard_sylvester(k::Int, fam::Symbol)
    h = 1 << k
    n = 4 * h
    e = Pair{Int,Int}[]
    for r in 0:(h - 1), c in 0:(h - 1)
        sgn = iseven(count_ones(r & c))
        rp, rm = 2r + 1, 2r + 2
        cp, cm = 2h + 2c + 1, 2h + 2c + 2
        if sgn
            push!(e, rp => cp, rm => cm)
        else
            push!(e, rp => cm, rm => cp)
        end
    end
    return BenchmarkGraph("hadamard-$h", n, false, e, ones(Int, n), fam)
end

function _g_hadamard_paley(q::Int, fam::Symbol)
    res = Set(mod(x * x, q) for x in 1:(q - 1))
    h = q + 1
    H = Matrix{Int}(undef, h, h)
    for i in 1:h, j in 1:h
        if i == 1 || j == 1
            H[i, j] = 1
        elseif i == j
            H[i, j] = -1
        else
            d = mod(j - i, q)
            H[i, j] = (d in res) ? 1 : -1
        end
    end
    n = 4 * h
    e = Pair{Int,Int}[]
    for r in 0:(h - 1), c in 0:(h - 1)
        rp, rm = 2r + 1, 2r + 2
        cp, cm = 2h + 2c + 1, 2h + 2c + 2
        if H[r + 1, c + 1] == 1
            push!(e, rp => cp, rm => cm)
        else
            push!(e, rp => cm, rm => cp)
        end
    end
    return BenchmarkGraph("hadamard-$h", n, false, e, ones(Int, n), fam)
end

function _g_pg2(q::Int, fam::Symbol)
    pts = NTuple{3,Int}[]
    for x in 0:(q - 1), y in 0:(q - 1), z in 0:(q - 1)
        (x == 0 && y == 0 && z == 0) && continue
        first_nz = x != 0 ? x : (y != 0 ? y : z)
        first_nz == 1 && push!(pts, (x, y, z))
    end
    m = length(pts)
    n = 2m
    e = Pair{Int,Int}[]
    for i in 1:m, j in 1:m
        p, l = pts[i], pts[j]
        if mod(p[1] * l[1] + p[2] * l[2] + p[3] * l[3], q) == 0
            push!(e, i => (m + j))
        end
    end
    return BenchmarkGraph("pg2-$q", n, false, e, ones(Int, n), fam)
end

function _g_ag2(q::Int, fam::Symbol)
    pts = [(x, y) for x in 0:(q - 1) for y in 0:(q - 1)]
    lines = NTuple{3,Int}[]
    for a in 0:(q - 1), b in 0:(q - 1), c in 0:(q - 1)
        (a == 0 && b == 0) && continue
        nz = a != 0 ? a : b
        nz == 1 && push!(lines, (a, b, c))
    end
    np, nl = length(pts), length(lines)
    n = np + nl
    e = Pair{Int,Int}[]
    for i in 1:np, j in 1:nl
        x, y = pts[i]
        a, b, c = lines[j]
        mod(a * x + b * y + c, q) == 0 && push!(e, i => (np + j))
    end
    return BenchmarkGraph("ag2-$q", n, false, e, ones(Int, n), fam)
end

function _g_3i70(parity::Bool)
    n = 70
    e = Pair{Int,Int}[]
    for i in 0:(n - 1)
        push!(e, (i + 1) => (mod(i + 1, n) + 1))
        j = mod(3 * i, n)
        j != mod(i + 1, n) && j != i && push!(e, (i + 1) => (j + 1))
    end
    colors = parity ? [isodd(i) ? 1 : 2 for i in 1:n] : ones(Int, n)
    return BenchmarkGraph(parity ? "3i70-parity" : "3i70", n, true, e, colors, :med)
end

function _g_c12x2_c6x9()
    e = Pair{Int,Int}[]
    off = 0
    for _ in 1:2
        for v in 1:12
            push!(e, (off + v) => (off + mod1(v + 1, 12)))
        end
        off += 12
    end
    for _ in 1:9
        for v in 1:6
            push!(e, (off + v) => (off + mod1(v + 1, 6)))
        end
        off += 6
    end
    return BenchmarkGraph("C12x2+C6x9", off, true, e, ones(Int, off), :med)
end

function _g_random_undir(
    name::String, n::Int, p::Float64, ncols::Int, seed::Int, fam::Symbol
)
    rng = MersenneTwister(seed)
    e = Pair{Int,Int}[]
    for u in 1:n, v in (u + 1):n
        rand(rng) < p && push!(e, u => v)
    end
    colors = [mod1(i, ncols) for i in 1:n]
    return BenchmarkGraph(name, n, false, e, colors, fam)
end

function _g_random_dir(name::String, n::Int, p::Float64, seed::Int, fam::Symbol)
    rng = MersenneTwister(seed)
    e = Pair{Int,Int}[]
    for u in 1:n, v in 1:n
        u != v && rand(rng) < p && push!(e, u => v)
    end
    return BenchmarkGraph(name, n, true, e, ones(Int, n), fam)
end

function _g_random_sparse(n::Int, avg_deg::Int, directed::Bool, seed::Int)
    rng = MersenneTwister(seed)
    m_target = directed ? n * avg_deg : (n * avg_deg) ÷ 2
    seen = Set{Tuple{Int,Int}}()
    sizehint!(seen, m_target)
    e = Pair{Int,Int}[]
    sizehint!(e, m_target)
    while length(e) < m_target
        u = rand(rng, 1:n)
        v = rand(rng, 1:n)
        u == v && continue
        key = directed ? (u, v) : (min(u, v), max(u, v))
        if !(key in seen)
            push!(seen, key)
            push!(e, key[1] => key[2])
        end
    end
    tag = (directed ? "random-di-" : "random-sp-") * string(n)
    return BenchmarkGraph(tag, n, directed, e, ones(Int, n), :random)
end

function _g_bintree(depth::Int)
    n = (1 << depth) - 1
    e = Pair{Int,Int}[]
    for v in 1:(n ÷ 2)
        push!(e, v => 2v, v => 2v + 1)
    end
    return BenchmarkGraph("bintree-$n", n, false, e, ones(Int, n), :tree)
end

function _g_grid(r::Int, c::Int; torus::Bool=false, fam::Symbol=:sparse)
    n = r * c
    e = Pair{Int,Int}[]
    idx(i, j) = i * c + j + 1
    for i in 0:(r - 1), j in 0:(c - 1)
        u = idx(i, j)
        if j + 1 < c
            push!(e, u => idx(i, j + 1))
        elseif torus
            push!(e, idx(i, 0) => u)
        end
        if i + 1 < r
            push!(e, u => idx(i + 1, j))
        elseif torus
            push!(e, idx(0, j) => u)
        end
    end
    prefix = torus ? "torus" : "grid"
    return BenchmarkGraph("$(prefix)-$(r)x$(c)", n, false, e, ones(Int, n), fam)
end

function _g_latin_square(k::Int; perturb::Bool=false)
    L = [mod(r + c, k) for r in 0:(k - 1), c in 0:(k - 1)]
    if perturb && iseven(k) && k >= 4
        h = k ÷ 2
        L[1, 1], L[1, h + 1] = L[1, h + 1], L[1, 1]
        L[h + 1, 1], L[h + 1, h + 1] = L[h + 1, h + 1], L[h + 1, 1]
        if k >= 8
            L[2, 2], L[2, h + 2] = L[2, h + 2], L[2, 2]
            L[h + 2, 2], L[h + 2, h + 2] = L[h + 2, h + 2], L[h + 2, 2]
        end
    end
    n = k * k
    e = Pair{Int,Int}[]
    for r1 in 0:(k - 1), c1 in 0:(k - 1)
        u = r1 * k + c1 + 1
        s1 = L[r1 + 1, c1 + 1]
        for r2 in 0:(k - 1), c2 in 0:(k - 1)
            v = r2 * k + c2 + 1
            v <= u && continue
            if r1 == r2 || c1 == c2 || s1 == L[r2 + 1, c2 + 1]
                push!(e, u => v)
            end
        end
    end
    tag = perturb ? "latin-brk-$k" : "latin-cyc-$k"
    return BenchmarkGraph(tag, n, false, e, ones(Int, n), :srg)
end

function _g_sts_bose(t::Int)
    m = 2t + 1
    inv2 = t + 1
    qop(x, y) = mod((x + y) * inv2, m)
    vid(x, i) = i * m + x + 1
    blocks = NTuple{3,Int}[]
    for x in 0:(m - 1)
        push!(blocks, (vid(x, 0), vid(x, 1), vid(x, 2)))
    end
    for i in 0:2
        ni = mod(i + 1, 3)
        for x in 0:(m - 1), y in (x + 1):(m - 1)
            push!(blocks, (vid(x, i), vid(y, i), vid(qop(x, y), ni)))
        end
    end
    nb = length(blocks)
    e = Pair{Int,Int}[]
    for a in 1:nb, b in (a + 1):nb
        blk_a, blk_b = blocks[a], blocks[b]
        if blk_a[1] == blk_b[1] ||
            blk_a[1] == blk_b[2] ||
            blk_a[1] == blk_b[3] ||
            blk_a[2] == blk_b[1] ||
            blk_a[2] == blk_b[2] ||
            blk_a[2] == blk_b[3] ||
            blk_a[3] == blk_b[1] ||
            blk_a[3] == blk_b[2] ||
            blk_a[3] == blk_b[3]
            push!(e, a => b)
        end
    end
    return BenchmarkGraph("sts-$(3m)", nb, false, e, ones(Int, nb), :srg)
end

function _g_sp4(q::Int)
    pts = NTuple{4,Int}[]
    for a in 0:(q - 1), b in 0:(q - 1), c in 0:(q - 1), d in 0:(q - 1)
        (a == 0 && b == 0 && c == 0 && d == 0) && continue
        nz = a != 0 ? a : (b != 0 ? b : (c != 0 ? c : d))
        nz == 1 && push!(pts, (a, b, c, d))
    end
    n = length(pts)
    e = Pair{Int,Int}[]
    for i in 1:n, j in (i + 1):n
        x, y = pts[i], pts[j]
        val = mod(x[1] * y[2] - x[2] * y[1] + x[3] * y[4] - x[4] * y[3], q)
        val == 0 && push!(e, i => j)
    end
    return BenchmarkGraph("sp4-$q", n, false, e, ones(Int, n), :srg)
end

function _g_wreath_Ka_Cb(a::Int, b::Int)
    n = a * b
    e = Pair{Int,Int}[]
    for blk in 0:(b - 1)
        off = blk * a
        for i in 1:a, j in (i + 1):a
            push!(e, (off + i) => (off + j))
        end
        nxt = mod(blk + 1, b) * a
        for i in 1:a, j in 1:a
            u, v = off + i, nxt + j
            u < v ? push!(e, u => v) : push!(e, v => u)
        end
    end
    unique!(e)
    return BenchmarkGraph("wreath-K$(a)-C$(b)", n, false, e, ones(Int, n), :wreath)
end

function _g_php_cnf(m::Int)
    holes = m - 1
    nvars = m * holes
    n_pigeon_cl = m
    n_hole_cl = holes * (m * (m - 1) ÷ 2)
    n = 2 * nvars + n_pigeon_cl + n_hole_cl
    colors = Vector{Int}(undef, n)
    fill!(view(colors, 1:(2 * nvars)), 1)
    fill!(view(colors, (2 * nvars + 1):(2 * nvars + n_pigeon_cl)), 2)
    fill!(view(colors, (2 * nvars + n_pigeon_cl + 1):n), 3)
    e = Pair{Int,Int}[]
    pos_lit(i, j) = (i - 1) * holes + j
    neg_lit(i, j) = nvars + (i - 1) * holes + j
    for i in 1:m, j in 1:holes
        push!(e, pos_lit(i, j) => neg_lit(i, j))
    end
    for i in 1:m
        cl = 2 * nvars + i
        for j in 1:holes
            push!(e, pos_lit(i, j) => cl)
        end
    end
    cl = 2 * nvars + n_pigeon_cl
    for j in 1:holes, i1 in 1:m, i2 in (i1 + 1):m
        cl += 1
        push!(e, neg_lit(i1, j) => cl)
        push!(e, neg_lit(i2, j) => cl)
    end
    return BenchmarkGraph("php-$m", n, false, e, colors, :sat)
end

function _prism_edges(k::Int)
    e = Pair{Int,Int}[]
    for i in 1:k
        push!(e, i => mod1(i + 1, k))
        push!(e, (k + i) => (k + mod1(i + 1, k)))
        push!(e, i => (k + i))
    end
    return 2k, e
end

function _g_cfi_cubic(
    name::String, base_n::Int, base_edges::Vector{Pair{Int,Int}}, rigid::Bool
)
    inc = [Int[] for _ in 1:base_n]
    for (ei, (u, v)) in enumerate(base_edges)
        push!(inc[u], ei)
        push!(inc[v], ei)
    end
    m_base = length(base_edges)
    n = 4 * base_n + 2 * m_base
    parities = ((0, 0, 0), (0, 1, 1), (1, 0, 1), (1, 1, 0))
    e = Pair{Int,Int}[]
    for u in 1:base_n
        e1, e2, e3 = inc[u]
        for (pi, (s1, s2, s3)) in enumerate(parities)
            v_in = 4 * (u - 1) + pi
            push!(e, v_in => (4 * base_n + 2 * (e1 - 1) + s1 + 1))
            push!(e, v_in => (4 * base_n + 2 * (e2 - 1) + s2 + 1))
            push!(e, v_in => (4 * base_n + 2 * (e3 - 1) + s3 + 1))
        end
    end
    colors = if rigid
        c = Vector{Int}(undef, n)
        for u in 1:base_n, pi in 1:4
            c[4 * (u - 1) + pi] = u
        end
        for ei in 1:m_base
            c[4 * base_n + 2 * (ei - 1) + 1] = base_n + ei
            c[4 * base_n + 2 * (ei - 1) + 2] = base_n + ei
        end
        c
    else
        ones(Int, n)
    end
    return BenchmarkGraph(name, n, false, e, colors, rigid ? :cfi_rigid : :cfi)
end

function _g_cfi_general(
    name::String, nb::Int, base_edges::Vector{Pair{Int,Int}}; rigid::Bool=false
)
    deg = zeros(Int, nb)
    for (u, v) in base_edges
        deg[u] += 1
        deg[v] += 1
    end
    inc = [Int[] for _ in 1:nb]
    for (ei, (u, v)) in enumerate(base_edges)
        push!(inc[u], ei)
        push!(inc[v], ei)
    end
    e_a = [2 * ei - 1 for ei in 1:length(base_edges)]
    e_b = [2 * ei for ei in 1:length(base_edges)]
    next_v = 2 * length(base_edges)
    edges = Pair{Int,Int}[]
    colors = fill(1, next_v)
    for v in 1:nb
        d = deg[v]
        inc_v = inc[v]
        for mask in 0:((1 << d) - 1)
            isodd(count_ones(mask)) && continue
            next_v += 1
            push!(colors, rigid ? (v + 1) : 2)
            for k in 1:d
                ei = inc_v[k]
                ep = isodd(mask >> (k - 1)) ? e_b[ei] : e_a[ei]
                push!(edges, ep => next_v)
            end
        end
    end
    return BenchmarkGraph(name, next_v, false, edges, colors, :cfi)
end

function _g_cfi_torus(r::Int, c::Int; rigid::Bool=false)
    be = Pair{Int,Int}[]
    idx(i, j) = i * c + j + 1
    for i in 0:(r - 1), j in 0:(c - 1)
        u = idx(i, j)
        v1 = idx(i, mod(j + 1, c))
        v2 = idx(mod(i + 1, r), j)
        push!(be, min(u, v1) => max(u, v1))
        push!(be, min(u, v2) => max(u, v2))
    end
    unique!(be)
    tag = rigid ? "cfi-rigid-tor-$(r)x$(c)" : "cfi-tor-$(r)x$(c)"
    return _g_cfi_general(tag, r * c, be; rigid=rigid)
end

function _g_cfi_prism_frontier(k::Int; rigid::Bool=true)
    be = Pair{Int,Int}[]
    for i in 1:k
        ni = i == k ? 1 : i + 1
        push!(be, min(i, ni) => max(i, ni))
        push!(be, min(k + i, k + ni) => max(k + i, k + ni))
        push!(be, i => (k + i))
    end
    tag = rigid ? "cfi-rigid-p$k" : "cfi-prism-$k"
    return _g_cfi_general(tag, 2k, be; rigid=rigid)
end

function _g_miyazaki_true(k::Int; name::String="mz-$k")
    base_n = 2k
    n = 10 * base_n
    parities = ((0, 0, 0), (0, 1, 1), (1, 0, 1), (1, 1, 0))
    center(w, pi) = 10 * (w - 1) + pi
    port(w, p, b) = 10 * (w - 1) + 4 + 2 * (p - 1) + b + 1
    e = Pair{Int,Int}[]
    for w in 1:base_n
        for (pi, (s1, s2, s3)) in enumerate(parities)
            c = center(w, pi)
            push!(e, c => port(w, 1, s1))
            push!(e, c => port(w, 2, s2))
            push!(e, c => port(w, 3, s3))
        end
    end
    for i in 1:k
        u = 2i - 1
        v = 2i
        next_u = 2 * mod1(i + 1, k) - 1
        for b in 0:1
            push!(e, port(u, 1, b) => port(v, 1, b))
            push!(e, port(v, 2, b) => port(next_u, 2, b))
            push!(e, port(v, 3, b) => port(next_u, 3, b))
        end
    end
    colors = Vector{Int}(undef, n)
    col = 0
    for i in 1:k
        u, v = 2i - 1, 2i
        col += 1
        colors[port(u, 1, 0)] = col
        colors[port(u, 1, 1)] = col
        col += 1
        colors[port(v, 1, 0)] = col
        colors[port(v, 1, 1)] = col
    end
    for i in 1:k
        u, v = 2i - 1, 2i
        for p in 2:3
            col += 1
            colors[port(u, p, 0)] = col
            colors[port(u, p, 1)] = col
            col += 1
            colors[port(v, p, 0)] = col
            colors[port(v, p, 1)] = col
        end
    end
    for w in 1:base_n
        col += 1
        for pi in 1:4
            colors[center(w, pi)] = col
        end
    end
    return BenchmarkGraph(name, n, false, e, colors, :miyazaki)
end

function _g_miyazaki_3col(k::Int)
    n = 20 * k
    e = Pair{Int,Int}[]
    colors = Vector{Int}(undef, n)
    for b in 0:(k - 1)
        off = 20 * b
        for i in 1:4
            colors[off + i] = 1
        end
        for i in 5:12
            colors[off + i] = 2
        end
        for i in 13:20
            colors[off + i] = 3
        end
        for p in 0:3
            v = off + p + 1
            for q in 0:3
                bit = ((p >> 1) & 1) ⊻ (p & 1) ⊻ ((q >> 1) & 1) ⊻ (q & 1)
                push!(e, v => (off + 4 + 2q + 1 + bit))
            end
        end
        for q in 0:3
            push!(e, (off + 4 + 2q + 1) => (off + 12 + 2q + 1))
            push!(e, (off + 4 + 2q + 2) => (off + 12 + 2q + 2))
        end
        nxt = 20 * mod(b + 1, k)
        for j in 1:4
            push!(e, (off + 12 + j) => (nxt + 16 + j))
        end
    end
    return BenchmarkGraph("mz-$k", n, false, e, colors, :miyazaki)
end

# ---------------------------------------------------------------------------
# Standard corpora
# ---------------------------------------------------------------------------

"""
    core_corpus() -> Vector{BenchmarkGraph}

Return the 65-graph core benchmark suite (`n = 10..10000`) spanning small symmetric graphs,
medium structured/directed graphs, large dense/regular graphs, sparse structural families
(cycles, trees, grids, tori, random graphs), and CFI/Miyazaki instances.
"""
function core_corpus()
    k4_e = [1 => 2, 1 => 3, 1 => 4, 2 => 3, 2 => 4, 3 => 4]
    pet_e = Pair{Int,Int}[]
    for v in 1:5
        push!(pet_e, v => mod1(v + 1, 5), v => (5 + v), (5 + v) => (5 + mod1(v + 2, 5)))
    end
    cube_n, cube_e = _prism_edges(4)
    p6_n, p6_e = _prism_edges(6)
    p8_n, p8_e = _prism_edges(8)
    p10_n, p10_e = _prism_edges(10)
    p20_n, p20_e = _prism_edges(20)

    return BenchmarkGraph[
        # Group A: small (n <= 64)
        _g_petersen(),
        _g_paley(13, :small),
        _g_rook(4, :small),
        _g_shrikhande(),
        _g_cycle(31),
        _g_hypercube(5, :small),
        _g_pg2(5, :pg2),
        _g_hadamard_sylvester(4, :small),

        # Group B: medium (n = 65..128)
        _g_random_undir("random-66-3col", 66, 0.15, 3, 6601, :med),
        _g_3i70(true),
        _g_3i70(false),
        _g_paley(73, :med),
        _g_cycle(80),
        _g_hadamard_paley(19, :med),
        _g_c12x2_c6x9(),
        _g_rook(9, :med),
        _g_random_undir("random-100", 100, 0.10, 1, 10001, :med),
        _g_pg2(7, :pg2),
        _g_johnson(10, 3, :med),
        _g_hypercube(7, :med),
        _g_hadamard_sylvester(5, :med),

        # Group C: large dense/regular (n = 144..512)
        _g_rook(12, :large_dense),
        _g_johnson(11, 3, :large_dense),
        _g_paley(197, :large_dense),
        _g_hypercube(8, :large_dense),
        _g_rook(16, :large_dense),
        _g_hadamard_sylvester(6, :large_dense),
        _g_pg2(11, :pg2),
        _g_johnson(13, 3, :large_dense),
        _g_paley(313, :large_dense),
        _g_hypercube(9, :large_dense),

        # Group D: sparse structural (cycles, trees, grids, tori, random)
        _g_cycle(300),
        _g_cycle(1000),
        _g_cycle(2000),
        _g_cycle(10000),
        _g_bintree(8),
        _g_bintree(10),
        _g_bintree(12),
        _g_grid(15, 15; torus=false, fam=:sparse),
        _g_grid(16, 16; torus=true, fam=:sparse),
        _g_grid(20, 20; torus=false, fam=:sparse),
        _g_grid(20, 20; torus=true, fam=:sparse),
        _g_grid(50, 50; torus=false, fam=:sparse),
        _g_grid(50, 50; torus=true, fam=:sparse),
        _g_random_dir("random-di-200", 200, 0.03, 20001, :sparse),
        _g_random_undir("random-sp-1000", 1000, 0.006, 1, 100001, :sparse),
        _g_random_dir("random-di-1000", 1000, 0.004, 100002, :sparse),
        _g_random_undir("random-sp-2000", 2000, 0.003, 1, 200001, :sparse),
        _g_random_undir("random-sp-5000", 5000, 0.0012, 1, 500001, :sparse),
        _g_random_undir("random-sp-10000", 10000, 0.0006, 1, 1000001, :sparse),

        # Group E: CFI and Miyazaki torture tests
        _g_cfi_cubic("cfi-k4", 4, k4_e, false),
        _g_cfi_cubic("cfi-cube", cube_n, cube_e, false),
        _g_cfi_cubic("cfi-petersen", 10, pet_e, false),
        _g_cfi_cubic("cfi-prism-6", p6_n, p6_e, false),
        _g_cfi_cubic("cfi-rigid-cube", cube_n, cube_e, true),
        _g_cfi_cubic("cfi-rigid-p6", p6_n, p6_e, true),
        _g_cfi_cubic("cfi-rigid-p8", p8_n, p8_e, true),
        _g_cfi_cubic("cfi-rigid-p10", p10_n, p10_e, true),
        _g_cfi_cubic("cfi-rigid-p20", p20_n, p20_e, true),
        _g_miyazaki_true(4),
        _g_miyazaki_true(6),
        _g_miyazaki_true(8),
        _g_miyazaki_true(10),
        _g_miyazaki_true(20),
        _g_miyazaki_true(30),
    ]
end

"""
    frontier_corpus() -> Vector{BenchmarkGraph}

Return the 44-graph extreme frontier benchmark suite (`n = 70..50000`) covering dense
algebraic graphs, 1-WL-blind strongly regular graphs (Latin squares, Steiner triple
systems, symplectic polar graphs), projective/affine planes, twin-rich wreath products,
SAT pigeonhole CNF graphs, scaled CFI/Miyazaki families, and large sparse graphs.
"""
function frontier_corpus()
    return BenchmarkGraph[
        # Dense n = 257..1009 algebraic and regular
        _g_paley(313, :dense_alg),
        _g_paley(509, :dense_alg),
        _g_paley(733, :dense_alg),
        _g_rook(20, :rook),
        _g_rook(25, :rook),
        _g_triangular(25, :johnson),
        _g_johnson(13, 3, :johnson),
        _g_johnson(14, 3, :johnson),
        _g_johnson(15, 3, :johnson),
        _g_hadamard_sylvester(7, :hadamard),
        _g_hadamard_paley(83, :hadamard),

        # 1-WL-blind SRGs, Latin squares, STS, Sp(4,q), PG/AG
        _g_latin_square(12; perturb=false),
        _g_latin_square(12; perturb=true),
        _g_latin_square(16; perturb=true),
        _g_latin_square(20; perturb=false),
        _g_sts_bose(3),
        _g_sts_bose(4),
        _g_sts_bose(5),
        _g_sts_bose(6),
        _g_sp4(5),
        _g_sp4(7),
        _g_pg2(13, :pg),
        _g_pg2(17, :pg),
        _g_ag2(11, :pg),
        _g_ag2(13, :pg),

        # Huge-base wreath products, hypercube, and SAT CNF
        _g_hypercube(10, :cube),
        _g_wreath_Ka_Cb(8, 32),
        _g_wreath_Ka_Cb(4, 128),
        _g_wreath_Ka_Cb(16, 16),
        _g_php_cnf(10),
        _g_php_cnf(12),
        _g_php_cnf(15),

        # Adversarial CFI and Miyazaki at scale
        _g_cfi_torus(3, 3; rigid=false),
        _g_cfi_torus(4, 4; rigid=false),
        _g_cfi_torus(4, 4; rigid=true),
        _g_cfi_prism_frontier(50; rigid=true),
        _g_miyazaki_3col(50),
        _g_miyazaki_true(50; name="mz-true-50"),

        # Large sparse (n = 5000..50000)
        _g_bintree(14),
        _g_grid(100, 100; torus=false, fam=:grid),
        _g_grid(100, 100; torus=true, fam=:grid),
        _g_random_sparse(5000, 4, true, 101),
        _g_random_sparse(25000, 6, false, 202),
        _g_random_sparse(50000, 6, false, 303),
    ]
end

function _g_miyazaki_aug(k::Int; name::String="mz-aug-$k")
    base = _g_miyazaki_true(k; name=name)
    e = copy(base.edges)
    base_n = 2k
    center(w, pi) = 10 * (w - 1) + pi
    port(w, p, b) = 10 * (w - 1) + 4 + 2 * (p - 1) + b + 1
    for w in 1:base_n
        for a in 1:4, b in (a + 1):4
            push!(e, center(w, a) => center(w, b))
        end
        for p in 2:3
            push!(e, port(w, p, 0) => port(w, p, 1))
        end
    end
    return BenchmarkGraph(name, base.n, false, e, base.colors, :mz_aug)
end

function _g_edge_colored_dense(
    name::String, n::Int, p::Float64, n_ecols::Int, directed::Bool, seed::Int
)
    rng = MersenneTwister(seed)
    edges = Pair{Int,Int}[]
    ecols = Int[]
    if directed
        for u in 1:n, v in 1:n
            u == v && continue
            if rand(rng) < p
                push!(edges, u => v)
                push!(ecols, rand(rng, 1:n_ecols))
            end
        end
    else
        for u in 1:n, v in (u + 1):n
            if rand(rng) < p
                push!(edges, u => v)
                push!(ecols, rand(rng, 1:n_ecols))
            end
        end
    end
    return BenchmarkGraph(name, n, directed, edges, ones(Int, n), :edge_colored, ecols)
end

function _g_edge_colored_sparse(name::String, n::Int, avg_deg::Int, n_ecols::Int, seed::Int)
    rng = MersenneTwister(seed)
    m_target = (n * avg_deg) ÷ 2
    seen = Set{Tuple{Int,Int}}()
    sizehint!(seen, m_target)
    edges = Pair{Int,Int}[]
    ecols = Int[]
    sizehint!(edges, m_target)
    sizehint!(ecols, m_target)
    while length(edges) < m_target
        u = rand(rng, 1:n)
        v = rand(rng, 1:n)
        u == v && continue
        key = (min(u, v), max(u, v))
        if !(key in seen)
            push!(seen, key)
            push!(edges, key[1] => key[2])
            push!(ecols, rand(rng, 1:n_ecols))
        end
    end
    return BenchmarkGraph(name, n, false, edges, ones(Int, n), :edge_colored, ecols)
end

function _g_edge_colored_cayley(name::String, n::Int)
    seen = Set{Tuple{Int,Int}}()
    edges = Pair{Int,Int}[]
    ecols = Int[]
    steps = ((1, 1), (3, 2), (7, 3))
    for u in 0:(n - 1), (step, col) in steps
        v = mod(u + step, n)
        a, b = minmax(u + 1, v + 1)
        if !((a, b) in seen)
            push!(seen, (a, b))
            push!(edges, a => b)
            push!(ecols, col)
        end
    end
    return BenchmarkGraph(name, n, false, edges, ones(Int, n), :edge_colored, ecols)
end

"""
    mz_aug_corpus() -> Vector{BenchmarkGraph}

Return the Miyazaki augmented benchmark family (`mz-aug-20`, `mz-aug-30`, `mz-aug-50`).
"""
function mz_aug_corpus()
    return BenchmarkGraph[_g_miyazaki_aug(20), _g_miyazaki_aug(30), _g_miyazaki_aug(50)]
end

"""
    edge_colored_corpus() -> Vector{BenchmarkGraph}

Return the dedicated multi-edge-color micro-suite covering dense 32v/64v, symmetric
circulant 32v, sparse 128v/260v, and directed 32v 3-edge-colored graphs.
"""
function edge_colored_corpus()
    return BenchmarkGraph[
        _g_edge_colored_dense("ec-dense-32-3col", 32, 0.50, 3, false, 3201),
        _g_edge_colored_dense("ec-dense-64-3col", 64, 0.35, 3, false, 6401),
        _g_edge_colored_cayley("ec-sym-32-3col", 32),
        _g_edge_colored_sparse("ec-sparse-128-3col", 128, 6, 3, 12801),
        _g_edge_colored_sparse("ec-sparse-260-3col", 260, 6, 3, 26001),
        _g_edge_colored_dense("ec-dir-32-3col", 32, 0.25, 3, true, 3202),
    ]
end

# Random tree: every vertex after the first attaches to an earlier one that still has room.
function _random_tree_edges(rng::AbstractRNG, n::Int, max_degree::Int)
    degree = zeros(Int, n)
    edges = Pair{Int,Int}[]
    for v in 2:n
        u = rand(rng, filter(w -> degree[w] < max_degree, 1:(v - 1)))
        push!(edges, u => v)
        degree[u] += 1
        degree[v] += 1
    end
    return edges, degree
end

# Tree with a few extra ring-closing edges, degree at most 4, and four vertex colors.
function _random_molecule_edges(rng::AbstractRNG, n::Int)
    edges, degree = _random_tree_edges(rng, n, 4)
    for _ in 1:cld(n, 8)
        open = filter(v -> degree[v] < 4, 1:n)
        u, v = minmax(rand(rng, open), rand(rng, open))
        (u == v || (u => v) in edges) && continue
        push!(edges, u => v)
        degree[u] += 1
        degree[v] += 1
    end
    return edges
end

# Random 3-regular graph by pairing half-edges until no loop or repeated edge remains.
function _random_cubic_edges(rng::AbstractRNG, n::Int)
    while true
        stubs = repeat(1:n, 3)[randperm(rng, 3n)]
        edges = [minmax(stubs[i], stubs[i + 1]) for i in 1:2:(3n)]
        all(e -> e[1] != e[2], edges) &&
            allunique(edges) &&
            return [u => v for (u, v) in edges]
    end
end

"""
    everyday_corpus() -> Vector{BenchmarkGraph}

Return 144 small random graphs (`n = 5..64`) of the kind that applications canonicalize in
bulk: sparse and dense graphs, vertex-colored graphs, digraphs, trees, 3-regular graphs, and
molecule-like graphs, with three random instances for every kind and size.
"""
function everyday_corpus()
    graphs = BenchmarkGraph[]
    for n in (5, 8, 12, 20, 32, 64), instance in 1:3
        rng = MersenneTwister(1000 * n + instance)
        pairs = [u => v for u in 1:n for v in (u + 1):n]
        arcs = [u => v for u in 1:n for v in 1:n if u != v]
        keep(candidates, degree) = filter(_ -> rand(rng) < degree / (n - 1), candidates)
        plain = ones(Int, n)
        cubic_order = n + isodd(n)
        kinds = [
            (:sparse, n, false, keep(pairs, min(3, n - 1)), plain),
            (:dense, n, false, keep(pairs, (n - 1) / 2), plain),
            (:colored, n, false, keep(pairs, min(3, n - 1)), rand(rng, 1:3, n)),
            (:directed, n, true, keep(arcs, 2), plain),
            (:directed_colored, n, true, keep(arcs, 2), rand(rng, 1:3, n)),
            (:tree, n, false, first(_random_tree_edges(rng, n, n)), plain),
            (
                :cubic,
                cubic_order,
                false,
                _random_cubic_edges(rng, cubic_order),
                ones(Int, cubic_order),
            ),
            (:molecule, n, false, _random_molecule_edges(rng, n), rand(rng, 1:4, n)),
        ]
        for (kind, order, directed, edges, colors) in kinds
            name = "$kind-$order-$instance"
            push!(graphs, BenchmarkGraph(name, order, directed, edges, colors, kind))
        end
    end
    return graphs
end

# ---------------------------------------------------------------------------
# DIMACS / bliss-format graph reader
# ---------------------------------------------------------------------------

function _parse_dimacs_stream(io::IO, name::String, directed::Bool, family::Symbol)
    n = -1
    colors = Int[]
    edges = Pair{Int,Int}[]
    for raw_line in eachline(io)
        line = strip(raw_line)
        isempty(line) && continue
        c0 = line[1]
        if c0 == 'c'
            continue
        elseif c0 == 'p'
            parts = split(line)
            length(parts) >= 4 || error("Malformed DIMACS header in $name: $line")
            n = parse(Int, parts[3])
            m_hint = parse(Int, parts[4])
            colors = zeros(Int, n)
            sizehint!(edges, max(m_hint, 0))
        elseif c0 == 'n'
            n < 0 && error("Vertex color line before 'p' header in $name")
            parts = split(line)
            length(parts) >= 3 || error("Malformed 'n' line in $name: $line")
            v = parse(Int, parts[2])
            col = parse(Int, parts[3])
            1 <= v <= n || error("Vertex index $v out of range 1:$n in $name")
            colors[v] = col
        elseif c0 == 'e'
            n < 0 && error("Edge line before 'p' header in $name")
            parts = split(line)
            length(parts) >= 3 || error("Malformed 'e' line in $name: $line")
            u = parse(Int, parts[2])
            v = parse(Int, parts[3])
            (1 <= u <= n && 1 <= v <= n) ||
                error("Edge ($u, $v) out of range 1:$n in $name")
            if directed
                push!(edges, u => v)
            elseif u != v
                push!(edges, min(u, v) => max(u, v))
            end
        end
    end
    n >= 0 || error("Missing 'p' header in DIMACS file $name")
    sort!(edges)
    unique!(edges)
    return BenchmarkGraph(name, n, directed, edges, colors, family)
end

"""
    read_dimacs_graph(path::AbstractString; directed::Bool=false, family::Symbol=:dimacs, name=nothing) -> BenchmarkGraph

Read a graph in standard DIMACS / bliss format (`p edge <n> <m>`, `n <v> <color>`,
`e <u> <v>`), supporting McKay-Piperno, Neuen-Schweitzer (`cfi-rigid-*`), and
Anders-Schweitzer (`sat`/`mip`) corpora. Gzip-compressed `.gz` files are decompressed
transparently via `gzip -dc`.
"""
function read_dimacs_graph(
    path::AbstractString;
    directed::Bool=false,
    family::Symbol=:dimacs,
    name::Union{Nothing,String}=nothing,
)
    graph_name = if name !== nothing
        name
    else
        base = basename(path)
        endswith(base, ".gz") ? base[1:(end - 3)] : base
    end
    if endswith(path, ".gz")
        return open(`gzip -dc $path`, "r") do io
            return _parse_dimacs_stream(io, graph_name, directed, family)
        end
    else
        return open(path, "r") do io
            return _parse_dimacs_stream(io, graph_name, directed, family)
        end
    end
end

"""
    dimacs_corpus(dir::AbstractString; directed::Bool=false) -> Vector{BenchmarkGraph}

Recursively load all DIMACS / bliss-format graph files under `dir`, sorted by relative
path. When files are organized in family subdirectories, the immediate parent directory
name is recorded as the graph `family`.
"""
function dimacs_corpus(dir::AbstractString; directed::Bool=false)
    isdir(dir) || error("DIMACS directory does not exist: $dir")
    root_abs = abspath(dir)
    paths = String[]
    for (cur_dir, _, files) in walkdir(root_abs)
        any(part -> startswith(part, "."), splitpath(relpath(cur_dir, root_abs))) &&
            continue
        for f in files
            startswith(f, ".") && continue
            endswith(f, ".md") && continue
            endswith(f, ".json") && continue
            push!(paths, joinpath(cur_dir, f))
        end
    end
    sort!(paths)
    graphs = BenchmarkGraph[]
    for p in paths
        rel = relpath(p, root_abs)
        parent = dirname(rel)
        fam = isempty(parent) || parent == "." ? :dimacs : Symbol(basename(parent))
        push!(graphs, read_dimacs_graph(p; directed=directed, family=fam))
    end
    return graphs
end

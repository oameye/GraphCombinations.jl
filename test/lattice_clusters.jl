using Test
using GraphCombinations

# Exact brute-force injective homomorphism oracle for cross-checking count_embeddings.
function _brute_force_embeddings(
    pattern::GraphCombinations.ColoredMultigraph{D},
    host::GraphCombinations.ColoredMultigraph{D};
    induced::Bool,
)::BigInt where {D}
    k = num_vertices(pattern)
    n = num_vertices(host)
    k == 0 && return BigInt(1)
    k > n && return BigInt(0)

    # Collect all edge colors occurring in either graph.
    all_colors = sort!(unique!(vcat(copy(pattern.edge_colors), copy(host.edge_colors))))

    mapping = zeros(Int, k)
    used = falses(n)
    inj_count = BigInt(0)

    function check_pair(u::Int, v::Int, hu::Int, hv::Int)::Bool
        for col in all_colors
            pm = multiplicity(pattern, u, v, col)
            hm = multiplicity(host, hu, hv, col)
            if induced
                hm == pm || return false
            else
                hm >= pm || return false
            end
        end
        return true
    end

    function dfs(u::Int)
        if u > k
            inj_count += 1
            return nothing
        end
        ucol = vertex_color(pattern, u)
        for h in 1:n
            used[h] && continue
            vertex_color(host, h) == ucol || continue
            # Check self-loop at u.
            check_pair(u, u, h, h) || continue
            ok = true
            for prev in 1:(u - 1)
                hp = mapping[prev]
                if !check_pair(prev, u, hp, h)
                    ok = false
                    break
                end
                if D && !check_pair(u, prev, h, hp)
                    ok = false
                    break
                end
            end
            ok || continue
            used[h] = true
            mapping[u] = h
            dfs(u + 1)
            used[h] = false
        end
        return nothing
    end

    dfs(1)
    aut_order = group_order(automorphism_group(pattern))
    q, r = divrem(inj_count, aut_order)
    @assert iszero(r) "Brute-force count $inj_count not divisible by |Aut| = $aut_order"
    return q
end

# Exact partition function Z(G) = sum_{s in {-1, +1}^V} exp(K * sum_{(u,v) in E} s_u s_v).
function _ising_log_partition(g::ColoredGraph, K::Float64)::Float64
    n = num_vertices(g)
    edges = [(e.src, e.dst) for e in edge_entries(g)]
    total = 0.0
    for mask in 0:((1 << n) - 1)
        energy = 0
        for (u, v) in edges
            su = ((mask >> (u - 1)) & 1) == 1 ? 1 : -1
            sv = ((mask >> (v - 1)) & 1) == 1 ? 1 : -1
            energy += su * sv
        end
        total += exp(K * energy)
    end
    return log(total)
end

# Exact Onsager free energy per site (-beta * f) for the 2D square-lattice Ising model
# evaluated via high-accuracy midpoint quadrature (periodic smooth integrand).
function _onsager_neg_beta_f(K::Float64; nquad::Int=2000)::Float64
    kappa = 2.0 * sinh(2.0 * K) / (cosh(2.0 * K)^2)
    kappa2 = kappa * kappa
    acc = 0.0
    for idx in 0:(nquad - 1)
        theta = pi * (idx + 0.5) / nquad
        s = sin(theta)
        acc += log(0.5 * (1.0 + sqrt(1.0 - kappa2 * s * s)))
    end
    return log(2.0 * cosh(2.0 * K)) + 0.5 * (acc / nquad)
end

# Minimal dual number type to verify AD-transparency of nlce_subcluster_weights.
struct _TestDual <: Real
    val::Float64
    deriv::Float64
end
Base.:+(a::_TestDual, b::_TestDual) = _TestDual(a.val + b.val, a.deriv + b.deriv)
Base.:-(a::_TestDual, b::_TestDual) = _TestDual(a.val - b.val, a.deriv - b.deriv)
function Base.:*(a::_TestDual, b::_TestDual)
    return _TestDual(a.val * b.val, a.val * b.deriv + a.deriv * b.val)
end
Base.:*(a::Integer, b::_TestDual) = _TestDual(Float64(a) * b.val, Float64(a) * b.deriv)
Base.:*(a::_TestDual, b::Integer) = b * a
Base.convert(::Type{_TestDual}, x::_TestDual) = x
Base.convert(::Type{_TestDual}, x::Real) = _TestDual(Float64(x), 0.0)
Base.promote_rule(::Type{_TestDual}, ::Type{<:Real}) = _TestDual
Base.zero(::Type{_TestDual}) = _TestDual(0.0, 0.0)
Base.iszero(x::_TestDual) = iszero(x.val) && iszero(x.deriv)

@testset "PeriodicLattice and build_lattice_ball" begin
    sq = square_lattice()
    @test sq.dim == 2
    @test sq.num_sublattices == 1
    @test length(sq.bonds) == 2

    # Reciprocal bonds are normalized and deduplicated.
    sq_dup = PeriodicLattice(
        [1], [(1, 1, (1, 0), 1), (1, 1, (-1, 0), 1), (1, 1, (0, 1), 1), (1, 1, (0, -1), 1)]
    )
    @test sq_dup == sq
    @test hash(sq_dup) == hash(sq)

    ball1, roots1 = build_lattice_ball(sq, 1)
    @test length(roots1) == 1
    @test num_vertices(ball1) == 5
    @test num_edges(ball1) == 4

    hc = honeycomb_lattice()
    @test hc.num_sublattices == 2
    ball_hc, roots_hc = build_lattice_ball(hc, 1)
    @test length(roots_hc) == 2
    @test num_vertices(ball_hc) == 6
    @test num_edges(ball_hc) == 5

    kag = kagome_lattice()
    @test kag.num_sublattices == 3
    @test length(kag.bonds) == 6

    cub = cubic_lattice()
    @test cub.dim == 3
    ball_cub, roots_cub = build_lattice_ball(cub, 1)
    @test num_vertices(ball_cub) == 7
    @test num_edges(ball_cub) == 6

    # Invalid arguments throw ArgumentError.
    @test_throws ArgumentError PeriodicLattice([1], [(1, 1, (0, 0), 1)])
    @test_throws ArgumentError PeriodicLattice([1], [(1, 2, (1, 0), 1)])
    @test_throws ArgumentError build_lattice_ball(sq, -1)
    @test_throws ArgumentError enumerate_clusters(sq, -1)
    @test_throws ArgumentError enumerate_clusters(sq, 2; mode=:invalid)
    @test_throws ArgumentError enumerate_clusters(ball1, 2; roots=[1, 1])
    @test_throws ArgumentError enumerate_clusters(
        ball1, 2; roots=[1], vertex_order=[1, 1, 2, 3, 4]
    )
end

@testset "Square lattice OEIS A001168 and Tang-Khatami-Rigol topological counts" begin
    sq = square_lattice()
    clusters = enumerate_clusters(sq, 8; mode=:site)

    # OEIS A001168: fixed polyominoes / site animals on square lattice (N = 1..8).
    expected_a001168 = BigInt[1, 2, 6, 19, 63, 216, 760, 2725]
    for n in 1:8
        total_emb = sum(
            c.lattice_constant for c in clusters if num_vertices(c.graph) == n;
            init=BigInt(0),
        )
        @test total_emb == expected_a001168[n]
    end

    # Exact topological isomorphism class counts on square lattice (Tang, Khatami & Rigol 2013):
    # N = 1..7: 1, 1, 1, 3, 4, 10, 19.
    expected_topo_counts = [1, 1, 1, 3, 4, 10, 19]
    for n in 1:7
        n_classes = count(c -> num_vertices(c.graph) == n, clusters)
        @test n_classes == expected_topo_counts[n]
    end

    # Every cluster is stored in canonical form with exact automorphism order.
    for c in clusters
        @test c.graph == canonical_form(c.graph)
        @test c.automorphism_order == group_order(automorphism_group(c.graph))
    end

    # Empty case for max_size = 0 in :site mode.
    @test isempty(enumerate_clusters(sq, 0; mode=:site))
end

@testset "Honeycomb isotropic vs Kitaev 3-edge-color conservation" begin
    hc_iso = honeycomb_lattice(; kitaev=false)
    hc_kit = honeycomb_lattice(; kitaev=true)

    iso_clusters = enumerate_clusters(hc_iso, 6; mode=:site)
    kit_clusters = enumerate_clusters(hc_kit, 6; mode=:site)

    # Exact honeycomb unit-cell embedding counts (2 sites per unit cell):
    # N = 1: 2 sites; N = 2: 3 bonds; N = 3: 6 wedges; ...
    @test sum(c.lattice_constant for c in iso_clusters if num_vertices(c.graph) == 1) == 2
    @test sum(c.lattice_constant for c in iso_clusters if num_vertices(c.graph) == 2) == 3
    @test sum(c.lattice_constant for c in iso_clusters if num_vertices(c.graph) == 3) == 6

    # Kitaev N = 2 has 3 distinct edge-colored dimers (colors 1, 2, 3), each with L = 1.
    kit_dimers = filter(c -> num_vertices(c.graph) == 2, kit_clusters)
    @test length(kit_dimers) == 3
    @test all(c -> c.lattice_constant == 1, kit_dimers)

    # At every order N = 1..6, summing lattice_constant over edge-colored Kitaev clusters
    # matches the isotropic honeycomb embedding count identically.
    for n in 1:6
        iso_sum = sum(
            c.lattice_constant for c in iso_clusters if num_vertices(c.graph) == n
        )
        kit_sum = sum(
            c.lattice_constant for c in kit_clusters if num_vertices(c.graph) == n
        )
        @test kit_sum == iso_sum
    end

    # Dropping edge colors from Kitaev clusters and regrouping reproduces isotropic clusters exactly.
    regrouped = Dict{ColoredGraph,BigInt}()
    for c in kit_clusters
        stripped = ColoredGraph(
            vertex_colors(c.graph), [(e.src, e.dst) for e in edge_entries(c.graph)]
        )
        cg = canonical_form(stripped)
        regrouped[cg] = get(regrouped, cg, BigInt(0)) + c.lattice_constant
    end
    for c in iso_clusters
        @test regrouped[c.graph] == c.lattice_constant
    end
    @test length(regrouped) == length(iso_clusters)
end

@testset "Triangular, kagome, cubic, and bond-mode clusters" begin
    # Triangular lattice fixed site animals (OEIS A001420): 1, 3, 11, 44, 186.
    tri = triangular_lattice()
    tri_clusters = enumerate_clusters(tri, 5; mode=:site)
    expected_tri = BigInt[1, 3, 11, 44, 186]
    for n in 1:5
        @test sum(c.lattice_constant for c in tri_clusters if num_vertices(c.graph) == n) ==
            expected_tri[n]
    end

    # Kagome lattice (3 sublattices, 6 bonds, 2 triangles per unit cell).
    kag = kagome_lattice()
    kag_clusters = enumerate_clusters(kag, 3; mode=:site)
    @test sum(c.lattice_constant for c in kag_clusters if num_vertices(c.graph) == 1) == 3
    @test sum(c.lattice_constant for c in kag_clusters if num_vertices(c.graph) == 2) == 6
    k3_canon = canonical_form(ColoredGraph(3, [1 => 2, 2 => 3, 3 => 1]))
    k3_match = filter(c -> c.graph == k3_canon, kag_clusters)
    @test length(k3_match) == 1 && k3_match[1].lattice_constant == 2

    # Cubic lattice site animals (OEIS A001931): 1, 3, 15, 86.
    cub = cubic_lattice()
    cub_clusters = enumerate_clusters(cub, 4; mode=:site)
    expected_cub = BigInt[1, 3, 15, 86]
    for n in 1:4
        @test sum(c.lattice_constant for c in cub_clusters if num_vertices(c.graph) == n) ==
            expected_cub[n]
    end

    # Square lattice bond animals: N_b = 0..5 -> 1, 2, 6, 22, 88, 372.
    sq = square_lattice()
    sq_bond = enumerate_clusters(sq, 5; mode=:bond)
    expected_bond = BigInt[1, 2, 6, 22, 88, 372]
    for nb in 0:5
        total_b = sum(
            c.lattice_constant for c in sq_bond if num_edges(c.graph) == nb; init=BigInt(0)
        )
        @test total_b == expected_bond[nb + 1]
    end

    # Custom vertex_order on finite host graph gives exact same total count when summing all roots.
    ball, roots = build_lattice_ball(sq, 3)
    rev_order = collect(num_vertices(ball):-1:1)
    c_fwd = enumerate_clusters(ball, 4; roots=roots, mode=:site)
    c_rev = enumerate_clusters(ball, 4; roots=roots, mode=:site, vertex_order=rev_order)
    @test c_fwd == c_rev
end

@testset "Exact count_embeddings vs brute-force oracle" begin
    # Undirected simple graphs (connected and disconnected patterns).
    simple_hosts = [
        ColoredGraph(5, [1 => 2, 2 => 3, 3 => 4, 4 => 5, 5 => 1, 1 => 3]),
        ColoredGraph(
            6, [1 => 2, 2 => 3, 3 => 4, 4 => 1, 1 => 5, 2 => 5, 3 => 6, 4 => 6, 5 => 6]
        ),
        ColoredGraph(6, [i => j for i in 1:6 for j in (i + 1):6]),
    ]
    simple_patterns = [
        ColoredGraph(0, Pair{Int,Int}[]),
        ColoredGraph(1, Pair{Int,Int}[]),
        ColoredGraph(2, Pair{Int,Int}[]),
        ColoredGraph(2, [1 => 2]),
        ColoredGraph(3, [1 => 2, 2 => 3]),
        ColoredGraph(3, [1 => 2, 2 => 3, 3 => 1]),
        ColoredGraph(4, [1 => 2, 2 => 3, 3 => 4, 4 => 1]),
        ColoredGraph(4, [1 => 2, 1 => 3, 1 => 4]),
        ColoredGraph(4, [1 => 2, 3 => 4]),
    ]
    for host in simple_hosts, pat in simple_patterns, induced in (true, false)
        @test count_embeddings(pat, host; induced=induced) ==
            _brute_force_embeddings(pat, host; induced=induced)
    end

    # Vertex-colored undirected graphs.
    vc_host = ColoredGraph(
        [1, 2, 1, 2, 1], [1 => 2, 2 => 3, 3 => 4, 4 => 5, 5 => 1, 1 => 4]
    )
    vc_pats = [
        ColoredGraph([1, 2], [1 => 2]),
        ColoredGraph([1, 1], [1 => 2]),
        ColoredGraph([1, 2, 1], [1 => 2, 2 => 3]),
        ColoredGraph([1, 2, 1, 2], [1 => 2, 2 => 3, 3 => 4, 4 => 1]),
    ]
    for pat in vc_pats, induced in (true, false)
        @test count_embeddings(pat, vc_host; induced=induced) ==
            _brute_force_embeddings(pat, vc_host; induced=induced)
    end

    # Edge-colored undirected graphs (Kitaev-style).
    ec_host = ColoredGraph(
        [1, 1, 1, 1, 1, 1],
        [(1, 2, 1), (2, 3, 2), (3, 4, 3), (4, 5, 1), (5, 6, 2), (6, 1, 3), (1, 4, 2)],
    )
    ec_pats = [
        ColoredGraph(2, [(1, 2, 1)]),
        ColoredGraph(2, [(1, 2, 2)]),
        ColoredGraph(3, [(1, 2, 1), (2, 3, 2)]),
        ColoredGraph(4, [(1, 2, 1), (2, 3, 2), (3, 4, 3)]),
        ColoredGraph(4, [(1, 2, 1), (2, 3, 2), (3, 4, 3), (4, 1, 2)]),
    ]
    for pat in ec_pats, induced in (true, false)
        @test count_embeddings(pat, ec_host; induced=induced) ==
            _brute_force_embeddings(pat, ec_host; induced=induced)
    end

    # Multigraphs and self-loops (undirected).
    mg_host = ColoredGraph(
        [1, 1, 2, 1],
        [
            (1, 2, 1),
            (1, 2, 1),
            (1, 2, 2),
            (2, 3, 1),
            (3, 4, 1),
            (3, 4, 1),
            (1, 4, 1),
            (1, 1, 1),
            (1, 1, 1),
            (4, 4, 1),
        ],
    )
    mg_pats = [
        ColoredGraph([1], [(1, 1, 1)]),
        ColoredGraph([1], [(1, 1, 1), (1, 1, 1)]),
        ColoredGraph([1, 1], [(1, 2, 1)]),
        ColoredGraph([1, 1], [(1, 2, 1), (1, 2, 1)]),
        ColoredGraph([1, 1], [(1, 2, 1), (1, 2, 2), (1, 1, 1)]),
        ColoredGraph([1, 2, 1], [(1, 2, 1), (2, 3, 1), (3, 3, 1)]),
    ]
    for pat in mg_pats, induced in (true, false)
        @test count_embeddings(pat, mg_host; induced=induced) ==
            _brute_force_embeddings(pat, mg_host; induced=induced)
    end

    # Directed graphs: simple, vertex-colored, edge-colored, multigraphs, loops.
    dg_host = ColoredDiGraph(
        [1, 1, 2, 1, 2],
        [
            (1, 2, 1),
            (2, 1, 1),
            (2, 3, 1),
            (3, 4, 2),
            (4, 1, 1),
            (1, 5, 1),
            (5, 4, 2),
            (4, 4, 1),
            (2, 3, 1),
        ],
    )
    dg_pats = [
        ColoredDiGraph([1], [(1, 1, 1)]),
        ColoredDiGraph([1, 1], [(1, 2, 1)]),
        ColoredDiGraph([1, 1], [(1, 2, 1), (2, 1, 1)]),
        ColoredDiGraph([1, 2], [(1, 2, 1)]),
        ColoredDiGraph([1, 2], [(1, 2, 1), (1, 2, 1)]),
        ColoredDiGraph([1, 2, 1], [(1, 2, 1), (2, 3, 2)]),
        ColoredDiGraph([1, 1, 2], [(1, 2, 1), (2, 3, 1), (1, 3, 1)]),
        ColoredDiGraph([1, 2, 1], [(1, 2, 1), (2, 3, 2), (3, 3, 1)]),
    ]
    for pat in dg_pats, induced in (true, false)
        @test count_embeddings(pat, dg_host; induced=induced) ==
            _brute_force_embeddings(pat, dg_host; induced=induced)
    end

    # Larger hosts exercising UInt128 bitset (n=70) and general CSR (n=135) paths.
    c70 = ColoredGraph(70, [i => mod1(i + 1, 70) for i in 1:70])
    c135 = ColoredGraph(135, [i => mod1(i + 1, 135) for i in 1:135])
    p3 = ColoredGraph(3, [1 => 2, 2 => 3])
    p4 = ColoredGraph(4, [1 => 2, 2 => 3, 3 => 4])
    @test count_embeddings(p3, c70; induced=true) == 70
    @test count_embeddings(p3, c70; induced=false) == 70
    @test count_embeddings(p4, c70; induced=true) == 70
    @test count_embeddings(p3, c135; induced=true) == 135
    @test count_embeddings(p3, c135; induced=false) == 135
    @test count_embeddings(p4, c135; induced=true) == 135

    # Directed cycle on 70 and 135 vertices.
    dc70 = ColoredDiGraph(70, [i => mod1(i + 1, 70) for i in 1:70])
    dc135 = ColoredDiGraph(135, [i => mod1(i + 1, 135) for i in 1:135])
    dp3 = ColoredDiGraph(3, [1 => 2, 2 => 3])
    @test count_embeddings(dp3, dc70; induced=true) == 70
    @test count_embeddings(dp3, dc135; induced=false) == 135
end

@testset "NLCE Mobius identity, type-genericity, and high-T square Ising model" begin
    sq = square_lattice()
    for order in 1:7
        clusters = enumerate_clusters(sq, order; mode=:site)
        M = nlce_embedding_matrix(clusters; induced=true)
        W = nlce_subcluster_weights(clusters; induced=true)
        L = BigInt[c.lattice_constant for c in clusters]

        # Matrix equation M * W == L.
        @test M * W == L
        # Additive observable O(C) = |V(C)| gives num_sublattices identically.
        @test sum(W[i] * num_vertices(clusters[i].graph) for i in eachindex(clusters)) ==
            sq.num_sublattices
        # Extensive bond count O(C) = |E(C)| gives bonds per unit cell for order >= 2.
        if order >= 2
            @test sum(W[i] * num_edges(clusters[i].graph) for i in eachindex(clusters)) ==
                length(sq.bonds)
        end
    end

    # Multi-sublattice lattices (honeycomb isotropic, honeycomb Kitaev, kagome, triangular).
    for (lat, ord) in (
        (honeycomb_lattice(), 5),
        (honeycomb_lattice(; kitaev=true), 5),
        (kagome_lattice(), 4),
        (triangular_lattice(), 4),
    )
        clusters = enumerate_clusters(lat, ord; mode=:site)
        W = nlce_subcluster_weights(clusters; induced=true)
        @test sum(W[i] * num_vertices(clusters[i].graph) for i in eachindex(clusters)) ==
            lat.num_sublattices
        @test sum(W[i] * num_edges(clusters[i].graph) for i in eachindex(clusters)) ==
            length(lat.bonds)
    end

    # Bond-mode NLCE Mobius identity (induced=false).
    for ord in 1:5
        clusters = enumerate_clusters(sq, ord; mode=:bond)
        M = nlce_embedding_matrix(clusters; induced=false)
        W = nlce_subcluster_weights(clusters; induced=false)
        L = BigInt[c.lattice_constant for c in clusters]
        @test M * W == L
        @test sum(W[i] * num_vertices(clusters[i].graph) for i in eachindex(clusters)) ==
            sq.num_sublattices
        @test sum(W[i] * num_edges(clusters[i].graph) for i in eachindex(clusters)) ==
            length(sq.bonds)
    end

    # Unsorted clusters passed to nlce_subcluster_weights still give identical weights.
    c5 = enumerate_clusters(sq, 5; mode=:site)
    W_sorted = nlce_subcluster_weights(c5; induced=true)
    perm_rev = reverse(collect(1:length(c5)))
    W_rev = nlce_subcluster_weights(c5[perm_rev]; induced=true)
    @test W_rev == W_sorted[perm_rev]

    # Type-generic nlce_subcluster_weights with Rational{BigInt}, Float64, and AD duals.
    M5 = nlce_embedding_matrix(c5; induced=true)
    L_rat = Rational{BigInt}[c.lattice_constant // 1 for c in c5]
    W_rat = nlce_subcluster_weights(M5, L_rat)
    @test eltype(W_rat) == Rational{BigInt}
    @test W_rat == Rational{BigInt}.(W_sorted)

    M5_f64 = Float64.(M5)
    L_dual = [_TestDual(Float64(c.lattice_constant), 1.0) for c in c5]
    W_dual = nlce_subcluster_weights(M5_f64, L_dual)
    @test eltype(W_dual) == _TestDual
    @test all(i -> isapprox(W_dual[i].val, Float64(W_sorted[i]); atol=1e-12), eachindex(c5))

    # High-T 2D square-lattice Ising model free energy per site (-beta * f) vs Onsager exact.
    K = 0.08
    exact_val = _onsager_neg_beta_f(K)

    c4 = enumerate_clusters(sq, 4; mode=:site)
    W4 = nlce_subcluster_weights(c4; induced=true)
    nlce4 = sum(
        Float64(W4[i]) * _ising_log_partition(c4[i].graph, K) for i in eachindex(c4)
    )

    c6 = enumerate_clusters(sq, 6; mode=:site)
    W6 = nlce_subcluster_weights(c6; induced=true)
    nlce6 = sum(
        Float64(W6[i]) * _ising_log_partition(c6[i].graph, K) for i in eachindex(c6)
    )

    err4 = abs(nlce4 - exact_val)
    err6 = abs(nlce6 - exact_val)
    # Order 4 misses O(tanh(K)^6) ~ 2 * 0.08^6 ~ 5e-7; order 6 misses O(tanh(K)^8) ~ 1e-8.
    @test err4 < 2e-6
    @test err6 < 2e-8
    @test err6 < err4 / 20
end

@testset "Thread determinism" begin
    sq = square_lattice()
    @test enumerate_clusters(sq, 6; mode=:site, threads=true) ==
        enumerate_clusters(sq, 6; mode=:site, threads=false)
    @test enumerate_clusters(sq, 4; mode=:bond, threads=true) ==
        enumerate_clusters(sq, 4; mode=:bond, threads=false)

    hc_kit = honeycomb_lattice(; kitaev=true)
    @test enumerate_clusters(hc_kit, 5; mode=:site, threads=true) ==
        enumerate_clusters(hc_kit, 5; mode=:site, threads=false)
end

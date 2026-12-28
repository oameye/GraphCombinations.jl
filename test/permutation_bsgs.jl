using Test
using Random
using GraphCombinations

# Custom forward-mode dual number to test generic differentiability of `project_invariant`.
struct _TestDual <: Real
    val::Float64
    der::Float64
end
Base.zero(::Type{_TestDual}) = _TestDual(0.0, 0.0)
Base.zero(::_TestDual) = _TestDual(0.0, 0.0)
Base.:+(a::_TestDual, b::_TestDual) = _TestDual(a.val + b.val, a.der + b.der)
Base.:/(a::_TestDual, k::Integer) = _TestDual(a.val / k, a.der / k)
function Base.isapprox(a::_TestDual, b::_TestDual; kwargs...)
    return isapprox(a.val, b.val; kwargs...) && isapprox(a.der, b.der; kwargs...)
end

# Brute-force closure of a permutation group of small degree for exact oracle checks.
function _brute_force_group(
    n::Int, gens::AbstractVector{<:AbstractVector{<:Integer}}
)::Set{Vector{Int}}
    id = collect(1:n)
    group = Set{Vector{Int}}([id])
    queue = Vector{Int}[id]
    qpos = 1
    while qpos <= length(queue)
        cur = queue[qpos]
        qpos += 1
        for g in gens
            nxt = Int[g[cur[v]] for v in 1:n]
            if !(nxt in group)
                push!(group, nxt)
                push!(queue, nxt)
            end
        end
    end
    return group
end

function _all_perms(n::Int)::Vector{Vector{Int}}
    n == 0 && return Vector{Int}[Int[]]
    p = collect(1:n)
    res = Vector{Vector{Int}}()
    while true
        push!(res, copy(p))
        GraphCombinations.next_permutation!(p) || break
    end
    return res
end

function _petersen_graph()::ColoredGraph
    edges = Pair{Int,Int}[
        1 => 2,
        2 => 3,
        3 => 4,
        4 => 5,
        5 => 1,
        6 => 8,
        8 => 10,
        10 => 7,
        7 => 9,
        9 => 6,
        1 => 6,
        2 => 7,
        3 => 8,
        4 => 9,
        5 => 10,
    ]
    return ColoredGraph(10, edges)
end

function _hypercube_graph(d::Int)::ColoredGraph
    n = 1 << d
    edges = Pair{Int,Int}[]
    for mask in 0:(n - 1)
        for bit in 0:(d - 1)
            nb = mask ⊻ (1 << bit)
            if mask < nb
                push!(edges, (mask + 1) => (nb + 1))
            end
        end
    end
    return ColoredGraph(n, edges)
end

@testset "PermutationBSGS edge cases" begin
    B0 = bsgs(0, Vector{Int}[])
    @test group_degree(B0) == 0
    @test !has_character(B0)
    @test !is_vanishing(B0)
    @test group_order(B0) == 1
    @test group_order(Int, B0) == 1
    @test has_trivial_automorphisms(B0)
    @test isempty(base_points(B0))
    @test Int[] in B0
    @test orbits(B0) == Int[]
    @test rand(B0) == Int[]
    @test project_invariant(B0, Float64[]) == Float64[]
    @test size(project_invariant(B0, zeros(Float64, 0, 0))) == (0, 0)

    B1 = bsgs(4, Vector{Int}[])
    @test group_order(B1) == 1
    @test has_trivial_automorphisms(B1)
    @test [1, 2, 3, 4] in B1
    @test !([2, 1, 3, 4] in B1)
    @test orbit(B1, 3) == [3]
    @test orbits(B1) == [1, 2, 3, 4]
    @test vertex_orbits(B1) == [[1], [2], [3], [4]]
    @test num_generators(B1) == 0
    @test isempty(generators(B1))
    @test isempty(sparse_generators(B1))
    @test_throws BoundsError generator(B1, 1)
    @test group_order(stabilizer(B1, 2)) == 1
    @test group_order(setwise_pair_stabilizer(B1, 1, 4)) == 1
    @test rand(B1) == [1, 2, 3, 4]

    # Generator and orbit accessors match AutomorphismGroup interface.
    g_path = ColoredGraph([1, 2, 1, 3], [1 => 2, 2 => 3, 2 => 4])
    G_path = automorphism_group(g_path)
    B_path = bsgs(G_path)
    @test vertex_orbits(B_path) == vertex_orbits(G_path) == [[1, 3], [2], [4]]
    @test num_generators(B_path) ==
        length(generators(B_path)) ==
        length(sparse_generators(B_path))
    @test num_generators(B_path) >= 1
    p1 = generator(B_path, 1)
    @test p1 isa SparsePermutation
    @test p1 == generators(B_path)[1]
    @test p1 in B_path
    @test _brute_force_group(4, [collect(p) for p in generators(B_path)]) == _brute_force_group(4, [collect(p) for p in generators(G_path)])
    @test_throws BoundsError generator(B_path, 0)
    @test_throws BoundsError generator(B_path, num_generators(B_path) + 1)

    # Invalid inputs rejected.
    @test_throws ArgumentError bsgs(-1, Vector{Int}[])
    @test_throws ArgumentError bsgs(3, [[1, 1, 2]])
    @test_throws ArgumentError bsgs(3, [[1, 2]])
    @test_throws ArgumentError bsgs(3, [[2, 1, 3]]; known_order=5)
    @test_throws ArgumentError bsgs(3, [[2, 1, 3]]; signs=[2])
    @test_throws ArgumentError bsgs(3, [[2, 1, 3]]; signs=[1, -1])
end

@testset "PermutationBSGS vs brute-force (n <= 8)" begin
    cases = [
        ("S4", 4, [[2, 1, 3, 4], [2, 3, 4, 1]]),
        ("A4", 4, [[2, 3, 1, 4], [2, 1, 4, 3]]),
        ("D4", 4, [[2, 3, 4, 1], [1, 4, 3, 2]]),
        ("C5", 5, [[2, 3, 4, 5, 1]]),
        ("S5", 5, [[2, 1, 3, 4, 5], [2, 3, 4, 5, 1]]),
        ("S3xS2", 5, [[2, 1, 3, 4, 5], [2, 3, 1, 4, 5], [1, 2, 3, 5, 4]]),
        ("diag_swap", 4, [[2, 1, 4, 3]]),
        ("D6", 6, [[2, 3, 4, 5, 6, 1], [6, 5, 4, 3, 2, 1]]),
        ("C2_wr_C3", 6, [[2, 1, 3, 4, 5, 6], [3, 4, 5, 6, 1, 2]]),
        ("intransitive_7", 7, [[2, 3, 1, 4, 5, 6, 7], [1, 2, 3, 5, 4, 7, 6]]),
        ("C8_and_flip", 8, [[2, 3, 4, 5, 6, 7, 8, 1], [8, 7, 6, 5, 4, 3, 2, 1]]),
        (
            "product_8",
            8,
            [[2, 1, 3, 4, 5, 6, 7, 8], [1, 2, 4, 3, 5, 6, 7, 8], [1, 2, 3, 4, 6, 7, 8, 5]],
        ),
    ]

    for (name, n, gens) in cases
        exact = _brute_force_group(n, gens)
        ord = length(exact)
        B_det = bsgs(n, gens)
        B_lv = bsgs(n, gens; known_order=ord)
        for B in (B_det, B_lv)
            @test group_order(B) == ord
            @test group_order(Int, B) == ord

            # Exact membership check.
            for g in exact
                @test g in B
            end
            if n <= 5
                for p in _all_perms(n)
                    @test (p in B) == (p in exact)
                end
            else
                # Test non-members and malformed vectors.
                @test !(fill(1, n) in B)
                @test !(collect(1:(n - 1)) in B)
                @test !([0; collect(2:n)] in B)
            end

            # Exact orbit and orbits checks.
            expected_orbits = zeros(Int, n)
            for v in 1:n
                orb_exact = sort!(unique(Int[g[v] for g in exact]))
                @test orbit(B, v) == orb_exact
                expected_orbits[v] = orb_exact[1]
            end
            @test orbits(B) == expected_orbits

            # Exact point stabilizer for every point `v in 1:n`.
            for v in 1:n
                stab_exact = Set(g for g in exact if g[v] == v)
                B_v = stabilizer(B, v)
                @test group_order(B_v) == length(stab_exact)
                for g in exact
                    @test (g in B_v) == (g in stab_exact)
                end
            end

            # Multi-point stabilizer.
            pts2 = [n, 1]
            stab2_exact = Set(
                g for g in exact if g[pts2[1]] == pts2[1] && g[pts2[2]] == pts2[2]
            )
            B_pts2 = stabilizer(B, pts2)
            @test group_order(B_pts2) == length(stab2_exact)
            for g in exact
                @test (g in B_pts2) == (g in stab2_exact)
            end

            # Exact setwise pair stabilizer for all pairs (u, v) on n <= 6 (and sample on n > 6).
            if n <= 6
                for u in 1:n, v in u:n
                    sp_exact = Set(
                        g for
                        g in exact if (g[u] == u && g[v] == v) || (g[u] == v && g[v] == u)
                    )
                    B_uv = setwise_pair_stabilizer(B, u, v)
                    @test group_order(B_uv) == length(sp_exact)
                    for g in exact
                        @test (g in B_uv) == (g in sp_exact)
                    end
                end
            else
                for (u, v) in ((1, 2), (1, 5), (3, 7), (4, n))
                    sp_exact = Set(
                        g for
                        g in exact if (g[u] == u && g[v] == v) || (g[u] == v && g[v] == u)
                    )
                    B_uv = setwise_pair_stabilizer(B, u, v)
                    @test group_order(B_uv) == length(sp_exact)
                    for g in exact
                        @test (g in B_uv) == (g in sp_exact)
                    end
                end
            end
        end
    end
end

@testset "PermutationBSGS on classic graphs and shallow trees" begin
    g_pet = _petersen_graph()
    g_k6 = ColoredGraph(6, [i => j for i in 1:6 for j in (i + 1):6])
    g_q5 = _hypercube_graph(5)
    g_c60 = ColoredGraph(60, [i => mod1(i + 1, 60) for i in 1:60])
    # Wreath-like 4 disjoint triangles: order 4! * 6^4 = 31104.
    g_wreath = ColoredGraph(
        12,
        [
            1 => 2,
            2 => 3,
            3 => 1,
            4 => 5,
            5 => 6,
            6 => 4,
            7 => 8,
            8 => 9,
            9 => 7,
            10 => 11,
            11 => 12,
            12 => 10,
        ],
    )
    # Disconnected mixed components: K_3 U K_3 U P_4 U K_1 -> 2 * 6 * 6 * 2 = 144.
    g_disc = ColoredGraph(
        11, [1 => 2, 2 => 3, 3 => 1, 4 => 5, 5 => 6, 6 => 4, 7 => 8, 8 => 9, 9 => 10]
    )

    graph_cases = [
        ("Petersen", g_pet, BigInt(120)),
        ("K6", g_k6, BigInt(720)),
        ("Q5", g_q5, BigInt(3840)),
        ("C60", g_c60, BigInt(120)),
        ("4K3_wreath", g_wreath, BigInt(31104)),
        ("disconnected", g_disc, BigInt(144)),
    ]

    for (name, g, expected_ord) in graph_cases
        G = automorphism_group(g)
        @test group_order(G) == expected_ord
        B = bsgs(G)
        @test group_order(B) == expected_ord
        @test orbits(B) == orbits(G)
        for gen in generators(G)
            @test gen in B
        end

        # Verify shallow Schreier tree depth bound on every level.
        n = B.n
        for lvl in 1:length(B.base)
            lo = B.orbit_offsets[lvl]
            hi = B.orbit_offsets[lvl + 1] - 1
            ol = hi - lo + 1
            limit = 2 * ceil(Int, log2(max(2, ol))) + 4
            base_pt = Int(B.base[lvl])
            off = (lvl - 1) * n
            max_d = 0
            for idx in lo:hi
                cur = Int(B.orbit_pts[idx])
                d = 0
                while cur != base_pt
                    d += 1
                    cur = Int(B.schreier_prev[off + cur])
                end
                d > max_d && (max_d = d)
            end
            @test max_d <= limit
        end
    end

    # Long prefix stabilizer exercising Las Vegas base change on S_12.
    B_s12 = bsgs(
        12,
        [[2, 1, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12], [2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 1]];
        known_order=factorial(12),
    )
    @test group_order(B_s12) == factorial(12)
    B_stab6 = stabilizer(B_s12, [12, 10, 8, 6, 4, 2])
    @test group_order(B_stab6) == factorial(6)
    for _ in 1:20
        p = rand(MersenneTwister(17), B_stab6)
        @test p in B_s12
        for fixed_pt in (12, 10, 8, 6, 4, 2)
            @test p[fixed_pt] == fixed_pt
        end
    end
    # Check Q5 stabilizer and setwise pair stabilizer orders.
    B_q5 = bsgs(automorphism_group(g_q5))
    @test group_order(stabilizer(B_q5, 1)) == 120
    # Adjacent edge (1, 2) in Q5: 5 neighbors, swap preserves edge -> 2 * (120 / 5) = 48.
    @test group_order(setwise_pair_stabilizer(B_q5, 1, 2)) == 48
    # Antipodal pair (1, 32) in Q5: fixing 1 fixes 32, swap exists -> 2 * 120 = 240.
    @test group_order(setwise_pair_stabilizer(B_q5, 1, 32)) == 240
end

@testset "PermutationBSGS Z_2 signed characters" begin
    # Consistent parity sign on S4.
    B_s4 = bsgs(4, [[2, 1, 3, 4], [2, 3, 4, 1]]; known_order=24, signs=[-1, -1])
    @test group_degree(B_s4) == 4
    @test has_character(B_s4)
    @test !is_vanishing(B_s4)
    @test group_order(B_s4) == 24
    # Stabilizer preserves sign consistency.
    B_s3 = stabilizer(B_s4, 4)
    @test has_character(B_s3) && !is_vanishing(B_s3) && group_order(B_s3) == 6

    # Odd cycle with sign -1 must vanish (both known_order and unknown_order!).
    B_c3_det = bsgs(3, [[2, 3, 1]]; signs=[-1])
    B_c3_lv = bsgs(3, [[2, 3, 1]]; known_order=3, signs=[-1])
    @test is_vanishing(B_c3_det)
    @test is_vanishing(B_c3_lv)

    # Even cycle with sign -1 is consistent.
    B_c4 = bsgs(4, [[2, 3, 4, 1]]; known_order=4, signs=[-1])
    @test !is_vanishing(B_c4)

    # Conjugate transpositions in S3 with opposite signs must vanish.
    B_bad_s3 = bsgs(3, [[2, 1, 3], [1, 3, 2]]; signs=[1, -1])
    @test is_vanishing(B_bad_s3)

    # Identity generator with sign -1 must vanish.
    B_bad_id = bsgs(3, [[1, 2, 3]]; signs=[-1])
    @test is_vanishing(B_bad_id)
end

@testset "Uniform random sampling (rand / rand!)" begin
    gens_d4 = [[2, 3, 4, 1], [1, 4, 3, 2]]
    B_d4 = bsgs(4, gens_d4; known_order=8)
    rng = MersenneTwister(2026)
    counts = Dict{Vector{Int},Int}()
    n_samples = 8000
    buf = Vector{Int}(undef, 4)
    for idx in 1:n_samples
        p = isodd(idx) ? rand(rng, B_d4) : copy(rand!(rng, buf, B_d4))
        @test p in B_d4
        counts[p] = get(counts, p, 0) + 1
    end
    @test length(counts) == 8
    expected = n_samples / 8
    chi2 = sum((c - expected)^2 / expected for c in values(counts))
    # 7 degrees of freedom: chi2 < 30 holds with p > 0.9999 for uniform draws.
    @test chi2 < 30.0

    # Reproducibility with seeded RNG.
    @test rand(MersenneTwister(99), B_d4) == rand(MersenneTwister(99), B_d4)
    out1 = Vector{Int}(undef, 4)
    out2 = Vector{Int}(undef, 4)
    @test rand!(MersenneTwister(99), out1, B_d4) == rand!(MersenneTwister(99), out2, B_d4)
    @test rand!(buf, B_d4) in B_d4
    @test_throws DimensionMismatch rand!(MersenneTwister(1), Vector{Int}(undef, 3), B_d4)

    # Vector sampling via Random.SamplerTrivial and 0 B warmed rand! allocations.
    batch1 = rand(MersenneTwister(7), B_d4, 4)
    @test batch1 isa Vector{Vector{Int}}
    @test length(batch1) == 4
    @test all(p -> p in B_d4, batch1)
    @test batch1 == rand(MersenneTwister(7), B_d4, 4)
    batch2 = rand(B_d4, 3)
    @test length(batch2) == 3 && all(p -> p in B_d4, batch2)

    rand!(rng, buf, B_d4)
    if iszero(Base.JLOptions().code_coverage)
        @test (@allocated rand!(rng, buf, B_d4)) == 0
    end
end

@testset "project_invariant (vectors, matrices, generic types)" begin
    g_house = ColoredGraph(5, [1 => 2, 2 => 3, 3 => 4, 4 => 1, 1 => 5, 2 => 5])
    G = automorphism_group(g_house)
    B = bsgs(G)
    exact = _brute_force_group(5, generators(G))

    x_f64 = Float64[1.2, -3.4, 5.6, 7.8, -0.5]
    expected_x = [sum(x_f64[g[i]] for g in exact) / length(exact) for i in 1:5]
    px_G = project_invariant(G, x_f64)
    px_B = project_invariant(B, x_f64)
    ws_proj = CanonicalizationWorkspace()
    px_G_view = project_invariant(automorphism_group!(ws_proj, g_house), x_f64)
    @test px_G ≈ expected_x
    @test px_B ≈ expected_x
    @test px_G_view ≈ expected_x
    @test project_invariant(B, px_B) ≈ px_B
    for g in exact
        @test [px_B[g[i]] for i in 1:5] ≈ px_B
    end

    # ComplexF64 vector and matrix.
    x_c64 = ComplexF64[1 + 2im, 3 - 1im, -2 + 4im, 0.5im, 7 - 3im]
    px_c64 = project_invariant(B, x_c64)
    @test eltype(px_c64) == ComplexF64
    @test px_c64 ≈ [sum(x_c64[g[i]] for g in exact) / length(exact) for i in 1:5]

    M_f64 = reshape(Float64.(1:25), 5, 5) .+ 0.25 .* Float64[i - 2j for i in 1:5, j in 1:5]
    expected_M = [
        sum(M_f64[g[i], g[j]] for g in exact) / length(exact) for i in 1:5, j in 1:5
    ]
    pM_G = project_invariant(G, M_f64)
    pM_B = project_invariant(B, M_f64)
    @test pM_G ≈ expected_M
    @test pM_B ≈ expected_M
    @test project_invariant(B, pM_B) ≈ pM_B
    for g in exact
        @test [pM_B[g[i], g[j]] for i in 1:5, j in 1:5] ≈ pM_B
    end

    M_c64 = ComplexF64.(M_f64) .+ im .* transpose(M_f64)
    pM_c64 = project_invariant(G, M_c64)
    @test eltype(pM_c64) == ComplexF64
    @test pM_c64 ≈ project_invariant(B, M_c64)

    # Differentiability via custom forward-mode dual numbers.
    x_dual = [_TestDual(x_f64[i], Float64(i)) for i in 1:5]
    px_dual = project_invariant(B, x_dual)
    @test eltype(px_dual) == _TestDual
    expected_der = [sum(Float64(g[i]) for g in exact) / length(exact) for i in 1:5]
    @test [d.val for d in px_dual] ≈ expected_x
    @test [d.der for d in px_dual] ≈ expected_der

    M_dual = [_TestDual(M_f64[i, j], Float64(i + 3j)) for i in 1:5, j in 1:5]
    pM_dual = project_invariant(B, M_dual)
    @test eltype(pM_dual) == _TestDual
    expected_M_der = [
        sum(Float64(g[i] + 3g[j]) for g in exact) / length(exact) for i in 1:5, j in 1:5
    ]
    @test [d.val for d in pM_dual] ≈ expected_M
    @test [d.der for d in pM_dual] ≈ expected_M_der

    # Dimension checks.
    @test_throws DimensionMismatch project_invariant(B, ones(3))
    @test_throws DimensionMismatch project_invariant(B, ones(4, 5))
end

@testset "Las Vegas BSGS rebase sampler and signed setwise_pair_stabilizer" begin
    # S_12 has base length 11 (> 8); stabilizing 5 points (> 4) hits _bsgs_rebase_las_vegas
    # and _bsgs_sample_i32! for both unsigned and signed groups.
    k12 = ColoredGraph(12, [i => j for i in 1:12 for j in (i + 1):12])
    B12 = bsgs(automorphism_group(k12))
    @test length(base_points(B12)) >= 9
    @test group_order(B12) == factorial(big(12))

    S12_stab = stabilizer(B12, [7, 8, 9, 10, 11])
    @test group_order(S12_stab) == factorial(big(7))
    for p in
        ([2, 1, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12], [12, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 1])
        @test p in S12_stab
    end
    @test !([1, 2, 3, 4, 5, 6, 8, 7, 9, 10, 11, 12] in S12_stab)

    # Signed S_10 (adjacent transpositions with sign -1 -> alternating sign character).
    gens10 = Vector{Vector{Int}}()
    signs10 = Int[]
    for i in 1:9
        p = collect(1:10)
        p[i], p[i + 1] = p[i + 1], p[i]
        push!(gens10, p)
        push!(signs10, -1)
    end
    B10_sgn = bsgs(10, gens10; known_order=factorial(big(10)), signs=signs10)
    @test length(base_points(B10_sgn)) == 9
    @test has_character(B10_sgn)

    S10_stab = stabilizer(B10_sgn, [6, 7, 8, 9, 10])
    @test group_order(S10_stab) == factorial(big(5))
    @test has_character(S10_stab)
    @test [2, 1, 3, 4, 5, 6, 7, 8, 9, 10] in S10_stab
    @test !([1, 2, 3, 4, 5, 7, 6, 8, 9, 10] in S10_stab)

    # Signed setwise_pair_stabilizer on Riemann-like signed group and signed S_10.
    B_riem_s = bsgs(
        4, [[2, 1, 3, 4], [1, 2, 4, 3], [3, 4, 1, 2]]; known_order=8, signs=[-1, -1, 1]
    )
    pair_riem = setwise_pair_stabilizer(B_riem_s, 1, 2)
    @test group_order(pair_riem) == 4
    @test has_character(pair_riem)
    @test [2, 1, 3, 4] in pair_riem
    @test [1, 2, 4, 3] in pair_riem
    @test !([3, 4, 1, 2] in pair_riem)

    pair_s10 = setwise_pair_stabilizer(B10_sgn, 2, 5)
    @test group_order(pair_s10) == 2 * factorial(big(8))
    @test has_character(pair_s10)
    swap25 = collect(1:10)
    swap25[2], swap25[5] = swap25[5], swap25[2]
    @test swap25 in pair_s10
    @test !([2, 1, 3, 4, 5, 6, 7, 8, 9, 10] in pair_s10)
end

@testset "Deterministic BSGS wreath-product scaling and vanishing sign guard" begin
    function check_schreier_refs(B::PermutationBSGS)
        L = length(B.base)
        n = B.n
        for lvl in 1:L
            live = Set{Int}()
            for k in lvl:L
                g = Int(B.level_head[k])
                while !iszero(g)
                    push!(live, g)
                    g = Int(B.gen_next[g])
                end
            end
            off = (lvl - 1) * n
            lo = B.orbit_offsets[lvl]
            hi = B.orbit_offsets[lvl + 1] - 1
            for idx in lo:hi
                pt = Int(B.orbit_pts[idx])
                sg = Int(B.schreier_gen[off + pt])
                if sg != Int(GraphCombinations.BSGS_ROOT_SENTINEL)
                    @test !iszero(sg)
                    @test abs(sg) in live
                end
            end
        end
    end

    for k in (12, 20)
        n = 5 * k
        p1 = collect(1:n)
        p1[1], p1[2] = 2, 1
        p2 = collect(1:n)
        p2[1], p2[2], p2[3], p2[4], p2[5] = 2, 3, 4, 5, 1
        q1 = collect(1:n)
        for i in 1:5
            q1[i] = 5 + i
            q1[5 + i] = i
        end
        q2 = collect(1:n)
        for b in 0:(k - 1)
            nb = mod(b + 1, k)
            for i in 1:5
                q2[5 * b + i] = 5 * nb + i
            end
        end
        B = bsgs(n, [p1, p2, q1, q2])
        @test group_order(B) == BigInt(120)^k * factorial(big(k))
        @test length(base_points(B)) == 4 * k
        check_schreier_refs(B)
        rng = Random.Xoshiro(100 + k)
        for _ in 1:8
            @test rand(rng, B) in B
        end
        H = stabilizer(B, 1)
        @test group_order(H) == group_order(B) ÷ n
        check_schreier_refs(H)
        for _ in 1:8
            @test rand(rng, H) in H
        end
    end

    # Regression: pruning during base swaps must preserve upper-level Schreier edges
    # so `stabilizer` and `setwise_pair_stabilizer` never leave dangling `schreier_gen` ids.
    s4_1 = [2, 1, 3, 4]
    s4_2 = [2, 3, 4, 1]
    s4_wr_gens = vcat(
        [
            begin
                p = collect(1:16)
                p[1:4] .= g
                p
            end for g in (s4_1, s4_2)
        ],
        [[(og[b] - 1) * 4 + i for b in 1:4 for i in 1:4] for og in (s4_1, s4_2)],
    )
    G_w4 = bsgs(16, s4_wr_gens)
    @test group_order(G_w4) == BigInt(24)^4 * factorial(big(4))
    check_schreier_refs(G_w4)
    H_w4 = stabilizer(G_w4, 1)
    @test group_order(H_w4) == group_order(G_w4) ÷ 16
    check_schreier_refs(H_w4)
    rng_w4 = Random.MersenneTwister(42)
    for _ in 1:20
        @test rand(rng_w4, H_w4) in H_w4
    end
    P_w4 = setwise_pair_stabilizer(H_w4, 5, 6)
    check_schreier_refs(P_w4)
    @test group_order(P_w4) == BigInt(6) * BigInt(2) * BigInt(2) * BigInt(24)^2 * BigInt(2)
    for _ in 1:20
        @test rand(rng_w4, P_w4) in P_w4
    end

    # Vanishing signed character: _sift_membership_sign returns (true, Int8(0)) for members.
    B_van = bsgs(3, [[2, 3, 1]]; signs=[-1])
    @test is_vanishing(B_van)
    @test GraphCombinations.sift_membership_sign([2, 3, 1], B_van, 1) == (true, Int8(0))
    @test GraphCombinations.sift_membership_sign([1, 2, 3], B_van, 1) == (true, Int8(0))
    @test GraphCombinations.sift_membership_sign([2, 1, 3], B_van, 1) == (false, Int8(0))
end

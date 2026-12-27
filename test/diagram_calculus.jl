using Random
using Test
using GraphCombinations

struct CalcDual{T<:Real} <: Number
    val::T
    deriv::T
end

Base.zero(::Type{CalcDual{T}}) where {T} = CalcDual(zero(T), zero(T))
Base.zero(x::CalcDual{T}) where {T} = zero(CalcDual{T})
Base.iszero(x::CalcDual) = iszero(x.val) && iszero(x.deriv)
Base.:+(x::CalcDual, y::CalcDual) = CalcDual(x.val + y.val, x.deriv + y.deriv)
Base.:*(x::CalcDual, k::Integer) = CalcDual(x.val * k, x.deriv * k)
Base.:*(k::Integer, x::CalcDual) = CalcDual(k * x.val, k * x.deriv)
Base.:/(x::CalcDual, k::Integer) = CalcDual(x.val / k, x.deriv / k)
Base.:(==)(x::CalcDual, y::CalcDual) = x.val == y.val && x.deriv == y.deriv

# Map DegreeHistogram([2, 0, 0, V]) vertex colors (1, 2 external; 3 internal) to match
# functional_derivative output (1 internal; 2, 3 external).
function _remap_2pt_colors(g::ColoredGraph)
    remap = [2, 3, 1]
    new_colors = [remap[c] for c in vertex_colors(g)]
    return canonical_form(ColoredGraph(new_colors, expanded_edges(g)))
end

@testset "cut_edges symmetry-factor identity" begin
    undirected_cases = (
        ColoredGraph([1], [1 => 1, 1 => 1]), # figure-8
        ColoredGraph([1, 1], [1 => 2, 1 => 2, 1 => 2, 1 => 2]), # basketball
        ColoredGraph([1, 1], [1 => 1, 1 => 2, 1 => 2, 2 => 2]), # double-scoop
        ColoredGraph([1, 2, 3, 3], [1 => 3, 2 => 3, 3 => 4, 3 => 4, 4 => 4]), # snowman
        ColoredGraph(
            [1, 1, 1], [(1, 2, 1), (1, 2, 1), (2, 3, 1), (2, 3, 1), (3, 1, 1), (3, 1, 1)]
        ),
        ColoredGraph([1, 1, 2], [(1, 2, 1), (2, 3, 2), (3, 1, 1)]),
    )
    for g in undirected_cases
        sg = symmetry_factor(g)
        for orient in (true, false)
            cuts = cut_edges(g; orient_undirected=orient)
            expected_sum = orient ? 2 * num_edges(g) : num_edges(g)
            @test sum(m for (_, m) in cuts) == expected_sum
            for (g_cut, mult) in cuts
                @test mult // sg == 1 // symmetry_factor(g_cut)
            end
        end
    end

    directed_cases = (
        ColoredDiGraph([1], [1 => 1, 1 => 1]),
        ColoredDiGraph([1, 1], [1 => 2, 2 => 1]),
        ColoredDiGraph([1, 1], [1 => 2, 1 => 2, 2 => 1, 2 => 1]),
        ColoredDiGraph([1, 2, 2], [(1, 2, 1), (2, 3, 2), (3, 1, 1), (2, 2, 1)]),
    )
    for g in directed_cases
        sg = symmetry_factor(g)
        cuts = cut_edges(g)
        @test sum(m for (_, m) in cuts) == num_edges(g)
        for (g_cut, mult) in cuts
            @test mult // sg == 1 // symmetry_factor(g_cut)
        end
    end

    # Filtering by edge_color
    multicolor = ColoredGraph([1, 1], [(1, 2, 1), (1, 2, 1), (1, 2, 2)])
    cuts_c2 = cut_edges(multicolor; edge_color=2)
    @test length(cuts_c2) == 1 && cuts_c2[1][2] == 2
end

@testset "Luttinger-Ward self-consistency: Sigma = 2 dPhi/dG for phi^4 at 2..5 loops" begin
    scratch = PruningScratch()
    for V in 1:4
        # 1. Generate 2PI vacuum Phi[G] at order V (V+1 loops)
        p_vac = DegreeHistogram([0, 0, 0, V])
        phi = Tuple{ColoredGraph,Rational{BigInt}}[
            (r.graph, big(1) // symmetry_factor(r.graph)) for
            r in generate_graphs(p_vac, Connected) if is_2pi(scratch, r.graph)
        ]

        # 2. Functional derivative Sigma = 2 * delta Phi / delta G
        sigma_from_phi = functional_derivative(phi; symmetry_convention=:real)

        # 3. Directly generate 2PI 2-point self-energy diagrams at order V
        p_se = DegreeHistogram([2, 0, 0, V])
        sigma_direct = Tuple{ColoredGraph,Rational{BigInt}}[
            (_remap_2pt_colors(r.graph), big(1) // symmetry_factor(r.graph)) for
            r in generate_graphs(p_se, Connected) if
            is_2pi(scratch, r.graph; external_vertices=[1, 2])
        ]
        sort!(sigma_direct; by=first)

        @test length(sigma_from_phi) == length(sigma_direct)
        @test sigma_from_phi == sigma_direct

        # Also verify :complex convention is exactly half of :real
        sigma_complex = functional_derivative(phi; symmetry_convention=:complex)
        @test [(g, 2 * w) for (g, w) in sigma_complex] == sigma_from_phi
    end
end

@testset "chained functional derivative Phi -> Sigma -> Gamma_2PI^(4)" begin
    # Order 1 (figure-8 -> tadpole -> bare 4-pt vertex) and Order 2 (basketball -> sunset -> 2 fish channels)
    fig8 = ColoredGraph([1], [1 => 1, 1 => 1])
    basketball = ColoredGraph([1, 1], [1 => 2, 1 => 2, 1 => 2, 1 => 2])

    phi1 = [(fig8, big(1) // symmetry_factor(fig8))]
    sigma1 = functional_derivative(phi1; symmetry_convention=:real)
    @test length(sigma1) == 1 && sigma1[1][2] == 1 // 2
    gamma4_1 = functional_derivative(sigma1; symmetry_convention=:real)
    @test length(gamma4_1) == 1
    @test gamma4_1[1][2] == 1 // 1
    @test num_vertices(gamma4_1[1][1]) == 5 # 1 internal + 4 distinct external leg stubs
    @test symmetry_factor(gamma4_1[1][1]) == 1

    phi2 = [(basketball, big(1) // symmetry_factor(basketball))]
    sigma2 = functional_derivative(phi2; symmetry_convention=:real)
    @test length(sigma2) == 1 && sigma2[1][2] == 1 // 6
    gamma4_2 = functional_derivative(sigma2; symmetry_convention=:real)
    # Sunset has two oriented orbits for cutting 1--2 (t-channel and u-channel fish, each weight 1/2)
    @test length(gamma4_2) == 2
    for (g4, w4) in gamma4_2
        @test num_vertices(g4) == 6
        @test w4 == big(1) // symmetry_factor(g4)
        @test w4 == 1 // 2
    end
end

@testset "functional_derivative directed, generic weights, and cancellation" begin
    # Directed 2-cycle: :complex gives 1 // S(g_cut)
    dir_cycle = ColoredDiGraph([1, 1], [1 => 2, 2 => 1])
    d_complex = functional_derivative(
        [(dir_cycle, big(1) // symmetry_factor(dir_cycle))]; symmetry_convention=:complex
    )
    @test length(d_complex) == 1
    @test d_complex[1][2] == big(1) // symmetry_factor(d_complex[1][1])
    d_real = functional_derivative(
        [(dir_cycle, big(1) // symmetry_factor(dir_cycle))]; symmetry_convention=:real
    )
    @test d_real[1][2] == 2 * d_complex[1][2]

    # Integer (BigInt) weight promoted to Rational{BigInt} on undirected graphs
    fig8 = ColoredGraph([1], [1 => 1, 1 => 1])
    res_bigint = functional_derivative([(fig8, big(1))]; symmetry_convention=:complex)
    @test eltype(res_bigint) == Tuple{ColoredGraph,Rational{BigInt}}
    @test res_bigint[1][2] == 2 // 1

    # GeneratedGraph input and Pair input
    gen = generate_graphs(DegreeHistogram([0, 0, 0, 1]), Connected)
    res_gen = functional_derivative(gen; symmetry_convention=:real)
    @test length(res_gen) == 1 && res_gen[1][2] == 12 // 1
    res_pair = functional_derivative([fig8 => 0.125]; symmetry_convention=:real)
    @test res_pair[1][2] ≈ 0.5

    # Custom AD dual number weight
    res_dual = functional_derivative(
        [(fig8, CalcDual(0.125, 1.0))]; symmetry_convention=:real
    )
    @test res_dual[1][2] == CalcDual(0.5, 4.0)

    # Exact cancellation drops zero terms
    @test isempty(functional_derivative([(fig8, 1 // 8), (fig8, -1 // 8)]))

    # Invalid convention throws
    @test_throws ArgumentError functional_derivative(
        [(fig8, 1 // 8)]; symmetry_convention=:invalid
    )
end

@testset "amputate and attach_legs" begin
    base = ColoredGraph([1, 1], [1 => 2, 1 => 2, 1 => 2])
    attached = attach_legs(base, [(1, 2), (2, 3)])
    @test num_vertices(attached) == 4
    @test num_edges(attached) == 5
    @test amputate(attached, [3, 4]) == base

    # Directed round-trip with custom edge color
    dbase = ColoredDiGraph([1, 1], [(1, 2, 1), (2, 1, 2)])
    dattached = attach_legs(dbase, [(1, 2), (2, 3)]; edge_color=2)
    @test num_vertices(dattached) == 4
    @test amputate(dattached, [3, 4]) == dbase

    @test_throws ArgumentError amputate(base, [5])
    @test_throws ArgumentError attach_legs(base, [(5, 2)])
end

@testset "nickel_index" begin
    # Exact textbook Nickel strings for uncolored undirected graphs
    @test nickel_index(ColoredGraph(0, Tuple{Int,Int}[])) == ""
    @test nickel_index(ColoredGraph([1], [1 => 1, 1 => 1])) == "00|"
    @test nickel_index(ColoredGraph([1, 1], [1 => 2, 1 => 2, 1 => 2, 1 => 2])) == "1111||"
    @test nickel_index(ColoredGraph(3, [1 => 2, 2 => 3, 1 => 3])) == "12|2||"
    @test nickel_index(ColoredGraph(4, [1 => 2, 1 => 3, 1 => 4, 2 => 3, 2 => 4, 3 => 4])) ==
        "123|23|3||"
    @test nickel_index(ColoredGraph([1, 1], [1 => 1, 1 => 2, 1 => 2, 2 => 2])) == "011|1|"

    # Relabeling invariance across diverse graphs (including > 36 vertices)
    rng = MersenneTwister(42)
    graphs = (
        ColoredGraph([1, 2, 3, 3], [1 => 3, 2 => 4, 3 => 4, 3 => 4, 3 => 4]),
        ColoredGraph([1, 2, 1, 2], [(1, 2, 1), (2, 3, 2), (3, 4, 1), (4, 4, 3)]),
        ColoredDiGraph([1, 2, 2, 1], [(1, 2, 1), (2, 3, 2), (3, 4, 1), (4, 1, 2)]),
        ColoredGraph(42, [i => mod1(i + 1, 42) for i in 1:42]),
    )
    for g in graphs
        idx = nickel_index(g)
        n = num_vertices(g)
        for _ in 1:10
            perm = randperm(rng, n)
            @test nickel_index(relabel(g, perm)) == idx
        end
    end

    # Complete invariant: all distinct classes in phi^4 2-point order 3 have unique Nickel indices
    results = generate_graphs(DegreeHistogram([2, 0, 0, 3]), Connected)
    indices = [nickel_index(r.graph) for r in results]
    @test length(unique(indices)) == length(results)

    # Distinguishes directed from undirected
    u2 = ColoredGraph(2, [1 => 2])
    d2 = ColoredDiGraph(2, [1 => 2])
    @test nickel_index(u2) != nickel_index(d2)
end

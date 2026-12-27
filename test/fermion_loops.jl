using Test
using GraphCombinations
import GraphCombinations as GC

# Minimal dual number type to verify AD-compatibility of generic weight type W.
struct SimpleDual{T<:Real} <: Number
    val::T
    deriv::T
end

Base.zero(::Type{SimpleDual{T}}) where {T} = SimpleDual(zero(T), zero(T))
Base.zero(x::SimpleDual{T}) where {T} = zero(SimpleDual{T})
Base.one(::Type{SimpleDual{T}}) where {T} = SimpleDual(one(T), zero(T))
Base.one(x::SimpleDual{T}) where {T} = one(SimpleDual{T})
Base.iszero(x::SimpleDual) = iszero(x.val) && iszero(x.deriv)
Base.:-(x::SimpleDual) = SimpleDual(-x.val, -x.deriv)
Base.:+(x::SimpleDual, y::SimpleDual) = SimpleDual(x.val + y.val, x.deriv + y.deriv)
function Base.:*(x::SimpleDual, y::SimpleDual)
    return SimpleDual(x.val * y.val, x.val * y.deriv + x.deriv * y.val)
end
Base.:*(x::SimpleDual, k::Integer) = SimpleDual(x.val * k, x.deriv * k)
Base.:*(k::Integer, x::SimpleDual) = SimpleDual(k * x.val, k * x.deriv)
Base.:/(x::SimpleDual, k::Integer) = SimpleDual(x.val / k, x.deriv / k)
Base.:(==)(x::SimpleDual, y::SimpleDual) = x.val == y.val && x.deriv == y.deriv

@testset "count_fermion_loops" begin
    # Single self-loop
    @test count_fermion_loops(ColoredDiGraph(1, [1 => 1])) == 1
    # 2-cycle vs two 1-cycles
    @test count_fermion_loops(ColoredDiGraph(2, [1 => 2, 2 => 1])) == 1
    @test count_fermion_loops(ColoredDiGraph(2, [1 => 1, 2 => 2])) == 2
    # Open fermion line + closed loop
    @test count_fermion_loops(ColoredDiGraph(4, [1 => 2, 3 => 4, 4 => 3])) == 1
    # Multi-color: fermion (color 1) + photon (color 2)
    qed = ColoredDiGraph(2, [(1, 2, 1), (2, 1, 1), (1, 2, 2), (2, 1, 2)])
    @test count_fermion_loops(qed; edge_colors=[1]) == 1
    @test count_fermion_loops(qed) == 2

    # Invalid graphs with degree > 1 in a fermion color
    @test_throws ArgumentError count_fermion_loops(ColoredDiGraph(2, [1 => 2, 1 => 2]))
    @test_throws ArgumentError count_fermion_loops(ColoredDiGraph(3, [1 => 2, 1 => 3]))
    @test_throws ArgumentError count_fermion_loops(ColoredDiGraph(3, [1 => 3, 2 => 3]))
end

@testset "FermionLoopTransport vs brute-force and MatchingSigns" begin
    # 1. Pure fermion closed loops (n = 2, 3, 4): matches (-1)^n * MatchingSigns for nf = 1
    for n in 2:4
        p = PortMatching(ones(Int, n, 1), ones(Int, n, 1))
        plain = generate_graphs(p, AnyConnectivity)
        signed = generate_graphs(p, AnyConnectivity, GC.MatchingSigns(p))
        for nf in (big(1), big(2), big(3))
            fl = generate_graphs(p, AnyConnectivity, FermionLoopTransport(nf))
            @test length(fl) == length(plain)
            for (r_fl, r_plain) in zip(fl, plain)
                @test r_fl.graph == r_plain.graph
                loops = count_fermion_loops(r_fl.graph)
                @test r_fl.weight == r_plain.weight * (-nf)^loops
            end
            if nf == 1
                sign_map = Dict(r.graph => r.weight for r in signed)
                for r_fl in fl
                    @test r_fl.weight == (-1)^n * sign_map[r_fl.graph]
                end
            end
        end
    end

    # 2. QED-like problem: fermion (port 1) + photon (port 2), 2 internal vertices + 2 external photons
    sources_qed = [0 1; 0 0; 1 0; 1 1]
    targets_qed = [0 0; 0 1; 1 1; 1 0]
    colors_qed = [1, 2, 3, 3]
    allowed_qed = Bool[1 0; 0 1]
    p_qed = PortMatching(sources_qed, targets_qed, colors_qed, allowed_qed)
    fermion_mask = Bool[1 0; 0 0]
    plain_qed = generate_graphs(p_qed, Connected)
    fl_qed = generate_graphs(p_qed, Connected, FermionLoopTransport(big(2), fermion_mask))
    @test length(fl_qed) == length(plain_qed)
    for (r_fl, r_plain) in zip(fl_qed, plain_qed)
        @test r_fl.graph == r_plain.graph
        # Edge color for (sc=1, tc=1) in 2x2 LinearIndices is 1
        loops = count_fermion_loops(r_fl.graph; edge_colors=[1])
        @test r_fl.weight == r_plain.weight * (-big(2))^loops
    end

    # 3. Hubbard U n_up n_down vacuum at 2 and 3 vertices (two independent fermion colors)
    for V in 2:3
        sources_hub = ones(Int, V, 2)
        targets_hub = ones(Int, V, 2)
        p_hub = PortMatching(sources_hub, targets_hub, ones(Int, V), Bool[1 0; 0 1])
        plain_hub = generate_graphs(p_hub, Connected)
        for mask in (nothing, Bool[1 0; 0 1])
            fl_hub = generate_graphs(p_hub, Connected, FermionLoopTransport(big(2), mask))
            @test length(fl_hub) == length(plain_hub)
            for (r_fl, r_plain) in zip(fl_hub, plain_hub)
                @test r_fl.graph == r_plain.graph
                loops = count_fermion_loops(r_fl.graph)
                @test r_fl.weight == r_plain.weight * (-big(2))^loops
            end
        end
    end

    # 4. External fermion legs (open fermion line + closed loops)
    # Vertex 1: ext in (src=1, tgt=0), Vertex 2: ext out (src=0, tgt=1), Vertices 3,4: internal (1,1)
    sources_ext = reshape([1, 0, 1, 1], 4, 1)
    targets_ext = reshape([0, 1, 1, 1], 4, 1)
    p_ext = PortMatching(sources_ext, targets_ext, [1, 2, 3, 3])
    plain_ext = generate_graphs(p_ext, AnyConnectivity)
    fl_ext = generate_graphs(p_ext, AnyConnectivity, FermionLoopTransport(big(3)))
    for (r_fl, r_plain) in zip(fl_ext, plain_ext)
        @test r_fl.graph == r_plain.graph
        loops = count_fermion_loops(r_fl.graph)
        @test r_fl.weight == r_plain.weight * (-big(3))^loops
    end
end

@testset "FermionLoopTransport generic weights (Rational, Float64, Dual)" begin
    p = PortMatching(ones(Int, 3, 1), ones(Int, 3, 1))
    plain = generate_graphs(p, AnyConnectivity)

    # Rational{BigInt}
    nf_rat = big(3) // 2
    res_rat = generate_graphs(p, AnyConnectivity, FermionLoopTransport(nf_rat))
    @test eltype(res_rat) <: GeneratedGraph{ColoredDiGraph,Rational{BigInt}}
    for (r, rp) in zip(res_rat, plain)
        loops = count_fermion_loops(r.graph)
        @test r.weight == rp.weight * (-nf_rat)^loops
    end

    # Float64
    nf_flt = 2.5
    res_flt = generate_graphs(p, AnyConnectivity, FermionLoopTransport(nf_flt))
    @test eltype(res_flt) <: GeneratedGraph{ColoredDiGraph,Float64}
    for (r, rp) in zip(res_flt, plain)
        loops = count_fermion_loops(r.graph)
        @test r.weight ≈ Float64(rp.weight) * (-nf_flt)^loops
    end

    # Custom AD dual number: d/d(nf) [ mult * (-nf)^L ] = -mult * L * (-nf)^(L - 1)
    nf_val = 2.0
    nf_dual = SimpleDual(nf_val, 1.0)
    res_dual = generate_graphs(p, AnyConnectivity, FermionLoopTransport(nf_dual))
    @test eltype(res_dual) <: GeneratedGraph{ColoredDiGraph,SimpleDual{Float64}}
    for (r, rp) in zip(res_dual, plain)
        loops = count_fermion_loops(r.graph)
        mult = Float64(rp.weight)
        expected_val = mult * (-nf_val)^loops
        expected_deriv = loops == 0 ? 0.0 : -mult * loops * (-nf_val)^(loops - 1)
        @test r.weight.val ≈ expected_val
        @test r.weight.deriv ≈ expected_deriv
    end

    # Validation errors
    p_bad = PortMatching(reshape([2, 0], 2, 1), reshape([0, 2], 2, 1))
    @test_throws ArgumentError generate_graphs(
        p_bad, AnyConnectivity, FermionLoopTransport(1)
    )
    @test_throws ArgumentError generate_graphs(
        p, AnyConnectivity, FermionLoopTransport(1, Bool[1 0; 0 1])
    )
end

using Test
using GraphCombinations
import GraphCombinations as GC

# Brute-force signed double-coset canonicalization oracle for small degree n <= 6.
function _brute_force_signed_group(
    n::Int, gens::Vector{Vector{Int}}, signs::Vector{Int}
)::Tuple{Dict{Vector{Int},Int8},Bool}
    id = collect(1:n)
    elems = Dict{Vector{Int},Int8}(id => Int8(1))
    queue = Vector{Int}[id]
    vanishes = false
    qpos = 1
    while qpos <= length(queue)
        cur = queue[qpos]
        qpos += 1
        cur_sgn = elems[cur]
        for (g, s) in zip(gens, signs)
            nxt = Int[g[cur[v]] for v in 1:n]
            nxt_sgn = Int8(cur_sgn * s)
            if haskey(elems, nxt)
                if elems[nxt] != nxt_sgn
                    vanishes = true
                end
            else
                elems[nxt] = nxt_sgn
                push!(queue, nxt)
            end
        end
    end
    return elems, vanishes
end

function _brute_force_dummy_group(n::Int, D::DummySymmetry)::Dict{Vector{Int},Int8}
    gens = Vector{Vector{Int}}()
    signs = Int[]
    num_pairs = length(D.pairs)
    for k in 1:num_pairs
        a, b = D.pairs[k]
        c = D.pair_classes[k]
        if D.class_symmetric[c] || D.class_antisymmetric[c]
            p = collect(1:n)
            p[a], p[b] = b, a
            push!(gens, p)
            push!(signs, D.class_antisymmetric[c] ? -1 : 1)
        end
        for j in (k + 1):num_pairs
            D.pair_classes[j] == c || continue
            a2, b2 = D.pairs[j]
            p = collect(1:n)
            p[a], p[a2] = a2, a
            p[b], p[b2] = b2, b
            push!(gens, p)
            push!(signs, 1)
        end
    end
    elems, _ = _brute_force_signed_group(n, gens, signs)
    return elems
end

function _brute_force_double_coset(
    S_elems::Dict{Vector{Int},Int8},
    S_vanishes::Bool,
    D_elems::Dict{Vector{Int},Int8},
    g::Vector{Int},
)::Tuple{Vector{Int},Int8}
    S_vanishes && return copy(g), Int8(0)
    n = length(g)
    best = Vector{Int}()
    best_sgn = Int8(0)
    vanished = false
    for (s, s_sgn) in S_elems
        for (d, d_sgn) in D_elems
            cand = Int[d[g[s[i]]] for i in 1:n]
            sgn = Int8(s_sgn * d_sgn)
            if isempty(best) || cand < best
                best = cand
                best_sgn = sgn
                vanished = false
            elseif cand == best && sgn != best_sgn
                vanished = true
            end
        end
    end
    return best, (vanished ? Int8(0) : best_sgn)
end

function _perm_parity(p::Vector{Int})::Int8
    inv_cnt = 0
    for i in eachindex(p), j in (i + 1):lastindex(p)
        p[i] > p[j] && (inv_cnt += 1)
    end
    return isodd(inv_cnt) ? Int8(-1) : Int8(1)
end

@testset "DummySymmetry validation" begin
    @test_throws ArgumentError DummySymmetry([(1, 1)])
    @test_throws ArgumentError DummySymmetry([(0, 2)])
    @test_throws ArgumentError DummySymmetry([(1, 2), (2, 3)])
    @test_throws ArgumentError DummySymmetry([(1, 2)], [1], [true], [true])
    @test_throws ArgumentError DummySymmetry([(1, 2)], [2], [true], [false])
    @test_throws ArgumentError DummySymmetry([(1, 2)], [1, 1], [true], [false])
    @test_throws ArgumentError DummySymmetry([(1, 2)], [1], [true, false], [false])
end

@testset "Riemann tensor R_{abcd} (D_4 signed symmetries)" begin
    # R_{bacd} = -R_{abcd}, R_{abdc} = -R_{abcd}, R_{cdab} = +R_{abcd}.
    S_riem = bsgs(
        4, [[2, 1, 3, 4], [1, 2, 4, 3], [3, 4, 1, 2]]; known_order=8, signs=[-1, -1, 1]
    )
    @test group_order(S_riem) == 8
    @test !S_riem.vanishes

    # Free indices (a=1, b=2, c=3, d=4): R_{abcd}, R_{bacd}, R_{cdab}, R_{dcba}.
    D_free = DummySymmetry()
    c_abcd, s_abcd = double_coset_canonicalize(S_riem, D_free, [1, 2, 3, 4])
    c_bacd, s_bacd = double_coset_canonicalize(S_riem, D_free, [2, 1, 3, 4])
    c_abdc, s_abdc = double_coset_canonicalize(S_riem, D_free, [1, 2, 4, 3])
    c_cdab, s_cdab = double_coset_canonicalize(S_riem, D_free, [3, 4, 1, 2])
    c_dcba, s_dcba = double_coset_canonicalize(S_riem, D_free, [4, 3, 2, 1])

    @test c_abcd == [1, 2, 3, 4] && s_abcd == Int8(1)
    @test c_bacd == c_abcd && s_bacd == Int8(-1)
    @test c_abdc == c_abcd && s_abdc == Int8(-1)
    @test c_cdab == c_abcd && s_cdab == Int8(1)
    @test c_dcba == c_abcd && s_dcba == Int8(1)

    # Contraction R_{aabc} -> 0 (dummy pair (1, 2) symmetric, free b=3, c=4).
    D_aabc = DummySymmetry([(1, 2)])
    _, s_aabc = double_coset_canonicalize(S_riem, D_aabc, [1, 2, 3, 4])
    @test s_aabc == Int8(0)
    # R_{abcc} -> 0 (dummy pair (3, 4) symmetric).
    D_abcc = DummySymmetry([(3, 4)])
    _, s_abcc = double_coset_canonicalize(S_riem, D_abcc, [1, 2, 3, 4])
    @test s_abcc == Int8(0)
    # Ricci contraction R_{abac} != 0 (dummy pair (1, 3) symmetric, slots 1 and 3).
    D_ricci = DummySymmetry([(1, 3)])
    c_ricci1, s_ricci1 = double_coset_canonicalize(S_riem, D_ricci, [1, 2, 3, 4])
    c_ricci2, s_ricci2 = double_coset_canonicalize(S_riem, D_ricci, [2, 1, 3, 4])
    @test s_ricci1 != Int8(0)
    @test c_ricci1 == c_ricci2 && s_ricci2 == -s_ricci1

    # Quadratic Riemann identity: R_{abcd} R^{abdc} + R_{abcd} R^{abcd} = 0.
    gens_R2 = [
        [2, 1, 3, 4, 5, 6, 7, 8],
        [1, 2, 4, 3, 5, 6, 7, 8],
        [3, 4, 1, 2, 5, 6, 7, 8],
        [1, 2, 3, 4, 6, 5, 7, 8],
        [1, 2, 3, 4, 5, 6, 8, 7],
        [1, 2, 3, 4, 7, 8, 5, 6],
        [5, 6, 7, 8, 1, 2, 3, 4],
    ]
    signs_R2 = [-1, -1, 1, -1, -1, 1, 1]
    S_R2 = bsgs(8, gens_R2; known_order=128, signs=signs_R2)
    D_R2 = DummySymmetry([(1, 2), (3, 4), (5, 6), (7, 8)])
    # R_{abcd} R^{abcd}: slots 1..4 hold (1,3,5,7), slots 5..8 hold (2,4,6,8).
    c1, s1 = double_coset_canonicalize(S_R2, D_R2, [1, 3, 5, 7, 2, 4, 6, 8])
    # R_{abcd} R^{abdc}: slots 1..4 hold (1,3,5,7), slots 5..8 hold (2,4,8,6).
    c2, s2 = double_coset_canonicalize(S_R2, D_R2, [1, 3, 5, 7, 2, 4, 8, 6])
    @test s1 != Int8(0)
    @test c1 == c2
    @test s1 + s2 == 0
end

@testset "Symmetric/antisymmetric and symplectic contractions" begin
    # F^{ab} S_{ab} -> 0 (F antisymmetric on slots 1,2; S symmetric on slots 3,4).
    S_FS = bsgs(4, [[2, 1, 3, 4], [1, 2, 4, 3]]; known_order=4, signs=[-1, 1])
    D_2pairs = DummySymmetry([(1, 2), (3, 4)])
    _, s_FS = double_coset_canonicalize(S_FS, D_2pairs, [1, 3, 2, 4])
    @test s_FS == Int8(0)

    # F^{a b} F_{a b} != 0, and F^{a b} F_{b a} = -F^{a b} F_{a b}.
    S_FF = bsgs(
        4, [[2, 1, 3, 4], [1, 2, 4, 3], [3, 4, 1, 2]]; known_order=8, signs=[-1, -1, 1]
    )
    c_ff1, s_ff1 = double_coset_canonicalize(S_FF, D_2pairs, [1, 3, 2, 4])
    c_ff2, s_ff2 = double_coset_canonicalize(S_FF, D_2pairs, [1, 3, 4, 2])
    @test s_ff1 != Int8(0)
    @test c_ff1 == c_ff2 && s_ff2 == -s_ff1

    # Symplectic / antisymmetric metric epsilon_{AB}:
    # S^{AB} epsilon_{AB} -> 0.
    S_sym2 = bsgs(2, [[2, 1]]; known_order=2, signs=[1])
    D_eps1 = DummySymmetry([(1, 2)]; antisymmetric=true)
    _, s_seps = double_coset_canonicalize(S_sym2, D_eps1, [1, 2])
    @test s_seps == Int8(0)

    # A^{AB} epsilon_{AB} != 0, and reversing slots gives opposite sign.
    S_asym2 = bsgs(2, [[2, 1]]; known_order=2, signs=[-1])
    c_ae1, s_ae1 = double_coset_canonicalize(S_asym2, D_eps1, [1, 2])
    c_ae2, s_ae2 = double_coset_canonicalize(S_asym2, D_eps1, [2, 1])
    @test s_ae1 != Int8(0)
    @test c_ae1 == c_ae2 && s_ae2 == -s_ae1

    # Two symplectic pairs: A^{AB} B^{CD} epsilon_{AC} epsilon_{BD}.
    S_AB = bsgs(4, [[2, 1, 3, 4], [1, 2, 4, 3]]; known_order=4, signs=[-1, -1])
    D_eps2 = DummySymmetry([(1, 2), (3, 4)]; antisymmetric=true)
    c_e1, s_e1 = double_coset_canonicalize(S_AB, D_eps2, [1, 3, 2, 4])
    c_e2, s_e2 = double_coset_canonicalize(S_AB, D_eps2, [1, 3, 4, 2])
    @test s_e1 != Int8(0)
    @test c_e1 == c_e2 && s_e2 == -s_e1
end

@testset "Brute-force double-coset oracle across symmetry classes" begin
    # Test multiple signed groups S and multi-class/directed/symplectic D on degree 4 and 6.
    s_specs = [
        (4, [[2, 1, 3, 4], [1, 2, 4, 3], [3, 4, 1, 2]], [-1, -1, 1]),
        (4, [[2, 1, 3, 4], [1, 2, 4, 3]], [-1, 1]),
        (4, [[2, 3, 4, 1]], [-1]),
        (4, [[2, 1, 3, 4], [2, 3, 1, 4]], [-1, 1]),
        (4, [[2, 3, 1, 4]], [-1]),  # vanishes!
    ]
    d_specs = [
        DummySymmetry(),
        DummySymmetry([(1, 2), (3, 4)]),
        DummySymmetry([(1, 2), (3, 4)]; antisymmetric=true),
        DummySymmetry([(1, 2), (3, 4)]; symmetric=false),
        DummySymmetry([(1, 2), (3, 4)], [1, 2], [true, false], [false, true]),
        DummySymmetry([(1, 2)], [1], [false], [true]),
    ]
    test_gs = [[1, 2, 3, 4], [1, 3, 2, 4], [2, 1, 4, 3], [3, 1, 4, 2], [4, 2, 3, 1]]

    for (n, gens, signs) in s_specs
        S_elems, S_van = _brute_force_signed_group(n, gens, signs)
        B = bsgs(n, gens; signs=signs)
        @test B.vanishes == S_van
        for D in d_specs
            D_elems = _brute_force_dummy_group(n, D)
            for g in test_gs
                exp_c, exp_s = _brute_force_double_coset(S_elems, S_van, D_elems, g)
                got_c, got_s = double_coset_canonicalize(B, D, g)
                @test got_s == exp_s
                if exp_s != Int8(0)
                    @test got_c == exp_c
                end
            end
        end
    end

    # Degree 6 with non-canonical base order (generators in reverse order).
    gens6 = [[1, 2, 3, 4, 6, 5], [1, 2, 4, 3, 5, 6], [2, 1, 3, 4, 5, 6], [3, 4, 5, 6, 1, 2]]
    signs6 = [-1, -1, -1, 1]
    S6_elems, S6_van = _brute_force_signed_group(6, gens6, signs6)
    B6 = bsgs(6, gens6; signs=signs6)
    D6_sym = DummySymmetry([(1, 2), (3, 4), (5, 6)])
    D6_asym = DummySymmetry([(1, 2), (3, 4), (5, 6)]; antisymmetric=true)
    D6_dir = DummySymmetry([(1, 2), (3, 4), (5, 6)]; symmetric=false)
    for D6 in (D6_sym, D6_asym, D6_dir)
        D6_elems = _brute_force_dummy_group(6, D6)
        for g in ([1, 3, 2, 5, 4, 6], [1, 2, 3, 4, 5, 6], [6, 4, 2, 5, 3, 1])
            exp_c, exp_s = _brute_force_double_coset(S6_elems, S6_van, D6_elems, g)
            got_c, got_s = double_coset_canonicalize(B6, D6, g)
            @test got_s == exp_s
            exp_s != Int8(0) && @test got_c == exp_c
        end
    end
end

@testset "Niehoff fast path on large k = 10 symmetric/antisymmetric tensors" begin
    k = 10
    # 1. Single totally antisymmetric 10-tensor with free indices: S_10 parity sign.
    swap12 = collect(1:k)
    swap12[1], swap12[2] = 2, 1
    cyc10 = [collect(2:k); 1]
    S_asym10 = bsgs(k, [swap12, cyc10]; known_order=factorial(k), signs=[-1, -1])
    @test !S_asym10.vanishes
    g_rev = collect(k:-1:1)
    c_free, s_free = double_coset_canonicalize(S_asym10, DummySymmetry(), g_rev)
    @test c_free == collect(1:k)
    @test s_free == _perm_parity(g_rev)

    # 2. A_{a1..a10} contracted with symplectic metric eps^{a1 a2} ... eps^{a9 a10} (non-zero!).
    D_eps5 = DummySymmetry([(2i - 1, 2i) for i in 1:5]; antisymmetric=true)
    c_pf1, s_pf1 = double_coset_canonicalize(S_asym10, D_eps5, collect(1:k))
    g_swapped = collect(1:k)
    g_swapped[1], g_swapped[3] = g_swapped[3], g_swapped[1]
    c_pf2, s_pf2 = double_coset_canonicalize(S_asym10, D_eps5, g_swapped)
    @test s_pf1 != Int8(0)
    @test c_pf1 == c_pf2 && s_pf2 == -s_pf1

    # 3. S_{a1..a10} (totally symmetric) contracted with 5 symmetric pairs (non-zero!).
    S_sym10 = bsgs(k, [swap12, cyc10]; known_order=factorial(k), signs=[1, 1])
    D_sym5 = DummySymmetry([(2i - 1, 2i) for i in 1:5])
    c_s10, s_s10 = double_coset_canonicalize(
        S_sym10, D_sym5, [1, 3, 5, 7, 9, 2, 4, 6, 8, 10]
    )
    @test c_s10 == collect(1:k) && s_s10 == Int8(1)

    # 4. A_{a1..a10} B^{a1..a10} (20 slots, both antisymmetric, 10 symmetric pairs!).
    n20 = 20
    a_swap = collect(1:n20)
    a_swap[1], a_swap[2] = 2, 1
    a_cyc = [collect(2:10); 1; collect(11:20)]
    b_swap = collect(1:n20)
    b_swap[11], b_swap[12] = 12, 11
    b_cyc = [collect(1:10); collect(12:20); 11]
    S_AB10 = bsgs(
        n20,
        [a_swap, a_cyc, b_swap, b_cyc];
        known_order=BigInt(factorial(10))^2,
        signs=[-1, -1, -1, -1],
    )
    D_sym10 = DummySymmetry([(2i - 1, 2i) for i in 1:10])
    g_ab1 = [2i - 1 for i in 1:10]
    append!(g_ab1, [2i for i in 1:10])
    g_ab2 = copy(g_ab1)
    g_ab2[11], g_ab2[12] = g_ab2[12], g_ab2[11]
    c_ab1, s_ab1 = double_coset_canonicalize(S_AB10, D_sym10, g_ab1)
    c_ab2, s_ab2 = double_coset_canonicalize(S_AB10, D_sym10, g_ab2)
    @test s_ab1 != Int8(0)
    @test c_ab1 == c_ab2 && s_ab2 == -s_ab1

    # 5. A_{a1..a10} S^{a1..a10} (antisymmetric x symmetric) -> 0 immediately!
    S_AS10 = bsgs(
        n20,
        [a_swap, a_cyc, b_swap, b_cyc];
        known_order=BigInt(factorial(10))^2,
        signs=[-1, -1, 1, 1],
    )
    _, s_as10 = double_coset_canonicalize(S_AS10, D_sym10, g_ab1)
    @test s_as10 == Int8(0)
end

@testset "Cross-check against MatchingSigns Wick signs" begin
    # 3 vertices, each with 1 source port and 1 target port (color 1).
    # Each labeled matching pairs source i -> target sigma(i) with Wick sign = parity(sigma).
    # Swapping two vertices (source_i <-> source_j AND target_i <-> target_j) is an EVEN
    # permutation of all 6 fermionic operators (sign +1), while renaming directed edges is
    # DummySymmetry([(1,2), (3,4), (5,6)]; symmetric=false).
    p3 = PortMatching(ones(Int, 3, 1), ones(Int, 3, 1))
    ms_results = generate_graphs(p3, AnyConnectivity, GC.MatchingSigns(p3))
    ms_by_canon = Dict(
        canonical_form(ColoredDiGraph(p3, r.port_edges)) => r.weight for r in ms_results
    )

    # Slot ordering: slots 1,2,3 = sources (v1,v2,v3); slots 4,5,6 = targets (v1,v2,v3).
    # Vertex relabeling S_3 acts simultaneously on (1,2,3) and (4,5,6) with sign +1.
    S_v3 = bsgs(6, [[2, 1, 3, 5, 4, 6], [2, 3, 1, 5, 6, 4]]; known_order=6, signs=[1, 1])
    D_dir3 = DummySymmetry([(1, 2), (3, 4), (5, 6)]; symmetric=false)

    # Group all 3! = 6 labeled matchings by their canonical digraph.
    sigma = [1, 2, 3]
    dc_classes = Dict{Vector{Int},Vector{Tuple{ColoredDiGraph,Int8,Int8}}}()
    while true
        # Labeled matching: edge i connects source i to target sigma[i].
        g = Vector{Int}(undef, 6)
        for i in 1:3
            g[i] = 2i - 1               # source slot i gets outgoing half of edge i
            g[3 + sigma[i]] = 2i        # target slot sigma[i] gets incoming half of edge i
        end
        c, dc_sgn = double_coset_canonicalize(S_v3, D_dir3, g)
        wick_sgn = _perm_parity(sigma)
        dg = canonical_form(ColoredDiGraph(3, [i => sigma[i] for i in 1:3]))
        push!(
            get!(dc_classes, c, Tuple{ColoredDiGraph,Int8,Int8}[]), (dg, dc_sgn, wick_sgn)
        )
        GraphCombinations._next_permutation!(sigma) || break
    end

    # Every double-coset class matches a unique canonical digraph and its MatchingSigns total!
    for (_, entries) in dc_classes
        dg0 = entries[1][1]
        @test all(e -> e[1] == dg0, entries)
        total_wick = sum(Int(e[3]) for e in entries)
        @test get(ms_by_canon, dg0, BigInt(0)) == BigInt(total_wick)
        @test all(e -> e[2] == Int8(1), entries)
    end

    # Now test a fermionic cancellation case: 2 vertices, vertex 1 has 2 identical source ports
    # and vertex 2 has 2 identical target ports -> swapping the two source ports has sign -1
    # (Grassmann), which cancels every contraction in both MatchingSigns AND double_coset!
    p_cancel = PortMatching(reshape([2, 0], 2, 1), reshape([0, 2], 2, 1))
    @test isempty(generate_graphs(p_cancel, AnyConnectivity, GC.MatchingSigns(p_cancel)))
    # Slots 1,2 = two interchangeable fermionic sources (swap sign -1);
    # Slots 3,4 = two interchangeable fermionic targets (swap sign -1).
    # Wait: swapping BOTH sources AND targets has sign (-1)*(-1) = +1 (doesn't cancel if both
    # are antisymmetric!). In MatchingSigns, two interchangeable ports on ONE vertex with ONE
    # fixed target set (say targets on two distinct vertices 2, 3) cancel!
    p_cancel2 = PortMatching(reshape([2, 0, 0], 3, 1), reshape([0, 1, 1], 3, 1))
    @test isempty(generate_graphs(p_cancel2, AnyConnectivity, GC.MatchingSigns(p_cancel2)))
    # Slots 1,2 = two interchangeable sources on vertex 1 (sign -1);
    # Slots 3,4 = targets on distinct vertices 2,3 (swapping vertices 2<->3 has sign +1 when
    # vertices are bosonic, or -1 if single-fermion! Actually vertex 2 and vertex 3 each carry
    # 1 target port, so swapping them is swapping 2 single-fermion vertices = sign -1? No, in
    # MatchingSigns, port order is [(1,1),(1,1)] and [(2,1),(3,1)], so swapping the two source
    # ports of vertex 1 flips sigma by a transposition -> sign -1, while vertices 2 and 3 are
    # indistinguishable so swapping them gives the SAME unlabeled graph!).
    # Wait: with two target ports of DIFFERENT colors on vertex 2 vs vertex 3 (distinguishable
    # targets, so S only swaps slots 1<->2 with sign -1, D swaps directed edges (1,2)<->(3,4)
    # with sign +1): slots 3,4 are NOT swapped, so g = [1, 3, 2, 4] is NOT fixed by (1,2)!
    # With indistinguishable bosonic targets on slots 3,4 (sign +1) and antisymmetric sources
    # on slots 1,2 (sign -1): (1,2)(3,4) in S has sign (-1)*(+1) = -1 and fixes g = [1,3,2,4]
    # under D_dir2 = DummySymmetry([(1,2),(3,4)]; symmetric=false)!
    S_cancel = bsgs(4, [[2, 1, 3, 4], [1, 2, 4, 3]]; known_order=4, signs=[-1, 1])
    D_dir2 = DummySymmetry([(1, 2), (3, 4)]; symmetric=false)
    _, s_cancel = double_coset_canonicalize(S_cancel, D_dir2, [1, 3, 2, 4])
    @test s_cancel == Int8(0)
end

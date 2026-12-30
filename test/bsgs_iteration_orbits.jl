using Test
using GraphCombinations

function brute_force_closure(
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

function brute_force_tuple_orbits(elems::Vector{Vector{Int}}, n::Int, k::Int)
    k == 0 && return Vector{Int}[Int[]]
    k > n && return Vector{Int}[]
    seen = Set{Vector{Int}}()
    reps = Vector{Vector{Int}}()

    function visit_all(cur::Vector{Int}, used::BitVector, depth::Int)
        for v in 1:n
            used[v] && continue
            cur[depth] = v
            if depth == k
                t = copy(cur)
                if !(t in seen)
                    best = t
                    for g in elems
                        img = Int[g[x] for x in t]
                        push!(seen, img)
                        if img < best
                            best = img
                        end
                    end
                    push!(reps, best)
                end
            else
                used[v] = true
                visit_all(cur, used, depth + 1)
                used[v] = false
            end
        end
    end

    visit_all(Vector{Int}(undef, k), falses(n), 1)
    sort!(reps)
    return reps
end

function brute_force_subset_orbits(elems::Vector{Vector{Int}}, n::Int, k::Int)
    k == 0 && return Vector{Int}[Int[]]
    k > n && return Vector{Int}[]
    seen = Set{Vector{Int}}()
    reps = Vector{Vector{Int}}()

    function visit_all(cur::Vector{Int}, depth::Int, start_v::Int)
        for v in start_v:(n - (k - depth))
            cur[depth] = v
            if depth == k
                s = copy(cur)
                if !(s in seen)
                    best = s
                    for g in elems
                        img = sort!(Int[g[x] for x in s])
                        push!(seen, img)
                        if img < best
                            best = img
                        end
                    end
                    push!(reps, best)
                end
            else
                visit_all(cur, depth + 1, v + 1)
            end
        end
    end

    visit_all(Vector{Int}(undef, k), 1, 1)
    sort!(reps)
    return reps
end

function make_petersen_graph()::ColoredGraph
    return ColoredGraph(
        10,
        [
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
        ],
    )
end

function make_cube_graph()::ColoredGraph
    edges = Pair{Int,Int}[]
    for mask in 0:7
        for bit in 0:2
            nb = mask ⊻ (1 << bit)
            if mask < nb
                push!(edges, (mask + 1) => (nb + 1))
            end
        end
    end
    return ColoredGraph(8, edges)
end

mutable struct PermChecksum
    count::Int
    acc::Int
end

function count_and_checksum(G::PermutationBSGS)::Tuple{Int,Int}
    cs = PermChecksum(0, 0)
    foreach_permutation(G) do p
        cs.count += 1
        s = 0
        @inbounds for i in eachindex(p)
            s += i * p[i]
        end
        return cs.acc += s
    end
    return cs.count, cs.acc
end

function run_advance_only(
    G::PermutationBSGS, state::GraphCombinations.BSGSIteratorState
)::Int
    steps = 0
    while GraphCombinations.bsgs_iterator_advance!(G, state)
        steps += 1
    end
    return steps
end

function measure_advance_allocs(G::PermutationBSGS)::Tuple{Int,Int}
    state = GraphCombinations.bsgs_iterator_init(G)
    steps = 0
    alloc = @allocated begin
        steps = run_advance_only(G, state)
    end
    return steps, alloc
end

@testset "BSGS iteration and foreach_permutation" begin
    @test eltype(PermutationBSGS) == Vector{Int}
    @test Base.IteratorSize(PermutationBSGS) == Base.SizeUnknown()
    @test !hasmethod(Base.length, Tuple{PermutationBSGS})

    # Trivial groups including n = 0, 1, 5.
    for n in (0, 1, 5)
        B = bsgs(n, Vector{Int}[])
        @test !isempty(B)
        expected = Vector{Int}[collect(1:n)]
        got_iter = collect(B)
        @test got_iter == expected
        got_foreach = Vector{Vector{Int}}()
        foreach_permutation(p -> push!(got_foreach, copy(p)), B)
        @test got_foreach == expected
    end

    cases = [
        ("C5", 5, [[2, 3, 4, 5, 1]]),
        ("D4", 4, [[2, 3, 4, 1], [1, 4, 3, 2]]),
        ("A4", 4, [[2, 3, 1, 4], [2, 1, 4, 3]]),
        ("S4", 4, [[2, 1, 3, 4], [2, 3, 4, 1]]),
        ("S3xS2", 5, [[2, 1, 3, 4, 5], [2, 3, 1, 4, 5], [1, 2, 3, 5, 4]]),
        ("S6", 6, [[2, 1, 3, 4, 5, 6], [2, 3, 4, 5, 6, 1]]),
    ]
    for (name, n, gens) in cases
        B = bsgs(n, gens)
        expected = brute_force_closure(n, gens)
        elems = collect(B)
        @test length(elems) == group_order(Int, B) == length(expected)
        @test Set(elems) == expected
        @test all(p -> p in B, elems)
        # Distinct Vector instances returned by iterate (no aliasing across elements).
        if length(elems) >= 2
            @test elems[1] !== elems[2]
        end
        # Deterministic across repeated iterations.
        @test collect(B) == elems

        # foreach_permutation yields identical sequence using a single reused buffer.
        streamed = Vector{Vector{Int}}()
        buf_ids = Set{UInt}()
        foreach_permutation(B) do p
            push!(buf_ids, objectid(p))
            push!(streamed, copy(p))
        end
        @test streamed == elems
        @test length(buf_ids) == 1

        # Mutating the yielded buffer inside callback does not corrupt odometer state.
        mutated_seen = Vector{Vector{Int}}()
        foreach_permutation(B) do p
            push!(mutated_seen, copy(p))
            reverse!(p)
        end
        @test mutated_seen == elems
    end

    # Graph automorphism groups (cube and Petersen).
    for g in (make_cube_graph(), make_petersen_graph())
        B = bsgs(automorphism_group(g))
        elems = collect(B)
        @test length(elems) == group_order(Int, B)
        @test length(Set(elems)) == length(elems)
        @test all(p -> p in B, elems)
    end

    # Signed and vanishing PermutationBSGS iteration and isempty.
    B_signed_iter = bsgs(4, [[2, 1, 3, 4], [2, 3, 4, 1]]; signs=[-1, -1])
    @test !isempty(B_signed_iter)
    elems_signed = collect(B_signed_iter)
    @test length(elems_signed) == 24
    @test Set(elems_signed) == brute_force_closure(4, [[2, 1, 3, 4], [2, 3, 4, 1]])
    streamed_signed = Vector{Vector{Int}}()
    foreach_permutation(p -> push!(streamed_signed, copy(p)), B_signed_iter)
    @test streamed_signed == elems_signed

    B_van_iter = bsgs(4, [[2, 3, 1, 4]]; signs=[-1])
    @test is_vanishing(B_van_iter)
    @test !isempty(B_van_iter)
    elems_van = collect(B_van_iter)
    @test length(elems_van) == 3
    @test Set(elems_van) == brute_force_closure(4, [[2, 3, 1, 4]])
    streamed_van = Vector{Vector{Int}}()
    foreach_permutation(p -> push!(streamed_van, copy(p)), B_van_iter)
    @test streamed_van == elems_van

    # 0 B allocation per element in foreach_permutation after initial setup.
    B6 = bsgs(6, [[2, 1, 3, 4, 5, 6], [2, 3, 4, 5, 6, 1]])
    @test !isempty(B6)
    @test (@allocated isempty(B6)) == 0
    @test group_order(Int, B6) == 720
    # Exact 0 B across all 719 odometer advances!
    @test measure_advance_allocs(B6)[1] == 719
    steps_meas, alloc_adv = measure_advance_allocs(B6)
    @test steps_meas == 719
    @test alloc_adv == 0

    # Total allocations of foreach_permutation are O(1) independent of |G|.
    alloc_s6 = @allocated count_and_checksum(B6)
    @test alloc_s6 < 2048
end

@testset "conjugate on AutomorphismGroup and PermutationBSGS" begin
    # Validation errors.
    G4 = automorphism_group(ColoredGraph(4, [1 => 2, 2 => 3, 3 => 4, 4 => 1]))
    B4 = bsgs(G4)
    for bad_p in (
        Int[],
        [1, 2, 3],
        [1, 2, 3, 4, 5],
        [1, 1, 2, 3],
        [0, 1, 2, 3],
        [1, 2, 3, 5],
        [-1, 2, 3, 4],
        UInt64[typemax(UInt64), 1, 2, 3],
        BigInt[BigInt(10) ^ 30, 1, 2, 3],
        Int128[-1, 2, 3, 4],
    )
        @test_throws ArgumentError conjugate(G4, bad_p)
        @test_throws ArgumentError conjugate(B4, bad_p)
    end
    @test_throws ArgumentError bsgs(4, [UInt64[typemax(UInt64), 1, 2, 3]])
    @test_throws ArgumentError bsgs(4, [BigInt[BigInt(10) ^ 30, 1, 2, 3]])

    # Edge cases: n = 0, n = 1, trivial group.
    for n in (0, 1, 4)
        g_triv = ColoredGraph(collect(1:n), Pair{Int,Int}[])
        G_triv = automorphism_group(g_triv)
        B_triv = bsgs(G_triv)
        p = n == 0 ? Int[] : collect(n:-1:1)
        Gc = conjugate(G_triv, p)
        Bc = conjugate(B_triv, p)
        @test group_degree(Gc) == n
        @test group_degree(Bc) == n
        @test group_order(Gc) == 1
        @test group_order(Bc) == 1
        @test orbits(Gc) == collect(1:n)
        @test orbits(Bc) == collect(1:n)
    end

    # Exhaustive check of p G p^{-1} (p[v] -> p[g[v]]) across groups and non-involutory p.
    test_groups = [
        (4, [[2, 1, 3, 4]], [2, 3, 4, 1]),
        (4, [[2, 3, 4, 1], [1, 4, 3, 2]], [3, 1, 4, 2]),
        (4, [[2, 3, 1, 4], [2, 1, 4, 3]], [2, 4, 1, 3]),
        (5, [[2, 3, 4, 5, 1]], [3, 5, 2, 1, 4]),
        (5, [[2, 1, 3, 4, 5], [2, 3, 1, 4, 5], [1, 2, 3, 5, 4]], [4, 1, 5, 2, 3]),
    ]
    for (n, gens, p) in test_groups
        B = bsgs(n, gens)
        Bc = conjugate(B, p)
        inv_p = invperm(p)
        expected = Set(Int[p[g[inv_p[x]]] for x in 1:n] for g in B)
        got = Set(collect(Bc))
        @test got == expected
        @test group_order(Bc) == group_order(B)
        @test base_points(Bc) == Int[p[b] for b in base_points(B)]
        @test all(h -> h in Bc, expected)
        # Round-trip conjugation by invperm(p) recovers exact original group.
        B_back = conjugate(Bc, inv_p)
        @test Set(collect(B_back)) == Set(collect(B))
        # Stabilizers commute with conjugation.
        for v in 1:n
            stab_conj = conjugate(stabilizer(B, v), p)
            conj_stab = stabilizer(Bc, p[v])
            @test Set(collect(stab_conj)) == Set(collect(conj_stab))
        end
    end

    # Graph automorphism conjugation:
    # relabel(g, q) moves old vertex v to invperm(q)[v], so Aut(relabel(g, q)) = conjugate(Aut(g), invperm(q)).
    # For c, G = canonicalize_with_group(g), Aut(canonical_form(g, c)) = conjugate(G, invperm(canonical_permutation(c))).
    graphs = [
        ColoredGraph([1, 2, 1, 3, 1], [1 => 2, 2 => 3, 2 => 4, 4 => 5]),
        ColoredGraph(6, [1 => 2, 2 => 3, 3 => 4, 4 => 5, 5 => 6, 6 => 1, 1 => 4]),
        ColoredDiGraph([2, 1, 2, 1, 3], [1 => 2, 2 => 3, 3 => 4, 4 => 1, 1 => 5, 3 => 5]),
        ColoredGraph(
            [1, 1, 1, 1, 2, 2], [(1, 2, 1), (2, 3, 2), (3, 4, 1), (4, 1, 2), (5, 6, 1)]
        ),
        make_cube_graph(),
        make_petersen_graph(),
    ]
    for g in graphs
        n = num_vertices(g)
        # Non-involutory relabeling check.
        q = vcat(2:n, 1)
        g_rel = relabel(g, q)
        G = automorphism_group(g)
        G_rel = automorphism_group(g_rel)
        G_conj = conjugate(G, invperm(q))
        @test group_order(G_conj) == group_order(G_rel)
        @test orbits(G_conj) == orbits(G_rel)
        @test vertex_orbits(G_conj) == vertex_orbits(G_rel)
        @test Set(collect(bsgs(G_conj))) == Set(collect(bsgs(G_rel)))
        @test Set(collect(conjugate(bsgs(G), invperm(q)))) == Set(collect(bsgs(G_rel)))
        # Verify canonical ascending domain order inside every conjugated sparse generator.
        for sp in sparse_generators(G_conj)
            dom = GraphCombinations.support_domain(sp)
            @test issorted(dom; lt=<)
        end

        # canonicalize_with_group vs automorphism_group(canonical_form(g, c)).
        c, G_wg = canonicalize_with_group(g)
        p_canon = canonical_permutation(c)
        r_canon = Int[canonical_rank(c, v) for v in 1:n]
        @test r_canon == invperm(p_canon)
        G_cf = automorphism_group(canonical_form(g, c))
        G_from_wg = conjugate(G_wg, r_canon)
        @test group_order(G_from_wg) == group_order(G_cf)
        @test orbits(G_from_wg) == orbits(G_cf)
        @test Set(collect(bsgs(G_from_wg))) == Set(collect(bsgs(G_cf)))
        # And conjugating G_cf by canonical_permutation(c) recovers G_wg.
        @test Set(collect(bsgs(conjugate(G_cf, p_canon)))) == Set(collect(bsgs(G_wg)))
    end

    # Workspace view detachment for AutomorphismGroup conjugation.
    ws = CanonicalizationWorkspace()
    g1 = ColoredGraph(5, [1 => 2, 2 => 3, 3 => 4, 4 => 5, 5 => 1])
    g2 = ColoredGraph(5, [1 => 2, 2 => 3])
    G_view = automorphism_group!(ws, g1)
    G_detached = conjugate(G_view, [3, 5, 1, 4, 2])
    automorphism_group!(ws, g2) # Mutates ws buffers.
    @test group_order(G_detached) == 10
    @test orbits(G_detached) == [1, 1, 1, 1, 1]

    # Overflow-order AutomorphismGroup (K_25: 25! > typemax(Int)).
    k25 = ColoredGraph(25, [u => v for u in 1:25 for v in (u + 1):25])
    G_k25 = automorphism_group(k25)
    p25 = vcat(2:25, 1)
    G_k25_c = conjugate(G_k25, p25)
    @test group_order(G_k25_c) == factorial(big(25))
    @test orbits(G_k25_c) == fill(1, 25)

    # Signed PermutationBSGS: non-vanishing character (parity on S_4) and vanishing character.
    p_s4 = [3, 1, 4, 2]
    inv_p_s4 = invperm(p_s4)
    B_signed = bsgs(4, [[2, 1, 3, 4], [2, 3, 4, 1]]; signs=[-1, -1])
    @test has_character(B_signed)
    @test !is_vanishing(B_signed)
    B_signed_c = conjugate(B_signed, p_s4)
    @test has_character(B_signed_c)
    @test !is_vanishing(B_signed_c)
    @test group_order(B_signed_c) == 24
    for g in B_signed
        ok1, sgn1 = GraphCombinations.sift_membership_sign(g, B_signed)
        h = Int[p_s4[g[inv_p_s4[x]]] for x in 1:4]
        ok2, sgn2 = GraphCombinations.sift_membership_sign(h, B_signed_c)
        @test ok1 && ok2
        @test sgn1 == sgn2
    end

    # Vanishing character: 3-cycle given sign -1 (3-cycle^3 = id has sign -1).
    B_van = bsgs(4, [[2, 3, 1, 4]]; signs=[-1])
    @test has_character(B_van)
    @test is_vanishing(B_van)
    B_van_c = conjugate(B_van, p_s4)
    @test has_character(B_van_c)
    @test is_vanishing(B_van_c)
    @test group_order(B_van_c) == 3
    for g in B_van
        h = Int[p_s4[g[inv_p_s4[x]]] for x in 1:4]
        ok, sgn = GraphCombinations.sift_membership_sign(h, B_van_c)
        @test ok
        @test sgn == Int8(0)
    end

    # relabel(G, p) pullback convention matches relabel(g, p) and canonical_form(g, c).
    g_asym = ColoredGraph(5, [1 => 2, 2 => 3, 3 => 4, 4 => 1, 2 => 5])
    c_asym, G_asym = canonicalize_with_group(g_asym)
    B_asym = bsgs(G_asym)
    p_can = canonical_permutation(c_asym)
    can_asym = canonical_form(g_asym, c_asym)
    G_rel = relabel(G_asym, p_can)
    B_rel = relabel(B_asym, p_can)
    G_ref = automorphism_group(can_asym)
    @test group_order(G_rel) == group_order(G_ref)
    @test orbits(G_rel) == orbits(G_ref)
    @test all(gen -> relabel(can_asym, gen) == can_asym, generators(G_rel))
    @test collect(B_rel) == collect(conjugate(B_asym, invperm(p_can)))
    @test_throws ArgumentError relabel(G_asym, [1, 1, 2, 3, 4])
    @test_throws ArgumentError relabel(B_asym, [1, 2, 3])

    # foreach_permutation(f, G::AutomorphismGroup) parity with PermutationBSGS.
    perms_aut = Vector{Vector{Int}}()
    foreach_permutation(p -> push!(perms_aut, copy(p)), G_asym)
    @test sort(perms_aut) == sort(collect(B_asym))
end

@testset "k-tuple and k-subset orbit enumeration" begin
    # Error handling and boundary k values.
    G_c4 = automorphism_group(ColoredGraph(4, [1 => 2, 2 => 3, 3 => 4, 4 => 1]))
    B_c4 = bsgs(G_c4)
    @test_throws ArgumentError orbit_representatives(B_c4, -1; ordered=true)
    @test_throws ArgumentError orbit_representatives(G_c4, -1; ordered=true)
    @test_throws ArgumentError foreach_orbit_representative(
        identity, B_c4, -1; ordered=true
    )
    @test_throws ArgumentError foreach_orbit_representative(
        identity, G_c4, -1; ordered=true
    )
    @test_throws ArgumentError orbit_representatives(B_c4, -1)
    @test_throws ArgumentError orbit_representatives(G_c4, -1)
    @test_throws ArgumentError foreach_orbit_representative(identity, B_c4, -1)
    @test_throws ArgumentError foreach_orbit_representative(identity, G_c4, -1)

    # Wide-integer k edge cases (no InexactError).
    for huge_k in (typemax(UInt64), BigInt(10)^30)
        @test isempty(orbit_representatives(B_c4, huge_k; ordered=true))
        @test isempty(orbit_representatives(G_c4, huge_k; ordered=true))
        @test isempty(orbit_representatives(B_c4, huge_k))
        @test isempty(orbit_representatives(G_c4, huge_k))
        calls = 0
        foreach_orbit_representative(_ -> (calls += 1), B_c4, huge_k; ordered=true)
        foreach_orbit_representative(_ -> (calls += 1), B_c4, huge_k)
        @test calls == 0
    end
    for neg_k in (BigInt(-1), Int128(-5))
        @test_throws ArgumentError orbit_representatives(B_c4, neg_k; ordered=true)
        @test_throws ArgumentError orbit_representatives(B_c4, neg_k)
        @test_throws ArgumentError foreach_orbit_representative(
            identity, B_c4, neg_k; ordered=true
        )
        @test_throws ArgumentError foreach_orbit_representative(identity, B_c4, neg_k)
    end
    @test orbit_representatives(B_c4, UInt64(0); ordered=true) == [Int[]]
    @test orbit_representatives(B_c4, BigInt(0)) == [Int[]]
    @test orbit_representatives(B_c4, UInt64(2); ordered=true) ==
        orbit_representatives(B_c4, 2; ordered=true)
    @test orbit_representatives(B_c4, BigInt(2)) == orbit_representatives(B_c4, 2)

    # n = 0 edge cases.
    B0 = bsgs(0, Vector{Int}[])
    @test orbit_representatives(B0, 0; ordered=true) == [Int[]]
    @test orbit_representatives(B0, 1; ordered=true) == Vector{Int}[]
    @test orbit_representatives(B0, 0) == [Int[]]
    @test orbit_representatives(B0, 1) == Vector{Int}[]

    # Exhaustive cross-check against brute-force orbit partitioning for small groups (k = 0..n+1).
    small_cases = [
        ("trivial_4", 4, Vector{Int}[]),
        ("C4", 4, [[2, 3, 4, 1]]),
        ("D4", 4, [[2, 3, 4, 1], [1, 4, 3, 2]]),
        ("A4", 4, [[2, 3, 1, 4], [2, 1, 4, 3]]),
        ("S4", 4, [[2, 1, 3, 4], [2, 3, 4, 1]]),
        ("C5", 5, [[2, 3, 4, 5, 1]]),
        ("D5", 5, [[2, 3, 4, 5, 1], [1, 5, 4, 3, 2]]),
        ("S3xS2", 5, [[2, 1, 3, 4, 5], [2, 3, 1, 4, 5], [1, 2, 3, 5, 4]]),
        ("C6", 6, [[2, 3, 4, 5, 6, 1]]),
        ("D6", 6, [[2, 3, 4, 5, 6, 1], [1, 6, 5, 4, 3, 2]]),
        ("K23", 5, [[2, 1, 3, 4, 5], [1, 2, 4, 3, 5], [1, 2, 4, 5, 3]]),
    ]
    for (name, n, gens) in small_cases
        B = bsgs(n, gens)
        elems = collect(B)
        for k in 0:(n + 1)
            expected_tuples = brute_force_tuple_orbits(elems, n, k)
            got_tuples = orbit_representatives(B, k; ordered=true)
            @test got_tuples == expected_tuples

            expected_subsets = brute_force_subset_orbits(elems, n, k)
            got_subsets = orbit_representatives(B, k)
            @test got_subsets == expected_subsets
        end
    end

    # Graph automorphism groups (cube Q_3 and Petersen) including AutomorphismGroup overloads.
    for (g, max_k_tuple, max_k_subset) in
        ((make_cube_graph(), 4, 5), (make_petersen_graph(), 3, 5))
        n = num_vertices(g)
        G_aut = automorphism_group(g)
        B = bsgs(G_aut)
        elems = collect(B)
        for k in 0:max_k_tuple
            expected_t = brute_force_tuple_orbits(elems, n, k)
            @test orbit_representatives(B, k; ordered=true) == expected_t
            @test orbit_representatives(G_aut, k; ordered=true) == expected_t
        end
        for k in 0:max_k_subset
            expected_s = brute_force_subset_orbits(elems, n, k)
            @test orbit_representatives(B, k) == expected_s
            @test orbit_representatives(G_aut, k) == expected_s
        end
    end

    # Verify buffer reuse in foreach_orbit_representative (both ordered and unordered).
    G_cube = automorphism_group(make_cube_graph())
    tuple_ids = Set{UInt}()
    tuple_res = Vector{Vector{Int}}()
    foreach_orbit_representative(G_cube, 3; ordered=true) do t
        push!(tuple_ids, objectid(t))
        push!(tuple_res, copy(t))
    end
    @test length(tuple_ids) == 1
    @test tuple_res == orbit_representatives(G_cube, 3; ordered=true)

    subset_ids = Set{UInt}()
    subset_res = Vector{Vector{Int}}()
    foreach_orbit_representative(G_cube, 3) do s
        push!(subset_ids, objectid(s))
        push!(subset_res, copy(s))
    end
    @test length(subset_ids) == 1
    @test subset_res == orbit_representatives(G_cube, 3)

    # Callback-mutation safety (reverse! and fill!(..., 0)) on both non-trivial and trivial groups.
    B_triv4 = bsgs(4, Vector{Int}[])
    for (G_mut, k_mut) in ((bsgs(G_cube), 3), (B_c4, 3), (B_triv4, 3))
        expected_t = orbit_representatives(G_mut, k_mut; ordered=true)
        mut_t_rev = Vector{Vector{Int}}()
        foreach_orbit_representative(G_mut, k_mut; ordered=true) do t
            push!(mut_t_rev, copy(t))
            reverse!(t)
        end
        @test mut_t_rev == expected_t

        mut_t_zero = Vector{Vector{Int}}()
        foreach_orbit_representative(G_mut, k_mut; ordered=true) do t
            push!(mut_t_zero, copy(t))
            fill!(t, 0)
        end
        @test mut_t_zero == expected_t

        expected_s = orbit_representatives(G_mut, k_mut)
        mut_s_rev = Vector{Vector{Int}}()
        foreach_orbit_representative(G_mut, k_mut) do s
            push!(mut_s_rev, copy(s))
            reverse!(s)
        end
        @test mut_s_rev == expected_s

        mut_s_zero = Vector{Vector{Int}}()
        foreach_orbit_representative(G_mut, k_mut) do s
            push!(mut_s_zero, copy(s))
            fill!(s, 0)
        end
        @test mut_s_zero == expected_s
    end

    # Large groups proving zero enumeration of |G|.
    # 1. Aut(K_12) = S_12 (order 479,001,600) for k = 0..4.
    k12 = ColoredGraph(12, [u => v for u in 1:12 for v in (u + 1):12])
    G_k12 = automorphism_group(k12)
    B_k12 = bsgs(G_k12)
    @test group_order(B_k12) == factorial(big(12))
    for k in 0:4
        @test orbit_representatives(B_k12, k; ordered=true) == [collect(1:k)]
        @test orbit_representatives(B_k12, k) == [collect(1:k)]
        @test orbit_representatives(G_k12, k) == [collect(1:k)]
    end

    # 2. S_20 (order 20! ~ 2.43e18) for k = 4 and k = 10.
    s20_swap = vcat([2, 1], collect(3:20))
    s20_cyc = vcat(collect(2:20), [1])
    B_s20 = bsgs(20, [s20_swap, s20_cyc]; known_order=factorial(big(20)))
    @test orbit_representatives(B_s20, 4) == [[1, 2, 3, 4]]
    @test orbit_representatives(B_s20, 10) == [collect(1:10)]

    # 3. Aut(K_{6,6}) = S_6 wr C_2 (order 1,036,800) for k = 3, 4.
    k66 = ColoredGraph(12, [u => v for u in 1:6 for v in 7:12])
    B_k66 = bsgs(automorphism_group(k66))
    @test group_order(B_k66) == 2 * factorial(big(6))^2
    @test orbit_representatives(B_k66, 3) == [[1, 2, 3], [1, 2, 7]]
    @test orbit_representatives(B_k66, 4) == [[1, 2, 3, 4], [1, 2, 3, 7], [1, 2, 7, 8]]

    # 4. Hyperoctahedral group C_2 wr S_8 (degree 16, order 10,321,920) with non-contiguous
    #    lex-min subset [1, 3, 5, 7].
    swap_pair1 = vcat([2, 1], collect(3:16))
    swap_first_two_pairs = vcat([3, 4, 1, 2], collect(5:16))
    cycle_pairs = vcat(collect(3:16), [1, 2])
    B_hyp = bsgs(
        16,
        [swap_pair1, swap_first_two_pairs, cycle_pairs];
        known_order=big(2)^8 * factorial(big(8)),
    )
    @test orbit_representatives(B_hyp, 3) == [[1, 2, 3], [1, 3, 5]]
    @test orbit_representatives(B_hyp, 4) == [[1, 2, 3, 4], [1, 2, 3, 5], [1, 3, 5, 7]]
end

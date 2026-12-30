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
            !(nxt in group) && (push!(group, nxt); push!(queue, nxt))
        end
    end
    return group
end

function brute_force_orbits(elems::Vector{Vector{Int}}, n::Int, k::Int; ordered::Bool)
    k == 0 && return Vector{Int}[Int[]]
    k > n && return Vector{Int}[]
    seen = Set{Vector{Int}}()
    reps = Vector{Vector{Int}}()
    function visit(cur::Vector{Int}, used::BitVector, depth::Int, start_v::Int)
        for v in start_v:n
            ordered && used[v] && continue
            cur[depth] = v
            if depth == k
                t = copy(cur)
                if !(t in seen)
                    best = t
                    for g in elems
                        img = Int[g[x] for x in t]
                        !ordered && sort!(img)
                        push!(seen, img)
                        img < best && (best = img)
                    end
                    push!(reps, best)
                end
            else
                ordered && (used[v] = true)
                visit(cur, used, depth + 1, ordered ? 1 : v + 1)
                ordered && (used[v] = false)
            end
        end
    end
    visit(Vector{Int}(undef, k), falses(n), 1, 1)
    return sort!(reps)
end

function petersen_graph()::ColoredGraph
    outer = [i => mod1(i + 1, 5) for i in 1:5]
    spokes = [i => i + 5 for i in 1:5]
    inner = [(5 + i) => (5 + mod1(i + 2, 5)) for i in 1:5]
    return ColoredGraph(10, vcat(outer, spokes, inner))
end

function cube_graph()::ColoredGraph
    edges = Pair{Int,Int}[]
    for mask in 0:7, bit in 0:2
        nb = mask ⊻ (1 << bit)
        mask < nb && push!(edges, (mask + 1) => (nb + 1))
    end
    return ColoredGraph(8, edges)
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

    for n in (0, 1, 5)
        B = bsgs(n, Vector{Int}[])
        @test !isempty(B)
        @test collect(B) == [collect(1:n)]
        out = Vector{Vector{Int}}()
        foreach_permutation(p -> push!(out, copy(p)), B)
        @test out == [collect(1:n)]
    end

    groups = (
        (4, [[2, 3, 4, 1]]),
        (5, [[2, 3, 4, 5, 1], [1, 5, 4, 3, 2]]),
        (5, [[2, 1, 3, 4, 5], [2, 3, 4, 5, 1]]),
        (6, [[2, 3, 1, 4, 5, 6], [1, 2, 3, 5, 6, 4]]),
    )
    for (n, gens) in groups
        B = bsgs(n, gens)
        expected = brute_force_closure(n, gens)
        elems = collect(B)
        @test length(elems) == length(expected) == group_order(Int, B)
        @test Set(elems) == expected
        @test allunique(elems)
        streamed = Vector{Vector{Int}}()
        foreach_permutation(p -> push!(streamed, copy(p)), B)
        @test streamed == elems
    end

    for g in (cube_graph(), petersen_graph())
        G = automorphism_group(g)
        B = bsgs(G)
        elems = collect(B)
        @test length(elems) == group_order(Int, G)
        @test allunique(elems)
        @test all(p -> relabel(g, p) == g, elems)
        out_ag = Vector{Vector{Int}}()
        foreach_permutation(p -> push!(out_ag, copy(p)), G)
        @test out_ag == elems
    end

    # Signed and vanishing BSGS still enumerate the underlying group.
    B_van = bsgs(4, [[2, 3, 1, 4]]; signs=[-1])
    @test is_vanishing(B_van) && !isempty(B_van)
    @test Set(collect(B_van)) == brute_force_closure(4, [[2, 3, 1, 4]])

    # Exact 0 B per advance in foreach_permutation (typed function barrier for Julia 1.10+).
    B6 = bsgs(6, [[2, 1, 3, 4, 5, 6], [2, 3, 4, 5, 6, 1]])
    @test group_order(Int, B6) == 720
    @test measure_advance_allocs(B6)[1] == 719
    steps_meas, alloc_adv = measure_advance_allocs(B6)
    @test steps_meas == 719
    @test alloc_adv == 0
end

@testset "conjugate and relabel on AutomorphismGroup and PermutationBSGS" begin
    G4 = automorphism_group(ColoredGraph(4, [1 => 2, 2 => 3, 3 => 4, 4 => 1]))
    B4 = bsgs(G4)
    for bad_p in (
        Int[],
        [1, 2, 3],
        [1, 1, 2, 3],
        [0, 1, 2, 3],
        [1, 2, 3, 5],
        Int128[1, 2, 3, Int128(typemax(Int)) + 1],
    )
        @test_throws ArgumentError conjugate(G4, bad_p)
        @test_throws ArgumentError conjugate(B4, bad_p)
        @test_throws ArgumentError relabel(G4, bad_p)
        @test_throws ArgumentError relabel(B4, bad_p)
    end

    # Empty n = 0 and trivial groups.
    B0 = bsgs(0, Vector{Int}[])
    @test group_degree(conjugate(B0, Int[])) == 0
    @test group_degree(relabel(B0, Int[])) == 0

    for (g, q) in (
        (ColoredGraph(4, [1 => 2, 2 => 3, 3 => 4]), [3, 1, 4, 2]),
        (ColoredGraph([1, 2, 1, 2, 1], [1 => 2, 2 => 3, 3 => 4, 4 => 5]), [5, 2, 4, 1, 3]),
        (cube_graph(), [5, 1, 8, 3, 2, 7, 4, 6]),
        (petersen_graph(), [10, 3, 7, 1, 9, 2, 8, 4, 6, 5]),
        (ColoredDiGraph(5, [1 => 2, 2 => 3, 3 => 1, 4 => 5]), [4, 1, 5, 2, 3]),
    )
        G = automorphism_group(g)
        B = bsgs(G)
        g_q = relabel(g, q)
        G_rel = relabel(G, q)
        B_rel = relabel(B, q)
        G_ref = automorphism_group(g_q)
        @test group_order(G_rel) == group_order(G_ref) == group_order(B_rel)
        @test orbits(G_rel) == orbits(G_ref) == orbits(B_rel)
        @test Set(collect(B_rel)) == Set(collect(bsgs(G_ref)))
        @test Set(collect(conjugate(B, invperm(q)))) == Set(collect(B_rel))

        # Canonical form pullback roundtrip.
        c, Gc = canonicalize_with_group(g)
        can_g = canonical_form(g, c)
        G_can = relabel(Gc, canonical_permutation(c))
        @test orbits(G_can) == orbits(automorphism_group(can_g))
        @test all(p -> relabel(can_g, p) == can_g, generators(G_can))
    end

    # Signed character preservation under conjugation.
    B_sgn = bsgs(4, [[2, 1, 3, 4], [2, 3, 4, 1]]; signs=[-1, -1])
    p = [3, 1, 4, 2]
    B_conj = conjugate(B_sgn, p)
    @test has_character(B_conj) && !is_vanishing(B_conj)
    @test group_order(B_conj) == group_order(B_sgn)
    for g in B_sgn
        conj_g = [p[g[invperm(p)[v]]] for v in 1:4]
        @test conj_g in B_conj
        @test GraphCombinations.sift_membership_sign(conj_g, B_conj) ==
            GraphCombinations.sift_membership_sign(g, B_sgn)
    end
end

@testset "k-tuple and k-subset orbit enumeration" begin
    B4 = bsgs(4, [[2, 3, 4, 1]])
    @test_throws ArgumentError orbit_representatives(B4, -1)
    @test_throws ArgumentError orbit_representatives(B4, -1; ordered=true)
    @test_throws ArgumentError foreach_orbit_representative(_ -> nothing, B4, -1)
    @test orbit_representatives(B4, 0) == [Int[]]
    @test orbit_representatives(B4, 0; ordered=true) == [Int[]]
    @test isempty(orbit_representatives(B4, 5))
    @test isempty(orbit_representatives(B4, 5; ordered=true))

    # Trivial groups (n = 0, 4).
    B0 = bsgs(0, Vector{Int}[])
    @test orbit_representatives(B0, 0) == [Int[]]
    @test isempty(orbit_representatives(B0, 1))
    B4_triv = bsgs(4, Vector{Int}[])
    @test length(orbit_representatives(B4_triv, 2)) == 6
    @test length(orbit_representatives(B4_triv, 2; ordered=true)) == 12

    # Exhaustive brute-force cross-checks for both ordered=false and ordered=true.
    cases = (
        (4, [[2, 3, 4, 1]]),
        (5, [[2, 3, 4, 5, 1], [1, 5, 4, 3, 2]]),
        (6, [[2, 1, 3, 4, 5, 6], [1, 2, 4, 3, 5, 6], [3, 4, 5, 6, 1, 2]]),
        (6, [[2, 3, 1, 4, 5, 6], [1, 2, 3, 5, 6, 4]]),
    )
    for (n, gens) in cases
        B = bsgs(n, gens)
        elems = collect(B)
        for k in 0:min(n, 4), ordered in (false, true)
            expected = brute_force_orbits(elems, n, k; ordered)
            got = orbit_representatives(B, k; ordered)
            @test got == expected
            # Callback mutation safety check: mutating yielded buffer must not corrupt search.
            streamed = Vector{Vector{Int}}()
            foreach_orbit_representative(B, k; ordered) do rep
                push!(streamed, copy(rep))
                !isempty(rep) && (rep[1] = -999)
            end
            @test streamed == expected
        end
    end

    # AutomorphismGroup overload + Petersen graph exact orbit counts.
    G_pet = automorphism_group(petersen_graph())
    @test length(orbit_representatives(G_pet, 1)) == 1
    @test length(orbit_representatives(G_pet, 2)) == 2
    @test length(orbit_representatives(G_pet, 2; ordered=true)) == 2
    @test length(orbit_representatives(G_pet, 3)) == 4
    @test length(orbit_representatives(G_pet, 4)) == 6

    # Large group (S_10, |G| = 3,628,800): never enumerates G.
    B_s10 = bsgs(10, [[2, 1, 3, 4, 5, 6, 7, 8, 9, 10], [2, 3, 4, 5, 6, 7, 8, 9, 10, 1]])
    for k in 0:4
        @test orbit_representatives(B_s10, k) == [collect(1:k)]
        @test orbit_representatives(B_s10, k; ordered=true) == [collect(1:k)]
    end
end

import GraphCombinations as GC

function _port_occurrences(counts::Matrix{Int})
    occurrences = Tuple{Int,Int,Int}[]
    for vertex in axes(counts, 1)
        for color in axes(counts, 2)
            for occurrence in 1:counts[vertex, color]
                push!(occurrences, (vertex, color, occurrence))
            end
        end
    end
    return occurrences
end

function _completed_port_key(problem, edges)
    state = GC._PortMatchingState(
        copy(edges),
        zeros(Int, size(problem.source_ports)),
        zeros(Int, size(problem.target_ports)),
    )
    key, _, _ = @inferred GC._canonicalize_port_state(problem, state)
    return key
end

function _brute_port_matchings(problem)
    sources = _port_occurrences(problem.source_ports)
    targets = _port_occurrences(problem.target_ports)
    length(sources) == length(targets) || error("invalid brute-force port problem")

    weights = Dict{GC._PortStateKey,BigInt}()
    permutation = collect(eachindex(targets))
    isempty(permutation) && return weights

    while true
        edges = GC.ColoredPortEdge[]
        valid = true
        for i in eachindex(sources)
            source_vertex, source_color, _ = sources[i]
            target_vertex, target_color, _ = targets[permutation[i]]
            if !problem.compatibility[
                source_vertex, source_color, target_vertex, target_color
            ]
                valid = false
                break
            end
            push!(
                edges,
                GC.ColoredPortEdge(
                    source_vertex, target_vertex, source_color, target_color
                ),
            )
        end
        if valid
            key = _completed_port_key(problem, edges)
            weights[key] = get(weights, key, big(0)) + 1
        end
        GC._next_permutation!(permutation) || break
    end
    return weights
end

function _generated_port_matchings(problem)
    weights = Dict{GC._PortStateKey,BigInt}()
    raw, _ = @inferred GC._weighted_port_matchings_pruned_with_stats(
        problem, _ -> true, GC.Multiplicities()
    )
    for (edges, weight) in raw
        key = _completed_port_key(problem, edges)
        weights[key] = get(weights, key, big(0)) + weight
    end
    return weights
end

@testset "problem validation" begin
    @test_throws ArgumentError GC._PortMatchingProblem(
        [1, 1], zeros(Int, 1, 1), zeros(Int, 2, 1), trues(1, 1)
    )
    @test_throws ArgumentError GC._PortMatchingProblem(
        [1], reshape([-1], 1, 1), reshape([-1], 1, 1), trues(1, 1)
    )
    @test_throws ArgumentError GC._PortMatchingProblem(
        [1], reshape([1], 1, 1), reshape([0], 1, 1), trues(1, 1)
    )
    @test_throws ArgumentError GC._PortMatchingProblem(
        [1], zeros(Int, 1, 1), zeros(Int, 1, 1), trues(2, 1)
    )
    @test_throws ArgumentError GC._PortMatchingProblem(
        [1], zeros(Int, 1, 1), zeros(Int, 1, 1), trues(1, 1), 2
    )
    @test_throws ArgumentError GC._PortMatchingProblem(
        [1], zeros(Int, 1, 1), zeros(Int, 1, 1), falses(1, 1, 1, 2)
    )
end

@testset "port-source cursor is concrete and inference-stable" begin
    @test isbitstype(GC._PortSourceCursor)

    state = GC._PortMatchingState(
        GC.ColoredPortEdge[], reshape([0, 1, 0, 0], 2, 2), zeros(Int, 2, 2)
    )
    source = @inferred GC._first_remaining_source(state)
    @test source.found
    @test source.vertex == 2
    @test source.color == 1

    empty_state = GC._PortMatchingState(
        GC.ColoredPortEdge[], zeros(Int, 2, 2), zeros(Int, 2, 2)
    )
    empty_source = @inferred GC._first_remaining_source(empty_state)
    @test !empty_source.found
    @test empty_source.vertex == 0
    @test empty_source.color == 0
end

@testset "partial-state canonicalization" begin
    problem = @inferred GC._PortMatchingProblem(
        [9, 1, 1], zeros(Int, 3, 1), zeros(Int, 3, 1), trues(1, 1), 1
    )
    state_a = GC._PortMatchingState(
        [GC.ColoredPortEdge(1, 2, 1, 1)], reshape([0, 0, 1], 3, 1), reshape([0, 1, 0], 3, 1)
    )
    state_b = GC._PortMatchingState(
        [GC.ColoredPortEdge(1, 3, 1, 1)], reshape([0, 1, 0], 3, 1), reshape([0, 0, 1], 3, 1)
    )
    key_a, canonical_a, _ = @inferred GC._canonicalize_port_state(problem, state_a)
    key_b, canonical_b, _ = @inferred GC._canonicalize_port_state(problem, state_b)
    @test key_a == key_b
    @test canonical_a.edges == canonical_b.edges
    @test canonical_a.source_ports == canonical_b.source_ports
    @test canonical_a.target_ports == canonical_b.target_ports

    fixed_problem = @inferred GC._PortMatchingProblem(
        [1, 1, 1], zeros(Int, 3, 1), zeros(Int, 3, 1), trues(1, 1), 2
    )
    fixed_a = GC._PortMatchingState(
        [GC.ColoredPortEdge(1, 3, 1, 1)], zeros(Int, 3, 1), zeros(Int, 3, 1)
    )
    fixed_b = GC._PortMatchingState(
        [GC.ColoredPortEdge(2, 3, 1, 1)], zeros(Int, 3, 1), zeros(Int, 3, 1)
    )
    fixed_key_a, _, fixed_map_a = @inferred GC._canonicalize_port_state(
        fixed_problem, fixed_a
    )
    fixed_key_b, _, fixed_map_b = @inferred GC._canonicalize_port_state(
        fixed_problem, fixed_b
    )
    @test fixed_key_a != fixed_key_b
    @test fixed_map_a[1:2] == [1, 2]
    @test fixed_map_b[1:2] == [1, 2]

    residual_problem = @inferred GC._PortMatchingProblem(
        [1, 2], zeros(Int, 2, 1), zeros(Int, 2, 1), trues(1, 1), 0
    )
    residual_a = GC._PortMatchingState(
        GC.ColoredPortEdge[], reshape([1, 0], 2, 1), reshape([0, 1], 2, 1)
    )
    residual_b = GC._PortMatchingState(
        GC.ColoredPortEdge[], reshape([0, 1], 2, 1), reshape([1, 0], 2, 1)
    )
    residual_key_a, _, _ = @inferred GC._canonicalize_port_state(
        residual_problem, residual_a
    )
    residual_key_b, _, _ = @inferred GC._canonicalize_port_state(
        residual_problem, residual_b
    )
    @test residual_key_a != residual_key_b
end

@testset "pair-local compatibility constrains vertex automorphisms" begin
    symmetric = @inferred GC._PortMatchingProblem(
        [1, 1], ones(Int, 2, 1), ones(Int, 2, 1), trues(1, 1)
    )
    @test length(@inferred GC._port_automorphisms(symmetric)) == 2

    compatibility = trues(2, 1, 2, 1)
    compatibility[1, 1, 2, 1] = false
    asymmetric = @inferred GC._PortMatchingProblem(
        [1, 1], ones(Int, 2, 1), ones(Int, 2, 1), compatibility
    )
    @test length(@inferred GC._port_automorphisms(asymmetric)) == 1
    generated = _generated_port_matchings(asymmetric)
    brute = _brute_port_matchings(asymmetric)
    @test generated == brute
    @test sum(values(generated)) == 1
end

@testset "weighted generation matches labelled brute force" begin
    symmetric = @inferred GC._PortMatchingProblem(
        [1, 1], ones(Int, 2, 1), ones(Int, 2, 1), trues(1, 1)
    )
    @test _generated_port_matchings(symmetric) == _brute_port_matchings(symmetric)
    symmetric_results, _ = @inferred GC._weighted_port_matchings_pruned_with_stats(
        symmetric, _ -> true, GC.Multiplicities()
    )
    @test length(symmetric_results) == 2
    @test sort(last.(symmetric_results)) == [big(1), big(1)]

    repeated = @inferred GC._PortMatchingProblem(
        [1, 2], reshape([2, 0], 2, 1), reshape([0, 2], 2, 1), trues(1, 1), 2
    )
    @test _generated_port_matchings(repeated) == _brute_port_matchings(repeated)
    repeated_results, _ = @inferred GC._weighted_port_matchings_pruned_with_stats(
        repeated, _ -> true, GC.Multiplicities()
    )
    @test length(repeated_results) == 1
    @test only(repeated_results)[2] == 2

    colored = @inferred GC._PortMatchingProblem(
        [10, 11, 20, 20],
        [1 0 0; 0 0 0; 0 1 1; 0 1 1],
        [0 0 0; 1 0 0; 0 1 1; 0 1 1],
        Bool[0 1 1; 1 1 1; 1 1 1],
        2,
    )
    generated = _generated_port_matchings(colored)
    brute = _brute_port_matchings(colored)
    @test generated == brute
    @test sum(values(generated)) == sum(values(brute))
    @test sum(values(generated)) > length(generated)

    diagonal = @inferred GC._PortMatchingProblem(
        [1, 2], [1 0; 0 1], [1 0; 0 1], Bool[1 0; 0 1], 2
    )
    @test _generated_port_matchings(diagonal) == _brute_port_matchings(diagonal)
    diag_results, _ = @inferred GC._weighted_port_matchings_pruned_with_stats(
        diagonal, _ -> true, GC.Multiplicities()
    )
    @test length(diag_results) == 1

    impossible = @inferred GC._PortMatchingProblem(
        [1, 2], ones(Int, 2, 1), ones(Int, 2, 1), falses(1, 1), 2
    )
    imp_results, _ = @inferred GC._weighted_port_matchings_pruned_with_stats(
        impossible, _ -> true, GC.Multiplicities()
    )
    @test isempty(imp_results)
    @test isempty(_brute_port_matchings(impossible))
end

@testset "state quotient statistics" begin
    problem = @inferred GC._PortMatchingProblem(
        fill(1, 3), ones(Int, 3, 1), ones(Int, 3, 1), trues(1, 1)
    )
    results, stats = @inferred GC._weighted_port_matchings_pruned_with_stats(
        problem, _ -> true, GC.Multiplicities()
    )
    @test _generated_port_matchings(problem) == _brute_port_matchings(problem)
    @test sum(last, results) == factorial(big(3))
    @test stats.automorphisms == factorial(3)
    @test stats.canonicalization_calls == stats.transitions + 1
    @test stats.merged_transitions > 0
    @test stats.pruned_transitions == 0
    @test first(stats.layer_states) == 1
    @test last(stats.layer_states) == length(results)
end

import GraphCombinations as GC
using Random: Xoshiro

function _compact_random_problem(rng)
    n = rand(rng, 2:5)
    num_source_colors = rand(rng, 1:2)
    num_target_colors = rand(rng, 1:2)
    sources = zeros(Int, n, num_source_colors)
    targets = zeros(Int, n, num_target_colors)
    # At most 8 ports keeps every traversal small.
    for _ in 1:rand(rng, 1:8)
        sources[rand(rng, 1:n), rand(rng, 1:num_source_colors)] += 1
        targets[rand(rng, 1:n), rand(rng, 1:num_target_colors)] += 1
    end
    compatibility = trues(n, num_source_colors, n, num_target_colors)
    for i in eachindex(compatibility)
        compatibility[i] = rand(rng) < 0.85
    end
    return GC._PortMatchingProblem(
        rand(rng, 1:2, n), sources, targets, compatibility, rand(rng, 0:1)
    )
end

# The public statistics name the relabeling count `relabeling_count`; the engines' own records
# keep `automorphisms`.
_relabelings(s::GC.PortGenerationStats) = s.relabeling_count
_relabelings(s) = s.automorphisms

function _same_port_stats(a, b)::Bool
    return _relabelings(a) == _relabelings(b) &&
           a.layer_states == b.layer_states &&
           a.transitions == b.transitions &&
           a.canonicalization_calls == b.canonicalization_calls &&
           a.merged_transitions == b.merged_transitions
end

@testset "compact traversal equals the reference engine" begin
    rng = Xoshiro(158)
    for _ in 1:2000
        problem = _compact_random_problem(rng)
        expected, expected_stats = GC._weighted_port_matchings_with_stats(problem)
        results, stats = GC._weighted_port_matchings_compact_with_stats(problem)
        @test results == expected
        @test _same_port_stats(stats, expected_stats)
    end
end

@testset "compact traversal on symmetric vertex classes" begin
    for order in 2:5
        n = order + 2
        sources = zeros(Int, n, 1)
        targets = zeros(Int, n, 1)
        sources[1, 1] = 1
        targets[2, 1] = 1
        sources[3:n, 1] .= 2
        targets[3:n, 1] .= 2
        compatibility = trues(n, 1, n, 1)
        compatibility[1, 1, 2, 1] = false
        problem = GC._PortMatchingProblem(
            vcat([1, 2], fill(3, order)), sources, targets, compatibility, 2
        )
        expected, expected_stats = GC._weighted_port_matchings_with_stats(problem)
        results, stats = @inferred GC._weighted_port_matchings_compact_with_stats(problem)
        @test results == expected
        @test _same_port_stats(stats, expected_stats)
    end
end

@testset "public default route uses the compact traversal" begin
    problem = GC.ColoredPortProblem(
        [1, 1, 1], [1 1; 1 0; 0 1], [1 0; 0 1; 1 1], trues(2, 2)
    )
    completions, stats = GC.generate_weighted_with_stats(problem)
    expected, expected_stats = GC._weighted_port_matchings_with_stats(problem._problem)
    @test [(completion.edges, completion.weight) for completion in completions] == expected
    @test _same_port_stats(stats, expected_stats)
end

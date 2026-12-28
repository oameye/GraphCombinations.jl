using Test
using Aqua: Aqua
using ChainRulesCore
using GraphCombinations
using Graphs
using PermutationGroups
using Random

@testset "Aqua" begin
    Aqua.test_ambiguities([GraphCombinations, Graphs]; broken=false)
    Aqua.test_all(GraphCombinations; ambiguities=false)
end

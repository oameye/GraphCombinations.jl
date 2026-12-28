using Test
using CheckConcreteStructs: all_concrete
using ChainRulesCore
using GraphCombinations
using Graphs
using PermutationGroups
using Random

@testset "CheckConcreteStructs" begin
    @test all_concrete(GraphCombinations)
    for ext_name in (:GraphsExt, :PermutationGroupsExt, :RandomExt, :ChainRulesCoreExt)
        ext = Base.get_extension(GraphCombinations, ext_name)
        @test ext !== nothing
        @test all_concrete(ext)
    end
end

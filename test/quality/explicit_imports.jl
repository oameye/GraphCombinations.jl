using Test
using ExplicitImports:
    check_no_implicit_imports,
    check_no_stale_explicit_imports,
    check_all_explicit_imports_via_owners
using ChainRulesCore
using GraphCombinations
using Graphs
using PermutationGroups
using Random

@testset "ExplicitImports" begin
    @test check_no_stale_explicit_imports(GraphCombinations) === nothing
    @test check_all_explicit_imports_via_owners(GraphCombinations) === nothing
    for ext_name in (:GraphsExt, :PermutationGroupsExt, :RandomExt, :ChainRulesCoreExt)
        ext = Base.get_extension(GraphCombinations, ext_name)
        @test ext !== nothing
        @test check_no_implicit_imports(ext) === nothing
        @test check_no_stale_explicit_imports(ext) === nothing
    end
end

const STATIC_ANALYSIS = "static" in ARGS

using Test, GraphCombinations
include("internal_names.jl")

if STATIC_ANALYSIS
    @testset "Code linting" begin
        using JET
        report = JET.report_package(GraphCombinations; target_modules=(GraphCombinations,))
        @test isempty(JET.get_reports(report))
    end

    @testset "ExplicitImports" begin
        using ExplicitImports
        using Graphs, PermutationGroups, Random, ChainRulesCore
        @test check_no_stale_explicit_imports(GraphCombinations) == nothing
        @test check_all_explicit_imports_via_owners(GraphCombinations) == nothing
        for ext_name in (:GraphsExt, :PermutationGroupsExt, :RandomExt, :ChainRulesCoreExt)
            ext = Base.get_extension(GraphCombinations, ext_name)
            @test ext !== nothing
            @test check_no_implicit_imports(ext) === nothing
            @test check_no_stale_explicit_imports(ext) === nothing
        end
    end

    @testset "CheckConcreteStructs" begin
        using CheckConcreteStructs: all_concrete
        @test all_concrete(GraphCombinations)
        for ext_name in (:GraphsExt, :PermutationGroupsExt, :RandomExt, :ChainRulesCoreExt)
            ext = Base.get_extension(GraphCombinations, ext_name)
            @test ext !== nothing
            @test all_concrete(ext)
        end
    end
else
    @testset "best practices" begin
        using Aqua

        Aqua.test_ambiguities([GraphCombinations]; broken=false)
        Aqua.test_all(GraphCombinations; ambiguities=false)
    end

    include(joinpath(@__DIR__, "..", "reference", "ReferenceGraphCombinations.jl"))
    const ReferenceGC = ReferenceGraphCombinations

    @testset "Graphs extension" begin
        include("GraphsExt.jl")
    end

    @testset "PermutationGroups extension" begin
        include("PermutationGroupsExt.jl")
    end

    @testset "ChainRulesCore extension" begin
        include("ChainRulesCoreExt.jl")
    end

    @testset "colored graphs" begin
        include("colored_graph.jl")
    end

    @testset "canonicalization" begin
        include("canonicalization.jl")
    end

    @testset "canonical hash and mixed-directedness isomorphism" begin
        include("canonical_hash.jl")
    end

    @testset "sparse preprocessing and dynamic component recursion" begin
        include("sparse_preprocessing.jl")
    end

    @testset "native edge colors and builder" begin
        include("native_edge_colors.jl")
    end

    @testset "native connectivity" begin
        include("native_connectivity.jl")
    end

    @testset "wick_contractions" begin
        include("wick_contractions.jl")
    end

    @testset "reduction" begin
        include("reduction.jl")
    end

    @testset "graph_generation" begin
        include("generation.jl")
    end

    @testset "degree-sequence problem" begin
        include("degree_sequence_problem.jl")
    end

    @testset "typed multigraph problem" begin
        include("typed_multigraph_problem.jl")
    end

    @testset "typed metadata normalization" begin
        include("typed_metadata_normalization.jl")
    end

    @testset "typed matrix canonicalization" begin
        include("typed_matrix_canonicalization.jl")
    end

    @testset "typed row-state reduction" begin
        include("typed_row_state_reduction.jl")
    end

    @testset "typed native multiplicity reduction" begin
        include("typed_native_multiplicity_reduction.jl")
    end

    @testset "problem relabeling group" begin
        include("relabeling_group.jl")
    end

    @testset "canonical actions" begin
        include("canonical_actions.jl")
    end

    @testset "directed canonicalization" begin
        include("directed_canonicalization.jl")
    end

    @testset "directed reusable workspace" begin
        include("directed_workspace.jl")
    end

    @testset "directed witness-only result" begin
        include("directed_witness_buffer.jl")
    end

    @testset "directed hard corpus" begin
        include("directed_hard_corpus.jl")
    end

    @testset "KeldyshContraction graph fixture" begin
        include("directed_kc_fixture.jl")
    end

    @testset "directed general route" begin
        include("directed_general_route.jl")
    end

    @testset "Wick reference oracle" begin
        include("reference_oracle.jl")
    end

    @testset "direct generation" begin
        include("direct_generation.jl")
    end

    @testset "row-state reduction" begin
        include("row_state_reduction.jl")
    end

    @testset "colored port generation" begin
        include("colored_port_generation.jl")
    end

    @testset "colored port canonical actions" begin
        include("colored_port_canonical_actions.jl")
    end

    @testset "colored port compact traversal" begin
        include("colored_port_compact.jl")
    end

    @testset "colored port pruning" begin
        include("colored_port_pruning.jl")
    end

    @testset "colored port public API" begin
        include("colored_port_api.jl")
    end

    @testset "generation API" begin
        include("generation_api.jl")
    end

    @testset "simple and multigraph generation" begin
        include("simple_generation.jl")
    end

    @testset "matching signs" begin
        include("matching_signs.jl")
    end

    @testset "pruned multiplicities" begin
        include("pruned_multiplicities.jl")
    end

    @testset "phi-four" begin
        include("phi-four.jl")
    end

    @testset "unconnected graphs" begin
        include("unconnected_graphs.jl")
    end

    @testset "subgraph embeddings" begin
        include("subgraph_embeddings.jl")
    end

    @testset "permutation BSGS" begin
        include("permutation_bsgs.jl")
    end

    @testset "double-coset canonicalization" begin
        include("double_coset.jl")
    end

    @testset "graph constraints" begin
        include("graph_constraints.jl")
    end

    @testset "canonical augmentation" begin
        include("canonical_augmentation.jl")
    end

    @testset "dynamic canonicalization and lazy cache" begin
        include("dynamic_canonical.jl")
    end

    @testset "CheckConcreteStructs" begin
        using CheckConcreteStructs: all_concrete
        @test all_concrete(GraphCombinations)
        for ext_name in (:GraphsExt, :PermutationGroupsExt, :RandomExt, :ChainRulesCoreExt)
            ext = Base.get_extension(GraphCombinations, ext_name)
            @test ext !== nothing
            @test all_concrete(ext)
        end
    end

    @testset "Doctests" begin
        using Documenter
        DocMeta.setdocmeta!(
            GraphCombinations, :DocTestSetup, :(using GraphCombinations); recursive=true
        )
        Documenter.doctest(GraphCombinations; manual=false)
    end
end

# The suite is the workload: StrictModeTest proves every method it compiled type-stable.
if !STATIC_ANALYSIS
    using StrictMode: nfailures
    using StrictModeTest: test_compiled
    @testset "StrictMode type stability" begin
        # `isomorphism` and `isomorphism!(ws, g, h)` return a permutation or `nothing`, as
        # `findfirst` does. Destructuring a `GeneratedGraph` is stable at call sites, where
        # the index is a constant; `indexed_iterate` on a runtime index cannot be.
        exempt = (isomorphism, isomorphism!, Base.indexed_iterate)
        @test nfailures(
            test_compiled(GraphCombinations; guarantees=(:typestable,), exempt)
        ) == 0
    end
end

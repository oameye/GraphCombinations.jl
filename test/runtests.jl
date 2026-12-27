const STATIC_ANALYSIS = "static" in ARGS

using Test, GraphCombinations
include("internal_names.jl")

if STATIC_ANALYSIS
    @testset "Code linting" begin
        using JET
        report = JET.report_package(
            GraphCombinations;
            target_modules=(
                GraphCombinations,
                GraphCombinations.DirectedLevelwise,
                GraphCombinations.DirectedRecursive,
            ),
        )
        @test isempty(JET.get_reports(report))
    end

    @testset "ExplicitImports" begin
        using ExplicitImports
        @test check_no_stale_explicit_imports(GraphCombinations) == nothing
        @test check_all_explicit_imports_via_owners(GraphCombinations) == nothing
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

    @testset "colored graphs" begin
        include("colored_graph.jl")
    end

    @testset "canonicalization" begin
        include("canonicalization.jl")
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

    @testset "directed refinement" begin
        include("directed_refinement.jl")
    end

    @testset "directed reusable workspace" begin
        include("directed_workspace.jl")
    end

    @testset "directed witness-only result" begin
        include("directed_witness_buffer.jl")
    end

    @testset "packed directed workspace" begin
        include("directed_packed_workspace.jl")
    end

    @testset "levelwise directed canonicalization" begin
        include("directed_levelwise.jl")
    end

    @testset "recursive stabilizer directed workspace" begin
        include("directed_recursive.jl")
    end

    @testset "directed component decomposition" begin
        include("directed_components.jl")
    end

    @testset "directed hard corpus" begin
        include("directed_hard_corpus.jl")
    end

    @testset "KeldyshContraction graph fixture" begin
        include("directed_kc_fixture.jl")
    end

    @testset "native directed relations" begin
        include("directed_relations.jl")
    end

    @testset "packed native directed relations" begin
        include("directed_relation_packed.jl")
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
        for mod in (
            GraphCombinations,
            GraphCombinations.DirectedLevelwise,
            GraphCombinations.DirectedRecursive,
        )
            # `isomorphism` returns a permutation or `nothing`, as `findfirst` does.
            # Destructuring a `GeneratedGraph` is stable at call sites, where the index is a
            # constant; `indexed_iterate` on a runtime index cannot be.
            exempt = mod === GraphCombinations ? (isomorphism, Base.indexed_iterate) : ()
            @test nfailures(test_compiled(mod; guarantees=(:typestable,), exempt)) == 0
        end
    end
end

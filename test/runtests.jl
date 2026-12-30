using Test, GraphCombinations
include("internal_names.jl")

const STRICTMODE_ENV = joinpath(@__DIR__, "strictmode")
if VERSION >= v"1.12" &&
    isfile(joinpath(STRICTMODE_ENV, "Manifest.toml")) &&
    !(STRICTMODE_ENV in LOAD_PATH)
    push!(LOAD_PATH, STRICTMODE_ENV)
end
const HAS_STRICTMODE = VERSION >= v"1.12" && Base.find_package("StrictModeTest") !== nothing
if VERSION >= v"1.12" && get(ENV, "CI", "") == "true"
    @assert HAS_STRICTMODE "StrictModeTest must be active on Julia 1.12+ in CI"
end
if HAS_STRICTMODE
    using StrictMode: nfailures
    using StrictModeTest: @test_allocated_zero, test_compiled
else
    function fallback_check_zero_alloc(f::F, args...) where {F}
        f(args...)
        if VERSION >= v"1.11" && iszero(Base.JLOptions().code_coverage)
            @test (@allocated f(args...)) == 0
        else
            @test true
        end
        return f(args...)
    end
    macro test_allocated_zero(call)
        Meta.isexpr(call, :call) ||
            throw(ArgumentError("@test_allocated_zero needs a call expression"))
        fn = esc(call.args[1])
        args = esc.(call.args[2:end])
        return :($(fallback_check_zero_alloc)($fn, $(args...)))
    end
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

@testset "wick_contractions" begin
    include("wick_contractions.jl")
end

@testset "problem relabeling group" begin
    include("relabeling_group.jl")
end

@testset "canonical actions" begin
    include("canonical_actions.jl")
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

@testset "colored port generation" begin
    include("colored_port_generation.jl")
end

@testset "colored port canonical actions" begin
    include("colored_port_canonical_actions.jl")
end

@testset "colored port pruning" begin
    include("colored_port_pruning.jl")
end

@testset "generation API" begin
    include("generation_api.jl")
end

@testset "simple and multigraph generation" begin
    include("simple_generation.jl")
end

@testset "simple graphs forbidden subgraphs" begin
    include("simple_graphs_forbidden.jl")
end

@testset "edge-colored and digraph generation" begin
    include("edge_colored_and_digraphs.jl")
end

@testset "matching signs" begin
    include("matching_signs.jl")
end

@testset "pruned multiplicities" begin
    include("pruned_multiplicities.jl")
end

@testset "undirected port matching and pruned signs" begin
    include("undirected_port_matching.jl")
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

@testset "BSGS iteration, conjugation, and orbits" begin
    include("bsgs_iteration_orbits.jl")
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

@testset "Doctests" begin
    using Documenter
    DocMeta.setdocmeta!(
        GraphCombinations, :DocTestSetup, :(using GraphCombinations); recursive=true
    )
    Documenter.doctest(GraphCombinations; manual=false)
end

# The suite is the workload: on Julia 1.12+, when StrictModeTest is available on LOAD_PATH,
# prove every method compiled during the suite is type-stable.
if HAS_STRICTMODE
    @testset "StrictMode type stability" begin
        # Destructuring a `GeneratedGraph` is stable at call sites, where the index is a
        # constant; `indexed_iterate` on a runtime index cannot be. Likewise, Julia's
        # `iterate` protocol requires returning `Union{Nothing, Tuple{Vector{Int}, State}}`.
        exempt = (Base.indexed_iterate, Base.iterate)
        @test nfailures(
            test_compiled(GraphCombinations; guarantees=(:typestable,), exempt)
        ) == 0
    end
end

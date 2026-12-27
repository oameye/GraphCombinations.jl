using Test
using GraphCombinations
import GraphCombinations as GC
using Aqua

@test !any(pkgid -> pkgid.name == "ChainRulesCore", keys(Base.loaded_modules))
@test isnothing(Base.get_extension(GraphCombinations, :ChainRulesCoreExt))

using ChainRulesCore: ChainRulesCore

@test !isnothing(Base.get_extension(GraphCombinations, :ChainRulesCoreExt))

function _check_nondiff(f, args...; eq=(==))
    expected = f(args...)
    val_r, pb = ChainRulesCore.rrule(f, args...)
    @test eq(val_r, expected)
    tangents = pb(ChainRulesCore.NoTangent())
    @test length(tangents) == length(args) + 1
    @test all(t -> t isa ChainRulesCore.NoTangent, tangents)

    tangents_one = pb(1.0)
    @test length(tangents_one) == length(args) + 1
    @test all(t -> t isa ChainRulesCore.NoTangent, tangents_one)

    f_tangents = ntuple(_ -> ChainRulesCore.NoTangent(), length(args) + 1)
    val_f, dval_f = ChainRulesCore.frule(f_tangents, f, args...)
    @test eq(val_f, expected)
    @test dval_f isa ChainRulesCore.NoTangent
    return nothing
end

function _eq_canon(a, b)
    return canonical_permutation(a) == canonical_permutation(b) &&
           group_order(a) == group_order(b)
end
function _eq_aut(a, b)
    return group_order(a) == group_order(b) &&
           orbits(a) == orbits(b) &&
           generators(a) == generators(b)
end
_eq_bsgs(a, b) = group_order(a) == group_order(b) && base_points(a) == base_points(b)
function _eq_gen(a, b)
    return length(a) == length(b) &&
           all(x.graph == y.graph && x.weight == y.weight for (x, y) in zip(a, b))
end

@testset "ChainRulesCore @non_differentiable rules" begin
    g = ColoredGraph(4, [1 => 2, 2 => 3, 3 => 4, 4 => 1])
    h = relabel(g, [2, 3, 4, 1])
    c = canonicalize(g)
    G = automorphism_group(g)
    ws = CanonicalizationWorkspace()

    _check_nondiff(canonicalize, g; eq=_eq_canon)
    _check_nondiff(canonicalize!, ws, g; eq=_eq_canon)
    _check_nondiff(canonical_form, g)
    _check_nondiff(canonical_permutation, c)
    _check_nondiff(canonical_rank, c, 1)
    _check_nondiff(automorphism_group, g; eq=_eq_aut)
    _check_nondiff(group_order, c)
    _check_nondiff(is_isomorphic, g, h)
    _check_nondiff(isomorphism, g, h)
    _check_nondiff(generate_graphs, DegreeSequence([2, 2, 2]), Connected; eq=_eq_gen)
    _check_nondiff(bsgs, G; eq=_eq_bsgs)
    _check_nondiff(enumerate_clusters, square_lattice(), 2)
    _check_nondiff(count_embeddings, ColoredGraph(2, [1 => 2]), g)
    _check_nondiff(is_2edge_connected, g)
    _check_nondiff(is_3edge_connected, g)
    _check_nondiff(is_bridge_free, g)

    # Also verify DynamicCanonicalState canonicalize! / canonical_form / automorphism_group.
    st = DynamicCanonicalState(g)
    _check_nondiff(canonicalize!, st; eq=_eq_canon)
    _check_nondiff(canonical_form, st)
    _check_nondiff(automorphism_group, st; eq=_eq_aut)

    # Zero method ambiguities with ChainRulesCore extension loaded.
    Aqua.test_ambiguities([GraphCombinations]; broken=false)
end

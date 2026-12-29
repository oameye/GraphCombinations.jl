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
    B = bsgs(G)
    ws = CanonicalizationWorkspace()

    _check_nondiff(canonicalize, g; eq=_eq_canon)
    _check_nondiff(canonicalize!, ws, g; eq=_eq_canon)
    _check_nondiff(
        canonicalize_with_group,
        g;
        eq=(a, b) -> _eq_canon(a[1], b[1]) && _eq_aut(a[2], b[2]),
    )
    _check_nondiff(
        canonicalize_with_group!,
        ws,
        g;
        eq=(a, b) -> _eq_canon(a[1], b[1]) && _eq_aut(a[2], b[2]),
    )
    _check_nondiff(canonical_form, g)
    _check_nondiff(canonical_hash128, g)
    _check_nondiff(canonical_hash128!, ws, g)
    _check_nondiff(canonical_permutation, c)
    _check_nondiff(canonical_rank, c, 1)
    _check_nondiff(has_trivial_automorphisms, c)
    _check_nondiff(automorphism_group, g; eq=_eq_aut)
    _check_nondiff(automorphism_group!, ws, g; eq=_eq_aut)
    _check_nondiff(group_order, c)
    _check_nondiff(is_isomorphic, g, h)
    _check_nondiff(is_isomorphic!, ws, g, h)
    _check_nondiff(isomorphism, g, h)
    out = zeros(Int, 4)
    _check_nondiff(isomorphism!, out, ws, g, h)
    _check_nondiff(orbits, G)
    _check_nondiff(vertex_orbits, G)
    _check_nondiff(edge_orbits, g, G)
    _check_nondiff(generators, G)
    _check_nondiff(sparse_generators, G)
    _check_nondiff(num_generators, G)
    _check_nondiff(generator, G, 1)
    _check_nondiff(restrict_to, G, first(vertex_orbits(G)); eq=_eq_aut)
    _check_nondiff(generate_graphs, DegreeSequence([2, 2, 2]); eq=_eq_gen)
    _check_nondiff(foreach_graph, _ -> nothing, DegreeSequence([2, 2, 2]))
    _check_nondiff(combinatoric_factor, DegreeSequence([2, 2, 2]))
    _check_nondiff(symmetry_factor, g)
    _check_nondiff(bsgs, G; eq=_eq_bsgs)
    _check_nondiff(group_degree, G)
    _check_nondiff(group_degree, B)
    _check_nondiff(has_character, B)
    _check_nondiff(is_vanishing, B)
    _check_nondiff(orbit, B, 1)
    _check_nondiff(stabilizer, B, 1; eq=_eq_bsgs)
    _check_nondiff(setwise_pair_stabilizer, B, 1, 2; eq=_eq_bsgs)
    _check_nondiff(double_coset_canonicalize, B, PairSymmetry([(1, 2)]), [1, 2, 3, 4])
    _check_nondiff(count_embeddings, ColoredGraph(2, [1 => 2]), g)
    _check_nondiff(has_embedding, ColoredGraph(2, [1 => 2]), g)
    _check_nondiff(find_embedding, ColoredGraph(2, [1 => 2]), g)
    _check_nondiff(foreach_embedding, _ -> nothing, ColoredGraph(2, [1 => 2]), g)
    _check_nondiff(is_2edge_connected, g)
    _check_nondiff(is_3edge_connected, g)
    _check_nondiff(is_bridge_free, g)
    _check_nondiff(satisfies_constraints, g, GraphConstraints(; min_edge_connectivity=2))

    # DynamicCanonicalState operations.
    st = DynamicCanonicalState(g)
    _check_nondiff(canonicalize!, st; eq=_eq_canon)
    _check_nondiff(canonical_form, st)
    _check_nondiff(automorphism_group, st; eq=_eq_aut)
    _check_nondiff(edge_stabilizer, B, 1, 2; eq=_eq_bsgs)
    _check_nondiff(equivalent_edge_orbit, st, 1, 2)
    _check_nondiff(symmetry_factor_ratio, st, 1, 3)
    mk = checkpoint!(st)
    _check_nondiff(insert_edge!, st, 1, 3; eq=(a, b) -> true)
    _check_nondiff(surviving_automorphisms, st)
    _check_nondiff(remove_edge!, st, 1, 3; eq=(a, b) -> true)
    rollback!(st, mk)
    _check_nondiff(checkpoint!, st; eq=(a, b) -> true)
    _check_nondiff(rollback!, st, mk; eq=(a, b) -> true)

    # project_invariant must remain differentiable (no @non_differentiable rrule).
    @test isnothing(ChainRulesCore.rrule(project_invariant, B, Float64[1, 2, 3, 4]))

    # Zero method ambiguities with ChainRulesCore extension loaded.
    Aqua.test_ambiguities([GraphCombinations]; broken=false)
end

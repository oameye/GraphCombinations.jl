module ChainRulesCoreExt

using ChainRulesCore: ChainRulesCore
import GraphCombinations as GC

ChainRulesCore.@non_differentiable GC.canonicalize(::Any...)
ChainRulesCore.@non_differentiable GC.canonicalize!(::Any...)
ChainRulesCore.@non_differentiable GC.canonical_form(::Any...)
ChainRulesCore.@non_differentiable GC.canonical_permutation(::Any...)
ChainRulesCore.@non_differentiable GC.canonical_rank(::Any...)
ChainRulesCore.@non_differentiable GC.automorphism_group(::Any...)
ChainRulesCore.@non_differentiable GC.group_order(::Any...)
ChainRulesCore.@non_differentiable GC.is_isomorphic(::Any...)
ChainRulesCore.@non_differentiable GC.isomorphism(::Any...)
ChainRulesCore.@non_differentiable GC.generate_graphs(::Any...)
ChainRulesCore.@non_differentiable GC.bsgs(::Any...)
ChainRulesCore.@non_differentiable GC.enumerate_clusters(::Any...)
ChainRulesCore.@non_differentiable GC.count_embeddings(::Any...)
ChainRulesCore.@non_differentiable GC.is_2edge_connected(::Any...)
ChainRulesCore.@non_differentiable GC.is_3edge_connected(::Any...)
ChainRulesCore.@non_differentiable GC.is_bridge_free(::Any...)

end

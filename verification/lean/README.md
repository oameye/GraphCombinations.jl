# Lean 4 Formal Verification Suite

This directory contains a machine-checked Lean 4 (`v4.37.1`) formalization of the mathematical invariants and algorithmic soundness theorems underlying `GraphCombinations.jl`.

The proof suite depends only on Lean 4's core `Init` library (zero Mathlib dependencies, zero `sorry`, zero `admit`, zero custom `axiom` declarations). All 57 audited main theorems depend strictly on standard Lean core axioms (`propext`, `Classical.choice`, `Quot.sound`) or no axioms at all.

## Proof Modules

- [GraphCombinationsProofs/CanonProofs.lean](GraphCombinationsProofs/CanonProofs.lean) (28 audited main theorems):
  - `S_n` permutation algebra and permutation-invariant finite sums (`finSum_perm_invariant`).
  - Canonical form equivariance, complete isomorphism decision (`canonicalForm_eq_iff_isomorphic`), explicit isomorphism witness construction, idempotence, hash invariance, and automorphism-group conjugation (`autEquivOfIso`).
  - 1-WL neighborhood-signature equivariance (`wlIter_equivariant`), fixed-singleton invariance (`aut_fixes_wl_singleton`), discrete-partition triviality, and root singleton-stripping group isomorphism (`singletonStripAutEquiv`, `equitable_color_aut_lifts_to_reducedAut`).
  - 2-core degree-1 leaf peeling equivariance (`peelGraph_iso_preserved`) and bottom-up attached-subtree signature invariance (`coloredCore_iso_preserved`).
  - Exact false-twin and true-twin equivalence, mutual exclusion (`twin_disjoint_nontrivial`), transposition automorphisms, quotient-edge well-definedness, full internal wreath-factor soundness (`twin_class_preserving_perm_aut`), and twin class-size invariance.
  - Monotone constraint pruning for downward-closed predicates (`NoLoops`, `MaxMultiplicity`, `MaxDegree`, `MinGirth`), an explicit counterexample proving connectivity is not downward-closed (`connectivity_not_downwardClosed`), and completion-budget pruning soundness (`budget_pruning_sound`).

- [GraphCombinationsProofs/AlgebraGenProofs.lean](GraphCombinationsProofs/AlgebraGenProofs.lean) (29 audited main theorems):
  - Constructive finite enumeration (`FinEnum`) and exact finite Orbit-Stabilizer counting (`orbit_stabilizer_card`).
  - Schreier transversal coset decomposition, BSGS membership sifting (`bsgs_sift_iff_mem`), `Z_2` signed character sifting (`bsgs_siftSign_eq`), and positive-generator Schreier's Lemma (`schreier_lemma`).
  - Butler-Portugal signed double-coset equivalence, zero-tensor vanishing from sign-flipping stabilizers or opposite-sign collisions (`zero_tensor_of_sign_flip_stabilizer`, `zero_tensor_of_opposite_sign_reps`), canonical representative and sign uniqueness/invariance (`canonical_min_unique`, `canonical_min_invariant`), and Niehoff candidate-branch pruning soundness (`dc_prune_branch_sound`).
  - McKay Canonical Construction Path (CCP) zero-duplicates, zero-omissions, exact enumeration bijection (`mckay_exact_enumeration`), and `Aut(X)`-orbit candidate reduction (`mckay_aut_orbit_reduction`).
  - Dynamic single-edge add/remove stabilizer invariance for directed and undirected multigraphs (covering simple edges, multi-edges, and self-loops), unique-multiplicity fast-path equality (`unique_mult_aut_eq_edge_stab_undir`, `unique_mult_aut_eq_edge_stab_dir`), exact symmetry-factor ratio cross-multiplication identities (`symmetry_factor_ratio_cross_mul_undir`, `symmetry_factor_ratio_cross_mul_dir`, `symmetry_factor_ratio_cross_mul_remove_undir`, `full_multigraph_symmetry_factor_identity`), and dirty-edit filter soundness (`dirty_edits_preserves_sound`).

- [CheckAxioms.lean](CheckAxioms.lean): prints the exact axiom dependencies of all 57 main theorems.

## Mapping to Julia Source Modules

| Lean Module & Section | Main Theorems | Corresponding `src/*.jl` Modules |
| --- | --- | --- |
| `CanonProofs` Sec. 0-1: Permutations & Canonical Selector | `finSum_perm_invariant`, `relabel_id`, `relabel_comp`, `canonicalForm_eq_iff_isomorphic`, `canonicalForm_idempotent`, `canonicalHash_invariant`, `autEquivOfIso` | `src/colored_graph.jl`, `src/canonicalization.jl`, `src/canonical_hash.jl` |
| `CanonProofs` Sec. 2: 1-WL Refinement & Singleton Stripping | `wlIter_equivariant`, `aut_fixes_wl_singleton`, `wl_discrete_trivial_aut`, `singletonStripAutEquiv`, `equitable_color_aut_lifts_to_reducedAut` | `src/directed_queue_refinement.jl`, `src/canonicalization.jl` |
| `CanonProofs` Sec. 3: 2-Core Leaf Peeling | `vertexDegree_iso_invariant`, `peelGraph_iso_preserved`, `coloredCore_iso_preserved` | `src/canonical_structural.jl` |
| `CanonProofs` Sec. 4: Twin-Module Quotienting | `falseTwin_trans`, `trueTwin_trans`, `twin_disjoint_nontrivial`, `twin_trans`, `falseTwin_swap_aut`, `trueTwin_swap_aut`, `twin_quotient_edge_well_defined`, `twin_class_preserving_perm_aut`, `twinClassSize_iso_preserved` | `src/canonical_twins.jl`, `src/canonicalization.jl` |
| `CanonProofs` Sec. 5: Monotone & Budget Pruning | `monotone_pruning_sound`, `combined_downwardClosed`, `connectivity_not_downwardClosed`, `budget_pruning_sound` | `src/graph_constraints.jl` |
| `AlgebraGenProofs` Sec. 0-1: Orbit-Stabilizer, BSGS & Schreier | `transversal_decomp_exists`, `transversal_decomp_unique`, `orbit_stabilizer_card`, `bsgs_sift_iff_mem`, `bsgs_siftSign_eq`, `schreier_lemma` | `src/permutation_bsgs.jl` |
| `AlgebraGenProofs` Sec. 2: Butler-Portugal Double Cosets | `zero_tensor_of_sign_flip_stabilizer`, `opposite_sign_reps_give_sign_flip_stabilizer`, `zero_tensor_of_opposite_sign_reps`, `doubleCosetRel_equivalence`, `vanishing_dc_invariant`, `canonical_min_unique`, `canonical_min_invariant`, `dc_prune_branch_sound` | `src/double_coset.jl` |
| `AlgebraGenProofs` Sec. 3: McKay CCP Enumeration | `mckay_zero_duplicates`, `mckay_zero_omissions`, `mckay_exact_enumeration`, `mckay_aut_orbit_reduction` | `src/vertex_augmentation.jl`, `src/canonical_augmentation.jl` |
| `AlgebraGenProofs` Sec. 4: Dynamic Edge Edits & Symmetry Factors | `single_edge_stabilizer_invariance_*`, `unique_mult_aut_eq_edge_stab_*`, `symmetry_factor_ratio_cross_mul_*`, `full_multigraph_symmetry_factor_identity`, `dirty_edits_preserves_sound` | `src/dynamic_canonical.jl` |

## Formalization Scope and Translation Boundary

These proofs verify the mathematical specifications and algebraic invariants of the algorithms implemented in `GraphCombinations.jl`. They do not directly verify the Julia compiler, LLVM code generation, mutable workspace memory reuse, packed bitset indexing, or 64-bit integer overflow bounds. Those implementation-level properties remain covered by the Julia test suite and differential tests in `test/`.

## Running Locally

Install Lean 4 (`v4.37.1`, as pinned in [lean-toolchain](lean-toolchain)) via `elan` or `mise`, then run from this directory:

```bash
cd verification/lean
lake build
lake env lean CheckAxioms.lean
lake env leanchecker
```

`lakefile.toml` enables `warningAsError = true`, so any warning or `sorry` fails `lake build`.

/-
  CanonProofs.lean
  Machine-checked Lean 4 (v4.37.1, pure Init, zero Mathlib, zero sorry, zero custom axioms)
  formal verification of the core graph canonicalization, preprocessing, and monotone
  constraint pruning invariants used in GraphCombinations.jl.

  Covers:
    1. Canonical Selector & Isomorphism Soundness (src/canonicalization.jl, src/canonical_hash.jl)
    2. 1-WL Color Refinement & Root Singleton Stripping (src/directed_queue_refinement.jl, src/canonicalization.jl)
    3. 2-Core Degree-1 Tree Appendage Peeling (src/canonical_structural.jl)
    4. Exact Twin-Module Quotienting (src/canonical_twins.jl)
    5. Monotone Constraint Pruning & Partial-State Soundness (src/graph_constraints.jl)
-/

namespace GraphCombinationsProofs

/-! ============================================================================
    SECTION 0: Permutations on `Fin n` and Permutation-Invariant Finite Sums
    ============================================================================ -/

/-- A bijection (permutation) on `Fin n` with explicit inverse. -/
structure Perm (n : Nat) where
  toFun : Fin n → Fin n
  invFun : Fin n → Fin n
  left_inv : ∀ x, invFun (toFun x) = x
  right_inv : ∀ x, toFun (invFun x) = x

namespace Perm

theorem ext {n : Nat} {σ τ : Perm n} (h : ∀ x, σ.toFun x = τ.toFun x) : σ = τ := by
  have h1 : σ.toFun = τ.toFun := funext h
  have h2 : σ.invFun = τ.invFun := by
    funext y
    have hτ : τ.toFun (σ.invFun y) = y := by
      rw [← h (σ.invFun y)]
      exact σ.right_inv y
    have := congrArg τ.invFun hτ
    rw [τ.left_inv] at this
    exact this
  cases σ
  cases τ
  simp only [mk.injEq]
  exact ⟨h1, h2⟩

def id (n : Nat) : Perm n where
  toFun x := x
  invFun x := x
  left_inv _ := rfl
  right_inv _ := rfl

def comp {n : Nat} (σ τ : Perm n) : Perm n where
  toFun x := σ.toFun (τ.toFun x)
  invFun x := τ.invFun (σ.invFun x)
  left_inv x := by rw [σ.left_inv, τ.left_inv]
  right_inv x := by rw [τ.right_inv, σ.right_inv]

def inv {n : Nat} (σ : Perm n) : Perm n where
  toFun := σ.invFun
  invFun := σ.toFun
  left_inv := σ.right_inv
  right_inv := σ.left_inv

theorem comp_id {n : Nat} (σ : Perm n) : σ.comp (Perm.id n) = σ :=
  Perm.ext (fun _ => rfl)

theorem id_comp {n : Nat} (σ : Perm n) : (Perm.id n).comp σ = σ :=
  Perm.ext (fun _ => rfl)

theorem comp_assoc {n : Nat} (σ τ ρ : Perm n) :
    (σ.comp τ).comp ρ = σ.comp (τ.comp ρ) :=
  Perm.ext (fun _ => rfl)

theorem comp_inv {n : Nat} (σ : Perm n) : σ.comp σ.inv = Perm.id n :=
  Perm.ext (fun x => σ.right_inv x)

theorem inv_comp {n : Nat} (σ : Perm n) : σ.inv.comp σ = Perm.id n :=
  Perm.ext (fun x => σ.left_inv x)

theorem inv_inv {n : Nat} (σ : Perm n) : σ.inv.inv = σ :=
  Perm.ext (fun _ => rfl)

theorem injective {n : Nat} (σ : Perm n) {x y : Fin n} (h : σ.toFun x = σ.toFun y) : x = y := by
  have := congrArg σ.invFun h
  rw [σ.left_inv, σ.left_inv] at this
  exact this

theorem inv_injective {n : Nat} (σ : Perm n) {x y : Fin n}
    (h : σ.invFun x = σ.invFun y) : x = y :=
  σ.inv.injective h

theorem eq_inv_iff {n : Nat} (σ : Perm n) {x y : Fin n} :
    σ.toFun x = y ↔ x = σ.invFun y := by
  constructor
  · intro h
    rw [← h, σ.left_inv]
  · intro h
    rw [h, σ.right_inv]

/-- Transposition swapping `u` and `v` and fixing all other vertices. -/
def swapFun {n : Nat} (u v x : Fin n) : Fin n :=
  if x = u then v else if x = v then u else x

theorem swapFun_involutive {n : Nat} (u v x : Fin n) :
    swapFun u v (swapFun u v x) = x := by
  unfold swapFun
  by_cases h1 : x = u
  · subst h1
    by_cases h2 : v = x
    · subst h2; simp
    · simp [h2]
  · by_cases h2 : x = v
    · subst h2; simp [h1]
    · simp [h1, h2]

def swap {n : Nat} (u v : Fin n) : Perm n where
  toFun := swapFun u v
  invFun := swapFun u v
  left_inv := swapFun_involutive u v
  right_inv := swapFun_involutive u v

theorem swap_apply_left {n : Nat} (u v : Fin n) : (swap u v).toFun u = v := by
  simp [swap, swapFun]

theorem swap_apply_right {n : Nat} (u v : Fin n) : (swap u v).toFun v = u := by
  unfold swap swapFun
  simp only
  by_cases h : v = u
  · simp [h]
  · simp [h]

theorem swap_apply_of_ne {n : Nat} {u v x : Fin n} (h1 : x ≠ u) (h2 : x ≠ v) :
    (swap u v).toFun x = x := by
  simp [swap, swapFun, h1, h2]

theorem swap_self {n : Nat} (u : Fin n) : swap u u = Perm.id n := by
  apply Perm.ext
  intro x
  unfold swap swapFun Perm.id
  simp only
  by_cases h : x = u
  · subst h; simp
  · simp [h]

end Perm

/-- Finite sum over `Fin n`. -/
def finSum : {n : Nat} → (Fin n → Nat) → Nat
  | 0, _ => 0
  | n + 1, f => f (Fin.last n) + finSum (fun i : Fin n => f i.castSucc)

theorem finSum_congr {n : Nat} {f g : Fin n → Nat} (h : ∀ i, f i = g i) :
    finSum f = finSum g := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [finSum, h (Fin.last n)]
    congr 1
    exact ih (fun i => h i.castSucc)

theorem finSum_le_finSum {n : Nat} {f g : Fin n → Nat} (h : ∀ i, f i ≤ g i) :
    finSum f ≤ finSum g := by
  induction n with
  | zero => exact Nat.le_refl 0
  | succ n ih =>
    simp only [finSum]
    exact Nat.add_le_add (h (Fin.last n)) (ih (fun i => h i.castSucc))

/-- Pointwise update of a function on `Fin n`. -/
def fnUpdate {n : Nat} {α : Type} (f : Fin n → α) (i : Fin n) (val : α) (j : Fin n) : α :=
  if j = i then val else f j

theorem finSum_update {n : Nat} (f : Fin n → Nat) (i : Fin n) (val : Nat) :
    finSum (fnUpdate f i val) + f i = finSum f + val := by
  induction n with
  | zero => exact i.elim0
  | succ n ih =>
    simp only [finSum]
    by_cases hi : i = Fin.last n
    · subst hi
      have hlast : fnUpdate f (Fin.last n) val (Fin.last n) = val := by
        simp [fnUpdate]
      have hrest :
          finSum (fun j : Fin n => fnUpdate f (Fin.last n) val j.castSucc) =
          finSum (fun j : Fin n => f j.castSucc) := by
        apply finSum_congr
        intro j
        have hne : j.castSucc ≠ Fin.last n := by
          intro heq
          have hv := congrArg Fin.val heq
          simp only [Fin.val_castSucc, Fin.val_last] at hv
          exact Nat.ne_of_lt j.isLt hv
        simp [fnUpdate, hne]
      rw [hlast, hrest]
      omega
    · have hlt : i.val < n := by
        have := i.isLt
        have hne : i.val ≠ n := by
          intro hv
          apply hi
          exact Fin.ext hv
        omega
      let i' : Fin n := ⟨i.val, hlt⟩
      have hi_eq : i = i'.castSucc := Fin.ext rfl
      have hlast : fnUpdate f i val (Fin.last n) = f (Fin.last n) := by
        have hne : Fin.last n ≠ i := fun h => hi h.symm
        simp [fnUpdate, hne]
      have hrest :
          (fun j : Fin n => fnUpdate f i val j.castSucc) =
          fnUpdate (fun j : Fin n => f j.castSucc) i' val := by
        funext j
        unfold fnUpdate
        have hiff : j.castSucc = i ↔ j = i' := by
          rw [hi_eq]
          constructor
          · intro h
            have hv := congrArg Fin.val h
            exact Fin.ext hv
          · intro h; rw [h]
        by_cases hj : j = i'
        · subst hj
          simp [hi_eq]
        · have hj2 : j.castSucc ≠ i := fun h => hj (hiff.mp h)
          simp [hj, hj2]
      rw [hlast, hrest]
      have hih := ih (fun j : Fin n => f j.castSucc) i'
      have hfi : f i'.castSucc = f i := by rw [← hi_eq]
      rw [hfi] at hih
      omega

theorem finSum_swap {n : Nat} (f : Fin n → Nat) (u v : Fin n) :
    finSum (fun x => f ((Perm.swap u v).toFun x)) = finSum f := by
  by_cases huv : u = v
  · subst huv
    apply finSum_congr
    intro x
    rw [Perm.swap_self]
    rfl
  · have hEq :
        (fun x => f ((Perm.swap u v).toFun x)) =
        fnUpdate (fnUpdate f u (f v)) v (f u) := by
      funext x
      unfold fnUpdate
      by_cases hxv : x = v
      · subst hxv
        simp [Perm.swap_apply_right]
      · by_cases hxu : x = u
        · subst hxu
          simp [Perm.swap_apply_left, hxv]
        · simp [Perm.swap_apply_of_ne hxu hxv, hxu, hxv]
    rw [hEq]
    have h1 := finSum_update (fnUpdate f u (f v)) v (f u)
    have h2 := finSum_update f u (f v)
    have hv_val : fnUpdate f u (f v) v = f v := by
      have hvu : v ≠ u := fun h => huv h.symm
      simp [fnUpdate, hvu]
    rw [hv_val] at h1
    omega

/-- Restricting a permutation on `Fin (n + 1)` that fixes `Fin.last n` to `Fin n`. -/
def Perm.restrictLast {n : Nat} (ρ : Perm (n + 1)) (hfix : ρ.toFun (Fin.last n) = Fin.last n) :
    Perm n where
  toFun i :=
    ⟨(ρ.toFun i.castSucc).val, by
      have hlt := (ρ.toFun i.castSucc).isLt
      have hne : ρ.toFun i.castSucc ≠ Fin.last n := by
        intro heq
        rw [← hfix] at heq
        have hi := ρ.injective heq
        have hv := congrArg Fin.val hi
        simp only [Fin.val_castSucc, Fin.val_last] at hv
        exact Nat.ne_of_lt i.isLt hv
      have hvn : (ρ.toFun i.castSucc).val ≠ n := fun hv => hne (Fin.ext hv)
      omega⟩
  invFun i :=
    ⟨(ρ.invFun i.castSucc).val, by
      have hlt := (ρ.invFun i.castSucc).isLt
      have hfixInv : ρ.invFun (Fin.last n) = Fin.last n := by
        have := congrArg ρ.invFun hfix
        rw [ρ.left_inv] at this
        exact this.symm
      have hne : ρ.invFun i.castSucc ≠ Fin.last n := by
        intro heq
        rw [← hfixInv] at heq
        have hi := ρ.inv_injective heq
        have hv := congrArg Fin.val hi
        simp only [Fin.val_castSucc, Fin.val_last] at hv
        exact Nat.ne_of_lt i.isLt hv
      have hvn : (ρ.invFun i.castSucc).val ≠ n := fun hv => hne (Fin.ext hv)
      omega⟩
  left_inv i := by
    apply Fin.ext
    simp only
    have hlt : (ρ.toFun i.castSucc).val < n := by
      have hlt' := (ρ.toFun i.castSucc).isLt
      have hne : ρ.toFun i.castSucc ≠ Fin.last n := by
        intro heq
        rw [← hfix] at heq
        have hi := ρ.injective heq
        have hv := congrArg Fin.val hi
        simp only [Fin.val_castSucc, Fin.val_last] at hv
        exact Nat.ne_of_lt i.isLt hv
      have hvn : (ρ.toFun i.castSucc).val ≠ n := fun hv => hne (Fin.ext hv)
      omega
    have hcast :
        (⟨(ρ.toFun i.castSucc).val, hlt⟩ : Fin n).castSucc = ρ.toFun i.castSucc :=
      Fin.ext rfl
    change (ρ.invFun (⟨(ρ.toFun i.castSucc).val, hlt⟩ : Fin n).castSucc).val = i.val
    rw [hcast, ρ.left_inv]
    rfl
  right_inv i := by
    apply Fin.ext
    simp only
    have hlt : (ρ.invFun i.castSucc).val < n := by
      have hlt' := (ρ.invFun i.castSucc).isLt
      have hfixInv : ρ.invFun (Fin.last n) = Fin.last n := by
        have := congrArg ρ.invFun hfix
        rw [ρ.left_inv] at this
        exact this.symm
      have hne : ρ.invFun i.castSucc ≠ Fin.last n := by
        intro heq
        rw [← hfixInv] at heq
        have hi := ρ.inv_injective heq
        have hv := congrArg Fin.val hi
        simp only [Fin.val_castSucc, Fin.val_last] at hv
        exact Nat.ne_of_lt i.isLt hv
      have hvn : (ρ.invFun i.castSucc).val ≠ n := fun hv => hne (Fin.ext hv)
      omega
    have hcast :
        (⟨(ρ.invFun i.castSucc).val, hlt⟩ : Fin n).castSucc = ρ.invFun i.castSucc :=
      Fin.ext rfl
    change (ρ.toFun (⟨(ρ.invFun i.castSucc).val, hlt⟩ : Fin n).castSucc).val = i.val
    rw [hcast, ρ.right_inv]
    rfl

/-- Finite sum over `Fin n` is invariant under ANY permutation `σ : Perm n`. -/
theorem finSum_perm_invariant {n : Nat} (f : Fin n → Nat) (σ : Perm n) :
    finSum (fun x => f (σ.toFun x)) = finSum f := by
  induction n with
  | zero => rfl
  | succ n ih =>
    let k : Fin (n + 1) := σ.invFun (Fin.last n)
    let ρ : Perm (n + 1) := σ.comp (Perm.swap k (Fin.last n))
    have hfix : ρ.toFun (Fin.last n) = Fin.last n := by
      show σ.toFun ((Perm.swap k (Fin.last n)).toFun (Fin.last n)) = Fin.last n
      rw [Perm.swap_apply_right]
      exact σ.right_inv (Fin.last n)
    have hswap :
        finSum (fun x => f (ρ.toFun x)) = finSum (fun x => f (σ.toFun x)) := by
      exact finSum_swap (fun x => f (σ.toFun x)) k (Fin.last n)
    rw [← hswap]
    simp only [finSum, hfix]
    congr 1
    let ρ' : Perm n := ρ.restrictLast hfix
    have hstep :
        (fun i : Fin n => f (ρ.toFun i.castSucc)) =
        (fun i : Fin n => f (ρ'.toFun i).castSucc) := by
      funext i
      congr 1
    rw [hstep]
    exact ih (fun i : Fin n => f i.castSucc) ρ'

/-- Counting elements of `Fin n` satisfying a boolean predicate. -/
def finCount {n : Nat} (p : Fin n → Bool) : Nat :=
  finSum (fun x => if p x then 1 else 0)

theorem finCount_perm_invariant {n : Nat} (p : Fin n → Bool) (σ : Perm n) :
    finCount (fun x => p (σ.toFun x)) = finCount p :=
  finSum_perm_invariant (fun x => if p x then 1 else 0) σ


/-! ============================================================================
    SECTION 1: Canonical Selector & Isomorphism Soundness
    (src/canonicalization.jl, src/canonical_hash.jl)
    ============================================================================ -/

/--
  Colored directed multigraph on `n` vertices.
  Matches `ColoredMultigraph{D}` in `GraphCombinations.jl`:
  - `vcol v`: integer vertex color of `v`
  - `edge u v c`: multiplicity of edges `u -> v` of edge color `c`
  Undirected graphs satisfy `IsUndirected G`.
-/
structure ColoredMultigraph (n : Nat) where
  vcol : Fin n → Nat
  edge : Fin n → Fin n → Nat → Nat

namespace ColoredMultigraph

theorem ext {n : Nat} {G H : ColoredMultigraph n}
    (hv : ∀ v, G.vcol v = H.vcol v)
    (he : ∀ u v c, G.edge u v c = H.edge u v c) : G = H := by
  cases G
  cases H
  simp only [mk.injEq]
  exact ⟨funext hv, funext fun u => funext fun v => funext fun c => he u v c⟩

/-- Undirectedness: symmetric adjacency multiplicity for every edge color. -/
def IsUndirected {n : Nat} (G : ColoredMultigraph n) : Prop :=
  ∀ u v c, G.edge u v c = G.edge v u c

/-- Uniform edge color (all edges carry color `1`, matching `_uniform_edge_colors`). -/
def IsUniformEdge {n : Nat} (G : ColoredMultigraph n) : Prop :=
  ∀ u v c, c ≠ 1 → G.edge u v c = 0

/-- Simple graph (unit multiplicity on every edge entry). -/
def IsSimple {n : Nat} (G : ColoredMultigraph n) : Prop :=
  ∀ u v c, G.edge u v c ≤ 1

/-- Simple uniform-edge-color graph (exact precondition for twins, 2-core, singleton strip). -/
def IsSimpleUniform {n : Nat} (G : ColoredMultigraph n) : Prop :=
  IsUniformEdge G ∧ IsSimple G

/-- Loop-free graph. -/
def NoLoops {n : Nat} (G : ColoredMultigraph n) : Prop :=
  ∀ v c, G.edge v v c = 0

/--
  Vertex relabeling matching `relabel(g, p)` in `src/colored_graph.jl`:
  old vertex `σ.toFun i` is placed at new position `i`.
-/
def relabel {n : Nat} (G : ColoredMultigraph n) (σ : Perm n) : ColoredMultigraph n where
  vcol i := G.vcol (σ.toFun i)
  edge i j c := G.edge (σ.toFun i) (σ.toFun j) c

theorem relabel_id {n : Nat} (G : ColoredMultigraph n) :
    relabel G (Perm.id n) = G :=
  ColoredMultigraph.ext (fun _ => rfl) (fun _ _ _ => rfl)

theorem relabel_comp {n : Nat} (G : ColoredMultigraph n) (σ τ : Perm n) :
    relabel (relabel G σ) τ = relabel G (σ.comp τ) :=
  ColoredMultigraph.ext (fun _ => rfl) (fun _ _ _ => rfl)

theorem relabel_inv_cancel {n : Nat} (G : ColoredMultigraph n) (σ : Perm n) :
    relabel (relabel G σ) σ.inv = G := by
  rw [relabel_comp, Perm.comp_inv, relabel_id]

theorem relabel_preserves_undirected {n : Nat} {G : ColoredMultigraph n}
    (hU : IsUndirected G) (σ : Perm n) : IsUndirected (relabel G σ) :=
  fun u v c => hU (σ.toFun u) (σ.toFun v) c

theorem relabel_preserves_simpleUniform {n : Nat} {G : ColoredMultigraph n}
    (hSU : IsSimpleUniform G) (σ : Perm n) : IsSimpleUniform (relabel G σ) :=
  ⟨fun u v c hc => hSU.1 (σ.toFun u) (σ.toFun v) c hc,
   fun u v c => hSU.2 (σ.toFun u) (σ.toFun v) c⟩

/-- `σ` is an isomorphism from `G` to `H` (`relabel(G, σ) = H`). -/
def IsIso {n : Nat} (G H : ColoredMultigraph n) (σ : Perm n) : Prop :=
  relabel G σ = H

theorem isIso_iff_pointwise {n : Nat} {G H : ColoredMultigraph n} {σ : Perm n} :
    IsIso G H σ ↔
      (∀ i, G.vcol (σ.toFun i) = H.vcol i) ∧
      (∀ i j c, G.edge (σ.toFun i) (σ.toFun j) c = H.edge i j c) := by
  constructor
  · intro h
    subst h
    exact ⟨fun _ => rfl, fun _ _ _ => rfl⟩
  · rintro ⟨hv, he⟩
    exact ColoredMultigraph.ext hv he

theorem isIso_iff_forward {n : Nat} {G H : ColoredMultigraph n} {σ : Perm n} :
    IsIso G H σ ↔
      (∀ u, H.vcol (σ.invFun u) = G.vcol u) ∧
      (∀ u v c, H.edge (σ.invFun u) (σ.invFun v) c = G.edge u v c) := by
  rw [isIso_iff_pointwise]
  constructor
  · rintro ⟨hv, he⟩
    exact ⟨fun u => by rw [← hv (σ.invFun u), σ.right_inv],
           fun u v c => by rw [← he (σ.invFun u) (σ.invFun v) c, σ.right_inv, σ.right_inv]⟩
  · rintro ⟨hv, he⟩
    exact ⟨fun i => by rw [← hv (σ.toFun i), σ.left_inv],
           fun i j c => by rw [← he (σ.toFun i) (σ.toFun j) c, σ.left_inv, σ.left_inv]⟩

/-- Graph isomorphism relation. -/
def Isomorphic {n : Nat} (G H : ColoredMultigraph n) : Prop :=
  ∃ σ : Perm n, IsIso G H σ

theorem Isomorphic.refl {n : Nat} (G : ColoredMultigraph n) : Isomorphic G G :=
  ⟨Perm.id n, relabel_id G⟩

theorem Isomorphic.symm {n : Nat} {G H : ColoredMultigraph n} (h : Isomorphic G H) :
    Isomorphic H G := by
  rcases h with ⟨σ, hσ⟩
  refine ⟨σ.inv, ?_⟩
  unfold IsIso at *
  rw [← hσ, relabel_inv_cancel]

theorem Isomorphic.trans {n : Nat} {G H K : ColoredMultigraph n}
    (h1 : Isomorphic G H) (h2 : Isomorphic H K) : Isomorphic G K := by
  rcases h1 with ⟨σ, hσ⟩
  rcases h2 with ⟨τ, hτ⟩
  refine ⟨σ.comp τ, ?_⟩
  unfold IsIso at *
  rw [← relabel_comp, hσ, hτ]

/-- Canonical form produced by a canonicalizer `canon`. -/
def canonicalForm {n : Nat} (canon : ColoredMultigraph n → Perm n)
    (G : ColoredMultigraph n) : ColoredMultigraph n :=
  relabel G (canon G)

/-- Equivariance contract for a canonicalizer. -/
def IsEquivariantCanon {n : Nat} (canon : ColoredMultigraph n → Perm n) : Prop :=
  ∀ (G : ColoredMultigraph n) (σ : Perm n),
    relabel (relabel G σ) (canon (relabel G σ)) = relabel G (canon G)

/-- Complete isomorphism decision theorem: `G ≅ H ↔ canonical_form(G) = canonical_form(H)`. -/
theorem canonicalForm_eq_iff_isomorphic {n : Nat}
    {canon : ColoredMultigraph n → Perm n} (hEq : IsEquivariantCanon canon)
    (G H : ColoredMultigraph n) :
    Isomorphic G H ↔ canonicalForm canon G = canonicalForm canon H := by
  constructor
  · rintro ⟨σ, hσ⟩
    unfold canonicalForm
    rw [← hσ]
    exact (hEq G σ).symm
  · intro hcf
    refine ⟨(canon G).comp (canon H).inv, ?_⟩
    unfold IsIso
    rw [← relabel_comp]
    change relabel (canonicalForm canon G) (canon H).inv = H
    rw [hcf]
    exact relabel_inv_cancel H (canon H)

/-- Explicit isomorphism witness construction (matches `phi[u] = cperm_h[rank_g[u]]` in `canonical_hash.jl`). -/
theorem canonical_iso_witness {n : Nat}
    {canon : ColoredMultigraph n → Perm n} {G H : ColoredMultigraph n}
    (hcf : canonicalForm canon G = canonicalForm canon H) :
    IsIso G H ((canon G).comp (canon H).inv) := by
  unfold IsIso
  rw [← relabel_comp]
  change relabel (canonicalForm canon G) (canon H).inv = H
  rw [hcf]
  exact relabel_inv_cancel H (canon H)

/-- Idempotence of canonicalization: `canonical_form(canonical_form(G)) = canonical_form(G)`. -/
theorem canonicalForm_idempotent {n : Nat}
    {canon : ColoredMultigraph n → Perm n} (hEq : IsEquivariantCanon canon)
    (G : ColoredMultigraph n) :
    canonicalForm canon (canonicalForm canon G) = canonicalForm canon G :=
  hEq G (canon G)

/-- `canonical_hash128!` invariance: any deterministic function of `canonicalForm` is iso-invariant. -/
theorem canonicalHash_invariant {n : Nat} {α : Type}
    {canon : ColoredMultigraph n → Perm n} (hEq : IsEquivariantCanon canon)
    (h_fn : ColoredMultigraph n → α) {G H : ColoredMultigraph n}
    (hIso : Isomorphic G H) :
    h_fn (canonicalForm canon G) = h_fn (canonicalForm canon H) := by
  rw [(canonicalForm_eq_iff_isomorphic hEq G H).mp hIso]

/-- Automorphism group of `G`: permutations `α` with `relabel G α = G`. -/
structure Aut {n : Nat} (G : ColoredMultigraph n) where
  perm : Perm n
  isAut : relabel G perm = G

namespace Aut

theorem ext {n : Nat} {G : ColoredMultigraph n} {α β : Aut G}
    (h : α.perm = β.perm) : α = β := by
  cases α; cases β; simp only [mk.injEq]; exact h

def id {n : Nat} (G : ColoredMultigraph n) : Aut G where
  perm := Perm.id n
  isAut := relabel_id G

def comp {n : Nat} {G : ColoredMultigraph n} (α β : Aut G) : Aut G where
  perm := α.perm.comp β.perm
  isAut := by rw [← relabel_comp, α.isAut, β.isAut]

def inv {n : Nat} {G : ColoredMultigraph n} (α : Aut G) : Aut G where
  perm := α.perm.inv
  isAut := by
    have h := congrArg (fun X => relabel X α.perm.inv) α.isAut
    rw [relabel_inv_cancel] at h
    exact h.symm

theorem comp_id {n : Nat} {G : ColoredMultigraph n} (α : Aut G) :
    α.comp (Aut.id G) = α := Aut.ext (Perm.comp_id α.perm)

theorem id_comp {n : Nat} {G : ColoredMultigraph n} (α : Aut G) :
    (Aut.id G).comp α = α := Aut.ext (Perm.id_comp α.perm)

theorem comp_assoc {n : Nat} {G : ColoredMultigraph n} (α β γ : Aut G) :
    (α.comp β).comp γ = α.comp (β.comp γ) := Aut.ext (Perm.comp_assoc _ _ _)

theorem comp_inv {n : Nat} {G : ColoredMultigraph n} (α : Aut G) :
    α.comp α.inv = Aut.id G := Aut.ext (Perm.comp_inv α.perm)

theorem inv_comp {n : Nat} {G : ColoredMultigraph n} (α : Aut G) :
    α.inv.comp α = Aut.id G := Aut.ext (Perm.inv_comp α.perm)

end Aut

/-- Explicit group isomorphism (bijection preserving composition) between `Aut G` and `Aut H`. -/
structure GroupEquiv (A B : Type) (mulA : A → A → A) (mulB : B → B → B) where
  toFun : A → B
  invFun : B → A
  left_inv : ∀ a, invFun (toFun a) = a
  right_inv : ∀ b, toFun (invFun b) = b
  map_mul : ∀ a₁ a₂, toFun (mulA a₁ a₂) = mulB (toFun a₁) (toFun a₂)

/-- An isomorphism `relabel G σ = H` induces a group isomorphism `Aut G ≃ Aut H` by conjugation. -/
def autEquivOfIso {n : Nat} {G H : ColoredMultigraph n} {σ : Perm n}
    (hσ : IsIso G H σ) :
    GroupEquiv (Aut G) (Aut H) Aut.comp Aut.comp where
  toFun α :=
    { perm := (σ.inv.comp α.perm).comp σ
      isAut := by
        unfold IsIso at hσ
        rw [← hσ, ← relabel_comp, ← relabel_comp, relabel_inv_cancel, α.isAut] }
  invFun β :=
    { perm := (σ.comp β.perm).comp σ.inv
      isAut := by
        unfold IsIso at hσ
        rw [← relabel_comp, ← relabel_comp, hσ, β.isAut, ← hσ, relabel_inv_cancel] }
  left_inv α := by
    apply Aut.ext
    apply Perm.ext
    intro x
    simp [Perm.comp, Perm.inv, σ.right_inv]
  right_inv β := by
    apply Aut.ext
    apply Perm.ext
    intro x
    simp [Perm.comp, Perm.inv, σ.left_inv]
  map_mul α₁ α₂ := by
    apply Aut.ext
    apply Perm.ext
    intro x
    simp [Aut.comp, Perm.comp, Perm.inv, σ.right_inv]

theorem aut_equiv_exists_of_isomorphic {n : Nat} {G H : ColoredMultigraph n}
    (h : Isomorphic G H) :
    Nonempty (GroupEquiv (Aut G) (Aut H) Aut.comp Aut.comp) := by
  rcases h with ⟨σ, hσ⟩
  exact ⟨autEquivOfIso hσ⟩


/-! ============================================================================
    SECTION 2: 1-WL Color Refinement & Root Singleton Stripping
    (src/directed_queue_refinement.jl, src/canonicalization.jl)
    ============================================================================ -/

abbrev Coloring (n : Nat) := Fin n → Nat

/-- Pulling back a coloring along `σ : Perm n` (matching `relabel G σ`). -/
def relabelColor {n : Nat} (c : Coloring n) (σ : Perm n) : Coloring n :=
  fun v => c (σ.toFun v)

/-- Total outgoing edge multiplicity from `v` to vertices of color `targetColor` on edge color `ec`. -/
def outColorWeight {n : Nat} (G : ColoredMultigraph n) (c : Coloring n)
    (v : Fin n) (targetColor ec : Nat) : Nat :=
  finSum (fun w => if c w == targetColor then G.edge v w ec else 0)

/-- Total incoming edge multiplicity into `v` from vertices of color `targetColor` on edge color `ec`. -/
def inColorWeight {n : Nat} (G : ColoredMultigraph n) (c : Coloring n)
    (v : Fin n) (targetColor ec : Nat) : Nat :=
  finSum (fun w => if c w == targetColor then G.edge w v ec else 0)

/-- Exact 1-WL neighborhood signature of vertex `v` under coloring `c`. -/
structure WLSignature where
  curColor : Nat
  origColor : Nat
  selfLoop : Nat → Nat
  nbrWeights : Nat → Nat → Nat × Nat

def wlSignature {n : Nat} (G : ColoredMultigraph n) (c : Coloring n) (v : Fin n) : WLSignature where
  curColor := c v
  origColor := G.vcol v
  selfLoop ec := G.edge v v ec
  nbrWeights tc ec := (outColorWeight G c v tc ec, inColorWeight G c v tc ec)

theorem outColorWeight_equivariant {n : Nat} (G : ColoredMultigraph n) (c : Coloring n)
    (σ : Perm n) (v : Fin n) (tc ec : Nat) :
    outColorWeight (relabel G σ) (relabelColor c σ) v tc ec =
    outColorWeight G c (σ.toFun v) tc ec := by
  unfold outColorWeight relabel relabelColor
  exact finSum_perm_invariant (fun w => if c w == tc then G.edge (σ.toFun v) w ec else 0) σ

theorem inColorWeight_equivariant {n : Nat} (G : ColoredMultigraph n) (c : Coloring n)
    (σ : Perm n) (v : Fin n) (tc ec : Nat) :
    inColorWeight (relabel G σ) (relabelColor c σ) v tc ec =
    inColorWeight G c (σ.toFun v) tc ec := by
  unfold inColorWeight relabel relabelColor
  exact finSum_perm_invariant (fun w => if c w == tc then G.edge w (σ.toFun v) ec else 0) σ

/-- 1-WL signature equivariance under arbitrary vertex relabeling. -/
theorem wlSignature_equivariant {n : Nat} (G : ColoredMultigraph n) (c : Coloring n)
    (σ : Perm n) (v : Fin n) :
    wlSignature (relabel G σ) (relabelColor c σ) v = wlSignature G c (σ.toFun v) := by
  unfold wlSignature
  congr 1
  funext tc ec
  rw [outColorWeight_equivariant, inColorWeight_equivariant]

/-- One deterministic 1-WL refinement step parameterized by any signature encoder. -/
def wlStep (encode : WLSignature → Nat) {n : Nat}
    (G : ColoredMultigraph n) (c : Coloring n) : Coloring n :=
  fun v => encode (wlSignature G c v)

theorem wlStep_equivariant (encode : WLSignature → Nat) {n : Nat}
    (G : ColoredMultigraph n) (c : Coloring n) (σ : Perm n) :
    wlStep encode (relabel G σ) (relabelColor c σ) = relabelColor (wlStep encode G c) σ := by
  funext v
  show encode (wlSignature (relabel G σ) (relabelColor c σ) v) = encode (wlSignature G c (σ.toFun v))
  rw [wlSignature_equivariant]

/-- `k`-round iterated 1-WL refinement starting from `G.vcol`. -/
def wlIter (encode : WLSignature → Nat) : Nat → {n : Nat} → ColoredMultigraph n → Coloring n
  | 0, _, G => G.vcol
  | k + 1, _, G => wlStep encode G (wlIter encode k G)

/-- Equivariance of `k`-round 1-WL refinement under isomorphism. -/
theorem wlIter_equivariant (encode : WLSignature → Nat) (k : Nat) {n : Nat}
    (G : ColoredMultigraph n) (σ : Perm n) :
    wlIter encode k (relabel G σ) = relabelColor (wlIter encode k G) σ := by
  induction k with
  | zero =>
    funext v; rfl
  | succ k ih =>
    simp only [wlIter]
    rw [ih, wlStep_equivariant]

/-- Every automorphism preserves every `k`-round 1-WL vertex color. -/
theorem aut_preserves_wlIter (encode : WLSignature → Nat) (k : Nat) {n : Nat}
    {G : ColoredMultigraph n} (α : Aut G) (v : Fin n) :
    wlIter encode k G (α.perm.toFun v) = wlIter encode k G v := by
  have h := congrFun (wlIter_equivariant encode k G α.perm) v
  rw [α.isAut] at h
  exact h.symm

/-- A vertex `v` is a singleton cell of coloring `c` iff no other vertex shares `c v`. -/
def IsSingleton {n : Nat} (c : Coloring n) (v : Fin n) : Prop :=
  ∀ u : Fin n, c u = c v → u = v

/-- An `Aut G`-invariant coloring has identical colors along every automorphism. -/
def IsAutInvariantColoring {n : Nat} (G : ColoredMultigraph n) (c : Coloring n) : Prop :=
  ∀ (α : Aut G) (v : Fin n), c (α.perm.toFun v) = c v

/-- Every singleton cell of an `Aut G`-invariant coloring is fixed by every automorphism! -/
theorem aut_fixes_singleton {n : Nat} {G : ColoredMultigraph n} {c : Coloring n}
    (hInv : IsAutInvariantColoring G c) (α : Aut G) {v : Fin n}
    (hSing : IsSingleton c v) : α.perm.toFun v = v :=
  hSing (α.perm.toFun v) (hInv α v)

/-- Corollary: every 1-WL singleton is fixed by every automorphism. -/
theorem aut_fixes_wl_singleton (encode : WLSignature → Nat) (k : Nat) {n : Nat}
    {G : ColoredMultigraph n} (α : Aut G) {v : Fin n}
    (hSing : IsSingleton (wlIter encode k G) v) : α.perm.toFun v = v :=
  aut_fixes_singleton (aut_preserves_wlIter encode k) α hSing

/-- Corollary: if 1-WL produces a discrete partition (`n_R = 0`), `Aut(G)` is trivial. -/
theorem wl_discrete_trivial_aut (encode : WLSignature → Nat) (k : Nat) {n : Nat}
    {G : ColoredMultigraph n}
    (hDisc : ∀ v, IsSingleton (wlIter encode k G) v)
    (α : Aut G) : α = Aut.id G := by
  apply Aut.ext
  apply Perm.ext
  intro v
  exact aut_fixes_wl_singleton encode k α (hDisc v)

/-! --- Singleton-Stripping Soundness --- -/

/-- A subset `S : Fin n → Bool` is a valid stripped singleton set for `(G, c)` if every
    `s` with `S s = true` is a singleton of an `Aut G`-invariant coloring `c`. -/
structure StrippedSingletons {n : Nat} (G : ColoredMultigraph n) where
  col : Coloring n
  col_inv : IsAutInvariantColoring G col
  inS : Fin n → Bool
  all_sing : ∀ s, inS s = true → IsSingleton col s

/-- Non-singleton subtype `R = V \ S`. -/
abbrev NonSing {n : Nat} {G : ColoredMultigraph n} (st : StrippedSingletons G) :=
  { u : Fin n // st.inS u = false }

/-- Automorphisms of the reduced graph on `R` where each `u ∈ R`'s vertex color explicitly
    records `(G.vcol u, adjacency to every s ∈ S)`. -/
structure ReducedAut {n : Nat} {G : ColoredMultigraph n} (st : StrippedSingletons G) where
  toFun : NonSing st → NonSing st
  invFun : NonSing st → NonSing st
  left_inv : ∀ u, invFun (toFun u) = u
  right_inv : ∀ u, toFun (invFun u) = u
  pres_vcol : ∀ u : NonSing st, G.vcol (toFun u).val = G.vcol u.val
  pres_sing_out : ∀ (u : NonSing st) (s : Fin n) (ec : Nat),
    st.inS s = true → G.edge (toFun u).val s ec = G.edge u.val s ec
  pres_sing_in : ∀ (u : NonSing st) (s : Fin n) (ec : Nat),
    st.inS s = true → G.edge s (toFun u).val ec = G.edge s u.val ec
  pres_edge : ∀ (u v : NonSing st) (ec : Nat),
    G.edge (toFun u).val (toFun v).val ec = G.edge u.val v.val ec

namespace ReducedAut

theorem ext {n : Nat} {G : ColoredMultigraph n} {st : StrippedSingletons G}
    {α β : ReducedAut st} (h : ∀ u, α.toFun u = β.toFun u) : α = β := by
  have h1 : α.toFun = β.toFun := funext h
  have h2 : α.invFun = β.invFun := by
    funext y
    have hβ : β.toFun (α.invFun y) = y := by
      rw [← h (α.invFun y)]
      exact α.right_inv y
    have := congrArg β.invFun hβ
    rw [β.left_inv] at this
    exact this
  cases α; cases β
  simp only [mk.injEq]
  exact ⟨h1, h2⟩

def comp {n : Nat} {G : ColoredMultigraph n} {st : StrippedSingletons G}
    (α β : ReducedAut st) : ReducedAut st where
  toFun u := α.toFun (β.toFun u)
  invFun u := β.invFun (α.invFun u)
  left_inv u := by rw [α.left_inv, β.left_inv]
  right_inv u := by rw [β.right_inv, α.right_inv]
  pres_vcol u := by rw [α.pres_vcol, β.pres_vcol]
  pres_sing_out u s ec hs := by rw [α.pres_sing_out _ s ec hs, β.pres_sing_out _ s ec hs]
  pres_sing_in u s ec hs := by rw [α.pres_sing_in _ s ec hs, β.pres_sing_in _ s ec hs]
  pres_edge u v ec := by rw [α.pres_edge, β.pres_edge]

end ReducedAut

theorem aut_fixes_S {n : Nat} {G : ColoredMultigraph n} (st : StrippedSingletons G)
    (α : Aut G) {s : Fin n} (hs : st.inS s = true) : α.perm.toFun s = s :=
  aut_fixes_singleton st.col_inv α (st.all_sing s hs)

theorem aut_preserves_nonSing {n : Nat} {G : ColoredMultigraph n} (st : StrippedSingletons G)
    (α : Aut G) {u : Fin n} (hu : st.inS u = false) : st.inS (α.perm.toFun u) = false := by
  cases h : st.inS (α.perm.toFun u) with
  | false => rfl
  | true =>
    have hfix := aut_fixes_S st α h
    have heq : α.perm.toFun u = u := α.perm.injective hfix
    rw [heq] at h
    rw [hu] at h
    cases h

theorem aut_inv_preserves_nonSing {n : Nat} {G : ColoredMultigraph n} (st : StrippedSingletons G)
    (α : Aut G) {u : Fin n} (hu : st.inS u = false) : st.inS (α.perm.invFun u) = false :=
  aut_preserves_nonSing st α.inv hu

/--
  Singleton-Stripping Soundness Theorem (explicit adjacency encoding):
  Restricting `Aut(G)` to `R = V \ S` and extending `Aut(G_red)` by the identity on `S`
  yields an exact group isomorphism `Aut(G) ≃ Aut(G_red)`.
-/
def singletonStripAutEquiv {n : Nat} {G : ColoredMultigraph n} (st : StrippedSingletons G) :
    GroupEquiv (Aut G) (ReducedAut st) Aut.comp ReducedAut.comp where
  toFun α :=
    { toFun u := ⟨α.perm.toFun u.val, aut_preserves_nonSing st α u.property⟩
      invFun u := ⟨α.perm.invFun u.val, aut_inv_preserves_nonSing st α u.property⟩
      left_inv u := Subtype.ext (α.perm.left_inv u.val)
      right_inv u := Subtype.ext (α.perm.right_inv u.val)
      pres_vcol u := by
        have h := (isIso_iff_pointwise.mp α.isAut).1 u.val
        exact h
      pres_sing_out u s ec hs := by
        have h := (isIso_iff_pointwise.mp α.isAut).2 u.val s ec
        rw [aut_fixes_S st α hs] at h
        exact h
      pres_sing_in u s ec hs := by
        have h := (isIso_iff_pointwise.mp α.isAut).2 s u.val ec
        rw [aut_fixes_S st α hs] at h
        exact h
      pres_edge u v ec := (isIso_iff_pointwise.mp α.isAut).2 u.val v.val ec }
  invFun β :=
    let extTo : Fin n → Fin n := fun x =>
      if h : st.inS x = false then (β.toFun ⟨x, h⟩).val else x
    let extInv : Fin n → Fin n := fun x =>
      if h : st.inS x = false then (β.invFun ⟨x, h⟩).val else x
    have hLeft : ∀ x, extInv (extTo x) = x := by
      intro x
      dsimp only [extTo, extInv]
      by_cases hx : st.inS x = false
      · have hmem : st.inS (β.toFun ⟨x, hx⟩).val = false := (β.toFun ⟨x, hx⟩).property
        simp only [hx, hmem, ↓reduceDIte]
        exact congrArg Subtype.val (β.left_inv ⟨x, hx⟩)
      · simp [hx]
    have hRight : ∀ x, extTo (extInv x) = x := by
      intro x
      dsimp only [extTo, extInv]
      by_cases hx : st.inS x = false
      · have hmem : st.inS (β.invFun ⟨x, hx⟩).val = false := (β.invFun ⟨x, hx⟩).property
        simp only [hx, hmem, ↓reduceDIte]
        exact congrArg Subtype.val (β.right_inv ⟨x, hx⟩)
      · simp [hx]
    let p : Perm n := ⟨extTo, extInv, hLeft, hRight⟩
    { perm := p
      isAut := by
        apply ColoredMultigraph.ext
        · intro x
          show G.vcol (extTo x) = G.vcol x
          dsimp only [extTo]
          by_cases hx : st.inS x = false
          · simp only [hx, ↓reduceDIte]
            exact β.pres_vcol ⟨x, hx⟩
          · simp [hx]
        · intro x y ec
          show G.edge (extTo x) (extTo y) ec = G.edge x y ec
          dsimp only [extTo]
          by_cases hx : st.inS x = false
          · by_cases hy : st.inS y = false
            · simp only [hx, hy, ↓reduceDIte]
              exact β.pres_edge ⟨x, hx⟩ ⟨y, hy⟩ ec
            · have hyT : st.inS y = true := by
                cases h : st.inS y with
                | true => rfl
                | false => exact absurd h hy
              simp only [hx, hy, Bool.true_eq_false, ↓reduceDIte]
              exact β.pres_sing_out ⟨x, hx⟩ y ec hyT
          · by_cases hy : st.inS y = false
            · have hxT : st.inS x = true := by
                cases h : st.inS x with
                | true => rfl
                | false => exact absurd h hx
              simp only [hx, hy, Bool.true_eq_false, ↓reduceDIte]
              exact β.pres_sing_in ⟨y, hy⟩ x ec hxT
            · simp [hx, hy] }
  left_inv α := by
    apply Aut.ext
    apply Perm.ext
    intro x
    show (if h : st.inS x = false then α.perm.toFun x else x) = α.perm.toFun x
    by_cases hx : st.inS x = false
    · simp [hx]
    · have hxT : st.inS x = true := by
        cases h : st.inS x with
        | true => rfl
        | false => exact absurd h hx
      simp only [hx, Bool.true_eq_false, ↓reduceDIte]
      exact (aut_fixes_S st α hxT).symm
  right_inv β := by
    apply ReducedAut.ext
    intro u
    apply Subtype.ext
    show (if h : st.inS u.val = false then (β.toFun ⟨u.val, h⟩).val else u.val) = (β.toFun u).val
    simp [u.property]
  map_mul α₁ α₂ := by
    apply ReducedAut.ext
    intro u
    rfl

/--
  Equitable-Partition Singleton-Stripping Bridge (matches `_strip_extract_subgraph!` in
  `src/canonicalization.jl`, which sets `r_colors[ri] = vstart[v]` without re-encoding `S`):
  If `st.col` refines `G.vcol` and is equitable with respect to every singleton `s ∈ S`,
  then ANY color-preserving automorphism of the induced subgraph `G[R]` (with colors `st.col`)
  automatically preserves all edges to and from `S`, hence lifts uniquely to `Aut(G)`.
-/
def IsSingletonEquitable {n : Nat} {G : ColoredMultigraph n} (st : StrippedSingletons G) : Prop :=
  (∀ u v, st.col u = st.col v → G.vcol u = G.vcol v) ∧
  (∀ u v s ec, st.inS s = true → st.col u = st.col v →
    G.edge u s ec = G.edge v s ec ∧ G.edge s u ec = G.edge s v ec)

theorem equitable_color_aut_lifts_to_reducedAut {n : Nat} {G : ColoredMultigraph n}
    (st : StrippedSingletons G) (hEq : IsSingletonEquitable st)
    (f g : NonSing st → NonSing st)
    (hl : ∀ u, g (f u) = u) (hr : ∀ u, f (g u) = u)
    (hCol : ∀ u, st.col (f u).val = st.col u.val)
    (hEdge : ∀ u v ec, G.edge (f u).val (f v).val ec = G.edge u.val v.val ec) :
    ∃ β : ReducedAut st, β.toFun = f := by
  refine ⟨{
    toFun := f
    invFun := g
    left_inv := hl
    right_inv := hr
    pres_vcol := fun u => hEq.1 _ _ (hCol u)
    pres_sing_out := fun u s ec hs => (hEq.2 _ _ s ec hs (hCol u)).1
    pres_sing_in := fun u s ec hs => (hEq.2 _ _ s ec hs (hCol u)).2
    pres_edge := hEdge
  }, rfl⟩


/-! ============================================================================
    SECTION 3: 2-Core Degree-1 Tree Appendage Peeling
    (src/canonical_structural.jl)
    ============================================================================ -/

/-- Out-degree of vertex `v` in a uniform-edge-color graph (equals undirected degree when symmetric). -/
def vertexDegree {n : Nat} (G : ColoredMultigraph n) (v : Fin n) : Nat :=
  finSum (fun w => G.edge v w 1)

/-- Vertex degree is an isomorphism invariant. -/
theorem vertexDegree_iso_invariant {n : Nat} {G H : ColoredMultigraph n} {σ : Perm n}
    (hσ : IsIso G H σ) (v : Fin n) :
    vertexDegree H v = vertexDegree G (σ.toFun v) := by
  unfold IsIso at hσ
  rw [← hσ]
  unfold vertexDegree relabel
  exact finSum_perm_invariant (fun w => G.edge (σ.toFun v) w 1) σ

/-- Forward version: `deg_H (σ⁻¹ u) = deg_G u`. -/
theorem vertexDegree_iso_forward {n : Nat} {G H : ColoredMultigraph n} {σ : Perm n}
    (hσ : IsIso G H σ) (u : Fin n) :
    vertexDegree H (σ.invFun u) = vertexDegree G u := by
  rw [vertexDegree_iso_invariant hσ, σ.right_inv]

/-- Being a degree-1 vertex is an isomorphism invariant. -/
theorem deg1_iso_invariant {n : Nat} {G H : ColoredMultigraph n} {σ : Perm n}
    (hσ : IsIso G H σ) (v : Fin n) :
    vertexDegree H v = 1 ↔ vertexDegree G (σ.toFun v) = 1 := by
  rw [vertexDegree_iso_invariant hσ]

/-- Active degree of vertex `v` restricted to an active-vertex mask `A : Fin n → Bool`. -/
def activeDegree {n : Nat} (G : ColoredMultigraph n) (A : Fin n → Bool) (v : Fin n) : Nat :=
  if A v then finSum (fun w => if A w then G.edge v w 1 else 0) else 0

theorem activeDegree_equivariant {n : Nat} (G : ColoredMultigraph n) (A : Fin n → Bool)
    (σ : Perm n) (v : Fin n) :
    activeDegree (relabel G σ) (fun x => A (σ.toFun x)) v =
    activeDegree G A (σ.toFun v) := by
  unfold activeDegree relabel
  by_cases hA : A (σ.toFun v) = true
  · simp only [hA, ↓reduceIte]
    exact finSum_perm_invariant (fun w => if A w then G.edge (σ.toFun v) w 1 else 0) σ
  · simp [hA]

/-- One round of degree-1 leaf peeling: remove all active vertices of active degree `1`. -/
def peelMaskStep {n : Nat} (G : ColoredMultigraph n) (A : Fin n → Bool) : Fin n → Bool :=
  fun v => A v && !(activeDegree G A v == 1)

theorem peelMaskStep_equivariant {n : Nat} (G : ColoredMultigraph n) (A : Fin n → Bool)
    (σ : Perm n) :
    peelMaskStep (relabel G σ) (fun x => A (σ.toFun x)) =
    fun x => peelMaskStep G A (σ.toFun x) := by
  funext v
  unfold peelMaskStep
  rw [activeDegree_equivariant]

/-- `k` rounds of iterative degree-1 peeling (for `k = n`, reaches the exact 2-core). -/
def peelMaskIter {n : Nat} (G : ColoredMultigraph n) : Nat → (Fin n → Bool)
  | 0 => fun _ => true
  | k + 1 => peelMaskStep G (peelMaskIter G k)

theorem peelMaskIter_equivariant {n : Nat} (G : ColoredMultigraph n) (k : Nat) (σ : Perm n) :
    peelMaskIter (relabel G σ) k = fun x => peelMaskIter G k (σ.toFun x) := by
  induction k with
  | zero => funext _; rfl
  | succ k ih =>
    simp only [peelMaskIter]
    rw [ih, peelMaskStep_equivariant]

/-- Induced graph after `k` rounds of degree-1 peeling (retaining active-to-active edges). -/
def peelGraph {n : Nat} (G : ColoredMultigraph n) (k : Nat) : ColoredMultigraph n where
  vcol v := if peelMaskIter G k v then G.vcol v else 0
  edge u v c := if peelMaskIter G k u && peelMaskIter G k v then G.edge u v c else 0

/-- Peeling degree-1 vertices commutes strictly with relabeling. -/
theorem peelGraph_relabel {n : Nat} (G : ColoredMultigraph n) (k : Nat) (σ : Perm n) :
    peelGraph (relabel G σ) k = relabel (peelGraph G k) σ := by
  apply ColoredMultigraph.ext
  · intro v
    show (if peelMaskIter (relabel G σ) k v then (relabel G σ).vcol v else 0) =
         (if peelMaskIter G k (σ.toFun v) then G.vcol (σ.toFun v) else 0)
    rw [peelMaskIter_equivariant]
    rfl
  · intro u v c
    show (if peelMaskIter (relabel G σ) k u && peelMaskIter (relabel G σ) k v
          then (relabel G σ).edge u v c else 0) =
         (if peelMaskIter G k (σ.toFun u) && peelMaskIter G k (σ.toFun v)
          then G.edge (σ.toFun u) (σ.toFun v) c else 0)
    rw [peelMaskIter_equivariant]
    rfl

/-- Peeling degree-1 vertices preserves graph isomorphism (`Iso(G, H) → Iso(peel G, peel H)`). -/
theorem peelGraph_iso_preserved {n : Nat} {G H : ColoredMultigraph n} (k : Nat)
    (hIso : Isomorphic G H) :
    Isomorphic (peelGraph G k) (peelGraph H k) := by
  rcases hIso with ⟨σ, hσ⟩
  refine ⟨σ, ?_⟩
  unfold IsIso at *
  rw [← hσ, peelGraph_relabel]

/--
  Isomorphism-invariant bottom-up appendage signature accumulated during `k` rounds of peeling.
  Each vertex `v` starts with its original color `G.vcol v`; at step `t`, every surviving
  vertex incorporates the exact multiset (counts per signature ID) of newly peeled degree-1
  neighbors, matching bottom-up AHU encoding of attached rooted trees onto 2-core vertices.
-/
def peelSigIter (encode : Nat × (Nat → Nat) → Nat) {n : Nat}
    (G : ColoredMultigraph n) : Nat → Coloring n
  | 0 => G.vcol
  | k + 1 =>
    let A := peelMaskIter G k
    let A' := peelMaskStep G A
    let prev := peelSigIter encode G k
    fun v =>
      if A' v then
        encode (prev v, fun s =>
          finSum (fun w =>
            if A w && !A' w && (prev w == s) then G.edge v w 1 else 0))
      else
        prev v

/-- Bottom-up peeled subtree signatures are strictly equivariant under graph isomorphism! -/
theorem peelSigIter_equivariant (encode : Nat × (Nat → Nat) → Nat) {n : Nat}
    (G : ColoredMultigraph n) (k : Nat) (σ : Perm n) :
    peelSigIter encode (relabel G σ) k = relabelColor (peelSigIter encode G k) σ := by
  induction k with
  | zero =>
    funext v; rfl
  | succ k ih =>
    funext v
    simp only [peelSigIter, relabelColor]
    rw [peelMaskIter_equivariant, peelMaskStep_equivariant, ih]
    dsimp only [relabelColor]
    by_cases hA' : peelMaskStep G (peelMaskIter G k) (σ.toFun v) = true
    · simp only [hA', ↓reduceIte]
      congr 1
      congr 1
      funext s
      exact finSum_perm_invariant
        (fun w =>
          if peelMaskIter G k w && !(peelMaskStep G (peelMaskIter G k) w) &&
             (peelSigIter encode G k w == s)
          then G.edge (σ.toFun v) w 1 else 0)
        σ
    · simp [hA']

/-- Core graph colored by exact isomorphism-invariant attached-subtree signatures. -/
def coloredCore {n : Nat} (encode : Nat × (Nat → Nat) → Nat)
    (G : ColoredMultigraph n) (k : Nat) : ColoredMultigraph n where
  vcol v := if peelMaskIter G k v then peelSigIter encode G k v else 0
  edge u v c := if peelMaskIter G k u && peelMaskIter G k v then G.edge u v c else 0

theorem coloredCore_relabel {n : Nat} (encode : Nat × (Nat → Nat) → Nat)
    (G : ColoredMultigraph n) (k : Nat) (σ : Perm n) :
    coloredCore encode (relabel G σ) k = relabel (coloredCore encode G k) σ := by
  apply ColoredMultigraph.ext
  · intro v
    show (if peelMaskIter (relabel G σ) k v then peelSigIter encode (relabel G σ) k v else 0) =
         (if peelMaskIter G k (σ.toFun v) then peelSigIter encode G k (σ.toFun v) else 0)
    rw [peelMaskIter_equivariant, peelSigIter_equivariant]
    rfl
  · intro u v c
    show (if peelMaskIter (relabel G σ) k u && peelMaskIter (relabel G σ) k v
          then (relabel G σ).edge u v c else 0) =
         (if peelMaskIter G k (σ.toFun u) && peelMaskIter G k (σ.toFun v)
          then G.edge (σ.toFun u) (σ.toFun v) c else 0)
    rw [peelMaskIter_equivariant]
    rfl

theorem coloredCore_iso_preserved {n : Nat} (encode : Nat × (Nat → Nat) → Nat)
    {G H : ColoredMultigraph n} (k : Nat) (hIso : Isomorphic G H) :
    Isomorphic (coloredCore encode G k) (coloredCore encode H k) := by
  rcases hIso with ⟨σ, hσ⟩
  refine ⟨σ, ?_⟩
  unfold IsIso at *
  rw [← hσ, coloredCore_relabel]


/-! ============================================================================
    SECTION 4: Exact Twin-Module Quotienting
    (src/canonical_twins.jl)
    ============================================================================ -/

/--
  False twins in a simple uniform-edge-color (directed or undirected, possibly with self-loops)
  graph: equal vertex color, equal self-loop status, NO edge between `u` and `v` (when `u ≠ v`),
  and identical out- and in-neighborhoods on all other vertices `w ≠ u, v`.
  Exact match for `_verify_false_twin` in `src/canonical_twins.jl`.
-/
def FalseTwin {n : Nat} (G : ColoredMultigraph n) (u v : Fin n) : Prop :=
  u = v ∨
    (G.vcol u = G.vcol v ∧
     G.edge u u 1 = G.edge v v 1 ∧
     G.edge u v 1 = 0 ∧
     G.edge v u 1 = 0 ∧
     ∀ w : Fin n, w ≠ u → w ≠ v →
       G.edge u w 1 = G.edge v w 1 ∧ G.edge w u 1 = G.edge w v 1)

/--
  True twins in a simple uniform-edge-color (directed or undirected, possibly with self-loops)
  graph: equal vertex color, equal self-loop status, BOTH directed edges `(u,v)` and `(v,u)`
  present with multiplicity 1 (when `u ≠ v`), and identical out- and in-neighborhoods on all
  other vertices `w ≠ u, v`.
  Exact match for `_verify_true_twin` in `src/canonical_twins.jl`.
-/
def TrueTwin {n : Nat} (G : ColoredMultigraph n) (u v : Fin n) : Prop :=
  u = v ∨
    (G.vcol u = G.vcol v ∧
     G.edge u u 1 = G.edge v v 1 ∧
     G.edge u v 1 = 1 ∧
     G.edge v u 1 = 1 ∧
     ∀ w : Fin n, w ≠ u → w ≠ v →
       G.edge u w 1 = G.edge v w 1 ∧ G.edge w u 1 = G.edge w v 1)

/-- Combined twin equivalence relation (false twin OR true twin). -/
def Twin {n : Nat} (G : ColoredMultigraph n) (u v : Fin n) : Prop :=
  FalseTwin G u v ∨ TrueTwin G u v

/-- For loopless graphs, `FalseTwin` simplifies to the classic `∀ w, edge u w = edge v w` condition. -/
theorem falseTwin_loopless_iff {n : Nat} {G : ColoredMultigraph n} (hNL : NoLoops G)
    (u v : Fin n) :
    FalseTwin G u v ↔
      (G.vcol u = G.vcol v ∧ G.edge u v 1 = 0 ∧ G.edge v u 1 = 0 ∧
       ∀ w : Fin n, G.edge u w 1 = G.edge v w 1 ∧ G.edge w u 1 = G.edge w v 1) := by
  constructor
  · rintro (rfl | ⟨hc, _, huv, hvu, hnbr⟩)
    · exact ⟨rfl, hNL u 1, hNL u 1, fun _ => ⟨rfl, rfl⟩⟩
    · refine ⟨hc, huv, hvu, fun w => ?_⟩
      by_cases hwu : w = u
      · subst hwu; rw [hNL w 1, hvu, huv]; exact ⟨rfl, rfl⟩
      · by_cases hwv : w = v
        · subst hwv; rw [hNL w 1, huv, hvu]; exact ⟨rfl, rfl⟩
        · exact hnbr w hwu hwv
  · rintro ⟨hc, huv, hvu, hall⟩
    by_cases heq : u = v
    · exact Or.inl heq
    · exact Or.inr ⟨hc, by rw [hNL u 1, hNL v 1], huv, hvu, fun w _ _ => hall w⟩

theorem falseTwin_refl {n : Nat} (G : ColoredMultigraph n) (u : Fin n) :
    FalseTwin G u u := Or.inl rfl

theorem falseTwin_symm {n : Nat} {G : ColoredMultigraph n} {u v : Fin n}
    (h : FalseTwin G u v) : FalseTwin G v u := by
  rcases h with rfl | ⟨hc, hl, huv, hvu, hnbr⟩
  · exact Or.inl rfl
  · exact Or.inr ⟨hc.symm, hl.symm, hvu, huv, fun w hwv hwu =>
      ⟨(hnbr w hwu hwv).1.symm, (hnbr w hwu hwv).2.symm⟩⟩

theorem falseTwin_trans {n : Nat} {G : ColoredMultigraph n} {u v w : Fin n}
    (h1 : FalseTwin G u v) (h2 : FalseTwin G v w) : FalseTwin G u w := by
  by_cases huw : u = w
  · exact Or.inl huw
  · rcases h1 with rfl | ⟨hc1, hl1, huv, hvu, hnbr1⟩
    · exact h2
    · rcases h2 with rfl | ⟨hc2, hl2, hvw, hwv, hnbr2⟩
      · exact Or.inr ⟨hc1, hl1, huv, hvu, hnbr1⟩
      · by_cases huv_eq : u = v
        · subst huv_eq; exact Or.inr ⟨hc2, hl2, hvw, hwv, hnbr2⟩
        · by_cases hvw_eq : v = w
          · subst hvw_eq; exact Or.inr ⟨hc1, hl1, huv, hvu, hnbr1⟩
          · have hwu : w ≠ u := fun h => huw h.symm
            have hwv_ne : w ≠ v := fun h => hvw_eq h.symm
            have huw_0 : G.edge u w 1 = 0 := by
              rw [(hnbr1 w hwu hwv_ne).1, hvw]
            have hwu_0 : G.edge w u 1 = 0 := by
              rw [(hnbr1 w hwu hwv_ne).2, hwv]
            refine Or.inr ⟨hc1.trans hc2, hl1.trans hl2, huw_0, hwu_0, ?_⟩
            intro z hzu hzw
            by_cases hzv : z = v
            · subst hzv
              rw [huv, hvu, hvw, hwv]
              exact ⟨rfl, rfl⟩
            · exact ⟨(hnbr1 z hzu hzv).1.trans (hnbr2 z hzv hzw).1,
                     (hnbr1 z hzu hzv).2.trans (hnbr2 z hzv hzw).2⟩

theorem trueTwin_refl {n : Nat} (G : ColoredMultigraph n) (u : Fin n) :
    TrueTwin G u u := Or.inl rfl

theorem trueTwin_symm {n : Nat} {G : ColoredMultigraph n} {u v : Fin n}
    (h : TrueTwin G u v) : TrueTwin G v u := by
  rcases h with rfl | ⟨hc, hl, huv, hvu, hnbr⟩
  · exact Or.inl rfl
  · exact Or.inr ⟨hc.symm, hl.symm, hvu, huv, fun w hwv hwu =>
      ⟨(hnbr w hwu hwv).1.symm, (hnbr w hwu hwv).2.symm⟩⟩

theorem trueTwin_trans {n : Nat} {G : ColoredMultigraph n} {u v w : Fin n}
    (h1 : TrueTwin G u v) (h2 : TrueTwin G v w) : TrueTwin G u w := by
  by_cases huw : u = w
  · exact Or.inl huw
  · rcases h1 with rfl | ⟨hc1, hl1, huv, hvu, hnbr1⟩
    · exact h2
    · rcases h2 with rfl | ⟨hc2, hl2, hvw, hwv, hnbr2⟩
      · exact Or.inr ⟨hc1, hl1, huv, hvu, hnbr1⟩
      · by_cases huv_eq : u = v
        · subst huv_eq; exact Or.inr ⟨hc2, hl2, hvw, hwv, hnbr2⟩
        · by_cases hvw_eq : v = w
          · subst hvw_eq; exact Or.inr ⟨hc1, hl1, huv, hvu, hnbr1⟩
          · have hwu : w ≠ u := fun h => huw h.symm
            have hwv_ne : w ≠ v := fun h => hvw_eq h.symm
            have huw_1 : G.edge u w 1 = 1 := by
              rw [(hnbr1 w hwu hwv_ne).1, hvw]
            have hwu_1 : G.edge w u 1 = 1 := by
              rw [(hnbr1 w hwu hwv_ne).2, hwv]
            refine Or.inr ⟨hc1.trans hc2, hl1.trans hl2, huw_1, hwu_1, ?_⟩
            intro z hzu hzw
            by_cases hzv : z = v
            · subst hzv
              rw [huv, hvu, hvw, hwv]
              exact ⟨rfl, rfl⟩
            · exact ⟨(hnbr1 z hzu hzv).1.trans (hnbr2 z hzv hzw).1,
                     (hnbr1 z hzu hzv).2.trans (hnbr2 z hzv hzw).2⟩

/--
  Mutual Exclusion Theorem (justifies `canonical_twins.jl`'s two-pass false-then-true
  detection skipping false-twin vertices during true-twin detection):
  No vertex `u` can simultaneously have a distinct false twin `v` and a distinct true twin `w`.
-/
theorem twin_disjoint_nontrivial {n : Nat} {G : ColoredMultigraph n} {u v w : Fin n}
    (huv : u ≠ v) (hF : FalseTwin G u v)
    (huw : u ≠ w) (hT : TrueTwin G u w) : False := by
  rcases hF with rfl | ⟨_, _, heuv, _, hnbrF⟩
  · exact huv rfl
  · rcases hT with rfl | ⟨_, _, heuw, hewu, hnbrT⟩
    · exact huw rfl
    · by_cases hvw : v = w
      · subst hvw
        rw [heuv] at heuw
        exact Nat.zero_ne_one heuw
      · have hvu : v ≠ u := fun h => huv h.symm
        have hwu : w ≠ u := fun h => huw h.symm
        have hwv : w ≠ v := fun h => hvw h.symm
        have h1 : G.edge w v 1 = G.edge w u 1 := (hnbrF w hwu hwv).2.symm
        have h2 : G.edge u v 1 = G.edge w v 1 := (hnbrT v hvu hvw).1
        rw [h1, hewu] at h2
        rw [heuv] at h2
        exact Nat.zero_ne_one h2

theorem twin_refl {n : Nat} (G : ColoredMultigraph n) (u : Fin n) : Twin G u u :=
  Or.inl (falseTwin_refl G u)

theorem twin_symm {n : Nat} {G : ColoredMultigraph n} {u v : Fin n}
    (h : Twin G u v) : Twin G v u :=
  h.elim (fun hf => Or.inl (falseTwin_symm hf)) (fun ht => Or.inr (trueTwin_symm ht))

theorem twin_trans {n : Nat} {G : ColoredMultigraph n} {u v w : Fin n}
    (h1 : Twin G u v) (h2 : Twin G v w) : Twin G u w := by
  by_cases huv : u = v
  · subst huv; exact h2
  · by_cases hvw : v = w
    · subst hvw; exact h1
    · rcases h1 with hf1 | ht1
      · rcases h2 with hf2 | ht2
        · exact Or.inl (falseTwin_trans hf1 hf2)
        · exact False.elim (twin_disjoint_nontrivial (Ne.symm huv) (falseTwin_symm hf1) hvw ht2)
      · rcases h2 with hf2 | ht2
        · exact False.elim (twin_disjoint_nontrivial hvw hf2 (Ne.symm huv) (trueTwin_symm ht1))
        · exact Or.inr (trueTwin_trans ht1 ht2)

/-- Swapping two false twins is a valid graph automorphism in `Aut(G)`. -/
theorem falseTwin_swap_aut {n : Nat} {G : ColoredMultigraph n}
    (hU : IsUniformEdge G) {u v : Fin n} (h : FalseTwin G u v) :
    relabel G (Perm.swap u v) = G := by
  rcases h with rfl | ⟨hc, hl, huv, hvu, hnbr⟩
  · rw [Perm.swap_self, relabel_id]
  · apply ColoredMultigraph.ext
    · intro x
      show G.vcol ((Perm.swap u v).toFun x) = G.vcol x
      by_cases hxu : x = u
      · subst hxu; rw [Perm.swap_apply_left]; exact hc.symm
      · by_cases hxv : x = v
        · subst hxv; rw [Perm.swap_apply_right]; exact hc
        · rw [Perm.swap_apply_of_ne hxu hxv]
    · intro x y c
      by_cases hc1 : c = 1
      · subst hc1
        show G.edge ((Perm.swap u v).toFun x) ((Perm.swap u v).toFun y) 1 = G.edge x y 1
        by_cases hxu : x = u
        · subst hxu
          rw [Perm.swap_apply_left]
          by_cases hyu : y = x
          · subst hyu; rw [Perm.swap_apply_left]; exact hl.symm
          · by_cases hyv : y = v
            · subst hyv; rw [Perm.swap_apply_right, hvu, huv]
            · rw [Perm.swap_apply_of_ne hyu hyv]; exact (hnbr y hyu hyv).1.symm
        · by_cases hxv : x = v
          · subst hxv
            rw [Perm.swap_apply_right]
            by_cases hyu : y = u
            · subst hyu; rw [Perm.swap_apply_left, huv, hvu]
            · by_cases hyv : y = x
              · subst hyv; rw [Perm.swap_apply_right]; exact hl
              · rw [Perm.swap_apply_of_ne hyu hyv]; exact (hnbr y hyu hyv).1
          · rw [Perm.swap_apply_of_ne hxu hxv]
            by_cases hyu : y = u
            · subst hyu; rw [Perm.swap_apply_left]; exact (hnbr x hxu hxv).2.symm
            · by_cases hyv : y = v
              · subst hyv; rw [Perm.swap_apply_right]; exact (hnbr x hxu hxv).2
              · rw [Perm.swap_apply_of_ne hyu hyv]
      · show G.edge ((Perm.swap u v).toFun x) ((Perm.swap u v).toFun y) c = G.edge x y c
        rw [hU _ _ c hc1, hU _ _ c hc1]

/-- Swapping two true twins is a valid graph automorphism in `Aut(G)`. -/
theorem trueTwin_swap_aut {n : Nat} {G : ColoredMultigraph n}
    (hU : IsUniformEdge G) {u v : Fin n} (h : TrueTwin G u v) :
    relabel G (Perm.swap u v) = G := by
  rcases h with rfl | ⟨hc, hl, huv, hvu, hnbr⟩
  · rw [Perm.swap_self, relabel_id]
  · apply ColoredMultigraph.ext
    · intro x
      show G.vcol ((Perm.swap u v).toFun x) = G.vcol x
      by_cases hxu : x = u
      · subst hxu; rw [Perm.swap_apply_left]; exact hc.symm
      · by_cases hxv : x = v
        · subst hxv; rw [Perm.swap_apply_right]; exact hc
        · rw [Perm.swap_apply_of_ne hxu hxv]
    · intro x y c
      by_cases hc1 : c = 1
      · subst hc1
        show G.edge ((Perm.swap u v).toFun x) ((Perm.swap u v).toFun y) 1 = G.edge x y 1
        by_cases hxu : x = u
        · subst hxu
          rw [Perm.swap_apply_left]
          by_cases hyu : y = x
          · subst hyu; rw [Perm.swap_apply_left]; exact hl.symm
          · by_cases hyv : y = v
            · subst hyv; rw [Perm.swap_apply_right, hvu, huv]
            · rw [Perm.swap_apply_of_ne hyu hyv]; exact (hnbr y hyu hyv).1.symm
        · by_cases hxv : x = v
          · subst hxv
            rw [Perm.swap_apply_right]
            by_cases hyu : y = u
            · subst hyu; rw [Perm.swap_apply_left, huv, hvu]
            · by_cases hyv : y = x
              · subst hyv; rw [Perm.swap_apply_right]; exact hl
              · rw [Perm.swap_apply_of_ne hyu hyv]; exact (hnbr y hyu hyv).1
          · rw [Perm.swap_apply_of_ne hxu hxv]
            by_cases hyu : y = u
            · subst hyu; rw [Perm.swap_apply_left]; exact (hnbr x hxu hxv).2.symm
            · by_cases hyv : y = v
              · subst hyv; rw [Perm.swap_apply_right]; exact (hnbr x hxu hxv).2
              · rw [Perm.swap_apply_of_ne hyu hyv]
      · show G.edge ((Perm.swap u v).toFun x) ((Perm.swap u v).toFun y) c = G.edge x y c
        rw [hU _ _ c hc1, hU _ _ c hc1]

/-- Any transposition of two twins (false or true) is an element of `Aut(G)`. -/
def twinSwapAut {n : Nat} {G : ColoredMultigraph n}
    (hU : IsUniformEdge G) {u v : Fin n} (h : Twin G u v) : Aut G where
  perm := Perm.swap u v
  isAut := h.elim (falseTwin_swap_aut hU) (trueTwin_swap_aut hU)

/-- Helper: twins share vertex color and self-loop count. -/
theorem twin_vcol_eq {n : Nat} {G : ColoredMultigraph n} {u v : Fin n} (h : Twin G u v) :
    G.vcol u = G.vcol v := by
  rcases h with (rfl | ⟨hc, _⟩) | (rfl | ⟨hc, _⟩) <;> first | rfl | exact hc

theorem twin_loop_eq {n : Nat} {G : ColoredMultigraph n} {u v : Fin n} (h : Twin G u v) :
    G.edge u u 1 = G.edge v v 1 := by
  rcases h with (rfl | ⟨_, hl, _⟩) | (rfl | ⟨_, hl, _⟩) <;> first | rfl | exact hl

/--
  Quotient Edge Well-Definedness Theorem:
  Between any two distinct twin classes (`¬ Twin G u v`), the edge multiplicity depends
  ONLY on the twin classes, not on the chosen representatives `u' ~ u`, `v' ~ v`.
  Directly justifies using `tw.class_rep[c]` in `_build_twin_quotient!` (`src/canonical_twins.jl:860`).
-/
theorem twin_quotient_edge_well_defined {n : Nat} {G : ColoredMultigraph n}
    {u u' v v' : Fin n} (hNotTwin : ¬ Twin G u v)
    (hu : Twin G u u') (hv : Twin G v v') :
    G.edge u' v' 1 = G.edge u v 1 := by
  have hv_ne_u : v ≠ u := fun h => hNotTwin (h ▸ twin_refl G u)
  have hv_ne_u' : v ≠ u' := fun h => hNotTwin (h ▸ hu)
  have hu'_ne_v : u' ≠ v := Ne.symm hv_ne_u'
  have hu'_ne_v' : u' ≠ v' := by
    intro h
    rw [h] at hu
    exact hNotTwin (twin_trans hu (twin_symm hv))
  have step1 : G.edge u v 1 = G.edge u' v 1 := by
    rcases hu with (rfl | ⟨_, _, _, _, hnbr⟩) | (rfl | ⟨_, _, _, _, hnbr⟩)
    · rfl
    · exact (hnbr v hv_ne_u hv_ne_u').1
    · rfl
    · exact (hnbr v hv_ne_u hv_ne_u').1
  have step2 : G.edge u' v 1 = G.edge u' v' 1 := by
    rcases hv with (rfl | ⟨_, _, _, _, hnbr⟩) | (rfl | ⟨_, _, _, _, hnbr⟩)
    · rfl
    · exact (hnbr u' hu'_ne_v hu'_ne_v').2
    · rfl
    · exact (hnbr u' hu'_ne_v hu'_ne_v').2
  exact (step1.trans step2).symm

/--
  Full Internal Wreath Factor Soundness (justifies `∏ |T_i|!` in `src/canonicalization.jl`):
  ANY permutation `τ : Perm n` that maps every vertex inside its own twin class
  (`∀ u, Twin G u (τ u)`) is a valid automorphism in `Aut(G)`.
-/
theorem twin_class_preserving_perm_aut {n : Nat} {G : ColoredMultigraph n}
    (hU : IsUniformEdge G) (τ : Perm n) (hPres : ∀ u, Twin G u (τ.toFun u)) :
    relabel G τ = G := by
  apply ColoredMultigraph.ext
  · intro u
    exact (twin_vcol_eq (hPres u)).symm
  · intro u v c
    by_cases hc1 : c = 1
    · subst hc1
      show G.edge (τ.toFun u) (τ.toFun v) 1 = G.edge u v 1
      by_cases huv : u = v
      · subst huv
        exact (twin_loop_eq (hPres u)).symm
      · by_cases hTw : Twin G u v
        · have hTuTv : Twin G (τ.toFun u) (τ.toFun v) :=
            twin_trans (twin_symm (hPres u)) (twin_trans hTw (hPres v))
          have hne : τ.toFun u ≠ τ.toFun v := fun h => huv (τ.injective h)
          rcases hTw with hf | ht
          · -- Both `(u, v)` and `(τ u, τ v)` are distinct false twins, so both edges are 0.
            have h1 : G.edge u v 1 = 0 := by
              rcases hf with rfl | ⟨_, _, he, _, _⟩
              · exact absurd rfl huv
              · exact he
            have h2 : G.edge (τ.toFun u) (τ.toFun v) 1 = 0 := by
              rcases hTuTv with hf' | ht'
              · rcases hf' with heq | ⟨_, _, he, _, _⟩
                · exact absurd heq hne
                · exact he
              · -- Contradiction: `u` has distinct false twin `v` and distinct true twin `τ u` or `τ v`
                have hTrue_u_tv : TrueTwin G u (τ.toFun v) := by
                  rcases hPres u with hf_u | ht_u
                  · have hF_tu_v : FalseTwin G (τ.toFun u) v :=
                      falseTwin_trans (falseTwin_symm hf_u) hf
                    -- `τ u` has false twin `v` (if `τ u ≠ v`) and true twin `τ v` (`τ u ≠ τ v`).
                    by_cases htu_v : τ.toFun u = v
                    · rw [htu_v] at ht'
                      exact False.elim (twin_disjoint_nontrivial (Ne.symm huv) (falseTwin_symm hf) (htu_v ▸ hne) ht')
                    · exact False.elim (twin_disjoint_nontrivial htu_v hF_tu_v hne ht')
                  · exact trueTwin_trans ht_u ht'
                by_cases hu_tv : u = τ.toFun v
                · rw [← hu_tv] at ht'
                  exact False.elim (twin_disjoint_nontrivial huv hf (Ne.symm (hu_tv ▸ hne)) (trueTwin_symm ht'))
                · exact False.elim (twin_disjoint_nontrivial huv hf hu_tv hTrue_u_tv)
            rw [h1, h2]
          · -- Both `(u, v)` and `(τ u, τ v)` are distinct true twins, so both edges are 1.
            have h1 : G.edge u v 1 = 1 := by
              rcases ht with rfl | ⟨_, _, he, _, _⟩
              · exact absurd rfl huv
              · exact he
            have h2 : G.edge (τ.toFun u) (τ.toFun v) 1 = 1 := by
              rcases hTuTv with hf' | ht'
              · have hFalse_u_tv : FalseTwin G u (τ.toFun v) := by
                  rcases hPres u with hf_u | ht_u
                  · exact falseTwin_trans hf_u hf'
                  · have hT_tu_v : TrueTwin G (τ.toFun u) v :=
                      trueTwin_trans (trueTwin_symm ht_u) ht
                    by_cases htu_v : τ.toFun u = v
                    · rw [htu_v] at hf'
                      exact False.elim (twin_disjoint_nontrivial (htu_v ▸ hne) hf' (Ne.symm huv) (trueTwin_symm ht))
                    · exact False.elim (twin_disjoint_nontrivial hne hf' htu_v hT_tu_v)
                by_cases hu_tv : u = τ.toFun v
                · rw [← hu_tv] at hf'
                  exact False.elim (twin_disjoint_nontrivial (Ne.symm (hu_tv ▸ hne)) (falseTwin_symm hf') huv ht)
                · exact False.elim (twin_disjoint_nontrivial hu_tv hFalse_u_tv huv ht)
              · rcases ht' with heq | ⟨_, _, he, _, _⟩
                · exact absurd heq hne
                · exact he
            rw [h1, h2]
        · exact twin_quotient_edge_well_defined hTw (hPres u) (hPres v)
    · show G.edge (τ.toFun u) (τ.toFun v) c = G.edge u v c
      rw [hU _ _ c hc1, hU _ _ c hc1]

/-- False twins are strictly preserved under graph isomorphism. -/
theorem falseTwin_iso_preserved {n : Nat} {G H : ColoredMultigraph n} {σ : Perm n}
    (hσ : IsIso G H σ) (u v : Fin n) :
    FalseTwin H u v ↔ FalseTwin G (σ.toFun u) (σ.toFun v) := by
  unfold IsIso at hσ
  rw [← hσ]
  unfold FalseTwin relabel
  dsimp only
  constructor
  · rintro (rfl | ⟨hc, hl, huv, hvu, hnbr⟩)
    · exact Or.inl rfl
    · refine Or.inr ⟨hc, hl, huv, hvu, fun w hwu hwv => ?_⟩
      have h1 : σ.invFun w ≠ u := fun h => hwu (by rw [← h, σ.right_inv])
      have h2 : σ.invFun w ≠ v := fun h => hwv (by rw [← h, σ.right_inv])
      have h' := hnbr (σ.invFun w) h1 h2
      rw [σ.right_inv] at h'
      exact h'
  · rintro (heq | ⟨hc, hl, huv, hvu, hnbr⟩)
    · exact Or.inl (σ.injective heq)
    · refine Or.inr ⟨hc, hl, huv, hvu, fun w hwu hwv => ?_⟩
      exact hnbr (σ.toFun w) (fun h => hwu (σ.injective h)) (fun h => hwv (σ.injective h))

/-- True twins are strictly preserved under graph isomorphism. -/
theorem trueTwin_iso_preserved {n : Nat} {G H : ColoredMultigraph n} {σ : Perm n}
    (hσ : IsIso G H σ) (u v : Fin n) :
    TrueTwin H u v ↔ TrueTwin G (σ.toFun u) (σ.toFun v) := by
  unfold IsIso at hσ
  rw [← hσ]
  unfold TrueTwin relabel
  dsimp only
  constructor
  · rintro (rfl | ⟨hc, hl, huv, hvu, hnbr⟩)
    · exact Or.inl rfl
    · refine Or.inr ⟨hc, hl, huv, hvu, fun w hwu hwv => ?_⟩
      have h1 : σ.invFun w ≠ u := fun h => hwu (by rw [← h, σ.right_inv])
      have h2 : σ.invFun w ≠ v := fun h => hwv (by rw [← h, σ.right_inv])
      have h' := hnbr (σ.invFun w) h1 h2
      rw [σ.right_inv] at h'
      exact h'
  · rintro (heq | ⟨hc, hl, huv, hvu, hnbr⟩)
    · exact Or.inl (σ.injective heq)
    · refine Or.inr ⟨hc, hl, huv, hvu, fun w hwu hwv => ?_⟩
      exact hnbr (σ.toFun w) (fun h => hwu (σ.injective h)) (fun h => hwv (σ.injective h))

/-- Combined twin equivalence classes are preserved under graph isomorphism. -/
theorem twin_iso_preserved {n : Nat} {G H : ColoredMultigraph n} {σ : Perm n}
    (hσ : IsIso G H σ) (u v : Fin n) :
    Twin H u v ↔ Twin G (σ.toFun u) (σ.toFun v) := by
  unfold Twin
  rw [falseTwin_iso_preserved hσ, trueTwin_iso_preserved hσ]

/-- Decidable check for `FalseTwin` on finite graphs `Fin n`. -/
def isFalseTwinBool {n : Nat} (G : ColoredMultigraph n) (u v : Fin n) : Bool :=
  (u == v) ||
    ((G.vcol u == G.vcol v) &&
     (G.edge u u 1 == G.edge v v 1) &&
     (G.edge u v 1 == 0) &&
     (G.edge v u 1 == 0) &&
     (finCount (fun w =>
        (w != u) && (w != v) &&
        !((G.edge u w 1 == G.edge v w 1) && (G.edge w u 1 == G.edge w v 1))) == 0))

/-- Decidable check for `TrueTwin` on finite graphs `Fin n`. -/
def isTrueTwinBool {n : Nat} (G : ColoredMultigraph n) (u v : Fin n) : Bool :=
  (u == v) ||
    ((G.vcol u == G.vcol v) &&
     (G.edge u u 1 == G.edge v v 1) &&
     (G.edge u v 1 == 1) &&
     (G.edge v u 1 == 1) &&
     (finCount (fun w =>
        (w != u) && (w != v) &&
        !((G.edge u w 1 == G.edge v w 1) && (G.edge w u 1 == G.edge w v 1))) == 0))

def isTwinBool {n : Nat} (G : ColoredMultigraph n) (u v : Fin n) : Bool :=
  isFalseTwinBool G u v || isTrueTwinBool G u v

theorem finCount_eq_zero_iff {n : Nat} (p : Fin n → Bool) :
    finCount p = 0 ↔ ∀ x : Fin n, p x = false := by
  unfold finCount
  induction n with
  | zero =>
    constructor
    · intro _ x; exact x.elim0
    · intro _; rfl
  | succ n ih =>
    simp only [finSum]
    constructor
    · intro h x
      have h1 : (if p (Fin.last n) = true then 1 else 0) = 0 := by omega
      have h2 : finSum (fun i : Fin n => if p i.castSucc = true then 1 else 0) = 0 := by omega
      have hlast : p (Fin.last n) = false := by
        cases hp : p (Fin.last n) with
        | false => rfl
        | true => rw [hp] at h1; simp at h1
      by_cases hx : x = Fin.last n
      · rw [hx]; exact hlast
      · have hlt : x.val < n := by
          have := x.isLt
          have hne : x.val ≠ n := fun hv => hx (Fin.ext hv)
          omega
        have := (ih (fun i : Fin n => p i.castSucc)).mp h2 ⟨x.val, hlt⟩
        exact this
    · intro hall
      have hlast : p (Fin.last n) = false := hall (Fin.last n)
      have hrest : finSum (fun i : Fin n => if p i.castSucc = true then 1 else 0) = 0 :=
        (ih (fun i : Fin n => p i.castSucc)).mpr (fun i => hall i.castSucc)
      rw [hlast, hrest]
      rfl

theorem isFalseTwinBool_eq_true_iff {n : Nat} (G : ColoredMultigraph n) (u v : Fin n) :
    isFalseTwinBool G u v = true ↔ FalseTwin G u v := by
  unfold isFalseTwinBool FalseTwin
  simp only [Bool.or_eq_true, Bool.and_eq_true, beq_iff_eq, finCount_eq_zero_iff]
  constructor
  · rintro (rfl | ⟨⟨⟨⟨hc, hl⟩, huv⟩, hvu⟩, hall⟩)
    · exact Or.inl rfl
    · refine Or.inr ⟨hc, hl, huv, hvu, fun w hwu hwv => ?_⟩
      have h := hall w
      simp [bne_iff_ne, hwu, hwv] at h
      exact h
  · rintro (rfl | ⟨hc, hl, huv, hvu, hnbr⟩)
    · exact Or.inl rfl
    · refine Or.inr ⟨⟨⟨⟨hc, hl⟩, huv⟩, hvu⟩, fun w => ?_⟩
      by_cases hwu : w = u
      · simp [hwu]
      · by_cases hwv : w = v
        · simp [hwv]
        · have ⟨h1, h2⟩ := hnbr w hwu hwv
          simp [h1, h2]

theorem isTrueTwinBool_eq_true_iff {n : Nat} (G : ColoredMultigraph n) (u v : Fin n) :
    isTrueTwinBool G u v = true ↔ TrueTwin G u v := by
  unfold isTrueTwinBool TrueTwin
  simp only [Bool.or_eq_true, Bool.and_eq_true, beq_iff_eq, finCount_eq_zero_iff]
  constructor
  · rintro (rfl | ⟨⟨⟨⟨hc, hl⟩, huv⟩, hvu⟩, hall⟩)
    · exact Or.inl rfl
    · refine Or.inr ⟨hc, hl, huv, hvu, fun w hwu hwv => ?_⟩
      have h := hall w
      simp [bne_iff_ne, hwu, hwv] at h
      exact h
  · rintro (rfl | ⟨hc, hl, huv, hvu, hnbr⟩)
    · exact Or.inl rfl
    · refine Or.inr ⟨⟨⟨⟨hc, hl⟩, huv⟩, hvu⟩, fun w => ?_⟩
      by_cases hwu : w = u
      · simp [hwu]
      · by_cases hwv : w = v
        · simp [hwv]
        · have ⟨h1, h2⟩ := hnbr w hwu hwv
          simp [h1, h2]

theorem isTwinBool_eq_true_iff {n : Nat} (G : ColoredMultigraph n) (u v : Fin n) :
    isTwinBool G u v = true ↔ Twin G u v := by
  unfold isTwinBool Twin
  simp only [Bool.or_eq_true, isFalseTwinBool_eq_true_iff, isTrueTwinBool_eq_true_iff]

/-- Exact size `|T(u)|` of the twin equivalence class of vertex `u`. -/
def twinClassSize {n : Nat} (G : ColoredMultigraph n) (u : Fin n) : Nat :=
  finCount (fun v => isTwinBool G u v)

/-- Isomorphisms map twin classes bijectively to twin classes of equal size! -/
theorem twinClassSize_iso_preserved {n : Nat} {G H : ColoredMultigraph n} {σ : Perm n}
    (hσ : IsIso G H σ) (u : Fin n) :
    twinClassSize H u = twinClassSize G (σ.toFun u) := by
  unfold twinClassSize
  have hfn : (fun v => isTwinBool H u v) = (fun v => isTwinBool G (σ.toFun u) (σ.toFun v)) := by
    funext v
    cases h1 : isTwinBool H u v with
    | true =>
      have hT : Twin G (σ.toFun u) (σ.toFun v) :=
        (twin_iso_preserved hσ u v).mp ((isTwinBool_eq_true_iff H u v).mp h1)
      exact ((isTwinBool_eq_true_iff G (σ.toFun u) (σ.toFun v)).mpr hT).symm
    | false =>
      cases h2 : isTwinBool G (σ.toFun u) (σ.toFun v) with
      | false => rfl
      | true =>
        have hT : Twin H u v :=
          (twin_iso_preserved hσ u v).mpr ((isTwinBool_eq_true_iff G _ _).mp h2)
        have h1' := (isTwinBool_eq_true_iff H u v).mpr hT
        rw [h1] at h1'
        cases h1'
  rw [hfn]
  exact finCount_perm_invariant (fun v => isTwinBool G (σ.toFun u) v) σ


/-! ============================================================================
    SECTION 5: Monotone Constraint Pruning & Partial-State Soundness
    (src/graph_constraints.jl)
    ============================================================================ -/

/-- Edge-inclusion partial order on `ColoredMultigraph n` (same vertex colors, `G ⊆ G'`). -/
def Subgraph {n : Nat} (G G' : ColoredMultigraph n) : Prop :=
  G.vcol = G'.vcol ∧ ∀ u v c, G.edge u v c ≤ G'.edge u v c

theorem subgraph_refl {n : Nat} (G : ColoredMultigraph n) : Subgraph G G :=
  ⟨rfl, fun _ _ _ => Nat.le_refl _⟩

theorem subgraph_trans {n : Nat} {G₁ G₂ G₃ : ColoredMultigraph n}
    (h1 : Subgraph G₁ G₂) (h2 : Subgraph G₂ G₃) : Subgraph G₁ G₃ :=
  ⟨h1.1.trans h2.1, fun u v c => Nat.le_trans (h1.2 u v c) (h2.2 u v c)⟩

/-- A graph property `P` is downward-closed (hereditary under edge deletion). -/
def DownwardClosed {n : Nat} (P : ColoredMultigraph n → Prop) : Prop :=
  ∀ G G', Subgraph G G' → P G' → P G

/--
  General Monotone Pruning Soundness Theorem:
  If `P` is downward-closed and a partial graph `G` violates `P`, then NO supergraph
  `G' ⊇ G` can satisfy `P`; pruning the branch at `G` never loses any valid solution.
-/
theorem monotone_pruning_sound {n : Nat} {P : ColoredMultigraph n → Prop}
    (hDC : DownwardClosed P) {G : ColoredMultigraph n} (hFail : ¬ P G) :
    ∀ G', Subgraph G G' → ¬ P G' :=
  fun G' hSub hP' => hFail (hDC G G' hSub hP')

/-- Downward-closed properties are closed under conjunction. -/
theorem downwardClosed_and {n : Nat} {P Q : ColoredMultigraph n → Prop}
    (hP : DownwardClosed P) (hQ : DownwardClosed Q) :
    DownwardClosed (fun G => P G ∧ Q G) :=
  fun G G' hSub ⟨hp', hq'⟩ => ⟨hP G G' hSub hp', hQ G G' hSub hq'⟩

/-- Constraint 1: `allow_loops = false` (`NoLoops`) is downward-closed. -/
theorem noLoops_downwardClosed {n : Nat} : DownwardClosed (@NoLoops n) := by
  intro G G' hSub hNL v c
  have hle := hSub.2 v v c
  rw [hNL v c] at hle
  exact Nat.eq_zero_of_le_zero hle

/-- Constraint 2: `max_multiplicity ≤ k` is downward-closed. -/
def MaxMultiplicity {n : Nat} (k : Nat) (G : ColoredMultigraph n) : Prop :=
  ∀ u v c, G.edge u v c ≤ k

theorem maxMultiplicity_downwardClosed {n : Nat} (k : Nat) :
    DownwardClosed (@MaxMultiplicity n k) :=
  fun _ _ hSub hMax u v c => Nat.le_trans (hSub.2 u v c) (hMax u v c)

/-- Constraint 3: `max_degree ≤ d` (over all edge colors up to bound `C` or total uniform degree)
    is downward-closed. We prove it for arbitrary finite sum of incident multiplicities. -/
def IncidentDegree {n : Nat} (maxEC : Nat) (G : ColoredMultigraph n) (v : Fin n) : Nat :=
  finSum (fun w : Fin n =>
    finSum (fun c : Fin maxEC => G.edge v w c.val + G.edge w v c.val))

def MaxDegree {n : Nat} (maxEC d : Nat) (G : ColoredMultigraph n) : Prop :=
  ∀ v : Fin n, IncidentDegree maxEC G v ≤ d

theorem maxDegree_downwardClosed {n : Nat} (maxEC d : Nat) :
    DownwardClosed (@MaxDegree n maxEC d) := by
  intro G G' hSub hMax v
  refine Nat.le_trans ?_ (hMax v)
  unfold IncidentDegree
  apply finSum_le_finSum
  intro w
  apply finSum_le_finSum
  intro c
  exact Nat.add_le_add (hSub.2 v w c.val) (hSub.2 w v c.val)

/-- Constraint 4: `min_girth ≥ g` is downward-closed!
    Undirected cycle witnesses match `_undirected_girth!` in `src/graph_constraints.jl`:
    - length 1: a self-loop `G.edge v v c ≥ 1`
    - length 2: a parallel edge (`G.edge u v c ≥ 2`, two distinct edge colors on `(u,v)`,
      or opposite directed edges `(u,v)` and `(v,u)` with `u ≠ v`)
    - length `L ≥ 3`: a simple cycle of `L` distinct vertices `p : Fin L → Fin n` where each
      consecutive pair `(p i, p (i+1 mod L))` has an undirected edge of some color. -/
def HasUndirEdge {n : Nat} (G : ColoredMultigraph n) (u v : Fin n) : Prop :=
  ∃ c, G.edge u v c ≥ 1 ∨ G.edge v u c ≥ 1

def HasCycleOfLen {n : Nat} (G : ColoredMultigraph n) (L : Nat) : Prop :=
  (L = 1 ∧ ∃ v c, G.edge v v c ≥ 1) ∨
  (L = 2 ∧ ∃ u v, u ≠ v ∧
    ((∃ c, G.edge u v c ≥ 2) ∨
     (∃ c₁ c₂, c₁ ≠ c₂ ∧ G.edge u v c₁ ≥ 1 ∧ G.edge u v c₂ ≥ 1) ∨
     (∃ c₁ c₂, G.edge u v c₁ ≥ 1 ∧ G.edge v u c₂ ≥ 1))) ∨
  (∃ hL : L ≥ 3, ∃ (p : Fin L → Fin n),
    (∀ i j, p i = p j → i = j) ∧
    (∀ i : Fin L, HasUndirEdge G (p i) (p ⟨(i.val + 1) % L, Nat.mod_lt _ (by omega)⟩)))

def MinGirth {n : Nat} (g : Nat) (G : ColoredMultigraph n) : Prop :=
  ∀ L, 1 ≤ L → L < g → ¬ HasCycleOfLen G L

theorem hasUndirEdge_monotone {n : Nat} {G G' : ColoredMultigraph n}
    (hSub : Subgraph G G') {u v : Fin n} (h : HasUndirEdge G u v) :
    HasUndirEdge G' u v := by
  rcases h with ⟨c, h1 | h2⟩
  · exact ⟨c, Or.inl (Nat.le_trans h1 (hSub.2 u v c))⟩
  · exact ⟨c, Or.inr (Nat.le_trans h2 (hSub.2 v u c))⟩

theorem hasCycleOfLen_monotone {n : Nat} {G G' : ColoredMultigraph n}
    (hSub : Subgraph G G') {L : Nat} (h : HasCycleOfLen G L) :
    HasCycleOfLen G' L := by
  rcases h with ⟨hL, v, c, he⟩ | ⟨hL, u, v, hne, hpar⟩ | ⟨hL, p, hinj, hedges⟩
  · exact Or.inl ⟨hL, v, c, Nat.le_trans he (hSub.2 v v c)⟩
  · refine Or.inr (Or.inl ⟨hL, u, v, hne, ?_⟩)
    rcases hpar with ⟨c, h2⟩ | ⟨c₁, c₂, hneC, h1, h2⟩ | ⟨c₁, c₂, h1, h2⟩
    · exact Or.inl ⟨c, Nat.le_trans h2 (hSub.2 u v c)⟩
    · exact Or.inr (Or.inl ⟨c₁, c₂, hneC, Nat.le_trans h1 (hSub.2 u v c₁),
        Nat.le_trans h2 (hSub.2 u v c₂)⟩)
    · exact Or.inr (Or.inr ⟨c₁, c₂, Nat.le_trans h1 (hSub.2 u v c₁),
        Nat.le_trans h2 (hSub.2 v u c₂)⟩)
  · exact Or.inr (Or.inr ⟨hL, p, hinj, fun i => hasUndirEdge_monotone hSub (hedges i)⟩)

theorem minGirth_downwardClosed {n : Nat} (g : Nat) : DownwardClosed (@MinGirth n g) :=
  fun _ _ hSub hG' L h1 hlt hCyc => hG' L h1 hlt (hasCycleOfLen_monotone hSub hCyc)

/-- Combined structural downward-closed constraints (`no_loops ∧ max_mult ∧ max_deg ∧ min_girth`). -/
theorem combined_downwardClosed {n : Nat} (k maxEC d g : Nat) :
    DownwardClosed (fun G : ColoredMultigraph n =>
      NoLoops G ∧ MaxMultiplicity k G ∧ MaxDegree maxEC d G ∧ MinGirth g G) :=
  downwardClosed_and noLoops_downwardClosed
    (downwardClosed_and (maxMultiplicity_downwardClosed k)
      (downwardClosed_and (maxDegree_downwardClosed maxEC d) (minGirth_downwardClosed g)))

/--
  Non-Monotonicity Counterexample Theorem:
  Weak connectivity (even on `n = 2` vertices) is NOT downward-closed!
  Therefore naive `¬ Connected G` pruning on partial states is UNSOUND; pruning MUST use
  remaining-degree completion feasibility (`_prune_partial_connectivity`,
  `_prune_partial_2edge_connected`, `_prune_partial_3edge_connected` in `src/graph_constraints.jl`).
-/
def IsConnected2 (G : ColoredMultigraph 2) : Prop :=
  HasUndirEdge G ⟨0, by omega⟩ ⟨1, by omega⟩

theorem connectivity_not_downwardClosed : ¬ DownwardClosed IsConnected2 := by
  intro hDC
  let G0 : ColoredMultigraph 2 := ⟨fun _ => 1, fun _ _ _ => 0⟩
  let G1 : ColoredMultigraph 2 := ⟨fun _ => 1, fun _ _ _ => 1⟩
  have hSub : Subgraph G0 G1 := ⟨rfl, fun _ _ _ => Nat.zero_le 1⟩
  have hConn1 : IsConnected2 G1 := ⟨1, Or.inl (Nat.le_refl 1)⟩
  have hConn0 : IsConnected2 G0 := hDC G0 G1 hSub hConn1
  rcases hConn0 with ⟨_, h | h⟩ <;> exact Nat.not_succ_le_zero 0 h

/--
  Completion-Feasibility Pruning Soundness Theorem (generalizes upward-closed constraints
  such as connectivity, 2-edge-connectivity, and 3-edge-connectivity with open-degree budgets):
  If `CanComplete P G B` holds whenever there exists a valid supergraph `G' ⊇ G` respecting
  remaining-degree budget `B`, and `Nec G B` is a sound necessary condition for `CanComplete P G B`,
  then pruning whenever `¬ Nec G B` never eliminates any completable partial state.
-/
def CanComplete {n : Nat} {Budget : Type}
    (RespectsBudget : ColoredMultigraph n → ColoredMultigraph n → Budget → Prop)
    (P : ColoredMultigraph n → Prop) (G : ColoredMultigraph n) (B : Budget) : Prop :=
  ∃ G', Subgraph G G' ∧ RespectsBudget G G' B ∧ P G'

theorem budget_pruning_sound {n : Nat} {Budget : Type}
    {RespectsBudget : ColoredMultigraph n → ColoredMultigraph n → Budget → Prop}
    {P : ColoredMultigraph n → Prop}
    {Nec : ColoredMultigraph n → Budget → Prop}
    (hNec : ∀ G B, CanComplete RespectsBudget P G B → Nec G B)
    {G : ColoredMultigraph n} {B : Budget} (hPrune : ¬ Nec G B) :
    ¬ CanComplete RespectsBudget P G B :=
  fun hCan => hPrune (hNec G B hCan)

end ColoredMultigraph
end GraphCombinationsProofs

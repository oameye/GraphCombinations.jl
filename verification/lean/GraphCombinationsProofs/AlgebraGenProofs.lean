/-
  Machine-Checked Lean 4 Formalization of Algebraic and Combinatorial
  Algorithms in GraphCombinations.jl

  Pure Lean 4 (Init only, no Mathlib, zero sorry, zero admit, zero custom axioms).

  Sections:
    0. Finite Enumeration & Counting Primitives (`FinEnum`)
    1. Permutation Groups, Coset Decomposition, Orbit-Stabilizer, BSGS Sifting,
       Z_2 Character Sifting, and Schreier's Lemma (`src/permutation_bsgs.jl`)
    2. Butler-Portugal Signed Double-Coset Canonicalization, Zero-Tensor Theorem,
       and Candidate-Pruning Soundness (`src/double_coset.jl`)
    3. McKay Canonical Construction Path (CCP) Exact Enumeration Theorem and
       Aut(X)-Orbit Reduction (`src/vertex_augmentation.jl`, `src/canonical_augmentation.jl`)
    4. Dynamic Edge-Edit Single-Edge Stabilizer Invariance, Unique-Multiplicity
       Fast Path, and Symmetry-Factor Ratio Cross-Multiplication Identity
       for Simple Edges, Multi-Edges, and Self-Loops (`src/dynamic_canonical.jl`)
-/

namespace GraphCombinationsAudit

-- ============================================================================
-- Section 0: Finite Enumeration & Counting Primitives
-- ============================================================================

structure Equiv (α : Type u) (β : Type v) where
  toFun : α → β
  invFun : β → α
  left_inv : ∀ a, invFun (toFun a) = a
  right_inv : ∀ b, toFun (invFun b) = b

def Equiv.symm (e : Equiv α β) : Equiv β α where
  toFun := e.invFun
  invFun := e.toFun
  left_inv := e.right_inv
  right_inv := e.left_inv

def Equiv.trans (e₁ : Equiv α β) (e₂ : Equiv β γ) : Equiv α γ where
  toFun a := e₂.toFun (e₁.toFun a)
  invFun c := e₁.invFun (e₂.invFun c)
  left_inv a := by simp [e₁.left_inv, e₂.left_inv]
  right_inv c := by simp [e₁.right_inv, e₂.right_inv]

/-- Duplicate-free list predicate. -/
inductive Nodup {α : Type u} : List α → Prop where
  | nil : Nodup []
  | cons {a : α} {l : List α} : a ∉ l → Nodup l → Nodup (a :: l)

theorem nodup_append {α : Type u} {l₁ l₂ : List α}
    (h₁ : Nodup l₁) (h₂ : Nodup l₂) (hdisj : ∀ a, a ∈ l₁ → a ∉ l₂) :
    Nodup (l₁ ++ l₂) := by
  induction h₁ with
  | nil => exact h₂
  | cons ha h₁' ih =>
    apply Nodup.cons
    · intro hmem
      rcases List.mem_append.mp hmem with h | h
      · exact ha h
      · exact hdisj _ (List.Mem.head _) h
    · exact ih (fun a hm => hdisj a (List.Mem.tail _ hm))

theorem nodup_map {α : Type u} {β : Type v} {f : α → β} {l : List α}
    (hinj : ∀ x y, f x = f y → x = y) (hl : Nodup l) : Nodup (l.map f) := by
  induction hl with
  | nil => exact Nodup.nil
  | cons ha hl' ih =>
    apply Nodup.cons
    · intro hmem
      rcases List.mem_map.mp hmem with ⟨x, hx, hfx⟩
      have := hinj _ _ hfx
      subst this
      exact ha hx
    · exact ih

theorem nodup_filter {α : Type u} (p : α → Bool) {l : List α} (hl : Nodup l) :
    Nodup (l.filter p) := by
  induction hl with
  | nil => exact Nodup.nil
  | cons ha hl' ih =>
    simp only [List.filter]
    split
    · apply Nodup.cons
      · intro hmem
        exact ha (List.mem_filter.mp hmem).1
      · exact ih
    · exact ih

theorem nodup_flatMap {α : Type u} {β : Type v} {l : List α} {f : α → List β}
    (hl : Nodup l)
    (hf : ∀ a ∈ l, Nodup (f a))
    (hdisj : ∀ a₁ ∈ l, ∀ a₂ ∈ l, a₁ ≠ a₂ → ∀ b, b ∈ f a₁ → b ∉ f a₂) :
    Nodup (l.flatMap f) := by
  induction hl with
  | nil => exact Nodup.nil
  | cons ha hl' ih =>
    rename_i a l'
    simp only [List.flatMap_cons]
    apply nodup_append
    · exact hf a (List.Mem.head _)
    · exact ih (fun x hm => hf x (List.Mem.tail _ hm))
        (fun a₁ h₁ a₂ h₂ hne => hdisj a₁ (List.Mem.tail _ h₁) a₂ (List.Mem.tail _ h₂) hne)
    · intro b hb1 hb2
      rcases List.mem_flatMap.mp hb2 with ⟨a₂, ha₂, hba₂⟩
      have hne : a ≠ a₂ := fun heq => ha (heq ▸ ha₂)
      exact hdisj a (List.Mem.head _) a₂ (List.Mem.tail _ ha₂) hne b hb1 hba₂

/-- Pigeonhole / length bound for a duplicate-free list contained in another list. -/
theorem length_le_of_nodup_subset {α : Type u} [DecidableEq α] {l₁ l₂ : List α}
    (hnd : Nodup l₁) (hsub : ∀ x, x ∈ l₁ → x ∈ l₂) : l₁.length ≤ l₂.length := by
  induction hnd generalizing l₂ with
  | nil => exact Nat.zero_le _
  | cons ha hnd' ih =>
    rename_i a l₁'
    have ha_in : a ∈ l₂ := hsub a (List.Mem.head _)
    let l₂' := l₂.erase a
    have hsub' : ∀ x, x ∈ l₁' → x ∈ l₂' := by
      intro x hx
      have hne : x ≠ a := fun h => ha (h ▸ hx)
      exact (List.mem_erase_of_ne hne).mpr (hsub x (List.Mem.tail _ hx))
    have hlen_ih : l₁'.length ≤ l₂'.length := ih hsub'
    have hlen_er : l₂'.length + 1 = l₂.length := by
      have her : l₂'.length = l₂.length - 1 := List.length_erase_of_mem ha_in
      have hpos : 0 < l₂.length := List.length_pos_of_mem ha_in
      omega
    simp only [List.length_cons]
    omega

/-- Exhaustive duplicate-free enumeration of a finite type. -/
structure FinEnum (α : Type u) where
  elems : List α
  nodup : Nodup elems
  complete : ∀ a : α, a ∈ elems

def FinEnum.card {α : Type u} (fe : FinEnum α) : Nat := fe.elems.length

theorem FinEnum.card_eq_of_equiv {α : Type u} {β : Type v}
    [DecidableEq α] [DecidableEq β]
    (feα : FinEnum α) (feβ : FinEnum β) (e : Equiv α β) :
    feα.card = feβ.card := by
  have h1 : feα.elems.length ≤ feβ.elems.length := by
    have hmap : Nodup (feα.elems.map e.toFun) :=
      nodup_map (fun x y h => by
        have := congrArg e.invFun h
        simpa [e.left_inv] using this) feα.nodup
    have hsub : ∀ b, b ∈ feα.elems.map e.toFun → b ∈ feβ.elems := fun b _ => feβ.complete b
    have hle := length_le_of_nodup_subset hmap hsub
    simpa [List.length_map] using hle
  have h2 : feβ.elems.length ≤ feα.elems.length := by
    have hmap : Nodup (feβ.elems.map e.invFun) :=
      nodup_map (fun x y h => by
        have := congrArg e.toFun h
        simpa [e.right_inv] using this) feβ.nodup
    have hsub : ∀ a, a ∈ feβ.elems.map e.invFun → a ∈ feα.elems := fun a _ => feα.complete a
    have hle := length_le_of_nodup_subset hmap hsub
    simpa [List.length_map] using hle
  exact Nat.le_antisymm h1 h2

def FinEnum.prod {α : Type u} {β : Type v} (feα : FinEnum α) (feβ : FinEnum β) :
    FinEnum (α × β) where
  elems := feα.elems.flatMap (fun a => feβ.elems.map (fun b => (a, b)))
  nodup := by
    apply nodup_flatMap feα.nodup
    · intro a _
      exact nodup_map (fun x y h => (Prod.mk.inj h).2) feβ.nodup
    · intro a₁ _ a₂ _ hne p hp1 hp2
      rcases List.mem_map.mp hp1 with ⟨b₁, _, rfl⟩
      rcases List.mem_map.mp hp2 with ⟨b₂, _, heq⟩
      exact hne (Prod.mk.inj heq).1.symm
  complete := fun ⟨a, b⟩ => by
    rw [List.mem_flatMap]
    exact ⟨a, feα.complete a, List.mem_map.mpr ⟨b, feβ.complete b, rfl⟩⟩

theorem length_flatMap_const {α : Type u} {β : Type v} (l : List α) (f : α → List β) (k : Nat)
    (hk : ∀ a, (f a).length = k) : (l.flatMap f).length = l.length * k := by
  induction l with
  | nil => simp
  | cons a l' ih =>
    simp only [List.flatMap_cons, List.length_append, List.length_cons, hk a, ih]
    rw [Nat.add_mul, Nat.one_mul, Nat.add_comm]

theorem FinEnum.card_prod {α : Type u} {β : Type v} (feα : FinEnum α) (feβ : FinEnum β) :
    (FinEnum.prod feα feβ).card = feα.card * feβ.card := by
  simp only [FinEnum.card, FinEnum.prod]
  exact length_flatMap_const feα.elems _ feβ.elems.length (fun _ => by simp)

/-- Enumerate a decidable subtype of a finite type. -/
def FinEnum.subtype {α : Type u} (fe : FinEnum α) (P : α → Prop) [DecidablePred P] :
    FinEnum { a : α // P a } where
  elems := (fe.elems.filter (fun a => decide (P a))).attach.map (fun ⟨a, ha⟩ =>
    ⟨a, of_decide_eq_true (List.mem_filter.mp ha).2⟩)
  nodup := by
    have hnd_filt : Nodup (fe.elems.filter (fun a => decide (P a))) :=
      nodup_filter _ fe.nodup
    have hnd_att : ∀ {l : List α}, Nodup l → Nodup l.attach := by
      intro l hl
      induction hl with
      | nil => exact Nodup.nil
      | cons ha hl' ih =>
        rw [List.attach_cons]
        apply Nodup.cons
        · intro hmem
          rcases List.mem_map.mp hmem with ⟨⟨x, hx⟩, _, heq⟩
          have : x = _ := congrArg Subtype.val heq
          subst this
          exact ha hx
        · exact nodup_map (fun ⟨x, _⟩ ⟨y, _⟩ h => by
            cases h; rfl) ih
    exact nodup_map (fun ⟨x, _⟩ ⟨y, _⟩ h => by
      have : x = y := congrArg Subtype.val h
      subst this; rfl) (hnd_att hnd_filt)
  complete := fun ⟨a, ha⟩ => by
    have hmem : a ∈ fe.elems.filter (fun a => decide (P a)) :=
      List.mem_filter.mpr ⟨fe.complete a, decide_eq_true ha⟩
    rw [List.mem_map]
    exact ⟨⟨a, hmem⟩, List.mem_attach _ _, rfl⟩

/-- `Fin n` is finitely enumerable. -/
def FinEnum.fin (n : Nat) : FinEnum (Fin n) := by
  induction n with
  | zero =>
    exact ⟨[], Nodup.nil, fun a => Fin.elim0 a⟩
  | succ k ih =>
    let elems : List (Fin (k + 1)) := ⟨0, Nat.zero_lt_succ k⟩ :: ih.elems.map Fin.succ
    refine ⟨elems, ?_, ?_⟩
    · apply Nodup.cons
      · intro hmem
        rcases List.mem_map.mp hmem with ⟨x, _, hx⟩
        exact Fin.succ_ne_zero x hx
      · exact nodup_map (fun x y h => Fin.succ_inj.mp h) ih.nodup
    · intro a
      refine Fin.cases ?_ ?_ a
      · exact List.Mem.head _
      · intro i
        exact List.Mem.tail _ (List.mem_map.mpr ⟨i, ih.complete i, rfl⟩)

/-- Functions `Fin n → α` are finitely enumerable when `α` is. -/
def FinEnum.funFin {α : Type u} (feα : FinEnum α) : (n : Nat) → FinEnum (Fin n → α)
  | 0 =>
    { elems := [fun i => Fin.elim0 i]
      nodup := Nodup.cons (by simp) Nodup.nil
      complete := fun f => by
        have : f = (fun i => Fin.elim0 i) := funext (fun i => Fin.elim0 i)
        rw [this]
        exact List.Mem.head _ }
  | k + 1 =>
    let prev := FinEnum.funFin feα k
    let consF (a : α) (f : Fin k → α) : Fin (k + 1) → α :=
      Fin.cases a f
    { elems := feα.elems.flatMap (fun a => prev.elems.map (fun f => consF a f))
      nodup := by
        apply nodup_flatMap feα.nodup
        · intro a _
          apply nodup_map _ prev.nodup
          intro f₁ f₂ h
          funext i
          have := congrFun h (Fin.succ i)
          simpa [consF] using this
        · intro a₁ _ a₂ _ hne g hg1 hg2
          rcases List.mem_map.mp hg1 with ⟨f₁, _, rfl⟩
          rcases List.mem_map.mp hg2 with ⟨f₂, _, heq⟩
          have := congrFun heq ⟨0, Nat.zero_lt_succ k⟩
          simp [consF] at this
          exact hne this.symm
      complete := fun f => by
        rw [List.mem_flatMap]
        refine ⟨f ⟨0, Nat.zero_lt_succ k⟩, feα.complete _, ?_⟩
        rw [List.mem_map]
        refine ⟨fun i => f (Fin.succ i), prev.complete _, ?_⟩
        funext i
        refine Fin.cases ?_ ?_ i
        · rfl
        · intro j; rfl }

/-- Helper: decidable universal quantification over `Fin n`. -/
def decAllFin : (n : Nat) → (P : Fin n → Prop) → (∀ i, Decidable (P i)) → Decidable (∀ i : Fin n, P i)
  | 0, _, _ => isTrue (fun i => Fin.elim0 i)
  | k + 1, P, dec =>
    match dec ⟨0, Nat.zero_lt_succ k⟩, decAllFin k (fun i => P (Fin.succ i)) (fun i => dec (Fin.succ i)) with
    | isTrue h0, isTrue hs =>
      isTrue (fun i => Fin.cases h0 hs i)
    | isFalse h0, _ =>
      isFalse (fun h => h0 (h ⟨0, Nat.zero_lt_succ k⟩))
    | _, isFalse hs =>
      isFalse (fun h => hs (fun i => h (Fin.succ i)))

instance instDecidableForallFin {n : Nat} (P : Fin n → Prop) [dp : DecidablePred P] :
    Decidable (∀ i : Fin n, P i) := decAllFin n P dp

def decExistsFin : (n : Nat) → (P : Fin n → Prop) → (∀ i, Decidable (P i)) → Decidable (∃ i : Fin n, P i)
  | 0, _, _ => isFalse (fun ⟨i, _⟩ => Fin.elim0 i)
  | k + 1, P, dec =>
    match dec ⟨0, Nat.zero_lt_succ k⟩, decExistsFin k (fun i => P (Fin.succ i)) (fun i => dec (Fin.succ i)) with
    | isTrue h0, _ => isTrue ⟨⟨0, Nat.zero_lt_succ k⟩, h0⟩
    | _, isTrue hs => isTrue (by rcases hs with ⟨i, hi⟩; exact ⟨Fin.succ i, hi⟩)
    | isFalse h0, isFalse hs =>
      isFalse (fun ⟨i, hi⟩ => Fin.cases h0 (fun j hj => hs ⟨j, hj⟩) i hi)

instance instDecidableExistsFin {n : Nat} (P : Fin n → Prop) [dp : DecidablePred P] :
    Decidable (∃ i : Fin n, P i) := decExistsFin n P dp

-- ============================================================================
-- Section 1: Permutation Groups, Orbit-Stabilizer, BSGS Sifting & Schreier
--            (Models `src/permutation_bsgs.jl`)
-- ============================================================================

/-- Finite permutation on `Fin n` (standard left-action composition `(p * q)(x) = p(q(x))`). -/
structure Perm (n : Nat) where
  toFun : Fin n → Fin n
  invFun : Fin n → Fin n
  left_inv : ∀ x, invFun (toFun x) = x
  right_inv : ∀ x, toFun (invFun x) = x

theorem Perm.ext {n : Nat} {p q : Perm n} (h : ∀ x, p.toFun x = q.toFun x) : p = q := by
  have hto : p.toFun = q.toFun := funext h
  have hinv : p.invFun = q.invFun := by
    funext y
    have h1 : q.toFun (p.invFun y) = y := by
      rw [← hto]; exact p.right_inv y
    calc
      p.invFun y = q.invFun (q.toFun (p.invFun y)) := (q.left_inv _).symm
      _ = q.invFun y := by rw [h1]
  cases p; cases q
  simp only [mk.injEq]
  exact ⟨hto, hinv⟩

instance instDecidableEqPerm {n : Nat} : DecidableEq (Perm n) := fun p q =>
  if h : ∀ x : Fin n, p.toFun x = q.toFun x then
    isTrue (Perm.ext h)
  else
    isFalse (fun hpq => h (fun x => by rw [hpq]))

def Perm.one {n : Nat} : Perm n where
  toFun x := x
  invFun x := x
  left_inv _ := rfl
  right_inv _ := rfl

def Perm.mul {n : Nat} (p q : Perm n) : Perm n where
  toFun x := p.toFun (q.toFun x)
  invFun x := q.invFun (p.invFun x)
  left_inv x := by simp [p.left_inv, q.left_inv]
  right_inv x := by simp [p.right_inv, q.right_inv]

def Perm.inv {n : Nat} (p : Perm n) : Perm n where
  toFun := p.invFun
  invFun := p.toFun
  left_inv := p.right_inv
  right_inv := p.left_inv

instance {n : Nat} : One (Perm n) := ⟨Perm.one⟩
instance {n : Nat} : Mul (Perm n) := ⟨Perm.mul⟩

@[simp] theorem Perm.one_apply {n : Nat} (x : Fin n) : (1 : Perm n).toFun x = x := rfl
@[simp] theorem Perm.mul_apply {n : Nat} (p q : Perm n) (x : Fin n) :
    (p * q).toFun x = p.toFun (q.toFun x) := rfl
@[simp] theorem Perm.inv_apply {n : Nat} (p : Perm n) (x : Fin n) :
    p.inv.toFun x = p.invFun x := rfl

theorem Perm.mul_assoc {n : Nat} (p q r : Perm n) : (p * q) * r = p * (q * r) :=
  Perm.ext (fun _ => rfl)

theorem Perm.one_mul {n : Nat} (p : Perm n) : (1 : Perm n) * p = p :=
  Perm.ext (fun _ => rfl)

theorem Perm.mul_one {n : Nat} (p : Perm n) : p * (1 : Perm n) = p :=
  Perm.ext (fun _ => rfl)

theorem Perm.inv_mul_cancel {n : Nat} (p : Perm n) : p.inv * p = 1 :=
  Perm.ext (fun x => p.left_inv x)

theorem Perm.mul_inv_cancel {n : Nat} (p : Perm n) : p * p.inv = 1 :=
  Perm.ext (fun x => p.right_inv x)

theorem Perm.inv_inv {n : Nat} (p : Perm n) : p.inv.inv = p :=
  Perm.ext (fun _ => rfl)

theorem Perm.inv_mul {n : Nat} (p q : Perm n) : (p * q).inv = q.inv * p.inv :=
  Perm.ext (fun _ => rfl)

theorem Perm.inv_one {n : Nat} : (1 : Perm n).inv = 1 :=
  Perm.ext (fun _ => rfl)

theorem Perm.mul_left_cancel {n : Nat} {p q r : Perm n} (h : p * q = p * r) : q = r := by
  have h1 := congrArg (p.inv * ·) h
  rw [← Perm.mul_assoc, ← Perm.mul_assoc, Perm.inv_mul_cancel, Perm.one_mul, Perm.one_mul] at h1
  exact h1

theorem Perm.mul_right_cancel {n : Nat} {p q r : Perm n} (h : q * p = r * p) : q = r := by
  have h1 := congrArg (· * p.inv) h
  rw [Perm.mul_assoc, Perm.mul_assoc, Perm.mul_inv_cancel, Perm.mul_one, Perm.mul_one] at h1
  exact h1

theorem Perm.injective {n : Nat} (p : Perm n) {x y : Fin n} (h : p.toFun x = p.toFun y) :
    x = y := by
  have := congrArg p.invFun h
  simpa [p.left_inv] using this

/-- Construct a `Perm n` from a bijective function `Fin n → Fin n` using finite search for inverse. -/
def findPreimage {n : Nat} (f : Fin n → Fin n) (y : Fin n) : Option (Fin n) :=
  (FinEnum.fin n).elems.find? (fun x => decide (f x = y))

theorem findPreimage_some {n : Nat} (f : Fin n → Fin n) (y : Fin n)
    (hsurj : ∀ y : Fin n, ∃ x : Fin n, f x = y) :
    ∃ x, findPreimage f y = some x ∧ f x = y := by
  rcases hsurj y with ⟨x₀, hx₀⟩
  have hne : findPreimage f y ≠ none := by
    intro hnone
    have hall := List.find?_eq_none.mp hnone
    have hmem := (FinEnum.fin n).complete x₀
    have := hall x₀ hmem
    simp [hx₀] at this
  cases hfind : findPreimage f y with
  | none => exact absurd hfind hne
  | some x =>
    have hpred := List.find?_some hfind
    exact ⟨x, rfl, of_decide_eq_true hpred⟩

theorem findPreimage_eq_some {n : Nat} {f : Fin n → Fin n} {y x : Fin n}
    (h : findPreimage f y = some x) : f x = y := by
  have hpred : decide (f x = y) = true :=
    List.find?_some (p := fun z => decide (f z = y)) h
  exact of_decide_eq_true hpred

def Perm.ofBijective {n : Nat} (f : Fin n → Fin n)
    (hinj : ∀ x y, f x = f y → x = y)
    (hsurj : ∀ y, ∃ x, f x = y) : Perm n where
  toFun := f
  invFun y :=
    match h : findPreimage f y with
    | some x => x
    | none =>
      have hcontra : False := by
        rcases findPreimage_some f y hsurj with ⟨_, hx, _⟩
        rw [h] at hx; cases hx
      hcontra.elim
  left_inv x := by
    dsimp only
    split
    · rename_i x' hfind
      exact hinj x' x (findPreimage_eq_some hfind)
    · rename_i hnone
      rcases findPreimage_some f (f x) hsurj with ⟨_, hx', _⟩
      rw [hnone] at hx'; cases hx'
  right_inv y := by
    dsimp only
    split
    · rename_i x' hfind
      exact findPreimage_eq_some hfind
    · rename_i hnone
      rcases findPreimage_some f y hsurj with ⟨_, hx', _⟩
      rw [hnone] at hx'; cases hx'

/-- `Perm n` is finitely enumerable! -/
def FinEnum.perm (n : Nat) : FinEnum (Perm n) :=
  let IsBij (f : Fin n → Fin n) : Prop :=
    (∀ x y, f x = f y → x = y) ∧ (∀ y, ∃ x, f x = y)
  let feFuns := FinEnum.funFin (FinEnum.fin n) n
  let feBij := FinEnum.subtype feFuns IsBij
  { elems := feBij.elems.map (fun ⟨f, hf⟩ => Perm.ofBijective f hf.1 hf.2)
    nodup := by
      apply nodup_map _ feBij.nodup
      intro ⟨f₁, hf₁⟩ ⟨f₂, hf₂⟩ h
      have hf : f₁ = f₂ := funext (fun x => congrArg (fun p => p.toFun x) h)
      subst hf; rfl
    complete := fun p => by
      rw [List.mem_map]
      have hbij : IsBij p.toFun :=
        ⟨fun x y h => p.injective h, fun y => ⟨p.invFun y, p.right_inv y⟩⟩
      refine ⟨⟨p.toFun, hbij⟩, feBij.complete _, ?_⟩
      exact Perm.ext (fun _ => rfl) }

/-- A subgroup of `Sym(n)`. -/
structure Subgroup (n : Nat) where
  mem : Perm n → Prop
  one_mem : mem 1
  mul_mem : ∀ {p q}, mem p → mem q → mem (p * q)
  inv_mem : ∀ {p}, mem p → mem p.inv

/-- Orbit of point `β` under subgroup `G`. -/
def Orbit {n : Nat} (G : Subgroup n) (β : Fin n) (x : Fin n) : Prop :=
  ∃ g : Perm n, G.mem g ∧ g.toFun β = x

theorem orbit_self {n : Nat} (G : Subgroup n) (β : Fin n) : Orbit G β β :=
  ⟨1, G.one_mem, rfl⟩

theorem orbit_act {n : Nat} {G : Subgroup n} {β x : Fin n} {g : Perm n}
    (hg : G.mem g) (hx : Orbit G β x) : Orbit G β (g.toFun x) := by
  rcases hx with ⟨h, hh, rfl⟩
  exact ⟨g * h, G.mul_mem hg hh, rfl⟩

/-- Pointwise stabilizer of `β` in `G`. -/
def Stab {n : Nat} (G : Subgroup n) (β : Fin n) : Subgroup n where
  mem g := G.mem g ∧ g.toFun β = β
  one_mem := ⟨G.one_mem, rfl⟩
  mul_mem hp hq := ⟨G.mul_mem hp.1 hq.1, by simp [hp.2, hq.2]⟩
  inv_mem {p} hp := ⟨G.inv_mem hp.1, by
    have h1 := congrArg p.invFun hp.2
    simpa [Perm.inv_apply, p.left_inv] using h1.symm⟩

/-- Schreier transversal for `Orbit G β`: chooses `u(x) ∈ G` with `u(x)(β) = x`. -/
structure Transversal {n : Nat} (G : Subgroup n) (β : Fin n) where
  rep : Fin n → Perm n
  rep_mem : ∀ x, Orbit G β x → G.mem (rep x)
  rep_eval : ∀ x, Orbit G β x → (rep x).toFun β = x
  rep_root : rep β = 1

/-- Theorem 1.1: Coset decomposition existence (`g = u(g(β)) * h` with `h ∈ Stab G β`). -/
theorem transversal_decomp_exists {n : Nat} {G : Subgroup n} {β : Fin n}
    (T : Transversal G β) {g : Perm n} (hg : G.mem g) :
    let x := g.toFun β
    let h := (T.rep x).inv * g
    Orbit G β x ∧ (Stab G β).mem h ∧ g = T.rep x * h := by
  have hx : Orbit G β (g.toFun β) := ⟨g, hg, rfl⟩
  have hu : G.mem (T.rep (g.toFun β)) := T.rep_mem _ hx
  have hev : (T.rep (g.toFun β)).toFun β = g.toFun β := T.rep_eval _ hx
  refine ⟨hx, ⟨G.mul_mem (G.inv_mem hu) hg, ?_⟩, ?_⟩
  · simp only [Perm.mul_apply, Perm.inv_apply]
    calc
      (T.rep (g.toFun β)).invFun (g.toFun β)
        = (T.rep (g.toFun β)).invFun ((T.rep (g.toFun β)).toFun β) := congrArg _ hev.symm
      _ = β := (T.rep (g.toFun β)).left_inv β
  · rw [← Perm.mul_assoc, Perm.mul_inv_cancel, Perm.one_mul]

/-- Theorem 1.2: Uniqueness of Schreier coset decomposition. -/
theorem transversal_decomp_unique {n : Nat} {G : Subgroup n} {β : Fin n}
    (T : Transversal G β) {x₁ x₂ : Fin n} {h₁ h₂ : Perm n}
    (hx₁ : Orbit G β x₁) (hx₂ : Orbit G β x₂)
    (hh₁ : (Stab G β).mem h₁) (hh₂ : (Stab G β).mem h₂)
    (heq : T.rep x₁ * h₁ = T.rep x₂ * h₂) :
    x₁ = x₂ ∧ h₁ = h₂ := by
  have hβ := congrArg (fun p => p.toFun β) heq
  simp only [Perm.mul_apply, hh₁.2, hh₂.2, T.rep_eval x₁ hx₁, T.rep_eval x₂ hx₂] at hβ
  subst hβ
  exact ⟨rfl, Perm.mul_left_cancel heq⟩

/-- Theorem 1.3: Explicit Orbit-Stabilizer bijection `G ≃ Orbit(G, β) × Stab_G(β)`. -/
def transversal_equiv {n : Nat} {G : Subgroup n} {β : Fin n} (T : Transversal G β) :
    Equiv { g : Perm n // G.mem g }
          ({ x : Fin n // Orbit G β x } × { h : Perm n // (Stab G β).mem h }) where
  toFun g :=
    let d := transversal_decomp_exists T g.property
    (⟨g.val.toFun β, d.1⟩, ⟨(T.rep (g.val.toFun β)).inv * g.val, d.2.1⟩)
  invFun p :=
    ⟨T.rep p.1.val * p.2.val, G.mul_mem (T.rep_mem p.1.val p.1.property) p.2.property.1⟩
  left_inv g := by
    apply Subtype.ext
    dsimp only
    rw [← Perm.mul_assoc, Perm.mul_inv_cancel, Perm.one_mul]
  right_inv p := by
    rcases p with ⟨⟨x, hx⟩, ⟨h, hh⟩⟩
    have hmul : (T.rep x * h).toFun β = x := by
      simp [Perm.mul_apply, hh.2, T.rep_eval x hx]
    apply Prod.ext
    · apply Subtype.ext
      exact hmul
    · apply Subtype.ext
      dsimp only
      rw [hmul, ← Perm.mul_assoc, Perm.inv_mul_cancel, Perm.one_mul]

-- General finite group action orbit-stabilizer counting (reused in Section 4 for edge orbits!)

structure PermAction (n : Nat) (X : Type u) where
  act : Perm n → X → X
  act_one : ∀ x, act 1 x = x
  act_mul : ∀ p q x, act (p * q) x = act p (act q x)

def ActionOrbit {n : Nat} {X : Type u} (A : PermAction n X) (G : Subgroup n) (e x : X) : Prop :=
  ∃ g : Perm n, G.mem g ∧ A.act g e = x

def ActionStab {n : Nat} {X : Type u} (A : PermAction n X) (G : Subgroup n) (e : X) : Subgroup n where
  mem g := G.mem g ∧ A.act g e = e
  one_mem := ⟨G.one_mem, A.act_one e⟩
  mul_mem hp hq := ⟨G.mul_mem hp.1 hq.1, by rw [A.act_mul, hq.2, hp.2]⟩
  inv_mem {p} hp := ⟨G.inv_mem hp.1, by
    have h1 : A.act p.inv (A.act p e) = e := by rw [← A.act_mul, Perm.inv_mul_cancel, A.act_one]
    rw [hp.2] at h1
    exact h1⟩

/-- Constructive choice of transversal for any finite group action via `FinEnum.perm`. -/
def actionTransversal {n : Nat} {X : Type u} [DecidableEq X]
    (A : PermAction n X) (G : Subgroup n) [DecidablePred G.mem] (e : X)
    (x : { y : X // ActionOrbit A G e y }) : { g : Perm n // G.mem g ∧ A.act g e = x.val } :=
  let candidates := (FinEnum.perm n).elems.filter (fun g => decide (G.mem g ∧ A.act g e = x.val))
  match h : candidates.head? with
  | some g =>
    have hmem : g ∈ candidates := List.mem_of_head? h
    ⟨g, of_decide_eq_true (List.mem_filter.mp hmem).2⟩
  | none =>
    have hcontra : False := by
      rcases x.property with ⟨g₀, hg₀, heq⟩
      have hmem : g₀ ∈ candidates :=
        List.mem_filter.mpr ⟨(FinEnum.perm n).complete g₀, decide_eq_true ⟨hg₀, heq⟩⟩
      cases hc : candidates with
      | nil => rw [hc] at hmem; cases hmem
      | cons hd tl => rw [hc] at h; cases h
    hcontra.elim

/-- General Orbit-Stabilizer bijection for any `PermAction`. -/
def action_orbit_stabilizer_equiv {n : Nat} {X : Type u} [DecidableEq X]
    (A : PermAction n X) (G : Subgroup n) [DecidablePred G.mem] (e : X) :
    Equiv { g : Perm n // G.mem g }
          ({ y : X // ActionOrbit A G e y } × { h : Perm n // (ActionStab A G e).mem h }) :=
  let u (y : { y : X // ActionOrbit A G e y }) := actionTransversal A G e y
  { toFun g :=
      let y : { y : X // ActionOrbit A G e y } := ⟨A.act g.val e, ⟨g.val, g.property, rfl⟩⟩
      let uy := u y
      let h := uy.val.inv * g.val
      have hh : (ActionStab A G e).mem h := by
        refine ⟨G.mul_mem (G.inv_mem uy.property.1) g.property, ?_⟩
        rw [A.act_mul]
        have h1 : A.act uy.val.inv (A.act uy.val e) = e := by
          rw [← A.act_mul, Perm.inv_mul_cancel, A.act_one]
        rw [uy.property.2] at h1
        exact h1
      (y, ⟨h, hh⟩)
    invFun p :=
      let uy := u p.1
      ⟨uy.val * p.2.val, G.mul_mem uy.property.1 p.2.property.1⟩
    left_inv g := by
      apply Subtype.ext
      dsimp only
      rw [← Perm.mul_assoc, Perm.mul_inv_cancel, Perm.one_mul]
    right_inv p := by
      rcases p with ⟨y, ⟨h, hh⟩⟩
      dsimp only
      have hact : A.act ((u y).val * h) e = y.val := by
        rw [A.act_mul, hh.2, (u y).property.2]
      have hy_eq :
          (⟨A.act ((u y).val * h) e, ⟨(u y).val * h, G.mul_mem (u y).property.1 hh.1, rfl⟩⟩ :
            { z : X // ActionOrbit A G e z }) = y :=
        Subtype.ext hact
      apply Prod.ext
      · exact hy_eq
      · apply Subtype.ext
        dsimp only
        have hu_eq :
            (u ⟨A.act ((u y).val * h) e, ⟨(u y).val * h, G.mul_mem (u y).property.1 hh.1, rfl⟩⟩).val =
            (u y).val := congrArg (fun z => (u z).val) hy_eq
        rw [hu_eq, ← Perm.mul_assoc, Perm.inv_mul_cancel, Perm.one_mul] }

/-- Decidable orbit membership for any finite group action. -/
instance instDecidableActionOrbit {n : Nat} {X : Type u} [DecidableEq X]
    (A : PermAction n X) (G : Subgroup n) [DecidablePred G.mem] (e : X) :
    DecidablePred (ActionOrbit A G e) := fun y =>
  if h : ((FinEnum.perm n).elems.any (fun g => decide (G.mem g ∧ A.act g e = y))) = true then
    isTrue (by
      rcases List.any_eq_true.mp h with ⟨g, _, hpred⟩
      exact ⟨g, of_decide_eq_true hpred⟩)
  else
    isFalse (fun ⟨g, hg, heq⟩ => by
      have htrue : ((FinEnum.perm n).elems.any (fun g => decide (G.mem g ∧ A.act g e = y))) = true :=
        List.any_eq_true.mpr ⟨g, (FinEnum.perm n).complete g, decide_eq_true ⟨hg, heq⟩⟩
      exact h htrue)

instance instDecidableActionStab {n : Nat} {X : Type u} [DecidableEq X]
    (A : PermAction n X) (G : Subgroup n) [DecidablePred G.mem] (e : X) :
    DecidablePred (ActionStab A G e).mem := fun g =>
  inferInstanceAs (Decidable (G.mem g ∧ A.act g e = e))

/-- Exact finite cardinality of a decidable subgroup of `Sym(n)`. -/
def subgroupCard {n : Nat} (G : Subgroup n) [DecidablePred G.mem] : Nat :=
  (FinEnum.subtype (FinEnum.perm n) G.mem).card

/-- Exact finite cardinality of an orbit under a finite group action. -/
def actionOrbitCard {n : Nat} {X : Type u} [DecidableEq X] (feX : FinEnum X)
    (A : PermAction n X) (G : Subgroup n) [DecidablePred G.mem] (e : X) : Nat :=
  (FinEnum.subtype feX (ActionOrbit A G e)).card

/-- Theorem 1.4: Exact Finite Orbit-Stabilizer Counting Formula:
    `|G| = |Orb_G(e)| * |Stab_G(e)|`. -/
theorem orbit_stabilizer_card {n : Nat} {X : Type u} [DecidableEq X] (feX : FinEnum X)
    (A : PermAction n X) (G : Subgroup n) [DecidablePred G.mem] (e : X) :
    subgroupCard G = actionOrbitCard feX A G e * subgroupCard (ActionStab A G e) := by
  have hcard := FinEnum.card_eq_of_equiv
    (FinEnum.subtype (FinEnum.perm n) G.mem)
    (FinEnum.prod (FinEnum.subtype feX (ActionOrbit A G e))
                  (FinEnum.subtype (FinEnum.perm n) (ActionStab A G e).mem))
    (action_orbit_stabilizer_equiv A G e)
  rw [FinEnum.card_prod] at hcard
  exact hcard

-- --- BSGS Chain & Sifting Soundness ---

/-- Certified Base and Strong Generating Set (BSGS) stabilizer chain.
    Each level stores a base point `β`, a certified orbit membership oracle `inOrbit`,
    and a Schreier transversal `T` for `Orbit G β`.
    The terminal `nil` level certifies that the pointwise stabilizer of the full base is `{1}`. -/
inductive BSGSChain {n : Nat} : Subgroup n → List (Fin n) → Type where
  | nil {G : Subgroup n} (htriv : ∀ g, G.mem g → g = 1) : BSGSChain G []
  | cons {G : Subgroup n} {bs : List (Fin n)} (β : Fin n)
      (inOrbit : Fin n → Bool)
      (inOrbit_iff : ∀ x, inOrbit x = true ↔ Orbit G β x)
      (T : Transversal G β)
      (rest : BSGSChain (Stab G β) bs) : BSGSChain G (β :: bs)

/-- BSGS sifting procedure: strips `g` through the stabilizer chain using Schreier transversals. -/
def bsgsSift {n : Nat} {G : Subgroup n} {bs : List (Fin n)} :
    BSGSChain G bs → Perm n → Option (Perm n)
  | BSGSChain.nil _, g => some g
  | BSGSChain.cons β inOrbit _ T rest, g =>
    let x := g.toFun β
    if inOrbit x then
      bsgsSift rest ((T.rep x).inv * g)
    else
      none

/-- Theorem 1.5: BSGS Sifting Soundness & Completeness:
    `bsgsSift chain g = some 1 ↔ G.mem g`. -/
theorem bsgs_sift_iff_mem {n : Nat} {G : Subgroup n} {bs : List (Fin n)}
    (chain : BSGSChain G bs) (g : Perm n) :
    bsgsSift chain g = some 1 ↔ G.mem g := by
  induction chain generalizing g with
  | nil htriv =>
    rename_i G'
    simp only [bsgsSift, Option.some.injEq]
    constructor
    · intro h; rw [h]; exact G'.one_mem
    · intro h; exact htriv g h
  | cons β inOrbit inOrbit_iff T rest ih =>
    rename_i G' bs'
    simp only [bsgsSift]
    cases horb : inOrbit (g.toFun β) with
    | false =>
      simp only [Bool.false_eq_true, ↓reduceIte, reduceCtorEq, false_iff]
      intro hg
      have htrue := (inOrbit_iff (g.toFun β)).mpr ⟨g, hg, rfl⟩
      rw [horb] at htrue
      cases htrue
    | true =>
      simp only [↓reduceIte]
      have hx : Orbit G' β (g.toFun β) := (inOrbit_iff (g.toFun β)).mp horb
      have hu : G'.mem (T.rep (g.toFun β)) := T.rep_mem (g.toFun β) hx
      rw [ih]
      constructor
      · intro hstab
        have hmul := G'.mul_mem hu hstab.1
        rwa [← Perm.mul_assoc, Perm.mul_inv_cancel, Perm.one_mul] at hmul
      · intro hg
        exact (transversal_decomp_exists T hg).2.1

-- --- Z_2 Sign Character & Signed BSGS Sifting ---

/-- Multiplicative group `Z_2 = {+1, -1}`. -/
inductive Sign : Type where
  | pos : Sign
  | neg : Sign
  deriving DecidableEq, Repr

def Sign.mul : Sign → Sign → Sign
  | .pos, s => s
  | .neg, .pos => .neg
  | .neg, .neg => .pos

def Sign.toInt : Sign → Int
  | .pos => 1
  | .neg => -1

instance : One Sign := ⟨Sign.pos⟩
instance : Mul Sign := ⟨Sign.mul⟩

theorem Sign.mul_assoc (a b c : Sign) : (a * b) * c = a * (b * c) := by
  cases a <;> cases b <;> cases c <;> rfl

theorem Sign.mul_comm (a b : Sign) : a * b = b * a := by
  cases a <;> cases b <;> rfl

theorem Sign.one_mul (a : Sign) : (1 : Sign) * a = a := by
  cases a <;> rfl

theorem Sign.mul_one (a : Sign) : a * (1 : Sign) = a := by
  cases a <;> rfl

theorem Sign.mul_self (a : Sign) : a * a = 1 := by
  cases a <;> rfl

theorem Sign.toInt_mul (a b : Sign) : (a * b).toInt = a.toInt * b.toInt := by
  cases a <;> cases b <;> rfl

theorem Sign.eq_or_neg (a b : Sign) : a = b ∨ a * b = Sign.neg := by
  cases a <;> cases b <;> decide

/-- A `Z_2` character on a subgroup `G`. -/
structure IsCharacter {n : Nat} (G : Subgroup n) (χ : Perm n → Sign) : Prop where
  map_one : χ 1 = Sign.pos
  map_mul : ∀ {p q}, G.mem p → G.mem q → χ (p * q) = χ p * χ q

theorem IsCharacter.map_inv {n : Nat} {G : Subgroup n} {χ : Perm n → Sign}
    (hχ : IsCharacter G χ) {p : Perm n} (hp : G.mem p) : χ p.inv = χ p := by
  have h1 : χ (p.inv * p) = χ 1 := by rw [Perm.inv_mul_cancel]
  rw [hχ.map_mul (G.inv_mem hp) hp, hχ.map_one] at h1
  cases hpi : χ p.inv <;> cases hp' : χ p <;> simp_all [HMul.hMul, Mul.mul, Sign.mul]

/-- Signed BSGS sifting: accumulates the `Z_2` transversal signs along the base chain. -/
def bsgsSiftSign {n : Nat} {G : Subgroup n} {bs : List (Fin n)} (χ : Perm n → Sign) :
    BSGSChain G bs → Perm n → Option (Perm n × Sign)
  | BSGSChain.nil _, g => some (g, Sign.pos)
  | BSGSChain.cons β inOrbit _ T rest, g =>
    let x := g.toFun β
    if inOrbit x then
      match bsgsSiftSign χ rest ((T.rep x).inv * g) with
      | some (r, s) => some (r, χ (T.rep x) * s)
      | none => none
    else
      none

/-- Theorem 1.6: Signed BSGS Sifting Exactness:
    For any `g ∈ G` and consistent `Z_2` character `χ`, `bsgsSiftSign` recovers `(1, χ(g))`. -/
theorem bsgs_siftSign_eq {n : Nat} {G : Subgroup n} {bs : List (Fin n)}
    {χ : Perm n → Sign} (hχ : IsCharacter G χ)
    (chain : BSGSChain G bs) {g : Perm n} (hg : G.mem g) :
    bsgsSiftSign χ chain g = some (1, χ g) := by
  induction chain generalizing g with
  | nil htriv =>
    have h1 : g = 1 := htriv g hg
    subst h1
    simp [bsgsSiftSign, hχ.map_one]
  | cons β inOrbit inOrbit_iff T rest ih =>
    rename_i G' bs'
    have hx : Orbit G' β (g.toFun β) := ⟨g, hg, rfl⟩
    have horb : inOrbit (g.toFun β) = true := (inOrbit_iff _).mpr hx
    have hu : G'.mem (T.rep (g.toFun β)) := T.rep_mem _ hx
    have hdecomp := transversal_decomp_exists T hg
    have hstab : (Stab G' β).mem ((T.rep (g.toFun β)).inv * g) := hdecomp.2.1
    have hχ_stab : IsCharacter (Stab G' β) χ :=
      ⟨hχ.map_one, fun hp hq => hχ.map_mul hp.1 hq.1⟩
    simp only [bsgsSiftSign, horb, ↓reduceIte]
    rw [ih hχ_stab hstab]
    dsimp only
    have hsgn : χ (T.rep (g.toFun β)) * χ ((T.rep (g.toFun β)).inv * g) = χ g := by
      rw [← hχ.map_mul hu hstab.1, ← Perm.mul_assoc, Perm.mul_inv_cancel, Perm.one_mul]
    rw [hsgn]

-- --- Schreier's Lemma ---

/-- Subgroup generated by a predicate `S : Perm n → Prop`. -/
inductive InGen {n : Nat} (S : Perm n → Prop) : Perm n → Prop where
  | gen {s} : S s → InGen S s
  | one : InGen S 1
  | mul {p q} : InGen S p → InGen S q → InGen S (p * q)
  | inv {p} : InGen S p → InGen S p.inv

/-- Schreier generators for `Stab G β` using ONLY positive generators `s ∈ S`
    (matching `_builder_deterministic_closure!` in `src/permutation_bsgs.jl`!). -/
def SchreierGen {n : Nat} {G : Subgroup n} {β : Fin n}
    (T : Transversal G β) (S : Perm n → Prop) (h : Perm n) : Prop :=
  ∃ x : Fin n, ∃ s : Perm n, Orbit G β x ∧ S s ∧ h = (T.rep (s.toFun x)).inv * (s * T.rep x)

/-- Theorem 1.7a: Every Schreier generator belongs to `Stab G β`. -/
theorem schreier_gen_in_stab {n : Nat} {G : Subgroup n} {β : Fin n}
    (T : Transversal G β) {S : Perm n → Prop} (hSG : ∀ s, S s → G.mem s)
    {h : Perm n} (hh : SchreierGen T S h) : (Stab G β).mem h := by
  rcases hh with ⟨x, s, hx, hs, rfl⟩
  have hsg : G.mem s := hSG s hs
  have hux : G.mem (T.rep x) := T.rep_mem x hx
  have hsx : Orbit G β (s.toFun x) := orbit_act hsg hx
  have husx : G.mem (T.rep (s.toFun x)) := T.rep_mem _ hsx
  refine ⟨G.mul_mem (G.inv_mem husx) (G.mul_mem hsg hux), ?_⟩
  simp only [Perm.mul_apply, Perm.inv_apply]
  rw [T.rep_eval x hx]
  calc
    (T.rep (s.toFun x)).invFun (s.toFun x)
      = (T.rep (s.toFun x)).invFun ((T.rep (s.toFun x)).toFun β) :=
          congrArg _ (T.rep_eval (s.toFun x) hsx).symm
    _ = β := (T.rep (s.toFun x)).left_inv β

/-- Theorem 1.7b (Schreier's Lemma):
    If `S` generates `G`, then the positive Schreier generators generate `Stab G β`. -/
theorem schreier_lemma {n : Nat} {G : Subgroup n} {β : Fin n}
    (T : Transversal G β) {S : Perm n → Prop}
    (hgen : ∀ g, G.mem g ↔ InGen S g) (h : Perm n) :
    (Stab G β).mem h ↔ InGen (SchreierGen T S) h := by
  have hSG : ∀ s, S s → G.mem s := fun s hs => (hgen s).mpr (InGen.gen hs)
  constructor
  · intro hstab
    -- Prove stronger inductive claim for all g ∈ G and all x ∈ Orbit G β:
    -- (u(g(x)))⁻¹ * (g * u(x)) is generated by SchreierGen T S.
    have key : ∀ g, InGen S g → ∀ x, Orbit G β x →
        InGen (SchreierGen T S) ((T.rep (g.toFun x)).inv * (g * T.rep x)) := by
      intro g hg
      induction hg with
      | gen hs =>
        intro x hx
        exact InGen.gen ⟨x, _, hx, hs, rfl⟩
      | one =>
        intro x _
        simp only [Perm.one_apply, Perm.one_mul, Perm.inv_mul_cancel]
        exact InGen.one
      | mul hp hq ihp ihq =>
        rename_i p q
        intro x hx
        have hqg : G.mem q := (hgen q).mpr hq
        have hqx : Orbit G β (q.toFun x) := orbit_act hqg hx
        have h1 := ihp (q.toFun x) hqx
        have h2 := ihq x hx
        have heq : (T.rep ((p * q).toFun x)).inv * ((p * q) * T.rep x) =
            ((T.rep (p.toFun (q.toFun x))).inv * (p * T.rep (q.toFun x))) *
            ((T.rep (q.toFun x)).inv * (q * T.rep x)) := by
          simp only [Perm.mul_apply, Perm.mul_assoc]
          rw [← Perm.mul_assoc (T.rep (q.toFun x)) (T.rep (q.toFun x)).inv,
              Perm.mul_inv_cancel, Perm.one_mul]
        rw [heq]
        exact InGen.mul h1 h2
      | inv hp ihp =>
        rename_i p
        intro x hx
        have hpg : G.mem p := (hgen p).mpr hp
        have hy : Orbit G β (p.inv.toFun x) := orbit_act (G.inv_mem hpg) hx
        have hpy : p.toFun (p.inv.toFun x) = x := p.right_inv x
        have h1 := ihp (p.inv.toFun x) hy
        rw [hpy] at h1
        have heq : (T.rep (p.inv.toFun x)).inv * (p.inv * T.rep x) =
            ((T.rep x).inv * (p * T.rep (p.inv.toFun x))).inv := by
          rw [Perm.inv_mul, Perm.inv_mul, Perm.inv_inv, Perm.mul_assoc]
        rw [heq]
        exact InGen.inv h1
    have hspec := key h ((hgen h).mp hstab.1) β (orbit_self G β)
    rw [hstab.2, T.rep_root, Perm.inv_one, Perm.one_mul, Perm.mul_one] at hspec
    exact hspec
  · intro hIn
    induction hIn with
    | gen hs => exact schreier_gen_in_stab T hSG hs
    | one => exact (Stab G β).one_mem
    | mul _ _ ihp ihq => exact (Stab G β).mul_mem ihp ihq
    | inv _ ihp => exact (Stab G β).inv_mem ihp

-- ============================================================================
-- Section 2: Butler-Portugal Signed Double-Coset Canonicalization & Zero-Tensor
--            (Models `src/double_coset.jl`)
-- ============================================================================

/-- Signed permutation `(perm, sign) ∈ Sym(n) × Z_2`. -/
structure SignedPerm (n : Nat) where
  perm : Perm n
  sign : Sign
  deriving DecidableEq

def SignedPerm.one {n : Nat} : SignedPerm n := ⟨1, Sign.pos⟩
def SignedPerm.mul {n : Nat} (a b : SignedPerm n) : SignedPerm n :=
  ⟨a.perm * b.perm, a.sign * b.sign⟩
def SignedPerm.inv {n : Nat} (a : SignedPerm n) : SignedPerm n :=
  ⟨a.perm.inv, a.sign⟩

instance {n : Nat} : One (SignedPerm n) := ⟨SignedPerm.one⟩
instance {n : Nat} : Mul (SignedPerm n) := ⟨SignedPerm.mul⟩

@[simp] theorem SignedPerm.perm_one {n : Nat} : (1 : SignedPerm n).perm = 1 := rfl
@[simp] theorem SignedPerm.sign_one {n : Nat} : (1 : SignedPerm n).sign = Sign.pos := rfl
@[simp] theorem SignedPerm.perm_mul {n : Nat} (a b : SignedPerm n) :
    (a * b).perm = a.perm * b.perm := rfl
@[simp] theorem SignedPerm.sign_mul {n : Nat} (a b : SignedPerm n) :
    (a * b).sign = a.sign * b.sign := rfl
@[simp] theorem SignedPerm.perm_inv {n : Nat} (a : SignedPerm n) :
    a.inv.perm = a.perm.inv := rfl
@[simp] theorem SignedPerm.sign_inv {n : Nat} (a : SignedPerm n) :
    a.inv.sign = a.sign := rfl

theorem SignedPerm.ext {n : Nat} {a b : SignedPerm n}
    (hp : a.perm = b.perm) (hs : a.sign = b.sign) : a = b := by
  cases a; cases b; simp only [mk.injEq]; exact ⟨hp, hs⟩

theorem SignedPerm.mul_assoc {n : Nat} (a b c : SignedPerm n) : (a * b) * c = a * (b * c) :=
  SignedPerm.ext (Perm.mul_assoc _ _ _) (Sign.mul_assoc _ _ _)

theorem SignedPerm.one_mul {n : Nat} (a : SignedPerm n) : (1 : SignedPerm n) * a = a :=
  SignedPerm.ext (Perm.one_mul _) (Sign.one_mul _)

theorem SignedPerm.mul_one {n : Nat} (a : SignedPerm n) : a * (1 : SignedPerm n) = a :=
  SignedPerm.ext (Perm.mul_one _) (Sign.mul_one _)

theorem SignedPerm.inv_mul_cancel {n : Nat} (a : SignedPerm n) : a.inv * a = 1 :=
  SignedPerm.ext (Perm.inv_mul_cancel _) (Sign.mul_self _)

theorem SignedPerm.mul_inv_cancel {n : Nat} (a : SignedPerm n) : a * a.inv = 1 :=
  SignedPerm.ext (Perm.mul_inv_cancel _) (Sign.mul_self _)

structure SignedSubgroup (n : Nat) where
  mem : SignedPerm n → Prop
  one_mem : mem 1
  mul_mem : ∀ {a b}, mem a → mem b → mem (a * b)
  inv_mem : ∀ {a}, mem a → mem a.inv

/-- Two-sided double-coset action: `(g, h) · x = g.perm * x * h.perm`. -/
def dcAct {n : Nat} (g h : SignedPerm n) (x : Perm n) : Perm n :=
  g.perm * x * h.perm

/-- Combined sign factor of `(g, h)`. -/
def dcSign {n : Nat} (g h : SignedPerm n) : Sign :=
  g.sign * h.sign

theorem dcAct_one {n : Nat} (x : Perm n) : dcAct (1 : SignedPerm n) 1 x = x := by
  simp [dcAct, Perm.one_mul, Perm.mul_one]

theorem dcAct_comp {n : Nat} (g₁ g₂ h₁ h₂ : SignedPerm n) (x : Perm n) :
    dcAct g₂ h₂ (dcAct g₁ h₁ x) = dcAct (g₂ * g₁) (h₁ * h₂) x := by
  simp only [dcAct, SignedPerm.perm_mul, Perm.mul_assoc]

theorem dcSign_comp {n : Nat} (g₁ g₂ h₁ h₂ : SignedPerm n) :
    dcSign g₂ h₂ * dcSign g₁ h₁ = dcSign (g₂ * g₁) (h₁ * h₂) := by
  rcases g₁ with ⟨_, sg₁⟩; rcases g₂ with ⟨_, sg₂⟩
  rcases h₁ with ⟨_, sh₁⟩; rcases h₂ with ⟨_, sh₂⟩
  cases sg₁ <;> cases sg₂ <;> cases sh₁ <;> cases sh₂ <;> rfl

/-- Signed-equivariant tensor evaluation `T : Perm n → Int`. -/
def IsSignedEquivariant {n : Nat} (G H : SignedSubgroup n) (T : Perm n → Int) : Prop :=
  ∀ g h x, G.mem g → H.mem h → T (dcAct g h x) = (dcSign g h).toInt * T x

/-- Theorem 2.1 (Signed Vanishing / Zero-Tensor Theorem):
    If `T` is `(G, H)`-signed-equivariant and `(g, h) ∈ G × H` fixes `x` with sign `-1`,
    then `T x = 0`. -/
theorem zero_tensor_of_sign_flip_stabilizer {n : Nat} {G H : SignedSubgroup n}
    {T : Perm n → Int} (hT : IsSignedEquivariant G H T) {x : Perm n}
    (hflip : ∃ g h, G.mem g ∧ H.mem h ∧ dcAct g h x = x ∧ dcSign g h = Sign.neg) :
    T x = 0 := by
  rcases hflip with ⟨g, h, hg, hh, hfix, hsgn⟩
  have h1 := hT g h x hg hh
  rw [hfix, hsgn] at h1
  simp only [Sign.toInt] at h1
  omega

/-- Theorem 2.2 (Opposite-Sign Collision Theorem):
    If two representatives `(g₁, h₁)` and `(g₂, h₂)` map `x` to the same target `y`
    with opposite signs, then `(g₂⁻¹ * g₁, h₁ * h₂⁻¹)` is a sign-flipping stabilizer of `x`. -/
theorem opposite_sign_reps_give_sign_flip_stabilizer {n : Nat} {G H : SignedSubgroup n}
    {g₁ g₂ h₁ h₂ : SignedPerm n} {x y : Perm n}
    (hg₁ : G.mem g₁) (hh₁ : H.mem h₁) (hg₂ : G.mem g₂) (hh₂ : H.mem h₂)
    (heq₁ : dcAct g₁ h₁ x = y) (heq₂ : dcAct g₂ h₂ x = y)
    (hne : dcSign g₁ h₁ ≠ dcSign g₂ h₂) :
    let gStar := g₂.inv * g₁
    let hStar := h₁ * h₂.inv
    G.mem gStar ∧ H.mem hStar ∧ dcAct gStar hStar x = x ∧ dcSign gStar hStar = Sign.neg := by
  refine ⟨G.mul_mem (G.inv_mem hg₂) hg₁, H.mul_mem hh₁ (H.inv_mem hh₂), ?_, ?_⟩
  · have h1 : g₁.perm * x * h₁.perm = g₂.perm * x * h₂.perm := by
      simpa [dcAct] using heq₁.trans heq₂.symm
    have h2 : g₂.perm.inv * (g₁.perm * x * h₁.perm) * h₂.perm.inv = x := by
      rw [h1, Perm.mul_assoc, Perm.mul_assoc, Perm.mul_inv_cancel, Perm.mul_one,
          ← Perm.mul_assoc, Perm.inv_mul_cancel, Perm.one_mul]
    simpa [dcAct, SignedPerm.perm_mul, SignedPerm.perm_inv, Perm.mul_assoc] using h2
  · have hmul : dcSign (g₂.inv * g₁) (h₁ * h₂.inv) = dcSign g₁ h₁ * dcSign g₂ h₂ := by
      rcases g₁ with ⟨_, sg₁⟩; rcases g₂ with ⟨_, sg₂⟩
      rcases h₁ with ⟨_, sh₁⟩; rcases h₂ with ⟨_, sh₂⟩
      cases sg₁ <;> cases sg₂ <;> cases sh₁ <;> cases sh₂ <;> rfl
    rw [hmul]
    rcases Sign.eq_or_neg (dcSign g₁ h₁) (dcSign g₂ h₂) with heq | hneg
    · exact absurd heq hne
    · exact hneg

/-- Corollary 2.3: Opposite-sign canonicalization collision implies `T x = 0`. -/
theorem zero_tensor_of_opposite_sign_reps {n : Nat} {G H : SignedSubgroup n}
    {T : Perm n → Int} (hT : IsSignedEquivariant G H T)
    {g₁ g₂ h₁ h₂ : SignedPerm n} {x y : Perm n}
    (hg₁ : G.mem g₁) (hh₁ : H.mem h₁) (hg₂ : G.mem g₂) (hh₂ : H.mem h₂)
    (heq₁ : dcAct g₁ h₁ x = y) (heq₂ : dcAct g₂ h₂ x = y)
    (hne : dcSign g₁ h₁ ≠ dcSign g₂ h₂) :
    T x = 0 := by
  have hstab := opposite_sign_reps_give_sign_flip_stabilizer hg₁ hh₁ hg₂ hh₂ heq₁ heq₂ hne
  exact zero_tensor_of_sign_flip_stabilizer hT ⟨g₂.inv * g₁, h₁ * h₂.inv, hstab⟩

/-- Double-coset equivalence relation on `Perm n`. -/
def DoubleCosetRel {n : Nat} (G H : SignedSubgroup n) (x y : Perm n) : Prop :=
  ∃ g h, G.mem g ∧ H.mem h ∧ dcAct g h x = y

/-- Theorem 2.4: Double-coset equivalence is an equivalence relation. -/
theorem doubleCosetRel_equivalence {n : Nat} (G H : SignedSubgroup n) :
    Equivalence (DoubleCosetRel G H) where
  refl x := ⟨1, 1, G.one_mem, H.one_mem, dcAct_one x⟩
  symm := by
    intro x y ⟨g, h, hg, hh, hxy⟩
    refine ⟨g.inv, h.inv, G.inv_mem hg, H.inv_mem hh, ?_⟩
    rw [← hxy, dcAct_comp, SignedPerm.inv_mul_cancel, SignedPerm.mul_inv_cancel, dcAct_one]
  trans := by
    intro x y z ⟨g₁, h₁, hg₁, hh₁, hxy⟩ ⟨g₂, h₂, hg₂, hh₂, hyz⟩
    refine ⟨g₂ * g₁, h₁ * h₂, G.mul_mem hg₂ hg₁, H.mul_mem hh₁ hh₂, ?_⟩
    rw [← dcAct_comp, hxy, hyz]

/-- Lexicographic strict order on `Perm n`. -/
def permLt {n : Nat} (p q : Perm n) : Prop :=
  ∃ i : Fin n, (∀ j : Fin n, j.val < i.val → p.toFun j = q.toFun j) ∧
               (p.toFun i).val < (q.toFun i).val

def permLe {n : Nat} (p q : Perm n) : Prop := p = q ∨ permLt p q

theorem permLt_irrefl {n : Nat} (p : Perm n) : ¬ permLt p p := by
  rintro ⟨i, _, hlt⟩
  exact Nat.lt_irrefl _ hlt

theorem permLt_trans {n : Nat} {p q r : Perm n} (hpq : permLt p q) (hqr : permLt q r) :
    permLt p r := by
  rcases hpq with ⟨i, hi_eq, hi_lt⟩
  rcases hqr with ⟨k, hk_eq, hk_lt⟩
  by_cases hik : i.val < k.val
  · refine ⟨i, fun j hj => ?_, ?_⟩
    · rw [hi_eq j hj, hk_eq j (Nat.lt_trans hj hik)]
    · rw [← hk_eq i hik]; exact hi_lt
  · by_cases hki : k.val < i.val
    · refine ⟨k, fun j hj => ?_, ?_⟩
      · rw [hi_eq j (Nat.lt_trans hj hki), hk_eq j hj]
      · rw [hi_eq k hki]; exact hk_lt
    · have heq : i = k := Fin.ext (by omega)
      subst heq
      refine ⟨i, fun j hj => (hi_eq j hj).trans (hk_eq j hj), Nat.lt_trans hi_lt hk_lt⟩

theorem permLt_asymm {n : Nat} {p q : Perm n} (hpq : permLt p q) : ¬ permLt q p :=
  fun hqp => permLt_irrefl p (permLt_trans hpq hqp)

theorem permLe_antisymm {n : Nat} {p q : Perm n} (h1 : permLe p q) (h2 : permLe q p) : p = q := by
  rcases h1 with rfl | hlt1
  · rfl
  · rcases h2 with rfl | hlt2
    · rfl
    · exact absurd hlt2 (permLt_asymm hlt1)

/-- Vanishing vs Non-vanishing predicate for a double coset. -/
def Vanishing {n : Nat} (G H : SignedSubgroup n) (x : Perm n) : Prop :=
  ∃ g h, G.mem g ∧ H.mem h ∧ dcAct g h x = x ∧ dcSign g h = Sign.neg

def NonVanishing {n : Nat} (G H : SignedSubgroup n) (x : Perm n) : Prop :=
  ∀ g h, G.mem g → H.mem h → dcAct g h x = x → dcSign g h = Sign.pos

/-- Theorem 2.5: Vanishing is invariant across the entire double coset. -/
theorem vanishing_dc_invariant {n : Nat} {G H : SignedSubgroup n}
    {g h : SignedPerm n} (hg : G.mem g) (hh : H.mem h) (x : Perm n) :
    Vanishing G H x ↔ Vanishing G H (dcAct g h x) := by
  constructor
  · rintro ⟨g₀, h₀, hg₀, hh₀, hfix, hsgn⟩
    refine ⟨g * g₀ * g.inv, h.inv * h₀ * h,
      G.mul_mem (G.mul_mem hg hg₀) (G.inv_mem hg),
      H.mul_mem (H.mul_mem (H.inv_mem hh) hh₀) hh, ?_, ?_⟩
    · have h1 : dcAct g h (dcAct g₀ h₀ x) = dcAct g h x := congrArg (dcAct g h) hfix
      rw [dcAct_comp] at h1
      calc
        dcAct (g * g₀ * g.inv) (h.inv * h₀ * h) (dcAct g h x)
          = dcAct (g * g₀ * g.inv * g) (h * (h.inv * h₀ * h)) x := dcAct_comp _ _ _ _ x
        _ = dcAct (g * g₀) (h₀ * h) x := by
            rw [SignedPerm.mul_assoc (g * g₀), SignedPerm.inv_mul_cancel, SignedPerm.mul_one,
                ← SignedPerm.mul_assoc h (h.inv * h₀) h, ← SignedPerm.mul_assoc h h.inv h₀,
                SignedPerm.mul_inv_cancel, SignedPerm.one_mul]
        _ = dcAct g h x := h1
    · have hconj : dcSign (g * g₀ * g.inv) (h.inv * h₀ * h) = dcSign g₀ h₀ := by
        rcases g with ⟨_, sg⟩; rcases g₀ with ⟨_, sg₀⟩
        rcases h with ⟨_, sh⟩; rcases h₀ with ⟨_, sh₀⟩
        cases sg <;> cases sg₀ <;> cases sh <;> cases sh₀ <;> rfl
      rw [hconj, hsgn]
  · rintro ⟨g₀, h₀, hg₀, hh₀, hfix, hsgn⟩
    refine ⟨g.inv * g₀ * g, h * h₀ * h.inv,
      G.mul_mem (G.mul_mem (G.inv_mem hg) hg₀) hg,
      H.mul_mem (H.mul_mem hh hh₀) (H.inv_mem hh), ?_, ?_⟩
    · have h1 : dcAct g.inv h.inv (dcAct g₀ h₀ (dcAct g h x)) = dcAct g.inv h.inv (dcAct g h x) := by
        rw [hfix]
      rw [dcAct_comp, dcAct_comp] at h1
      rw [dcAct_comp, SignedPerm.inv_mul_cancel, SignedPerm.mul_inv_cancel, dcAct_one] at h1
      simpa [SignedPerm.mul_assoc] using h1
    · have hconj : dcSign (g.inv * g₀ * g) (h * h₀ * h.inv) = dcSign g₀ h₀ := by
        rcases g with ⟨_, sg⟩; rcases g₀ with ⟨_, sg₀⟩
        rcases h with ⟨_, sh⟩; rcases h₀ with ⟨_, sh₀⟩
        cases sg <;> cases sg₀ <;> cases sh <;> cases sh₀ <;> rfl
      rw [hconj, hsgn]

/-- Specification of a lexicographically minimal signed canonical representative. -/
def IsCanonicalMin {n : Nat} (G H : SignedSubgroup n) (x y : Perm n) (s : Sign) : Prop :=
  (∃ g h, G.mem g ∧ H.mem h ∧ dcAct g h x = y ∧ dcSign g h = s) ∧
  (∀ z, DoubleCosetRel G H x z → permLe y z)

/-- Theorem 2.6 (Canonical Representative & Sign Uniqueness):
    For a non-vanishing double coset, the lexicographically minimal `(y, s)` is unique. -/
theorem canonical_min_unique {n : Nat} {G H : SignedSubgroup n} {x y₁ y₂ : Perm n} {s₁ s₂ : Sign}
    (hnv : NonVanishing G H x)
    (h1 : IsCanonicalMin G H x y₁ s₁) (h2 : IsCanonicalMin G H x y₂ s₂) :
    y₁ = y₂ ∧ s₁ = s₂ := by
  rcases h1 with ⟨⟨g₁, h₁, hg₁, hh₁, heq₁, hs₁⟩, hmin₁⟩
  rcases h2 with ⟨⟨g₂, h₂, hg₂, hh₂, heq₂, hs₂⟩, hmin₂⟩
  have hy : y₁ = y₂ :=
    permLe_antisymm (hmin₁ y₂ ⟨g₂, h₂, hg₂, hh₂, heq₂⟩) (hmin₂ y₁ ⟨g₁, h₁, hg₁, hh₁, heq₁⟩)
  subst hy
  refine ⟨rfl, ?_⟩
  by_cases hse : s₁ = s₂
  · exact hse
  · have hflip := opposite_sign_reps_give_sign_flip_stabilizer hg₁ hh₁ hg₂ hh₂ heq₁ heq₂ (by
      rw [hs₁, hs₂]; exact hse)
    have hpos := hnv (g₂.inv * g₁) (h₁ * h₂.inv) hflip.1 hflip.2.1 hflip.2.2.1
    rw [hflip.2.2.2] at hpos
    cases hpos

/-- Theorem 2.7 (Double-Coset Canonical Invariance with Exact Sign Law):
    Acting by `(g, h) ∈ G × H` preserves the canonical representative `y` and multiplies
    the canonical sign by `dcSign g h`. -/
theorem canonical_min_invariant {n : Nat} {G H : SignedSubgroup n}
    {g h : SignedPerm n} (hg : G.mem g) (hh : H.mem h)
    {x y y' : Perm n} {s s' : Sign}
    (hnv : NonVanishing G H x)
    (hc : IsCanonicalMin G H x y s)
    (hc' : IsCanonicalMin G H (dcAct g h x) y' s') :
    y' = y ∧ s' = dcSign g h * s := by
  -- Show (y, dcSign g h * s) is also a canonical min for dcAct g h x!
  have hnv' : NonVanishing G H (dcAct g h x) := by
    intro g₀ h₀ hg₀ hh₀ hfix
    cases hs : dcSign g₀ h₀ with
    | pos => rfl
    | neg =>
      have hv : Vanishing G H (dcAct g h x) := ⟨g₀, h₀, hg₀, hh₀, hfix, hs⟩
      rcases (vanishing_dc_invariant hg hh x).mpr hv with ⟨g₁, h₁, hg₁, hh₁, hfix₁, hs₁⟩
      have hpos := hnv g₁ h₁ hg₁ hh₁ hfix₁
      rw [hs₁] at hpos; cases hpos
  have hc_shifted : IsCanonicalMin G H (dcAct g h x) y (dcSign g h * s) := by
    rcases hc with ⟨⟨g₀, h₀, hg₀, hh₀, hxy, hs₀⟩, hmin⟩
    constructor
    · refine ⟨g₀ * g.inv, h.inv * h₀, G.mul_mem hg₀ (G.inv_mem hg),
              H.mul_mem (H.inv_mem hh) hh₀, ?_, ?_⟩
      · rw [dcAct_comp, SignedPerm.mul_assoc, SignedPerm.inv_mul_cancel, SignedPerm.mul_one,
            ← SignedPerm.mul_assoc h h.inv, SignedPerm.mul_inv_cancel, SignedPerm.one_mul, hxy]
      · have hmul : dcSign (g₀ * g.inv) (h.inv * h₀) = dcSign g h * dcSign g₀ h₀ := by
          rcases g with ⟨_, sg⟩; rcases g₀ with ⟨_, sg₀⟩
          rcases h with ⟨_, sh⟩; rcases h₀ with ⟨_, sh₀⟩
          cases sg <;> cases sg₀ <;> cases sh <;> cases sh₀ <;> rfl
        rw [hmul, hs₀]
    · intro z hz
      have hxz : DoubleCosetRel G H x z :=
        (doubleCosetRel_equivalence G H).trans ⟨g, h, hg, hh, rfl⟩ hz
      exact hmin z hxz
  exact canonical_min_unique hnv' hc' hc_shifted

/-- Theorem 2.8 (Branch-Pruning Soundness for `_dc_prune_candidates!` in `src/double_coset.jl`):
    If `(s, d) ∈ G × H` stabilizes `x` with sign `+1`, then any candidate branch `(u₂, d₂)`
    satisfying `u₂ = u₁ * s` and `d₂ = d⁻¹ * d₁` yields the exact same target and sign as `(u₁, d₁)`
    up to stabilizer elements `(s₀, d₀)`. -/
theorem dc_prune_branch_sound {n : Nat} {G H : SignedSubgroup n}
    {s d u₁ u₂ d₁ d₂ : SignedPerm n} {x : Perm n}
    (hs : G.mem s) (hd : H.mem d)
    (hfix : dcAct s d x = x) (hsgn : dcSign s d = Sign.pos)
    (hu₁ : G.mem u₁) (hd₁ : H.mem d₁) (hu₂ : G.mem u₂) (hd₂ : H.mem d₂) :
    let s₀ := u₂ * s.inv * u₁.inv
    let d₀ := d₁.inv * d.inv * d₂
    G.mem s₀ ∧ H.mem d₀ ∧
    dcAct s₀ d₀ (dcAct u₁ d₁ x) = dcAct u₂ d₂ x ∧
    dcSign u₁ d₁ * dcSign s₀ d₀ = dcSign u₂ d₂ := by
  refine ⟨G.mul_mem (G.mul_mem hu₂ (G.inv_mem hs)) (G.inv_mem hu₁),
          H.mul_mem (H.mul_mem (H.inv_mem hd₁) (H.inv_mem hd)) hd₂, ?_, ?_⟩
  · have hfix' : dcAct s.inv d.inv x = x := by
      have h1 := congrArg (dcAct s.inv d.inv) hfix
      rw [dcAct_comp, SignedPerm.inv_mul_cancel, SignedPerm.mul_inv_cancel, dcAct_one] at h1
      exact h1.symm
    rw [dcAct_comp]
    have hL : u₂ * s.inv * u₁.inv * u₁ = u₂ * s.inv := by
      rw [SignedPerm.mul_assoc, SignedPerm.inv_mul_cancel, SignedPerm.mul_one]
    have hR : d₁ * (d₁.inv * d.inv * d₂) = d.inv * d₂ := by
      rw [← SignedPerm.mul_assoc, ← SignedPerm.mul_assoc, SignedPerm.mul_inv_cancel,
          SignedPerm.one_mul]
    rw [hL, hR, ← dcAct_comp, hfix']
  · have hcalc : dcSign u₁ d₁ * dcSign (u₂ * s.inv * u₁.inv) (d₁.inv * d.inv * d₂) =
        dcSign u₂ d₂ * dcSign s d := by
      rcases u₁ with ⟨_, su₁⟩; rcases d₁ with ⟨_, sd₁⟩
      rcases u₂ with ⟨_, su₂⟩; rcases d₂ with ⟨_, sd₂⟩
      rcases s with ⟨_, ss⟩; rcases d with ⟨_, sd⟩
      cases su₁ <;> cases sd₁ <;> cases su₂ <;> cases sd₂ <;> cases ss <;> cases sd <;> rfl
    rw [hcalc, hsgn]
    exact Sign.mul_one _

-- ============================================================================
-- Section 3: McKay Canonical Construction Path (CCP) Exact Enumeration Theorem
--            (Models `src/vertex_augmentation.jl` & `src/canonical_augmentation.jl`)
-- ============================================================================

/-- Abstract McKay (1998) Canonical Construction Path (CCP) system. -/
structure McKaySystem (Obj : Type u) where
  iso : Obj → Obj → Prop
  iso_refl : ∀ X, iso X X
  iso_symm : ∀ {X Y}, iso X Y → iso Y X
  iso_trans : ∀ {X Y Z}, iso X Y → iso Y Z → iso X Z
  size : Obj → Nat
  isRoot : Obj → Prop
  isRoot_iso : ∀ {X Y}, iso X Y → isRoot X → isRoot Y
  root_unique : ∀ {R₁ R₂}, isRoot R₁ → isRoot R₂ → iso R₁ R₂
  parent : Obj → Obj → Prop
  parent_size : ∀ {X Y}, parent X Y → size X < size Y
  canonParent : Obj → Obj → Prop
  canonParent_is_parent : ∀ {X Y}, canonParent X Y → parent X Y
  canonParent_not_root : ∀ {X Y}, canonParent X Y → ¬ isRoot Y
  canonParent_exists : ∀ Y, ¬ isRoot Y → ∃ X, canonParent X Y
  canonParent_iso_invariant : ∀ {X₁ X₂ Y₁ Y₂},
    iso Y₁ Y₂ → canonParent X₁ Y₁ → canonParent X₂ Y₂ → iso X₁ X₂
  canonParent_transport : ∀ {X₁ X₂ Y₁},
    iso X₁ X₂ → canonParent X₁ Y₁ → ∃ Y₂, canonParent X₂ Y₂ ∧ iso Y₁ Y₂
  /-- Orbit-deduplicated canonical children emitted from parent `X`. -/
  emitChild : Obj → Obj → Prop
  emitChild_canon : ∀ {X Y}, emitChild X Y → canonParent X Y
  emitChild_dedup : ∀ {X Y₁ Y₂}, emitChild X Y₁ → emitChild X Y₂ → iso Y₁ Y₂ → Y₁ = Y₂
  emitChild_complete : ∀ {X Y}, canonParent X Y → ∃ Y', emitChild X Y' ∧ iso Y Y'

/-- Objects emitted by traversing the McKay CCP tree from a root `r₀`. -/
inductive Emitted {Obj : Type u} (S : McKaySystem Obj) (r₀ : Obj) : Obj → Prop where
  | root : Emitted S r₀ r₀
  | step {X Y : Obj} : Emitted S r₀ X → S.emitChild X Y → Emitted S r₀ Y

/-- Theorem 3.1 (McKay CCP Zero Duplicates / Injectivity on Isomorphism Classes):
    No two distinct emitted objects can be isomorphic. -/
theorem mckay_zero_duplicates {Obj : Type u} (S : McKaySystem Obj) {r₀ : Obj}
    (hr₀ : S.isRoot r₀) :
    ∀ Y₁ Y₂, Emitted S r₀ Y₁ → Emitted S r₀ Y₂ → S.iso Y₁ Y₂ → Y₁ = Y₂ := by
  -- Strong induction on `n = S.size Y₁`.
  have aux : ∀ n Y₁ Y₂, S.size Y₁ = n →
      Emitted S r₀ Y₁ → Emitted S r₀ Y₂ → S.iso Y₁ Y₂ → Y₁ = Y₂ := by
    intro n
    refine Nat.strongRecOn n ?_
    intro k ih Y₁ Y₂ hsz hE₁ hE₂ hiso
    cases hE₁ with
    | root =>
      cases hE₂ with
      | root => rfl
      | step _ hEmit₂ =>
        have hnotroot := S.canonParent_not_root (S.emitChild_canon hEmit₂)
        exact absurd (S.isRoot_iso hiso hr₀) hnotroot
    | step hEX₁ hEmit₁ =>
      rename_i X₁
      cases hE₂ with
      | root =>
        have hnotroot := S.canonParent_not_root (S.emitChild_canon hEmit₁)
        exact absurd (S.isRoot_iso (S.iso_symm hiso) hr₀) hnotroot
      | step hEX₂ hEmit₂ =>
        rename_i X₂
        have hc₁ := S.emitChild_canon hEmit₁
        have hc₂ := S.emitChild_canon hEmit₂
        have hisoX : S.iso X₁ X₂ := S.canonParent_iso_invariant hiso hc₁ hc₂
        have hlt : S.size X₁ < k := hsz ▸ S.parent_size (S.canonParent_is_parent hc₁)
        have hXeq : X₁ = X₂ := ih (S.size X₁) hlt X₁ X₂ rfl hEX₁ hEX₂ hisoX
        subst hXeq
        exact S.emitChild_dedup hEmit₁ hEmit₂ hiso
  exact fun Y₁ Y₂ h1 h2 hiso => aux (S.size Y₁) Y₁ Y₂ rfl h1 h2 hiso

/-- Theorem 3.2 (McKay CCP Zero Omissions / Surjectivity on Isomorphism Classes):
    Every object `Y` has an isomorphic representative emitted by the CCP tree. -/
theorem mckay_zero_omissions {Obj : Type u} (S : McKaySystem Obj) {r₀ : Obj}
    (hr₀ : S.isRoot r₀) :
    ∀ Y : Obj, ∃ Y', Emitted S r₀ Y' ∧ S.iso Y Y' := by
  have aux : ∀ n Y, S.size Y = n → ∃ Y', Emitted S r₀ Y' ∧ S.iso Y Y' := by
    intro n
    refine Nat.strongRecOn n ?_
    intro k ih Y hsz
    by_cases hR : S.isRoot Y
    · exact ⟨r₀, Emitted.root, S.root_unique hR hr₀⟩
    · rcases S.canonParent_exists Y hR with ⟨X, hcX⟩
      have hlt : S.size X < k := hsz ▸ S.parent_size (S.canonParent_is_parent hcX)
      rcases ih (S.size X) hlt X rfl with ⟨X', hEX', hisoX⟩
      rcases S.canonParent_transport hisoX hcX with ⟨Y₁, hcY₁, hisoY₁⟩
      rcases S.emitChild_complete hcY₁ with ⟨Y', hEmitY', hisoY'⟩
      exact ⟨Y', Emitted.step hEX' hEmitY', S.iso_trans hisoY₁ hisoY'⟩
  exact fun Y => aux (S.size Y) Y rfl

/-- Theorem 3.3 (McKay Fundamental Theorem: Exact Enumeration Bijection):
    Every isomorphism class `[Y]` is emitted ONCE AND ONLY ONCE. -/
theorem mckay_exact_enumeration {Obj : Type u} (S : McKaySystem Obj) {r₀ : Obj}
    (hr₀ : S.isRoot r₀) (Y : Obj) :
    ∃ Y', (Emitted S r₀ Y' ∧ S.iso Y Y') ∧
          (∀ Y'', Emitted S r₀ Y'' ∧ S.iso Y Y'' → Y'' = Y') := by
  rcases mckay_zero_omissions S hr₀ Y with ⟨Y', hEY', hisoY'⟩
  refine ⟨Y', ⟨hEY', hisoY'⟩, ?_⟩
  rintro Y'' ⟨hEY'', hisoY''⟩
  exact mckay_zero_duplicates S hr₀ Y'' Y' hEY'' hEY' (S.iso_trans (S.iso_symm hisoY'') hisoY')

/-- Theorem 3.4 (McKay's Aut(X)-Orbit Reduction Lemma):
    If `Y₁ = aug X a₁` and `Y₂ = aug X a₂` are two canonical augmentations of the SAME parent `X`
    and `φ : Y₁ ≅ Y₂` is an isomorphism sending `a₁` into the canonical orbit `m(Y₂)` of `a₂`,
    then composing `φ` with an automorphism `ψ ∈ Aut(Y₂)` sending `φ(a₁) ↦ a₂` yields an
    automorphism `σ ∈ Aut(X)` mapping `a₁ ↦ a₂`.
    This justifies deduplicating candidates by `Aut(X)`-orbits alone (`_is_orbit_min_subset64!`,
    `_generate_candidates!`). -/
theorem mckay_aut_orbit_reduction
    {Obj Aug Iso : Type u}
    (comp : Iso → Iso → Iso)
    (isIso : Iso → Obj → Obj → Prop)
    (actAug : Iso → Aug → Aug)
    (act_comp : ∀ ψ φ a, actAug (comp ψ φ) a = actAug ψ (actAug φ a))
    (isIso_comp : ∀ {ψ φ A B C}, isIso φ A B → isIso ψ B C → isIso (comp ψ φ) A C)
    (aug : Obj → Aug → Obj)
    (restrict_parent : ∀ {X a₁ a₂ σ},
      isIso σ (aug X a₁) (aug X a₂) → actAug σ a₁ = a₂ → isIso σ X X)
    {X : Obj} {a₁ a₂ : Aug} {φ : Iso}
    (hφ : isIso φ (aug X a₁) (aug X a₂))
    -- Canonical orbit invariance: φ(a₁) lies in the Aut(aug X a₂)-orbit of a₂.
    (horb : ∃ ψ : Iso, isIso ψ (aug X a₂) (aug X a₂) ∧ actAug ψ (actAug φ a₁) = a₂) :
    ∃ σ : Iso, isIso σ X X ∧ actAug σ a₁ = a₂ := by
  rcases horb with ⟨ψ, hψ, hact⟩
  refine ⟨comp ψ φ, ?_, ?_⟩
  · apply restrict_parent (isIso_comp hφ hψ)
    rw [act_comp, hact]
  · rw [act_comp, hact]

-- ============================================================================
-- Section 4: Dynamic Edge-Edit Stabilizer Invariance & Symmetry-Factor Ratio
--            (Models `src/dynamic_canonical.jl`)
-- ============================================================================

/-- Directed colored multigraph on `n` vertices (supports simple edges, multi-edges, self-loops). -/
structure DirMultigraph (n : Nat) where
  vcolor : Fin n → Nat
  emult : Fin n → Fin n → Nat

/-- Undirected colored multigraph on `n` vertices (`emult u v = emult v u`). -/
structure UndirMultigraph (n : Nat) where
  vcolor : Fin n → Nat
  emult : Fin n → Fin n → Nat
  symm : ∀ u v, emult u v = emult v u

/-- Automorphism group of a directed multigraph. -/
def AutDir {n : Nat} (G : DirMultigraph n) : Subgroup n where
  mem p :=
    (∀ u, G.vcolor (p.toFun u) = G.vcolor u) ∧
    (∀ u v, G.emult (p.toFun u) (p.toFun v) = G.emult u v)
  one_mem := ⟨fun _ => rfl, fun _ _ => rfl⟩
  mul_mem hp hq :=
    ⟨fun u => by simp [hp.1, hq.1],
     fun u v => by simp [hp.2, hq.2]⟩
  inv_mem {p} hp :=
    ⟨fun u => by
      have := hp.1 (p.invFun u)
      simpa [Perm.inv_apply, p.right_inv] using this.symm,
     fun u v => by
      have := hp.2 (p.invFun u) (p.invFun v)
      simpa [Perm.inv_apply, p.right_inv] using this.symm⟩

/-- Automorphism group of an undirected multigraph. -/
def AutUndir {n : Nat} (G : UndirMultigraph n) : Subgroup n where
  mem p :=
    (∀ u, G.vcolor (p.toFun u) = G.vcolor u) ∧
    (∀ u v, G.emult (p.toFun u) (p.toFun v) = G.emult u v)
  one_mem := ⟨fun _ => rfl, fun _ _ => rfl⟩
  mul_mem hp hq :=
    ⟨fun u => by simp [hp.1, hq.1],
     fun u v => by simp [hp.2, hq.2]⟩
  inv_mem {p} hp :=
    ⟨fun u => by
      have := hp.1 (p.invFun u)
      simpa [Perm.inv_apply, p.right_inv] using this.symm,
     fun u v => by
      have := hp.2 (p.invFun u) (p.invFun v)
      simpa [Perm.inv_apply, p.right_inv] using this.symm⟩

instance instDecidableAutDir {n : Nat} (G : DirMultigraph n) : DecidablePred (AutDir G).mem :=
  fun p => inferInstanceAs (Decidable
    ((∀ u, G.vcolor (p.toFun u) = G.vcolor u) ∧
     (∀ u v, G.emult (p.toFun u) (p.toFun v) = G.emult u v)))

instance instDecidableAutUndir {n : Nat} (G : UndirMultigraph n) : DecidablePred (AutUndir G).mem :=
  fun p => inferInstanceAs (Decidable
    ((∀ u, G.vcolor (p.toFun u) = G.vcolor u) ∧
     (∀ u v, G.emult (p.toFun u) (p.toFun v) = G.emult u v)))

/-- Canonical unordered pair representation: `normPair u v = (min u v, max u v)`. -/
def normPair {n : Nat} (u v : Fin n) : Fin n × Fin n :=
  if u.val ≤ v.val then (u, v) else (v, u)

theorem normPair_symm {n : Nat} (u v : Fin n) : normPair u v = normPair v u := by
  simp only [normPair]
  split <;> split
  · rename_i h1 h2
    have : u = v := Fin.ext (Nat.le_antisymm h1 h2)
    subst this; rfl
  · rfl
  · rfl
  · rename_i h1 h2; omega

theorem normPair_eq_iff {n : Nat} (u₁ v₁ u₂ v₂ : Fin n) :
    normPair u₁ v₁ = normPair u₂ v₂ ↔ (u₁ = u₂ ∧ v₁ = v₂) ∨ (u₁ = v₂ ∧ v₁ = u₂) := by
  constructor
  · intro h
    simp only [normPair] at h
    split at h <;> split at h <;> simp only [Prod.mk.injEq] at h
    · exact Or.inl h
    · exact Or.inr ⟨h.1, h.2⟩
    · exact Or.inr ⟨h.2, h.1⟩
    · exact Or.inl ⟨h.2, h.1⟩
  · rintro (⟨rfl, rfl⟩ | ⟨rfl, rfl⟩)
    · rfl
    · exact normPair_symm _ _

theorem normPair_eq_self_iff {n : Nat} (u v : Fin n) :
    normPair u v = (u, v) ↔ u.val ≤ v.val := by
  simp only [normPair]
  split
  · rename_i h; exact ⟨fun _ => h, fun _ => rfl⟩
  · rename_i h
    constructor
    · intro heq
      have huv : v = u := (Prod.mk.inj heq).1
      subst huv; exact Nat.le_refl _
    · intro hle; exact absurd hle h

/-- Directed action of `Perm n` on ordered pairs `Fin n × Fin n`. -/
def dirPairAction (n : Nat) : PermAction n (Fin n × Fin n) where
  act p e := (p.toFun e.1, p.toFun e.2)
  act_one _ := rfl
  act_mul _ _ _ := rfl

/-- Undirected action of `Perm n` on normalized unordered pairs `{e : Fin n × Fin n // e.1 ≤ e.2}`. -/
def UnordPair (n : Nat) := { e : Fin n × Fin n // e.1.val ≤ e.2.val }

instance instDecidableEqUnordPair {n : Nat} : DecidableEq (UnordPair n) :=
  fun a b => if h : a.val = b.val then isTrue (Subtype.ext h) else isFalse (fun hab => h (congrArg Subtype.val hab))

def mkUnordPair {n : Nat} (u v : Fin n) : UnordPair n :=
  ⟨normPair u v, by
    simp only [normPair]
    split
    · assumption
    · rename_i h; dsimp only; omega⟩

theorem mkUnordPair_symm {n : Nat} (u v : Fin n) : mkUnordPair u v = mkUnordPair v u :=
  Subtype.ext (normPair_symm u v)

theorem mkUnordPair_eq_iff {n : Nat} (u₁ v₁ u₂ v₂ : Fin n) :
    mkUnordPair u₁ v₁ = mkUnordPair u₂ v₂ ↔ (u₁ = u₂ ∧ v₁ = v₂) ∨ (u₁ = v₂ ∧ v₁ = u₂) := by
  constructor
  · intro h; exact (normPair_eq_iff u₁ v₁ u₂ v₂).mp (congrArg Subtype.val h)
  · intro h; exact Subtype.ext ((normPair_eq_iff u₁ v₁ u₂ v₂).mpr h)

def undirPairAction (n : Nat) : PermAction n (UnordPair n) where
  act p e := mkUnordPair (p.toFun e.val.1) (p.toFun e.val.2)
  act_one e := by
    apply Subtype.ext
    simp only [mkUnordPair, Perm.one_apply]
    exact (normPair_eq_self_iff e.val.1 e.val.2).mpr e.property
  act_mul p q e := by
    apply Subtype.ext
    dsimp only [mkUnordPair, Perm.mul_apply]
    by_cases h : (q.toFun e.val.1).val ≤ (q.toFun e.val.2).val
    · simp only [normPair, h, ↓reduceIte]
    · simp only [normPair, h, ↓reduceIte]
      exact normPair_symm (p.toFun (q.toFun e.val.1)) (p.toFun (q.toFun e.val.2))

def FinEnum.dirPair (n : Nat) : FinEnum (Fin n × Fin n) :=
  FinEnum.prod (FinEnum.fin n) (FinEnum.fin n)

def FinEnum.unordPair (n : Nat) : FinEnum (UnordPair n) :=
  FinEnum.subtype (FinEnum.dirPair n) (fun e => e.1.val ≤ e.2.val)

-- --- Single-Edge Add / Remove Edits (Simple, Multi-Edge, AND Self-Loop!) ---

/-- Add one copy of directed edge `e = (u, v)` to `G`. -/
def addEdgeDir {n : Nat} (G : DirMultigraph n) (e : Fin n × Fin n) : DirMultigraph n where
  vcolor := G.vcolor
  emult a b := if a = e.1 ∧ b = e.2 then G.emult a b + 1 else G.emult a b

/-- Remove one copy of directed edge `e = (u, v)` from `G` (requires `G.emult e.1 e.2 ≥ 1`). -/
def removeEdgeDir {n : Nat} (G : DirMultigraph n) (e : Fin n × Fin n) : DirMultigraph n where
  vcolor := G.vcolor
  emult a b := if a = e.1 ∧ b = e.2 then G.emult a b - 1 else G.emult a b

/-- Add one copy of undirected edge `e = {u, v}` (including multi-edges and self-loops `u = v`!). -/
def addEdgeUndir {n : Nat} (G : UndirMultigraph n) (e : UnordPair n) : UndirMultigraph n where
  vcolor := G.vcolor
  emult a b := if mkUnordPair a b = e then G.emult a b + 1 else G.emult a b
  symm a b := by rw [mkUnordPair_symm a b, G.symm a b]

/-- Remove one copy of undirected edge `e = {u, v}` (requires `G.emult e.val.1 e.val.2 ≥ 1`). -/
def removeEdgeUndir {n : Nat} (G : UndirMultigraph n) (e : UnordPair n) : UndirMultigraph n where
  vcolor := G.vcolor
  emult a b := if mkUnordPair a b = e then G.emult a b - 1 else G.emult a b
  symm a b := by rw [mkUnordPair_symm a b, G.symm a b]

/-- Theorem 4.1a (Single-Edge Stabilizer Invariance, Directed Add):
    Holds universally for simple edges, multi-edges (`mult ≥ 2`), AND self-loops! -/
theorem single_edge_stabilizer_invariance_add_dir {n : Nat}
    (G : DirMultigraph n) (e : Fin n × Fin n) (p : Perm n) :
    ((AutDir G).mem p ∧ (AutDir (addEdgeDir G e)).mem p) ↔
    (ActionStab (dirPairAction n) (AutDir G) e).mem p := by
  constructor
  · rintro ⟨hpG, hpG'⟩
    refine ⟨hpG, ?_⟩
    have h1 := hpG'.2 e.1 e.2
    have h0 := hpG.2 e.1 e.2
    simp only [addEdgeDir, and_self, ↓reduceIte] at h1
    by_cases he : p.toFun e.1 = e.1 ∧ p.toFun e.2 = e.2
    · exact Prod.ext he.1 he.2
    · simp only [he, ↓reduceIte] at h1
      omega
  · rintro ⟨hpG, hfix⟩
    refine ⟨hpG, hpG.1, ?_⟩
    intro u v
    have he1 : p.toFun e.1 = e.1 := congrArg Prod.fst hfix
    have he2 : p.toFun e.2 = e.2 := congrArg Prod.snd hfix
    have hiff : (p.toFun u = e.1 ∧ p.toFun v = e.2) ↔ (u = e.1 ∧ v = e.2) := by
      constructor
      · rintro ⟨hu, hv⟩
        exact ⟨p.injective (hu.trans he1.symm), p.injective (hv.trans he2.symm)⟩
      · rintro ⟨rfl, rfl⟩; exact ⟨he1, he2⟩
    simp only [addEdgeDir]
    split <;> split
    · rw [hpG.2 u v]
    · rename_i h1 h2; exact absurd (hiff.mp h1) h2
    · rename_i h1 h2; exact absurd (hiff.mpr h2) h1
    · rw [hpG.2 u v]

/-- Theorem 4.1b (Single-Edge Stabilizer Invariance, Directed Remove):
    Holds universally for simple edges, multi-edges (`mult ≥ 2`), AND self-loops! -/
theorem single_edge_stabilizer_invariance_remove_dir {n : Nat}
    (G : DirMultigraph n) (e : Fin n × Fin n) (hpos : 1 ≤ G.emult e.1 e.2) (p : Perm n) :
    ((AutDir G).mem p ∧ (AutDir (removeEdgeDir G e)).mem p) ↔
    (ActionStab (dirPairAction n) (AutDir G) e).mem p := by
  constructor
  · rintro ⟨hpG, hpG'⟩
    refine ⟨hpG, ?_⟩
    have h1 := hpG'.2 e.1 e.2
    have h0 := hpG.2 e.1 e.2
    simp only [removeEdgeDir, and_self, ↓reduceIte] at h1
    by_cases he : p.toFun e.1 = e.1 ∧ p.toFun e.2 = e.2
    · exact Prod.ext he.1 he.2
    · simp only [he, ↓reduceIte] at h1
      omega
  · rintro ⟨hpG, hfix⟩
    refine ⟨hpG, hpG.1, ?_⟩
    intro u v
    have he1 : p.toFun e.1 = e.1 := congrArg Prod.fst hfix
    have he2 : p.toFun e.2 = e.2 := congrArg Prod.snd hfix
    have hiff : (p.toFun u = e.1 ∧ p.toFun v = e.2) ↔ (u = e.1 ∧ v = e.2) := by
      constructor
      · rintro ⟨hu, hv⟩
        exact ⟨p.injective (hu.trans he1.symm), p.injective (hv.trans he2.symm)⟩
      · rintro ⟨rfl, rfl⟩; exact ⟨he1, he2⟩
    simp only [removeEdgeDir]
    split <;> split
    · rw [hpG.2 u v]
    · rename_i h1 h2; exact absurd (hiff.mp h1) h2
    · rename_i h1 h2; exact absurd (hiff.mpr h2) h1
    · rw [hpG.2 u v]

/-- Theorem 4.1c (Single-Edge Stabilizer Invariance, Undirected Add):
    Holds universally for simple edges, multi-edges (`mult ≥ 2`), AND self-loops (`u = v`)! -/
theorem single_edge_stabilizer_invariance_add_undir {n : Nat}
    (G : UndirMultigraph n) (e : UnordPair n) (p : Perm n) :
    ((AutUndir G).mem p ∧ (AutUndir (addEdgeUndir G e)).mem p) ↔
    (ActionStab (undirPairAction n) (AutUndir G) e).mem p := by
  have he_mk : mkUnordPair e.val.1 e.val.2 = e :=
    Subtype.ext ((normPair_eq_self_iff e.val.1 e.val.2).mpr e.property)
  constructor
  · rintro ⟨hpG, hpG'⟩
    refine ⟨hpG, ?_⟩
    have h1 := hpG'.2 e.val.1 e.val.2
    have h0 := hpG.2 e.val.1 e.val.2
    simp only [addEdgeUndir, he_mk, ↓reduceIte] at h1
    by_cases he : mkUnordPair (p.toFun e.val.1) (p.toFun e.val.2) = e
    · exact he
    · simp only [he, ↓reduceIte] at h1
      omega
  · rintro ⟨hpG, hfix⟩
    refine ⟨hpG, hpG.1, ?_⟩
    intro u v
    have hfix' : mkUnordPair (p.toFun e.val.1) (p.toFun e.val.2) = mkUnordPair e.val.1 e.val.2 := by
      rw [he_mk]; exact hfix
    have hiff : mkUnordPair (p.toFun u) (p.toFun v) = e ↔ mkUnordPair u v = e := by
      rw [← he_mk, mkUnordPair_eq_iff, mkUnordPair_eq_iff]
      rcases (mkUnordPair_eq_iff _ _ _ _).mp hfix' with ⟨h1, h2⟩ | ⟨h1, h2⟩
      · constructor
        · rintro (⟨hu, hv⟩ | ⟨hu, hv⟩)
          · exact Or.inl ⟨p.injective (hu.trans h1.symm), p.injective (hv.trans h2.symm)⟩
          · exact Or.inr ⟨p.injective (hu.trans h2.symm), p.injective (hv.trans h1.symm)⟩
        · rintro (⟨rfl, rfl⟩ | ⟨rfl, rfl⟩)
          · exact Or.inl ⟨h1, h2⟩
          · exact Or.inr ⟨h2, h1⟩
      · constructor
        · rintro (⟨hu, hv⟩ | ⟨hu, hv⟩)
          · exact Or.inr ⟨p.injective (hu.trans h2.symm), p.injective (hv.trans h1.symm)⟩
          · exact Or.inl ⟨p.injective (hu.trans h1.symm), p.injective (hv.trans h2.symm)⟩
        · rintro (⟨rfl, rfl⟩ | ⟨rfl, rfl⟩)
          · exact Or.inr ⟨h1, h2⟩
          · exact Or.inl ⟨h2, h1⟩
    simp only [addEdgeUndir]
    by_cases h : mkUnordPair u v = e
    · have hp : mkUnordPair (p.toFun u) (p.toFun v) = e := hiff.mpr h
      simp [h, hp, hpG.2 u v]
    · have hp : mkUnordPair (p.toFun u) (p.toFun v) ≠ e := fun hh => h (hiff.mp hh)
      simp [h, hp, hpG.2 u v]

/-- Theorem 4.1d (Single-Edge Stabilizer Invariance, Undirected Remove):
    Holds universally for simple edges, multi-edges (`mult ≥ 2`), AND self-loops (`u = v`)! -/
theorem single_edge_stabilizer_invariance_remove_undir {n : Nat}
    (G : UndirMultigraph n) (e : UnordPair n) (hpos : 1 ≤ G.emult e.val.1 e.val.2) (p : Perm n) :
    ((AutUndir G).mem p ∧ (AutUndir (removeEdgeUndir G e)).mem p) ↔
    (ActionStab (undirPairAction n) (AutUndir G) e).mem p := by
  have he_mk : mkUnordPair e.val.1 e.val.2 = e :=
    Subtype.ext ((normPair_eq_self_iff e.val.1 e.val.2).mpr e.property)
  constructor
  · rintro ⟨hpG, hpG'⟩
    refine ⟨hpG, ?_⟩
    have h1 := hpG'.2 e.val.1 e.val.2
    have h0 := hpG.2 e.val.1 e.val.2
    simp only [removeEdgeUndir, he_mk, ↓reduceIte] at h1
    by_cases he : mkUnordPair (p.toFun e.val.1) (p.toFun e.val.2) = e
    · exact he
    · simp only [he, ↓reduceIte] at h1
      omega
  · rintro ⟨hpG, hfix⟩
    refine ⟨hpG, hpG.1, ?_⟩
    intro u v
    have hfix' : mkUnordPair (p.toFun e.val.1) (p.toFun e.val.2) = mkUnordPair e.val.1 e.val.2 := by
      rw [he_mk]; exact hfix
    have hiff : mkUnordPair (p.toFun u) (p.toFun v) = e ↔ mkUnordPair u v = e := by
      rw [← he_mk, mkUnordPair_eq_iff, mkUnordPair_eq_iff]
      rcases (mkUnordPair_eq_iff _ _ _ _).mp hfix' with ⟨h1, h2⟩ | ⟨h1, h2⟩
      · constructor
        · rintro (⟨hu, hv⟩ | ⟨hu, hv⟩)
          · exact Or.inl ⟨p.injective (hu.trans h1.symm), p.injective (hv.trans h2.symm)⟩
          · exact Or.inr ⟨p.injective (hu.trans h2.symm), p.injective (hv.trans h1.symm)⟩
        · rintro (⟨rfl, rfl⟩ | ⟨rfl, rfl⟩)
          · exact Or.inl ⟨h1, h2⟩
          · exact Or.inr ⟨h2, h1⟩
      · constructor
        · rintro (⟨hu, hv⟩ | ⟨hu, hv⟩)
          · exact Or.inr ⟨p.injective (hu.trans h2.symm), p.injective (hv.trans h1.symm)⟩
          · exact Or.inl ⟨p.injective (hu.trans h1.symm), p.injective (hv.trans h2.symm)⟩
        · rintro (⟨rfl, rfl⟩ | ⟨rfl, rfl⟩)
          · exact Or.inr ⟨h1, h2⟩
          · exact Or.inl ⟨h2, h1⟩
    simp only [removeEdgeUndir]
    by_cases h : mkUnordPair u v = e
    · have hp : mkUnordPair (p.toFun u) (p.toFun v) = e := hiff.mpr h
      simp [h, hp, hpG.2 u v]
    · have hp : mkUnordPair (p.toFun u) (p.toFun v) ≠ e := fun hh => h (hiff.mp hh)
      simp [h, hp, hpG.2 u v]

/-- Theorem 4.2 (Stabilizer Equality between `G` and `G' = addEdge G e`):
    `Stab_{Aut(G)}(e)` and `Stab_{Aut(G')}(e)` are IDENTICAL subgroups! -/
theorem edge_stab_eq_after_add_undir {n : Nat}
    (G : UndirMultigraph n) (e : UnordPair n) (p : Perm n) :
    (ActionStab (undirPairAction n) (AutUndir G) e).mem p ↔
    (ActionStab (undirPairAction n) (AutUndir (addEdgeUndir G e)) e).mem p := by
  have he_mk : mkUnordPair e.val.1 e.val.2 = e :=
    Subtype.ext ((normPair_eq_self_iff e.val.1 e.val.2).mpr e.property)
  constructor
  · intro hp
    exact ⟨((single_edge_stabilizer_invariance_add_undir G e p).mpr hp).2, hp.2⟩
  · rintro ⟨hpG', hfix⟩
    have hfix' : mkUnordPair (p.toFun e.val.1) (p.toFun e.val.2) = mkUnordPair e.val.1 e.val.2 := by
      rw [he_mk]; exact hfix
    have hiff : ∀ u v, mkUnordPair (p.toFun u) (p.toFun v) = e ↔ mkUnordPair u v = e := by
      intro u v
      rw [← he_mk, mkUnordPair_eq_iff, mkUnordPair_eq_iff]
      rcases (mkUnordPair_eq_iff _ _ _ _).mp hfix' with ⟨h1, h2⟩ | ⟨h1, h2⟩
      · constructor
        · rintro (⟨hu, hv⟩ | ⟨hu, hv⟩)
          · exact Or.inl ⟨p.injective (hu.trans h1.symm), p.injective (hv.trans h2.symm)⟩
          · exact Or.inr ⟨p.injective (hu.trans h2.symm), p.injective (hv.trans h1.symm)⟩
        · rintro (⟨rfl, rfl⟩ | ⟨rfl, rfl⟩)
          · exact Or.inl ⟨h1, h2⟩
          · exact Or.inr ⟨h2, h1⟩
      · constructor
        · rintro (⟨hu, hv⟩ | ⟨hu, hv⟩)
          · exact Or.inr ⟨p.injective (hu.trans h2.symm), p.injective (hv.trans h1.symm)⟩
          · exact Or.inl ⟨p.injective (hu.trans h1.symm), p.injective (hv.trans h2.symm)⟩
        · rintro (⟨rfl, rfl⟩ | ⟨rfl, rfl⟩)
          · exact Or.inr ⟨h1, h2⟩
          · exact Or.inl ⟨h2, h1⟩
    refine ⟨⟨hpG'.1, ?_⟩, hfix⟩
    intro u v
    have h2 := hpG'.2 u v
    simp only [addEdgeUndir] at h2
    by_cases h : mkUnordPair u v = e
    · have hp : mkUnordPair (p.toFun u) (p.toFun v) = e := (hiff u v).mpr h
      simp only [h, hp, ↓reduceIte] at h2
      omega
    · have hp : mkUnordPair (p.toFun u) (p.toFun v) ≠ e := fun hh => h ((hiff u v).mp hh)
      simp only [h, hp, ↓reduceIte] at h2
      exact h2

theorem edge_stab_eq_after_add_dir {n : Nat}
    (G : DirMultigraph n) (e : Fin n × Fin n) (p : Perm n) :
    (ActionStab (dirPairAction n) (AutDir G) e).mem p ↔
    (ActionStab (dirPairAction n) (AutDir (addEdgeDir G e)) e).mem p := by
  constructor
  · intro hp
    exact ⟨((single_edge_stabilizer_invariance_add_dir G e p).mpr hp).2, hp.2⟩
  · rintro ⟨hpG', hfix⟩
    have he1 : p.toFun e.1 = e.1 := congrArg Prod.fst hfix
    have he2 : p.toFun e.2 = e.2 := congrArg Prod.snd hfix
    have hiff : ∀ u v, (p.toFun u = e.1 ∧ p.toFun v = e.2) ↔ (u = e.1 ∧ v = e.2) := by
      intro u v
      constructor
      · rintro ⟨hu, hv⟩
        exact ⟨p.injective (hu.trans he1.symm), p.injective (hv.trans he2.symm)⟩
      · rintro ⟨rfl, rfl⟩; exact ⟨he1, he2⟩
    refine ⟨⟨hpG'.1, ?_⟩, hfix⟩
    intro u v
    have h2 := hpG'.2 u v
    simp only [addEdgeDir] at h2
    split at h2 <;> split at h2
    · omega
    · rename_i h1 h2'; exact absurd ((hiff u v).mp h1) h2'
    · rename_i h1 h2'; exact absurd ((hiff u v).mpr h2') h1
    · exact h2

/-- Theorem 4.3 (Unique-Multiplicity Fast-Path Theorem, verifying `_is_unique_edge_after_edit`
    in `src/dynamic_canonical.jl` lines 693-761):
    If `e` is the UNIQUE edge in `G' = addEdgeUndir G e` with multiplicity `m_new`,
    then the ENTIRE automorphism group `Aut(G')` equals `EdgeStab(Aut(G), e)`! -/
theorem unique_mult_aut_eq_edge_stab_undir {n : Nat}
    (G : UndirMultigraph n) (e : UnordPair n)
    (huniq : ∀ u v, mkUnordPair u v ≠ e → G.emult u v ≠ G.emult e.val.1 e.val.2 + 1)
    (p : Perm n) :
    (AutUndir (addEdgeUndir G e)).mem p ↔
    (ActionStab (undirPairAction n) (AutUndir G) e).mem p := by
  have he_mk : mkUnordPair e.val.1 e.val.2 = e :=
    Subtype.ext ((normPair_eq_self_iff e.val.1 e.val.2).mpr e.property)
  constructor
  · intro hpG'
    have hfix : mkUnordPair (p.toFun e.val.1) (p.toFun e.val.2) = e := by
      by_cases h : mkUnordPair (p.toFun e.val.1) (p.toFun e.val.2) = e
      · exact h
      · have h2 := hpG'.2 e.val.1 e.val.2
        simp only [addEdgeUndir, he_mk, h, ↓reduceIte] at h2
        exact absurd h2 (huniq (p.toFun e.val.1) (p.toFun e.val.2) h)
    exact (edge_stab_eq_after_add_undir G e p).mpr ⟨hpG', hfix⟩
  · intro hp
    exact ((single_edge_stabilizer_invariance_add_undir G e p).mpr hp).2

/-- Theorem 4.3b (Unique-Multiplicity Fast-Path Theorem, Directed Add):
    If `e` is the UNIQUE directed edge in `G' = addEdgeDir G e` with multiplicity `m_new`,
    then `Aut(G') = EdgeStab(Aut(G), e)`. -/
theorem unique_mult_aut_eq_edge_stab_dir {n : Nat}
    (G : DirMultigraph n) (e : Fin n × Fin n)
    (huniq : ∀ u v, ¬(u = e.1 ∧ v = e.2) → G.emult u v ≠ G.emult e.1 e.2 + 1)
    (p : Perm n) :
    (AutDir (addEdgeDir G e)).mem p ↔
    (ActionStab (dirPairAction n) (AutDir G) e).mem p := by
  constructor
  · intro hpG'
    have hfix : (dirPairAction n).act p e = e := by
      by_cases h : p.toFun e.1 = e.1 ∧ p.toFun e.2 = e.2
      · exact Prod.ext h.1 h.2
      · have h2 := hpG'.2 e.1 e.2
        simp only [addEdgeDir, and_self, h, ↓reduceIte] at h2
        exact absurd h2 (huniq (p.toFun e.1) (p.toFun e.2) h)
    exact (edge_stab_eq_after_add_dir G e p).mpr ⟨hpG', hfix⟩
  · intro hp
    exact ((single_edge_stabilizer_invariance_add_dir G e p).mpr hp).2

/-- Helper: stabilizer equality for `removeEdgeUndir` when `1 ≤ G.emult e.val.1 e.val.2`. -/
theorem edge_stab_eq_after_remove_undir {n : Nat}
    (G : UndirMultigraph n) (e : UnordPair n) (hpos : 1 ≤ G.emult e.val.1 e.val.2) (p : Perm n) :
    (ActionStab (undirPairAction n) (AutUndir G) e).mem p ↔
    (ActionStab (undirPairAction n) (AutUndir (removeEdgeUndir G e)) e).mem p := by
  have he_mk : mkUnordPair e.val.1 e.val.2 = e :=
    Subtype.ext ((normPair_eq_self_iff e.val.1 e.val.2).mpr e.property)
  constructor
  · intro hp
    exact ⟨((single_edge_stabilizer_invariance_remove_undir G e hpos p).mpr hp).2, hp.2⟩
  · rintro ⟨hpG', hfix⟩
    have hfix' : mkUnordPair (p.toFun e.val.1) (p.toFun e.val.2) = mkUnordPair e.val.1 e.val.2 := by
      rw [he_mk]; exact hfix
    have hiff : ∀ u v, mkUnordPair (p.toFun u) (p.toFun v) = e ↔ mkUnordPair u v = e := by
      intro u v
      rw [← he_mk, mkUnordPair_eq_iff, mkUnordPair_eq_iff]
      rcases (mkUnordPair_eq_iff _ _ _ _).mp hfix' with ⟨h1, h2⟩ | ⟨h1, h2⟩
      · constructor
        · rintro (⟨hu, hv⟩ | ⟨hu, hv⟩)
          · exact Or.inl ⟨p.injective (hu.trans h1.symm), p.injective (hv.trans h2.symm)⟩
          · exact Or.inr ⟨p.injective (hu.trans h2.symm), p.injective (hv.trans h1.symm)⟩
        · rintro (⟨rfl, rfl⟩ | ⟨rfl, rfl⟩)
          · exact Or.inl ⟨h1, h2⟩
          · exact Or.inr ⟨h2, h1⟩
      · constructor
        · rintro (⟨hu, hv⟩ | ⟨hu, hv⟩)
          · exact Or.inr ⟨p.injective (hu.trans h2.symm), p.injective (hv.trans h1.symm)⟩
          · exact Or.inl ⟨p.injective (hu.trans h1.symm), p.injective (hv.trans h2.symm)⟩
        · rintro (⟨rfl, rfl⟩ | ⟨rfl, rfl⟩)
          · exact Or.inr ⟨h1, h2⟩
          · exact Or.inl ⟨h2, h1⟩
    refine ⟨⟨hpG'.1, ?_⟩, hfix⟩
    intro u v
    have h2 := hpG'.2 u v
    simp only [removeEdgeUndir] at h2
    by_cases h : mkUnordPair u v = e
    · have hp : mkUnordPair (p.toFun u) (p.toFun v) = e := (hiff u v).mpr h
      simp only [h, hp, ↓reduceIte] at h2
      have hsame : G.emult u v = G.emult e.val.1 e.val.2 := by
        rcases (mkUnordPair_eq_iff u v e.val.1 e.val.2).mp (h.trans he_mk.symm) with ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩
        · rfl
        · exact G.symm _ _
      have hsame_p : G.emult (p.toFun u) (p.toFun v) = G.emult e.val.1 e.val.2 := by
        rcases (mkUnordPair_eq_iff (p.toFun u) (p.toFun v) e.val.1 e.val.2).mp (hp.trans he_mk.symm) with
          ⟨hpu, hpv⟩ | ⟨hpu, hpv⟩
        · rw [hpu, hpv]
        · rw [hpu, hpv, G.symm]
      rw [hsame, hsame_p]
    · have hp : mkUnordPair (p.toFun u) (p.toFun v) ≠ e := fun hh => h ((hiff u v).mp hh)
      simp only [h, hp, ↓reduceIte] at h2
      exact h2

/-- Helper: two subgroups with identical membership predicates have identical cardinality. -/
theorem subgroupCard_eq_of_iff {n : Nat} (G₁ G₂ : Subgroup n)
    [DecidablePred G₁.mem] [DecidablePred G₂.mem]
    (hiff : ∀ p, G₁.mem p ↔ G₂.mem p) :
    subgroupCard G₁ = subgroupCard G₂ := by
  apply FinEnum.card_eq_of_equiv
  exact
    { toFun := fun ⟨p, hp⟩ => ⟨p, (hiff p).mp hp⟩
      invFun := fun ⟨p, hp⟩ => ⟨p, (hiff p).mpr hp⟩
      left_inv := fun _ => rfl
      right_inv := fun _ => rfl }

/-- Theorem 4.4a (Dynamic Edge-Edit Symmetry-Factor Ratio Cross-Multiplication Identity,
    Undirected Multigraphs: Simple Edges, Multi-Edges, AND Self-Loops):
    `|Aut(G')| * |Orb_{Aut(G)}(e)| = |Aut(G)| * |Orb_{Aut(G')}(e)|`. -/
theorem symmetry_factor_ratio_cross_mul_undir {n : Nat}
    (G : UndirMultigraph n) (e : UnordPair n) :
    let G' := addEdgeUndir G e
    subgroupCard (AutUndir G') * actionOrbitCard (FinEnum.unordPair n) (undirPairAction n) (AutUndir G) e =
    subgroupCard (AutUndir G) * actionOrbitCard (FinEnum.unordPair n) (undirPairAction n) (AutUndir G') e := by
  intro G'
  have hG := orbit_stabilizer_card (FinEnum.unordPair n) (undirPairAction n) (AutUndir G) e
  have hG' := orbit_stabilizer_card (FinEnum.unordPair n) (undirPairAction n) (AutUndir G') e
  have hS : subgroupCard (ActionStab (undirPairAction n) (AutUndir G) e) =
            subgroupCard (ActionStab (undirPairAction n) (AutUndir G') e) :=
    subgroupCard_eq_of_iff _ _ (edge_stab_eq_after_add_undir G e)
  rw [hG, hG', ← hS]
  rw [Nat.mul_right_comm, Nat.mul_comm (actionOrbitCard _ _ (AutUndir G') e), Nat.mul_right_comm]

/-- Theorem 4.4b (Dynamic Edge-Edit Symmetry-Factor Ratio Cross-Multiplication Identity,
    Directed Multigraphs: Simple Edges, Multi-Edges, AND Self-Loops):
    `|Aut(G')| * |Orb_{Aut(G)}(e)| = |Aut(G)| * |Orb_{Aut(G')}(e)|`. -/
theorem symmetry_factor_ratio_cross_mul_dir {n : Nat}
    (G : DirMultigraph n) (e : Fin n × Fin n) :
    let G' := addEdgeDir G e
    subgroupCard (AutDir G') * actionOrbitCard (FinEnum.dirPair n) (dirPairAction n) (AutDir G) e =
    subgroupCard (AutDir G) * actionOrbitCard (FinEnum.dirPair n) (dirPairAction n) (AutDir G') e := by
  intro G'
  have hG := orbit_stabilizer_card (FinEnum.dirPair n) (dirPairAction n) (AutDir G) e
  have hG' := orbit_stabilizer_card (FinEnum.dirPair n) (dirPairAction n) (AutDir G') e
  have hS : subgroupCard (ActionStab (dirPairAction n) (AutDir G) e) =
            subgroupCard (ActionStab (dirPairAction n) (AutDir G') e) :=
    subgroupCard_eq_of_iff _ _ (edge_stab_eq_after_add_dir G e)
  rw [hG, hG', ← hS]
  rw [Nat.mul_right_comm, Nat.mul_comm (actionOrbitCard _ _ (AutDir G') e), Nat.mul_right_comm]

/-- Theorem 4.5 (Full Multigraph Symmetry Factor Cross-Multiplication Identity):
    Given `symFactor(G) = |Aut(G)| * multFactor(G)` and
    `multFactor(G') = multFactor(G) * (m_new * loopFactor)` (where `m_new = m_old + 1` and
    `loopFactor = 2` for undirected self-loops, `1` otherwise),
    `symFactor(G') * |Orb_{Aut(G)}(e)| = symFactor(G) * |Orb_{Aut(G')}(e)| * (m_new * loopFactor)`. -/
theorem full_multigraph_symmetry_factor_identity {n : Nat}
    (G : UndirMultigraph n) (e : UnordPair n)
    (multFactor_G edgeFactor : Nat) :
    let G' := addEdgeUndir G e
    let symG := subgroupCard (AutUndir G) * multFactor_G
    let symG' := subgroupCard (AutUndir G') * (multFactor_G * edgeFactor)
    symG' * actionOrbitCard (FinEnum.unordPair n) (undirPairAction n) (AutUndir G) e =
    symG * actionOrbitCard (FinEnum.unordPair n) (undirPairAction n) (AutUndir G') e * edgeFactor := by
  intro G' symG symG'
  have hcross := symmetry_factor_ratio_cross_mul_undir G e
  dsimp only [symG, symG']
  calc
    subgroupCard (AutUndir G') * (multFactor_G * edgeFactor) *
        actionOrbitCard (FinEnum.unordPair n) (undirPairAction n) (AutUndir G) e
      = (subgroupCard (AutUndir G') *
          actionOrbitCard (FinEnum.unordPair n) (undirPairAction n) (AutUndir G) e) *
          (multFactor_G * edgeFactor) := by
            rw [Nat.mul_right_comm]
    _ = (subgroupCard (AutUndir G) *
          actionOrbitCard (FinEnum.unordPair n) (undirPairAction n) (AutUndir G') e) *
          (multFactor_G * edgeFactor) := by rw [hcross]
    _ = subgroupCard (AutUndir G) * multFactor_G *
          actionOrbitCard (FinEnum.unordPair n) (undirPairAction n) (AutUndir G') e * edgeFactor := by
            rw [← Nat.mul_assoc, Nat.mul_right_comm (subgroupCard (AutUndir G)) _ multFactor_G]

/-- Theorem 4.4c (Dynamic Edge-Edit Symmetry-Factor Ratio Cross-Multiplication Identity,
    Undirected Remove: Simple Edges, Multi-Edges, AND Self-Loops):
    `|Aut(G')| * |Orb_{Aut(G)}(e)| = |Aut(G)| * |Orb_{Aut(G')}(e)|` for `G' = G \ e`. -/
theorem symmetry_factor_ratio_cross_mul_remove_undir {n : Nat}
    (G : UndirMultigraph n) (e : UnordPair n) (hpos : 1 ≤ G.emult e.val.1 e.val.2) :
    let G' := removeEdgeUndir G e
    subgroupCard (AutUndir G') * actionOrbitCard (FinEnum.unordPair n) (undirPairAction n) (AutUndir G) e =
    subgroupCard (AutUndir G) * actionOrbitCard (FinEnum.unordPair n) (undirPairAction n) (AutUndir G') e := by
  intro G'
  have hG := orbit_stabilizer_card (FinEnum.unordPair n) (undirPairAction n) (AutUndir G) e
  have hG' := orbit_stabilizer_card (FinEnum.unordPair n) (undirPairAction n) (AutUndir G') e
  have hS : subgroupCard (ActionStab (undirPairAction n) (AutUndir G) e) =
            subgroupCard (ActionStab (undirPairAction n) (AutUndir G') e) :=
    subgroupCard_eq_of_iff _ _ (edge_stab_eq_after_remove_undir G e hpos)
  rw [hG, hG', ← hS]
  rw [Nat.mul_right_comm, Nat.mul_comm (actionOrbitCard _ _ (AutUndir G') e), Nat.mul_right_comm]

/-- Theorem 4.6 (Dirty-Edit Filter Soundness for `_preserves_dirty_edits` in `src/dynamic_canonical.jl`):
    If `p` preserves `f₀ : X → V`, `f₁` agrees with `f₀` outside a dirty set `D`, and
    `f₁ (act p x) = f₁ x` and `f₁ (act p⁻¹ x) = f₁ x` for all `x ∈ D`, then `p` preserves `f₁` everywhere. -/
theorem dirty_edits_preserves_sound {n : Nat} {X V : Type u}
    (A : PermAction n X) (f₀ f₁ : X → V) (D : X → Prop) (p : Perm n)
    (h0 : ∀ x, f₀ (A.act p x) = f₀ x)
    (hagree : ∀ x, ¬ D x → f₁ x = f₀ x)
    (hdirty_fwd : ∀ x, D x → f₁ (A.act p x) = f₁ x)
    (hdirty_inv : ∀ x, D x → f₁ (A.act p.inv x) = f₁ x) :
    ∀ x, f₁ (A.act p x) = f₁ x := by
  intro x
  by_cases hx : D x
  · exact hdirty_fwd x hx
  · by_cases hpx : D (A.act p x)
    · have hinv := hdirty_inv (A.act p x) hpx
      rw [← A.act_mul, Perm.inv_mul_cancel, A.act_one] at hinv
      exact hinv.symm
    · rw [hagree (A.act p x) hpx, hagree x hx, h0 x]

end GraphCombinationsAudit

import PepRK.BridgeCheck

/-!
# Linear relations between stage functions, and what they imply for the free trees

Let `X = ∑ₖ λₖ τₖ` be a linear combination of rooted trees.  We call it a *relation* of the method `(A, b)` if

  `∑ₖ λₖ stage(τₖ) = 0`  (in every stage)  and  `∑ₖ λₖ ∏ u(branches of τₖ) = 0`,

and an *exact* relation if also `∑ₖ λₖ coStage(τₖ) = 0` in every stage.  From the bilinearity `epair_bilin`:

* `IsExactRel.mul`: an exact relation can be multiplied by any rooted tree: `∑ₖ λₖ E(τₖ σ) = 0`;
* `IsRel.mul`: the product of two relations vanishes: `∑ₖ ∑ₗ λₖ μₗ E(τₖ σₗ) = 0`.

These are linear equations between the numbers `E(T)`; they are the reason for the dependencies between the order
conditions of methods with few stages.  The second part of the file is a checker, run by the kernel, that derives
`E(T) = 0` for further free trees `T` from such equations (`derive`, `derive_sound`), and
`energyOrder_of_derivation`: if all trees of the tables `bridge2`, `bridge3` are derived, then the method is
energy-preserving of order `q`.
-/

namespace PepRK
open RTree Table

/-! ## Relations -/

section Form
variable {R : Type*} [CommRing R] {s : ℕ}

/-- `X` is a linear relation between the stage functions and between the root products. -/
structure IsRel (A : Fin s → Fin s → R) (b : Fin s → R) (X : List (RTree × R)) : Prop where
  stage : ∀ i, tsumBy (fun t => stage A t i) X = 0
  root : tsumBy (rootProd A b) X = 0

/-- A relation that also holds for the covectors `coStage`. -/
structure IsExactRel (A : Fin s → Fin s → R) (b : Fin s → R) (X : List (RTree × R)) : Prop extends IsRel A b X where
  co : ∀ i, tsumBy (fun t => coStage A b t i) X = 0

variable {A : Fin s → Fin s → R} {b : Fin s → R} {X Y : List (RTree × R)}

theorem IsRel.nil : IsRel A b [] := ⟨fun _ => rfl, rfl⟩
theorem IsExactRel.nil : IsExactRel A b [] := ⟨.nil, fun _ => rfl⟩

/-- **The product of two relations.** -/
theorem IsRel.mul (hX : IsRel A b X) (hY : IsRel A b Y) : tsumBy (fun x => tsumBy (epair A b x) Y) X = 0 := by
  rw [epair_bilin, hX.root]
  simp only [hX.stage, hY.stage, mul_zero, zero_mul, Finset.sum_const_zero, sub_zero]

theorem tsumBy_single {α : Type*} (g : α → R) (x : α) : tsumBy g [(x, 1)] = g x := by simp [tsumBy]

/-- **An exact relation can be multiplied by any rooted tree.** -/
theorem IsExactRel.mul (hX : IsExactRel A b X) (σ : RTree) : tsumBy (fun x => epair A b x σ) X = 0 := by
  have h := epair_bilin A b X [(σ, 1)]
  simp only [tsumBy_single] at h
  rw [h, hX.root]
  simp only [hX.stage, hX.co, mul_zero, zero_mul, Finset.sum_const_zero, sub_zero]

/-- The sum of the components of `∑ₖ λₖ coStage(τₖ)` is determined by the free trees `τₖ` themselves. -/
theorem sum_coStage (X : List (RTree × R)) : ∑ i, tsumBy (fun t => coStage A b t i) X =
    tsumBy (rootProd A b) X - tsumBy (fun x => epair A b x leaf) X := by
  have h := epair_bilin A b X [(leaf, 1)]
  have h1 : rootProd A b leaf = 1 := by simp [rootProd, leaf, children_node]
  have h2 : ∀ i, stage A leaf i = 1 := fun i => by rw [leaf, stage_node, stageL_nil]
  have h3 : ∀ i, coStage A b leaf i = 0 := fun i => by rw [leaf, coStage_node, coStageL_nil]
  simp only [tsumBy_single, h1, h2, h3, mul_one, zero_mul, Finset.sum_const_zero, sub_zero] at h
  rw [h]; ring

/-- One component of the exactness condition is superfluous. -/
theorem IsRel.exact_of_drop (hX : IsRel A b X) {i₀ : Fin s} (h0 : tsumBy (fun x => epair A b x leaf) X = 0)
    (h : ∀ i, i ≠ i₀ → tsumBy (fun t => coStage A b t i) X = 0) : IsExactRel A b X := by
  refine ⟨hX, fun i => ?_⟩
  by_cases hi : i = i₀
  · have h1 := sum_coStage (A := A) (b := b) X
    rw [hX.root, h0, sub_zero, Finset.sum_eq_single i₀ (fun j _ hj => h j hj)
      fun h => absurd (Finset.mem_univ _) h] at h1
    rw [hi, h1]
  · exact h i hi

end Form

/-! ## The checker -/

/-- The elementary weight of the tree number `i`, for a method of classical order `p`: the constant `1/γ` up to order
`p`, and an atom otherwise. -/
def valC (p i : Nat) : Poly :=
  bif Nat.ble (rec i).order p then [([], 1 / ((rec i).gamma : Rat))] else [([i], 1)]

/-- `E(T)` as a polynomial in the elementary weights of the orders `> p`; the trees are given by their numbers. -/
def pairC (p x y : Nat) : Option Poly := pairP (valC p) (tree x) (tree y)

/-- Are two polynomials equal up to the sign? -/
def Poly.eqv (a b : Poly) : Bool := (Poly.add (-1) a b).isNil || (Poly.add 1 a b).isNil

/-- Is the polynomial zero, or up to the sign in the list? -/
def isKnown : List Poly → Poly → Bool
  | [], a => a.isNil
  | k :: l, a => Poly.eqv a k || isKnown l a

/-- Is `E(T)` known to be zero, for the tree `T` obtained from the trees number `x` and `y`? -/
def knownPair (p : Nat) (known : List Poly) (x y : Nat) : Bool :=
  match pairC p x y with
  | some a => isKnown known a
  | none => false

/-- What the checker has to know about a relation: is it exact; the numbers of its trees, together with the information
whether the coefficient is known to be nonzero. -/
abbrev RelInfo := Bool × List (Nat × Bool)

/-- A deduction step. -/
inductive RStep
  /-- multiply the exact relation `k` by the tree `σ`, and solve for the term number `t` of the relation -/
  | w (k σ t : Nat)
  /-- multiply the relations `k` and `l`, and solve for the product of the terms number `t` and `u` -/
  | pp (k l t u : Nat)

/-- The tree of the term number `t`, if its coefficient is not zero and all other trees pass the test `ok`. -/
def target (ok : Nat → Bool) : Nat → List (Nat × Bool) → Option Nat
  | _, [] => none
  | 0, (x, nz) :: l => bif nz && allB (fun a => ok a.1) l then some x else none
  | t + 1, (x, _) :: l => bif ok x then target ok t l else none

/-- The free tree, as a pair of rooted trees, that is obtained by a deduction step; `kp x y` tells whether `E(T) = 0` is
known for the tree `T` obtained from the trees number `x` and `y`. -/
def stepPair (kp : Nat → Nat → Bool) (Rs : List RelInfo) : RStep → Option (Nat × Nat)
  | .w k σ t => bif (Rs.getD k (true, [])).1 then
      (match target (fun x => kp x σ) t (Rs.getD k (true, [])).2 with
        | some x => some (x, σ)
        | none => none)
    else none
  | .pp k l t u =>
      match target (fun x => allB (fun a => kp x a.1) (Rs.getD l (true, [])).2) t (Rs.getD k (true, [])).2 with
      | some x => (match target (fun y => kp x y) u (Rs.getD l (true, [])).2 with
        | some y => some (x, y)
        | none => none)
      | none => none

/-- Run the deduction steps. -/
def derive (p : Nat) (Rs : List RelInfo) : List RStep → List Poly → Option (List Poly)
  | [], known => some known
  | st :: l, known => match stepPair (knownPair p known) Rs st with
    | none => none
    | some (x, y) => match pairC p x y with
      | none => none
      | some a => derive p Rs l (a :: known)

/-- The polynomials of a list of free trees. -/
def pairsC (p : Nat) : List (Nat × Nat) → Option (List Poly)
  | [] => some []
  | (x, y) :: l => match pairC p x y, pairsC p l with
    | some a, some r => some (a :: r)
    | _, _ => none

/-- The table of free trees for the classical order `p ≥ 2`. -/
def bridgeOf (p : Nat) : List RelData.BStep := bif Nat.beq p 2 then RelData.bridge2 else RelData.bridge3

/-- The free trees `pairs` and the relations `Rs` imply `E(T) = 0` for all trees of the table up to order `q`. -/
def checkDerivation (p q : Nat) (Rs : List RelInfo) (pairs : List (Nat × Nat)) (steps : List RStep) : Bool :=
  match pairsC p pairs with
  | none => false
  | some k₀ => match derive p Rs steps k₀ with
    | none => false
    | some k => allB (fun st => bif Nat.ble st.r q then knownPair p k st.x st.y else true) (bridgeOf p)

/-- The free trees `pairs` are among those of the table up to order `q`. -/
def checkConverse (p q : Nat) (pairs : List (Nat × Nat)) : Bool :=
  match pairsC p (((bridgeOf p).filter fun st => Nat.ble st.r q).map fun st => (st.x, st.y)) with
  | none => false
  | some k => allB (fun t => knownPair p k t.1 t.2) pairs

/-! ## Soundness -/

section Sound
open Poly
variable {K : Type*} [Field K] [CharZero K] {s : ℕ} {A : Fin s → Fin s → K} {b : Fin s → K} {p : ℕ}

/-- The trees of a relation are given by numbers. -/
def byTree (X : List (ℕ × K)) : List (RTree × K) := X.map fun a => (tree a.1, a.2)

/-- The information about a relation is correct. -/
structure RelOk (A : Fin s → Fin s → K) (b : Fin s → K) (R : RelInfo) (X : List (ℕ × K)) : Prop where
  supp : List.Forall₂ (fun a x => a.1 = x.1 ∧ (a.2 = true → x.2 ≠ 0)) R.2 X
  rel : IsRel A b (byTree X)
  exact : R.1 = true → IsExactRel A b (byTree X)

theorem valC_sound (H : HasOrder A b p) (i : ℕ) (hi : i < 200) :
    pval (fun i => Phi A b (tree i)) (valC p i) = Phi A b (tree i) := by
  obtain ⟨h1, h2, -⟩ := tables_scalars hi
  rw [valC]
  cases h : Nat.ble (rec i).order p with
  | true =>
    have h3 := H (tree i) (by rw [h1]; exact Nat.le_of_ble_eq_true h)
    rw [h2] at h3
    generalize (rec i).gamma = g at h3 ⊢
    rw [Bool.cond_true, h3, pval_cons, pval_nil, List.map_nil, List.prod_nil]
    push_cast; ring
  | false =>
    rw [Bool.cond_false, pval_cons, pval_nil, List.map_cons, List.map_nil, List.prod_cons, List.prod_nil]
    push_cast; ring

theorem pairC_sound (H : HasOrder A b p) {x y : ℕ} {a : Poly} (h : pairC p x y = some a) :
    pval (fun i => Phi A b (tree i)) a = epair A b (tree x) (tree y) := pairP_sound (valC_sound H) h

theorem eqv_sound {w : ℕ → K} {a c : Poly} (h : eqv a c = true) (hc : pval w c = 0) : pval w a = 0 := by
  rw [eqv, Bool.or_eq_true] at h
  rcases h with h | h
  · have h1 := congrArg (pval w) (isNil_eq h)
    rw [pval_add, hc, pval_nil] at h1
    push_cast at h1; linear_combination -h1
  · have h1 := congrArg (pval w) (isNil_eq h)
    rw [pval_add, hc, pval_nil] at h1
    push_cast at h1; linear_combination h1

theorem isKnown_sound {w : ℕ → K} : ∀ {known : List Poly} {a : Poly}, (∀ k ∈ known, pval w k = 0) →
    isKnown known a = true → pval w a = 0
  | [], a, _, h => by rw [isNil_eq h]; rfl
  | k :: l, a, hk, h => by
    rw [isKnown, Bool.or_eq_true] at h
    rcases h with h | h
    · exact eqv_sound h (hk k (by simp))
    · exact isKnown_sound (fun k' h' => hk k' (by simp [h'])) h

theorem knownPair_sound (H : HasOrder A b p) {known : List Poly}
    (hk : ∀ k ∈ known, pval (fun i => Phi A b (tree i)) k = 0) {x y : ℕ} (h : knownPair p known x y = true) :
    epair A b (tree x) (tree y) = 0 := by
  rw [knownPair] at h
  split at h
  · rename_i a ha
    rw [← pairC_sound H ha]; exact isKnown_sound hk h
  · exact absurd h (by simp)

omit [Field K] [CharZero K] in
theorem byTree_cons (x : ℕ × K) (X : List (ℕ × K)) : byTree (x :: X) = (tree x.1, x.2) :: byTree X := rfl

omit [CharZero K] in
/-- If all terms but one of a vanishing sum are zero, then so is the remaining one. -/
theorem target_sound {ok : ℕ → Bool} {g : RTree → K} (hok : ∀ x, ok x = true → g (tree x) = 0) :
    ∀ {S : List (ℕ × Bool)} {X : List (ℕ × K)} {t x₀ : ℕ},
      List.Forall₂ (fun a x => a.1 = x.1 ∧ (a.2 = true → x.2 ≠ 0)) S X → target ok t S = some x₀ →
      tsumBy g (byTree X) = 0 → g (tree x₀) = 0
  | _, _, t, _, .nil, h, _ => by cases t <;> exact absurd h (by simp [target])
  | (y, nz) :: S, x :: X, 0, x₀, .cons h1 h2, h, h0 => by
    rw [target] at h
    cases hc : (nz && allB (fun a => ok a.1) S) with
    | false => rw [hc] at h; exact absurd h (by simp)
    | true =>
      rw [hc, Bool.cond_true, Option.some.injEq] at h
      rw [Bool.and_eq_true, allB_iff] at hc
      have h3 : tsumBy g (byTree X) = 0 := by
        clear h h0 h1
        induction h2 with
        | nil => rfl
        | cons h4 _ ih =>
          rw [byTree_cons, tsumBy_cons, ← h4.1, hok _ (hc.2 _ (by simp)), mul_zero, zero_add]
          exact ih ⟨hc.1, fun a ha => hc.2 a (by simp [ha])⟩
      rw [byTree_cons, tsumBy_cons, h3, add_zero] at h0
      rw [← h, show y = x.1 from h1.1]
      exact (mul_eq_zero.1 h0).resolve_left (h1.2 hc.1)
  | (y, nz) :: S, x :: X, t + 1, x₀, .cons h1 h2, h, h0 => by
    rw [target] at h
    cases hc : ok y with
    | false => rw [hc] at h; exact absurd h (by simp)
    | true =>
      rw [hc, Bool.cond_true] at h
      have h3 := hok _ hc
      rw [show y = x.1 from h1.1] at h3
      rw [byTree_cons, tsumBy_cons, h3, mul_zero, zero_add] at h0
      exact target_sound hok h2 h h0

omit [CharZero K] in
theorem relOk_getD {Rs : List RelInfo} {Xs : List (List (ℕ × K))} (h : List.Forall₂ (RelOk A b) Rs Xs) (k : ℕ) :
    RelOk A b (Rs.getD k (true, [])) (Xs.getD k []) := by
  induction h generalizing k with
  | nil => exact ⟨.nil, .nil, fun _ => .nil⟩
  | cons h1 _ ih => cases k with
    | zero => exact h1
    | succ k => exact ih k

variable {Rs : List RelInfo} {Xs : List (List (ℕ × K))}

omit [CharZero K] in
theorem allKnown_sound {kp : ℕ → ℕ → Bool} (hk : ∀ x y, kp x y = true → epair A b (tree x) (tree y) = 0) (x : ℕ) :
    ∀ {S : List (ℕ × Bool)} {X : List (ℕ × K)},
      List.Forall₂ (fun a x => a.1 = x.1 ∧ (a.2 = true → x.2 ≠ 0)) S X →
      allB (fun a => kp x a.1) S = true → tsumBy (epair A b (tree x)) (byTree X) = 0
  | _, _, .nil, _ => rfl
  | a :: S, y :: X, .cons h1 h2, h => by
    rw [allB_iff] at h
    rw [byTree_cons, tsumBy_cons, ← h1.1, hk _ _ (h a (by simp)),
      allKnown_sound hk x h2 (allB_iff.2 fun c hc => h c (by simp [hc]))]
    ring

omit [CharZero K] in
/-- A deduction step is correct. -/
theorem stepPair_sound (hR : List.Forall₂ (RelOk A b) Rs Xs) {kp : ℕ → ℕ → Bool}
    (hk : ∀ x y, kp x y = true → epair A b (tree x) (tree y) = 0) {st : RStep} {x y : ℕ}
    (h : stepPair kp Rs st = some (x, y)) : epair A b (tree x) (tree y) = 0 := by
  cases st with
  | w k σ t =>
    have hr := relOk_getD hR k
    rw [stepPair] at h
    cases he : (Rs.getD k (true, [])).1 with
    | false => rw [he] at h; exact absurd h (by simp)
    | true =>
      rw [he, Bool.cond_true] at h
      split at h
      · rename_i x' hx
        rw [Option.some.injEq, Prod.mk.injEq] at h
        obtain ⟨rfl, rfl⟩ := h
        exact target_sound (g := fun x => epair A b x (tree σ)) (fun x hx => hk _ _ hx) hr.supp hx
          ((hr.exact he).mul (tree σ))
      · exact absurd h (by simp)
  | pp k l t u =>
    have hr := relOk_getD hR k
    have hr' := relOk_getD hR l
    rw [stepPair] at h
    split at h
    · rename_i x' hx
      split at h
      · rename_i y' hy
        rw [Option.some.injEq, Prod.mk.injEq] at h
        obtain ⟨rfl, rfl⟩ := h
        have h1 := target_sound (g := fun x => tsumBy (epair A b x) (byTree (Xs.getD l [])))
          (fun x hx => allKnown_sound hk x hr'.supp hx) hr.supp hx (hr.rel.mul hr'.rel)
        exact target_sound (g := epair A b (tree x')) (fun y hy => hk _ _ hy) hr'.supp hy h1
      · exact absurd h (by simp)
    · exact absurd h (by simp)

theorem derive_sound (H : HasOrder A b p) (hR : List.Forall₂ (RelOk A b) Rs Xs) : ∀ (steps : List RStep)
    (known k : List Poly), (∀ k ∈ known, pval (fun i => Phi A b (tree i)) k = 0) → derive p Rs steps known = some k →
    ∀ a ∈ k, pval (fun i => Phi A b (tree i)) a = 0
  | [], known, k, hk, h => by rw [derive, Option.some.injEq] at h; rw [← h]; exact hk
  | st :: l, known, k, hk, h => by
    rw [derive] at h
    split at h
    · exact absurd h (by simp)
    · rename_i x y hxy
      split at h
      · exact absurd h (by simp)
      · rename_i a ha
        refine derive_sound H hR l _ k (fun c hc => ?_) h
        rcases List.mem_cons.1 hc with rfl | hc
        · rw [pairC_sound H ha]; exact stepPair_sound hR (fun x y h => knownPair_sound H hk h) hxy
        · exact hk c hc

theorem pairsC_sound (H : HasOrder A b p) : ∀ (pairs : List (ℕ × ℕ)) (k : List Poly),
    (∀ t ∈ pairs, epair A b (tree t.1) (tree t.2) = 0) → pairsC p pairs = some k →
    ∀ a ∈ k, pval (fun i => Phi A b (tree i)) a = 0
  | [], k, _, h => by rw [pairsC, Option.some.injEq] at h; subst h; simp
  | (x, y) :: l, k, h0, h => by
    unfold pairsC at h
    split at h
    · rename_i a r ha hr
      rw [Option.some.injEq] at h; subst h
      intro c hc
      rcases List.mem_cons.1 hc with rfl | hc
      · rw [pairC_sound H ha]; exact h0 (x, y) (by simp)
      · exact pairsC_sound H l r (fun t ht => h0 t (by simp [ht])) hr c hc
    · exact absurd h (by simp)

/-- **Free trees.**  A method of classical order `p ≥ 2` is energy-preserving of order `q ≤ 8` iff `E(T) = 0` for the
trees of the table up to order `q`. -/
theorem energyOrder_iff_freeTrees (hp : 2 ≤ p) (H : HasOrder A b p) {q : ℕ} (hq : q ≤ 8) :
    HasEnergyOrder A b q ↔ ∀ st ∈ bridgeOf p, st.r ≤ q → epair A b (tree st.x) (tree st.y) = 0 := by
  cases h : Nat.beq p 2 with
  | true =>
    rw [bridgeOf, h, Bool.cond_true]
    exact energyOrder_iff_freeTrees_2 (fun t ht => H t (ht.trans hp)) hq
  | false =>
    rw [bridgeOf, h, Bool.cond_false]
    have h3 : 3 ≤ p := by
      rcases Nat.lt_or_ge 2 p with h1 | h1
      · exact h1
      · obtain rfl : p = 2 := by omega
        exact absurd h (by decide)
    exact energyOrder_iff_freeTrees_3 (fun t ht => H t (ht.trans h3)) hq

/-- **From the kept free trees and the relations to the energy-preserving order.** -/
theorem energyOrder_of_derivation {q : ℕ} {pairs : List (ℕ × ℕ)} {steps : List RStep}
    (h : checkDerivation p q Rs pairs steps = true) (hp : 2 ≤ p) (hq : q ≤ 8) (H : HasOrder A b p)
    (hR : List.Forall₂ (RelOk A b) Rs Xs) (hE : ∀ t ∈ pairs, epair A b (tree t.1) (tree t.2) = 0) :
    HasEnergyOrder A b q := by
  rw [checkDerivation] at h
  split at h
  · exact absurd h (by simp)
  · rename_i k₀ hk₀
    split at h
    · exact absurd h (by simp)
    · rename_i k hk
      refine (energyOrder_iff_freeTrees hp H hq).2 fun st hst hr => ?_
      have h1 := allB_iff.1 h st hst
      rw [Nat.ble_eq_true_of_le hr, Bool.cond_true] at h1
      exact knownPair_sound H (derive_sound H hR steps _ k (pairsC_sound H pairs k₀ hE hk₀) hk) h1

/-- The converse: the kept free trees vanish for energy-preserving methods. -/
theorem epair_of_converse {q : ℕ} {pairs : List (ℕ × ℕ)} (h : checkConverse p q pairs = true) (hp : 2 ≤ p) (hq : q ≤ 8)
    (H : HasOrder A b p) (HE : HasEnergyOrder A b q) : ∀ t ∈ pairs, epair A b (tree t.1) (tree t.2) = 0 := by
  rw [checkConverse] at h
  split at h
  · exact absurd h (by simp)
  · rename_i k hk
    refine fun t ht => knownPair_sound H (pairsC_sound H _ k (fun u hu => ?_) hk) (allB_iff.1 h t ht)
    obtain ⟨st, hst, rfl⟩ := List.mem_map.1 hu
    rw [List.mem_filter, Nat.ble_eq] at hst
    exact (energyOrder_iff_freeTrees hp H hq).1 HE st hst.1 hst.2

end Sound
end PepRK

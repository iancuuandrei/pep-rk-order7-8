import PepRK.RelData

/-!
# Free-tree functionals and the rows of the referee's tables

Let the method have classical order `p`, `p = 2` or `p = 3`.  The tables `bridge2`, `bridge3` express each row of the
referee's annihilator tables, evaluated at the modified vector field, as

  `c E(T) + ∑ (polynomial) · (earlier row)`,   `c ≠ 0`,

with a free tree `T`.  The Lean kernel verifies these polynomial identities.  Consequently

* `energyOrder_of_steps`: if `E(T) = 0` for the trees of the rows of the orders `≤ q`, then the method is
  energy-preserving of order `q`;
* `epair_eq_zero_of_steps`: the converse.

The kernel runs the checkers in `PepRK/BridgeCheck.lean`, which also contains the final theorems.
-/

namespace PepRK
open RTree Table RelData

/-! ## Checkers -/

/-- Row number `k` of order `r` of the referee's annihilator table. -/
def annRow (r k : Nat) : List (Nat × Int) := (ann r).getD k []

/-- A row as a polynomial in the coefficients of the modified vector field. -/
def rowV : List (Nat × Int) → Poly
  | [] => []
  | (i, c) :: l => Poly.merge [i] ((c : Rat) / (rec i).sigma) (fun b => b) (rowV l)

/-- Membership of a pair of naturals. -/
def memPair (r k : Nat) : List (Nat × Nat) → Bool
  | [] => false
  | (r', k') :: l => bif Nat.beq r r' && Nat.beq k k' then true else memPair r k l

/-- The sum of the multiples of earlier rows; `done` lists the rows that may be used. -/
def lowSum (done : List (Nat × Nat)) (r₀ : Nat) : List (Nat × Nat × Poly) → Option Poly
  | [] => some []
  | (r, k, m) :: l => bif memPair r k done && Nat.ble r r₀ then
      (match lowSum done r₀ l with
        | some a => some (Poly.mul m (rowV (annRow r k)) a)
        | none => none)
    else none

/-- Is the polynomial zero? -/
def Poly.isNil : Poly → Bool
  | [] => true
  | _ :: _ => false

/-- The identity of a row, for methods of order `p`. -/
def stepOk (p : Nat) (done : List (Nat × Nat)) (st : BStep) : Bool :=
  match pairP (valV p) (tree st.x) (tree st.y), lowSum done st.r st.low with
  | some e, some l => !(st.c == 0) && (Poly.add (-1) (rowV (annRow st.r st.k)) (Poly.add st.c e l)).isNil
  | _, _ => false

/-- The identities of all rows of a list. -/
def stepsOk (p : Nat) : List (Nat × Nat) → List BStep → Bool
  | _, [] => true
  | done, st :: l => stepOk p done st && stepsOk p ((st.r, st.k) :: done) l

/-- All rows of the orders `p + 1, …, 8` occur. -/
def coversOk (p : Nat) (steps : List BStep) : Bool :=
  allB (fun r => bif Nat.ble r p then true else
    allB (fun k => memPair r k (steps.map fun st => (st.r, st.k))) (List.range (ann r).length)) (List.range 9)

/-! ## Soundness -/

section Sound
open Poly
variable {K : Type*} [Field K] [CharZero K] {s : ℕ} {A : Fin s → Fin s → K} {b : Fin s → K} {p : ℕ}

/-- Value of a row at the modified vector field of a method. -/
def rowAt (A : Fin s → Fin s → K) (b : Fin s → K) (row : List (ℕ × ℤ)) : K :=
  (row.map fun p => (p.2 : K) * (modified (Phi A b) (tree p.1) / (rec p.1).sigma)).sum

theorem rowV_sound : ∀ row : List (ℕ × ℤ), pval (vOf A b) (rowV row) = rowAt A b row
  | [] => rfl
  | (i, c) :: l => by
    rw [rowV, pval_merge _ _ _ (F := 0) (fun b => by ring), rowV_sound l]
    simp only [rowAt, List.map_cons, List.map_nil, List.prod_cons, List.prod_nil, List.sum_cons, vOf]
    push_cast; ring

theorem memPair_iff {r k : ℕ} : ∀ {l : List (ℕ × ℕ)}, memPair r k l = true ↔ (r, k) ∈ l
  | [] => by simp [memPair]
  | (r', k') :: l => by
    rw [memPair, List.mem_cons]
    cases h : (Nat.beq r r' && Nat.beq k k') with
    | true =>
      rw [Bool.and_eq_true, Nat.beq_eq, Nat.beq_eq] at h
      rw [Bool.cond_true]; exact iff_of_true rfl (Or.inl (by rw [h.1, h.2]))
    | false =>
      rw [Bool.cond_false, memPair_iff]
      refine ⟨Or.inr, fun h' => h'.resolve_left fun h1 => ?_⟩
      rw [Prod.mk.injEq] at h1
      rw [h1.1, h1.2] at h; simp at h

theorem lowSum_sound {done : List (ℕ × ℕ)} {r₀ : ℕ} (hd : ∀ x ∈ done, x.1 ≤ r₀ → rowAt A b (annRow x.1 x.2) = 0) :
    ∀ (l : List (ℕ × ℕ × Poly)) (a : Poly), lowSum done r₀ l = some a → pval (vOf A b) a = 0
  | [], a, h => by rw [lowSum, Option.some.injEq] at h; subst h; rfl
  | (r, k, m) :: l, a, h => by
    rw [lowSum] at h
    cases h1 : (memPair r k done && Nat.ble r r₀) with
    | false => rw [h1, Bool.cond_false] at h; exact absurd h (by simp)
    | true =>
      rw [h1, Bool.cond_true] at h
      rw [Bool.and_eq_true, memPair_iff, Nat.ble_eq] at h1
      split at h
      · rename_i a' ha'
        rw [Option.some.injEq] at h; subst h
        rw [pval_mul, rowV_sound, hd _ h1.1 h1.2, lowSum_sound hd l a' ha']; ring
      · exact absurd h (by simp)

theorem isNil_eq {a : Poly} (h : a.isNil = true) : a = [] := by
  cases a with
  | nil => rfl
  | cons _ _ => exact absurd h (by simp [Poly.isNil])

/-- The identity of a row. -/
theorem stepOk_sound (hp : 1 ≤ p) (H : HasOrder A b p) {done : List (ℕ × ℕ)} {st : BStep}
    (h : stepOk p done st = true) (hd : ∀ x ∈ done, x.1 ≤ st.r → rowAt A b (annRow x.1 x.2) = 0) :
    (st.c : K) ≠ 0 ∧ rowAt A b (annRow st.r st.k) = st.c * epair A b (tree st.x) (tree st.y) := by
  rw [stepOk] at h
  split at h
  · rename_i e l he hl
    rw [Bool.and_eq_true] at h
    have h1 := congrArg (pval (vOf A b)) (isNil_eq h.2)
    rw [pval_add, pval_add, rowV_sound, lowSum_sound hd _ _ hl, pairP_sound (valV_sound hp H) he, pval_nil] at h1
    refine ⟨?_, ?_⟩
    · have h2 : st.c ≠ 0 := by simpa using h.1
      exact_mod_cast h2
    · push_cast at h1; linear_combination -h1
  · exact absurd h (by simp)

theorem stepsOk_sound (hp : 1 ≤ p) (H : HasOrder A b p) {q : ℕ} : ∀ (steps : List BStep) (done : List (ℕ × ℕ)),
    stepsOk p done steps = true → (∀ x ∈ done, x.1 ≤ q → rowAt A b (annRow x.1 x.2) = 0) →
    (∀ st ∈ steps, st.r ≤ q → epair A b (tree st.x) (tree st.y) = 0) →
    ∀ st ∈ steps, st.r ≤ q → rowAt A b (annRow st.r st.k) = 0
  | [], _, _, _, _, _, hst, _ => absurd hst (by simp)
  | st₀ :: steps, done, h, hd, hE, st, hst, hr => by
    rw [stepsOk, Bool.and_eq_true] at h
    have h0 : st₀.r ≤ q → rowAt A b (annRow st₀.r st₀.k) = 0 := fun h1 => by
      rw [(stepOk_sound hp H h.1 fun x hx hx' => hd x hx (hx'.trans h1)).2, hE st₀ (by simp) h1, mul_zero]
    rcases List.mem_cons.1 hst with rfl | hst
    · exact h0 hr
    · refine stepsOk_sound hp H steps _ h.2 (fun x hx hx' => ?_) (fun st hst => hE st (by simp [hst])) st hst hr
      rcases List.mem_cons.1 hx with rfl | hx
      · exact h0 hx'
      · exact hd x hx hx'

theorem stepsOk_converse (hp : 1 ≤ p) (H : HasOrder A b p) {q : ℕ} (hrow : ∀ r ≤ q, ∀ k, rowAt A b (annRow r k) = 0) :
    ∀ (steps : List BStep) (done : List (ℕ × ℕ)), stepsOk p done steps = true →
      ∀ st ∈ steps, st.r ≤ q → epair A b (tree st.x) (tree st.y) = 0
  | [], _, _, _, hst, _ => absurd hst (by simp)
  | st₀ :: steps, done, h, st, hst, hr => by
    rw [stepsOk, Bool.and_eq_true] at h
    rcases List.mem_cons.1 hst with rfl | hst
    · obtain ⟨h1, h2⟩ := stepOk_sound hp H h.1 fun x _ hx' => hrow _ (hx'.trans hr) _
      rw [hrow _ hr] at h2
      exact (mul_eq_zero.1 h2.symm).resolve_left h1
    · exact stepsOk_converse hp H hrow steps _ h.2 st hst hr

theorem coversOk_sound {steps : List BStep} (h : coversOk p steps = true) {r k : ℕ} (hr : p < r) (hr8 : r ≤ 8)
    (hk : k < (ann r).length) : ∃ st ∈ steps, st.r = r ∧ st.k = k := by
  have h1 := allB_iff.1 h r (List.mem_range.2 (by omega))
  have h2 : Nat.ble r p = false := by
    cases h3 : Nat.ble r p with
    | false => rfl
    | true => rw [Nat.ble_eq] at h3; omega
  rw [h2, Bool.cond_false] at h1
  have h4 := memPair_iff.1 (allB_iff.1 h1 k (List.mem_range.2 hk))
  obtain ⟨st, hst, h5⟩ := List.mem_map.1 h4
  rw [Prod.mk.injEq] at h5
  exact ⟨st, hst, h5⟩

/-- **From the free trees to the referee's conditions.** -/
theorem energyOrder_of_steps {steps : List BStep} (h : stepsOk p [] steps = true) (hc : coversOk p steps = true)
    (hp : 1 ≤ p) (hp8 : p ≤ 8) (H : HasOrder A b p) {q : ℕ} (hq : q ≤ 8)
    (hE : ∀ st ∈ steps, st.r ≤ q → epair A b (tree st.x) (tree st.y) = 0) : HasEnergyOrder A b q := by
  have h1 := stepsOk_sound hp H steps [] h (by simp) hE
  refine (hasEnergyOrder_iff_table hq).2 ⟨fun _ => ?_, fun r h2 hr row hrow => ?_⟩
  · rw [H leaf (by rw [order_leaf]; exact hp)]; simp
  · rcases Nat.lt_or_ge p r with hpr | hpr
    · obtain ⟨k, hk, hk'⟩ := List.getElem_of_mem hrow
      obtain ⟨st, hst, h3, h4⟩ := coversOk_sound hc hpr (hr.trans hq) hk
      have h5 := h1 st hst (by omega)
      rw [h3, h4, annRow, List.getD_eq_getElem?_getD, List.getElem?_eq_getElem hk, Option.getD_some, hk'] at h5
      exact h5
    · exact ((hasEnergyOrder_iff_table hp8).1 (hasEnergyOrder_of_hasOrder H)).2 r h2 hpr row hrow

/-- **From the referee's conditions to the free trees.** -/
theorem epair_eq_zero_of_steps {steps : List BStep} (h : stepsOk p [] steps = true) (hp : 1 ≤ p) (H : HasOrder A b p)
    {q : ℕ} (hq : q ≤ 8) (HE : HasEnergyOrder A b q) {st : BStep} (hst : st ∈ steps) (hr : st.r ≤ q) :
    epair A b (tree st.x) (tree st.y) = 0 := by
  refine stepsOk_converse hp H (fun r hr k => ?_) steps [] h st hst hr
  rw [annRow, List.getD_eq_getElem?_getD]
  cases hk : (ann r)[k]? with
  | none => rfl
  | some row =>
    obtain ⟨hk1, hk2⟩ := List.getElem?_eq_some_iff.1 hk
    have hmem : row ∈ ann r := by rw [← hk2]; exact List.getElem_mem hk1
    rcases Nat.lt_or_ge r 2 with h2 | h2
    · have h3 : ∀ r < 2, ann r = [] := by decide
      rw [h3 r h2] at hmem; exact absurd hmem (by simp)
    · exact ((hasEnergyOrder_iff_table hq).1 HE).2 r h2 hr row hmem

end Sound

end PepRK

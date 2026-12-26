import PepRK.Eval
import Mathlib.Data.Fin.VecNotation

/-!
# A verified decision procedure for rational tableaux, and calibration on published methods

`checkCl` and `checkPep` decide, for a Runge-Kutta method with rational coefficients, the classical order conditions
and the energy-preserving order conditions up to order eight.  They are proved to be equivalent to the definitions
`HasOrder` and `HasEnergyOrder` (`hasOrder_iff_checkCl`, `hasEnergyOrder_iff_checkPep`), so that they certify both that
a method has a given order and that it does not.  All computations are done with exact fractions by the Lean kernel.

The published methods below have exactly the orders stated in the literature:

| method       | stages | classical order | energy-preserving order |
|--------------|--------|-----------------|-------------------------|
| `rk_2_2`     | 2      | 2               | 2                       |
| `rk_4_4`     | 4      | 4               | 4                       |
| `dopri_6_5`  | 6      | 5               | 5                       |
| `ps_3_2_4`   | 3      | 2               | 2                       |
| `pep_2_2_3`  | 2      | 2               | 3                       |
| `pep_3_2_4`  | 3      | 2               | 4                       |
| `pep_4_2_5`  | 4      | 2               | 5                       |
-/

namespace PepRK
open RTree Table

/-! ## The decision procedure -/

namespace Exact

/-- `x ^ k` -/
def powQ (x : Rat) : Nat → Rat
  | 0 => 1
  | k + 1 => Rat.mul (powQ x k) x

/-- `∏ l[j] ^ k` -/
def prodQ (l : List Rat) : List (Nat × Nat) → Rat
  | [] => 1
  | (j, k) :: fs => Rat.mul (powQ (l.getD j 0) k) (prodQ l fs)

/-- The sum of the monomials of the table, for given values `l`. -/
def termsQ (l : List Rat) : List Term → Rat
  | [] => 0
  | t :: ts => Rat.add (Rat.mul (mkRat t.num t.den) (prodQ l t.factors)) (termsQ l ts)

/-- The values `v(τⱼ)`, `j < n`, of the modified vector field, for given elementary weights `u(τⱼ)`. -/
def vals (u : Nat → Rat) : Nat → List Rat
  | 0 => []
  | n + 1 => vals u n ++ [Rat.sub (u n) (termsQ (vals u n) (rec n).terms)]

/-- The residual `∑ aⱼ v(τⱼ)/σ(τⱼ)` of a row of the annihilator. -/
def rowQ (l : List Rat) : List (Nat × Int) → Rat
  | [] => 0
  | (j, c) :: row => Rat.add (Rat.mul (mkRat c (rec j).sigma) (l.getD j 0)) (rowQ l row)

/-- The classical order conditions up to order `p`. -/
def checkCl (A : List (List Rat)) (b : List Rat) (p : Nat) : Bool :=
  allB (fun i => Ops.rat.weight A b (tree i) == mkRat 1 (rec i).gamma) (List.range (numTrees p))

/-- The energy-preserving conditions of the orders `r` in the list, for given values `v(τⱼ)`. -/
def checkRows (l : List Rat) (rs : List Nat) : Bool := allB (fun r => allB (fun row => rowQ l row == 0) (ann r)) rs

/-- Consistency and the energy-preserving order conditions up to order `q`. -/
def checkPep (A : List (List Rat)) (b : List Rat) (q : Nat) : Bool :=
  (Nat.beq q 0 || Ops.rat.weight A b (tree 0) == 1) &&
    checkRows (vals (fun i => Ops.rat.weight A b (tree i)) (numTrees q)) (List.range (q + 1))

/-! ## Two facts about the table -/

set_option maxRecDepth 100000 in
/-- The table is sorted by order. -/
theorem sorted : allB (fun p => allB (fun i => Nat.blt i (numTrees p) == Nat.ble (rec i).order p) (List.range 200) &&
    Nat.ble (numTrees p) 200) (List.range 9) = true := by decide +kernel

theorem lt_numTrees {p : ℕ} (hp : p ≤ 8) {i : ℕ} (hi : i < 200) : i < numTrees p ↔ (rec i).order ≤ p := by
  have h := allB_iff.1 sorted p (List.mem_range.2 (by omega))
  rw [Bool.and_eq_true] at h
  have h1 : Nat.blt i (numTrees p) = Nat.ble (rec i).order p := eq_of_beq (allB_iff.1 h.1 i (List.mem_range.2 hi))
  rw [← Nat.blt_eq, h1, Nat.ble_eq]

theorem numTrees_le {p : ℕ} (hp : p ≤ 8) : numTrees p ≤ 200 := by
  have h := allB_iff.1 sorted p (List.mem_range.2 (by omega))
  rw [Bool.and_eq_true] at h
  exact Nat.le_of_ble_eq_true h.2

/-! ## Correctness -/

theorem rat_eq_ring : Ops.rat = Ops.ring ℚ := rfl

theorem weightQ_eq {s : ℕ} {A : List (List ℚ)} (hA : A.length = s) (b : List ℚ) (t : RTree) :
    Ops.rat.weight A b t = Phi (toMat s A) (toVec s b) t := by rw [rat_eq_ring, weight_eq hA]

theorem powQ_eq (x : ℚ) : ∀ k, powQ x k = x ^ k
  | 0 => (pow_zero x).symm
  | k + 1 => by rw [powQ, powQ_eq x k, pow_succ]; rfl

theorem prodQ_eq (l : List ℚ) : ∀ fs : List (ℕ × ℕ), prodQ l fs = (fs.map fun f => l.getD f.1 0 ^ f.2).prod
  | [] => rfl
  | (j, k) :: fs => by rw [prodQ, powQ_eq, prodQ_eq l fs, List.map_cons, List.prod_cons]; rfl

theorem termsQ_eq (l : List ℚ) : ∀ ts : List Term, termsQ l ts = (ts.map fun t => termVal t fun j => l.getD j 0).sum
  | [] => rfl
  | t :: ts => by
    rw [termsQ, termsQ_eq l ts, prodQ_eq, List.map_cons, List.sum_cons, termVal, Rat.mkRat_eq_div]; rfl

theorem rowQ_eq (l : List ℚ) : ∀ row : List (ℕ × ℤ),
    rowQ l row = (row.map fun p => (p.2 : ℚ) * (l.getD p.1 0 / (rec p.1).sigma)).sum
  | [] => rfl
  | (j, c) :: row => by
    rw [rowQ, rowQ_eq l row, List.map_cons, List.sum_cons, Rat.mkRat_eq_div]
    change (_ : ℚ) * _ + _ = _
    rw [div_mul_eq_mul_div, mul_div_assoc]

theorem getD_append_left (l l' : List ℚ) (n : ℕ) (h : n < l.length) : (l ++ l').getD n 0 = l.getD n 0 := by
  rw [List.getD_eq_getElem?_getD, List.getD_eq_getElem?_getD, List.getElem?_append_left h]

theorem getD_append_right (l l' : List ℚ) (n : ℕ) (h : l.length ≤ n) :
    (l ++ l').getD n 0 = l'.getD (n - l.length) 0 := by
  rw [List.getD_eq_getElem?_getD, List.getD_eq_getElem?_getD, List.getElem?_append_right h]

/-- The recursion computes the modified vector field. -/
theorem vals_sound {u : RTree → ℚ} (hu : Invariant u) {f : ℕ → ℚ} (hf : ∀ i, f i = u (tree i)) : ∀ n : ℕ, n ≤ 200 →
    (vals f n).length = n ∧ ∀ j < n, (vals f n).getD j 0 = modified u (tree j)
  | 0, _ => ⟨rfl, fun _ h => absurd h (Nat.not_lt_zero _)⟩
  | n + 1, hn => by
    obtain ⟨h1, h2⟩ := vals_sound hu hf n (by omega)
    refine ⟨by rw [vals, List.length_append, h1]; rfl, fun j hj => ?_⟩
    rw [vals]
    rcases Nat.lt_succ_iff_lt_or_eq.1 hj with hj | rfl
    · rw [getD_append_left _ _ _ (by rw [h1]; exact hj), h2 j hj]
    · rw [getD_append_right _ _ _ (by rw [h1]), h1, Nat.sub_self, List.getD_cons_zero, termsQ_eq, hf,
        tables_modEq_sound (by omega) hu]
      change (_ : ℚ) - _ = _
      congr 2
      apply List.map_congr_left; intro t ht
      rw [termVal, termVal]
      congr 2
      apply List.map_congr_left; intro p hp
      have h3 := allB_iff.1 (allB_iff.1 (allB_iff.1 factorsLt j (List.mem_range.2 (by omega))) t ht) p hp
      rw [h2 p.1 (Nat.le_of_ble_eq_true h3)]

variable {s : ℕ} {A : List (List ℚ)} {b : List ℚ}

/-- **The classical test is exact.** -/
theorem hasOrder_iff_checkCl (hA : A.length = s) {p : ℕ} (hp : p ≤ 8) :
    HasOrder (toMat s A) (toVec s b) p ↔ checkCl A b p = true := by
  rw [hasOrder_iff_table hp, checkCl, allB_iff]
  constructor
  · intro h i hi
    have hi' := List.mem_range.1 hi
    have h200 : i < 200 := hi'.trans_le (numTrees_le hp)
    rw [weightQ_eq hA, h i h200 ((lt_numTrees hp h200).1 hi'), Rat.mkRat_eq_div]
    simp
  · intro h i hi ho
    have h1 := eq_of_beq (h i (List.mem_range.2 ((lt_numTrees hp hi).2 ho)))
    rw [weightQ_eq hA, Rat.mkRat_eq_div] at h1
    rw [h1]; simp

/-- **The energy-preserving test is exact.** -/
theorem hasEnergyOrder_iff_checkPep (hA : A.length = s) {q : ℕ} (hq : q ≤ 8) :
    HasEnergyOrder (toMat s A) (toVec s b) q ↔ checkPep A b q = true := by
  obtain ⟨-, hv⟩ := vals_sound (Phi_invariant (toMat s A) (toVec s b))
    (f := fun i => Ops.rat.weight A b (tree i)) (fun i => weightQ_eq hA b _) (numTrees q) (numTrees_le hq)
  have hrow : ∀ r ≤ q, ∀ row ∈ ann r,
      rowQ (vals (fun i => Ops.rat.weight A b (tree i)) (numTrees q)) row = (row.map fun p =>
        (p.2 : ℚ) * (modified (Phi (toMat s A) (toVec s b)) (tree p.1) / (rec p.1).sigma)).sum := by
    intro r hr row hrow
    rw [rowQ_eq]
    congr 1; apply List.map_congr_left; intro p hp
    obtain ⟨h3, h4⟩ := mem_idx.1 (mem_idx_of_row (hr.trans hq) hrow p hp)
    rw [hv p.1 ((lt_numTrees hq h3).2 (h4.trans_le hr))]
  have h0 : tree 0 = leaf := rfl
  rw [hasEnergyOrder_iff_table hq, checkPep, checkRows, Bool.and_eq_true, Bool.or_eq_true, allB_iff, Nat.beq_eq,
    beq_iff_eq, weightQ_eq hA, h0]
  refine and_congr ⟨fun h => ?_, fun h h1 => h.resolve_left (by omega)⟩ ⟨fun h r hr => ?_, fun h r _ hr row hr' => ?_⟩
  · rcases Nat.eq_zero_or_pos q with h1 | h1
    · exact .inl h1
    · exact .inr (h h1)
  · have hr' : r ≤ q := by have := List.mem_range.1 hr; omega
    refine allB_iff.2 fun row hrow' => beq_iff_eq.2 ?_
    rw [hrow r hr' row hrow']
    match r, hrow' with
    | 0, h' => exact absurd h' List.not_mem_nil
    | 1, h' => exact absurd h' List.not_mem_nil
    | r + 2, h' => exact h _ (by omega) hr' row h'
  · rw [← hrow r hr row hr']
    exact eq_of_beq (allB_iff.1 (h r (List.mem_range.2 (by omega))) row hr')

end Exact

/-! ## Published methods -/

/-- `(A, b)` is an explicit method of classical order exactly `p` and energy-preserving order exactly `q`. -/
structure IsPEP {K : Type*} [Field K] {s : ℕ} (A : Fin s → Fin s → K) (b : Fin s → K) (p q : ℕ) : Prop where
  explicit : Explicit A
  order : HasOrder A b p
  not_order : ¬ HasOrder A b (p + 1)
  energyOrder : HasEnergyOrder A b q
  not_energyOrder : ¬ HasEnergyOrder A b (q + 1)

/-- All tests for a rational tableau, given by the rows of the strictly lower triangular part of `A` and by `b`. -/
def Exact.check (s : ℕ) (A : List (List Rat)) (b : List Rat) (p q : ℕ) : Bool :=
  Nat.beq A.length s && (lowerRows 0 A && (Nat.ble (p + 1) 8 && (Nat.ble (q + 1) 8 &&
    (checkCl A b p && (!checkCl A b (p + 1) && (checkPep A b q && !checkPep A b (q + 1)))))))

/-- The tests are correct. -/
theorem Exact.check_sound {s p q : ℕ} {A : List (List ℚ)} {b : List ℚ} (h : Exact.check s A b p q = true) :
    IsPEP (toMat s A) (toVec s b) p q := by
  simp only [Exact.check, Bool.and_eq_true, Bool.not_eq_true'] at h
  obtain ⟨h1, h2, h3, h4, h5, h6, h7, h8⟩ := h
  have hA : A.length = s := Nat.eq_of_beq_eq_true h1
  have hp := Nat.le_of_ble_eq_true h3
  have hq := Nat.le_of_ble_eq_true h4
  refine ⟨fun i j hij => toMat_lower h2 i j hij, (hasOrder_iff_checkCl hA (by omega)).2 h5, fun h => ?_,
    (hasEnergyOrder_iff_checkPep hA (by omega)).2 h7, fun h => ?_⟩
  · rw [(hasOrder_iff_checkCl hA hp).1 h] at h6; cases h6
  · rw [(hasEnergyOrder_iff_checkPep hA hq).1 h] at h8; cases h8

/-- `check_sound` for matrices in the usual notation. -/
theorem published (s : ℕ) (A : List (List ℚ)) (b : List ℚ) {p q : ℕ} {M : Fin s → Fin s → ℚ} {v : Fin s → ℚ}
    (hM : (∀ i j, toMat s A i j = M i j) ∧ ∀ i, toVec s b i = v i) (h : Exact.check s A b p q = true) :
    IsPEP M v p q := by
  obtain rfl : toMat s A = M := funext fun i => funext fun j => hM.1 i j
  obtain rfl : toVec s b = v := funext hM.2
  exact Exact.check_sound h

/-- The explicit midpoint rule has order 2 in both senses. -/
theorem rk_2_2 : IsPEP (K := ℚ)
    ![![0, 0], ![1/2, 0]]
    ![0, 1] 2 2 :=
  published 2
    [[], [1/2]]
    [0, 1] (by decide +kernel) (by decide +kernel)

/-- The classical Runge-Kutta method has order 4 in both senses. -/
theorem rk_4_4 : IsPEP (K := ℚ)
    ![![0, 0, 0, 0],
      ![1/2, 0, 0, 0],
      ![0, 1/2, 0, 0],
      ![0, 0, 1, 0]]
    ![1/6, 1/3, 1/3, 1/6] 4 4 :=
  published 4
    [[],
     [1/2],
     [0, 1/2],
     [0, 0, 1]]
    [1/6, 1/3, 1/3, 1/6] (by decide +kernel) (by decide +kernel)

/-- The fifth-order method of Dormand and Prince (six stages; the seventh stage only serves the error estimate). -/
theorem dopri_6_5 : IsPEP (K := ℚ)
    ![![0, 0, 0, 0, 0, 0],
      ![1/5, 0, 0, 0, 0, 0],
      ![3/40, 9/40, 0, 0, 0, 0],
      ![44/45, -56/15, 32/9, 0, 0, 0],
      ![19372/6561, -25360/2187, 64448/6561, -212/729, 0, 0],
      ![9017/3168, -355/33, 46732/5247, 49/176, -5103/18656, 0]]
    ![35/384, 0, 500/1113, 125/192, -2187/6784, 11/84] 5 5 :=
  published 6
    [[],
     [1/5],
     [3/40, 9/40],
     [44/45, -56/15, 32/9],
     [19372/6561, -25360/2187, 64448/6561, -212/729],
     [9017/3168, -355/33, 46732/5247, 49/176, -5103/18656]]
    [35/384, 0, 500/1113, 125/192, -2187/6784, 11/84] (by decide +kernel) (by decide +kernel)

/-- The published pseudo-symplectic method PS(3,2,4) is not energy-preserving of order 3. -/
theorem ps_3_2_4 : IsPEP (K := ℚ)
    ![![0, 0, 0], ![7/12, 0, 0], ![-1/14, 15/14, 0]]
    ![2/7, 18/35, 1/5] 2 2 :=
  published 3
    [[], [7/12], [-1/14, 15/14]]
    [2/7, 18/35, 1/5] (by decide +kernel) (by decide +kernel)

/-- The published method PEP(2,2,3), Ralston's second-order method. -/
theorem pep_2_2_3 : IsPEP (K := ℚ)
    ![![0, 0], ![2/3, 0]]
    ![1/4, 3/4] 2 3 :=
  published 2
    [[], [2/3]]
    [1/4, 3/4] (by decide +kernel) (by decide +kernel)

/-- The published method PEP(3,2,4). -/
theorem pep_3_2_4 : IsPEP (K := ℚ)
    ![![0, 0, 0], ![1/3, 0, 0], ![-5/48, 15/16, 0]]
    ![1/10, 1/2, 2/5] 2 4 :=
  published 3
    [[], [1/3], [-5/48, 15/16]]
    [1/10, 1/2, 2/5] (by decide +kernel) (by decide +kernel)

/-- The published method PEP(4,2,5). -/
theorem pep_4_2_5 : IsPEP (K := ℚ)
    ![![0, 0, 0, 0],
      ![1/10, 0, 0, 0],
      ![-35816/35721, 56795/35721, 0, 0],
      ![11994761/5328000, -11002961/4420800, 215846127/181744000, 0]]
    ![-17/222, 6250/15657, 5250987/10382126, 4000/23307] 2 5 :=
  published 4
    [[],
     [1/10],
     [-35816/35721, 56795/35721],
     [11994761/5328000, -11002961/4420800, 215846127/181744000]]
    [-17/222, 6250/15657, 5250987/10382126, 4000/23307] (by decide +kernel) (by decide +kernel)

end PepRK

import PepRK.RootedTrees

/-!
# Structure theorems for energy-preserving Runge-Kutta methods

All theorems hold for every number of stages `s`, over every field of characteristic zero.  Stages are numbered
from `0`, so the "second stage" of the literature is stage `1` here.

* **A** `d1_d2_empty_explicit_rk`: no explicit method satisfies `D(1)`, `D(2)` and `Q(3)`; not even if `D(2)` is
  dropped in one column (`d1_d2_except_one_column_empty`);
* **B** `c2_d1_implies_order4`: `C(2)`, `b₁ = 0`, `D(1)` and `Q(4)` imply classical order 4;
* **C** `symquad_c2_d1_dead_stage`: symmetric quadrature, `b₁ = 0` and `D(1)` decouple stage `s - 2`: the method is
  equivalent to an explicit method with `s - 1` stages (`symquad_c2_d1_reducible`);
* **D** `bushy_implies_quadrature`, `quadrature_iff_bushy`, `energyOrder_implies_quadrature`: a method of
  energy-preserving order `q` has a quadrature rule of order `q`, for every `q`.
-/

namespace PepRK
open RTree

section Simplifying
variable {K : Type*} [Field K] {s : ℕ}

/-- The abscissae `cᵢ = ∑ⱼ aᵢⱼ`. -/
def absc (A : Fin s → Fin s → K) (i : Fin s) : K := ∑ j, A i j

theorem sum_row_eq (A : Fin s → Fin s → K) (i : Fin s) : ∑ j, A i j = absc A i := rfl

/-- The quadrature conditions `Q(q)`: `∑ bᵢ cᵢ^k = 1/(k+1)` for `k = 0, …, q-1`. -/
def Quad (A : Fin s → Fin s → K) (b : Fin s → K) (q : ℕ) : Prop :=
  ∀ k < q, ∑ i, b i * absc A i ^ k = ((k : K) + 1)⁻¹

/-- Butcher's simplifying assumption `D(ζ)`: `∑ᵢ bᵢ cᵢ^k aᵢⱼ = bⱼ (1 - cⱼ^(k+1))/(k+1)` for all `j` and all
`k = 0, …, ζ-1`. -/
def SimpD (A : Fin s → Fin s → K) (b : Fin s → K) (ζ : ℕ) : Prop :=
  ∀ k < ζ, ∀ j, ∑ i, b i * absc A i ^ k * A i j = b j * (1 - absc A j ^ (k + 1)) / ((k : K) + 1)

/-- Butcher's simplifying assumption `C(2)` for explicit methods: `∑ⱼ aᵢⱼ cⱼ = cᵢ²/2` for all stages except
stage `1`, where it can not hold. -/
def SimpC2 (A : Fin s → Fin s → K) : Prop := ∀ i : Fin s, i.val ≠ 1 → ∑ j, A i j * absc A j = absc A i ^ 2 / 2

/-- The weight of stage `1` vanishes; this is the companion of `C(2)`. -/
def B1Zero (b : Fin s → K) : Prop := ∀ i : Fin s, i.val = 1 → b i = 0

theorem SimpD.one {A : Fin s → Fin s → K} {b : Fin s → K} {ζ : ℕ} (h : SimpD A b ζ) (hζ : 1 ≤ ζ) (j : Fin s) :
    ∑ i, b i * A i j = b j * (1 - absc A j) := by
  have := h 0 (by omega) j
  simpa using this

theorem SimpD.two {A : Fin s → Fin s → K} {b : Fin s → K} {ζ : ℕ} (h : SimpD A b ζ) (hζ : 2 ≤ ζ) (j : Fin s) :
    ∑ i, b i * absc A i * A i j = b j * (1 - absc A j ^ 2) / 2 := by
  have := h 1 (by omega) j
  simp only [pow_one, Nat.cast_one] at this
  rw [this]; norm_num

/-- Transposing `A` under the weights: `D(1)` in summation form. -/
theorem sum_D1 {A : Fin s → Fin s → K} {b : Fin s → K} (h : ∀ j, ∑ i, b i * A i j = b j * (1 - absc A j))
    (f : Fin s → K) : ∑ i, b i * ∑ j, A i j * f j = ∑ j, b j * (1 - absc A j) * f j := by
  simp only [Finset.mul_sum]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun j _ => ?_
  rw [← h j, Finset.sum_mul]
  exact Finset.sum_congr rfl fun i _ => by ring

/-! ## Theorem A -/

/-- `D(1)` and `D(2)` force `bⱼ (1 - cⱼ) = 0` for every stage of an explicit method. -/
theorem weights_of_d1_d2 (h2 : (2 : K) ≠ 0) {A : Fin s → Fin s → K} {b : Fin s → K} (hA : Explicit A)
    (h1 : ∀ j, ∑ i, b i * A i j = b j * (1 - absc A j))
    (hD2 : ∀ j, ∑ i, b i * absc A i * A i j = b j * (1 - absc A j ^ 2) / 2) (j : Fin s) :
    b j * (1 - absc A j) = 0 := by
  induction j using WellFoundedGT.induction with
  | _ j ih =>
    have h3 : ∑ i, b i * absc A i * A i j = ∑ i, b i * A i j := by
      refine Finset.sum_congr rfl fun i _ => ?_
      rcases lt_or_ge j i with hij | hij
      · have := ih i hij; linear_combination -(A i j) * this
      · rw [hA i j hij]; ring
    rw [h1, hD2, div_eq_iff h2] at h3
    have h4 : b j * (1 - absc A j) * (b j * (1 - absc A j)) = 0 := by linear_combination -(b j) * h3
    exact mul_self_eq_zero.1 h4

/-- The conditions `D(1)`, `D(2)`, `Q(2)` are contradictory for explicit methods. -/
theorem d1_d2_q2_empty [CharZero K] {A : Fin s → Fin s → K} {b : Fin s → K} (hA : Explicit A)
    (h1 : ∀ j, ∑ i, b i * A i j = b j * (1 - absc A j))
    (hD2 : ∀ j, ∑ i, b i * absc A i * A i j = b j * (1 - absc A j ^ 2) / 2) (hQ : Quad A b 2) : False := by
  have hw := weights_of_d1_d2 two_ne_zero hA h1 hD2
  have q0 := hQ 0 (by norm_num)
  have q1 := hQ 1 (by norm_num)
  simp only [pow_zero, mul_one, pow_one, Nat.cast_zero, zero_add, inv_one, Nat.cast_one] at q0 q1
  have h3 : ∑ i, b i - ∑ i, b i * absc A i = 0 := by
    rw [← Finset.sum_sub_distrib]
    exact Finset.sum_eq_zero fun i _ => by have := hw i; linear_combination this
  rw [q0, q1] at h3
  norm_num at h3

/-- **Theorem A.** No explicit Runge-Kutta method, with any number of stages, satisfies `D(1)`, `D(2)` and `Q(3)`. -/
theorem d1_d2_empty_explicit_rk [CharZero K] (A : Fin s → Fin s → K) (b : Fin s → K) (hA : Explicit A)
    (hD : SimpD A b 2) (hQ : Quad A b 3) : False :=
  d1_d2_q2_empty hA (hD.one (by norm_num)) (hD.two le_rfl) fun k hk => hQ k (by omega)

/-- **Theorem A, relaxed.** Theorem A remains true if the condition `D(2)` is dropped in one column `j₀`: the sum of
the `D(2)` conditions over all columns is a consequence of `Q(3)`. -/
theorem d1_d2_except_one_column_empty [CharZero K] (A : Fin s → Fin s → K) (b : Fin s → K) (hA : Explicit A)
    (hD1 : SimpD A b 1) (j₀ : Fin s)
    (hD2 : ∀ j, j ≠ j₀ → ∑ i, b i * absc A i * A i j = b j * (1 - absc A j ^ 2) / 2) (hQ : Quad A b 3) : False := by
  refine d1_d2_q2_empty hA (hD1.one le_rfl) (fun j => ?_) fun k hk => hQ k (by omega)
  by_cases hj : j = j₀
  · subst hj
    have h1 : ∑ j, (∑ i, b i * absc A i * A i j - b j * (1 - absc A j ^ 2) / 2) = 0 := by
      have q0 := hQ 0 (by norm_num)
      have q2 := hQ 2 (by norm_num)
      simp only [pow_zero, mul_one, Nat.cast_zero, zero_add, inv_one, Nat.cast_ofNat] at q0 q2
      rw [Finset.sum_sub_distrib, Finset.sum_comm]
      have h2 : ∑ i, ∑ j, b i * absc A i * A i j = ∑ i, b i * absc A i ^ 2 :=
        Finset.sum_congr rfl fun i _ => by rw [← Finset.mul_sum, ← absc]; ring
      have h3 : ∑ j, b j * (1 - absc A j ^ 2) / 2 = (∑ j, b j - ∑ j, b j * absc A j ^ 2) / 2 := by
        rw [← Finset.sum_sub_distrib, Finset.sum_div]
        exact Finset.sum_congr rfl fun i _ => by ring
      rw [h2, h3, q0, q2]; norm_num
    rw [Finset.sum_eq_single j (fun i _ hi => by rw [hD2 i hi, sub_self]) (fun h => absurd (Finset.mem_univ _) h)] at h1
    exact sub_eq_zero.1 h1
  · exact hD2 j hj

/-! ## Theorem B -/

theorem order_le_four : ∀ i < 200, (Table.rec i).order ≤ 4 → i < 8 := by
  have h : Table.allB (fun i => !(Nat.ble (Table.rec i).order 4) || Nat.ble (i + 1) 8) (List.range 200) = true := by
    set_option maxRecDepth 100000 in decide +kernel
  intro i hi ho
  have h1 := Table.allB_iff.1 h i (List.mem_range.2 hi)
  rw [Nat.ble_eq_true_of_le ho, Bool.not_true, Bool.false_or] at h1
  exact Nat.le_of_ble_eq_true h1

/-- **Theorem B.** For explicit methods with any number of stages, `C(2)`, `b₁ = 0`, `D(1)` and the four quadrature
conditions `Q(4)` imply all eight conditions for classical order 4. -/
theorem c2_d1_implies_order4 [CharZero K] (A : Fin s → Fin s → K) (b : Fin s → K) (hC : SimpC2 A) (hb : B1Zero b)
    (hD : SimpD A b 1) (hQ : Quad A b 4) : HasOrder A b 4 := by
  have q0 := hQ 0 (by norm_num)
  have q1 := hQ 1 (by norm_num)
  have q2 := hQ 2 (by norm_num)
  have q3 := hQ 3 (by norm_num)
  norm_num at q0 q1 q2 q3
  have hC' : ∀ f : Fin s → K, ∑ i, b i * ((∑ j, A i j * absc A j) * f i) = ∑ i, b i * (absc A i ^ 2 / 2 * f i) :=
    fun f => Finset.sum_congr rfl fun i _ => by
      by_cases h : i.val = 1
      · rw [hb i h]; ring
      · rw [hC i h]
  have hD' := sum_D1 (hD.one le_rfl)
  rw [hasOrder_iff_table (by norm_num)]
  intro i hi ho
  have hi8 := order_le_four i hi ho
  interval_cases i
  · change Phi A b (.node []) = ((1 : ℕ) : K)⁻¹
    simp only [Phi, stage, stageL, mul_one, q0]; norm_num
  · change Phi A b (.node [.node []]) = ((2 : ℕ) : K)⁻¹
    simp only [Phi, stage, stageL, mul_one, sum_row_eq, q1]; norm_num
  · change Phi A b (.node [.node [.node []]]) = ((6 : ℕ) : K)⁻¹
    simp only [Phi, stage, stageL, mul_one, sum_row_eq]
    have h := hC' fun _ => 1
    simp only [mul_one] at h
    rw [h]
    have : ∑ i, b i * (absc A i ^ 2 / 2) = (∑ i, b i * absc A i ^ 2) / 2 := by
      rw [Finset.sum_div]; exact Finset.sum_congr rfl fun i _ => by ring
    rw [this, q2]; norm_num
  · change Phi A b (.node [.node [], .node []]) = ((3 : ℕ) : K)⁻¹
    simp only [Phi, stage, stageL, mul_one, sum_row_eq, ← pow_two, q2]; norm_num
  · change Phi A b (.node [.node [.node [.node []]]]) = ((24 : ℕ) : K)⁻¹
    simp only [Phi, stage, stageL, mul_one, sum_row_eq]
    rw [hD']
    have h := hC' fun i => 1 - absc A i
    have : ∑ j, b j * (1 - absc A j) * ∑ k, A j k * absc A k =
        (∑ i, b i * absc A i ^ 2 - ∑ i, b i * absc A i ^ 3) / 2 := by
      rw [← Finset.sum_sub_distrib, Finset.sum_div]
      calc _ = ∑ i, b i * ((∑ j, A i j * absc A j) * (1 - absc A i)) := Finset.sum_congr rfl fun i _ => by ring
        _ = _ := h.trans (Finset.sum_congr rfl fun i _ => by ring)
    rw [this, q2, q3]; norm_num
  · change Phi A b (.node [.node [.node [], .node []]]) = ((12 : ℕ) : K)⁻¹
    simp only [Phi, stage, stageL, mul_one, sum_row_eq]
    rw [hD']
    have : ∑ j, b j * (1 - absc A j) * (absc A j * absc A j) =
        ∑ i, b i * absc A i ^ 2 - ∑ i, b i * absc A i ^ 3 := by
      rw [← Finset.sum_sub_distrib]; exact Finset.sum_congr rfl fun i _ => by ring
    rw [this, q2, q3]; norm_num
  · change Phi A b (.node [.node [], .node [.node []]]) = ((8 : ℕ) : K)⁻¹
    simp only [Phi, stage, stageL, mul_one, sum_row_eq]
    have h := hC' fun i => absc A i
    have : ∑ i, b i * (absc A i * ∑ j, A i j * absc A j) = (∑ i, b i * absc A i ^ 3) / 2 := by
      rw [Finset.sum_div]
      calc _ = ∑ i, b i * ((∑ j, A i j * absc A j) * absc A i) := Finset.sum_congr rfl fun i _ => by ring
        _ = _ := h.trans (Finset.sum_congr rfl fun i _ => by ring)
    rw [this, q3]; norm_num
  · change Phi A b (.node [.node [], .node [], .node []]) = ((4 : ℕ) : K)⁻¹
    simp only [Phi, stage, stageL, mul_one, sum_row_eq]
    have : ∑ i, b i * (absc A i * (absc A i * absc A i)) = ∑ i, b i * absc A i ^ 3 :=
      Finset.sum_congr rfl fun i _ => by ring
    rw [this, q3]; norm_num

/-! ## Theorem C -/

/-- Replacing the coefficients of a stage that is not used by any other stage and has weight zero does not change
the method. -/
theorem Phi_of_unused_row {A A' : Fin s → Fin s → K} {b : Fin s → K} (P : Fin s → Prop)
    (hb : ∀ i, ¬ P i → b i = 0) (hA : ∀ i, P i → ∀ j, A' i j = A i j) (hu : ∀ i, P i → ∀ j, ¬ P j → A i j = 0)
    (t : RTree) : Phi A' b t = Phi A b t := by
  have H : (∀ t : RTree, ∀ i, P i → stage A' t i = stage A t i) := by
    intro t
    refine RTree.rec (motive_1 := fun t => ∀ i, P i → stage A' t i = stage A t i)
      (motive_2 := fun cs => ∀ i, P i → stageL A' cs i = stageL A cs i) ?_ ?_ ?_ t
    · intro cs ih i hi; rw [stage_node, stage_node]; exact ih i hi
    · intro i _; rw [stageL_nil, stageL_nil]
    · intro c cs ih ihs i hi
      rw [stageL_cons, stageL_cons, ihs i hi]
      congr 1
      refine Finset.sum_congr rfl fun j _ => ?_
      by_cases hj : P j
      · rw [hA i hi, ih j hj]
      · rw [hA i hi, hu i hi j hj, zero_mul, zero_mul]
  refine Finset.sum_congr rfl fun i _ => ?_
  by_cases hi : P i
  · rw [H t i hi]
  · rw [hb i hi, zero_mul, zero_mul]

/-- Deleting a stage that is not used by any other stage and has weight zero does not change the elementary
weights. -/
theorem Phi_delete {n : ℕ} (A : Fin (n + 1) → Fin (n + 1) → K) (b : Fin (n + 1) → K) (k : Fin (n + 1)) (hb : b k = 0)
    (hA : ∀ i, A i k = 0) (t : RTree) :
    Phi (fun i j => A (k.succAbove i) (k.succAbove j)) (fun i => b (k.succAbove i)) t = Phi A b t := by
  have H : ∀ t : RTree, ∀ i, stage (fun i j => A (k.succAbove i) (k.succAbove j)) t i = stage A t (k.succAbove i) := by
    intro t
    refine RTree.rec
      (motive_1 := fun t => ∀ i, stage (fun i j => A (k.succAbove i) (k.succAbove j)) t i = stage A t (k.succAbove i))
      (motive_2 := fun cs => ∀ i,
        stageL (fun i j => A (k.succAbove i) (k.succAbove j)) cs i = stageL A cs (k.succAbove i)) ?_ ?_ ?_ t
    · intro cs ih i; rw [stage_node, stage_node]; exact ih i
    · intro i; rw [stageL_nil, stageL_nil]
    · intro c cs ih ihs i
      rw [stageL_cons, stageL_cons, ihs i, Fin.sum_univ_succAbove _ k, hA, zero_mul, zero_add]
      congr 1
      exact Finset.sum_congr rfl fun j _ => by rw [ih j]
  rw [Phi, Phi, Fin.sum_univ_succAbove _ k, hb, zero_mul, zero_add]
  exact Finset.sum_congr rfl fun i _ => by rw [H t i]

/-- Symmetric quadrature: nodes and weights are symmetric about `1/2`. -/
def SymQuad (A : Fin s → Fin s → K) (b : Fin s → K) : Prop :=
  ∀ i : Fin s, absc A i.rev = 1 - absc A i ∧ b i.rev = b i

/-- **Theorem C.** Let `s = n + 2`. For an explicit method with symmetric quadrature, `b₁ = 0` (the companion of
`C(2)`) and `D(1)`, the weight of stage `s - 2` vanishes, and so does `b_{s-1} a_{s-1,s-2}`; if `b_{s-1} ≠ 0` then
no stage uses stage `s - 2`. In all cases the coefficients of stage `s - 2` do not influence any elementary
weight. -/
theorem symquad_c2_d1_dead_stage {n : ℕ} (A : Fin (n + 2) → Fin (n + 2) → K) (b : Fin (n + 2) → K) (hA : Explicit A)
    (hS : SymQuad A b) (hb : B1Zero b) (hD : SimpD A b 1) :
    b ⟨n, by omega⟩ = 0 ∧
    b (Fin.last (n + 1)) * A (Fin.last (n + 1)) ⟨n, by omega⟩ = 0 ∧
    (b (Fin.last (n + 1)) ≠ 0 → ∀ i, A i ⟨n, by omega⟩ = 0) ∧
    (∀ A' : Fin (n + 2) → Fin (n + 2) → K, (∀ i : Fin (n + 2), i.val ≠ n → A' i = A i) → ∀ t, Phi A' b t = Phi A b t) := by
  set k : Fin (n + 2) := ⟨n, by omega⟩ with hk
  have h1 : b k = 0 := by
    have h := (hS ⟨1, by omega⟩).2
    rw [hb ⟨1, by omega⟩ rfl] at h
    rwa [show Fin.rev (⟨1, by omega⟩ : Fin (n + 2)) = k from Fin.ext (by simp [Fin.val_rev, hk])] at h
  have hlast : ∀ i : Fin (n + 2), i ≠ Fin.last (n + 1) → i ≤ k := fun i hi => by
    have h2 := i.2
    have h3 : i.val ≠ n + 1 := fun h => hi (Fin.ext h)
    exact Fin.le_def.2 (by simp only [hk]; omega)
  have h2 : b (Fin.last (n + 1)) * A (Fin.last (n + 1)) k = 0 := by
    have h := hD.one le_rfl k
    rw [h1, zero_mul, Finset.sum_eq_single (Fin.last (n + 1))
      (fun i _ hi => by rw [hA i k (hlast i hi), mul_zero]) (fun h => absurd (Finset.mem_univ _) h)] at h
    exact h
  have h3 : b (Fin.last (n + 1)) ≠ 0 → ∀ i, A i k = 0 := fun hne i => by
    by_cases hi : i = Fin.last (n + 1)
    · rw [hi]; exact (mul_eq_zero.1 h2).resolve_left hne
    · exact hA i k (hlast i hi)
  refine ⟨h1, h2, h3, fun A' hA' t => ?_⟩
  by_cases hne : b (Fin.last (n + 1)) = 0
  · refine Phi_of_unused_row (fun i => i.val < n) (fun i hi => ?_) (fun i hi j => by rw [hA' i (by omega)])
      (fun i hi j hj => hA i j (Fin.le_def.2 (by omega))) t
    by_cases h : i = Fin.last (n + 1)
    · rw [h, hne]
    · have h4 := Fin.le_def.1 (hlast i h)
      rw [show i = k from Fin.ext (by simp only [hk] at h4 ⊢; omega), h1]
  · refine Phi_of_unused_row (fun i => i ≠ k) (fun i hi => ?_) (fun i hi j => ?_) (fun i _ j hj => ?_) t
    · rw [not_not.1 hi, h1]
    · rw [hA' i fun h => hi (Fin.ext h)]
    · rw [not_not.1 hj]; exact h3 hne i

/-- Theorem C, in terms of the number of stages: under the assumptions of Theorem C there is an explicit method with
one stage less and the same elementary weights. -/
theorem symquad_c2_d1_reducible {n : ℕ} (A : Fin (n + 2) → Fin (n + 2) → K) (b : Fin (n + 2) → K) (hA : Explicit A)
    (hS : SymQuad A b) (hb : B1Zero b) (hD : SimpD A b 1) :
    ∃ (A' : Fin (n + 1) → Fin (n + 1) → K) (b' : Fin (n + 1) → K), Explicit A' ∧ ∀ t, Phi A' b' t = Phi A b t := by
  obtain ⟨h1, _, h3, _⟩ := symquad_c2_d1_dead_stage A b hA hS hb hD
  have hE : ∀ k : Fin (n + 2), Explicit fun i j => A (k.succAbove i) (k.succAbove j) := fun k i j hij =>
    hA _ _ ((Fin.strictMono_succAbove k).le_iff_le.2 hij)
  by_cases hne : b (Fin.last (n + 1)) = 0
  · exact ⟨_, _, hE (Fin.last (n + 1)), Phi_delete A b _ hne fun i => hA _ _ (Fin.le_last i)⟩
  · exact ⟨_, _, hE _, Phi_delete A b _ h1 (h3 hne)⟩

/-- The hypothesis `b_{s-1} ≠ 0` in the third claim of Theorem C can not be dropped: an explicit method with six
stages that satisfies symmetric quadrature, `b₁ = 0`, `C(2)`, `D(1)` and `Q(2)`, but `a_{5,4} = 1`. -/
theorem symquad_last_weight_needed : ∃ (A : Fin 6 → Fin 6 → ℚ) (b : Fin 6 → ℚ), Explicit A ∧ SymQuad A b ∧ B1Zero b ∧
    SimpD A b 1 ∧ Quad A b 2 ∧ A 5 4 = 1 := by
  refine ⟨![![0, 0, 0, 0, 0, 0], ![1/2, 0, 0, 0, 0, 0], ![0, 0, 0, 0, 0, 0], ![0, 0, 1, 0, 0, 0],
    ![1/2, 0, 0, 0, 0, 0], ![0, 0, 0, 0, 1, 0]], ![0, 0, 1/2, 1/2, 0, 0], ?_, ?_, ?_, ?_, ?_, ?_⟩
  · unfold Explicit; decide +kernel
  · unfold SymQuad absc; decide +kernel
  · unfold B1Zero; decide +kernel
  · unfold SimpD absc; decide +kernel
  · unfold Quad absc; decide +kernel
  · decide +kernel

/-! ## Theorem D -/

/-- The bushy tree `[•, …, •]` with `n` leaves; its order is `n + 1`. -/
def bushy (n : ℕ) : RTree := .node (List.replicate n leaf)

theorem orderL_replicate_leaf (n : ℕ) : orderL (List.replicate n leaf) = n := by
  simp [orderL_eq_sum]

theorem order_bushy (n : ℕ) : order (bushy n) = n + 1 := by rw [bushy, order_node, orderL_replicate_leaf]

theorem density_bushy (n : ℕ) : density (bushy n) = n + 1 := by
  rw [bushy, density_node, orderL_replicate_leaf, densityL_eq_prod]; simp

/-- `Φ([•, …, •]) = ∑ bᵢ cᵢⁿ`. -/
theorem Phi_bushy (A : Fin s → Fin s → K) (b : Fin s → K) (n : ℕ) : Phi A b (bushy n) = ∑ i, b i * absc A i ^ n := by
  have h : ∀ i, ∑ j, A i j * stage A leaf j = absc A i := fun i =>
    Finset.sum_congr rfl fun j _ => by rw [leaf, stage_node, stageL_nil, mul_one]
  rw [Phi]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [bushy, stage_node, stageL_eq_prod, List.map_replicate, List.prod_replicate, h]

/-- If a function of cuts vanishes unless all or none of the edges are cut, then only two cuts of a bushy tree
contribute. -/
theorem sum_cuts_bushy {M : Type*} [AddCommMonoid M] : ∀ (n : ℕ) (F : Cut → M),
    (∀ j o k, 1 ≤ j → j ≤ n → F ⟨List.replicate j leaf, o, k⟩ = 0) →
    ((cutsL (List.replicate (n + 1) leaf)).map F).sum =
      F ⟨List.replicate (n + 1) leaf, [], []⟩ + F ⟨[], List.replicate (n + 1) leaf, List.replicate (n + 1) leaf⟩
  | 0, F, _ => by
    have h : leaf.cuts = [⟨[], [], []⟩] := by rw [leaf, cuts_node, cutsL_nil]
    rw [show List.replicate (0 + 1) leaf = [leaf] from rfl, cutsL_cons, h, cutsL_nil]
    simp only [List.flatMap_cons, List.flatMap_nil, List.append_nil, List.map_cons, List.map_nil, List.sum_cons,
      List.sum_nil, add_zero, Cut.keep, Cut.cut]
    rfl
  | n + 1, F, hF => by
    have h : leaf.cuts = [⟨[], [], []⟩] := by rw [leaf, cuts_node, cutsL_nil]
    rw [List.replicate_succ, sum_cutsL_cons, h, List.map_singleton, List.sum_singleton]
    rw [sum_cuts_bushy n (fun q => F (Cut.keep ⟨[], [], []⟩ q) + F (Cut.cut ⟨[], [], []⟩ q))]
    · simp only [Cut.keep, Cut.cut, List.nil_append]
      rw [show F ⟨List.replicate (n + 1) leaf, [.node []], [.node []]⟩ = 0 from hF (n + 1) _ _ (by omega) le_rfl,
        show F ⟨[.node []], List.replicate (n + 1) leaf, List.replicate (n + 1) leaf⟩ = 0 from
          hF 1 _ _ le_rfl (by omega), add_zero, zero_add]
      rfl
    · intro j o k h1 h2
      simp only [Cut.keep, Cut.cut, List.nil_append]
      rw [show F ⟨.node [] :: List.replicate j leaf, o, k⟩ = 0 from hF (j + 1) _ _ (by omega) (by omega),
        hF j _ _ h1 (by omega), add_zero]

/-- If the modified vector field has no bushy terms of order `2, …, n`, then its bushy term of order `n + 1` is the
error of the quadrature rule on `x^n`. -/
theorem Phi_bushy_eq [CharZero K] {v : RTree → K} (h1 : v leaf = 1) {n : ℕ} (hn : 1 ≤ n)
    (hv : ∀ j, 1 ≤ j → j < n → v (bushy j) = 0) :
    substitute (expFlow K) v (bushy n) = v (bushy n) + ((n : K) + 1)⁻¹ := by
  obtain ⟨m, rfl⟩ : ∃ m, n = m + 1 := ⟨n - 1, by omega⟩
  rw [substitute, bushy, cuts_node, sum_cuts_bushy m]
  · have h2 : expFlow K (.node []) = 1 := expFlow_leaf
    have h3 : expFlow K (.node (List.replicate (m + 1) leaf)) = (((m + 1 : ℕ) : K) + 1)⁻¹ := by
      rw [expFlow, ← bushy, density_bushy]; push_cast; rfl
    simp only [Cut.skeleton, Cut.forest, Cut.top, List.map_cons, List.map_nil, List.prod_cons, List.prod_nil, h2, h3,
      mul_one, one_mul, List.map_replicate, h1, List.prod_replicate, one_pow]
    rw [show v (.node []) = 1 from h1, mul_one]
  · intro j o k hj1 hj2
    simp only [Cut.forest, Cut.top, List.map_cons, List.prod_cons]
    rw [show v (.node (List.replicate j leaf)) = 0 from hv j hj1 (by omega), zero_mul, mul_zero]

/-- **Theorem D.** If `u(•) = 1` and the coefficients of the modified vector field at the bushy trees of orders
`2, …, q` vanish, then the quadrature rule of the method has order `q`; and conversely. This holds for all `q`. -/
theorem quadrature_iff_bushy [CharZero K] (A : Fin s → Fin s → K) (b : Fin s → K) {q : ℕ} (hq : 1 ≤ q) :
    (Phi A b leaf = 1 ∧ ∀ n, 1 ≤ n → n < q → modified (Phi A b) (bushy n) = 0) ↔ Quad A b q := by
  have h0 : Phi A b leaf = ∑ i, b i * absc A i ^ 0 := Phi_bushy A b 0
  constructor
  · rintro ⟨h1, h2⟩ k hk
    rcases Nat.eq_zero_or_pos k with rfl | hk0
    · rw [← h0, h1]; simp
    · rw [← Phi_bushy, ← substitute_modified (Phi A b),
        Phi_bushy_eq (by rw [modified_leaf, h1]) hk0 fun j hj1 hj2 => h2 j hj1 (by omega), h2 k hk0 hk, zero_add]
  · intro h
    have h1 : Phi A b leaf = 1 := by rw [h0, h 0 (by omega)]; simp
    refine ⟨h1, fun n => ?_⟩
    induction n using Nat.strong_induction_on with
    | _ n ih =>
      intro hn1 hnq
      have h3 := Phi_bushy_eq (by rw [modified_leaf, h1]) hn1 fun j hj1 hj2 => ih j hj2 hj1 (by omega)
      rw [substitute_modified, Phi_bushy, h n hnq] at h3
      linear_combination -h3

/-- **Theorem D**, as stated in the project's feasibility matrix. -/
theorem bushy_implies_quadrature [CharZero K] (A : Fin s → Fin s → K) (b : Fin s → K) {q : ℕ}
    (h1 : Phi A b leaf = 1) (hv : ∀ r, 2 ≤ r → r ≤ q → modified (Phi A b) (bushy (r - 1)) = 0) :
    ∀ r, 1 ≤ r → r ≤ q → ∑ i, b i * absc A i ^ (r - 1) = 1 / (r : K) := by
  intro r h1r hr
  have h := (quadrature_iff_bushy A b (q := q) (by omega)).1
    ⟨h1, fun n hn1 hn2 => by simpa using hv (n + 1) (by omega) (by omega)⟩ (r - 1) (by omega)
  rw [h, one_div, Nat.cast_sub h1r]; simp

theorem conjSpine_singleton (F : List RTree) : conjSpine [F] = ofSpine [F] := rfl

/-- Bushy trees do not occur in the energy-preserving subspace (for orders at least two). -/
theorem EPspan_bushy {n : ℕ} (hn : 1 ≤ n) {x : RTree → K} (hx : x ∈ EPspan K (n + 1)) : x (bushy n) = 0 := by
  have key_bushy : ∀ S : List (List RTree), Iso (ofSpine S) (bushy n) → S.length = 1 := by
    intro S h
    rcases S with _ | ⟨F, _ | ⟨G, S⟩⟩
    · have := h.order_eq; rw [order_bushy, ofSpine, order_leaf] at this; omega
    · rfl
    · exfalso
      rw [ofSpine, bushy, ← key_eq_iff_iso, key_node, key_node, nodeKey_eq_iff] at h
      have h2 : key (ofSpine (G :: S)) ∈ (List.replicate n leaf).map key := h.subset (by simp)
      obtain ⟨t, ht, hk⟩ := List.mem_map.1 h2
      rw [List.eq_of_mem_replicate ht] at hk
      have h3 := (key_eq_iff_iso.1 hk).order_eq
      have h4 := order_pos (ofSpine S)
      rw [order_leaf, ofSpine, order_node, orderL] at h3; omega
  induction hx using Submodule.span_induction with
  | mem x hx =>
    obtain ⟨S, _, rfl⟩ := hx
    simp only [epVec, Pi.add_apply, Pi.smul_apply, smul_eq_mul, cls]
    by_cases h : key (bushy n) = key (ofSpine S)
    · have hS := key_bushy S (key_eq_iff_iso.1 h.symm)
      obtain ⟨F, rfl⟩ := List.length_eq_one_iff.1 hS
      rw [conjSpine_singleton, ite_eq_left h]; simp
    · have h' : ¬ key (bushy n) = key (conjSpine S) := fun h' => h (by
        have hS := key_bushy S.reverse (key_eq_iff_iso.1 h'.symm)
        rw [List.length_reverse] at hS
        obtain ⟨F, rfl⟩ := List.length_eq_one_iff.1 hS
        exact h')
      rw [ite_eq_right h, ite_eq_right h']; simp
  | zero => rfl
  | add x y _ _ hx hy => rw [Pi.add_apply, hx, hy, add_zero]
  | smul a x _ hx => rw [Pi.smul_apply, hx, smul_zero]

/-- Every method of energy-preserving order `q` has a quadrature rule of order `q`; for all `q` and all numbers of
stages. -/
theorem energyOrder_implies_quadrature [CharZero K] {A : Fin s → Fin s → K} {b : Fin s → K} {q : ℕ}
    (h : HasEnergyOrder A b q) : Quad A b q := by
  rcases Nat.eq_zero_or_pos q with rfl | hq
  · intro k hk; omega
  refine (quadrature_iff_bushy A b hq).1 ⟨(modified_leaf _).symm.trans (h.1 hq), fun n hn1 hnq => ?_⟩
  have h2 := EPspan_bushy hn1 (h.2 (n + 1) (by omega) (by omega))
  rw [orderPart, ite_eq_left (order_bushy n), div_eq_zero_iff] at h2
  exact h2.resolve_right (Nat.cast_ne_zero.2 (symmetry_pos _).ne')

end Simplifying

end PepRK

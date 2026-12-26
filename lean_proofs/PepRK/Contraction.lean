import Mathlib.Topology.MetricSpace.Contracting
import Mathlib.LinearAlgebra.Matrix.ToLinearEquiv
import Mathlib.Tactic

/-!
# A Krawczyk theorem in finite dimension

`krawczyk`: let `F : ℝⁿ → ℝⁿ`, let `z` be an approximate zero, and let `Y` be any `n × n` matrix, in practice an
approximate inverse of the Jacobian of `F` at `z`.  Suppose that on the closed ball of radius `δ` around `z` (in the
maximum norm) the increments of `F` are given by slope matrices, `F x - F y = S (x - y)`, with
`∑ₖ |(1 - Y S)ᵢₖ| ≤ ρᵢ ≤ κ < 1`, and that `|(Y F(z))ᵢ| + ρᵢ δ ≤ δ`.  Then `F` has exactly one zero in the ball.

The proof applies the Banach fixed point theorem (`ContractingWith`) to `x ↦ x - Y F(x)`.  No differentiability is
needed.
-/

namespace PepRK
open Matrix Metric

variable {n : ℕ}

/-- A matrix `M` for which all rows of `1 - M` have `ℓ¹` norm at most `κ < 1` is invertible. -/
theorem det_ne_zero_of_near_one {M : Matrix (Fin n) (Fin n) ℝ} {κ : ℝ} (hκ : κ < 1)
    (h : ∀ i, ∑ k, |(1 - M) i k| ≤ κ) : M.det ≠ 0 := by
  intro h0
  obtain ⟨w, hw, hMw⟩ := Matrix.exists_mulVec_eq_zero_iff.2 h0
  obtain ⟨i0, hi0⟩ := Function.ne_iff.1 hw
  have : Nonempty (Fin n) := ⟨i0⟩
  obtain ⟨i, hi⟩ := Finite.exists_max fun i => |w i|
  have h1 : w i = ∑ k, (1 - M) i k * w k := by
    have h2 : ((1 - M) *ᵥ w) i = w i := by rw [Matrix.sub_mulVec, Matrix.one_mulVec, hMw, sub_zero]
    rw [← h2]; rfl
  have h2 : |w i| ≤ κ * |w i| := calc
    |w i| = |∑ k, (1 - M) i k * w k| := by rw [← h1]
    _ ≤ ∑ k, |(1 - M) i k * w k| := Finset.abs_sum_le_sum_abs _ _
    _ ≤ ∑ k, |(1 - M) i k| * |w i| := Finset.sum_le_sum fun k _ => by
        rw [abs_mul]; exact mul_le_mul_of_nonneg_left (hi k) (abs_nonneg _)
    _ = (∑ k, |(1 - M) i k|) * |w i| := by rw [Finset.sum_mul]
    _ ≤ κ * |w i| := mul_le_mul_of_nonneg_right (h i) (abs_nonneg _)
  have h3 : 0 < |w i| := lt_of_lt_of_le (abs_pos.2 (by simpa using hi0)) (hi i0)
  nlinarith

/-- **Krawczyk's theorem** in slope form: existence and uniqueness of a zero near an approximate zero. -/
theorem krawczyk (F : (Fin n → ℝ) → Fin n → ℝ) (Y : Matrix (Fin n) (Fin n) ℝ) (z : Fin n → ℝ) {δ κ : ℝ}
    (ρ : Fin n → ℝ) (hδ : 0 ≤ δ) (hκ0 : 0 ≤ κ) (hκ : κ < 1) (hρ : ∀ i, ρ i ≤ κ)
    (hslope : ∀ x ∈ closedBall z δ, ∀ y ∈ closedBall z δ, ∃ S : Matrix (Fin n) (Fin n) ℝ,
      F x - F y = S *ᵥ (x - y) ∧ ∀ i, ∑ k, |(1 - Y * S) i k| ≤ ρ i)
    (hres : ∀ i, |(Y *ᵥ F z) i| + ρ i * δ ≤ δ) : ∃! x, x ∈ closedBall z δ ∧ F x = 0 := by
  have hz : z ∈ closedBall z δ := mem_closedBall_self hδ
  let T : (Fin n → ℝ) → Fin n → ℝ := fun x => x - Y *ᵥ F x
  have hρ0 : ∀ i, 0 ≤ ρ i := fun i => by
    obtain ⟨S, -, hS⟩ := hslope z hz z hz
    exact (Finset.sum_nonneg fun k _ => abs_nonneg _).trans (hS i)
  -- componentwise contraction
  have hc : ∀ x ∈ closedBall z δ, ∀ y ∈ closedBall z δ, ∀ i, |T x i - T y i| ≤ ρ i * dist x y := by
    intro x hx y hy i
    obtain ⟨S, hS, hS'⟩ := hslope x hx y hy
    have h1 : T x - T y = (1 - Y * S) *ᵥ (x - y) := by
      rw [Matrix.sub_mulVec, Matrix.one_mulVec, ← Matrix.mulVec_mulVec, ← hS, Matrix.mulVec_sub]
      show x - Y *ᵥ F x - (y - Y *ᵥ F y) = _
      abel
    have h2 : T x i - T y i = ∑ k, (1 - Y * S) i k * (x k - y k) := congrFun h1 i
    rw [h2]
    calc |∑ k, (1 - Y * S) i k * (x k - y k)| ≤ ∑ k, |(1 - Y * S) i k * (x k - y k)| :=
          Finset.abs_sum_le_sum_abs _ _
      _ ≤ ∑ k, |(1 - Y * S) i k| * dist x y := Finset.sum_le_sum fun k _ => by
          rw [abs_mul]
          exact mul_le_mul_of_nonneg_left (by rw [← Real.dist_eq]; exact dist_le_pi_dist x y k) (abs_nonneg _)
      _ = (∑ k, |(1 - Y * S) i k|) * dist x y := by rw [Finset.sum_mul]
      _ ≤ ρ i * dist x y := mul_le_mul_of_nonneg_right (hS' i) dist_nonneg
  have hdist : ∀ x ∈ closedBall z δ, ∀ y ∈ closedBall z δ, dist (T x) (T y) ≤ κ * dist x y := fun x hx y hy =>
    (dist_pi_le_iff (mul_nonneg hκ0 dist_nonneg)).2 fun i => by
      rw [Real.dist_eq]; exact (hc x hx y hy i).trans (mul_le_mul_of_nonneg_right (hρ i) dist_nonneg)
  have hmaps : Set.MapsTo T (closedBall z δ) (closedBall z δ) := fun x hx => by
    rw [mem_closedBall, dist_pi_le_iff hδ]
    intro i
    have h1 := hc x hx z hz i
    have h2 : T z i - z i = -(Y *ᵥ F z) i := by simp [T]
    have h3 : dist x z ≤ δ := hx
    rw [Real.dist_eq]
    calc |T x i - z i| ≤ |T x i - T z i| + |T z i - z i| := abs_sub_le _ _ _
      _ ≤ ρ i * δ + |(Y *ᵥ F z) i| :=
          add_le_add (h1.trans (mul_le_mul_of_nonneg_left h3 (hρ0 i))) (by rw [h2, abs_neg])
      _ ≤ δ := by linarith [hres i]
  have hcon : ContractingWith ⟨κ, hκ0⟩ (hmaps.restrict T _ _) :=
    ⟨by exact_mod_cast hκ, LipschitzWith.of_dist_le_mul fun x y => hdist x x.2 y y.2⟩
  obtain ⟨x, hx, hfix, -, -⟩ :=
    ContractingWith.exists_fixedPoint' isClosed_closedBall.isComplete hmaps hcon hz (edist_ne_top _ _)
  have hY : Y.det ≠ 0 := by
    obtain ⟨S, -, hS⟩ := hslope z hz z hz
    have h1 := det_ne_zero_of_near_one hκ fun i => (hS i).trans (hρ i)
    rw [Matrix.det_mul] at h1
    exact left_ne_zero_of_mul h1
  have hF : F x = 0 := by
    refine Matrix.eq_zero_of_mulVec_eq_zero hY ?_
    have h1 : x - Y *ᵥ F x = x := hfix
    exact sub_eq_self.1 h1
  refine ⟨x, ⟨hx, hF⟩, fun y hy => ?_⟩
  have h1 : T y = y := by simp [T, hy.2]
  have h2 : T x = x := hfix
  have h3 := hdist y hy.1 x hx
  rw [h1, h2] at h3
  have h4 : dist y x = 0 := by
    have := dist_nonneg (x := y) (y := x)
    nlinarith
  exact dist_eq_zero.1 h4

end PepRK

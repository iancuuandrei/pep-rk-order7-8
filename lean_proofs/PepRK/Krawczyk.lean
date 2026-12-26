import PepRK.Eval
import PepRK.Contraction
import PepRK.Collapse

/-!
# Certificates for exact real methods

`KrawczykCert s p q` (defined in `PepRK/Arith.lean`) is a list of integers produced by `gen_cert.py` from a numerical
tableau.  The Lean kernel evaluates the test `KrawczykCert.check`.

**`KrawczykCert.sound`**: if the test succeeds then there is an explicit Runge-Kutta method with `s` stages and *exact
real* coefficients, within the given radius of the numerical ones, that has classical order `p` and energy-preserving
order `q` (and, if the certificate says so, not order `p + 1` and not energy-preserving order `q + 1`).

The proof has three parts:

* `Encl.opsRel`: the integer arithmetic `Ops.dual` encloses values and slopes of polynomials on a box;
* `exists_zero`: the row tests imply the hypotheses of the Krawczyk theorem `krawczyk`;
* `system_sound` and `reduction_sound`: a zero of the system is a method of the required orders.
-/

namespace PepRK
open RTree Metric

/-! ## The slope arithmetic encloses polynomials -/

section DualSound
variable {n : ℕ}

theorem sum_abs_add_mul (u w : Fin n → ℝ) (p q : ℝ) :
    ∑ k, |p * u k + q * w k| ≤ |p| * ∑ k, |u k| + |q| * ∑ k, |w k| := by
  rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib]
  exact Finset.sum_le_sum fun k _ => (abs_add_le _ _).trans (by rw [abs_mul, abs_mul])

/-- `g` is enclosed by `d` on the box with centre `z` and radius `Δ`; see `Dual`. -/
def Encl (z : Fin n → ℝ) (Δ W : ℕ) (g : (Fin n → ℝ) → ℝ) (d : Dual) : Prop :=
  g z = d.v ∧ ∃ a : Fin n → ℤ, d.G = ∑ k : Fin n, a k * (W : ℤ) ^ k.val ∧ ∑ k, |(a k : ℝ)| ≤ d.L ∧
    ∀ x ∈ closedBall z (Δ : ℝ), ∀ y ∈ closedBall z (Δ : ℝ), ∃ σ : Fin n → ℝ,
      g x - g y = ∑ k, σ k * (x k - y k) ∧ ∑ k, |σ k| ≤ d.L ∧ ∑ k, |σ k - a k| ≤ d.r

variable {z : Fin n → ℝ} {Δ W : ℕ}

/-- Values on the box. -/
theorem Encl.bound {g : (Fin n → ℝ) → ℝ} {d : Dual} (h : Encl z Δ W g d) {x : Fin n → ℝ}
    (hx : x ∈ closedBall z (Δ : ℝ)) : |g x - d.v| ≤ d.L * Δ := by
  obtain ⟨h0, a, -, -, h1⟩ := h
  have hΔ : (0 : ℝ) ≤ Δ := Nat.cast_nonneg _
  obtain ⟨σ, h2, h3, -⟩ := h1 x hx z (mem_closedBall_self hΔ)
  rw [← h0, h2]
  calc |∑ k, σ k * (x k - z k)| ≤ ∑ k, |σ k * (x k - z k)| := Finset.abs_sum_le_sum_abs _ _
    _ ≤ ∑ k, |σ k| * Δ := Finset.sum_le_sum fun k _ => by
        rw [abs_mul, ← Real.dist_eq]
        exact mul_le_mul_of_nonneg_left ((dist_le_pi_dist x z k).trans hx) (abs_nonneg _)
    _ = (∑ k, |σ k|) * Δ := by rw [Finset.sum_mul]
    _ ≤ d.L * Δ := mul_le_mul_of_nonneg_right h3 hΔ

theorem Encl.const (c : ℤ) : Encl z Δ W (fun _ => (c : ℝ)) ⟨c, 0, 0, 0⟩ :=
  ⟨rfl, fun _ => 0, by simp, by simp, fun x _ y _ => ⟨fun _ => 0, by simp, by simp, by simp⟩⟩

theorem Encl.coord (k : Fin n) (c : ℤ) (hc : z k = c) :
    Encl z Δ W (fun x => x k) ⟨c, Int.ofNat (Nat.pow W k.val), 1, 0⟩ := by
  refine ⟨hc, fun j => if j = k then 1 else 0, ?_, ?_, fun x _ y _ => ⟨fun j => if j = k then 1 else 0, ?_, ?_, ?_⟩⟩
  · show ((W ^ k.val : ℕ) : ℤ) = _
    rw [Finset.sum_eq_single k (fun j _ hj => by simp [hj]) (fun h => absurd (Finset.mem_univ k) h)]; simp
  · rw [Finset.sum_eq_single k (fun j _ hj => by simp [hj]) (fun h => absurd (Finset.mem_univ k) h)]; simp
  · rw [Finset.sum_eq_single k (fun j _ hj => by simp [hj]) (fun h => absurd (Finset.mem_univ k) h)]; simp
  · rw [Finset.sum_eq_single k (fun j _ hj => by simp [hj]) (fun h => absurd (Finset.mem_univ k) h)]; simp
  · simp

theorem Encl.add {f g : (Fin n → ℝ) → ℝ} {d e : Dual} (hf : Encl z Δ W f d) (hg : Encl z Δ W g e) :
    Encl z Δ W (f + g) ((Ops.dual Δ).add d e) := by
  obtain ⟨hf0, a, hGa, hLa, ha⟩ := hf
  obtain ⟨hg0, b, hGb, hLb, hb⟩ := hg
  have hL : (((Ops.dual Δ).add d e).L : ℝ) = d.L + e.L := by
    show ((d.L + e.L : ℕ) : ℝ) = _; push_cast; rfl
  have hr : (((Ops.dual Δ).add d e).r : ℝ) = d.r + e.r := by
    show ((d.r + e.r : ℕ) : ℝ) = _; push_cast; rfl
  refine ⟨?_, fun k => a k + b k, ?_, ?_, fun x hx y hy => ?_⟩
  · show f z + g z = ((d.v + e.v : ℤ) : ℝ)
    rw [hf0, hg0]; push_cast; rfl
  · show d.G + e.G = _
    rw [hGa, hGb, ← Finset.sum_add_distrib]
    exact Finset.sum_congr rfl fun k _ => by ring
  · rw [hL]
    calc ∑ k, |((a k + b k : ℤ) : ℝ)| ≤ ∑ k, (|(a k : ℝ)| + |(b k : ℝ)|) :=
          Finset.sum_le_sum fun k _ => by push_cast; exact abs_add_le _ _
      _ ≤ d.L + e.L := by rw [Finset.sum_add_distrib]; exact add_le_add hLa hLb
  · obtain ⟨σ, h1, h2, h3⟩ := ha x hx y hy
    obtain ⟨τ, h4, h5, h6⟩ := hb x hx y hy
    refine ⟨fun k => σ k + τ k, ?_, ?_, ?_⟩
    · show f x + g x - (f y + g y) = _
      rw [show f x + g x - (f y + g y) = (f x - f y) + (g x - g y) by ring, h1, h4, ← Finset.sum_add_distrib]
      exact Finset.sum_congr rfl fun k _ => by ring
    · rw [hL]
      calc ∑ k, |σ k + τ k| ≤ ∑ k, (|σ k| + |τ k|) := Finset.sum_le_sum fun k _ => abs_add_le _ _
        _ ≤ d.L + e.L := by rw [Finset.sum_add_distrib]; exact add_le_add h2 h5
    · rw [hr]
      calc ∑ k, |σ k + τ k - ((a k + b k : ℤ) : ℝ)| ≤ ∑ k, (|σ k - a k| + |τ k - b k|) :=
            Finset.sum_le_sum fun k _ => by
              push_cast
              rw [show σ k + τ k - (a k + b k : ℝ) = (σ k - a k) + (τ k - b k) by ring]
              exact abs_add_le _ _
        _ ≤ d.r + e.r := by rw [Finset.sum_add_distrib]; exact add_le_add h3 h6

theorem cast_natAbs' (v : ℤ) : ((v.natAbs : ℕ) : ℝ) = |(v : ℝ)| := by rw [Nat.cast_natAbs, Int.cast_abs]

theorem Encl.mul {f g : (Fin n → ℝ) → ℝ} {d e : Dual} (hf : Encl z Δ W f d) (hg : Encl z Δ W g e) :
    Encl z Δ W (f * g) ((Ops.dual Δ).mul d e) := by
  have hf' := @Encl.bound _ _ _ _ _ _ hf
  have hg' := @Encl.bound _ _ _ _ _ _ hg
  obtain ⟨hf0, a, hGa, hLa, ha⟩ := hf
  obtain ⟨hg0, b, hGb, hLb, hb⟩ := hg
  have hΔ : (0 : ℝ) ≤ Δ := Nat.cast_nonneg _
  have hdL : (0 : ℝ) ≤ d.L := Nat.cast_nonneg _
  have heL : (0 : ℝ) ≤ e.L := Nat.cast_nonneg _
  have hL : (((Ops.dual Δ).mul d e).L : ℝ) = |(d.v : ℝ)| * e.L + |(e.v : ℝ)| * d.L + 2 * d.L * e.L * Δ := by
    show ((d.v.natAbs * e.L + e.v.natAbs * d.L + 2 * d.L * e.L * Δ : ℕ) : ℝ) = _
    push_cast [cast_natAbs']; rfl
  have hr : (((Ops.dual Δ).mul d e).r : ℝ) = |(d.v : ℝ)| * e.r + |(e.v : ℝ)| * d.r + 2 * d.L * e.L * Δ := by
    show ((d.v.natAbs * e.r + e.v.natAbs * d.r + 2 * d.L * e.L * Δ : ℕ) : ℝ) = _
    push_cast [cast_natAbs']; rfl
  refine ⟨?_, fun k => d.v * b k + e.v * a k, ?_, ?_, fun x hx y hy => ?_⟩
  · show f z * g z = ((d.v * e.v : ℤ) : ℝ)
    rw [hf0, hg0]; push_cast; rfl
  · show d.v * e.G + e.v * d.G = _
    rw [hGa, hGb, Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib]
    exact Finset.sum_congr rfl fun k _ => by ring
  · rw [hL]
    calc ∑ k, |((d.v * b k + e.v * a k : ℤ) : ℝ)| = ∑ k, |(d.v : ℝ) * b k + e.v * a k| :=
          Finset.sum_congr rfl fun k _ => by push_cast; rfl
      _ ≤ |(d.v : ℝ)| * ∑ k, |(b k : ℝ)| + |(e.v : ℝ)| * ∑ k, |(a k : ℝ)| := sum_abs_add_mul _ _ _ _
      _ ≤ |(d.v : ℝ)| * e.L + |(e.v : ℝ)| * d.L :=
          add_le_add (mul_le_mul_of_nonneg_left hLb (abs_nonneg _)) (mul_le_mul_of_nonneg_left hLa (abs_nonneg _))
      _ ≤ _ := le_add_of_nonneg_right (by positivity)
  · obtain ⟨σ, h1, h2, h3⟩ := ha x hx y hy
    obtain ⟨τ, h4, h5, h6⟩ := hb x hx y hy
    have h7 := hf' hx
    have h8 := hg' hy
    refine ⟨fun k => f x * τ k + g y * σ k, ?_, ?_, ?_⟩
    · show f x * g x - f y * g y = _
      rw [show f x * g x - f y * g y = f x * (g x - g y) + g y * (f x - f y) by ring, h1, h4, Finset.mul_sum,
        Finset.mul_sum, ← Finset.sum_add_distrib]
      exact Finset.sum_congr rfl fun k _ => by ring
    · rw [hL]
      have h9 : |f x| ≤ |(d.v : ℝ)| + d.L * Δ := by
        have := abs_add_le (d.v : ℝ) (f x - d.v); rw [add_sub_cancel] at this; linarith
      have h10 : |g y| ≤ |(e.v : ℝ)| + e.L * Δ := by
        have := abs_add_le (e.v : ℝ) (g y - e.v); rw [add_sub_cancel] at this; linarith
      calc ∑ k, |f x * τ k + g y * σ k| ≤ |f x| * ∑ k, |τ k| + |g y| * ∑ k, |σ k| := sum_abs_add_mul _ _ _ _
        _ ≤ (|(d.v : ℝ)| + d.L * Δ) * e.L + (|(e.v : ℝ)| + e.L * Δ) * d.L := by
            refine add_le_add (mul_le_mul h9 h5 (Finset.sum_nonneg fun k _ => abs_nonneg _) (by positivity))
              (mul_le_mul h10 h2 (Finset.sum_nonneg fun k _ => abs_nonneg _) (by positivity))
        _ = _ := by ring
    · rw [hr]
      calc ∑ k, |f x * τ k + g y * σ k - ((d.v * b k + e.v * a k : ℤ) : ℝ)|
          = ∑ k, |((f x - d.v) * τ k + (d.v : ℝ) * (τ k - b k)) + ((g y - e.v) * σ k + (e.v : ℝ) * (σ k - a k))| :=
            Finset.sum_congr rfl fun k _ => by congr 1; push_cast; ring
        _ ≤ ∑ k, (|(f x - d.v) * τ k + (d.v : ℝ) * (τ k - b k)| + |(g y - e.v) * σ k + (e.v : ℝ) * (σ k - a k)|) :=
            Finset.sum_le_sum fun k _ => abs_add_le _ _
        _ ≤ (|f x - d.v| * ∑ k, |τ k| + |(d.v : ℝ)| * ∑ k, |τ k - b k|) +
              (|g y - e.v| * ∑ k, |σ k| + |(e.v : ℝ)| * ∑ k, |σ k - a k|) := by
            rw [Finset.sum_add_distrib]
            exact add_le_add (sum_abs_add_mul _ _ _ _) (sum_abs_add_mul _ _ _ _)
        _ ≤ (d.L * Δ * e.L + |(d.v : ℝ)| * e.r) + (e.L * Δ * d.L + |(e.v : ℝ)| * d.r) := by
            refine add_le_add (add_le_add ?_ ?_) (add_le_add ?_ ?_)
            · exact mul_le_mul h7 h5 (Finset.sum_nonneg fun k _ => abs_nonneg _) (by positivity)
            · exact mul_le_mul_of_nonneg_left h6 (abs_nonneg _)
            · exact mul_le_mul h8 h2 (Finset.sum_nonneg fun k _ => abs_nonneg _) (by positivity)
            · exact mul_le_mul_of_nonneg_left h3 (abs_nonneg _)
        _ = _ := by ring

/-- The slope arithmetic is correct. -/
theorem Encl.opsRel : OpsRel (Ops.ring ((Fin n → ℝ) → ℝ)) (Ops.dual Δ) (Encl z Δ W) :=
  ⟨Encl.add, Encl.mul, Encl.const⟩

/-- Evaluation at a point is compatible with the operations. -/
theorem evalRel (x : Fin n → ℝ) :
    OpsRel (Ops.ring ((Fin n → ℝ) → ℝ)) (Ops.ring ℝ) (fun g r => g x = r) where
  add h h' := by rw [ring_add, ring_add, Pi.add_apply, h, h']
  mul h h' := by rw [ring_mul, ring_mul, Pi.mul_apply, h, h']
  ofInt _ := rfl

theorem Encl.eq_zero {g : (Fin n → ℝ) → ℝ} {d : Dual} (h : Encl z Δ W g d) (hd : d.isZero = true) {x : Fin n → ℝ}
    (hx : x ∈ closedBall z (Δ : ℝ)) : g x = 0 := by
  rw [Dual.isZero, Bool.and_eq_true, Nat.beq_eq, Nat.beq_eq, Int.natAbs_eq_zero] at hd
  have := h.bound hx
  rw [hd.1, hd.2] at this
  simpa using this

theorem Encl.ne_zero {g : (Fin n → ℝ) → ℝ} {d : Dual} (h : Encl z Δ W g d) (hd : d.isNonzero Δ = true) {x : Fin n → ℝ}
    (hx : x ∈ closedBall z (Δ : ℝ)) : g x ≠ 0 := by
  intro h0
  have h1 := h.bound hx
  rw [h0, zero_sub, abs_neg, ← cast_natAbs'] at h1
  have h2 : d.v.natAbs ≤ d.L * Δ := by exact_mod_cast h1
  have h3 : d.L * Δ < d.v.natAbs := by
    rw [Dual.isNonzero, Nat.blt_eq] at hd; exact hd
  omega

end DualSound

/-! ## Unpacking gradients -/

theorem offset_eq (w h : ℕ) : ∀ n : ℕ, (offset w h n : ℤ) = ∑ k : Fin n, (h : ℤ) * ((2 : ℤ) ^ w) ^ k.val
  | 0 => by simp [offset]
  | n + 1 => by
    rw [Fin.sum_univ_succ, offset]
    show ((h + 2 ^ w * offset w h n : ℕ) : ℤ) = _
    push_cast
    rw [offset_eq w h n, Finset.mul_sum]
    simp only [Fin.val_zero, pow_zero, mul_one, Fin.val_succ, pow_succ]
    congr 1
    exact Finset.sum_congr rfl fun k _ => by ring

/-- The sum of the absolute values of balanced digits is recovered from the packed number. -/
theorem digitSum_eq {w h : ℕ} (hw : 2 ^ w = 2 * h) : ∀ (n : ℕ) (e : Fin n → ℤ), (∀ k, |e k| < h) →
    (digitSum w h n (∑ k : Fin n, (e k + h) * ((2 : ℤ) ^ w) ^ k.val).toNat : ℤ) = ∑ k, |e k|
  | 0, e, _ => by simp [digitSum]
  | n + 1, e, he => by
    have ih := digitSum_eq hw n (fun k => e k.succ) fun k => he k.succ
    have hpos : ∀ k, 0 ≤ e k + h := fun k => by have := abs_lt.1 (he k); omega
    set t : ℤ := ∑ k : Fin n, (e k.succ + h) * ((2 : ℤ) ^ w) ^ k.val with ht
    have ht0 : 0 ≤ t := Finset.sum_nonneg fun k _ => mul_nonneg (hpos _) (by positivity)
    have h1 : ∑ k : Fin (n + 1), (e k + h) * ((2 : ℤ) ^ w) ^ k.val = (e 0 + h) + (2 : ℤ) ^ w * t := by
      rw [Fin.sum_univ_succ, ht, Finset.mul_sum]
      simp only [Fin.val_zero, pow_zero, mul_one, Fin.val_succ, pow_succ]
      congr 1
      exact Finset.sum_congr rfl fun k _ => by ring
    have h2 := abs_lt.1 (he 0)
    obtain ⟨m, hm⟩ := Int.eq_ofNat_of_zero_le (hpos 0)
    obtain ⟨N, hN⟩ := Int.eq_ofNat_of_zero_le ht0
    have h3 : ((e 0 + h) + (2 : ℤ) ^ w * t).toNat = m + 2 ^ w * N := by
      rw [hm, hN]; exact_mod_cast Int.toNat_natCast (m + 2 ^ w * N)
    have hmlt : m < 2 ^ w := by omega
    rw [h1, h3, Fin.sum_univ_succ, ← ih, hN, Int.toNat_natCast, digitSum]
    show ((((m + 2 ^ w * N) % 2 ^ w - h) + (h - (m + 2 ^ w * N) % 2 ^ w) + digitSum w h n ((m + 2 ^ w * N) / 2 ^ w) : ℕ) : ℤ) = _
    rw [Nat.add_mul_mod_self_left, Nat.mod_eq_of_lt hmlt, Nat.add_mul_div_left _ _ (by positivity),
      Nat.div_eq_of_lt hmlt, zero_add]
    have h4 : (((m - h) + (h - m) : ℕ) : ℤ) = |e 0| := by
      rcases abs_cases (e 0) with ⟨h5, h6⟩ | ⟨h5, h6⟩ <;> omega
    push_cast at h4 ⊢
    rw [h4]

/-! ## The row tests imply the hypotheses of the Krawczyk theorem -/

theorem rowsFrom_sound {α : Type*} {t : ℕ → α → Bool} (d : α) : ∀ (Y : List α) (i : ℕ), rowsFrom t i Y = true →
    ∀ k < Y.length, t (i + k) (Y.getD k d) = true
  | [], _, _, k, hk => absurd hk (by simp)
  | y :: Y, i, h, k, hk => by
    rw [rowsFrom, Bool.and_eq_true] at h
    cases k with
    | zero => exact h.1
    | succ k =>
      have := rowsFrom_sound d Y (i + 1) h.2 k (by simpa using hk)
      rw [show i + (k + 1) = i + 1 + k by omega]; exact this

theorem int_dot {n : ℕ} (a : List ℤ) (f : Fin n → ℤ) : Ops.int.dot a (List.ofFn f) = ∑ j : Fin n, a.getD j 0 * f j :=
  dot_ofFn' (o := Ops.int) rfl (fun _ _ => rfl) (fun _ _ => rfl) a f

theorem nat_dot {n : ℕ} (a : List ℕ) (f : Fin n → ℕ) : Ops.nat.dot a (List.ofFn f) = ∑ j : Fin n, a.getD j 0 * f j :=
  dot_ofFn' (o := Ops.nat) rfl (fun _ _ => rfl) (fun _ _ => rfl) a f

theorem getD_natAbs (y : List ℤ) (j : ℕ) : (y.map Int.natAbs).getD j 0 = (y.getD j 0).natAbs := by
  simp only [List.getD_eq_getElem?_getD, List.getElem?_map]
  cases y[j]? <;> rfl

/-- What a successful row test says about the enclosures `e j` of the equations. -/
theorem rowCheck_sound {Δ w D n : ℕ} {E : List Dual} (hE : E.length = n) {e : Fin n → Dual}
    (he : ∀ j, e j = E.getD j ⟨0, 0, 0, 0⟩) {a : Fin n → Fin n → ℤ}
    (hG : ∀ j, (e j).G = ∑ k : Fin n, a j k * (((2 ^ w : ℕ) : ℤ)) ^ k.val) (hL : ∀ j, ∑ k, |a j k| ≤ (e j).L)
    (hw : 1 ≤ w) {i : Fin n} {y : List ℤ}
    (h : rowCheck Δ w (Nat.pow 2 (w - 1)) D n (offset w (Nat.pow 2 (w - 1)) n) E i y = true) : ∃ κ : ℕ, κ < D ∧
      |∑ j : Fin n, y.getD j 0 * (e j).v| + κ * Δ ≤ D * Δ ∧
      ∑ k, |(if k = i then (D : ℤ) else 0) - ∑ j : Fin n, y.getD j 0 * a j k| + ∑ j : Fin n, |y.getD j 0| * (e j).r ≤ κ := by
  have hmap : ∀ {β : Type} (g : Dual → β), E.map g = List.ofFn fun j => g (e j) := fun g => by
    rw [map_eq_ofFn E hE ⟨0, 0, 0, 0⟩]; congr 1; funext j; rw [he]
  rw [rowCheck, rowTest, Bool.and_eq_true, Bool.and_eq_true, Nat.blt_eq, Nat.blt_eq, Nat.ble_eq] at h
  simp only [hmap, int_dot, nat_dot, getD_natAbs] at h
  obtain ⟨h1, h2, h3⟩ := h
  set H : ℕ := Nat.pow 2 (w - 1) with hH
  have hw2 : 2 ^ w = 2 * H := by
    obtain ⟨w', rfl⟩ : ∃ w', w = w' + 1 := ⟨w - 1, by omega⟩
    show 2 ^ (w' + 1) = 2 * 2 ^ (w' + 1 - 1); rw [Nat.add_sub_cancel, pow_succ]; ring
  set z : Fin n → ℤ := fun k => (if k = i then (D : ℤ) else 0) - ∑ j : Fin n, y.getD j 0 * a j k with hz
  have hzlt : ∀ k, |z k| < H := fun k => by
    have h4 : |z k| ≤ D + ∑ j : Fin n, |y.getD j 0| * (e j).L := by
      refine (abs_sub _ _).trans (add_le_add ?_ ((Finset.abs_sum_le_sum_abs _ _).trans
        (Finset.sum_le_sum fun j _ => ?_)))
      · split_ifs <;> simp
      · rw [abs_mul]
        exact mul_le_mul_of_nonneg_left ((Finset.single_le_sum (f := fun k => |a j k|) (fun k _ => abs_nonneg _)
          (Finset.mem_univ k)).trans (hL j)) (abs_nonneg _)
    have h5 : ((D + ∑ j : Fin n, (y.getD j 0).natAbs * (e j).L : ℕ) : ℤ) < H := by exact_mod_cast h1
    push_cast [Int.natCast_natAbs] at h5
    omega
  have hpack : Int.add (Int.sub (Int.ofNat (Nat.mul D (Nat.pow 2 (w * i)))) (∑ j : Fin n, y.getD j 0 * (e j).G))
      (Int.ofNat (offset w H n)) = ∑ k : Fin n, (z k + H) * ((2 : ℤ) ^ w) ^ k.val := by
    show ((D * 2 ^ (w * i) : ℕ) : ℤ) - ∑ j : Fin n, y.getD j 0 * (e j).G + (offset w H n : ℤ) = _
    have h6 : ∑ k : Fin n, (if k = i then (D : ℤ) else 0) * ((2 : ℤ) ^ w) ^ k.val = D * ((2 : ℤ) ^ w) ^ i.val := by
      simp
    have h7 : ∑ j : Fin n, y.getD j 0 * (e j).G = ∑ k : Fin n, (∑ j : Fin n, y.getD j 0 * a j k) * ((2 : ℤ) ^ w) ^ k.val := by
      simp only [hG, Finset.sum_mul, Finset.mul_sum]
      rw [Finset.sum_comm]
      exact Finset.sum_congr rfl fun k _ => Finset.sum_congr rfl fun j _ => by push_cast; ring
    rw [offset_eq, h7]
    push_cast
    rw [pow_mul, ← h6, ← Finset.sum_sub_distrib, ← Finset.sum_add_distrib]
    exact Finset.sum_congr rfl fun k _ => by rw [hz]; ring
  rw [hpack] at h2 h3
  refine ⟨_, h2, ?_, ?_⟩
  · have h8 := h3
    rw [← Int.ofNat_le] at h8
    simp only [Nat.add_eq, Nat.mul_eq] at h8 ⊢
    push_cast [Int.natCast_natAbs] at h8 ⊢
    exact h8
  · show _ ≤ ((digitSum w H n _ + ∑ j : Fin n, (y.getD j 0).natAbs * (e j).r : ℕ) : ℤ)
    push_cast [Int.natCast_natAbs]
    rw [digitSum_eq hw2 n z hzlt]

/-- **Existence of a zero.** If the row tests succeed for enclosures `E` of the functions `gs`, then these functions
have exactly one common zero in the box. -/
theorem exists_zero {n w Δ D : ℕ} {z : Fin n → ℝ} {gs : List ((Fin n → ℝ) → ℝ)} {E : List Dual}
    (hgs : List.Forall₂ (Encl z Δ (2 ^ w)) gs E) (hE : E.length = n) {Y : List (List ℤ)} (hY : Y.length = n)
    (hw : 1 ≤ w)
    (h : rowsFrom (rowCheck Δ w (Nat.pow 2 (w - 1)) D n (offset w (Nat.pow 2 (w - 1)) n) E) 0 Y = true) :
    ∃! x, x ∈ closedBall z (Δ : ℝ) ∧ ∀ g ∈ gs, g x = 0 := by
  have hlen := hgs.length_eq
  let g : Fin n → (Fin n → ℝ) → ℝ := fun j => gs.getD j ((Ops.ring _).ofInt 0)
  let e : Fin n → Dual := fun j => E.getD j ((Ops.dual Δ).ofInt 0)
  have hge : ∀ j, Encl z Δ (2 ^ w) (g j) (e j) := fun j => Encl.opsRel.getD hgs j
  choose hv a hG hL hS using hge
  have hL' : ∀ j, ∑ k, |a j k| ≤ ((e j).L : ℤ) := fun j => by exact_mod_cast hL j
  have hrow : ∀ i : Fin n, ∃ κ : ℕ, κ < D ∧ |∑ j : Fin n, (Y.getD i []).getD j 0 * (e j).v| + κ * Δ ≤ D * Δ ∧
      ∑ k, |(if k = i then (D : ℤ) else 0) - ∑ j : Fin n, (Y.getD i []).getD j 0 * a j k| +
        ∑ j : Fin n, |(Y.getD i []).getD j 0| * (e j).r ≤ κ := fun i => by
    have h1 := rowsFrom_sound [] Y 0 h i (by omega)
    rw [zero_add] at h1
    exact rowCheck_sound hE (fun j => rfl) hG hL' hw h1
  choose κ hκ1 hκ2 hκ3 using hrow
  set y : Fin n → Fin n → ℤ := fun i j => (Y.getD i []).getD j 0 with hy
  have hΔ : (0 : ℝ) ≤ Δ := Nat.cast_nonneg _
  have hD0 : (0 : ℝ) ≤ D := Nat.cast_nonneg _
  have key := krawczyk (fun x j => g j x) (Matrix.of fun i j => (y i j : ℝ) / D) z (δ := Δ) (κ := ((D : ℝ) - 1) / D)
    (fun i => (κ i : ℝ) / D) hΔ ?_ ?_ ?_ ?_ ?_
  · obtain ⟨x, ⟨hx, hFx⟩, huniq⟩ := key
    have hiff : ∀ x, (fun j => g j x) = 0 ↔ ∀ f ∈ gs, f x = 0 := fun x => by
      constructor
      · intro h1 f hf
        obtain ⟨j, hj, rfl⟩ := List.getElem_of_mem hf
        have h2 := congrFun h1 ⟨j, by omega⟩
        simp only [g] at h2
        rwa [List.getD_eq_getElem?_getD, List.getElem?_eq_getElem hj, Option.getD_some] at h2
      · intro h1
        funext j
        have hj : j.val < gs.length := by omega
        simp only [g]
        rw [List.getD_eq_getElem?_getD, List.getElem?_eq_getElem hj, Option.getD_some]
        exact h1 _ (List.getElem_mem hj)
    exact ⟨x, ⟨hx, (hiff x).1 hFx⟩, fun x' hx' => huniq x' ⟨hx'.1, (hiff x').2 hx'.2⟩⟩
  · rcases Nat.eq_zero_or_pos D with hD | hD
    · rw [hD]; simp
    · have : (1 : ℝ) ≤ D := by exact_mod_cast hD
      exact div_nonneg (by linarith) hD0
  · rcases Nat.eq_zero_or_pos D with hD | hD
    · rw [hD]; simp
    · have : (0 : ℝ) < D := by exact_mod_cast hD
      rw [div_lt_one this]; linarith
  · intro i
    have h1 : (κ i : ℝ) + 1 ≤ D := by exact_mod_cast hκ1 i
    exact div_le_div_of_nonneg_right (by linarith) hD0
  · intro x hx x' hx'
    choose σ h1 h2 h3 using fun j => hS j x hx x' hx'
    refine ⟨Matrix.of fun j k => σ j k, ?_, fun i => ?_⟩
    · funext j; exact h1 j
    · have hD : (0 : ℝ) < D := by
        have := hκ1 i; exact_mod_cast (by omega : 0 < D)
      have h4 : ∀ k, (1 - (Matrix.of fun i j => (y i j : ℝ) / D) * (Matrix.of fun j k => σ j k)) i k =
          ((((if k = i then (D : ℤ) else 0) - ∑ j, y i j * a j k : ℤ) : ℝ) - ∑ j, (y i j : ℝ) * (σ j k - a j k)) / D := by
        intro k
        rw [Matrix.sub_apply, Matrix.mul_apply, Matrix.one_apply]
        simp only [Matrix.of_apply, mul_sub, Finset.sum_sub_distrib]
        push_cast
        have h5 : ∑ j, (y i j : ℝ) / D * σ j k = (∑ j, (y i j : ℝ) * σ j k) / D := by
          rw [Finset.sum_div]; exact Finset.sum_congr rfl fun j _ => by ring
        rw [h5]
        by_cases hik : i = k
        · subst hik; simp only [ite_true]; field_simp; ring
        · simp only [hik, Ne.symm hik, ite_false]; field_simp; ring
      calc ∑ k, |(1 - (Matrix.of fun i j => (y i j : ℝ) / D) * (Matrix.of fun j k => σ j k)) i k|
          = (∑ k, |(((if k = i then (D : ℤ) else 0) - ∑ j, y i j * a j k : ℤ) : ℝ) -
              ∑ j, (y i j : ℝ) * (σ j k - a j k)|) / D := by
            rw [Finset.sum_div]
            exact Finset.sum_congr rfl fun k _ => by rw [h4, abs_div, abs_of_pos hD]
        _ ≤ (∑ k, (|(((if k = i then (D : ℤ) else 0) - ∑ j, y i j * a j k : ℤ) : ℝ)| +
              ∑ j, |(y i j : ℝ)| * |σ j k - a j k|)) / D := by
            refine div_le_div_of_nonneg_right (Finset.sum_le_sum fun k _ => ?_) hD0
            refine (abs_sub _ _).trans (add_le_add le_rfl ((Finset.abs_sum_le_sum_abs _ _).trans ?_))
            exact Finset.sum_le_sum fun j _ => by rw [abs_mul]
        _ ≤ (κ i : ℝ) / D := by
            refine div_le_div_of_nonneg_right ?_ hD0
            rw [Finset.sum_add_distrib, Finset.sum_comm]
            have h6 : ∑ j, ∑ k, |(y i j : ℝ)| * |σ j k - a j k| ≤ ∑ j, |(y i j : ℝ)| * (e j).r :=
              Finset.sum_le_sum fun j _ => by
                rw [← Finset.mul_sum]; exact mul_le_mul_of_nonneg_left (h3 j) (abs_nonneg _)
            have h7 : ∑ k, |(((if k = i then (D : ℤ) else 0) - ∑ j, y i j * a j k : ℤ) : ℝ)| +
                ∑ j, |(y i j : ℝ)| * (e j).r ≤ κ i := by exact_mod_cast hκ3 i
            linarith
  · intro i
    have hD : (0 : ℝ) < D := by
      have := hκ1 i; exact_mod_cast (by omega : 0 < D)
    have h1 : (Matrix.mulVec (Matrix.of fun i j => (y i j : ℝ) / D) (fun j => g j z)) i =
        ((∑ j, y i j * (e j).v : ℤ) : ℝ) / D := by
      show ∑ j, (y i j : ℝ) / D * g j z = _
      push_cast
      rw [Finset.sum_div]
      exact Finset.sum_congr rfl fun j _ => by rw [hv]; ring
    have h2 : |((∑ j, y i j * (e j).v : ℤ) : ℝ)| + κ i * Δ ≤ D * Δ := by exact_mod_cast hκ2 i
    rw [h1, abs_div, abs_of_pos hD, div_mul_eq_mul_div, ← add_div, div_le_iff₀ hD]
    linarith

/-! ## Certificates -/

theorem lowerRows_map {α β : Type*} (f : α → β) : ∀ (A : List (List α)) (i : ℕ),
    lowerRows i (A.map fun a => a.map f) = lowerRows i A
  | [], _ => rfl
  | a :: A, i => by rw [List.map_cons, lowerRows, lowerRows, lowerRows_map f A, List.length_map]

theorem forall₂_right {α β : Type*} {R : α → β → Prop} : ∀ {l : List α} {m : List β}, List.Forall₂ R l m →
    ∀ b ∈ m, ∃ a ∈ l, R a b
  | _, _, .nil, _, hb => absurd hb (by simp)
  | _, _, .cons h h', b, hb => by
    rcases List.mem_cons.1 hb with rfl | hb
    · exact ⟨_, by simp, h⟩
    · obtain ⟨a, ha, hr⟩ := forall₂_right h' b hb
      exact ⟨a, by simp [ha], hr⟩

theorem forall₂_left {α β : Type*} {R : α → β → Prop} : ∀ {l : List α} {m : List β}, List.Forall₂ R l m →
    ∀ a ∈ l, ∃ b ∈ m, R a b
  | _, _, .nil, _, ha => absurd ha (by simp)
  | _, _, .cons h h', a, ha => by
    rcases List.mem_cons.1 ha with rfl | ha
    · exact ⟨_, by simp, h⟩
    · obtain ⟨b, hb, hr⟩ := forall₂_left h' a ha
      exact ⟨b, by simp [hb], hr⟩

/-- Removing the enclosures of functions that vanish identically. -/
theorem filter_rel {α β : Type*} {R : α → β → Prop} (t : β → Bool) : ∀ {l : List α} {m : List β}, List.Forall₂ R l m →
    ∃ l', List.Forall₂ R l' (m.filter t) ∧ (∀ a ∈ l', a ∈ l) ∧
      ∀ P : α → Prop, (∀ a ∈ l', P a) → (∀ a b, R a b → t b = false → P a) → ∀ a ∈ l, P a
  | _, _, .nil => ⟨[], .nil, by simp, by simp⟩
  | a :: l, b :: m, .cons h h' => by
    obtain ⟨l', h1, h3, h2⟩ := filter_rel t h'
    cases ht : t b with
    | true =>
      refine ⟨a :: l', by rw [List.filter_cons_of_pos ht]; exact .cons h h1, fun x hx => ?_, fun P hP hf x hx => ?_⟩
      · rcases List.mem_cons.1 hx with rfl | hx
        · simp
        · simp [h3 x hx]
      · rcases List.mem_cons.1 hx with rfl | hx
        · exact hP _ (by simp)
        · exact h2 P (fun y hy => hP y (by simp [hy])) hf x hx
    | false =>
      refine ⟨l', by rw [List.filter_cons_of_neg (by simp [ht])]; exact h1, fun x hx => by simp [h3 x hx],
        fun P hP hf x hx => ?_⟩
      rcases List.mem_cons.1 hx with rfl | hx
      · exact hf _ _ h ht
      · exact h2 P hP hf x hx

namespace Entry
variable {n : ℕ}

/-- The entry as a function of the unknowns. -/
def val (x : Fin n → ℝ) : Entry → ℝ
  | .fix c => c
  | .var k => if h : k < n then x ⟨k, h⟩ else 0

theorem encl {z : List ℤ} {Δ W : ℕ} {e : Entry} (he : e.ok n = true) :
    Encl (fun k : Fin n => ((z.getD k 0 : ℤ) : ℝ)) Δ W (fun x => e.val x) (e.dual W z) := by
  cases e with
  | fix c => exact Encl.const c
  | var k =>
    have hk : k < n := by rw [Entry.ok, Nat.blt_eq] at he; exact he
    have h1 : (fun x : Fin n → ℝ => (Entry.var k).val x) = fun x => x ⟨k, hk⟩ := by
      funext x; rw [Entry.val, dite_eq_left hk]
    rw [h1]
    exact Encl.coord ⟨k, hk⟩ _ rfl

theorem val_of_isFixedZero {e : Entry} (he : e.isFixedZero = true) (x : Fin n → ℝ) : e.val x = 0 := by
  cases e with
  | fix c =>
    rw [Entry.isFixedZero, Nat.beq_eq, Int.natAbs_eq_zero] at he
    rw [he, Entry.val, Int.cast_zero]
  | var k => exact absurd he (by simp [Entry.isFixedZero])

theorem val_near {z : List ℤ} (hz : z.length = n) {Δ : ℕ} (e : Entry) {x : Fin n → ℝ}
    (hx : x ∈ closedBall (fun k : Fin n => ((z.getD k 0 : ℤ) : ℝ)) (Δ : ℝ)) : |e.val x - e.centre z| ≤ Δ := by
  have hΔ : (0 : ℝ) ≤ Δ := Nat.cast_nonneg _
  cases e with
  | fix c => rw [Entry.val, Entry.centre, sub_self, abs_zero]; exact hΔ
  | var k =>
    rw [Entry.val, Entry.centre]
    split_ifs with hk
    · rw [← Real.dist_eq]
      exact (dist_le_pi_dist x (fun k : Fin n => ((z.getD k 0 : ℤ) : ℝ)) ⟨k, hk⟩).trans hx
    · rw [List.getD_eq_getElem?_getD, List.getElem?_eq_none (by omega), Option.getD_none, Int.cast_zero, sub_self,
        abs_zero]
      exact hΔ

end Entry

namespace KrawczykCert
variable {s p q : ℕ} (c : KrawczykCert s p q)

/-- The centre of the box of unknowns. -/
def centrePt : Fin c.n → ℝ := fun k => ((c.z.getD k 0 : ℤ) : ℝ)

/-- The rows of `2^P A` for given values of the unknowns. -/
def rowsA (x : Fin c.n → ℝ) : List (List ℝ) := c.A.map fun a => a.map fun e => e.val x
/-- The weights `2^P b` for given values of the unknowns. -/
def rowB (x : Fin c.n → ℝ) : List ℝ := c.b.map fun e => e.val x

/-- The matrix of the method with given values of the unknowns. -/
noncomputable def matA (x : Fin c.n → ℝ) : Fin s → Fin s → ℝ := downA s ((2 : ℝ) ^ c.P) (c.rowsA x)
/-- The weights of the method with given values of the unknowns. -/
noncomputable def vecB (x : Fin c.n → ℝ) : Fin s → ℝ := downB s ((2 : ℝ) ^ c.P) (c.rowB x)

/-- The numerical value of `aᵢⱼ` in the certificate. -/
def centreA (i j : Fin s) : ℚ := (((c.A.getD i []).getD j (.fix 0)).centre c.z : ℚ) / 2 ^ c.P
/-- The numerical value of `bᵢ` in the certificate. -/
def centreB (i : Fin s) : ℚ := ((c.b.getD i (.fix 0)).centre c.z : ℚ) / 2 ^ c.P
/-- The radius of the box. -/
def radius : ℚ := c.Δ / 2 ^ c.P

/-- The residuals of all equations, as functions of the unknowns. -/
noncomputable def residuals (B : List Aff) (x : Fin c.n → ℝ) : List ℝ :=
  (Ops.ring ℝ).system c.flags s c.P q B (c.rowsA x) (c.rowB x)

theorem toMat_rowsA (x : Fin c.n → ℝ) (i j : Fin s) :
    toMat s (c.rowsA x) i j = ((c.A.getD i []).getD j (.fix 0)).val x := by
  simp only [toMat, rowsA, List.getD_eq_getElem?_getD, List.getElem?_map]
  cases c.A[i.val]? with
  | none => simp [Entry.val]
  | some a =>
    simp only [Option.map_some, Option.getD_some, List.getElem?_map]
    cases a[j.val]? <;> simp [Entry.val]

theorem toVec_rowB (x : Fin c.n → ℝ) (i : Fin s) : toVec s (c.rowB x) i = (c.b.getD i (.fix 0)).val x := by
  simp only [toVec, rowB, List.getD_eq_getElem?_getD, List.getElem?_map]
  cases c.b[i.val]? <;> simp [Entry.val]

/-- The conditions on the shape of the certificate. -/
structure Shape : Prop where
  len : c.A.length = s
  s3 : 3 ≤ s
  q3 : 3 ≤ q
  low : lowerRows 0 c.A = true
  okA : ∀ a ∈ c.A, ∀ e ∈ a, e.ok c.n = true
  okB : ∀ e ∈ c.b, e.ok c.n = true
  c2 : c.flags.c2 = true → (c.b.getD 1 (.fix 0)).isFixedZero = true
  col2 : c.flags.col2 = true → (c.b.getD 2 (.fix 0)).isFixedZero = true ∧
    ∀ a ∈ c.A.drop 3, (a.getD 1 (.fix 0)).isFixedZero = true

variable {c}

theorem shape_of_check (h : c.checkShape = true) : c.Shape := by
  unfold checkShape at h
  simp only [Bool.and_eq_true, Bool.or_eq_true, Bool.not_eq_true', Nat.beq_eq, Nat.ble_eq, Table.allB_iff] at h
  obtain ⟨h1, h2, h3, h4, h5, h6, h7, h8⟩ := h
  exact ⟨h1, h2, h3, h4, h5, h6, fun hf => h7.resolve_left (by simp [hf]), fun hf => h8.resolve_left (by simp [hf])⟩

theorem relA (hs : c.Shape) : List.Forall₂ (List.Forall₂ (Encl c.centrePt c.Δ (2 ^ c.w)))
    (c.A.map fun a => a.map fun (e : Entry) (x : Fin c.n → ℝ) => e.val x) c.dualA :=
  forall₂_map fun a ha => forall₂_map fun e he => Entry.encl (hs.okA a ha e he)

theorem relB (hs : c.Shape) : List.Forall₂ (Encl c.centrePt c.Δ (2 ^ c.w))
    (c.b.map fun (e : Entry) (x : Fin c.n → ℝ) => e.val x) c.dualB :=
  forall₂_map fun e he => Entry.encl (hs.okB e he)

theorem evalA (x : Fin c.n → ℝ) : List.Forall₂ (List.Forall₂ fun (g : (Fin c.n → ℝ) → ℝ) r => g x = r)
    (c.A.map fun a => a.map fun (e : Entry) (x : Fin c.n → ℝ) => e.val x) (c.rowsA x) :=
  forall₂_map fun _ _ => forall₂_map fun _ _ => rfl

theorem evalB (x : Fin c.n → ℝ) : List.Forall₂ (fun (g : (Fin c.n → ℝ) → ℝ) r => g x = r)
    (c.b.map fun (e : Entry) (x : Fin c.n → ℝ) => e.val x) (c.rowB x) := forall₂_map fun _ _ => rfl

/-- **The certified zero.** If the test succeeds then the polynomial system has exactly one zero in the box. -/
theorem existsUnique_zero (h : c.check = true) : ∃ B, basisAff p q c.basis = some B ∧
    (∀ a ∈ B, affOk q (denom a) a = true) ∧
    ∃! x, x ∈ closedBall c.centrePt (c.Δ : ℝ) ∧ ∀ r ∈ c.residuals B x, r = 0 := by
  rw [check, Bool.and_eq_true, Bool.and_eq_true, Bool.and_eq_true] at h
  obtain ⟨h1, -, -, h2⟩ := h
  have hs := shape_of_check h1
  split at h2
  · exact absurd h2 (by simp)
  · rename_i B hB
    rw [Bool.and_eq_true, Table.allB_iff, checkRows, Bool.and_eq_true, Bool.and_eq_true, Bool.and_eq_true, Nat.beq_eq,
      Nat.beq_eq, Nat.ble_eq] at h2
    obtain ⟨h3, h4, h5, h6, h7⟩ := h2
    refine ⟨B, hB, h3, ?_⟩
    have hsys := Encl.opsRel.system (relA hs) (relB hs) c.flags s c.P q B
    obtain ⟨gs, h8, h10, h9⟩ := filter_rel (fun d => !d.isZero) hsys
    obtain ⟨x, ⟨hx, hx0⟩, huniq⟩ := exists_zero h8 h4 h5 h6 h7
    have hev := fun x => (evalRel x).system (evalA (c := c) x) (evalB x) c.flags s c.P q B
    refine ⟨x, ⟨hx, fun r hr => ?_⟩, fun y hy => huniq y ⟨hy.1, fun g hg => ?_⟩⟩
    · obtain ⟨g, hg, rfl⟩ := forall₂_right (hev x) r hr
      refine h9 (fun g => g x = 0) hx0 (fun g d hgd hd => hgd.eq_zero ?_ hx) g hg
      simpa using hd
    · obtain ⟨r, hr, hgr⟩ := forall₂_left (hev y) g (h10 g hg)
      rw [hgr]; exact hy.2 r hr

/-- A zero of the system is a method of the required orders. -/
theorem orders_of_zero (hs : c.Shape) (hred : checkReduction c.flags p q c.basis = true) {B : List Aff}
    (hB : basisAff p q c.basis = some B) (hok : ∀ a ∈ B, affOk q (denom a) a = true) {x : Fin c.n → ℝ}
    (hx : ∀ r ∈ c.residuals B x, r = 0) :
    Simplifies c.flags (c.matA x) (c.vecB x) ∧ HasOrder (c.matA x) (c.vecB x) p ∧
      HasEnergyOrder (c.matA x) (c.vecB x) q := by
  have h1 := system_sound (s := s) (A := c.rowsA x) (b := c.rowB x) (f := c.flags) (P := c.P) (d := q) (B := B)
    (by rw [rowsA, List.length_map]; exact hs.len) (by rw [rowsA, lowerRows_map]; exact hs.low)
    (fun hf i hi => by rw [toVec_rowB, hi]; exact Entry.val_of_isFixedZero (hs.c2 hf) x)
    (fun hf => ⟨fun i j hi hj => ?_, fun i hi => by
      rw [toVec_rowB, hi]; exact Entry.val_of_isFixedZero (hs.col2 hf).1 x⟩) hok hx
  · exact ⟨h1.1, reduction_sound hred hB hs.s3 h1.1 h1.2⟩
  · rw [toMat_rowsA, hj]
    refine Entry.val_of_isFixedZero ((hs.col2 hf).2 _ (List.mem_of_getElem? (i := i.val - 3) ?_)) x
    have hi2 : i.val < c.A.length := by rw [hs.len]; exact i.2
    rw [List.getElem?_drop, show 3 + (i.val - 3) = i.val by omega, List.getD_eq_getElem?_getD,
      List.getElem?_eq_getElem hi2]
    rfl

/-- An affine function of the elementary weights that is enclosed away from zero. -/
theorem aval_ne_zero (hs : c.Shape) {d : ℕ} {a : Aff} (hok : affOk d (denom a) a = true)
    (h : Dual.isNonzero c.Δ ((Ops.dual c.Δ).resAff c.P d (denom a) c.dualA c.dualB a) = true) {x : Fin c.n → ℝ}
    (hx : x ∈ closedBall c.centrePt (c.Δ : ℝ)) :
    aval (fun i => Phi (c.matA x) (c.vecB x) (Table.tree i)) a ≠ 0 := by
  have h1 := (Encl.opsRel.resAff (relA hs) (relB hs) c.P d (denom a) a).ne_zero h hx
  rw [(evalRel x).resAff (evalA (c := c) x) (evalB x) c.P d (denom a) a,
    resAff_eq (s := s) (by rw [rowsA, List.length_map]; exact hs.len) c.P d (denom a) a (affOk_iff.1 hok).2] at h1
  exact right_ne_zero_of_mul h1

theorem near (x : Fin c.n → ℝ) (hx : x ∈ closedBall c.centrePt (c.Δ : ℝ)) :
    (∀ i j, |c.matA x i j - c.centreA i j| ≤ c.radius) ∧ ∀ i, |c.vecB x i - c.centreB i| ≤ c.radius := by
  have hω : (0 : ℝ) < 2 ^ c.P := by positivity
  have h1 : ∀ e : Entry, |e.val x / 2 ^ c.P - ((e.centre c.z : ℚ) / 2 ^ c.P : ℚ)| ≤ (c.radius : ℝ) := fun e => by
    rw [radius]
    push_cast
    rw [← sub_div, abs_div, abs_of_pos hω]
    exact div_le_div_of_nonneg_right (Entry.val_near rfl e hx) hω.le
  exact ⟨fun i j => by rw [matA, downA, toMat_rowsA]; exact h1 _, fun i => by rw [vecB, downB, toVec_rowB]; exact h1 _⟩

/-- **Soundness of certificates.** If the Lean kernel accepts the test, then there is an explicit Runge-Kutta method
with exact real coefficients, near the numerical ones, of classical order `p` and energy-preserving order `q`. -/
theorem sound (c : KrawczykCert s p q) (hred : checkReduction c.flags p q c.basis = true) (h : c.check = true) :
    ∃ (A : Fin s → Fin s → ℝ) (b : Fin s → ℝ), (∀ i j, |A i j - c.centreA i j| ≤ c.radius) ∧
      (∀ i, |b i - c.centreB i| ≤ c.radius) ∧ Explicit A ∧ Simplifies c.flags A b ∧
      HasOrder A b p ∧ HasEnergyOrder A b q ∧
      (c.failCl.isSome = true → ¬ HasOrder A b (p + 1)) ∧
      (c.failPep.isSome = true → ¬ HasEnergyOrder A b (q + 1)) := by
  obtain ⟨B, hB, hok, x, ⟨hx, hx0⟩, -⟩ := existsUnique_zero h
  rw [check, Bool.and_eq_true, Bool.and_eq_true, Bool.and_eq_true] at h
  obtain ⟨h1, h2, h3, -⟩ := h
  have hs := shape_of_check h1
  obtain ⟨hf, hp, hq⟩ := orders_of_zero hs hred hB hok hx0
  refine ⟨c.matA x, c.vecB x, (near x hx).1, (near x hx).2, hf.expl, hf, hp, hq, fun hi H => ?_, fun hi H => ?_⟩
  · obtain ⟨i, hi⟩ := Option.isSome_iff_exists.1 hi
    rw [checkFailCl, hi] at h2
    simp only [Bool.and_eq_true, Nat.blt_eq, Nat.beq_eq] at h2
    obtain ⟨hi200, ho, hok', hne⟩ := h2
    have h4 := aval_ne_zero hs hok' hne hx
    obtain ⟨h5, h6, -⟩ := Table.tables_scalars hi200
    rw [clAff_sound, H _ (by rw [h5, ho]), h6] at h4
    exact h4 (sub_self _)
  · obtain ⟨k, hk⟩ := Option.isSome_iff_exists.1 hi
    rw [checkFailPep, hk] at h3
    simp only [Bool.and_eq_true, Nat.blt_eq, Nat.ble_eq] at h3
    obtain ⟨hq8, hk', hp1, hn, h3⟩ := h3
    split at h3
    · exact absurd h3 (by simp)
    · rename_i V hV
      split at h3
      · exact absurd h3 (by simp)
      · rename_i a ha
        rw [Bool.and_eq_true] at h3
        have h4 := aval_ne_zero hs h3.1 h3.2 hx
        have hrow : (Table.ann (q + 1)).getD k [] ∈ Table.ann (q + 1) := by
          rw [List.getD_eq_getElem?_getD, List.getElem?_eq_getElem hk', Option.getD_some]; exact List.getElem_mem hk'
        have h5 := ((hasEnergyOrder_iff_table hq8).1 H).2 (q + 1) (by have := hs.q3; omega) le_rfl _ hrow
        rw [rowAff_sound (tabV_sound hp1 hp _ hn V hV).2 _ a ha] at h4
        exact h4 h5

end KrawczykCert

end PepRK

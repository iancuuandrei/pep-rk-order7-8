import PepRK.Reduction
import PepRK.Arith

/-!
# Correctness of the evaluator

* `weight_eq`: over a commutative ring the evaluator `Ops.weight` computes Butcher's elementary weights;
* `OpsRel`: transfer of results between different arithmetics;
* `Phi_smul`: elementary weights are homogeneous;
* `system_sound`: if the homogeneous system `Ops.system` vanishes for a scaled tableau, then the tableau satisfies the
  simplifying assumptions and the basis equations.
-/

namespace PepRK
open RTree

/-- The operations of a commutative ring. -/
def Ops.ring (R : Type*) [CommRing R] : Ops R := ⟨(· + ·), (· * ·), fun z => (z : R)⟩

/-! ## Lists and functions on `Fin n` -/

/-- The matrix given by a list of rows; missing entries are zero. -/
def toMat {R : Type*} [Zero R] (s : ℕ) (A : List (List R)) : Fin s → Fin s → R := fun i j => (A.getD i []).getD j 0

/-- The vector given by a list. -/
def toVec {R : Type*} [Zero R] (s : ℕ) (b : List R) : Fin s → R := fun i => b.getD i 0

theorem getD_ofFn {α : Type*} {n : ℕ} (f : Fin n → α) (i : Fin n) (d : α) : (List.ofFn f).getD i d = f i := by
  simp [List.getD_eq_getElem?_getD]

theorem map_eq_ofFn {α β : Type*} {n : ℕ} (l : List α) (hl : l.length = n) (d : α) (g : α → β) :
    l.map g = List.ofFn fun i : Fin n => g (l.getD i d) := by
  subst hl
  refine List.ext_getElem (by simp) fun i h1 h2 => ?_
  have h3 : i < l.length := by simpa using h1
  rw [List.getElem_map, List.getElem_ofFn, List.getD_eq_getElem?_getD, List.getElem?_eq_getElem h3, Option.getD_some]

/-- The dot product of the evaluator, for any operations that agree with those of a semiring. -/
theorem dot_ofFn' {R : Type*} [CommSemiring R] {o : Ops R} (h0 : o.ofInt 0 = 0) (ha : ∀ x y, o.add x y = x + y)
    (hm : ∀ x y, o.mul x y = x * y) : ∀ {n : ℕ} (a : List R) (f : Fin n → R),
    o.dot a (List.ofFn f) = ∑ j : Fin n, a.getD j 0 * f j
  | 0, a, f => by cases a <;> simp [Ops.dot, h0]
  | n + 1, [], f => by simp [Ops.dot, h0]
  | n + 1, a :: as, f => by
    rw [List.ofFn_succ, Ops.dot, dot_ofFn' h0 ha hm as, Fin.sum_univ_succ, ha, hm]; simp

theorem had_ofFn' {R : Type*} [CommSemiring R] {o : Ops R} (hm : ∀ x y, o.mul x y = x * y) : ∀ {n : ℕ}
    (f g : Fin n → R), o.had (List.ofFn f) (List.ofFn g) = List.ofFn fun i => f i * g i
  | 0, f, g => by simp [Ops.had]
  | n + 1, f, g => by
    rw [List.ofFn_succ, List.ofFn_succ, List.ofFn_succ, Ops.had, had_ofFn' hm, hm]

/-! ## Meaning over a commutative ring -/

section Semantics
variable {R : Type*} [CommRing R] {s : ℕ}

theorem ring_zero : (Ops.ring R).ofInt 0 = 0 := by simp [Ops.ring]
theorem ring_one : (Ops.ring R).ofInt 1 = 1 := by simp [Ops.ring]
theorem ring_ofInt (z : ℤ) : (Ops.ring R).ofInt z = z := rfl
theorem ring_add (x y : R) : (Ops.ring R).add x y = x + y := rfl
theorem ring_mul (x y : R) : (Ops.ring R).mul x y = x * y := rfl

theorem dot_ofFn {n : ℕ} (a : List R) (f : Fin n → R) :
    (Ops.ring R).dot a (List.ofFn f) = ∑ j : Fin n, a.getD j 0 * f j := dot_ofFn' ring_zero ring_add ring_mul a f

theorem had_ofFn {n : ℕ} (f g : Fin n → R) :
    (Ops.ring R).had (List.ofFn f) (List.ofFn g) = List.ofFn fun i => f i * g i := had_ofFn' ring_mul f g

theorem mulVec_ofFn {A : List (List R)} (hA : A.length = s) (f : Fin s → R) :
    (Ops.ring R).mulVec A (List.ofFn f) = List.ofFn fun i => ∑ j, toMat s A i j * f j := by
  rw [Ops.mulVec, map_eq_ofFn A hA []]
  congr 1; funext i; rw [dot_ofFn]; rfl

theorem ones_eq {A : List (List R)} (hA : A.length = s) : (Ops.ring R).ones A = List.ofFn fun _ : Fin s => 1 := by
  rw [Ops.ones, map_eq_ofFn A hA [], ring_one]

mutual
/-- The evaluator computes stage values. -/
theorem lstage_eq {A : List (List R)} (hA : A.length = s) : ∀ t : RTree,
    (Ops.ring R).lstage A t = List.ofFn (stage (toMat s A) t)
  | .node cs => by rw [Ops.lstage, lstageL_eq hA cs]; rfl
theorem lstageL_eq {A : List (List R)} (hA : A.length = s) : ∀ cs : List RTree,
    (Ops.ring R).lstageL A cs = List.ofFn (stageL (toMat s A) cs)
  | [] => by
    rw [Ops.lstageL, ones_eq hA]
    congr 1
  | [c] => by
    rw [Ops.lstageL, lstage_eq hA c, mulVec_ofFn hA]
    congr 1; funext i; rw [stageL_cons, stageL_nil, mul_one]
  | c :: c' :: cs => by
    rw [Ops.lstageL, lstage_eq hA c, mulVec_ofFn hA, lstageL_eq hA (c' :: cs), had_ofFn]
    congr 1
end

/-- The evaluator computes Butcher's elementary weights. -/
theorem weight_eq {A : List (List R)} (hA : A.length = s) (b : List R) (t : RTree) :
    (Ops.ring R).weight A b t = Phi (toMat s A) (toVec s b) t := by
  rw [Ops.weight, lstage_eq hA, dot_ofFn]; rfl

end Semantics

theorem lowerRows_length {α : Type*} : ∀ (A : List (List α)) (i k : ℕ), lowerRows i A = true →
    (A.getD k []).length ≤ i + k
  | [], i, k, _ => by simp
  | a :: A, i, 0, h => by
    rw [lowerRows, Bool.and_eq_true] at h
    simpa using Nat.le_of_ble_eq_true h.1
  | a :: A, i, k + 1, h => by
    rw [lowerRows, Bool.and_eq_true] at h
    have := lowerRows_length A (i + 1) k h.2
    simp only [List.getD_cons_succ]; omega

theorem toMat_lower {R : Type*} [Zero R] {s : ℕ} {A : List (List R)} (h : lowerRows 0 A = true) (i j : Fin s)
    (hij : i ≤ j) : toMat s A i j = 0 := by
  have h1 := lowerRows_length A 0 i h
  rw [toMat, List.getD_eq_getElem?_getD, List.getElem?_eq_none (by have := Fin.le_def.1 hij; omega), Option.getD_none]

/-! ## Transfer between arithmetics -/

theorem forall₂_append {α β : Type*} {R : α → β → Prop} : ∀ {l₁ : List α} {l₂ : List β} {m₁ m₂},
    List.Forall₂ R l₁ l₂ → List.Forall₂ R m₁ m₂ → List.Forall₂ R (l₁ ++ m₁) (l₂ ++ m₂)
  | _, _, _, _, .nil, h => h
  | _, _, _, _, .cons h h', h'' => .cons h (forall₂_append h' h'')

theorem forall₂_map {α β γ : Type*} {R : α → β → Prop} {f : γ → α} {g : γ → β} : ∀ {l : List γ},
    (∀ x ∈ l, R (f x) (g x)) → List.Forall₂ R (l.map f) (l.map g)
  | [], _ => .nil
  | x :: _, h => .cons (h x (by simp)) (forall₂_map fun y hy => h y (by simp [hy]))

/-- `Rel` is compatible with the operations. -/
structure OpsRel {R₁ R₂ : Type*} (o₁ : Ops R₁) (o₂ : Ops R₂) (Rel : R₁ → R₂ → Prop) : Prop where
  add : ∀ {a a' b b'}, Rel a a' → Rel b b' → Rel (o₁.add a b) (o₂.add a' b')
  mul : ∀ {a a' b b'}, Rel a a' → Rel b b' → Rel (o₁.mul a b) (o₂.mul a' b')
  ofInt : ∀ z, Rel (o₁.ofInt z) (o₂.ofInt z)

namespace OpsRel
variable {R₁ R₂ : Type*} {o₁ : Ops R₁} {o₂ : Ops R₂} {Rel : R₁ → R₂ → Prop} (h : OpsRel o₁ o₂ Rel)
include h

theorem dot : ∀ {a a' x x'}, List.Forall₂ Rel a a' → List.Forall₂ Rel x x' → Rel (o₁.dot a x) (o₂.dot a' x')
  | _, _, _, _, .nil, _ => by rw [Ops.dot, Ops.dot]; exact h.ofInt 0; all_goals simp
  | _, _, _, _, .cons _ _, .nil => by rw [Ops.dot, Ops.dot]; exact h.ofInt 0; all_goals simp
  | _, _, _, _, .cons ha has, .cons hx hxs => by rw [Ops.dot, Ops.dot]; exact h.add (h.mul ha hx) (dot has hxs)

theorem mulVec {A A'} {x x'} (hA : List.Forall₂ (List.Forall₂ Rel) A A') (hx : List.Forall₂ Rel x x') :
    List.Forall₂ Rel (o₁.mulVec A x) (o₂.mulVec A' x') := by
  induction hA with
  | nil => exact .nil
  | cons ha _ ih => exact .cons (h.dot ha hx) ih

theorem had : ∀ {a a' x x'}, List.Forall₂ Rel a a' → List.Forall₂ Rel x x' →
    List.Forall₂ Rel (o₁.had a x) (o₂.had a' x')
  | _, _, _, _, .nil, _ => by rw [Ops.had, Ops.had]; exact .nil; all_goals simp
  | _, _, _, _, .cons _ _, .nil => by rw [Ops.had, Ops.had]; exact .nil; all_goals simp
  | _, _, _, _, .cons ha has, .cons hx hxs => by rw [Ops.had, Ops.had]; exact .cons (h.mul ha hx) (had has hxs)

theorem ones {A A'} (hA : List.Forall₂ (List.Forall₂ Rel) A A') : List.Forall₂ Rel (o₁.ones A) (o₂.ones A') := by
  induction hA with
  | nil => exact .nil
  | cons _ _ ih => exact .cons (h.ofInt 1) ih

set_option linter.unusedSectionVars false in
mutual
theorem lstage {A A'} (hA : List.Forall₂ (List.Forall₂ Rel) A A') : ∀ t : RTree,
    List.Forall₂ Rel (o₁.lstage A t) (o₂.lstage A' t)
  | .node cs => by rw [Ops.lstage, Ops.lstage]; exact lstageL hA cs
theorem lstageL {A A'} (hA : List.Forall₂ (List.Forall₂ Rel) A A') : ∀ cs : List RTree,
    List.Forall₂ Rel (o₁.lstageL A cs) (o₂.lstageL A' cs)
  | [] => by rw [Ops.lstageL, Ops.lstageL]; exact h.ones hA
  | [c] => by rw [Ops.lstageL, Ops.lstageL]; exact h.mulVec hA (lstage hA c)
  | c :: c' :: cs => by
    rw [Ops.lstageL, Ops.lstageL]; exact h.had (h.mulVec hA (lstage hA c)) (lstageL hA (c' :: cs))
end

theorem weight {A A'} {b b'} (hA : List.Forall₂ (List.Forall₂ Rel) A A') (hb : List.Forall₂ Rel b b') (t : RTree) :
    Rel (o₁.weight A b t) (o₂.weight A' b' t) := h.dot hb (h.lstage hA t)

theorem getD {l l'} (hl : List.Forall₂ Rel l l') (i : ℕ) : Rel (l.getD i (o₁.ofInt 0)) (l'.getD i (o₂.ofInt 0)) := by
  induction hl generalizing i with
  | nil => exact h.ofInt 0
  | cons ha _ ih => cases i with
    | zero => exact ha
    | succ i => exact ih i

omit h in
theorem getRow {A A'} (hA : List.Forall₂ (List.Forall₂ Rel) A A') (i : ℕ) :
    List.Forall₂ Rel (A.getD i []) (A'.getD i []) := by
  induction hA generalizing i with
  | nil => exact .nil
  | cons ha _ ih => cases i with
    | zero => exact ha
    | succ i => exact ih i

theorem column {A A'} (hA : List.Forall₂ (List.Forall₂ Rel) A A') (j : ℕ) :
    List.Forall₂ Rel (A.map fun a => a.getD j (o₁.ofInt 0)) (A'.map fun a => a.getD j (o₂.ofInt 0)) := by
  induction hA with
  | nil => exact .nil
  | cons ha _ ih => exact .cons (h.getD ha j) ih

theorem abscs {A A'} (hA : List.Forall₂ (List.Forall₂ Rel) A A') : List.Forall₂ Rel (o₁.abscs A) (o₂.abscs A') :=
  h.mulVec hA (h.ones hA)

variable {A A'} {b b'} (hA : List.Forall₂ (List.Forall₂ Rel) A A') (hb : List.Forall₂ Rel b b')
include hA

theorem resC2 (P d i : ℕ) : Rel (o₁.resC2 P d A i) (o₂.resC2 P d A' i) :=
  h.mul (h.ofInt _) (h.add (h.mul (h.ofInt _) (h.dot (getRow hA i) (h.abscs hA)))
    (h.mul (h.ofInt _) (h.mul (h.getD (h.abscs hA) i) (h.getD (h.abscs hA) i))))

theorem resC3 (P d i : ℕ) : Rel (o₁.resC3 P d A i) (o₂.resC3 P d A' i) :=
  h.mul (h.ofInt _) (h.add (h.mul (h.ofInt _) (h.dot (getRow hA i) (h.had (h.abscs hA) (h.abscs hA))))
    (h.mul (h.ofInt _) (h.mul (h.getD (h.abscs hA) i) (h.mul (h.getD (h.abscs hA) i) (h.getD (h.abscs hA) i)))))

include hb

theorem resD1 (P d j : ℕ) : Rel (o₁.resD1 P d A b j) (o₂.resD1 P d A' b' j) :=
  h.mul (h.ofInt _) (h.add (h.dot hb (h.column hA j))
    (h.mul (h.getD hb j) (h.add (h.getD (h.abscs hA) j) (h.mul (h.ofInt _) (h.ofInt _)))))

theorem atom : ∀ k, Rel (o₁.atom A b k) (o₂.atom A' b' k)
  | 0 => h.ofInt 1
  | _ + 1 => h.weight hA hb _

theorem resAff (P d M : ℕ) : ∀ a : Aff, Rel (o₁.resAff P d M A b a) (o₂.resAff P d M A' b' a)
  | [] => h.ofInt 0
  | (k, _) :: l => h.add (h.mul (h.mul (h.ofInt _) (h.ofInt _)) (h.atom hA hb k)) (resAff P d M l)

theorem system (f : Flags) (s P d : ℕ) (B : List Aff) :
    List.Forall₂ Rel (o₁.system f s P d B A b) (o₂.system f s P d B A' b') := by
  refine forall₂_append ?_ (forall₂_append ?_ (forall₂_append ?_ ?_))
  · cases f.c2
    · exact .nil
    · exact forall₂_map fun i _ => h.resC2 hA P d i
  · cases f.c3
    · exact .nil
    · exact forall₂_map fun i _ => h.resC3 hA P d i
  · cases f.d1
    · exact .nil
    · exact forall₂_map fun j _ => h.resD1 hA hb P d j
  · exact forall₂_map fun a _ => h.resAff hA hb P d _ a

end OpsRel

/-! ## Homogeneity -/

section Homogeneous
variable {K : Type*} [Field K] {s : ℕ}

mutual
theorem stage_smul (ω : K) (A : Fin s → Fin s → K) : ∀ (t : RTree) (i : Fin s),
    stage (fun i j => ω * A i j) t i * ω = ω ^ order t * stage A t i
  | .node cs, i => by rw [stage_node, stage_node, stageL_smul ω A cs i, order_node, pow_succ]; ring
theorem stageL_smul (ω : K) (A : Fin s → Fin s → K) : ∀ (cs : List RTree) (i : Fin s),
    stageL (fun i j => ω * A i j) cs i = ω ^ orderL cs * stageL A cs i
  | [], i => by rw [stageL_nil, stageL_nil, orderL, pow_zero, one_mul]
  | c :: cs, i => by
    have h : ∑ j, ω * A i j * stage (fun i j => ω * A i j) c j = ω ^ order c * ∑ j, A i j * stage A c j := by
      rw [Finset.mul_sum]
      refine Finset.sum_congr rfl fun j _ => ?_
      have := stage_smul ω A c j; linear_combination (A i j) * this
    rw [stageL_cons, stageL_cons, stageL_smul ω A cs i, orderL, pow_add, h]; ring
end

/-- Elementary weights are homogeneous. -/
theorem Phi_smul (ω : K) (A : Fin s → Fin s → K) (b : Fin s → K) (t : RTree) :
    Phi (fun i j => ω * A i j) (fun i => ω * b i) t = ω ^ order t * Phi A b t := by
  rw [Phi, Phi, Finset.mul_sum]
  exact Finset.sum_congr rfl fun i _ => by have := stage_smul ω A t i; linear_combination (b i) * this

/-- A tableau divided by `ω`. -/
def downA (s : ℕ) (ω : K) (A : List (List K)) : Fin s → Fin s → K := fun i j => toMat s A i j / ω
/-- Weights divided by `ω`. -/
def downB (s : ℕ) (ω : K) (b : List K) : Fin s → K := fun i => toVec s b i / ω

variable {A : List (List K)} {b : List K} {ω : K}

theorem weight_down (hA : A.length = s) (hω : ω ≠ 0) (t : RTree) :
    (Ops.ring K).weight A b t = ω ^ order t * Phi (downA s ω A) (downB s ω b) t := by
  rw [weight_eq hA, ← Phi_smul]
  congr 1
  · funext i j; rw [downA]; field_simp
  · funext i; rw [downB]; field_simp

theorem absc_down (i : Fin s) : absc (downA s ω A) i = absc (toMat s A) i / ω := by
  rw [absc, absc, Finset.sum_div]; rfl

theorem abscs_eq (hA : A.length = s) : (Ops.ring K).abscs A = List.ofFn (absc (toMat s A)) := by
  rw [Ops.abscs, ones_eq hA, mulVec_ofFn hA]
  congr 1; funext i; simp only [mul_one]; rfl

theorem scale_eq (P k : ℕ) : (Ops.ring K).scale P k = ((2 : K) ^ P) ^ k := by
  show (((2 ^ (P * k) : ℕ) : ℤ) : K) = _
  push_cast; rw [pow_mul]

theorem resC2_eq (hA : A.length = s) (P d : ℕ) (i : Fin s) : (Ops.ring K).resC2 P d A i =
    ((2 : K) ^ P) ^ (d - 2) * (2 * ∑ j, toMat s A i j * absc (toMat s A) j - absc (toMat s A) i ^ 2) := by
  rw [Ops.resC2, scale_eq, abscs_eq hA, dot_ofFn, ring_zero, getD_ofFn]
  simp only [ring_add, ring_mul, ring_ofInt]
  show _ * (((2 : ℤ) : K) * (∑ j, toMat s A i j * absc (toMat s A) j) + _) = _
  push_cast; ring

theorem resC3_eq (hA : A.length = s) (P d : ℕ) (i : Fin s) : (Ops.ring K).resC3 P d A i =
    ((2 : K) ^ P) ^ (d - 3) * (3 * ∑ j, toMat s A i j * absc (toMat s A) j ^ 2 - absc (toMat s A) i ^ 3) := by
  rw [Ops.resC3, scale_eq, abscs_eq hA, had_ofFn, dot_ofFn, ring_zero, getD_ofFn]
  simp only [ring_add, ring_mul, ring_ofInt]
  have h : ∑ j : Fin s, (A.getD i []).getD j 0 * (absc (toMat s A) j * absc (toMat s A) j) =
      ∑ j, toMat s A i j * absc (toMat s A) j ^ 2 := Finset.sum_congr rfl fun j _ => by rw [toMat]; ring
  rw [h]; push_cast; ring

theorem resD1_eq (hA : A.length = s) (P d : ℕ) (j : Fin s) : (Ops.ring K).resD1 P d A b j =
    ((2 : K) ^ P) ^ (d - 2) *
      (∑ i, toVec s b i * toMat s A i j + toVec s b j * (absc (toMat s A) j - (2 : K) ^ P)) := by
  rw [Ops.resD1, scale_eq, scale_eq, abscs_eq hA, map_eq_ofFn A hA [], dot_ofFn, ring_zero, getD_ofFn]
  simp only [ring_add, ring_mul, ring_ofInt, pow_one]
  show _ * ((∑ i, toVec s b i * toMat s A i j) + toVec s b j * _) = _
  push_cast; ring

variable [CharZero K]

omit [CharZero K] in
theorem atom_eq (hA : A.length = s) (hω : ω ≠ 0) : ∀ k ≤ 200, (Ops.ring K).atom A b k =
    ω ^ Ops.atomDeg k * apt (fun i => Phi (downA s ω A) (downB s ω b) (Table.tree i)) k
  | 0, _ => by rw [Ops.atom, ring_one, Ops.atomDeg, apt, pow_zero, one_mul]
  | i + 1, h => by
    rw [Ops.atom, weight_down hA hω, Ops.atomDeg, apt, (Table.tables_scalars (by omega : i < 200)).1]

theorem affOk_iff {d M : ℕ} {a : Aff} : KrawczykCert.affOk d M a = true ↔
    1 ≤ M ∧ ∀ x ∈ a, x.2.den ∣ M ∧ x.1 ≤ 200 ∧ Ops.atomDeg x.1 ≤ d := by
  rw [KrawczykCert.affOk, Bool.and_eq_true, Nat.ble_eq, Table.allB_iff]
  refine and_congr Iff.rfl (forall₂_congr fun x _ => ?_)
  rw [Bool.and_eq_true, Bool.and_eq_true, Nat.beq_eq, Nat.ble_eq, Nat.ble_eq, Nat.dvd_iff_mod_eq_zero]; rfl

theorem resAff_eq (hA : A.length = s) (P d M : ℕ) : ∀ a : Aff,
    (∀ x ∈ a, x.2.den ∣ M ∧ x.1 ≤ 200 ∧ Ops.atomDeg x.1 ≤ d) → (Ops.ring K).resAff P d M A b a =
      M * ((2 : K) ^ P) ^ d * aval (fun i => Phi (downA s ((2 : K) ^ P) A) (downB s ((2 : K) ^ P) b) (Table.tree i)) a
  | [], _ => by rw [Ops.resAff, ring_zero]; simp [aval]
  | (k, q) :: l, h => by
    obtain ⟨⟨m, hm⟩, h2, h3⟩ := h (k, q) (by simp)
    have hq : (q.den : K) ≠ 0 := by exact_mod_cast q.den_nz
    have h4 : (M : K) = q.den * m := by rw [hm]; push_cast; rfl
    have h5 : (q : K) = q.num / q.den := Rat.cast_def q
    have h6 : ((2 : K) ^ P) ^ d = ((2 : K) ^ P) ^ (d - Ops.atomDeg k) * ((2 : K) ^ P) ^ Ops.atomDeg k := by
      rw [← pow_add]; congr 1; simp only at h3; omega
    rw [Ops.resAff, resAff_eq hA P d M l fun x hx => h x (by simp [hx]), scale_eq,
      atom_eq hA (pow_ne_zero P two_ne_zero) k h2, aval_cons]
    simp only [ring_add, ring_mul, ring_ofInt]
    have h7 : (((q.num * Int.ofNat (M / q.den) : ℤ)) : K) = M * q := by
      rw [h5, h4, hm, Nat.mul_div_cancel_left _ q.den_pos]
      push_cast [Int.ofNat_eq_natCast]
      field_simp
    rw [h7, h6]; ring

/-- If the homogeneous system vanishes, the tableau satisfies the simplifying assumptions and the basis equations. -/
theorem system_sound {f : Flags} {P d : ℕ} {B : List Aff} (hA : A.length = s) (hlow : lowerRows 0 A = true)
    (hb1 : f.c2 = true → ∀ i : Fin s, i.val = 1 → toVec s b i = 0)
    (hcol : f.col2 = true → (∀ i j : Fin s, 3 ≤ i.val → j.val = 1 → toMat s A i j = 0) ∧
      ∀ i : Fin s, i.val = 2 → toVec s b i = 0)
    (hB : ∀ a ∈ B, KrawczykCert.affOk d (denom a) a = true)
    (h : ∀ x ∈ (Ops.ring K).system f s P d B A b, x = 0) :
    Simplifies f (downA s ((2 : K) ^ P) A) (downB s ((2 : K) ^ P) b) ∧ ∀ a ∈ B,
      aval (fun i => Phi (downA s ((2 : K) ^ P) A) (downB s ((2 : K) ^ P) b) (Table.tree i)) a = 0 := by
  have hω : (2 : K) ^ P ≠ 0 := pow_ne_zero P two_ne_zero
  have hst : ∀ i : Fin s, i.val ≠ 1 → i.val ∈ stages s := fun i hi => by
    rw [stages, List.mem_filter]
    refine ⟨List.mem_range.2 i.2, ?_⟩
    cases h1 : Nat.beq i.val 1 with
    | false => rfl
    | true => exact absurd (Nat.eq_of_beq_eq_true h1) hi
  rw [Ops.system] at h
  simp only [List.mem_append] at h
  refine ⟨⟨fun i j hij => by rw [downA, toMat_lower hlow i j hij, zero_div], fun hf => ⟨fun i hi => ?_, fun i hi => ?_⟩,
    fun hf => ?_, fun hf => ⟨fun i j hi hj => ?_, fun i hi => ?_⟩, fun hf i hi => ?_⟩, fun a ha => ?_⟩
  · have h1 := h _ (Or.inl (by rw [hf]; exact List.mem_map.2 ⟨i.val, hst i hi, rfl⟩))
    rw [resC2_eq hA] at h1
    have h2 := (mul_eq_zero.1 h1).resolve_left (pow_ne_zero _ hω)
    have h3 : ∑ j, downA s ((2 : K) ^ P) A i j * absc (downA s ((2 : K) ^ P) A) j =
        (∑ j, toMat s A i j * absc (toMat s A) j) / ((2 : K) ^ P) ^ 2 := by
      rw [Finset.sum_div]
      exact Finset.sum_congr rfl fun j _ => by rw [absc_down, downA]; field_simp
    rw [h3, absc_down, div_pow, div_div, mul_comm _ (2 : K), ← div_div]
    congr 1
    linear_combination h2 / 2
  · rw [downB, hb1 hf i hi, zero_div]
  · intro k hk j
    obtain rfl : k = 0 := by omega
    have h1 := h _ (Or.inr (Or.inr (Or.inl (by rw [hf]; exact List.mem_map.2 ⟨j.val, List.mem_range.2 j.2, rfl⟩))))
    rw [resD1_eq hA] at h1
    have h2 := (mul_eq_zero.1 h1).resolve_left (pow_ne_zero _ hω)
    have h3 : ∑ i, downB s ((2 : K) ^ P) b i * downA s ((2 : K) ^ P) A i j =
        (∑ i, toVec s b i * toMat s A i j) / ((2 : K) ^ P) ^ 2 := by
      rw [Finset.sum_div]
      exact Finset.sum_congr rfl fun i _ => by rw [downB, downA]; field_simp
    simp only [pow_zero, mul_one, zero_add, pow_one, Nat.cast_zero, div_one]
    rw [h3, absc_down, downB]
    field_simp
    linear_combination h2
  · rw [downA, (hcol hf).1 i j hi hj, zero_div]
  · rw [downB, (hcol hf).2 i hi, zero_div]
  · have h1 := h _ (Or.inr (Or.inl (by rw [hf]; exact List.mem_map.2 ⟨i.val, hst i hi, rfl⟩)))
    rw [resC3_eq hA] at h1
    have h2 := (mul_eq_zero.1 h1).resolve_left (pow_ne_zero _ hω)
    have h3 : ∑ j, downA s ((2 : K) ^ P) A i j * absc (downA s ((2 : K) ^ P) A) j ^ 2 =
        (∑ j, toMat s A i j * absc (toMat s A) j ^ 2) / ((2 : K) ^ P) ^ 3 := by
      rw [Finset.sum_div]
      exact Finset.sum_congr rfl fun j _ => by rw [absc_down, downA]; field_simp
    rw [h3, absc_down, div_pow, div_div, mul_comm _ (3 : K), ← div_div]
    congr 1
    linear_combination h2 / 3
  · have h1 := h _ (Or.inr (Or.inr (Or.inr (List.mem_map.2 ⟨a, ha, rfl⟩))))
    obtain ⟨hM, hok⟩ := affOk_iff.1 (hB a ha)
    rw [resAff_eq hA P d (denom a) a hok] at h1
    refine (mul_eq_zero.1 h1).resolve_left (mul_ne_zero ?_ (pow_ne_zero _ hω))
    exact_mod_cast (by omega : denom a ≠ 0)

end Homogeneous

end PepRK

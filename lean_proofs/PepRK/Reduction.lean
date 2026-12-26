import PepRK.Theorems
import PepRK.Normal

/-!
# Soundness of the normal form: a few basis equations imply all conditions

`reduction_sound`: if the kernel evaluates `checkReduction f p q basis` to `true`, then for *every* number of stages
`s ≥ 3` and every explicit method that satisfies the simplifying assumptions selected by the flags `f`, the basis
equations imply all classical order conditions up to order `p` and all energy-preserving conditions up to order `q`.

`hasEnergyOrder_of_hasOrder`: classical order `p` implies energy-preserving order `p`.
-/

namespace PepRK
open RTree NTree

/-! ## The modified vector field of a method of order `p` -/

section FullCut
variable {M : Type*} [AddCommMonoid M]

mutual
/-- If a function of cuts vanishes as soon as one component has two or more vertices, then only the cut of all edges
contributes to its sum. -/
theorem sum_cuts_full : ∀ (t : RTree) (F : Cut → M), (∀ p : Cut, p.kept ≠ [] → F p = 0) →
    (∀ p : Cut, (∃ x ∈ p.others, x ≠ leaf) → F p = 0) →
    (t.cuts.map F).sum = F ⟨[], List.replicate (t.order - 1) leaf, t.children⟩
  | .node cs, F, h1, h2 => by
    rw [cuts_node, sum_cutsL_full cs F h1 h2, order_node, Nat.add_sub_cancel, children_node]
theorem sum_cutsL_full : ∀ (cs : List RTree) (F : Cut → M), (∀ p : Cut, p.kept ≠ [] → F p = 0) →
    (∀ p : Cut, (∃ x ∈ p.others, x ≠ leaf) → F p = 0) →
    ((cutsL cs).map F).sum = F ⟨[], List.replicate (orderL cs) leaf, cs⟩
  | [], F, _, _ => by simp [cutsL_nil, orderL]
  | c :: cs, F, h1, h2 => by
    have h3 : ∀ p : Cut, ((cutsL cs).map fun q => F (p.keep q) + F (p.cut q)).sum =
        F (p.cut ⟨[], List.replicate (orderL cs) leaf, cs⟩) := fun p => by
      rw [show (fun q => F (p.keep q) + F (p.cut q)) = fun q => F (p.cut q) from funext fun q => by
        rw [h1 (p.keep q) (by simp [Cut.keep]), zero_add]]
      refine sum_cutsL_full cs (fun q => F (p.cut q)) (fun q hq => h1 _ hq) fun q hq => h2 _ ?_
      obtain ⟨x, hx, hx'⟩ := hq
      exact ⟨x, by simp [Cut.cut, hx], hx'⟩
    rw [sum_cutsL_cons]
    simp only [h3]
    rw [sum_cuts_full c (fun p => F (p.cut ⟨[], List.replicate (orderL cs) leaf, cs⟩))]
    · congr 1
      simp only [Cut.cut, node_children, orderL, Cut.mk.injEq, true_and, and_true]
      obtain ⟨k, hk⟩ : ∃ k, c.order = k + 1 := ⟨c.order - 1, by have := order_pos c; omega⟩
      rw [hk, Nat.add_sub_cancel, show k + 1 + orderL cs = (k + orderL cs) + 1 by omega, List.replicate_succ,
        ← List.replicate_add]
      rfl
    · intro p hp
      refine h2 _ ⟨.node p.kept, by simp [Cut.cut], fun h => hp ?_⟩
      rw [leaf, RTree.node.injEq] at h; exact h
    · rintro p ⟨x, hx, hx'⟩
      exact h2 _ ⟨x, by simp [Cut.cut, hx], hx'⟩
end

end FullCut

section OrderP
variable {K : Type*} [Field K]

/-- The B-series coefficients of the unmodified vector field: only the tree `•`. -/
def unit (K : Type*) [Field K] (t : RTree) : K := if order t = 1 then 1 else 0

theorem eq_leaf_of_order {t : RTree} (h : order t = 1) : t = leaf := by
  obtain ⟨cs⟩ := t
  cases cs with
  | nil => rfl
  | cons c cs => have := order_pos c; rw [order_node, orderL] at h; omega

/-- The exact flow of the unmodified vector field. -/
theorem substitute_unit (t : RTree) : substitute (expFlow K) (unit K) t = expFlow K t := by
  rw [substitute, sum_cuts_full]
  · simp only [Cut.skeleton, Cut.forest, Cut.top, node_children, List.map_cons, List.prod_cons, List.map_replicate,
      List.prod_replicate]
    rw [show unit K (.node []) = 1 from ite_eq_left order_leaf, show unit K leaf = 1 from ite_eq_left order_leaf]
    simp
  · intro p hp
    have h : unit K p.top = 0 := ite_eq_right fun h => hp (by
      have := eq_leaf_of_order h; rw [Cut.top, leaf, RTree.node.injEq] at this; exact this)
    rw [Cut.forest, List.map_cons, List.prod_cons, h, zero_mul, mul_zero]
  · rintro p ⟨x, hx, hx'⟩
    have h : unit K x = 0 := ite_eq_right fun h => hx' (eq_leaf_of_order h)
    rw [Cut.forest, List.map_cons, List.prod_cons, List.prod_eq_zero (List.mem_map.2 ⟨x, hx, h⟩), mul_zero, mul_zero]

/-- A method of classical order `p` has no modification terms of order `2, …, p`. -/
theorem modified_of_hasOrder {s : ℕ} {A : Fin s → Fin s → K} {b : Fin s → K} {p : ℕ} (h : HasOrder A b p) {t : RTree}
    (ht : order t ≤ p) : modified (Phi A b) t = unit K t :=
  (eq_modified (v := unit K) p (fun t ht => by rw [substitute_unit, h t ht]; rfl) t ht).symm

/-- Classical order `p` implies energy-preserving order `p`. -/
theorem hasEnergyOrder_of_hasOrder {s : ℕ} {A : Fin s → Fin s → K} {b : Fin s → K} {p : ℕ} (h : HasOrder A b p) :
    HasEnergyOrder A b p := by
  refine ⟨fun hp => by rw [modified_of_hasOrder h (by rw [order_leaf]; exact hp)]; exact ite_eq_left order_leaf,
    fun r h2 hr => ?_⟩
  have h0 : orderPart (modified (Phi A b)) r = 0 := by
    funext t
    rw [orderPart]
    split_ifs with ht
    · rw [modified_of_hasOrder h (by omega), unit, ite_eq_right (by omega), zero_div]; rfl
    · rfl
  rw [h0]; exact Submodule.zero_mem _

end OrderP

/-! ## Meaning of normal forms -/

section Semantics
variable {K : Type*} [Field K] {s : ℕ}

mutual
/-- The stage function described by a normal form. -/
def nst (A : Fin s → Fin s → K) : NTree → Fin s → K
  | .N a ds => fun i => absc A i ^ a * nstL A ds i
  | .E1 => fun i => if i.val = 1 then 1 else 0
  | .E2 => fun i => if i.val = 2 then 1 else 0
/-- Product of the functions `A d`. -/
def nstL (A : Fin s → Fin s → K) : List NTree → Fin s → K
  | [] => fun _ => 1
  | d :: ds => fun i => (∑ j, A i j * nst A d j) * nstL A ds i
end

theorem nst_N (A : Fin s → Fin s → K) (a : ℕ) (ds : List NTree) (i : Fin s) :
    nst A (.N a ds) i = absc A i ^ a * nstL A ds i := by rw [nst]
theorem nst_E1 (A : Fin s → Fin s → K) (i : Fin s) : nst A .E1 i = if i.val = 1 then 1 else 0 := by rw [nst]
theorem nst_E2 (A : Fin s → Fin s → K) (i : Fin s) : nst A .E2 i = if i.val = 2 then 1 else 0 := by rw [nst]
theorem nstL_nil (A : Fin s → Fin s → K) (i : Fin s) : nstL A [] i = 1 := by rw [nstL]
theorem nstL_cons (A : Fin s → Fin s → K) (d : NTree) (ds : List NTree) (i : Fin s) :
    nstL A (d :: ds) i = (∑ j, A i j * nst A d j) * nstL A ds i := by rw [nstL]

/-- The elementary weight of a normal form. -/
def nPhi (A : Fin s → Fin s → K) (b : Fin s → K) (t : NTree) : K := ∑ i, b i * nst A t i

theorem nstL_insert (A : Fin s → Fin s → K) (d : NTree) (i : Fin s) : ∀ ds : List NTree,
    nstL A (NTree.insert d ds) i = (∑ j, A i j * nst A d j) * nstL A ds i
  | [] => by rw [NTree.insert, nstL_cons]
  | e :: es => by
    rw [NTree.insert]
    cases Nat.ble d.code e.code
    · rw [Bool.cond_false, nstL_cons, nstL_insert A d i es, nstL_cons]; ring
    · rw [Bool.cond_true, nstL_cons]

/-- The simplifying assumptions selected by the flags, for an explicit method. -/
structure Simplifies (f : Flags) (A : Fin s → Fin s → K) (b : Fin s → K) : Prop where
  expl : Explicit A
  c2 : f.c2 = true → SimpC2 A ∧ B1Zero b
  d1 : f.d1 = true → SimpD A b 1
  col2 : f.col2 = true → (∀ i j : Fin s, 3 ≤ i.val → j.val = 1 → A i j = 0) ∧ ∀ i : Fin s, i.val = 2 → b i = 0
  c3 : f.c3 = true → ∀ i : Fin s, i.val ≠ 1 → ∑ j, A i j * absc A j ^ 2 = absc A i ^ 3 / 3

theorem isLeaf_iff {d : NTree} : d.isLeaf = true ↔ d = .N 0 [] := by
  constructor
  · intro h
    match d, h with
    | .N 0 [], _ => rfl
  · rintro rfl; rfl

/-! ### The first three stages of an explicit method -/

/-- Three stages are named: `0, 1, 2`. -/
def i0 (hs : 3 ≤ s) : Fin s := ⟨0, by omega⟩
@[inherit_doc i0] def i1 (hs : 3 ≤ s) : Fin s := ⟨1, by omega⟩
@[inherit_doc i0] def i2 (hs : 3 ≤ s) : Fin s := ⟨2, by omega⟩

variable {A : Fin s → Fin s → K} {b : Fin s → K} (hs : 3 ≤ s) (hA : Explicit A)
include hA

theorem sum_stage0 (g : Fin s → K) : ∑ j, A (i0 hs) j * g j = 0 :=
  Finset.sum_eq_zero fun j _ => by rw [hA _ _ (Fin.le_def.2 (Nat.zero_le _)), zero_mul]

theorem sum_stage1 (g : Fin s → K) : ∑ j, A (i1 hs) j * g j = A (i1 hs) (i0 hs) * g (i0 hs) :=
  Finset.sum_eq_single _ (fun j _ hj => by
    have h : 1 ≤ j.val := by
      have : j.val ≠ 0 := fun h => hj (Fin.ext h)
      omega
    rw [hA _ _ (Fin.le_def.2 h), zero_mul]) (fun h => absurd (Finset.mem_univ _) h)

theorem sum_stage2 (g : Fin s → K) :
    ∑ j, A (i2 hs) j * g j = A (i2 hs) (i0 hs) * g (i0 hs) + A (i2 hs) (i1 hs) * g (i1 hs) := by
  have hne : i0 hs ≠ i1 hs := fun h => by simpa [i0, i1] using congrArg Fin.val h
  rw [← Finset.sum_pair (f := fun j => A (i2 hs) j * g j) hne]
  refine (Finset.sum_subset (Finset.subset_univ _) fun j _ hj => ?_).symm
  have h : 2 ≤ j.val := by
    simp only [Finset.mem_insert, Finset.mem_singleton, not_or] at hj
    have h0 : j.val ≠ 0 := fun h => hj.1 (Fin.ext h)
    have h1 : j.val ≠ 1 := fun h => hj.2 (Fin.ext h)
    omega
  rw [hA _ _ (Fin.le_def.2 h), zero_mul]

theorem absc_stage0 : absc A (i0 hs) = 0 := by
  have := sum_stage0 hs hA fun _ => 1
  simpa [absc] using this

theorem absc_stage1 : absc A (i1 hs) = A (i1 hs) (i0 hs) := by
  have := sum_stage1 hs hA fun _ => 1
  simpa [absc] using this

theorem absc_stage2 : absc A (i2 hs) = A (i2 hs) (i0 hs) + A (i2 hs) (i1 hs) := by
  have := sum_stage2 hs hA fun _ => 1
  simpa [absc] using this

theorem nst_stage0 (d : NTree) : nst A d (i0 hs) = if d.isLeaf then 1 else 0 := by
  match d with
  | .N 0 [] => simp [nst_N, nstL_nil, isLeaf]
  | .N 0 (d :: ds) => rw [nst_N, nstL_cons, sum_stage0 hs hA]; simp [isLeaf]
  | .N (a + 1) ds => rw [nst_N, absc_stage0 hs hA]; simp [isLeaf]
  | .E1 => simp [nst_E1, i0, isLeaf]
  | .E2 => simp [nst_E2, i0, isLeaf]

theorem nstL_stage1 : ∀ ds : List NTree,
    nstL A ds (i1 hs) = if Table.allB isLeaf ds then absc A (i1 hs) ^ ds.length else 0
  | [] => by simp [nstL_nil, Table.allB]
  | d :: ds => by
    rw [nstL_cons, nstL_stage1 ds, sum_stage1 hs hA, nst_stage0 hs hA, ← absc_stage1 hs hA, Table.allB]
    cases d.isLeaf <;> cases Table.allB isLeaf ds <;> simp [pow_succ']

theorem nst_stage1 (d : NTree) : nst A d (i1 hs) = match val1 d with
    | some e => absc A (i1 hs) ^ e
    | none => 0 := by
  match d with
  | .N a ds =>
    rw [nst_N, nstL_stage1 hs hA, val1]
    cases Table.allB isLeaf ds <;> simp [pow_add]
  | .E1 => simp [nst_E1, val1, i1]
  | .E2 => simp [nst_E2, val1, i1]

/-- Value of the monomial `c₁^e1 c₂^e2 a₂₁^e3`. -/
def mval (A : Fin s → Fin s → K) (hs : 3 ≤ s) (e1 e2 e3 : ℕ) : K :=
  absc A (i1 hs) ^ e1 * absc A (i2 hs) ^ e2 * A (i2 hs) (i1 hs) ^ e3

omit hA in
theorem mval_add (e1 e2 e3 f1 f2 f3 : ℕ) :
    mval A hs (e1 + f1) (e2 + f2) (e3 + f3) = mval A hs e1 e2 e3 * mval A hs f1 f2 f3 := by
  simp only [mval, pow_add]; ring

/-- Value of an optional monomial. -/
def oval (A : Fin s → Fin s → K) (hs : 3 ≤ s) : Option Mono → K
  | some m => mval A hs m.e1 m.e2 m.e3
  | none => 0

theorem fac2_sound (d : NTree) : ∑ j, A (i2 hs) j * nst A d j = oval A hs (fac2 d) := by
  rw [sum_stage2 hs hA, nst_stage0 hs hA, fac2]
  by_cases h : d.isLeaf = true
  · have h' := isLeaf_iff.1 h
    subst h'
    rw [ite_eq_left h, h, Bool.cond_true, nst_N, nstL_nil, oval, mval, absc_stage2 hs hA]; ring
  · have h0 : d.isLeaf = false := by simpa using h
    rw [ite_eq_right h, h0, Bool.cond_false, nst_stage1 hs hA]
    cases val1 d <;> simp [oval, mval]; ring

theorem prod2_sound : ∀ ds : List NTree, nstL A ds (i2 hs) = oval A hs (prod2 ds)
  | [] => by simp [nstL_nil, prod2, oval, mval]
  | d :: ds => by
    rw [nstL_cons, fac2_sound hs hA, prod2_sound ds, prod2]
    cases fac2 d <;> cases prod2 ds <;> simp [oval, mval_add]

/-- Value of a term at a stage. -/
def tval (A : Fin s → Fin s → K) (hs : 3 ≤ s) (x : Tm) (i : Fin s) : K :=
  (x.q : K) * mval A hs x.e1 x.e2 x.e3 * nst A x.t i

/-- Value of a sum of terms at a stage. -/
def tsum (A : Fin s → Fin s → K) (hs : 3 ≤ s) (l : List Tm) (i : Fin s) : K := (l.map fun x => tval A hs x i).sum

omit hA in
theorem tsum_nil (i : Fin s) : tsum A hs [] i = 0 := rfl
omit hA in
theorem tsum_cons (x : Tm) (l : List Tm) (i : Fin s) : tsum A hs (x :: l) i = tval A hs x i + tsum A hs l i := by
  simp [tsum]

omit hA in
theorem sum_E1 (i : Fin s) : ∑ j, A i j * nst A .E1 j = A i (i1 hs) := by
  rw [Finset.sum_eq_single (i1 hs)]
  · simp [nst_E1, i1]
  · intro j _ hj
    rw [nst_E1, ite_eq_right (fun h : j.val = 1 => hj (Fin.ext h)), mul_zero]
  · exact fun h => absurd (Finset.mem_univ _) h

variable [CharZero K]

/-- The product rule. -/
theorem addChild_sound {f : Flags} (hf : Simplifies f A b) (d x : NTree) (i : Fin s) :
    tsum A hs (addChild f d x) i = nst A x i * ∑ j, A i j * nst A d j := by
  have hleaf : ∀ i, ∑ j, A i j * nst A (.N 0 []) j = absc A i := fun i => by simp [nst_N, nstL_nil, absc]
  match x with
  | .E1 =>
    rw [addChild, nst_E1]
    by_cases hi : i.val = 1
    · obtain rfl : i = i1 hs := Fin.ext hi
      rw [sum_stage1 hs hA, nst_stage0 hs hA, ← absc_stage1 hs hA]
      cases d.isLeaf <;> simp [tsum, tval, mval, nst_E1, i1]
    · cases d.isLeaf <;> simp [tsum, tval, nst_E1, hi]
  | .E2 =>
    rw [addChild, nst_E2]
    by_cases hi : i.val = 2
    · obtain rfl : i = i2 hs := Fin.ext hi
      rw [fac2_sound hs hA]
      cases fac2 d <;> simp [tsum, tval, oval, nst_E2, i2]
    · cases fac2 d <;> simp [tsum, tval, nst_E2, hi]
  | .N a ds =>
    have hv1 := nst_stage1 hs hA (.N a ds)
    rw [nst_N] at hv1
    unfold addChild
    split
    · rw [tsum_cons, tsum_nil, tval, hleaf, nst_N, nst_N]; simp [mval]; ring
    · rename_i h2
      have hC := (hf.c2 h2).1
      rw [tsum_cons, tval]
      have h3 : ∑ j, A i j * nst A (.N 1 []) j = if i.val = 1 then 0 else absc A i ^ 2 / 2 := by
        simp only [nst_N, nstL_nil, pow_one, mul_one]
        split_ifs with hi
        · obtain rfl : i = i1 hs := Fin.ext hi
          rw [sum_stage1 hs hA, absc_stage0 hs hA, mul_zero]
        · exact hC i hi
      rw [h3, nst_N, nst_N]
      by_cases hi : i.val = 1
      · obtain rfl : i = i1 hs := Fin.ext hi
        rw [ite_eq_left hi, mul_zero]
        cases h4 : val1 (.N a ds) with
        | none =>
          rw [h4] at hv1; simp only at hv1
          rw [tsum_nil, pow_add]; push_cast [mval]
          linear_combination (1/2 : K) * absc A (i1 hs) ^ 2 * hv1
        | some e =>
          rw [h4] at hv1; simp only at hv1
          rw [tsum_cons, tsum_nil, tval, nst_E1, ite_eq_left hi, pow_add]; push_cast [mval]
          linear_combination (1/2 : K) * absc A (i1 hs) ^ 2 * hv1
      · rw [ite_eq_right hi]
        cases val1 (.N a ds) with
        | none => simp only; rw [tsum_nil, pow_add]; push_cast [mval]; ring
        | some e =>
          simp only
          rw [tsum_cons, tsum_nil, tval, nst_E1, ite_eq_right hi, pow_add]; push_cast [mval]; ring
    · rename_i h2
      have hC := hf.c3 h2
      rw [tsum_cons, tval]
      have h3 : ∑ j, A i j * nst A (.N 2 []) j = if i.val = 1 then 0 else absc A i ^ 3 / 3 := by
        simp only [nst_N, nstL_nil, mul_one]
        split_ifs with hi
        · obtain rfl : i = i1 hs := Fin.ext hi
          rw [sum_stage1 hs hA, absc_stage0 hs hA]; simp
        · exact hC i hi
      rw [h3, nst_N, nst_N]
      by_cases hi : i.val = 1
      · obtain rfl : i = i1 hs := Fin.ext hi
        rw [ite_eq_left hi, mul_zero]
        cases h4 : val1 (.N a ds) with
        | none =>
          rw [h4] at hv1; simp only at hv1
          rw [tsum_nil, pow_add]; push_cast [mval]
          linear_combination (1/3 : K) * absc A (i1 hs) ^ 3 * hv1
        | some e =>
          rw [h4] at hv1; simp only at hv1
          rw [tsum_cons, tsum_nil, tval, nst_E1, ite_eq_left hi, pow_add]; push_cast [mval]
          linear_combination (1/3 : K) * absc A (i1 hs) ^ 3 * hv1
      · rw [ite_eq_right hi]
        cases val1 (.N a ds) with
        | none => simp only; rw [tsum_nil, pow_add]; push_cast [mval]; ring
        | some e =>
          simp only
          rw [tsum_cons, tsum_nil, tval, nst_E1, ite_eq_right hi, pow_add]; push_cast [mval]; ring
    · rename_i h2
      have hC := (hf.col2 h2).1
      rw [sum_E1 hs, nst_N]
      have hp := prod2_sound hs hA ds
      by_cases hi : i.val = 2
      · obtain rfl : i = i2 hs := Fin.ext hi
        rw [hp]
        cases prod2 ds with
        | none => simp [tsum_nil, oval]
        | some m =>
          simp only
          rw [tsum_cons, tsum_nil, tval, nst_E2, ite_eq_left hi, oval]; push_cast [mval]; ring
      · have h3 : A i (i1 hs) = 0 := by
          rcases lt_or_ge i.val 3 with h | h
          · exact hA _ _ (Fin.le_def.2 (by simp only [i1]; omega))
          · exact hC i _ h rfl
        rw [h3, mul_zero]
        cases prod2 ds with
        | none => simp [tsum_nil]
        | some m =>
          simp only
          rw [tsum_cons, tsum_nil, tval, nst_E2, ite_eq_right hi]; simp
    · rw [tsum_cons, tsum_nil, tval, nst_N, nst_N, nstL_insert]; push_cast [mval]; ring

end Semantics

section Sound
variable {K : Type*} [Field K] [CharZero K] {s : ℕ} {A : Fin s → Fin s → K} {b : Fin s → K} {f : Flags} (hs : 3 ≤ s)

set_option linter.unusedSectionVars false in
mutual
/-- `nfStage` computes the stage function of a tree. -/
theorem nfStage_sound (hf : Simplifies f A b) : ∀ (t : RTree) (i : Fin s),
    tsum A hs (nfStage f t) i = stage A t i
  | .node cs, i => by rw [nfStage, stage_node, nfStageL_sound hf cs i]
theorem nfStageL_sound (hf : Simplifies f A b) : ∀ (cs : List RTree) (i : Fin s),
    tsum A hs (nfStageL f cs) i = stageL A cs i
  | [], i => by rw [nfStageL, stageL_nil, tsum_cons, tsum_nil, tval, nst_N, nstL_nil]; simp [mval]
  | c :: cs, i => by
    rw [nfStageL, stageL_cons, ← nfStageL_sound hf cs i]
    simp only [← nfStage_sound hf c]
    have h1 : ∀ y x : Tm, tsum A hs ((addChild f y.t x.t).map fun z =>
        (⟨y.q * x.q * z.q, y.e1 + x.e1 + z.e1, y.e2 + x.e2 + z.e2, y.e3 + x.e3 + z.e3, z.t⟩ : Tm)) i =
        (∑ j, A i j * tval A hs y j) * tval A hs x i := fun y x => by
      have h2 := addChild_sound hs hf.expl hf y.t x.t i
      rw [tsum] at h2 ⊢
      have h3 : ∑ j, A i j * tval A hs y j = (y.q : K) * mval A hs y.e1 y.e2 y.e3 * ∑ j, A i j * nst A y.t j := by
        rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun j _ => by rw [tval]; ring
      rw [h3, tval, mul_mul_mul_comm, mul_comm (∑ j, A i j * nst A y.t j), ← h2, List.map_map, ← List.sum_map_mul_left]
      congr 1; apply List.map_congr_left; intro z _
      simp only [Function.comp_apply, tval, mval_add]; push_cast; ring
    have h4 : ∀ (l : List Tm) (j : Fin s), tsum A hs l j = (l.map fun y => tval A hs y j).sum := fun _ _ => rfl
    have h5 : ∀ l : List Tm, ∑ j, A i j * tsum A hs l j = (l.map fun y => ∑ j, A i j * tval A hs y j).sum := by
      intro l
      induction l with
      | nil => simp [tsum]
      | cons y l ih =>
        rw [List.map_cons, List.sum_cons, ← ih, ← Finset.sum_add_distrib]
        exact Finset.sum_congr rfl fun j _ => by rw [tsum_cons]; ring
    have h6 : ∀ (l : List Tm) (g : Tm → List Tm), tsum A hs (l.flatMap g) i = (l.map fun y => tsum A hs (g y) i).sum :=
      fun l g => sum_map_flatMap l g _
    rw [h6, h5, ← List.sum_map_mul_right]
    congr 1; apply List.map_congr_left; intro y _
    rw [h6, h4, ← List.sum_map_mul_left]
    congr 1; apply List.map_congr_left; intro x _
    exact h1 y x
end

/-- The simplification `a₂₁ c₁ = c₂²/2` of coefficients. -/
theorem norm_sound (hf : Simplifies f A b) (x : Tm) :
    ((x.norm f).q : K) * mval A hs (x.norm f).e1 (x.norm f).e2 (x.norm f).e3 = (x.q : K) * mval A hs x.e1 x.e2 x.e3 := by
  rw [Tm.norm]
  cases h2 : f.c2 with
  | false => rfl
  | true =>
    have hC := (hf.c2 h2).1 (i2 hs) (by simp [i2])
    rw [sum_stage2 hs hf.expl, absc_stage0 hs hf.expl, mul_zero, zero_add] at hC
    rw [Bool.cond_true, Tm.simp]
    simp only
    obtain ⟨r1, h1⟩ : ∃ r, x.e1 = min x.e1 x.e3 + r := ⟨x.e1 - min x.e1 x.e3, by omega⟩
    obtain ⟨r3, h3⟩ : ∃ r, x.e3 = min x.e1 x.e3 + r := ⟨x.e3 - min x.e1 x.e3, by omega⟩
    generalize min x.e1 x.e3 = k at h1 h3
    rw [h1, h3, Nat.add_sub_cancel_left, Nat.add_sub_cancel_left]
    simp only [mval, pow_add, pow_mul]
    have h4 : absc A (i2 hs) ^ 2 = 2 * (A (i2 hs) (i1 hs) * absc A (i1 hs)) := by rw [hC]; ring
    rw [h4, mul_pow, mul_pow]
    have h5 : (2 : K) ^ k ≠ 0 := pow_ne_zero _ two_ne_zero
    push_cast; field_simp

omit [CharZero K] in
theorem nPhi_leaves (a : ℕ) : nPhi A b (.N a []) = ∑ i, b i * absc A i ^ a :=
  Finset.sum_congr rfl fun i _ => by rw [nst_N, nstL_nil, mul_one]

omit [CharZero K] in
theorem nPhi_child (d : NTree) : nPhi A b (.N 0 [d]) = ∑ i, b i * ∑ j, A i j * nst A d j :=
  Finset.sum_congr rfl fun i _ => by rw [nst_N, nstL_cons, nstL_nil, mul_one, pow_zero, one_mul]

/-- The rules at the root. -/
theorem rootNf_sound (hf : Simplifies f A b) : ∀ (n : ℕ) (x : NTree),
    ((rootNf f n x).map fun p => (p.1 : K) * nPhi A b p.2).sum = nPhi A b x
  | 0, x => by simp [rootNf]
  | n + 1, x => by
    unfold rootNf
    split
    · rename_i h2
      refine (Finset.sum_eq_zero fun i _ => ?_).symm
      rw [nst_E1]
      split_ifs with hi
      · rw [(hf.c2 h2).2 i hi, zero_mul]
      · rw [mul_zero]
    · rename_i h2
      refine (Finset.sum_eq_zero fun i _ => ?_).symm
      rw [nst_E2]
      split_ifs with hi
      · rw [(hf.col2 h2).2 i hi, zero_mul]
      · rw [mul_zero]
    · rename_i h1
      have h := sum_D1 ((hf.d1 h1).one le_rfl) fun _ => 1
      simp only [mul_one, sum_row_eq] at h
      simp only [List.map_cons, List.map_nil, List.sum_cons, List.sum_nil, nPhi_leaves, pow_zero, pow_one, mul_one]
      have h3 : ∑ j, b j * (1 - absc A j) = ∑ i, b i - ∑ i, b i * absc A i := by
        rw [← Finset.sum_sub_distrib]; exact Finset.sum_congr rfl fun i _ => by ring
      rw [h3] at h
      push_cast; linear_combination -(1/2 : K) * h
    · rename_i h1 h2
      have hD := sum_D1 ((hf.d1 h1).one le_rfl)
      have h := hD fun _ => 1
      have h' := hD fun j => absc A j
      simp only [mul_one, sum_row_eq] at h
      simp only [List.map_cons, List.map_nil, List.sum_cons, List.sum_nil, nPhi_leaves, pow_zero, mul_one]
      have h3 : ∑ j, b j * (1 - absc A j) = ∑ i, b i - ∑ i, b i * absc A i := by
        rw [← Finset.sum_sub_distrib]; exact Finset.sum_congr rfl fun i _ => by ring
      have h4 : ∑ j, b j * (1 - absc A j) * absc A j = ∑ i, b i * absc A i - ∑ i, b i * absc A i ^ 2 := by
        rw [← Finset.sum_sub_distrib]; exact Finset.sum_congr rfl fun i _ => by ring
      have h5 : ∑ i, b i * ∑ j, A i j * absc A j = (∑ i, b i * absc A i ^ 2) / 2 := by
        rw [Finset.sum_div]
        refine Finset.sum_congr rfl fun i _ => ?_
        by_cases hi : i.val = 1
        · rw [(hf.c2 h2).2 i hi]; ring
        · rw [(hf.c2 h2).1 i hi]; ring
      rw [h3] at h; rw [h4, h5] at h'
      push_cast; linear_combination -(1/3 : K) * h - (2/3 : K) * h'
    · rename_i h1 h2 hc3
      have hD := sum_D1 ((hf.d1 h1).one le_rfl)
      have h := hD fun _ => 1
      have h' := hD fun j => absc A j
      have h'' := hD fun j => absc A j ^ 2
      simp only [mul_one, sum_row_eq] at h
      simp only [List.map_cons, List.map_nil, List.sum_cons, List.sum_nil, nPhi_leaves, pow_zero, mul_one]
      have h3 : ∑ j, b j * (1 - absc A j) = ∑ i, b i - ∑ i, b i * absc A i := by
        rw [← Finset.sum_sub_distrib]; exact Finset.sum_congr rfl fun i _ => by ring
      have h4 : ∑ j, b j * (1 - absc A j) * absc A j = ∑ i, b i * absc A i - ∑ i, b i * absc A i ^ 2 := by
        rw [← Finset.sum_sub_distrib]; exact Finset.sum_congr rfl fun i _ => by ring
      have h4' : ∑ j, b j * (1 - absc A j) * absc A j ^ 2 = ∑ i, b i * absc A i ^ 2 - ∑ i, b i * absc A i ^ 3 := by
        rw [← Finset.sum_sub_distrib]; exact Finset.sum_congr rfl fun i _ => by ring
      have h5 : ∑ i, b i * ∑ j, A i j * absc A j = (∑ i, b i * absc A i ^ 2) / 2 := by
        rw [Finset.sum_div]
        refine Finset.sum_congr rfl fun i _ => ?_
        by_cases hi : i.val = 1
        · rw [(hf.c2 h2).2 i hi]; ring
        · rw [(hf.c2 h2).1 i hi]; ring
      have h6 : ∑ i, b i * ∑ j, A i j * absc A j ^ 2 = (∑ i, b i * absc A i ^ 3) / 3 := by
        rw [Finset.sum_div]
        refine Finset.sum_congr rfl fun i _ => ?_
        by_cases hi : i.val = 1
        · rw [(hf.c2 h2).2 i hi]; ring
        · rw [hf.c3 hc3 i hi]; ring
      rw [h3] at h; rw [h4, h5] at h'; rw [h4', h6] at h''
      push_cast; linear_combination -(1/4 : K) * h - (1/2 : K) * h' - (3/4 : K) * h''
    · rename_i h1 h2
      rw [nPhi_child, sum_D1 ((hf.d1 h1).one le_rfl)]
      refine (Finset.sum_eq_zero fun i _ => ?_).symm
      rw [nst_E1]
      split_ifs with hi
      · rw [(hf.c2 h2).2 i hi]; ring
      · rw [mul_zero]
    · rename_i h1 h2
      rw [nPhi_child, sum_D1 ((hf.d1 h1).one le_rfl)]
      refine (Finset.sum_eq_zero fun i _ => ?_).symm
      rw [nst_E2]
      split_ifs with hi
      · rw [(hf.col2 h2).2 i hi]; ring
      · rw [mul_zero]
    · rename_i a ds h1
      have h3 := rootNf_sound hf n (.N a ds)
      have h4 := rootNf_sound hf n (.N (a + 1) ds)
      rw [nPhi_child, sum_D1 ((hf.d1 h1).one le_rfl), List.map_append, List.sum_append, h3, List.map_map]
      have h5 : ((rootNf f n (.N (a + 1) ds)).map
          ((fun p : ℚ × NTree => (p.1 : K) * nPhi A b p.2) ∘ fun p => (-p.1, p.2))).sum = -nPhi A b (.N (a + 1) ds) := by
        rw [← h4, neg_eq_neg_one_mul, ← List.sum_map_mul_left]
        congr 1; apply List.map_congr_left; intro p _
        simp only [Function.comp_apply]; push_cast; ring
      rw [h5, nPhi, nPhi, ← sub_eq_add_neg, ← Finset.sum_sub_distrib]
      exact Finset.sum_congr rfl fun i _ => by rw [nst_N, nst_N, pow_succ]; ring
    · simp

/-! ### Linear combinations -/

mutual
theorem code_inj : ∀ {t u : NTree}, t.code = u.code → t = u
  | .N a ds, .N a' ds', h => by
    rw [NTree.code, NTree.code] at h
    obtain ⟨h1, h2⟩ := mix_inj (Nat.eq_of_mul_eq_mul_left (by norm_num) h)
    rw [h1, codeL_inj h2]
  | .N a ds, .E1, h => by rw [NTree.code, NTree.code] at h; omega
  | .N a ds, .E2, h => by rw [NTree.code, NTree.code] at h; omega
  | .E1, .N a ds, h => by rw [NTree.code, NTree.code] at h; omega
  | .E2, .N a ds, h => by rw [NTree.code, NTree.code] at h; omega
  | .E1, .E1, _ => rfl
  | .E2, .E2, _ => rfl
  | .E1, .E2, h => by rw [NTree.code, NTree.code] at h; omega
  | .E2, .E1, h => by rw [NTree.code, NTree.code] at h; omega
theorem codeL_inj : ∀ {ts us : List NTree}, codeL ts = codeL us → ts = us
  | [], [], _ => rfl
  | [], u :: us, h => by rw [codeL, codeL] at h; exact absurd h.symm (mix_ne_zero _ _)
  | t :: ts, [], h => by rw [codeL, codeL] at h; exact absurd h (mix_ne_zero _ _)
  | t :: ts, u :: us, h => by
    rw [codeL, codeL] at h
    obtain ⟨h1, h2⟩ := mix_inj h
    rw [code_inj h1, codeL_inj h2]
end

theorem code_ne_zero : ∀ t : NTree, t.code ≠ 0
  | .N a ds => by rw [NTree.code]; have := mix_ne_zero a (codeL ds); omega
  | .E1 => by rw [NTree.code]; omega
  | .E2 => by rw [NTree.code]; omega

omit [CharZero K] in
/-- The values of the atoms, as a function of their codes. -/
theorem exists_val (A : Fin s → Fin s → K) (b : Fin s → K) :
    ∃ val : ℕ → K, val 0 = 1 ∧ ∀ t : NTree, val t.code = nPhi A b t := by
  classical
  refine ⟨fun k => if k = 0 then 1 else if h : ∃ t : NTree, t.code = k then nPhi A b h.choose else 0, ite_eq_left rfl,
    fun t => ?_⟩
  have h : ∃ t' : NTree, t'.code = t.code := ⟨t, rfl⟩
  simp only [code_ne_zero, ite_false, h, dite_true]
  rw [code_inj h.choose_spec]

/-- Value of a term of a linear combination. -/
def lval (A : Fin s → Fin s → K) (hs : 3 ≤ s) (val : ℕ → K) (x : LTm) : K :=
  (x.q : K) * mval A hs x.e1 x.e2 x.e3 * val x.k

/-- Value of a linear combination. -/
def lsum (A : Fin s → Fin s → K) (hs : 3 ≤ s) (val : ℕ → K) (l : List LTm) : K := (l.map (lval A hs val)).sum

variable (val : ℕ → K)

omit [CharZero K] in
theorem lsum_cons (x : LTm) (l : List LTm) : lsum A hs val (x :: l) = lval A hs val x + lsum A hs val l := by
  simp [lsum]

theorem addT_sound (x : LTm) : ∀ l, lsum A hs val (addT x l) = lval A hs val x + lsum A hs val l
  | [] => by simp [addT, lsum]
  | y :: l => by
    rw [addT, cond_beq]
    split_ifs with h
    · obtain ⟨h1, h2⟩ := mix_inj h
      obtain ⟨h3, h4⟩ := mix_inj h2
      obtain ⟨h5, h6⟩ := mix_inj h4
      have h7 : lval A hs val x + lval A hs val y = ((x.q + y.q : ℚ) : K) * mval A hs y.e1 y.e2 y.e3 * val y.k := by
        rw [lval, lval, h1, h3, h5, h6]; push_cast; ring
      rw [lsum_cons, ← add_assoc, h7]
      cases h8 : (x.q + y.q == 0) with
      | true =>
        have h9 : x.q + y.q = 0 := eq_of_beq h8
        simp only [h9, beq_self_eq_true, Bool.cond_true]; simp
      | false => simp only [h8, Bool.cond_false]; rw [lsum_cons, lval]
    · cases Nat.ble x.key y.key
      · rw [Bool.cond_false, lsum_cons, addT_sound x l, lsum_cons]; ring
      · rw [Bool.cond_true, lsum_cons]

theorem addL_sound (r : ℚ) (e1 e2 e3 : ℕ) : ∀ l acc, lsum A hs val (addL r e1 e2 e3 l acc) =
    r * mval A hs e1 e2 e3 * lsum A hs val l + lsum A hs val acc
  | [], acc => by simp [addL, lsum]
  | x :: l, acc => by
    rw [addL, addL_sound r e1 e2 e3 l, addT_sound, lsum_cons, lval, lval, mval_add]; push_cast; ring

theorem foldr_addT_sound : ∀ l : List LTm, lsum A hs val (l.foldr addT []) = (l.map (lval A hs val)).sum
  | [] => rfl
  | x :: l => by rw [List.foldr_cons, addT_sound, foldr_addT_sound l, List.map_cons, List.sum_cons]

/-- `nfU` computes elementary weights. -/
theorem nfU_sound (hf : Simplifies f A b) {val : ℕ → K} (hval : ∀ t : NTree, val t.code = nPhi A b t) (t : RTree) :
    lsum A hs val (nfU f t) = Phi A b t := by
  rw [nfU, foldr_addT_sound, sum_map_flatMap]
  have h1 : ∀ x : Tm, (((rootNf f 12 x.t).map fun p =>
      (⟨p.2.code, (x.norm f).e1, (x.norm f).e2, (x.norm f).e3, (x.norm f).q * p.1⟩ : LTm)).map (lval A hs val)).sum =
      ∑ i, b i * tval A hs x i := fun x => by
    rw [List.map_map]
    have h2 : ∑ i, b i * tval A hs x i = (x.q : K) * mval A hs x.e1 x.e2 x.e3 * nPhi A b x.t := by
      rw [nPhi, Finset.mul_sum]; exact Finset.sum_congr rfl fun i _ => by rw [tval]; ring
    rw [h2, ← norm_sound hs hf, ← rootNf_sound hf 12 x.t, ← List.sum_map_mul_left]
    congr 1; apply List.map_congr_left; intro p _
    simp only [Function.comp_apply, lval, hval]; push_cast; ring
  simp only [h1]
  have h3 : ∀ l : List Tm, (l.map fun x => ∑ i, b i * tval A hs x i).sum = ∑ i, b i * tsum A hs l i := by
    intro l
    induction l with
    | nil => simp [tsum]
    | cons x l ih =>
      rw [List.map_cons, List.sum_cons, ih, ← Finset.sum_add_distrib]
      exact Finset.sum_congr rfl fun i _ => by rw [tsum_cons]; ring
  rw [h3, Phi]
  exact Finset.sum_congr rfl fun i _ => by rw [nfStage_sound hs hf]

/-! ### Elimination -/

theorem elimOne_sound {B : List LTm} (hB : lsum A hs val B = 0) (y : LTm) : ∀ l acc,
    lsum A hs val (elimOne y B l acc) = lsum A hs val acc
  | [], acc => rfl
  | x :: l, acc => by
    rw [elimOne]
    cases divides y x
    · rw [Bool.cond_false, elimOne_sound hB y l]
    · rw [Bool.cond_true, elimOne_sound hB y l, addL_sound, hB, mul_zero, zero_add]

theorem reduce_sound : ∀ (T : List (LTm × List LTm)), (∀ p ∈ T, lsum A hs val p.2 = 0) → ∀ E,
    lsum A hs val (reduce T E) = lsum A hs val E
  | [], _, E => rfl
  | (y, B) :: T, hT, E => by
    rw [reduce, reduce_sound T fun p hp => hT p (List.mem_cons_of_mem _ hp)]
    exact elimOne_sound hs val (hT (y, B) List.mem_cons_self) y E E

theorem triang_sound : ∀ (Bs : List (List LTm)) (acc T : List (LTm × List LTm)), (∀ B ∈ Bs, lsum A hs val B = 0) →
    (∀ p ∈ acc, lsum A hs val p.2 = 0) → triang Bs acc = some T → ∀ p ∈ T, lsum A hs val p.2 = 0
  | [], acc, T, _, hacc, h => by
    rw [triang, Option.some.injEq] at h; subst h; exact hacc
  | B :: Bs, acc, T, hB, hacc, h => by
    have h1 : lsum A hs val (reduce acc B) = 0 := by rw [reduce_sound hs val acc hacc]; exact hB B List.mem_cons_self
    unfold triang at h
    simp only at h
    split at h
    · exact absurd h (by simp)
    · refine triang_sound Bs _ T (fun B hB' => hB B (List.mem_cons_of_mem _ hB')) (fun p hp => ?_) h
      rcases List.mem_append.1 hp with hp | hp
      · exact hacc p hp
      · rw [List.mem_singleton.1 hp]; exact h1

theorem isZero_sound {T : List (LTm × List LTm)} (hT : ∀ p ∈ T, lsum A hs val p.2 = 0) {E : List LTm}
    (h : isZero T E = true) : lsum A hs val E = 0 := by
  rw [← reduce_sound hs val T hT E]
  unfold isZero at h
  split at h
  · rename_i h1; rw [h1]; rfl
  · exact absurd h (by simp)

end Sound

/-! ## The conditions as affine functions of the elementary weights -/

section Affine
open Table
variable {K : Type*} [Field K]

/-- Value of the atom of an affine function: `0` stands for the constant, `i + 1` for `u i`. -/
def apt (u : ℕ → K) : ℕ → K
  | 0 => 1
  | i + 1 => u i

/-- Value of an affine function. -/
def aval (u : ℕ → K) (l : Aff) : K := (l.map fun p => (p.2 : K) * apt u p.1).sum

theorem aval_cons (u : ℕ → K) (p : ℕ × ℚ) (l : Aff) : aval u (p :: l) = p.2 * apt u p.1 + aval u l := by simp [aval]

variable [CharZero K]

theorem addA_sound (u : ℕ → K) (k : ℕ) (q : ℚ) : ∀ l, aval u (addA k q l) = q * apt u k + aval u l
  | [] => by simp [addA, aval]
  | (k', q') :: l => by
    rw [addA, cond_beq]
    split_ifs with h
    · subst h
      cases h8 : (q + q' == 0) with
      | true =>
        have h9 : q + q' = 0 := eq_of_beq h8
        have h10 : (q : K) + q' = 0 := by exact_mod_cast h9
        simp only [h9, beq_self_eq_true, Bool.cond_true]; rw [aval_cons]
        linear_combination -(apt u k) * h10
      | false => simp only [h8, Bool.cond_false]; rw [aval_cons, aval_cons]; push_cast; ring
    · cases Nat.ble k k'
      · rw [Bool.cond_false, aval_cons, addA_sound u k q l, aval_cons]; ring
      · rw [Bool.cond_true, aval_cons, aval_cons]

theorem addAff_sound (u : ℕ → K) (r : ℚ) : ∀ l acc, aval u (addAff r l acc) = r * aval u l + aval u acc
  | [], acc => by simp [addAff, aval]
  | (k, q) :: l, acc => by rw [addAff, addAff_sound u r l, addA_sound, aval_cons]; push_cast; ring

theorem monoAff_sound {u v : ℕ → K} {V : List Aff} (h0 : v 0 = 1) (hV : ∀ (j : ℕ) a, V[j]? = some a → aval u a = v j) :
    ∀ (l : List (ℕ × ℕ)) (r : Aff), monoAff V l = some r → aval u r = (l.map fun p => v p.1 ^ p.2).prod
  | [], r, h => by
    rw [monoAff, Option.some.injEq] at h; subst h; simp [aval, apt]
  | (j, k) :: l, r, h => by
    unfold monoAff at h
    split at h
    · rename_i a r' ha hr'
      have h1 := hV j a ha
      have h2 := monoAff_sound h0 hV l r' hr'
      rw [List.map_cons, List.prod_cons, ← h2]
      cases h3 : (Nat.beq k 0 || Nat.beq j 0) with
      | true =>
        rw [h3, Bool.cond_true, Option.some.injEq] at h
        subst h
        rw [Bool.or_eq_true] at h3
        rcases h3 with h3 | h3
        · rw [Nat.eq_of_beq_eq_true h3]; simp
        · rw [Nat.eq_of_beq_eq_true h3]; simp [h0]
      | false =>
        rw [h3, Bool.cond_false] at h
        have hk : k ≠ 0 := by rintro rfl; simp at h3
        split at h
        · rw [Option.some.injEq] at h; subst h
          rw [← h1]; simp [aval, hk]
        · rw [Option.some.injEq] at h; subst h; simp [aval]
        · rw [Option.some.injEq] at h; subst h
          rw [addAff_sound, h1]; simp [aval, apt]; ring
        · exact absurd h (by simp)
    · exact absurd h (by simp)

theorem subTerms_sound {u v : ℕ → K} {V : List Aff} (h0 : v 0 = 1) (hV : ∀ (j : ℕ) a, V[j]? = some a → aval u a = v j) :
    ∀ (l : List Term) (acc r : Aff), subTerms V l acc = some r →
      aval u r = aval u acc - (l.map fun t => termVal t v).sum
  | [], acc, r, h => by rw [subTerms, Option.some.injEq] at h; subst h; simp
  | t :: l, acc, r, h => by
    unfold subTerms at h
    split at h
    · exact absurd h (by simp)
    · rename_i r' hr'
      rw [subTerms_sound h0 hV l _ r h, addAff_sound, monoAff_sound h0 hV _ _ hr', List.map_cons, List.sum_cons, termVal]
      push_cast; ring

variable {s : ℕ} {A : Fin s → Fin s → K} {b : Fin s → K} {p : ℕ}

theorem tree_zero : tree 0 = leaf := rfl

theorem affV_sound (hp : 1 ≤ p) (H : HasOrder A b p) {V : List Aff} {i : ℕ} (hi : i < 200)
    (hV : ∀ (j : ℕ) a, V[j]? = some a → aval (fun i => Phi A b (tree i)) a = modified (Phi A b) (tree j)) {a : Aff}
    (h : affV p V i = some a) : aval (fun i => Phi A b (tree i)) a = modified (Phi A b) (tree i) := by
  have h1 : modified (Phi A b) (tree 0) = 1 := by
    rw [tree_zero, modified_leaf, H leaf (by rw [order_leaf]; exact hp)]; simp
  rw [affV, cond_beq] at h
  split_ifs at h with h0
  · subst h0; rw [Option.some.injEq] at h; subst h; rw [h1]; simp [aval, apt]
  · cases h2 : Nat.ble (Table.rec i).order p with
    | true =>
      rw [h2, Bool.cond_true, Option.some.injEq] at h; subst h
      have h3 := (tables_scalars hi).1
      rw [modified_of_hasOrder H (by rw [h3]; exact Nat.le_of_ble_eq_true h2), unit, ite_eq_right]
      · rfl
      · intro h4
        refine h0 (tree_key_inj hi (by norm_num) ?_)
        rw [eq_leaf_of_order h4, tree_zero]
    | false =>
      rw [h2, Bool.cond_false] at h
      rw [subTerms_sound (v := fun j => modified (Phi A b) (tree j)) h1 hV _ _ _ h,
        tables_modEq_sound hi (Phi_invariant A b)]
      simp [aval, apt]

theorem tabV_sound (hp : 1 ≤ p) (H : HasOrder A b p) : ∀ (n : ℕ), n ≤ 200 → ∀ V, tabV p n = some V → V.length = n ∧
    ∀ (j : ℕ) a, V[j]? = some a → aval (fun i => Phi A b (tree i)) a = modified (Phi A b) (tree j)
  | 0, _, V, h => by rw [tabV, Option.some.injEq] at h; subst h; simp
  | n + 1, hn, V, h => by
    unfold tabV at h
    split at h
    · exact absurd h (by simp)
    · rename_i V' hV'
      obtain ⟨hl, ih⟩ := tabV_sound hp H n (by omega) V' hV'
      split at h
      · exact absurd h (by simp)
      · rename_i a ha
        rw [Option.some.injEq] at h; subst h
        refine ⟨by simp [hl], fun j a' hj => ?_⟩
        rcases lt_trichotomy j n with h1 | h1 | h1
        · rw [List.getElem?_append_left (by omega)] at hj; exact ih j a' hj
        · subst h1
          rw [List.getElem?_append_right (by omega), hl, Nat.sub_self] at hj
          simp only [List.getElem?_cons_zero, Option.some.injEq] at hj
          subst hj; exact affV_sound hp H (by omega) ih ha
        · rw [List.getElem?_eq_none (by simp [hl]; omega)] at hj; exact absurd hj (by simp)

theorem rowAff_sound {u v : ℕ → K} {V : List Aff} (hV : ∀ (j : ℕ) a, V[j]? = some a → aval u a = v j) :
    ∀ (l : List (ℕ × ℤ)) (r : Aff), rowAff V l = some r →
      aval u r = (l.map fun p => (p.2 : K) * (v p.1 / (Table.rec p.1).sigma)).sum
  | [], r, h => by rw [rowAff, Option.some.injEq] at h; subst h; simp [aval]
  | (i, c) :: l, r, h => by
    unfold rowAff at h
    split at h
    · rename_i a r' ha hr'
      rw [Option.some.injEq] at h; subst h
      rw [addAff_sound, hV i a ha, rowAff_sound hV l r' hr', List.map_cons, List.sum_cons]; push_cast; ring
    · exact absurd h (by simp)

theorem clAff_sound (u : ℕ → K) (i : ℕ) : aval u (clAff i) = u i - ((Table.rec i).gamma : K)⁻¹ := by
  simp only [clAff, aval, apt, List.map_cons, List.map_nil, List.sum_cons, List.sum_nil]; push_cast; ring

variable {f : Flags} (hs : 3 ≤ s) {val : ℕ → K}

theorem nfAff_sound (hf : Simplifies f A b) (hv0 : val 0 = 1) (hval : ∀ t : NTree, val t.code = nPhi A b t)
    {U : List (List LTm)} (hU : ∀ (i : ℕ) x, U[i]? = some x → lsum A hs val x = Phi A b (tree i)) :
    ∀ l : Aff, lsum A hs val (nfAff f U l) = aval (fun i => Phi A b (tree i)) l
  | [] => by rw [nfAff]; rfl
  | (0, q) :: l => by
    rw [nfAff, addT_sound, nfAff_sound hf hv0 hval hU l, aval_cons, lval, hv0]; simp [mval, apt]
  | (i + 1, q) :: l => by
    have h1 : mval A hs 0 0 0 = 1 := by simp [mval]
    unfold nfAff
    split
    · rename_i x hx
      rw [addL_sound, nfAff_sound hf hv0 hval hU l, aval_cons, hU i x hx, h1, mul_one]; rfl
    · rw [addL_sound, nfAff_sound hf hv0 hval hU l, aval_cons, nfU_sound hs hf hval, h1, mul_one]; rfl

/-- **Soundness of the reduction.** If the kernel accepts `checkReduction f p q basis`, then the basis equations (as
affine functions `B` of the elementary weights) imply classical order `p` and energy-preserving order `q`, for all
explicit methods, with any number `s ≥ 3` of stages, that satisfy the simplifying assumptions `f`. -/
theorem reduction_sound {q : ℕ} {basis : List Eqn} (h : checkReduction f p q basis = true) {B : List Aff}
    (hB : basisAff p q basis = some B) (hs : 3 ≤ s) (hf : Simplifies f A b)
    (h0 : ∀ a ∈ B, aval (fun i => Phi A b (tree i)) a = 0) : HasOrder A b p ∧ HasEnergyOrder A b q := by
  obtain ⟨val, hv0, hval⟩ := exists_val A b
  rw [checkReduction] at h
  simp only [Bool.and_eq_true] at h
  obtain ⟨hp, hpq, hq, hn, h⟩ := h
  replace hp := Nat.le_of_ble_eq_true hp
  replace hpq := Nat.le_of_ble_eq_true hpq
  replace hq := Nat.le_of_ble_eq_true hq
  replace hn := Nat.le_of_ble_eq_true hn
  have hU : ∀ (i : ℕ) x, ((List.range (numTrees q)).map fun i => nfU f (tree i))[i]? = some x →
      lsum A hs val x = Phi A b (tree i) := fun i x hx => by
    rw [List.getElem?_map] at hx
    obtain ⟨j, hj, rfl⟩ := Option.map_eq_some_iff.1 hx
    obtain ⟨hj1, hj2⟩ := List.getElem?_eq_some_iff.1 hj
    rw [List.getElem_range] at hj2; subst hj2
    exact nfU_sound hs hf hval _
  generalize (List.range (numTrees q)).map (fun i => nfU f (tree i)) = U at h hU
  have hnf := nfAff_sound hs hf hv0 hval hU
  rw [basisAff] at hB
  split at h
  · exact absurd h (by simp)
  · rename_i V hV
    rw [hV] at hB; simp only at hB
    rw [hB] at h; simp only at h
    split at h
    · exact absurd h (by simp)
    · rename_i T hT
      have hT0 : ∀ p ∈ T, lsum A hs val p.2 = 0 := by
        refine triang_sound hs val _ [] T (fun x hx => ?_) (by simp) hT
        obtain ⟨a, ha, rfl⟩ := List.mem_map.1 hx
        rw [hnf, h0 a ha]
      rw [Bool.and_eq_true] at h
      have H : HasOrder A b p := by
        rw [hasOrder_iff_table (hpq.trans hq)]
        intro i hi ho
        have h1 := allB_iff.1 h.1 i (List.mem_range.2 hi)
        rw [Nat.ble_eq_true_of_le ho, Bool.cond_true] at h1
        have h2 := isZero_sound hs val hT0 h1
        rw [hnf, clAff_sound] at h2
        exact sub_eq_zero.1 h2
      refine ⟨H, (hasEnergyOrder_iff_table hq).2 ⟨fun _ => ?_, fun r h2 hr row hrow => ?_⟩⟩
      · rw [H leaf (by rw [order_leaf]; exact hp)]; simp
      · have h1 := allB_iff.1 (allB_iff.1 h.2 r (List.mem_range.2 (by omega))) row hrow
        split at h1
        · exact absurd h1 (by simp)
        · rename_i a ha
          have h3 := isZero_sound hs val hT0 h1
          rwa [hnf, rowAff_sound (tabV_sound hp H _ hn V hV).2 row a ha] at h3

end Affine

end PepRK

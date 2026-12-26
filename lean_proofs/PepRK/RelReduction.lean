import PepRK.Relation

/-!
# Linear relations together with simplifying assumptions

`PepRK/Normal.lean` rewrites elementary weights to a normal form under the simplifying assumptions `C(2)`, `D(1)`, etc.
Here this is combined with the relations of `PepRK/Relation.lean`: the checker `checkRelReduction` decides whether

* some classical conditions (`cls`) and free trees (`pairs`), and
* products of relations between stage functions (`steps`)

imply classical order `p` and `E(T) = 0` for all free trees of the table up to order `q`, for all methods that satisfy
the simplifying assumptions.  Its soundness is `relReduction_sound`.  It is used for the methods `PEP(10,4,8)` and
`PEP(10,5,8)`, whose order conditions are dependent although all simplifying assumptions are used.
-/

namespace PepRK
open RTree Table

/-- A polynomial of degree one as an affine function of the elementary weights. -/
def affOfPoly : Poly → Option Aff
  | [] => some []
  | ([], q) :: a => (match affOfPoly a with
    | some r => some (addA 0 q r)
    | none => none)
  | ([i], q) :: a => (match affOfPoly a with
    | some r => some (addA (i + 1) q r)
    | none => none)
  | (_ :: _ :: _, _) :: _ => none

/-- `E(T)` as an affine function of the elementary weights, for a method of classical order `p`. -/
def pairAff (p x y : Nat) : Option Aff :=
  match pairC p x y with
  | some a => affOfPoly a
  | none => none

/-- Normal form of `E(T)`; `U` contains the normal forms of the elementary weights. -/
def pairNf (f : Flags) (p : Nat) (U : List (List LTm)) (x y : Nat) : Option (List LTm) :=
  match pairAff p x y with
  | some a => some (nfAff f U a)
  | none => none

/-- Does `E(T) = 0` follow from the equations `T`? -/
def zeroPair (f : Flags) (p : Nat) (U : List (List LTm)) (T : List (LTm × List LTm)) (x y : Nat) : Bool :=
  match pairNf f p U x y with
  | some E => isZero T E
  | none => false

/-- Add the equations of free trees to a triangular system. -/
def addPairs (f : Flags) (p : Nat) (U : List (List LTm)) : List (Nat × Nat) → List (LTm × List LTm) →
    Option (List (LTm × List LTm))
  | [], T => some T
  | (x, y) :: l, T => match pairNf f p U x y with
    | none => none
    | some E => match triang [E] T with
      | none => none
      | some T' => addPairs f p U l T'

/-- Run the deduction steps. -/
def deriveNf (f : Flags) (p : Nat) (U : List (List LTm)) (Rs : List RelInfo) : List RStep →
    List (LTm × List LTm) → Option (List (LTm × List LTm))
  | [], T => some T
  | st :: l, T => match stepPair (zeroPair f p U T) Rs st with
    | none => none
    | some t => match addPairs f p U [t] T with
      | none => none
      | some T' => deriveNf f p U Rs l T'

/-- The normal forms of the elementary weights of the trees up to order `q`. -/
def nfTable (f : Flags) (q : Nat) : List (List LTm) := (List.range (numTrees q)).map fun i => nfU f (tree i)

/-- The checker. -/
def checkRelReduction (f : Flags) (p q : Nat) (cls : List Nat) (pairs : List (Nat × Nat)) (Rs : List RelInfo)
    (steps : List RStep) : Bool :=
  let U := nfTable f q
  Nat.ble 2 p && (Nat.ble p 8 && (Nat.ble q 8 &&
  match triang (cls.map fun i => nfAff f U (clAff i)) [] with
  | none => false
  | some T₀ =>
    allB (fun i => bif Nat.ble (rec i).order p then isZero T₀ (nfAff f U (clAff i)) else true) (List.range 200) &&
    match addPairs f p U pairs T₀ with
    | none => false
    | some T₁ => match deriveNf f p U Rs steps T₁ with
      | none => false
      | some T => allB (fun st => bif Nat.ble st.r q then zeroPair f p U T st.x st.y else true) (bridgeOf p)))

/-! ## Soundness -/

section Sound
variable {K : Type*} [Field K] [CharZero K] {s : ℕ} {A : Fin s → Fin s → K} {b : Fin s → K} {p : ℕ}

theorem affOfPoly_sound (u : ℕ → K) : ∀ (a : Poly) (r : Aff), affOfPoly a = some r → aval u r = Poly.pval u a
  | [], r, h => by rw [affOfPoly, Option.some.injEq] at h; subst h; rfl
  | ([], q) :: a, r, h => by
    rw [affOfPoly] at h
    split at h
    · rename_i r' hr'
      rw [Option.some.injEq] at h; subst h
      rw [addA_sound, affOfPoly_sound u a r' hr', Poly.pval_cons]; simp [apt]
    · exact absurd h (by simp)
  | ([i], q) :: a, r, h => by
    rw [affOfPoly] at h
    split at h
    · rename_i r' hr'
      rw [Option.some.injEq] at h; subst h
      rw [addA_sound, affOfPoly_sound u a r' hr', Poly.pval_cons]; simp [apt]
    · exact absurd h (by simp)
  | (_ :: _ :: _, _) :: _, r, h => by rw [affOfPoly] at h; exact absurd h (by simp)

variable {f : Flags} (hs : 3 ≤ s) {val : ℕ → K} {U : List (List LTm)}

theorem pairNf_sound (hnf : ∀ l : Aff, lsum A hs val (nfAff f U l) = aval (fun i => Phi A b (tree i)) l)
    (H : HasOrder A b p) {x y : ℕ} {E : List LTm} (h : pairNf f p U x y = some E) :
    lsum A hs val E = epair A b (tree x) (tree y) := by
  rw [pairNf] at h
  split at h
  · rename_i a ha
    rw [Option.some.injEq] at h; subst h
    rw [pairAff] at ha
    split at ha
    · rename_i P hP
      rw [hnf, affOfPoly_sound _ P a ha, pairC_sound H hP]
    · exact absurd ha (by simp)
  · exact absurd h (by simp)

theorem zeroPair_sound (hnf : ∀ l : Aff, lsum A hs val (nfAff f U l) = aval (fun i => Phi A b (tree i)) l)
    (H : HasOrder A b p) {T : List (LTm × List LTm)} (hT : ∀ t ∈ T, lsum A hs val t.2 = 0) {x y : ℕ}
    (h : zeroPair f p U T x y = true) : epair A b (tree x) (tree y) = 0 := by
  rw [zeroPair] at h
  split at h
  · rename_i E hE
    rw [← pairNf_sound hs hnf H hE]; exact isZero_sound hs val hT h
  · exact absurd h (by simp)

theorem addPairs_sound (hnf : ∀ l : Aff, lsum A hs val (nfAff f U l) = aval (fun i => Phi A b (tree i)) l)
    (H : HasOrder A b p) : ∀ (l : List (ℕ × ℕ)) (T T' : List (LTm × List LTm)),
    (∀ t ∈ l, epair A b (tree t.1) (tree t.2) = 0) → (∀ t ∈ T, lsum A hs val t.2 = 0) →
    addPairs f p U l T = some T' → ∀ t ∈ T', lsum A hs val t.2 = 0
  | [], T, T', _, hT, h => by rw [addPairs, Option.some.injEq] at h; subst h; exact hT
  | (x, y) :: l, T, T', hl, hT, h => by
    rw [addPairs] at h
    split at h
    · exact absurd h (by simp)
    · rename_i E hE
      split at h
      · exact absurd h (by simp)
      · rename_i T₁ hT₁
        refine addPairs_sound hnf H l T₁ T' (fun t ht => hl t (by simp [ht])) ?_ h
        refine triang_sound hs val [E] T T₁ (fun B hB => ?_) hT hT₁
        rw [List.mem_singleton.1 hB, pairNf_sound hs hnf H hE]; exact hl (x, y) (by simp)

variable {Rs : List RelInfo} {Xs : List (List (ℕ × K))}

theorem deriveNf_sound (hnf : ∀ l : Aff, lsum A hs val (nfAff f U l) = aval (fun i => Phi A b (tree i)) l)
    (H : HasOrder A b p) (hR : List.Forall₂ (RelOk A b) Rs Xs) : ∀ (l : List RStep) (T T' : List (LTm × List LTm)),
    (∀ t ∈ T, lsum A hs val t.2 = 0) → deriveNf f p U Rs l T = some T' → ∀ t ∈ T', lsum A hs val t.2 = 0
  | [], T, T', hT, h => by rw [deriveNf, Option.some.injEq] at h; subst h; exact hT
  | st :: l, T, T', hT, h => by
    rw [deriveNf] at h
    split at h
    · exact absurd h (by simp)
    · rename_i t ht
      split at h
      · exact absurd h (by simp)
      · rename_i T₁ hT₁
        refine deriveNf_sound hnf H hR l T₁ T' (addPairs_sound hs hnf H [t] T T₁ (fun u hu => ?_) hT hT₁) h
        rw [List.mem_singleton.1 hu]
        exact stepPair_sound hR (fun x y h => zeroPair_sound hs hnf H hT h) ht

include hs in
/-- **Soundness.** If the kernel accepts `checkRelReduction f p q cls pairs Rs steps`, then for every explicit method
with `s ≥ 3` stages that satisfies the simplifying assumptions `f`, the classical conditions `cls`, the equations
`E(T) = 0` for the free trees `pairs`, and relations as described by `Rs` imply classical order `p` and
energy-preserving order `q`. -/
theorem relReduction_sound {q : ℕ} {cls : List ℕ} {pairs : List (ℕ × ℕ)} {steps : List RStep}
    (h : checkRelReduction f p q cls pairs Rs steps = true) (hf : Simplifies f A b)
    (hcl : ∀ i ∈ cls, Phi A b (tree i) = ((Table.rec i).gamma : K)⁻¹)
    (hE : ∀ t ∈ pairs, epair A b (tree t.1) (tree t.2) = 0)
    (hR : HasOrder A b p → List.Forall₂ (RelOk A b) Rs Xs) : HasOrder A b p ∧ HasEnergyOrder A b q := by
  obtain ⟨val, hv0, hval⟩ := exists_val A b
  rw [checkRelReduction] at h
  simp only [Bool.and_eq_true, Nat.ble_eq] at h
  obtain ⟨hp, hp8, hq, h⟩ := h
  have hU : ∀ (i : ℕ) x, (nfTable f q)[i]? = some x → lsum A hs val x = Phi A b (tree i) := fun i x hx => by
    rw [nfTable, List.getElem?_map] at hx
    obtain ⟨j, hj, rfl⟩ := Option.map_eq_some_iff.1 hx
    obtain ⟨hj1, hj2⟩ := List.getElem?_eq_some_iff.1 hj
    rw [List.getElem_range] at hj2; subst hj2
    exact nfU_sound hs hf hval _
  generalize nfTable f q = U at h hU
  have hnf := nfAff_sound hs hf hv0 hval hU
  split at h
  · exact absurd h (by simp)
  · rename_i T₀ hT₀
    have h0 : ∀ t ∈ T₀, lsum A hs val t.2 = 0 := by
      refine triang_sound hs val _ [] T₀ (fun x hx => ?_) (by simp) hT₀
      obtain ⟨i, hi, rfl⟩ := List.mem_map.1 hx
      rw [hnf, clAff_sound, hcl i hi, sub_self]
    rw [Bool.and_eq_true] at h
    have H : HasOrder A b p := by
      rw [hasOrder_iff_table hp8]
      intro i hi ho
      have h1 := allB_iff.1 h.1 i (List.mem_range.2 hi)
      rw [Nat.ble_eq_true_of_le ho, Bool.cond_true] at h1
      have h2 := isZero_sound hs val h0 h1
      rw [hnf, clAff_sound] at h2
      exact sub_eq_zero.1 h2
    refine ⟨H, ?_⟩
    obtain ⟨-, h⟩ := h
    split at h
    · exact absurd h (by simp)
    · rename_i T₁ hT₁
      split at h
      · exact absurd h (by simp)
      · rename_i T hT
        have h2 := deriveNf_sound hs hnf H (hR H) steps T₁ T (addPairs_sound hs hnf H pairs T₀ T₁ hE h0 hT₁) hT
        refine (energyOrder_iff_freeTrees hp H hq).2 fun st hst hr => ?_
        have h1 := allB_iff.1 h st hst
        rw [Nat.ble_eq_true_of_le hr, Bool.cond_true] at h1
        exact zeroPair_sound hs hnf H h2 h1

end Sound
end PepRK

import PepRK.RelArith
import PepRK.Krawczyk
import PepRK.Deformed
import PepRK.RelReduction

/-!
# Soundness of certificates with linear relations

* `RelCert.existsUnique_zero`: if the kernel accepts `RelCert.check`, then the enlarged system (classical conditions,
  relations, and free trees) has exactly one real zero in the box;
* `RelCert.facts_of_zero`: the zero is a tableau together with relations in the sense of `PepRK/Relation.lean`;
* `RelCert.sound`: if moreover the kernel accepts a derivation of all other free trees (`checkDerivation`), then there
  is an explicit Runge-Kutta method with exact real coefficients of the claimed orders;
* `RelCert.sound_deformed`: the same with the deformed pair of `PepRK/Deformed.lean`;
* `RelCert.sound_class`: the same with simplifying assumptions, by means of `PepRK/RelReduction.lean`.
-/

namespace PepRK
open RTree Metric Table

/-! ## Meaning of the evaluators over a commutative ring -/

section Semantics
variable {R : Type*} [CommRing R] {s : ℕ}

theorem vadd_ofFn : ∀ {n : ℕ} (f g : Fin n → R),
    (Ops.ring R).vadd (List.ofFn f) (List.ofFn g) = List.ofFn fun i => f i + g i
  | 0, f, g => by simp [Ops.vadd]
  | n + 1, f, g => by rw [List.ofFn_succ, List.ofFn_succ, List.ofFn_succ, Ops.vadd, vadd_ofFn]; rfl

theorem vsmul_ofFn {n : ℕ} (x : R) (f : Fin n → R) :
    (Ops.ring R).vsmul x (List.ofFn f) = List.ofFn fun i => x * f i := by rw [Ops.vsmul, List.map_ofFn]; rfl

theorem dot_ofFn₂ {n : ℕ} (f g : Fin n → R) : (Ops.ring R).dot (List.ofFn f) (List.ofFn g) = ∑ i, f i * g i := by
  rw [dot_ofFn]; exact Finset.sum_congr rfl fun i _ => by rw [getD_ofFn]

theorem range_map_eq_ofFn {α : Type*} (g : ℕ → α) (n : ℕ) : (List.range n).map g = List.ofFn fun i : Fin n => g i := by
  refine List.ext_getElem (by simp) fun i h1 h2 => ?_
  simp

theorem vecMul_ofFn {A : List (List R)} (hA : A.length = s) (f : Fin s → R) :
    (Ops.ring R).vecMul (List.ofFn f) A = List.ofFn fun i => ∑ j, f j * toMat s A j i := by
  rw [Ops.vecMul, hA, range_map_eq_ofFn]
  congr 1; funext i
  rw [map_eq_ofFn A hA [], dot_ofFn₂]
  exact Finset.sum_congr rfl fun j _ => by rw [ring_zero]; rfl

theorem zeros_eq {A : List (List R)} (hA : A.length = s) : (Ops.ring R).zeros A = List.ofFn fun _ : Fin s => 0 := by
  rw [Ops.zeros, map_eq_ofFn A hA [], ring_zero]

theorem eq_ofFn_toVec {b : List R} (hb : b.length = s) : b = List.ofFn (toVec s b) := by
  have := map_eq_ofFn b hb 0 id
  rwa [List.map_id] at this

theorem lprod_eq {A : List (List R)} (hA : A.length = s) (b : List R) : ∀ cs : List RTree,
    (Ops.ring R).lprod A b cs = (cs.map (Phi (toMat s A) (toVec s b))).prod
  | [] => by rw [Ops.lprod, ring_one]; simp
  | c :: cs => by rw [Ops.lprod, weight_eq hA, lprod_eq hA b cs, List.map_cons, List.prod_cons]; rfl

theorem lroot_eq {A : List (List R)} (hA : A.length = s) (b : List R) (t : RTree) :
    (Ops.ring R).lroot A b t = rootProd (toMat s A) (toVec s b) t := lprod_eq hA b t.children

mutual
theorem lco_eq {A : List (List R)} (hA : A.length = s) {b : List R} (hb : b.length = s) : ∀ t : RTree,
    (Ops.ring R).lco A b t = List.ofFn (coStage (toMat s A) (toVec s b) t)
  | .node cs => by rw [Ops.lco, lcoL_eq hA hb cs, coStage_node]
theorem lcoL_eq {A : List (List R)} (hA : A.length = s) {b : List R} (hb : b.length = s) : ∀ cs : List RTree,
    (Ops.ring R).lcoL A b cs = List.ofFn (coStageL (toMat s A) (toVec s b) cs)
  | [] => by rw [Ops.lcoL, zeros_eq hA]; congr 1
  | c :: cs => by
    have h1 : (Ops.ring R).vsmul ((Ops.ring R).lroot A b c) b =
        List.ofFn fun i => rootProd (toMat s A) (toVec s b) c * toVec s b i := by
      conv_lhs => rw [eq_ofFn_toVec hb]
      rw [vsmul_ofFn, ← eq_ofFn_toVec hb, lroot_eq hA]
    rw [Ops.lcoL, h1, lco_eq hA hb c, vecMul_ofFn hA, vsmul_ofFn, vadd_ofFn, lstageL_eq hA cs, had_ofFn,
      lstage_eq hA c, mulVec_ofFn hA, lcoL_eq hA hb cs, had_ofFn, vadd_ofFn]
    congr 1; funext i
    rw [coStageL_cons, ring_ofInt]; push_cast; ring
end

theorem lepair_eq {A : List (List R)} (hA : A.length = s) {b : List R} (hb : b.length = s) (x y : RTree) :
    (Ops.ring R).lepair A b x y = epair (toMat s A) (toVec s b) x y := by
  rw [Ops.lepair, lroot_eq hA, lroot_eq hA, lco_eq hA hb, lco_eq hA hb, lstage_eq hA, lstage_eq hA, dot_ofFn₂,
    dot_ofFn₂, epair]
  simp only [ring_add, ring_mul, ring_ofInt]; push_cast; ring

end Semantics

/-! ## Transfer between arithmetics -/

/-- Coefficients of relations in two arithmetics. -/
def TermRel {R₁ R₂ : Type*} (Rel : R₁ → R₂ → Prop) (a : ℕ × R₁) (a' : ℕ × R₂) : Prop := a.1 = a'.1 ∧ Rel a.2 a'.2

theorem forall₂_dropAt {α β : Type*} {R : α → β → Prop} : ∀ (i : Option ℕ) {l : List α} {m : List β},
    List.Forall₂ R l m → List.Forall₂ R (dropAt i l) (dropAt i m)
  | none, _, _, h => by rw [dropAt, dropAt]; exact h
  | some 0, _, _, .nil => .nil
  | some (_ + 1), _, _, .nil => .nil
  | some 0, _, _, .cons _ h => h
  | some (i + 1), _, _, .cons h h' => .cons h (forall₂_dropAt (some i) h')

theorem forall₂_flatMap {α β γ δ : Type*} {S : α → β → Prop} {R : γ → δ → Prop} {f : α → List γ} {g : β → List δ}
    (h : ∀ a b, S a b → List.Forall₂ R (f a) (g b)) : ∀ {l : List α} {m : List β}, List.Forall₂ S l m →
    List.Forall₂ R (l.flatMap f) (m.flatMap g)
  | _, _, .nil => .nil
  | _, _, .cons h1 h2 => by
    rw [List.flatMap_cons, List.flatMap_cons]; exact forall₂_append (h _ _ h1) (forall₂_flatMap h h2)

namespace OpsRel
variable {R₁ R₂ : Type*} {o₁ : Ops R₁} {o₂ : Ops R₂} {Rel : R₁ → R₂ → Prop} (h : OpsRel o₁ o₂ Rel)
include h

theorem vadd : ∀ {a a' x x'}, List.Forall₂ Rel a a' → List.Forall₂ Rel x x' →
    List.Forall₂ Rel (o₁.vadd a x) (o₂.vadd a' x')
  | _, _, _, _, .nil, _ => by rw [Ops.vadd, Ops.vadd]; exact .nil; all_goals simp
  | _, _, _, _, .cons _ _, .nil => by rw [Ops.vadd, Ops.vadd]; exact .nil; all_goals simp
  | _, _, _, _, .cons ha has, .cons hx hxs => by rw [Ops.vadd, Ops.vadd]; exact .cons (h.add ha hx) (vadd has hxs)

theorem vsmul {x x' l l'} (hx : Rel x x') (hl : List.Forall₂ Rel l l') :
    List.Forall₂ Rel (o₁.vsmul x l) (o₂.vsmul x' l') := by
  induction hl with
  | nil => exact .nil
  | cons ha _ ih => exact .cons (h.mul hx ha) ih

theorem vecMul {w w' A A'} (hw : List.Forall₂ Rel w w') (hA : List.Forall₂ (List.Forall₂ Rel) A A') :
    List.Forall₂ Rel (o₁.vecMul w A) (o₂.vecMul w' A') := by
  rw [Ops.vecMul, Ops.vecMul, hA.length_eq]
  exact forall₂_map fun j _ => h.dot hw (h.column hA j)

theorem zeros {A A'} (hA : List.Forall₂ (List.Forall₂ Rel) A A') : List.Forall₂ Rel (o₁.zeros A) (o₂.zeros A') := by
  induction hA with
  | nil => exact .nil
  | cons _ _ ih => exact .cons (h.ofInt 0) ih

variable {A A'} {b b'} (hA : List.Forall₂ (List.Forall₂ Rel) A A') (hb : List.Forall₂ Rel b b')
include hA hb

theorem lprod : ∀ cs : List RTree, Rel (o₁.lprod A b cs) (o₂.lprod A' b' cs)
  | [] => h.ofInt 1
  | c :: cs => h.mul (h.weight hA hb c) (lprod cs)

theorem lroot (t : RTree) : Rel (o₁.lroot A b t) (o₂.lroot A' b' t) := h.lprod hA hb _

set_option linter.unusedSectionVars false in
mutual
theorem lco : ∀ t : RTree, List.Forall₂ Rel (o₁.lco A b t) (o₂.lco A' b' t)
  | .node cs => by rw [Ops.lco, Ops.lco]; exact lcoL cs
theorem lcoL : ∀ cs : List RTree, List.Forall₂ Rel (o₁.lcoL A b cs) (o₂.lcoL A' b' cs)
  | [] => by rw [Ops.lcoL, Ops.lcoL]; exact h.zeros hA
  | c :: cs => by
    rw [Ops.lcoL, Ops.lcoL]
    exact h.vadd (h.had (h.vadd (h.vsmul (h.lroot hA hb c) hb) (h.vsmul (h.ofInt _) (h.vecMul (lco c) hA)))
      (h.lstageL hA cs)) (h.had (h.mulVec hA (h.lstage hA c)) (lcoL cs))
end

theorem lepair (x y : RTree) : Rel (o₁.lepair A b x y) (o₂.lepair A' b' x y) :=
  h.add (h.mul (h.lroot hA hb x) (h.lroot hA hb y)) (h.mul (h.ofInt _)
    (h.add (h.dot (h.lco hA hb x) (h.lstage hA y)) (h.dot (h.lco hA hb y) (h.lstage hA x))))

theorem pairEq (P d : ℕ) (t : ℕ × ℕ) : Rel (o₁.pairEq P d A b t) (o₂.pairEq P d A' b' t) :=
  h.mul (h.ofInt _) (h.lepair hA hb _ _)

omit hb in
theorem relVec (P d : ℕ) {f f'} (hf : ∀ t, List.Forall₂ Rel (f t) (f' t)) : ∀ {X X'},
    List.Forall₂ (TermRel Rel) X X' → List.Forall₂ Rel (o₁.relVec P d A f X) (o₂.relVec P d A' f' X')
  | _, _, .nil => h.zeros hA
  | (k, l) :: _, (k', l') :: _, .cons ⟨h1, h2⟩ hX => by
    obtain rfl : k = k' := h1
    exact h.vadd (h.vsmul (h.mul (h.ofInt _) h2) (hf _)) (relVec P d hf hX)

omit hA hb in
theorem relSum (P d : ℕ) {f f'} (hf : ∀ t, Rel (f t) (f' t)) : ∀ {X X'},
    List.Forall₂ (TermRel Rel) X X' → Rel (o₁.relSum P d f X) (o₂.relSum P d f' X')
  | _, _, .nil => h.ofInt 0
  | (k, l) :: _, (k', l') :: _, .cons ⟨h1, h2⟩ hX => by
    obtain rfl : k = k' := h1
    exact h.add (h.mul (h.mul (h.ofInt _) h2) (hf _)) (relSum P d hf hX)

theorem relEqs (P d : ℕ) (e : Bool) (o : Option ℕ) {X X'} (hX : List.Forall₂ (TermRel Rel) X X') :
    List.Forall₂ Rel (o₁.relEqs P d A b e o X) (o₂.relEqs P d A' b' e o X') := by
  refine .cons (h.relSum P d (h.lroot hA hb) hX) (forall₂_append (h.relVec hA P d (h.lstage hA) hX) ?_)
  cases e
  · exact .nil
  · exact forall₂_dropAt o (h.relVec hA P d (h.lco hA hb) hX)

theorem relCertEqs {s p q : ℕ} (c : RelCert s p q) {Xs Xs'}
    (hX : List.Forall₂ (fun X X' => X.1 = X'.1 ∧ List.Forall₂ (TermRel Rel) X.2 X'.2) Xs Xs') :
    List.Forall₂ Rel (c.eqs o₁ A b Xs) (c.eqs o₂ A' b' Xs') := by
  refine forall₂_append (h.system hA hb _ _ _ _ _) (forall₂_append (forall₂_flatMap (fun X X' hXX => ?_) hX) ?_)
  · rw [hXX.1]; exact h.relEqs hA hb _ _ _ _ hXX.2
  · exact forall₂_map fun t _ => h.pairEq hA hb _ _ t

end OpsRel

/-! ## Homogeneity -/

section Homogeneous
variable {K : Type*} [Field K] {s : ℕ}

theorem rootProd_smul (ω : K) (A : Fin s → Fin s → K) (b : Fin s → K) (t : RTree) :
    rootProd (fun i j => ω * A i j) (fun i => ω * b i) t * ω = ω ^ order t * rootProd A b t := by
  have h : ∀ cs : List RTree, (cs.map (Phi (fun i j => ω * A i j) fun i => ω * b i)).prod =
      ω ^ orderL cs * (cs.map (Phi A b)).prod := by
    intro cs
    induction cs with
    | nil => simp [orderL]
    | cons c cs ih =>
      rw [List.map_cons, List.prod_cons, ih, Phi_smul, List.map_cons, List.prod_cons, orderL, pow_add]; ring
  obtain ⟨cs⟩ := t
  rw [rootProd, rootProd, children_node, h, order_node, pow_succ]; ring

mutual
theorem coStage_smul (ω : K) (A : Fin s → Fin s → K) (b : Fin s → K) : ∀ (t : RTree) (i : Fin s),
    coStage (fun i j => ω * A i j) (fun i => ω * b i) t i * ω = ω ^ order t * coStage A b t i
  | .node cs, i => by rw [coStage_node, coStage_node, coStageL_smul ω A b cs i, order_node, pow_succ]; ring
theorem coStageL_smul (ω : K) (A : Fin s → Fin s → K) (b : Fin s → K) : ∀ (cs : List RTree) (i : Fin s),
    coStageL (fun i j => ω * A i j) (fun i => ω * b i) cs i = ω ^ orderL cs * coStageL A b cs i
  | [], i => by rw [coStageL_nil, coStageL_nil, mul_zero]
  | c :: cs, i => by
    have h1 : ∑ j, ω * A i j * stage (fun i j => ω * A i j) c j = ω ^ order c * ∑ j, A i j * stage A c j := by
      rw [Finset.mul_sum]
      refine Finset.sum_congr rfl fun j _ => ?_
      have := stage_smul ω A c j; linear_combination (A i j) * this
    have h2 : ∑ j, coStage (fun i j => ω * A i j) (fun i => ω * b i) c j * (ω * A j i) =
        ω ^ order c * ∑ j, coStage A b c j * A j i := by
      rw [Finset.mul_sum]
      refine Finset.sum_congr rfl fun j _ => ?_
      have := coStage_smul ω A b c j; linear_combination (A j i) * this
    have h3 := rootProd_smul ω A b c
    rw [coStageL_cons, coStageL_cons, coStageL_smul ω A b cs i, stageL_smul ω A cs i, h1, h2, orderL, pow_add]
    linear_combination (b i * ω ^ orderL cs * stageL A cs i) * h3
end

theorem epair_smul (ω : K) (A : Fin s → Fin s → K) (b : Fin s → K) (x y : RTree) :
    epair (fun i j => ω * A i j) (fun i => ω * b i) x y * ω ^ 2 = ω ^ (order x + order y) * epair A b x y := by
  have h : ∀ x y : RTree, (∑ i, coStage (fun i j => ω * A i j) (fun i => ω * b i) x i *
      stage (fun i j => ω * A i j) y i) * ω ^ 2 = ω ^ (order x + order y) * ∑ i, coStage A b x i * stage A y i := by
    intro x y
    rw [Finset.sum_mul, Finset.mul_sum]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [pow_add]
    linear_combination (coStage (fun i j => ω * A i j) (fun i => ω * b i) x i * ω) * stage_smul ω A y i +
      (ω ^ order y * stage A y i) * coStage_smul ω A b x i
  have h1 := h x y
  have h2 := h y x
  rw [add_comm (order y)] at h2
  rw [epair, epair]
  rw [pow_add] at *
  linear_combination (rootProd (fun i j => ω * A i j) (fun i => ω * b i) x * ω) * rootProd_smul ω A b y +
    (ω ^ order y * rootProd A b y) * rootProd_smul ω A b x - h1 - h2

variable {A : List (List K)} {b : List K} {ω : K}

theorem toMat_down (hω : ω ≠ 0) : toMat s A = fun i j => ω * downA s ω A i j := by
  funext i j; rw [downA]; field_simp
theorem toVec_down (hω : ω ≠ 0) : toVec s b = fun i => ω * downB s ω b i := by
  funext i; rw [downB]; field_simp

/-- The coefficients of a relation, divided by `ω`. -/
def downX (ω : K) (X : List (ℕ × K)) : List (ℕ × K) := X.map fun a => (a.1, a.2 / ω)

theorem downX_cons (ω : K) (a : ℕ × K) (X : List (ℕ × K)) : downX ω (a :: X) = (a.1, a.2 / ω) :: downX ω X := rfl

theorem relVec_down (hA : A.length = s) {P d : ℕ} {f : RTree → List K} {F G : RTree → Fin s → K}
    (hω : ((2 : K) ^ P) ≠ 0) (hf : ∀ t, f t = List.ofFn (F t))
    (hF : ∀ t i, F t i * (2 : K) ^ P = ((2 : K) ^ P) ^ order t * G t i) : ∀ X : List (ℕ × K),
    (∀ a ∈ X, order (tree a.1) ≤ d) → (Ops.ring K).relVec P d A f X =
      List.ofFn fun i => ((2 : K) ^ P) ^ d * tsumBy (fun t => G t i) (byTree (downX ((2 : K) ^ P) X))
  | [], _ => by
    rw [Ops.relVec, zeros_eq hA]; congr 1; funext i
    rw [downX, List.map_nil, byTree, List.map_nil, tsumBy_nil, mul_zero]
  | (k, l) :: X, h => by
    have h1 := h (k, l) (by simp)
    rw [Ops.relVec, relVec_down hA hω hf hF X fun a ha => h a (by simp [ha]), hf, vsmul_ofFn, vadd_ofFn, scale_eq]
    congr 1; funext i
    rw [downX_cons, byTree_cons, tsumBy_cons, ring_mul]
    have h2 : ((2 : K) ^ P) ^ d = ((2 : K) ^ P) ^ (d - order (tree k)) * ((2 : K) ^ P) ^ order (tree k) := by
      rw [← pow_add]; congr 1; simp only at h1; omega
    have h3 := hF (tree k) i
    have h4 : F (tree k) i = ((2 : K) ^ P) ^ order (tree k) * G (tree k) i / (2 : K) ^ P := by
      rw [← h3, mul_div_cancel_right₀ _ hω]
    rw [h4, h2]; ring

theorem relSum_down {P d : ℕ} {f F G : RTree → K} (hω : ((2 : K) ^ P) ≠ 0) (hf : ∀ t, f t = F t)
    (hF : ∀ t, F t * (2 : K) ^ P = ((2 : K) ^ P) ^ order t * G t) : ∀ X : List (ℕ × K),
    (∀ a ∈ X, order (tree a.1) ≤ d) → (Ops.ring K).relSum P d f X =
      ((2 : K) ^ P) ^ d * tsumBy G (byTree (downX ((2 : K) ^ P) X))
  | [], _ => by rw [Ops.relSum, ring_zero, downX, List.map_nil, byTree, List.map_nil, tsumBy_nil, mul_zero]
  | (k, l) :: X, h => by
    have h1 := h (k, l) (by simp)
    rw [Ops.relSum, relSum_down hω hf hF X fun a ha => h a (by simp [ha]), hf, scale_eq]
    rw [downX_cons, byTree_cons, tsumBy_cons, ring_mul, ring_mul, ring_add]
    have h2 : ((2 : K) ^ P) ^ d = ((2 : K) ^ P) ^ (d - order (tree k)) * ((2 : K) ^ P) ^ order (tree k) := by
      rw [← pow_add]; congr 1; simp only at h1; omega
    have h4 : F (tree k) = ((2 : K) ^ P) ^ order (tree k) * G (tree k) / (2 : K) ^ P := by
      rw [← hF, mul_div_cancel_right₀ _ hω]
    rw [h4, h2]; ring

theorem forall_dropAt {α : Type*} {Q : α → Prop} (d : α) : ∀ (o : Option ℕ) (l : List α), (∀ x ∈ dropAt o l, Q x) →
    ∀ i < l.length, o ≠ some i → Q (l.getD i d)
  | _, [], _, i, hi, _ => absurd hi (by simp)
  | none, a :: l, h, i, hi, _ => by
    rw [dropAt] at h
    refine h _ ?_
    rw [List.getD_eq_getElem?_getD, List.getElem?_eq_getElem hi, Option.getD_some]; exact List.getElem_mem hi
  | some 0, a :: l, h, 0, _, h0 => absurd rfl h0
  | some 0, a :: l, h, i + 1, hi, _ => by
    rw [dropAt] at h
    have hi' : i < l.length := by simpa using hi
    refine h _ ?_
    rw [List.getD_cons_succ, List.getD_eq_getElem?_getD, List.getElem?_eq_getElem hi', Option.getD_some]
    exact List.getElem_mem hi'
  | some (k + 1), a :: l, h, 0, _, _ => by rw [dropAt] at h; exact h a (by simp)
  | some (k + 1), a :: l, h, i + 1, hi, h0 => by
    rw [dropAt] at h
    exact forall_dropAt d (some k) l (fun x hx => h x (by simp [hx])) i (by simpa using hi)
      fun h1 => h0 (by rw [Option.some.injEq] at h1 ⊢; omega)

variable [CharZero K]

/-- If the equations of a relation hold for the scaled numbers, then it is a relation of the method. -/
theorem relEqs_sound (hA : A.length = s) (hb : b.length = s) {P d p : ℕ} {e : Bool} {o : Option ℕ} {X : List (ℕ × K)}
    (hd : ∀ a ∈ X, order (tree a.1) ≤ d) (H : HasOrder (downA s ((2 : K) ^ P) A) (downB s ((2 : K) ^ P) b) p)
    (ho : ∀ i, o = some i → i < s ∧ ∀ a ∈ X, knownPair p [] a.1 0 = true)
    (h : ∀ x ∈ (Ops.ring K).relEqs P d A b e o X, x = 0) :
    IsRel (downA s ((2 : K) ^ P) A) (downB s ((2 : K) ^ P) b) (byTree (downX ((2 : K) ^ P) X)) ∧ (e = true →
      IsExactRel (downA s ((2 : K) ^ P) A) (downB s ((2 : K) ^ P) b) (byTree (downX ((2 : K) ^ P) X))) := by
  have hω : (2 : K) ^ P ≠ 0 := pow_ne_zero P two_ne_zero
  rw [Ops.relEqs] at h
  simp only [List.mem_cons, List.mem_append, forall_eq_or_imp] at h
  obtain ⟨h1, h2⟩ := h
  have h3 : IsRel (downA s ((2 : K) ^ P) A) (downB s ((2 : K) ^ P) b) (byTree (downX ((2 : K) ^ P) X)) := by
    refine ⟨fun i => ?_, ?_⟩
    · have h4 := relVec_down hA hω (lstage_eq hA) (fun t i => by
        rw [toMat_down hω]; exact stage_smul _ _ t i) X hd
      have h5 := h2 _ (Or.inl (by rw [h4]; exact List.mem_ofFn.2 ⟨i, rfl⟩))
      exact (mul_eq_zero.1 h5).resolve_left (pow_ne_zero _ hω)
    · rw [relSum_down hω (lroot_eq hA b) (fun t => by
        rw [toMat_down hω, toVec_down hω]; exact rootProd_smul _ _ _ t) X hd] at h1
      exact (mul_eq_zero.1 h1).resolve_left (pow_ne_zero _ hω)
  refine ⟨h3, fun he => ?_⟩
  rw [he, Bool.cond_true, relVec_down hA hω (lco_eq hA hb) (fun t i => by
    rw [toMat_down hω, toVec_down hω]; exact coStage_smul _ _ _ t i) X hd] at h2
  have h6 : ∀ i : Fin s, o ≠ some i.val →
      tsumBy (fun t => coStage (downA s ((2 : K) ^ P) A) (downB s ((2 : K) ^ P) b) t i)
        (byTree (downX ((2 : K) ^ P) X)) = 0 := fun i hi => by
    have h7 := forall_dropAt (Q := fun x => x = 0) 0 o _ (fun x hx => h2 x (Or.inr hx)) i.val (by simp) hi
    rw [getD_ofFn] at h7
    exact (mul_eq_zero.1 h7).resolve_left (pow_ne_zero _ hω)
  cases o with
  | none => exact ⟨h3, fun i => h6 i (by simp)⟩
  | some i₀ =>
    obtain ⟨h7, h8⟩ := ho i₀ rfl
    refine h3.exact_of_drop (i₀ := ⟨i₀, h7⟩) ?_ fun i hi => h6 i fun h9 => hi ?_
    · clear h1 h2 h3 h6 hd
      induction X with
      | nil => rfl
      | cons a X ih =>
        rw [downX_cons, byTree_cons, tsumBy_cons, ih (fun i hi => ⟨(ho i hi).1, fun a ha =>
          (ho i hi).2 a (by simp [ha])⟩) fun a ha => h8 a (by simp [ha])]
        have := knownPair_sound H (known := []) (by simp) (h8 a (by simp))
        rw [tree_zero] at this
        rw [this]; ring
    · rw [Option.some.injEq] at h9
      exact Fin.ext h9.symm

/-- If the equation of a free tree holds for the scaled numbers, then `E(T) = 0`. -/
theorem pairEq_sound (hA : A.length = s) (hb : b.length = s) {P d : ℕ} {t : ℕ × ℕ}
    (h : (Ops.ring K).pairEq P d A b t = 0) :
    epair (downA s ((2 : K) ^ P) A) (downB s ((2 : K) ^ P) b) (tree t.1) (tree t.2) = 0 := by
  have hω : (2 : K) ^ P ≠ 0 := pow_ne_zero P two_ne_zero
  rw [Ops.pairEq, scale_eq, ring_mul, lepair_eq hA hb, toMat_down hω, toVec_down hω] at h
  have h1 := (mul_eq_zero.1 h).resolve_left (pow_ne_zero _ hω)
  have h2 := epair_smul ((2 : K) ^ P) (downA s ((2 : K) ^ P) A) (downB s ((2 : K) ^ P) b) (tree t.1) (tree t.2)
  rw [h1, zero_mul] at h2
  exact (mul_eq_zero.1 h2.symm).resolve_left (pow_ne_zero _ hω)

end Homogeneous

/-! ## Certificates -/

theorem coversCls_sound {K : Type*} [Field K] {s p : ℕ} {A : Fin s → Fin s → K} {b : Fin s → K} {cls : List ℕ}
    (h : coversCls p cls = true) (hp : p ≤ 8) (hc : ∀ i ∈ cls, Phi A b (tree i) = ((Table.rec i).gamma : K)⁻¹) :
    HasOrder A b p := by
  rw [hasOrder_iff_table hp]
  intro i hi ho
  have h1 := allB_iff.1 h i (List.mem_range.2 hi)
  rw [Nat.ble_eq_true_of_le ho, Bool.cond_true, List.any_eq_true] at h1
  obtain ⟨j, hj, hij⟩ := h1
  rw [Nat.eq_of_beq_eq_true hij]; exact hc j hj

namespace RelCert
variable {s p q : ℕ} (c : RelCert s p q)

/-- The coefficients of a relation, times `2^P`, for given values of the unknowns. -/
def relX (x : Fin c.n → ℝ) (r : RelEntry) : List (ℕ × ℝ) := r.terms.map fun t => (t.1, t.2.1.val x)

/-- The coefficients of a relation for given values of the unknowns. -/
noncomputable def coeffs (x : Fin c.n → ℝ) (r : RelEntry) : List (ℕ × ℝ) := downX ((2 : ℝ) ^ c.P) (c.relX x r)

/-- The residuals of all equations, as functions of the unknowns. -/
noncomputable def residuals (x : Fin c.n → ℝ) : List ℝ :=
  c.eqs (Ops.ring ℝ) (c.rowsA x) (c.rowB x) (c.rels.map fun r => (r, c.relX x r))

/-- What is known about the certified zero `x`. -/
structure Good (x : Fin c.n → ℝ) : Prop where
  mem : x ∈ closedBall c.centrePt (c.Δ : ℝ)
  simp : Simplifies c.flags (c.matA x) (c.vecB x)
  cls : ∀ i ∈ c.cls, Phi (c.matA x) (c.vecB x) (tree i) = ((Table.rec i).gamma : ℝ)⁻¹
  rels : HasOrder (c.matA x) (c.vecB x) p →
    List.Forall₂ (RelOk (c.matA x) (c.vecB x)) (c.rels.map RelEntry.info) (c.rels.map (c.coeffs x))
  pairs : ∀ t ∈ c.pairs, epair (c.matA x) (c.vecB x) (tree t.1) (tree t.2) = 0
  failCl : c.failCl.isSome = true → ¬ HasOrder (c.matA x) (c.vecB x) (p + 1)
  failE : HasOrder (c.matA x) (c.vecB x) p → c.failE.isSome = true →
    ¬ HasEnergyOrder (c.matA x) (c.vecB x) (q + 1)

variable {c}

theorem relXs (h : ∀ r ∈ c.rels, c.checkRel r = true) : List.Forall₂
    (fun X X' => X.1 = X'.1 ∧ List.Forall₂ (TermRel (Encl c.centrePt c.Δ (2 ^ c.w))) X.2 X'.2)
    (c.rels.map fun r => (r, r.terms.map fun t => (t.1, fun x : Fin c.n → ℝ => t.2.1.val x)))
    (c.rels.map fun r => (r, c.dualRel r)) := by
  refine forall₂_map fun r hr => ⟨rfl, forall₂_map fun t ht => ⟨rfl, Entry.encl ?_⟩⟩
  have h1 := h r hr
  rw [checkRel, Bool.and_eq_true, allB_iff] at h1
  have h2 := h1.1 t ht
  rw [Bool.and_eq_true] at h2
  exact h2.1

theorem evalXs (x : Fin c.n → ℝ) : List.Forall₂
    (fun X X' => X.1 = X'.1 ∧ List.Forall₂ (TermRel fun (g : (Fin c.n → ℝ) → ℝ) r => g x = r) X.2 X'.2)
    (c.rels.map fun r => (r, r.terms.map fun t => (t.1, fun x : Fin c.n → ℝ => t.2.1.val x)))
    (c.rels.map fun r => (r, c.relX x r)) :=
  forall₂_map fun _ _ => ⟨rfl, forall₂_map fun _ _ => ⟨rfl, rfl⟩⟩

/-- **The certified zero.** If the test succeeds then the enlarged system has exactly one zero in the box. -/
theorem existsUnique_zero (h : c.check = true) :
    ∃! x, x ∈ closedBall c.centrePt (c.Δ : ℝ) ∧ ∀ r ∈ c.residuals x, r = 0 := by
  rw [check] at h
  simp only [Bool.and_eq_true] at h
  obtain ⟨h1, -, -, -, hr, -, h2⟩ := h
  have hs := KrawczykCert.shape_of_check h1
  rw [KrawczykCert.checkRows, Bool.and_eq_true, Bool.and_eq_true, Bool.and_eq_true, Nat.beq_eq, Nat.beq_eq,
    Nat.ble_eq] at h2
  obtain ⟨h4, h5, h6, h7⟩ := h2
  have hsys := Encl.opsRel.relCertEqs (KrawczykCert.relA hs) (KrawczykCert.relB hs) c (relXs (allB_iff.1 hr))
  obtain ⟨gs, h8, h10, h9⟩ := filter_rel (fun d => !d.isZero) hsys
  obtain ⟨x, ⟨hx, hx0⟩, huniq⟩ := exists_zero h8 h4 h5 h6 h7
  have hev := fun x => (evalRel x).relCertEqs (KrawczykCert.evalA (c := c.toKrawczykCert) x)
    (KrawczykCert.evalB x) c (evalXs x)
  refine ⟨x, ⟨hx, fun r hr => ?_⟩, fun y hy => huniq y ⟨hy.1, fun g hg => ?_⟩⟩
  · obtain ⟨g, hg, rfl⟩ := forall₂_right (hev x) r hr
    refine h9 (fun g => g x = 0) hx0 (fun g d hgd hd => hgd.eq_zero ?_ hx) g hg
    simpa using hd
  · obtain ⟨r, hr, hgr⟩ := forall₂_left (hev y) g (h10 g hg)
    rw [hgr]; exact hy.2 r hr

/-- **The certified zero is a method with the prescribed relations.** -/
theorem good_of_zero (h : c.check = true) {x : Fin c.n → ℝ} (hx : x ∈ closedBall c.centrePt (c.Δ : ℝ))
    (hx0 : ∀ r ∈ c.residuals x, r = 0) : c.Good x := by
  rw [check] at h
  simp only [Bool.and_eq_true] at h
  obtain ⟨h1, hb, hcl, hE, hr, hc, -⟩ := h
  have hs := KrawczykCert.shape_of_check h1
  have hω : (2 : ℝ) ^ c.P ≠ 0 := pow_ne_zero _ two_ne_zero
  have hlA : (c.rowsA x).length = s := by rw [KrawczykCert.rowsA, List.length_map]; exact hs.len
  have hlb : (c.rowB x).length = s := by rw [KrawczykCert.rowB, List.length_map]; exact Nat.eq_of_beq_eq_true hb
  rw [residuals, eqs] at hx0
  simp only [List.mem_append] at hx0
  have hsys := system_sound (s := s) (A := c.rowsA x) (b := c.rowB x) (f := c.flags) (P := c.P) (d := q)
    (B := c.cls.map clAff) hlA (by rw [KrawczykCert.rowsA, lowerRows_map]; exact hs.low)
    (fun hf i hi => by rw [KrawczykCert.toVec_rowB, hi]; exact Entry.val_of_isFixedZero (hs.c2 hf) x)
    (fun hf => ⟨fun i j hi hj => by
      rw [KrawczykCert.toMat_rowsA, hj]
      refine Entry.val_of_isFixedZero ((hs.col2 hf).2 _ (List.mem_of_getElem? (i := i.val - 3) ?_)) x
      have hi2 : i.val < c.A.length := by rw [hs.len]; exact i.2
      rw [List.getElem?_drop, show 3 + (i.val - 3) = i.val by omega, List.getD_eq_getElem?_getD,
        List.getElem?_eq_getElem hi2]
      rfl, fun i hi => by
      rw [KrawczykCert.toVec_rowB, hi]; exact Entry.val_of_isFixedZero (hs.col2 hf).1 x⟩)
    (fun a ha => by obtain ⟨i, hi, rfl⟩ := List.mem_map.1 ha; exact allB_iff.1 hc i hi)
    fun r hr => hx0 r (Or.inl hr)
  have hrc := allB_iff.1 hr
  have hterm : ∀ r ∈ c.rels, ∀ t ∈ r.terms, t.2.1.ok c.n = true ∧ order (tree t.1) ≤ q ∧
      (t.2.2 = true → t.2.1.val x ≠ 0) := fun r hr t ht => by
    have h2 := hrc r hr
    rw [checkRel, Bool.and_eq_true, allB_iff] at h2
    have h3 := h2.1 t ht
    rw [Bool.and_eq_true, Bool.and_eq_true, Nat.ble_eq, Bool.or_eq_true, Bool.not_eq_true'] at h3
    refine ⟨h3.1, h3.2.1, fun hn => ?_⟩
    exact (Entry.encl (z := c.z) (Δ := c.Δ) (W := Nat.pow 2 c.w) h3.1).ne_zero (h3.2.2.resolve_left (by simp [hn])) hx
  refine ⟨hx, hsys.1, fun i hi => ?_, fun H => ?_, fun t ht => ?_, fun hi H => ?_, fun H hi HE => ?_⟩
  · have h2 := hsys.2 _ (List.mem_map.2 ⟨i, hi, rfl⟩)
    rw [clAff_sound] at h2
    exact sub_eq_zero.1 h2
  · refine forall₂_map fun r hr => ?_
    have h2 := relEqs_sound (A := c.rowsA x) (b := c.rowB x) (X := c.relX x r) (e := r.exact) (o := r.skip) (d := q)
      (p := p) hlA hlb (fun a ha => by
        obtain ⟨t, ht, rfl⟩ := List.mem_map.1 ha
        exact (hterm r hr t ht).2.1) H (fun i hi => by
        have h3 := hrc r hr
        rw [checkRel, Bool.and_eq_true, hi] at h3
        simp only [Bool.and_eq_true, Nat.blt_eq, allB_iff] at h3
        refine ⟨h3.2.1, fun a ha => ?_⟩
        obtain ⟨t, ht, rfl⟩ := List.mem_map.1 ha
        exact h3.2.2 t ht) fun y hy => hx0 y (Or.inr (Or.inl (List.mem_flatMap.2 ⟨(r, c.relX x r),
          List.mem_map.2 ⟨r, hr, rfl⟩, hy⟩)))
    refine ⟨?_, h2.1, h2.2⟩
    have h4 : c.coeffs x r = r.terms.map fun t => (t.1, t.2.1.val x / (2 : ℝ) ^ c.P) := by
      rw [coeffs, relX, downX, List.map_map]; rfl
    rw [h4]
    exact forall₂_map fun t ht => ⟨rfl, fun hn => div_ne_zero ((hterm r hr t ht).2.2 hn) hω⟩
  · exact pairEq_sound hlA hlb (hx0 _ (Or.inr (Or.inr (List.mem_map.2 ⟨t, ht, rfl⟩))))
  · obtain ⟨i, hi⟩ := Option.isSome_iff_exists.1 hi
    rw [KrawczykCert.checkFailCl, hi] at hcl
    simp only [Bool.and_eq_true, Nat.blt_eq, Nat.beq_eq] at hcl
    obtain ⟨hi200, ho, hok', hne⟩ := hcl
    have h4 := KrawczykCert.aval_ne_zero hs hok' hne hx
    obtain ⟨h5, h6, -⟩ := Table.tables_scalars hi200
    rw [clAff_sound, H _ (by rw [h5, ho]), h6] at h4
    exact h4 (sub_self _)
  · obtain ⟨t, ht⟩ := Option.isSome_iff_exists.1 hi
    rw [checkFailE, ht] at hE
    simp only [Bool.and_eq_true, Nat.ble_eq] at hE
    obtain ⟨hq8, hp2, hconv, hne⟩ := hE
    have h2 := epair_of_converse hconv hp2 hq8 H HE t (by simp)
    have h3 := (Encl.opsRel.lepair (KrawczykCert.relA hs) (KrawczykCert.relB hs) (tree t.1) (tree t.2)).ne_zero hne hx
    rw [(evalRel x).lepair (KrawczykCert.evalA (c := c.toKrawczykCert) x) (KrawczykCert.evalB x) (tree t.1) (tree t.2),
      lepair_eq hlA hlb, toMat_down hω, toVec_down hω] at h3
    have h4 := epair_smul ((2 : ℝ) ^ c.P) (c.matA x) (c.vecB x) (tree t.1) (tree t.2)
    rw [h2, mul_zero] at h4
    exact h3 ((mul_eq_zero.1 h4).resolve_right (pow_ne_zero _ hω))

theorem exists_good (h : c.check = true) : ∃ x, c.Good x := by
  obtain ⟨x, ⟨hx, hx0⟩, -⟩ := existsUnique_zero h
  exact ⟨x, good_of_zero h hx hx0⟩

/-- **Soundness of certificates with relations.** If the Lean kernel accepts the test, and the derivation of the
conditions that are not among the equations, then there is an explicit Runge-Kutta method with exact real coefficients,
near the numerical ones, of classical order `p` and energy-preserving order `q`, that satisfies the relations. -/
theorem sound (c : RelCert s p q) {steps : List RStep} (hcl : coversCls p c.cls = true)
    (hd : checkDerivation p q (c.rels.map RelEntry.info) c.pairs steps = true) (hp : 2 ≤ p) (hpq : p ≤ q) (hq : q ≤ 8)
    (h : c.check = true) : ∃ (A : Fin s → Fin s → ℝ) (b : Fin s → ℝ), (∀ i j, |A i j - c.centreA i j| ≤ c.radius) ∧
      (∀ i, |b i - c.centreB i| ≤ c.radius) ∧ Explicit A ∧
      (∃ Xs, List.Forall₂ (RelOk A b) (c.rels.map RelEntry.info) Xs) ∧
      HasOrder A b p ∧ HasEnergyOrder A b q ∧ (c.failCl.isSome = true → ¬ HasOrder A b (p + 1)) ∧
      (c.failE.isSome = true → ¬ HasEnergyOrder A b (q + 1)) := by
  obtain ⟨x, hx⟩ := exists_good h
  have H := coversCls_sound hcl (hpq.trans hq) hx.cls
  exact ⟨c.matA x, c.vecB x, (KrawczykCert.near x hx.mem).1, (KrawczykCert.near x hx.mem).2, hx.simp.expl,
    ⟨_, hx.rels H⟩, H, energyOrder_of_derivation hd hp hq H (hx.rels H) hx.pairs, hx.failCl, hx.failE H⟩

theorem absc_second (hs : 1 < s) {A : Fin s → Fin s → ℝ} (h : Explicit A) :
    absc A ⟨1, hs⟩ = A ⟨1, hs⟩ ⟨0, by omega⟩ ∧ ∑ j, A ⟨1, hs⟩ j * absc A j = 0 := by
  have h1 : ∀ j : Fin s, j ≠ ⟨0, by omega⟩ → A ⟨1, hs⟩ j = 0 := fun j hj => h _ _ (by
    rw [Fin.le_def]; have : j.val ≠ 0 := fun h => hj (Fin.ext h); show 1 ≤ j.val; omega)
  constructor
  · rw [absc, Finset.sum_eq_single ⟨0, by omega⟩ (fun j _ hj => h1 j hj) fun h => absurd (Finset.mem_univ _) h]
  · refine Finset.sum_eq_zero fun j _ => ?_
    by_cases hj : j = ⟨0, by omega⟩
    · rw [hj, absc, Finset.sum_eq_zero fun k _ => h _ _ (by rw [Fin.le_def]; exact Nat.zero_le _), mul_zero]
    · rw [h1 j hj, zero_mul]

/-- The certified zero satisfies the deformed conditions, and the abscissa of the second stage is not zero. -/
theorem Good.deformed {x : Fin c.n → ℝ} (hx : c.Good x) (hs : c.Shape) (hd : c.checkDeformed = true) (hs1 : 1 < s)
    (H : HasOrder (c.matA x) (c.vecB x) p) (hp : 2 ≤ p) : absc (c.matA x) ⟨1, hs1⟩ ≠ 0 ∧
      DeformedC2D1 (c.matA x) (c.vecB x) (absc (c.matA x) ⟨1, hs1⟩) := by
  rw [checkDeformed, Bool.and_eq_true] at hd
  obtain ⟨hd1, hd2⟩ := hd
  obtain ⟨h1, h2⟩ := absc_second hs1 hx.simp.expl
  have hω : (2 : ℝ) ^ c.P ≠ 0 := pow_ne_zero _ two_ne_zero
  have h0 : absc (c.matA x) ⟨1, hs1⟩ ≠ 0 := by
    rw [h1, KrawczykCert.matA, downA]
    refine div_ne_zero ?_ hω
    have h3 := (Encl.opsRel.getD (OpsRel.getRow (KrawczykCert.relA hs) 1) 0).ne_zero hd1 hx.mem
    rw [(evalRel x).getD (OpsRel.getRow (KrawczykCert.evalA (c := c.toKrawczykCert) x) 1) 0] at h3
    have h4 : ((Ops.ring ℝ).ofInt 0) = 0 := ring_zero
    rw [h4] at h3
    exact h3
  refine ⟨h0, ?_⟩
  have h5 := hx.rels H
  split at hd2
  · rename_i sk i u fu j v fv k z fz l hrels
    simp only [Bool.and_eq_true, Nat.beq_eq, decide_eq_true_eq] at hd2
    obtain ⟨rfl, rfl, rfl, rfl⟩ := hd2
    rw [hrels, List.map_cons, List.map_cons] at h5
    obtain ⟨h6, -⟩ := List.forall₂_cons.1 h5
    have h7 := h6.exact rfl
    have h8 : c.coeffs x ⟨true, sk, [(1, u, fu), (3, v, fv), (2, .fix (Int.ofNat (Nat.pow 2 c.P)), fz)]⟩ =
        [(1, u.val x / (2 : ℝ) ^ c.P), (3, v.val x / (2 : ℝ) ^ c.P), (2, 1)] := by
      have h9 : ((Int.ofNat (Nat.pow 2 c.P) : ℤ) : ℝ) = (2 : ℝ) ^ c.P := by
        show (((2 ^ c.P : ℕ) : ℤ) : ℝ) = _; push_cast; rfl
      simp only [coeffs, relX, downX, List.map_cons, List.map_nil, Entry.val, h9, div_self hω]
    rw [h8] at h7
    exact deformed_of_exactRel (fun t ht => H t (ht.trans hp)) h7 h0 h2
  · exact absurd hd2 (by simp)

/-- **Soundness for the deformed pair.** As `RelCert.sound`; the method satisfies the deformed conditions
`DeformedC2D1`, the parameter being the abscissa `c₂ ≠ 0` of the second stage. -/
theorem sound_deformed (c : RelCert s 2 q) {steps : List RStep} (hcl : coversCls 2 c.cls = true)
    (hd : checkDerivation 2 q (c.rels.map RelEntry.info) c.pairs steps = true) (hpq : 2 ≤ q) (hq : q ≤ 8)
    (hdef : c.checkDeformed = true) (hs1 : 1 < s) (h : c.check = true) :
    ∃ (A : Fin s → Fin s → ℝ) (b : Fin s → ℝ), (∀ i j, |A i j - c.centreA i j| ≤ c.radius) ∧
      (∀ i, |b i - c.centreB i| ≤ c.radius) ∧ Explicit A ∧
      absc A ⟨1, hs1⟩ ≠ 0 ∧ DeformedC2D1 A b (absc A ⟨1, hs1⟩) ∧
      HasOrder A b 2 ∧ ¬ HasOrder A b 3 ∧ HasEnergyOrder A b q ∧
      (c.failE.isSome = true → ¬ HasEnergyOrder A b (q + 1)) := by
  obtain ⟨x, hx⟩ := exists_good h
  have H := coversCls_sound hcl (hpq.trans hq) hx.cls
  have hs := KrawczykCert.shape_of_check (by rw [check, Bool.and_eq_true] at h; exact h.1)
  obtain ⟨h0, h1⟩ := hx.deformed hs hdef hs1 H le_rfl
  exact ⟨c.matA x, c.vecB x, (KrawczykCert.near x hx.mem).1, (KrawczykCert.near x hx.mem).2, hx.simp.expl, h0, h1,
    H, h1.not_hasOrder_3 h0, energyOrder_of_derivation hd le_rfl hq H (hx.rels H) hx.pairs, hx.failE H⟩

/-- **Soundness with simplifying assumptions.** As `RelCert.sound`, with the reduction `checkRelReduction` in place of
`checkDerivation`; the method satisfies the simplifying assumptions `c.flags`. -/
theorem sound_class (c : RelCert s p q) {steps : List RStep}
    (hred : checkRelReduction c.flags p q c.cls c.pairs (c.rels.map RelEntry.info) steps = true)
    (h : c.check = true) : ∃ (A : Fin s → Fin s → ℝ) (b : Fin s → ℝ), (∀ i j, |A i j - c.centreA i j| ≤ c.radius) ∧
      (∀ i, |b i - c.centreB i| ≤ c.radius) ∧ Explicit A ∧ Simplifies c.flags A b ∧
      (∃ Xs, List.Forall₂ (RelOk A b) (c.rels.map RelEntry.info) Xs) ∧
      HasOrder A b p ∧ HasEnergyOrder A b q ∧ (c.failCl.isSome = true → ¬ HasOrder A b (p + 1)) ∧
      (c.failE.isSome = true → ¬ HasEnergyOrder A b (q + 1)) := by
  obtain ⟨x, hx⟩ := exists_good h
  have hs := KrawczykCert.shape_of_check (by rw [check, Bool.and_eq_true] at h; exact h.1)
  obtain ⟨H, HE⟩ := relReduction_sound hs.s3 hred hx.simp hx.cls hx.pairs hx.rels
  exact ⟨c.matA x, c.vecB x, (KrawczykCert.near x hx.mem).1, (KrawczykCert.near x hx.mem).2, hx.simp.expl, hx.simp,
    ⟨_, hx.rels H⟩, H, HE, hx.failCl, hx.failE H⟩

end RelCert

end PepRK

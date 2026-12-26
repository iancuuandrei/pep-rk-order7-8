import PepRK.Basic
import PepRK.ModEqCheck

/-!
# Order conditions, energy-preserving trees, and the referee's tables

* `EPspan K r`: the energy-preserving subspace of Celledoni, McLachlan, Owren and Quispel (2010), spanned by the
  vectors `e_τ + (-1)^m e_{τ*(ℓ)}`, where `ℓ` is a leaf of `τ` at distance `m` from the root;
* `HasOrder A b p`, `HasEnergyOrder A b q`: classical and energy-preserving order of a Runge-Kutta method;
* `tables_annihilator_sound` (**Theorem 1**), `tables_annihilator_exact`, `finrank_EPspan`: the annihilator rows of
  `referee/tables_order8.json` characterise the energy-preserving subspace for all orders 2..8;
* `card_UTree`, `tables_complete`: the table contains every rooted tree with at most 8 vertices exactly once;
* `tables_modEq_sound`: the monomials of the table are those of the modified equation;
* `hasOrder_iff_table`, `hasEnergyOrder_iff_table`: the referee's finite list of conditions is *equivalent* to
  classical and energy-preserving order.
-/

namespace PepRK
open RTree

/-! ## Trees with a distinguished leaf -/

/-- `LeafSpine t S`: the tree `t` has a leaf `ℓ` at distance `S.length` from the root, and `S` lists the side
forests along the path from the root to `ℓ`. -/
inductive LeafSpine : RTree → List (List RTree) → Prop
  | here : LeafSpine leaf []
  | there {xs ys : List RTree} {c : RTree} {S : List (List RTree)} :
      LeafSpine c S → LeafSpine (.node (xs ++ c :: ys)) ((xs ++ ys) :: S)

/-- A tree with a distinguished leaf is isomorphic to the tree built from its spine. -/
theorem LeafSpine.iso {t : RTree} {S : List (List RTree)} (h : LeafSpine t S) : Iso (ofSpine S) t := by
  induction h with
  | here => exact .refl _
  | there _ ih => exact .node (.trans (.cons ih (.refl _)) (.of_perm List.perm_middle.symm))

/-- Every list of side forests is the spine of a tree with a distinguished leaf. -/
theorem leafSpine_ofSpine : ∀ S : List (List RTree), LeafSpine (ofSpine S) S
  | [] => .here
  | F :: S => LeafSpine.there (xs := []) (ys := F) (leafSpine_ofSpine S)

theorem order_ofSpine : ∀ S : List (List RTree), order (ofSpine S) = orderL (S.map .node) + 1
  | [] => by simp [ofSpine, orderL]
  | F :: S => by
    rw [ofSpine, order_node, orderL, order_ofSpine S, List.map_cons, orderL, order_node]; omega

theorem orderL_perm {cs ds : List RTree} (h : cs.Perm ds) : orderL cs = orderL ds := (IsoL.of_perm h).orderL_eq

/-- Conjugation preserves the number of vertices. -/
theorem order_conjSpine (S : List (List RTree)) : order (conjSpine S) = order (ofSpine S) := by
  rw [conjSpine, order_ofSpine, order_ofSpine, List.map_reverse, orderL_perm (List.reverse_perm _)]

/-- Conjugation is an involution. -/
theorem conjSpine_reverse (S : List (List RTree)) : conjSpine S.reverse = ofSpine S := by
  rw [conjSpine, List.reverse_reverse]

/-! ## The energy-preserving subspace -/

section EP
variable (K : Type*) [Field K]

/-- The basis vector `e_τ`. A function `x : RTree → K` stands for the formal sum `∑ x(τ) e_τ` over isomorphism
classes of rooted trees. -/
def cls (t : RTree) : RTree → K := fun u => if key u = key t then 1 else 0

/-- The energy-preserving vector `e_τ + (-1)^m e_{τ*(ℓ)}`. -/
def epVec (S : List (List RTree)) : RTree → K := cls K (ofSpine S) + (-1 : K) ^ S.length • cls K (conjSpine S)

/-- The energy-preserving subspace of order `r`: the span of `e_τ + (-1)^m e_{τ*(ℓ)}` for all trees `τ` with `r`
vertices and all leaves `ℓ` of `τ`. -/
def EPspan (r : ℕ) : Submodule K (RTree → K) :=
  Submodule.span K {x | ∃ S : List (List RTree), order (ofSpine S) = r ∧ x = epVec K S}

variable {K}

theorem cls_invariant (t : RTree) : Invariant (cls K t) := fun x y h => by simp only [cls, h.key_eq]

theorem cls_support {t x : RTree} (h : order x ≠ order t) : cls K t x = 0 := by
  rw [cls, ite_eq_right_iff]; exact fun h' => absurd (key_eq_iff_iso.1 h').order_eq h

theorem cls_congr {t t' : RTree} (h : key t = key t') : cls K t = cls K t' := by funext x; simp only [cls, h]

/-- The part of order `r` of a vector field with B-series coefficients `v`, in terms of elementary differentials:
`∑_{|τ| = r} v(τ)/σ(τ) e_τ`. -/
def orderPart (v : RTree → K) (r : ℕ) : RTree → K := fun t => if order t = r then v t / symmetry t else 0

theorem orderPart_invariant {v : RTree → K} (hv : Invariant v) (r : ℕ) : Invariant (orderPart v r) :=
  fun x y h => by simp only [orderPart, h.order_eq, h.symmetry_eq, hv h]

/-! ## Order conditions -/

variable {s : ℕ}

/-- The Runge-Kutta method `(A, b)` has classical order at least `p`: `Φ(τ) = 1/γ(τ)` for all trees with at most
`p` vertices. -/
def HasOrder (A : Fin s → Fin s → K) (b : Fin s → K) (p : ℕ) : Prop :=
  ∀ t : RTree, order t ≤ p → Phi A b t = (density t : K)⁻¹

/-- The Runge-Kutta method `(A, b)` is consistent and energy-preserving of order at least `q`: the terms of order
`2, …, q` of its modified vector field lie in the energy-preserving subspace. -/
def HasEnergyOrder (A : Fin s → Fin s → K) (b : Fin s → K) (q : ℕ) : Prop :=
  (1 ≤ q → modified (Phi A b) leaf = 1) ∧
    ∀ r, 2 ≤ r → r ≤ q → orderPart (modified (Phi A b)) r ∈ EPspan K r

/-- Explicit methods: `A` is strictly lower triangular. -/
def Explicit (A : Fin s → Fin s → K) : Prop := ∀ i j, i ≤ j → A i j = 0

theorem HasOrder.mono {A : Fin s → Fin s → K} {b : Fin s → K} {p p' : ℕ} (h : HasOrder A b p) (hp : p' ≤ p) :
    HasOrder A b p' := fun t ht => h t (ht.trans hp)

theorem HasEnergyOrder.mono {A : Fin s → Fin s → K} {b : Fin s → K} {q q' : ℕ} (h : HasEnergyOrder A b q)
    (hq : q' ≤ q) : HasEnergyOrder A b q' :=
  ⟨fun h1 => h.1 (h1.trans hq), fun r h2 hr => h.2 r h2 (hr.trans hq)⟩

theorem modified_leaf (u : RTree → K) : modified u leaf = u leaf := by
  rw [modified_rec, leaf, cuts_node, cutsL_nil]; simp

end EP

/-! ## Meaning of the boolean checkers -/

namespace Table

theorem allB_iff {α : Type} {p : α → Bool} {l : List α} : allB p l = true ↔ ∀ a ∈ l, p a = true := by
  induction l with
  | nil => simp [allB]
  | cons a l ih => rw [allB]; cases h : p a <;> simp [h, ih]

theorem memNat_iff {a : ℕ} {l : List ℕ} : memNat a l = true ↔ a ∈ l := by
  induction l with
  | nil => simp [memNat]
  | cons b l ih =>
    rw [memNat]
    by_cases h : a = b
    · subst h; simp
    · rw [Bool.eq_false_iff.2 (fun h' => h (Nat.eq_of_beq_eq_true h')), Bool.cond_false, ih]; simp [h]

theorem nodupNat_iff {l : List ℕ} : nodupNat l = true ↔ l.Nodup := by
  induction l with
  | nil => simp [nodupNat]
  | cons b l ih =>
    rw [nodupNat, List.nodup_cons, ← ih, ← memNat_iff]
    cases memNat b l <;> simp

theorem sgn_eq (m : ℕ) : sgn m = (-1) ^ m := by
  induction m with
  | zero => rfl
  | succ m ih => rw [sgn, ih, pow_succ]; ring

theorem mem_forests : ∀ (fuel : ℕ) (cs : List RTree), orderL cs ≤ fuel → cs ∈ forests fuel (orderL cs)
  | _, [], _ => by simp [orderL, forests]
  | 0, c :: cs, h => by have := order_pos c; rw [orderL] at h; omega
  | f + 1, .node cs :: ds, h => by
    have h1 : orderL (.node cs :: ds) = orderL cs + orderL ds + 1 := by rw [orderL, order_node]; omega
    rw [h1] at h
    rw [h1, forests]
    refine List.mem_flatMap.2 ⟨orderL cs, List.mem_range.2 (by omega), List.mem_flatMap.2
      ⟨cs, mem_forests f cs (by omega), List.mem_map.2 ⟨ds, ?_, rfl⟩⟩⟩
    rw [show orderL cs + orderL ds - orderL cs = orderL ds by omega]
    exact mem_forests f ds (by omega)

theorem spineOf_map (S : List (List RTree)) : spineOf (S.map .node) = S := by
  rw [spineOf, List.map_map]; exact (List.map_congr_left fun _ _ => rfl).trans (List.map_id S)

/-! ## The table lists all rooted trees with at most eight vertices exactly once -/

theorem rec_eq {i : ℕ} (hi : i < 200) : ∃ h : i < recs.length, rec i = recs[i] := by
  have h : i < recs.length := by rw [recs_length]; exact hi
  exact ⟨h, by rw [rec, List.getD_eq_getElem?_getD, List.getElem?_eq_getElem h, Option.getD_some]⟩

theorem rec_mem {i : ℕ} (hi : i < 200) : rec i ∈ recs := by
  obtain ⟨h, h'⟩ := rec_eq hi; rw [h']; exact List.getElem_mem h

theorem exists_index {x : Rec} (hx : x ∈ recs) : ∃ i < 200, rec i = x := by
  obtain ⟨i, h, rfl⟩ := List.mem_iff_getElem.1 hx
  have h2 : i < 200 := by rw [recs_length] at h; exact h
  exact ⟨i, h2, (rec_eq h2).2⟩

theorem checkRec_iff {r : Rec} (h : checkRec r = true) : r.tree.order = r.order ∧ r.tree.density = r.gamma ∧
    r.tree.symmetry = r.sigma ∧ key r.tree = nodeKey (r.children.map fun c => key (tree c)) := by
  simp only [checkRec, Bool.and_eq_true] at h
  exact ⟨Nat.eq_of_beq_eq_true h.1.1.1, Nat.eq_of_beq_eq_true h.1.1.2, Nat.eq_of_beq_eq_true h.1.2,
    Nat.eq_of_beq_eq_true h.2⟩

/-- Columns `order`, `gamma`, `sigma` and `children` of the referee's table are correct. -/
theorem tables_scalars {i : ℕ} (hi : i < 200) : order (tree i) = (rec i).order ∧ density (tree i) = (rec i).gamma ∧
    symmetry (tree i) = (rec i).sigma ∧ Iso (tree i) (.node ((rec i).children.map tree)) := by
  obtain ⟨h1, h2, h3, h4⟩ := checkRec_iff (allB_iff.1 checkRecs _ (rec_mem hi))
  refine ⟨h1, h2, h3, key_eq_iff_iso.1 ?_⟩
  rw [tree, h4, key_node, List.map_map]; rfl

theorem tree_key_inj {i j : ℕ} (hi : i < 200) (hj : j < 200) (h : key (tree i) = key (tree j)) : i = j := by
  have hn := nodupNat_iff.1 allKeys_nodup
  obtain ⟨hi', ei⟩ := rec_eq hi
  obtain ⟨hj', ej⟩ := rec_eq hj
  have hi2 : i < allKeys.length := by rw [allKeys, List.length_map]; exact hi'
  have hj2 : j < allKeys.length := by rw [allKeys, List.length_map]; exact hj'
  have h1 : allKeys[i] = key (tree i) := by simp only [allKeys, List.getElem_map, tree, ei]
  have h2 : allKeys[j] = key (tree j) := by simp only [allKeys, List.getElem_map, tree, ej]
  exact (hn.getElem_inj_iff).1 (by rw [h1, h2, h])

theorem mem_keysOfOrder {k r : ℕ} : k ∈ keysOfOrder r ↔ ∃ i < 200, (rec i).order = r ∧ key (tree i) = k := by
  simp only [keysOfOrder, List.mem_map, List.mem_filter]
  constructor
  · rintro ⟨x, ⟨hx, ho⟩, hk⟩
    obtain ⟨i, hi, rfl⟩ := exists_index hx
    exact ⟨i, hi, Nat.eq_of_beq_eq_true ho, hk⟩
  · rintro ⟨i, hi, ho, hk⟩
    exact ⟨rec i, ⟨rec_mem hi, by rw [ho]; exact Nat.beq_refl r⟩, hk⟩

/-- Every rooted tree with at most eight vertices is isomorphic to exactly one tree of the referee's table. -/
theorem tables_complete {t : RTree} (ht : order t ≤ 8) : ∃! i, i < 200 ∧ Iso (tree i) t := by
  obtain ⟨cs⟩ := t
  rw [order_node] at ht
  have h1 := allB_iff.1 complete (orderL cs) (List.mem_range.2 (by omega))
  have h2 := memNat_iff.1 (allB_iff.1 h1 cs (mem_forests 7 cs (by omega)))
  obtain ⟨i, hi, _, hk⟩ := mem_keysOfOrder.1 h2
  exact ⟨i, ⟨hi, key_eq_iff_iso.1 hk⟩, fun j hj => tree_key_inj hj.1 hi (by rw [key_eq_iff_iso.2 hj.2, hk])⟩

end Table

/-- Isomorphism as an equivalence relation. -/
def isoSetoid : Setoid RTree := ⟨Iso, Iso.refl, Iso.symm, Iso.trans⟩

/-- Unlabelled, unordered rooted trees with `r` vertices. -/
def UTree (r : ℕ) : Type := Quotient (isoSetoid.comap (Subtype.val : {t : RTree // order t = r} → RTree))

/-- The unlabelled tree of a plane tree. -/
def UTree.mk {r : ℕ} (t : RTree) (h : order t = r) : UTree r := Quotient.mk (isoSetoid.comap Subtype.val) ⟨t, h⟩

theorem UTree.ind {r : ℕ} {P : UTree r → Prop} (h : ∀ t h, P (.mk t h)) (x : UTree r) : P x :=
  Quotient.ind (fun t => h t.1 t.2) x

theorem UTree.sound {r : ℕ} {t u : RTree} (ht : order t = r) (hu : order u = r) (h : Iso t u) :
    UTree.mk t ht = UTree.mk u hu := Quotient.sound (s := isoSetoid.comap Subtype.val) h

namespace Table

/-- The isomorphism key of an unlabelled rooted tree. -/
def ukey {r : ℕ} (h : r ≤ 8) (x : UTree r) : {k // k ∈ (keysOfOrder r).toFinset} :=
  Quotient.lift (s := isoSetoid.comap Subtype.val) (fun t : {t : RTree // order t = r} =>
    (⟨key t.1, by
      obtain ⟨i, hi, _⟩ := tables_complete (t := t.1) (by rw [t.2]; exact h)
      exact List.mem_toFinset.2 (mem_keysOfOrder.2 ⟨i, hi.1, by rw [← (tables_scalars hi.1).1, hi.2.order_eq, t.2],
        hi.2.key_eq⟩)⟩ : {k // k ∈ (keysOfOrder r).toFinset}))
    (fun _ _ h => Subtype.ext (Iso.key_eq h)) x

theorem ukey_bijective {r : ℕ} (h : r ≤ 8) : Function.Bijective (ukey h) := by
  constructor
  · intro x y hxy
    induction x using Quotient.inductionOn with | _ x
    induction y using Quotient.inductionOn with | _ y
    exact Quotient.sound (s := isoSetoid.comap Subtype.val) (key_eq_iff_iso.1 (congrArg Subtype.val hxy))
  · rintro ⟨k, hk⟩
    obtain ⟨i, hi, ho, hk'⟩ := mem_keysOfOrder.1 (List.mem_toFinset.1 hk)
    exact ⟨Quotient.mk (isoSetoid.comap Subtype.val) ⟨tree i, (tables_scalars hi).1.trans ho⟩, Subtype.ext hk'⟩

theorem keysOfOrder_nodup (r : ℕ) : (keysOfOrder r).Nodup :=
  (nodupNat_iff.1 allKeys_nodup).sublist (List.filter_sublist.map _)

theorem card_UTree_eq {r : ℕ} (h : r ≤ 8) : Nat.card (UTree r) = (keysOfOrder r).length := by
  rw [Nat.card_congr (Equiv.ofBijective _ (ukey_bijective h)), Nat.card_eq_fintype_card, Fintype.card_coe,
    List.toFinset_card_of_nodup (keysOfOrder_nodup r)]

end Table

/-- There are exactly 1, 1, 2, 4, 9, 20, 48, 115 rooted trees with 1, …, 8 vertices. -/
theorem card_UTree : (List.range' 1 8).map (fun r => Nat.card (UTree r)) = [1, 1, 2, 4, 9, 20, 48, 115] := by
  have h := Table.counts
  simp only [List.range, List.range.loop, List.map_cons, List.map_nil, List.cons.injEq, and_true] at h
  obtain ⟨_, h1, h2, h3, h4, h5, h6, h7, h8, _⟩ := h
  have e : ∀ {r n : ℕ}, r ≤ 8 → (Table.keysOfOrder r).length = n → Nat.card (UTree r) = n :=
    fun hr h => (Table.card_UTree_eq hr).trans h
  change [Nat.card (UTree 1), Nat.card (UTree 2), Nat.card (UTree 3), Nat.card (UTree 4), Nat.card (UTree 5),
    Nat.card (UTree 6), Nat.card (UTree 7), Nat.card (UTree 8)] = _
  rw [e (by norm_num) h1, e (by norm_num) h2, e (by norm_num) h3, e (by norm_num) h4, e (by norm_num) h5,
    e (by norm_num) h6, e (by norm_num) h7, e (by norm_num) h8]

/-! ## Theorem 1: the annihilator rows vanish on all energy-preserving vectors -/

section Annihilators
open Table
variable {K : Type*} [Field K]

/-- Value of a row of the referee's annihilator table on a formal sum of trees: `∑ aᵢ x(τᵢ)`. -/
def pairing (row : List (ℕ × ℤ)) : (RTree → K) →ₗ[K] K where
  toFun x := (row.map fun p => (p.2 : K) * x (tree p.1)).sum
  map_add' x y := by simp only [Pi.add_apply, mul_add, List.sum_map_add]
  map_smul' c x := by
    simp only [Pi.smul_apply, smul_eq_mul, RingHom.id_apply, ← List.sum_map_mul_left]
    congr 1; exact List.map_congr_left fun p _ => by ring

theorem pairing_apply (row : List (ℕ × ℤ)) (x : RTree → K) :
    pairing row x = (row.map fun p => (p.2 : K) * x (tree p.1)).sum := rfl

theorem cond_beq {α : Type*} (a b : ℕ) (x y : α) : (bif Nat.beq a b then x else y) = if a = b then x else y := by
  by_cases h : a = b
  · subst h; simp
  · rw [Bool.eq_false_iff.2 (fun h' => h (Nat.eq_of_beq_eq_true h')), Bool.cond_false, ite_eq_right h]

theorem rowKeys_cons (p : ℕ × ℤ) (l : List (ℕ × ℤ)) : rowKeys (p :: l) = (key (tree p.1), p.2) :: rowKeys l := by
  rw [rowKeys, List.map_cons, rowKeys]

theorem pairing_cls (t : RTree) : ∀ row : List (ℕ × ℤ),
    pairing row (cls K t) = ((evalAt (key t) (rowKeys row) : ℤ) : K)
  | [] => by simp [pairing_apply, rowKeys, evalAt]
  | (j, c) :: l => by
    have ih := pairing_cls t l
    rw [pairing_apply] at ih
    rw [pairing_apply, List.map_cons, List.sum_cons, ih, rowKeys_cons, evalAt, cond_beq, cls]
    by_cases h : key (tree j) = key t
    · rw [ite_eq_left h, ite_eq_left h.symm]; push_cast; ring
    · rw [ite_eq_right h, ite_eq_right (Ne.symm h)]; ring

/-- **Theorem 1.** Every annihilator row of `referee/tables_order8.json` is exactly orthogonal to every
energy-preserving vector `e_τ + (-1)^m e_{τ*(ℓ)}`, for every tree `τ` with at most eight vertices and every leaf
`ℓ` of `τ`; over every field. -/
theorem tables_annihilator_sound {r : ℕ} (hr : r ≤ 8) {row : List (ℕ × ℤ)} (hrow : row ∈ ann r)
    {S : List (List RTree)} (hS : order (ofSpine S) = r) : pairing row (epVec K S) = 0 := by
  obtain ⟨n, rfl⟩ : ∃ n, r = n + 1 := ⟨r - 1, by have := order_pos (ofSpine S); omega⟩
  rw [order_ofSpine] at hS
  have hn : orderL (S.map .node) = n := by omega
  have h1 := allB_iff.1 orth n (List.mem_range.2 (by omega))
  have h2 := allB_iff.1 h1 (S.map .node) (hn ▸ mem_forests 7 _ (by omega))
  rw [spineOf_map] at h2
  have h3 := allB_iff.1 h2 (rowKeys row) (List.mem_map_of_mem hrow)
  have h4 := congrArg (Int.cast : ℤ → K) (eq_of_beq h3)
  rw [sgn_eq] at h4
  rw [epVec, map_add, map_smul, pairing_cls, pairing_cls, smul_eq_mul]
  push_cast at h4; exact h4

/-- Theorem 1, stated for a tree with a distinguished leaf. -/
theorem tables_annihilator_sound' {r : ℕ} (hr : r ≤ 8) {row : List (ℕ × ℤ)} (hrow : row ∈ ann r)
    {t : RTree} {S : List (List RTree)} (h : LeafSpine t S) (ht : order t = r) :
    pairing row (cls K t + (-1 : K) ^ S.length • cls K (conjSpine S)) = 0 := by
  rw [cls_congr h.iso.key_eq.symm]
  exact tables_annihilator_sound hr hrow (h.iso.order_eq.trans ht)

theorem EPspan_le_ker {r : ℕ} (hr : r ≤ 8) {row : List (ℕ × ℤ)} (hrow : row ∈ ann r) :
    EPspan K r ≤ LinearMap.ker (pairing row) :=
  Submodule.span_le.2 fun x ⟨S, hS, hx⟩ => by
    rw [hx]; exact tables_annihilator_sound hr hrow hS

/-! ## Exactness: the rows characterise the energy-preserving subspace -/

theorem coeffAt_cons (i j : ℕ) (c : ℤ) (l : List (ℕ × ℤ)) :
    coeffAt i ((j, c) :: l) = (if i = j then c else 0) + coeffAt i l := by
  rw [coeffAt, cond_beq]; split_ifs <;> simp

theorem sum_row {f : ℕ → K} {I : Finset ℕ} : ∀ {row : List (ℕ × ℤ)}, (∀ p ∈ row, p.1 ∈ I) →
    (row.map fun p => (p.2 : K) * f p.1).sum = ∑ i ∈ I, (coeffAt i row : K) * f i
  | [], _ => by simp [coeffAt]
  | (j, c) :: l, h => by
    rw [List.map_cons, List.sum_cons, sum_row fun p hp => h p (List.mem_cons_of_mem _ hp)]
    simp only [coeffAt_cons, Int.cast_add, add_mul, Finset.sum_add_distrib]
    congr 1
    rw [Finset.sum_eq_single j]
    · simp
    · intro b _ hb; simp [hb]
    · intro hj; exact absurd (h (j, c) List.mem_cons_self) hj

/-- Indices of the trees with `r` vertices. -/
def idx (r : ℕ) : Finset ℕ := (Finset.range 200).filter fun i => (rec i).order = r

theorem mem_idx {i r : ℕ} : i ∈ idx r ↔ i < 200 ∧ (rec i).order = r := by simp [idx]

theorem mem_idx_of_row {r : ℕ} (hr : r ≤ 8) {row : List (ℕ × ℤ)} (hrow : row ∈ ann r) :
    ∀ p ∈ row, p.1 ∈ idx r := fun p hp => by
  have h := allB_iff.1 (allB_iff.1 (allB_iff.1 rowOrder r (List.mem_range.2 (by omega))) row hrow) p hp
  rw [Bool.and_eq_true] at h
  exact mem_idx.2 ⟨Nat.le_of_ble_eq_true h.2, Nat.eq_of_beq_eq_true h.1⟩

theorem pairing_eq_sum {r : ℕ} (hr : r ≤ 8) {row : List (ℕ × ℤ)} (hrow : row ∈ ann r) (x : RTree → K) :
    pairing row x = ∑ i ∈ idx r, (coeffAt i row : K) * x (tree i) :=
  sum_row (f := fun i => x (tree i)) (mem_idx_of_row hr hrow)

theorem cls_tree {i j : ℕ} (hi : i < 200) (hj : j < 200) : cls K (tree j) (tree i) = if i = j then 1 else 0 := by
  rw [cls]
  by_cases h : i = j
  · subst h; simp
  · rw [ite_eq_right h, ite_eq_right fun h' => h (tree_key_inj hi hj h')]

theorem pairing_cls_tree {r : ℕ} (hr : r ≤ 8) {row : List (ℕ × ℤ)} (hrow : row ∈ ann r) {j : ℕ} (hj : j ∈ idx r) :
    pairing row (cls K (tree j)) = coeffAt j row := by
  rw [pairing_eq_sum hr hrow, Finset.sum_eq_single j]
  · rw [cls_tree (mem_idx.1 hj).1 (mem_idx.1 hj).1]; simp
  · intro i hi hij; rw [cls_tree (mem_idx.1 hi).1 (mem_idx.1 hj).1, ite_eq_right hij, mul_zero]
  · exact fun h => absurd hj h

/-- An invariant function supported on trees with `r ≤ 8` vertices is a combination of the trees of the table. -/
theorem expand_cls {r : ℕ} (hr : r ≤ 8) {x : RTree → K} (hx : Invariant x) (h0 : ∀ t, order t ≠ r → x t = 0) :
    x = ∑ i ∈ idx r, x (tree i) • cls K (tree i) := by
  funext t
  rw [Finset.sum_apply]
  by_cases ht : order t = r
  · obtain ⟨i, ⟨hi, hiso⟩, huniq⟩ := tables_complete (t := t) (by omega)
    have hi' : i ∈ idx r := mem_idx.2 ⟨hi, by rw [← (tables_scalars hi).1, hiso.order_eq, ht]⟩
    rw [Finset.sum_eq_single i]
    · rw [Pi.smul_apply, cls, ite_eq_left hiso.key_eq.symm, smul_eq_mul, mul_one, hx hiso]
    · intro j hj hji
      have h : ¬ key t = key (tree j) := fun h => hji (huniq j ⟨(mem_idx.1 hj).1, key_eq_iff_iso.1 h.symm⟩)
      rw [Pi.smul_apply, cls, ite_eq_right h, smul_zero]
    · exact fun h => absurd hi' h
  · rw [h0 t ht, Finset.sum_eq_zero]
    intro j hj
    rw [Pi.smul_apply, cls_support, smul_zero]
    rw [(tables_scalars (mem_idx.1 hj).1).1, (mem_idx.1 hj).2]; exact ht

/-- Value of a formal sum of keys. -/
def evalF (l : List (ℕ × ℤ)) (g : ℕ → K) : K := (l.map fun p => (p.2 : K) * g p.1).sum

theorem evalF_cons (p : ℕ × ℤ) (l : List (ℕ × ℤ)) (g : ℕ → K) : evalF (p :: l) g = p.2 * g p.1 + evalF l g := by
  simp [evalF]

theorem evalF_addInt (k : ℕ) (c : ℤ) (g : ℕ → K) : ∀ l, evalF (addInt k c l) g = c * g k + evalF l g
  | [] => by simp [addInt, evalF]
  | (k', c') :: l => by
    rw [addInt, cond_beq]
    split_ifs with h
    · subst h; rw [evalF_cons, evalF_cons]; push_cast; ring
    · cases Nat.ble k k'
      · rw [Bool.cond_false, evalF_cons, evalF_addInt k c g l, evalF_cons]; ring
      · rw [Bool.cond_true, evalF_cons, evalF_cons]

theorem evalF_collectInt (g : ℕ → K) : ∀ l, evalF (collectInt l) g = evalF l g
  | [] => rfl
  | (k, c) :: l => by rw [collectInt, evalF_addInt, evalF_collectInt g l, evalF_cons]

theorem evalF_of_isZeroSum {l : List (ℕ × ℤ)} (h : isZeroSum l = true) (g : ℕ → K) : evalF l g = 0 := by
  rw [← evalF_collectInt, evalF]
  refine List.sum_eq_zero fun x hx => ?_
  obtain ⟨p, hp, rfl⟩ := List.mem_map.1 hx
  have h1 : p.2 = 0 := eq_of_beq (allB_iff.1 h p hp)
  rw [h1]; simp

theorem evalF_append (l l' : List (ℕ × ℤ)) (g : ℕ → K) : evalF (l ++ l') g = evalF l g + evalF l' g := by
  simp [evalF]

theorem evalF_combo (t : RTree) : ∀ l : List (ℤ × List (List RTree)),
    evalF (l.flatMap fun p => epSum p.1 p.2) (fun k => if key t = k then (1 : K) else 0) =
      (l.map fun p => (p.1 : K) • epVec K p.2).sum t
  | [] => rfl
  | p :: l => by
    rw [List.flatMap_cons, evalF_append, evalF_combo t l, List.map_cons, List.sum_cons, Pi.add_apply]
    congr 1
    simp only [epSum, evalF, List.map_cons, List.map_nil, List.sum_cons, List.sum_nil, sgn_eq, epVec, cls,
      Pi.smul_apply, Pi.add_apply, smul_eq_mul]
    push_cast; ring

/-- Meaning of the certificates of `PepRK/EPCert.lean`. -/
theorem cert_sound {r : ℕ} (h2 : 2 ≤ r) (hr : r ≤ 8) {i : ℕ} (hi : i ∈ idx r) : ∃ (e : ℤ) (j : ℕ),
    ((2 : K) • cls K (tree i) - (2 * e : K) • cls K (tree j) ∈ EPspan K r) ∧
    (∀ row ∈ ann r, coeffAt i row = if repOf row = j then coeffAt (repOf row) row * e else 0) ∧
    (e = 0 ∨ ∃ row ∈ ann r, repOf row = j) := by
  have hr' : r ∈ [2, 3, 4, 5, 6, 7, 8] := by simp only [List.mem_cons, List.not_mem_nil]; omega
  have h := allB_iff.1 epExact r hr'
  rw [checkEP, Bool.and_eq_true] at h
  have h3 := allB_iff.1 h.2 i (List.mem_range.2 (mem_idx.1 hi).1)
  rw [cond_beq, ite_eq_left (mem_idx.1 hi).2, memNat_iff] at h3
  obtain ⟨c, hc, rfl⟩ := List.mem_map.1 h3
  have h4 := allB_iff.1 h.1 c hc
  simp only [Bool.and_eq_true] at h4
  obtain ⟨⟨h5, h6⟩, _⟩ := h4
  have h7 := allB_iff.1 (allB_iff.1 epOrder r hr') c hc
  refine ⟨c.x, c.rep, ?_, ?_, ?_⟩
  · have h8 : (2 : K) • cls K (tree c.tree) - (2 * c.x : K) • cls K (tree c.rep) =
        (c.combo.map fun p => (p.1 : K) • epVec K p.2).sum := by
      funext t
      have h9 := evalF_of_isZeroSum h5 (fun k => if key t = k then (1 : K) else 0)
      rw [evalF_cons, evalF_cons, evalF_combo] at h9
      simp only [Pi.sub_apply, Pi.smul_apply, smul_eq_mul, cls]
      push_cast at h9
      linear_combination -h9
    rw [h8]
    refine list_sum_mem fun x hx => ?_
    obtain ⟨p, hp, rfl⟩ := List.mem_map.1 hx
    exact Submodule.smul_mem _ _ (Submodule.subset_span ⟨p.2, Nat.eq_of_beq_eq_true (allB_iff.1 h7 p hp), rfl⟩)
  · intro row hrow
    rw [checkRep, Bool.and_eq_true] at h6
    have h9 := allB_iff.1 h6.1 row hrow
    rw [cond_beq] at h9
    split_ifs at h9 ⊢ with h10
    · exact eq_of_beq h9
    · exact eq_of_beq h9
  · rw [checkRep, Bool.and_eq_true, Bool.or_eq_true] at h6
    rcases h6.2 with h9 | h9
    · exact .inl (eq_of_beq h9)
    · obtain ⟨row, hrow, h10⟩ := List.mem_map.1 (memNat_iff.1 h9)
      exact .inr ⟨row, hrow, h10⟩

/-- The coefficient of the representative tree of a row is `±1`. -/
theorem coeffAt_rep {r : ℕ} (h2 : 2 ≤ r) (hr : r ≤ 8) {row : List (ℕ × ℤ)} (hrow : row ∈ ann r) :
    (coeffAt (repOf row) row = 1 ∨ coeffAt (repOf row) row = -1) ∧ repOf row ∈ idx r := by
  have hr' : r ∈ [2, 3, 4, 5, 6, 7, 8] := by simp only [List.mem_cons, List.not_mem_nil]; omega
  have h := allB_iff.1 epUnit r hr'
  rw [checkUnit, Bool.and_eq_true] at h
  have h3 := allB_iff.1 h.2 row hrow
  rw [Bool.or_eq_true] at h3
  have h4 : coeffAt (repOf row) row = 1 ∨ coeffAt (repOf row) row = -1 := h3.imp eq_of_beq eq_of_beq
  refine ⟨h4, ?_⟩
  cases row with
  | nil => simp [coeffAt] at h4
  | cons p l => exact mem_idx_of_row hr hrow p List.mem_cons_self

theorem repOf_nodup {r : ℕ} (h2 : 2 ≤ r) (hr : r ≤ 8) : ((ann r).map repOf).Nodup := by
  have hr' : r ∈ [2, 3, 4, 5, 6, 7, 8] := by simp only [List.mem_cons, List.not_mem_nil]; omega
  have h := allB_iff.1 epUnit r hr'
  rw [checkUnit, Bool.and_eq_true] at h
  exact nodupNat_iff.1 h.1

/-- **Exactness.** A formal sum of trees with `r` vertices (`2 ≤ r ≤ 8`) is energy-preserving if and only if it is
annihilated by all rows of order `r` of the referee's table. -/
theorem tables_annihilator_exact [CharZero K] {r : ℕ} (h2 : 2 ≤ r) (hr : r ≤ 8) {x : RTree → K} (hx : Invariant x)
    (h0 : ∀ t, order t ≠ r → x t = 0) : x ∈ EPspan K r ↔ ∀ row ∈ ann r, pairing row x = 0 := by
  classical
  refine ⟨fun h row hrow => EPspan_le_ker hr hrow h, fun h => ?_⟩
  choose! e j h3 h4 h5 using fun i (hi : i ∈ idx r) => cert_sound (K := K) h2 hr hi
  have h6 : ∑ i ∈ idx r, x (tree i) • ((2 : K) • cls K (tree i) - (2 * e i : K) • cls K (tree (j i))) ∈ EPspan K r :=
    Submodule.sum_mem _ fun i hi => Submodule.smul_mem _ _ (h3 i hi)
  have h7 : ∑ i ∈ idx r, (x (tree i) * e i) • cls K (tree (j i)) = 0 := by
    rw [← Finset.sum_fiberwise_of_maps_to (g := j) (t := (idx r).image j)
      (fun i hi => Finset.mem_image_of_mem j hi)]
    refine Finset.sum_eq_zero fun k _ => ?_
    have h8 : ∑ i ∈ (idx r).filter (fun i => j i = k), (x (tree i) * e i) • cls K (tree (j i)) =
        (∑ i ∈ (idx r).filter (fun i => j i = k), x (tree i) * e i) • cls K (tree k) := by
      rw [Finset.sum_smul]
      exact Finset.sum_congr rfl fun i hi => by rw [(Finset.mem_filter.1 hi).2]
    rw [h8]
    by_cases hk : ∃ row ∈ ann r, repOf row = k
    · obtain ⟨row, hrow, rfl⟩ := hk
      have h9 := h row hrow
      rw [pairing_eq_sum hr hrow] at h9
      have h10 : ∑ i ∈ idx r, (coeffAt i row : K) * x (tree i) = (coeffAt (repOf row) row : K) *
          ∑ i ∈ (idx r).filter (fun i => j i = repOf row), x (tree i) * e i := by
        rw [Finset.mul_sum, Finset.sum_filter]
        refine Finset.sum_congr rfl fun i hi => ?_
        rw [h4 i hi row hrow]
        by_cases h11 : j i = repOf row
        · rw [ite_eq_left h11, ite_eq_left h11.symm]; push_cast; ring
        · rw [ite_eq_right h11, ite_eq_right (Ne.symm h11)]; simp
      have h12 : (coeffAt (repOf row) row : K) ≠ 0 := by
        rcases (coeffAt_rep h2 hr hrow).1 with h | h <;> rw [h] <;> simp
      rw [h10] at h9
      rw [(mul_eq_zero.1 h9).resolve_left h12, zero_smul]
    · rw [Finset.sum_eq_zero, zero_smul]
      intro i hi
      obtain ⟨hi, hik⟩ := Finset.mem_filter.1 hi
      rcases h5 i hi with h9 | ⟨row, hrow, h9⟩
      · rw [h9]; simp
      · exact absurd ⟨row, hrow, h9.trans hik⟩ hk
  have h8 : ∑ i ∈ idx r, x (tree i) • ((2 : K) • cls K (tree i) - (2 * e i : K) • cls K (tree (j i))) = (2 : K) • x := by
    conv_rhs => rw [expand_cls hr hx h0]
    rw [Finset.smul_sum, ← sub_eq_zero, ← Finset.sum_sub_distrib]
    have h9 : ∑ i ∈ idx r, (-2 : K) • ((x (tree i) * e i) • cls K (tree (j i))) = 0 := by
      rw [← Finset.smul_sum, h7, smul_zero]
    rw [← h9]
    refine Finset.sum_congr rfl fun i _ => ?_
    module
  rw [h8] at h6
  have h9 := Submodule.smul_mem _ (2 : K)⁻¹ h6
  rwa [smul_smul, inv_mul_cancel₀ two_ne_zero, one_smul] at h9

/-! ## Ranks and dimensions -/

/-- Extension by zero of a function on unlabelled trees with `r` vertices to a function on all rooted trees. -/
def extend (r : ℕ) : (UTree r → K) →ₗ[K] (RTree → K) where
  toFun x t := if h : order t = r then x (.mk t h) else 0
  map_add' x y := by funext t; simp only [Pi.add_apply]; split_ifs <;> simp
  map_smul' c x := by funext t; simp only [Pi.smul_apply, RingHom.id_apply]; split_ifs <;> simp

theorem extend_injective (r : ℕ) : Function.Injective (extend (K := K) r) := fun x y h => by
  funext q
  induction q using UTree.ind with | _ t ht
  have h1 := congrFun h t
  simpa only [extend, LinearMap.coe_mk, AddHom.coe_mk, dite_eq_left ht] using h1

theorem extend_invariant (r : ℕ) (x : UTree r → K) : Invariant (extend r x) := fun t u h => by
  simp only [extend, LinearMap.coe_mk, AddHom.coe_mk]
  by_cases ht : order t = r
  · have hu : order u = r := h.order_eq ▸ ht
    rw [dite_eq_left ht, dite_eq_left hu]
    exact congrArg x (UTree.sound ht hu h)
  · have hu : ¬ order u = r := h.order_eq ▸ ht
    rw [dite_eq_right ht, dite_eq_right hu]

theorem extend_support (r : ℕ) (x : UTree r → K) (t : RTree) (h : order t ≠ r) : extend r x t = 0 := by
  simp only [extend, LinearMap.coe_mk, AddHom.coe_mk, dite_eq_right h]

/-- Invariant functions supported on trees with `r` vertices are the functions on unlabelled trees. -/
theorem exists_extend (r : ℕ) {x : RTree → K} (hx : Invariant x) (h0 : ∀ t, order t ≠ r → x t = 0) :
    ∃ y, extend r y = x := by
  refine ⟨Quotient.lift (s := isoSetoid.comap Subtype.val) (fun t => x t.1) (fun _ _ h => hx h), ?_⟩
  funext t
  simp only [extend, LinearMap.coe_mk, AddHom.coe_mk]
  split_ifs with h
  · rfl
  · exact (h0 t h).symm

theorem epVec_invariant (S : List (List RTree)) : Invariant (epVec K S) := fun t u h => by
  simp only [epVec, Pi.add_apply, Pi.smul_apply, cls_invariant _ h]

theorem epVec_support {S : List (List RTree)} {t : RTree} (h : order t ≠ order (ofSpine S)) : epVec K S t = 0 := by
  simp only [epVec, Pi.add_apply, Pi.smul_apply, cls_support h, cls_support (order_conjSpine S ▸ h), smul_zero,
    add_zero]

theorem EPspan_le_range (r : ℕ) : EPspan K r ≤ LinearMap.range (extend (K := K) r) :=
  Submodule.span_le.2 fun x ⟨S, hS, hx⟩ => by
    rw [hx]; exact exists_extend r (epVec_invariant S) fun t ht => epVec_support (by rwa [hS])

/-- All annihilator rows of order `r` as one linear map on formal sums of unlabelled trees. -/
def rowsMap (r : ℕ) : (UTree r → K) →ₗ[K] (Fin (ann r).length → K) :=
  LinearMap.pi fun k => (pairing (ann r)[k]).comp (extend r)

/-- For every row there is a formal sum of trees on which it takes the value 1 and all other rows vanish. -/
theorem exists_dual [CharZero K] {r : ℕ} (h2 : 2 ≤ r) (hr : r ≤ 8) (k : Fin (ann r).length) : ∃ x : RTree → K,
    Invariant x ∧ (∀ t, order t ≠ r → x t = 0) ∧
      ∀ l : Fin (ann r).length, pairing (ann r)[l] x = if l = k then 1 else 0 := by
  have hrow : ∀ l : Fin (ann r).length, (ann r)[l] ∈ ann r := fun l => List.getElem_mem l.2
  obtain ⟨h3, h4⟩ := coeffAt_rep h2 hr (hrow k)
  have h5 := mem_idx.1 h4
  have hc : ((coeffAt (repOf (ann r)[k]) (ann r)[k] : ℤ) : K) ≠ 0 := by rcases h3 with h | h <;> rw [h] <;> simp
  obtain ⟨e, j, _, h7, _⟩ := cert_sound (K := K) h2 hr h4
  have h8 : ∀ l : Fin (ann r).length, l ≠ k → coeffAt (repOf (ann r)[k]) (ann r)[l] = 0 := by
    intro l hl
    have hk := h7 _ (hrow k)
    have hj : repOf (ann r)[k] = j := by
      by_contra hj
      rw [ite_eq_right hj] at hk
      rw [hk] at hc; simp at hc
    rw [h7 _ (hrow l), ite_eq_right]
    intro h9
    refine hl (Fin.ext ?_)
    have hn := repOf_nodup h2 hr
    refine (hn.getElem_inj_iff (hi := by simp) (hj := by simp)).1 ?_
    rw [List.getElem_map, List.getElem_map]
    exact h9.trans hj.symm
  refine ⟨((coeffAt (repOf (ann r)[k]) (ann r)[k] : ℤ) : K)⁻¹ • cls K (tree (repOf (ann r)[k])), ?_, ?_, ?_⟩
  · intro t u h; simp only [Pi.smul_apply, cls_invariant _ h]
  · intro t ht
    rw [Pi.smul_apply, cls_support, smul_zero]
    rw [(tables_scalars h5.1).1, h5.2]; exact ht
  · intro l
    rw [map_smul, pairing_cls_tree hr (hrow l) h4, smul_eq_mul]
    by_cases hl : l = k
    · subst hl; rw [ite_eq_left rfl, inv_mul_cancel₀ hc]
    · rw [ite_eq_right hl, h8 l hl]; simp

/-- The annihilator rows of each order are linearly independent: their number is the rank. -/
theorem tables_rows_independent [CharZero K] {r : ℕ} (h2 : 2 ≤ r) (hr : r ≤ 8) :
    LinearIndependent K fun k : Fin (ann r).length => pairing (K := K) (ann r)[k] := by
  rw [Fintype.linearIndependent_iff]
  intro g hg k
  obtain ⟨x, _, _, hx⟩ := exists_dual (K := K) h2 hr k
  have h := congrArg (fun f : (RTree → K) →ₗ[K] K => f x) hg
  simp only [LinearMap.sum_apply, LinearMap.smul_apply, hx, LinearMap.zero_apply, smul_eq_mul, mul_ite, mul_one,
    mul_zero, Finset.sum_ite_eq', Finset.mem_univ, ite_true] at h
  exact h

theorem rowsMap_surjective [CharZero K] {r : ℕ} (h2 : 2 ≤ r) (hr : r ≤ 8) : Function.Surjective (rowsMap (K := K) r) := by
  intro y
  choose x hx h0 hd using fun k => exists_dual (K := K) h2 hr k
  choose z hz using fun k => exists_extend r (hx k) (h0 k)
  refine ⟨∑ k, y k • z k, ?_⟩
  funext l
  simp only [rowsMap, LinearMap.pi_apply, LinearMap.comp_apply, map_sum, map_smul, hz, hd, smul_eq_mul, mul_ite,
    mul_one, mul_zero, Finset.sum_ite_eq, Finset.mem_univ, ite_true]

instance (r : ℕ) [h : Fact (r ≤ 8)] : Finite (UTree r) := Finite.of_injective _ (ukey_bijective h.out).1

theorem comap_extend_EPspan [CharZero K] {r : ℕ} (h2 : 2 ≤ r) (hr : r ≤ 8) :
    (EPspan K r).comap (extend r) = LinearMap.ker (rowsMap (K := K) r) := by
  ext y
  rw [Submodule.mem_comap, LinearMap.mem_ker,
    tables_annihilator_exact h2 hr (extend_invariant r y) (extend_support r y)]
  constructor
  · intro h; funext k; exact h _ (List.getElem_mem k.2)
  · intro h row hrow
    obtain ⟨k, hk, rfl⟩ := List.mem_iff_getElem.1 hrow
    exact congrFun h ⟨k, hk⟩

/-- Rank-nullity for the table: `dim EP_r + #rows = #trees`. -/
theorem finrank_EPspan_add [CharZero K] {r : ℕ} (h2 : 2 ≤ r) (hr : r ≤ 8) :
    Module.finrank K (EPspan K r) + (ann r).length = Nat.card (UTree r) := by
  have : Fact (r ≤ 8) := ⟨hr⟩
  have := Fintype.ofFinite (UTree r)
  have h := LinearMap.finrank_range_add_finrank_ker (rowsMap (K := K) r)
  rw [LinearMap.range_eq_top.2 (rowsMap_surjective h2 hr), finrank_top, Module.finrank_fin_fun,
    Module.finrank_fintype_fun_eq_card, ← comap_extend_EPspan h2 hr,
    (Submodule.comap_equiv_self_of_inj_of_le (extend_injective r) (EPspan_le_range r)).finrank_eq] at h
  rw [Nat.card_eq_fintype_card, add_comm]; exact h

theorem finrank_EPspan_one [CharZero K] : Module.finrank K (EPspan K 1) = 1 := by
  have h : {x | ∃ S : List (List RTree), order (ofSpine S) = 1 ∧ x = epVec K S} = {epVec K []} := by
    ext x
    rw [Set.mem_ofPred_eq, Set.mem_singleton_iff]
    constructor
    · rintro ⟨S, hS, rfl⟩
      cases S with
      | nil => rfl
      | cons F S => have := order_pos (ofSpine S); rw [ofSpine, order_node, orderL] at hS; omega
    · rintro rfl; exact ⟨[], order_leaf, rfl⟩
  rw [EPspan, h]
  refine finrank_span_singleton fun h' => ?_
  have h1 := congrFun h' leaf
  simp only [epVec, conjSpine, List.reverse_nil, ofSpine, List.length_nil, pow_zero, one_smul, Pi.add_apply, cls,
    ite_true, Pi.zero_apply] at h1
  norm_num at h1

/-- The energy-preserving subspaces have dimensions 1, 0, 1, 1, 5, 9, 29, 68 for orders 1, …, 8. -/
theorem finrank_EPspan [CharZero K] :
    (List.range' 1 8).map (fun r => Module.finrank K (EPspan K r)) = [1, 0, 1, 1, 5, 9, 29, 68] := by
  have hc : [Nat.card (UTree 1), Nat.card (UTree 2), Nat.card (UTree 3), Nat.card (UTree 4), Nat.card (UTree 5),
    Nat.card (UTree 6), Nat.card (UTree 7), Nat.card (UTree 8)] = _ := card_UTree
  have ha := annCounts
  simp only [List.range, List.range.loop, List.map_cons, List.map_nil, List.cons.injEq, and_true] at ha hc
  obtain ⟨_, c2, c3, c4, c5, c6, c7, c8⟩ := hc
  obtain ⟨_, _, a2, a3, a4, a5, a6, a7, a8, _⟩ := ha
  have e : ∀ {r m n k : ℕ}, 2 ≤ r → r ≤ 8 → Nat.card (UTree r) = n → (ann r).length = m → k + m = n →
      Module.finrank K (EPspan K r) = k := fun h2 h8 hn hm hk => by
    have := finrank_EPspan_add (K := K) h2 h8; omega
  change [Module.finrank K (EPspan K 1), Module.finrank K (EPspan K 2), Module.finrank K (EPspan K 3),
    Module.finrank K (EPspan K 4), Module.finrank K (EPspan K 5), Module.finrank K (EPspan K 6),
    Module.finrank K (EPspan K 7), Module.finrank K (EPspan K 8)] = _
  rw [finrank_EPspan_one, e (k := 0) (by norm_num) (by norm_num) c2 a2 rfl,
    e (k := 1) (by norm_num) (by norm_num) c3 a3 rfl, e (k := 1) (by norm_num) (by norm_num) c4 a4 rfl,
    e (k := 5) (by norm_num) (by norm_num) c5 a5 rfl, e (k := 9) (by norm_num) (by norm_num) c6 a6 rfl,
    e (k := 29) (by norm_num) (by norm_num) c7 a7 rfl, e (k := 68) (by norm_num) (by norm_num) c8 a8 rfl]

end Annihilators

/-! ## The modified-equation recursion of the table -/

/-- A cut on the level of keys. -/
def Cut.toK (p : Cut) : KCut := ⟨p.kept.map key, p.others.map key, orderL p.skel, densityL p.skel⟩

mutual
theorem kcuts_eq : ∀ t : RTree, t.kcuts = t.cuts.map Cut.toK
  | .node cs => by rw [RTree.kcuts, cuts_node, kcutsL_eq cs]
theorem kcutsL_eq : ∀ cs : List RTree, kcutsL cs = (cutsL cs).map Cut.toK
  | [] => by rw [kcutsL, cutsL_nil]; rfl
  | c :: cs => by
    rw [kcutsL, cutsL_cons, kcuts_eq c, kcutsL_eq cs, List.map_flatMap, List.flatMap_map]
    congr 1; funext p
    rw [List.map_flatMap, List.flatMap_map]
    congr 1; funext q
    simp only [Cut.toK, Cut.keep, Cut.cut, List.map_cons, List.map_nil, List.map_append, key_node, orderL_append,
      densityL_append, orderL, densityL, order_node, density_node]
end

namespace Table

section
variable {K : Type*} [Field K]

/-- Value of a formal sum. -/
def evalN (l : List (ℕ × ℕ)) (g : ℕ → K) : K := (l.map fun p => (p.2 : K) * g p.1).sum

theorem evalN_cons (p : ℕ × ℕ) (l : List (ℕ × ℕ)) (g : ℕ → K) : evalN (p :: l) g = p.2 * g p.1 + evalN l g := by
  simp [evalN]

theorem evalN_addNat (k c : ℕ) (g : ℕ → K) : ∀ l, evalN (addNat k c l) g = c * g k + evalN l g
  | [] => by simp [addNat, evalN]
  | (k', c') :: l => by
    rw [addNat, cond_beq]
    split_ifs with h
    · subst h; rw [evalN_cons, evalN_cons]; push_cast; ring
    · cases Nat.ble k k'
      · rw [Bool.cond_false, evalN_cons, evalN_addNat k c g l, evalN_cons]; ring
      · rw [Bool.cond_true, evalN_cons, evalN_cons]

theorem evalN_collectNat (g : ℕ → K) : ∀ l, evalN (collectNat l) g = evalN l g
  | [] => rfl
  | (k, c) :: l => by rw [collectNat, evalN_addNat, evalN_collectNat g l, evalN_cons]

theorem eqSum_eq : ∀ {l l' : List (ℕ × ℕ)}, eqSum l l' = true → l = l'
  | [], [], _ => rfl
  | [], _ :: _, h => by simp [eqSum] at h
  | _ :: _, [], h => by simp [eqSum] at h
  | (k, c) :: l, (k', c') :: l', h => by
    rw [eqSum, cond_beq, cond_beq] at h
    split_ifs at h with h1 h2
    · rw [h1, h2, eqSum_eq h]

/-- Every multiplicative function on multisets of naturals can be read off from `nodeKey`. -/
theorem exists_monomial (g : ℕ → K) : ∃ m : ℕ → K, ∀ ks : List ℕ, m (nodeKey ks) = (ks.map g).prod := by
  classical
  refine ⟨fun k => if h : ∃ ks, nodeKey ks = k then (h.choose.map g).prod else 0, fun ks => ?_⟩
  have h : ∃ ks', nodeKey ks' = nodeKey ks := ⟨ks, rfl⟩
  simp only [h, dite_true]
  exact ((nodeKey_eq_iff.1 h.choose_spec).map g).prod_eq

/-- Value of a monomial of the table, `num/den ∏ f(j)^k`. -/
def termVal (t : Term) (f : ℕ → K) : K := (t.num : K) / t.den * (t.factors.map fun p => f p.1 ^ p.2).prod

theorem checkModEq_all {i : ℕ} (hi : i < 200) : checkModEq i = true := by
  have h : i ∈ List.range' 0 37 ∨ i ∈ List.range' 37 48 ∨ i ∈ List.range' 85 39 ∨ i ∈ List.range' 124 38 ∨
      i ∈ List.range' 162 38 := by simp only [List.mem_range'_1]; omega
  rcases h with h | h | h | h | h
  · exact allB_iff.1 modEq0 i h
  · exact allB_iff.1 modEq1 i h
  · exact allB_iff.1 modEq2 i h
  · exact allB_iff.1 modEq3 i h
  · exact allB_iff.1 modEq4 i h

theorem prod_termKeys (g : ℕ → K) (t : Term) :
    ((termKeys t).map g).prod = (t.factors.map fun p => g (key (tree p.1)) ^ p.2).prod := by
  rw [termKeys]
  induction t.factors with
  | nil => rfl
  | cons p l ih =>
    rw [List.flatMap_cons, List.map_append, List.prod_append, ih, List.map_replicate, List.prod_replicate,
      List.map_cons, List.prod_cons]

/-- The monomials `mod_eq_terms` of the referee's table are exactly those of the substitution law: for every
tree `τᵢ` of the table, the coefficient at `τᵢ` of the exact flow of the vector field `v` is `v(τᵢ)` plus the sum
of the monomials stored in the table. -/
theorem tables_substitute_sound [CharZero K] {i : ℕ} (hi : i < 200) {v : RTree → K} (hv : Invariant v) :
    substitute (expFlow K) v (tree i) =
      v (tree i) + ((rec i).terms.map fun t => termVal t fun j => v (tree j)).sum := by
  have : Inhabited K := ⟨0⟩
  obtain ⟨g, hg⟩ := hv.exists_key
  obtain ⟨m, hm⟩ := exists_monomial g
  have h := checkModEq_all hi
  rw [checkModEq, Bool.and_eq_true, Bool.and_eq_true] at h
  obtain ⟨h1, h2, h3⟩ := h
  have h4 := congrArg (fun l => evalN l m) (eqSum_eq h1)
  simp only [evalN_collectNat] at h4
  have h40 : (40320 : K) ≠ 0 := by norm_num
  have h5 : evalN (cutSum i) m = 40320 * substitute (expFlow K) v (tree i) := by
    rw [evalN, cutSum, substitute, ← List.sum_map_mul_left, List.map_map]
    rw [kcuts_eq] at h2 ⊢
    rw [List.map_map]
    congr 1; apply List.map_congr_left; intro p hp
    have h6 := Nat.eq_of_beq_eq_true (allB_iff.1 h2 _ (List.mem_map_of_mem hp))
    have h7 : kdens p.toK = density p.skeleton := by rw [kdens, Cut.skeleton, density_node]; rfl
    have h8 : ((kweight p.toK : ℕ) : K) = 40320 * expFlow K p.skeleton := by
      have h9 : ((density p.skeleton : ℕ) : K) ≠ 0 := Nat.cast_ne_zero.2 (density_pos _).ne'
      rw [expFlow, eq_mul_inv_iff_mul_eq₀ h9, ← h7]; exact_mod_cast h6
    simp only [Function.comp_apply]
    rw [h8, kcode, hm, List.map_cons, List.prod_cons, Cut.forest, List.map_cons, List.prod_cons, mul_assoc]
    congr 3
    · rw [hg, Cut.top, key_node]; rfl
    · rw [Cut.toK, List.map_map]; congr 1; exact List.map_congr_left fun t _ => (hg t).symm
  have h6 : evalN (tableSum i) m = 40320 * (v (tree i) +
      ((rec i).terms.map fun t => termVal t fun j => v (tree j)).sum) := by
    rw [tableSum, evalN_cons, evalN, List.map_map, mul_add, ← List.sum_map_mul_left]
    congr 1
    · rw [hm]; simp [hg]
    · congr 1; apply List.map_congr_left; intro t ht
      have h7 := Nat.eq_of_beq_eq_true (allB_iff.1 h3 t ht)
      have h8 : (t.den : K) ≠ 0 := by
        rintro h8
        have h9 : t.den = 0 := by exact_mod_cast h8
        rw [h9] at h7; simp at h7
      have h9 : ((40320 / t.den : ℕ) : K) = 40320 / t.den := by
        rw [eq_div_iff h8]; exact_mod_cast h7
      simp only [Function.comp_apply]
      rw [termWeight, termCode, hm, prod_termKeys, termVal, Nat.cast_mul, h9]
      simp only [hg]; ring
  rw [h5, h6] at h4
  exact mul_left_cancel₀ h40 h4

/-- The referee's recursion `u ↦ v` computes the modified equation. -/
theorem tables_modEq_sound [CharZero K] {i : ℕ} (hi : i < 200) {u : RTree → K} (hu : Invariant u) :
    modified u (tree i) =
      u (tree i) - ((rec i).terms.map fun t => termVal t fun j => modified u (tree j)).sum := by
  rw [eq_sub_iff_add_eq, ← tables_substitute_sound hi (modified_invariant hu), substitute_modified]

end
end Table

/-! ## The referee's conditions are equivalent to classical and energy-preserving order -/

section Bridge
open Table
variable {K : Type*} [Field K] {s : ℕ}

/-- Classical order `p ≤ 8` is equivalent to the order conditions for the trees of the table. -/
theorem hasOrder_iff_table {A : Fin s → Fin s → K} {b : Fin s → K} {p : ℕ} (hp : p ≤ 8) :
    HasOrder A b p ↔ ∀ i < 200, (rec i).order ≤ p → Phi A b (tree i) = ((rec i).gamma : K)⁻¹ := by
  constructor
  · intro h i hi ho
    rw [h (tree i) (by rw [(tables_scalars hi).1]; exact ho), (tables_scalars hi).2.1]
  · intro h t ht
    obtain ⟨i, ⟨hi, hiso⟩, _⟩ := tables_complete (t := t) (by omega)
    rw [← Phi_invariant A b hiso, ← hiso.density_eq, h i hi (by rw [← (tables_scalars hi).1, hiso.order_eq]; exact ht),
      (tables_scalars hi).2.1]

/-- Energy-preserving order `q ≤ 8` is equivalent to consistency together with the vanishing of all residuals
`∑ aᵢ v(τᵢ)/σ(τᵢ)` of the annihilator rows of orders `2, …, q`. -/
theorem hasEnergyOrder_iff_table [CharZero K] {A : Fin s → Fin s → K} {b : Fin s → K} {q : ℕ} (hq : q ≤ 8) :
    HasEnergyOrder A b q ↔ (1 ≤ q → Phi A b leaf = 1) ∧ ∀ r, 2 ≤ r → r ≤ q → ∀ row ∈ ann r,
      (row.map fun p => (p.2 : K) * (modified (Phi A b) (tree p.1) / (rec p.1).sigma)).sum = 0 := by
  rw [HasEnergyOrder, modified_leaf]
  refine and_congr Iff.rfl (forall_congr' fun r => forall_congr' fun h2 => forall_congr' fun hr => ?_)
  have hr8 : r ≤ 8 := hr.trans hq
  rw [tables_annihilator_exact h2 hr8 (orderPart_invariant (modified_invariant (Phi_invariant A b)) r)
    (fun t ht => by rw [orderPart, ite_eq_right ht])]
  refine forall_congr' fun row => forall_congr' fun hrow => ?_
  rw [pairing_apply]
  have h : (row.map fun p => (p.2 : K) * orderPart (modified (Phi A b)) r (tree p.1)) =
      row.map fun p => (p.2 : K) * (modified (Phi A b) (tree p.1) / (rec p.1).sigma) := by
    apply List.map_congr_left; intro p hp
    obtain ⟨h3, h4⟩ := mem_idx.1 (mem_idx_of_row hr8 hrow p hp)
    rw [orderPart, ite_eq_left ((tables_scalars h3).1.trans h4), (tables_scalars h3).2.2.1]
  rw [h]

end Bridge

end PepRK

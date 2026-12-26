import Mathlib.Tactic
import PepRK.Tree

/-!
# Rooted trees, elementary weights and the modified equation

* `RTree.Iso`, `RTree.key_eq_iff_iso`: isomorphism of rooted trees and its complete invariant `RTree.key`;
* `Phi A b τ`: Butcher's elementary weight of `τ` for the tableau `(A, b)`;
* `substitute a v`: the substitution law for B-series of Chartier, Hairer and Vilmart (2010), as a sum over all
  ways of cutting edges;
* `modified u`: the B-series coefficients `v` of the modified vector field of the integrator with coefficients
  `u`; it is the unique solution of `substitute (1/γ) v = u` (`substitute_modified`, `eq_modified`).
-/

namespace PepRK
open RTree

/-! ## Keys -/

theorem mix_inj {a b c d : ℕ} (h : mix a b = mix c d) : a = c ∧ b = d := by
  unfold mix at h
  have h1 : a + b = c + d := by
    rcases lt_trichotomy (a + b) (c + d) with h1 | h1 | h1
    · exfalso; nlinarith
    · exact h1
    · exfalso; nlinarith
  rw [h1] at h
  omega

theorem mix_ne_zero (a b : ℕ) : mix a b ≠ 0 := by unfold mix; omega

theorem combine_inj : ∀ {as bs : List ℕ}, combine as = combine bs → as = bs
  | [], [], _ => rfl
  | [], _ :: _, h => absurd h.symm (mix_ne_zero _ _)
  | _ :: _, [], h => absurd h (mix_ne_zero _ _)
  | a :: as, b :: bs, h => by
    obtain ⟨h1, h2⟩ := mix_inj h
    rw [h1, combine_inj h2]

theorem ins_cons (a b : ℕ) (bs : List ℕ) : ins a (b :: bs) = if a ≤ b then a :: b :: bs else b :: ins a bs := by
  rw [ins]
  by_cases h : a ≤ b
  · rw [Nat.ble_eq_true_of_le h, ite_eq_left h]; rfl
  · rw [Bool.eq_false_iff.2 (fun h' => h (Nat.le_of_ble_eq_true h')), ite_eq_right h]; rfl

theorem ins_perm (a : ℕ) : ∀ l, (ins a l).Perm (a :: l)
  | [] => .refl _
  | b :: bs => by
    rw [ins_cons]
    split
    · exact .refl _
    · exact ((ins_perm a bs).cons b).trans (.swap a b bs)

theorem isort_perm : ∀ l, (isort l).Perm l
  | [] => .refl _
  | a :: as => (ins_perm a _).trans ((isort_perm as).cons a)

theorem ins_comm (a b : ℕ) : ∀ l, ins a (ins b l) = ins b (ins a l)
  | [] => by
    simp only [ins_cons, ins]
    split_ifs with h1 h2 h2
    · rw [le_antisymm h1 h2]
    · rfl
    · rfl
    · omega
  | x :: xs => by
    rw [ins_cons b, ins_cons a]
    split_ifs with h1 h2 h2
    · rw [ins_cons a, ins_cons b, ins_cons a, ins_cons b]
      split_ifs with h3 h4 h4
      · rw [le_antisymm h3 h4]
      · rfl
      · rfl
      · omega
    · rw [ins_cons a, ins_cons b, ins_cons a, ite_eq_right h2, ite_eq_left h1, ite_eq_right (by omega)]
    · rw [ins_cons a, ins_cons b, ins_cons b, ite_eq_left h2, ite_eq_right h1, ite_eq_right (by omega)]
    · rw [ins_cons a, ins_cons b, ite_eq_right h2, ite_eq_right h1, ins_comm a b xs]

theorem isort_eq_of_perm {l l' : List ℕ} (h : l.Perm l') : isort l = isort l' := by
  induction h with
  | nil => rfl
  | cons a _ ih => rw [isort, isort, ih]
  | swap a b l => rw [isort, isort, isort, isort, ins_comm]
  | trans _ _ ih1 ih2 => exact ih1.trans ih2

/-- `nodeKey` is a complete invariant of multisets of naturals. -/
theorem nodeKey_eq_iff {l l' : List ℕ} : nodeKey l = nodeKey l' ↔ l.Perm l' :=
  ⟨fun h => ((isort_perm l).symm.trans (.of_eq (combine_inj h))).trans (isort_perm l'),
   fun h => congrArg combine (isort_eq_of_perm h)⟩

namespace RTree

theorem keys_eq_map : ∀ cs : List RTree, keys cs = cs.map key
  | [] => rfl
  | c :: cs => by rw [keys, keys_eq_map cs, List.map_cons]

theorem key_node (cs : List RTree) : key (.node cs) = nodeKey (cs.map key) := by rw [key, keys_eq_map]

@[simp] theorem node_children : ∀ t : RTree, .node t.children = t
  | .node _ => rfl

@[simp] theorem children_node (cs : List RTree) : (RTree.node cs).children = cs := rfl

/-! ## Isomorphism of rooted trees -/

mutual
/-- Isomorphism of rooted trees: equality up to reordering the children of every vertex. -/
inductive Iso : RTree → RTree → Prop
  | node {cs ds : List RTree} : IsoL cs ds → Iso (.node cs) (.node ds)
/-- Isomorphism of forests: equality up to reordering at all levels, including the roots. -/
inductive IsoL : List RTree → List RTree → Prop
  | nil : IsoL [] []
  | cons {c d : RTree} {cs ds : List RTree} : Iso c d → IsoL cs ds → IsoL (c :: cs) (d :: ds)
  | swap (c d : RTree) (cs : List RTree) : IsoL (c :: d :: cs) (d :: c :: cs)
  | trans {cs ds es : List RTree} : IsoL cs ds → IsoL ds es → IsoL cs es
end

mutual
theorem Iso.refl : ∀ t : RTree, Iso t t
  | .node cs => .node (IsoL.refl cs)
theorem IsoL.refl : ∀ cs : List RTree, IsoL cs cs
  | [] => .nil
  | c :: cs => .cons (Iso.refl c) (IsoL.refl cs)
end

theorem IsoL.of_perm {cs ds : List RTree} (h : cs.Perm ds) : IsoL cs ds := by
  induction h with
  | nil => exact .nil
  | cons a _ ih => exact .cons (.refl a) ih
  | swap a b l => exact .swap b a l
  | trans _ _ ih1 ih2 => exact .trans ih1 ih2

mutual
theorem Iso.key_eq : ∀ {t u : RTree}, Iso t u → key t = key u
  | _, _, .node h => by rw [key, key]; exact nodeKey_eq_iff.2 h.keys_perm
theorem IsoL.keys_perm : ∀ {cs ds : List RTree}, IsoL cs ds → (keys cs).Perm (keys ds)
  | _, _, .nil => .refl _
  | _, _, .cons h hs => by rw [keys, keys, h.key_eq]; exact hs.keys_perm.cons _
  | _, _, .swap c d cs => by simp only [keys]; exact .swap _ _ _
  | _, _, .trans h1 h2 => h1.keys_perm.trans h2.keys_perm
end

mutual
theorem iso_of_key_eq : ∀ t u : RTree, key t = key u → Iso t u
  | .node cs, .node ds, h => .node (isoL_of_keys_perm cs ds (nodeKey_eq_iff.1 (by simpa only [key] using h)))
theorem isoL_of_keys_perm : ∀ cs ds : List RTree, (keys cs).Perm (keys ds) → IsoL cs ds
  | [], ds, h => by
    cases ds with
    | nil => exact .nil
    | cons d ds => simp [keys] at h
  | c :: cs, ds, h => by
    have h1 : key c ∈ ds.map key := by
      rw [← keys_eq_map]; exact h.subset (by simp [keys])
    obtain ⟨d, hd, hk⟩ := List.mem_map.1 h1
    obtain ⟨ds1, ds2, rfl⟩ := List.append_of_mem hd
    have h2 : (keys cs).Perm (keys (ds1 ++ ds2)) := by
      rw [keys_eq_map (ds1 ++ d :: ds2), List.map_append, List.map_cons, hk, keys] at h
      have h3 := h.trans List.perm_middle
      rw [keys_eq_map (ds1 ++ ds2), List.map_append]
      exact h3.cons_inv
    exact .trans (.cons (iso_of_key_eq c d hk.symm) (isoL_of_keys_perm cs _ h2)) (.of_perm List.perm_middle.symm)
end

/-- `RTree.key` is a complete isomorphism invariant of rooted trees. -/
theorem key_eq_iff_iso {t u : RTree} : key t = key u ↔ Iso t u := ⟨iso_of_key_eq t u, Iso.key_eq⟩

theorem isoL_iff {cs ds : List RTree} : IsoL cs ds ↔ (cs.map key).Perm (ds.map key) := by
  rw [← keys_eq_map, ← keys_eq_map]; exact ⟨IsoL.keys_perm, isoL_of_keys_perm cs ds⟩

theorem Iso.symm {t u : RTree} (h : Iso t u) : Iso u t := key_eq_iff_iso.1 (key_eq_iff_iso.2 h).symm
theorem Iso.trans {t u w : RTree} (h : Iso t u) (h' : Iso u w) : Iso t w :=
  key_eq_iff_iso.1 ((key_eq_iff_iso.2 h).trans (key_eq_iff_iso.2 h'))
theorem IsoL.append {as bs cs ds : List RTree} (h : IsoL as bs) (h' : IsoL cs ds) : IsoL (as ++ cs) (bs ++ ds) := by
  rw [isoL_iff] at *; simpa using h.append h'

/-! ## Order and density are invariants -/

theorem orderL_eq_sum : ∀ cs : List RTree, orderL cs = (cs.map order).sum
  | [] => rfl
  | c :: cs => by rw [orderL, orderL_eq_sum cs, List.map_cons, List.sum_cons]

theorem densityL_eq_prod : ∀ cs : List RTree, densityL cs = (cs.map density).prod
  | [] => rfl
  | c :: cs => by rw [densityL, densityL_eq_prod cs, List.map_cons, List.prod_cons]

theorem order_node (cs : List RTree) : order (.node cs) = orderL cs + 1 := by rw [order]
theorem density_node (cs : List RTree) : density (.node cs) = (orderL cs + 1) * densityL cs := by rw [density]

theorem order_pos : ∀ t : RTree, 0 < order t
  | .node cs => by rw [order_node]; omega

@[simp] theorem order_leaf : order leaf = 1 := by rw [leaf, order_node]; rfl
@[simp] theorem density_leaf : density leaf = 1 := by rw [leaf, density_node]; rfl

theorem orderL_append (cs ds : List RTree) : orderL (cs ++ ds) = orderL cs + orderL ds := by
  simp [orderL_eq_sum]
theorem densityL_append (cs ds : List RTree) : densityL (cs ++ ds) = densityL cs * densityL ds := by
  simp [densityL_eq_prod]

mutual
theorem density_pos : ∀ t : RTree, 0 < density t
  | .node cs => by rw [density_node]; exact Nat.mul_pos (Nat.succ_pos _) (densityL_pos cs)
theorem densityL_pos : ∀ cs : List RTree, 0 < densityL cs
  | [] => by simp [densityL]
  | c :: cs => by rw [densityL]; exact Nat.mul_pos (density_pos c) (densityL_pos cs)
end

mutual
theorem Iso.order_eq : ∀ {t u : RTree}, Iso t u → order t = order u
  | _, _, .node h => by rw [order_node, order_node, h.orderL_eq]
theorem IsoL.orderL_eq : ∀ {cs ds : List RTree}, IsoL cs ds → orderL cs = orderL ds
  | _, _, .nil => rfl
  | _, _, .cons h hs => by rw [orderL, orderL, h.order_eq, hs.orderL_eq]
  | _, _, .swap c d cs => by simp only [orderL]; omega
  | _, _, .trans h1 h2 => h1.orderL_eq.trans h2.orderL_eq
end

mutual
theorem Iso.density_eq : ∀ {t u : RTree}, Iso t u → density t = density u
  | _, _, .node h => by rw [density_node, density_node, h.orderL_eq, h.densityL_eq]
theorem IsoL.densityL_eq : ∀ {cs ds : List RTree}, IsoL cs ds → densityL cs = densityL ds
  | _, _, .nil => rfl
  | _, _, .cons h hs => by rw [densityL, densityL, h.density_eq, hs.densityL_eq]
  | _, _, .swap c d cs => by simp only [densityL]; ring
  | _, _, .trans h1 h2 => h1.densityL_eq.trans h2.densityL_eq
end

theorem countKey_eq_count (k : ℕ) : ∀ l : List ℕ, countKey k l = l.count k
  | [] => rfl
  | a :: as => by
    rw [countKey, List.count_cons, countKey_eq_count k as]
    by_cases h : a = k
    · subst h; simp
    · simp [h, Bool.eq_false_iff.2 (fun h' => h (Nat.eq_of_beq_eq_true h'))]

mutual
theorem symmetry_pos : ∀ t : RTree, 0 < symmetry t
  | .node cs => by rw [symmetry]; exact symmetryL_pos cs
theorem symmetryL_pos : ∀ cs : List RTree, 0 < symmetryL cs
  | [] => by simp [symmetryL]
  | c :: cs => by
    rw [symmetryL]; exact Nat.mul_pos (Nat.mul_pos (symmetry_pos c) (Nat.succ_pos _)) (symmetryL_pos cs)
end

mutual
theorem Iso.symmetry_eq : ∀ {t u : RTree}, Iso t u → symmetry t = symmetry u
  | _, _, .node h => by rw [symmetry, symmetry, h.symmetryL_eq]
theorem IsoL.symmetryL_eq : ∀ {cs ds : List RTree}, IsoL cs ds → symmetryL cs = symmetryL ds
  | _, _, .nil => rfl
  | _, _, .cons h hs => by
    rw [symmetryL, symmetryL, h.symmetry_eq, hs.symmetryL_eq, h.key_eq, countKey_eq_count, countKey_eq_count,
      hs.keys_perm.count_eq]
  | _, _, .swap c d cs => by
    simp only [symmetryL, keys, countKey_eq_count, List.count_cons]
    by_cases h : key c = key d
    · rw [h]; ring
    · have h1 : (key d == key c) = false := by simpa using fun h' : key d = key c => h h'.symm
      have h2 : (key c == key d) = false := by simpa using h
      simp only [h1, h2, Bool.false_eq_true, ite_false]; ring
  | _, _, .trans h1 h2 => h1.symmetryL_eq.trans h2.symmetryL_eq
end

/-- A function on rooted trees that does not depend on the ordering of children. -/
def Invariant {α : Type*} (f : RTree → α) : Prop := ∀ ⦃t u : RTree⦄, Iso t u → f t = f u

/-- Invariant functions factor through `key`. -/
theorem Invariant.exists_key {α : Type*} [Inhabited α] {f : RTree → α} (hf : Invariant f) :
    ∃ g : ℕ → α, ∀ t, f t = g (key t) := by
  classical
  refine ⟨fun k => if h : ∃ t, key t = k then f h.choose else default, fun t => ?_⟩
  have h : ∃ t', key t' = key t := ⟨t, rfl⟩
  simp only [h, dite_eq_left]
  exact hf (key_eq_iff_iso.1 h.choose_spec.symm)

end RTree

/-! ## Elementary weights -/

section Weights
variable {R : Type*} [CommSemiring R] {s : ℕ}

mutual
/-- The stage values of a tree: `stage A [τ₁,…,τₘ] i = ∏ₖ ∑ⱼ aᵢⱼ stage A τₖ j`. -/
def stage (A : Fin s → Fin s → R) : RTree → Fin s → R
  | .node cs => stageL A cs
/-- Product over a forest. -/
def stageL (A : Fin s → Fin s → R) : List RTree → Fin s → R
  | [] => fun _ => 1
  | c :: cs => fun i => (∑ j, A i j * stage A c j) * stageL A cs i
end

/-- Butcher's elementary weight `Φ(τ) = ∑ᵢ bᵢ stage(τ)ᵢ`. -/
def Phi (A : Fin s → Fin s → R) (b : Fin s → R) (t : RTree) : R := ∑ i, b i * stage A t i

theorem stage_node (A : Fin s → Fin s → R) (cs : List RTree) : stage A (.node cs) = stageL A cs := by rw [stage]
theorem stageL_nil (A : Fin s → Fin s → R) (i : Fin s) : stageL A [] i = 1 := by rw [stageL]
theorem stageL_cons (A : Fin s → Fin s → R) (c : RTree) (cs : List RTree) (i : Fin s) :
    stageL A (c :: cs) i = (∑ j, A i j * stage A c j) * stageL A cs i := by rw [stageL]

theorem stageL_eq_prod (A : Fin s → Fin s → R) (i : Fin s) :
    ∀ cs : List RTree, stageL A cs i = (cs.map fun c => ∑ j, A i j * stage A c j).prod
  | [] => by simp [stageL_nil]
  | c :: cs => by rw [stageL_cons, stageL_eq_prod A i cs, List.map_cons, List.prod_cons]

mutual
theorem stage_iso (A : Fin s → Fin s → R) : ∀ {t u : RTree}, Iso t u → stage A t = stage A u
  | _, _, .node h => by rw [stage_node, stage_node]; exact stageL_iso A h
theorem stageL_iso (A : Fin s → Fin s → R) : ∀ {cs ds : List RTree}, IsoL cs ds → stageL A cs = stageL A ds
  | _, _, .nil => rfl
  | _, _, .cons h hs => by funext i; rw [stageL_cons, stageL_cons, stage_iso A h, stageL_iso A hs]
  | _, _, .swap c d cs => by funext i; simp only [stageL_cons]; ring
  | _, _, .trans h1 h2 => (stageL_iso A h1).trans (stageL_iso A h2)
end

theorem Phi_invariant (A : Fin s → Fin s → R) (b : Fin s → R) : Invariant (Phi A b) := fun _ _ h => by
  unfold Phi; rw [stage_iso A h]

end Weights

/-! ## Cutting edges -/

/-- Keep the edge from the root to the child with cut `p`. -/
def Cut.keep (p q : Cut) : Cut := ⟨.node p.kept :: q.kept, p.others ++ q.others, p.skel ++ q.skel⟩
/-- Cut the edge from the root to the child with cut `p`. -/
def Cut.cut (p q : Cut) : Cut := ⟨q.kept, .node p.kept :: (p.others ++ q.others), .node p.skel :: q.skel⟩

theorem cuts_node (cs : List RTree) : (RTree.node cs).cuts = cutsL cs := by rw [RTree.cuts]
theorem cutsL_nil : cutsL [] = [⟨[], [], []⟩] := by rw [cutsL]
theorem cutsL_cons (c : RTree) (cs : List RTree) :
    cutsL (c :: cs) = c.cuts.flatMap fun p => (cutsL cs).flatMap fun q => [p.keep q, p.cut q] := by
  rw [cutsL]; rfl

mutual
/-- Every edge is either kept or cut, so there are `2^(|τ|-1)` cuts. -/
theorem length_cuts : ∀ t : RTree, t.cuts.length = 2 ^ (t.order - 1)
  | .node cs => by rw [cuts_node, order_node, length_cutsL cs, Nat.add_sub_cancel]
theorem length_cutsL : ∀ cs : List RTree, (cutsL cs).length = 2 ^ orderL cs
  | [] => by simp [cutsL_nil, orderL]
  | c :: cs => by
    have h1 := length_cuts c
    have h2 := length_cutsL cs
    have h3 := order_pos c
    simp only [cutsL_cons, List.length_flatMap, List.length_cons, List.length_nil, List.map_const',
      List.sum_replicate, smul_eq_mul, h1, h2, orderL]
    obtain ⟨k, hk⟩ : ∃ k, c.order = k + 1 := ⟨c.order - 1, by omega⟩
    rw [hk, Nat.add_sub_cancel, show k + 1 + orderL cs = k + orderL cs + 1 by ring, pow_succ, pow_add]; ring
end

/-- The list of cuts starts with the empty cut, and all others have at least two components. -/
def CutsGood (cs : List RTree) (l : List Cut) : Prop :=
  ∃ rest, l = ⟨cs, [], []⟩ :: rest ∧ ∀ p ∈ rest, p.others ≠ []

mutual
theorem cuts_good : ∀ t : RTree, CutsGood t.children t.cuts
  | .node cs => by rw [cuts_node]; exact cutsL_good cs
theorem cutsL_good : ∀ cs : List RTree, CutsGood cs (cutsL cs)
  | [] => ⟨[], by rw [cutsL_nil], by simp⟩
  | c :: cs => by
    obtain ⟨r1, h1, h1'⟩ := cuts_good c
    obtain ⟨r2, h2, h2'⟩ := cutsL_good cs
    have h2a : ∀ p : Cut, p.others ≠ [] →
        ∀ x ∈ (cutsL cs).flatMap fun q => [p.keep q, p.cut q], x.others ≠ [] := by
      intro p hp x hx
      obtain ⟨q, _, hx⟩ := List.mem_flatMap.1 hx
      rcases List.mem_cons.1 hx with rfl | hx
      · simp [Cut.keep, hp]
      · rcases List.mem_singleton.1 hx with rfl
        simp [Cut.cut]
    let p0 : Cut := ⟨c.children, [], []⟩
    let q0 : Cut := ⟨cs, [], []⟩
    refine ⟨p0.cut q0 :: ((r2.flatMap fun q => [p0.keep q, p0.cut q]) ++
      r1.flatMap fun p => (cutsL cs).flatMap fun q => [p.keep q, p.cut q]), ?_, ?_⟩
    · rw [cutsL_cons, h1, List.flatMap_cons]
      conv_lhs => rw [h2, List.flatMap_cons]
      simp only [p0, q0, Cut.keep, List.cons_append, List.nil_append, node_children, h2]
    · intro x hx
      rcases List.mem_cons.1 hx with rfl | hx
      · simp [Cut.cut]
      rcases List.mem_append.1 hx with hx | hx
      · obtain ⟨q, hq, hx⟩ := List.mem_flatMap.1 hx
        rcases List.mem_cons.1 hx with rfl | hx
        · simpa [Cut.keep, p0] using h2' q hq
        · rcases List.mem_singleton.1 hx with rfl
          simp [Cut.cut]
      · obtain ⟨p, hp, hx⟩ := List.mem_flatMap.1 hx
        exact h2a p (h1' p hp) x hx
end

mutual
/-- Cutting edges does not change the number of vertices; the skeleton has one vertex per component. -/
theorem cuts_order : ∀ (t : RTree), ∀ p ∈ t.cuts,
    orderL p.kept + orderL p.others + 1 = t.order ∧ orderL p.skel = p.others.length
  | .node cs => by rw [cuts_node, order_node]; simpa using cutsL_order cs
theorem cutsL_order : ∀ (cs : List RTree), ∀ p ∈ cutsL cs,
    orderL p.kept + orderL p.others = orderL cs ∧ orderL p.skel = p.others.length
  | [] => by simp [cutsL_nil, orderL]
  | c :: cs => by
    intro x hx
    rw [cutsL_cons] at hx
    obtain ⟨p, hp, hx⟩ := List.mem_flatMap.1 hx
    obtain ⟨q, hq, hx⟩ := List.mem_flatMap.1 hx
    obtain ⟨h1, h1'⟩ := cuts_order c p hp
    obtain ⟨h2, h2'⟩ := cutsL_order cs q hq
    rcases List.mem_cons.1 hx with rfl | hx
    · simp only [Cut.keep, orderL, order_node, orderL_append, List.length_append]; omega
    · rcases List.mem_singleton.1 hx with rfl
      simp only [Cut.cut, orderL, order_node, orderL_append, List.length_append, List.length_cons]; omega
end

/-! ## The substitution law and the modified equation -/

section Lists
variable {α β M : Type*} [AddCommMonoid M]

theorem sum_map_flatMap (l : List α) (f : α → List β) (F : β → M) :
    ((l.flatMap f).map F).sum = (l.map fun a => ((f a).map F).sum).sum := by
  induction l with
  | nil => rfl
  | cons a l ih => rw [List.flatMap_cons, List.map_append, List.sum_append, ih, List.map_cons, List.sum_cons]

theorem sum_map_comm (l : List α) (m : List β) (F : α → β → M) :
    (l.map fun a => (m.map fun b => F a b).sum).sum = (m.map fun b => (l.map fun a => F a b).sum).sum := by
  induction l with
  | nil => simp
  | cons a l ih => simp only [List.map_cons, List.sum_cons, ih, List.sum_map_add]

end Lists

/-- Two cuts are equivalent if the components and the skeleton are isomorphic. -/
def Cut.Equiv (p q : Cut) : Prop := IsoL p.kept q.kept ∧ IsoL p.others q.others ∧ IsoL p.skel q.skel

section CutSums
variable {M : Type*} [AddCommMonoid M]

theorem sum_cutsL_cons (F : Cut → M) (c : RTree) (cs : List RTree) :
    ((cutsL (c :: cs)).map F).sum =
      (c.cuts.map fun p => ((cutsL cs).map fun q => F (p.keep q) + F (p.cut q)).sum).sum := by
  rw [cutsL_cons, sum_map_flatMap]
  congr 1; apply List.map_congr_left; intro p _
  rw [sum_map_flatMap]
  congr 1; apply List.map_congr_left; intro q _
  simp

mutual
/-- Sums over all cuts do not depend on the ordering of children. -/
theorem sum_cuts_iso : ∀ {t u : RTree}, Iso t u → ∀ F : Cut → M, (∀ p q : Cut, p.Equiv q → F p = F q) →
    (t.cuts.map F).sum = (u.cuts.map F).sum
  | _, _, .node h, F, hF => by rw [cuts_node, cuts_node]; exact sum_cutsL_iso h F hF
theorem sum_cutsL_iso : ∀ {cs ds : List RTree}, IsoL cs ds → ∀ F : Cut → M,
    (∀ p q : Cut, p.Equiv q → F p = F q) → ((cutsL cs).map F).sum = ((cutsL ds).map F).sum
  | _, _, .nil, _, _ => rfl
  | _, _, .cons (cs := cs) h hs, F, hF => by
    rw [sum_cutsL_cons, sum_cutsL_cons,
      sum_cuts_iso h (fun p => ((cutsL cs).map fun q => F (p.keep q) + F (p.cut q)).sum)]
    · congr 1; apply List.map_congr_left; intro p _
      refine sum_cutsL_iso hs _ fun q q' hq => ?_
      rw [hF (p.keep q) (p.keep q') ⟨.cons (.refl _) hq.1, (IsoL.refl _).append hq.2.1, (IsoL.refl _).append hq.2.2⟩,
        hF (p.cut q) (p.cut q') ⟨hq.1, .cons (.refl _) ((IsoL.refl _).append hq.2.1), .cons (.refl _) hq.2.2⟩]
    · intro p p' hp
      congr 1; apply List.map_congr_left; intro q _
      rw [hF (p.keep q) (p'.keep q) ⟨.cons (.node hp.1) (.refl _), hp.2.1.append (.refl _), hp.2.2.append (.refl _)⟩,
        hF (p.cut q) (p'.cut q) ⟨.refl _, .cons (.node hp.1) (hp.2.1.append (.refl _)), .cons (.node hp.2.2) (.refl _)⟩]
  | _, _, .swap c d cs, F, hF => by
    simp only [sum_cutsL_cons]
    rw [sum_map_comm]
    congr 1; apply List.map_congr_left; intro q _
    congr 1; apply List.map_congr_left; intro p _
    congr 1; apply List.map_congr_left; intro r _
    have e : ∀ {as bs : List RTree}, (∀ k, (as.map key).count k = (bs.map key).count k) → IsoL as bs :=
      fun h => isoL_iff.2 (List.perm_iff_count.2 h)
    rw [hF (p.keep (q.keep r)) (q.keep (p.keep r)), hF (p.cut (q.keep r)) (q.keep (p.cut r)),
      hF (p.keep (q.cut r)) (q.cut (p.keep r)), hF (p.cut (q.cut r)) (q.cut (p.cut r))]
    · abel
    all_goals
      refine ⟨e fun k => ?_, e fun k => ?_, e fun k => ?_⟩ <;>
        simp only [Cut.keep, Cut.cut, List.map_append, List.map_cons, List.count_append, List.count_cons] <;> omega
  | _, _, .trans h1 h2, F, hF => (sum_cutsL_iso h1 F hF).trans (sum_cutsL_iso h2 F hF)
end

end CutSums

theorem cuts_eq (t : RTree) : t.cuts = ⟨t.children, [], []⟩ :: t.cuts.tail := by
  obtain ⟨r, h, _⟩ := cuts_good t; rw [h, List.tail_cons]

theorem others_ne_nil {t : RTree} {p : Cut} (hp : p ∈ t.cuts.tail) : p.others ≠ [] := by
  obtain ⟨r, h, h'⟩ := cuts_good t; rw [h, List.tail_cons] at hp; exact h' p hp

theorem order_le_orderL {x : RTree} {cs : List RTree} (h : x ∈ cs) : order x ≤ orderL cs := by
  rw [orderL_eq_sum]; exact List.single_le_sum (by simp) _ (List.mem_map_of_mem h)

/-- As soon as one edge is cut, all components are smaller than the tree. -/
theorem order_lt_of_mem_forest {t : RTree} {p : Cut} (hp : p ∈ t.cuts.tail) {x : RTree} (hx : x ∈ p.forest) :
    order x < order t := by
  have h1 := (cuts_order t p (List.mem_of_mem_tail hp)).1
  have h2 := others_ne_nil hp
  obtain ⟨y, hy⟩ := List.exists_mem_of_ne_nil _ h2
  have h3 := order_le_orderL hy
  have h4 := order_pos y
  rcases List.mem_cons.1 hx with rfl | hx
  · rw [Cut.top, order_node]; omega
  · have := order_le_orderL hx; omega

/-- The substitution law of B-series (Chartier, Hairer, Vilmart 2010): the integrator with coefficients `a`,
applied to the vector field with B-series coefficients `v`, is the B-series with coefficients
`τ ↦ ∑ a(skeleton) ∏ v(components)`, where the sum is over all ways of cutting edges of `τ`. -/
def substitute {R : Type*} [CommSemiring R] (a v : RTree → R) (t : RTree) : R :=
  (t.cuts.map fun p => a p.skeleton * (p.forest.map v).prod).sum

section Modified
variable {K : Type*} [Field K]

/-- B-series coefficients `1/γ(τ)` of the exact flow. -/
def expFlow (K : Type*) [Field K] (t : RTree) : K := (density t : K)⁻¹

/-- The recursion for the modified equation, with a bound on the recursion depth. -/
def modifiedAux (u : RTree → K) : ℕ → RTree → K
  | 0, _ => 0
  | n + 1, t => u t - (t.cuts.tail.map fun p => expFlow K p.skeleton * (p.forest.map (modifiedAux u n)).prod).sum

/-- B-series coefficients `v` of the modified vector field of the integrator with coefficients `u`: the exact flow
of the modified vector field is the numerical method. -/
def modified (u : RTree → K) (t : RTree) : K := modifiedAux u (order t) t

theorem modifiedAux_eq (u : RTree → K) : ∀ (n m : ℕ) (t : RTree), order t ≤ n → order t ≤ m →
    modifiedAux u n t = modifiedAux u m t
  | 0, _, t, h, _ => absurd (order_pos t) (by omega)
  | _ + 1, 0, t, _, h => absurd (order_pos t) (by omega)
  | n + 1, m + 1, t, hn, hm => by
    rw [modifiedAux, modifiedAux]
    congr 2; apply List.map_congr_left; intro p hp
    congr 2; apply List.map_congr_left; intro x hx
    have := order_lt_of_mem_forest hp hx
    exact modifiedAux_eq u n m x (by omega) (by omega)

theorem modified_rec (u : RTree → K) (t : RTree) : modified u t =
    u t - (t.cuts.tail.map fun p => expFlow K p.skeleton * (p.forest.map (modified u)).prod).sum := by
  obtain ⟨n, hn⟩ : ∃ n, order t = n + 1 := ⟨order t - 1, by have := order_pos t; omega⟩
  rw [modified, hn, modifiedAux]
  congr 2; apply List.map_congr_left; intro p hp
  congr 2; apply List.map_congr_left; intro x hx
  have := order_lt_of_mem_forest hp hx
  exact modifiedAux_eq u n _ x (by omega) le_rfl

theorem expFlow_leaf : expFlow K leaf = 1 := by simp [expFlow]

/-- Splitting off the empty cut. -/
theorem substitute_expFlow (v : RTree → K) (t : RTree) : substitute (expFlow K) v t =
    v t + (t.cuts.tail.map fun p => expFlow K p.skeleton * (p.forest.map v).prod).sum := by
  rw [substitute, cuts_eq t, List.map_cons, List.sum_cons, List.tail_cons]
  congr 1
  simp only [Cut.skeleton, Cut.forest, Cut.top, node_children, List.map_cons, List.map_nil, List.prod_cons,
    List.prod_nil, mul_one]
  rw [show RTree.node [] = leaf from rfl, expFlow_leaf, one_mul]

/-- `modified u` solves the modified equation. -/
theorem substitute_modified (u : RTree → K) (t : RTree) : substitute (expFlow K) (modified u) t = u t := by
  rw [substitute_expFlow, modified_rec, sub_add_cancel]

/-- The solution of the modified equation is unique, order by order. -/
theorem eq_modified {u v : RTree → K} (n : ℕ) (h : ∀ t, order t ≤ n → substitute (expFlow K) v t = u t) :
    ∀ t, order t ≤ n → v t = modified u t := by
  have H : ∀ m, ∀ t, order t = m → order t ≤ n → v t = modified u t := by
    intro m
    induction m using Nat.strong_induction_on with
    | _ m ih =>
      intro t hm hn
      rw [modified_rec, ← h t hn, substitute_expFlow, eq_sub_iff_add_eq]
      congr 2; apply List.map_congr_left; intro p hp
      congr 2; apply List.map_congr_left; intro x hx
      have := order_lt_of_mem_forest hp hx
      exact (ih _ (by omega) x rfl (by omega)).symm
  exact fun t => H _ t rfl

theorem expFlow_invariant : Invariant (expFlow K) := fun _ _ h => by rw [expFlow, expFlow, h.density_eq]

theorem prod_map_isoL {R : Type*} [CommSemiring R] {v : RTree → R} (hv : Invariant v) {cs ds : List RTree}
    (h : IsoL cs ds) : (cs.map v).prod = (ds.map v).prod := by
  have : Inhabited R := ⟨0⟩
  obtain ⟨g, hg⟩ := hv.exists_key
  have h1 : ∀ l : List RTree, l.map v = (l.map key).map g := fun l => by
    rw [List.map_map]; exact List.map_congr_left fun t _ => hg t
  rw [h1, h1]; exact ((isoL_iff.1 h).map g).prod_eq

theorem substitute_invariant {R : Type*} [CommSemiring R] {a v : RTree → R} (ha : Invariant a) (hv : Invariant v) :
    Invariant (substitute a v) := fun t u h => by
  refine sum_cuts_iso h _ fun p q hpq => ?_
  simp only [Cut.skeleton, Cut.forest, Cut.top, List.map_cons, List.prod_cons]
  rw [ha (.node hpq.2.2), hv (.node hpq.1), prod_map_isoL hv hpq.2.1]

theorem modified_invariant {u : RTree → K} (hu : Invariant u) : Invariant (modified u) := by
  have H : ∀ n, ∀ t t' : RTree, order t = n → Iso t t' → modified u t = modified u t' := by
    intro n
    induction n using Nat.strong_induction_on with
    | _ n ih =>
      intro t t' ht h
      let w : RTree → K := fun x => if order x < n then modified u x else 0
      have hw : Invariant w := fun x y hxy => by
        simp only [w, hxy.order_eq]
        split_ifs with h1
        · exact ih _ h1 x y hxy.order_eq hxy
        · rfl
      have h1 : ∀ x : RTree, order x = n → modified u x = u x - substitute (expFlow K) w x := fun x hx => by
        have h0 : w x = 0 := by simp [w, hx]
        rw [substitute_expFlow, h0, zero_add, modified_rec]
        congr 2; apply List.map_congr_left; intro p hp
        congr 2; apply List.map_congr_left; intro y hy
        have := order_lt_of_mem_forest hp hy
        simp only [w, show order y < n by omega, ite_true]
      rw [h1 t ht, h1 t' (h.order_eq ▸ ht), hu h, substitute_invariant expFlow_invariant hw h]
  exact fun t t' h => H _ t t' rfl h

end Modified

end PepRK

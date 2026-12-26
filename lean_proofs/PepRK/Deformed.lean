import PepRK.Relation

/-!
# The deformed pair `C(2)`, `D(1)` of the methods of classical order 2

The energy-preserving methods with few stages found numerically, `PEP(6,2,7)`, `PEP(7,2,7)` and `PEP(8,2,8)`, satisfy
neither `C(2)` nor `D(1)`, but the following *deformed* conditions with a real parameter `c₂`, which is the abscissa of
the second stage:

  `∑ⱼ aᵢⱼ cⱼ = cᵢ (cᵢ - c₂) / (2 (1 - c₂))`,  `∑ᵢ bᵢ aᵢⱼ = bⱼ (c⋆ - cⱼ) / (1 - c₂)`,  `c⋆ = 1 - c₂/2`.

For `c₂ = 0` these are `C(2)` and `D(1)`.  This file proves, for every number of stages:

* `DeformedC2D1.exactRel`: the deformed conditions are an *exact relation* between the trees `[•]`, `[•,•]`, `[[•]]`;
* `DeformedC2D1.pendant_path`: a pendant path of length two can be removed from every free tree;
* `DeformedC2D1.energyOrder_6_iff`, `energyOrder_7_iff`, `energyOrder_8_iff`: the collapse of the order conditions.
  Energy-preserving order 6, 7, 8 is equivalent to 5, 9, 19 equations `E(T) = 0`, instead of 19, 38, 85;
* `DeformedC2D1.not_hasOrder_3`: the classical order is exactly 2 if `c₂ ≠ 0`.
-/

namespace PepRK
open RTree Table

section Trees
variable {K : Type*} [Field K] {s : ℕ} (A : Fin s → Fin s → K) (b : Fin s → K)

theorem tree_1 : tree 1 = .node [leaf] := rfl
theorem tree_2 : tree 2 = .node [.node [leaf]] := rfl
theorem tree_3 : tree 3 = .node [leaf, leaf] := rfl

theorem stage_leaf (i : Fin s) : stage A leaf i = 1 := by rw [leaf, stage_node, stageL_nil]
theorem coStage_leaf (i : Fin s) : coStage A b leaf i = 0 := by rw [leaf, coStage_node, coStageL_nil]
theorem rootProd_leaf : rootProd A b leaf = 1 := by simp [rootProd, leaf, children_node]
theorem Phi_leaf : Phi A b leaf = ∑ i, b i := by rw [Phi]; simp only [stage_leaf, mul_one]

theorem stage_tree_1 (i : Fin s) : stage A (tree 1) i = absc A i := by
  rw [tree_1, stage_node, stageL_cons, stageL_nil, mul_one]; simp only [stage_leaf, mul_one]; rfl
theorem stage_tree_2 (i : Fin s) : stage A (tree 2) i = ∑ j, A i j * absc A j := by
  rw [tree_2, stage_node, stageL_cons, stageL_nil, mul_one]
  exact Finset.sum_congr rfl fun j _ => by rw [← tree_1, stage_tree_1]
theorem stage_tree_3 (i : Fin s) : stage A (tree 3) i = absc A i * absc A i := by
  rw [tree_3, stage_node, stageL_cons, stageL_cons, stageL_nil, mul_one]; simp only [stage_leaf, mul_one]; rfl

theorem rootProd_tree_1 : rootProd A b (tree 1) = ∑ i, b i := by
  rw [tree_1, rootProd, children_node, List.map_cons, List.map_nil, List.prod_cons, List.prod_nil, mul_one, Phi_leaf]
theorem rootProd_tree_2 : rootProd A b (tree 2) = ∑ i, b i * absc A i := by
  rw [tree_2, rootProd, children_node, List.map_cons, List.map_nil, List.prod_cons, List.prod_nil, mul_one, Phi]
  exact Finset.sum_congr rfl fun i _ => by rw [← tree_1, stage_tree_1]
theorem rootProd_tree_3 : rootProd A b (tree 3) = (∑ i, b i) * ∑ i, b i := by
  rw [tree_3, rootProd, children_node, List.map_cons, List.map_cons, List.map_nil, List.prod_cons, List.prod_cons,
    List.prod_nil, mul_one, Phi_leaf]

theorem coStage_tree_1 (i : Fin s) : coStage A b (tree 1) i = b i := by
  rw [tree_1, coStage_node, coStageL_cons, coStageL_nil, stageL_nil, rootProd_leaf]
  simp only [coStage_leaf, zero_mul, Finset.sum_const_zero]; ring
theorem coStage_tree_2 (i : Fin s) : coStage A b (tree 2) i = (∑ j, b j) * b i - ∑ j, b j * A j i := by
  rw [tree_2, coStage_node, coStageL_cons, coStageL_nil, stageL_nil, ← tree_1, rootProd_tree_1]
  simp only [coStage_tree_1]; ring
theorem coStage_tree_3 (i : Fin s) : coStage A b (tree 3) i = 2 * (b i * absc A i) := by
  have h : coStageL A b [leaf] i = b i := by rw [← coStage_node, ← tree_1, coStage_tree_1]
  have h2 : ∑ j, A i j * stage A leaf j = absc A i := by simp only [stage_leaf, mul_one]; rfl
  rw [tree_3, coStage_node, coStageL_cons, h, rootProd_leaf, stageL_cons, stageL_nil, h2]
  simp only [coStage_leaf, zero_mul, Finset.sum_const_zero]; ring

end Trees

variable {K : Type*} [Field K] {s : ℕ} {A : Fin s → Fin s → K} {b : Fin s → K} {c₂ : K}

/-- The deformed simplifying assumptions with parameter `c₂`. -/
structure DeformedC2D1 (A : Fin s → Fin s → K) (b : Fin s → K) (c₂ : K) : Prop where
  ne_one : c₂ ≠ 1
  c2 : ∀ i, ∑ j, A i j * absc A j = absc A i * (absc A i - c₂) / (2 * (1 - c₂))
  d1 : ∀ j, ∑ i, b i * A i j = b j * ((1 - c₂ / 2) - absc A j) / (1 - c₂)

/-- The relation `[[•]] - 1/(2(1-c₂)) [•,•] + c₂/(2(1-c₂)) [•]`; the trees are given by their numbers. -/
def deformedRel (c₂ : K) : List (ℕ × K) := [(1, c₂ / (2 * (1 - c₂))), (3, -1 / (2 * (1 - c₂))), (2, 1)]

section CharZero
variable [CharZero K]

namespace DeformedC2D1

/-- For a consistent method the deformed `D(1)` implies `∑ bᵢ cᵢ = 1/2`. -/
theorem hasOrder_2 (h : DeformedC2D1 A b c₂) (h2 : c₂ ≠ 2) (hb : ∑ i, b i = 1) : HasOrder A b 2 := by
  have h1 : (1 : K) - c₂ ≠ 0 := sub_ne_zero.2 h.ne_one.symm
  have h3 : ∑ i, b i * absc A i = ∑ j, b j * ((1 - c₂ / 2) - absc A j) / (1 - c₂) := by
    rw [← Finset.sum_congr rfl fun j _ => h.d1 j, Finset.sum_comm]
    exact Finset.sum_congr rfl fun i _ => by rw [absc, Finset.mul_sum]
  have h4 : ∑ j, b j * ((1 - c₂ / 2) - absc A j) / (1 - c₂) =
      ((1 - c₂ / 2) * ∑ j, b j - ∑ j, b j * absc A j) / (1 - c₂) := by
    rw [Finset.mul_sum, ← Finset.sum_sub_distrib, Finset.sum_div]
    exact Finset.sum_congr rfl fun j _ => by ring
  rw [h4, hb, eq_div_iff h1] at h3
  have h5 : (2 - c₂) * (∑ i, b i * absc A i - 1 / 2) = 0 := by linear_combination h3
  have h6 := (mul_eq_zero.1 h5).resolve_left (sub_ne_zero.2 h2.symm)
  rw [hasOrder_iff_table (by norm_num : 2 ≤ 8)]
  intro i hi ho
  have h7 : i = 0 ∨ i = 1 := by
    have : ∀ i < 200, (Table.rec i).order ≤ 2 → i = 0 ∨ i = 1 := by decide +kernel
    exact this i hi ho
  rcases h7 with rfl | rfl
  · rw [show tree 0 = leaf from rfl, Phi_leaf, hb]
    have : (Table.rec 0).gamma = 1 := by decide +kernel
    rw [this]; norm_num
  · have h8 : Phi A b (tree 1) = ∑ i, b i * absc A i := by
      rw [Phi]; exact Finset.sum_congr rfl fun i _ => by rw [stage_tree_1]
    have : (Table.rec 1).gamma = 2 := by decide +kernel
    rw [h8, this]; push_cast; linear_combination h6

theorem two_ne (h : DeformedC2D1 A b c₂) : (2 : K) * (1 - c₂) ≠ 0 :=
  mul_ne_zero two_ne_zero (sub_ne_zero.2 h.ne_one.symm)

/-- **The deformed conditions are an exact relation.** -/
theorem exactRel (h : DeformedC2D1 A b c₂) (H : HasOrder A b 2) : IsExactRel A b (byTree (deformedRel c₂)) := by
  have h1 : (1 : K) - c₂ ≠ 0 := sub_ne_zero.2 h.ne_one.symm
  have hb : ∑ i, b i = 1 := by rw [← Phi_leaf A, H leaf (by rw [order_leaf]; norm_num)]; simp
  have hc : ∑ i, b i * absc A i = 1 / 2 := by
    have h2 := (tables_scalars (by norm_num : 1 < 200))
    have h3 := H (tree 1) (by rw [h2.1]; decide +kernel)
    have h4 : (Table.rec 1).gamma = 2 := by decide +kernel
    rw [h2.2.1, h4, Phi] at h3
    simp only [stage_tree_1] at h3
    rw [h3]; push_cast; ring
  refine ⟨⟨fun i => ?_, ?_⟩, fun i => ?_⟩
  · simp only [byTree, deformedRel, List.map_cons, List.map_nil, tsumBy_cons, tsumBy_nil, stage_tree_1, stage_tree_2,
      stage_tree_3, h.c2]
    field_simp; ring
  · simp only [byTree, deformedRel, List.map_cons, List.map_nil, tsumBy_cons, tsumBy_nil, rootProd_tree_1,
      rootProd_tree_2, rootProd_tree_3, hb, hc]
    field_simp; ring
  · simp only [byTree, deformedRel, List.map_cons, List.map_nil, tsumBy_cons, tsumBy_nil, coStage_tree_1,
      coStage_tree_2, coStage_tree_3, hb, h.d1]
    field_simp; ring

/-- **Pendant paths of length two.**  `E([[•]] σ) = (E([•,•] σ) - c₂ E([•] σ)) / (2 (1 - c₂))` for every tree `σ`. -/
theorem pendant_path (h : DeformedC2D1 A b c₂) (H : HasOrder A b 2) (σ : RTree) :
    epair A b (.node [.node [leaf]]) σ =
      (epair A b (.node [leaf, leaf]) σ - c₂ * epair A b (.node [leaf]) σ) / (2 * (1 - c₂)) := by
  have h1 : (1 : K) - c₂ ≠ 0 := sub_ne_zero.2 h.ne_one.symm
  have h2 := (h.exactRel H).mul σ
  simp only [byTree, deformedRel, List.map_cons, List.map_nil, tsumBy_cons, tsumBy_nil] at h2
  rw [← tree_2, ← tree_3, ← tree_1]
  field_simp at h2 ⊢
  linear_combination h2

/-- The classical order is not larger than 2, unless the conditions are the usual ones. -/
theorem not_hasOrder_3 (h : DeformedC2D1 A b c₂) (h0 : c₂ ≠ 0) : ¬ HasOrder A b 3 := by
  intro H
  have h1 : (1 : K) - c₂ ≠ 0 := sub_ne_zero.2 h.ne_one.symm
  have hphi : ∀ i < 4, Phi A b (tree i) = ((Table.rec i).gamma : K)⁻¹ := fun i hi => by
    have h2 := tables_scalars (by omega : i < 200)
    have h3 : ∀ i < 4, (Table.rec i).order ≤ 3 := by decide +kernel
    rw [H (tree i) (by rw [h2.1]; exact h3 i hi), h2.2.1]
  have hg : (Table.rec 1).gamma = 2 ∧ (Table.rec 2).gamma = 6 ∧ (Table.rec 3).gamma = 3 := by decide +kernel
  have e1 := hphi 1 (by norm_num)
  have e2 := hphi 2 (by norm_num)
  have e3 := hphi 3 (by norm_num)
  rw [Phi] at e1 e2 e3
  simp only [stage_tree_1, stage_tree_2, stage_tree_3, h.c2, hg.1, hg.2.1, hg.2.2] at e1 e2 e3
  have e4 : ∑ i, b i * (absc A i * (absc A i - c₂) / (2 * (1 - c₂))) =
      (∑ i, b i * (absc A i * absc A i) - c₂ * ∑ i, b i * absc A i) / (2 * (1 - c₂)) := by
    rw [Finset.mul_sum, ← Finset.sum_sub_distrib, Finset.sum_div]
    exact Finset.sum_congr rfl fun i _ => by ring
  rw [e4, e3, e1] at e2
  push_cast at e2
  field_simp at e2
  exact h0 (by linear_combination (-1 / 6 : K) * e2)

end DeformedC2D1

/-- Conversely, an exact relation between these three trees, in a method with a stage `i` such that `cᵢ ≠ 0` and
`∑ⱼ aᵢⱼ cⱼ = 0`, is the deformed pair with the parameter `cᵢ`.  In an explicit method this is the second stage. -/
theorem deformed_of_exactRel (H : HasOrder A b 2) {x y : K} (h : IsExactRel A b (byTree [(1, x), (3, y), (2, 1)]))
    {i₀ : Fin s} (h0 : absc A i₀ ≠ 0) (h1 : ∑ j, A i₀ j * absc A j = 0) : DeformedC2D1 A b (absc A i₀) := by
  have hb : ∑ i, b i = 1 := by rw [← Phi_leaf A, H leaf (by rw [order_leaf]; norm_num)]; simp
  have hc : ∑ i, b i * absc A i = 1 / 2 := by
    have h2 := (tables_scalars (by norm_num : 1 < 200))
    have h3 := H (tree 1) (by rw [h2.1]; decide +kernel)
    have h4 : (Table.rec 1).gamma = 2 := by decide +kernel
    rw [h2.2.1, h4, Phi] at h3
    simp only [stage_tree_1] at h3
    rw [h3]; push_cast; ring
  have hs := h.stage
  have hr := h.root
  have hw := h.co
  simp only [byTree, List.map_cons, List.map_nil, tsumBy_cons, tsumBy_nil, stage_tree_1, stage_tree_2,
    stage_tree_3] at hs
  simp only [byTree, List.map_cons, List.map_nil, tsumBy_cons, tsumBy_nil, rootProd_tree_1, rootProd_tree_2,
    rootProd_tree_3, hb, hc] at hr
  simp only [byTree, List.map_cons, List.map_nil, tsumBy_cons, tsumBy_nil, coStage_tree_1, coStage_tree_2,
    coStage_tree_3, hb] at hw
  set c := absc A i₀ with hcdef
  have e1 : x + y * c = 0 := by
    have := hs i₀
    rw [h1, ← hcdef] at this
    refine (mul_eq_zero.1 (?_ : c * (x + y * c) = 0)).resolve_left h0
    linear_combination this
  have e2 : y * (1 - c) = -(1 / 2) := by linear_combination hr - e1
  have e3 : (1 : K) - c ≠ 0 := by
    intro h2; rw [h2, mul_zero] at e2; norm_num at e2
  have ey : y = -1 / (2 * (1 - c)) := by field_simp; linear_combination 2 * e2
  have ex : x = c / (2 * (1 - c)) := by rw [show x = -(y * c) by linear_combination e1, ey]; ring
  refine ⟨fun h2 => e3 (by rw [h2, sub_self]), fun i => ?_, fun j => ?_⟩
  · have := hs i
    rw [ex, ey] at this
    field_simp at this ⊢
    linear_combination this
  · have := hw j
    rw [ex, ey] at this
    field_simp at this ⊢
    linear_combination -this

/-! ## The collapse of the order conditions -/

/-- The free trees with at most 7 vertices, given as pairs of numbers of rooted trees whose roots are merged, that remain
for the energy-preserving order 6.  They have no pendant path of length two. -/
def deformedPairs6 : List (ℕ × ℕ) := [(3, 3), (3, 7), (7, 7), (7, 5), (5, 5)]
/-- The same for order 7. -/
def deformedPairs7 : List (ℕ × ℕ) := deformedPairs6 ++ [(7, 16), (7, 13), (7, 9), (5, 13)]
/-- The same for order 8. -/
def deformedPairs8 : List (ℕ × ℕ) := deformedPairs7 ++ [
  (16, 16), (16, 13), (16, 12), (16, 9), (13, 12), (12, 12), (13, 13), (12, 9), (13, 9), (9, 9)]

/-- The derivation of the other trees: multiply the relation by a tree and solve for one term. -/
def deformedSteps6 : List RStep := [
  .w 0 1 1, .w 0 3 2, .w 0 2 2, .w 0 5 2, .w 0 7 2, .w 0 6 2, .w 0 9 2, .w 0 12 2, .w 0 13 2, .w 0 16 2, .w 0 8 2,
  .w 0 10 2, .w 0 15 2, .w 0 14 2]
/-- The trees with 8 vertices. -/
def deformedSteps7 : List RStep := deformedSteps6 ++ [
  .w 0 18 2, .w 0 22 2, .w 0 23 2, .w 0 24 2, .w 0 27 1, .w 0 30 2, .w 0 33 2, .w 0 36 2, .w 0 19 2, .w 0 20 2,
  .w 0 26 2, .w 0 28 2, .w 0 32 2, .w 0 35 2, .w 0 34 2]
/-- The trees with 9 vertices. -/
def deformedSteps8 : List RStep := deformedSteps7 ++ [
  .w 0 38 2, .w 0 43 2, .w 0 44 2, .w 0 45 2, .w 0 46 2, .w 0 56 2, .w 0 57 2, .w 0 58 2, .w 0 60 2, .w 0 61 2,
  .w 0 63 2, .w 0 71 2, .w 0 74 2, .w 0 75 2, .w 0 77 2, .w 0 78 2, .w 0 80 2, .w 0 84 2, .w 0 37 2, .w 0 39 2,
  .w 0 40 2, .w 0 48 2, .w 0 49 2, .w 0 50 2, .w 0 51 2, .w 0 52 2, .w 0 54 2, .w 0 62 2, .w 0 66 2, .w 0 67 2,
  .w 0 68 2, .w 0 72 2, .w 0 76 2, .w 0 79 2, .w 0 83 2, .w 0 82 2, .w 0 81 2]

/-- The nonzero coefficients of the relation are those of `[•,•]` and `[[•]]`. -/
def deformedInfo : List RelInfo := [(true, [(1, false), (3, true), (2, true)])]

/-- The information about the relation is correct. -/
theorem DeformedC2D1.relOk (h : DeformedC2D1 A b c₂) (H : HasOrder A b 2) :
    List.Forall₂ (RelOk A b) deformedInfo [deformedRel c₂] := by
  refine .cons ⟨?_, (h.exactRel H).toIsRel, fun _ => h.exactRel H⟩ .nil
  refine .cons ⟨rfl, by simp⟩ (.cons ⟨rfl, fun _ => ?_⟩ (.cons ⟨rfl, fun _ => one_ne_zero⟩ .nil))
  exact div_ne_zero (neg_ne_zero.2 one_ne_zero) h.two_ne

namespace RelData
set_option maxRecDepth 100000

theorem deformed_derivation_6 : checkDerivation 2 6 deformedInfo deformedPairs6 deformedSteps6 = true := by decide +kernel
theorem deformed_derivation_7 : checkDerivation 2 7 deformedInfo deformedPairs7 deformedSteps7 = true := by decide +kernel
theorem deformed_derivation_8 : checkDerivation 2 8 deformedInfo deformedPairs8 deformedSteps8 = true := by decide +kernel
theorem deformed_converse_6 : checkConverse 2 6 deformedPairs6 = true := by decide +kernel
theorem deformed_converse_7 : checkConverse 2 7 deformedPairs7 = true := by decide +kernel
theorem deformed_converse_8 : checkConverse 2 8 deformedPairs8 = true := by decide +kernel
theorem deformed_lengths : deformedPairs6.length = 5 ∧ deformedPairs7.length = 9 ∧ deformedPairs8.length = 19 := by
  decide +kernel

end RelData

namespace DeformedC2D1

/-- **Collapse for order 6**: 5 equations instead of 19. -/
theorem energyOrder_6_iff (h : DeformedC2D1 A b c₂) (H : HasOrder A b 2) :
    HasEnergyOrder A b 6 ↔ ∀ t ∈ deformedPairs6, epair A b (tree t.1) (tree t.2) = 0 :=
  ⟨epair_of_converse RelData.deformed_converse_6 le_rfl (by norm_num) H,
    energyOrder_of_derivation RelData.deformed_derivation_6 le_rfl (by norm_num) H (h.relOk H)⟩

/-- **Collapse for order 7**: 9 equations instead of 38. -/
theorem energyOrder_7_iff (h : DeformedC2D1 A b c₂) (H : HasOrder A b 2) :
    HasEnergyOrder A b 7 ↔ ∀ t ∈ deformedPairs7, epair A b (tree t.1) (tree t.2) = 0 :=
  ⟨epair_of_converse RelData.deformed_converse_7 le_rfl (by norm_num) H,
    energyOrder_of_derivation RelData.deformed_derivation_7 le_rfl (by norm_num) H (h.relOk H)⟩

/-- **Collapse for order 8**: 19 equations instead of 85. -/
theorem energyOrder_8_iff (h : DeformedC2D1 A b c₂) (H : HasOrder A b 2) :
    HasEnergyOrder A b 8 ↔ ∀ t ∈ deformedPairs8, epair A b (tree t.1) (tree t.2) = 0 :=
  ⟨epair_of_converse RelData.deformed_converse_8 le_rfl (by norm_num) H,
    energyOrder_of_derivation RelData.deformed_derivation_8 le_rfl (by norm_num) H (h.relOk H)⟩

end DeformedC2D1
end CharZero
end PepRK

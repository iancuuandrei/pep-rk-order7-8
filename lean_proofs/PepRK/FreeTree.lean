import PepRK.Reduction

/-!
# The free-tree functional

For a free (unrooted) tree `T` and the elementary weights `u` of a Runge-Kutta method let

  `E(T) = ∑_{v ∈ T} (-1)^{dist(v, r)} ∏ u(β)`,

where `r` is a fixed vertex and the product runs over the branches `β` of `T` at `v`, each rooted at its neighbour of
`v`.  A B-series method conserves every Hamiltonian exactly iff `E(T) = 0` for all free trees `T` with at least two
vertices (Faou, Hairer & Pham 2004; Chartier, Faou & Murua 2006).

If `T` is obtained from two rooted trees `x` and `y` by merging their roots, then `E(T)` is the value `epair A b x y`
of a *bilinear form* on the triples `(rootProd x, stage x, coStage x)` (`epair_eq`).  This file proves

* `epair_eq`: the formula for `E(T)` as a sum over the vertices of `T`;
* `epair_bilin`: bilinearity.  So a linear relation between stage functions implies relations between the numbers
  `E(T)`.  Such relations are the reason why the order conditions are dependent for the methods with few stages.

`PepRK/Bridge.lean` and `PepRK/BridgeCheck.lean` connect the numbers `E(T)` with the definition `HasEnergyOrder`.
-/

namespace PepRK
open RTree

/-! ## The terms of `E(T)` (core Lean, evaluated by the kernel) -/

/-- A term `± ∏ u(β)`: the sign (`true` for `+`) and the list of the branches `β`. -/
abbrev BTerm := Bool × List RTree

mutual
/-- The terms for the vertices of the tree `c` which is connected to a vertex with the branches `ups` in addition to
`c`; the vertices of `c` that are neighbours of this vertex have the sign `!sg`. -/
def halfT : Bool → RTree → List RTree → List BTerm
  | sg, .node cs, ups => halfL sg cs ups
/-- The terms for all vertices of the trees `cs`, which are the children of a vertex that has the additional branches
`ups`; the roots of the trees `cs` have the sign `sg`. -/
def halfL : Bool → List RTree → List RTree → List BTerm
  | _, [], _ => []
  | sg, c :: cs, ups => (sg, .node (cs ++ ups) :: c.children) ::
      (halfT (!sg) c [.node (cs ++ ups)] ++ halfL sg cs (c :: ups))
end

/-- The terms of `E(T)`, where `T` is obtained from `x` and `y` by merging the roots. -/
def epairT (x y : RTree) : List BTerm :=
  (true, x.children ++ y.children) :: (halfT false x y.children ++ halfT false y x.children)

/-! ## The bilinear form -/

section Form
variable {R : Type*} [CommRing R] {s : ℕ} (A : Fin s → Fin s → R) (b : Fin s → R)

/-- `∏ₖ u(τₖ)` for the tree `[τ₁, …, τₘ]`. -/
def rootProd (t : RTree) : R := (t.children.map (Phi A b)).prod

mutual
/-- The covector `w(τ)`: up to the sign, `∑ᵢ w(τ)ᵢ stage(σ)ᵢ` is the contribution to `E(T)` of those vertices of `τ`
that are not the root, where `T` is obtained from `τ` and `σ` by merging the roots. -/
def coStage : RTree → Fin s → R
  | .node cs => coStageL cs
/-- The covector of the tree obtained by joining a forest to a new root. -/
def coStageL : List RTree → Fin s → R
  | [] => fun _ => 0
  | c :: cs => fun i => (rootProd A b c * b i - ∑ j, coStage c j * A j i) * stageL A cs i +
      (∑ j, A i j * stage A c j) * coStageL cs i
end

/-- `E(T)` for the free tree `T` obtained from `x` and `y` by merging the roots. -/
def epair (x y : RTree) : R :=
  rootProd A b x * rootProd A b y - ∑ i, coStage A b x i * stage A y i - ∑ i, coStage A b y i * stage A x i

theorem coStage_node (cs : List RTree) : coStage A b (.node cs) = coStageL A b cs := by rw [coStage]
theorem coStageL_nil (i : Fin s) : coStageL A b [] i = 0 := by rw [coStageL]
theorem coStageL_cons (c : RTree) (cs : List RTree) (i : Fin s) : coStageL A b (c :: cs) i =
    (rootProd A b c * b i - ∑ j, coStage A b c j * A j i) * stageL A cs i +
      (∑ j, A i j * stage A c j) * coStageL A b cs i := by rw [coStageL]

theorem stageL_append : ∀ (cs ds : List RTree) (i : Fin s), stageL A (cs ++ ds) i = stageL A cs i * stageL A ds i
  | [], ds, i => by rw [List.nil_append, stageL_nil, one_mul]
  | c :: cs, ds, i => by rw [List.cons_append, stageL_cons, stageL_cons, stageL_append cs ds i, mul_assoc]

/-- Value of a term. -/
def bval (u : RTree → R) (t : BTerm) : R := (if t.1 then 1 else -1) * (t.2.map u).prod

theorem sign_not (sg : Bool) : (if (!sg) = true then (1 : R) else -1) = -(if sg = true then 1 else -1) := by
  cases sg <;> simp

mutual
theorem halfT_sum : ∀ (c : RTree) (sg : Bool) (ups : List RTree), ((halfT sg c ups).map (bval (Phi A b))).sum =
    (if sg = true then 1 else -1) * ∑ i, coStage A b c i * stageL A ups i
  | .node cs, sg, ups => by rw [halfT, halfL_sum cs sg ups, coStage_node]
theorem halfL_sum : ∀ (cs : List RTree) (sg : Bool) (ups : List RTree), ((halfL sg cs ups).map (bval (Phi A b))).sum =
    (if sg = true then 1 else -1) * ∑ i, coStageL A b cs i * stageL A ups i
  | [], sg, ups => by
    rw [halfL]; simp only [coStageL_nil, zero_mul, Finset.sum_const_zero, mul_zero, List.map_nil, List.sum_nil]
  | c :: cs, sg, ups => by
    rw [halfL, List.map_cons, List.sum_cons, List.map_append, List.sum_append, halfT_sum c, halfL_sum cs, sign_not]
    have h1 : ∑ i, coStage A b c i * stageL A [.node (cs ++ ups)] i =
        ∑ i, (∑ j, coStage A b c j * A j i) * stageL A cs i * stageL A ups i := by
      simp only [stageL_cons, stageL_nil, mul_one, Finset.mul_sum, Finset.sum_mul]
      rw [Finset.sum_comm]
      refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
      rw [stage_node, stageL_append]; ring
    have h2 : bval (Phi A b) (sg, .node (cs ++ ups) :: c.children) =
        (if sg = true then 1 else -1) * ∑ i, rootProd A b c * b i * stageL A cs i * stageL A ups i := by
      rw [bval, List.map_cons, List.prod_cons, rootProd]
      congr 1
      rw [Phi, Finset.sum_mul]
      refine Finset.sum_congr rfl fun i _ => ?_
      rw [stage_node, stageL_append]; ring
    have h3 : ∑ i, coStageL A b (c :: cs) i * stageL A ups i =
        ∑ i, rootProd A b c * b i * stageL A cs i * stageL A ups i -
          ∑ i, (∑ j, coStage A b c j * A j i) * stageL A cs i * stageL A ups i +
          ∑ i, coStageL A b cs i * stageL A (c :: ups) i := by
      rw [← Finset.sum_sub_distrib, ← Finset.sum_add_distrib]
      exact Finset.sum_congr rfl fun i _ => by rw [coStageL_cons, stageL_cons]; ring
    rw [h1, h2, h3]; ring
end

/-- **`E(T)` as a sum over the vertices of `T`.** -/
theorem epair_eq (x y : RTree) : epair A b x y = ((epairT x y).map (bval (Phi A b))).sum := by
  have h : ∀ x y : RTree, ∑ i, coStage A b x i * stage A y i = ∑ i, coStage A b x i * stageL A y.children i :=
    fun x y => by obtain ⟨cs⟩ := y; rw [stage_node, children_node]
  rw [epairT, List.map_cons, List.sum_cons, List.map_append, List.sum_append, halfT_sum, halfT_sum, epair, h, h, bval,
    List.map_append, List.prod_append, rootProd, rootProd]
  simp only [Bool.false_eq_true, ite_true, ite_false]; ring

/-- `∑ₖ λₖ g(σₖ)` for a list of pairs `(σₖ, λₖ)`. -/
def tsumBy {α : Type*} (g : α → R) (X : List (α × R)) : R := (X.map fun p => p.2 * g p.1).sum

omit [CommRing R] in
theorem tsumBy_nil {α : Type*} [CommRing R] (g : α → R) : tsumBy g [] = 0 := rfl

theorem tsumBy_cons {α : Type*} (g : α → R) (p : α × R) (X : List (α × R)) :
    tsumBy g (p :: X) = p.2 * g p.1 + tsumBy g X := by simp [tsumBy]

theorem epair_right (x : RTree) : ∀ Y : List (RTree × R), tsumBy (epair A b x) Y =
    rootProd A b x * tsumBy (rootProd A b) Y - ∑ i, coStage A b x i * tsumBy (fun t => stage A t i) Y -
      ∑ i, tsumBy (fun t => coStage A b t i) Y * stage A x i
  | [] => by simp [tsumBy_nil]
  | q :: Y => by
    rw [tsumBy_cons, epair_right x Y, epair, tsumBy_cons]
    simp only [tsumBy_cons, mul_add, add_mul, Finset.sum_add_distrib]
    have h1 : ∑ i, coStage A b x i * (q.2 * stage A q.1 i) = q.2 * ∑ i, coStage A b x i * stage A q.1 i := by
      rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun i _ => by ring
    have h2 : ∑ i, q.2 * coStage A b q.1 i * stage A x i = q.2 * ∑ i, coStage A b q.1 i * stage A x i := by
      rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun i _ => by ring
    rw [h1, h2]; ring

/-- **Bilinearity.** For linear combinations `X = ∑ λₖ σₖ` and `Y = ∑ μₗ τₗ` of rooted trees,
`∑ λₖ μₗ E(σₖ τₗ)` only depends on the corresponding combinations of `rootProd`, `stage` and `coStage`. -/
theorem epair_bilin : ∀ X Y : List (RTree × R), tsumBy (fun x => tsumBy (epair A b x) Y) X =
    tsumBy (rootProd A b) X * tsumBy (rootProd A b) Y -
      ∑ i, tsumBy (fun t => coStage A b t i) X * tsumBy (fun t => stage A t i) Y -
      ∑ i, tsumBy (fun t => coStage A b t i) Y * tsumBy (fun t => stage A t i) X
  | [], Y => by simp [tsumBy_nil]
  | p :: X, Y => by
    rw [tsumBy_cons, epair_bilin X Y, epair_right, tsumBy_cons]
    simp only [tsumBy_cons, mul_add, add_mul, Finset.sum_add_distrib]
    have h1 : ∑ i, p.2 * coStage A b p.1 i * tsumBy (fun t => stage A t i) Y =
        p.2 * ∑ i, coStage A b p.1 i * tsumBy (fun t => stage A t i) Y := by
      rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun i _ => by ring
    have h2 : ∑ i, tsumBy (fun t => coStage A b t i) Y * (p.2 * stage A p.1 i) =
        p.2 * ∑ i, tsumBy (fun t => coStage A b t i) Y * stage A p.1 i := by
      rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun i _ => by ring
    rw [h1, h2]; ring

end Form

end PepRK

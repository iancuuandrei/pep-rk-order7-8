import PepRK.Arith
import PepRK.Relation

/-!
# Certificates with linear relations: the arithmetic that is run by the Lean kernel

For methods with few stages the order conditions are dependent, and no Krawczyk test can succeed for the plain system.
`PepRK/Relation.lean` shows how linear relations between stage functions imply the dependent conditions.  Here the
coefficients of the relations are additional unknowns, the relations are additional equations, and the implied
equations `E(T) = 0` are left out, so that the enlarged system is square and regular.

* `Ops.lco`, `Ops.lroot`, `Ops.lepair`: evaluators for `coStage`, `rootProd` and `E(T)`;
* `Ops.relEqs`, `Ops.pairEq`: the homogeneous equations of a relation and of a free tree;
* `RelCert`, `RelCert.check`: the certificates.  Correctness is proved in `PepRK/RelCert.lean`.
-/

namespace PepRK

universe u

namespace Ops
section Defs
variable {R : Type u} (o : Ops R)

/-- Componentwise sum. -/
def vadd : List R → List R → List R
  | a :: as, b :: bs => o.add a b :: vadd as bs
  | _, _ => []

/-- Multiple of a vector. -/
def vsmul (x : R) (l : List R) : List R := l.map (o.mul x)

/-- Covector times matrix. -/
def vecMul (w : List R) (A : List (List R)) : List R :=
  (List.range A.length).map fun j => o.dot w (A.map fun a => a.getD j (o.ofInt 0))

/-- The vector `(0, …, 0)`. -/
def zeros (A : List (List R)) : List R := A.map fun _ => o.ofInt 0

/-- Product of the elementary weights of a list of trees. -/
def lprod (A : List (List R)) (b : List R) : List RTree → R
  | [] => o.ofInt 1
  | c :: cs => o.mul (o.weight A b c) (lprod A b cs)

/-- `rootProd` -/
def lroot (A : List (List R)) (b : List R) (t : RTree) : R := o.lprod A b t.children

mutual
/-- `coStage` -/
def lco (A : List (List R)) (b : List R) : RTree → List R
  | .node cs => lcoL A b cs
/-- `coStageL` -/
def lcoL (A : List (List R)) (b : List R) : List RTree → List R
  | [] => o.zeros A
  | c :: cs => o.vadd
      (o.had (o.vadd (o.vsmul (o.lroot A b c) b) (o.vsmul (o.ofInt (-1)) (o.vecMul (lco A b c) A))) (o.lstageL A cs))
      (o.had (o.mulVec A (o.lstage A c)) (lcoL A b cs))
end

/-- `E(T)` for the tree `T` obtained from `x` and `y` by merging the roots. -/
def lepair (A : List (List R)) (b : List R) (x y : RTree) : R :=
  o.add (o.mul (o.lroot A b x) (o.lroot A b y))
    (o.mul (o.ofInt (-1)) (o.add (o.dot (o.lco A b x) (o.lstage A y)) (o.dot (o.lco A b y) (o.lstage A x))))

/-- `ω^d ∑ₖ λₖ f(τₖ)` for a vector valued `f`; the coefficients and the tableau are scaled by `ω`. -/
def relVec (P d : Nat) (A : List (List R)) (f : RTree → List R) : List (Nat × R) → List R
  | [] => o.zeros A
  | (k, l) :: X => o.vadd (o.vsmul (o.mul (o.scale P (d - (Table.tree k).order)) l) (f (Table.tree k)))
      (relVec P d A f X)

/-- `ω^d ∑ₖ λₖ f(τₖ)` for a scalar `f`. -/
def relSum (P d : Nat) (f : RTree → R) : List (Nat × R) → R
  | [] => o.ofInt 0
  | (k, l) :: X => o.add (o.mul (o.mul (o.scale P (d - (Table.tree k).order)) l) (f (Table.tree k))) (relSum P d f X)

/-- Remove one entry of a list. -/
def _root_.PepRK.dropAt {α : Type u} : Option Nat → List α → List α
  | none, l => l
  | some _, [] => []
  | some 0, _ :: l => l
  | some (i + 1), a :: l => a :: dropAt (some i) l

/-- The equations of a relation: the stage functions, the root products, and the covectors if the relation is exact.
One component of the last condition may be omitted. -/
def relEqs (P d : Nat) (A : List (List R)) (b : List R) (exact : Bool) (skip : Option Nat) (X : List (Nat × R)) : List R :=
  o.relSum P d (o.lroot A b) X :: (o.relVec P d A (o.lstage A) X ++
    bif exact then dropAt skip (o.relVec P d A (o.lco A b) X) else [])

/-- The equation `ω^d E(T) = 0`. -/
def pairEq (P d : Nat) (A : List (List R)) (b : List R) (t : Nat × Nat) : R :=
  o.mul (o.scale P (d - ((Table.tree t.1).order + (Table.tree t.2).order - 2)))
    (o.lepair A b (Table.tree t.1) (Table.tree t.2))

end Defs
end Ops

/-- A relation in a certificate. -/
structure RelEntry where
  /-- does it hold for the covectors, too? -/
  exact : Bool
  /-- skipped component of the equations for the covectors -/
  skip : Option Nat
  /-- numbers of the trees; coefficients times `2^P`; is the coefficient certified to be nonzero? -/
  terms : List (Nat × Entry × Bool)

/-- What the derivation of the omitted equations has to know about the relation. -/
def RelEntry.info (r : RelEntry) : RelInfo := (r.exact, r.terms.map fun t => (t.1, t.2.2))

/-- A certificate for a method that satisfies the equations of some linear relations.  The fields `basis` and
`failPep` of `KrawczykCert` are not used. -/
structure RelCert (s p q : Nat) extends KrawczykCert s p q where
  /-- numbers of the trees whose classical conditions are among the equations -/
  cls : List Nat
  /-- the relations -/
  rels : List RelEntry
  /-- the free trees whose equations are among the equations -/
  pairs : List (Nat × Nat)
  /-- a free tree with `q + 2` vertices such that `E(T) ≠ 0` -/
  failE : Option (Nat × Nat)

namespace RelCert
variable {s p q : Nat} (c : RelCert s p q)

/-- Enclosures of the coefficients of the relations. -/
def dualRel (r : RelEntry) : List (Nat × Dual) :=
  r.terms.map fun t => (t.1, t.2.1.dual (Nat.pow 2 c.w) c.z)

/-- The additional tests of the shape: indices, degrees, omitted components, and coefficients that are not zero. -/
def checkRel (r : RelEntry) : Bool :=
  Table.allB (fun t => t.2.1.ok c.n && (Nat.ble (Table.tree t.1).order q &&
    (!t.2.2 || Dual.isNonzero c.Δ (t.2.1.dual (Nat.pow 2 c.w) c.z)))) r.terms &&
  match r.skip with
  | none => true
  | some i => Nat.blt i s && Table.allB (fun t => knownPair p [] t.1 0) r.terms

/-- `E(T) ≠ 0` for a free tree with `q + 2` vertices, on the whole box. -/
def checkFailE : Bool :=
  match c.failE with
  | none => true
  | some t => Nat.ble (q + 1) 8 && (Nat.ble 2 p && (checkConverse p (q + 1) [t] &&
      Dual.isNonzero c.Δ ((Ops.dual c.Δ).lepair c.dualA c.dualB (Table.tree t.1) (Table.tree t.2))))

/-- The list of all equations. -/
def eqs {R : Type u} (o : Ops R) (A : List (List R)) (b : List R) (Xs : List (RelEntry × List (Nat × R))) : List R :=
  o.system c.flags s c.P q (c.cls.map clAff) A b ++
    (Xs.flatMap (fun X => o.relEqs c.P q A b X.1.exact X.1.skip X.2) ++ c.pairs.map (o.pairEq c.P q A b))

/-- **The test that is run by the Lean kernel.** -/
def check : Bool :=
  c.checkShape && (Nat.beq c.b.length s && (c.checkFailCl && (c.checkFailE && (Table.allB c.checkRel c.rels &&
  (Table.allB (fun i => KrawczykCert.affOk q (denom (clAff i)) (clAff i)) c.cls &&
  c.checkRows ((c.eqs (Ops.dual c.Δ) c.dualA c.dualB (c.rels.map fun r => (r, c.dualRel r))).filter
    fun d => !d.isZero))))))

/-- All classical conditions up to order `p` are among the equations. -/
def _root_.PepRK.coversCls (p : Nat) (cls : List Nat) : Bool :=
  Table.allB (fun i => bif Nat.ble (Table.rec i).order p then cls.any (Nat.beq i) else true) (List.range 200)

/-- The first relation is exact and has the form `x [•] + y [•,•] + [[•]] = 0`, and `a₂₁ ≠ 0`. -/
def checkDeformed : Bool :=
  Dual.isNonzero c.Δ ((c.dualA.getD 1 []).getD 0 ⟨0, 0, 0, 0⟩) &&
  match c.rels with
  | ⟨true, _, [(i, _, _), (j, _, _), (k, .fix z, _)]⟩ :: _ =>
    Nat.beq i 1 && (Nat.beq j 3 && (Nat.beq k 2 && decide (z = Int.ofNat (Nat.pow 2 c.P))))
  | _ => false

end RelCert

end PepRK

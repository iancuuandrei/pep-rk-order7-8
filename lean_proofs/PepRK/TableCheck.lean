import PepRK.Table
import PepRK.EPCert

/-!
# Kernel verification of the referee's tables

Boolean checkers, each evaluated once by the Lean kernel (`decide +kernel`; there is no `native_decide` and no
compiled code involved).  Their meaning is established in `PepRK/RootedTrees.lean`.
-/

namespace PepRK.Table
open RTree

/-! ## Small list utilities with fast kernel reduction -/

/-- Membership in a list of naturals. -/
def memNat (a : Nat) : List Nat → Bool
  | [] => false
  | b :: bs => bif Nat.beq a b then true else memNat a bs

/-- `p a` for all entries. -/
def allB {α : Type} (p : α → Bool) : List α → Bool
  | [] => true
  | a :: as => bif p a then allB p as else false

/-- No repetitions. -/
def nodupNat : List Nat → Bool
  | [] => true
  | a :: as => bif memNat a as then false else nodupNat as

/-- Add `c` to the coefficient of `k` in a formal sum sorted by key. -/
def addNat (k c : Nat) : List (Nat × Nat) → List (Nat × Nat)
  | [] => [(k, c)]
  | (k', c') :: l =>
    bif Nat.beq k k' then (k', c' + c) :: l
    else bif Nat.ble k k' then (k, c) :: (k', c') :: l
    else (k', c') :: addNat k c l

/-- Collect a formal sum. -/
def collectNat : List (Nat × Nat) → List (Nat × Nat)
  | [] => []
  | (k, c) :: l => addNat k c (collectNat l)

/-- Add `c` to the coefficient of `k` in a formal sum sorted by key. -/
def addInt (k : Nat) (c : Int) : List (Nat × Int) → List (Nat × Int)
  | [] => [(k, c)]
  | (k', c') :: l =>
    bif Nat.beq k k' then (k', c' + c) :: l
    else bif Nat.ble k k' then (k, c) :: (k', c') :: l
    else (k', c') :: addInt k c l

/-- Collect a formal sum. -/
def collectInt : List (Nat × Int) → List (Nat × Int)
  | [] => []
  | (k, c) :: l => addInt k c (collectInt l)

/-- All coefficients of a formal sum vanish after collecting equal keys. -/
def isZeroSum (l : List (Nat × Int)) : Bool := allB (fun p => p.2 == 0) (collectInt l)

/-! ## Access to the table -/

/-- The placeholder returned for indices beyond the table. -/
def dflt : Rec := ⟨.node [], 0, 0, 0, [], []⟩

/-- The `i`-th record. -/
def rec (i : Nat) : Rec := recs.getD i dflt

/-- The `i`-th tree of the referee's table. -/
def tree (i : Nat) : RTree := (rec i).tree

/-- Isomorphism keys of all trees of the table. -/
def allKeys : List Nat := recs.map fun r => r.tree.key

/-- Keys of the trees of order `r` in the table. -/
def keysOfOrder (r : Nat) : List Nat :=
  (recs.filter fun x => Nat.beq x.order r).map fun x => x.tree.key

/-! ## 1. The scalar columns of the table -/

/-- order, density, symmetry coefficient and the list of children are those of the stored tree. -/
def checkRec (r : Rec) : Bool :=
  Nat.beq r.tree.order r.order && Nat.beq r.tree.density r.gamma && Nat.beq r.tree.symmetry r.sigma &&
    Nat.beq r.tree.key (nodeKey (r.children.map fun c => (tree c).key))

set_option maxRecDepth 100000

theorem recs_length : recs.length = 200 := by decide +kernel

theorem checkRecs : allB checkRec recs = true := by decide +kernel

theorem allKeys_nodup : nodupNat allKeys = true := by decide +kernel

/-- `1, 1, 2, 4, 9, 20, 48, 115` trees. -/
theorem counts : (List.range 10).map (fun r => (keysOfOrder r).length) = [0, 1, 1, 2, 4, 9, 20, 48, 115, 0] := by
  decide +kernel

/-! ## 2. The table contains every rooted tree with at most eight vertices -/

/-- Every plane forest with `n` vertices, joined to a new root, is isomorphic to a tree of the table. -/
def checkComplete (n : Nat) : Bool :=
  allB (fun cs => memNat (RTree.node cs).key (keysOfOrder (n + 1))) (forests 7 n)

theorem complete : allB checkComplete (List.range 8) = true := by decide +kernel

/-! ## 3. Annihilator rows are orthogonal to all energy-preserving vectors -/

/-- A row as a formal sum of keys. -/
def rowKeys (row : List (Nat × Int)) : List (Nat × Int) := row.map fun p => ((tree p.1).key, p.2)

/-- Value of a formal sum of keys at the key `k`. -/
def evalAt (k : Nat) : List (Nat × Int) → Int
  | [] => 0
  | (k', c) :: l => bif Nat.beq k k' then c + evalAt k l else evalAt k l

/-- `(-1)^m`. -/
def sgn : Nat → Int
  | 0 => 1
  | m + 1 => -(sgn m)

/-- For all rows `a` of order `n + 1` and all trees `τ` with a distinguished leaf `ℓ` of order `n + 1`:
`a(τ) + (-1)^m a(τ*(ℓ)) = 0`. -/
def checkOrth (n : Nat) : Bool :=
  let rows := (ann (n + 1)).map rowKeys
  allB (fun cs =>
    let S := spineOf cs
    allB (fun row => evalAt (ofSpine S).key row + sgn S.length * evalAt (conjSpine S).key row == 0) rows)
    (forests 7 n)

theorem orth : allB checkOrth (List.range 8) = true := by decide +kernel

/-- The trees in the rows of order `r` have order `r`. -/
def checkRowOrder (r : Nat) : Bool :=
  allB (fun row => allB (fun p => Nat.beq (rec p.1).order r && Nat.ble (p.1 + 1) 200) row) (ann r)

theorem rowOrder : allB checkRowOrder (List.range 9) = true := by decide +kernel

/-- `0, 1, 1, 3, 4, 11, 19, 47` annihilator rows. -/
theorem annCounts : (List.range 10).map (fun r => (ann r).length) = [0, 0, 1, 1, 3, 4, 11, 19, 47, 0] := by
  decide +kernel

/-! ## 4. The rows characterise the energy-preserving subspace -/

/-- The formal sum `c ([τ] + (-1)^m [τ*(ℓ)])`. -/
def epSum (c : Int) (S : List (List RTree)) : List (Nat × Int) :=
  [((ofSpine S).key, c), ((conjSpine S).key, c * sgn S.length)]

/-- The identity `2[τᵢ] = ∑ c ([τ] + (-1)^m [τ*(ℓ)]) + 2 x [τ_rep]`. -/
def checkCombo (e : EPCert) : Bool :=
  isZeroSum (((tree e.tree).key, -2) :: ((tree e.rep).key, 2 * e.x) :: e.combo.flatMap fun p => epSum p.1 p.2)

/-- Coefficient of the tree with index `i` in a row. -/
def coeffAt (i : Nat) : List (Nat × Int) → Int
  | [] => 0
  | (j, c) :: l => bif Nat.beq i j then c + coeffAt i l else coeffAt i l

/-- Representative tree of a row (its first entry). -/
def repOf : List (Nat × Int) → Nat
  | [] => 0
  | p :: _ => p.1

/-- For the tree `i` with certificate `x, rep`: every row `a` satisfies `a(i) = a(a_rep) · x` if `rep` represents
`a`, and `a(i) = 0` otherwise; if `x ≠ 0` then `rep` represents some row. -/
def checkRep (r : Nat) (e : EPCert) : Bool :=
  allB (fun row =>
      bif Nat.beq (repOf row) e.rep then coeffAt e.tree row == coeffAt (repOf row) row * e.x
      else coeffAt e.tree row == 0) (ann r) &&
    (e.x == 0 || memNat e.rep ((ann r).map repOf))

/-- All certificates of order `r` are valid, and every tree of order `r` has one. -/
def checkEP (r : Nat) : Bool :=
  allB (fun e => checkCombo e && checkRep r e && Nat.beq (rec e.tree).order r) (epCert r) &&
    allB (fun p => bif Nat.beq (rec p).order r then memNat p ((epCert r).map EPCert.tree) else true) (List.range 200)

/-- In each row the coefficient of the representative is `±1`, and representatives are pairwise distinct. -/
def checkUnit (r : Nat) : Bool :=
  nodupNat ((ann r).map repOf) &&
    allB (fun row => coeffAt (repOf row) row == 1 || coeffAt (repOf row) row == -1) (ann r)

theorem epExact : allB checkEP [2, 3, 4, 5, 6, 7, 8] = true := by decide +kernel

theorem epUnit : allB checkUnit [2, 3, 4, 5, 6, 7, 8] = true := by decide +kernel

/-- The energy-preserving vectors used in the certificates of order `r` have order `r`. -/
theorem epOrder : allB (fun r => allB (fun e => allB (fun p => Nat.beq (ofSpine p.2).order r) e.combo) (epCert r))
    [2, 3, 4, 5, 6, 7, 8] = true := by decide +kernel

end PepRK.Table

import PepRK.TableCheck

/-!
# Kernel verification of the referee's modified-equation recursion

`mod_eq_terms[i]` lists the monomials of `u(τᵢ) - v(τᵢ)` in the values `v(τⱼ)`, where `v` is the B-series of the
modified vector field of the method with elementary weights `u`.  We recompute these monomials from first
principles, by cutting edges of `τᵢ` in all `2^(|τᵢ|-1)` ways, and compare.  The meaning of the check is
`tables_modEq_sound` in `PepRK/RootedTrees.lean`.
-/

namespace PepRK

/-- A cut, recorded only up to isomorphism: the keys of the children of the root inside its component, the keys
of the other components, and order (minus one) and density (without the factor of the root) of the skeleton. -/
structure KCut where
  kept : List Nat
  others : List Nat
  skO : Nat
  skD : Nat

mutual
/-- `RTree.cuts`, computed on the level of keys. -/
def RTree.kcuts : RTree → List KCut
  | .node cs => kcutsL cs
/-- `cutsL`, computed on the level of keys. -/
def kcutsL : List RTree → List KCut
  | [] => [⟨[], [], 0, 1⟩]
  | c :: cs =>
    (RTree.kcuts c).flatMap fun p => (kcutsL cs).flatMap fun q =>
      [⟨nodeKey p.kept :: q.kept, p.others ++ q.others, p.skO + q.skO, p.skD * q.skD⟩,
       ⟨q.kept, nodeKey p.kept :: (p.others ++ q.others), p.skO + 1 + q.skO, (p.skO + 1) * p.skD * q.skD⟩]
end

namespace Table
open RTree

/-- Code of the monomial `∏ v(component)`: the multiset of the keys of all components. -/
def kcode (p : KCut) : Nat := nodeKey (nodeKey p.kept :: p.others)

/-- Density of the skeleton. -/
def kdens (p : KCut) : Nat := (p.skO + 1) * p.skD

/-- `8! / γ(skeleton)`. -/
def kweight (p : KCut) : Nat := 40320 / kdens p

/-- Keys of the factors of a monomial of the table. -/
def termKeys (t : Term) : List Nat := t.factors.flatMap fun f => List.replicate f.2 (tree f.1).key

/-- Code of a monomial of the table. -/
def termCode (t : Term) : Nat := nodeKey (termKeys t)

/-- Coefficient of a monomial of the table, times `8!`. -/
def termWeight (t : Term) : Nat := t.num * (40320 / t.den)

/-- Equality of formal sums. -/
def eqSum : List (Nat × Nat) → List (Nat × Nat) → Bool
  | [], [] => true
  | (k, c) :: l, (k', c') :: l' => bif Nat.beq k k' then bif Nat.beq c c' then eqSum l l' else false else false
  | _, _ => false

/-- The sum over all cuts of `τᵢ`, as a formal sum of monomials. -/
def cutSum (i : Nat) : List (Nat × Nat) := (tree i).kcuts.map fun p => (kcode p, kweight p)

/-- `v(τᵢ)` plus the monomials of the table, as a formal sum of monomials. -/
def tableSum (i : Nat) : List (Nat × Nat) :=
  (nodeKey [(tree i).key], 40320) :: (rec i).terms.map fun t => (termCode t, termWeight t)

/-- The two formal sums agree, and all divisions were exact. -/
def checkModEq (i : Nat) : Bool :=
  eqSum (collectNat (cutSum i)) (collectNat (tableSum i)) &&
    (allB (fun p => Nat.beq (kweight p * kdens p) 40320) (tree i).kcuts &&
      allB (fun t => Nat.beq (40320 / t.den * t.den) 40320) (rec i).terms)

set_option maxRecDepth 100000

/-- The monomials of `u(τᵢ) - v(τᵢ)` only involve trees that come earlier in the table. -/
theorem factorsLt : allB (fun i => allB (fun t => allB (fun f => Nat.ble (f.1 + 1) i) t.factors) (rec i).terms)
    (List.range 200) = true := by decide +kernel

theorem modEq0 : allB checkModEq (List.range' 0 37) = true := by decide +kernel
theorem modEq1 : allB checkModEq (List.range' 37 48) = true := by decide +kernel
theorem modEq2 : allB checkModEq (List.range' 85 39) = true := by decide +kernel
theorem modEq3 : allB checkModEq (List.range' 124 38) = true := by decide +kernel
theorem modEq4 : allB checkModEq (List.range' 162 38) = true := by decide +kernel

end Table
end PepRK

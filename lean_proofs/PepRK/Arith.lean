import PepRK.Normal

/-!
# The arithmetic that is run by the Lean kernel (core Lean only)

* `Ops`, `Ops.weight`: an evaluator for elementary weights on tableaux given by lists, over any arithmetic;
* `Dual`: integers together with a packed gradient and rigorous slope bounds;
* `Ops.system`: the polynomial system whose zeros are the methods we look for;
* `KrawczykCert`, `KrawczykCert.check`: certificates for the existence of an exact real solution.

All numbers are integers.  A tableau is scaled by `ω = 2^P`, and all equations are made homogeneous with powers of
`ω`, so that no rounding occurs.  Correctness is proved in `PepRK/Eval.lean` and `PepRK/Krawczyk.lean`.
-/

namespace PepRK

universe u

/-- The operations used by the evaluator. -/
structure Ops (R : Type u) where
  add : R → R → R
  mul : R → R → R
  ofInt : Int → R

namespace Ops
section Defs
variable {R : Type u} (o : Ops R)

/-- `∑ aⱼ xⱼ`; the sum ends with the shorter list. -/
def dot : List R → List R → R
  | a :: as, x :: xs => o.add (o.mul a x) (dot as xs)
  | _, _ => o.ofInt 0

/-- Matrix times vector. -/
def mulVec (A : List (List R)) (x : List R) : List R := A.map fun a => o.dot a x

/-- Componentwise product. -/
def had : List R → List R → List R
  | a :: as, b :: bs => o.mul a b :: had as bs
  | _, _ => []

/-- The vector `(1, …, 1)`. -/
def ones (A : List (List R)) : List R := A.map fun _ => o.ofInt 1

mutual
/-- Stage values of a tree. -/
def lstage (A : List (List R)) : RTree → List R
  | .node cs => lstageL A cs
/-- Stage values of a forest. -/
def lstageL (A : List (List R)) : List RTree → List R
  | [] => o.ones A
  | [c] => o.mulVec A (lstage A c)
  | c :: c' :: cs => o.had (o.mulVec A (lstage A c)) (lstageL A (c' :: cs))
end

/-- Elementary weight. -/
def weight (A : List (List R)) (b : List R) (t : RTree) : R := o.dot b (o.lstage A t)

/-! ## The homogeneous system

For a tableau `(A, b)` scaled by `ω = 2^P`, all residuals are homogeneous of degree `d` in the entries and `ω`. -/

/-- `2^(P k)` -/
def scale (P k : Nat) : R := o.ofInt (Int.ofNat (Nat.pow 2 (P * k)))

/-- The abscissae. -/
def abscs (A : List (List R)) : List R := o.mulVec A (o.ones A)

/-- `C(2)` in stage `i`: `ω^(d-2) (2 ∑ⱼ aᵢⱼ cⱼ - cᵢ²)`. -/
def resC2 (P d : Nat) (A : List (List R)) (i : Nat) : R :=
  o.mul (o.scale P (d - 2)) (o.add (o.mul (o.ofInt 2) (o.dot (A.getD i []) (o.abscs A)))
    (o.mul (o.ofInt (-1)) (o.mul ((o.abscs A).getD i (o.ofInt 0)) ((o.abscs A).getD i (o.ofInt 0)))))

/-- `C(3)` in stage `i`: `ω^(d-3) (3 ∑ⱼ aᵢⱼ cⱼ² - cᵢ³)`. -/
def resC3 (P d : Nat) (A : List (List R)) (i : Nat) : R :=
  o.mul (o.scale P (d - 3)) (o.add (o.mul (o.ofInt 3) (o.dot (A.getD i []) (o.had (o.abscs A) (o.abscs A))))
    (o.mul (o.ofInt (-1)) (o.mul ((o.abscs A).getD i (o.ofInt 0))
      (o.mul ((o.abscs A).getD i (o.ofInt 0)) ((o.abscs A).getD i (o.ofInt 0))))))

/-- `D(1)` in column `j`: `ω^(d-2) (∑ᵢ bᵢ aᵢⱼ + bⱼ (cⱼ - ω))`. -/
def resD1 (P d : Nat) (A : List (List R)) (b : List R) (j : Nat) : R :=
  o.mul (o.scale P (d - 2)) (o.add (o.dot b (A.map fun a => a.getD j (o.ofInt 0)))
    (o.mul (b.getD j (o.ofInt 0)) (o.add ((o.abscs A).getD j (o.ofInt 0)) (o.mul (o.ofInt (-1)) (o.scale P 1)))))

/-- The atoms of affine functions: `0` is the constant `1`, `i + 1` is the elementary weight of the tree `i`. -/
def atom (A : List (List R)) (b : List R) : Nat → R
  | 0 => o.ofInt 1
  | i + 1 => o.weight A b (Table.tree i)

/-- Degree of an atom. -/
def atomDeg : Nat → Nat
  | 0 => 0
  | i + 1 => (Table.rec i).order

/-- `M ω^d` times an affine function of the elementary weights; `M` is a common denominator. -/
def resAff (P d M : Nat) (A : List (List R)) (b : List R) : Aff → R
  | [] => o.ofInt 0
  | (k, q) :: l => o.add (o.mul (o.mul (o.ofInt (q.num * Int.ofNat (M / q.den))) (o.scale P (d - atomDeg k)))
      (o.atom A b k)) (resAff P d M A b l)

/-- Least common denominator of an affine function. -/
def _root_.PepRK.denom : Aff → Nat
  | [] => 1
  | (_, q) :: l => Nat.lcm q.den (denom l)

/-- All stages except stage `1`. -/
def _root_.PepRK.stages (s : Nat) : List Nat := (List.range s).filter fun i => !(Nat.beq i 1)

/-- All equations: the simplifying assumptions and the basis equations `B`. -/
def system (f : Flags) (s P d : Nat) (B : List Aff) (A : List (List R)) (b : List R) : List R :=
  (bif f.c2 then (stages s).map (o.resC2 P d A) else []) ++
  ((bif f.c3 then (stages s).map (o.resC3 P d A) else []) ++
  ((bif f.d1 then (List.range s).map (o.resD1 P d A b) else []) ++
  B.map fun a => o.resAff P d (denom a) A b a))

end Defs

/-- Integer arithmetic. -/
def int : Ops Int := ⟨Int.add, Int.mul, id⟩
/-- Rational arithmetic. -/
def rat : Ops Rat := ⟨Rat.add, Rat.mul, fun z => (z : Rat)⟩
/-- Natural numbers; `ofInt` is only used at `0`. -/
def nat : Ops Nat := ⟨Nat.add, Nat.mul, Int.toNat⟩

end Ops

/-! ## Integers with slopes -/

/-- An enclosure of a function `g` of `n` variables on a box with centre `z` and radius `Δ`:

* `v = g(z)`;
* `G = ∑ₖ aₖ W^k` packs an integer vector `a`, the gradient at the centre;
* for all `x, y` in the box there is a slope vector `σ`, `g(x) - g(y) = σ · (x - y)`, with `∑ |σₖ| ≤ L` and
  `∑ |σₖ - aₖ| ≤ r`; also `∑ |aₖ| ≤ L`. -/
structure Dual where
  v : Int
  G : Int
  L : Nat
  r : Nat

/-- The operations; `Δ` is the radius of the box. -/
def Ops.dual (Δ : Nat) : Ops Dual where
  add a b := ⟨Int.add a.v b.v, Int.add a.G b.G, Nat.add a.L b.L, Nat.add a.r b.r⟩
  mul a b := ⟨Int.mul a.v b.v, Int.add (Int.mul a.v b.G) (Int.mul b.v a.G),
    Nat.add (Nat.add (Nat.mul a.v.natAbs b.L) (Nat.mul b.v.natAbs a.L)) (Nat.mul (Nat.mul (Nat.mul 2 a.L) b.L) Δ),
    Nat.add (Nat.add (Nat.mul a.v.natAbs b.r) (Nat.mul b.v.natAbs a.r)) (Nat.mul (Nat.mul (Nat.mul 2 a.L) b.L) Δ)⟩
  ofInt z := ⟨z, 0, 0, 0⟩

/-- Does the enclosure show that the function vanishes on the whole box? -/
def Dual.isZero (d : Dual) : Bool := Nat.beq d.v.natAbs 0 && Nat.beq d.L 0

/-- Does the enclosure show that the function has no zero in the box? -/
def Dual.isNonzero (Δ : Nat) (d : Dual) : Bool := Nat.blt (Nat.mul d.L Δ) d.v.natAbs

/-! ## Certificates -/

/-- An entry of the scaled tableau: a fixed integer or one of the unknowns. -/
inductive Entry
  | fix (z : Int)
  | var (k : Nat)

namespace Entry
/-- Value of the entry at the centre. -/
def centre (z : List Int) : Entry → Int
  | .fix c => c
  | .var k => z.getD k 0
/-- Enclosure of the entry. -/
def dual (W : Nat) (z : List Int) : Entry → Dual
  | .fix c => ⟨c, 0, 0, 0⟩
  | .var k => ⟨z.getD k 0, Int.ofNat (Nat.pow W k), 1, 0⟩
/-- Is it a fixed zero, or an unknown with an admissible index? -/
def isFixedZero : Entry → Bool
  | .fix c => Nat.beq c.natAbs 0
  | .var _ => false
/-- The index of an unknown is less than `n`. -/
def ok (n : Nat) : Entry → Bool
  | .fix _ => true
  | .var k => Nat.blt k n
end Entry

/-- A certificate for the existence of an explicit `s`-stage method of classical order `p` and energy-preserving
order `q` near an approximate one. -/
structure KrawczykCert (s p q : Nat) where
  /-- the simplifying assumptions that the method satisfies -/
  flags : Flags
  /-- basis equations, see `checkReduction` -/
  basis : List Eqn
  /-- all numbers are multiples of `2^(-P)` -/
  P : Nat
  /-- rows of the strictly lower triangular matrix `2^P A` -/
  A : List (List Entry)
  /-- the weights `2^P b` -/
  b : List Entry
  /-- values of the unknowns at the centre, times `2^P` -/
  z : List Int
  /-- radius of the box, times `2^P` -/
  Δ : Nat
  /-- gradients are packed in base `2^w` -/
  w : Nat
  /-- common denominator of the approximate inverse of the Jacobian -/
  D : Nat
  /-- approximate inverse of the Jacobian, times `D` -/
  Y : List (List Int)
  /-- index of a tree of order `p + 1` whose classical condition fails -/
  failCl : Option Nat
  /-- number of a row of order `q + 1` whose energy-preserving condition fails -/
  failPep : Option Nat

/-- In a list of rows, the row with index `i` has at most `i` entries. -/
def lowerRows {α : Type u} : Nat → List (List α) → Bool
  | _, [] => true
  | i, a :: A => Nat.ble a.length i && lowerRows (i + 1) A

/-- Test all rows, with the indices `i, i + 1, …`. -/
def rowsFrom {α : Type u} (t : Nat → α → Bool) : Nat → List α → Bool
  | _, [] => true
  | i, y :: Y => t i y && rowsFrom t (i + 1) Y

/-- `∑ₖ |zₖ|` for the balanced digits `zₖ`, `-h ≤ zₖ < h`, of a number to base `2h = 2^w`, given the number plus
`∑ₖ h 2^(w k)`. -/
def digitSum (w h : Nat) : Nat → Nat → Nat
  | 0, _ => 0
  | n + 1, Z => Nat.add (Nat.add (Nat.sub (Nat.mod Z (Nat.pow 2 w)) h) (Nat.sub h (Nat.mod Z (Nat.pow 2 w))))
      (digitSum w h n (Nat.div Z (Nat.pow 2 w)))

/-- `∑_{k < n} h 2^(w k)` -/
def offset (w h : Nat) : Nat → Nat
  | 0 => 0
  | n + 1 => Nat.add h (Nat.mul (Nat.pow 2 w) (offset w h n))

/-- The contraction and residual test for one row, given `v = ∑ yⱼ vⱼ`, `L = ∑ |yⱼ| Lⱼ`, and
`κ = ∑ₖ |zₖ| + ∑ |yⱼ| rⱼ`. -/
def rowTest (Δ D h v L κ : Nat) : Bool :=
  Nat.blt (Nat.add D L) h && (Nat.blt κ D && Nat.ble (Nat.add v (Nat.mul κ Δ)) (Nat.mul D Δ))

/-- The Krawczyk test for the row `y` with index `i` of the approximate inverse. -/
def rowCheck (Δ w h D n off : Nat) (E : List Dual) (i : Nat) (y : List Int) : Bool :=
  rowTest Δ D h (Ops.int.dot y (E.map Dual.v)).natAbs (Ops.nat.dot (y.map Int.natAbs) (E.map Dual.L))
    (Nat.add (digitSum w h n (Int.toNat (Int.add (Int.sub (Int.ofNat (Nat.mul D (Nat.pow 2 (w * i))))
      (Ops.int.dot y (E.map Dual.G))) (Int.ofNat off))))
      (Ops.nat.dot (y.map Int.natAbs) (E.map Dual.r)))

namespace KrawczykCert
variable {s p q : Nat} (c : KrawczykCert s p q)

/-- Number of unknowns. -/
def n : Nat := c.z.length
/-- Enclosures of the entries of `2^P A`. -/
def dualA : List (List Dual) := c.A.map fun a => a.map (Entry.dual (Nat.pow 2 c.w) c.z)
/-- Enclosures of the entries of `2^P b`. -/
def dualB : List Dual := c.b.map (Entry.dual (Nat.pow 2 c.w) c.z)

/-- The tableau has the right shape, and the entries that have to vanish are fixed zeros. -/
def checkShape : Bool :=
  Nat.beq c.A.length s && (Nat.ble 3 s && (Nat.ble 3 q && (lowerRows 0 c.A &&
  (Table.allB (fun a => Table.allB (Entry.ok c.n) a) c.A && (Table.allB (Entry.ok c.n) c.b &&
  ((!c.flags.c2 || (c.b.getD 1 (.fix 0)).isFixedZero) &&
  (!c.flags.col2 || ((c.b.getD 2 (.fix 0)).isFixedZero &&
    Table.allB (fun a => (a.getD 1 (.fix 0)).isFixedZero) (c.A.drop 3)))))))))

/-- All tests for a list `E` of enclosures of the equations. -/
def checkRows (E : List Dual) : Bool :=
  Nat.beq E.length c.n && (Nat.beq c.Y.length c.n && (Nat.ble 1 c.w && rowsFrom
    (rowCheck c.Δ c.w (Nat.pow 2 (c.w - 1)) c.D c.n (offset c.w (Nat.pow 2 (c.w - 1)) c.n) E) 0 c.Y))

/-- The denominators and degrees of the affine functions are as expected. -/
def affOk (d M : Nat) (a : Aff) : Bool :=
  Nat.ble 1 M && Table.allB (fun x => Nat.beq (Nat.mod M x.2.den) 0 && (Nat.ble x.1 200 && Nat.ble (Ops.atomDeg x.1) d)) a

/-- The condition of the tree `i`, of order `p + 1`, fails on the whole box. -/
def checkFailCl : Bool :=
  match c.failCl with
  | none => true
  | some i => Nat.blt i 200 && (Nat.beq (Table.rec i).order (p + 1) && (affOk (p + 1) (denom (clAff i)) (clAff i) &&
      Dual.isNonzero c.Δ ((Ops.dual c.Δ).resAff c.P (p + 1) (denom (clAff i)) c.dualA c.dualB (clAff i))))

/-- The energy-preserving condition number `k` of order `q + 1` fails on the whole box. -/
def checkFailPep : Bool :=
  match c.failPep with
  | none => true
  | some k => Nat.ble (q + 1) 8 && (Nat.blt k (Table.ann (q + 1)).length && (Nat.ble 1 p &&
    (Nat.ble (numTrees (q + 1)) 200 &&
    match tabV p (numTrees (q + 1)) with
    | none => false
    | some V => match rowAff V ((Table.ann (q + 1)).getD k []) with
      | none => false
      | some a => affOk (q + 1) (denom a) a &&
          Dual.isNonzero c.Δ ((Ops.dual c.Δ).resAff c.P (q + 1) (denom a) c.dualA c.dualB a))))

/-- **The test that is run by the Lean kernel.** -/
def check : Bool :=
  c.checkShape && (c.checkFailCl && (c.checkFailPep &&
  match basisAff p q c.basis with
  | none => false
  | some B => Table.allB (fun a => affOk q (denom a) a) B &&
      c.checkRows (((Ops.dual c.Δ).system c.flags s c.P q B c.dualA c.dualB).filter fun d => !d.isZero)))

end KrawczykCert

end PepRK

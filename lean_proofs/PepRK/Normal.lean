import PepRK.TableCheck

/-!
# A normal form for elementary weights under simplifying assumptions: the algorithm

Under the simplifying assumptions `C(2)`, `C(3)`, `D(1)` and their companions, many elementary weights of an
explicit Runge-Kutta method are linear combinations of others.  This file contains an algorithm that rewrites
elementary weights to a normal form, and a checker that decides whether a list of *basis equations* implies all
classical conditions up to order `p` and all energy-preserving conditions up to order `q`.  The algorithm is run by
the Lean kernel; its soundness, for every number of stages, is proved in `PepRK/Reduction.lean`.

Stages are numbered from `0`; `c₁, c₂` are the abscissae of stages `1, 2`.
-/

namespace PepRK

/-- Which simplifying assumptions are used. -/
structure Flags where
  /-- `∑ⱼ aᵢⱼ cⱼ = cᵢ²/2` for `i ≠ 1`, and `b₁ = 0` -/
  c2 : Bool
  /-- `∑ᵢ bᵢ aᵢⱼ = bⱼ (1 - cⱼ)` -/
  d1 : Bool
  /-- `aᵢ₁ = 0` for `i ≥ 3`, and `b₂ = 0` -/
  col2 : Bool
  /-- `∑ⱼ aᵢⱼ cⱼ² = cᵢ³/3` for `i ≠ 1` -/
  c3 : Bool

/-- Products of stage functions. `N a ds` is the function `i ↦ cᵢᵃ ∏_{d ∈ ds} ∑ⱼ aᵢⱼ d(j)`; `E1`, `E2` are the
indicator functions of the stages `1` and `2`. -/
inductive NTree : Type
  | N : Nat → List NTree → NTree
  | E1 : NTree
  | E2 : NTree

namespace NTree

mutual
/-- An injective encoding by positive naturals. -/
def code : NTree → Nat
  | .N a ds => 2 * mix a (codeL ds)
  | .E1 => 1
  | .E2 => 3
/-- Encoding of a list. -/
def codeL : List NTree → Nat
  | [] => 0
  | d :: ds => mix (code d) (codeL ds)
end

/-- Insertion into a list sorted by code. -/
def insert (d : NTree) : List NTree → List NTree
  | [] => [d]
  | e :: es => bif Nat.ble d.code e.code then d :: e :: es else e :: insert d es

/-- Is this the constant function `1`? -/
def isLeaf : NTree → Bool
  | .N 0 [] => true
  | _ => false

end NTree

/-- The term `q c₁^e1 c₂^e2 a₂₁^e3 t`. -/
structure Tm where
  q : Rat
  e1 : Nat
  e2 : Nat
  e3 : Nat
  t : NTree

open NTree

/-- Value at stage `1`: `some e` for `c₁^e`, `none` for `0`. -/
def val1 : NTree → Option Nat
  | .N a ds => bif Table.allB isLeaf ds then some (a + ds.length) else none
  | .E1 => some 0
  | .E2 => none

/-- Exponents of a monomial `c₁^e1 c₂^e2 a₂₁^e3`. -/
structure Mono where
  e1 : Nat
  e2 : Nat
  e3 : Nat

/-- `(A d)₂`, a monomial or zero. -/
def fac2 (d : NTree) : Option Mono :=
  bif d.isLeaf then some ⟨0, 1, 0⟩ else match val1 d with
    | some e => some ⟨e, 0, 1⟩
    | none => none

/-- `∏ (A d)₂`. -/
def prod2 : List NTree → Option Mono
  | [] => some ⟨0, 0, 0⟩
  | d :: ds => match fac2 d, prod2 ds with
    | some m, some m' => some ⟨m.e1 + m'.e1, m.e2 + m'.e2, m.e3 + m'.e3⟩
    | _, _ => none

/-- `q c₁^e1 c₂^e2 a₂₁^e3 t`, simplified with `a₂₁ c₁ = c₂²/2`. -/
def Tm.simp (x : Tm) : Tm :=
  let k := min x.e1 x.e3
  ⟨x.q / (2 : Rat) ^ k, x.e1 - k, x.e2 + 2 * k, x.e3 - k, x.t⟩

/-- The product of the stage function `x` with `A d`. -/
def addChild (f : Flags) (d x : NTree) : List Tm :=
  match x with
  | .E1 => bif d.isLeaf then [⟨1, 1, 0, 0, .E1⟩] else []
  | .E2 => match fac2 d with
    | some m => [⟨1, m.e1, m.e2, m.e3, .E2⟩]
    | none => []
  | .N a ds =>
    match d, f.c2, f.c3, f.col2 with
    | .N 0 [], _, _, _ => [⟨1, 0, 0, 0, .N (a + 1) ds⟩]
    | .N 1 [], true, _, _ => ⟨1/2, 0, 0, 0, .N (a + 2) ds⟩ :: (match val1 (.N a ds) with
        | some e => [⟨-1/2, e + 2, 0, 0, .E1⟩]
        | none => [])
    | .N 2 [], _, true, _ => ⟨1/3, 0, 0, 0, .N (a + 3) ds⟩ :: (match val1 (.N a ds) with
        | some e => [⟨-1/3, e + 3, 0, 0, .E1⟩]
        | none => [])
    | .E1, _, _, true => (match prod2 ds with
        | some m => [⟨1, m.e1, m.e2 + a, m.e3 + 1, .E2⟩]
        | none => [])
    | d, _, _, _ => [⟨1, 0, 0, 0, .N a (NTree.insert d ds)⟩]

mutual
/-- Normal form of the stage function of a rooted tree. -/
def nfStage (f : Flags) : RTree → List Tm
  | .node cs => nfStageL f cs
/-- Normal form of the product over a forest. -/
def nfStageL (f : Flags) : List RTree → List Tm
  | [] => [⟨1, 0, 0, 0, .N 0 []⟩]
  | c :: cs => (nfStage f c).flatMap fun y => (nfStageL f cs).flatMap fun x =>
      (addChild f y.t x.t).map fun z =>
        ⟨y.q * x.q * z.q, y.e1 + x.e1 + z.e1, y.e2 + x.e2 + z.e2, y.e3 + x.e3 + z.e3, z.t⟩
end

/-- Rewrite `∑ᵢ bᵢ xᵢ` with the help of `b₁ = 0`, `b₂ = 0` and `D(1)`. -/
def rootNf (f : Flags) : Nat → NTree → List (Rat × NTree)
  | 0, x => [(1, x)]
  | n + 1, x =>
    match x, f.d1, f.c2, f.col2, f.c3 with
    | .E1, _, true, _, _ => []
    | .E2, _, _, true, _ => []
    | .N 1 [], true, _, _, _ => [(1/2, .N 0 [])]
    | .N 2 [], true, true, _, _ => [(1/3, .N 0 [])]
    | .N 3 [], true, true, _, true => [(1/4, .N 0 [])]
    | .N 0 [.E1], true, true, _, _ => []
    | .N 0 [.E2], true, _, true, _ => []
    | .N 0 [.N a ds], true, _, _, _ =>
      rootNf f n (.N a ds) ++ (rootNf f n (.N (a + 1) ds)).map fun p => (-p.1, p.2)
    | x, _, _, _, _ => [(1, x)]

/-! ## Linear combinations -/

/-- One term `q c₁^e1 c₂^e2 a₂₁^e3 X` of a linear combination of atoms `X`; atoms are elementary weights of normal
forms, given by their code, and the constant `1`, with code `0`. -/
structure LTm where
  k : Nat
  e1 : Nat
  e2 : Nat
  e3 : Nat
  q : Rat

/-- Sorting key. -/
def LTm.key (x : LTm) : Nat := mix x.k (mix x.e1 (mix x.e2 x.e3))

/-- Add a term to a sorted linear combination. -/
def addT (x : LTm) : List LTm → List LTm
  | [] => [x]
  | y :: l =>
    bif Nat.beq x.key y.key then
      let q := x.q + y.q
      bif q == 0 then l else ⟨y.k, y.e1, y.e2, y.e3, q⟩ :: l
    else bif Nat.ble x.key y.key then x :: y :: l
    else y :: addT x l

/-- Add `r c₁^e1 c₂^e2 a₂₁^e3 · l` to a sorted linear combination. -/
def addL (r : Rat) (e1 e2 e3 : Nat) : List LTm → List LTm → List LTm
  | [], acc => acc
  | x :: l, acc => addL r e1 e2 e3 l (addT ⟨x.k, x.e1 + e1, x.e2 + e2, x.e3 + e3, r * x.q⟩ acc)

/-- Simplify the coefficient of a term, if `C(2)` is available. -/
def Tm.norm (f : Flags) (x : Tm) : Tm := bif f.c2 then x.simp else x

/-- Normal form of the elementary weight of a rooted tree. -/
def nfU (f : Flags) (t : RTree) : List LTm :=
  ((nfStage f t).flatMap fun x => (rootNf f 12 x.t).map fun p =>
    (⟨p.2.code, (x.norm f).e1, (x.norm f).e2, (x.norm f).e3, (x.norm f).q * p.1⟩ : LTm)).foldr addT []

/-! ## The conditions as affine functions of the elementary weights -/

open Table

/-- An affine function `∑ qⱼ u(τⱼ) + q₀` of the elementary weights of the trees of the table: a list of pairs
`(j + 1, qⱼ)` and `(0, q₀)`. -/
abbrev Aff := List (Nat × Rat)

/-- Add a term. -/
def addA (k : Nat) (q : Rat) : Aff → Aff
  | [] => [(k, q)]
  | (k', q') :: l =>
    bif Nat.beq k k' then (let q'' := q + q'; bif q'' == 0 then l else (k', q'') :: l)
    else bif Nat.ble k k' then (k, q) :: (k', q') :: l
    else (k', q') :: addA k q l

/-- Add a multiple. -/
def addAff (r : Rat) : Aff → Aff → Aff
  | [], acc => acc
  | (k, q) :: l, acc => addAff r l (addA k (r * q) acc)

/-- Value of a monomial `∏ v(τⱼ)^k` as an affine function, if the values `v(τⱼ)` are given by `V` and `v(•) = 1`;
`none` if it is not affine. -/
def monoAff (V : List Aff) : List (Nat × Nat) → Option Aff
  | [] => some [(0, 1)]
  | (j, k) :: l => match V[j]?, monoAff V l with
    | some a, some r =>
      bif Nat.beq k 0 || Nat.beq j 0 then some r
      else match a, r, k with
        | [], _, _ => some []
        | _, [], _ => some []
        | a, [(0, q)], 1 => some (addAff q a [])
        | _, _, _ => none
    | _, _ => none

/-- Subtract all monomials of the list from `acc`. -/
def subTerms (V : List Aff) : List Term → Aff → Option Aff
  | [], acc => some acc
  | t :: l, acc => match monoAff V t.factors with
    | none => none
    | some r => subTerms V l (addAff (-((t.num : Rat) / t.den)) r acc)

/-- `v(τᵢ)` as an affine function of the elementary weights, for a method of classical order `p`. -/
def affV (p : Nat) (V : List Aff) (i : Nat) : Option Aff :=
  bif Nat.beq i 0 then some [(0, 1)]
  else bif Nat.ble (rec i).order p then some []
  else subTerms V (rec i).terms [(i + 1, 1)]

/-- The values `v(τᵢ)` for the trees with index less than `n`. -/
def tabV (p : Nat) : Nat → Option (List Aff)
  | 0 => some []
  | n + 1 => match tabV p n with
    | none => none
    | some V => match affV p V n with
      | none => none
      | some a => some (V ++ [a])

/-- The residual `∑ aᵢ v(τᵢ)/σ(τᵢ)` of a row. -/
def rowAff (V : List Aff) : List (Nat × Int) → Option Aff
  | [] => some []
  | (i, c) :: l => match V[i]?, rowAff V l with
    | some a, some r => some (addAff ((c : Rat) / (rec i).sigma) a r)
    | _, _ => none

/-- The residual `u(τᵢ) - 1/γ(τᵢ)`. -/
def clAff (i : Nat) : Aff := [(0, -(1 / ((rec i).gamma : Rat))), (i + 1, 1)]

/-- An equation of the referee's list. -/
inductive Eqn
  /-- classical order condition of the tree with the given index -/
  | cl (i : Nat)
  /-- energy-preserving condition: order and number of the annihilator row -/
  | pep (r k : Nat)

/-- The equation as an affine function of the elementary weights. -/
def Eqn.aff (V : List Aff) : Eqn → Option Aff
  | .cl i => some (clAff i)
  | .pep r k => rowAff V ((ann r).getD k [])

/-- All equations of a list as affine functions. -/
def affs (V : List Aff) : List Eqn → Option (List Aff)
  | [] => some []
  | e :: l => match e.aff V, affs V l with
    | some a, some r => some (a :: r)
    | _, _ => none

/-- Normal form of an affine function. `U` is the list of the normal forms of the elementary weights. -/
def nfAff (f : Flags) (U : List (List LTm)) : Aff → List LTm
  | [] => []
  | (0, q) :: l => addT ⟨0, 0, 0, 0, q⟩ (nfAff f U l)
  | (i + 1, q) :: l => match U[i]? with
    | some x => addL q 0 0 0 x (nfAff f U l)
    | none => addL q 0 0 0 (nfU f (tree i)) (nfAff f U l)

/-! ## Elimination -/

/-- Number of terms with the atom `k`. -/
def countAtom (k : Nat) : List LTm → Nat
  | [] => 0
  | x :: l => bif Nat.beq x.k k then countAtom k l + 1 else countAtom k l

/-- The first term of `l` whose atom is not the constant, occurs only once in `L`, and has a constant coefficient if
`b` is set. -/
def findPivot (b : Bool) (L : List LTm) : List LTm → Option LTm
  | [] => none
  | x :: l =>
    bif !(Nat.beq x.k 0) && (Nat.beq (countAtom x.k L) 1 && (!b || Nat.beq (x.e1 + x.e2 + x.e3) 0)) then some x
    else findPivot b L l

/-- The pivot of an equation: a term with constant coefficient if possible, otherwise with a monomial. -/
def pivot (L : List LTm) : Option LTm :=
  match findPivot true L L with
  | some x => some x
  | none => findPivot false L L

/-- Does the monomial of `y` divide the monomial of `x`, for the same atom? -/
def divides (y x : LTm) : Bool :=
  Nat.beq x.k y.k && (Nat.ble y.e1 x.e1 && (Nat.ble y.e2 x.e2 && Nat.ble y.e3 x.e3))

/-- Eliminate the pivot `y` of the equation `B` from the linear combination `l`; the result is accumulated in
`acc`, which starts with `l`. -/
def elimOne (y : LTm) (B : List LTm) : List LTm → List LTm → List LTm
  | [], acc => acc
  | x :: l, acc =>
    bif divides y x then elimOne y B l (addL (-(x.q / y.q)) (x.e1 - y.e1) (x.e2 - y.e2) (x.e3 - y.e3) B acc)
    else elimOne y B l acc

/-- Reduce by a list of equations with their pivots. -/
def reduce : List (LTm × List LTm) → List LTm → List LTm
  | [], E => E
  | (y, B) :: l, E => reduce l (elimOne y B E E)

/-- Bring the basis equations into triangular form. -/
def triang : List (List LTm) → List (LTm × List LTm) → Option (List (LTm × List LTm))
  | [], acc => some acc
  | B :: l, acc =>
    let B' := reduce acc B
    match pivot B' with
    | none => none
    | some y => triang l (acc ++ [(y, B')])

/-- Does the normal form vanish modulo the basis equations? -/
def isZero (T : List (LTm × List LTm)) (E : List LTm) : Bool :=
  match reduce T E with
  | [] => true
  | _ :: _ => false

/-- Number of trees with at most `q` vertices. -/
def numTrees (q : Nat) : Nat := (recs.filter fun r => Nat.ble r.order q).length

/-- The basis equations as affine functions of the elementary weights. -/
def basisAff (p q : Nat) (basis : List Eqn) : Option (List Aff) :=
  match tabV p (numTrees q) with
  | none => none
  | some V => affs V basis

/-- The checker: under the simplifying assumptions `f`, the basis equations imply all classical conditions up to
order `p` and all energy-preserving conditions up to order `q`. -/
def checkReduction (f : Flags) (p q : Nat) (basis : List Eqn) : Bool :=
  let n := numTrees q
  let U := (List.range n).map fun i => nfU f (tree i)
  Nat.ble 1 p && (Nat.ble p q && (Nat.ble q 8 && (Nat.ble n 200 &&
  match tabV p n with
  | none => false
  | some V => match affs V basis with
    | none => false
    | some B => match triang (B.map (nfAff f U)) [] with
      | none => false
      | some T =>
        allB (fun i => bif Nat.ble (rec i).order p then isZero T (nfAff f U (clAff i)) else true) (List.range 200) &&
        allB (fun r => allB (fun row => match rowAff V row with
          | none => false
          | some a => isZero T (nfAff f U a)) (ann r)) (List.range (q + 1)))))

end PepRK

import PepRK.Reduction

/-!
# Kernel-checked bases of the order conditions

For each combination of simplifying assumptions (*mode*) and each pair `(p, q)` this file gives a short list of
equations which implies **all** classical conditions up to order `p` and **all** energy-preserving conditions up to
order `q`, for every number of stages `s ≥ 3`.  The Lean kernel runs the checker `checkReduction`; its soundness is
the theorem `reduction_sound`.  Only `p ≥ 4` occurs, because `C(2)`, `b₁ = 0` and `D(1)` imply order 4
(`c2_d1_implies_order4`).  The cases with `q = 8` are in
`PepRK/Collapse8.lean`, `PepRK/Collapse8C2.lean` and `PepRK/Collapse8C3.lean`; every entry of the tables `Basis` below
is verified.

* `.cl i` is the classical condition of the tree number `i` (numbering of the referee's tables);
* `.pep r k` is the energy-preserving condition given by row number `k` of the annihilator matrix of order `r`.
-/

namespace PepRK

namespace Mode
/-- `C(2)` with `b₁ = 0`, and `D(1)`. -/
def c2d1 : Flags := ⟨true, true, false, false⟩
/-- `C(2)` with `b₁ = 0`, `D(1)`, and the column condition `aᵢ₁ = 0` for `i ≥ 3`, `b₂ = 0`. -/
def col2 : Flags := ⟨true, true, true, false⟩
/-- `C(3)` in all stages but one, with the column condition, and `D(1)`. -/
def c3d1 : Flags := ⟨true, true, true, true⟩
end Mode

namespace Basis
open Eqn

/-- A list of energy-preserving conditions of order `r`. -/
def peps (r : Nat) (ks : List Nat) : List Eqn := ks.map (pep r)
/-- A list of classical conditions. -/
def cls (is : List Nat) : List Eqn := is.map cl

/-- Basis for `C(2)`, `D(1)`; empty for pairs that are not in the table. -/
def c2d1 (p q : Nat) : List Eqn := match p, q with
  | 4, 6 => cls [0, 4] ++ peps 5 [0, 1] ++ peps 6 [0, 1, 3, 4, 6]
  | 5, 6 => cls [0, 4, 8, 9, 10] ++ peps 6 [0, 1, 3, 4, 6]
  | 4, 7 => cls [0, 4] ++ peps 5 [0, 1] ++ peps 6 [0, 1, 3, 4, 6] ++ peps 7 [0, 1, 2, 4, 6, 7, 8, 12, 15]
  | 5, 7 => cls [0, 4, 8, 9, 10] ++ peps 6 [0, 1, 3, 4, 6] ++ peps 7 [0, 1, 2, 4, 6, 7, 8, 12, 15]
  | 6, 7 => cls [0, 4, 8, 9, 10, 17, 18, 19, 20, 23, 25] ++ peps 7 [0, 1, 2, 4, 6, 7, 8, 12, 15]
  | 4, 8 => cls [0, 4] ++ peps 5 [0, 1] ++ peps 6 [0, 1, 3, 4, 6] ++ peps 7 [0, 1, 2, 4, 6, 7, 8, 12, 15] ++
      peps 8 [0, 1, 3, 4, 6, 8, 9, 10, 11, 12, 13, 18, 19, 20, 23, 24, 26, 27, 32, 40]
  | 5, 8 => cls [0, 4, 8, 9, 10] ++ peps 6 [0, 1, 3, 4, 6] ++ peps 7 [0, 1, 2, 4, 6, 7, 8, 12, 15] ++
      peps 8 [0, 1, 3, 4, 6, 8, 9, 10, 11, 12, 13, 18, 19, 20, 23, 24, 26, 27, 32, 40]
  | 6, 8 => cls [0, 4, 8, 9, 10, 17, 18, 19, 20, 23, 25] ++ peps 7 [0, 1, 2, 4, 6, 7, 8, 12, 15] ++
      peps 8 [0, 1, 3, 4, 6, 8, 9, 10, 11, 12, 13, 18, 19, 20, 23, 24, 26, 27, 32, 40]
  | _, _ => []

/-- Basis for `C(2)`, `D(1)` and the column condition. -/
def col2 (p q : Nat) : List Eqn := match p, q with
  | 4, 7 => cls [0, 4] ++ peps 5 [1] ++ peps 6 [0, 1, 3, 4] ++ peps 7 [0, 1, 2, 4, 7, 15]
  | 5, 7 => cls [0, 4, 8, 10] ++ peps 6 [0, 1, 3, 4] ++ peps 7 [0, 1, 2, 4, 7, 15]
  | 6, 7 => cls [0, 4, 8, 10, 17, 18, 19, 20, 25] ++ peps 7 [0, 1, 2, 4, 7, 15]
  | 4, 8 => cls [0, 4] ++ peps 5 [1] ++ peps 6 [0, 1, 3, 4] ++ peps 7 [0, 1, 2, 4, 7, 15] ++
      peps 8 [0, 1, 3, 4, 6, 8, 9, 10, 12, 19, 23, 24, 26, 32]
  | 5, 8 => cls [0, 4, 8, 10] ++ peps 6 [0, 1, 3, 4] ++ peps 7 [0, 1, 2, 4, 7, 15] ++
      peps 8 [0, 1, 3, 4, 6, 8, 9, 10, 12, 19, 23, 24, 26, 32]
  | 6, 8 => cls [0, 4, 8, 10, 17, 18, 19, 20, 25] ++ peps 7 [0, 1, 2, 4, 7, 15] ++
      peps 8 [0, 1, 3, 4, 6, 8, 9, 10, 12, 19, 23, 24, 26, 32]
  | _, _ => []

/-- Basis for `C(3)`, `D(1)`. -/
def c3d1 (p q : Nat) : List Eqn := match p, q with
  | 4, 7 => cls [0] ++ peps 5 [1] ++ peps 6 [0, 1, 3] ++ peps 7 [0, 1, 2, 4, 7]
  | 5, 7 => cls [0, 8] ++ peps 6 [0, 1, 3] ++ peps 7 [0, 1, 2, 4, 7]
  | 6, 7 => cls [0, 8, 17, 18, 20] ++ peps 7 [0, 1, 2, 4, 7]
  | 4, 8 => cls [0] ++ peps 5 [1] ++ peps 6 [0, 1, 3] ++ peps 7 [0, 1, 2, 4, 7] ++
      peps 8 [0, 1, 3, 4, 6, 8, 10, 12, 19, 23, 24]
  | 5, 8 => cls [0, 8] ++ peps 6 [0, 1, 3] ++ peps 7 [0, 1, 2, 4, 7] ++ peps 8 [0, 1, 3, 4, 6, 8, 10, 12, 19, 23, 24]
  | 6, 8 => cls [0, 8, 17, 18, 20] ++ peps 7 [0, 1, 2, 4, 7] ++ peps 8 [0, 1, 3, 4, 6, 8, 10, 12, 19, 23, 24]
  | _, _ => []

end Basis

/-! ## Energy-preserving order at most 7 -/

namespace Collapse
set_option maxRecDepth 100000

theorem c2d1_4_6 : checkReduction Mode.c2d1 4 6 (Basis.c2d1 4 6) = true := by decide +kernel
theorem c2d1_5_6 : checkReduction Mode.c2d1 5 6 (Basis.c2d1 5 6) = true := by decide +kernel
/-- With `C(2)`, `b₁ = 0`, `D(1)`: 18 equations instead of 42 for `PEP(s, 4, 7)`. -/
theorem c2d1_4_7 : checkReduction Mode.c2d1 4 7 (Basis.c2d1 4 7) = true := by decide +kernel
/-- With `C(2)`, `b₁ = 0`, `D(1)`: 19 equations instead of 47 for `PEP(s, 5, 7)`. -/
theorem c2d1_5_7 : checkReduction Mode.c2d1 5 7 (Basis.c2d1 5 7) = true := by decide +kernel
/-- With `C(2)`, `b₁ = 0`, `D(1)`: 20 equations instead of 56 for `PEP(s, 6, 7)`. -/
theorem c2d1_6_7 : checkReduction Mode.c2d1 6 7 (Basis.c2d1 6 7) = true := by decide +kernel
theorem col2_4_7 : checkReduction Mode.col2 4 7 (Basis.col2 4 7) = true := by decide +kernel
theorem col2_5_7 : checkReduction Mode.col2 5 7 (Basis.col2 5 7) = true := by decide +kernel
theorem col2_6_7 : checkReduction Mode.col2 6 7 (Basis.col2 6 7) = true := by decide +kernel
theorem c3d1_4_7 : checkReduction Mode.c3d1 4 7 (Basis.c3d1 4 7) = true := by decide +kernel
/-- With `C(3)`, `D(1)` and the column condition: 10 equations for `PEP(s, 5, 7)`. -/
theorem c3d1_5_7 : checkReduction Mode.c3d1 5 7 (Basis.c3d1 5 7) = true := by decide +kernel
/-- With `C(3)`, `D(1)` and the column condition: 10 equations for `PEP(s, 6, 7)`, as many as for `PEP(s, 5, 7)`. -/
theorem c3d1_6_7 : checkReduction Mode.c3d1 6 7 (Basis.c3d1 6 7) = true := by decide +kernel

end Collapse
end PepRK

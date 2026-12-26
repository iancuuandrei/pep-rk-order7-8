import PepRK.Collapse

/-!
# Kernel-checked bases of the order conditions, energy-preserving order 8: `C(2)`, `D(1)` and the column condition

Continues `PepRK/Collapse.lean`; each of these evaluations takes the kernel one to several minutes.
-/

namespace PepRK.Collapse
set_option maxRecDepth 100000

/-- With `C(2)`, `b₁ = 0`, `D(1)` and the column condition: 27 equations instead of 89 for `PEP(s, 4, 8)`. -/
theorem col2_4_8 : checkReduction Mode.col2 4 8 (Basis.col2 4 8) = true := by decide +kernel
/-- With `C(2)`, `b₁ = 0`, `D(1)` and the column condition: 28 equations instead of 94 for `PEP(s, 5, 8)`. -/
theorem col2_5_8 : checkReduction Mode.col2 5 8 (Basis.col2 5 8) = true := by decide +kernel
/-- With `C(2)`, `b₁ = 0`, `D(1)` and the column condition: 29 equations instead of 103 for `PEP(s, 6, 8)`. -/
theorem col2_6_8 : checkReduction Mode.col2 6 8 (Basis.col2 6 8) = true := by decide +kernel

end PepRK.Collapse

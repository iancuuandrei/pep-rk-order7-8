import PepRK.Collapse

/-!
# Kernel-checked bases of the order conditions, energy-preserving order 8: `C(2)`, `D(1)`

Continues `PepRK/Collapse.lean`; each of these evaluations takes the kernel one to several minutes.
-/

namespace PepRK.Collapse
set_option maxRecDepth 100000

/-- With `C(2)`, `b₁ = 0`, `D(1)`: 38 equations instead of 89 for `PEP(s, 4, 8)`. -/
theorem c2d1_4_8 : checkReduction Mode.c2d1 4 8 (Basis.c2d1 4 8) = true := by decide +kernel
/-- With `C(2)`, `b₁ = 0`, `D(1)`: 39 equations instead of 94 for `PEP(s, 5, 8)`. -/
theorem c2d1_5_8 : checkReduction Mode.c2d1 5 8 (Basis.c2d1 5 8) = true := by decide +kernel
/-- With `C(2)`, `b₁ = 0`, `D(1)`: 40 equations instead of 103 for `PEP(s, 6, 8)`. -/
theorem c2d1_6_8 : checkReduction Mode.c2d1 6 8 (Basis.c2d1 6 8) = true := by decide +kernel

end PepRK.Collapse

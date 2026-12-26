import PepRK.Collapse

/-!
# Kernel-checked bases of the order conditions, energy-preserving order 8: `C(3)`, `D(1)` and the column condition

Continues `PepRK/Collapse.lean`; each of these evaluations takes the kernel one to several minutes.
-/

namespace PepRK.Collapse
set_option maxRecDepth 100000

/-- With `C(3)`, `D(1)` and the column condition: 21 equations instead of 89 for `PEP(s, 4, 8)`. -/
theorem c3d1_4_8 : checkReduction Mode.c3d1 4 8 (Basis.c3d1 4 8) = true := by decide +kernel
/-- With `C(3)`, `D(1)` and the column condition: 21 equations instead of 94 for `PEP(s, 5, 8)`. -/
theorem c3d1_5_8 : checkReduction Mode.c3d1 5 8 (Basis.c3d1 5 8) = true := by decide +kernel
/-- With `C(3)`, `D(1)` and the column condition: 21 equations instead of 103 for `PEP(s, 6, 8)`. -/
theorem c3d1_6_8 : checkReduction Mode.c3d1 6 8 (Basis.c3d1 6 8) = true := by decide +kernel

end PepRK.Collapse

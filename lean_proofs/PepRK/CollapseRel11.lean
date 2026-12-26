import PepRK.CollapseRel

/-!
# The dependent order conditions of the methods with eleven stages and energy-preserving order 8

As `PepRK/CollapseRel.lean`, for `s = 11`.  The known methods satisfy one linear relation between the stage functions of
the 11 trees `kernelTrees`, `[•,[•,•]]`, `[[•,•,•]]`.  The square of this relation implies one of the 27 equations.
-/

namespace PepRK

namespace Kernel3

/-- The relation; only the coefficient of `[[•,•,•]]` has to be nonzero. -/
def infos11 : List RelInfo := [(false, (kernelTrees.map fun t => (t, false)) ++ [(13, false), (12, true)])]

/-- The free trees that remain, `p = 4`. -/
def pairs11_4 : List (Nat × Nat) := pairs4 ++ [(13, 13), (13, 12)]

/-- The square of the relation. -/
def steps11 : List RStep := [.pp 0 0 10 10]

end Kernel3

namespace Collapse
set_option maxRecDepth 100000

/-- With `C(2)`, `b₁ = 0`, `D(1)`, the column condition, and one relation: 26 equations for `PEP(s, 4, 8)`. -/
theorem col2_rel11_4_8 : checkRelReduction Mode.col2 4 8 [0, 4] Kernel3.pairs11_4 Kernel3.infos11 Kernel3.steps11 = true := by
  decide +kernel

end Collapse
end PepRK

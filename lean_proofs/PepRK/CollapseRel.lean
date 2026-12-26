import PepRK.Collapse
import PepRK.RelReduction

/-!
# The dependent order conditions of the methods with ten stages and energy-preserving order 8

With `C(2)`, `D(1)` and the column condition (`Mode.col2`) the conditions for `PEP(s,4,8)` and `PEP(s,5,8)` are 27 and
28 equations that suffice for every `s`.  The known methods with `s = 10` stages satisfy two linear relations between
the stage functions of 10 trees each: the 9 trees of `kernelTrees`, and `[•,[•,•]]` or `[[•,•,•]]`.  The products of
these relations imply 3 of the equations, so that 24 and 25 equations are left (`col2_rel_4_8`, `col2_rel_5_8`).
-/

namespace PepRK

namespace Kernel3

/-- Numbers of the trees that occur in both relations.  The tenth tree is `[•,[•,•]]`, number 13, in the first
relation, and `[[•,•,•]]`, number 12, in the second relation. -/
def kernelTrees : List Nat := [1, 3, 2, 7, 5, 4, 16, 9, 8]

/-- The two relations; only their last coefficients have to be nonzero. -/
def infos : List RelInfo :=
  [(false, (kernelTrees.map fun t => (t, false)) ++ [(13, true)]),
    (false, (kernelTrees.map fun t => (t, false)) ++ [(12, true)])]

/-- The free trees that remain, `p = 5`. -/
def pairs5 : List (Nat × Nat) := [(7, 7), (7, 5), (5, 5), (5, 4), (7, 16), (7, 13), (7, 9), (5, 13), (7, 8), (5, 8),
  (16, 16), (16, 13), (16, 12), (16, 9), (16, 8), (13, 9), (13, 8), (12, 9), (12, 8), (9, 9), (9, 8)]

/-- The free trees that remain, `p = 4`. -/
def pairs4 : List (Nat × Nat) := (3, 7) :: pairs5

/-- The three products of the relations. -/
def steps : List RStep := [.pp 0 0 9 9, .pp 0 1 9 9, .pp 1 1 9 9]

end Kernel3

namespace Collapse
set_option maxRecDepth 100000

/-- With `C(2)`, `b₁ = 0`, `D(1)`, the column condition, and two relations: 24 equations for `PEP(s, 4, 8)`. -/
theorem col2_rel_4_8 : checkRelReduction Mode.col2 4 8 [0, 4] Kernel3.pairs4 Kernel3.infos Kernel3.steps = true := by
  decide +kernel
/-- With `C(2)`, `b₁ = 0`, `D(1)`, the column condition, and two relations: 25 equations for `PEP(s, 5, 8)`. -/
theorem col2_rel_5_8 : checkRelReduction Mode.col2 5 8 [0, 4, 8, 10] Kernel3.pairs5 Kernel3.infos Kernel3.steps = true := by
  decide +kernel

end Collapse
end PepRK

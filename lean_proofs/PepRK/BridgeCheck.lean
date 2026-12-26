import PepRK.Bridge

/-!
# The energy-preserving order in terms of free trees

The kernel verifies the tables of `PepRK/RelData.lean`.  Result: for a method of classical order 2, and for `q ≤ 8`,
the definition of the energy-preserving order `q` by the modified vector field is equivalent to `E(T) = 0` for one
free tree `T` with `r + 1` vertices for every annihilator row of order `r`, `3 ≤ r ≤ q` (85 trees for `q = 8`).
For classical order 3 there is a second table, with 84 trees of the orders `4 ≤ r ≤ 8`.
-/

namespace PepRK
open Table RelData

namespace RelData
set_option maxRecDepth 100000

theorem bridge2_ok : stepsOk 2 [] bridge2 = true := by decide +kernel
theorem bridge3_ok : stepsOk 3 [] bridge3 = true := by decide +kernel
theorem bridge2_covers : coversOk 2 bridge2 = true := by decide +kernel
theorem bridge3_covers : coversOk 3 bridge3 = true := by decide +kernel

/-- The free tree of a row of order `r` has `r + 1` vertices: merging the roots of `x` and `y` gives
`|x| + |y| - 1` vertices. -/
theorem bridge_orders : allB (fun st => Nat.beq ((tree st.x).order + (tree st.y).order) (st.r + 2))
    (bridge2 ++ bridge3) = true := by decide +kernel

theorem bridge_lengths : bridge2.length = 85 ∧ bridge3.length = 84 := by decide +kernel

end RelData

variable {K : Type*} [Field K] [CharZero K] {s : ℕ} {A : Fin s → Fin s → K} {b : Fin s → K}

/-- **Free trees, classical order 2.**  A method of classical order 2 is energy-preserving of order `q ≤ 8` iff
`E(T) = 0` for the free trees `T` of the table `bridge2` with at most `q + 1` vertices. -/
theorem energyOrder_iff_freeTrees_2 (H : HasOrder A b 2) {q : ℕ} (hq : q ≤ 8) :
    HasEnergyOrder A b q ↔ ∀ st ∈ bridge2, st.r ≤ q → epair A b (tree st.x) (tree st.y) = 0 :=
  ⟨fun HE _ hst hr => epair_eq_zero_of_steps bridge2_ok (by norm_num) H hq HE hst hr,
    energyOrder_of_steps bridge2_ok bridge2_covers (by norm_num) (by norm_num) H hq⟩

/-- **Free trees, classical order 3.**  The same with the smaller table `bridge3`. -/
theorem energyOrder_iff_freeTrees_3 (H : HasOrder A b 3) {q : ℕ} (hq : q ≤ 8) :
    HasEnergyOrder A b q ↔ ∀ st ∈ bridge3, st.r ≤ q → epair A b (tree st.x) (tree st.y) = 0 :=
  ⟨fun HE _ hst hr => epair_eq_zero_of_steps bridge3_ok (by norm_num) H hq HE hst hr,
    energyOrder_of_steps bridge3_ok bridge3_covers (by norm_num) (by norm_num) H hq⟩

end PepRK

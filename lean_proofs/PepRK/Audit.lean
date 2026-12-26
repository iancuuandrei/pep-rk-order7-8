import PepRK.TableSync
import PepRK.RootedTrees
import PepRK.Theorems
import PepRK.Calibration
import PepRK.Krawczyk
import PepRK.Collapse8
import PepRK.Collapse8C2
import PepRK.Collapse8C3
import PepRK.Certs.PEP_8_4_7
import PepRK.Certs.PEP_8_4_7_maxstab
import PepRK.Certs.PEP_8_5_7
import PepRK.Certs.PEP_8_5_7_maxstab
import PepRK.Certs.PEP_9_4_7_maxstab
import PepRK.Certs.PEP_9_5_7
import PepRK.Certs.PEP_9_6_7
import PepRK.Certs.PEP_12_4_8
import PepRK.Certs.PEP_12_6_8_c3d1
import PepRK.BridgeCheck
import PepRK.Relation
import PepRK.Deformed
import PepRK.RelReduction
import PepRK.CollapseRel
import PepRK.CollapseRel11
import PepRK.RelArith
import PepRK.RelCert
import PepRK.Certs.PEP_6_2_7
import PepRK.Certs.PEP_7_2_7
import PepRK.Certs.PEP_8_2_8
import PepRK.Certs.PEP_8_3_7
import PepRK.Certs.PEP_10_4_8
import PepRK.Certs.PEP_10_4_8_algebra
import PepRK.Certs.PEP_10_5_8
import PepRK.Certs.PEP_10_5_8_algebra
import PepRK.Certs.PEP_11_4_8

/-!
# Axiom audit

Compiling this file fails if any declaration of the library depends on an axiom other than the three standard axioms
of Lean (`propext`, `Classical.choice`, `Quot.sound`).  In particular there is no `sorry` (axiom `sorryAx`) and no
`native_decide` (axiom `Lean.ofReduceBool` or one axiom per use).  The `#print axioms` commands below write the result
for the main theorems into the build log.
-/

open Lean Elab Command

run_cmd do
  let env ← getEnv
  let allowed := [``propext, ``Classical.choice, ``Quot.sound]
  let modules := env.header.moduleNames
  let names := env.constants.fold (init := #[]) fun acc n _ =>
    if (env.getModuleIdxFor? n).any fun i => (`PepRK).isPrefixOf modules[i.toNat]! then acc.push n else acc
  let mut used : NameSet := {}
  for n in names do
    for a in ← collectAxioms n do
      unless allowed.contains a do throwError "{n} depends on the axiom {a}"
      used := used.insert a
  let theorems := names.filter fun n => env.find? n |>.any (· matches .thmInfo _)
  logInfo m!"{names.size} declarations ({theorems.size} theorems) in {modules.countP fun m => (`PepRK).isPrefixOf m} \
    modules use only the axioms {used.toList}"

/-! ## 1. Rooted trees and the tables of the referee -/

#print axioms PepRK.RTree.key_eq_iff_iso
#print axioms PepRK.substitute_modified
#print axioms PepRK.eq_modified
#print axioms PepRK.Table.tables_complete
#print axioms PepRK.Table.tables_scalars
#print axioms PepRK.card_UTree
#print axioms PepRK.tables_annihilator_sound
#print axioms PepRK.tables_annihilator_exact
#print axioms PepRK.tables_rows_independent
#print axioms PepRK.finrank_EPspan
#print axioms PepRK.Table.tables_substitute_sound
#print axioms PepRK.Table.tables_modEq_sound
#print axioms PepRK.hasOrder_iff_table
#print axioms PepRK.hasEnergyOrder_iff_table

/-! ## 2. Published methods -/

#print axioms PepRK.rk_2_2
#print axioms PepRK.rk_4_4
#print axioms PepRK.dopri_6_5
#print axioms PepRK.ps_3_2_4
#print axioms PepRK.pep_2_2_3
#print axioms PepRK.pep_3_2_4
#print axioms PepRK.pep_4_2_5

/-! ## 3. Structure theorems -/

#print axioms PepRK.d1_d2_empty_explicit_rk
#print axioms PepRK.d1_d2_except_one_column_empty
#print axioms PepRK.c2_d1_implies_order4
#print axioms PepRK.symquad_c2_d1_dead_stage
#print axioms PepRK.symquad_c2_d1_reducible
#print axioms PepRK.symquad_last_weight_needed
#print axioms PepRK.quadrature_iff_bushy
#print axioms PepRK.bushy_implies_quadrature
#print axioms PepRK.energyOrder_implies_quadrature

/-! ## 4. Existence of exact methods -/

#print axioms PepRK.krawczyk
#print axioms PepRK.reduction_sound
#print axioms PepRK.KrawczykCert.existsUnique_zero
#print axioms PepRK.KrawczykCert.sound
#print axioms PepRK.Certs.PEP_8_4_7.exists_method
#print axioms PepRK.Certs.PEP_8_4_7_maxstab.exists_method
#print axioms PepRK.Certs.PEP_8_5_7.exists_method
#print axioms PepRK.Certs.PEP_8_5_7_maxstab.exists_method
#print axioms PepRK.Certs.PEP_9_4_7_maxstab.exists_method
#print axioms PepRK.Certs.PEP_9_5_7.exists_method
#print axioms PepRK.Certs.PEP_9_6_7.exists_method
#print axioms PepRK.Certs.PEP_12_4_8.exists_method
#print axioms PepRK.Certs.PEP_12_6_8_c3d1.exists_method

/-! ## 5. Free trees -/

#print axioms PepRK.epair_eq
#print axioms PepRK.epair_bilin
#print axioms PepRK.energyOrder_iff_freeTrees_2
#print axioms PepRK.energyOrder_iff_freeTrees_3

/-! ## 6. Relations between stage functions -/

#print axioms PepRK.IsExactRel.mul
#print axioms PepRK.IsRel.mul
#print axioms PepRK.energyOrder_iff_freeTrees
#print axioms PepRK.energyOrder_of_derivation
#print axioms PepRK.epair_of_converse
#print axioms PepRK.DeformedC2D1.exactRel
#print axioms PepRK.deformed_of_exactRel
#print axioms PepRK.DeformedC2D1.not_hasOrder_3
#print axioms PepRK.DeformedC2D1.energyOrder_6_iff
#print axioms PepRK.DeformedC2D1.energyOrder_7_iff
#print axioms PepRK.DeformedC2D1.energyOrder_8_iff
#print axioms PepRK.relReduction_sound
#print axioms PepRK.Collapse.col2_rel_4_8
#print axioms PepRK.Collapse.col2_rel_5_8
#print axioms PepRK.Collapse.col2_rel11_4_8

/-! ## 7. Existence of exact methods with dependent conditions -/

#print axioms PepRK.RelCert.existsUnique_zero
#print axioms PepRK.RelCert.sound
#print axioms PepRK.RelCert.sound_deformed
#print axioms PepRK.RelCert.sound_class
#print axioms PepRK.Certs.PEP_6_2_7.exists_method
#print axioms PepRK.Certs.PEP_7_2_7.exists_method
#print axioms PepRK.Certs.PEP_8_2_8.exists_method
#print axioms PepRK.Certs.PEP_8_3_7.exists_method
#print axioms PepRK.Certs.PEP_10_4_8.exists_method
#print axioms PepRK.Certs.PEP_10_4_8_algebra.exists_method
#print axioms PepRK.Certs.PEP_10_5_8.exists_method
#print axioms PepRK.Certs.PEP_10_5_8_algebra.exists_method
#print axioms PepRK.Certs.PEP_11_4_8.exists_method

/-! ## 8. The radius of every certificate is `2^(-124)` -/

example : PepRK.Certs.PEP_6_2_7.cert.radius = 2 ^ (-124 : ℤ) := by
  simp only [PepRK.KrawczykCert.radius, PepRK.Certs.PEP_6_2_7.cert]; norm_num
example : PepRK.Certs.PEP_7_2_7.cert.radius = 2 ^ (-124 : ℤ) := by
  simp only [PepRK.KrawczykCert.radius, PepRK.Certs.PEP_7_2_7.cert]; norm_num
example : PepRK.Certs.PEP_8_2_8.cert.radius = 2 ^ (-124 : ℤ) := by
  simp only [PepRK.KrawczykCert.radius, PepRK.Certs.PEP_8_2_8.cert]; norm_num
example : PepRK.Certs.PEP_8_3_7.cert.radius = 2 ^ (-124 : ℤ) := by
  simp only [PepRK.KrawczykCert.radius, PepRK.Certs.PEP_8_3_7.cert]; norm_num
example : PepRK.Certs.PEP_8_4_7.cert.radius = 2 ^ (-124 : ℤ) := by
  simp only [PepRK.KrawczykCert.radius, PepRK.Certs.PEP_8_4_7.cert]; norm_num
example : PepRK.Certs.PEP_8_4_7_maxstab.cert.radius = 2 ^ (-124 : ℤ) := by
  simp only [PepRK.KrawczykCert.radius, PepRK.Certs.PEP_8_4_7_maxstab.cert]; norm_num
example : PepRK.Certs.PEP_8_5_7.cert.radius = 2 ^ (-124 : ℤ) := by
  simp only [PepRK.KrawczykCert.radius, PepRK.Certs.PEP_8_5_7.cert]; norm_num
example : PepRK.Certs.PEP_8_5_7_maxstab.cert.radius = 2 ^ (-124 : ℤ) := by
  simp only [PepRK.KrawczykCert.radius, PepRK.Certs.PEP_8_5_7_maxstab.cert]; norm_num
example : PepRK.Certs.PEP_9_4_7_maxstab.cert.radius = 2 ^ (-124 : ℤ) := by
  simp only [PepRK.KrawczykCert.radius, PepRK.Certs.PEP_9_4_7_maxstab.cert]; norm_num
example : PepRK.Certs.PEP_9_5_7.cert.radius = 2 ^ (-124 : ℤ) := by
  simp only [PepRK.KrawczykCert.radius, PepRK.Certs.PEP_9_5_7.cert]; norm_num
example : PepRK.Certs.PEP_9_6_7.cert.radius = 2 ^ (-124 : ℤ) := by
  simp only [PepRK.KrawczykCert.radius, PepRK.Certs.PEP_9_6_7.cert]; norm_num
example : PepRK.Certs.PEP_10_4_8.cert.radius = 2 ^ (-124 : ℤ) := by
  simp only [PepRK.KrawczykCert.radius, PepRK.Certs.PEP_10_4_8.cert]; norm_num
example : PepRK.Certs.PEP_10_4_8_algebra.cert.radius = 2 ^ (-124 : ℤ) := by
  simp only [PepRK.KrawczykCert.radius, PepRK.Certs.PEP_10_4_8_algebra.cert]; norm_num
example : PepRK.Certs.PEP_10_5_8.cert.radius = 2 ^ (-124 : ℤ) := by
  simp only [PepRK.KrawczykCert.radius, PepRK.Certs.PEP_10_5_8.cert]; norm_num
example : PepRK.Certs.PEP_10_5_8_algebra.cert.radius = 2 ^ (-124 : ℤ) := by
  simp only [PepRK.KrawczykCert.radius, PepRK.Certs.PEP_10_5_8_algebra.cert]; norm_num
example : PepRK.Certs.PEP_11_4_8.cert.radius = 2 ^ (-124 : ℤ) := by
  simp only [PepRK.KrawczykCert.radius, PepRK.Certs.PEP_11_4_8.cert]; norm_num
example : PepRK.Certs.PEP_12_4_8.cert.radius = 2 ^ (-124 : ℤ) := by
  simp only [PepRK.KrawczykCert.radius, PepRK.Certs.PEP_12_4_8.cert]; norm_num
example : PepRK.Certs.PEP_12_6_8_c3d1.cert.radius = 2 ^ (-124 : ℤ) := by
  simp only [PepRK.KrawczykCert.radius, PepRK.Certs.PEP_12_6_8_c3d1.cert]; norm_num

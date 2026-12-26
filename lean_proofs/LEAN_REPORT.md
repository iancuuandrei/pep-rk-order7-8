# Lean 4 formalization of PEP Runge-Kutta methods

Lean 4.37.1 with Mathlib v4.37.1, project `lean_proofs/`. The statements in sections 1 and 2 are theorems checked by the
Lean kernel. Numerical observations are marked as such. Section 4 lists what is *not* covered.

`lake build` from scratch succeeds without errors or warnings (log: `BUILD_LOG.txt`). The library contains no `sorry`, no
`admit`, no `native_decide` and no added axiom. 18 methods are certified, for the pairs PEP(6,2,7), (7,2,7), (8,2,8), (8,3,7), (8,4,7),
(8,5,7), (9,4,7), (9,5,7), (9,6,7), (10,4,8), (10,5,8), (11,4,8), (12,4,8) and (12,6,8).

## 1. What is proved

### Definitions (`PepRK/Basic.lean`, `PepRK/RootedTrees.lean`)

| name | meaning |
|---|---|
| `Phi A b t` | elementary weight of the tree `t` |
| `HasOrder A b p` | `Phi A b t = 1/γ(t)` for all rooted trees with at most `p` vertices |
| `modified u` | coefficients of the modified vector field: the solution `v` of `substitute expFlow v = u` |
| `EPspan K r` | span of `e_τ + (-1)^m e_{τ*(ℓ)}`, `τ` with `r` vertices, `ℓ` a leaf at distance `m` from the root |
| `HasEnergyOrder A b q` | `v(•) = 1`, and for `2 ≤ r ≤ q` the order-`r` part of `v` lies in `EPspan K r` |

These are the definitions of the literature, not finite lists of equations. Trees are arbitrary finite trees.

### The referee's tables are correct (Theorem 1)

`PepRK/Table.lean` is generated from `referee/tables_order8.json`. `PepRK/TableSync.lean` reads the JSON file again during
the build and compares all entries. This comparison is a build-time test, not a theorem. The theorems are:

* `tables_annihilator_sound`: every annihilator row of orders up to 8 vanishes on every vector
  `e_τ + (-1)^m e_{τ*(ℓ)}`, over every field.
* `tables_annihilator_exact`: for orders 2 to 8 the rows characterise the energy-preserving subspace exactly.
* `tables_rows_independent`, `finrank_EPspan`: the rows are independent; `dim EPspan = 1, 0, 1, 1, 5, 9, 29, 68`.
* `tables_complete`, `card_UTree`: the table contains each rooted tree with at most 8 vertices exactly once
  (1, 1, 2, 4, 9, 20, 48, 115 trees).
* `tables_substitute_sound`, `tables_modEq_sound`: the monomials `mod_eq_terms` are those of the substitution law.
* **`hasOrder_iff_table`, `hasEnergyOrder_iff_table`**: for orders up to 8 the referee's finite list of conditions is
  *equivalent* to `HasOrder` and `HasEnergyOrder`.

### Published methods (`PepRK/Calibration.lean`)

A decision procedure for rational tableaux is proved correct (`Exact.hasOrder_iff_checkCl`,
`Exact.hasEnergyOrder_iff_checkPep`). With it the kernel verifies over ℚ, including failure at the next order:

| theorem | classical order exactly | energy-preserving order exactly |
|---|---|---|
| `rk_2_2` (midpoint) | 2 | 2 |
| `rk_4_4` | 4 | 4 |
| `dopri_6_5` | 5 | 5 |
| `ps_3_2_4` | 2 | 2 |
| `pep_2_2_3` | 2 | 3 |
| `pep_3_2_4` | 2 | 4 |
| `pep_4_2_5` | 2 | 5 |

### Structure theorems (`PepRK/Theorems.lean`), for every number of stages

* **A** `d1_d2_empty_explicit_rk`: no explicit method satisfies `D(1)`, `D(2)` and `Q(3)`. `d1_d2_q2_empty`: `Q(2)` is enough.
  `d1_d2_except_one_column_empty`: with `Q(3)` this remains true if `D(2)` is dropped in one column.
* **B** `c2_d1_implies_order4`: `C(2)`, `b₁ = 0`, `D(1)` and `Q(4)` imply classical order 4.
* **C** `symquad_c2_d1_dead_stage`: symmetric quadrature, `b₁ = 0` and `D(1)` give `b_{s-2} = 0` and
  `b_{s-1} a_{s-1,s-2} = 0`, and stage `s-2` does not influence any elementary weight.
  `symquad_c2_d1_reducible`: the method is equivalent to an explicit one with `s - 1` stages.
  *Deviation from the assignment:* the claim `a_{i,s-2} = 0` for all `i` needs `b_{s-1} ≠ 0`. Without it the claim is false;
  `symquad_last_weight_needed` is a counterexample with 6 stages.
* **D** `quadrature_iff_bushy`, `bushy_implies_quadrature`, `energyOrder_implies_quadrature`: a method of
  energy-preserving order `q` has a quadrature rule of order `q`, for every `q`.

### Fewer equations under simplifying assumptions (`PepRK/Reduction.lean`, `PepRK/Collapse*.lean`)

`reduction_sound`: if the kernel accepts `checkReduction flags p q basis`, then for every number of stages the simplifying
assumptions together with the equations in `basis` imply classical order `p` and energy-preserving order `q`.
Number of equations that suffice (theorems `Collapse.c2d1_p_q`, `Collapse.col2_p_q`, `Collapse.c3d1_p_q`):

| assumptions | (4,6) | (5,6) | (4,7) | (5,7) | (6,7) | (4,8) | (5,8) | (6,8) |
|---|---|---|---|---|---|---|---|---|
| none (all conditions) | 23 | 28 | 42 | 47 | 56 | 89 | 94 | 103 |
| `c2d1`: `C(2)`, `b₁ = 0`, `D(1)` | 9 | 10 | 18 | 19 | 20 | 38 | 39 | 40 |
| `col2`: the same and `aᵢ₁ = 0` for `i ≥ 3`, `b₂ = 0` | | | 13 | 14 | 15 | 27 | 28 | 29 |
| `c3d1`: the same and `C(3)` except in stage 1 | | | 10 | 10 | 10 | 21 | 21 | 21 |

It is not proved that these lists are minimal.

### Free trees (`PepRK/FreeTree.lean`, `PepRK/Poly.lean`, `PepRK/Bridge.lean`, `PepRK/BridgeCheck.lean`)

For a free tree `T`, `E(T) = ∑_v ± ∏ u(branches at v)`.

* `epair_eq`, `epair_bilin`: for the tree obtained from two rooted trees `x`, `y` by merging their roots, `E(T)` is the value
  `epair A b x y` of a bilinear form in the root products, stage values and adjoint stage values of `x` and `y`.
* **`energyOrder_iff_freeTrees_2`**: for a method of classical order 2 and `q ≤ 8`, `HasEnergyOrder A b q` holds iff `E(T) = 0`
  for the free trees of the table `bridge2` with at most `q + 1` vertices, one for each annihilator row (85 for `q = 8`).
* `energyOrder_iff_freeTrees_3`: the same for classical order 3, with 84 trees.

### Relations between stage functions (`PepRK/Relation.lean`)

Methods with few stages satisfy linear relations between their stage functions, and these make the order conditions dependent.
Let `X = ∑ λ_k τ_k` be a combination of rooted trees.

* `IsRel`: `∑ λ_k stage(τ_k) = 0` in every stage, and the same for the root products. `IsExactRel`: also for the adjoint stages.
* **`IsExactRel.mul`**: an exact relation can be multiplied by any tree: `∑ λ_k E(τ_k σ) = 0`.
  **`IsRel.mul`**: the product of two relations vanishes: `∑ ∑ λ_k μ_l E(τ_k σ_l) = 0`. Both follow from `epair_bilin`.
* `energyOrder_iff_freeTrees`: `energyOrder_iff_freeTrees_2` and `_3` in one statement for all `p ≥ 2`.
* **`energyOrder_of_derivation`**: if the kernel accepts `checkDerivation p q Rs pairs steps`, then relations of the form `Rs` and
  the equations `E(T) = 0` for the free trees in `pairs` imply energy-preserving order `q`. The other free trees are derived one
  after the other from products of the relations. `epair_of_converse` is the converse.
* `relReduction_sound` (`PepRK/RelReduction.lean`): the same together with the simplifying assumptions of `Reduction.lean`.
* `Collapse.col2_rel_4_8`, `col2_rel_5_8` (`PepRK/CollapseRel.lean`), `col2_rel11_4_8` (`PepRK/CollapseRel11.lean`): in the class
  `col2`, the two relations of the 10-stage methods leave 24 of 27 equations for (4,8) and 25 of 28 for (5,8); the one relation
  of the 11-stage methods leaves 26 of 27.

### The deformed pair of the methods with `p = 2` (`PepRK/Deformed.lean`), for every number of stages

`DeformedC2D1 A b c₂` stands for `c₂ ≠ 1`, `Ac = c(c - c₂)/(2(1 - c₂))` and `Aᵀb = b(c⋆ - c)/(1 - c₂)` with `c⋆ = 1 - c₂/2`.

* `DeformedC2D1.exactRel`: for a method of order 2 these conditions are the exact relation
  `[[•]] - [•,•]/(2(1 - c₂)) + c₂ [•]/(2(1 - c₂))`. `deformed_of_exactRel` is the converse, for a method with a stage where
  `c₂ ≠ 0` and `Ac = 0`.
* `DeformedC2D1.pendant_path`: a pendant path of length two can be removed from every free tree.
* **`DeformedC2D1.energyOrder_6_iff`, `energyOrder_7_iff`, `energyOrder_8_iff`**: for a method of order 2 with the deformed pair,
  energy-preserving order 6, 7, 8 is *equivalent* to 5, 9, 19 explicit equations `E(T) = 0`, instead of 19, 38, 85.
* `DeformedC2D1.not_hasOrder_3`: if `c₂ ≠ 0`, the classical order is exactly 2. `hasOrder_2`: order 2 follows from
  `∑ b_i = 1` if `c₂ ≠ 2`.

### Existence of exact methods (`PepRK/Contraction.lean`, `PepRK/Eval.lean`, `PepRK/Krawczyk.lean`, `PepRK/RelCert.lean`)

* `krawczyk`: a Krawczyk theorem in slope form, proved with the Banach fixed point theorem.
* `KrawczykCert.existsUnique_zero`: if the kernel accepts a certificate, the polynomial system has exactly one zero in the box.
* **`KrawczykCert.sound`**: if the kernel accepts a certificate, there is an explicit method with exact *real*
  coefficients within the stated radius of the numerical tableau, of classical order `p` and energy-preserving order
  `q`, and not of order `p + 1` or `q + 1` if the certificate says so.
* **`RelCert.sound`, `RelCert.sound_deformed`, `RelCert.sound_class`**: the same for certificates with relations. The relations
  are additional equations and their coefficients are additional unknowns; the dependent conditions are left out and follow from
  `checkDerivation` or `checkRelReduction`. So the augmented system is square and nonsingular although the order conditions
  themselves are dependent. One component of every exact relation is superfluous (`IsRel.exact_of_drop`) and is left out as well.

## 2. Certified methods (`PepRK/Certs/`)

Each file contains the theorem `PepRK.Certs.<name>.exists_method`. All radii are `2^-124 ≈ 4.7e-38` (checked by
Lean in `Audit.lean`); the radius refers to the centre stored in the certificate. The orders are proved. The last three columns are
numerical: the distance is the largest difference between the centre in the Lean file and the source, the rest is generator output.

Without relations (`gen_cert.py`):

| name | source in `results/raw/` | classical order | energy-preserving order | distance to the source | unknowns | contraction |
|---|---|---|---|---|---|---|
| `PEP_8_4_7` | `rust_pep/g1_8_4_7_c2d1_000001_hit.json` | exactly 4 | exactly 7 | 8.5e-29 | 32 | 1.4e-4 |
| `PEP_8_4_7_maxstab` | `homotopy/PEP_8_4_7_multistart_D1C2_manifold_opt_f4ecbc598f.json` | exactly 4 | exactly 7 | 1.4e-39 | 32 | 2.0e-4 |
| `PEP_8_5_7` | `cpp_pep/PEP_8_5_7_cpp_60ab672648.json` | exactly 5 | exactly 7 | 5.1e-31 | 33 | 1.5e-4 |
| `PEP_8_5_7_maxstab` | `homotopy/PEP_8_5_7_multistart_D1C2_manifold_opt_4a1ff9efff.json` | exactly 5 | exactly 7 | 2.6e-39 | 33 | 1.4e-4 |
| `PEP_9_4_7_maxstab` | `rust_pep/fine94_9_4_7_c2d1_000029_hit.json` | exactly 4 | exactly 7 | 2.3e-30 | 34 | 2.9e-4 |
| `PEP_9_5_7` | `rust_pep/g1_9_5_7_c2d1_000004_hit.json` | exactly 5 | exactly 7 | 3.7e-30 | 35 | 3.6e-4 |
| `PEP_9_6_7` | `algebra/PEP_9_6_7_C2D1_family_f4dd3c7f27.json` | exactly 6 | exactly 7 | 1.7e-39 | 36 | 8.6e-4 |
| `PEP_12_4_8` | `rust_pep/cont124_12_4_8_c2d1_000000_hit.json` | exactly 4 | at least 8 | 1.3e-27 | 48 | 3.7e-4 |
| `PEP_12_6_8_c3d1` | `rust_pep/g1_12_4_8_c3d1_000021_hit.json` | exactly 6 | at least 8 | 1.3e-28 | 52 | 5.5e-4 |

With relations (`gen_relcert.py`); the unknowns include the coefficients of the relations:

| name | source in `results/raw/` | classical order | energy-preserving order | distance to the source | unknowns | contraction |
|---|---|---|---|---|---|---|
| `PEP_6_2_7` | `homotopy/PEP_6_2_7_free_multistart_manifold_opt_4c491ff23e.json` | exactly 2 | exactly 7 | 1.3e-39 | 22 | 5.0e-4 |
| `PEP_7_2_7` | `homotopy/PEP_7_2_7_free_multistart_manifold_opt_1ed4de86bd.json` | exactly 2 | exactly 7 | 1.4e-39 | 24 | 5.4e-4 |
| `PEP_8_2_8` | `homotopy/PEP_8_2_8_lift_deflated_manifold_opt_a766a8d9e7.json` | exactly 2 | at least 8 | 1.6e-39 | 43 | 4.7e-4 |
| `PEP_8_3_7` | `homotopy/PEP_8_3_7_free_lift_deflated_manifold_opt_085892627b.json` | exactly 3 | exactly 7 | 1.7e-39 | 41 | 4.7e-4 |
| `PEP_10_4_8` | `homotopy/PEP_10_4_8_lift_deflated_manifold_opt_14894cd814.json`, *other gauge* | exactly 4 | at least 8 | see below | 61 | 6.5e-4 |
| `PEP_10_4_8_algebra` | `algebra/PEP_10_4_8_C2D1_kernel3_walk_from_rust_3d45d85805.json` | exactly 4 | at least 8 | 1.8e-39 | 61 | 4.2e-4 |
| `PEP_10_5_8` | `cpp_pep/PEP_10_5_8_cpp_fc40be4051.json`, *other gauge* | exactly 5 | at least 8 | see below | 62 | 3.1e-4 |
| `PEP_10_5_8_algebra` | `algebra/PEP_10_5_8_C2D1_kernel3_walk_from_rust_7e5b31ea81.json` | exactly 5 | at least 8 | 1.8e-39 | 62 | 5.6e-4 |
| `PEP_11_4_8` | `rust_pep/sweep114_11_4_8_c2d1_000014_hit.json` | exactly 4 | at least 8 | 6.9e-12 | 56 | 1.0e-3 |

* The theorems for `PEP_6_2_7`, `PEP_7_2_7` and `PEP_8_2_8` also state that the method satisfies `DeformedC2D1` with `c₂ ≠ 0`.
* "At least 8": nothing is said about order 9, because the tables end at order 8.
* **Other gauge.** The reduction for the 10-stage methods needs `aᵢ₁ = 0` for `i ≥ 3` (stages numbered from 0). The two sources
  do not satisfy this, so *their own coefficients are not certified*. `PEP_10_4_8` and `PEP_10_5_8` certify the members with `aᵢ₁ = 0`
  of the families of Theorem 10 in `solvers/algebra/THEORY_REPORT.md`, which according to that theorem have the same orders and the
  same stability polynomial. Theorem 10 is not formalized. Numerically `b` and the stability polynomial agree with the source up to
  1.2e-39 and 2.0e-39 for (10,4,8), and up to 5.6e-31 and 1.5e-34 for (10,5,8); entries of `A` differ by up to 0.64 and 0.35. The
  largest coefficient changes from 0.802 to 1.264 for (10,4,8) and stays 1.303 for (10,5,8). The two `_algebra` methods satisfy
  `aᵢ₁ = 0` from the start; there the listed tableau itself is certified.
* The source of `PEP_11_4_8` has a residual of 4.5e-27, but its order conditions have a double root, so only about 11 digits of its
  coefficients are correct. With the relation as an additional equation Newton's method converges quadratically.
* Stability intervals and coefficient sizes are properties of the numerical tableaux; Lean proves nothing about them.

`PEP_8_4_7` and `PEP_9_5_7` are two champions in `results/certified/`
(`PEP_8_4_7_astra_rust_4642cd03e9.json`, `PEP_9_5_7_astra_rust_a5be59c242.json`): their tableaux agree with the centres of the
certificates up to 8.5e-29 and 3.7e-30. `PEP_11_4_8` has the same source as `PEP_11_4_8_astra_rust_39fb1b5b45.json` there.

## 3. How to certify another champion

1. Take a JSON file with the keys `s`, `p`, `q`, `A`, `b`. Run in `lean_proofs/`:

   ```
   ..\.venv\Scripts\python.exe -B gen_cert.py ..\results\certified\NEW.json --name PEP_9_5_7_new --check
   ```

   The script recognises the simplifying assumptions, chooses the unknowns, refines the tableau with Newton's method and
   writes `PepRK/Certs/PEP_9_5_7_new.lean`. `--check` compiles this file. Nothing in the script is trusted: if a number were
   wrong, the kernel would reject `cert_check`.
2. Add `import PepRK.Certs.PEP_9_5_7_new` to `PepRK.lean` and to `PepRK/Audit.lean`, and
   `#print axioms PepRK.Certs.PEP_9_5_7_new.exists_method` to `PepRK/Audit.lean`.
3. Run `lake build`. The build fails if any declaration uses a non-standard axiom.

Supported: tableaux that satisfy `C(2)`, `b₁ = 0` and `D(1)`, for the pairs `(p, q)` in the table of section 1, if the
equations are independent at the tableau. Options:

* `--tol 1e-10` if the tableau has fewer than about 16 correct digits (the default tolerance is `1e-15`);
* `--p`, `--q` to certify other orders than those in the file;
* `--force` to replace an existing certificate of the same name.

In all other cases the script writes nothing, prints the reason and returns exit code 1.

If it reports that the equations are dependent, or for `p = 2` and `p = 3`, use the generator with relations:

```
..\.venv\Scripts\python.exe -B gen_relcert.py ..\results\raw\homotopy\NEW.json --name PEP_8_3_7_new --check
```

It covers `p = 2` with the deformed pair, (8,3,7), and `q = 8` with 10 stages (`p = 4, 5`) or 11 stages (`p = 4`) in the class
`C(2)`, `D(1)`, `b₁ = b₂ = 0`. For 10 stages with `aᵢ₁ ≠ 0` for some `i ≥ 3` add `--gauge`. The option `--tol` (default `1e-28`) is the
tolerance for recognising the relations; `PEP_11_4_8` needs `--tol 1e-12`.

## 4. What is not covered

* The coefficients of `14894cd814` (10,4,8) and `fc40be4051` (10,5,8) themselves, and Theorem 10 (change of gauge); see section 2.
* PEP(8,6,7): none of the 363 known methods satisfies `D(1)` or the deformed pair (332 satisfy `C(2)`), and there is no verified
  reduction without `D(1)` for classical order 6.
* PEP(11,4,8): the class `c3d1`, for example `rust_pep/cont116_11_4_8_c3d1_000056_hit.json`. The equations have rank 48 of 49, and the
  relation that explains this was not determined. The methods with the largest stability intervals
  (`homotopy/PEP_11_4_8_prune_DOP853_*`) do not satisfy `C(2)`, `b₁ = 0` and `D(1)`.
* No lower bounds: nothing is proved about the smallest possible number of stages.
* `HasEnergyOrder` is the algebraic condition used by the referee. That it characterises conservation of the Hamiltonian by the
  modified equation is a theorem of the literature (Faou, Hairer & Pham 2004; Chartier, Faou & Murua 2006) and is not
  formalized here.

## 5. Consequence for the feasibility matrix

`solvers/neon_diag/FEASIBILITY_MATRIX.md` lists `r_indep` equations in addition to the quadrature conditions. The theorems
`Collapse.*` show that fewer suffice. The comparison itself was done by hand and is not formalized: `C(2)` and `D(1)` imply `Q(2)`
and `Q(3)`, and `C(3)` also implies `Q(4)`; the remaining quadrature conditions are subtracted from the length of the Lean lists.

| ansatz | (4,7) matrix | (4,7) Lean | (4,8) matrix | (4,8) Lean | (5,8) matrix | (5,8) Lean |
|---|---|---|---|---|---|---|
| `C(2)+D(1)` | 14 | 18 − 5 = 13 | 33 | 38 − 6 = 32 | 34 | 39 − 6 = 33 |
| `C(2)_col2+D(1)` | 10 | 13 − 5 = 8 | 23 | 27 − 6 = 21 | 24 | 28 − 6 = 22 |
| `C(3)_strong+D(1)` | 8 | 10 − 4 = 6 | 18 | 21 − 5 = 16 | 18 | 21 − 5 = 16 |

So the "exact 23 × 23 square system" for PEP(10,4,8) contains two redundant equations, and its Jacobian is singular at every
solution. The matrix also observes that with `C(3)_strong` classical order 6 costs no more equations than order 4 or 5; this is
now proved (10 equations for `q = 7`, 21 for `q = 8`).

## 6. Verification

Build from scratch on 2026-12-26 (all modules of this project; Mathlib from its official cache):

* `Build completed successfully (6773 jobs)`, no errors, no warnings, 32 minutes with `LEAN_NUM_THREADS=2` on a busy computer.
* Axiom audit: 3873 declarations (2089 theorems) in 50 modules use only `propext`, `Classical.choice` and `Quot.sound`.
  `#print axioms` shows exactly these three for each of the 75 main theorems.
* `gen_cert.py` and `gen_relcert.py` reproduce the 18 files in `Certs/` byte for byte, with the options `--p 6` for
  `PEP_12_6_8_c3d1`, `--gauge` for `PEP_10_4_8` and `PEP_10_5_8`, and `--tol 1e-12` for `PEP_11_4_8`.
* The centres were read back from the 18 Lean files and compared with the source files (section 2).
* Test of the checker: with one unknown of `PEP_10_4_8` changed by `2^-108`, Lean rejects `cert_check`.
* The four files listed in `referee/LOCK.sha256` still have their locked hashes.

How the checks work:

* `PepRK/Audit.lean` runs `collectAxioms` on every declaration of the library during the build and fails if one of them uses an
  axiom other than `propext`, `Classical.choice`, `Quot.sound`. This excludes `sorry` (`sorryAx`) and `native_decide`
  (`Lean.ofReduceBool`). It also prints `#print axioms` for the main theorems.
* All large computations use `decide +kernel`: the proof term is evaluated by the Lean kernel, not by compiled code. The trusted
  base is the kernel, including its built-in arithmetic for natural numbers, and the statements themselves.
* To repeat: `lake build` in `lean_proofs/`. Some modules need up to 4.5 GB of memory; `LEAN_NUM_THREADS=2` limits the number that
  are compiled at the same time. To build only this project from scratch, first delete `.lake/build`. The first build on
  another computer needs `lake exe cache get` for Mathlib. All files stay in `lean_proofs/.lake` on `D:`, apart from the Lean
  toolchain that `elan` had already installed.

## 7. Files

| module | content |
|---|---|
| `Tree`, `Basic` | trees, cuts, substitution law, elementary weights, definitions, simplifying assumptions |
| `Table`, `TableSync`, `EPCert`, `TableCheck`, `ModEqCheck` | the referee's tables, certificates and kernel checks for them |
| `RootedTrees` | Theorem 1: the tables are correct |
| `Theorems` | Theorems A to D |
| `Calibration` | published methods over ℚ |
| `Normal`, `Reduction` | normal form of elementary weights and its soundness |
| `Collapse`, `Collapse8`, `Collapse8C2`, `Collapse8C3` | the 20 verified bases |
| `FreeTree`, `Poly`, `RelData`, `Bridge`, `BridgeCheck` | free trees |
| `Arith`, `Eval`, `Contraction`, `Krawczyk` | integer slope arithmetic, its soundness, Krawczyk theorem, certificates |
| `Relation` | relations between stage functions, derivation of dependent conditions |
| `Deformed` | the deformed pair `C(2)`, `D(1)` and its collapse |
| `RelReduction`, `CollapseRel`, `CollapseRel11` | relations together with simplifying assumptions; 10 and 11 stages |
| `RelArith`, `RelCert` | certificates with relations and their soundness |
| `Certs/*` | the 18 certified methods |
| `Audit` | axiom audit |

`gen_tables.py`, `gen_epcert.py` and `gen_relations.py` generate `Table.lean`, `EPCert.lean` and `RelData.lean`; `gen_cert.py`
and `gen_relcert.py` generate certificates. Their output is not trusted; the kernel verifies it.

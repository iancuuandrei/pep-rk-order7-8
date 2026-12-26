# Verification Architecture & Epistemic Claim Audit

Because numerical searches in high-order Runge–Kutta systems can produce deceptive residuals (`< 10⁻⁹`) with no true nearby solution (see the `c₂ → 0` two-derivative degeneration in [`MATHEMATICAL_THEORY.md`](MATHEMATICAL_THEORY.md#6-two-derivative-degeneration-at-c₂--0-near-miss-theorem)), this project enforces a **four-tier independent verification contract** and an explicit **claim audit** separating machine-checked theorems, interval proofs, numerical certifications, empirical observations, and open problems.

---

## 1. Four-Tier Independent Verification Architecture

### Tier 1 — SHA-256-Locked Independent Numerical Referee (`referee/`)
The certification oracle is immutable and protected by [`referee/LOCK.sha256`](../referee/LOCK.sha256):
- `referee/bseries_exact.py` — Exact rooted-tree generator (`1, 1, 2, 4, 9, 20, 48, 115` trees up to order 8), Celledoni et al. (2010) EP basis (`dim = 1, 0, 1, 1, 5, 9, 29, 68`), and substitution law.
- `referee/tables_order8.json` — Precomputed exact rational annihilator matrices and substitution tables (independently proved sound and complete in Lean 4: `hasOrder_iff_table`, `hasEnergyOrder_iff_table`).
- `referee/published_methods.py` — Calibration suite covering `RK(2,2)`, `RK(4,4)`, `DOPRI5(6,5)`, `PS(3,2,4)`, `PEP(2,2,3)`, `PEP(3,2,4)`, `PEP(4,2,5)`, `PEP(5,2,6)`, `PEP(6,3,6)`, `PEP(7,4,6)`, `PEP(7,5,6)`.
- `referee/oracle.py` — Full certification gate requiring:
  1. **80-decimal-digit `mpmath` residual `< 10⁻³⁰`** on all classical order-`p` and PEP order-`q` conditions;
  2. **Non-triviality check:** classical order `p+1` defect strictly nonzero (confirming exact classical order `p`);
  3. **Empirical 50-digit EOC tests** on 3 canonical Hamiltonian ODEs (exponential entropy, Hénon–Heiles, genuinely nonseparable 4D coupled oscillator) + 1D BBM soliton PDE (`N = 128` Fourier collocation).

Verify lock integrity at any time with:
```bash
python referee/oracle.py --verify-lock    # expected output: LOCK OK
```

### Tier 2 — Machine-Checked Lean 4.37.1 Formalization (`lean_proofs/`)
- **Build & Axiom Audit:** `lake build` from scratch completes cleanly (`6,773` jobs, `0` errors, `0` warnings; [`lean_proofs/BUILD_LOG.txt`](../lean_proofs/BUILD_LOG.txt)). [`lean_proofs/PepRK/Audit.lean`](../lean_proofs/PepRK/Audit.lean) runs `collectAxioms` over every declaration in the library and fails compilation if any declaration uses any axiom beyond `[propext, Classical.choice, Quot.sound]`:
  - **`3,873` declarations (`2,089` theorems) across `50` modules**;
  - **`0 sorry`**, **`0 admit`**, **`0 native_decide`** (all finite computations run inside the Lean kernel via `decide +kernel`).
- **What is proved in Lean 4:**
  1. Soundness and completeness of `referee/tables_order8.json` up to order 8 (`tables_complete`, `tables_annihilator_exact`, `finrank_EPspan`, `hasOrder_iff_table`, `hasEnergyOrder_iff_table`, plus build-time hash/content check in `TableSync.lean`);
  2. Exact rational order verification (and failure at `p+1`/`q+1`) for 7 published methods (`Calibration.lean`);
  3. General-`s` structure theorems A–D (`d1_d2_empty_explicit_rk`, `c2_d1_implies_order4`, `symquad_c2_d1_reducible`, `symquad_last_weight_needed`, `energyOrder_implies_quadrature`);
  4. 20 verified simplifying-assumption reductions (`Collapse*.lean`), the free-tree bridge (`energyOrder_iff_freeTrees_2`, `_3`, `epair_bilin`), stage-relation derivations (`IsExactRel.mul`, `IsRel.mul`, `energyOrder_of_derivation`), and the deformed `(C(2), D(1))` collapse (`DeformedC2D1.energyOrder_6_iff/_7_iff/_8_iff`, `not_hasOrder_3`);
  5. **18 Krawczyk real-existence certificates** (`PepRK/Certs/*.lean`, all verified to have exact box radius `2⁻¹²⁴ ≈ 4.7×10⁻³⁸` in `Audit.lean` §8) across **14 `(s, p, q)` classes**, proving existence of an exact real method with classical order **exactly `p`** and PEP order **exactly `7`** (for `q = 7`) or **at least `8`** (for `q = 8`; tables stop at 8).

### Tier 3 — 260-Bit Outward-Rounded Interval Krawczyk Prover (`paper/verify_intervals.py`)
- Independently verifies exact existence (via `mpmath.iv` outward-rounded interval arithmetic, 260-bit precision, forward-mode interval AD, box radius `10⁻⁴⁰`, max contraction factor `κ ≤ 1.4×10⁻¹⁹`) for all four `p = 2` classes: `PEP(6,2,7)`, `PEP(7,2,7)`, `PEP(8,2,8)` (with explicit `E(r*r) = π(r)²` deflation), and **`PEP(9,2,8)`** (which has no Lean certificate).
- Output stored in [`paper/data/intervals.json`](../paper/data/intervals.json).

### Tier 4 — Independent Julia `BSeries.jl` & `OrdinaryDiffEqExplicitRK.jl` Cross-Check (`julia_verify/`)
- Uses Ranocha & Ketcheson's own [`BSeries.jl`](https://github.com/ranocha/BSeries.jl) package in 256-bit `BigFloat` on [`results/PEP_Champions_OrdinaryDiffEq.jl`](../results/PEP_Champions_OrdinaryDiffEq.jl) loaded byte-for-byte as exported.
- **Result:** All **23/23 constructors** across all **18 families** pass with residual `≤ 5.6×10⁻³¹` up to order `q` and defect `≥ 2.6×10⁻⁹` at `q + 1`, verified by three independent methods (BSeries internal rank routine with `1e-25` tolerance, distance to BSeries' energy-preserving basis, and independent free-tree derivation).
- **Important nuance documented honestly:** `BSeries.jl`'s public `is_energy_preserving` returns `false` on floating-point / rounded tables because it tests exact `== 0` (even the published `PEP(4,2,5)` drops from `q = 5` in exact rationals to `q = 3` in `Float64`). The report and paper therefore state accurately: *"verified using the modified equations and energy-preserving basis computed by `BSeries.jl`, tolerance `10⁻²⁵`"*.
- **Empirical integration check in `OrdinaryDiffEqExplicitRK.jl`:** All 5 flagships and 22/23 constructors pass default-step convergence; `construct_PEP_7_2_7_clean` has a very small leading error term causing pre-asymptotic slopes at coarse steps (converging to `6.92 → 7` at finer steps; flagged in [`julia_verify/JULIA_CROSSCHECK_REPORT.md`](../julia_verify/JULIA_CROSSCHECK_REPORT.md)).

### Automated 76-Point Manuscript Audit (`paper/check_paper.py`)
Every number in the manuscript tables and text (`\val{...}`) is auto-generated from archived JSON/Lean files by [`paper/generate_tables_tex.py`](../paper/generate_tables_tex.py). [`paper/check_paper.py`](../paper/check_paper.py) checks:
- All 6 printed Appendix B tableaux parsed back directly from `.tex` (`residual < 3.5×10⁻²⁵`, and `< 1.6×10⁻¹⁷` when truncated to 17 digits for `Float64` copy-paste);
- Exact rational verification of the free-tree theorem (47 trees), `PEP(5,2,6)` (Example 4.6), `PEP(4,2,5)` family, and the 6-stage `symquad` counterexample;
- Every `\lean{...}` theorem name exists in `lean_proofs/PepRK/` and is audited with zero `sorry`/`native_decide`;
- Every `\ref`, `\eqref`, `\cite`, `\val`, vector PDF figure, BibTeX entry, overfull `\hbox < 6pt`, and `referee/LOCK.sha256`.

---

## 2. Epistemic Claim Audit Table

| Claim | Epistemic Status | Primary Evidence | Exact Scope / Caveat |
| :--- | :--- | :--- | :--- |
| Order-8 B-series & EP annihilator tables are sound and complete (`dim = 1,0,1,1,5,9,29,68`) | **Proved in Lean 4 kernel** | `PepRK/RootedTrees.lean`, `TableSync.lean` | Orders `1..8` |
| Structure theorems: no `D(1)+D(2)`, `C(2)+D(1)+Q(4) ⇒ p≥4`, `SymQuad` dead stage, quadrature `Q(q)` | **Proved in Lean 4 kernel** | `PepRK/Theorems.lean` | Arbitrary stage count `s`; `SymQuad` needs `bₛ ≠ 0` for `a_{i,s-1}=0` (`symquad_last_weight_needed`) |
| Deformed `(C(2), D(1))` collapse (`5/9/19` eqs for `q=6/7/8`) & exact classical order `p = 2` | **Proved in Lean 4 kernel** | `PepRK/Deformed.lean` | Arbitrary `s`, `c₂ ∉ {0, 1}` (`c₂ ≠ 0` for `p = 2`) |
| Existence of exact real `PEP(6,2,7)`, `(7,2,7)`, `(8,3,7)`, `(8,5,7)`, `(9,4,7)`, `(8,2,8)`, `(12,4,8)`, `(12,6,8)` matching Paper Table 3 | **Proved in Lean 4 kernel** | `PepRK/Certs/*.lean` (`radius = 2⁻¹²⁴`) | Listed Table 3 tableaux themselves (`dist ≤ 1.3×10⁻²⁷`, down to `1.3×10⁻³⁹`); `q = 8` proves `≥ 8` |
| Existence of exact real `PEP(8,4,7)`, `(9,5,7)`, `(9,6,7)`, `(10,4,8)`, `(10,5,8)`, `(11,4,8)` | **Proved in Lean 4 kernel** | `PepRK/Certs/*.lean` (`radius = 2⁻¹²⁴`) | Different tableau than Paper Table 3's `best_stability` pick (marked `(Lean)`); `PEP_10_4_8` & `PEP_10_5_8` certify the `aᵢ₂=0 (i≥4)` gauge while `*_algebra` certify their stored tableaux directly |
| Existence of exact real `PEP(9,2,8)` (plus independent re-proof of `(6,2,7)`, `(7,2,7)`, `(8,2,8)`) | **Proved via 260-bit interval Krawczyk** | `paper/verify_intervals.py`, `paper/data/intervals.json` | Relies on `mpmath.iv` outward rounding (not Lean kernel) |
| Exact rational `PEP(5,2,6)` exists | **Proved in exact `ℚ` arithmetic** | Paper Example 4.6, `paper/check_paper.py` | Large max coeff (`10.9`); theoretical example, not recommended for computation |
| `PEP(8,6,7)`, `PEP(11,5,8)`, `PEP(11,6,8)`, `PEP(11,7,8)` | **Numerically certified only** | `referee/oracle.py` (`80` digits, `< 2.7×10⁻³³`) + `BSeries.jl` (`256` bits) | No Krawczyk/Lean existence proof (`PEP(8,6,7)` violates `D(1)`) |
| `PEP(6,2,7)` beats `Verner 8(7)` & `DOP853` by `4×–11×` on energy error at equal work | **Scoped empirical benchmark** | `benchmarks/benchmark_results.json`, Paper §9 | Canonical systems tested (`nonsep_4d`, Hénon–Heiles, BBM); `p = 2` trajectory error is much larger; no advantage on non-canonical Lotka–Volterra |
| `294/296` near-misses for `(7,3,7)`, `(7,4,7)`, `(9,4,8)` are `c₂ → 0` two-derivative limits | **Theorem + empirical census** | Paper §6, `solvers/algebra/THEORY_REPORT.md` | Explains the `10⁻⁹` barrier; does **not** prove non-existence of `(7,3,7)`, `(7,4,7)`, or `(9,4,8)` |
| Lower bounds on minimal stage counts `s` (e.g., whether `(7,3,7)` or `(9,4,8)` exist) | **Open problem (NOT proved)** | Paper §8.4, §10 | Negative search (`40,000+` starts) is evidence only, not a proof |
| Stability intervals `I_stab/s` & coefficient magnitudes | **Numerical property (NOT in Lean)** | `paper/pep_data.py`, `benchmarks/` | Computed in 80-digit / `Float64` arithmetic; not formalized in Lean |
| Equivalence `HasEnergyOrder` (modified vector field) ⇔ `H(y₁) = H(y₀) + O(h^(q+1))` | **Literature theorem (NOT in Lean)** | Faou–Hairer–Pham (2004), Chartier–Faou–Murua (2006), Celledoni et al. (2010); Paper Theorem 2.4 | In Lean, `HasEnergyOrder` is defined algebraically on the modified vector field and bridged to `E(T) = 0` (`energyOrder_iff_freeTrees_2`) |

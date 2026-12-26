<div align="center">

# PEP-RK Order 7 & 8

**Explicit Pseudo-Energy-Preserving Runge–Kutta Methods of Energy Order Seven and Eight**

*18 certified `(s, p, q)` families (`residual ≤ 5.0×10⁻³³`, up to `10⁻⁷¹`) · 18 Lean 4.37.1 Krawczyk real-existence certificates (`3,873` declarations, `2,089` theorems, `0 sorry`) · 23/23 `OrdinaryDiffEq.jl` constructors verified in 256-bit `BSeries.jl`*

[![Paper PDF](https://img.shields.io/badge/Paper-Preprint%20PDF-B31B1B?logo=adobeacrobatreader&logoColor=white)](paper/pep_order7_8.pdf)
[![CI](https://github.com/iancuuandrei/pep-rk-order7-8/actions/workflows/ci.yml/badge.svg)](https://github.com/iancuuandrei/pep-rk-order7-8/actions/workflows/ci.yml)
[![Lean 4.37.1](https://img.shields.io/badge/Lean%204.37.1-0%20sorry%20%7C%2018%20certs-4B32C3)](lean_proofs/LEAN_REPORT.md)
[![Julia BSeries.jl](https://img.shields.io/badge/Julia-BSeries.jl%20256--bit-9558B2?logo=julia&logoColor=white)](julia_verify/JULIA_CROSSCHECK_REPORT.md)
[![Rust AVX-512](https://img.shields.io/badge/Rust-Rayon%20AVX--512-DEA584?logo=rust&logoColor=black)](solvers/rust_pep/README.md)
[![C++20 + quadmath](https://img.shields.io/badge/C%2B%2B20-OpenMP%20%2B%20__float128-00599C?logo=cplusplus&logoColor=white)](solvers/cpp_pep/README.md)
[![License: MIT](https://img.shields.io/badge/License-MIT-2ea44f)](LICENSE)

<p>
  <a href="#key-findings"><strong>Findings</strong></a> &nbsp;&middot;&nbsp;
  <a href="#theoretical-results"><strong>Theory</strong></a> &nbsp;&middot;&nbsp;
  <a href="paper/pep_order7_8.pdf"><strong>Paper (PDF)</strong></a> &nbsp;&middot;&nbsp;
  <a href="#certified-method-catalog-18-classes"><strong>Certified Catalog</strong></a> &nbsp;&middot;&nbsp;
  <a href="#equal-work-benchmarks--cfl-stability"><strong>Benchmarks</strong></a> &nbsp;&middot;&nbsp;
  <a href="#lean-4-formal-verification-audit"><strong>Lean 4 Audit</strong></a> &nbsp;&middot;&nbsp;
  <a href="#quickstart"><strong>Quickstart</strong></a>
</p>

</div>

---

## Key Findings

An explicit Runge–Kutta method cannot conserve the Hamiltonian energy `H` exactly for every canonical system `ẏ = J ∇H(y)`, but its energy conservation order `q` (`H(y₁) = H(y₀) + O(h^(q+1))`) can strictly exceed its classical order `p`. Barrios de León, Ketcheson & Ranocha (*ESAIM:M2AN*, 2025, `arXiv:2407.15365`) constructed explicit pseudo-energy-preserving methods `PEP(s, p, q)` up to `q = 6`. This repository extends both the theory and verified explicit constructions to **`q = 7`** and **`q = 8`**:

1. **First explicit `q = 7` and `q = 8` PEP methods saving 1 to 3 stages over classical RK7/RK8:** Classical order 7 and 8 require at least 9 and 11 stages respectively. We construct **`PEP(6,2,7)`** (6 stages, saving 3 stages), **`PEP(8,3,7)`**, **`PEP(8,4,7)`**, **`PEP(8,5,7)`**, **`PEP(8,6,7)`** (8 stages, saving 1 stage), **`PEP(8,2,8)`** (8 stages, saving 3 stages), and **`PEP(10,4,8)`**, **`PEP(10,5,8)`** (10 stages, saving 1 stage), alongside higher-stability members across **18 `(s, p, q)` classes** (80-digit residuals between `8.5×10⁻⁷¹` and `5.0×10⁻³³`).
2. **Machine-checked real-existence proofs in Lean 4.37.1 (`0 sorry`, `0 native_decide`):** Because residuals near `10⁻⁹` can occur without any nearby exact method (see Finding 4), numerical convergence alone is insufficient. We formally certify **18 explicit methods across 14 `(s, p, q)` classes** inside the Lean 4 kernel with integer slope-form Krawczyk boxes of radius `2⁻¹²⁴ ≈ 4.7×10⁻³⁸` — covering **every minimal-stage discovery except `PEP(8,6,7)`** (`PEP(9,2,8)` is additionally proved via 260-bit outward-rounded interval arithmetic).
3. **Practical performance trade-off (honest equal-work evaluation):** At matched RHS evaluations across a 4D nonseparable Hamiltonian system, Hénon–Heiles at critical energy `E = 1/6`, and the 1D BBM soliton PDE, **`PEP(6,2,7)`** achieves the **smallest energy error of all 21 tested methods** — beating `Verner 8(7)` (`13` stages) and `DOP853` (`12` stages) by **4× to 11×** — while carrying second-order (`p = 2`) trajectory phase error. Methods with `p ≥ 4` improve energy error by **7× to 1,500×** over published `q = 6` methods (`PEP(6,3,6)`, `PEP(7,4,6)`) and match classical RK7/RK8, with superior dispersive-wave CFL limits (`PEP(7,2,7)`, `PEP(11,4,8)`, `PEP(8,3,7)` beating `DOP853` and `Verner 8(7)`).
4. **Why searches for `PEP(7,3,7)`, `PEP(7,4,7)`, and `PEP(9,4,8)` stall at `10⁻⁹`:** Numerical solvers produce `296` near-misses with residuals down to `10⁻⁹` and small `|c₂|`. In rescaled variables `δᵢ = c₂ aᵢ₂`, `ε = c₂ b₂`, **294 of 296** converge at `c₂ = 0` to exact **two-derivative Runge–Kutta methods** using one evaluation of `f'(y₀)f(y₀)`. The infimum of the explicit RK residual is therefore `0` even where no explicit RK method exists.

![Work-precision comparison on 4D nonseparable Hamiltonian system](paper/figures/fig1_work_precision_nonsep4d.png)

---

## Theoretical Results

All 24 theorems, lemmas, propositions, and corollaries in [`paper/pep_order7_8.pdf`](paper/pep_order7_8.pdf) carry self-contained proofs; the core algebraic identities are independently formalized in Lean 4 ([`lean_proofs/PepRK/`](lean_proofs/PepRK/)):

1. **Direct free-tree characterization (Theorem 2.4, `energyOrder_iff_freeTrees_2`):** A consistent method has PEP order `q` if and only if `E(T) = 0` for every non-superfluous free tree `T` with `3 ≤ |T| ≤ q + 1` vertices (`38` equations for `q = 7`, `85` for `q = 8`, vs. `85` and `200` classical order conditions), without constructing the modified vector field. Stars yield mandatory quadrature `bᵀ c^(k-1) = 1/k` for `k = 1, ..., q` (Theorem 2.5, `energyOrder_implies_quadrature`).
2. **Bilinear root-merging identity (Theorem 3.1, `epair_bilin`):** Extending `φ`, `π`, and adjoint stage vectors `w` linearly to combinations `r, r'` of rooted trees,
   ```text
   E(r * r') = π(r) π(r') - w(r)ᵀ φ(r') - w(r')ᵀ φ(r)
   ```
   This single identity explains every simplifying-assumption collapse and obstruction:
   - `C(2)` alone or `D(1)` alone costs more parameters than equations removed, whereas `C(2) + D(1)` removes **21 of 40** equations for `q = 7` and yields a **+30** net gain for `PEP(10,4,8)`.
   - `D(1) + D(2)` is **provably impossible** for any consistent explicit RK method with `bᵀ c = 1/2` (Theorem 3.2, `d1_d2_empty_explicit_rk`).
   - Any explicit `C(2)` method of PEP order `q ≥ 6` with `c₂ ≠ 0` must have an **invisible stage `b₂ = 0`** (Corollary 3.4); for `s ≤ q` with distinct nodes, `C(2)` automatically forces `D(1)` (Theorem 3.5) and classical order `p ≥ 4` (Theorem 3.6, `c2_d1_implies_order4`).
   - Symmetric quadrature `(c_{s+1-i} = 1 - cᵢ, b_{s+1-i} = bᵢ)` with `b₂ = 0` and `D(1)` creates a dead stage (`b_{s-1} = 0`, `bₛ a_{s,s-1} = 0`; Theorem 3.7, `symquad_c2_d1_reducible`, plus 6-stage counterexample `symquad_last_weight_needed` when `bₛ = 0`).
   - Nonnegative weights with `C(2) + D(1)` at `q ≥ 7` force a second invisible stage (`Σ bᵢ aᵢ₂² = 0`; Theorem 3.8).
3. **One-parameter deformed `(C(2), D(1))` pair for `p = 2` (Section 4, `DeformedC2D1.*`):** Replacing `x²/2` by the unique quadratic `P(x) = x(x - c₂)/(2(1 - c₂))` vanishing at `0` and `c₂` with `P(1) = 1/2` gives
   ```text
   A c  = c ⊙ (c - c₂·1) / (2(1 - c₂))
   Aᵀ b = b ⊙ (cₛ·1 - c) / (1 - c₂),    cₛ = 1 - c₂/2   (c₂ ∉ {0, 1})
   ```
   It holds at **all** stages (no invisible stages required), forces classical order **exactly 2** (`DeformedC2D1.not_hasOrder_3`), unifies the published `p = 2` methods `PEP(2,2,3)`–`PEP(5,2,6)` (yielding an exact rational `PEP(5,2,6)` in Example 4.6), and collapses the order conditions from `19 / 38 / 85` down to **`5 / 9 / 19`** equations for `q = 6 / 7 / 8` (`DeformedC2D1.energyOrder_6_iff`, `_7_iff`, `_8_iff`).
4. **Two-derivative degeneration at `c₂ → 0` (Theorem 6.1 & Corollary 6.2):** Holding `δᵢ = c₂ aᵢ₂`, `a'ᵢ₁ = aᵢ₁ + aᵢ₂`, `ε = c₂ b₂`, `b'₁ = b₁ + b₂` fixed makes every elementary weight polynomial in `c₂`, converging at `c₂ = 0` to a two-derivative RK method with residual `O(c₂)` and coefficients `O(1/c₂)`.
5. **Imaginary-axis stability sign criterion (Theorem 7.1):** For PEP order `q` and `m = ⌈(q+1)/2⌉`, `|R(iy)|² = 1 + d·y^(2m) + O(y^(2m+2))`; `d < 0` guarantees `I_stab > 0`, while `d > 0` forces `I_stab = 0`.

![Dispersive wave CFL limits and stability vs coefficient magnitude](paper/figures/fig3_cfl_and_cleanliness.png)

---

## Certified Method Catalog (18 Classes)

Selected representative methods from [`results/PEP_CHAMPIONS_CATALOG.json`](results/PEP_CHAMPIONS_CATALOG.json) (all 80-digit residuals verified by the SHA-256-locked referee [`referee/oracle.py`](referee/oracle.py) and independently checked in 256-bit `BigFloat` against `BSeries.jl`). `Lean` = listed tableau itself certified in Lean 4; `(Lean)` = another tableau of the same `(s, p, q)` class certified in Lean 4; `interval` = certified via 260-bit outward-rounded interval Krawczyk (Theorem 8.2); `—` = numerical certification only.

| `(s, p, q)` | Structure | `I_stab / s` | `max(\|aᵢⱼ\|, \|bᵢ\|)` | Leading `d` | 80-digit Residual | Certified |
| :---: | :--- | :---: | :---: | :---: | :---: | :---: |
| **`(6, 2, 7)`** | Deformed `C(2), D(1)` | `0.353` | `0.517` | `-6.4×10⁻¹⁰` | `3.9×10⁻⁶⁵` | **Lean** (+ interval) |
| **`(7, 2, 7)`** | Deformed `C(2), D(1)` | `0.703` | `0.983` | `-2.6×10⁻¹⁰` | `1.4×10⁻⁶⁶` | **Lean** (+ interval) |
| **`(8, 3, 7)`** | One order-4 relation | **`0.792`** | `1.02` | `-1.4×10⁻⁵` | `1.3×10⁻⁶⁷` | **Lean** |
| **`(8, 4, 7)`** | One order-4 relation | `0.548` | `1.22` | `-4.0×10⁻⁶` | `4.1×10⁻³⁵` | **(Lean)** |
| `(9, 4, 7)` | `C(2), D(1); b₂ = 0` | `0.685` | `0.760` | `-7.3×10⁻⁶` | `2.4×10⁻³³` | **Lean** |
| **`(8, 5, 7)`** | `C(2), D(1); b₂ = 0` | `0.461` | `1.01` | `-4.1×10⁻⁹` | `2.8×10⁻⁷⁰` | **Lean** |
| `(9, 5, 7)` | `C(2), D(1); b₂ = 0` | `0.520` | `1.39` | `-3.3×10⁻⁵` | `3.3×10⁻³³` | **(Lean)** |
| `(8, 6, 7)` | `C(2)`; tied last stage | `0.298` | `2.30` | `-5.4×10⁻⁴` | `1.3×10⁻⁶⁹` | — |
| **`(8, 2, 8)`** | Deformed `C(2), D(1)` | `0.493` | `2.12` | `-5.3×10⁻⁶` | `6.3×10⁻⁶⁸` | **Lean** (+ interval) |
| `(9, 2, 8)` | Deformed `C(2), D(1)` | `0.601` | `1.18` | `-3.8×10⁻⁶` | `2.7×10⁻⁶⁷` | **interval** |
| **`(10, 4, 8)`** | `C(2), D(1); b₂ = b₃ = 0` | `0.482` | `3.87` | `-3.5×10⁻⁷` | `1.8×10⁻⁶⁶` | **(Lean)** |
| `(11, 4, 8)` | `C(2), D(1); b₂ = b₃ = 0` | `0.757` | `3.92` | `-3.6×10⁻⁷` | `3.0×10⁻⁶⁸` | **(Lean)** |
| `(12, 4, 8)` | `C(2), D(1); b₂ = b₃ = 0` | `0.360` | **`0.430`** | `-4.0×10⁻⁷` | `2.5×10⁻³³` | **Lean** |
| **`(10, 5, 8)`** | `C(2), D(1); b₂ = b₃ = 0` | `0.342` | `1.30` | `-2.9×10⁻⁵` | `1.0×10⁻³⁴` | **(Lean)** |
| `(11, 5, 8)` | `C(2), D(1); b₂ = b₃ = 0` | `0.562` | `0.803` | `-8.1×10⁻⁷` | `8.5×10⁻⁷¹` | — |
| `(11, 6, 8)` | `C(2), D(1); b₂ = b₃ = 0` | `0.000` | `1.06` | `+2.0×10⁻⁷` | `2.7×10⁻³³` | — |
| `(12, 6, 8)` | `C(2), D(1); b₂ = b₃ = 0` | `0.334` | `0.473` | `-2.2×10⁻⁶` | `5.0×10⁻³³` | **Lean** |
| `(11, 7, 8)` | `C(2), D(1); b₂ = b₃ = 0` | `0.249` | `1.41` | `-9.6×10⁻⁵` | `1.6×10⁻⁶⁰` | — |

All 47 certified high-precision JSON tableaux are stored in [`results/certified/`](results/certified/), all 23 ready-to-use `Float64` + `BigFloat` Julia constructors are exported in [`results/PEP_Champions_OrdinaryDiffEq.jl`](results/PEP_Champions_OrdinaryDiffEq.jl), and the complete raw dataset of `11,625` discovery files (`16,776+` distinct solutions) is archived as [`pep-rk-raw-candidates-v1.0.0.tar.gz`](https://github.com/iancuuandrei/pep-rk-order7-8/releases/tag/v1.0.0) in GitHub Release `v1.0.0`.

---

## Equal-Work Benchmarks & CFL Stability

All comparisons fix total RHS evaluations (`h = s·h₀`) against 6 classical methods (`RK(4,4)`, `Butcher 7`, `Verner 7(6)`, `Cooper–Verner 8`, `DOP853`, `Verner 8(7)`) and published `q = 6` methods (`PEP(6,3,6)`, `PEP(7,4,6)`). Exact data in [`benchmarks/benchmark_results.json`](benchmarks/benchmark_results.json) and [`paper/tables/errors.tex`](paper/tables/errors.tex):

| Method | Nonsep 4D Energy (`6400` evals) ↓ | Nonsep 4D Solution (`6400`) ↓ | Hénon–Heiles Energy (`4800`) ↓ | BBM 1D PDE Energy (`960`) ↓ | Lotka–Volterra Invariant (`10k`, non-canonical) ↓ | Wave CFL `h_max / s` ↑ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `RK(4,4)` | `7.2×10⁻⁸` | `1.0×10⁻⁵` | `1.6×10⁻⁴` | `3.2×10⁻⁷` | `1.5×10⁻⁶` | `0.311` |
| `Verner 7(6)` (`10s`) | `1.0×10⁻¹¹` | `9.5×10⁻¹¹` | `1.0×10⁻⁷` | `2.1×10⁻¹⁰` | `2.9×10⁻⁸` | `0.177` |
| `DOP853` (`12s`) | `8.9×10⁻¹³` | `3.1×10⁻¹¹` | `2.4×10⁻⁷` | `1.6×10⁻¹¹` | **`9.8×10⁻¹⁰`** | `0.205` |
| `Verner 8(7)` (`13s`) | `4.9×10⁻¹³` | **`7.8×10⁻¹²`** | `2.0×10⁻⁸` | `2.0×10⁻¹²` | `1.8×10⁻⁹` | `0.162` |
| `PEP(6,3,6)` (BKR 2025) | `2.6×10⁻¹⁰` | `5.4×10⁻⁵` | `9.8×10⁻⁶` | `3.6×10⁻⁹` | `2.1×10⁻⁵` | `0.210` |
| `PEP(7,4,6)` (BKR 2025) | `1.0×10⁻⁹` | `2.0×10⁻⁵` | `2.2×10⁻⁵` | `7.8×10⁻⁹` | `2.9×10⁻⁶` | `0.232` |
| **`PEP(6,2,7)`** | **`4.7×10⁻¹⁴`** | `6.2×10⁻³` | **`2.7×10⁻⁹`** | **`4.8×10⁻¹³`** | `1.2×10⁻⁴` | `0.262` |
| **`PEP(7,2,7)`** | `1.0×10⁻¹³` | `4.7×10⁻³` | `1.0×10⁻⁸` | `1.7×10⁻¹²` | `9.2×10⁻⁵` | **`0.288`** |
| **`PEP(8,3,7)`** | `4.9×10⁻¹¹` | `1.6×10⁻⁵` | `4.5×10⁻⁷` | `2.5×10⁻¹⁰` | `2.2×10⁻⁶` | `0.270` |
| **`PEP(8,4,7)`** | `3.9×10⁻¹¹` | `6.0×10⁻⁶` | `1.1×10⁻⁶` | `4.0×10⁻¹⁰` | `6.1×10⁻⁷` | `0.244` |
| **`PEP(8,2,8)`** | `7.8×10⁻¹³` | `1.6×10⁻²` | `9.5×10⁻⁸` | `1.2×10⁻¹¹` | `3.2×10⁻⁴` | `0.200` |
| **`PEP(10,4,8)`** | `6.7×10⁻¹³` | `4.9×10⁻⁶` | `3.4×10⁻⁷` | `2.3×10⁻¹¹` | `3.7×10⁻⁷` | `0.211` |
| **`PEP(10,5,8)`** | `5.6×10⁻¹³` | `1.8×10⁻⁷` | `3.0×10⁻⁶` | `3.5×10⁻¹⁰` | `5.9×10⁻⁷` | `0.146` |
| **`PEP(11,4,8)`** | `4.6×10⁻¹³` | `2.8×10⁻⁶` | `9.5×10⁻⁸` | `1.2×10⁻¹¹` | `2.2×10⁻⁷` | `0.283` |

![Work-precision on Hénon–Heiles and 1D BBM soliton PDE](paper/figures/fig2_work_precision_hh_bbm.png)

![Long-time energy error growth on 4D nonseparable system and Hénon–Heiles](paper/figures/fig4_long_time_drift.png)

---

## Lean 4 Formal Verification Audit

The formal library in [`lean_proofs/`](lean_proofs/) builds cleanly from scratch under **Lean 4.37.1 / Mathlib v4.37.1** (`6,773` Lake jobs, `0` errors, `0` warnings; full transcript in [`lean_proofs/BUILD_LOG.txt`](lean_proofs/BUILD_LOG.txt)):

- **Zero trusted shortcuts:** [`PepRK/Audit.lean`](lean_proofs/PepRK/Audit.lean) runs `collectAxioms` across all **`3,873` declarations (`2,089` theorems) in `50` modules** and fails the build if any declaration depends on anything outside `[propext, Classical.choice, Quot.sound]`. No `sorry`, no `admit`, no `native_decide`; all finite kernel checks use `decide +kernel`.
- **18 Krawczyk real-existence certificates** ([`lean_proofs/PepRK/Certs/`](lean_proofs/PepRK/Certs/)), every box verified to have exact radius `2⁻¹²⁴ ≈ 4.7×10⁻³⁸` (`Audit.lean` §8):
  - **9 direct `C(2), D(1)` certificates (`KrawczykCert.sound`):** `PEP_8_4_7`, `PEP_8_4_7_maxstab`, `PEP_8_5_7`, `PEP_8_5_7_maxstab`, `PEP_9_4_7_maxstab`, `PEP_9_5_7`, `PEP_9_6_7`, `PEP_12_4_8`, `PEP_12_6_8_c3d1`.
  - **9 stage-relation certificates (`RelCert.sound`, `sound_deformed`, `sound_class`):** `PEP_6_2_7`, `PEP_7_2_7`, `PEP_8_2_8`, `PEP_8_3_7`, `PEP_10_4_8`, `PEP_10_4_8_algebra`, `PEP_10_5_8`, `PEP_10_5_8_algebra`, `PEP_11_4_8`.
- **Transparent scope limits** (detailed in [`lean_proofs/LEAN_REPORT.md`](lean_proofs/LEAN_REPORT.md) §4 and Paper §8.4):
  - `PEP_10_4_8` and `PEP_10_5_8` certify transformed tableaux in the `aᵢ₂ = 0` (`i ≥ 4`) gauge (that gauge transformation is not formalized in Lean); `PEP_10_4_8_algebra` and `PEP_10_5_8_algebra` certify their stored tableaux directly without transformation.
  - Stability boundaries (`I_stab/s`), coefficient magnitudes, lower bounds on `s`, and the equivalence between `HasEnergyOrder` (modified vector field) and `H(y₁) - H(y₀) = O(h^(q+1))` (a literature theorem on B-series) are not formalized in Lean.

---

## Quickstart

### 1. Run Referee Lock & All 71 Python/Math/Audit Checks
```bash
python -m venv .venv
source .venv/bin/activate          # Windows: .venv\Scripts\activate
pip install -r requirements.txt

# Verify SHA-256 lock of the independent referee
python referee/oracle.py --verify-lock

# Run full manuscript consistency, exact-rational, Lean-name, and tableau audit
cd paper && python check_paper.py --no-tex
```
*(Remove `--no-tex` if `tectonic`, `latexmk`, or `pdflatex` is installed to also recompile `paper/pep_order7_8.pdf` and verify 76/76 checks.)*

### 2. Use the Certified Methods in Julia (`OrdinaryDiffEq.jl`)
```julia
using DiffEqBase, OrdinaryDiffEqExplicitRK
include("results/PEP_Champions_OrdinaryDiffEq.jl")

# All 23 constructors support both Float64 and arbitrary-precision BigFloat
tab = construct_PEP_6_2_7(Float64)      # or construct_PEP_8_4_7(BigFloat), construct_PEP_10_4_8(Float64)
sol = solve(prob, ExplicitRK(tableau = tab), dt = h, adaptive = false)
```

### 3. Re-run the Independent 256-Bit `BSeries.jl` Verification
```bash
julia --project=julia_verify -e 'using Pkg; Pkg.instantiate()'
julia --startup-file=no --project=julia_verify julia_verify/run_crosscheck.jl
```

### 4. Rebuild & Audit the Lean 4 Formalization from Scratch (Lean 4.37.1)
```bash
cd lean_proofs
lake exe cache get
LEAN_NUM_THREADS=2 lake build
```

### 5. Run the Rust AVX-512 / Double-Double Solver Unit Tests
```bash
cd solvers/rust_pep
cargo test
```

---

## Paper & Documentation

- **[`paper/pep_order7_8.pdf`](paper/pep_order7_8.pdf)** — Complete 33-page manuscript (*Explicit pseudo-energy-preserving Runge–Kutta methods of energy order seven and eight*), with LaTeX source ([`paper/pep_order7_8.tex`](paper/pep_order7_8.tex)), BibTeX ([`paper/references.bib`](paper/references.bib)), 260-bit interval prover ([`paper/verify_intervals.py`](paper/verify_intervals.py)), and 76-point verifier ([`paper/check_paper.py`](paper/check_paper.py)).
- **[`docs/MATHEMATICAL_THEORY.md`](docs/MATHEMATICAL_THEORY.md)** — Self-contained reference guide to the free-tree characterization, bilinear root-merging theorem, deformed `(C(2), D(1))` collapse, rank-deficient `E(r*r) = π(r)²` deflation, `c₂ → 0` two-derivative near-miss theorem, and imaginary-axis stability criterion.
- **[`docs/VERIFICATION_AND_CLAIM_AUDIT.md`](docs/VERIFICATION_AND_CLAIM_AUDIT.md)** — Four-tier verification contract (SHA-256 referee, Lean 4 kernel audit, 260-bit intervals, `BSeries.jl`) and epistemic claim audit table separating proved theorems, numerical certifications, scoped benchmarks, and open problems.
- **[`docs/SOLVER_ARCHITECTURE.md`](docs/SOLVER_ARCHITECTURE.md)** — Technical architecture of all six discovery engines (`rust_pep`, `cpp_pep`, `cuda_pep`, `homotopy`, `neon_diag`, `algebra`), the 256-bit SVD double-root polisher, and proven dead ends.
- **[`docs/REPRODUCIBILITY_GUIDE.md`](docs/REPRODUCIBILITY_GUIDE.md)** — End-to-end reproduction handbook (Python, Julia `OrdinaryDiffEq.jl` / `BSeries.jl`, Lean 4.37.1, Rust, C++20, and Release `v1.0.0` raw archive) plus practical method-selection guide.
- **[`lean_proofs/LEAN_REPORT.md`](lean_proofs/LEAN_REPORT.md)** — Complete catalog of all 50 Lean modules, 18 Krawczyk certificates, axiom audit (`BUILD_LOG.txt`), and exact scope boundaries.
- **[`julia_verify/JULIA_CROSSCHECK_REPORT.md`](julia_verify/JULIA_CROSSCHECK_REPORT.md)** — Independent 256-bit `BSeries.jl` + `OrdinaryDiffEqExplicitRK.jl` verification of all 23 exported constructors and 11 published calibration methods.
- **[`solvers/algebra/THEORY_REPORT.md`](solvers/algebra/THEORY_REPORT.md)**, **[`solvers/neon_diag/FEASIBILITY_MATRIX.md`](solvers/neon_diag/FEASIBILITY_MATRIX.md)**, **[`solvers/homotopy/REPORT.md`](solvers/homotopy/REPORT.md)**, **[`solvers/rust_pep/report/REPORT.md`](solvers/rust_pep/report/REPORT.md)**, **[`solvers/cpp_pep/README.md`](solvers/cpp_pep/README.md)** — Full per-engine discovery and mathematical reports.
- **[`referee/LOCK.sha256`](referee/LOCK.sha256)** — Cryptographic SHA-256 lock of the read-only certification oracle (`referee/oracle.py`, `bseries_exact.py`, `published_methods.py`, `tables_order8.json`).

---

## Citation

```bibtex
@misc{iancu2026pep_order7_8,
  author = {Iancu, Andrei},
  title  = {Explicit pseudo-energy-preserving {Runge--Kutta} methods of energy order seven and eight},
  year   = {2026},
  note   = {Manuscript, Lean~4 formalization, and certified tableaux at \url{https://github.com/iancuuandrei/pep-rk-order7-8}}
}
```

## Disclosure of AI Generation

This repository, the custom solvers (Rust, C++20, CUDA/PyTorch), the algebraic derivations, the Lean 4 formalization, the independent Julia cross-checks, and the manuscript itself were produced **almost entirely by autonomous AI agents** (**Claude Opus 5.6**, **Gemini 4 Neon**, and **GPT-6.3-Astra**) orchestrated and constrained by the repository owner (Andrei Iancu). Rather than trusting AI-generated prose or calculations, the workflow requires every core result to be backed by machine-checked verification: 18 exact real-existence certificates checked directly by the Lean 4 kernel (`0 sorry`, `0 native_decide`, standard axioms only), a SHA-256-locked 80-digit independent referee, 260-bit outward-rounded interval proofs, and an independent 256-bit `BSeries.jl` cross-check of all 23 exported Julia constructors. Independent expert review of the mathematical framing, definitions, and formalization statements is warmly welcomed.

## License

MIT License — see [`LICENSE`](LICENSE).

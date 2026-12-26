# Solver Architecture & Multi-Engine Discovery Pipeline

Discovering explicit `PEP(s, p, q)` methods at `q = 7, 8` requires solving severely nonlinear polynomial systems (up to `103` equations in `36–78` unknowns), often with rank-deficient Jacobians at roots and deceptive `c₂ → 0` near-miss basins. This repository preserves all six specialized discovery engines alongside the 256-bit SVD polisher and consolidation pipeline.

---

## 1. Pipeline Overview

```text
  [Finite-Field Syzygy Mapper (neon_diag)]   [Algebraic Theory & Reductions (algebra)]
                     \                                     /
                      v                                   v
      +-------------------------------------------------------------------+
      |                    Parallel Discovery Engines                     |
      |  1. Rust/Rayon AVX-512 + double-double (solvers/rust_pep/)        |
      |  2. C++20/OpenMP/__float128 VarPro     (solvers/cpp_pep/)         |
      |  3. PyTorch CUDA FP64 batched LM       (solvers/cuda_pep/)        |
      |  4. Homotopy pruning & order-lifting   (solvers/homotopy/)        |
      +-------------------------------------------------------------------+
                                       |
                                       v
      [256-bit mpmath SVD Double-Root Polisher (arena/polisher.py)]
                                       |
                                       v
      [SHA-256-Locked 80-Digit + Empirical ODE/BBM Referee (referee/oracle.py)]
                                       |
             +-------------------------+-------------------------+
             v                         v                         v
   [Lean 4 Krawczyk Certs]   [260-bit Interval Certs]   [Julia BSeries.jl]
    (lean_proofs/PepRK/)     (paper/verify_intervals)    (julia_verify/)
```

---

## 2. Engine-by-Engine Summary

| Engine | Directory | Language / Precision | Primary Role & Achievements | Report |
| :--- | :--- | :--- | :--- | :--- |
| **Finite-Field Syzygy Mapper** | [`solvers/neon_diag/`](../solvers/neon_diag/) | Python (`𝔽_100000007`, `𝔽_100000039` + `f64` SVD) | Certified exact generic Jacobian ranks across all `126` `(s, p, q)` triples and structured Butcher manifolds; proved `2N`/`3S*` have zero syzygies, `D(1)+D(2)` is empty, and `C(2)_col2+D(1)` collapses `q = 8`. | [`FEASIBILITY_MATRIX.md`](../solvers/neon_diag/FEASIBILITY_MATRIX.md) |
| **Algebraic Theory Toolkit** | [`solvers/algebra/`](../solvers/algebra/) | Python (`mpmath`) + C++20 (`-lquadmath`) | Discovered the deformed `(C(2), D(1))` pair for `p = 2`, free-tree root-merging formula, Theorem 10 gauge invariance for 10-stage `q = 8`, exact rational `PEP(5,2,6)`, and proved the `c₂ → 0` two-derivative limit (`294/296` near-misses). | [`THEORY_REPORT.md`](../solvers/algebra/THEORY_REPORT.md) |
| **Rust AVX-512 + Double-Double** | [`solvers/rust_pep/`](../solvers/rust_pep/) | Rust 2024 + Rayon (`f64` + double-double) | `23.1M` binary64 evaluations (`32,660` evals/s across 16 cores), 8,019 starts across 66 target/mode pairs; first referee-certified discoveries of `PEP(8,3,7)`, `PEP(8,4,7)`, `PEP(9,4,7)`, `PEP(9,5,7)`, `PEP(10,4,8)`, `PEP(10,5,8)`, `PEP(11,4,8)`, `PEP(12,4,8)`. | [`report/REPORT.md`](../solvers/rust_pep/report/REPORT.md) |
| **C++20 VarPro + `__float128`** | [`solvers/cpp_pep/`](../solvers/cpp_pep/) | C++20 + OpenMP + `libquadmath` | Up to `1.1M` LM iterations/s (`(7,3,7)`), `130k–240k` iters/s at `s = 10`; discovered `16,776` distinct solutions (`752` full-gate certified), top `PEP(8,4,7)` (`I_stab/s = 0.548`, `max = 1.22`) and `PEP(10,5,8)` (`I_stab/s = 0.342`, `max = 1.30`). | [`cpp_pep/README.md`](../solvers/cpp_pep/README.md) |
| **Homotopy & Stage Pruning** | [`solvers/homotopy/`](../solvers/homotopy/) | Python + C++ shared core (`pepcore.cpp`) | Compiled `22` verified classical RK7/RK8 baselines (`benchmarks/baselines.json`); pruned `RK(9,7) → PEP(8,4,7)` and `DOP853 → PEP(11,4,8) → PEP(10,4,8)`; order-lifted `PEP(8,6,7)` and `PEP(8,2,8)`; manifold stability optimization (`149` full-gate certified at `10⁻⁶⁵..10⁻⁷¹`). | [`homotopy/REPORT.md`](../solvers/homotopy/REPORT.md) |
| **GPU Batched LM** | [`solvers/cuda_pep/`](../solvers/cuda_pep/) | PyTorch CUDA FP64 (`sm_120`) | Batched FP64 evaluator & Levenberg–Marquardt sweeps (`186.9` GFLOP/s, `90.5k` trajectories/s on RTX 5050 Laptop), `741` candidate JSONs. | [`final_audit.json`](../solvers/cuda_pep/final_audit.json) |
| **256-Bit SVD Polisher & Archive** | [`arena/`](../arena/) | Python (`mpmath`, 256-bit) | Exact forward-mode AD Jacobian + `mp.svd_r` Tikhonov solve with double-root `sc = 2` step probe (crushing double-root residuals from `10⁻¹⁵` to `10⁻⁶³` where normal equations `JᵀJ + μI` stall). Unified MAP-Elites catalog consolidator. | [`arena/polisher.py`](../arena/polisher.py) |

---

## 3. Proven Dead Ends (Do Not Retry)

To save future researchers time, the following structured ansätze were rigorously eliminated during the project:

1. **Low-storage `2N` (Williamson) and `3S*` (Ketcheson):** Certified over `𝔽_100000007` to induce **zero** exact PEP or classical syzygies — they only discard degrees of freedom.
2. **Strict `D(1) + D(2)` (and 1-column-relaxed `D(1) + D(2)`):** Provably **empty** for all consistent explicit RK methods (Lean theorem `d1_d2_empty_explicit_rk`).
3. **Symmetric quadrature (`SymQuad`) + `C(2) + D(1)`:** Decouples stage `s - 1` (`b₂ = 0 ⇒ b_{s-1} = 0 ⇒ bₛ a_{s,s-1} = 0`), wasting a full stage (Lean theorem `symquad_c2_d1_reducible`).
4. **Blind high-precision polishing of `10⁻⁹` near-misses for `(7,3,7)`, `(7,4,7)`, `(9,4,8)`:** `294/296` such basins converge to singular `c₂ → 0` two-derivative RK limits with `|aᵢ₂| ~ 1/c₂ → ∞`, not explicit RK methods.
5. **Standard normal equations `JᵀJ + μI` on `q = 8` double roots:** Squaring the singular value floor (`σ_min ~ 10⁻¹⁸ ⇒ σ_min² ~ 10⁻³⁶`) stalls Gauss–Newton; use SVD Tikhonov (`arena/polisher.py`) or stage-relation augmentation (`lean_proofs/gen_relcert.py`).

---

## 4. Note on Feasibility Matrix vs. Lean 4 Reductions

As documented in [`lean_proofs/LEAN_REPORT.md`](../lean_proofs/LEAN_REPORT.md) §5, Lean's constructive rational reductions (`Collapse.*`) proved that `1` to `2` fewer equations suffice than the earlier finite-field generic rank count in [`solvers/neon_diag/FEASIBILITY_MATRIX.md`](../solvers/neon_diag/FEASIBILITY_MATRIX.md) (for example, the `"exact 23 × 23 square system"` noted for `PEP(10,4,8)` under `C(2)_col2 + D(1)` actually has 21 independent equations after subtracting quadrature, explaining why its Jacobian is rank-deficient at every solution). Both documents are retained unmodified for transparent provenance.

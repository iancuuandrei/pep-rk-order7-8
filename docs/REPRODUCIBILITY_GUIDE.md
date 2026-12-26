# Reproducibility & User Guide

Every result, figure, table, Julia cross-check, and Lean 4 theorem in this repository can be independently verified from a clean clone on Linux, macOS, or Windows.

---

## 1. Which Method Should You Use?

Before running anything, here is the practical selection guide based on the equal-work benchmarks in Paper §9:

| Use Case | Recommended Method | Why | Caveat |
| :--- | :--- | :--- | :--- |
| **Canonical Hamiltonian ODE/PDE where energy accuracy is primary** | **`PEP(6,2,7)`** (`construct_PEP_6_2_7`) | Smallest energy error of all 21 methods (`4×–11×` better than `Verner 8(7)` & `DOP853` at equal RHS evaluations); certified in Lean 4; `max \|a,b\| = 0.517`. | Trajectory order is `p = 2` (larger phase error along the energy surface). |
| **Canonical dispersive wave PDE requiring large CFL step** | **`PEP(7,2,7)`** (`h_max/s = 0.288`) or **`PEP(11,4,8)`** (`h_max/s = 0.283`, `p = 4`) | `58%–78%` larger stable step per RHS evaluation than `Verner 8(7)` (`0.162`) and `38%–40%` larger than `DOP853` (`0.205`). | `PEP(7,2,7)` has `p = 2`; `PEP(11,4,8)` has `max coeff = 3.92`. |
| **Canonical system needing both `p ≥ 4` trajectory accuracy and high PEP order** | **`PEP(8,4,7)`**, **`PEP(8,5,7)`**, **`PEP(10,4,8)`**, **`PEP(10,5,8)`** | `7×–1,500×` smaller energy errors than published `q = 6` methods (`PEP(6,3,6)`, `PEP(7,4,6)`), small coefficients (`1.01–1.30`), saving 1 stage over RK7/RK8. | At equal work, energy error is comparable to (not strictly better than) well-tuned classical `Verner 7(6)` / `Verner 8(7)` because error constants are unoptimized. |
| **Non-canonical Poisson systems (state-dependent `J(y)`, e.g. Lotka–Volterra)** | **Classical `DOP853` or `Verner 8(7)`** | Lemma 2.3 requires constant `J`; non-canonical invariants converge only at classical order `p`. | Do **not** use `p = 2` PEP methods for non-canonical systems. |

---

## 2. Using the Methods in Julia (`OrdinaryDiffEq.jl`)

All 23 exported constructors (`Float64` and 55-digit `BigFloat`) live in [`results/PEP_Champions_OrdinaryDiffEq.jl`](../results/PEP_Champions_OrdinaryDiffEq.jl):

```julia
using Pkg
Pkg.add(["DiffEqBase", "OrdinaryDiffEqExplicitRK"])

using DiffEqBase, OrdinaryDiffEqExplicitRK
include("results/PEP_Champions_OrdinaryDiffEq.jl")

# Fixed-step integration (adaptive = false is required; these are non-embedded tableaux)
tab = construct_PEP_6_2_7(Float64)      # or BigFloat
sol = solve(prob, ExplicitRK(tableau = tab), dt = 0.05, adaptive = false)
```

Available constructors include `construct_PEP_6_2_7`, `construct_PEP_7_2_7`, `construct_PEP_8_3_7`, `construct_PEP_8_4_7`, `construct_PEP_8_5_7`, `construct_PEP_8_6_7`, `construct_PEP_9_4_7`, `construct_PEP_9_5_7`, `construct_PEP_8_2_8`, `construct_PEP_9_2_8`, `construct_PEP_10_4_8`, `construct_PEP_10_5_8`, `construct_PEP_11_4_8`, `construct_PEP_11_5_8`, `construct_PEP_11_6_8`, `construct_PEP_11_7_8`, `construct_PEP_12_4_8`, `construct_PEP_12_6_8` (plus `_cleanest` variants where distinct).

---

## 3. Reproducing the Python Referee, Manuscript & Figures

### Setup
```bash
git clone https://github.com/iancuuandrei/pep-rk-order7-8.git
cd pep-rk-order7-8
python -m venv .venv
source .venv/bin/activate          # Windows PowerShell: .venv\Scripts\Activate.ps1
pip install -r requirements.txt
```

### Step-by-Step Verification
```bash
# 1. Verify SHA-256 integrity of the read-only referee
python -B referee/oracle.py --verify-lock

# 2. Run all 71 non-TeX checks (or 76 checks including PDF build if tectonic/pdflatex is installed)
cd paper
python -B check_paper.py --no-tex        # ~35 seconds, zero TeX engine required
python -B check_paper.py                 # recompiles pep_order7_8.pdf and runs all 76 checks

# 3. Optional: regenerate all 260-bit interval proofs, figures, and tables from scratch
python -B verify_intervals.py            # writes paper/data/intervals.json (~1–2 min)
python -B make_figures.py                # regenerates all 4 vector PDF + PNG figures (~2 min)
python -B generate_tables_tex.py         # regenerates all 16 tables/*.tex files (~30 s)
```
*(Note: `generate_tables_tex.py` only marks Lean certificates as `compiled`/`audited` if `lean_proofs/.lake/build/.../*.olean` exists locally; pre-generated `paper/tables/*.tex` and `paper/pep_order7_8.pdf` are committed directly in Git.)*

---

## 4. Reproducing the Lean 4.37.1 Formalization

Requires [`elan`](https://github.com/leanprover/elan) (automatically installs `leanprover/lean4:v4.37.1` from [`lean_proofs/lean-toolchain`](../lean_proofs/lean-toolchain)).

```bash
cd lean_proofs
lake exe cache get                       # downloads prebuilt Mathlib v4.37.1 cache (~3 GB)
LEAN_NUM_THREADS=2 lake build            # full build + PepRK.Audit axiom check (~20–35 min)
```

- **Memory note:** Several kernel-evaluation modules (`Collapse8*`, `Deformed`, `RelCert`) peak around `4.5 GB` RAM per thread; `LEAN_NUM_THREADS=2` keeps total RAM comfortable on a 16–32 GB machine.
- **Certifying a new tableau:**
  ```bash
  # For C(2), D(1), b₂ = 0 with full Jacobian rank:
  python -B gen_cert.py ../results/certified/NEW.json --name PEP_NEW --check

  # For p = 2 (deformed pair), PEP(8,3,7), or rank-deficient 10/11-stage q = 8:
  python -B gen_relcert.py ../results/raw/NEW.json --name PEP_NEW --check
  ```
  Then import `PepRK.Certs.PEP_NEW` in `PepRK.lean` and `PepRK/Audit.lean` and run `lake build`. Nothing in the Python generators is trusted; the Lean kernel verifies every Krawczyk inequality.

---

## 5. Reproducing the Independent Julia `BSeries.jl` Verification

Requires Julia 1.11+ (tested on Julia 1.11.9 with `BSeries.jl` 0.1.78, `OrdinaryDiffEqExplicitRK.jl` 1.3.0):

```bash
julia --project=julia_verify -e 'using Pkg; Pkg.instantiate()'
julia --startup-file=no --project=julia_verify julia_verify/run_crosscheck.jl
```
Runtime is ~2 minutes; outputs [`julia_verify/julia_crosscheck.json`](../julia_verify/julia_crosscheck.json).

---

## 6. Building & Running the Native Solvers

### Rust AVX-512 / Double-Double Solver (`solvers/rust_pep/`)
```bash
cd solvers/rust_pep
cargo test                               # runs all 5 unit tests (also verified in GitHub CI)
RUSTFLAGS="-C target-cpu=native" cargo build --release
```
See [`solvers/rust_pep/README.md`](../solvers/rust_pep/README.md) for campaign flags.

### C++20 / OpenMP / `__float128` VarPro Solver (`solvers/cpp_pep/`)
Requires `g++` (GCC 13+ with `-lquadmath` and OpenMP, e.g. Linux or WSL2):
```bash
cd solvers/cpp_pep
bash buildall.sh
bash verify.sh
```
See [`solvers/cpp_pep/README.md`](../solvers/cpp_pep/README.md) for full options.

---

## 7. Accessing the Full 16,776-Solution Raw Dataset

To keep the Git clone lightweight (~12 MB), the 11,625 raw candidate JSON/JSONL dumps from all discovery islands are archived in **GitHub Release `v1.0.0`**:

```bash
curl -LO https://github.com/iancuuandrei/pep-rk-order7-8/releases/download/v1.0.0/pep-rk-raw-candidates-v1.0.0.tar.gz
tar -xzf pep-rk-raw-candidates-v1.0.0.tar.gz
```
This restores the complete `results/raw/` directory tree (`110.6 MB` uncompressed, SHA-256 `ee791f357d9ec233b65e600a02d90c7bc0f6bc31128f37cf554d13d86407f9a1`).

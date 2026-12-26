# Julia cross-check of the q = 7 and q = 8 PEP Runge-Kutta champions

Date: 2026-12-26. Data: `julia_crosscheck.json`. Every table below is generated from that file.

## Result

- `results/PEP_Champions_OrdinaryDiffEq.jl` loads in Julia **as exported**. No edit was needed or made (SHA-256 `76572862...D5E0B0`).
- It holds **23 constructors in 18 (s,p,q) families**, not the 16 families named in the task. All 23 were tested.
- **23 of 23** have exactly the claimed classical order p and exactly the claimed energy order q, using B-series and modified equations computed by BSeries.jl in 256-bit arithmetic.
- **5 of 5** flagship methods run through `solve(prob, ExplicitRK(tableau = tab), dt = h, adaptive = false)` and show energy convergence of order q. Over all 23 methods, 22 met the preset criterion. The other one (`construct_PEP_7_2_7_clean`) is explained below.
- **BSeries.jl's public `is_energy_preserving` returns `false` for all 23 methods.** This comes from how the function handles rounded coefficients, not from the methods, but it limits what can be claimed. See the next section.

## What BSeries.jl's own check does with these tables

`is_energy_preserving` cannot confirm any table with rounded coefficients, for two reasons visible in its source (v0.1.72, `src/BSeries.jl`):

1. Coefficients of bushy trees are tested with `!iszero(...)` (lines 2441 and 2511), with no tolerance. A residual of 1e-66 fails.
2. For `BigFloat`, `rank` needs `svdvals!(::Matrix{BigFloat})`, which the standard library does not have, so the call throws a `MethodError`. BSeries' own test suite marks the BigFloat case `@test_broken`.

The published PEP(4,2,5) shows that this is a limit of the function. Unmodified BSeries.jl gives energy order **5** with its exact rational coefficients and **3** with the same coefficients in `Float64`.

Energy preservation was therefore checked in three other ways, all starting from `BSeries.modified_equation`:

| Check | Whose code | Tolerance |
|---|---|---|
| BSeries' internal rank routine `_is_energy_preserving`, with bushy coefficients below the tolerance set to zero | BSeries.jl; the zeroing step is ours | 1e-25 on bushes, default `Float64` rank tolerance otherwise |
| 256-bit distance to the span of the basis from `rightmost_energy_preserving_tree` and `equivalent_trees` | basis from BSeries.jl, projection ours | 1e-25 |
| Free-tree conditions derived from grad(H)'F(t) and the skew symmetry of J | ours, does not use BSeries' basis | 1e-25 |

All three agree on q for all 23 methods. The two residuals agree with each other to 2e-80.

**Basis check.** For orders 1 to 9, BSeries' basis satisfies every free-tree condition, and the dimensions add up to the number of rooted trees (exact arithmetic). BSeries' basis therefore spans exactly the energy-preserving space, neither too small nor too large. The number of conditions at orders 1 to 9 is 0, 1, 1, 3, 4, 11, 19, 47, 97.

**Suggested wording for the paper:** "verified using the modified equations and energy-preserving basis computed by BSeries.jl, with a tolerance of 1e-25". Do not write that `is_energy_preserving` returns `true`.

## B-series results

"EP residual" is the distance to BSeries' basis. The jump between the q and q+1 columns shows that q is exact.

| Constructor | p | q (BSeries routine / basis distance / free tree) | EP residual, orders <= q | EP residual, order q+1 | Order-condition defect <= p | at p+1 | Pass |
|---|---|---|---|---|---|---|---|
| `construct_PEP_6_2_7` | 2 | 7 / 7 / 7 | 3.9e-65 | 2.8e-06 | 2.4e-65 | 7.9e-03 | yes |
| `construct_PEP_7_2_7` | 2 | 7 / 7 / 7 | 1.2e-66 | 5.4e-06 | 1.4e-66 | 4.4e-03 | yes |
| `construct_PEP_7_2_7_clean` | 2 | 7 / 7 / 7 | 3.0e-62 | 2.6e-09 | 1.1e-62 | 6.0e-03 | yes |
| `construct_PEP_8_2_8` | 2 | 8 / 8 / 8 | 1.3e-67 | 1.3e-04 | 6.8e-70 | 1.2e-02 | yes |
| `construct_PEP_8_2_8_clean` | 2 | 8 / 8 / 8 | 3.5e-61 | 4.0e-04 | 2.5e-61 | 4.6e-02 | yes |
| `construct_PEP_8_3_7` | 3 | 7 / 7 / 7 | 1.3e-67 | 1.2e-04 | 1.1e-67 | 1.3e-03 | yes |
| `construct_PEP_8_4_7` | 4 | 7 / 7 / 7 | 2.8e-35 | 6.5e-05 | 4.1e-35 | 8.8e-04 | yes |
| `construct_PEP_8_5_7` | 5 | 7 / 7 / 7 | 5.4e-71 | 1.5e-03 | 2.8e-70 | 3.4e-03 | yes |
| `construct_PEP_8_6_7` | 6 | 7 / 7 / 7 | 1.3e-69 | 3.3e-04 | 9.5e-70 | 2.3e-04 | yes |
| `construct_PEP_9_2_8` | 2 | 8 / 8 / 8 | 2.7e-67 | 1.8e-05 | 1.9e-67 | 6.9e-03 | yes |
| `construct_PEP_9_4_7` | 4 | 7 / 7 / 7 | 2.2e-33 | 1.2e-04 | 2.4e-33 | 2.1e-04 | yes |
| `construct_PEP_9_5_7` | 5 | 7 / 7 / 7 | 3.3e-33 | 1.0e-04 | 2.8e-33 | 2.2e-04 | yes |
| `construct_PEP_9_5_7_clean` | 5 | 7 / 7 / 7 | 2.3e-33 | 2.7e-04 | 4.1e-33 | 1.6e-04 | yes |
| `construct_PEP_10_4_8` | 4 | 8 / 8 / 8 | 2.9e-66 | 3.7e-05 | 3.1e-67 | 2.9e-04 | yes |
| `construct_PEP_10_4_8_clean` | 4 | 8 / 8 / 8 | 2.4e-67 | 7.9e-05 | 1.4e-67 | 5.8e-04 | yes |
| `construct_PEP_10_5_8` | 5 | 8 / 8 / 8 | 4.4e-35 | 2.3e-04 | 1.0e-34 | 1.3e-03 | yes |
| `construct_PEP_11_4_8` | 4 | 8 / 8 / 8 | 2.1e-68 | 3.0e-05 | 3.0e-68 | 1.1e-04 | yes |
| `construct_PEP_11_4_8_clean` | 4 | 8 / 8 / 8 | 5.6e-31 | 1.2e-05 | 3.2e-33 | 1.7e-04 | yes |
| `construct_PEP_11_5_8` | 5 | 8 / 8 / 8 | 1.6e-70 | 1.1e-04 | 4.3e-71 | 2.8e-04 | yes |
| `construct_PEP_11_6_8` | 6 | 8 / 8 / 8 | 9.7e-34 | 4.6e-05 | 2.7e-33 | 1.1e-04 | yes |
| `construct_PEP_11_7_8` | 7 | 8 / 8 / 8 | 4.2e-61 | 1.5e-04 | 1.6e-60 | 9.5e-05 | yes |
| `construct_PEP_12_4_8` | 4 | 8 / 8 / 8 | 9.9e-34 | 7.5e-06 | 2.5e-33 | 1.2e-04 | yes |
| `construct_PEP_12_6_8` | 6 | 8 / 8 / 8 | 2.3e-33 | 7.9e-06 | 5.0e-33 | 8.1e-06 | yes |

- Across all methods, the largest EP residual up to order q is 5.6e-31 (`construct_PEP_11_4_8_clean`). The smallest at order q+1 is 2.6e-9.
- Tables are strictly lower triangular, the stored order equals p, and the `Float64` tables equal the rounded `BigFloat` tables. `c` matches the row sums of A to 4.5e-55, because it is exported with 55 digits.
- **Negative control:** adding 1e-6 to one coefficient was detected in all 23 cases. This control is coarse, since it already breaks order 2. The sharper control is the rejection at order q+1.

## Calibration on published methods

Coefficients were read from `referee/published_methods.py`. They were not compared with the paper itself.

| Method | Claimed p, q | p | q (BSeries routine / basis distance / free tree) | q, unmodified BSeries.jl on rationals | EP residual <= q | at q+1 | All checks agree |
|---|---|---|---|---|---|---|---|
| RK(2,2) | 2, 2 | 2 | 2 / 2 / 2 | 2 | 0.0e+00 | 4.2e-02 | yes |
| RK(4,4) | 4, 4 | 4 | 4 / 4 / 4 | 4 | 0.0e+00 | 1.1e-02 | yes |
| PEP(2,2,3) | 2, 3 | 2 | 3 / 3 / 3 | 3 | 0.0e+00 | 1.4e-01 | yes |
| PEP(3,2,4) | 2, 4 | 2 | 4 / 4 / 4 | 4 | 5.7e-79 | 1.0e-03 | yes |
| PEP(4,2,5) | 2, 5 | 2 | 5 / 5 / 5 | 5 | 2.2e-78 | 9.5e-03 | yes |
| PEP(5,2,6) | 2, 6 | 2 | 6 / 6 / 6 | n/a (decimal table) | 3.5e-16 | 1.4e-04 | yes |
| PEP(6,3,6) | 3, 6 | 3 | 4 / 6 / 6 | n/a (decimal table) | 6.8e-14 | 8.8e-04 | no |
| PEP(7,4,6) | 4, 6 | 4 | 3 / 6 / 6 | n/a (decimal table) | 3.6e-15 | 2.5e-03 | no |
| PEP(7,5,6) | 5, 6 | 5 | 6 / 6 / 6 | n/a (decimal table) | 2.2e-16 | 2.2e-03 | yes |
| DOPRI5(6,5) | 5, 5 | 5 | 5 / 5 / 5 | 5 | 8.6e-78 | 3.5e-04 | yes |
| PS(3,2,4) | 2, 2 | 2 | 2 / 2 / 2 | 2 | 8.6e-78 | 2.1e-02 | yes |

PEP(4,2,5) and PEP(6,3,6) are confirmed as p = 2, q = 5 and p = 3, q = 6. Two rows are recorded as failed in the JSON because the rank routine alone gave a lower q. The cause is the precision of the published digits:

- PEP(6,3,6) has an order-5 residual of 6.8e-14, above the routine's default tolerance of 3.1e-15.
- PEP(7,4,6) has a residual of 2.2e-15 in the block of orders 1 to 4, just above the tolerance of 2.0e-15.
- With a rank tolerance of 1e-10, the same routine gives q = 6 for both, and still rejects order 7.

## Integration test with OrdinaryDiffEqExplicitRK

The problem is the same 4D non-separable Hamiltonian the referee uses, re-implemented in Julia, on t in [0, 1]. The right-hand side was checked against finite differences of H (agreement 8e-52). Slopes are for 16, 32, 64 and 128 steps in `BigFloat`. Flagships are marked with *.

| Constructor | q | Energy slopes | State slopes (p) | Energy error, 16 to 128 steps | Pass |
|---|---|---|---|---|---|
| `construct_PEP_6_2_7` * | 7 | 7.094, 7.045, 7.022 | 2.00, 2.00 (2) | 2.3e-14 to 9.8e-21 | yes |
| `construct_PEP_7_2_7` | 7 | 7.204, 7.099, 7.048 | 2.00, 2.00 (2) | 2.7e-14 to 1.0e-20 | yes |
| `construct_PEP_7_2_7_clean` | 7 | 7.692, 7.442, 8.800 | 2.00, 2.00 (2) | 3.6e-17 to 2.3e-24 | no |
| `construct_PEP_8_2_8` * | 8 | 7.988, 7.994, 7.997 | 2.00, 2.00 (2) | 8.2e-14 to 4.9e-21 | yes |
| `construct_PEP_8_2_8_clean` | 8 | 8.012, 8.007, 8.004 | 2.00, 2.00 (2) | 1.2e-13 to 7.1e-21 | yes |
| `construct_PEP_8_3_7` | 7 | 7.015, 7.008, 7.004 | 2.98, 2.99 (3) | 7.1e-13 to 3.3e-19 | yes |
| `construct_PEP_8_4_7` * | 7 | 6.972, 6.988, 6.995 | 4.00, 4.00 (4) | 2.6e-13 to 1.3e-19 | yes |
| `construct_PEP_8_5_7` | 7 | 7.002, 7.002, 7.001 | 4.98, 4.99 (5) | 1.7e-11 to 8.2e-18 | yes |
| `construct_PEP_8_6_7` | 7 | 6.925, 6.972, 6.988 | 5.64, 5.83 (6) | 4.1e-13 to 2.1e-19 | yes |
| `construct_PEP_9_2_8` | 8 | 7.792, 7.906, 7.955 | 2.00, 2.00 (2) | 1.4e-14 to 1.1e-21 | yes |
| `construct_PEP_9_4_7` | 7 | 7.051, 7.025, 7.012 | 4.04, 4.02 (4) | 1.4e-12 to 6.2e-19 | yes |
| `construct_PEP_9_5_7` | 7 | 7.036, 7.019, 7.010 | 5.02, 5.01 (5) | 1.5e-12 to 6.9e-19 | yes |
| `construct_PEP_9_5_7_clean` | 7 | 7.009, 7.005, 7.002 | 5.24, 5.11 (5) | 6.5e-12 to 3.1e-18 | yes |
| `construct_PEP_10_4_8` * | 8 | 7.592, 7.836, 7.925 | 4.00, 4.00 (4) | 6.8e-15 to 6.3e-22 | yes |
| `construct_PEP_10_4_8_clean` | 8 | 7.964, 7.982, 7.991 | 3.93, 3.97 (4) | 4.5e-14 to 2.8e-21 | yes |
| `construct_PEP_10_5_8` | 8 | 8.091, 8.045, 8.023 | 5.01, 5.00 (5) | 1.2e-13 to 6.3e-21 | yes |
| `construct_PEP_11_4_8` * | 8 | 7.909, 7.958, 7.979 | 3.99, 3.99 (4) | 2.1e-14 to 1.4e-21 | yes |
| `construct_PEP_11_4_8_clean` | 8 | 8.036, 8.022, 8.012 | 3.97, 3.98 (4) | 3.4e-15 to 1.9e-22 | yes |
| `construct_PEP_11_5_8` | 8 | 7.917, 7.961, 7.981 | 5.00, 5.00 (5) | 4.2e-14 to 2.7e-21 | yes |
| `construct_PEP_11_6_8` | 8 | 7.893, 7.952, 7.977 | 5.98, 5.99 (6) | 1.7e-14 to 1.1e-21 | yes |
| `construct_PEP_11_7_8` | 8 | 8.029, 8.013, 8.006 | 7.13, 7.06 (7) | 5.9e-14 to 3.4e-21 | yes |
| `construct_PEP_12_4_8` | 8 | 8.020, 8.013, 8.007 | 3.97, 3.99 (4) | 2.8e-15 to 1.6e-22 | yes |
| `construct_PEP_12_6_8` | 8 | 8.518, 8.330, 8.193 | 6.01, 6.01 (6) | 1.1e-15 to 3.2e-23 | yes |

- The solver's result matches a hand-written Runge-Kutta loop to 1e-76, and the in-place and out-of-place forms agree to the same level.
- In `Float64`, energy errors match the `BigFloat` ones to about 1e-15, so they follow order q until they reach rounding level, at 16 to 32 steps on this problem.
- The state error converges at order p. `construct_PEP_8_6_7` is still approaching it (5.64, 5.83 for p = 6).

**`construct_PEP_7_2_7_clean`** missed the preset criterion (last slope within 0.25 of q) with slopes 7.69, 7.44, 8.80. Its order-8 residual is only 2.6e-9, at least 1000 times smaller than for every other method, so the h^7 error term is tiny and higher terms dominate at normal step sizes. The energy error also changes sign twice. With finer steps the slope settles to q = 7: 6.61, 6.84, 6.92 at 1024, 2048 and 4096 steps. The claim q = 7 stands, but a convergence plot of this method at ordinary step sizes will not show a clean slope of 7.

## Problems found in the exported file

None of these stops the file from loading, so it was left unchanged. The fixes belong in `results/export_ordinarydiffeq.py`.

1. **The usage example is broken.** The header calls `construct_PEP_8_4_7_maxstab`, which does not exist. It should be `construct_PEP_8_4_7`.
2. **A dependency is not mentioned.** The file needs `DiffEqBase` as a direct dependency. In an environment with only the solver package it stops with "Package DiffEqBase not found". Add `Pkg.add("DiffEqBase")` to the header.
3. **`adaptive = false` is required.** Without it `solve` throws a `BoundsError`, because the tables have no embedded error estimate. The header example is correct but should say so.

## Environment

- Julia 1.11.9 (official zip, SHA-256 verified) in `D:\julia\julia-1.11.9`, packages in `D:\julia-depot` (0.41 GB).
- BSeries 0.1.72, RootedTrees 2.27.2, DiffEqBase 7.23.3, OrdinaryDiffEqExplicitRK 2.3.3, JSON3 1.14.4. Only these versions were tested, not DiffEqBase 6. `SHA` and `SciMLBase` were added as direct dependencies for the scripts.
- `referee/LOCK.sha256`: all four locked files match, and the other files at the top of `referee/` are unchanged. Nothing was written to `lean_proofs/` or `paper/` by this work.
- C: free space went from 27.76 GB to 27.68 GB during the session. Julia, its packages and temporary files were all directed to D:, and no `.julia` folder exists on C:. The 0.08 GB change was not traced; other agents were running at the time.

## Reproduce

```powershell
$env:JULIA_DEPOT_PATH = "D:\julia-depot"; $env:TMP = "D:\tmp"; $env:TEMP = "D:\tmp"
$jl = "D:\julia\julia-1.11.9\bin\julia.exe"
& $jl --startup-file=no --project=D:\pep-rk-arena\julia_verify D:\pep-rk-arena\julia_verify\run_crosscheck.jl   # about 2 min
& $jl --startup-file=no --project=D:\pep-rk-arena\julia_verify D:\pep-rk-arena\julia_verify\diagnostics.jl
```

`probe_native.jl` reproduces the behaviour of the unmodified BSeries.jl check.

# PEP-RK Exact Feasibility, Syzygy Collapse & Obstruction Matrix

> **Island Neon-Feasibility** | Exact algebraic ranks certified over `𝔽_P` (`P₁ = 100000007`, cross-checked on `P₂ = 100000039`) + float64 SVD cross-verification | Referee SHA-256 lock verified: `True`

## Executive Summary: Generation-2 Winning Ansatz Playbook

Unconstrained `PEP(s, p, q)` systems at `q ∈ {7, 8}` have **full generic Jacobian rank** (zero unconstrained syzygies across all 126 `(s, p, q)` triples), making them severely overdetermined (e.g., `PEP(8,4,7)` is `42 × 36` [`+6`]; `PEP(10,4,8)` is `89 × 55` [`+34`]; `PEP(11,5,8)` is `94 × 66` [`+28`]). However, restricting to structured Butcher simplifying-assumption manifolds paired with mandatory quadrature `Q(q)` triggers **massive, 100% zero-preserving algebraic syzygy collapses** that turn heavily overdetermined systems into **exact square or underdetermined systems**:

### Best Achievable Effective Deficit per Primary Target

| Target | Unconstrained (`eqs / vars`, deficit) | Best Winning / Near-Square Ansatz | Active `dim_M` | Zero Eqs | `r_indep` (exact) | **Net Effective Deficit** | Status |
|---|---:|---|---:|---:|---:|---:|---|
| **PEP(7,3,7)** | 41 / 28 (+13) | `C(2)+D(1)+Q(7)` | 10 | 18 | 14 | **+4** | NEAR-SQ (+4) |
| **PEP(8,3,7)** | 41 / 36 (+5) | `C(2)+D(1)+Q(7)` | 16 | 18 | 14 | **-2** | **UNDERDET (-2) ★** |
| **PEP(9,3,7)** | 41 / 45 (-4) | `C(2)+D(1)+Q(7)` | 23 | 18 | 14 | **-9** | **UNDERDET (-9) ★** |
| **PEP(7,4,7)** | 42 / 28 (+14) | `C(2)+D(1)+Q(7)` | 10 | 19 | 14 | **+4** | NEAR-SQ (+4) |
| **PEP(8,4,7)** | 42 / 36 (+6) | `C(2)+D(1)+Q(7)` | 16 | 19 | 14 | **-2** | **UNDERDET (-2) ★** |
| **PEP(9,4,7)** | 42 / 45 (-3) | `C(2)+D(1)+Q(7)` | 23 | 19 | 14 | **-9** | **UNDERDET (-9) ★** |
| **PEP(9,4,8)** | 89 / 45 (+44) | `C(2)_col2+D(1)+Q(8)` | 16 | 26 | 23 | **+7** | OVERDET (+7) |
| **PEP(10,4,8)** | 89 / 55 (+34) | `C(2)_col2+D(1)+Q(8)` | 23 | 26 | 23 | **+0** | **EXACT SQUARE (+0) ★** |
| **PEP(11,4,8)** | 89 / 66 (+23) | `C(2)_col2+D(1)+Q(8)` | 31 | 26 | 23 | **-8** | **UNDERDET (-8) ★** |
| **PEP(12,4,8)** | 89 / 78 (+11) | `C(2)_col2+D(1)+Q(8)` | 40 | 26 | 23 | **-17** | **UNDERDET (-17) ★** |
| **PEP(9,5,8)** | 94 / 45 (+49) | `C(3)_strong+D(1)+Q(8)` | 11 | 31 | 18 | **+7** | OVERDET (+7) |
| **PEP(10,5,8)** | 94 / 55 (+39) | `C(2)_col2+D(1)+Q(8)` | 23 | 27 | 24 | **+1** | NEAR-SQ (+1) |
| **PEP(11,5,8)** | 94 / 66 (+28) | `C(2)_col2+D(1)+Q(8)` | 31 | 27 | 24 | **-7** | **UNDERDET (-7) ★** |
| **PEP(12,5,8)** | 94 / 78 (+16) | `C(2)_col2+D(1)+Q(8)` | 40 | 27 | 24 | **-16** | **UNDERDET (-16) ★** |

### Complete Goldmine Catalog (All Primary Targets with Active Net Deficit ≤ 0)

| Target | Winning Ansatz Manifold | Active `dim_M` | Identically Zero | Surviving | `r_indep` | Syzygies | **Net Deficit** | Syzygy Type |
|---|---|---:|---:|---:|---:|---:|---:|:---:|
| **PEP(8,3,7)** | `C(2)+D(1)+Q(7)` | 16 | 18 | 23 | 14 | 9 | **-2** | EXACT LINEAR |
| **PEP(8,3,7)** | `C(2)_col2+D(1)+Q(7)` | 11 | 20 | 21 | 10 | 11 | **-1** | EXACT LINEAR |
| **PEP(8,3,7)** | `C(2)+D(1)` | 21 | 0 | 41 | 21 | 20 | **+0** | NONLINEAR POLY |
| **PEP(8,4,7)** | `C(2)+D(1)+Q(7)` | 16 | 19 | 23 | 14 | 9 | **-2** | EXACT LINEAR |
| **PEP(8,4,7)** | `C(2)_col2+D(1)+Q(7)` | 11 | 21 | 21 | 10 | 11 | **-1** | EXACT LINEAR |
| **PEP(8,4,7)** | `C(2)+D(1)` | 21 | 0 | 42 | 21 | 21 | **+0** | NONLINEAR POLY |
| **PEP(9,3,7)** | `C(2)+D(1)+Q(7)` | 23 | 18 | 23 | 14 | 9 | **-9** | EXACT LINEAR |
| **PEP(9,3,7)** | `C(2)+D(1)` | 28 | 0 | 41 | 21 | 20 | **-7** | NONLINEAR POLY |
| **PEP(9,3,7)** | `C(2)_col2+D(1)+Q(7)` | 17 | 20 | 21 | 10 | 11 | **-7** | EXACT LINEAR |
| **PEP(9,3,7)** | `C(3)_strong+D(1)+Q(7)` | 12 | 20 | 21 | 8 | 13 | **-4** | EXACT LINEAR |
| **PEP(9,3,7)** | `C(3)+D(1)` | 21 | 0 | 41 | 18 | 23 | **-3** | NONLINEAR POLY |
| **PEP(9,3,7)** | `C(3)+D(1)+Q(7)` | 17 | 18 | 23 | 14 | 9 | **-3** | EXACT LINEAR |
| **PEP(9,3,7)** | `C(2)_nob2` | 38 | 0 | 41 | 37 | 4 | **-1** | NONLINEAR POLY |
| **PEP(9,3,7)** | `C(2)` | 37 | 0 | 41 | 36 | 5 | **-1** | NONLINEAR POLY |
| **PEP(9,3,7)** | `D(1)` | 36 | 0 | 41 | 35 | 6 | **-1** | NONLINEAR POLY |
| **PEP(9,3,7)** | `C(2)_nob2+Q(7)` | 31 | 7 | 34 | 30 | 4 | **-1** | EXACT LINEAR |
| **PEP(9,3,7)** | `C(2)+Q(7)` | 30 | 8 | 33 | 29 | 4 | **-1** | EXACT LINEAR |
| **PEP(9,3,7)** | `D(1)+Q(7)` | 30 | 8 | 33 | 29 | 4 | **-1** | EXACT LINEAR |
| **PEP(9,3,7)** | `C(3)_strong+Q(7)` | 17 | 10 | 31 | 17 | 14 | **+0** | EXACT LINEAR |
| **PEP(9,4,7)** | `C(2)+D(1)+Q(7)` | 23 | 19 | 23 | 14 | 9 | **-9** | EXACT LINEAR |
| **PEP(9,4,7)** | `C(2)+D(1)` | 28 | 0 | 42 | 21 | 21 | **-7** | NONLINEAR POLY |
| **PEP(9,4,7)** | `C(2)_col2+D(1)+Q(7)` | 17 | 21 | 21 | 10 | 11 | **-7** | EXACT LINEAR |
| **PEP(9,4,7)** | `C(3)_strong+D(1)+Q(7)` | 12 | 21 | 21 | 8 | 13 | **-4** | EXACT LINEAR |
| **PEP(9,4,7)** | `C(3)+D(1)` | 21 | 0 | 42 | 18 | 24 | **-3** | NONLINEAR POLY |
| **PEP(9,4,7)** | `C(3)+D(1)+Q(7)` | 17 | 19 | 23 | 14 | 9 | **-3** | EXACT LINEAR |
| **PEP(9,4,7)** | `C(2)_nob2` | 38 | 0 | 42 | 37 | 5 | **-1** | NONLINEAR POLY |
| **PEP(9,4,7)** | `C(2)` | 37 | 0 | 42 | 36 | 6 | **-1** | NONLINEAR POLY |
| **PEP(9,4,7)** | `D(1)` | 36 | 0 | 42 | 35 | 7 | **-1** | NONLINEAR POLY |
| **PEP(9,4,7)** | `C(2)_nob2+Q(7)` | 31 | 7 | 35 | 30 | 5 | **-1** | EXACT LINEAR |
| **PEP(9,4,7)** | `C(2)+Q(7)` | 30 | 9 | 33 | 29 | 4 | **-1** | EXACT LINEAR |
| **PEP(9,4,7)** | `D(1)+Q(7)` | 30 | 9 | 33 | 29 | 4 | **-1** | EXACT LINEAR |
| **PEP(9,4,7)** | `C(3)_strong+Q(7)` | 17 | 11 | 31 | 17 | 14 | **+0** | EXACT LINEAR |
| **PEP(10,4,8)** | `C(2)_col2+D(1)+Q(8)` | 23 | 26 | 63 | 23 | 40 | **+0** | EXACT LINEAR |
| **PEP(11,4,8)** | `C(2)_col2+D(1)+Q(8)` | 31 | 26 | 63 | 23 | 40 | **-8** | EXACT LINEAR |
| **PEP(11,4,8)** | `C(2)+D(1)+Q(8)` | 39 | 24 | 65 | 33 | 32 | **-6** | EXACT LINEAR |
| **PEP(11,4,8)** | `C(3)_strong+D(1)+Q(8)` | 24 | 26 | 63 | 18 | 45 | **-6** | EXACT LINEAR |
| **PEP(11,5,8)** | `C(2)_col2+D(1)+Q(8)` | 31 | 27 | 67 | 24 | 43 | **-7** | EXACT LINEAR |
| **PEP(11,5,8)** | `C(3)_strong+D(1)+Q(8)` | 24 | 31 | 63 | 18 | 45 | **-6** | EXACT LINEAR |
| **PEP(11,5,8)** | `C(2)+D(1)+Q(8)` | 39 | 26 | 68 | 34 | 34 | **-5** | EXACT LINEAR |
| **PEP(12,4,8)** | `C(2)_col2+D(1)+Q(8)` | 40 | 26 | 63 | 23 | 40 | **-17** | EXACT LINEAR |
| **PEP(12,4,8)** | `C(2)+D(1)+Q(8)` | 49 | 24 | 65 | 33 | 32 | **-16** | EXACT LINEAR |
| **PEP(12,4,8)** | `C(3)_strong+D(1)+Q(8)` | 32 | 26 | 63 | 18 | 45 | **-14** | EXACT LINEAR |
| **PEP(12,4,8)** | `C(2)+D(1)` | 55 | 0 | 89 | 47 | 42 | **-8** | NONLINEAR POLY |
| **PEP(12,4,8)** | `C(3)+D(1)+Q(8)` | 40 | 24 | 65 | 32 | 33 | **-8** | EXACT LINEAR |
| **PEP(12,4,8)** | `C(3)+D(1)` | 45 | 0 | 89 | 40 | 49 | **-5** | NONLINEAR POLY |
| **PEP(12,4,8)** | `C(3)_strong+Q(8)` | 40 | 12 | 77 | 37 | 40 | **-3** | EXACT LINEAR |
| **PEP(12,4,8)** | `SymQuad+C(2)+D(1)+Q(8)` | 34 (8 dead) | 24 | 65 | 33 | 32 | **-1** | LINEAR (8 dead params) |
| **PEP(12,5,8)** | `C(2)_col2+D(1)+Q(8)` | 40 | 27 | 67 | 24 | 43 | **-16** | EXACT LINEAR |
| **PEP(12,5,8)** | `C(2)+D(1)+Q(8)` | 49 | 26 | 68 | 34 | 34 | **-15** | EXACT LINEAR |
| **PEP(12,5,8)** | `C(3)_strong+D(1)+Q(8)` | 32 | 31 | 63 | 18 | 45 | **-14** | EXACT LINEAR |
| **PEP(12,5,8)** | `C(2)+D(1)` | 55 | 0 | 94 | 47 | 47 | **-8** | NONLINEAR POLY |
| **PEP(12,5,8)** | `C(3)+D(1)+Q(8)` | 40 | 28 | 66 | 32 | 34 | **-8** | EXACT LINEAR |
| **PEP(12,5,8)** | `C(3)+D(1)` | 45 | 0 | 94 | 40 | 54 | **-5** | NONLINEAR POLY |
| **PEP(12,5,8)** | `C(3)_strong+Q(8)` | 40 | 16 | 78 | 37 | 41 | **-3** | EXACT LINEAR |
| **PEP(12,5,8)** | `SymQuad+C(2)+D(1)+Q(8)` | 34 (8 dead) | 26 | 68 | 34 | 34 | **+0** | LINEAR (8 dead params) |

### Key Strategic Takeaways & Proven Dead Ends

1. **GOLDMINE #1 — `PEP(8,4,7)` & `PEP(8,3,7)` on `C(2)+D(1)+Q(7)` (Net Deficit `-2`, 2-Param Family) and `C(2)_col2+D(1)+Q(7)` (Net Deficit `-1`):**
   - Unconstrained `PEP(8,4,7)` is `+6` overdetermined (42 eqs, 36 vars). On `C(2)+D(1)+Q(7)`, **19 equations vanish identically** and **9 more collapse by exact linear syzygies**, leaving only **14 independent equations in 16 free parameters (Net Deficit = `-2`)**.
   - **Free Order-4 Bonus:** `C(2)+D(1)+Q(4)` satisfies all 8 classical order-4 conditions identically, so `PEP(s,3,7)` and `PEP(s,4,7)` have the **exact same 14 equations** — `p = 4` is 100% FREE!
   - **Even `PEP(8,5,7)` is Underdetermined!** On `C(2)+D(1)+Q(7)`, `PEP(8,5,7)` has **15 independent equations in 16 free parameters (Net Deficit = `-1`)**, and on `C(2)_col2+D(1)+Q(7)` it is an **exact `11 × 11` square system (Deficit `0`)**!
2. **GOLDMINE #2 — `PEP(10,4,8)` Exact Square System (`23 × 23`, Deficit `0`) on `C(2)_col2+D(1)+Q(8)`:**
   - Adding Butcher's column-2 zeroing (`a_{i,2} = 0` for `i ≥ 4`, `b₂ = b₃ = 0`) to `C(2)+D(1)+Q(8)` kills all leakage of stage-2's `C(2)` defect into nested trees, slashing independent equations from `33 → 23` while keeping `dim_M(10) = 23` — turning a `+34` overdetermined system (89 eqs, 55 vars) into an **exact `23 × 23` square system** (and `PEP(10,5,8)` into a `+1` near-square `24 × 23` system!).
   - By contrast, standard `C(3)+D(1)+Q(8)` *without* `a_{i,2} = 0` wastes `s - 2` parameters to eliminate only **1** extra equation (`33 → 32`). Column-2 zeroing is the true algebraic trigger!
3. **GOLDMINE #3 — `PEP(11,5,8)` & `PEP(11,4,8)` (and Bonus `PEP(11,6,8)`!) on `C(3)_strong+D(1)+Q(8)` (`18` eqs in `24` vars, Deficit `-6`), `C(2)_col2+D(1)+Q(8)` (`24` eqs in `31` vars, Deficit `-7`), and `C(2)+D(1)+Q(8)` (`34` eqs in `39` vars, Deficit `-5`):**
   - On `C(3)_strong+D(1)+Q(8)` (`C(3) + a_{i,2}=0 (i≥4) + b₂=b₃=0 + c₃=(2/3)c₄ + D(1) + Q(8)`), **76 out of 94 equations collapse** (31 identically zero + 45 exact linear syzygies), leaving only **18 independent equations** for **ALL THREE** of `p = 4`, `p = 5`, and even **`p = 6`** (`PEP(11,6,8)` has Deficit **`-6`** — **all 17 classical order-5 AND all order-6 classical conditions collapse into those same 18 equations!**).
   - At `s = 10`, `C(3)_strong+D(1)+Q(8)` gives 18 eqs in 17 vars (only `+1` overdetermined vs `+39` unconstrained!).
4. **CRITICAL REALITY CHECK — `PEP(7,3,7)` and `PEP(9,4,8)`:**
   - Every simplifying-assumption manifold leaves `PEP(7,3,7)` at minimum deficit **`+4`** (`C(2)+D(1)+Q(7)`: 14 eqs in 10 vars; `C(2)_col2+D(1)+Q(7)`: 10 eqs in 6 vars) and `PEP(9,4,8)` at minimum deficit **`+7`** (`C(2)_col2+D(1)+Q(8)`: 23 eqs in 16 vars; `C(3)_strong+D(1)+Q(8)`: 18 eqs in 11 vars). Any solution at `PEP(7,3,7)` or `PEP(9,4,8)` would require an exceptional non-generic isolated branch (like `PEP(5,2,6)`'s hidden `v(r=4) = 0` pseudo-symmetry) rather than a generic simplifying-assumption manifold.
5. **PROVEN DEAD ENDS (Abandon Immediately):**
   - **Low-storage `2N` (Williamson, `dim = 2s - 1`) and `3S*` (Ketcheson, `dim = 4s - 6`):** Induce **ZERO** exact PEP or classical syzygies. They only discard DOF.
   - **Strict `D(1)+D(2)` (and 1-column-relaxed `D(1)+D(2)`):** Provably **EMPTY** for every explicit RK method with `Σ bᵢ = 1, Σ bᵢ cᵢ = 1/2`.
   - **Pure `D(2)` without `D(1)`:** Non-empty, but yields minimal syzygies (33 vs 34 for `q = 7`; 78 vs 81 for `q = 8`), vastly weaker than `D(1)`.
   - **`SymQuad + D(1) + Q(q)`:** Eliminates **0** additional equations beyond `D(1)+Q(q)` while costing `s - 1` constraints. Worse, **`SymQuad + C(2) + D(1)` decouples stage `s - 1` completely** (`b₂ = 0 ⇒ b_{s-1} = 0 ⇒ a_{s,s-1} = 0`), creating `s - 4` inert dead parameters and wasting a full stage!
   - **`C(2)_nob2+D(1)+Q(q)`:** Algebraically forced to `b₂ = 0` by `Q(3)`, collapsing identically onto `C(2)+D(1)+Q(q)`.

## Exact Algebraic Theorems & Cross-Verification

- **`Q_q_mandatory`**: For every order r >= 2, the bushy tree B_r = [t,...,t] (order r) has zero EP conjugates, giving the standalone PEP condition v(B_r) = 0. By induction on partitions of bushy trees, u(t)=1 and v(B_2)=...=v(B_q)=0 is algebraically equivalent to exact quadrature Q(q): sum_i b_i c_i^{k-1} = 1/k for k=1..q. Every PEP(s,p,q) method lies on Q(q).
- **`D1_plus_D2_strict_impossibility`**: Strict D(1) + D(2) for all j=1..s is PROVABLY EMPTY for every explicit RK method with sum b_i = 1, sum b_i c_i = 1/2. Proof: let m be the largest index with b_m != 0; D(1) at j=m forces c_m = 1. At j = m-1, D(1) and D(2) have identical LHS b_m A[m, m-1] = b_m c_m A[m, m-1], forcing 0.5 b_{m-1}(1 - c_{m-1})^2 = 0 (so b_{m-1}=0 or c_{m-1}=1). By downward induction all active nodes have c_j = 1, contradicting c_1 = 0 and sum b_i c_i = 1/2. Even relaxing D(2) at only j = s-1 fails on Q(3) because sum_j D(2)_j = 0 identically on Q(3), forcing D(2) at j = s-1 back into contradiction. Pure D(2) (without D(1)) IS non-empty, as is D(1)+D(2) skipping >= 2 columns.
- **`C2_nob2_plus_D1_Q3_collapse`**: Imposing C(2)_nob2 + D(1) + Q(3) gives (3/2) sum b_i c_i^2 - (1/2) b_2 c_2^2 = sum b_i c_i, which on Q(3) forces b_2 c_2^2 = 0. Since c_2 != 0 is required by C(2) at i=3, b_2 = 0 is forced automatically, collapsing C(2)_nob2+D(1)+Q(q) onto C(2)+D(1)+Q(q).
- **`free_order_p4_on_C2_D1_Q`**: Every explicit RK method on C(2)+D(1)+Q(4) automatically satisfies ALL 8 classical order-4 conditions identically. Consequently, on C(2)+D(1)+Q(7), PEP(s,3,7) and PEP(s,4,7) have the exact same 14 independent surviving equations (zero extra cost for p=4 over p=3!).
- **`free_order_p5_on_C3strong_D1_Q`**: Every explicit RK method on C(3)_strong+D(1)+Q(5) (C(3) + A[4:,2]=0 + b_2=b_3=0 + D(1) + Q(5)) automatically satisfies ALL 17 classical order-5 conditions identically. Consequently, on C(3)_strong+D(1)+Q(8), PEP(s,4,8) and PEP(s,5,8) have the exact same 18 independent surviving equations (76 out of 94 equations eliminated for p=5, q=8!).
- **`low_storage_zero_syzygy_theorem`**: Both Williamson 2N (dim = 2s - 1) and Ketcheson 3S* (dim = 4s - 6) induce ZERO exact PEP or classical syzygies (verified at s=49 for 2N and s=26 for 3S* over F_P). They only reduce parameter dimension without eliminating a single equation, making them strictly inferior to unconstrained and dramatically inferior to C(2)+D(1)+Q(q) manifolds.
- **`SymQuad_plus_C2_D1_dead_stage_theorem`**: On SymQuad + C(2) + D(1), C(2) forces b_2 = 0, so node/weight symmetry forces b_{s-1} = 0. Then D(1) at column j = s-1 gives b_s * a_{s, s-1} = b_{s-1}(1 - c_{s-1}) = 0, forcing a_{s, s-1} = 0 (since b_s != 0). Consequently stage s-1 is completely decoupled from the final update and every higher stage: its s - 4 free row entries in A[s-1, :] never enter ANY elementary weight u(tau), creating s - 4 dummy parameters (e.g., 4 dead params at s=8, 5 at s=9, 6 at s=10, 7 at s=11). On SymQuad + C(2)_col2 + D(1), BOTH stages s-1 and s-2 decouple completely (wasting two full stages!). Therefore combining SymQuad with C(2) + D(1) is strictly counterproductive.

### Real Float64 SVD Cross-Verification on Winning Manifolds

To guarantee zero finite-field artifacts, we constructed generic real float64 points on each goldmine manifold, computed exact tangent spaces via complex-step differentiation of the constraint map, and verified `eval_residual_and_jacobian_f64` SVD spectra:

| Manifold | Target | Constraint Err | `dim` (f64 / Fp) | Zero Eqs (f64 / Fp) | Rank (f64 / Fp) | `σ_max` | `σ_r` | `σ_{r+1}` | Cliff Ratio `σ_r / σ_{r+1}` | Match? |
|---|---|---:|:---:|:---:|:---:|---:|---:|---:|---:|:---:|
| `C(2)+D(1)+Q(7)` | PEP(8,4,7) | 1.6e-14 | 16 / 16 | 19 / 19 | 14 / 14 | 8.23e-03 | 2.20e-08 | 6.28e-18 | 3.5e+09 | PASS |
| `C(2)_col2+D(1)+Q(7)` | PEP(9,4,7) | 2.1e-14 | 17 / 17 | 21 / 21 | 10 / 10 | 2.28e-02 | 4.91e-07 | 3.06e-16 | 1.6e+09 | PASS |
| `C(3)_strong+D(1)+Q(7)` | PEP(9,4,7) | 6.0e-15 | 12 / 12 | 21 / 21 | 8 / 8 | 1.98e-03 | 1.18e-06 | 9.99e-17 | 1.2e+10 | PASS |
| `C(2)+D(1)+Q(8)` | PEP(11,5,8) | 9.4e-16 | 39 / 39 | 26 / 26 | 34 / 34 | 7.87e-03 | 5.00e-10 | 7.07e-17 | 7.1e+06 | PASS |
| `C(2)_col2+D(1)+Q(8)` | PEP(10,4,8) | 1.2e-14 | 23 / 23 | 26 / 26 | 23 / 23 | 5.17e-02 | 2.93e-08 | — | ∞ | PASS |
| `C(2)_col2+D(1)+Q(8)` | PEP(11,4,8) | 7.8e-15 | 31 / 31 | 26 / 26 | 23 / 23 | 2.77e-02 | 9.93e-08 | 2.27e-16 | 4.4e+08 | PASS |
| `C(3)_strong+D(1)+Q(8)` | PEP(11,5,8) | 4.6e-15 | 24 / 24 | 31 / 31 | 18 / 18 | 2.70e-03 | 3.76e-08 | 1.97e-16 | 1.9e+08 | PASS |

## 1. Generic Jacobian Rank Matrix (Unconstrained, `s in 5..13`, `q in {6,7,8}`)

Every `(s, p, q)` triple was evaluated at **5 independent generic random points** in float64 (`eval_residual_and_jacobian_f64`) and certified at **2 independent generic points** over `𝔽_100000007` (with `𝔽_100000039` cross-checks on all ill-conditioned cases).

- **Total `(s, p, q)` triples tested:** `126`
- **Exact generic rank = `min(n_vars, n_eqs)` across ALL 126 triples:** `126/126` (`0` column-space rank deficiencies)
- **5-seed float64 consensus rank matches exact `𝔽_P`:** `126/126` (`100%`)
- **Identically zero-gradient inconsistent classical equations (`s < p` Butcher nilpotency barriers):** `2` triples

#### Structural Nilpotency Barriers (`s < p`, Identically Zero Jacobian Rows)

| `(s, p, q)` | `n_vars` | `n_eqs` | `exact_rank` | Zero-Gradient Inconsistent Equation(s) | Why `rank == min(n, m)` Still Holds |
|---|---:|---:|---:|---|---|
| `PEP(5,6,7)` | 15 | 56 | 15 | `CL(r=6,[[[[[t]]]]])` (`bᵀ A⁵ 1 ≡ 0 ≠ 1/720`) | Remaining 55 rows still span `ℝ¹⁵` |
| `PEP(5,6,8)` | 15 | 103 | 15 | `CL(r=6,[[[[[t]]]]])` (`bᵀ A⁵ 1 ≡ 0 ≠ 1/720`) | Remaining 102 rows still span `ℝ¹⁵` |

#### Float64 Ill-Conditioning Audit (Why Exact `𝔽_P` Certification Matters)

In 5 high-stage, order-8 cases (`s in {12, 13}, q = 8`), individual random float64 points had condition numbers `κ ~ 10⁸–10¹¹` causing 1–2 seeds to dip slightly below the float64 rank threshold, while both 5-seed median consensus AND two independent primes (`P_1, P_2`) prove **exact full rank**:

| `(s, p, q)` | `n_vars` | `n_eqs` | Exact Rank (`P₁` / `P₂`) | Float64 Ranks (5 seeds) | Median κ(J) | Median `σ_min` |
|---|---:|---:|:---:|---|---:|---:|
| `PEP(13,2,8)` | 91 | 87 | 87 / 87 | `[87, 87, 87, 86, 87]` | 3.83e+10 | 2.08e-10 |
| `PEP(12,3,8)` | 78 | 88 | 78 / 78 | `[78, 78, 78, 77, 78]` | 8.19e+07 | 4.96e-08 |
| `PEP(13,3,8)` | 91 | 88 | 88 / 88 | `[88, 88, 88, 87, 88]` | 2.75e+10 | 6.41e-10 |
| `PEP(13,4,8)` | 91 | 89 | 89 / 89 | `[89, 87, 89, 87, 89]` | 3.24e+10 | 1.34e-09 |
| `PEP(13,5,8)` | 91 | 94 | 91 / 91 | `[91, 89, 91, 91, 91]` | 2.40e+09 | 8.68e-09 |

### Unconstrained Generic Rank Matrix for `q = 6`

| `s` | `n_vars` | `p=2` (`m=21`) | `p=3` (`m=22`) | `p=4` (`m=23`) | `p=5` (`m=28`) |
|---:|---:|---:|---:|---:|---:|
| 5 | 15 | rk=15, cd=6, κ=2.2e+05 | rk=15, cd=7, κ=1.2e+05 | rk=15, cd=8, κ=5.2e+05 | rk=15, cd=13, κ=5.8e+05 |
| 6 | 21 | rk=21, cd=0, κ=1.4e+06 | rk=21, cd=1, κ=4.1e+06 | rk=21, cd=2, κ=3.3e+06 | rk=21, cd=7, κ=1.7e+06 |
| 7 | 28 | rk=21, cd=0, κ=3.9e+06 | rk=22, cd=0, κ=3.4e+06 | rk=23, cd=0, κ=9.1e+06 | rk=28, cd=0, κ=2.0e+08 |
| 8 | 36 | rk=21, cd=0, κ=1.5e+05 | rk=22, cd=0, κ=1.6e+05 | rk=23, cd=0, κ=1.1e+06 | rk=28, cd=0, κ=8.2e+05 |
| 9 | 45 | rk=21, cd=0, κ=1.7e+05 | rk=22, cd=0, κ=2.1e+05 | rk=23, cd=0, κ=6.2e+06 | rk=28, cd=0, κ=1.3e+06 |
| 10 | 55 | rk=21, cd=0, κ=4.5e+05 | rk=22, cd=0, κ=2.7e+05 | rk=23, cd=0, κ=5.1e+05 | rk=28, cd=0, κ=2.6e+05 |
| 11 | 66 | rk=21, cd=0, κ=5.5e+05 | rk=22, cd=0, κ=1.9e+06 | rk=23, cd=0, κ=1.5e+05 | rk=28, cd=0, κ=8.8e+04 |
| 12 | 78 | rk=21, cd=0, κ=7.8e+04 | rk=22, cd=0, κ=1.6e+05 | rk=23, cd=0, κ=2.9e+05 | rk=28, cd=0, κ=2.3e+05 |
| 13 | 91 | rk=21, cd=0, κ=4.1e+04 | rk=22, cd=0, κ=4.6e+04 | rk=23, cd=0, κ=1.5e+05 | rk=28, cd=0, κ=6.9e+05 |

*(Cell format: `rk` = exact generic Jacobian rank, `cd = n_eqs - rk` = generic codimension, κ = median float64 condition number across 5 seeds; `[s<p!]` = contains identically-zero-gradient inconsistent classical row.)*

### Unconstrained Generic Rank Matrix for `q = 7`

| `s` | `n_vars` | `p=2` (`m=40`) | `p=3` (`m=41`) | `p=4` (`m=42`) | `p=5` (`m=47`) | `p=6` (`m=56`) |
|---:|---:|---:|---:|---:|---:|---:|
| 5 | 15 | rk=15, cd=25, κ=2.2e+06 | rk=15, cd=26, κ=2.0e+05 | rk=15, cd=27, κ=7.0e+05 | rk=15, cd=32, κ=1.7e+05 | rk=15, cd=41, κ=1.2e+04 **[s<p!]** |
| 6 | 21 | rk=21, cd=19, κ=8.6e+05 | rk=21, cd=20, κ=7.0e+06 | rk=21, cd=21, κ=7.7e+05 | rk=21, cd=26, κ=3.0e+06 | rk=21, cd=35, κ=2.5e+05 |
| 7 | 28 | rk=28, cd=12, κ=1.4e+07 | rk=28, cd=13, κ=3.9e+05 | rk=28, cd=14, κ=6.6e+06 | rk=28, cd=19, κ=1.4e+06 | rk=28, cd=28, κ=6.3e+05 |
| 8 | 36 | rk=36, cd=4, κ=3.2e+07 | rk=36, cd=5, κ=9.3e+06 | rk=36, cd=6, κ=1.2e+07 | rk=36, cd=11, κ=8.6e+06 | rk=36, cd=20, κ=9.6e+05 |
| 9 | 45 | rk=40, cd=0, κ=3.2e+09 | rk=41, cd=0, κ=5.9e+08 | rk=42, cd=0, κ=3.8e+09 | rk=45, cd=2, κ=2.7e+08 | rk=45, cd=11, κ=2.0e+07 |
| 10 | 55 | rk=40, cd=0, κ=7.2e+08 | rk=41, cd=0, κ=9.5e+07 | rk=42, cd=0, κ=7.9e+07 | rk=47, cd=0, κ=1.1e+08 | rk=55, cd=1, κ=7.4e+07 |
| 11 | 66 | rk=40, cd=0, κ=3.5e+08 | rk=41, cd=0, κ=5.3e+07 | rk=42, cd=0, κ=2.7e+06 | rk=47, cd=0, κ=9.0e+07 | rk=56, cd=0, κ=2.6e+08 |
| 12 | 78 | rk=40, cd=0, κ=1.7e+08 | rk=41, cd=0, κ=2.9e+08 | rk=42, cd=0, κ=1.4e+07 | rk=47, cd=0, κ=1.9e+07 | rk=56, cd=0, κ=1.5e+07 |
| 13 | 91 | rk=40, cd=0, κ=2.4e+07 | rk=41, cd=0, κ=1.6e+07 | rk=42, cd=0, κ=4.0e+07 | rk=47, cd=0, κ=3.0e+07 | rk=56, cd=0, κ=7.3e+06 |

*(Cell format: `rk` = exact generic Jacobian rank, `cd = n_eqs - rk` = generic codimension, κ = median float64 condition number across 5 seeds; `[s<p!]` = contains identically-zero-gradient inconsistent classical row.)*

### Unconstrained Generic Rank Matrix for `q = 8`

| `s` | `n_vars` | `p=2` (`m=87`) | `p=3` (`m=88`) | `p=4` (`m=89`) | `p=5` (`m=94`) | `p=6` (`m=103`) |
|---:|---:|---:|---:|---:|---:|---:|
| 5 | 15 | rk=15, cd=72, κ=2.1e+05 | rk=15, cd=73, κ=8.4e+04 | rk=15, cd=74, κ=5.6e+04 | rk=15, cd=79, κ=4.5e+05 | rk=15, cd=88, κ=3.1e+04 **[s<p!]** |
| 6 | 21 | rk=21, cd=66, κ=3.5e+05 | rk=21, cd=67, κ=2.0e+06 | rk=21, cd=68, κ=8.5e+04 | rk=21, cd=73, κ=6.5e+05 | rk=21, cd=82, κ=6.5e+04 |
| 7 | 28 | rk=28, cd=59, κ=1.7e+07 | rk=28, cd=60, κ=9.8e+06 | rk=28, cd=61, κ=7.2e+06 | rk=28, cd=66, κ=1.8e+06 | rk=28, cd=75, κ=5.2e+04 |
| 8 | 36 | rk=36, cd=51, κ=1.8e+07 | rk=36, cd=52, κ=1.0e+07 | rk=36, cd=53, κ=2.4e+06 | rk=36, cd=58, κ=8.3e+06 | rk=36, cd=67, κ=2.5e+05 |
| 9 | 45 | rk=45, cd=42, κ=3.1e+07 | rk=45, cd=43, κ=7.2e+06 | rk=45, cd=44, κ=2.5e+06 | rk=45, cd=49, κ=1.9e+07 | rk=45, cd=58, κ=2.4e+06 |
| 10 | 55 | rk=55, cd=32, κ=3.1e+08 | rk=55, cd=33, κ=5.4e+07 | rk=55, cd=34, κ=1.4e+07 | rk=55, cd=39, κ=3.4e+08 | rk=55, cd=48, κ=5.9e+06 |
| 11 | 66 | rk=66, cd=21, κ=1.1e+08 | rk=66, cd=22, κ=1.0e+08 | rk=66, cd=23, κ=3.7e+09 | rk=66, cd=28, κ=2.0e+08 | rk=66, cd=37, κ=1.1e+07 |
| 12 | 78 | rk=78, cd=9, κ=3.7e+08 | rk=78, cd=10, κ=8.2e+07 | rk=78, cd=11, κ=4.6e+08 | rk=78, cd=16, κ=2.1e+08 | rk=78, cd=25, κ=5.9e+07 |
| 13 | 91 | rk=87, cd=0, κ=3.8e+10 | rk=88, cd=0, κ=2.8e+10 | rk=89, cd=0, κ=3.2e+10 | rk=91, cd=3, κ=2.4e+09 | rk=91, cd=12, κ=3.4e+09 |

*(Cell format: `rk` = exact generic Jacobian rank, `cd = n_eqs - rk` = generic codimension, κ = median float64 condition number across 5 seeds; `[s<p!]` = contains identically-zero-gradient inconsistent classical row.)*

## 2. Simplifying-Assumption Syzygy Collapse Matrix

> [!IMPORTANT]
> **Methodological Note on Effective Deficit:** On a manifold `M` of active dimension `d_{\text{act}}` with `m_{\text{surv}}` surviving equations, the local tangent Jacobian `J_{\text{surv}} T \in \mathbb{R}^{m_{\text{surv}} \times d}` can NEVER have rank exceeding `\min(m_{\text{surv}}, d)`. Hence naive `rank(J_surv T) - dim_M` falsely saturates at `0` even for massively overdetermined systems! To measure the **true** algebraic count of independent surviving equations `r_{\text{indep}}(\mathcal{M}, p, q)`, we compute the exact `𝔽_P` rank of `J_surv T` in the asymptotic regime `dim(M) > n_eqs` (`s = 15/16`; `s = 26` for `3S*`; `s = 24/49` for `2N`), verify `rk([J_surv T, r_surv]) == rk(J_surv T)` (confirming every syzygy is **100% zero-preserving**), subtract any dead decoupled-stage parameters (detected via `rank_local < min(r_indep, dim_M)` with `zero_preserving=False`), and report:
> `Net Effective Deficit = r_indep - d_act(s)`

### 2A. Intrinsic Asymptotic Syzygy Collapse (`dim_M > n_eqs`)

| Ansatz Manifold | `p=3,q=7` (41 eqs): `zero / r_indep (syz)` | `p=4,q=7` (42 eqs): `zero / r_indep (syz)` | `p=4,q=8` (89 eqs): `zero / r_indep (syz)` | `p=5,q=8` (94 eqs): `zero / r_indep (syz)` | Syzygy Linearity | `P₂` Verified? |
|---|---:|---:|---:|---:|:---:|:---:|
| `Unconstrained` |  0 / **41** ( 0) |  0 / **42** ( 0) |  0 / **89** ( 0) |  0 / **94** ( 0) | EXACT LINEAR | — |
| `Q(q)` |  7 / **34** ( 0) |  7 / **35** ( 0) |  8 / **81** ( 0) |  8 / **86** ( 0) | EXACT LINEAR | YES |
| `C(2)` |  0 / **36** ( 5) |  0 / **36** ( 6) |  0 / **74** (15) |  0 / **75** (19) | NONLINEAR POLY | YES |
| `C(2)+Q(q)` |  8 / **29** ( 4) |  9 / **29** ( 4) | 10 / **66** (13) | 12 / **67** (15) | NONLINEAR POLY | YES |
| `C(2)_nob2` |  0 / **37** ( 4) |  0 / **37** ( 5) |  0 / **75** (14) |  0 / **76** (18) | NONLINEAR POLY | YES |
| `C(2)_nob2+Q(q)` |  7 / **30** ( 4) |  7 / **30** ( 5) |  8 / **67** (14) |  8 / **68** (18) | NONLINEAR POLY | YES |
| `C(2)_col2+Q(q)` |  8 / **25** ( 8) |  9 / **25** ( 8) | 10 / **56** (23) | 12 / **57** (25) | EXACT LINEAR | YES |
| `C(3)` |  0 / **33** ( 8) |  0 / **33** ( 9) |  0 / **66** (23) |  0 / **66** (28) | NONLINEAR POLY | YES |
| `C(3)+Q(q)` |  9 / **26** ( 6) | 10 / **26** ( 6) | 11 / **58** (20) | 14 / **58** (22) | NONLINEAR POLY | YES |
| `C(3)_strong+Q(q)` | 10 / **17** (14) | 11 / **17** (14) | 12 / **37** (40) | 16 / **37** (41) | EXACT LINEAR | YES |
| `D(1)` |  0 / **35** ( 6) |  0 / **35** ( 7) |  0 / **78** (11) |  0 / **79** (15) | NONLINEAR POLY | YES |
| `D(1)+Q(q)` |  8 / **29** ( 4) |  9 / **29** ( 4) | 10 / **71** ( 8) | 11 / **72** (11) | EXACT LINEAR | YES |
| `D(2)` |  0 / **39** ( 2) |  0 / **39** ( 3) |  0 / **86** ( 3) |  0 / **88** ( 6) | NONLINEAR POLY | YES |
| `D(2)+Q(q)` |  7 / **33** ( 1) |  8 / **33** ( 1) |  9 / **78** ( 2) | 10 / **81** ( 3) | NONLINEAR POLY | YES |
| `D(1)+D(2)_skip2+Q(q)` |  8 / **29** ( 4) |  9 / **29** ( 4) | 10 / **69** (10) | 11 / **69** (14) | EXACT LINEAR | YES |
| `C(2)+D(1)` |  0 / **21** (20) |  0 / **21** (21) |  0 / **47** (42) |  0 / **47** (47) | NONLINEAR POLY | YES |
| `C(2)+D(1)+Q(q)` | 18 / **14** ( 9) | 19 / **14** ( 9) | 24 / **33** (32) | 26 / **34** (34) | EXACT LINEAR | YES |
| `C(2)_col2+D(1)+Q(q)` | 20 / **10** (11) | 21 / **10** (11) | 26 / **23** (40) | 27 / **24** (43) | EXACT LINEAR | YES |
| `C(3)+D(1)` |  0 / **18** (23) |  0 / **18** (24) |  0 / **40** (49) |  0 / **40** (54) | NONLINEAR POLY | YES |
| `C(3)+D(1)+Q(q)` | 18 / **14** ( 9) | 19 / **14** ( 9) | 24 / **32** (33) | 28 / **32** (34) | EXACT LINEAR | YES |
| `C(3)_strong+D(1)+Q(q)` | 20 / ** 8** (13) | 21 / ** 8** (13) | 26 / **18** (45) | 31 / **18** (45) | EXACT LINEAR | YES |
| `C(2)+D(2)` |  0 / **32** ( 9) |  0 / **32** (10) |  0 / **68** (21) |  0 / **68** (26) | NONLINEAR POLY | YES |
| `C(2)+D(2)+Q(q)` |  8 / **27** ( 6) |  9 / **27** ( 6) | 10 / **62** (17) | 14 / **62** (18) | NONLINEAR POLY | YES |
| `C(3)+D(2)` |  0 / **25** (16) |  0 / **25** (17) |  0 / **51** (38) |  0 / **51** (43) | NONLINEAR POLY | YES |
| `C(3)+D(2)+Q(q)` |  9 / **21** (11) | 10 / **21** (11) | 11 / **46** (32) | 15 / **46** (33) | NONLINEAR POLY | YES |
| `SymQuad+D(1)` |  0 / **33** ( 8) |  0 / **33** ( 9) |  0 / **75** (14) |  0 / **76** (18) | NONLINEAR POLY | YES |
| `SymQuad+D(1)+Q(q)` |  8 / **29** ( 4) |  9 / **29** ( 4) | 10 / **71** ( 8) | 11 / **72** (11) | EXACT LINEAR | YES |
| `SymQuad+C(2)+D(1)+Q(q)` | 18 / **14** ( 9) | 19 / **14** ( 9) | 24 / **33** (32) | 26 / **34** (34) | EXACT LINEAR | YES |
| `SymQuad+C(2)_col2+D(1)+Q(q)` | 20 / **10** (11) | 21 / **10** (11) | 26 / **23** (40) | 27 / **24** (43) | EXACT LINEAR | YES |
| `2N` |  0 / **41** ( 0) |  0 / **42** ( 0) |  0 / **89** ( 0) |  0 / **94** ( 0) | EXACT LINEAR | — |
| `3S*` |  0 / **41** ( 0) |  0 / **42** ( 0) |  0 / **89** ( 0) |  0 / **94** ( 0) | EXACT LINEAR | — |

*(Note: Strict `D(1)+D(2)` and 1-column-relaxed `D(1)+D(2)` are provably EMPTY for all explicit RK methods with `Q(2)`/`Q(3)`; pure `D(2)` denotes `k = 2` alone without `D(1)`, and `D(1)+D(2)_skip2+Q(q)` skips columns `j = 1, s - 1`.)*

### 2B. Target-`s` Feasibility & Net Effective Deficit Tables

#### `q = 7, p = 3` (`41` equations) across `s in {7, 8, 9}`

| Ansatz Manifold | `zero` | `r_indep` | `s=7` (`dim_act` / **Deficit**) | `s=8` (`dim_act` / **Deficit**) | `s=9` (`dim_act` / **Deficit**) |
|---|---:|---:|---:|---:|---:|
| `Unconstrained` | 0 | **41** | d=28 / +13 | d=36 / +5 | d=45 / **-4 ★** |
| `Q(7)` | 7 | **34** | d=21 / +13 | d=29 / +5 | d=38 / **-4 ★** |
| `C(2)` | 0 | **36** | d=22 / +14 | d=29 / +7 | d=37 / **-1 ★** |
| `C(2)+Q(7)` | 8 | **29** | d=15 / +14 | d=22 / +7 | d=30 / **-1 ★** |
| `C(2)_nob2` | 0 | **37** | d=23 / +14 | d=30 / +7 | d=38 / **-1 ★** |
| `C(2)_nob2+Q(7)` | 7 | **30** | d=16 / +14 | d=23 / +7 | d=31 / **-1 ★** |
| `C(2)_col2+Q(7)` | 8 | **25** | d=10 / +15 | d=16 / +9 | d=23 / +2 |
| `C(3)` | 0 | **33** | d=17 / +16 | d=23 / +10 | d=30 / +3 |
| `C(3)+Q(7)` | 9 | **26** | d=10 / +16 | d=16 / +10 | d=23 / +3 |
| `C(3)_strong+Q(7)` | 10 | **17** | d=6 / +11 | d=11 / +6 | d=17 / **+0 ★** |
| `D(1)` | 0 | **35** | d=21 / +14 | d=28 / +7 | d=36 / **-1 ★** |
| `D(1)+Q(7)` | 8 | **29** | d=15 / +14 | d=22 / +7 | d=30 / **-1 ★** |
| `D(2)` | 0 | **39** | d=21 / +18 | d=28 / +11 | d=36 / +3 |
| `D(2)+Q(7)` | 7 | **33** | d=15 / +18 | d=22 / +11 | d=30 / +3 |
| `D(1)+D(2)_skip2+Q(7)` | 8 | **29** | d=11 / +18 | d=17 / +12 | d=24 / +5 |
| `C(2)+D(1)` | 0 | **21** | d=15 / +6 | d=21 / **+0 ★** | d=28 / **-7 ★** |
| `C(2)+D(1)+Q(7)` | 18 | **14** | d=10 / +4 | d=16 / **-2 ★** | d=23 / **-9 ★** |
| `C(2)_col2+D(1)+Q(7)` | 20 | **10** | d=6 / +4 | d=11 / **-1 ★** | d=17 / **-7 ★** |
| `C(3)+D(1)` | 0 | **18** | d=10 / +8 | d=15 / +3 | d=21 / **-3 ★** |
| `C(3)+D(1)+Q(7)` | 18 | **14** | d=6 / +8 | d=11 / +3 | d=17 / **-3 ★** |
| `C(3)_strong+D(1)+Q(7)` | 20 | **8** | d=3 / +5 | d=7 / +1 | d=12 / **-4 ★** |
| `C(2)+D(2)` | 0 | **32** | d=15 / +17 | d=21 / +11 | d=28 / +4 |
| `C(2)+D(2)+Q(7)` | 8 | **27** | d=10 / +17 | d=16 / +11 | d=23 / +4 |
| `C(3)+D(2)` | 0 | **25** | d=10 / +15 | d=15 / +10 | d=21 / +4 |
| `C(3)+D(2)+Q(7)` | 9 | **21** | d=6 / +15 | d=11 / +10 | d=17 / +4 |
| `SymQuad+D(1)` | 0 | **33** | d=16 / +17 | d=22 / +11 | d=29 / +4 |
| `SymQuad+D(1)+Q(7)` | 8 | **29** | d=12 / +17 | d=18 / +11 | d=25 / +4 |
| `SymQuad+C(2)+D(1)+Q(7)` | 18 | **14** | INFEAS | d=8[-4d] / +6 | d=13[-5d] / +1 |
| `SymQuad+C(2)_col2+D(1)+Q(7)` | 20 | **10** | INFEAS | INFEAS | INFEAS |
| `2N` | 0 | **41** | d=13 / +28 | d=15 / +26 | d=17 / +24 |
| `3S*` | 0 | **41** | d=22 / +19 | d=26 / +15 | d=30 / +11 |

#### `q = 7, p = 4` (`42` equations) across `s in {7, 8, 9}`

| Ansatz Manifold | `zero` | `r_indep` | `s=7` (`dim_act` / **Deficit**) | `s=8` (`dim_act` / **Deficit**) | `s=9` (`dim_act` / **Deficit**) |
|---|---:|---:|---:|---:|---:|
| `Unconstrained` | 0 | **42** | d=28 / +14 | d=36 / +6 | d=45 / **-3 ★** |
| `Q(7)` | 7 | **35** | d=21 / +14 | d=29 / +6 | d=38 / **-3 ★** |
| `C(2)` | 0 | **36** | d=22 / +14 | d=29 / +7 | d=37 / **-1 ★** |
| `C(2)+Q(7)` | 9 | **29** | d=15 / +14 | d=22 / +7 | d=30 / **-1 ★** |
| `C(2)_nob2` | 0 | **37** | d=23 / +14 | d=30 / +7 | d=38 / **-1 ★** |
| `C(2)_nob2+Q(7)` | 7 | **30** | d=16 / +14 | d=23 / +7 | d=31 / **-1 ★** |
| `C(2)_col2+Q(7)` | 9 | **25** | d=10 / +15 | d=16 / +9 | d=23 / +2 |
| `C(3)` | 0 | **33** | d=17 / +16 | d=23 / +10 | d=30 / +3 |
| `C(3)+Q(7)` | 10 | **26** | d=10 / +16 | d=16 / +10 | d=23 / +3 |
| `C(3)_strong+Q(7)` | 11 | **17** | d=6 / +11 | d=11 / +6 | d=17 / **+0 ★** |
| `D(1)` | 0 | **35** | d=21 / +14 | d=28 / +7 | d=36 / **-1 ★** |
| `D(1)+Q(7)` | 9 | **29** | d=15 / +14 | d=22 / +7 | d=30 / **-1 ★** |
| `D(2)` | 0 | **39** | d=21 / +18 | d=28 / +11 | d=36 / +3 |
| `D(2)+Q(7)` | 8 | **33** | d=15 / +18 | d=22 / +11 | d=30 / +3 |
| `D(1)+D(2)_skip2+Q(7)` | 9 | **29** | d=11 / +18 | d=17 / +12 | d=24 / +5 |
| `C(2)+D(1)` | 0 | **21** | d=15 / +6 | d=21 / **+0 ★** | d=28 / **-7 ★** |
| `C(2)+D(1)+Q(7)` | 19 | **14** | d=10 / +4 | d=16 / **-2 ★** | d=23 / **-9 ★** |
| `C(2)_col2+D(1)+Q(7)` | 21 | **10** | d=6 / +4 | d=11 / **-1 ★** | d=17 / **-7 ★** |
| `C(3)+D(1)` | 0 | **18** | d=10 / +8 | d=15 / +3 | d=21 / **-3 ★** |
| `C(3)+D(1)+Q(7)` | 19 | **14** | d=6 / +8 | d=11 / +3 | d=17 / **-3 ★** |
| `C(3)_strong+D(1)+Q(7)` | 21 | **8** | d=3 / +5 | d=7 / +1 | d=12 / **-4 ★** |
| `C(2)+D(2)` | 0 | **32** | d=15 / +17 | d=21 / +11 | d=28 / +4 |
| `C(2)+D(2)+Q(7)` | 9 | **27** | d=10 / +17 | d=16 / +11 | d=23 / +4 |
| `C(3)+D(2)` | 0 | **25** | d=10 / +15 | d=15 / +10 | d=21 / +4 |
| `C(3)+D(2)+Q(7)` | 10 | **21** | d=6 / +15 | d=11 / +10 | d=17 / +4 |
| `SymQuad+D(1)` | 0 | **33** | d=16 / +17 | d=22 / +11 | d=29 / +4 |
| `SymQuad+D(1)+Q(7)` | 9 | **29** | d=12 / +17 | d=18 / +11 | d=25 / +4 |
| `SymQuad+C(2)+D(1)+Q(7)` | 19 | **14** | INFEAS | d=8[-4d] / +6 | d=13[-5d] / +1 |
| `SymQuad+C(2)_col2+D(1)+Q(7)` | 21 | **10** | INFEAS | INFEAS | INFEAS |
| `2N` | 0 | **42** | d=13 / +29 | d=15 / +27 | d=17 / +25 |
| `3S*` | 0 | **42** | d=22 / +20 | d=26 / +16 | d=30 / +12 |

#### `q = 8, p = 4` (`89` equations) across `s in {9, 10, 11, 12}`

| Ansatz Manifold | `zero` | `r_indep` | `s=9` (`dim_act` / **Deficit**) | `s=10` (`dim_act` / **Deficit**) | `s=11` (`dim_act` / **Deficit**) | `s=12` (`dim_act` / **Deficit**) |
|---|---:|---:|---:|---:|---:|---:|
| `Unconstrained` | 0 | **89** | d=45 / +44 | d=55 / +34 | d=66 / +23 | d=78 / +11 |
| `Q(8)` | 8 | **81** | d=37 / +44 | d=47 / +34 | d=58 / +23 | d=70 / +11 |
| `C(2)` | 0 | **74** | d=37 / +37 | d=46 / +28 | d=56 / +18 | d=67 / +7 |
| `C(2)+Q(8)` | 10 | **66** | d=29 / +37 | d=38 / +28 | d=48 / +18 | d=59 / +7 |
| `C(2)_nob2` | 0 | **75** | d=38 / +37 | d=47 / +28 | d=57 / +18 | d=68 / +7 |
| `C(2)_nob2+Q(8)` | 8 | **67** | d=30 / +37 | d=39 / +28 | d=49 / +18 | d=60 / +7 |
| `C(2)_col2+Q(8)` | 10 | **56** | d=22 / +34 | d=30 / +26 | d=39 / +17 | d=49 / +7 |
| `C(3)` | 0 | **66** | d=30 / +36 | d=38 / +28 | d=47 / +19 | d=57 / +9 |
| `C(3)+Q(8)` | 11 | **58** | d=22 / +36 | d=30 / +28 | d=39 / +19 | d=49 / +9 |
| `C(3)_strong+Q(8)` | 12 | **37** | d=16 / +21 | d=23 / +14 | d=31 / +6 | d=40 / **-3 ★** |
| `D(1)` | 0 | **78** | d=36 / +42 | d=45 / +33 | d=55 / +23 | d=66 / +12 |
| `D(1)+Q(8)` | 10 | **71** | d=29 / +42 | d=38 / +33 | d=48 / +23 | d=59 / +12 |
| `D(2)` | 0 | **86** | d=36 / +50 | d=45 / +41 | d=55 / +31 | d=66 / +20 |
| `D(2)+Q(8)` | 9 | **78** | d=29 / +49 | d=38 / +40 | d=48 / +30 | d=59 / +19 |
| `D(1)+D(2)_skip2+Q(8)` | 10 | **69** | d=23 / +46 | d=31 / +38 | d=40 / +29 | d=50 / +19 |
| `C(2)+D(1)` | 0 | **47** | d=28 / +19 | d=36 / +11 | d=45 / +2 | d=55 / **-8 ★** |
| `C(2)+D(1)+Q(8)` | 24 | **33** | d=22 / +11 | d=30 / +3 | d=39 / **-6 ★** | d=49 / **-16 ★** |
| `C(2)_col2+D(1)+Q(8)` | 26 | **23** | d=16 / +7 | d=23 / **+0 ★** | d=31 / **-8 ★** | d=40 / **-17 ★** |
| `C(3)+D(1)` | 0 | **40** | d=21 / +19 | d=28 / +12 | d=36 / +4 | d=45 / **-5 ★** |
| `C(3)+D(1)+Q(8)` | 24 | **32** | d=16 / +16 | d=23 / +9 | d=31 / +1 | d=40 / **-8 ★** |
| `C(3)_strong+D(1)+Q(8)` | 26 | **18** | d=11 / +7 | d=17 / +1 | d=24 / **-6 ★** | d=32 / **-14 ★** |
| `C(2)+D(2)` | 0 | **68** | d=28 / +40 | d=36 / +32 | d=45 / +23 | d=55 / +13 |
| `C(2)+D(2)+Q(8)` | 10 | **62** | d=22 / +40 | d=30 / +32 | d=39 / +23 | d=49 / +13 |
| `C(3)+D(2)` | 0 | **51** | d=21 / +30 | d=28 / +23 | d=36 / +15 | d=45 / +6 |
| `C(3)+D(2)+Q(8)` | 11 | **46** | d=16 / +30 | d=23 / +23 | d=31 / +15 | d=40 / +6 |
| `SymQuad+D(1)` | 0 | **75** | d=29 / +46 | d=37 / +38 | d=46 / +29 | d=56 / +19 |
| `SymQuad+D(1)+Q(8)` | 10 | **71** | d=25 / +46 | d=33 / +38 | d=42 / +29 | d=52 / +19 |
| `SymQuad+C(2)+D(1)+Q(8)` | 24 | **33** | d=13[-5d] / +20 | d=19[-6d] / +14 | d=26[-7d] / +7 | d=34[-8d] / **-1 ★** |
| `SymQuad+C(2)_col2+D(1)+Q(8)` | 26 | **23** | INFEAS | d=9[-9d] / +14 | d=14[-11d] / +9 | d=20[-13d] / +3 |
| `2N` | 0 | **89** | d=17 / +72 | d=19 / +70 | d=21 / +68 | d=23 / +66 |
| `3S*` | 0 | **89** | d=30 / +59 | d=34 / +55 | d=38 / +51 | d=42 / +47 |

#### `q = 8, p = 5` (`94` equations) across `s in {9, 10, 11, 12}`

| Ansatz Manifold | `zero` | `r_indep` | `s=9` (`dim_act` / **Deficit**) | `s=10` (`dim_act` / **Deficit**) | `s=11` (`dim_act` / **Deficit**) | `s=12` (`dim_act` / **Deficit**) |
|---|---:|---:|---:|---:|---:|---:|
| `Unconstrained` | 0 | **94** | d=45 / +49 | d=55 / +39 | d=66 / +28 | d=78 / +16 |
| `Q(8)` | 8 | **86** | d=37 / +49 | d=47 / +39 | d=58 / +28 | d=70 / +16 |
| `C(2)` | 0 | **75** | d=37 / +38 | d=46 / +29 | d=56 / +19 | d=67 / +8 |
| `C(2)+Q(8)` | 12 | **67** | d=29 / +38 | d=38 / +29 | d=48 / +19 | d=59 / +8 |
| `C(2)_nob2` | 0 | **76** | d=38 / +38 | d=47 / +29 | d=57 / +19 | d=68 / +8 |
| `C(2)_nob2+Q(8)` | 8 | **68** | d=30 / +38 | d=39 / +29 | d=49 / +19 | d=60 / +8 |
| `C(2)_col2+Q(8)` | 12 | **57** | d=22 / +35 | d=30 / +27 | d=39 / +18 | d=49 / +8 |
| `C(3)` | 0 | **66** | d=30 / +36 | d=38 / +28 | d=47 / +19 | d=57 / +9 |
| `C(3)+Q(8)` | 14 | **58** | d=22 / +36 | d=30 / +28 | d=39 / +19 | d=49 / +9 |
| `C(3)_strong+Q(8)` | 16 | **37** | d=16 / +21 | d=23 / +14 | d=31 / +6 | d=40 / **-3 ★** |
| `D(1)` | 0 | **79** | d=36 / +43 | d=45 / +34 | d=55 / +24 | d=66 / +13 |
| `D(1)+Q(8)` | 11 | **72** | d=29 / +43 | d=38 / +34 | d=48 / +24 | d=59 / +13 |
| `D(2)` | 0 | **88** | d=36 / +52 | d=45 / +43 | d=55 / +33 | d=66 / +22 |
| `D(2)+Q(8)` | 10 | **81** | d=29 / +52 | d=38 / +43 | d=48 / +33 | d=59 / +22 |
| `D(1)+D(2)_skip2+Q(8)` | 11 | **69** | d=23 / +46 | d=31 / +38 | d=40 / +29 | d=50 / +19 |
| `C(2)+D(1)` | 0 | **47** | d=28 / +19 | d=36 / +11 | d=45 / +2 | d=55 / **-8 ★** |
| `C(2)+D(1)+Q(8)` | 26 | **34** | d=22 / +12 | d=30 / +4 | d=39 / **-5 ★** | d=49 / **-15 ★** |
| `C(2)_col2+D(1)+Q(8)` | 27 | **24** | d=16 / +8 | d=23 / +1 | d=31 / **-7 ★** | d=40 / **-16 ★** |
| `C(3)+D(1)` | 0 | **40** | d=21 / +19 | d=28 / +12 | d=36 / +4 | d=45 / **-5 ★** |
| `C(3)+D(1)+Q(8)` | 28 | **32** | d=16 / +16 | d=23 / +9 | d=31 / +1 | d=40 / **-8 ★** |
| `C(3)_strong+D(1)+Q(8)` | 31 | **18** | d=11 / +7 | d=17 / +1 | d=24 / **-6 ★** | d=32 / **-14 ★** |
| `C(2)+D(2)` | 0 | **68** | d=28 / +40 | d=36 / +32 | d=45 / +23 | d=55 / +13 |
| `C(2)+D(2)+Q(8)` | 14 | **62** | d=22 / +40 | d=30 / +32 | d=39 / +23 | d=49 / +13 |
| `C(3)+D(2)` | 0 | **51** | d=21 / +30 | d=28 / +23 | d=36 / +15 | d=45 / +6 |
| `C(3)+D(2)+Q(8)` | 15 | **46** | d=16 / +30 | d=23 / +23 | d=31 / +15 | d=40 / +6 |
| `SymQuad+D(1)` | 0 | **76** | d=29 / +47 | d=37 / +39 | d=46 / +30 | d=56 / +20 |
| `SymQuad+D(1)+Q(8)` | 11 | **72** | d=25 / +47 | d=33 / +39 | d=42 / +30 | d=52 / +20 |
| `SymQuad+C(2)+D(1)+Q(8)` | 26 | **34** | d=13[-5d] / +21 | d=19[-6d] / +15 | d=26[-7d] / +8 | d=34[-8d] / **+0 ★** |
| `SymQuad+C(2)_col2+D(1)+Q(8)` | 27 | **24** | INFEAS | d=9[-9d] / +15 | d=14[-11d] / +10 | d=20[-13d] / +4 |
| `2N` | 0 | **94** | d=17 / +77 | d=19 / +75 | d=21 / +73 | d=23 / +71 |
| `3S*` | 0 | **94** | d=30 / +64 | d=34 / +60 | d=38 / +56 | d=42 / +52 |

*(Notation: `[-kd]` indicates `k` inert dead-stage parameters on `SymQuad+C(2)+D(1)` subtracted from `dim_M` to obtain active dimension `d`.)*

#### Bonus Higher-Classical-Order Targets: `PEP(8..9, 5, 7)` and `PEP(11..12, 6, 8)`

| Manifold | `PEP(8,5,7)` (47 eqs) | `PEP(9,5,7)` (47 eqs) | `PEP(11,6,8)` (103 eqs) | `PEP(12,6,8)` (103 eqs) |
|---|---:|---:|---:|---:|
| `Unconstrained` | r=47, d=36 (+11) | r=47, d=45 (+2) | r=103, d=66 (+37) | r=103, d=78 (+25) |
| `Q(q)` | r=40, d=29 (+11) | r=40, d=38 (+2) | r=95, d=58 (+37) | r=95, d=70 (+25) |
| `C(2)+D(1)+Q(q)` | r=15, d=16 (**-1 ★**) | r=15, d=23 (**-8 ★**) | r=35, d=39 (**-4 ★**) | r=35, d=49 (**-14 ★**) |
| `C(2)_col2+D(1)+Q(q)` | r=11, d=11 (**+0 ★**) | r=11, d=17 (**-6 ★**) | r=25, d=31 (**-6 ★**) | r=25, d=40 (**-15 ★**) |
| `C(3)+D(1)+Q(q)` | r=14, d=11 (+3) | r=14, d=17 (**-3 ★**) | r=32, d=31 (+1) | r=32, d=40 (**-8 ★**) |
| `C(3)_strong+D(1)+Q(q)` | r=8, d=7 (+1) | r=8, d=12 (**-4 ★**) | r=18, d=24 (**-6 ★**) | r=18, d=32 (**-14 ★**) |
| `SymQuad+C(2)+D(1)+Q(q)` | r=15, d=8 (+7) | r=15, d=13 (+2) | r=35, d=26 (+9) | r=35, d=34 (+1) |

### 2C. Exact Minimal Independent Equation Bases on Top Winning Manifolds

Any Generation-2 solver parameterizing one of the winning manifolds below needs ONLY to drive the listed `r_indep` basis equations to zero — all remaining classical and PEP equations vanish automatically by exact zero-preserving syzygies:

#### PEP(s, 3..4, 7) on `C(2)+D(1)+Q(7)` (`14` independent equations)

- `eq[ 8]`: `PEP(r=5,#0:1*[[[t,t]]]/2+1*[t,[[t]]]/1)`
- `eq[12]`: `PEP(r=6,#0:1*[[[[[t]]]]]/1)`
- `eq[13]`: `PEP(r=6,#1:1*[[[[t,t]]]]/2+-1*[t,[[[t]]]]/1)`
- `eq[16]`: `PEP(r=6,#4:1*[[[t,[t]]]]/1+-1*[[t,[[t]]]]/1+1*[[t],[[t]]]/1)`
- `eq[17]`: `PEP(r=6,#5:1*[[[t,t,t]]]/6+1*[t,t,[[t]]]/2)`
- `eq[18]`: `PEP(r=6,#6:1*[[t,[t,t]]]/2+1*[t,[t,[t]]]/1+-1*[[t],[t,t]]/2)`
- `eq[23]`: `PEP(r=7,#0:1*[[[[[t,t]]]]]/2+1*[t,[[[[t]]]]]/1)`
- `eq[24]`: `PEP(r=7,#1:1*[[[[t],[t]]]]/2+-1*[[[t],[[t]]]]/1)`
- `eq[25]`: `PEP(r=7,#2:1*[[[[t,[t]]]]]/1+1*[[t,[[[t]]]]]/1+-1*[[t],[[[t]]]]/1)`
- `eq[27]`: `PEP(r=7,#4:1*[[t,[[t,t]]]]/2+-1*[t,[[t,[t]]]]/1+-1*[[t],[[t,t]]]/2)`
- `eq[29]`: `PEP(r=7,#6:1*[[[t],[t,t]]]/2+1*[t,[[t],[t]]]/2)`
- `eq[30]`: `PEP(r=7,#7:1*[[[t,[[t]]]]]/1+1*[[[t]],[[t]]]/2)`
- `eq[31]`: `PEP(r=7,#8:1*[[[t,[t,t]]]]/2+-1*[t,[t,[[t]]]]/1+1*[[t,t],[[t]]]/2)`
- `eq[35]`: `PEP(r=7,#12:1*[t,[t,[t,t]]]/2+-1*[[t,t],[t,t]]/8)`

#### PEP(s, 3..4, 7) on `C(2)_col2+D(1)+Q(7)` (`10` independent equations)

- `eq[12]`: `PEP(r=6,#0:1*[[[[[t]]]]]/1)`
- `eq[13]`: `PEP(r=6,#1:1*[[[[t,t]]]]/2+-1*[t,[[[t]]]]/1)`
- `eq[16]`: `PEP(r=6,#4:1*[[[t,[t]]]]/1+-1*[[t,[[t]]]]/1+1*[[t],[[t]]]/1)`
- `eq[23]`: `PEP(r=7,#0:1*[[[[[t,t]]]]]/2+1*[t,[[[[t]]]]]/1)`
- `eq[24]`: `PEP(r=7,#1:1*[[[[t],[t]]]]/2+-1*[[[t],[[t]]]]/1)`
- `eq[25]`: `PEP(r=7,#2:1*[[[[t,[t]]]]]/1+1*[[t,[[[t]]]]]/1+-1*[[t],[[[t]]]]/1)`
- `eq[26]`: `PEP(r=7,#3:1*[[[[t,t,t]]]]/6+-1*[t,t,[[[t]]]]/2)`
- `eq[27]`: `PEP(r=7,#4:1*[[t,[[t,t]]]]/2+-1*[t,[[t,[t]]]]/1+-1*[[t],[[t,t]]]/2)`
- `eq[30]`: `PEP(r=7,#7:1*[[[t,[[t]]]]]/1+1*[[[t]],[[t]]]/2)`
- `eq[31]`: `PEP(r=7,#8:1*[[[t,[t,t]]]]/2+-1*[t,[t,[[t]]]]/1+1*[[t,t],[[t]]]/2)`

#### PEP(s, 3..4, 7) on `C(3)_strong+D(1)+Q(7)` (`8` independent equations)

- `eq[12]`: `PEP(r=6,#0:1*[[[[[t]]]]]/1)`
- `eq[13]`: `PEP(r=6,#1:1*[[[[t,t]]]]/2+-1*[t,[[[t]]]]/1)`
- `eq[16]`: `PEP(r=6,#4:1*[[[t,[t]]]]/1+-1*[[t,[[t]]]]/1+1*[[t],[[t]]]/1)`
- `eq[23]`: `PEP(r=7,#0:1*[[[[[t,t]]]]]/2+1*[t,[[[[t]]]]]/1)`
- `eq[24]`: `PEP(r=7,#1:1*[[[[t],[t]]]]/2+-1*[[[t],[[t]]]]/1)`
- `eq[25]`: `PEP(r=7,#2:1*[[[[t,[t]]]]]/1+1*[[t,[[[t]]]]]/1+-1*[[t],[[[t]]]]/1)`
- `eq[26]`: `PEP(r=7,#3:1*[[[[t,t,t]]]]/6+-1*[t,t,[[[t]]]]/2)`
- `eq[27]`: `PEP(r=7,#4:1*[[t,[[t,t]]]]/2+-1*[t,[[t,[t]]]]/1+-1*[[t],[[t,t]]]/2)`

#### PEP(s, 4, 8) on `C(2)_col2+D(1)+Q(8)` [EXACT 23x23 at s=10] (`23` independent equations)

- `eq[12]`: `PEP(r=6,#0:1*[[[[[t]]]]]/1)`
- `eq[13]`: `PEP(r=6,#1:1*[[[[t,t]]]]/2+-1*[t,[[[t]]]]/1)`
- `eq[16]`: `PEP(r=6,#4:1*[[[t,[t]]]]/1+-1*[[t,[[t]]]]/1+1*[[t],[[t]]]/1)`
- `eq[23]`: `PEP(r=7,#0:1*[[[[[t,t]]]]]/2+1*[t,[[[[t]]]]]/1)`
- `eq[24]`: `PEP(r=7,#1:1*[[[[t],[t]]]]/2+-1*[[[t],[[t]]]]/1)`
- `eq[25]`: `PEP(r=7,#2:1*[[[[t,[t]]]]]/1+1*[[t,[[[t]]]]]/1+-1*[[t],[[[t]]]]/1)`
- `eq[26]`: `PEP(r=7,#3:1*[[[[t,t,t]]]]/6+-1*[t,t,[[[t]]]]/2)`
- `eq[27]`: `PEP(r=7,#4:1*[[t,[[t,t]]]]/2+-1*[t,[[t,[t]]]]/1+-1*[[t],[[t,t]]]/2)`
- `eq[30]`: `PEP(r=7,#7:1*[[[t,[[t]]]]]/1+1*[[[t]],[[t]]]/2)`
- `eq[31]`: `PEP(r=7,#8:1*[[[t,[t,t]]]]/2+-1*[t,[t,[[t]]]]/1+1*[[t,t],[[t]]]/2)`
- `eq[42]`: `PEP(r=8,#0:1*[[[[[[[t]]]]]]]/1)`
- `eq[43]`: `PEP(r=8,#1:1*[[[[[[t,t]]]]]]/2+-1*[t,[[[[[t]]]]]]/1)`
- `eq[45]`: `PEP(r=8,#3:1*[[[[[t],[t]]]]]/2+1*[[[t],[[[t]]]]]/1)`
- `eq[46]`: `PEP(r=8,#4:1*[[[[[t,[t]]]]]]/1+-1*[[t,[[[[t]]]]]]/1+1*[[t],[[[[t]]]]]/1)`
- `eq[48]`: `PEP(r=8,#6:1*[[t,[[[t,t]]]]]/2+1*[t,[[[t,[t]]]]]/1+-1*[[t],[[[t,t]]]]/2)`
- `eq[50]`: `PEP(r=8,#8:1*[[[t],[[t,t]]]]/2+-1*[t,[[[t],[t]]]]/2)`
- `eq[51]`: `PEP(r=8,#9:1*[[t,[[t,[t]]]]]/1+-1*[[t],[[t,[t]]]]/1)`
- `eq[52]`: `PEP(r=8,#10:1*[[[[t],[[t]]]]]/1+-1*[[[[t]],[[t]]]]/2)`
- `eq[54]`: `PEP(r=8,#12:1*[[[[t,[[t]]]]]]/1+-1*[[[t,[[[t]]]]]]/1+-1*[[[t]],[[[t]]]]/1)`
- `eq[61]`: `PEP(r=8,#19:1*[[[t,[[t,t]]]]]/2+1*[t,[[t,[[t]]]]]/1+1*[[[t]],[[t,t]]]/2)`
- `eq[66]`: `PEP(r=8,#24:1*[[t,[[t],[t]]]]/2+-1*[[[t],[t,[t]]]]/1+-1*[[t],[[t],[t]]]/2)`
- `eq[68]`: `PEP(r=8,#26:1*[[[t,[t,[t]]]]]/1+1*[[t,[t,[[t]]]]]/1+-1*[[t],[t,[[t]]]]/1+(1 more))`
- `eq[74]`: `PEP(r=8,#32:1*[[[t,[t],[t]]]]/2+-1*[[t,[t],[[t]]]]/1+1*[[t],[t],[[t]]]/2)`

#### PEP(s, 4..6, 8) on `C(3)_strong+D(1)+Q(8)` [ONLY 18 eqs!] (`18` independent equations)

- `eq[17]`: `PEP(r=6,#0:1*[[[[[t]]]]]/1)`
- `eq[18]`: `PEP(r=6,#1:1*[[[[t,t]]]]/2+-1*[t,[[[t]]]]/1)`
- `eq[21]`: `PEP(r=6,#4:1*[[[t,[t]]]]/1+-1*[[t,[[t]]]]/1+1*[[t],[[t]]]/1)`
- `eq[28]`: `PEP(r=7,#0:1*[[[[[t,t]]]]]/2+1*[t,[[[[t]]]]]/1)`
- `eq[29]`: `PEP(r=7,#1:1*[[[[t],[t]]]]/2+-1*[[[t],[[t]]]]/1)`
- `eq[30]`: `PEP(r=7,#2:1*[[[[t,[t]]]]]/1+1*[[t,[[[t]]]]]/1+-1*[[t],[[[t]]]]/1)`
- `eq[31]`: `PEP(r=7,#3:1*[[[[t,t,t]]]]/6+-1*[t,t,[[[t]]]]/2)`
- `eq[32]`: `PEP(r=7,#4:1*[[t,[[t,t]]]]/2+-1*[t,[[t,[t]]]]/1+-1*[[t],[[t,t]]]/2)`
- `eq[47]`: `PEP(r=8,#0:1*[[[[[[[t]]]]]]]/1)`
- `eq[48]`: `PEP(r=8,#1:1*[[[[[[t,t]]]]]]/2+-1*[t,[[[[[t]]]]]]/1)`
- `eq[50]`: `PEP(r=8,#3:1*[[[[[t],[t]]]]]/2+1*[[[t],[[[t]]]]]/1)`
- `eq[51]`: `PEP(r=8,#4:1*[[[[[t,[t]]]]]]/1+-1*[[t,[[[[t]]]]]]/1+1*[[t],[[[[t]]]]]/1)`
- `eq[53]`: `PEP(r=8,#6:1*[[t,[[[t,t]]]]]/2+1*[t,[[[t,[t]]]]]/1+-1*[[t],[[[t,t]]]]/2)`
- `eq[55]`: `PEP(r=8,#8:1*[[[t],[[t,t]]]]/2+-1*[t,[[[t],[t]]]]/2)`
- `eq[57]`: `PEP(r=8,#10:1*[[[[t],[[t]]]]]/1+-1*[[[[t]],[[t]]]]/2)`
- `eq[59]`: `PEP(r=8,#12:1*[[[[t,[[t]]]]]]/1+-1*[[[t,[[[t]]]]]]/1+-1*[[[t]],[[[t]]]]/1)`
- `eq[66]`: `PEP(r=8,#19:1*[[[t,[[t,t]]]]]/2+1*[t,[[t,[[t]]]]]/1+1*[[[t]],[[t,t]]]/2)`
- `eq[71]`: `PEP(r=8,#24:1*[[t,[[t],[t]]]]/2+-1*[[[t],[t,[t]]]]/1+-1*[[t],[[t],[t]]]/2)`

## 3. Obstruction Tree Diagnosis (`PEP(7,3,7)` and `PEP(9,4,8)`)

We ran unconstrained `scipy.optimize.least_squares` (`lm` + `trf`) with exact analytical Jacobians from `eval_residual_and_jacobian_f64` and diagnosed every stuck local minimum using `diagnose_svd_obstruction`.

### Obstruction Profile: `PEP(7,3,7)` (`41` equations, `28` variables)

- **Probes run:** `16` seeds (`lm` + `trf`) | **Clean stuck minima:** `15` | **Strictly stationary (`\|r_{\text{null}}\|/\|r\| > 0.90`):** `5` | **Converged to 0:** `0`
- **Residual norm `||r||_2` (min / median / max):** `2.39e-08` / `3.83e-06` / `1.75e-04` (median `res_max` = `1.73e-06`)
- **SVD geometry at stuck minima:** Jacobian rank min/med = `28` / `28.0` (full rank `28` vars), **median left-nullspace obstruction fraction = `0.5185`**
- **Obstruction energy split:** Classical = `0.00%` | PEP annihilators = `100.00%`
- **Obstruction energy by tree order:** r=4: `5.3%` | r=5: `6.4%` | r=6: `24.3%` | r=7: `64.0%`
- **Direct impact of winning manifolds:** `C(2)+D(1)+Q(7)` **identically zeros `25.7%`** and `C(3)_strong+D(1)+Q(7)` **identically zeros `28.5%`** of the unconstrained left-nullspace obstruction energy (and eliminates most remaining blocking rows via exact linear syzygies)!

#### Top 12 Blocking Equations & Rooted Trees

| Rank | `eq_idx` | Equation Label | Order | Mean Energy % | Mean `|r_null|` | Top-5 Rate | Fate on `C(2)+D(1)+Q` | Fate on `C(2)_col2+D(1)+Q` | Fate on `C(3)_str+D(1)+Q` |
|---:|---:|---|---:|---:|---:|---:|:---:|:---:|:---:|
| 1 | 23 | `PEP(r=7,#1:1*[[[[t],[t]]]]/2+-1*[[[t],[[t]]]]/1)` | 7 | **8.97%** | 4.72e-06 | 40% | `BASIS_SURVIVES` | `BASIS_SURVIVES` | `BASIS_SURVIVES` |
| 2 | 28 | `PEP(r=7,#6:1*[[[t],[t,t]]]/2+1*[t,[[t],[t]]]/2)` | 7 | **6.32%** | 5.67e-06 | 40% | `BASIS_SURVIVES` | `SYZYGY_DEPENDENT` | `SYZYGY_DEPENDENT` |
| 3 | 34 | `PEP(r=7,#12:1*[t,[t,[t,t]]]/2+-1*[[t,t],[t,t]]/8)` | 7 | **5.86%** | 2.12e-06 | 20% | `BASIS_SURVIVES` | `SYZYGY_DEPENDENT` | `SYZYGY_DEPENDENT` |
| 4 | 10 | `PEP(r=5,#3:1*[t,t,t,t]/24)` | 5 | **4.91%** | 4.05e-06 | 20% | `ZERO` | `ZERO` | `ZERO` |
| 5 | 27 | `PEP(r=7,#5:1*[t,[[t,t,t]]]/6+1*[t,t,[[t,t]]]/4)` | 7 | **4.31%** | 1.87e-06 | 33% | `SYZYGY_DEPENDENT` | `SYZYGY_DEPENDENT` | `SYZYGY_DEPENDENT` |
| 6 | 12 | `PEP(r=6,#1:1*[[[[t,t]]]]/2+-1*[t,[[[t]]]]/1)` | 6 | **4.12%** | 2.59e-06 | 13% | `BASIS_SURVIVES` | `BASIS_SURVIVES` | `BASIS_SURVIVES` |
| 7 | 6 | `PEP(r=4,#2:1*[t,t,t]/6)` | 4 | **4.04%** | 8.96e-07 | 7% | `ZERO` | `ZERO` | `ZERO` |
| 8 | 32 | `PEP(r=7,#10:1*[[[t,t,t,t]]]/24+1*[t,t,t,[[t]]]/6)` | 7 | **3.95%** | 5.17e-06 | 27% | `SYZYGY_DEPENDENT` | `SYZYGY_DEPENDENT` | `SYZYGY_DEPENDENT` |
| 9 | 36 | `PEP(r=7,#14:1*[t,[t,t,t,t]]/24+-1*[t,t,t,[t,t]]/12)` | 7 | **3.88%** | 4.90e-06 | 20% | `SYZYGY_DEPENDENT` | `SYZYGY_DEPENDENT` | `SYZYGY_DEPENDENT` |
| 10 | 30 | `PEP(r=7,#8:1*[[[t,[t,t]]]]/2+-1*[t,[t,[[t]]]]/1+1*[[t,t],[[t]]]/2)` | 7 | **3.63%** | 7.02e-07 | 13% | `BASIS_SURVIVES` | `BASIS_SURVIVES` | `SYZYGY_DEPENDENT` |
| 11 | 31 | `PEP(r=7,#9:1*[[[t,t,[t]]]]/2+-1*[[t,t,[[t]]]]/2+1*[t,[t],[[t]]]/1)` | 7 | **3.51%** | 2.67e-06 | 27% | `SYZYGY_DEPENDENT` | `SYZYGY_DEPENDENT` | `SYZYGY_DEPENDENT` |
| 12 | 37 | `PEP(r=7,#15:1*[[t,[t],[t]]]/2+-1*[[t],[t],[t]]/6)` | 7 | **3.50%** | 4.54e-06 | 20% | `ZERO` | `ZERO` | `ZERO` |

#### Full Tree Expansion of Top 5 Blocking Rows

1. **`eq[23]` (`PEP(r=7,#1:1*[[[[t],[t]]]]/2+-1*[[[t],[[t]]]]/1)`, 8.97% energy):** `+1 * [[[[t],[t]]]]` (`\sigma=2, \gamma=840`), `-1 * [[[t],[[t]]]]` (`\sigma=1, \gamma=504`)
2. **`eq[28]` (`PEP(r=7,#6:1*[[[t],[t,t]]]/2+1*[t,[[t],[t]]]/2)`, 6.32% energy):** `+1 * [[[t],[t,t]]]` (`\sigma=2, \gamma=252`), `+1 * [t,[[t],[t]]]` (`\sigma=2, \gamma=140`)
3. **`eq[34]` (`PEP(r=7,#12:1*[t,[t,[t,t]]]/2+-1*[[t,t],[t,t]]/8)`, 5.86% energy):** `+1 * [t,[t,[t,t]]]` (`\sigma=2, \gamma=105`), `-1 * [[t,t],[t,t]]` (`\sigma=8, \gamma=63`)
4. **`eq[10]` (`PEP(r=5,#3:1*[t,t,t,t]/24)`, 4.91% energy):** `+1 * [t,t,t,t]` (`\sigma=24, \gamma=5`)
5. **`eq[27]` (`PEP(r=7,#5:1*[t,[[t,t,t]]]/6+1*[t,t,[[t,t]]]/4)`, 4.31% energy):** `+1 * [t,[[t,t,t]]]` (`\sigma=6, \gamma=140`), `+1 * [t,t,[[t,t]]]` (`\sigma=4, \gamma=84`)

### Obstruction Profile: `PEP(9,4,8)` (`89` equations, `45` variables)

- **Probes run:** `12` seeds (`lm` + `trf`) | **Clean stuck minima:** `12` | **Strictly stationary (`\|r_{\text{null}}\|/\|r\| > 0.90`):** `0` | **Converged to 0:** `0`
- **Residual norm `||r||_2` (min / median / max):** `1.25e-07` / `3.28e-06` / `1.03e-05` (median `res_max` = `1.32e-06`)
- **SVD geometry at stuck minima:** Jacobian rank min/med = `45` / `45.0` (full rank `45` vars), **median left-nullspace obstruction fraction = `0.3791`**
- **Obstruction energy split:** Classical = `2.10%` | PEP annihilators = `97.90%`
- **Obstruction energy by tree order:** r=3: `0.7%` | r=4: `1.4%` | r=5: `1.1%` | r=6: `9.6%` | r=7: `16.9%` | r=8: `70.2%`
- **Direct impact of winning manifolds:** `C(2)+D(1)+Q(8)` **identically zeros `13.5%`** and `C(3)_strong+D(1)+Q(8)` **identically zeros `13.8%`** of the unconstrained left-nullspace obstruction energy (and eliminates most remaining blocking rows via exact linear syzygies)!

#### Top 12 Blocking Equations & Rooted Trees

| Rank | `eq_idx` | Equation Label | Order | Mean Energy % | Mean `|r_null|` | Top-5 Rate | Fate on `C(2)+D(1)+Q` | Fate on `C(2)_col2+D(1)+Q` | Fate on `C(3)_str+D(1)+Q` |
|---:|---:|---|---:|---:|---:|---:|:---:|:---:|:---:|
| 1 | 43 | `PEP(r=8,#1:1*[[[[[[t,t]]]]]]/2+-1*[t,[[[[[t]]]]]]/1)` | 8 | **4.73%** | 4.05e-07 | 33% | `BASIS_SURVIVES` | `BASIS_SURVIVES` | `BASIS_SURVIVES` |
| 2 | 44 | `PEP(r=8,#2:1*[t,[[[[t,t]]]]]/2)` | 8 | **4.21%** | 5.14e-07 | 17% | `SYZYGY_DEPENDENT` | `SYZYGY_DEPENDENT` | `SYZYGY_DEPENDENT` |
| 3 | 55 | `PEP(r=8,#13:1*[[[[t,[t,t]]]]]/2+1*[t,[t,[[[t]]]]]/1+-1*[[t,t],[[[t]]]]/2)` | 8 | **3.18%** | 4.23e-07 | 25% | `BASIS_SURVIVES` | `SYZYGY_DEPENDENT` | `SYZYGY_DEPENDENT` |
| 4 | 71 | `PEP(r=8,#29:1*[[[t,t,[[t]]]]]/2+1*[t,[[t]],[[t]]]/2)` | 8 | **3.02%** | 2.32e-07 | 17% | `SYZYGY_DEPENDENT` | `SYZYGY_DEPENDENT` | `SYZYGY_DEPENDENT` |
| 5 | 79 | `PEP(r=8,#37:1*[[t,t,[t,t,t]]]/12+1*[t,t,[t,t,[t]]]/4+-1*[t,[t],[t,t,t]]/6)` | 8 | **2.78%** | 3.27e-07 | 17% | `SYZYGY_DEPENDENT` | `SYZYGY_DEPENDENT` | `SYZYGY_DEPENDENT` |
| 6 | 42 | `PEP(r=8,#0:1*[[[[[[[t]]]]]]]/1)` | 8 | **2.71%** | 3.83e-07 | 25% | `BASIS_SURVIVES` | `BASIS_SURVIVES` | `BASIS_SURVIVES` |
| 7 | 21 | `PEP(r=6,#9:1*[[t,t,t,t]]/24+-1*[t,t,t,[t]]/6)` | 6 | **2.66%** | 2.72e-07 | 8% | `ZERO` | `ZERO` | `ZERO` |
| 8 | 48 | `PEP(r=8,#6:1*[[t,[[[t,t]]]]]/2+1*[t,[[[t,[t]]]]]/1+-1*[[t],[[[t,t]]]]/2)` | 8 | **2.50%** | 3.57e-07 | 17% | `BASIS_SURVIVES` | `BASIS_SURVIVES` | `BASIS_SURVIVES` |
| 9 | 72 | `PEP(r=8,#30:1*[[[t,[t,t,t]]]]/6+-1*[t,t,[t,[[t]]]]/2+1*[[t,t,t],[[t]]]/6)` | 8 | **2.49%** | 1.96e-07 | 8% | `SYZYGY_DEPENDENT` | `SYZYGY_DEPENDENT` | `SYZYGY_DEPENDENT` |
| 10 | 45 | `PEP(r=8,#3:1*[[[[[t],[t]]]]]/2+1*[[[t],[[[t]]]]]/1)` | 8 | **2.17%** | 4.17e-07 | 8% | `BASIS_SURVIVES` | `BASIS_SURVIVES` | `BASIS_SURVIVES` |
| 11 | 23 | `PEP(r=7,#0:1*[[[[[t,t]]]]]/2+1*[t,[[[[t]]]]]/1)` | 7 | **2.15%** | 2.41e-07 | 25% | `BASIS_SURVIVES` | `BASIS_SURVIVES` | `BASIS_SURVIVES` |
| 12 | 61 | `PEP(r=8,#19:1*[[[t,[[t,t]]]]]/2+1*[t,[[t,[[t]]]]]/1+1*[[[t]],[[t,t]]]/2)` | 8 | **1.93%** | 1.97e-07 | 17% | `BASIS_SURVIVES` | `BASIS_SURVIVES` | `BASIS_SURVIVES` |

#### Full Tree Expansion of Top 5 Blocking Rows

1. **`eq[43]` (`PEP(r=8,#1:1*[[[[[[t,t]]]]]]/2+-1*[t,[[[[[t]]]]]]/1)`, 4.73% energy):** `+1 * [[[[[[t,t]]]]]]` (`\sigma=2, \gamma=20160`), `-1 * [t,[[[[[t]]]]]]` (`\sigma=1, \gamma=5760`)
2. **`eq[44]` (`PEP(r=8,#2:1*[t,[[[[t,t]]]]]/2)`, 4.21% energy):** `+1 * [t,[[[[t,t]]]]]` (`\sigma=2, \gamma=2880`)
3. **`eq[55]` (`PEP(r=8,#13:1*[[[[t,[t,t]]]]]/2+1*[t,[t,[[[t]]]]]/1+-1*[[t,t],[[[t]]]]/2)`, 3.18% energy):** `+1 * [[[[t,[t,t]]]]]` (`\sigma=2, \gamma=5040`), `+1 * [t,[t,[[[t]]]]]` (`\sigma=1, \gamma=1152`), `-1 * [[t,t],[[[t]]]]` (`\sigma=2, \gamma=576`)
4. **`eq[71]` (`PEP(r=8,#29:1*[[[t,t,[[t]]]]]/2+1*[t,[[t]],[[t]]]/2)`, 3.02% energy):** `+1 * [[[t,t,[[t]]]]]` (`\sigma=2, \gamma=2016`), `+1 * [t,[[t]],[[t]]]` (`\sigma=2, \gamma=288`)
5. **`eq[79]` (`PEP(r=8,#37:1*[[t,t,[t,t,t]]]/12+1*[t,t,[t,t,[t]]]/4+-1*[t,[t],[t,t,t]]/6)`, 2.78% energy):** `+1 * [[t,t,[t,t,t]]]` (`\sigma=12, \gamma=224`), `+1 * [t,t,[t,t,[t]]]` (`\sigma=4, \gamma=80`), `-1 * [t,[t],[t,t,t]]` (`\sigma=6, \gamma=64`)


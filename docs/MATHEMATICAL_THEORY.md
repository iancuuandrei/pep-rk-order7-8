# Mathematical Theory of Explicit PEP Runge–Kutta Methods (Order 7 & 8)

This document summarizes the mathematical framework developed in [`paper/pep_order7_8.pdf`](../paper/pep_order7_8.pdf) and formalized in [`lean_proofs/PepRK/`](../lean_proofs/PepRK/). Every statement below corresponds to a complete proof in the manuscript; where a machine-checked Lean 4 counterpart exists, its theorem name is listed in backticks.

---

## 1. Problem Formulation

Consider a canonical Hamiltonian system
```text
ẏ = J ∇H(y),        Jᵀ = -J  (constant skew-symmetric matrix).
```
An explicit `s`-stage Runge–Kutta method `(A, b)` (with `A` strictly lower triangular, nodes `c = A·1`, `c₁ = 0`, `c₂ = a₂₁`, and consistency `bᵀ·1 = 1`) cannot conserve every smooth Hamiltonian `H` exactly. Following Barrios de León, Ketcheson & Ranocha (*ESAIM:M2AN* 2025, `arXiv:2407.15365`), the method is **pseudo-energy-preserving of order `q`** — denoted **`PEP(s, p, q)`** when it has classical order `p` — if
```text
H(y₁) = H(y₀) + O(h^(q+1))
```
for every smooth Hamiltonian `H`.

Because classical explicit Runge–Kutta methods already satisfy `q ≥ p`, and classical orders `7` and `8` require at least `9` and `11` stages respectively (Butcher 1965, 1985), explicit PEP methods are most interesting for:
- `q = 7` with `s ≤ 8` stages;
- `q = 8` with `s ≤ 10` stages.

---

## 2. Direct Free-Tree Characterization

Let `φ(τ) ∈ ℝˢ` be the stage elementary weight vector of a rooted tree `τ` (`φ(•) = 1`, `φ([τ₁, ..., τₖ]) = ∏ A φ(τⱼ)` componentwise), `u(τ) = bᵀ φ(τ)` its scalar elementary weight, and `π([τ₁, ..., τₖ]) = ∏ u(τⱼ)`.

Expanding `H(y₁)` in elementary Hamiltonians `H(τ)` (Lemma 2.2) and using the skew-symmetry identity `H(τ_w) = -H(τ_v)` across any edge `(v, w)` (Lemma 2.3) collapses all rootings of a **free (unrooted) tree `T`** into a single scalar functional:
```text
E(T) = Σ_{v ∈ T} (-1)^d(v, v₀) · π(τ_v)
```
where `v₀` is any fixed reference vertex of `T` and `d(v, v₀)` is graph distance. A free tree is **superfluous** if it admits an automorphism reversing an edge (moving vertices by odd distances); for superfluous trees both `H(T) ≡ 0` and `E(T) ≡ 0` identically.

### Theorem 2.4 (Free-Tree Order Conditions; `energyOrder_iff_freeTrees_2`)
A consistent Runge–Kutta method has PEP order `q` if and only if
```text
E(T) = 0    for every non-superfluous free tree T with 3 ≤ |T| ≤ q + 1 vertices.
```
Necessity is proved directly by constructing, for any non-superfluous tree `T`, an explicit polynomial canonical Hamiltonian with one canonical pair `(q_e, p_e)` per edge such that `H(y₁) - H(0) = E(T)·h^(|T|-1)` identically (checked in exact rational arithmetic for all 47 free trees up to 8 vertices in [`paper/check_paper.py`](../paper/check_paper.py)).

| PEP order `q` | Classical conditions (`p = q`) | Free trees (`\|T\| = q+1`) | Superfluous | New PEP eqs | Total PEP eqs (incl. `bᵀ·1 = 1`) | Remaining under deformed pair (`p = 2`) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `2` | `2` | `1` | `0` | `1` | `2` | — |
| `3` | `4` | `2` | `1` | `1` | `3` | — |
| `4` | `8` | `3` | `0` | `3` | `6` | — |
| `5` | `17` | `6` | `1` | `5` | `11` | `2` |
| `6` | `37` | `11` | `2` | `9` | `20` | `5` |
| **`7`** | **`85`** | **`23`** | **`4`** | **`19`** | **`39`** | **`9`** |
| **`8`** | **`200`** | **`47`** | **`0`** | **`47`** | **`86`** | **`19`** |

*(Beyond classical order 2, enforcing classical order `p = 3, 4, 5` adds exactly `1, 2, 7` further independent conditions respectively.)*

### Theorem 2.5 (Mandatory Quadrature; `energyOrder_implies_quadrature`)
Evaluating `E(T)` on the star tree with `k` leaves yields `E(star_k) = 1 - k · bᵀ c^(k-1)`. Therefore every consistent method of PEP order `q` satisfies the quadrature conditions
```text
bᵀ c^(k-1) = 1/k,        k = 1, ..., q.
```
Since these are linear in `b`, weights can be eliminated directly (or via Variable Projection).

---

## 3. The Bilinear Root-Merging Identity & Simplifying Assumptions

For two rooted trees `τ, ρ`, let `τ * ρ` be the rooted tree obtained by identifying their roots, extended bilinearly to linear combinations `r, r'` of rooted trees. Define the adjoint stage vectors `w(τ), G(τ) ∈ ℝˢ` recursively by:
```text
w(•) = 0,     G(τ) = π(τ)·b - Aᵀ w(τ),     w([τ₁, ..., τₖ]) = Σᵢ G(τᵢ) ⊙ ∏_{j ≠ i} A φ(τⱼ).
```

### Theorem 3.1 (Root-Merging Product Formula; `epair_bilin`, `IsExactRel.mul`, `IsRel.mul`)
For all linear combinations `r, r'` of rooted trees:
```text
E(r * r') = π(r)·π(r') - w(r)ᵀ φ(r') - w(r')ᵀ φ(r).
```

**Why this is the central organizing principle:**
- A stage-vector relation `φ(r) = 0` (such as Butcher's `C(2)`) alone eliminates `-w(r')ᵀ φ(r)`, leaving `-w(r)ᵀ φ(r')` — one new scalar defect for every tree `r'`.
- Only when paired with its **dual weight relation `w(r) = 0`** (such as `D(1)`) and `π(r) = 0` do we obtain an **exact relation** `E(r * τ) = 0` for *every* rooted tree `τ` of arbitrary size.

### Immediate Structural Consequences (Section 3 & 5)
1. **Why `C(2)` and `D(1)` only pay off together (Section 3.2):** For `r = [[•]] - (1/2)[•,•]`, `φ(r) = Ac - c²/2` (`C(2)` defect) and `w(r) = b - Aᵀb - b⊙c` (`D(1)` defect). At `q = 7, s = 7`, `C(2)` alone costs 5 constraints to remove 3 equations and `D(1)` alone costs 7 to remove 5, whereas `C(2) + D(1)` costs 12 and removes **21** equations (and gives a **+30** net gain for `PEP(10,4,8)`).
2. **Impossibility of `D(1) + D(2)` (Theorem 3.2; `d1_d2_empty_explicit_rk`):** Downward induction on the last active stage `j` (`bⱼ ≠ 0`) forces `cⱼ = 1` for every active stage, yielding `bᵀc = bᵀ·1 = 1 ≠ 1/2`. No explicit consistent RK method satisfies `D(1)` and `D(2)` simultaneously.
3. **Invisible stage forced by `C(2)` (Theorem 3.3 & Corollary 3.4):** Because `(Ac)₂ = 0 ≠ c₂²/2` for any explicit method with `c₂ ≠ 0`, `C(2)` fails at stage 2. For `q ≥ 6`, `E(r * (r * [•ᵏ])) = 0` (`k = 0, 1, 2`) forces **`b₂ = 0`** (an invisible stage) and `D(1)` in column 2 when `c₂ ≠ 1`.
4. **Automatic `D(1)` and free order 4 (Theorems 3.5 & 3.6; `c2_d1_implies_order4`):** For `s ≤ q` with distinct nodes and `c₂ ∉ {0, 1}`, `C(2)` on stages `3..s` forces `D(1)` via a Vandermonde argument, and `C(2) + D(1) + Q(4)` automatically implies classical order **`p ≥ 4`**.
5. **Symmetric quadrature dead stage (Theorem 3.7; `symquad_c2_d1_dead_stage`, `symquad_c2_d1_reducible`):** Prescribing `c_{s+1-i} = 1 - cᵢ`, `b_{s+1-i} = bᵢ` with `b₂ = 0` and `D(1)` forces `b_{s-1} = 0` and `bₛ a_{s,s-1} = 0`, making the method reducible to `s - 1` stages. *(When `bₛ = 0`, `a_{s,s-1}` need not vanish — formalized by the 6-stage counterexample `symquad_last_weight_needed`.)*
6. **Nonnegative weights require a second invisible stage (Theorem 3.8):** For `q ≥ 7` with `C(2)` on stages `3..s`, `D(1)`, and `c₂ ≠ 0`, evaluating `E(r * [[•, r]]) = 0` yields `Σ_{i=3}^s bᵢ aᵢ₂² = 0`. Thus `b ≥ 0` forces `bᵢ = 0` whenever `aᵢ₂ ≠ 0` (in particular `b₃ = 0` when `c₃ ≠ 0`).
7. **Invisible-stage chains for `q = 8` (Section 5):** Setting `b₂ = b₃ = 0` and `aᵢ₂ = 0` for `i ≥ 4` (zeroing column 2 below row 3) cuts off leakage of stage 2's `C(2)` defect into deeper trees, enabling `PEP(10,4,8)` and `PEP(10,5,8)`.

---

## 4. The Deformed `(C(2), D(1))` Pair for Classical Order 2

To avoid stage-2 failure of `Ac = c²/2`, replace `x²/2` by a quadratic `P(x) = p₁x + p₂x²` satisfying `P(0) = 0`, `P(c₂) = 0` (so row 2 holds automatically), and `P(1) = 1/2` (so `π(r_P) = 0`). This uniquely determines `P(x) = x(x - c₂) / (2(1 - c₂))` and the coupled pair:
```text
Ac   = c ⊙ (c - c₂·1) / (2(1 - c₂))
Aᵀb  = b ⊙ (cₛ·1 - c) / (1 - c₂),        cₛ = 1 - c₂/2        (c₂ ∉ {0, 1}).
```

### Properties (Section 4; `PepRK/Deformed.lean`)
- **Exact pendant-path elimination (`DeformedC2D1.pendant_path`):** Every pendant path of length 2 can be removed:
  ```text
  E([[•]] * τ) = (1 / (2(1 - c₂))) · E([•,•] * τ) - (c₂ / (2(1 - c₂))) · E([•] * τ).
  ```
- **Massive equation collapse (`DeformedC2D1.energyOrder_6_iff`, `_7_iff`, `_8_iff`):** Together with `bᵀ·1 = 1` and `bᵀc = 1/2`, PEP order `6 / 7 / 8` is **equivalent** to `bᵀ c^(k-1) = 1/k` (`k = 4..q`) plus `E(T) = 0` on only the **irreducible** free trees (no pendant path, non-star, non-superfluous): **`2 / 5 / 14`** trees, for **`5 / 9 / 19`** total remaining equations (down from `19 / 38 / 85`). All 14 irreducible trees and simplified equations are printed in Paper Appendix A.
- **Exact classical order 2 (`DeformedC2D1.not_hasOrder_3`):** Whenever `c₂ ≠ 0`, `bᵀAc = 1/6 - c₂/(12(1 - c₂)) ≠ 1/6`, so `p = 2` is forced.
- **Closed-form parameterization (Theorem 4.4):** Free parameters are `c₂..c_{s-1}` and `aᵢⱼ` (`3 ≤ j < i ≤ s - 1`), with `b` from quadrature and `aᵢ₂, aᵢ₁, a_{sj}` given explicitly in closed form. Parameter-vs-equation counts predict minimal stage counts `s = 6` for `q = 7` (`7` params, `6` eqs) and `s = 8` for `q = 8` (`16` params, `14` eqs) — both attained and formally certified in Lean 4.
- **Unification of published `p = 2` methods:** `PEP(2,2,3)`, `PEP(3,2,4)`, `PEP(4,2,5)` (one-parameter family), and `PEP(5,2,6)` of Barrios de León et al. (2025) all lie in this class; Paper Example 4.6 gives an exact rational `PEP(5,2,6)` verified in exact `ℚ` arithmetic.

---

## 5. Rank-Deficient Jacobians (`E(r * r) = π(r)²`) & Deflated Krawczyk Proofs

For small stage counts at `q = 8` — notably **`PEP(8,2,8)`**, **`PEP(10,4,8)`**, **`PEP(10,5,8)`**, and **`PEP(11,4,8)`** — the standard order-condition Jacobian is **singular at every solution**:
- Whenever there are more spanning stage vectors `φ(τ)` (with zero first component) than `s - 1`, there exists a nontrivial stage relation `φ(r) = 0`.
- By Theorem 3.1, **`E(r * r) = π(r)²`**, so a linear combination of the `E(T)` equations is a **perfect square** whose gradient vanishes identically at every root.
- **Resolution (used in both Paper Theorem 8.2 and Lean `RelCert`):** Add the stage relation(s) explicitly as equations and their coefficients as unknowns, omit the dependent `E(T)` equations (recovered formally by `checkDerivation` / `RelReduction`), and drop one redundant component of each exact relation (`IsRel.exact_of_drop`). The resulting augmented system is **square and nonsingular**, restoring quadratic Newton convergence and enabling rigorous Krawczyk existence proofs.

---

## 6. Two-Derivative Degeneration at `c₂ → 0` (Near-Miss Theorem)

Introduce rescaled variables for the first two stages:
```text
δᵢ = c₂ aᵢ₂,    a'ᵢ₁ = aᵢ₁ + aᵢ₂  (i ≥ 3),        ε = c₂ b₂,    b'₁ = b₁ + b₂.
```
- **Theorem 6.1:** In these variables, every elementary weight `u(τ)` is a **polynomial in `c₂`**. At `c₂ = 0`, it reduces to the elementary weight of an explicit **two-derivative Runge–Kutta method** with `s - 1` evaluations of `f` and one evaluation of `f'(y₀)f(y₀)`.
- **Corollary 6.2:** Any two-derivative method of order `(p, q)` yields explicit `s`-stage RK tableaux with residual `O(c₂)` and coefficient norm `O(1/c₂)` as `c₂ → 0`.
- **Empirical census (`solvers/algebra/THEORY_REPORT.md`):** Across `296` numerical near-misses found for `(7,3,7)`, `(7,4,7)`, and `(9,4,8)` (residuals down to `10⁻⁹`), **`294` of `296`** converge in rescaled variables at `c₂ = 0` to exact two-derivative methods. Thus a small residual alone is **never** a proof of existence unless coefficients stay bounded as residual → 0 (or a Krawczyk box certifies a root).

---

## 7. Stability on the Imaginary Axis

For linear Hamiltonian / dispersive wave semidiscretizations (`ẏ = iωy`), energy amplification per step is `|R(ih)|²`, where `R(z) = 1 + Σ_{k=1}^s β_k z^k` (`β_k = bᵀ A^(k-1)·1`).

### Theorem 7.1 (Leading Amplification Sign)
If a method has PEP order `q` and `m = ⌈(q+1)/2⌉`, then
```text
|R(iy)|² = 1 + d · y^(2m) + O(y^(2m+2)),        d = Σ_{j+k=2m} (-1)^(m-j) β_j β_k.
```
- `d < 0` guarantees a strictly positive imaginary stability interval `I_stab > 0`.
- `d > 0` forces `I_stab = 0` (as observed in `PEP(11,6,8)` with `d = +2.0×10⁻⁷`).

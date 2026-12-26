# Algebraic structure of explicit PEP Runge–Kutta methods (q = 7 and q = 8)

Island Opus-Algebra, PEP-RK Discovery Arena. Built 2026-12-25 23:36 by `make_report.py` from `report_template.md` and the
log files; all large tables are generated, not copied. Referee SHA-256 lock at build time: **intact**.

PEP(s,p,q) is an explicit Runge–Kutta method with s stages, classical order p and pseudo-energy-preserving order q:
H(y₁) − H(y₀) = O(h^{q+1}) for every Hamiltonian problem.

Evidence labels: **[P]** proved in this report. **[X]** exact rational or 120-digit computer algebra.
**[N]** numerical: multi-precision roots, rank computations, searches.

Contents: 0 Results · 1 Equations and quadrature · 2 Which assumptions pay · 3 Deformed C(2)+D(1) ·
4 The surviving equations (defect calculus) · 5 C(2)+D(1) for p ≥ 3 · 6 Further PEP-specific assumptions ·
7 Obstructions · 8 Generation 2: formulas for the engines · 9 Searches, census, open strata ·
10 Candidate inventory · 11 Files and commands · Appendices A (collapse tables), B (nodes and weights), C (slopes)

---

## 0. Results

### 0.1 Targets

| target | result | dimension of the family in (A,b) | class |
|---|---|---|---|
| PEP(6,2,7) | **found** | 1 | deformed C(2)+D(1), section 3 |
| PEP(7,2,7) | **found** | 6 | deformed C(2)+D(1) |
| PEP(8,2,8) | **found** | 2 | deformed C(2)+D(1) |
| PEP(8,3,7) | **found** | 1 (a second type on other islands: 2) | unstructured: C(2) and D(1) fail at every stage |
| PEP(8,4,7) | **found** | 3 (unstructured roots of other islands: 0 or 1) | C(2)+D(1) with invisible stages, section 5 |
| PEP(8,5,7) | **found** | 2 | C(2)+D(1) with invisible stages |
| PEP(9,6,7) | **found** | 8 (κ=2), 7 (κ=3) | C(2)+D(1) with invisible stages |
| PEP(10,4,8) | **found** | 3 | C(2)+D(1), κ=3 |
| PEP(10,5,8) | **found**, starting from Rust-island roots | 2 | C(2)+D(1), κ=3 |
| PEP(11,7,8), PEP(11,8,8) | **found** | 8 | C(2)+D(1), κ=3, tied nodes |
| PEP(8,6,7) | exists; found by the C++ and homotopy islands, explained here (Theorem 9) | 1 (the free split b₈) | tied last stage |
| PEP(7,3,7), PEP(7,4,7), PEP(9,4,8) | **not found**, by this or any other island. The 296 stored files (130 with residual below 1e-8) are not methods | none known | sections 3.8, 7 and 9 |
| outside the arena: 5, 6 or 8 evaluations of f and one product f′(y₀)f(y₀), orders (4,7), (4,7), (4,8) | **found**; not explicit RK methods | 0, 5, 8 | limit c₂ → 0 of the deformed pair (Theorem 11, section 3.8) |

κ is the index of the last invisible stage (section 5.3). For C(2)+D(1) methods the dimension includes the free parameter c₂; κ=3 methods have one
more free parameter, c₃ (Theorem 10), which is not counted. Section 10.3 explains how the dimensions were determined [N].

`results/raw/algebra/` holds 63 methods. All of them have the claimed orders exactly, with referee residual at most
2.7e-59 in 80-digit arithmetic. 43 pass the complete referee gate. The other 20 pass its algebraic part but
miss the empirical slope window at the default step sizes. Section 10.2 shows that all of them reach the expected one-step slopes at smaller steps.

### 0.2 Answers to the questions of the task

1. **Quadrature [P].** PEP order q forces Σbᵢcᵢ^{k−1} = 1/k for every k = 1..q. The weights can therefore always be
   eliminated linearly. The bound on s that follows is weak: at least 4 (q=7) or 5 (q=8) distinct visible nodes.
2. **Does C(2) or D(1) alone give a net gain? No for q=7** (net −3 to −1). For q=8 they are close to neutral
   (C(2): +1 to +5, D(1): −2 to +3). **C(2)+D(1) together is a large gain**: +7 to +10 for q=7 and +30 to +36 for q=8,
   and with b₂=0 one or two more. The two belong together: for s ≤ q and distinct nodes, C(2) *forces* D(1) (Theorem 9) [P].
3. **C(3)** costs more than it saves, alone (−5 to −8) and on top of C(2) or C(2)+D(1). **D(2)** alone loses 4 to 7; combined with C(2) or C(3) its net
   lies between −8 and +9, far below C(2)+D(1). **D(1)+D(2)** is impossible for explicit methods [P]. **Symmetric nodes and weights** lose 4 to 6 alone and cost
   another 3 to 5 on top of D(1) or C(2)+D(1); on top of C(2) their effect is between −3 and +1.
4. **New PEP-specific assumption [P]: the deformed pair** Ac = c∘(c−c₂)/(2(1−c₂)), Aᵀb = b∘(c_s−c)/(1−c₂), c_s = 1−c₂/2.
   It needs no zero weight, has classical order exactly 2, and leaves 5, 9, 19 equations for q = 6, 7, 8 instead of 20, 39, 86.
   It produces PEP(6,2,7), PEP(7,2,7) and PEP(8,2,8). The published PEP(2,2,3), (3,2,4), (4,2,5) and (5,2,6) also satisfy it.
5. **For p ≥ 3** the useful class is classical C(2)+D(1) with one or two *invisible* stages. The same 9 (q=7) or 19 (q=8)
   equations remain, plus a short explicit list of conditions on the invisible stages.
6. **s = 7, q = 7, p ≥ 3 [P, X].** C(2)+D(1) is impossible except in one stratum (weights of both signs, all a_{i2} ≠ 0), where
   1.7 million starts gave no root and no residual below 1.6e-4. With C(2) and distinct nodes D(1) is automatic, so a
   PEP(7,3,7) must violate C(2), repeat a node, or lie in that stratum.
7. **C(2)+D(1) is sufficient structure, not necessary.** In all 1,728 unstructured (8,3,7) roots and in 627 stored (8,4,7) roots of other islands
   C(2) fails at every stage ≥ 2 and D(1) fails as well. A dimension estimate for such unstructured methods (section 7.3) agrees with all five families that could be checked and is negative
   for (7,3,7), (7,4,7), (9,4,8) and (10,4,8).
8. **A residual below 1e-8 does not show that a method exists [P, N].** For s = 7 and s = 9 explicit methods with arbitrarily small residual exist for (7,3,7), (7,4,7) and (9,4,8): c₂ → 0 with b₂ ≈ −b₁ and a_{i2} ≈ −a_{i1} growing like 1/c₂. Their limit is a method with
   s−1 evaluations of f and one Jacobian–vector product (Theorem 11). 294 of the 296 files that the islands stored for these targets are such approximations. 130 of the 296 have a residual below 1e-8, and none is a method (section 9.3).

### 0.3 Limits of these statements

* A search without hits does not prove that a method does not exist. Section 9.5 lists the strata that were not searched.
* The methods are numerical certificates (60-digit coefficients, residual ~1e-60, clear rank gap of the regularised Jacobian),
  not interval-arithmetic existence proofs. Exact rational methods are available only for PEP(4,2,5) (a one-parameter family) and PEP(5,2,6) (one method), section 3.5.
* Collapse counts are quad-precision ranks. Every rank decision has a spectral gap above 1e20.
* The formulas of sections 3–8 that engines should copy were re-implemented from this text in a separate Python script and rebuild all stored
  methods of the respective classes to 3e-57 (`check_formulas.py`). The formulas of 3.8 are checked by `make_report.py`, which rebuilds the two printed methods from them.

---

## 1. Equations and quadrature

### 1.1 Notation

A is strictly lower triangular, c = A·1, so c₁ = 0 and row 2 is (c₂,0,…). "∘" is the componentwise product, x·y the inner product,
powers of c are componentwise. Rooted trees: t is the single vertex, [τ₁,…,τ_k] grafts τ₁..τ_k onto a new root, |τ| counts vertices.

* φ(t) = 1, φ([τ₁..τ_k]) = ∏ Aφ(τᵢ) (componentwise); u(τ) = b·φ(τ); π([τ₁..τ_k]) = ∏ u(τᵢ), π(t) = 1.
* G(t) = b, w_τ = Σᵢ G(τᵢ) ∘ ∏_{j≠i} Aφ(τⱼ), G(τ) = π(τ) b − Aᵀw_τ, w_t = 0.
* All of these extend linearly to formal combinations of trees. The combination used most is **r = [[t]] − ½[t,t]**:
  φ(r) = Ac − ½c² is the defect of C(2), π(r) = 0, and w_r = b − b∘c − Aᵀb is the defect of D(1) (for q ≥ 2).

### 1.2 Theorem 1 (free-tree form) [P, X]

For a free tree T and a vertex v₀ put

    E(T) = Σ_{v∈T} (−1)^{d(v,v₀)} ∏_{w~v} u(T_{v→w}),      T_{v→w} = component of T−v containing w, rooted at w.

A method with b·1 = 1 has PEP order q if and only if E(T) = 0 for every free tree with 3..q+1 vertices.

*Proof.* y₁−y₀ = Σ_τ h^{|τ|}u(τ)F(τ)/σ(τ), so H(y₁)−H(y₀) = Σ_{|τ|≥2} h^{|τ|−1} π(τ) H(τ)/σ(τ) with
H([τ₁..τ_k]) = H^{(k)}(F(τ₁),…,F(τ_k)). Since f = J∇H with J skew, moving the root across an edge changes the sign of H(τ).
All rootings of T therefore carry ±H(T). The number of vertices of T whose rooting is τ is |Aut T|/σ(τ), so the coefficient of H(T) is
E(T)/|Aut T|. If T has an automorphism exchanging the two ends of its central edge ("superfluous"), H(T) and E(T) vanish
identically. The remaining H(T) are linearly independent. ∎

There is exactly one equation per non-superfluous free tree: **1, 1, 3, 4, 11, 19, 47** for orders 2..8.
`free_trees.py` verifies in rational arithmetic that this system has the same row space as the referee's annihilators at every order.

Total number of equations including b·1 = 1 (classical order p, PEP order q):

| | p=2 | p=3 | p=4 | p=5 |
|---|---|---|---|---|
| q=6 | 21 | 22 | 23 | 28 |
| q=7 | 40 | 41 | 42 | 47 |
| q=8 | 87 | 88 | 89 | 94 |

### 1.3 Quadrature theorem [P, X]

For the star K_{1,k} the centre contributes u(t)^k = 1 and each of the k leaves −b·c^{k−1}, so E(K_{1,k}) = 1 − k b·c^{k−1}. Hence

> **PEP order q implies Σ bᵢcᵢ^{k−1} = 1/k for all k = 1..q.**

Let ν be the number of distinct nodes with non-zero aggregated weight.

| visible nodes | bound | q=7 | q=8 | extremal rule |
|---|---|---|---|---|
| no restriction | 2ν ≥ q | ν ≥ 4 | ν ≥ 4 | Gauss–Legendre |
| node 0 visible | 2ν−1 ≥ q | ν ≥ 4 | ν ≥ 5 | Radau I |
| nodes 0 and 1 visible | 2ν−2 ≥ q | ν ≥ 4.5, so 5 | ν ≥ 5 | Gauss–Lobatto |

An explicit method has c₁ = 0, so the second or third row applies whenever the aggregated weight at 0 is non-zero. The bound does not decide the
minimal s. Its practical value is that b is the solution of a linear (Vandermonde) system and that all star equations disappear.

*Baseline.* A method of classical order q has PEP order q. RK7 with 9 stages and RK8 with 11 stages are therefore already PEP7 and PEP8;
only s ≤ 8 (q=7) and s ≤ 10 (q=8) save stages.

---

## 2. Which simplifying assumptions pay

### 2.1 Definitions

For a structure S let M_S = {(A,b): b·1 = 1, S holds}. `collapse.exe` computes random points of M_S in quad precision (#equations + 40 points)
and evaluates all equations of PEP(s,p,q) beyond b·1 = 1 on them.

* **codim, dim**: codimension and dimension of M_S inside {b·1 = 1}.
* **zero**: equations that vanish identically on M_S. **lin**: dimension of the linear span of the surviving equations as functions
  on M_S, i.e. the number of independent equations left. **#eq − lin equations collapse.**
* **jac**: rank of their differentials at a generic point.
* **net = (#eq − lin) − codim**: gain in degrees of freedom. **dim − lin**: naive dimension of the solution set inside M_S.

c₂ is frozen at 0.3 during sampling, so linear relations may have coefficients that depend on c₂; dim counts c₂ again.

Structures: C(2) means Ac = c²/2 on rows ≥ 3. D(1) means Aᵀb = b∘(1−c). The rows "C(3) relation" and "D(2)" take the definitions of the task literally: only
Ac² = c³/3 on rows ≥ 4 with b₂ = b₃ = 0, and only Aᵀ(b∘c) = ½b∘(1−c²). Butcher's C(3) also contains C(2); that is the row "C(2)+C(3)". Butcher's D(2) also contains D(1)
and is impossible (7.1). "sym" means c_{s+1−i} = 1−cᵢ and b_{s+1−i} = bᵢ. κ=3 means b₂ = b₃ = 0 and a_{i2} = 0 for i ≥ 4.
"kernel conditions" are those of section 5.3.

### 2.2 Net gain in degrees of freedom

| structure | (7,3,7)<br>40 eq | (7,4,7)<br>41 eq | (8,3,7)<br>40 eq | (8,4,7)<br>41 eq | (9,4,8)<br>88 eq | (10,4,8)<br>88 eq | (9,5,8)<br>93 eq | (10,5,8)<br>93 eq |
|---|--:|--:|--:|--:|--:|--:|--:|--:|
| no assumption | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| b₂ = 0 | −1 | −1 | −1 | −1 | −1 | −1 | −1 | −1 |
| C(2) | −2 | −1 | −3 | −2 | +2 | +1 | +5 | +4 |
| C(2), b₂ = 0 | −2 | −1 | −3 | −2 | +3 | +2 | +7 | +6 |
| C(2)+C(3) | −6 | −5 | −8 | −7 | −3 | −5 | +2 | 0 |
| C(3) relation, b₂ = b₃ = 0 | −6 | −5 | −7 | −6 | −7 | −8 | −6 | −7 |
| C(3) relation + D(1) | −7 | −6 | −9 | −8 | −8 | −10 | −3 | −5 |
| C(3) relation + D(2) | −6 | −5 | −8 | −7 | −4 | −6 | −2 | −4 |
| D(1) | −2 | −1 | −3 | −2 | −1 | −2 | +3 | +2 |
| D(2) | −5 | −4 | −6 | −5 | −6 | −7 | −4 | −5 |
| **C(2)+D(1)** | +9 | +10 | +7 | +8 | +32 | +30 | +36 | +34 |
| **C(2)+D(1), b₂ = 0** | +10 | +11 | +8 | +9 | +34 | +32 | +38 | +36 |
| C(2)+D(1), b₂ = b₃ = 0 | – | – | – | – | +33 | +31 | +37 | +35 |
| **C(2)+D(1), κ = 3** | +10 | +11 | +7 | +8 | +35 | +32 | +39 | +36 |
| κ = 2, moments and K1–K4 | – | – | – | +9 | – | – | – | – |
| κ = 2, all kernel conditions (with S) | – | – | – | +9 | – | – | – | – |
| κ = 3, all kernel conditions | – | – | – | – | +39 | +36 | – | +40 |
| κ = 3, kernel conditions, deformed C(3) | – | – | – | – | +36 | +32 | – | – |
| κ = 3, kernel conditions, deformed C(3), C(4) | – | – | – | – | – | +29 | – | – |
| C(2)+C(3)+D(1) | +6 | +7 | +3 | +4 | +28 | +25 | +33 | +30 |
| C(2)+D(2) | −5 | −4 | −7 | −6 | −2 | −4 | +2 | 0 |
| C(2)+D(2), b₂ = 0 | −5 | −4 | −7 | −6 | −1 | −3 | +4 | +2 |
| C(2)+C(3)+D(2) | −5 | −4 | −8 | −7 | +4 | +1 | +9 | +6 |
| D(1)+D(2) | impossible | impossible | impossible | impossible | impossible | impossible | impossible | impossible |
| C(2)+D(1)+D(2) | impossible | impossible | impossible | impossible | impossible | impossible | impossible | impossible |
| C(2)+C(3)+D(1)+D(2) | impossible | impossible | impossible | impossible | impossible | impossible | impossible | impossible |
| symmetric nodes and weights | −4 | −4 | −5 | −5 | −5 | −6 | −5 | −6 |
| symmetric + C(2) | −4 | −3 | −6 | −5 | +2 | 0 | +6 | +4 |
| symmetric + D(1) | −5 | −4 | −7 | −6 | −5 | −7 | −1 | −3 |
| symmetric + C(2)+D(1) | +6 | +7 | +3 | +4 | +28 | +25 | +32 | +29 |
| deformed C(2) ‡ | +5 | +6 | +4 | +5 | +21 | +20 | +24 | +23 |
| deformed D(1) ‡ | −3 | −2 | −4 | −3 | −2 | −3 | +2 | +1 |
| deformed pair ‡ | +18 | +19 | +16 | +17 | +52 | +50 | +56 | +54 |

### 2.3 Independent equations that survive (lin)

| structure | (7,3,7)<br>40 eq | (7,4,7)<br>41 eq | (8,3,7)<br>40 eq | (8,4,7)<br>41 eq | (9,4,8)<br>88 eq | (10,4,8)<br>88 eq | (9,5,8)<br>93 eq | (10,5,8)<br>93 eq |
|---|--:|--:|--:|--:|--:|--:|--:|--:|
| no assumption | 40 | 41 | 40 | 41 | 88 | 88 | 93 | 93 |
| b₂ = 0 | 40 | 41 | 40 | 41 | 88 | 88 | 93 | 93 |
| C(2) | 37 | 37 | 37 | 37 | 79 | 79 | 81 | 81 |
| C(2), b₂ = 0 | 36 | 36 | 36 | 36 | 77 | 77 | 78 | 78 |
| C(2)+C(3) | 35 | 35 | 35 | 35 | 76 | 76 | 76 | 76 |
| C(3) relation, b₂ = b₃ = 0 | 40 | 40 | 40 | 40 | 87 | 87 | 91 | 91 |
| C(3) relation + D(1) | 34 | 34 | 34 | 34 | 79 | 79 | 79 | 79 |
| C(3) relation + D(2) | 33 | 33 | 33 | 33 | 75 | 75 | 78 | 78 |
| D(1) | 35 | 35 | 35 | 35 | 80 | 80 | 81 | 81 |
| D(2) | 38 | 38 | 38 | 38 | 85 | 85 | 88 | 88 |
| **C(2)+D(1)** | 19 | 19 | 19 | 19 | 40 | 40 | 41 | 41 |
| **C(2)+D(1), b₂ = 0** | 17 | 17 | 17 | 17 | 37 | 37 | 38 | 38 |
| C(2)+D(1), b₂ = b₃ = 0 | – | – | – | – | 37 | 37 | 38 | 38 |
| **C(2)+D(1), κ = 3** | 13 | 13 | 13 | 13 | 30 | 30 | 31 | 31 |
| κ = 2, moments and K1–K4 | – | – | – | 10 | – | – | – | – |
| κ = 2, all kernel conditions (with S) | – | – | – | 9 | – | – | – | – |
| κ = 3, all kernel conditions | – | – | – | – | 19 | 19 | – | 20 |
| κ = 3, kernel conditions, deformed C(3) | – | – | – | – | 19 | 19 | – | – |
| κ = 3, kernel conditions, deformed C(3), C(4) | – | – | – | – | – | 19 | – | – |
| C(2)+C(3)+D(1) | 16 | 16 | 16 | 16 | 36 | 36 | 36 | 36 |
| C(2)+D(2) | 33 | 33 | 33 | 33 | 74 | 74 | 75 | 75 |
| C(2)+D(2), b₂ = 0 | 32 | 32 | 32 | 32 | 72 | 72 | 72 | 72 |
| C(2)+C(3)+D(2) | 27 | 27 | 27 | 27 | 60 | 60 | 60 | 60 |
| D(1)+D(2) | impossible | impossible | impossible | impossible | impossible | impossible | impossible | impossible |
| C(2)+D(1)+D(2) | impossible | impossible | impossible | impossible | impossible | impossible | impossible | impossible |
| C(2)+C(3)+D(1)+D(2) | impossible | impossible | impossible | impossible | impossible | impossible | impossible | impossible |
| symmetric nodes and weights | 37 | 38 | 37 | 38 | 84 | 84 | 89 | 89 |
| symmetric + C(2) | 32 | 32 | 32 | 32 | 70 | 70 | 71 | 71 |
| symmetric + D(1) | 33 | 33 | 33 | 33 | 77 | 77 | 78 | 78 |
| symmetric + C(2)+D(1) | 17 | 17 | 17 | 17 | 37 | 37 | 38 | 38 |
| deformed C(2) ‡ | 30 | 30 | 30 | 30 | 60 | 60 | 62 | 62 |
| deformed D(1) ‡ | 36 | 36 | 36 | 36 | 81 | 81 | 82 | 82 |
| deformed pair ‡ | 10 | 10 | 10 | 10 | 20 | 20 | 21 | 21 |

The task asked for at most 28 equations for PEP7 and at most 55 for PEP8. C(2)+D(1) reaches 13 to 19 and 30 to 41. The free parameters shrink at the same time, and the
next table shows what is left.

### 2.4 Naive dimension of the solution set (dim − lin)

| structure | (7,3,7)<br>40 eq | (7,4,7)<br>41 eq | (8,3,7)<br>40 eq | (8,4,7)<br>41 eq | (9,4,8)<br>88 eq | (10,4,8)<br>88 eq | (9,5,8)<br>93 eq | (10,5,8)<br>93 eq |
|---|--:|--:|--:|--:|--:|--:|--:|--:|
| no assumption | −13 | −14 | −5 | −6 | −44 | −34 | −49 | −39 |
| b₂ = 0 | −14 | −15 | −6 | −7 | −45 | −35 | −50 | −40 |
| C(2) | −15 | −15 | −8 | −8 | −42 | −33 | −44 | −35 |
| C(2), b₂ = 0 | −15 | −15 | −8 | −8 | −41 | −32 | −42 | −33 |
| C(2)+C(3) | −19 | −19 | −13 | −13 | −47 | −39 | −47 | −39 |
| C(3) relation, b₂ = b₃ = 0 | −19 | −19 | −12 | −12 | −51 | −42 | −55 | −46 |
| C(3) relation + D(1) | −20 | −20 | −14 | −14 | −52 | −44 | −52 | −44 |
| C(3) relation + D(2) | −19 | −19 | −13 | −13 | −48 | −40 | −51 | −43 |
| D(1) | −15 | −15 | −8 | −8 | −45 | −36 | −46 | −37 |
| D(2) | −18 | −18 | −11 | −11 | −50 | −41 | −53 | −44 |
| **C(2)+D(1)** | −4 | −4 | +2 | +2 | −12 | −4 | −13 | −5 |
| **C(2)+D(1), b₂ = 0** | −3 | −3 | +3 | +3 | −10 | −2 | −11 | −3 |
| C(2)+D(1), b₂ = b₃ = 0 | – | – | – | – | −11 | −3 | −12 | −4 |
| **C(2)+D(1), κ = 3** | −3 | −3 | +2 | +2 | −9 | −2 | −10 | −3 |
| κ = 2, moments and K1–K4 | – | – | – | +3 | – | – | – | – |
| κ = 2, all kernel conditions (with S) | – | – | – | +3 | – | – | – | – |
| κ = 3, all kernel conditions | – | – | – | – | −5 | +2 | – | +1 |
| κ = 3, kernel conditions, deformed C(3) | – | – | – | – | −8 | −2 | – | – |
| κ = 3, kernel conditions, deformed C(3), C(4) | – | – | – | – | – | −5 | – | – |
| C(2)+C(3)+D(1) | −7 | −7 | −2 | −2 | −16 | −9 | −16 | −9 |
| C(2)+D(2) | −18 | −18 | −12 | −12 | −46 | −38 | −47 | −39 |
| C(2)+D(2), b₂ = 0 | −18 | −18 | −12 | −12 | −45 | −37 | −45 | −37 |
| C(2)+C(3)+D(2) | −18 | −18 | −13 | −13 | −40 | −33 | −40 | −33 |
| D(1)+D(2) | impossible | impossible | impossible | impossible | impossible | impossible | impossible | impossible |
| C(2)+D(1)+D(2) | impossible | impossible | impossible | impossible | impossible | impossible | impossible | impossible |
| C(2)+C(3)+D(1)+D(2) | impossible | impossible | impossible | impossible | impossible | impossible | impossible | impossible |
| symmetric nodes and weights | −17 | −18 | −10 | −11 | −49 | −40 | −54 | −45 |
| symmetric + C(2) | −17 | −17 | −11 | −11 | −42 | −34 | −43 | −35 |
| symmetric + D(1) | −18 | −18 | −12 | −12 | −49 | −41 | −50 | −42 |
| symmetric + C(2)+D(1) | −7 | −7 | −2 | −2 | −16 | −9 | −17 | −10 |
| deformed C(2) ‡ | −8 | −8 | −1 | −1 | −23 | −14 | −25 | −16 |
| deformed D(1) ‡ | −16 | −16 | −9 | −9 | −46 | −37 | −47 | −38 |
| deformed pair ‡ | +5 | +5 | +11 | +11 | +8 | +16 | +7 | +15 |

‡ infeasible for p ≥ 3, because one of the surviving equations is c₂ = 0 (section 3.3). "impossible": no admissible point exists (proof in 7.1). "–": not computed; the kernel conditions
differ from class to class, so these rows are given for examples only. Appendix A contains codim, dim, zero, lin, jac and the spectral gaps for every row.

### 2.5 Reading the tables

* C(2) alone and D(1) alone do not preserve enough of the energy-preserving structure to pay for themselves at q=7. Together they do, because
  the trees with a pendant path collapse only when both the row relation (Ac) and the column relation (Aᵀb) are available (Theorem 2).
* The rows for the deformed pair with p ≥ 3 show the largest net gain, but they are **infeasible**: one of the surviving equations is c₂ = 0
  (section 3.3). The pair belongs to p = 2:

| target | equations | deformed C(2) alone: left | net | deformed D(1) alone: left | net | pair: left | net | pair: dim − lin |
|---|--:|--:|--:|--:|--:|--:|--:|--:|
| (5,2,6) | 20 | 16 | +1 | 16 | −1 | **5** | **+7** | +1 |
| (6,2,7) | 39 | 29 | +6 | 35 | −2 | **9** | **+20** | +1 |
| (7,2,7) | 39 | 29 | +5 | 35 | −3 | **9** | **+18** | +6 |
| (8,2,7) | 39 | 29 | +4 | 35 | −4 | **9** | **+16** | +12 |
| (7,2,8) | 86 | 59 | +22 | 80 | −1 | **19** | **+55** | −4 |
| (8,2,8) | 86 | 59 | +21 | 80 | −2 | **19** | **+53** | +2 |
| (9,2,8) | 86 | 59 | +20 | 80 | −3 | **19** | **+51** | +9 |

* For p=2, lin = 5, 9, 19 equals the symbolic count of section 3.2.
* dim − lin is an estimate, and the solution set can be larger. For (10,4,8) and (10,5,8) the kernel-condition row gives +2 and +1, the true dimensions are 3 and 2. Section 8.5 explains the difference.

---

## 3. The deformed pair C̃(2)+D̃(1) (`deformed_C2D1`, tokens `def2+dd1`)

### 3.1 Definition

For a parameter c₂ ∉ {0,1} put β = 1/(2(1−c₂)) and P(x) = βx(x−c₂). The class consists of all (A,b) with b·1 = 1 and

    (a)  A c = P(c)               Σ_j a_ij c_j = c_i (c_i − c₂) / (2(1−c₂))          for ALL rows i = 1..s
    (b)  Aᵀb = b∘(1 − P′(c))      Σ_i b_i a_ij = b_j (1 − c₂/2 − c_j) / (1−c₂)       for all columns j = 1..s
    (c)  c_s = 1 − c₂/2           (this is column s of (b) when b_s ≠ 0)

Row 2 of (a) reads 0 = 0, which is why the deformation is possible at all: classical C(2) always fails at stage 2. No weight has to vanish. Normalisation:
P(0) = 0, P(1) = ½, and b·c = ½, b·c² = 1/3 follow from (a) and (b). In terms of the symplecticity matrix M_s = BA + AᵀB − bbᵀ, (b) says
M_s·1 = (c₂/(1−c₂)) b∘(½ − c); classical D(1) is M_s·1 = 0.

### 3.2 Theorem 2 (pendant-path collapse) [P]

Let (A,b) satisfy Ac = P(c) and Aᵀb = b∘(1−P′(c)) with P(x) = p₁x + p₂x², P(1) = ½, b·1 = 1. If the free tree T contains a pendant path x–y–z (z a leaf, y of
degree 2), then

    E(T) = p₁ E(T₁) + p₂ E(T₂),      T_k = T with {y,z} replaced by k leaves at x.

*Proof.* Let R be T without y and z, and X the φ-vector of R rooted at x. Take v₀ in R.
(i) A root v ≠ x in R sees the branch x–y–z through the factor Aφ([t]) = Ac = Σp_kc^k, i.e. as Σp_k·(k leaves).
(ii) At the root x the branch contributes u([t]) = b·c = ½ = Σp_k = Σp_k u(t)^k.
(iii) The roots y and z contribute −(b·X) + (Aᵀb)·X = −b·(P′(c)∘X), up to the common sign of x. The k leaves of T_k contribute −k b·(c^{k−1}∘X), and Σp_k k c^{k−1} = P′(c). ∎

T₁ has one vertex less than T and T₂ has one pendant path less, so by induction every tree with a pendant path reduces to trees without one.
(For deg P > 2 the replacement trees have more vertices than T, so the argument stops working.) The equations that remain are

* the stars K_{1,k}, k = 4..q (k = 2, 3 are automatic): **q − 3** equations, solved linearly by b;
* the free trees without a vertex of degree 2 next to a leaf: **2, 5, 14** for q = 6, 7, 8. Section 4 lists them.

Total 5, 9, 19. The rank computations give the same numbers, so these equations are independent.

### 3.3 The classical order is exactly 2 [P]

u([[t]]) − 1/6 = b·P(c) − 1/6 = −c₂/(12(1−c₂)). So p ≥ 3 if and only if c₂ = 0, and then stage 2 is a copy of stage 1. (If a_i2 and b₂ grow like 1/c₂ at the same time, the limit is not trivial; see 3.8.)

### 3.4 Explicit parametrisation

Free: c₂,…,c_{s−1} and a_ij for 3 ≤ j < i ≤ s−1. Then

    c_s  = 1 − c₂/2,   β = 1/(2(1−c₂)),   P(x) = βx(x−c₂),   1 − P′(x) = (c_s − x)/(1−c₂)
    b    : Vandermonde system Σ b_i c_i^{k−1} = 1/k, k = 1..min(s,q)        (s > q: s−q free weights)
    a_i2 = [P(c_i) − Σ_{3≤j<i} a_ij c_j]/c₂,   a_i1 = c_i − Σ_{j≥2} a_ij     (i = 3..s−1;  a_21 = c₂)
    a_sj = [b_j(1 − P′(c_j)) − Σ_{j<i<s} b_i a_ij]/b_s                        (j = 1..s−1)

The last row satisfies its row sum c_s and (a) automatically. Remaining equations: quadrature conditions s < k ≤ q and the 2, 5 or 14 tree equations.

| target | nodes | free a_ij | free weights | equations (quadrature + trees) | difference | certified dimension |
|---|---|---|---|---|---|---|
| (4,2,5) | 2 | 0 | 0 | 1 + 0 | 1 | closed form |
| (5,2,6) | 3 | 1 | 0 | 1 + 2 | 1 | plane curve |
| (6,2,7) | 4 | 3 | 0 | 1 + 5 | 1 | 1 |
| (7,2,7) | 5 | 6 | 0 | 0 + 5 | 6 | 6 |
| (7,2,8) | 5 | 6 | 0 | 1 + 14 | −4 | none found |
| (8,2,8) | 6 | 10 | 0 | 0 + 14 | 2 | 2 |
| (9,2,8) | 7 | 15 | 1 | 0 + 14 | 9 | 9 (two roots of the C++ island) |

For q = 8 the solutions are double roots of these equations if s < 9. The effect is explained in 8.5 (here k = 9 − s): it does not change the count for s = 8 and improves it by 1 for s = 7, so the expected dimension of
PEP(7,2,8) is −3.

### 3.5 Closed forms

**PEP(4,2,5)** [X]: c₂ is free, c₃ = (6 − 25c₂ + 20c₂²)/(10(1−c₂)(1−3c₂)), c₄ = 1 − c₂/2, everything else from 3.4.
The referee's exact rational evaluation gives zero for c₂ = 1/10, 1/5, 1/4, 2/5, 1/2, 3/4. Example c₂ = 1/4:
c = (0, 1/4, 8/15, 7/8), b = (29/336, 16/51, 3375/11152, 256/861), largest coefficient 0.469.

**PEP(5,2,6)** [X, points N], with u = c₂, v = c₃, c₅ = 1 − u/2:

    c₄  = (20u²v − 15u² − 25uv + 18u + 6v − 4) / (30u²v − 20u² − 40uv + 25u + 10v − 6)
    a₄₃ = (105u³−215u²+120u−16) · (20u²v−15u²−25uv+18u+6v−4) · (30u³v−20u³−60u²v+40u²+35uv−24u−6v+4)
          · (30u²v²−40u²v+15u²−40uv²+50uv−18u+10v²−12v+4)
          / [ 5v(u−v) (30u²v−20u²−40uv+25u+10v−6)³ (42u³v−28u³+24u²v²−132u²v+77u²−32uv²+112uv−60u+8v²−24v+12) ]
    curve:  −200(u−1)(3u−1)(9u²−12u+2) v² + 10(945u⁵−2160u⁴+1260u³+102u²−176u+24) v
            − 6300u⁵ + 15825u⁴ − 12430u³ + 3110u² − 120u − 24 = 0

The discriminant in v is 100 times an irreducible polynomial of degree 10 in u
(893025u¹⁰ − 5443200u⁹ + 14094000u⁸ − 20225700u⁷ + 17629560u⁶ − 9652080u⁵ + 3336580u⁴ − 718560u³ + 92736u² − 6528u + 192).
14 points of the curve were checked with the referee (order (2,6) at 1e-40).

**An exact rational PEP(5,2,6)** [X]. The method has rational coefficients exactly if u and v are rational, and that needs a square discriminant. Among all rational u with |u| ≤ 2 and
denominator below 1200 this happens only for u = 1 (excluded, c₂ ≠ 1) and **u = 1/3**, where the curve is linear in v and gives v = 253/150:

    c = (0, 1/3, 253/150, 197/150, 5/6)
    b = (50591/498410, 29591/59682, 234375/184070656, −78125/19460448, 9341/23040)
    a₂₁ = 1/3;   a₃₁ = −103477/30000,  a₃₂ = 51359/10000;   a₄₁ = −60662801/7590000,  a₄₂ = 3156531/290000,  a₄₃ = −57918/36685;
    a₅₁ = −331140355/2031555408,  a₅₂ = 1499803905/1486638832,  a₅₃ = −6000000/305291903,  a₅₄ = 4500000/631180711

The referee's exact rational evaluation returns zero for all classical conditions up to order 2 and all PEP conditions up to order 6. Its value is theoretical (an exact existence proof):
two nodes lie outside [0,1] and the largest coefficient is 10.9. The curve has points with coefficients near 0.51.

### 3.6 Example: PEP(6,2,7), `fab7620499`

    c = (0, 0.10093529996780197134, 0.25607292354577761367, 0.45988851940805972003, 0.74518122688638635023, 0.94953235001609901433)
    b = (0.028992682587543797594, 0.15499762071967216709, 0.14867554614731117743, 0.27110015567775203580, 0.26733084592648118370, 0.12890314894123963838)
    a2. = (0.10093529996780197134)
    a3. = (0.037187533655046605910, 0.21888538989073100776)
    a4. = (-0.15735405943708918135, 0.42706240797825174611, 0.19018017086689715527)
    a5. = (0.38296150652479475745, -0.43101358379424834619, 0.26644599588541938005, 0.52678730827042055892)
    a6. = (-0.38999961388540007296, 0.87818411118801912136, -0.062929950930864537558, 0.052897286453236646459, 0.47138051719110785703)

20 digits (60 in the file). Largest coefficient 0.878, all weights positive, imaginary stability interval 2.81, residual 1.3e-60, full referee gate passed.

### 3.7 Which known methods belong to the class

The published PEP(2,2,3), (3,2,4), (4,2,5) and (5,2,6) satisfy (a)–(c) to 1e-55. Among the stored roots of all islands: 14/14 of (5,2,6), 320/320 of (6,2,7),
383/393 of (7,2,7), 383/383 of (8,2,8) and 420/420 of (9,2,8). The ten (7,2,7) exceptions are 6-stage deformed PEP(6,2,7) methods with a redundant stage (stage 2 a copy of stage 1,
a stage that is never used, or stage 4 a copy of stage 2). So **every method of classical order 2 with q ≥ 6 stored in the arena belongs to the class**, once redundant stages are removed.

### 3.8 Theorem 11: the limit c₂ → 0 and methods with one product f′(y₀)f(y₀) [P, N]

For an explicit method with a₂₁ = c₂ ≠ 0 introduce

    d_i = a_i2 c₂,   a′_i1 = a_i1 + a_i2   (i ≥ 3),        e = b₂c₂,   b′₁ = b₁ + b₂;        a_ij and b_j with j ≥ 3 unchanged.

**Theorem 11.** Every elementary weight of the method is a polynomial in c₂ and these variables. Its value at c₂ = 0 is the elementary weight of

    k₁ = f(y₀),   g = f′(y₀)k₁,   Y_i = y₀ + h(a′_i1 k₁ + Σ_{3≤j<i} a_ij f(Y_j)) + h² d_i g     (i = 3..s)
    y₁ = y₀ + h(b′₁k₁ + Σ_{j≥3} b_j f(Y_j)) + h² e g,

a method with s−1 evaluations of f and one Jacobian–vector product.

*Proof.* φ₁(•) = 1, and φ₁ = 0 on every other tree. Hence φ₂(•) = 1, φ₂([•^k]) = c₂^k, and φ₂ = 0 on every other tree. So a_i1φ₁(τ) + a_i2φ₂(τ) equals a′_i1 for τ = •,
d_i c₂^{k−1} for τ = [•^k] and 0 otherwise; the same holds for b. At c₂ = 0 only k = 1 is left, and d_i at the tree [•] is the weight of h²d_i f′(y₀)f(y₀). ∎

**Small residuals without a method.** Let X₀ solve the equations of PEP(s,p,q) at c₂ = 0. Then a₂₁ = c₂, a_i2 = d_i/c₂, a_i1 = a′_i1 − d_i/c₂, b₂ = e/c₂, b₁ = b′₁ − e/c₂ is an explicit RK method with residual O(c₂) and coefficients O(1/c₂).
Example with s = 7: the residual is 5.13e-3·c₂ and the largest coefficient 0.0229/c₂ for c₂ = 1e-2, …, 1e-12. Wherever such an X₀ exists, the residual of explicit s-stage methods has infimum 0, whether or not a method exists.
This is the case for (7,3,7), (7,4,7) and (9,4,8); section 9.3 shows that 294 of the 296 files stored for these targets are of this kind.

**The class.** For c₂ → 0 the deformed pair becomes C(2)+D(1) with c_s = 1:

    d_i = c_i²/2 − Σ_{3≤j<i} a_ij c_j,       a′_i1 = c_i − Σ_{3≤j<i} a_ij                               (i = 3..s−1)
    b′₁ + Σ b_i = 1,   e + Σ b_i c_i = 1/2,   Σ b_i c_i^{k−1} = 1/k  (k = 3..min(s,q))                  (sums over i ≥ 3)
    a_sj = [b_j(1−c_j) − Σ_{j<i<s} b_i a_ij]/b_s  (j ≥ 3)
    d_s  = [e − Σ_{3≤i<s} b_i d_i]/b_s,      a′_s1 = [b′₁ − 2e − Σ_{3≤i<s} b_i a′_i1]/b_s

Free are c₃..c_{s−1} and a_ij (3 ≤ j < i ≤ s−1), one unknown less than in 3.4, with the same remaining equations of 4.1. The product satisfies C(2) by itself (its φ vanishes on [[•]] and on [•,•]), so no stage has to be invisible
and no weight has to vanish. C(2), D(1) and the quadrature conditions give classical order at least 4, instead of 2 for the deformed pair with c₂ ≠ 0.

| evaluations + products | s | order (p,q) | unknowns − equations | found | tangent dimension | largest coefficient | one-step slopes, solution / energy |
|---|--:|---|---|---|--:|---|---|
| **5 + 1** | 6 | (4,7) | 6 − 6 = 0 | 2 different methods (8 hits in 60 random starts) | 0 | 3.49 and 17.14 | 5.00 / 8.00 |
| **6 + 1** | 7 | (4,7) | 10 − 5 = 5 | 166 roots, one from each stored (7,3,7) and (7,4,7) file | 5 | 0.95 to 40.5 | 5.00 / 7.99 |
| 7 + 1 | 8 | (4,8) | 15 − 14 = 1 | none (4 starts only) | – | – | – |
| **8 + 1** | 9 | (4,8) | 22 − 14 = 8 | 128 roots, from 128 of the 130 stored (9,4,8) files | 8 | 0.60 to 23.8 | 5.00 / 9.01 |

All of these are roots with residual below 1e-50, C(2) and D(1) hold to 1e-57 (`tmp/jvp_limit.py`, `tmp/jvp_checks.py`). The slopes come from an independent test without B-series: Hénon–Heiles, 50 digits, exact product (`tmp/jvp_integrate.py`). Over a fixed time the
solution error has slope 4.00 and the energy error 7.00 for q = 7; for q = 8 the energy slope is still falling towards 8 (8.24 at h = 1/128). The free parameters of two methods (the formulas above give the rest):

    5 + 1 (largest coefficient 3.49)
        c₃  = 0.370512587915287163025939937726749869
        c₄  = 0.421974554372775451090375810707730241
        c₅  = 0.773333369163641103993356426204662311
        a₄₃ = -0.803497500192907031708346867664364321
        a₅₃ = 1.40139965921688198765911032800746547
        a₅₄ = -0.0897261866443313333553692409737857629
    6 + 1 (largest coefficient 0.95)
        c₃  = 0.213857869773057554102929535599682936
        c₄  = 0.383170971902681259412754597598338167
        c₅  = 0.664928059573179749729278098952111255
        c₆  = 0.855424179870835929996301952014449575
        a₄₃ = 0.366860431554251757286732290937615752
        a₅₃ = -0.542774391201626289952155433991616056
        a₅₄ = 0.856069387195868975834089619018211874
        a₆₃ = 0.696551367406994061662153374234375563
        a₆₄ = -0.373496934262880657389547547030558498
        a₆₅ = 0.528584113767353804943587091108755106

The product f′(y₀)f(y₀) is one directional derivative (forward-mode differentiation). These are not explicit RK methods, the referee does not cover them, and they are **not** counted as solutions of the arena targets. All coefficients with 60 digits:
`logs/jvp_six.jsonl`, `logs/jvp_7_3_7.jsonl`, `logs/jvp_7_4_7.jsonl`, `logs/jvp_9_4_8.jsonl` (order: 0, a′₃₁, d₃, a′₄₁, d₄, a₄₃, …, b′₁, e, b₃, …).

**Does a family of explicit methods start at the limit?** [N] Let F(c₂;X) be the residual in the variables of Theorem 11. Roots with c₂ → 0 and bounded X can only approach a limit root X₀ at which ∂F/∂c₂ lies in the range of ∂F/∂X. The violation R(X₀) of this condition was
minimised over the limit family, starting from these limit roots (`tmp/jvp_branch.py`).

* (7,3,7): 36 of 109 starts reach the same zero, c₃..c₆ = 0.216164, 0.341911, 0.698822, 0.869633. There dR has full rank 5, but the second-order condition fails: the smallest residual is 0.00613·c₂² + O(c₂³) (60 digits, `tmp/jvp_second.py`). No family starts there.
* (7,4,7): no zero. The smallest value is 2.8e-6 (24 of 57 starts); smaller values occur only for c₃ → 0, the next degeneration of the same kind.
* (9,4,8): no zero. The smallest value is 3.4e-7 (116 starts, at most 90 s each); again smaller values occur only for c₃ → 0.

So the near-misses do not lead to explicit methods at any point that was reached.

---

## 4. The surviving equations (defect calculus)

### 4.1 Direct form, valid for every method with quadrature order q

d = Ac², e = Ac³, g = Ac⁴, h = Ac⁵. q=6 uses the first two, q=7 the first five, q=8 all fourteen. Together with quadrature they are the complete PEP system
in the deformed class; for classical C(2)+D(1) the conditions of 5.3 are added. (`explicit.py`; at all stored methods they vanish to 2.3e-59.)

| | tree | equation (= 0) |
|---|---|---|
| 6a | [t³,[t,t]] | 1/12 + 2b·(c∘e) − 3b·(c²∘d) |
| 6b | [[t,t],[t,t]] | −1/9 + 2b·d − 4b·(c∘Ad) |
| 7a | [t⁴,[t,t]] | 2/15 + 2b·(c∘g) − 4b·(c³∘d) |
| 7b | [t³,[[t,t]]] | −1/12 + b·d + b·e − 2b·(c∘Ae) − 3b·(c²∘Ad) |
| 7c | [t,[t,t],[t,t]] | −1/9 + 2b·(c∘d) − 4b·(c∘A(c∘d)) + b·(d∘d) |
| 8a | [t⁵,[t,t]] | 1/6 + 2b·(c∘h) − 5b·(c⁴∘d) |
| 8b | [t⁴,[t,t,t]] | 1/20 + 3b·(c²∘g) − 4b·(c³∘e) |
| 8c | [t⁴,[[t,t]]] | −1/15 + b·d + b·g − 2b·(c∘Ag) − 4b·(c³∘Ad) |
| 8d | [t,[t,t],[t,t,t]] | −1/12 + b·(c∘d) + b·(c∘e) − 2b·(c∘A(c∘e)) − 3b·(c²∘A(c∘d)) + b·(d∘e) |
| 8e | [[t,t,t],[t,t,t]] | −1/16 + 2b·e − 6b·(c²∘Ae) |
| 8f | [[t,t,t],[[t,t]]] | b·Ad − b·Ae + ⅓b·e − ¼b·d + 2b·(c∘A²e) − 3b·(c²∘A²d) |
| 8g | [t,t,[t,t],[t,t]] | 1/9 − 2b·(c²∘d) + 4b·(c∘A(c²∘d)) − 2b·(c∘d∘d) |
| 8h | [t,[t,t],[[t,t]]] | −b·A(c∘d) + b·(c∘Ad) − ⅓b·d + ⅓b·(c∘d) + 2b·(c∘A²(c∘d)) − 2b·(c∘A(c∘Ad)) + b·(d∘Ad) |
| 8i | [[[t,t]],[[t,t]]] | 2b·A²d − ⅔b·Ad + (b·d)² − 4b·(c∘A³d) |

### 4.2 Theorem 6 (defect form) [X]

In the class C(2)+D(1) put

    C_m = Ac^m − c^{m+1}/(m+1):                    δ = C₂,  ρ = C₃,  σ = C₄,  χ = C₅
    D_k = Aᵀ(b∘c^k) − b∘(1−c^{k+1})/(k+1):         ε = D₁,  ζ = D₂,  η = D₃,  ω = D₄
    N_{k,m} = b·(c^k∘C_m) = D_k·c^m

With quadrature order 8 the fourteen equations are equivalent to

| | defect form | | defect form |
|---|---|---|---|
| 6a | 2N₁₃ = 3N₂₂ | 8b | 3N₂₄ = 4N₃₃ |
| 6b | ε·δ = 0 | 8c | 2ε·σ + 4η·δ = 0 |
| 7a | 2N₁₄ = 4N₃₂ | 8d | b·(δ∘ρ) = 2ε·(c∘ρ) + 3ζ·(c∘δ) |
| 7b | 2ε·ρ + 3ζ·δ = 0 | 8e | ζ·ρ = 0 |
| 7c | b·δ² = 4ε·(c∘δ) | 8f | 2ε·Aρ = 3ζ·Aδ |
| 8a | 2N₁₅ = 5N₄₂ | 8g | b·(c∘δ²) = 2ε·(c²∘δ) |
| | | 8h | b·(δ∘Aδ) = 2ε·(c∘Aδ) − 2ε·A(c∘δ) |
| | | 8i | ε·A²δ = 0 |

*Status.* Direct form = defect form + fixed rational multiples of other equations, tested in exact rational arithmetic on 17 random dense members of the class (`defect_forms.py`).
The multiples are: 6b −⅔·6a; 7b −¼·7a; 7c −⅔·7a; 8c −⅕·8a+⅓·8b; 8d −¼·8a−⅓·8b; 8e −½·8b; 8f +(1/12)·8b−¼·8c+⅓·8e; 8g +⅔·8a;
8h +(1/9)·8b−⅓·8c+⅓·8d; 8i +(1/9)·8e−⅔·8f.

With c_s = 1 the column defects are explicit and the last stage drops out:

    ε_j = ½ b_j(1−c_j)²               − Σ_{i>j} b_i(1−c_i)  a_ij
    ζ_j = ⅓ b_j(1−c_j)²(2+c_j)        − Σ_{i>j} b_i(1−c_i²) a_ij
    η_j = ¼ b_j(1−c_j)²(3+2c_j+c_j²)  − Σ_{i>j} b_i(1−c_i³) a_ij

**Classical order inside C(2)+D(1).** p = 4 is automatic. p ≥ 5 ⇔ N₁₂ = 0. p ≥ 6 ⇔ also N₁₃ = N₂₂ = 0. p ≥ 7 ⇔ also N₂₃ = N₁₄ = 0, ε·ρ = 0 and b·δ² = 0.

---

## 5. C(2)+D(1) for p ≥ 3

### 5.1 Theorem 3 (relation products) [P]

Let r·r′ be the bilinear product of formal combinations of rooted trees that merges the roots, |r·r′| = |r|+|r′|−1. Then

    E(r·r′) = π(r)π(r′) − w_r·φ(r′) − w_{r′}·φ(r).

*Proof.* For a tree τ with an arbitrary vector Y attached at its root, the signed sum of the contributions of all roots inside τ is linear in Y. By induction over τ it equals G(τ)·Y:
the root gives π(τ)b·Y, and the roots inside τᵢ give −G(τᵢ)·(AY∘∏_{j≠i}Aφ(τⱼ)). In τ·τ′ the merged root contributes π(τ)π(τ′), the
roots inside the branches of τ contribute −w_τ·φ(τ′), and vice versa. ∎

Consequences for a method of PEP order q:

* **Necessary condition.** φ(r) = 0 and 2|r| ≤ q+2 imply π(r) = 0. Equivalently there is y ∈ ℝˢ with y·φ(τ) = π(τ) for all |τ| ≤ ⌊(q+2)/2⌋, i.e. |τ| ≤ 4 for q=7 and |τ| ≤ 5 for q=8.
* **Double roots.** If φ, w and π vanish on r and r′, E(r·r′) vanishes to second order. The plain Jacobian is then rank deficient and Newton's method converges
  only linearly. Adding y as s unknowns with the equations y·φ(τ) = π(τ) (**π-regularisation**, tokens `pi4`, `pi5`) restores quadratic convergence.

### 5.2 Theorem 4 (a relation that fails at one stage) [P]

Let φ(r) = δe_j with δ ≠ 0, |r| = m and q ≥ 2m. Then b_j = 0, and either π(r) = (w_r)_j = 0 or c_j = 1.

*Proof.* Attach k leaves to the root of r and call the result r_k. Theorem 3 gives 0 = E(r·r_k) = π(r)² − 2δc_j^k(w_r)_j − kδ²c_j^{k−1}b_j for k = 0, 1, 2. Eliminating π(r)²
yields δ²b_j = 2δ(w_r)_j(1−c_j) and (w_r)_j(1−c_j)² = 0. ∎

*Application.* C(2) on rows ≥ 3 means φ(r) = −(c₂²/2)e₂ with m = 3. So **b₂ = 0 is forced for q ≥ 6**. It also excludes methods in which C(2) fails only at one
additional visible stage.

### 5.3 Invisible stages and kernel conditions [P]

Let C(2) fail only on stages 2..κ, let these stages have weight 0, and let D(1) hold. Theorem 3 with r and its graftings [r], [[r]] gives conditions w_τ·α = 0 on the
column α through which the invisible stages act on the visible ones.

* **κ = 2**: b₂ = 0, α_i = a_{i2}c₂ (i ≥ 3), α₃ = c₃²/2 ≠ 0. Conditions: w_τ·α = 0 for |τ| ≤ q−2.
* **κ = 3**: b₂ = b₃ = 0, a_{i2} = 0 for i ≥ 4 (a choice of gauge, see 5.4), α_i = a_{i3}c₃ (i ≥ 4), α₄ = c₄²/2. Conditions: w_τ·α = 0 for |τ| ≤ q−3.

Written out with the defects of 4.2 and X_i = b_i(1−c_i)α_i:

| label | condition | κ=2, q=7 | κ=2, q=8 | κ=3, q=7 | κ=3, q=8 |
|---|---|---|---|---|---|
| moments | b·α = 0 and Σ X_ic_i^k = 0 | k = 0,1,2 | k = 0..3 | k = 0,1 | k = 0,1,2 |
| K1 | ε·α = 0 | yes | yes | yes | yes |
| K2 | ζ·α = 0 | yes | yes | – | yes |
| K3 | (Aᵀε)·α = 0 | yes | yes | – | yes |
| K4 | (b∘δ − 2c∘ε)·α = 0 | yes | yes | – | yes |
| S | Σ b_iα_i² = 0 | yes | yes | – | – |
| K5 | (b∘c∘δ − c²∘ε)·α = 0 | – | yes | – | – |
| S2 | Σ b_ic_iα_i² = 0 | – | yes | – | – |
| K6 | (b∘ρ − 3c∘ζ)·α = 0 | – | yes | – | – |
| K7 | (b∘Aδ + 2c∘Aᵀε)·α = 0 | – | yes | – | – |
| K8 | b·(α∘Aα) = 0 | – | yes | – | – |
| K9 | η·α = 0 | – | yes | – | – |
| K10 | (b∘δ − 2c∘ε)·Aα = 0 | – | yes | – | – |
| K11 | ζ·Aα = 0 | – | yes | – | – |
| K12 | (Aᵀε)·Aα = 0 | – | yes | – | – |

The moment conditions have an explicit solution: X_i = X(c_i)/ω′(c_i) with ω the nodal polynomial of the interior visible nodes and
deg X ≤ (number of these nodes) − 1 − (number of moments).

These conditions plus the 5 or 14 equations of section 4 plus quadrature are necessary and sufficient. κ=3 with q=8 is much cheaper than κ=2
(4 conditions instead of 14 besides the moments), and it is the class of practically all known PEP(10,p,8) methods.

*Check [N].* On all stored roots of the classes (residual below 1e-29, coefficients up to 5) every condition marked "yes" vanishes to 5e-26 or better: 2,496 roots for κ=2, q=7,
22 for κ=2, q=8, 406 for κ=3, q=7 and 1,409 for κ=3, q=8 (`tmp/more_checks.py`).

*General κ (derived, not implemented).* If the nested defects φ([r]), φ([[r]]), … vanish on the visible rows, the conditions are w_τ·α = 0 for |τ| ≤ q−κ.
For κ=4 and q=8 these are the moments k = 0,1 and K1; for q=7 only the moment k = 0. The invisible stages then enter through three
numbers g = L([t,t]), g₂ = L([t,t,t]) and h = L([[t,t]]) (notation of 5.4): Ac² gets the term αg, Ac³ the term αg₂, and Aδ the term α(h − g₂/3); the terms in Ac⁴ and Ac⁵ drop out.

### 5.4 Theorem 10 (gauge freedom of the invisible stages) [P]

*Setting (κ=3 class).* b₂ = b₃ = 0, D(1), and C(2) on rows i ≥ 4 only. Put α_i = a_{i2}c₂ + a_{i3}c₃. The class is in **normal form** if

    a_i2 = ρ₂α_i,  a_i3 = ρ₃α_i (i ≥ 4),   and L([[t]]) = ½L([t,t]) for the functional L(τ) = ρ₂φ₂(τ) + ρ₃φ₃(τ).

Normal form is equivalent to [A(Ac − ½c²)]_i = 0 for all i ≥ 4. (If this vanishes, a_{i2}c₂²/2 = a_{i3}φ₃(r), which gives the proportionality.)

**Theorem.** Let a PEP method of order q ≥ 7 be in normal form with g := L([t,t]) ≠ 0. Then **c₂ and c₃ are both free parameters**: for any c₂ ≠ c₃, both non-zero, put

    ρ₃ = (g − c₂)/(c₃(c₃ − c₂)),   ρ₂ = (c₃ − g)/(c₂(c₃ − c₂)),   a₃₂ = g/(2ρ₃c₂),   a₂₁ = c₂,   a₃₁ = c₃ − a₃₂,
    a_i2 = ρ₂α_i,   a_i3 = ρ₃α_i,   a_i1 = c_i − Σ_{j≥2}a_ij   (i ≥ 4),    everything else unchanged.

Classical and PEP order stay the same. The representative with a_{i2} = 0 is c₃ = g, a₃₂ = c₃²/(2c₂). For κ=2 only c₂ is free (keep a_{i2}c₂ fixed).

*Proof.* The formulas say L([t]) = 1, L([t,t]) = g, L([[t]]) = g/2. The visible components of φ(τ) depend on the invisible stages only through α_iL(·), and for
trees with at most 3 vertices L is fixed. Changing L(τ₀), |τ₀| ≥ 4, changes E([τ₀]·τ) = u(τ₀)π(τ) − w_τ·Aφ(τ₀) − G(τ₀)·φ(τ) by −dL(τ₀) w_τ·α, where |τ| ≤ q+1−4 = q−3. The vector φ([[r]])
is a non-zero multiple of α on the visible rows, with π([[r]]) = 0 and w_{[[r]]} = 0, so Theorem 3 gives w_τ·α = 0 exactly for |τ| ≤ q−3. For |τ| ≤ q−3 the visible part of w_τ involves L only
on trees with ≤ 3 vertices, so the values L(τ₀) can be changed one after the other. The classical conditions are treated in the same way: u of a tree with a branch [r] is a combination of
order conditions whose exact value is 0. κ=2 is the same argument with φ([r]) and |τ| ≤ q−2. ∎

*Checks [N].* 112 changes of c₂ and 88 random changes of (c₂,c₃) on the stored methods: no order changed. Census of all islands, roots with b₂ = b₃ = 0, D(1) and C(2) on rows ≥ 4:

| target | roots in the class | in normal form | exceptions |
|---|--:|--:|--:|
| (8,3,7) | 2 | 2 | 0 |
| (8,4,7) | 331 | 322 | 9 |
| (8,5,7) | 100 | 100 | 0 |
| (9,5,7) | 10 | 10 | 0 |
| (9,6,7) | 6 | 6 | 0 |
| (10,4,8) | 563 | 563 | 0 |
| (10,5,8) | 410 | 410 | 0 |
| (11,4,8) | 200 | 174 | 26 |
| (11,5,8) | 127 | 127 | 0 |
| (11,6,8) | 1 | 1 | 0 |
| (11,7,8) | 61 | 51 | 10 |
| (11,8,8) | 76 | 75 | 1 |
| (12,4,8) | 23 | 22 | 1 |
| (12,6,8) | 50 | 47 | 3 |
| (12,7,8) | 5 | 5 | 0 |
| (12,8,8) | 3 | 3 | 0 |

The exceptions are explained. In 40 of them the defect [A(Ac−½c²)]_i sits on a single row j, and Theorem 4 forces b_j = 0 there (observed: |b_j| ≤ 4e-29), so one more stage is invisible. One (11,7,8) root has the
defect on two tied stages (c₅ = c₁₀, b₅ = −b₁₀). The nine (8,4,7) exceptions are κ=2 roots with b₃ = 0. All 563 stored κ=3 roots of (10,4,8) and all 410 of (10,5,8) are in normal form. The only other stored (10,4,8) root (`cpp_pep/PEP_10_4_8_cpp_d6e2107f6f.json`) has b₂ = b₃ = b₄ = 0, i.e. κ = 4.

*The stability polynomial does not depend on the gauge* [P]: the invisible stages enter A^k·1 only through L([t]) = 1 and L([[t]]) = g/2 (A³·1 vanishes on stages 2 and 3). The gauge changes the error
constants of order ≥ q+1 and the coefficients of rows and columns 1–3.

**Use.** Search with a_{i2} = 0. Afterwards (c₂,c₃) are two free parameters for error constants and coefficient size (`kernel_gauge.py`). For the 22 stored κ=3 methods the largest coefficient
dropped in only two cases (1.142 → 0.734 and 0.614 → 0.601); in the others b or the active block a_ij (i > j ≥ 4) is the limit.

### 5.5 Theorem 7 (positivity) [P]

C(2) on all rows ≥ 3, D(1) and q ≥ 7 imply **Σ_{i≥3} b_i a_{i2}² = 0**. (The statement refers to the representative with C(2) on row 3; in other gauges of κ=3 it does not apply.)

*Proof.* With D(1), G(r) = 0. Hence w_{[t,r]} = b∘Aφ(r) and π([t,r]) = 0, so w_{[[t,r]]} = −Aᵀ(b∘Aφ(r)). Theorem 3 gives 0 = E(r·[[t,r]]) = b·(Aφ(r))² = (c₂⁴/4)Σb_ia_{i2}²; the tree has 3+6−1 = 8 vertices. ∎

So b ≥ 0 forces a_{i2} = 0 wherever b_i > 0, and b₃ = 0 because a₃₂ = c₃²/(2c₂) ≠ 0: **non-negative weights imply κ ≥ 3.** Stored examples with b ≥ 0 exist for (8,4,7), (9,6,7), (10,4,8) and (10,5,8).

### 5.6 Theorem 9 (what C(2) forces) and tied nodes [P]

Let C(2) hold on rows ≥ 3, q ≥ 6 (so b₂ = 0), c₂ ≠ 1, and let D = b − b∘c − Aᵀb be the defect of D(1). Then

    (identity)   D·φ(τ) = (c₂²/2)(w_τ)₂   for |τ| ≤ q−1        (Theorem 3 with r, because w_r = D)

(a) **D₂ = 0 and Σ D_ic_i^k = 0 for k = 0..q−2.** If D is supported on at most q−1 distinct nodes, it vanishes after summation over equal nodes, so D is a sum of ties κ(e_a − e_b)
with c_a = c_b. In particular **s ≤ q and pairwise distinct nodes imply D(1).** For s > q a second possibility is D_i = Π(c_i)/W′(c_i) on m ≥ q
distinct nodes with nodal polynomial W and deg Π ≤ m−q ("dd" in the census).

(b) **Tied last stage.** If D = κ(e_s − e_j) with c_s = c_j ≠ 1, merge stage s into stage j (b̂_j = b_j + b_s) and call the result (Â, b̂) with s−1 stages. Then

    a_s = a_j + D̂/b_s ,      D̂ = b̂ − b̂∘ĉ − Âᵀb̂ .

(c) **The split b_s is a free parameter** if 2p̂ + 1 > q, where p̂ is the classical order of the merged method: for τ = [τ₁..τ_k]

    u(τ) = û(τ) + Σ_i (D̂·φ(τ_i)) ∏_{l≠i} (Âφ(τ_l))_j + (terms with two or more factors D̂·φ)/b_s ,    D̂·φ(τ) = 0 for |τ| < p̂ .

*Proof of (a).* τ = [t^k] has (w_τ)₂ = k b₂c₂^{k−1} = 0; D₂ = 0 is Theorem 4. (b) (Aᵀb)_i = (Âᵀb̂)_i + b_s(a_{si} − a_{ji}) and D_i = 0 for i ≠ s, j; the columns j and s follow from c_s = c_j. (c) expand ∏(a_j + D̂/b_s)·φ(τ_l). ∎

**This is the structure of PEP(8,6,7).** That target does not appear in C(2)+D(1) numerically (0 hits in 392,000 starts), but 363 roots found by the C++ and homotopy islands exist. In 332 of them stage 8 is tied to a visible
stage; in the other 31 it is tied to stage 2 (c₈ = c₂, b₈ = −b₂). In the ten roots tested the merged 7-stage method has order (5,5), and the last stage lifts it to (6,7). Changing b_s keeps the orders in all tested cases
(see 9.4). The family through each of the three roots examined has dimension 1, so it consists of the split b₈ alone and the merged method is isolated. The stability polynomial does not depend on b_s [P], because a tree
with one branch at the root contributes û(τ) + D̂·φ(τ₁) without a term in 1/b_s. As b_s → ±∞ the last stage becomes a Jacobian–vector product; this explains the confluent valleys (two nodes merging, weights ±10⁶) that every chart without ties runs into.

Counting for ties [estimate, not searched]: PEP(7,4,7) about 7 unknowns against at least 13 conditions; PEP(9,4,8) with κ=3 about 13 against at least 31.

---

## 6. Further PEP-specific assumptions: deformed C(k) and D(k)

### 6.1 Theorem 5 (symmetric kernels) [P]

For the double stars the PEP equation reads E([t^a,[t^b]]) = −(aN_{a−1,b} − bN_{b−1,a}). In other words the bilinear form B(f,g) = b·(f′(c)∘[Ag(c) − ∫₀^c g]) has to be symmetric.
Write A on polynomials as Ag(c) = ∫₀^c Mg. Then B(f,g) = f(1)⟨1,(M−1)g⟩ − ⟨f,(M−1)g⟩, and this is symmetric for all polynomials if and only if **M is symmetric in L²(0,1) and M1 = 1**.
Classical assumptions are the case M = 1. If A maps degree k−1 to degree k for all k, a symmetric M is diagonal in the shifted Legendre basis: M = diag(1, λ₁, λ₂, …).

    λ₁ = 1/(1−c₂):     Ac  = (λ₁/2) c(c − (1−1/λ₁))                                       the pair of section 3
    λ₂ = 1+6θ:         Ac² = Q₂(c) = c³/3 + θc(c−1)(2c−1)                                 deformed C(3), λ₁ = 1
    λ₃ = 1+20ν:        Ac³ = Q₃(c) = c⁴/4 + (3θ/2)c(c−1)(2c−1) + νc(c−1)(5c²−5c+1)        deformed C(4)
    columns:           Aᵀ(b∘g(c)) = b∘(MG)(c),   G(ξ) = ∫_ξ¹ g

* p ≥ 3 ⇔ λ₁ = 1, and then p = 4 is automatic. p ≥ 5 ⇔ θ = 0, since u([t,[t,t]]) − 1/15 = −θ/60.
* Classical C(3) (θ = 0) costs p = 5; the θ-family keeps the benefit of C(3) at p = 4. Four κ=3 roots of (10,4,8), all stored here (`2da80cbb67`, `a7c3d92b0b`, `bccd5e3500`, `8a39a5f3b3`), satisfy Ac² = Q₂(c) with
  θ = −0.0046, 0.0572, 0.0572, −0.464, so the family is not empty. The other 559 roots do not satisfy it.
* In terms of M_s = BA + AᵀB − bbᵀ: D(1) ⇔ M_s·1 = 0, and given C(2), D(2) ⇔ M_s·c = 0.

### 6.2 Deformed C(3) as a search chart

With κ=3 the assumption Ac² = Q₂(c) on the visible rows fixes θ by row 4 and removes one free entry per row. With Ac³ + (G₃−g²)α = Q₃(c) in addition, all y-conditions of 5.1 hold automatically,
so the system is regular without extra unknowns. For PEP(10,4,8) this leaves 11 unknowns (section 8.4). It is the fastest chart for that target.

### 6.3 Support argument for D̃(2) [P for the moments; consequence by counting]

Let κ=3, q=8, Ac² = Q₂(c) on the visible rows and ε′ = Aᵀ(b∘c) − ½b∘(1 − c² − θL₂(c)), L₂ = 6x²−6x+1. Then ε′·c^m = 0 for m = 0..5 and ε′_s = ½θb_s. With seven distinct visible nodes (s = 9 with θ ≠ 0, or
s = 10 with θ = 0) ε′ is determined up to a factor, and the remaining equations then act as if C̃(4) and C̃(5) were imposed; the count is −3 to −4. For θ = 0 and s = 10 the way out is a tie
c_{s−1} = c_j with ε = κ(e_{s−1} − e_j). This is the class of `tied.exe`, which finds PEP(11,p,8) easily and PEP(10,6,8), PEP(10,7,8) not at all.

---

## 7. Obstructions

### 7.1 D(1)+D(2) is impossible, classical or deformed [P]

*Classical.* Take the last stage j with b_j ≠ 0 and c_j ≠ 1. All later stages with non-zero weight have c_i = 1, so D(1) and D(2) read Σ_{i>j}b_ia_ij = b_j(1−c_j) = ½b_j(1−c_j²), hence c_j = 1, a contradiction.
If every visible node were 1, quadrature would fail. The sampler agrees: 0 admissible points in 428 to 1276 tries.

*Deformed.* Add to the pair of section 3 (h = c₂ ≠ 0) the relations Ac² = P₂(c), Aᵀ(b∘c) = ½b∘(1−P₂′(c)) with a cubic P₂. Stage 2 and quadrature force P₂(x) = x(x−h)(x−2h)/(3(1−h)(1−2h)). The last column needs
P₂′(1−h/2) = 1, which is h²/4 = 0, a contradiction.

### 7.2 Theorem 8: s = 7, q = 7 with C(2)+D(1) [P, X]

Let s = q = 7, C(2) on rows ≥ 3 and D(1). Then b₂ = 0, and either

> **(B)** c₃,…,c₆ are pairwise distinct and ≠ 1, b₃,…,b₆ ≠ 0, b has both signs and a_{32},…,a_{62} ≠ 0,

or no method exists. All cases outside (B):

| case | argument | status |
|---|---|---|
| some b_j = 0 (3 ≤ j ≤ 6) | three interior nodes remain, the moments k = 0,1,2 give α = 0 on them; α₃ = c₃²/2 ≠ 0 forces j = 3, i.e. κ=3: computation below | [X] |
| c_i = c_j, b_i + b_j ≠ 0 | moments and S give α = 0, contradiction to α₃ ≠ 0 | [P] |
| some c_i = 1 (i ≤ 6), b_i + b₇ ≠ 0 | α = 0 at the other nodes, so i = 3; then α₇ = α₃ and (b₃+b₇)α₃ = 0, contradiction | [P] |
| some c_i = 1, b_i + b₇ = 0 | i = 3, visible nodes 0 and the three Radau-I nodes; K1, K2, 6a, 7a are four linear equations in a₅₄, a₆₄, a₆₅ and are inconsistent for all six orderings (`nogo_s7_radau.py`, 120 digits, normalised determinants 7e-5 to 3e-3) | [X] |
| c_i = c_j with b_i + b_j = 0, or two coincidences | at most two interior nodes, quadrature order ≤ 6 | [P] |
| b₇ = 0 | stage 7 is unused, and the same argument excludes s = 6 | [P] |

*The κ=3 computation* (`nogo_s7.py`). The visible nodes 0,x,y,z,1 carry an order-7 rule, so x,y,z are the roots of s³ − (8/7+5w)s² + (2/7+5w)s − w with w = (x³ − (8/7)x² + (2/7)x)/(5x² − 5x + 1). The moments give X_i = t/ω′(c_i).
K1 is linear in a₆₅, and c₃ drops out of 6a and 6b. So 6a and 6b are two conditions on a curve with the one parameter x. In ℚ(x)[y]/(quadratic) their norms have the numerators

    6a:  2205x⁶ − 2520x⁵ − 364x⁴ + 1050x³ − 114x² − 96x + 17
    6b:  (7x² − 6x + 1)(1260x⁴ − 2280x³ + 1357x² − 298x + 23)

with constant gcd, so there is no common zero. (5x² − 5x + 1 = 0 is impossible, because the numerator of w does not vanish there.) The coefficient of a₆₅ in K1 vanishes only for 7x² − 7x + 1 = 0;
there z = ½ makes K1 read −5 = 0, and y = ½ is a regular point already covered. ∎

Corollaries: no PEP(7,p≥3,7) with C(2)+D(1) has b ≥ 0. By Theorem 9 the statement also covers every PEP(7,p≥3,7) with C(2) and distinct nodes. Stratum (B) has 6 unknowns and 10 equations;
1,706,266 starts gave no root, best residual 1.65e-4 [N]. A sub-stratum of (B) that the chart reaches only as a limit is c_i = 0 for one i ∈ {4,5,6} (node 0 repeated). It has
5 unknowns and the same 10 equations and was not searched separately.

### 7.3 Expected dimension from relation classes [estimate]

Methods can also be classified by linear relations among elementary weights, without C(2) or D(1). Let m₄ be the number of independent relations among the φ(τ), 2 ≤ |τ| ≤ 4. The matrices A with given m₄ form a set of dimension
s(s−1)/2 − m₄(s−8+m₄). Theorem 3 makes D of the equations dependent and costs #π conditions, so the expected dimension is dim S + s − (#E − D + #π) (`class_dim.py`, `expected_dim.py`):

| target | m₄ = 1 | m₄ = 2 | m₄ = 3 |
|---|--:|--:|--:|
| (7,3,7) | −5 | −2 | −4 |
| (7,4,7) | −6 | −3 | −5 |
| (8,3,7) | +1 | +2 | +1 |
| (8,4,7) | 0 | +1 | 0 |
| (9,3,8) | −10 | −6 | −4 |
| (9,4,8) | −11 | −7 | −5 |
| (9,5,8) | −16 | −12 | −10 |
| (10,3,8) | −6 | −1 | 0 |
| (10,4,8) | −7 | −2 | −1 |
| (10,5,8) | −12 | −7 | −6 |
| (11,3,8) | 0 | +6 | – |
| (11,4,8) | −1 | +5 | – |
| (11,5,8) | −6 | 0 | – |

*Comparison with observation* [N]. All stored roots that satisfy neither C(2) nor D(1) at any stage were sorted by m₄ (`tmp/unstructured.py`), and the family dimension was computed for examples (`tmp/dims_by_m4.py`, `tmp/dims_foreign.py`):

| target | m₄ | stored unstructured roots | expected | observed (examples) |
|---|---|---|---|---|
| (8,3,7) | 1 | 1,104 | +1 | 1 (6 roots) |
| (8,3,7) | 2 | 624 | +2 | 2 (3 roots) |
| (8,4,7) | 1 | 201 | 0 | 0 (3 roots) |
| (8,4,7) | 2 | 426 | +1 | 1 (3 roots) |
| (11,4,8) | 2 | 37 | +5 | 5 (2 roots) |

The estimate is right in all five cases. A negative number means that solutions are not expected without additional structure. All entries for (7,3,7), (7,4,7), (9,4,8) and (10,4,8) are negative.
The corresponding estimates for C(2)+D(1) are in the table of 8.5: −3 for (7,4,7), and −2 (κ=3) and −4 (κ=2) for (9,4,8).

---

## 8. Generation 2: formulas for the engines

### 8.1 What to implement, in order

1. The deformed chart (3.4) for p = 2. It is complete for all known p = 2 methods.
2. The κ=3 chart (8.2) for (8,4,7), (8,5,7), (9,6,7) and with y or θ for (10,4,8), (11,p,8).
3. The κ=2 chart (8.3) for q = 7.
4. Post-processing: gauge (c₂,c₃) of Theorem 10, free split b_s of Theorem 9. Both leave the stability polynomial unchanged and move the error constants.
5. Not yet built, and the best chance for new targets: κ=4 (5.3) and tied last stages (5.6), see 9.5.

### 8.2 Chart κ=3 (explicit parametrisation in defect coordinates, `minimal.cpp`)

n = s−4 visible interior stages with nodes x₁..x_n (= c₄..c_{s−1}), x_L = 1 (L = n+1, stage s), node 0 (stage 1).

    nodes     x_1..x_n free.  If q = n+3 the last one follows from quadrature:
              x_n = I(z)/I(1),  I(f) = ∫₀¹ f(z) z(z−1) ∏_{i<n}(z−x_i) dz .
              For (8,p,7) this is  10 − 14e₁ + 21e₂ − 35e₃ + 70e₄ = 0  in the elementary symmetric functions of x_1..x_4.
    weights   b interpolatory on {0,x_1..x_n,1};  if n+2 > q add Σ_k ν_k x^k/W′(x), W = nodal polynomial, k < n+2−q
    alpha     α_i = t X(x_i)/(b_i(1−x_i)ω′(x_i)),  ω = ∏_{i≤n}(z−x_i),  X(z) = 1 + Σ_k m_k(z−x₁)^k,
              deg X ≤ n−1−(q−5),   t from α_1 = x₁²/2
    rows      a_ij free for 2 ≤ j < i ≤ n;   a_i1 = (x_i²/2 − α_i − Σ_{2≤j<i} a_ij x_j)/x₁
    last row  a_Lj = (b_j(1−x_j) − Σ_{j<i≤n} b_i a_ij)/b_L,    α_L = −Σ_{i≤n} b_iα_i/b_L
    moments   (Ac^m)_i = α_i g^{m−1} + Σ_j a_ij x_j^m ,   g = c₃ free
    residuals K1, 6a, 7a, 6b, 7b, 7c;   q = 8: also K2, K3, K4, 8a..8i;   p = 5, 6, 7: the conditions at the end of 4.2
              (all sums run over the visible stages only; the invisible ones drop out because of the moments and K1–K4)
    tableau   c₂ free, a₂₁ = c₂, a₃₂ = g²/(2c₂), a₃₁ = g − a₃₂, a_i3 = α_i/g, a_i2 = 0, a_i1(first column) = c_i − Σ_{j≥2} a_ij

K1, K2, K4, 6a, 7a, 8a, 8b, N₁₂, N₁₃, N₁₄, N₂₃ are linear in the rows of A: solve them first to initialise the free a_ij.

### 8.3 Chart κ=2

n = s−3 visible interior stages x₁..x_n = c₃..c_{s−1}. Same formulas with α_i = a_{i2}c₂, deg X ≤ n−1−(q−4) and
(Ac^m)_i = Σ_j a_ij x_j^m for m ≥ 2 (the gauge c₂ → 0 is allowed in the equations). Residuals: add K2, K3, K4, S (q=7) or the full κ=2 list of 5.3 (q=8). Tableau: c₂ free, a_i2 = α_i/c₂.

### 8.4 PEP(10,4,8) in 11 unknowns (θ-chart, no y needed)

Unknowns x₁..x₆, g, ν and a₅₄, a₆₄, a₆₅ (indices of visible stages). Require Ac² = Q₂(c) and Ac³ + (G₃−g²)α = Q₃(c) on all visible rows, with Q₂, Q₃ from 6.1:

    row 1     α₁ = x₁²/2,   θ = (α₁g − x₁³/3)/(x₁(x₁−1)(2x₁−1)),   G₃ = Q₃(x₁)/α₁
    row 2     α₂ = (Q₂(x₂) − x₂²x₁/2)/(g − x₁),   a₂₁ = (x₂²/2 − α₂)/x₁,   residual α₂G₃ + a₂₁x₁³ − Q₃(x₂)
    row 3     3×3 system for (α₃, a₃₁, a₃₂):  Σ with (1,g,G₃), (x₁,x₁²,x₁³), (x₂,x₂²,x₂³)  =  (x₃²/2, Q₂(x₃), Q₃(x₃))
    X         m₁, m₂ from α₂ and α₃;  α_i for i ≥ 4 as in 8.2
    rows ≥ 4  a_ij (4 ≤ j < i) free;  a_i1, a_i2, a_i3 from the 3×3 moment system
    residuals row 2 and the 18 of 8.2 (19 equations of rank 9)

### 8.5 Chart sizes

| target | chart | unknowns | composition | equations | difference | k | expected dim | observed dim | hits / starts |
|---|---|--:|---|--:|--:|--:|--:|--:|---|
| (7,4,7) | κ = 2 | 6 | 3 nodes, 3 rows | 10 | −4 | 0 | −3 | – | 0 / 1,706,266 |
| (8,4,7) | κ = 3 | 8 | 3 nodes, 3 rows, 1 X, g | 6 | +2 | 0 | +3 | 3 | 5,781 / 36,019 |
| (8,4,7) | κ = 2 | 12 | 5 nodes, 6 rows, 1 X | 10 | +2 | 0 | +3 | 3 | 1,618 / 69,610 |
| (8,5,7) | κ = 3 | 8 | 3 nodes, 3 rows, 1 X, g | 7 | +1 | 0 | +2 | 2 | 301 / 16,463 |
| (8,5,7) | κ = 2 | 12 | 5 nodes, 6 rows, 1 X | 11 | +1 | 0 | +2 | 2 | 165 / 91,489 |
| (8,6,7) | κ = 3 | 8 | 3 nodes, 3 rows, 1 X, g | 8 | 0 | 0 | +1 | – | 0 / 223,584 |
| (8,6,7) | κ = 2 | 12 | 5 nodes, 6 rows, 1 X | 12 | 0 | 0 | +1 | – | 0 / 168,256 |
| (9,6,7) | κ = 3 | 14 | 5 nodes, 6 rows, 2 X, g | 8 | +6 | 0 | +7 | 7 | 17,521 / 60,285 |
| (9,6,7) | κ = 2 | 19 | 6 nodes, 10 rows, 2 X, 1 null | 12 | +7 | 0 | +8 | 8 | – |
| (9,7,7) | κ = 3 | 14 | 5 nodes, 6 rows, 2 X, g | 12 | +2 | 0 | +3 | – | 1,609 / 81,836 |
| (9,4,8) | κ = 3 | 12 | 4 nodes, 6 rows, 1 X, g | 18 | −6 | 3 | −2 | – | 0 / 327,052 (with y) |
| (9,4,8) | κ = 3, deformed C(3) (θ-chart 1) | 8 | 4 nodes, 3 rows, g | 18 | −10 | – | – | – | 0 / 308,923 (with y) |
| (9,4,8) | κ = 3, deformed C(3)+C(4) (θ-chart 2, 8.4) | 7 | 4 nodes, 1 row, g, ν | 20 | −13 | – | – | – | 0 / 538,906 |
| (9,4,8) | κ = 2 | 17 | 6 nodes, 10 rows, 1 X | 28 | −11 | 4 | −4 | – | 0 / 136,347 |
| (10,4,8) | κ = 3 | 19 | 6 nodes, 10 rows, 2 X, g | 18 | +1 | 2 | +3 | 3 | 5 / 66,876 (with y) |
| (10,4,8) | κ = 3, deformed C(3) (θ-chart 1) | 14 | 6 nodes, 6 rows, 1 X, g | 18 | −4 | – | – | – | 7 / 101,097 (with y) |
| (10,4,8) | κ = 3, deformed C(3)+C(4) (θ-chart 2, 8.4) | 11 | 6 nodes, 3 rows, g, ν | 19 | −8 | – | – | – | 201 / 308,893 |
| (10,4,8) | κ = 2 | 25 | 7 nodes, 15 rows, 2 X, 1 null | 28 | −3 | 3 | +1 | – | – |
| (10,5,8) | κ = 3 | 19 | 6 nodes, 10 rows, 2 X, g | 19 | 0 | 2 | +2 | 2 | 0 / 139,390 (with y) |
| (10,5,8) | κ = 3, deformed C(3)+C(4) (θ-chart 2, 8.4) | 11 | 6 nodes, 3 rows, g, ν | 20 | −9 | – | – | – | 0 / 161,644 |
| (11,4,8) | κ = 3, deformed C(3)+C(4) (θ-chart 2, 8.4) | 17 | 7 nodes, 6 rows, 1 X, 1 null, g, ν | 19 | −2 | – | – | – | 96 / 17,129 |

κ=3 with s = 7 needs two quadrature conditions on the nodes and is settled by Theorem 8.

*Expected dimension.* For q=8 the conditions y·φ(τ) = π(τ), |τ| ≤ 5, of 5.1 read y·c^m = 1 (m = 0..4) and y·δ = y·(c∘δ) = y·ρ = y·(Aδ) = y·α = 0, for κ=2 also y·(c∘α) = y·(Aα) = 0. These are 10 (κ=3) or 12 (κ=2) conditions for the
s−2 or s−1 visible components of y. Let k be the number of conditions that are left over. Then there are k relations r with φ(r) = 0, and Theorem 3 gives E(r·r′) = π(r)π(r′) for them. These are k(k+1)/2 equations that impose only the k conditions
π(r) = 0. The expected dimension is therefore

    difference + k(k−1)/2 + 1        (the last 1 is the free c₂;  for q = 7 there are 5 or 6 conditions and k = 0).

It agrees with the observed dimension of all stored families in the table. For the deformed class (3.4) k = 9 − s, and c₂ is already one of the unknowns, so the last 1 is dropped; this gives 2 for (8,2,8) and 9 for (9,2,8), as observed. The mechanism was checked at the stored q = 8 roots with s ≤ 10: the nullity of the full system is larger than the dimension by exactly k,
and outside the θ-family the second-order terms are the products of k linear forms (`tmp/plain_dim.py`, `tmp/second_order.py`). The (11,7,8) and (11,8,8) methods have tied nodes and are not covered by this count.
A positive value does not guarantee roots: (8,6,7) has +1 and no hit in this class. In the θ-charts many equations are dependent at the roots, so the difference is not a dimension count; for (10,4,8) the
rank is 9, and 11 − 9 + 1 = 3 is the observed dimension.

*In the solver.* For k > 0 Newton's method on the chart equations converges only linearly. Add y (the five power conditions are solved explicitly, which leaves n−3 more unknowns) together with the other y-conditions. θ-chart 2 does not need this.

### 8.6 Practical rules

* Reject starting points with |b_i| > 2 or |α_i| > 2 (`--bmax 2`). It is cheap and removes most confluent valleys.
* Keep |c₂| > 1e-3 while searching with the unreduced system. Otherwise the optimiser slides into cascades c₄ ~ 1e-2, c₃ ~ c₄²/2, c₂ ~ c₃²/2.
* c_{s−1} → 1 with b_{s−1} ≈ −b_s → ±10²..10⁶ is the signature of a missing tied solution (5.6), not of a root.
* A double-precision residual of 1e-8 to 1e-11 is not evidence for a root. Require quadratic convergence of the regularised system, or a drop to 1e-17 in 80-bit arithmetic. For (7,2,8) the best stationary point had 6.6e-11 and no real or complex root nearby.
* Signature of the limit of 3.8: small c₂ (8e-5 to 0.07 in the stored files), b₂ and a_{i2} growing like 1/c₂ with b₁ ≈ −b₂ and a_{i1} ≈ −a_{i2}, and a residual that falls only together with c₂. Reject such points, or test them in the variables (c₂, d, a′, e, b′), in which the limit is an ordinary root.
* Plain LM on the full system sees double roots (5.1) and stalls; use the charts or the π-regularisation.

---

## 9. Searches, census, open strata

### 9.1 Hit rates (hits / starts) [N]

| target | chart or structure | hits / starts |
|---|---|---|
| (6,2,7) | deformed | 3,822 / 17,263 |
| (7,2,7) | deformed | 406 / 757 |
| (8,2,8) | deformed + y | 1 / 8,600 and 8 / 98,293 |
| (8,4,7) | κ=3, `minimal` | 5,781 / 36,019 in 5 s |
| (8,4,7) | κ=2, `minimal` | 1,618 / 69,610 |
| (8,5,7) | κ=3 / κ=2, `minimal` | 301 / 16,463 and 165 / 91,489 |
| (9,6,7) | κ=3, `minimal` | 17,521 / 60,285 |
| RK7 with 9 stages, (9,7,7) | κ=3, `minimal` | 1,609 / 81,836 |
| (10,4,8) | κ=3 general + y | 5 / 66,876 |
| (10,4,8) | κ=3, θ-chart 1 + y | 7 / 101,097 |
| (10,4,8) | κ=3, **θ-chart 2** | **154 / 186,115 in 45 s**, 47 / 122,778 |
| (10,4,8) | `reduced`: κ=3 + y / θ + y | 1 / 145,615 and 38 / 28,908 |
| (11,4,8) | κ=3, θ-chart 1 / 2 | 23 / 8,577 and 96 / 17,129 |
| (11,5,8), (11,6,8) | `reduced`, θ + y | 87 / 4,302 and 171 / 7,904 |
| (11,7,8) | `tied` | 412 / 119,764 |
| (8,3,7) | full space, no structure (`none`) | 32 / 9,122 |
| (9,3,7), (9,4,7), (7,3,6) | full space, no structure | 569 / 9,263, 304 / 9,576, 2,246 / 7,668 |

### 9.2 Targets without a hit [N]

| target | chart or structure | starts | best residual |
|---|---|---|---|
| (7,3,7) | full space (23,978), relation classes and other deformed pairs | 74,716 | 3.8e-8, stationary |
| (7,3,7) | full space with C(2)+D(1) | 11,243 | 1.2e-5 |
| (7,4,7) | full space (21,950), relation classes and other deformed pairs | 60,682 | 1.2e-7, stationary |
| (7,4,7) | full space with C(2)+D(1) | 22,233 | 2.2e-6 |
| (7,4,7) | C(2)+D(1), κ=2, `minimal` | 1,023,869 + 682,397 | 1.65e-4 |
| (7,4,7) | `reduced`, C(2)+D(1), six variants | 558,699 | 3.2e-10 (stationary, confluent) |
| (7,2,8) | deformed + y | 155,308 | 1.3e-8; after long refinement a stationary point with 6.6e-11, no real or complex root nearby |
| (8,6,7) | C(2)+D(1), κ=3 / κ=2, `minimal` | 223,584 / 168,256 | 2.0e-10 / 1.6e-9 (confluent); roots exist in the tied class |
| (9,4,8) | κ=3, θ-chart 2 | 538,906 | 3.8e-4 |
| (9,4,8) | κ=3, θ-chart 1 + y | 308,923 | 6.9e-6 (confluent) |
| (9,4,8) | κ=3 general + y | 327,052 | 8.5e-8 (confluent, b = ±945) |
| (9,4,8) | κ=2 | 136,347 | 8.9e-5 |
| (9,4,8) | `reduced`: κ=3 + y, θ + y | 111,976 and 433,463 | 6.3e-7 and 1.8e-6 |
| (9,4,8) | full space with C(2)+C(3)+D(1)+D(2) | 9,996 | 4.6e-4 (the class is empty, 7.1) |
| (9,3,8) | relation classes and other deformed pairs | 8,175 | 1.7e-5 |
| (10,5,8) | κ=3 θ-chart 2 / general + y | 161,644 / 139,390 | 7.9e-8 / 8.2e-8 (confluent); no own root |
| (10,6,8), (10,7,8) | `tied` | 540,515 / 82,259 | 4.8e-10 / 3.1e-6 |

Elimination walks (move along a known family and minimise |b_{s−1}|): (7,2,7) → (6,2,7) reaches 4e-19, which validates the method. (10,4,8) → (9,4,8) stops at 1.6e-2, (8,4,7) → (7,4,7) at 7.8e-4 with coefficients at the
cap, (8,2,8) → (7,2,8) at 9.7e-4. These walks are random (0.29 to 0.42 million proposals for the first, third and fourth family, 95,000 for (10,4,8); coefficients capped at 20), so they show only that no method with one stage less was reached.

### 9.3 Survey of all islands (read-only)

State of 2026-12-25 21:31: 11,597 files with q ≥ 6 in `results/raw/`. "Converged" means referee residual below 1e-20.

| target | files | converged | converged roots per island | best residual |
|---|--:|--:|---|--:|
| (5,2,6) | 17 | 14 | Rust 14 | 1.5e-33 |
| (6,3,6) | 61 | 11 | Rust 11 | 3.1e-33 |
| (6,2,7) | 320 | 320 | algebra (this island) 5, C++ 119, homotopy 196 | 6.0e-71 |
| (7,2,7) | 393 | 393 | algebra (this island) 5, C++ 87, homotopy 301 | 4.3e-71 |
| (7,3,7) | 109 | 0 | **none** | 1.4e-09 |
| (7,4,7) | 57 | 0 | **none** | 1.9e-09 |
| (8,3,7) | 2000 | 1731 | algebra (this island) 4, C++ 175, homotopy 1535, Rust 17 | 1.7e-71 |
| (8,4,7) | 3189 | 2958 | algebra (this island) 10, C++ 216, homotopy 2717, Rust 15 | 1.0e-71 |
| (8,5,7) | 420 | 420 | algebra (this island) 12, C++ 96, homotopy 312 | 3.8e-71 |
| (8,6,7) | 363 | 363 | C++ 124, homotopy 239 | 4.3e-71 |
| (9,4,7) | 330 | 127 | Rust 127 | 1.9e-33 |
| (9,5,7) | 264 | 163 | C++ 82, Rust 81 | 4.8e-35 |
| (9,6,7) | 92 | 92 | algebra (this island) 7, C++ 85 | 2.7e-61 |
| (8,2,8) | 383 | 383 | algebra (this island) 7, C++ 13, homotopy 363 | 2.7e-70 |
| (9,2,8) | 420 | 420 | C++ 86, homotopy 334 | 1.0e-71 |
| (9,4,8) | 130 | 0 | **none** | 5.5e-10 |
| (10,4,8) | 974 | 564 | algebra (this island) 9, C++ 150, homotopy 396, Rust 9 | 5.8e-71 |
| (10,5,8) | 633 | 410 | algebra (this island) 2, C++ 99, homotopy 307, Rust 2 | 2.7e-70 |
| (11,4,8) | 647 | 248 | C++ 37, homotopy 141, Rust 70 | 4.7e-71 |
| (11,5,8) | 187 | 127 | homotopy 127 | 5.7e-71 |
| (11,6,8) | 60 | 60 | C++ 60 | 3.2e-35 |
| (11,7,8) | 63 | 63 | algebra (this island) 1, C++ 62 | 1.6e-60 |
| (11,8,8) | 78 | 78 | algebra (this island) 1, C++ 77 | 3.2e-60 |
| (12,4,8) | 212 | 36 | C++ 29, Rust 7 | 6.1e-35 |
| (12,5,8) | 60 | 0 | **none** | 1.5e-10 |
| (12,6,8) | 64 | 64 | C++ 64 | 4.8e-35 |
| (12,7,8) | 60 | 60 | C++ 60 | 4.8e-35 |
| (12,8,8) | 11 | 11 | C++ 11 | 7.5e-35 |

Targets without a converged root on any island: (7,3,7), (7,4,7), (9,4,8), (12,5,8).
PEP(12,5,8) exists trivially: add two unused stages to a PEP(10,5,8).

**The files stored for (7,3,7), (7,4,7) and (9,4,8).** 130 of the 296 files have a residual below 1e-8, the threshold given in the task, but none of them is a method [N]:

* All 296 were polished in quad precision without any structure (300 iterations, `tmp/near_misses.py`). None converged; the smallest residual (2-norm) is 4.7e-09. As a control, 30 certified methods of (8,3,7), (8,4,7), (8,2,8), (10,4,8) were perturbed by a relative 1e-4 and
  treated in the same way: the 14 methods with q = 7 returned to 1e-31 or better within 13 iterations, the 16 with q = 8 (double roots, slow convergence) reached values between 1e-12 and 3e-20.
* All have a small c₂ (|c₂| between 7.8e-05 and 0.074 after polishing). In the variables of Theorem 11, 294 of them lead to an exact root of the limit system at c₂ = 0: they approximate methods with one Jacobian–vector product.
* The other two, `long948_9_4_8_c2d1_000029_hit` and `…_000030_hit` (Rust), have the same shape (c₂ = 8.3e-4 and 3.5e-4), but their limit runs creep towards larger coefficients and stop at 2e-8 to 6e-8 without a root. Polishing leaves 4.7e-7 and 9.9e-8, so they are not methods either.

### 9.4 Structural census of all stored roots (residual < 1e-20)

| target | roots | deformed | C2D1-k2 | C2D1-k3 | C2D1-k3g | tied | tie | dd | C2-other | none |
|---|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| (5,2,6) | 14 | 14 |  |  |  |  |  |  |  |  |
| (6,3,6) | 11 |  |  |  |  |  |  |  |  | 11 |
| (6,2,7) | 320 | 320 |  |  |  |  |  |  |  |  |
| (7,2,7) | 393 | 383 |  |  |  |  |  |  |  | 10 |
| (8,3,7) | 1731 |  |  | 2 |  | 1 |  |  |  | 1728 |
| (8,4,7) | 2958 |  | 1994 | 16 | 299 | 9 |  |  |  | 640 |
| (8,5,7) | 420 |  | 295 | 2 | 98 |  | 25 |  |  |  |
| (8,6,7) | 363 |  |  |  |  | 332 |  |  |  | 31 |
| (9,4,7) | 127 |  | 126 |  |  |  |  | 1 |  |  |
| (9,5,7) | 163 |  | 110 |  | 10 | 11 | 1 | 4 | 2 | 25 |
| (9,6,7) | 92 |  | 16 | 4 | 2 | 59 | 4 | 4 | 2 | 1 |
| (8,2,8) | 383 | 383 |  |  |  |  |  |  |  |  |
| (9,2,8) | 420 | 420 |  |  |  |  |  |  |  |  |
| (10,4,8) | 564 |  | 2 | 28 | 533 |  |  |  |  | 1 |
| (10,5,8) | 410 |  |  | 6 | 404 |  |  |  |  |  |
| (11,4,8) | 248 |  | 37 | 75 | 99 |  |  |  |  | 37 |
| (11,5,8) | 127 |  |  | 12 | 115 |  |  |  |  |  |
| (11,6,8) | 60 |  |  |  | 1 |  | 58 |  |  | 1 |
| (11,7,8) | 63 |  | 8 | 1 | 52 |  |  |  |  | 2 |
| (11,8,8) | 78 |  | 2 | 1 | 74 |  |  |  |  | 1 |
| (12,4,8) | 36 |  | 2 | 6 | 16 | 1 |  |  |  | 11 |
| (12,6,8) | 64 |  | 3 |  | 47 | 2 | 7 |  | 1 | 4 |
| (12,7,8) | 60 |  | 5 |  | 5 | 33 | 7 |  |  | 10 |
| (12,8,8) | 11 |  | 4 |  | 3 |  |  |  |  | 4 |

Classes: *deformed* = section 3. *C2D1-k2* = C(2)+D(1), κ=2. *C2D1-k3* = κ=3 with a_{i2} = 0; *C2D1-k3g* = κ=3 in another gauge (Theorem 10). *tied* = C(2), last stage tied (Theorem 9b).
*tie* = C(2), two earlier stages tied. *dd* = C(2), D(1) violated on ≥ q distinct nodes. *C2-other* = C(2), D(1) violated otherwise (several ties). *none* = C(2) fails at a stage ≥ 3 that is not covered by κ=3.
The two (10,4,8) roots labelled C2D1-k2 have b₃ = 0 and |a_{i2}| ~ 1e-9: they are κ=3 roots whose gauge is almost a_{i2} = 0. The two (8,3,7) roots labelled C2D1-k3 have order (4,7).

**Unstructured roots.** 1,728 roots of (8,3,7), 627 of (8,4,7), 25 of (9,5,7), 37 of (11,4,8) and 10 of (12,4,8) in the column *none* violate C(2) at every stage ≥ 2 and D(1) at (almost) every stage. For classical order p ≤ 4 the unstructured
and the C(2)+D(1) solutions are therefore separate families. No unstructured root is stored for (8,5,7), (8,6,7), (10,4,8) or (10,5,8). The other *none* roots are tied to stage 2, have ties on several stages or have κ = 4.

Tied last stages: check of Theorem 9 on up to ten roots per target.

| target | tied roots | checked | deviation from a_s = a_j + D̂/b_s | order of the merged (s−1)-stage method | order after changing b_s (3 values each) |
|---|--:|--:|--:|---|---|
| (8,3,7) | 1 | 1 | 2.3e-30 | (4,5) × 1 | (4,7) × 3 |
| (8,4,7) | 9 | 9 | 6.0e-16 | (1,1) × 7, (4,5) × 2 | (1,1) × 21, (4,7) × 6 |
| (8,6,7) | 332 | 10 | 1.1e-29 | (5,5) × 10 | (6,7) × 30 |
| (9,5,7) | 11 | 10 | 3.6e-28 | (4,4) × 10 | (5,7) × 30 |
| (9,6,7) | 59 | 10 | 9.4e-31 | (5,5) × 10 | (6,7) × 30 |
| (12,4,8) | 1 | 1 | 4.7e-31 | (4,6) × 1 | (4,8) × 3 |
| (12,6,8) | 2 | 2 | 2.3e-30 | (6,6) × 2 | (6,8) × 6 |
| (12,7,8) | 33 | 10 | 1.2e-29 | (6,6) × 10 | (7,8) × 30 |

Seven of the nine tied (8,4,7) roots are stored in double precision only (deviation 6e-16), so their orders cannot be confirmed at the tolerance 1e-20; the "(1,1)" is not a statement about the methods.

### 9.5 Open strata and leads

* **PEP(7,3,7), PEP(7,4,7).** Without C(2): unstructured or relation classes, all expected dimensions negative (7.3). With C(2): stratum (B) of 7.2, or repeated nodes (count 7 against ≥ 13).
* **PEP(9,4,8).** (i) κ=4: 9 unknowns and 15 equations (four visible interior nodes, two of them fixed by quadrature), a deficit of 6, the same as for κ=3. The double-root effect of 8.5 (k = 3 in both cases) and the free c₂ reduce it to 2. (ii) C(2) without D(1), eight distinct visible nodes ("dd"); this type occurs for (9,4,7), (9,5,7), (9,6,7).
  (iii) tied last stage, 13 against ≥ 31. None of the three was searched. Of (i) and (iii), (i) is much less over-determined; (ii) was not counted.
* **PEP(10,6,8), PEP(10,7,8).** Tied last stage on a 9-stage base with D̂ ≠ 0. The analogous construction gives PEP(8,6,7) from 7 stages. κ=4 for s = 10 has 15 unknowns against 15 equations for p = 4, 17 for p = 6; the double-root effect of 8.5 (k = 2) and the free c₂ add 2, which gives 0 for p = 6.
* **One Jacobian–vector product** (3.8). 7 evaluations + 1 product for order (4,8) has expected dimension 1. Four starts from the stored (8,2,8) methods with the smallest c₂ (0.093) did not converge; otherwise it was not searched. If such a product is cheap, these methods need fewer evaluations
  than the explicit ones with p = 4: 5 + 1 instead of 8 for q = 7, 8 + 1 instead of 10 for q = 8.
* **Post-processing.** The gauge (c₂,c₃) of all κ=3 roots and the split b_s of all tied roots are free parameters. They have not yet been used to reduce the error constants of order q+1 and higher.

For p ≥ 3 the known methods save one stage against classical RK (8 instead of 9 for q=7, 10 instead of 11 for q=8). For p = 2 they save three (6 and 8).

---

## 10. Candidate inventory

### 10.1 All 63 methods

Files: `results/raw/algebra/PEP_<s>_<p>_<q>_<strategy>_<hash>.json` with 60-digit A and b. The values below are recomputed from the stored strings by `inventory.py`.
*residual* = largest absolute value over all classical conditions up to p and PEP conditions up to q (80 digits). *I/s, R/s* = imaginary and real stability interval per stage.
*dim* = dimension of the family (section 10.3). *gate* = `referee.oracle.certify_candidate`: "pass" or "alg only". *fitness* = arena composite fitness.

| file (`PEP_….json`) | (s,p,q) | residual | max coeff | I/s | R/s | min b | class | dim | gate | fitness |
|---|---|--:|--:|--:|--:|--:|---|--:|---|--:|
| [`6_2_7_deformed_C2D1_0a1219475c`](../../results/raw/algebra/PEP_6_2_7_deformed_C2D1_0a1219475c.json) | (6,2,7) | 1.6e-62 | 0.575 | 0.000 | 1.176 | 0.053 | deformed C2+D1 | 1 | pass | 3.43 |
| [`6_2_7_deformed_C2D1_528fada942`](../../results/raw/algebra/PEP_6_2_7_deformed_C2D1_528fada942.json) | (6,2,7) | 6.9e-61 | 0.548 | 0.000 | 0.761 | -0.009 | deformed C2+D1 | 1 | pass | 3.33 |
| [`6_2_7_deformed_C2D1_e3dc9e03e7`](../../results/raw/algebra/PEP_6_2_7_deformed_C2D1_e3dc9e03e7.json) | (6,2,7) | 5.2e-61 | 0.434 | 0.000 | 1.130 | 0.044 | deformed C2+D1 | 1 | pass | 3.83 |
| [`6_2_7_deformed_C2D1_family_0bb5f72527`](../../results/raw/algebra/PEP_6_2_7_deformed_C2D1_family_0bb5f72527.json) | (6,2,7) | 1.2e-60 | 1.254 | 0.518 | 0.713 | -0.267 | deformed C2+D1 | 1 | pass | 5.37 |
| [`6_2_7_deformed_C2D1_family_fab7620499`](../../results/raw/algebra/PEP_6_2_7_deformed_C2D1_family_fab7620499.json) | (6,2,7) | 1.3e-60 | 0.878 | 0.469 | 0.820 | 0.029 | deformed C2+D1 | 1 | pass | 5.73 |
| [`7_2_7_deformed_C2D1_family_529b6fe33e`](../../results/raw/algebra/PEP_7_2_7_deformed_C2D1_family_529b6fe33e.json) | (7,2,7) | 7.3e-61 | 0.622 | 0.725 | 0.809 | 0.006 | deformed C2+D1 | 6 | pass | 8.49 |
| [`7_2_7_deformed_C2D1_family_a0fe5f5c25`](../../results/raw/algebra/PEP_7_2_7_deformed_C2D1_family_a0fe5f5c25.json) | (7,2,7) | 4.0e-61 | 0.679 | 0.698 | 0.842 | 0.012 | deformed C2+D1 | 6 | alg only | 8.83 |
| [`7_2_7_deformed_C2D1_family_d6632e901c`](../../results/raw/algebra/PEP_7_2_7_deformed_C2D1_family_d6632e901c.json) | (7,2,7) | 2.5e-62 | 0.395 | 0.385 | 1.046 | 0.018 | deformed C2+D1 | 6 | pass | 9.30 |
| [`7_2_7_deformed_C2D1_family_d7c1ef70c3`](../../results/raw/algebra/PEP_7_2_7_deformed_C2D1_family_d7c1ef70c3.json) | (7,2,7) | 1.0e-60 | 0.455 | 0.583 | 0.937 | 0.014 | deformed C2+D1 | 6 | alg only | 8.46 |
| [`7_2_7_deformed_C2D1_family_e151a91078`](../../results/raw/algebra/PEP_7_2_7_deformed_C2D1_family_e151a91078.json) | (7,2,7) | 6.0e-61 | 0.430 | 0.262 | 0.985 | 0.018 | deformed C2+D1 | 6 | alg only | 9.80 |
| [`8_3_7_plainLM_451f58a3d6`](../../results/raw/algebra/PEP_8_3_7_plainLM_451f58a3d6.json) | (8,3,7) | 4.3e-61 | 0.633 | 0.000 | 0.565 | 0.044 | none | 1 | pass | 4.24 |
| [`8_3_7_plainLM_a4440c84a6`](../../results/raw/algebra/PEP_8_3_7_plainLM_a4440c84a6.json) | (8,3,7) | 2.3e-61 | 0.640 | 0.000 | 0.569 | -7e-05 | none | 1 | pass | 3.84 |
| [`8_3_7_plainLM_f0fae4efc4`](../../results/raw/algebra/PEP_8_3_7_plainLM_f0fae4efc4.json) | (8,3,7) | 4.9e-61 | 0.683 | 0.469 | 0.484 | -0.166 | none | 1 | alg only | 5.37 |
| [`8_3_7_plainLM_fdf2cd2c89`](../../results/raw/algebra/PEP_8_3_7_plainLM_fdf2cd2c89.json) | (8,3,7) | 3.2e-61 | 0.546 | 0.000 | 0.565 | -0.061 | none | 1 | pass | 3.93 |
| [`8_4_7_C2D1_049f16e893`](../../results/raw/algebra/PEP_8_4_7_C2D1_049f16e893.json) | (8,4,7) | 2.9e-60 | 1.232 | 0.000 | 0.443 | -0.685 | C2+D1, kappa=2 (b3!=0) | 3 | pass | 3.45 |
| [`8_4_7_C2D1_6b0f8f03f2`](../../results/raw/algebra/PEP_8_4_7_C2D1_6b0f8f03f2.json) | (8,4,7) | 8.0e-61 | 0.849 | 0.307 | 0.354 | -0.073 | C2+D1, kappa=2 (b3!=0) | 3 | pass | 4.69 |
| [`8_4_7_C2D1_a19f9d5326`](../../results/raw/algebra/PEP_8_4_7_C2D1_a19f9d5326.json) | (8,4,7) | 4.5e-61 | 1.270 | 0.000 | 0.444 | -0.042 | C2+D1, kappa=2 (b3!=0) | 3 | pass | 3.40 |
| [`8_4_7_C2D1_de7bf5bd6b`](../../results/raw/algebra/PEP_8_4_7_C2D1_de7bf5bd6b.json) | (8,4,7) | 9.0e-61 | 0.910 | 0.303 | 0.353 | -0.081 | C2+D1, kappa=2 (b3!=0) | 3 | pass | 4.72 |
| [`8_4_7_C2D1_kernel2_family_2fd3c91f1f`](../../results/raw/algebra/PEP_8_4_7_C2D1_kernel2_family_2fd3c91f1f.json) | (8,4,7) | 1.6e-60 | 1.000 | 0.317 | 0.368 | -1.000 | C2+D1, kappa=2 (b3!=0) | 3 | pass | 4.60 |
| [`8_4_7_C2D1_kernel2_family_53d41d3666`](../../results/raw/algebra/PEP_8_4_7_C2D1_kernel2_family_53d41d3666.json) | (8,4,7) | 1.1e-60 | 1.102 | 0.301 | 0.356 | -0.082 | C2+D1, kappa=2 (b3!=0) | 3 | pass | 4.50 |
| [`8_4_7_C2D1_kernel2_fitness_c4fdcabd94`](../../results/raw/algebra/PEP_8_4_7_C2D1_kernel2_fitness_c4fdcabd94.json) | (8,4,7) | 7.8e-61 | 1.785 | 0.487 | 0.589 | -1.154 | C2+D1, kappa=2 (b3!=0) | 3 | pass | 5.03 |
| [`8_4_7_C2D1_kernel3_family_335930614b`](../../results/raw/algebra/PEP_8_4_7_C2D1_kernel3_family_335930614b.json) | (8,4,7) | 1.1e-60 | 3.737 | 0.507 | 0.509 | 0 | C2+D1, kappa=3 | 3 | alg only | 4.50 |
| [`8_4_7_C2D1_kernel3_posweights_4bc32df9d4`](../../results/raw/algebra/PEP_8_4_7_C2D1_kernel3_posweights_4bc32df9d4.json) | (8,4,7) | 7.8e-61 | 1.516 | 0.000 | 0.540 | 0 | C2+D1, kappa=3 | 3 | pass | 2.98 |
| [`8_4_7_C2D1_kernel3_smallmax_7f0fa66332`](../../results/raw/algebra/PEP_8_4_7_C2D1_kernel3_smallmax_7f0fa66332.json) | (8,4,7) | 6.0e-61 | 0.614 | 0.074 | 0.398 | -0.203 | C2+D1, kappa=3 | 3 | pass | 3.54 |
| [`8_5_7_C2D1_family_2a8f08ae2b`](../../results/raw/algebra/PEP_8_5_7_C2D1_family_2a8f08ae2b.json) | (8,5,7) | 7.6e-61 | 0.980 | 0.295 | 0.347 | -0.048 | C2+D1, kappa=2 (b3!=0) | 2 | alg only | 4.88 |
| [`8_5_7_C2D1_family_5b793aced6`](../../results/raw/algebra/PEP_8_5_7_C2D1_family_5b793aced6.json) | (8,5,7) | 8.4e-61 | 1.004 | 0.282 | 0.367 | -0.029 | C2+D1, kappa=2 (b3!=0) | 2 | pass | 5.02 |
| [`8_5_7_C2D1_family_da3203112c`](../../results/raw/algebra/PEP_8_5_7_C2D1_family_da3203112c.json) | (8,5,7) | 1.1e-60 | 1.000 | 0.279 | 0.371 | -0.026 | C2+D1, kappa=2 (b3!=0) | 2 | alg only | 5.05 |
| [`8_5_7_C2D1_kernel2_family_2c2a97758e`](../../results/raw/algebra/PEP_8_5_7_C2D1_kernel2_family_2c2a97758e.json) | (8,5,7) | 1.2e-60 | 1.025 | 0.327 | 0.343 | -0.003 | C2+D1, kappa=2 (b3!=0) | 2 | pass | 4.78 |
| [`8_5_7_C2D1_kernel2_family_8d0a6d3a5b`](../../results/raw/algebra/PEP_8_5_7_C2D1_kernel2_family_8d0a6d3a5b.json) | (8,5,7) | 8.3e-61 | 1.542 | 0.399 | 0.541 | -0.037 | C2+D1, kappa=2 (b3!=0) | 2 | pass | 4.38 |
| [`8_5_7_C2D1_kernel2_family_afddbb2d8c`](../../results/raw/algebra/PEP_8_5_7_C2D1_kernel2_family_afddbb2d8c.json) | (8,5,7) | 2.7e-60 | 1.283 | 0.327 | 0.343 | -0.006 | C2+D1, kappa=2 (b3!=0) | 2 | pass | 4.51 |
| [`8_5_7_C2D1_kernel2_family_dcb5d83b6b`](../../results/raw/algebra/PEP_8_5_7_C2D1_kernel2_family_dcb5d83b6b.json) | (8,5,7) | 1.5e-59 | 3.264 | 0.330 | 0.396 | -1.953 | C2+D1, kappa=2 (b3!=0) | 2 | alg only | 3.58 |
| [`8_5_7_C2D1_kernel2_fitness_ea1204e973`](../../results/raw/algebra/PEP_8_5_7_C2D1_kernel2_fitness_ea1204e973.json) | (8,5,7) | 2.8e-61 | 0.990 | 0.280 | 0.369 | -0.027 | C2+D1, kappa=2 (b3!=0) | 2 | pass | 5.04 |
| [`8_5_7_C2D1_kernel2_smallmax_0222f63798`](../../results/raw/algebra/PEP_8_5_7_C2D1_kernel2_smallmax_0222f63798.json) | (8,5,7) | 1.9e-61 | 0.869 | 0.000 | 0.461 | -0.012 | C2+D1, kappa=2 (b3!=0) | 2 | pass | 4.02 |
| [`8_5_7_C2D1_kernel2_stability_32c9087079`](../../results/raw/algebra/PEP_8_5_7_C2D1_kernel2_stability_32c9087079.json) | (8,5,7) | 6.9e-61 | 2.349 | 0.329 | 0.348 | -0.009 | C2+D1, kappa=2 (b3!=0) | 2 | pass | 3.94 |
| [`8_5_7_C2D1_kernel3_family_451750f50a`](../../results/raw/algebra/PEP_8_5_7_C2D1_kernel3_family_451750f50a.json) | (8,5,7) | 1.8e-60 | 1.618 | 0.290 | 0.345 | -0.093 | C2+D1, kappa=3 | 2 | pass | 4.39 |
| [`8_5_7_C2D1_kernel3_family_b7be8e7810`](../../results/raw/algebra/PEP_8_5_7_C2D1_kernel3_family_b7be8e7810.json) | (8,5,7) | 2.7e-59 | 2.062 | 0.113 | 0.406 | -1.880 | C2+D1, kappa=3 | 2 | alg only | 3.96 |
| [`9_6_7_C2D1_family_8a099d27d9`](../../results/raw/algebra/PEP_9_6_7_C2D1_family_8a099d27d9.json) | (9,6,7) | 6.6e-61 | 1.002 | 0.351 | 0.439 | -0.116 | C2+D1, kappa=2 (b3!=0) | 8 | pass | 6.39 |
| [`9_6_7_C2D1_family_f4dd3c7f27`](../../results/raw/algebra/PEP_9_6_7_C2D1_family_f4dd3c7f27.json) | (9,6,7) | 3.4e-61 | 0.997 | 0.400 | 0.478 | -0.321 | C2+D1, kappa=2 (b3!=0) | 8 | pass | 6.72 |
| [`9_6_7_C2D1_kernel3_fitness_e6041d8bd4`](../../results/raw/algebra/PEP_9_6_7_C2D1_kernel3_fitness_e6041d8bd4.json) | (9,6,7) | 1.8e-60 | 0.933 | 0.330 | 0.371 | -0.068 | C2+D1, kappa=3 | 7 | pass | 5.46 |
| [`9_6_7_C2D1_kernel3_posweights_15633f7ff4`](../../results/raw/algebra/PEP_9_6_7_C2D1_kernel3_posweights_15633f7ff4.json) | (9,6,7) | 3.0e-61 | 1.137 | 0.223 | 0.498 | 0 | C2+D1, kappa=3 | 7 | pass | 5.21 |
| [`9_6_7_C2D1_kernel3_smallmax_166627eb80`](../../results/raw/algebra/PEP_9_6_7_C2D1_kernel3_smallmax_166627eb80.json) | (9,6,7) | 2.7e-61 | 0.606 | 0.159 | 0.304 | -0.344 | C2+D1, kappa=3 | 7 | pass | 4.31 |
| [`9_6_7_C2D1_kernel3_stability_579e9ea31e`](../../results/raw/algebra/PEP_9_6_7_C2D1_kernel3_stability_579e9ea31e.json) | (9,6,7) | 4.7e-60 | 1.142 | 0.384 | 0.343 | -0.550 | C2+D1, kappa=3 | 7 | pass | 4.78 |
| [`9_6_7_C2D1_kernel3_stability_minmaxgauge_fcad785ecd`](../../results/raw/algebra/PEP_9_6_7_C2D1_kernel3_stability_minmaxgauge_fcad785ecd.json) | (9,6,7) | 1.8e-60 | 0.734 | 0.384 | 0.343 | -0.550 | C2+D1, kappa=3 (gauge c3) | 7 | alg only | 4.92 |
| [`8_2_8_deformed_C2D1_reg_1a6c306b8b`](../../results/raw/algebra/PEP_8_2_8_deformed_C2D1_reg_1a6c306b8b.json) | (8,2,8) | 3.5e-61 | 1.284 | 0.081 | 0.361 | 0.028 | deformed C2+D1 | 2 | pass | 0.59 |
| [`8_2_8_deformed_C2D1_reg_3cfe47a4c8`](../../results/raw/algebra/PEP_8_2_8_deformed_C2D1_reg_3cfe47a4c8.json) | (8,2,8) | 5.0e-61 | 1.430 | 0.000 | 0.468 | -0.067 | deformed C2+D1 | 2 | alg only | 0.26 |
| [`8_2_8_deformed_C2D1_reg_6918aa56a4`](../../results/raw/algebra/PEP_8_2_8_deformed_C2D1_reg_6918aa56a4.json) | (8,2,8) | 5.4e-61 | 0.793 | 0.000 | 0.322 | 0.043 | deformed C2+D1 | 2 | pass | 0.50 |
| [`8_2_8_deformed_C2D1_reg_8fe95e9111`](../../results/raw/algebra/PEP_8_2_8_deformed_C2D1_reg_8fe95e9111.json) | (8,2,8) | 7.1e-61 | 4.551 | 0.302 | 0.396 | -0.085 | deformed C2+D1 | 2 | alg only | 0.07 |
| [`8_2_8_deformed_C2D1_reg_ae37265033`](../../results/raw/algebra/PEP_8_2_8_deformed_C2D1_reg_ae37265033.json) | (8,2,8) | 5.0e-61 | 1.327 | 0.184 | 0.356 | 0.029 | deformed C2+D1 | 2 | alg only | 0.97 |
| [`8_2_8_deformed_C2D1_reg_d36717b7ae`](../../results/raw/algebra/PEP_8_2_8_deformed_C2D1_reg_d36717b7ae.json) | (8,2,8) | 1.1e-60 | 1.720 | 0.222 | 0.352 | 0.033 | deformed C2+D1 | 2 | alg only | 0.85 |
| [`8_2_8_deformed_C2D1_reg_e051c356ff`](../../results/raw/algebra/PEP_8_2_8_deformed_C2D1_reg_e051c356ff.json) | (8,2,8) | 4.1e-61 | 1.851 | 0.000 | 0.313 | 0.042 | deformed C2+D1 | 2 | pass | -0.17 |
| [`10_4_8_C2D1_kernel3_fitness_837f2a0e87`](../../results/raw/algebra/PEP_10_4_8_C2D1_kernel3_fitness_837f2a0e87.json) | (10,4,8) | 6.1e-60 | 2.394 | 0.374 | 0.399 | -0.106 | C2+D1, kappa=3 | 3 | alg only | 2.17 |
| [`10_4_8_C2D1_kernel3_general_own_9f25aea68b`](../../results/raw/algebra/PEP_10_4_8_C2D1_kernel3_general_own_9f25aea68b.json) | (10,4,8) | 4.2e-61 | 2.242 | 0.274 | 0.260 | -0.097 | C2+D1, kappa=3 | 3 | pass | 1.06 |
| [`10_4_8_C2D1_kernel3_posweights_2da80cbb67`](../../results/raw/algebra/PEP_10_4_8_C2D1_kernel3_posweights_2da80cbb67.json) | (10,4,8) | 3.0e-61 | 2.705 | 0.000 | 0.563 | 0 | C2+D1, kappa=3 | 3 | alg only | 0.57 |
| [`10_4_8_C2D1_kernel3_reduced_own_a7c3d92b0b`](../../results/raw/algebra/PEP_10_4_8_C2D1_kernel3_reduced_own_a7c3d92b0b.json) | (10,4,8) | 3.0e-61 | 0.999 | 0.298 | 0.376 | -0.302 | C2+D1, kappa=3 | 3 | alg only | 2.40 |
| [`10_4_8_C2D1_kernel3_reduced_own_bccd5e3500`](../../results/raw/algebra/PEP_10_4_8_C2D1_kernel3_reduced_own_bccd5e3500.json) | (10,4,8) | 5.5e-61 | 0.999 | 0.298 | 0.376 | -0.302 | C2+D1, kappa=3 | 3 | pass | 2.40 |
| [`10_4_8_C2D1_kernel3_smallmax_8a39a5f3b3`](../../results/raw/algebra/PEP_10_4_8_C2D1_kernel3_smallmax_8a39a5f3b3.json) | (10,4,8) | 1.4e-60 | 1.254 | 0.000 | 0.309 | -1.254 | C2+D1, kappa=3 | 3 | alg only | 0.60 |
| [`10_4_8_C2D1_kernel3_walk_from_rust_3d45d85805`](../../results/raw/algebra/PEP_10_4_8_C2D1_kernel3_walk_from_rust_3d45d85805.json) | (10,4,8) | 2.0e-61 | 1.221 | 0.295 | 0.380 | -0.022 | C2+D1, kappa=3 | 3 | pass | 2.36 |
| [`10_4_8_C2D1_kernel3_walk_from_rust_500ee270e5`](../../results/raw/algebra/PEP_10_4_8_C2D1_kernel3_walk_from_rust_500ee270e5.json) | (10,4,8) | 6.1e-61 | 1.751 | 0.245 | 0.258 | -0.064 | C2+D1, kappa=3 | 3 | pass | 1.68 |
| [`10_4_8_C2D1_kernel3_walk_from_rust_59feddb6ec`](../../results/raw/algebra/PEP_10_4_8_C2D1_kernel3_walk_from_rust_59feddb6ec.json) | (10,4,8) | 4.6e-61 | 1.257 | 0.300 | 0.372 | -0.024 | C2+D1, kappa=3 | 3 | alg only | 2.33 |
| [`10_5_8_C2D1_kernel3_walk_from_rust_7e5b31ea81`](../../results/raw/algebra/PEP_10_5_8_C2D1_kernel3_walk_from_rust_7e5b31ea81.json) | (10,5,8) | 1.6e-60 | 1.141 | 0.000 | 0.367 | 0 | C2+D1, kappa=3 | 2 | pass | 1.81 |
| [`10_5_8_C2D1_kernel3_walk_from_rust_bc0028c0e3`](../../results/raw/algebra/PEP_10_5_8_C2D1_kernel3_walk_from_rust_bc0028c0e3.json) | (10,5,8) | 2.1e-60 | 1.101 | 0.000 | 0.368 | 0 | C2+D1, kappa=3 | 2 | pass | 1.86 |
| [`11_7_8_tied_nodes_eb8f9ca028`](../../results/raw/algebra/PEP_11_7_8_tied_nodes_eb8f9ca028.json) | (11,7,8) | 1.6e-60 | 1.410 | 0.249 | 0.272 | 0 | C2+D1, kappa=3 | 8 | pass | 2.29 |
| [`11_8_8_tied_nodes_ecb3342dd3`](../../results/raw/algebra/PEP_11_8_8_tied_nodes_ecb3342dd3.json) | (11,8,8) | 3.2e-60 | 1.479 | 0.000 | 0.297 | -0.418 | C2+D1, kappa=3 | 8 | alg only | -0.42 |

Best arena fitness per target: (6,2,7) `fab7620499` 5.73; (7,2,7) `e151a91078` 9.80 (alg only); (8,3,7) `f0fae4efc4` 5.37 (alg only); (8,4,7) `c4fdcabd94` 5.03; (8,5,7) `da3203112c` 5.05 (alg only); (9,6,7) `f4dd3c7f27` 6.72; (8,2,8) `ae37265033` 0.97 (alg only); (10,4,8) `a7c3d92b0b` 2.40 (alg only); (10,5,8) `bc0028c0e3` 1.86; (11,7,8) `eb8f9ca028` 2.29; (11,8,8) `ecb3342dd3` -0.42 (alg only).

### 10.2 The 20 methods marked "alg only"

They satisfy every algebraic condition to 2.7e-59, but the empirical test measures slopes at moderate step sizes, where higher-order terms or cancellation still matter. All of them were re-measured on finer grids
(one step down to h = 1/4096, global error with 32 to 1024 steps, 60-digit arithmetic, `fine_slopes.py`). For 19 of the 20 methods the one-step slope reaches q+1 within 0.06 in all three problems. The global slope is within 0.2 of q
in most cases; for a few method/problem pairs it is still 8.5 to 9.2 instead of 8, because the leading coefficient of the global error is small or changes sign (Appendix C).

**`7_2_7_deformed_C2D1_family_e151a91078`** needs much smaller steps. The order-8 equations of section 4.1 are violated by only 7.7e-10 (1.6e-8 to 6.2e-6 for the other four (7,2,7) methods), so for h above about 1e-3 the h⁹ term dominates and the
slope is close to 9. With h down to 2⁻²⁶ and 120 digits all three one-step slopes converge to 8.000 (`small_h_slopes.py`). The PEP order is therefore exactly 7, as claimed, but in practice the method behaves like one of order 8. This also explains why it has the
highest fitness: it lies within 0.0043 (max norm) of the best stationary point of the PEP(7,2,8) residual (6.6e-11, section 9.2), which is not a root (`tmp/dist728.py`).

### 10.3 How the family dimensions were determined [N]

* *Regularised system.* `true_dim.py` computes the null space of the system with the extra unknowns y (5.1) at the stored root (60-digit Jacobian, double-precision SVD, gaps of at least 9e5) and projects it to (A,b). For 20 methods this was
  repeated with 75-digit pivoting (gap above 1e35, `true_dim_mp.py`), with the same result.
* *Upper bound.* The nullity of the structured system without y (75 digits, `tmp/plain_dim.py`) equals the listed dimension for every q = 7 and both s = 11 methods (for the regauged `fcad785ecd` it is 8 = 7 + 1, because there c₃ is free as well). The same holds for
  the 21 foreign roots whose dimension is quoted in this report (`tmp/plain_dim_foreign.py`). For (8,2,8), (10,4,8) and (10,5,8) it is larger by k = 1, 2, 2, as explained in 8.5.
* *Existence.* For the 24 methods of (8,3,7), (8,2,8), (10,p,8) and (11,p,8), five random displacements in the null space were continued to new roots with 70 digits. All five converged for every method (`tmp/integrable.py`; displacements of 1e-3 and 1e-4, and for the badly scaled
  `2da80cbb67` 1e-4 to 1e-8). For the other 39 methods the upper bound equals the count of the chart (3.4, 8.5), so near the stored root the solution set is a smooth manifold of the listed dimension.
* *Two special points.* At `3cfe47a4c8` and `9f25aea68b` the vectors φ(τ), |τ| ≤ 5, span only 7 and 9 dimensions instead of 8 and 10, and y is not unique. There the regularised system sees only the subfamily with this property (dimension 1 and 2).
  Roots also exist at random displacements in the full tangent cones of dimension 2 and 3 (residuals below 1e-46, `tmp/special_points.py`), and those roots have the usual span. Both methods are special points of the same kind of family as the others.

### 10.4 Credits

* `walk_from_rust`: the starting roots came from the Rust island (`rust_pep/final104_*`, `final105_*`); the family was then followed here. **Both (10,5,8) methods depend on Rust roots;** own starts did not find that target.
* `reduced_own`, `general_own`: own random starts. All (6,2,7), (7,2,7), (8,2,8), (8,p,7), (9,6,7), (11,7,8), (11,8,8) files come from own random starts (section 9.1) and from walks along the families found that way.
* PEP(8,6,7), (9,2,8), (12,p,8): roots of other islands, only analysed here. PEP(11,4..6,8): own hits exist in `logs/` (section 9.1) but were not polished to 60 digits and are not stored in the candidate folder.

---

## 11. Files and commands

All in `solvers/algebra/`. Nothing outside this folder and `results/raw/algebra/` was written; the referee was only read.

| file | purpose |
|---|---|
| `free_trees.py`, `export_tables.py` → `tables.txt` | Theorem 1, exact equivalence with the referee, tree tables for C++ |
| `explicit.py` | equations of 4.1, closed forms of 3.5, explicit maps |
| `defect_forms.py` | exact check of Theorem 6 |
| `relation_theory.py`, `class_dim.py`, `expected_dim.py` | Theorem 3 (numerical check), expected dimensions |
| `nogo_s7.py`, `nogo_s7_radau.py` | Theorem 8 |
| `kernel_gauge.py`, `gauge_check.py` | Theorem 10: tests, min-max gauge |
| `census.py` | structural census, Theorem 9 checks |
| `structures.hpp`, `collapse.cpp` | structure tokens and collapse counts (section 2) |
| `minimal.cpp` | charts 8.2–8.4; `reduced.cpp`: chart 3.4 and tree-based C(2)+D(1) charts; `tied.cpp`: ties inside D(2) |
| `hunt.cpp`, `explore.cpp`, `polish.cpp`, `pep_engine.hpp` | full-space LM with structure tokens, annealing on families, quad polishing |
| `bank.py`, `bank_reg.py`, `bank_best.py`, `harvest.py` | 80-digit polishing, certification and storage |
| `true_dim.py`, `true_dim_mp.py` | family dimensions (10.3) |
| `inventory.py`, `fine_slopes.py`, `small_h_slopes.py` | inventory, slopes on fine grids and at very small steps |
| `check_formulas.py` | independent test of the printed formulas (sections 3–8) against all stored methods |
| `make_report.py`, `report_template.md` | this report |
| `tmp/` | small read-only analyses: `plain_dim.py`, `plain_dim_foreign.py`, `integrable.py`, `second_order.py`, `special_points.py` (8.5, 10.3), `none867.py` (5.6), `dist728.py` (10.2), `normal_form.py`, `exceptions_nf.py` (5.4), `more_checks.py` (5.3), `theta_types.py` (6.1), `unstructured.py`, `dims_by_m4.py`, `dims_foreign.py` (7.3), `published_members.py`, `exceptions727.py` (3.7), `jvp_limit.py`, `jvp_checks.py`, `jvp_integrate.py`, `jvp_branch.py`, `jvp_second.py` (3.8), `near_misses.py`, `jvp_chart9.py`, `jvp_two.py`, `jvp_merge.py` (9.3), `survey_final.py` (9.3), `small_checks.py`, `rational526.py` (3.5) |
| `logs/` | all outputs quoted here; `class_scan.py`, `dimension_calc.py` are obsolete |

```powershell
Set-Location D:\pep-rk-arena\solvers\algebra
$env:PATH = "C:\Strawberry\c\bin;" + $env:PATH          # g++; collapse and polish also need -lquadmath
g++ -O3 -march=native -std=gnu++17 -fopenmp "-Wa,-muse-unaligned-vector-move" -o minimal.exe minimal.cpp
.\minimal.exe --kap 3 --s 8  --q 7 --p 4 --tmax 5  --out logs\new_847.jsonl
.\minimal.exe --kap 3 --s 10 --q 8 --p 4 --theta 2 --bmax 2 --tmax 60 --out logs\new_1048.jsonl
.\reduced.exe --mode def --s 6 --p 2 --q 7 --tmax 10 --out logs\new_627.jsonl
.\collapse.exe --s 8 --p 3 --q 7 --structs "none,c2,d1,c2+d1,c2+b2+d1"

$env:PYTHONPATH = 'D:\pep-rk-arena'; $env:PYTHONDONTWRITEBYTECODE = '1'
$py = 'D:\pep-rk-arena\.venv\Scripts\python.exe'
& $py inventory.py        # re-certify all stored methods
& $py kernel_gauge.py     # Theorem 10 checks and min-max gauge
& $py census.py           # structural census
& $py check_formulas.py   # test of the printed formulas
& $py make_report.py      # rebuild this file
```

---

## Appendix A. Complete collapse tables

Columns as defined in 2.1. "gaps" are the two smallest spectral gaps of the rank decisions (structure and Jacobian; linear span).

**PEP(5,2,6)**: 15 unknowns, 20 equations beyond b·1 = 1

| structure | token | codim | dim | zero | lin | jac | net | dim − lin | gaps |
|---|---|--:|--:|--:|--:|--:|--:|--:|--:|
| no assumption | `none` | 0 | 14 | 0 | 20 | 13 | 0 | −6 | 1e40, 1e40 |
| deformed C(2) ‡ | `def2` | 3 | 11 | 0 | 16 | 10 | +1 | −5 | 1e40, 2e28 |
| deformed D(1) ‡ | `dd1` | 5 | 9 | 1 | 16 | 8 | −1 | −7 | 2e31, 8e26 |
| deformed pair ‡ | `def2+dd1` | 8 | 6 | 2 | 5 | 5 | +7 | +1 | 1e28, 8e26 |

**PEP(6,2,7)**: 21 unknowns, 39 equations beyond b·1 = 1

| structure | token | codim | dim | zero | lin | jac | net | dim − lin | gaps |
|---|---|--:|--:|--:|--:|--:|--:|--:|--:|
| no assumption | `none` | 0 | 20 | 0 | 39 | 19 | 0 | −19 | 1e40, 1e40 |
| deformed C(2) ‡ | `def2` | 4 | 16 | 0 | 29 | 15 | +6 | −13 | 1e40, 2e27 |
| deformed D(1) ‡ | `dd1` | 6 | 14 | 1 | 35 | 13 | −2 | −21 | 2e29, 4e26 |
| deformed pair ‡ | `def2+dd1` | 10 | 10 | 2 | 9 | 9 | +20 | +1 | 3e25, 2e26 |

**PEP(7,2,7)**: 28 unknowns, 39 equations beyond b·1 = 1

| structure | token | codim | dim | zero | lin | jac | net | dim − lin | gaps |
|---|---|--:|--:|--:|--:|--:|--:|--:|--:|
| no assumption | `none` | 0 | 27 | 0 | 39 | 26 | 0 | −12 | 1e40, 1e40 |
| deformed C(2) ‡ | `def2` | 5 | 22 | 0 | 29 | 21 | +5 | −7 | 1e40, 5e27 |
| deformed D(1) ‡ | `dd1` | 7 | 20 | 1 | 35 | 19 | −3 | −15 | 2e24, 6e25 |
| deformed pair ‡ | `def2+dd1` | 12 | 15 | 2 | 9 | 9 | +18 | +6 | 2e25, 2e26 |

**PEP(8,2,7)**: 36 unknowns, 39 equations beyond b·1 = 1

| structure | token | codim | dim | zero | lin | jac | net | dim − lin | gaps |
|---|---|--:|--:|--:|--:|--:|--:|--:|--:|
| no assumption | `none` | 0 | 35 | 0 | 39 | 34 | 0 | −4 | 1e40, 1e40 |
| deformed C(2) ‡ | `def2` | 6 | 29 | 0 | 29 | 26 | +4 | 0 | 9e23, 6e26 |
| deformed D(1) ‡ | `dd1` | 8 | 27 | 1 | 35 | 26 | −4 | −8 | 1e28, 1e26 |
| deformed pair ‡ | `def2+dd1` | 14 | 21 | 2 | 9 | 9 | +16 | +12 | 5e27, 4e26 |

**PEP(7,3,7)**: 28 unknowns, 40 equations beyond b·1 = 1

| structure | token | codim | dim | zero | lin | jac | net | dim − lin | gaps |
|---|---|--:|--:|--:|--:|--:|--:|--:|--:|
| no assumption | `none` | 0 | 27 | 0 | 40 | 26 | 0 | −13 | 1e40, 1e40 |
| b₂ = 0 | `b2` | 1 | 26 | 0 | 40 | 25 | −1 | −14 | 1e40, 1e40 |
| C(2) | `c2` | 5 | 22 | 0 | 37 | 21 | −2 | −15 | 1e40, 9e27 |
| C(2), b₂ = 0 | `c2+b2` | 6 | 21 | 0 | 36 | 20 | −2 | −15 | 1e40, 9e25 |
| C(2)+C(3) | `c2+c3w+b2+b3` | 11 | 16 | 0 | 35 | 15 | −6 | −19 | 1e40, 1e26 |
| C(3) relation, b₂ = b₃ = 0 | `c3w+b2+b3` | 6 | 21 | 0 | 40 | 20 | −6 | −19 | 1e40, 1e40 |
| C(3) relation + D(1) | `c3w+b2+b3+d1` | 13 | 14 | 1 | 34 | 13 | −7 | −20 | 1e40, 1e26 |
| C(3) relation + D(2) | `c3w+b2+b3+d2` | 13 | 14 | 2 | 33 | 13 | −6 | −19 | 7e30, 3e25 |
| D(1) | `d1` | 7 | 20 | 1 | 35 | 19 | −2 | −15 | 1e30, 6e25 |
| D(2) | `d2` | 7 | 20 | 1 | 38 | 19 | −5 | −18 | 4e24, 2e26 |
| C(2)+D(1) | `c2+d1` | 12 | 15 | 1 | 19 | 14 | +9 | −4 | 5e29, 2e25 |
| C(2)+D(1), b₂ = 0 | `c2+b2+d1` | 13 | 14 | 3 | 17 | 13 | +10 | −3 | 5e29, 9e25 |
| C(2)+D(1), κ = 3 | `c2+b2+b3+ai2+d1` | 17 | 10 | 5 | 13 | 9 | +10 | −3 | 1e29, 3e26 |
| C(2)+C(3)+D(1) | `c2+c3w+b2+b3+d1` | 18 | 9 | 6 | 16 | 8 | +6 | −7 | 2e32, 3e25 |
| C(2)+D(2) | `c2+d2` | 12 | 15 | 1 | 33 | 14 | −5 | −18 | 9e27, 7e24 |
| C(2)+D(2), b₂ = 0 | `c2+b2+d2` | 13 | 14 | 2 | 32 | 13 | −5 | −18 | 1e28, 2e25 |
| C(2)+C(3)+D(2) | `c2+c3w+b2+b3+d2` | 18 | 9 | 3 | 27 | 8 | −5 | −18 | 3e28, 1e22 |
| symmetric nodes and weights | `sym` | 7 | 20 | 1 | 37 | 19 | −4 | −17 | 1e40, 6e26 |
| symmetric + C(2) | `sym+c2` | 12 | 15 | 1 | 32 | 14 | −4 | −17 | 1e40, 2e26 |
| symmetric + D(1) | `sym+d1` | 12 | 15 | 1 | 33 | 14 | −5 | −18 | 2e31, 2e26 |
| symmetric + C(2)+D(1) | `sym+c2+d1` | 17 | 10 | 1 | 17 | 9 | +6 | −7 | 6e30, 8e24 |
| deformed C(2) ‡ | `def2` | 5 | 22 | 0 | 30 | 21 | +5 | −8 | 1e40, 5e27 |
| deformed D(1) ‡ | `dd1` | 7 | 20 | 1 | 36 | 19 | −3 | −16 | 2e32, 4e25 |
| deformed pair ‡ | `def2+dd1` | 12 | 15 | 2 | 10 | 9 | +18 | +5 | 2e25, 3e26 |

**PEP(7,4,7)**: 28 unknowns, 41 equations beyond b·1 = 1

| structure | token | codim | dim | zero | lin | jac | net | dim − lin | gaps |
|---|---|--:|--:|--:|--:|--:|--:|--:|--:|
| no assumption | `none` | 0 | 27 | 0 | 41 | 26 | 0 | −14 | 1e40, 1e40 |
| b₂ = 0 | `b2` | 1 | 26 | 0 | 41 | 25 | −1 | −15 | 1e40, 1e40 |
| C(2) | `c2` | 5 | 22 | 0 | 37 | 21 | −1 | −15 | 1e40, 4e27 |
| C(2), b₂ = 0 | `c2+b2` | 6 | 21 | 0 | 36 | 20 | −1 | −15 | 1e40, 9e25 |
| C(2)+C(3) | `c2+c3w+b2+b3` | 11 | 16 | 0 | 35 | 15 | −5 | −19 | 1e40, 4e25 |
| C(3) relation, b₂ = b₃ = 0 | `c3w+b2+b3` | 6 | 21 | 0 | 40 | 20 | −5 | −19 | 1e40, 2e26 |
| C(3) relation + D(1) | `c3w+b2+b3+d1` | 13 | 14 | 1 | 34 | 13 | −6 | −20 | 3e30, 8e25 |
| C(3) relation + D(2) | `c3w+b2+b3+d2` | 13 | 14 | 2 | 33 | 13 | −5 | −19 | 9e30, 3e25 |
| D(1) | `d1` | 7 | 20 | 1 | 35 | 19 | −1 | −15 | 1e28, 3e25 |
| D(2) | `d2` | 7 | 20 | 1 | 38 | 19 | −4 | −18 | 4e24, 2e26 |
| C(2)+D(1) | `c2+d1` | 12 | 15 | 1 | 19 | 14 | +10 | −4 | 9e29, 2e25 |
| C(2)+D(1), b₂ = 0 | `c2+b2+d1` | 13 | 14 | 3 | 17 | 13 | +11 | −3 | 4e26, 6e25 |
| C(2)+D(1), κ = 3 | `c2+b2+b3+ai2+d1` | 17 | 10 | 5 | 13 | 9 | +11 | −3 | 2e26, 2e26 |
| C(2)+C(3)+D(1) | `c2+c3w+b2+b3+d1` | 18 | 9 | 7 | 16 | 8 | +7 | −7 | 2e32, 3e25 |
| C(2)+D(2) | `c2+d2` | 12 | 15 | 1 | 33 | 14 | −4 | −18 | 9e27, 5e24 |
| C(2)+D(2), b₂ = 0 | `c2+b2+d2` | 13 | 14 | 2 | 32 | 13 | −4 | −18 | 1e28, 2e25 |
| C(2)+C(3)+D(2) | `c2+c3w+b2+b3+d2` | 18 | 9 | 3 | 27 | 8 | −4 | −18 | 4e28, 9e21 |
| symmetric nodes and weights | `sym` | 7 | 20 | 1 | 38 | 19 | −4 | −18 | 1e40, 8e26 |
| symmetric + C(2) | `sym+c2` | 12 | 15 | 1 | 32 | 14 | −3 | −17 | 1e40, 2e26 |
| symmetric + D(1) | `sym+d1` | 12 | 15 | 1 | 33 | 14 | −4 | −18 | 2e31, 1e26 |
| symmetric + C(2)+D(1) | `sym+c2+d1` | 17 | 10 | 1 | 17 | 9 | +7 | −7 | 6e30, 4e24 |
| deformed C(2) ‡ | `def2` | 5 | 22 | 0 | 30 | 21 | +6 | −8 | 1e40, 3e27 |
| deformed D(1) ‡ | `dd1` | 7 | 20 | 1 | 36 | 19 | −2 | −16 | 2e24, 5e25 |
| deformed pair ‡ | `def2+dd1` | 12 | 15 | 2 | 10 | 9 | +19 | +5 | 2e25, 3e26 |

**PEP(8,3,7)**: 36 unknowns, 40 equations beyond b·1 = 1

| structure | token | codim | dim | zero | lin | jac | net | dim − lin | gaps |
|---|---|--:|--:|--:|--:|--:|--:|--:|--:|
| no assumption | `none` | 0 | 35 | 0 | 40 | 34 | 0 | −5 | 1e40, 1e40 |
| b₂ = 0 | `b2` | 1 | 34 | 0 | 40 | 33 | −1 | −6 | 1e40, 1e40 |
| C(2) | `c2` | 6 | 29 | 0 | 37 | 28 | −3 | −8 | 1e40, 3e28 |
| C(2), b₂ = 0 | `c2+b2` | 7 | 28 | 0 | 36 | 27 | −3 | −8 | 1e40, 5e26 |
| C(2)+C(3) | `c2+c3w+b2+b3` | 13 | 22 | 0 | 35 | 21 | −8 | −13 | 1e40, 7e25 |
| C(3) relation, b₂ = b₃ = 0 | `c3w+b2+b3` | 7 | 28 | 0 | 40 | 27 | −7 | −12 | 1e40, 1e40 |
| C(3) relation + D(1) | `c3w+b2+b3+d1` | 15 | 20 | 1 | 34 | 19 | −9 | −14 | 4e26, 4e25 |
| C(3) relation + D(2) | `c3w+b2+b3+d2` | 15 | 20 | 2 | 33 | 19 | −8 | −13 | 4e30, 2e25 |
| D(1) | `d1` | 8 | 27 | 1 | 35 | 26 | −3 | −8 | 2e26, 3e25 |
| D(2) | `d2` | 8 | 27 | 1 | 38 | 26 | −6 | −11 | 6e22, 2e26 |
| C(2)+D(1) | `c2+d1` | 14 | 21 | 1 | 19 | 18 | +7 | +2 | 8e25, 1e25 |
| C(2)+D(1), b₂ = 0 | `c2+b2+d1` | 15 | 20 | 3 | 17 | 17 | +8 | +3 | 3e24, 1e26 |
| C(2)+D(1), κ = 3 | `c2+b2+b3+ai2+d1` | 20 | 15 | 5 | 13 | 13 | +7 | +2 | 4e26, 2e26 |
| C(2)+C(3)+D(1) | `c2+c3w+b2+b3+d1` | 21 | 14 | 6 | 16 | 13 | +3 | −2 | 1e40, 2e26 |
| C(2)+D(2) | `c2+d2` | 14 | 21 | 1 | 33 | 20 | −7 | −12 | 2e29, 1e25 |
| C(2)+D(2), b₂ = 0 | `c2+b2+d2` | 15 | 20 | 2 | 32 | 19 | −7 | −12 | 2e27, 1e26 |
| C(2)+C(3)+D(2) | `c2+c3w+b2+b3+d2` | 21 | 14 | 3 | 27 | 13 | −8 | −13 | 1e40, 1e24 |
| D(1)+D(2) | `d1+d2` | – | – | – | – | – | – | – | 0 admissible points in 1276 tries |
| C(2)+D(1)+D(2) | `c2+b2+d1+d2` | – | – | – | – | – | – | – | 0 admissible points in 613 tries |
| C(2)+C(3)+D(1)+D(2) | `c2+c3w+b2+b3+d1+d2` | – | – | – | – | – | – | – | 0 admissible points in 428 tries |
| symmetric nodes and weights | `sym` | 8 | 27 | 1 | 37 | 26 | −5 | −10 | 1e40, 6e28 |
| symmetric + C(2) | `sym+c2` | 14 | 21 | 1 | 32 | 20 | −6 | −11 | 1e40, 7e26 |
| symmetric + D(1) | `sym+d1` | 14 | 21 | 1 | 33 | 20 | −7 | −12 | 6e31, 2e26 |
| symmetric + C(2)+D(1) | `sym+c2+d1` | 20 | 15 | 1 | 17 | 14 | +3 | −2 | 3e31, 9e24 |
| deformed C(2) ‡ | `def2` | 6 | 29 | 0 | 30 | 26 | +4 | −1 | 5e24, 8e26 |
| deformed D(1) ‡ | `dd1` | 8 | 27 | 1 | 36 | 26 | −4 | −9 | 9e24, 1e26 |
| deformed pair ‡ | `def2+dd1` | 14 | 21 | 2 | 10 | 9 | +16 | +11 | 5e27, 4e26 |

**PEP(8,4,7)**: 36 unknowns, 41 equations beyond b·1 = 1

| structure | token | codim | dim | zero | lin | jac | net | dim − lin | gaps |
|---|---|--:|--:|--:|--:|--:|--:|--:|--:|
| no assumption | `none` | 0 | 35 | 0 | 41 | 34 | 0 | −6 | 1e40, 1e40 |
| b₂ = 0 | `b2` | 1 | 34 | 0 | 41 | 33 | −1 | −7 | 1e40, 1e40 |
| C(2) | `c2` | 6 | 29 | 0 | 37 | 28 | −2 | −8 | 1e40, 3e27 |
| C(2), b₂ = 0 | `c2+b2` | 7 | 28 | 0 | 36 | 27 | −2 | −8 | 1e40, 4e26 |
| C(2)+C(3) | `c2+c3w+b2+b3` | 13 | 22 | 0 | 35 | 21 | −7 | −13 | 1e40, 2e25 |
| C(3) relation, b₂ = b₃ = 0 | `c3w+b2+b3` | 7 | 28 | 0 | 40 | 27 | −6 | −12 | 1e40, 1e26 |
| C(3) relation + D(1) | `c3w+b2+b3+d1` | 15 | 20 | 1 | 34 | 19 | −8 | −14 | 4e26, 2e25 |
| C(3) relation + D(2) | `c3w+b2+b3+d2` | 15 | 20 | 2 | 33 | 19 | −7 | −13 | 2e29, 2e25 |
| D(1) | `d1` | 8 | 27 | 1 | 35 | 26 | −2 | −8 | 1e26, 1e25 |
| D(2) | `d2` | 8 | 27 | 1 | 38 | 26 | −5 | −11 | 6e22, 7e25 |
| C(2)+D(1) | `c2+d1` | 14 | 21 | 1 | 19 | 18 | +8 | +2 | 5e24, 1e25 |
| C(2)+D(1), b₂ = 0 | `c2+b2+d1` | 15 | 20 | 3 | 17 | 17 | +9 | +3 | 3e24, 7e25 |
| C(2)+D(1), κ = 3 | `c2+b2+b3+ai2+d1` | 20 | 15 | 5 | 13 | 13 | +8 | +2 | 3e25, 1e26 |
| κ = 2, moments and K1–K4 | `c2+b2+d1+k2` | 22 | 13 | 6 | 10 | 10 | +9 | +3 | 7e26, 1e27 |
| κ = 2, all kernel conditions (with S) | `c2+b2+d1+k2+k2q` | 23 | 12 | 6 | 9 | 9 | +9 | +3 | 9e22, 2e26 |
| C(2)+C(3)+D(1) | `c2+c3w+b2+b3+d1` | 21 | 14 | 7 | 16 | 13 | +4 | −2 | 6e30, 2e26 |
| C(2)+D(2) | `c2+d2` | 14 | 21 | 1 | 33 | 20 | −6 | −12 | 2e29, 1e25 |
| C(2)+D(2), b₂ = 0 | `c2+b2+d2` | 15 | 20 | 2 | 32 | 19 | −6 | −12 | 2e27, 9e25 |
| C(2)+C(3)+D(2) | `c2+c3w+b2+b3+d2` | 21 | 14 | 3 | 27 | 13 | −7 | −13 | 1e40, 1e24 |
| D(1)+D(2) | `d1+d2` | – | – | – | – | – | – | – | 0 admissible points in 881 tries |
| C(2)+D(1)+D(2) | `c2+b2+d1+d2` | – | – | – | – | – | – | – | 0 admissible points in 729 tries |
| C(2)+C(3)+D(1)+D(2) | `c2+c3w+b2+b3+d1+d2` | – | – | – | – | – | – | – | 0 admissible points in 646 tries |
| symmetric nodes and weights | `sym` | 8 | 27 | 1 | 38 | 26 | −5 | −11 | 1e40, 6e28 |
| symmetric + C(2) | `sym+c2` | 14 | 21 | 1 | 32 | 20 | −5 | −11 | 1e40, 1e26 |
| symmetric + D(1) | `sym+d1` | 14 | 21 | 1 | 33 | 20 | −6 | −12 | 2e30, 1e26 |
| symmetric + C(2)+D(1) | `sym+c2+d1` | 20 | 15 | 1 | 17 | 14 | +4 | −2 | 9e30, 5e24 |
| deformed C(2) ‡ | `def2` | 6 | 29 | 0 | 30 | 26 | +5 | −1 | 2e24, 7e26 |
| deformed D(1) ‡ | `dd1` | 8 | 27 | 1 | 36 | 26 | −3 | −9 | 9e27, 1e26 |
| deformed pair ‡ | `def2+dd1` | 14 | 21 | 2 | 10 | 9 | +17 | +11 | 6e24, 4e26 |

**PEP(7,2,8)**: 28 unknowns, 86 equations beyond b·1 = 1

| structure | token | codim | dim | zero | lin | jac | net | dim − lin | gaps |
|---|---|--:|--:|--:|--:|--:|--:|--:|--:|
| no assumption | `none` | 0 | 27 | 0 | 86 | 26 | 0 | −59 | 1e40, 1e40 |
| deformed C(2) ‡ | `def2` | 5 | 22 | 0 | 59 | 21 | +22 | −37 | 1e40, 8e26 |
| deformed D(1) ‡ | `dd1` | 7 | 20 | 1 | 80 | 19 | −1 | −60 | 4e32, 1e25 |
| deformed pair ‡ | `def2+dd1` | 12 | 15 | 2 | 19 | 14 | +55 | −4 | 5e26, 4e25 |

**PEP(8,2,8)**: 36 unknowns, 86 equations beyond b·1 = 1

| structure | token | codim | dim | zero | lin | jac | net | dim − lin | gaps |
|---|---|--:|--:|--:|--:|--:|--:|--:|--:|
| no assumption | `none` | 0 | 35 | 0 | 86 | 34 | 0 | −51 | 1e40, 1e40 |
| deformed C(2) ‡ | `def2` | 6 | 29 | 0 | 59 | 28 | +21 | −30 | 1e40, 3e26 |
| deformed D(1) ‡ | `dd1` | 8 | 27 | 1 | 80 | 26 | −2 | −53 | 2e28, 2e25 |
| deformed pair ‡ | `def2+dd1` | 14 | 21 | 2 | 19 | 19 | +53 | +2 | 2e25, 5e25 |

**PEP(9,2,8)**: 45 unknowns, 86 equations beyond b·1 = 1

| structure | token | codim | dim | zero | lin | jac | net | dim − lin | gaps |
|---|---|--:|--:|--:|--:|--:|--:|--:|--:|
| no assumption | `none` | 0 | 44 | 0 | 86 | 43 | 0 | −42 | 1e40, 1e40 |
| deformed C(2) ‡ | `def2` | 7 | 37 | 0 | 59 | 36 | +20 | −22 | 1e40, 1e27 |
| deformed D(1) ‡ | `dd1` | 9 | 35 | 1 | 80 | 34 | −3 | −45 | 6e28, 2e25 |
| deformed pair ‡ | `def2+dd1` | 16 | 28 | 2 | 19 | 19 | +51 | +9 | 3e23, 5e25 |

**PEP(9,4,8)**: 45 unknowns, 88 equations beyond b·1 = 1

| structure | token | codim | dim | zero | lin | jac | net | dim − lin | gaps |
|---|---|--:|--:|--:|--:|--:|--:|--:|--:|
| no assumption | `none` | 0 | 44 | 0 | 88 | 43 | 0 | −44 | 1e40, 1e40 |
| b₂ = 0 | `b2` | 1 | 43 | 0 | 88 | 42 | −1 | −45 | 1e40, 1e40 |
| C(2) | `c2` | 7 | 37 | 0 | 79 | 36 | +2 | −42 | 1e40, 7e25 |
| C(2), b₂ = 0 | `c2+b2` | 8 | 36 | 0 | 77 | 35 | +3 | −41 | 1e40, 9e24 |
| C(2)+C(3) | `c2+c3w+b2+b3` | 15 | 29 | 0 | 76 | 28 | −3 | −47 | 1e40, 3e24 |
| C(3) relation, b₂ = b₃ = 0 | `c3w+b2+b3` | 8 | 36 | 0 | 87 | 35 | −7 | −51 | 1e40, 2e25 |
| C(3) relation + D(1) | `c3w+b2+b3+d1` | 17 | 27 | 1 | 79 | 26 | −8 | −52 | 3e28, 1e25 |
| C(3) relation + D(2) | `c3w+b2+b3+d2` | 17 | 27 | 2 | 75 | 26 | −4 | −48 | 2e24, 3e24 |
| D(1) | `d1` | 9 | 35 | 1 | 80 | 34 | −1 | −45 | 1e27, 2e24 |
| D(2) | `d2` | 9 | 35 | 1 | 85 | 34 | −6 | −50 | 4e27, 1e25 |
| C(2)+D(1) | `c2+d1` | 16 | 28 | 1 | 40 | 27 | +32 | −12 | 3e26, 8e24 |
| C(2)+D(1), b₂ = 0 | `c2+b2+d1` | 17 | 27 | 3 | 37 | 26 | +34 | −10 | 6e29, 4e25 |
| C(2)+D(1), b₂ = b₃ = 0 | `c2+b2+b3+d1` | 18 | 26 | 3 | 37 | 25 | +33 | −11 | 3e25, 2e25 |
| C(2)+D(1), κ = 3 | `c2+b2+b3+ai2+d1` | 23 | 21 | 5 | 30 | 20 | +35 | −9 | 5e28, 2e25 |
| κ = 3, all kernel conditions | `c2+b2+b3+ai2+d1+k3` | 30 | 14 | 6 | 19 | 13 | +39 | −5 | 7e27, 2e25 |
| κ = 3, kernel conditions, deformed C(3) | `c2+b2+b3+ai2+d1+k3+c3d` | 33 | 11 | 6 | 19 | 10 | +36 | −8 | 2e27, 4e24 |
| κ = 3, kernel conditions, deformed C(3), C(4) | `c2+b2+b3+ai2+d1+k3+c3d+c4d` | – | – | – | – | – | – | – | 18 admissible points in 72 tries |
| C(2)+C(3)+D(1) | `c2+c3w+b2+b3+d1` | 24 | 20 | 7 | 36 | 19 | +28 | −16 | 2e27, 1e25 |
| C(2)+D(2) | `c2+d2` | 16 | 28 | 1 | 74 | 27 | −2 | −46 | 6e27, 1e22 |
| C(2)+D(2), b₂ = 0 | `c2+b2+d2` | 17 | 27 | 2 | 72 | 26 | −1 | −45 | 4e21, 2e24 |
| C(2)+C(3)+D(2) | `c2+c3w+b2+b3+d2` | 24 | 20 | 3 | 60 | 19 | +4 | −40 | 8e29, 4e22 |
| symmetric nodes and weights | `sym` | 9 | 35 | 1 | 84 | 34 | −5 | −49 | 1e40, 2e26 |
| symmetric + C(2) | `sym+c2` | 16 | 28 | 1 | 70 | 27 | +2 | −42 | 1e40, 6e24 |
| symmetric + D(1) | `sym+d1` | 16 | 28 | 1 | 77 | 27 | −5 | −49 | 4e29, 7e25 |
| symmetric + C(2)+D(1) | `sym+c2+d1` | 23 | 21 | 1 | 37 | 20 | +28 | −16 | 7e30, 3e24 |
| deformed C(2) ‡ | `def2` | 7 | 37 | 0 | 60 | 36 | +21 | −23 | 1e40, 2e26 |
| deformed D(1) ‡ | `dd1` | 9 | 35 | 1 | 81 | 34 | −2 | −46 | 2e26, 1e25 |
| deformed pair ‡ | `def2+dd1` | 16 | 28 | 2 | 20 | 19 | +52 | +8 | 3e23, 5e25 |

**PEP(10,4,8)**: 55 unknowns, 88 equations beyond b·1 = 1

| structure | token | codim | dim | zero | lin | jac | net | dim − lin | gaps |
|---|---|--:|--:|--:|--:|--:|--:|--:|--:|
| no assumption | `none` | 0 | 54 | 0 | 88 | 53 | 0 | −34 | 1e40, 1e40 |
| b₂ = 0 | `b2` | 1 | 53 | 0 | 88 | 52 | −1 | −35 | 1e40, 1e40 |
| C(2) | `c2` | 8 | 46 | 0 | 79 | 45 | +1 | −33 | 1e40, 2e26 |
| C(2), b₂ = 0 | `c2+b2` | 9 | 45 | 0 | 77 | 44 | +2 | −32 | 1e40, 2e25 |
| C(2)+C(3) | `c2+c3w+b2+b3` | 17 | 37 | 0 | 76 | 36 | −5 | −39 | 1e40, 9e23 |
| C(3) relation, b₂ = b₃ = 0 | `c3w+b2+b3` | 9 | 45 | 0 | 87 | 44 | −8 | −42 | 1e40, 1e26 |
| C(3) relation + D(1) | `c3w+b2+b3+d1` | 19 | 35 | 1 | 79 | 34 | −10 | −44 | 1e40, 3e24 |
| C(3) relation + D(2) | `c3w+b2+b3+d2` | 19 | 35 | 2 | 75 | 34 | −6 | −40 | 3e29, 2e24 |
| D(1) | `d1` | 10 | 44 | 1 | 80 | 43 | −2 | −36 | 2e24, 2e24 |
| D(2) | `d2` | 10 | 44 | 1 | 85 | 43 | −7 | −41 | 2e28, 1e25 |
| C(2)+D(1) | `c2+d1` | 18 | 36 | 1 | 40 | 35 | +30 | −4 | 2e25, 2e24 |
| C(2)+D(1), b₂ = 0 | `c2+b2+d1` | 19 | 35 | 3 | 37 | 34 | +32 | −2 | 2e24, 1e25 |
| C(2)+D(1), b₂ = b₃ = 0 | `c2+b2+b3+d1` | 20 | 34 | 3 | 37 | 33 | +31 | −3 | 1e30, 2e24 |
| C(2)+D(1), κ = 3 | `c2+b2+b3+ai2+d1` | 26 | 28 | 5 | 30 | 27 | +32 | −2 | 1e25, 2e24 |
| κ = 3, all kernel conditions | `c2+b2+b3+ai2+d1+k3` | 33 | 21 | 6 | 19 | 19 | +36 | +2 | 2e21, 1e25 |
| κ = 3, kernel conditions, deformed C(3) | `c2+b2+b3+ai2+d1+k3+c3d` | 37 | 17 | 6 | 19 | 16 | +32 | −2 | 4e23, 6e24 |
| κ = 3, kernel conditions, deformed C(3), C(4) | `c2+b2+b3+ai2+d1+k3+c3d+c4d` | 40 | 14 | 6 | 19 | 13 | +29 | −5 | 2e27, 1e24 |
| C(2)+C(3)+D(1) | `c2+c3w+b2+b3+d1` | 27 | 27 | 7 | 36 | 26 | +25 | −9 | 3e22, 5e24 |
| C(2)+D(2) | `c2+d2` | 18 | 36 | 1 | 74 | 35 | −4 | −38 | 9e24, 3e23 |
| C(2)+D(2), b₂ = 0 | `c2+b2+d2` | 19 | 35 | 2 | 72 | 34 | −3 | −37 | 1e25, 1e24 |
| C(2)+C(3)+D(2) | `c2+c3w+b2+b3+d2` | 27 | 27 | 3 | 60 | 26 | +1 | −33 | 2e28, 2e23 |
| symmetric nodes and weights | `sym` | 10 | 44 | 1 | 84 | 43 | −6 | −40 | 1e40, 2e28 |
| symmetric + C(2) | `sym+c2` | 18 | 36 | 1 | 70 | 35 | 0 | −34 | 1e40, 5e24 |
| symmetric + D(1) | `sym+d1` | 18 | 36 | 1 | 77 | 35 | −7 | −41 | 2e29, 4e25 |
| symmetric + C(2)+D(1) | `sym+c2+d1` | 26 | 28 | 1 | 37 | 27 | +25 | −9 | 4e29, 8e23 |
| deformed C(2) ‡ | `def2` | 8 | 46 | 0 | 60 | 45 | +20 | −14 | 1e40, 2e26 |
| deformed D(1) ‡ | `dd1` | 10 | 44 | 1 | 81 | 43 | −3 | −37 | 3e29, 3e25 |
| deformed pair ‡ | `def2+dd1` | 18 | 36 | 2 | 20 | 19 | +50 | +16 | 1e21, 2e26 |

**PEP(9,5,8)**: 45 unknowns, 93 equations beyond b·1 = 1

| structure | token | codim | dim | zero | lin | jac | net | dim − lin | gaps |
|---|---|--:|--:|--:|--:|--:|--:|--:|--:|
| no assumption | `none` | 0 | 44 | 0 | 93 | 43 | 0 | −49 | 1e40, 1e40 |
| b₂ = 0 | `b2` | 1 | 43 | 0 | 93 | 42 | −1 | −50 | 1e40, 1e40 |
| C(2) | `c2` | 7 | 37 | 0 | 81 | 36 | +5 | −44 | 1e40, 4e24 |
| C(2), b₂ = 0 | `c2+b2` | 8 | 36 | 0 | 78 | 35 | +7 | −42 | 1e40, 4e25 |
| C(2)+C(3) | `c2+c3w+b2+b3` | 15 | 29 | 0 | 76 | 28 | +2 | −47 | 1e40, 2e24 |
| C(3) relation, b₂ = b₃ = 0 | `c3w+b2+b3` | 8 | 36 | 0 | 91 | 35 | −6 | −55 | 1e40, 1e25 |
| C(3) relation + D(1) | `c3w+b2+b3+d1` | 17 | 27 | 1 | 79 | 26 | −3 | −52 | 3e28, 7e24 |
| C(3) relation + D(2) | `c3w+b2+b3+d2` | 17 | 27 | 3 | 78 | 26 | −2 | −51 | 2e24, 3e24 |
| D(1) | `d1` | 9 | 35 | 1 | 81 | 34 | +3 | −46 | 2e27, 2e24 |
| D(2) | `d2` | 9 | 35 | 1 | 88 | 34 | −4 | −53 | 4e27, 8e24 |
| C(2)+D(1) | `c2+d1` | 16 | 28 | 1 | 41 | 27 | +36 | −13 | 3e26, 8e24 |
| C(2)+D(1), b₂ = 0 | `c2+b2+d1` | 17 | 27 | 3 | 38 | 26 | +38 | −11 | 8e29, 3e25 |
| C(2)+D(1), b₂ = b₃ = 0 | `c2+b2+b3+d1` | 18 | 26 | 3 | 38 | 25 | +37 | −12 | 4e25, 1e25 |
| C(2)+D(1), κ = 3 | `c2+b2+b3+ai2+d1` | 23 | 21 | 4 | 31 | 20 | +39 | −10 | 3e25, 8e24 |
| C(2)+C(3)+D(1) | `c2+c3w+b2+b3+d1` | 24 | 20 | 7 | 36 | 19 | +33 | −16 | 1e30, 4e24 |
| C(2)+D(2) | `c2+d2` | 16 | 28 | 1 | 75 | 27 | +2 | −47 | 3e28, 6e21 |
| C(2)+D(2), b₂ = 0 | `c2+b2+d2` | 17 | 27 | 2 | 72 | 26 | +4 | −45 | 4e21, 3e23 |
| C(2)+C(3)+D(2) | `c2+c3w+b2+b3+d2` | 24 | 20 | 7 | 60 | 19 | +9 | −40 | 9e29, 4e22 |
| symmetric nodes and weights | `sym` | 9 | 35 | 1 | 89 | 34 | −5 | −54 | 1e40, 2e26 |
| symmetric + C(2) | `sym+c2` | 16 | 28 | 1 | 71 | 27 | +6 | −43 | 1e40, 3e24 |
| symmetric + D(1) | `sym+d1` | 16 | 28 | 1 | 78 | 27 | −1 | −50 | 4e29, 5e25 |
| symmetric + C(2)+D(1) | `sym+c2+d1` | 23 | 21 | 1 | 38 | 20 | +32 | −17 | 7e30, 3e24 |
| deformed C(2) ‡ | `def2` | 7 | 37 | 0 | 62 | 36 | +24 | −25 | 1e40, 2e26 |
| deformed D(1) ‡ | `dd1` | 9 | 35 | 1 | 82 | 34 | +2 | −47 | 2e26, 1e25 |
| deformed pair ‡ | `def2+dd1` | 16 | 28 | 2 | 21 | 20 | +56 | +7 | 2e24, 1e26 |

**PEP(10,5,8)**: 55 unknowns, 93 equations beyond b·1 = 1

| structure | token | codim | dim | zero | lin | jac | net | dim − lin | gaps |
|---|---|--:|--:|--:|--:|--:|--:|--:|--:|
| no assumption | `none` | 0 | 54 | 0 | 93 | 53 | 0 | −39 | 1e40, 1e40 |
| b₂ = 0 | `b2` | 1 | 53 | 0 | 93 | 52 | −1 | −40 | 1e40, 1e40 |
| C(2) | `c2` | 8 | 46 | 0 | 81 | 45 | +4 | −35 | 1e40, 8e24 |
| C(2), b₂ = 0 | `c2+b2` | 9 | 45 | 0 | 78 | 44 | +6 | −33 | 1e40, 6e25 |
| C(2)+C(3) | `c2+c3w+b2+b3` | 17 | 37 | 0 | 76 | 36 | 0 | −39 | 1e40, 1e24 |
| C(3) relation, b₂ = b₃ = 0 | `c3w+b2+b3` | 9 | 45 | 0 | 91 | 44 | −7 | −46 | 1e40, 1e26 |
| C(3) relation + D(1) | `c3w+b2+b3+d1` | 19 | 35 | 1 | 79 | 34 | −5 | −44 | 1e40, 2e24 |
| C(3) relation + D(2) | `c3w+b2+b3+d2` | 19 | 35 | 3 | 78 | 34 | −4 | −43 | 1e40, 2e24 |
| D(1) | `d1` | 10 | 44 | 1 | 81 | 43 | +2 | −37 | 1e27, 1e24 |
| D(2) | `d2` | 10 | 44 | 1 | 88 | 43 | −5 | −44 | 5e24, 7e24 |
| C(2)+D(1) | `c2+d1` | 18 | 36 | 1 | 41 | 35 | +34 | −5 | 2e25, 2e24 |
| C(2)+D(1), b₂ = 0 | `c2+b2+d1` | 19 | 35 | 3 | 38 | 34 | +36 | −3 | 6e25, 1e25 |
| C(2)+D(1), b₂ = b₃ = 0 | `c2+b2+b3+d1` | 20 | 34 | 3 | 38 | 33 | +35 | −4 | 2e30, 2e24 |
| C(2)+D(1), κ = 3 | `c2+b2+b3+ai2+d1` | 26 | 28 | 4 | 31 | 27 | +36 | −3 | 1e25, 2e24 |
| κ = 3, all kernel conditions | `c2+b2+b3+ai2+d1+k3` | 33 | 21 | 5 | 20 | 20 | +40 | +1 | 2e23, 2e25 |
| C(2)+C(3)+D(1) | `c2+c3w+b2+b3+d1` | 27 | 27 | 7 | 36 | 26 | +30 | −9 | 3e22, 2e24 |
| C(2)+D(2) | `c2+d2` | 18 | 36 | 1 | 75 | 35 | 0 | −39 | 1e25, 5e22 |
| C(2)+D(2), b₂ = 0 | `c2+b2+d2` | 19 | 35 | 2 | 72 | 34 | +2 | −37 | 8e26, 4e23 |
| C(2)+C(3)+D(2) | `c2+c3w+b2+b3+d2` | 27 | 27 | 7 | 60 | 26 | +6 | −33 | 3e28, 2e23 |
| symmetric nodes and weights | `sym` | 10 | 44 | 1 | 89 | 43 | −6 | −45 | 1e40, 2e28 |
| symmetric + C(2) | `sym+c2` | 18 | 36 | 1 | 71 | 35 | +4 | −35 | 1e40, 3e24 |
| symmetric + D(1) | `sym+d1` | 18 | 36 | 1 | 78 | 35 | −3 | −42 | 2e29, 4e25 |
| symmetric + C(2)+D(1) | `sym+c2+d1` | 26 | 28 | 1 | 38 | 27 | +29 | −10 | 4e29, 6e23 |
| deformed C(2) ‡ | `def2` | 8 | 46 | 0 | 62 | 45 | +23 | −16 | 1e40, 2e26 |
| deformed D(1) ‡ | `dd1` | 10 | 44 | 1 | 82 | 43 | +1 | −38 | 6e30, 2e25 |
| deformed pair ‡ | `def2+dd1` | 18 | 36 | 2 | 21 | 20 | +54 | +15 | 7e20, 2e26 |

## Appendix B. Nodes and weights of all candidates

14 digits; the complete tableaux (60 digits) are in the JSON files.

```
6_2_7_deformed_C2D1_0a1219475c
  c = 0, 0.16060629115322, 0.48229396464067, 0.30310387090364, 0.64847429201212, 0.91969685442339
  b = 0.05296594867941, 0.20157113262775, 0.11837754302133, 0.14465636258187, 0.28390232416151, 0.19852668892813
6_2_7_deformed_C2D1_528fada942
  c = 0, 0.16623625757304, 0.38029404998757, 0.62772990060242, -0.015710346121467, 0.91688187121348
  b = -0.008581351508591, 0.25929556940944, 0.16711446417507, 0.32709298404898, 0.049174448422719, 0.20590388545238
6_2_7_deformed_C2D1_e3dc9e03e7
  c = 0, 0.12225236389071, 0.23789881678299, 0.48624585665582, 0.73672791652308, 0.93887381805464
  b = 0.044051075913609, 0.13148765719247, 0.17150137534694, 0.27174462532775, 0.2321213611579, 0.14909390506133
6_2_7_deformed_C2D1_family_0bb5f72527
  c = 0, 0.10415916407709, 0.38254206892075, 0.72338764117874, 0.37721312937935, 0.94792041796146
  b = 0.020984402832837, 0.20060219764421, 0.60645999070161, 0.30309461713801, -0.26662619370574, 0.13548498538907
6_2_7_deformed_C2D1_family_fab7620499
  c = 0, 0.1009352999678, 0.25607292354578, 0.45988851940806, 0.74518122688639, 0.9495323500161
  b = 0.028992682587544, 0.15499762071967, 0.14867554614731, 0.27110015567775, 0.26733084592648, 0.12890314894124
7_2_7_deformed_C2D1_family_529b6fe33e
  c = 0, 0.046924642224112, 0.20940803826584, 0.4321395247817, 0.64821816240069, 0.85439551655383, 0.97653767888794
  b = 0.0058879471184302, 0.10391222917275, 0.21005286085861, 0.22016083040983, 0.21807493489578, 0.17683108623813, 0.065080111306469
7_2_7_deformed_C2D1_family_a0fe5f5c25
  c = 0, 0.053386816189522, 0.20200673504073, 0.41796849577203, 0.64725277840504, 0.8508109984983, 0.97330659190524
  b = 0.012360046043401, 0.09934295931491, 0.19236551345584, 0.22922920102814, 0.22449151947887, 0.17160950106508, 0.070601259613761
7_2_7_deformed_C2D1_family_d6632e901c
  c = 0, 0.067636402084288, 0.22212613653632, 0.42255480619834, 0.63957252306735, 0.83574647744388, 0.96618179895786
  b = 0.017660109484993, 0.11557790871183, 0.18471158317744, 0.2124402466777, 0.21491526129359, 0.16981332054877, 0.084881570105669
7_2_7_deformed_C2D1_family_d7c1ef70c3
  c = 0, 0.061186654263219, 0.21893699535624, 0.42838575532009, 0.65384057323733, 0.84854107792777, 0.96940667286839
  b = 0.013717181257713, 0.11301594095558, 0.19215077947036, 0.22229925921567, 0.22001926103038, 0.16185998253191, 0.076937595538382
7_2_7_deformed_C2D1_family_e151a91078
  c = 0, 0.066748131791258, 0.21896105329639, 0.42664549260791, 0.64746492804706, 0.83892187387337, 0.96662593410437
  b = 0.017948497434557, 0.11242010122498, 0.18654539555364, 0.22173041379223, 0.21244856417341, 0.16525138041788, 0.083655647403302
8_3_7_plainLM_451f58a3d6
  c = 0, 0.16716703637167, 0.20218623325369, 0.45810251909547, 0.16204645619463, 0.75814019868204, 0.95285366912778, 0.1195813340251
  b = 0.043919753592683, 0.051117790228922, 0.046661231272305, 0.31834065674584, 0.099001639365761, 0.26137981364002, 0.12061861660036, 0.058960498554105
8_3_7_plainLM_a4440c84a6
  c = 0, 0.53178859396715, 0.35831349730106, 0.26847052714941, 0.62518860740047, 0.019044687483636, 0.1479775415652, 0.91790680847905
  b = 0.022694178991126, -7.2354953583274e-5, 0.099418461869653, 0.14819224129222, 0.34544921463713, 0.040390322308036, 0.14001763725802, 0.2039102985974
8_3_7_plainLM_f0fae4efc4
  c = 0, 0.33345146825844, 0.25073509525031, 0.17052835972487, 0.59222285016415, 0.91093599990427, -0.030351496884388, 0.0022060540744333
  b = 0.15842205743239, 0.074168298849925, 0.016929185014193, 0.28011713451705, 0.37677442122283, 0.22137327300732, 0.038503836567491, -0.1662882066112
8_3_7_plainLM_fdf2cd2c89
  c = 0, 0.18817512770929, 0.14478185666822, 0.43710544077618, 0.30483441665656, 0.71832446237434, 0.93773382346402, 0.33795397540397
  b = 0.045919102963245, 0.069288688490456, 0.16848546148804, 0.30107006172941, 0.058237657629736, 0.26378948352294, 0.15377104648925, -0.060561502313076
8_4_7_C2D1_049f16e893
  c = 0, 0.32750266379518, 0.74242817307219, 0.31350652509771, -0.15161939196514, 0.71361533755081, 0.56399649509438, 1
  b = 0.13653259160779, 0, 0.94808305980289, 0.37557556350212, -0.014600421105647, -0.68495181653971, 0.17066737064059, 0.068693652091968
8_4_7_C2D1_6b0f8f03f2
  c = 0, 0.64307620364768, 1.0451508420465, 0.13135586775793, 0.21889878264001, 0.5235788368046, 0.7581656660596, 1
  b = 0.05629630596255, 0, -0.072519106534067, 0.058397606475907, 0.25620176488405, 0.27701757282547, 0.23820485478753, 0.18640100159856
8_4_7_C2D1_a19f9d5326
  c = 0, 0.43501463323562, 1.0513398741217, 0.49501630620323, 0.16305731509705, 0.43823667857697, 0.76101235845396, 1
  b = 0.048639126232982, 0, -0.042178912608061, 0.094018020713512, 0.24921493692791, 0.22117231526464, 0.2882690209997, 0.14086549246931
8_4_7_C2D1_de7bf5bd6b
  c = 0, 0.58938034577051, 1.0359269508242, 0.15742784109222, 0.21210092738738, 0.50805232567334, 0.77020432409622, 1
  b = 0.055225421985411, 0, -0.081175626333004, 0.10548609338699, 0.19077688942438, 0.29715079898994, 0.24579644885149, 0.18673997369479
8_4_7_C2D1_kernel2_family_2fd3c91f1f
  c = 0, 0.54765650500293, 0.98416137708481, 0.62211198933696, 0.078681532838419, 0.91141171037968, 0.37123534004413, 1
  b = -0.0077520554906308, 0, -0.99990934568389, 0.20868883263516, 0.21290092500875, 0.53242089839887, 0.3203303826502, 0.73332036248154
8_4_7_C2D1_kernel2_family_53d41d3666
  c = 0, 0.71750052724903, 0.20681478915972, 1.048557576413, 0.11680725788207, 0.58310766072207, 0.78132961523161, 1
  b = 0.06851492805153, 0, 0.36507716829185, -0.082055743783843, -0.038681051193241, 0.33722895938614, 0.14405922936934, 0.20585650987823
8_4_7_C2D1_kernel2_fitness_c4fdcabd94
  c = 0, 0.68405636576598, 1.0260845486487, 0.25549796975791, 0.27662589027704, 0.52779213949408, 0.79993801600848, 1
  b = 0.064218153582181, 0, -0.12373114474176, 1.4081627085935, -1.1543154786353, 0.38011425321235, 0.19835539237716, 0.22719611561183
8_4_7_C2D1_kernel3_family_335930614b
  c = 0, 0.81799647350669, 0.56415239745205, 0.084050481319193, 0.34121963012087, 0.51026034451054, 0.80365850010554, 1
  b = 0.0030172785188759, 0, 0, 0.19932791212474, 0.23594931167638, 0.20512993760181, 0.29799801138168, 0.058577548696521
8_4_7_C2D1_kernel3_posweights_4bc32df9d4
  c = 0, 0.36175797835708, 0.54263696753563, 0.49223862002559, 0.83759354888652, 0.17941322051857, 0.54673259128191, 1
  b = 0.052428915078028, 0, 0, 0.21189784385435, 0.25878643584142, 0.27999811062743, 0.15043263093583, 0.046456063662943
8_4_7_C2D1_kernel3_smallmax_7f0fa66332
  c = 0, 0.35398519297108, 0.53097778945662, 0.80730919408039, 0.239698567785, 1.0460037218794, 0.68828094070977, 1
  b = 0.070349771433418, 0, 0, -0.20331942778752, 0.37272116056935, -0.16585057446345, 0.57044262058305, 0.35565644966515
8_5_7_C2D1_family_2a8f08ae2b
  c = 0, 0.79481131725759, 1.0352259024041, 0.12399977063016, 0.16499107167169, 0.44948817394156, 0.77396889476421, 1
  b = 0.041586007327303, 0, -0.048066347160499, 0.081216643586603, 0.1630698515458, 0.33258577708706, 0.2934013364746, 0.13620673113914
8_5_7_C2D1_family_5b793aced6
  c = 0, 0.72764893359118, 1.0337579150245, 0.14847221608656, 0.2345159715786, 0.52509243947266, 0.82243297943881, 1
  b = 0.050705102918162, 0, -0.028986310639081, 0.14942475269143, 0.15579308410989, 0.33416684624663, 0.24284673825263, 0.096049786420334
8_5_7_C2D1_family_da3203112c
  c = 0, 0.95811286591367, 1.0454178077779, 0.13794392374791, 0.24061668732374, 0.54017076599343, 0.82406322388785, 1
  b = 0.050738013340938, 0, -0.026157229923892, 0.12547076551408, 0.1955993641515, 0.32894998927219, 0.22801049900534, 0.097388598639844
8_5_7_C2D1_kernel2_family_2c2a97758e
  c = 0, 0.99915202074024, 1.2126001305317, 0.22258332174788, 0.52345501799829, 0.79675718875248, 0.14736647388098, 1
  b = 0.055466157271279, 0, -0.0025453966933644, 0.21300743396423, 0.30447034131061, 0.25425153989434, 0.095736967584976, 0.079612956667929
8_5_7_C2D1_kernel2_family_8d0a6d3a5b
  c = 0, 0.9898233026389, 1.0716494668145, 0.12557789061105, 0.77573688264424, 0.70464084435688, 0.37003867591463, 1
  b = 0.038928693438497, 0, -0.037414150447571, 0.18966637651756, 0.042411805733838, 0.31222312175781, 0.30289600475365, 0.15128814824622
8_5_7_C2D1_kernel2_family_afddbb2d8c
  c = 0, 0.67072337678571, 1.1945186800044, 0.19324137323027, 0.50425348556731, 0.74965339816021, 0.27627105750175, 1
  b = 0.060543012926415, 0, -0.0055383327549349, 0.25658105328935, 0.23949068539187, 0.29016746951475, 0.055285321424515, 0.10347079020803
8_5_7_C2D1_kernel2_family_dcb5d83b6b
  c = 0, 0.16596327690536, 0.59783196178055, 0.05180495985645, 0.22750111330023, 0.57849380722338, 0.78960330444477, 1
  b = 0.0010052369832273, 0, -1.9527353136156, 0.12196472240184, 0.23224884656583, 2.1551418160366, 0.38431473938992, 0.058059952238173
8_5_7_C2D1_kernel2_fitness_ea1204e973
  c = 0, 0.69302597125084, 1.0395389568762, 0.14266271422777, 0.23943088748101, 0.53373075268782, 0.82376755858482, 1
  b = 0.05062655907806, 0, -0.027470686010068, 0.13705267924102, 0.17771233596316, 0.33080483659317, 0.23480507038959, 0.096469204745074
8_5_7_C2D1_kernel2_smallmax_0222f63798
  c = 0, 0.77241103587322, 1.1586165538098, 0.23850269905507, 0.11046841286907, 0.73135206700067, 0.56692387244222, 1
  b = 0.061745584018095, 0, -0.011501823738877, 0.32029416316443, 0.034603794015373, 0.25543695220062, 0.21502713408228, 0.12439419625809
8_5_7_C2D1_kernel2_stability_32c9087079
  c = 0, 0.72481286797683, 1.0872193019659, 0.18256115960593, 0.50093189313115, 0.80468601209358, 0.11898624489608, 1
  b = 0.052324796407169, 0, -0.0094501884305963, 0.26746478123551, 0.33379172076306, 0.26189918508691, 0.011892535883668, 0.082077169054274
8_5_7_C2D1_kernel3_family_451750f50a
  c = 0, 0.99988241593788, 0.93256783362202, 1.0137750526768, 0.13008989117397, 0.43335255098259, 0.77982845265401, 1
  b = 0.032926218553888, 0, 0, -0.093263756018829, 0.22639077495852, 0.35609512531731, 0.30462178720468, 0.17322984998444
8_5_7_C2D1_kernel3_family_b7be8e7810
  c = 0, 0.056837777197579, 0.46802614255944, 1.0051984164971, 0.13949029218493, 0.59282581907416, -0.11181518998927, 1
  b = -0.091588807302416, 0, 0, -1.8797008338338, 0.41363843223915, 0.46164310669953, 0.034095863684739, 2.0619122385128
9_6_7_C2D1_family_8a099d27d9
  c = 0, 0.21377558312346, 0.64352156251865, 0.1562246994927, 0.31100569499667, 0.54993453946779, 0.7663179665565, 0.87428747106628, 1
  b = 0.048444908136282, 0, -0.11588956598772, 0.21857422343964, 0.11759451265335, 0.38081408071671, 0.15836895958054, 0.15128561743982, 0.040807264021393
9_6_7_C2D1_family_f4dd3c7f27
  c = 0, 0.4437711090539, 0.056007493872527, 0.37878228881247, 0.41956868944027, 0.55630806933358, 0.82787848844476, 0.75831155773668, 1
  b = -0.04436154830688, 0, 0.23076272303329, 0.60659850435073, -0.32108783831615, 0.17147622760885, 0.17665612029121, 0.12236427264729, 0.057591538691659
9_6_7_C2D1_kernel3_fitness_e6041d8bd4
  c = 0, 0.37324509061518, 0.55986763592276, 0.99247783414537, 0.14980301287841, 0.46394948989859, 0.81404952903442, 0.12021097353394, 1
  b = 0.039258532218263, 0, 0, -0.068100805085982, 0.22052226675776, 0.36466676574978, 0.30216528897975, 0.025118275273437, 0.11636967610699
9_6_7_C2D1_kernel3_posweights_15633f7ff4
  c = 0, 0.36659815263504, 0.54989722895255, 0.84365078939841, 0.12260842078313, 0.47436769228256, 0.80365169782335, 0.293824904251, 1
  b = 0.031955757925611, 0, 0, 0.030351451451732, 0.203667030537, 0.32001672956267, 0.26733101063314, 0.090490244277242, 0.056187775612606
9_6_7_C2D1_kernel3_smallmax_166627eb80
  c = 0, 0.41955589998656, 0.62933384997983, 0.83235451769532, 0.97741772260864, 0.20778426782988, 0.35415738950984, 0.65892957403799, 1
  b = 0.064189683281163, 0, 0, -0.091813337743858, 0.55183219801138, 0.28655827891972, 0.098478263549742, 0.43428961707495, -0.3435347030931
9_6_7_C2D1_kernel3_stability_579e9ea31e
  c = 0, 0.33544441538845, 0.50316662308268, 0.7631156140774, 0.1096950638318, 1.0164384247315, 0.64842728922105, 0.17158046647728, 1
  b = 0.10401562723972, 0, 0, -0.12577962622837, -0.33914230565701, -0.54970603165296, 0.53701345549635, 0.63963254381294, 0.73396633698933
9_6_7_C2D1_kernel3_stability_minmaxgauge_fcad785ecd
  c = 0, 0.502694, 0.503694, 0.7631156140774, 0.1096950638318, 1.0164384247315, 0.64842728922105, 0.17158046647728, 1
  b = 0.10401562723972, 0, 0, -0.12577962622837, -0.33914230565701, -0.54970603165296, 0.53701345549635, 0.63963254381294, 0.73396633698933
8_2_8_deformed_C2D1_reg_1a6c306b8b
  c = 0, 0.35552644127397, 0.6629036142798, 0.94870391082512, 0.635670367397, 0.1058572316977, 0.34474569856144, 0.82223677936301
  b = 0.027538228561952, 0.18458336237315, 0.099284681692358, 0.12105102903626, 0.16411935327878, 0.18185834429387, 0.1089816127651, 0.11258338799853
8_2_8_deformed_C2D1_reg_3cfe47a4c8
  c = 0, 0.22290836182094, 0.60972202686321, -0.46383916269692, 0.15177650260996, 0.99711692693308, 0.69352513378154, 0.88854581908953
  b = 0.076614380675411, 0.38232604616469, 0.41776275349765, -1.9281647556755e-4, -0.046913981016517, 0.024660971110536, -0.066655945405531, 0.21239859144933
8_2_8_deformed_C2D1_reg_6918aa56a4
  c = 0, 0.40374372089729, 0.85182733037524, 0.11803079252583, 0.18989158566654, 0.9890901130104, 0.55639397770372, 0.79812813955135
  b = 0.04281626470439, 0.16276350447127, 0.13141474096575, 0.098837981716395, 0.15732595517795, 0.057015008839618, 0.2266853854859, 0.12314115863873
8_2_8_deformed_C2D1_reg_8fe95e9111
  c = 0, 0.38402969030254, 0.70135682662638, 0.12858621765341, 0.93903002874119, 0.35556362759799, 0.1075913711568, 0.80798515484873
  b = 0.035310294445485, 0.38998727396919, 0.28756504689385, 0.19352620790617, 0.15222463497321, -0.084628560278663, 0.014577064882331, 0.011438037208416
8_2_8_deformed_C2D1_reg_ae37265033
  c = 0, 0.34075107236168, 0.63822003666757, 0.95551351624027, 0.63019814251607, 0.10723465654971, 0.3621626602547, 0.82962446381916
  b = 0.028680707799124, 0.18470053682007, 0.12741372830915, 0.10460967973554, 0.13157120287444, 0.18082007063607, 0.10151715842893, 0.14068691539667
8_2_8_deformed_C2D1_reg_d36717b7ae
  c = 0, 0.32892872598361, 0.62555627867113, 0.97033344078397, 0.57591456277673, 0.11425818595811, 0.36710308438337, 0.8355356370082
  b = 0.032985989425531, 0.1826937198502, 0.15123399577151, 0.078216292100995, 0.11159743542217, 0.18088391210241, 0.074221144389606, 0.18816751093758
8_2_8_deformed_C2D1_reg_e051c356ff
  c = 0, 0.40164969398937, 0.82893934853273, 0.108210658698, 0.18361150963163, 0.98374510322349, 0.5559112644143, 0.79917515300531
  b = 0.042162514512937, 0.16238474966844, 0.19531933422541, 0.076912550067597, 0.17829490146535, 0.064974830931548, 0.22953703055954, 0.050414088569183
10_4_8_C2D1_kernel3_fitness_837f2a0e87
  c = 0, 0.38413341144482, 0.57620011716717, 1.0386318715409, 0.077280220427103, 0.5145354171842, 0.32344119149989, 0.57711708590723, 0.80277519251387, 1
  b = 0.0097402221522654, 0, 0, -0.047474743523486, 0.16721731241064, -0.1059958534469, 0.30708907877229, 0.32106235499974, 0.21322188517074, 0.13513974346471
10_4_8_C2D1_kernel3_general_own_9f25aea68b
  c = 0, 0.49120908908699, 0.73681363363048, 1.0294545724932, 0.87102801203982, 0.31676787911096, 0.61897512709214, 0.56031111657219, 0.063958509516306, 1
  b = -0.0033571975585239, 0, 0, -0.028034367069034, 0.17180242466478, 0.31863443607592, 0.38694206840937, -0.096558115158047, 0.16846844340994, 0.082102307225592
10_4_8_C2D1_kernel3_posweights_2da80cbb67
  c = 0, 0.016322041886543, 0.02448306282183, 0.11657568572781, 0.29072178280391, 0.43520312834003, 0.64911246645099, 0.78615885912741, 0.93582050081469, 1
  b = 0.034365674740638, 0, 0, 0.17837351836297, 0.13134594886455, 0.2045817439075, 0.17329397929103, 0.14406704969775, 0.12048572468292, 0.013486360452647
10_4_8_C2D1_kernel3_reduced_own_a7c3d92b0b
  c = 0, 0.073498204264395, 0.36496487134573, 0.56454660675988, 0.17767796960292, 0.74484495789186, 0.95467949983869, 0.48247277260396, 0.89130334752536, 1
  b = 0.051587201111771, 0, 0, 0.19736592508832, 0.27893924942847, -0.0025019839981423, -0.30235603199595, 0.1912160166598, 0.44594816437405, 0.13980145933168
10_4_8_C2D1_kernel3_reduced_own_bccd5e3500
  c = 0, 0.28042875851142, 0.36495964636861, 0.56453935528255, 0.17767058775123, 0.74483700864121, 0.95467266108996, 0.48245498633807, 0.89129310317981, 1
  b = 0.051585191608979, 0, 0, 0.19729189047804, 0.278926704171, -0.0024157370921623, -0.30213758121399, 0.19125931587441, 0.44577223045368, 0.13971798572005
10_4_8_C2D1_kernel3_smallmax_8a39a5f3b3
  c = 0, 0.42226855600556, 0.63340283400833, 0.71127501085259, 1.0053887297847, 0.14994989526914, 0.53164151327392, 0.12715866211176, 0.66673067214677, 1
  b = 0.052011435845056, 0, 0, 1.2168338250981, -0.4418881219397, 0.48241760704289, 0.6259998389698, -0.21880990137109, -1.2542652357872, 0.53770055214214
10_4_8_C2D1_kernel3_walk_from_rust_3d45d85805
  c = 0, 0.13529188173912, 0.48652624991627, 0.67867737466437, 0.13861430377911, 0.37896099118962, 0.59254163213272, 0.47847696944857, 0.86341080202771, 1
  b = 0.041017047018569, 0, 0, 0.075094124570117, 0.21296715944704, 0.24929419711859, 0.19532083459322, -0.021695177569943, 0.20729788618165, 0.040703928640764
10_4_8_C2D1_kernel3_walk_from_rust_500ee270e5
  c = 0, 0.1161944278209, 0.62247257140223, 0.90266273534933, 0.38812333403291, 0.69900238983183, 0.1690391421442, 0.46507843540212, 0.80583742008519, 1
  b = 0.048762470494526, 0, 0, 0.074056039214241, -0.063734948641566, 0.066176440928164, 0.26858341160214, 0.38235390433111, 0.18230311782496, 0.041499564246416
10_4_8_C2D1_kernel3_walk_from_rust_59feddb6ec
  c = 0, 0.53484579227256, 0.49414435549656, 0.68835106767832, 0.12819211329947, 0.36193563872452, 0.59168972555955, 0.5087378883739, 0.87167220282941, 1
  b = 0.037732358602527, 0, 0, 0.090172223798306, 0.19869444650014, 0.25443721586619, 0.20818105659986, -0.02363611406303, 0.19640266960256, 0.038016143093447
10_5_8_C2D1_kernel3_walk_from_rust_7e5b31ea81
  c = 0, 0.10292537293219, 0.32918453207232, 0.48075341582374, 0.14505859333873, 0.27016662356239, 0.60440797330721, 0.79396642844145, 0.89190478316572, 1
  b = 0.04474582090071, 0, 0, 0.26377405835055, 0.20153744989413, 0.092150203881996, 0.078642012875364, 0.17947806434907, 0.098475542224371, 0.041196847523816
10_5_8_C2D1_kernel3_walk_from_rust_bc0028c0e3
  c = 0, 0.07262597029119, 0.3279767047436, 0.4791863818103, 0.1454770386807, 0.26810216775443, 0.60408118861698, 0.79467346951768, 0.89325617270286, 1
  b = 0.044845416854585, 0, 0, 0.26411025715288, 0.20198882433402, 0.089603401273555, 0.080332921871157, 0.1818915720173, 0.096167253422004, 0.041060353074503
11_7_8_tied_nodes_eb8f9ca028
  c = 0, 0.39255544068322, 0.58883316102483, 0.88324974153724, 0.44233888059727, 0.14450161496123, 0.62146376047598, 0.17351996104235, 0.76210831418916, 0.14450161496089, 1
  b = 0.045505177113695, 0, 0, 0.14384158073403, 0.27815810792023, 0.086518469951385, 0.10704729027229, 0.12241358008228, 0.13695802679385, 0.040084322283792, 0.039473444848457
11_8_8_tied_nodes_ecb3342dd3
  c = 0, 0.44716632634915, 0.67074948952373, 1.0061242342856, 0.3496874339361, 0.1554233753542, 0.28355779369149, 0.57908846606433, 0.7840994549027, 0.57908846606908, 1
  b = 0.042302380406311, 0, 0, -0.41778969270633, 0.4565226493275, 0.28412601771963, -0.28103359362775, 0.57624424214944, 0.24385778573117, -0.41709995015328, 0.51287016115331
```

## Appendix C. Fine-grid slopes of the "alg only" methods

Last measured slopes for the three referee problems (exp-entropy, Hénon–Heiles, non-separable 4D). Expected: local q+1, global q.

| method | expected local / global | exp-entropy | Hénon–Heiles | non-separable 4D |
|---|---|--:|--:|--:|
| `7_2_7_deformed_C2D1_family_a0fe5f5c25` | 8 / 7 | 8.00 / 7.00 | 8.00 / 7.00 | 8.00 / 6.98 |
| `7_2_7_deformed_C2D1_family_d7c1ef70c3` | 8 / 7 | 8.00 / 7.00 | 8.00 / 7.00 | 8.00 / 6.99 |
| `7_2_7_deformed_C2D1_family_e151a91078` | 8 / 7 | 7.65 / 7.03 | 8.19 / 4.48 | 8.42 / 7.33 |
| `8_3_7_plainLM_f0fae4efc4` | 8 / 7 | 8.00 / 7.00 | 8.00 / 7.00 | 7.99 / 7.00 |
| `8_4_7_C2D1_kernel3_family_335930614b` | 8 / 7 | 8.00 / 7.00 | 8.00 / 7.00 | 8.00 / 7.00 |
| `8_5_7_C2D1_family_2a8f08ae2b` | 8 / 7 | 8.00 / 7.00 | 8.00 / 7.00 | 7.99 / 7.00 |
| `8_5_7_C2D1_family_da3203112c` | 8 / 7 | 8.00 / 7.00 | 8.00 / 7.00 | 7.99 / 7.00 |
| `8_5_7_C2D1_kernel2_family_dcb5d83b6b` | 8 / 7 | 8.00 / 7.00 | 8.00 / 7.00 | 8.00 / 7.00 |
| `8_5_7_C2D1_kernel3_family_b7be8e7810` | 8 / 7 | 7.98 / 7.00 | 8.00 / 7.10 | 8.00 / 7.00 |
| `9_6_7_C2D1_kernel3_stability_minmaxgauge_fcad785ecd` | 8 / 7 | 8.00 / 7.00 | 8.00 / 7.00 | 7.99 / 7.00 |
| `8_2_8_deformed_C2D1_reg_3cfe47a4c8` | 9 / 8 | 9.00 / 7.99 | 9.00 / 7.97 | 9.00 / 8.00 |
| `8_2_8_deformed_C2D1_reg_8fe95e9111` | 9 / 8 | 9.00 / 9.20 | 9.00 / 7.95 | 9.00 / 8.00 |
| `8_2_8_deformed_C2D1_reg_ae37265033` | 9 / 8 | 9.00 / 8.01 | 9.00 / 7.98 | 9.00 / 8.00 |
| `8_2_8_deformed_C2D1_reg_d36717b7ae` | 9 / 8 | 9.00 / 8.77 | 9.00 / 7.98 | 9.00 / 8.00 |
| `10_4_8_C2D1_kernel3_fitness_837f2a0e87` | 9 / 8 | 9.00 / 7.96 | 8.94 / 7.84 | 9.00 / 8.00 |
| `10_4_8_C2D1_kernel3_posweights_2da80cbb67` | 9 / 8 | 9.00 / 7.93 | 9.00 / 8.55 | 9.00 / 8.00 |
| `10_4_8_C2D1_kernel3_reduced_own_a7c3d92b0b` | 9 / 8 | 9.00 / 7.96 | 9.00 / 8.06 | 9.00 / 7.97 |
| `10_4_8_C2D1_kernel3_smallmax_8a39a5f3b3` | 9 / 8 | 9.00 / 8.00 | 9.00 / 7.97 | 9.00 / 8.05 |
| `10_4_8_C2D1_kernel3_walk_from_rust_59feddb6ec` | 9 / 8 | 9.00 / 7.98 | 9.00 / 8.01 | 9.00 / 8.00 |
| `11_8_8_tied_nodes_ecb3342dd3` | 9 / 8 | 8.99 / 8.04 | 9.00 / 8.00 | 9.01 / 8.00 |

`7_2_7_deformed_C2D1_family_e151a91078` with one step of size h = 2⁻⁴ … 2⁻²⁶ and 120 digits (slope between consecutive values h and h/4; expected limit 8):

| problem | from 2^−4 | from 2^−6 | from 2^−8 | from 2^−10 | from 2^−12 | from 2^−14 | from 2^−16 | from 2^−18 | from 2^−20 | from 2^−22 | from 2^−24 |
|---|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| exp-entropy | 9.1755 | 9.2923 | 9.3331 | 7.2576 | 7.8931 | 7.9756 | 7.994 | 7.9985 | 7.9996 | 7.9999 | 8.0 |
| Hénon–Heiles | 9.2991 | 8.9549 | 8.5947 | 8.2592 | 8.0812 | 8.0217 | 8.0055 | 8.0014 | 8.0003 | 8.0001 | 8.0001 |
| non-separable 4D | 9.0186 | 8.9558 | 8.7974 | 8.5006 | 8.2073 | 8.0627 | 8.0166 | 8.0042 | 8.0011 | 8.0003 | 8.0 |

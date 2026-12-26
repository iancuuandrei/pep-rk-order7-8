# Algebraic structure of explicit PEP Runge–Kutta methods (q = 7 and q = 8)

Island Opus-Algebra, PEP-RK Discovery Arena. Built <<DATE>> by `make_report.py` from `report_template.md` and the
log files; all large tables are generated, not copied. Referee SHA-256 lock at build time: **<<LOCK>>**.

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
| PEP(7,3,7), PEP(7,4,7), PEP(9,4,8) | **not found**, by this or any other island. The <<NEARN>> stored files (<<NEARLOW>> with residual below 1e-8) are not methods | none known | sections 3.8, 7 and 9 |
| outside the arena: 5, 6 or 8 evaluations of f and one product f′(y₀)f(y₀), orders (4,7), (4,7), (4,8) | **found**; not explicit RK methods | 0, 5, 8 | limit c₂ → 0 of the deformed pair (Theorem 11, section 3.8) |

κ is the index of the last invisible stage (section 5.3). For C(2)+D(1) methods the dimension includes the free parameter c₂; κ=3 methods have one
more free parameter, c₃ (Theorem 10), which is not counted. Section 10.3 explains how the dimensions were determined [N].

`results/raw/algebra/` holds <<NFILES>> methods. All of them have the claimed orders exactly, with referee residual at most
<<MAXRES>> in 80-digit arithmetic. <<NCERT>> pass the complete referee gate. The other <<NALG>> pass its algebraic part but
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
   s−1 evaluations of f and one Jacobian–vector product (Theorem 11). <<NEARLIM>> of the <<NEARN>> files that the islands stored for these targets are such approximations. <<NEARLOW>> of the <<NEARN>> have a residual below 1e-8, and none is a method (section 9.3).

### 0.3 Limits of these statements

* A search without hits does not prove that a method does not exist. Section 9.5 lists the strata that were not searched.
* The methods are numerical certificates (60-digit coefficients, residual ~1e-60, clear rank gap of the regularised Jacobian),
  not interval-arithmetic existence proofs. Exact rational methods are available only for PEP(4,2,5) (a one-parameter family) and PEP(5,2,6) (one method), section 3.5.
* Collapse counts are quad-precision ranks. Every rank decision has a spectral gap above <<MINGAP>>.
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

<<TABLE_NET>>

### 2.3 Independent equations that survive (lin)

<<TABLE_LIN>>

The task asked for at most 28 equations for PEP7 and at most 55 for PEP8. C(2)+D(1) reaches 13 to 19 and 30 to 41. The free parameters shrink at the same time, and the
next table shows what is left.

### 2.4 Naive dimension of the solution set (dim − lin)

<<TABLE_DML>>

‡ infeasible for p ≥ 3, because one of the surviving equations is c₂ = 0 (section 3.3). "impossible": no admissible point exists (proof in 7.1). "–": not computed; the kernel conditions
differ from class to class, so these rows are given for examples only. Appendix A contains codim, dim, zero, lin, jac and the spectral gaps for every row.

### 2.5 Reading the tables

* C(2) alone and D(1) alone do not preserve enough of the energy-preserving structure to pay for themselves at q=7. Together they do, because
  the trees with a pendant path collapse only when both the row relation (Ac) and the column relation (Aᵀb) are available (Theorem 2).
* The rows for the deformed pair with p ≥ 3 show the largest net gain, but they are **infeasible**: one of the surviving equations is c₂ = 0
  (section 3.3). The pair belongs to p = 2:

<<TABLE_P2>>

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

<<EXAMPLE_627>>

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
This is the case for (7,3,7), (7,4,7) and (9,4,8); section 9.3 shows that <<NEARLIM>> of the <<NEARN>> files stored for these targets are of this kind.

**The class.** For c₂ → 0 the deformed pair becomes C(2)+D(1) with c_s = 1:

    d_i = c_i²/2 − Σ_{3≤j<i} a_ij c_j,       a′_i1 = c_i − Σ_{3≤j<i} a_ij                               (i = 3..s−1)
    b′₁ + Σ b_i = 1,   e + Σ b_i c_i = 1/2,   Σ b_i c_i^{k−1} = 1/k  (k = 3..min(s,q))                  (sums over i ≥ 3)
    a_sj = [b_j(1−c_j) − Σ_{j<i<s} b_i a_ij]/b_s  (j ≥ 3)
    d_s  = [e − Σ_{3≤i<s} b_i d_i]/b_s,      a′_s1 = [b′₁ − 2e − Σ_{3≤i<s} b_i a′_i1]/b_s

Free are c₃..c_{s−1} and a_ij (3 ≤ j < i ≤ s−1), one unknown less than in 3.4, with the same remaining equations of 4.1. The product satisfies C(2) by itself (its φ vanishes on [[•]] and on [•,•]), so no stage has to be invisible
and no weight has to vanish. C(2), D(1) and the quadrature conditions give classical order at least 4, instead of 2 for the deformed pair with c₂ ≠ 0.

<<JVP_TABLE>>

All of these are roots with residual below 1e-50, C(2) and D(1) hold to 1e-57 (`tmp/jvp_limit.py`, `tmp/jvp_checks.py`). The slopes come from an independent test without B-series: Hénon–Heiles, 50 digits, exact product (`tmp/jvp_integrate.py`). Over a fixed time the
solution error has slope 4.00 and the energy error 7.00 for q = 7; for q = 8 the energy slope is still falling towards 8 (8.24 at h = 1/128). The free parameters of two methods (the formulas above give the rest):

<<JVP_EXAMPLES>>

The product f′(y₀)f(y₀) is one directional derivative (forward-mode differentiation). These are not explicit RK methods, the referee does not cover them, and they are **not** counted as solutions of the arena targets. All coefficients with 60 digits:
`logs/jvp_six.jsonl`, `logs/jvp_7_3_7.jsonl`, `logs/jvp_7_4_7.jsonl`, `logs/jvp_9_4_8.jsonl` (order: 0, a′₃₁, d₃, a′₄₁, d₄, a₄₃, …, b′₁, e, b₃, …).

**Does a family of explicit methods start at the limit?** [N] Let F(c₂;X) be the residual in the variables of Theorem 11. Roots with c₂ → 0 and bounded X can only approach a limit root X₀ at which ∂F/∂c₂ lies in the range of ∂F/∂X. The violation R(X₀) of this condition was
minimised over the limit family, starting from these limit roots (`tmp/jvp_branch.py`).

* (7,3,7): 36 of 109 starts reach the same zero, c₃..c₆ = 0.216164, 0.341911, 0.698822, 0.869633. There dR has full rank 5, but the second-order condition fails: the smallest residual is 0.00613·c₂² + O(c₂³) (60 digits, `tmp/jvp_second.py`). No family starts there.
* (7,4,7): no zero. The smallest value is 2.8e-6 (24 of 57 starts); smaller values occur only for c₃ → 0, the next degeneration of the same kind.
<<JVP_BRANCH_948>>

So the near-misses do not lead to explicit methods at any point that was reached.

---

## 4. The surviving equations (defect calculus)

### 4.1 Direct form, valid for every method with quadrature order q

d = Ac², e = Ac³, g = Ac⁴, h = Ac⁵. q=6 uses the first two, q=7 the first five, q=8 all fourteen. Together with quadrature they are the complete PEP system
in the deformed class; for classical C(2)+D(1) the conditions of 5.3 are added. (`explicit.py`; at all stored methods they vanish to <<EXPLICITMAX>>.)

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

*Checks [N].* <<GAUGE1>> changes of c₂ and <<GAUGE2>> random changes of (c₂,c₃) on the stored methods: no order changed. Census of all islands, roots with b₂ = b₃ = 0, D(1) and C(2) on rows ≥ 4:

<<TABLE_NF>>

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

**This is the structure of PEP(8,6,7).** That target does not appear in C(2)+D(1) numerically (0 hits in 392,000 starts), but <<N867>> roots found by the C++ and homotopy islands exist. In 332 of them stage 8 is tied to a visible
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

<<TABLE_EXP>>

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

<<TABLE_CHART>>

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

<<SURVEY>>
PEP(12,5,8) exists trivially: add two unused stages to a PEP(10,5,8).

**The files stored for (7,3,7), (7,4,7) and (9,4,8).** <<NEARLOW>> of the <<NEARN>> files have a residual below 1e-8, the threshold given in the task, but none of them is a method [N]:

* All <<NEARN>> were polished in quad precision without any structure (300 iterations, `tmp/near_misses.py`). None converged; the smallest residual (2-norm) is <<NEARMIN>>. As a control, 30 certified methods of (8,3,7), (8,4,7), (8,2,8), (10,4,8) were perturbed by a relative 1e-4 and
  treated in the same way: the 14 methods with q = 7 returned to 1e-31 or better within 13 iterations, the 16 with q = 8 (double roots, slow convergence) reached values between 1e-12 and 3e-20.
* All have a small c₂ (|c₂| between <<NEARC2>> after polishing). In the variables of Theorem 11, <<NEARLIM>> of them lead to an exact root of the limit system at c₂ = 0: they approximate methods with one Jacobian–vector product.
* The other two, `long948_9_4_8_c2d1_000029_hit` and `…_000030_hit` (Rust), have the same shape (c₂ = 8.3e-4 and 3.5e-4), but their limit runs creep towards larger coefficients and stop at 2e-8 to 6e-8 without a root. Polishing leaves 4.7e-7 and 9.9e-8, so they are not methods either.

### 9.4 Structural census of all stored roots (residual < 1e-20)

<<TABLE_CENSUS>>

Classes: *deformed* = section 3. *C2D1-k2* = C(2)+D(1), κ=2. *C2D1-k3* = κ=3 with a_{i2} = 0; *C2D1-k3g* = κ=3 in another gauge (Theorem 10). *tied* = C(2), last stage tied (Theorem 9b).
*tie* = C(2), two earlier stages tied. *dd* = C(2), D(1) violated on ≥ q distinct nodes. *C2-other* = C(2), D(1) violated otherwise (several ties). *none* = C(2) fails at a stage ≥ 3 that is not covered by κ=3.
The two (10,4,8) roots labelled C2D1-k2 have b₃ = 0 and |a_{i2}| ~ 1e-9: they are κ=3 roots whose gauge is almost a_{i2} = 0. The two (8,3,7) roots labelled C2D1-k3 have order (4,7).

**Unstructured roots.** 1,728 roots of (8,3,7), 627 of (8,4,7), 25 of (9,5,7), 37 of (11,4,8) and 10 of (12,4,8) in the column *none* violate C(2) at every stage ≥ 2 and D(1) at (almost) every stage. For classical order p ≤ 4 the unstructured
and the C(2)+D(1) solutions are therefore separate families. No unstructured root is stored for (8,5,7), (8,6,7), (10,4,8) or (10,5,8). The other *none* roots are tied to stage 2, have ties on several stages or have κ = 4.

Tied last stages: check of Theorem 9 on up to ten roots per target.

<<TABLE_TIED>>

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

### 10.1 All <<NFILES>> methods

Files: `results/raw/algebra/PEP_<s>_<p>_<q>_<strategy>_<hash>.json` with 60-digit A and b. The values below are recomputed from the stored strings by `inventory.py`.
*residual* = largest absolute value over all classical conditions up to p and PEP conditions up to q (80 digits). *I/s, R/s* = imaginary and real stability interval per stage.
*dim* = dimension of the family (section 10.3). *gate* = `referee.oracle.certify_candidate`: "pass" or "alg only". *fitness* = arena composite fitness.

<<TABLE_INV>>

Best arena fitness per target: <<BESTFIT>>.

### 10.2 The <<NALG>> methods marked "alg only"

They satisfy every algebraic condition to <<MAXRES>>, but the empirical test measures slopes at moderate step sizes, where higher-order terms or cancellation still matter. All of them were re-measured on finer grids
(one step down to h = 1/4096, global error with 32 to 1024 steps, 60-digit arithmetic, `fine_slopes.py`). For 19 of the <<NALG>> methods the one-step slope reaches q+1 within 0.06 in all three problems. The global slope is within 0.2 of q
in most cases; for a few method/problem pairs it is still 8.5 to 9.2 instead of 8, because the leading coefficient of the global error is small or changes sign (Appendix C).

**`7_2_7_deformed_C2D1_family_e151a91078`** needs much smaller steps. The order-8 equations of section 4.1 are violated by only 7.7e-10 (1.6e-8 to 6.2e-6 for the other four (7,2,7) methods), so for h above about 1e-3 the h⁹ term dominates and the
slope is close to 9. With h down to 2⁻²⁶ and 120 digits all three one-step slopes converge to 8.000 (`small_h_slopes.py`). The PEP order is therefore exactly 7, as claimed, but in practice the method behaves like one of order 8. This also explains why it has the
highest fitness: it lies within 0.0043 (max norm) of the best stationary point of the PEP(7,2,8) residual (6.6e-11, section 9.2), which is not a root (`tmp/dist728.py`).

### 10.3 How the family dimensions were determined [N]

* *Regularised system.* `true_dim.py` computes the null space of the system with the extra unknowns y (5.1) at the stored root (60-digit Jacobian, double-precision SVD, gaps of at least 9e5) and projects it to (A,b). For <<NDIMMP>> methods this was
  repeated with 75-digit pivoting (gap above 1e35, `true_dim_mp.py`), with the same result.
* *Upper bound.* The nullity of the structured system without y (75 digits, `tmp/plain_dim.py`) equals the listed dimension for every q = 7 and both s = 11 methods (for the regauged `fcad785ecd` it is 8 = 7 + 1, because there c₃ is free as well). The same holds for
  the <<NFOREIGN>> foreign roots whose dimension is quoted in this report (`tmp/plain_dim_foreign.py`). For (8,2,8), (10,4,8) and (10,5,8) it is larger by k = 1, 2, 2, as explained in 8.5.
* *Existence.* For the <<NINTEG>> methods of (8,3,7), (8,2,8), (10,p,8) and (11,p,8), five random displacements in the null space were continued to new roots with 70 digits. All five converged for every method (`tmp/integrable.py`; displacements of 1e-3 and 1e-4, and for the badly scaled
  `2da80cbb67` 1e-4 to 1e-8). For the other <<NCOUNTED>> methods the upper bound equals the count of the chart (3.4, 8.5), so near the stored root the solution set is a smooth manifold of the listed dimension.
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

<<APPENDIX_A>>

## Appendix B. Nodes and weights of all candidates

<<APPENDIX_B>>

## Appendix C. Fine-grid slopes of the "alg only" methods

Last measured slopes for the three referee problems (exp-entropy, Hénon–Heiles, non-separable 4D). Expected: local q+1, global q.

<<APPENDIX_C>>

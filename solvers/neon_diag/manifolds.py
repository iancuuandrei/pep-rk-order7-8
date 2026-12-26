"""
Exact simplifying-assumption manifold generators and tangent-space analyzers
for PEP(s, p, q) Runge-Kutta methods over exact finite-field F_P arithmetic
(zero floating-point conditioning ambiguity).

Manifold catalog supported:
  - Unconstrained
  - Q(q)                         : sum_i b_i c_i^{k-1} = 1/k, k=1..q
  - C(2)                         : sum_{j<i} a_{ij} c_j = c_i^2/2 (i>=3), b_2 = 0
  - C(2)_nob2                    : sum_{j<i} a_{ij} c_j = c_i^2/2 (i>=3), b_2 free
  - C(2)_col2                    : C(2) + a_{i,2}=0 (i>=4), b_2 = b_3 = 0
  - C(3)                         : C(2) + sum_{j<i} a_{ij} c_j^2 = c_i^3/3 (i>=4), b_2=b_3=0
  - C(3)_strong                  : C(3) + a_{i,2}=0 (i>=4) [forces c_3=(2/3)c_4]
  - D(1)                         : sum_{i>j} b_i a_{ij} = b_j(1 - c_j) (all j; c_s=1)
  - D(2)                         : sum_{i>j} b_i c_i a_{ij} = 0.5 b_j(1 - c_j^2) (all j; c_s=1)
  - D(1)+D(2)_strict             : BOTH D(1) and D(2) for all j [PROVABLY EMPTY for explicit RK]
  - D(1)+D(2)_skip2              : D(1) (all j) + D(2) skipping j=1, s-1 (0-based 0, s-2)
  - C(2)+D(1), C(2)_col2+D(1), C(3)+D(1), C(3)_strong+D(1)
  - C(2)+D(2), C(3)+D(2)
  - SymQuad+D(1)                 : c_{s+1-i}=1-c_i, b_{s+1-i}=b_i, D(1)
  - SymQuad+C(2)+D(1)            : SymQuad + C(2) (forces b_2=b_{s-1}=0) + D(1)
  - 2N                           : Williamson low-storage (dim = 2s - 1)
  - 3S*                          : Ketcheson low-storage (dim = 4s - 6)
  - Plus EVERY simplifying assumption paired with "+Q(q)" (automatically implied by PEP!).
"""

from __future__ import annotations

import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np

ARENA_ROOT = Path(__file__).resolve().parents[2]
if str(ARENA_ROOT) not in sys.path:
    sys.path.insert(0, str(ARENA_ROOT))

from solvers.neon_diag.exact_fp import (  # noqa: E402
    DEFAULT_PRIME,
    eval_residual_and_jacobian_fp,
    fp_matmul,
    fp_nullspace,
    fp_rank,
    fp_rref,
    fp_solve_linear_generic,
    modinv,
)

PRIME_ALT = 100000039  # verified prime == 3 (mod 4)


def _fp_poly_mul(a: List[int], b: List[int], P: int) -> List[int]:
    res = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        for j, bj in enumerate(b):
            res[i + j] = (res[i + j] + ai * bj) % P
    return res


def _fp_poly_integral_01(coeffs: List[int], P: int, shift_power: int = 0) -> int:
    acc = 0
    for k, ck in enumerate(coeffs):
        acc = (acc + ck * modinv(k + shift_power + 1, P)) % P
    return acc


def _fp_sqrt(a: int, P: int) -> Optional[int]:
    """Square root mod P (requires P == 3 mod 4)."""
    assert P % 4 == 3, f"Prime P={P} must satisfy P == 3 (mod 4)"
    a %= P
    if a == 0:
        return 0
    r = pow(a, (P + 1) // 4, P)
    return r if (r * r) % P == a else None


def _generate_quad_fp(
    s: int,
    q_ord: int,
    rng: np.random.Generator,
    P: int = DEFAULT_PRIME,
    fix_cs_one: bool = False,
    zero_b_idxs: Sequence[int] = (),
    sym_quad: bool = False,
    c2_eq_two_thirds_c3: bool = False,
    compat_eqs: Sequence[str] = (),
) -> Optional[Tuple[np.ndarray, np.ndarray]]:
    zero_set = set(zero_b_idxs)
    if sym_quad:
        fix_cs_one = True
        for k in list(zero_set):
            zero_set.add(s - 1 - k)

    if sym_quad:
        half = (s + 1) // 2
        active_orbits = [i for i in range(half) if i not in zero_set]
        mid = (s - 1) // 2 if (s % 2 == 1) else -1
        n_q_even = (q_ord + 1) // 2 if q_ord > 0 else 0

        for _attempt in range(250):
            c = np.zeros(s, dtype=np.int64)
            c[0] = 0
            c[s - 1] = 1
            if mid >= 0:
                c[mid] = modinv(2, P)
            free_node_orbits = [i for i in range(1, half) if i != mid]
            for i in free_node_orbits:
                val = int(rng.integers(2, P - 2))
                c[i] = val
                c[s - 1 - i] = (1 - val) % P
            if len(set(int(v) for v in c)) < s:
                continue

            if q_ord == 0:
                rows, rhs = [], []

                def orbit_vec(power: int) -> np.ndarray:
                    v = np.zeros(len(active_orbits), dtype=np.int64)
                    for idx_o, oi in enumerate(active_orbits):
                        if oi == s - 1 - oi:
                            v[idx_o] = pow(int(c[oi]), power, P)
                        else:
                            v[idx_o] = (
                                pow(int(c[oi]), power, P) + pow(int(c[s - 1 - oi]), power, P)
                            ) % P
                    return v

                m0, m1, m2, m3, m4 = [orbit_vec(k) for k in range(5)]
                for tag in compat_eqs:
                    if tag == "D1":
                        rows.append((2 * m1 - m0) % P); rhs.append(0)
                    elif tag == "D2":
                        rows.append((3 * m2 - m0) % P); rhs.append(0)
                    elif tag == "C2D1":
                        rows.append((3 * m2 - 2 * m1) % P); rhs.append(0)
                    elif tag == "C2D2":
                        rows.append((2 * m3 - m1) % P); rhs.append(0)
                    elif tag == "C3D1":
                        rows.append((4 * m3 - 3 * m2) % P); rhs.append(0)
                    elif tag == "C3D2":
                        rows.append((5 * m4 - 3 * m2) % P); rhs.append(0)
                if not rows:
                    b_orb = rng.integers(1, P - 1, size=len(active_orbits), dtype=np.int64)
                else:
                    b_orb = fp_solve_linear_generic(
                        np.array(rows, dtype=np.int64), np.array(rhs, dtype=np.int64), rng, P
                    )
                    if b_orb is None or np.all(b_orb == 0):
                        continue
            else:
                deficit = n_q_even - len(active_orbits)
                if deficit > 1:
                    return None
                if deficit == 1:
                    active_free = [oi for oi in active_orbits if oi != 0 and oi != mid]
                    if not active_free:
                        return None
                    solve_oi = active_free[-1]
                    fixed_ois = [oi for oi in active_orbits if oi != solve_oi]
                    inv2 = modinv(2, P)
                    ys_fixed = [pow((int(c[oi]) - inv2) % P, 2, P) for oi in fixed_ois]
                    om = [1]
                    for yj in ys_fixed:
                        om = _fp_poly_mul(om, [(-yj) % P, 1], P)

                    def eval_lin(poly_y: List[int], shift: int = 0) -> int:
                        acc = 0
                        for m_idx, coef in enumerate(poly_y):
                            mm = m_idx + shift
                            mom = modinv((2 * mm + 1) * pow(4, mm, P) % P, P)
                            acc = (acc + coef * mom) % P
                        return acc

                    den = eval_lin(om, 0)
                    if den == 0:
                        continue
                    y_sol = (eval_lin(om, 1) * modinv(den, P)) % P
                    rt = _fp_sqrt(y_sol, P)
                    if rt is None:
                        continue
                    c_val = (inv2 + rt) % P
                    c[solve_oi] = c_val
                    c[s - 1 - solve_oi] = (1 - c_val) % P
                    if len(set(int(v) for v in c)) < s:
                        continue

                M = np.zeros((q_ord, len(active_orbits)), dtype=np.int64)
                rhs = np.zeros(q_ord, dtype=np.int64)
                for k in range(1, q_ord + 1):
                    rhs[k - 1] = modinv(k, P)
                    for idx_o, oi in enumerate(active_orbits):
                        if oi == s - 1 - oi:
                            M[k - 1, idx_o] = pow(int(c[oi]), k - 1, P)
                        else:
                            M[k - 1, idx_o] = (
                                pow(int(c[oi]), k - 1, P) + pow(int(c[s - 1 - oi]), k - 1, P)
                            ) % P
                b_orb = fp_solve_linear_generic(M, rhs, rng, P)
                if b_orb is None:
                    continue

            b = np.zeros(s, dtype=np.int64)
            for oi, val in zip(active_orbits, b_orb):
                b[oi] = val
                b[s - 1 - oi] = val
            if any(b[oi] == 0 for oi in active_orbits):
                continue
            return c, b
        return None

    active = [i for i in range(s) if i not in zero_set]
    m_act = len(active)

    for _attempt in range(300):
        c = np.zeros(s, dtype=np.int64)
        c[0] = 0
        if fix_cs_one:
            c[s - 1] = 1
        for i in range(1, s):
            if fix_cs_one and i == s - 1:
                continue
            c[i] = int(rng.integers(2, P - 2))
        if c2_eq_two_thirds_c3:
            c[2] = (2 * modinv(3, P) % P) * int(c[3]) % P

        if q_ord == 0:
            if len(set(int(v) for v in c)) < s:
                continue
            rows, rhs = [], []

            def act_pow(pw: int) -> np.ndarray:
                return np.array([pow(int(c[i]), pw, P) for i in active], dtype=np.int64)

            m0, m1, m2, m3, m4 = [act_pow(k) for k in range(5)]
            for tag in compat_eqs:
                if tag == "D1":
                    rows.append((2 * m1 - m0) % P); rhs.append(0)
                elif tag == "D2":
                    rows.append((3 * m2 - m0) % P); rhs.append(0)
                elif tag == "C2D1":
                    rows.append((3 * m2 - 2 * m1) % P); rhs.append(0)
                elif tag == "C2D2":
                    rows.append((2 * m3 - m1) % P); rhs.append(0)
                elif tag == "C3D1":
                    rows.append((4 * m3 - 3 * m2) % P); rhs.append(0)
                elif tag == "C3D2":
                    rows.append((5 * m4 - 3 * m2) % P); rhs.append(0)
            if not rows:
                b_act = rng.integers(1, P - 1, size=m_act, dtype=np.int64)
            else:
                b_act = fp_solve_linear_generic(
                    np.array(rows, dtype=np.int64), np.array(rhs, dtype=np.int64), rng, P
                )
                if b_act is None or np.all(b_act == 0):
                    continue
        else:
            deficit = q_ord - m_act
            free_active = [i for i in active if i != 0 and not (fix_cs_one and i == s - 1)]
            if c2_eq_two_thirds_c3 and 3 in free_active:
                free_active = [i for i in free_active if i != 3] + [3]
            if deficit > len(free_active):
                return None
            if deficit == 1:
                solve_i = free_active[0]
                fixed_act = [i for i in active if i != solve_i]
                om = [1]
                for fi in fixed_act:
                    om = _fp_poly_mul(om, [(-int(c[fi])) % P, 1], P)
                den = _fp_poly_integral_01(om, P, 0)
                if den == 0:
                    continue
                c[solve_i] = (_fp_poly_integral_01(om, P, 1) * modinv(den, P)) % P
                if c2_eq_two_thirds_c3 and solve_i == 3:
                    c[2] = (2 * modinv(3, P) % P) * int(c[3]) % P
            elif deficit == 2:
                s1, s2 = free_active[0], free_active[1]
                fixed_act = [i for i in active if i not in (s1, s2)]
                om = [1]
                for fi in fixed_act:
                    om = _fp_poly_mul(om, [(-int(c[fi])) % P, 1], P)
                I0 = _fp_poly_integral_01(om, P, 0)
                I1 = _fp_poly_integral_01(om, P, 1)
                I2 = _fp_poly_integral_01(om, P, 2)
                I3 = _fp_poly_integral_01(om, P, 3)
                det = (I0 * I2 - I1 * I1) % P
                if det == 0:
                    continue
                inv_det = modinv(det, P)
                p0 = ((-I2 * I2 + I1 * I3) % P) * inv_det % P
                p1 = ((-I0 * I3 + I1 * I2) % P) * inv_det % P
                disc = (p1 * p1 - 4 * p0) % P
                rt = _fp_sqrt(disc, P)
                if rt is None:
                    continue
                inv2 = modinv(2, P)
                c[s1] = ((-p1 + rt) % P) * inv2 % P
                c[s2] = ((-p1 - rt) % P) * inv2 % P
                if c2_eq_two_thirds_c3 and (s1 == 3 or s2 == 3):
                    c[2] = (2 * modinv(3, P) % P) * int(c[3]) % P
            elif deficit > 2:
                return None

            if len(set(int(v) for v in c)) < s:
                continue
            M = np.zeros((q_ord, m_act), dtype=np.int64)
            rhs = np.zeros(q_ord, dtype=np.int64)
            for k in range(1, q_ord + 1):
                rhs[k - 1] = modinv(k, P)
                for idx_a, ai in enumerate(active):
                    M[k - 1, idx_a] = pow(int(c[ai]), k - 1, P)
            b_act = fp_solve_linear_generic(M, rhs, rng, P)
            if b_act is None:
                continue

        b = np.zeros(s, dtype=np.int64)
        for ai, val in zip(active, b_act):
            b[ai] = val
        if any(b[ai] == 0 for ai in active):
            continue
        return c, b
    return None


def _solve_A_given_cb_fp(
    c: np.ndarray,
    b: np.ndarray,
    rng: np.random.Generator,
    P: int = DEFAULT_PRIME,
    use_c2: bool = False,
    use_c3: bool = False,
    zero_col1_from: Optional[int] = None,
    use_d1: bool = False,
    use_d2: bool = False,
    d2_skip: Optional[Tuple[int, ...]] = None,
) -> Optional[np.ndarray]:
    s = len(b)
    nA = s * (s - 1) // 2
    idx_map: Dict[Tuple[int, int], int] = {}
    idx = 0
    for i in range(1, s):
        for j in range(i):
            idx_map[(i, j)] = idx
            idx += 1

    rows: List[np.ndarray] = []
    rhs: List[int] = []
    inv2 = modinv(2, P)
    inv3 = modinv(3, P)

    for i in range(1, s):
        row = np.zeros(nA, dtype=np.int64)
        for j in range(i):
            row[idx_map[(i, j)]] = 1
        rows.append(row)
        rhs.append(int(c[i]) % P)

    if use_c2 or use_c3:
        for i in range(2, s):
            row = np.zeros(nA, dtype=np.int64)
            for j in range(i):
                row[idx_map[(i, j)]] = int(c[j]) % P
            rows.append(row)
            rhs.append((pow(int(c[i]), 2, P) * inv2) % P)

    if use_c3:
        for i in range(3, s):
            row = np.zeros(nA, dtype=np.int64)
            for j in range(i):
                row[idx_map[(i, j)]] = pow(int(c[j]), 2, P)
            rows.append(row)
            rhs.append((pow(int(c[i]), 3, P) * inv3) % P)

    if zero_col1_from is not None:
        for i in range(zero_col1_from, s):
            row = np.zeros(nA, dtype=np.int64)
            row[idx_map[(i, 1)]] = 1
            rows.append(row)
            rhs.append(0)

    if use_d1:
        for j in range(s):
            row = np.zeros(nA, dtype=np.int64)
            for i in range(j + 1, s):
                row[idx_map[(i, j)]] = int(b[i]) % P
            rows.append(row)
            rhs.append((int(b[j]) * ((1 - int(c[j])) % P)) % P)

    if use_d2 or d2_skip is not None:
        skip_set = set()
        if d2_skip is not None:
            for k in d2_skip:
                skip_set.add(k if k >= 0 else s + k)
        for j in range(s):
            if j in skip_set:
                continue
            row = np.zeros(nA, dtype=np.int64)
            for i in range(j + 1, s):
                row[idx_map[(i, j)]] = (int(b[i]) * int(c[i])) % P
            rows.append(row)
            rhs.append((inv2 * int(b[j]) % P) * ((1 - pow(int(c[j]), 2, P)) % P) % P)

    a_sol = fp_solve_linear_generic(
        np.array(rows, dtype=np.int64), np.array(rhs, dtype=np.int64), rng, P
    )
    if a_sol is None:
        return None
    return np.concatenate([a_sol, b.astype(np.int64) % P])


def eval_constraints_and_jacobian_fp(
    x: np.ndarray,
    s: int,
    spec: Dict[str, Any],
    P: int = DEFAULT_PRIME,
) -> Tuple[np.ndarray, np.ndarray]:
    n_vars = s * (s + 1) // 2
    xv = np.array(x, dtype=np.int64) % P
    A = np.zeros((s, s), dtype=np.int64)
    dA_idx = np.full((s, s), -1, dtype=np.int32)
    idx = 0
    for i in range(1, s):
        for j in range(i):
            A[i, j] = xv[idx]
            dA_idx[i, j] = idx
            idx += 1
    b = xv[idx : idx + s].copy()
    b_off = idx
    c = np.sum(A, axis=1) % P

    inv2 = modinv(2, P)
    inv3 = modinv(3, P)

    g_vals: List[int] = []
    J_rows: List[np.ndarray] = []

    def add_c_grad(row: np.ndarray, i_stage: int, coeff: int) -> None:
        coeff %= P
        if coeff == 0 or i_stage == 0:
            return
        for m in range(i_stage):
            col = dA_idx[i_stage, m]
            row[col] = (row[col] + coeff) % P

    q_ord = spec.get("q_ord", 0)
    for k in range(1, q_ord + 1):
        val = (-modinv(k, P)) % P
        row = np.zeros(n_vars, dtype=np.int64)
        for i in range(s):
            ckm1 = pow(int(c[i]), k - 1, P)
            val = (val + int(b[i]) * ckm1) % P
            row[b_off + i] = (row[b_off + i] + ckm1) % P
            if k >= 2:
                ckm2 = pow(int(c[i]), k - 2, P)
                add_c_grad(row, i, ((k - 1) * int(b[i]) % P) * ckm2)
        g_vals.append(val)
        J_rows.append(row)

    if spec.get("use_c2") or spec.get("use_c3"):
        for i in range(2, s):
            val = (-inv2 * pow(int(c[i]), 2, P)) % P
            row = np.zeros(n_vars, dtype=np.int64)
            add_c_grad(row, i, -int(c[i]))
            for j in range(i):
                val = (val + int(A[i, j]) * int(c[j])) % P
                row[dA_idx[i, j]] = (row[dA_idx[i, j]] + int(c[j])) % P
                add_c_grad(row, j, int(A[i, j]))
            g_vals.append(val)
            J_rows.append(row)

    if spec.get("use_c3"):
        for i in range(3, s):
            val = (-inv3 * pow(int(c[i]), 3, P)) % P
            row = np.zeros(n_vars, dtype=np.int64)
            add_c_grad(row, i, -pow(int(c[i]), 2, P))
            for j in range(i):
                cj2 = pow(int(c[j]), 2, P)
                val = (val + int(A[i, j]) * cj2) % P
                row[dA_idx[i, j]] = (row[dA_idx[i, j]] + cj2) % P
                add_c_grad(row, j, 2 * int(A[i, j]) * int(c[j]))
            g_vals.append(val)
            J_rows.append(row)

    zero_col1_from = spec.get("zero_col1_from")
    if zero_col1_from is not None:
        for i in range(zero_col1_from, s):
            row = np.zeros(n_vars, dtype=np.int64)
            row[dA_idx[i, 1]] = 1
            g_vals.append(int(A[i, 1]) % P)
            J_rows.append(row)

    for k in spec.get("zero_b_idxs", ()):
        row = np.zeros(n_vars, dtype=np.int64)
        row[b_off + k] = 1
        g_vals.append(int(b[k]) % P)
        J_rows.append(row)

    if spec.get("use_d1"):
        for j in range(s):
            val = (-int(b[j]) * ((1 - int(c[j])) % P)) % P
            row = np.zeros(n_vars, dtype=np.int64)
            row[b_off + j] = (row[b_off + j] - (1 - int(c[j]))) % P
            add_c_grad(row, j, int(b[j]))
            for i in range(j + 1, s):
                val = (val + int(b[i]) * int(A[i, j])) % P
                row[b_off + i] = (row[b_off + i] + int(A[i, j])) % P
                row[dA_idx[i, j]] = (row[dA_idx[i, j]] + int(b[i])) % P
            g_vals.append(val)
            J_rows.append(row)

    if spec.get("use_d2") or spec.get("d2_skip") is not None:
        skip_set = set()
        if spec.get("d2_skip") is not None:
            for k in spec["d2_skip"]:
                skip_set.add(k if k >= 0 else s + k)
        for j in range(s):
            if j in skip_set:
                continue
            cj2 = pow(int(c[j]), 2, P)
            val = (-inv2 * int(b[j]) % P) * ((1 - cj2) % P) % P
            row = np.zeros(n_vars, dtype=np.int64)
            row[b_off + j] = (row[b_off + j] - (inv2 * ((1 - cj2) % P) % P)) % P
            add_c_grad(row, j, int(b[j]) * int(c[j]))
            for i in range(j + 1, s):
                val = (val + (int(b[i]) * int(c[i]) % P) * int(A[i, j])) % P
                row[b_off + i] = (row[b_off + i] + int(c[i]) * int(A[i, j])) % P
                row[dA_idx[i, j]] = (row[dA_idx[i, j]] + int(b[i]) * int(c[i])) % P
                add_c_grad(row, i, int(b[i]) * int(A[i, j]))
            g_vals.append(val)
            J_rows.append(row)

    if spec.get("sym_quad"):
        for i in range((s + 1) // 2):
            j = s - 1 - i
            row = np.zeros(n_vars, dtype=np.int64)
            val = (int(c[i]) + int(c[j]) - 1) % P
            add_c_grad(row, i, 1)
            add_c_grad(row, j, 1)
            g_vals.append(val)
            J_rows.append(row)
        for i in range(s // 2):
            j = s - 1 - i
            row = np.zeros(n_vars, dtype=np.int64)
            val = (int(b[i]) - int(b[j])) % P
            row[b_off + i] = (row[b_off + i] + 1) % P
            row[b_off + j] = (row[b_off + j] - 1) % P
            g_vals.append(val)
            J_rows.append(row)

    if not g_vals:
        return np.zeros(0, dtype=np.int64), np.zeros((0, n_vars), dtype=np.int64)
    return np.array(g_vals, dtype=np.int64), np.array(J_rows, dtype=np.int64)


def eval_2N_and_tangent_fp(
    s: int, rng: np.random.Generator, P: int = DEFAULT_PRIME
) -> Tuple[np.ndarray, np.ndarray]:
    n_theta = 2 * s - 1
    theta = rng.integers(2, P - 2, size=n_theta, dtype=np.int64)
    beta = theta[:s]
    alpha = np.concatenate([[0], theta[s:]])

    A = np.zeros((s, s), dtype=np.int64)
    dA = np.zeros((s, s, n_theta), dtype=np.int64)
    W = np.zeros(s, dtype=np.int64)
    dW = np.zeros((s, n_theta), dtype=np.int64)
    cur = np.zeros(s, dtype=np.int64)
    dcur = np.zeros((s, n_theta), dtype=np.int64)

    for i in range(s):
        if i == 0:
            W[:] = 0
            dW[:, :] = 0
            W[0] = 1
        else:
            ai = int(alpha[i])
            dW = (ai * dW) % P
            dW[:, s + i - 1] = (dW[:, s + i - 1] + W) % P
            W = (ai * W) % P
            W[i] = 1
        bi = int(beta[i])
        dcur = (dcur + bi * dW) % P
        dcur[:, i] = (dcur[:, i] + W) % P
        cur = (cur + bi * W) % P
        if i + 1 < s:
            A[i + 1, :] = cur
            dA[i + 1, :, :] = dcur
        else:
            b = cur.copy()
            db = dcur.copy()

    x_list, J_rows = [], []
    for i in range(1, s):
        for j in range(i):
            x_list.append(int(A[i, j]))
            J_rows.append(dA[i, j])
    for i in range(s):
        x_list.append(int(b[i]))
        J_rows.append(db[i])
    x = np.array(x_list, dtype=np.int64)
    J_param = np.array(J_rows, dtype=np.int64)
    R, _ = fp_rref(J_param.T, P)
    return x, R.T


def eval_3Sstar_and_tangent_fp(
    s: int, rng: np.random.Generator, P: int = DEFAULT_PRIME
) -> Tuple[np.ndarray, np.ndarray]:
    n_theta = 4 * s
    theta = rng.integers(2, P - 2, size=n_theta, dtype=np.int64)
    beta = theta[0:s]
    g1 = theta[s : 2 * s]
    g2 = theta[2 * s : 3 * s]
    delta = theta[3 * s : 4 * s]

    A = np.zeros((s, s), dtype=np.int64)
    dA = np.zeros((s, s, n_theta), dtype=np.int64)
    W = np.zeros(s, dtype=np.int64)
    dW = np.zeros((s, n_theta), dtype=np.int64)
    cur = np.zeros(s, dtype=np.int64)
    dcur = np.zeros((s, n_theta), dtype=np.int64)

    for i in range(s):
        di = int(delta[i])
        dW = (dW + di * dcur) % P
        dW[:, 3 * s + i] = (dW[:, 3 * s + i] + cur) % P
        W = (W + di * cur) % P

        g1i, g2i, bi = int(g1[i]), int(g2[i]), int(beta[i])
        dnxt = (g1i * dcur + g2i * dW) % P
        dnxt[:, s + i] = (dnxt[:, s + i] + cur) % P
        dnxt[:, 2 * s + i] = (dnxt[:, 2 * s + i] + W) % P
        dnxt[i, i] = (dnxt[i, i] + 1) % P
        nxt = (g1i * cur + g2i * W) % P
        nxt[i] = (nxt[i] + bi) % P

        cur = nxt
        dcur = dnxt
        if i + 1 < s:
            A[i + 1, :] = cur
            dA[i + 1, :, :] = dcur
        else:
            b = cur.copy()
            db = dcur.copy()

    x_list, J_rows = [], []
    for i in range(1, s):
        for j in range(i):
            x_list.append(int(A[i, j]))
            J_rows.append(dA[i, j])
    for i in range(s):
        x_list.append(int(b[i]))
        J_rows.append(db[i])
    x = np.array(x_list, dtype=np.int64)
    J_param = np.array(J_rows, dtype=np.int64)
    R, _ = fp_rref(J_param.T, P)
    return x, R.T


def get_manifold_catalog(q: int) -> List[Tuple[str, Dict[str, Any]]]:
    """
    Complete curated catalog of ansatz manifolds for PEP(s, p, q),
    including all requested simplifying assumptions (both standalone and
    paired with the mandatory Q(q) quadrature manifold) plus the newly
    discovered Butcher column-zeroing goldmine manifolds C(2)_col2 and C(3)_strong.
    """
    return [
        ("Unconstrained", {}),
        (f"Q({q})", {"q_ord": q}),
        ("C(2)", {"use_c2": True, "zero_b_idxs": (1,)}),
        (f"C(2)+Q({q})", {"use_c2": True, "zero_b_idxs": (1,), "q_ord": q}),
        ("C(2)_nob2", {"use_c2": True}),
        (f"C(2)_nob2+Q({q})", {"use_c2": True, "q_ord": q}),
        (f"C(2)_col2+Q({q})", {"use_c2": True, "zero_col1_from": 3, "zero_b_idxs": (1, 2), "q_ord": q}),
        ("C(3)", {"use_c3": True, "zero_b_idxs": (1, 2)}),
        (f"C(3)+Q({q})", {"use_c3": True, "zero_b_idxs": (1, 2), "q_ord": q}),
        (f"C(3)_strong+Q({q})", {"use_c3": True, "zero_col1_from": 3, "zero_b_idxs": (1, 2), "c2_eq_23_c3": True, "q_ord": q}),
        ("D(1)", {"use_d1": True, "compat_eqs": ("D1",)}),
        (f"D(1)+Q({q})", {"use_d1": True, "q_ord": q}),
        ("D(2)", {"use_d2": True, "compat_eqs": ("D2",)}),
        (f"D(2)+Q({q})", {"use_d2": True, "q_ord": q}),
        (f"D(1)+D(2)_skip2+Q({q})", {"use_d1": True, "d2_skip": (0, -2), "q_ord": q}),
        ("C(2)+D(1)", {"use_c2": True, "zero_b_idxs": (1,), "use_d1": True, "compat_eqs": ("D1", "C2D1")}),
        (f"C(2)+D(1)+Q({q})", {"use_c2": True, "zero_b_idxs": (1,), "use_d1": True, "q_ord": q}),
        (f"C(2)_col2+D(1)+Q({q})", {"use_c2": True, "zero_col1_from": 3, "zero_b_idxs": (1, 2), "use_d1": True, "q_ord": q}),
        ("C(3)+D(1)", {"use_c3": True, "zero_b_idxs": (1, 2), "use_d1": True, "compat_eqs": ("D1", "C2D1", "C3D1")}),
        (f"C(3)+D(1)+Q({q})", {"use_c3": True, "zero_b_idxs": (1, 2), "use_d1": True, "q_ord": q}),
        (f"C(3)_strong+D(1)+Q({q})", {"use_c3": True, "zero_col1_from": 3, "zero_b_idxs": (1, 2), "c2_eq_23_c3": True, "use_d1": True, "q_ord": q}),
        ("C(2)+D(2)", {"use_c2": True, "zero_b_idxs": (1,), "use_d2": True, "compat_eqs": ("D2", "C2D2")}),
        (f"C(2)+D(2)+Q({q})", {"use_c2": True, "zero_b_idxs": (1,), "use_d2": True, "q_ord": q}),
        ("C(3)+D(2)", {"use_c3": True, "zero_b_idxs": (1, 2), "use_d2": True, "compat_eqs": ("D2", "C2D2", "C3D2")}),
        (f"C(3)+D(2)+Q({q})", {"use_c3": True, "zero_b_idxs": (1, 2), "use_d2": True, "q_ord": q}),
        ("SymQuad+D(1)", {"sym_quad": True, "use_d1": True, "compat_eqs": ("D1",)}),
        (f"SymQuad+D(1)+Q({q})", {"sym_quad": True, "use_d1": True, "q_ord": q}),
        (f"SymQuad+C(2)+D(1)+Q({q})", {"sym_quad": True, "use_c2": True, "zero_b_idxs": (1,), "use_d1": True, "q_ord": q}),
        (f"SymQuad+C(2)_col2+D(1)+Q({q})", {"sym_quad": True, "use_c2": True, "zero_col1_from": 3, "zero_b_idxs": (1, 2), "use_d1": True, "q_ord": q}),
        ("2N", {"parametric": "2N"}),
        ("3S*", {"parametric": "3S*"}),
    ]


def sample_point_and_tangent_fp(
    s: int,
    spec: Dict[str, Any],
    rng: np.random.Generator,
    P: int = DEFAULT_PRIME,
) -> Optional[Tuple[np.ndarray, np.ndarray]]:
    n_vars = s * (s + 1) // 2
    if not spec:
        x = rng.integers(2, P - 2, size=n_vars, dtype=np.int64)
        return x, np.eye(n_vars, dtype=np.int64)

    param = spec.get("parametric")
    if param == "2N":
        return eval_2N_and_tangent_fp(s, rng, P)
    if param == "3S*":
        return eval_3Sstar_and_tangent_fp(s, rng, P)

    fix_cs_one = bool(
        spec.get("use_d1")
        or spec.get("use_d2")
        or (spec.get("d2_skip") is not None)
        or spec.get("sym_quad")
    )
    zero_b_idxs = list(spec.get("zero_b_idxs", ()))
    if spec.get("sym_quad"):
        for k in list(zero_b_idxs):
            if (s - 1 - k) not in zero_b_idxs:
                zero_b_idxs.append(s - 1 - k)
    spec_eff = dict(spec)
    spec_eff["zero_b_idxs"] = tuple(sorted(set(zero_b_idxs)))

    for _try in range(40):
        cb = _generate_quad_fp(
            s=s,
            q_ord=spec_eff.get("q_ord", 0),
            rng=rng,
            P=P,
            fix_cs_one=fix_cs_one,
            zero_b_idxs=spec_eff["zero_b_idxs"],
            sym_quad=bool(spec_eff.get("sym_quad")),
            c2_eq_two_thirds_c3=bool(spec_eff.get("c2_eq_23_c3")),
            compat_eqs=spec_eff.get("compat_eqs", ()),
        )
        if cb is None:
            return None
        c, b = cb
        x = _solve_A_given_cb_fp(
            c=c,
            b=b,
            rng=rng,
            P=P,
            use_c2=bool(spec_eff.get("use_c2")),
            use_c3=bool(spec_eff.get("use_c3")),
            zero_col1_from=spec_eff.get("zero_col1_from"),
            use_d1=bool(spec_eff.get("use_d1")),
            use_d2=bool(spec_eff.get("use_d2")),
            d2_skip=spec_eff.get("d2_skip"),
        )
        if x is None:
            continue
        g, Jg = eval_constraints_and_jacobian_fp(x, s, spec_eff, P)
        if not np.all(g == 0):
            raise RuntimeError(f"Constraint violation in F_P! spec={spec_eff}")
        T = fp_nullspace(Jg, P)
        return x, T
    return None


def analyze_manifold_fp(
    s: int,
    p: int,
    q: int,
    spec: Dict[str, Any],
    seed: int = 100,
    P: int = DEFAULT_PRIME,
    extract_basis: bool = False,
) -> Dict[str, Any]:
    results = []
    basis_eq_indices: Optional[List[int]] = None
    all_syz_zero_preserving: Optional[bool] = None

    for k in range(2):
        rng = np.random.default_rng(seed + 997 * k)
        pt = sample_point_and_tangent_fp(s, spec, rng, P)
        if pt is None:
            return {"feasible": False}
        x, T = pt
        dim_M = int(T.shape[1])
        r, J = eval_residual_and_jacobian_fp(x, s, p, q, P)
        n_eqs = len(r)
        zero_idxs = [int(i) for i in range(n_eqs) if r[i] == 0]
        surv_idxs = [int(i) for i in range(n_eqs) if r[i] != 0]
        JT_all = fp_matmul(J, T, P)
        JT_surv = JT_all[surv_idxs] if surv_idxs else np.zeros((0, dim_M), dtype=np.int64)
        rank_all = fp_rank(JT_all, P)
        rank_surv = fp_rank(JT_surv, P)

        if k == 0 and surv_idxs:
            # Check if every left-null syzygy is zero-preserving: rk([JT_surv, r_surv]) == rk(JT_surv)
            aug = np.column_stack([JT_surv, r[surv_idxs]])
            rk_aug = fp_rank(aug, P)
            all_syz_zero_preserving = (rk_aug == rank_surv)
            if extract_basis:
                _, pivs = fp_rref(JT_surv.T, P)
                basis_eq_indices = [surv_idxs[pi] for pi in pivs]

        results.append(
            {
                "dim_M": dim_M,
                "n_eqs": n_eqs,
                "zero_idxs": zero_idxs,
                "surv_idxs": surv_idxs,
                "rank_all": rank_all,
                "rank_surv": rank_surv,
            }
        )

    zero_set = sorted(set(results[0]["zero_idxs"]) & set(results[1]["zero_idxs"]))
    dim_M = max(results[0]["dim_M"], results[1]["dim_M"])
    rank_all = max(results[0]["rank_all"], results[1]["rank_all"])
    rank_surv = max(results[0]["rank_surv"], results[1]["rank_surv"])
    n_eqs = results[0]["n_eqs"]
    n_zero = len(zero_set)
    n_surv = n_eqs - n_zero
    n_vars = s * (s + 1) // 2

    out: Dict[str, Any] = {
        "feasible": True,
        "n_vars_ambient": n_vars,
        "num_active_constraints": n_vars - dim_M,
        "dim_manifold": dim_M,
        "n_eqs": n_eqs,
        "num_identically_zero_eqs": n_zero,
        "zero_eq_indices": zero_set,
        "num_surviving_eqs": n_surv,
        "rank_all_on_TM": rank_all,
        "rank_surviving_on_TM": rank_surv,
        "all_syzygies_zero_preserving": all_syz_zero_preserving,
        "consistent_across_2_seeds": (
            results[0]["dim_M"] == results[1]["dim_M"]
            and results[0]["rank_surv"] == results[1]["rank_surv"]
            and len(results[0]["zero_idxs"]) == len(results[1]["zero_idxs"])
        ),
    }
    if basis_eq_indices is not None:
        out["independent_surviving_eq_basis"] = basis_eq_indices
    return out


def verify_constraint_jacobian_exact_fp() -> None:
    """
    Verify exactness of analytic J_g(x) in eval_constraints_and_jacobian_fp via exact
    polynomial directional-derivative check over F_P:
      g(x + t*v) = g(x) + t*(J_g @ v) + t^2*a_2 + ... + t^d*a_d.
    Using Lagrange differentiation at t = 0 over d+1 points t = 0..8 checks degree <= 8 EXACTLY!
    """
    P = DEFAULT_PRIME
    rng = np.random.default_rng(2026)
    s = 7
    n_vars = s * (s + 1) // 2
    x = rng.integers(2, P - 2, size=n_vars, dtype=np.int64)
    v = rng.integers(2, P - 2, size=n_vars, dtype=np.int64)
    full_spec = {
        "q_ord": 8,
        "use_c2": True,
        "use_c3": True,
        "zero_col1_from": 3,
        "zero_b_idxs": (1, 2),
        "use_d1": True,
        "use_d2": True,
        "sym_quad": True,
    }
    g0, Jg = eval_constraints_and_jacobian_fp(x, s, full_spec, P)
    Jv_analytic = (Jg @ v) % P

    # Exact polynomial derivative at t=0 via Newton finite differences over t = 0, 1, ..., 8
    deg = 8
    gs = [g0]
    for t in range(1, deg + 1):
        gt, _ = eval_constraints_and_jacobian_fp((x + t * v) % P, s, full_spec, P)
        gs.append(gt)
    # Forward differences Delta^k g(0)
    diffs = [g.copy() for g in gs]
    deriv = np.zeros_like(g0)
    for k in range(1, deg + 1):
        new_diffs = []
        for i in range(len(diffs) - 1):
            new_diffs.append((diffs[i + 1] - diffs[i]) % P)
        diffs = new_diffs
        # Derivative at t=0 of Newton series sum_{k>=1} Delta^k f(0) * binom(t, k) is sum_{k>=1} (-1)^{k-1}/k * Delta^k f(0)
        sign = 1 if (k % 2 == 1) else (P - 1)
        coef = (sign * modinv(k, P)) % P
        deriv = (deriv + coef * diffs[0]) % P

    assert np.array_equal(Jv_analytic, deriv), "Exact directional derivative mismatch in J_g!"
    print(f"EXACT F_p constraint Jacobian derivative check PASSED on all {len(g0)} constraint rows (deg<=8)!")


if __name__ == "__main__":
    import math
    def _is_prime(n: int) -> bool:
        for d in range(2, math.isqrt(n) + 1):
            if n % d == 0: return False
        return n > 1
    assert _is_prime(PRIME_ALT) and PRIME_ALT % 4 == 3, f"PRIME_ALT={PRIME_ALT} invalid"
    verify_constraint_jacobian_exact_fp()

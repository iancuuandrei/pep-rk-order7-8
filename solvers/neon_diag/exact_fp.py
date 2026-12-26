"""
Exact finite-field (F_P) B-series forward-mode AD and linear algebra engine
for PEP(s, p, q) Runge-Kutta feasibility, Jacobian rank, and syzygy analysis.

Because all classical order conditions u(tau) - 1/gamma(tau) = 0 and all
unnormalized PEP annihilator conditions sum_i (a_i / sigma_i) * v(tau_i) = 0
are exact polynomials over Q whose denominators divide 8! = 40320, evaluating
over F_P for a prime P ~ 10^8 (with P^2 * 500 < 2^63 - 1 for safe int64)
yields mathematically exact algebraic ranks and zero-identities with zero
floating-point conditioning ambiguity.
"""

from __future__ import annotations

import sys
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np

ARENA_ROOT = Path(__file__).resolve().parents[2]
if str(ARENA_ROOT) not in sys.path:
    sys.path.insert(0, str(ARENA_ROOT))

from arena.polisher import equation_spec  # noqa: E402
from referee.oracle import TABLES  # noqa: E402

DEFAULT_PRIME = 100000007
SECOND_PRIME = 100000037


def modinv(a: int, P: int = DEFAULT_PRIME) -> int:
    return pow(int(a) % P, P - 2, P)


def fp_rref(M: np.ndarray, P: int = DEFAULT_PRIME) -> Tuple[np.ndarray, List[int]]:
    """Vectorized exact RREF over F_P using int64 arithmetic (safe for P <= 1.5e8)."""
    A = (np.array(M, dtype=np.int64) % P).copy()
    if A.size == 0:
        return A, []
    m, n = A.shape
    pivots: List[int] = []
    r = 0
    for c in range(n):
        if r >= m:
            break
        # Find nonzero pivot in column c, rows >= r
        nz = np.flatnonzero(A[r:, c])
        if len(nz) == 0:
            continue
        piv = r + int(nz[0])
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        inv_pv = modinv(int(A[r, c]), P)
        A[r, c:] = (A[r, c:] * inv_pv) % P
        # Eliminate column c in all other rows
        col = A[:, c].copy()
        col[r] = 0
        nz_rows = np.flatnonzero(col)
        if len(nz_rows) > 0:
            factors = col[nz_rows][:, None]
            A[nz_rows, c:] = (A[nz_rows, c:] - factors * A[r, c:]) % P
        pivots.append(c)
        r += 1
    return A[:r], pivots


def fp_rank(M: np.ndarray, P: int = DEFAULT_PRIME) -> int:
    _, pivots = fp_rref(M, P)
    return len(pivots)


def fp_matmul(A: np.ndarray, B: np.ndarray, P: int = DEFAULT_PRIME, block: int = 256) -> np.ndarray:
    """Overflow-safe exact matrix multiplication (A @ B) % P in int64."""
    A_m = np.asarray(A, dtype=np.int64) % P
    B_m = np.asarray(B, dtype=np.int64) % P
    m, k = A_m.shape
    k2, n = B_m.shape
    assert k == k2
    out = np.zeros((m, n), dtype=np.int64)
    for s0 in range(0, k, block):
        s1 = min(k, s0 + block)
        out = (out + (A_m[:, s0:s1] @ B_m[s0:s1, :]) % P) % P
    return out


def fp_nullspace(M: np.ndarray, P: int = DEFAULT_PRIME) -> np.ndarray:
    """Return basis matrix N of shape (n_cols, nullity) s.t. (M @ N) % P == 0."""
    m, n = M.shape
    if m == 0:
        return np.eye(n, dtype=np.int64)
    R, pivots = fp_rref(M, P)
    piv_set = set(pivots)
    free_cols = [c for c in range(n) if c not in piv_set]
    nullity = len(free_cols)
    if nullity == 0:
        return np.zeros((n, 0), dtype=np.int64)
    N = np.zeros((n, nullity), dtype=np.int64)
    for k, fc in enumerate(free_cols):
        N[fc, k] = 1
        for row_idx, pc in enumerate(pivots):
            N[pc, k] = (-R[row_idx, fc]) % P
    return N


def fp_solve_linear_generic(
    M: np.ndarray,
    rhs: np.ndarray,
    rng: np.random.Generator,
    P: int = DEFAULT_PRIME,
) -> Optional[np.ndarray]:
    """
    Solve M x = rhs (mod P), returning a generic random solution in the affine
    solution space, or None if inconsistent.
    """
    m, n = M.shape
    aug = np.zeros((m, n + 1), dtype=np.int64)
    aug[:, :n] = np.array(M, dtype=np.int64) % P
    aug[:, n] = np.array(rhs, dtype=np.int64) % P
    R, pivots = fp_rref(aug, P)
    if pivots and pivots[-1] == n:
        return None  # Inconsistent!
    piv_set = set(pivots)
    free_cols = [c for c in range(n) if c not in piv_set]
    x = np.zeros(n, dtype=np.int64)
    if free_cols:
        free_vals = rng.integers(1, P - 1, size=len(free_cols), dtype=np.int64)
        for fc, val in zip(free_cols, free_vals):
            x[fc] = val
    for row_idx, pc in enumerate(pivots):
        acc = int(R[row_idx, n])
        if free_cols:
            # sum R[row_idx, fc] * x[fc]
            s_val = int(np.sum((R[row_idx, free_cols] * x[free_cols]) % P) % P)
            acc = (acc - s_val) % P
        x[pc] = acc
    return x


def eval_residual_and_jacobian_fp(
    x: np.ndarray,
    s: int,
    p: int,
    q: int,
    P: int = DEFAULT_PRIME,
) -> Tuple[np.ndarray, np.ndarray]:
    """
    Exact forward-mode AD residual and Jacobian over F_P for PEP(s, p, q).
    Note: PEP rows omit the nonzero scalar factor 1/sqrt(norm_sq), which preserves
    exact zeros, exact linear dependencies, and exact rank.
    """
    n_vars = s * (s + 1) // 2
    assert len(x) == n_vars
    xv = np.array(x, dtype=np.int64) % P

    trees = TABLES["trees"]
    mod_terms = TABLES["mod_eq_terms"]
    n_trees = sum(1 for t in trees if t["order"] <= q)

    A = np.zeros((s, s), dtype=np.int64)
    dA_idx = np.full((s, s), -1, dtype=np.int32)
    idx = 0
    for i in range(1, s):
        for j in range(i):
            A[i, j] = xv[idx]
            dA_idx[i, j] = idx
            idx += 1
    b = xv[idx : idx + s].copy()
    b_offset = idx

    phi = np.zeros((n_trees, s), dtype=np.int64)
    dphi = np.zeros((n_trees, s, n_vars), dtype=np.int64)
    Aphi = np.zeros((n_trees, s), dtype=np.int64)
    dAphi = np.zeros((n_trees, s, n_vars), dtype=np.int64)
    u = np.zeros(n_trees, dtype=np.int64)
    du = np.zeros((n_trees, n_vars), dtype=np.int64)

    for ti in range(n_trees):
        mults = trees[ti]["child_mults"]
        if not mults:
            phi_t = np.ones(s, dtype=np.int64)
            dphi_t = np.zeros((s, n_vars), dtype=np.int64)
        else:
            k_len = len(mults)
            facs = []
            dfacs = []
            for c_idx, pw in mults:
                ap = Aphi[c_idx]
                dap = dAphi[c_idx]
                if pw == 1:
                    facs.append(ap)
                    dfacs.append(dap)
                else:
                    # Compute ap^(pw-1) and ap^pw mod P safely
                    ap_pm1 = np.ones(s, dtype=np.int64)
                    for _ in range(pw - 1):
                        ap_pm1 = (ap_pm1 * ap) % P
                    ap_p = (ap_pm1 * ap) % P
                    facs.append(ap_p)
                    scale = (pw * ap_pm1) % P
                    dfacs.append((scale[:, None] * dap) % P)
            phi_t = np.ones(s, dtype=np.int64)
            for f in facs:
                phi_t = (phi_t * f) % P
            dphi_t = np.zeros((s, n_vars), dtype=np.int64)
            for k in range(k_len):
                other = np.ones(s, dtype=np.int64)
                for m in range(k_len):
                    if m != k:
                        other = (other * facs[m]) % P
                dphi_t = (dphi_t + (other[:, None] * dfacs[k]) % P) % P

        phi[ti] = phi_t
        dphi[ti] = dphi_t

        # Aphi = (A @ phi_t) % P; safe since s * P^2 < 2^63 for s <= 500
        ap_t = (A @ phi_t) % P
        dap_t = np.einsum("ij,jv->iv", A, dphi_t) % P
        for i in range(1, s):
            for j in range(i):
                dap_t[i, dA_idx[i, j]] = (dap_t[i, dA_idx[i, j]] + phi_t[j]) % P
        Aphi[ti] = ap_t
        dAphi[ti] = dap_t

        u[ti] = int((b @ phi_t) % P)
        du_t = (b @ dphi_t) % P
        du_t[b_offset : b_offset + s] = (du_t[b_offset : b_offset + s] + phi_t) % P
        du[ti] = du_t

    v = np.zeros(n_trees, dtype=np.int64)
    dv = np.zeros((n_trees, n_vars), dtype=np.int64)
    v[0] = u[0]
    dv[0] = du[0]
    for ti in range(1, n_trees):
        acc = 0
        dacc = np.zeros(n_vars, dtype=np.int64)
        for term in mod_terms[ti]:
            c_fp = (int(term["num"]) % P) * modinv(int(term["den"]), P) % P
            facs = term["factors"]
            m_len = len(facs)
            fvals = []
            dfvals = []
            for tj, pw in facs:
                vt = int(v[tj])
                if pw == 1:
                    fvals.append(vt)
                    dfvals.append(dv[tj])
                else:
                    vp_m1 = pow(vt, pw - 1, P)
                    vp = (vp_m1 * vt) % P
                    fvals.append(vp)
                    scale = (pw * vp_m1) % P
                    dfvals.append((scale * dv[tj]) % P)
            prod_val = c_fp
            for fv in fvals:
                prod_val = (prod_val * fv) % P
            acc = (acc + prod_val) % P
            for k in range(m_len):
                other = c_fp
                for m in range(m_len):
                    if m != k:
                        other = (other * fvals[m]) % P
                dacc = (dacc + (other * dfvals[k]) % P) % P
        v[ti] = (u[ti] - acc) % P
        dv[ti] = (du[ti] - dacc) % P

    eqs = equation_spec(p, q)
    m_eq = len(eqs)
    res = np.zeros(m_eq, dtype=np.int64)
    J = np.zeros((m_eq, n_vars), dtype=np.int64)

    for row_i, eq in enumerate(eqs):
        if eq["kind"] == "classical":
            ti = eq["tree_idx"]
            res[row_i] = (u[ti] - modinv(eq["gamma"], P)) % P
            J[row_i] = du[ti]
        else:
            r_val = 0
            j_vec = np.zeros(n_vars, dtype=np.int64)
            for ti, coeff in eq["w_sparse"]:
                w = ((int(coeff) % P) * modinv(trees[ti]["sigma"], P)) % P
                r_val = (r_val + w * int(v[ti])) % P
                j_vec = (j_vec + (w * dv[ti]) % P) % P
            res[row_i] = r_val
            J[row_i] = j_vec

    return res, J


if __name__ == "__main__":
    # Self-test: verify exact PEP(4,2,5) rational method gives EXACT 0 residual mod P,
    # and matches float64 Jacobian directional derivatives on an integer point!
    from fractions import Fraction
    from referee.published_methods import PUBLISHED_METHODS
    from arena.polisher import pack_tableau, eval_residual_and_jacobian_f64

    m = PUBLISHED_METHODS["PEP(4,2,5)"]
    s, p, q = m["s"], m["p"], m["q"]
    x_rat = [Fraction(v) for v in pack_tableau(m["A"], m["b"])]
    x_fp = np.array([(f.numerator % DEFAULT_PRIME) * modinv(f.denominator) % DEFAULT_PRIME for f in x_rat], dtype=np.int64)
    r_fp, J_fp = eval_residual_and_jacobian_fp(x_fp, s, p, q)
    assert np.all(r_fp == 0), f"Expected exact zero residual on PEP(4,2,5), got {r_fp}"
    rk = fp_rank(J_fp)
    print(f"Self-test 1 PASS: PEP(4,2,5) exact F_p residual == 0, exact rank@sol = {rk} (expected 8)")

    # Self-test 2: small integer point vs float64 Jacobian
    rng = np.random.default_rng(0)
    s2, p2, q2 = 6, 3, 6
    x_int = rng.integers(-2, 3, size=s2*(s2+1)//2)
    r64, J64 = eval_residual_and_jacobian_f64(x_int.astype(np.float64), s2, p2, q2)
    rfp, Jfp = eval_residual_and_jacobian_fp(x_int, s2, p2, q2)
    # Check classical rows match exactly mod P (when multiplied by gamma!)
    eqs = equation_spec(p2, q2)
    for i, eq in enumerate(eqs):
        if eq["kind"] == "classical":
            g = eq["gamma"]
            lhs = int(round(r64[i] * g)) % DEFAULT_PRIME
            rhs = (int(rfp[i]) * g) % DEFAULT_PRIME
            assert lhs == rhs, f"Mismatch on eq {i}: {lhs} != {rhs}"
            for j in range(len(x_int)):
                j_lhs = int(round(J64[i, j])) % DEFAULT_PRIME
                j_rhs = int(Jfp[i, j]) % DEFAULT_PRIME
                assert j_lhs == j_rhs, f"J mismatch ({i},{j}): {j_lhs} != {j_rhs}"
    print(f"Self-test 2 PASS: exact F_p matches float64 bit-for-bit on integer point (rank={fp_rank(Jfp)})!")

"""
256-bit (mpmath) Analytical-Jacobian Gauss-Newton / Levenberg-Marquardt Polisher
and Exact SVD Obstruction Diagnostics for PEP(s, p, q) Runge-Kutta methods.

Uses exact forward-mode dual-number differentiation over the Referee's precompiled
tables_order8.json DAG so residuals and Jacobians match referee/oracle.py bit-for-bit.
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import mpmath as mp
import numpy as np

ARENA_ROOT = Path(__file__).resolve().parent.parent
if str(ARENA_ROOT) not in sys.path:
    sys.path.insert(0, str(ARENA_ROOT))

from referee.oracle import TABLES, certify_candidate, verify_lock  # noqa: E402


def pack_tableau(A: Sequence[Sequence[Any]], b: Sequence[Any]) -> List[Any]:
    """Pack strictly lower-triangular A and b into 1D vector of length s*(s+1)/2."""
    s = len(b)
    x = []
    for i in range(1, s):
        for j in range(i):
            x.append(A[i][j])
    for i in range(s):
        x.append(b[i])
    return x


def unpack_tableau(x: Sequence[Any], s: int, zero: Any = 0.0) -> Tuple[List[List[Any]], List[Any]]:
    """Unpack 1D vector of length s*(s+1)/2 into strictly lower A (s x s) and b (s,)."""
    A = [[zero for _ in range(s)] for _ in range(s)]
    idx = 0
    for i in range(1, s):
        for j in range(i):
            A[i][j] = x[idx]
            idx += 1
    b = [x[idx + i] for i in range(s)]
    return A, b


def equation_spec(p: int, q: int) -> List[Dict[str, Any]]:
    """
    Build the exact ordered list of residual equations for PEP(s, p, q):
      - All classical conditions for orders 1..p: u[tau] - 1/gamma[tau] = 0
      - All PEP annihilator conditions for orders (p+1)..q:
        (1 / ||a||_2) * sum_i (a_i / sigma[tau_i]) * v[tau_i] = 0
    """
    trees = TABLES["trees"]
    eqs: List[Dict[str, Any]] = []
    for r in range(1, p + 1):
        for ti in TABLES["order_slices"][str(r)]:
            eqs.append(
                {
                    "kind": "classical",
                    "order": r,
                    "tree_idx": ti,
                    "label": f"CL(r={r},{trees[ti]['butcher']})",
                    "gamma": trees[ti]["gamma"],
                }
            )
    for r in range(p + 1, q + 1):
        ep_r = TABLES["ep_by_order"][str(r)]
        for k, row_info in enumerate(ep_r["annihilator_sparse"]):
            sp = row_info["w_sparse"]
            norm_sq = sum(c * c for _, c in sp)
            terms_desc = "+".join(
                f"{c}*{trees[ti]['butcher']}/{trees[ti]['sigma']}" for ti, c in sp[:3]
            )
            if len(sp) > 3:
                terms_desc += f"+({len(sp)-3} more)"
            eqs.append(
                {
                    "kind": "pep",
                    "order": r,
                    "pep_row": k,
                    "label": f"PEP(r={r},#{k}:{terms_desc})",
                    "w_sparse": sp,
                    "norm_sq": norm_sq,
                }
            )
    return eqs


def eval_residual_and_jacobian_f64(
    x: np.ndarray, s: int, p: int, q: int
) -> Tuple[np.ndarray, np.ndarray]:
    """
    Fast exact analytical residual r (m,) and Jacobian J (m, n) in float64
    via vectorized forward-mode AD over the exact 200-tree DAG.
    """
    n_vars = s * (s + 1) // 2
    assert len(x) == n_vars
    trees = TABLES["trees"]
    mod_terms = TABLES["mod_eq_terms"]
    n_trees = sum(1 for t in trees if t["order"] <= q)

    # Unpack A, b and their derivatives w.r.t. all n_vars simultaneously!
    A = np.zeros((s, s), dtype=np.float64)
    dA_idx = np.full((s, s), -1, dtype=np.int32)
    idx = 0
    for i in range(1, s):
        for j in range(i):
            A[i, j] = x[idx]
            dA_idx[i, j] = idx
            idx += 1
    b = x[idx : idx + s].copy()
    b_offset = idx

    # Forward AD: phi[t]: (s,), dphi[t]: (s, n_vars)
    phi = np.zeros((n_trees, s), dtype=np.float64)
    dphi = np.zeros((n_trees, s, n_vars), dtype=np.float64)
    Aphi = np.zeros((n_trees, s), dtype=np.float64)
    dAphi = np.zeros((n_trees, s, n_vars), dtype=np.float64)
    u = np.zeros(n_trees, dtype=np.float64)
    du = np.zeros((n_trees, n_vars), dtype=np.float64)

    for ti in range(n_trees):
        mults = trees[ti]["child_mults"]
        if not mults:
            phi_t = np.ones(s, dtype=np.float64)
            dphi_t = np.zeros((s, n_vars), dtype=np.float64)
        else:
            # Product rule over child factors f_k = (Aphi[c_k])^pw_k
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
                    facs.append(ap ** pw)
                    dfacs.append((pw * (ap ** (pw - 1)))[:, None] * dap)
            phi_t = np.ones(s, dtype=np.float64)
            for f in facs:
                phi_t = phi_t * f
            dphi_t = np.zeros((s, n_vars), dtype=np.float64)
            for k in range(k_len):
                other = np.ones(s, dtype=np.float64)
                for m in range(k_len):
                    if m != k:
                        other = other * facs[m]
                dphi_t += other[:, None] * dfacs[k]

        phi[ti] = phi_t
        dphi[ti] = dphi_t

        # Aphi = A @ phi_t; d(Aphi)_i = sum_{j<i} (A_ij * dphi_j + phi_j * e_{dA_idx[i,j]})
        ap_t = A @ phi_t
        dap_t = np.einsum("ij,jv->iv", A, dphi_t)
        for i in range(1, s):
            for j in range(i):
                dap_t[i, dA_idx[i, j]] += phi_t[j]
        Aphi[ti] = ap_t
        dAphi[ti] = dap_t

        # u_t = b . phi_t
        u[ti] = float(b @ phi_t)
        du_t = b @ dphi_t
        du_t[b_offset : b_offset + s] += phi_t
        du[ti] = du_t

    # Modified equation v and dv
    v = np.zeros(n_trees, dtype=np.float64)
    dv = np.zeros((n_trees, n_vars), dtype=np.float64)
    v[0] = u[0]
    dv[0] = du[0]
    for ti in range(1, n_trees):
        acc = 0.0
        dacc = np.zeros(n_vars, dtype=np.float64)
        for term in mod_terms[ti]:
            c_rat = term["num"] / term["den"]
            facs = term["factors"]
            # Evaluate monomial prod v[tj]^pw
            m_len = len(facs)
            fvals = []
            dfvals = []
            for tj, pw in facs:
                vt = v[tj]
                if pw == 1:
                    fvals.append(vt)
                    dfvals.append(dv[tj])
                else:
                    fvals.append(vt ** pw)
                    dfvals.append((pw * (vt ** (pw - 1))) * dv[tj])
            prod_val = c_rat
            for fv in fvals:
                prod_val *= fv
            acc += prod_val
            for k in range(m_len):
                other = c_rat
                for m in range(m_len):
                    if m != k:
                        other *= fvals[m]
                dacc += other * dfvals[k]
        v[ti] = u[ti] - acc
        dv[ti] = du[ti] - dacc

    eqs = equation_spec(p, q)
    m_eq = len(eqs)
    res = np.zeros(m_eq, dtype=np.float64)
    J = np.zeros((m_eq, n_vars), dtype=np.float64)

    for row_i, eq in enumerate(eqs):
        if eq["kind"] == "classical":
            ti = eq["tree_idx"]
            res[row_i] = u[ti] - 1.0 / eq["gamma"]
            J[row_i] = du[ti]
        else:
            inv_norm = 1.0 / math.sqrt(eq["norm_sq"])
            r_val = 0.0
            j_vec = np.zeros(n_vars, dtype=np.float64)
            for ti, coeff in eq["w_sparse"]:
                w = (coeff / trees[ti]["sigma"]) * inv_norm
                r_val += w * v[ti]
                j_vec += w * dv[ti]
            res[row_i] = r_val
            J[row_i] = j_vec

    return res, J


def eval_residual_and_jacobian_mp(
    x_mp: Sequence[mp.mpf], s: int, p: int, q: int, dps: int = 80
) -> Tuple[List[mp.mpf], List[List[mp.mpf]]]:
    """
    Exact arbitrary-precision (256-bit+, mpmath dps=80) residual and analytical Jacobian
    via forward-mode AD over the exact 200-tree DAG.
    """
    n_vars = s * (s + 1) // 2
    assert len(x_mp) == n_vars
    trees = TABLES["trees"]
    mod_terms = TABLES["mod_eq_terms"]
    n_trees = sum(1 for t in trees if t["order"] <= q)

    with mp.workdps(dps):
        zero = mp.mpf(0)
        one = mp.mpf(1)
        xv = [mp.mpf(val) for val in x_mp]

        A = [[zero] * s for _ in range(s)]
        dA_idx = [[-1] * s for _ in range(s)]
        idx = 0
        for i in range(1, s):
            for j in range(i):
                A[i][j] = xv[idx]
                dA_idx[i][j] = idx
                idx += 1
        b = xv[idx : idx + s]
        b_off = idx

        Aphi = [[zero] * s for _ in range(n_trees)]
        dAphi = [[[zero] * n_vars for _ in range(s)] for _ in range(n_trees)]
        u = [zero] * n_trees
        du = [[zero] * n_vars for _ in range(n_trees)]

        for ti in range(n_trees):
            mults = trees[ti]["child_mults"]
            if not mults:
                phi_t = [one] * s
                dphi_t = [[zero] * n_vars for _ in range(s)]
            else:
                phi_t = [one] * s
                dphi_t = [[zero] * n_vars for _ in range(s)]
                # Incrementally multiply factors: (P, dP) *= (F, dF)
                for c_idx, pw in mults:
                    ap = Aphi[c_idx]
                    dap = dAphi[c_idx]
                    for i in range(s):
                        if pw == 1:
                            fv = ap[i]
                            dfv = dap[i]
                        else:
                            fv = ap[i] ** pw
                            scale = pw * (ap[i] ** (pw - 1))
                            dfv = [scale * g for g in dap[i]]
                        old_p = phi_t[i]
                        old_dp = dphi_t[i]
                        phi_t[i] = old_p * fv
                        dphi_t[i] = [old_dp[k] * fv + old_p * dfv[k] for k in range(n_vars)]

            # Aphi_t = A @ phi_t
            ap_t = [zero] * s
            dap_t = [[zero] * n_vars for _ in range(s)]
            for i in range(1, s):
                row = A[i]
                ap_t[i] = mp.fsum(row[j] * phi_t[j] for j in range(i))
                drow = [zero] * n_vars
                for j in range(i):
                    aij = row[j]
                    if aij != 0:
                        dpj = dphi_t[j]
                        for k in range(n_vars):
                            if dpj[k] != 0:
                                drow[k] += aij * dpj[k]
                    drow[dA_idx[i][j]] += phi_t[j]
                dap_t[i] = drow
            Aphi[ti] = ap_t
            dAphi[ti] = dap_t

            u[ti] = mp.fsum(b[i] * phi_t[i] for i in range(s))
            du_t = [zero] * n_vars
            for i in range(s):
                bi = b[i]
                if bi != 0:
                    dpi = dphi_t[i]
                    for k in range(n_vars):
                        if dpi[k] != 0:
                            du_t[k] += bi * dpi[k]
                du_t[b_off + i] += phi_t[i]
            du[ti] = du_t

        # Modified equation v and dv
        v = [zero] * n_trees
        dv = [[zero] * n_vars for _ in range(n_trees)]
        v[0] = u[0]
        dv[0] = list(du[0])
        for ti in range(1, n_trees):
            acc = zero
            dacc = [zero] * n_vars
            for term in mod_terms[ti]:
                c_rat = mp.mpf(term["num"]) / mp.mpf(term["den"])
                pval = c_rat
                dpval = [zero] * n_vars
                for tj, pw in term["factors"]:
                    vt = v[tj]
                    dvt = dv[tj]
                    if pw == 1:
                        fv = vt
                        dfv = dvt
                    else:
                        fv = vt ** pw
                        scale = pw * (vt ** (pw - 1))
                        dfv = [scale * g for g in dvt]
                    dpval = [dpval[k] * fv + pval * dfv[k] for k in range(n_vars)]
                    pval = pval * fv
                acc += pval
                for k in range(n_vars):
                    dacc[k] += dpval[k]
            v[ti] = u[ti] - acc
            dv[ti] = [du[ti][k] - dacc[k] for k in range(n_vars)]

        eqs = equation_spec(p, q)
        res = []
        J = []
        for eq in eqs:
            if eq["kind"] == "classical":
                ti = eq["tree_idx"]
                res.append(u[ti] - one / mp.mpf(eq["gamma"]))
                J.append(list(du[ti]))
            else:
                inv_norm = one / mp.sqrt(mp.mpf(eq["norm_sq"]))
                r_val = zero
                j_vec = [zero] * n_vars
                for ti, coeff in eq["w_sparse"]:
                    w = (mp.mpf(coeff) / mp.mpf(trees[ti]["sigma"])) * inv_norm
                    r_val += w * v[ti]
                    dvt = dv[ti]
                    for k in range(n_vars):
                        j_vec[k] += w * dvt[k]
                res.append(r_val)
                J.append(j_vec)

        return res, J


def _compute_svd_mp(J: List[List[mp.mpf]]):
    """
    Exact arbitrary-precision SVD of J (m x n) via mp.svd_r.
    Never squares the condition number — resolves singular/double-root manifolds
    even when s_min ~ 1e-30!
    Returns (U, S, Vt, transposed) where:
      - if m >= n: J = U * diag(S) * Vt, U is (m x n), S has length n, Vt is (n x n)
      - if m <  n: J^T = U * diag(S) * Vt, U is (n x m), S has length m, Vt is (m x m)
                   so J = Vt^T * diag(S) * U^T.
    """
    m = len(J)
    n = len(J[0])
    Jm = mp.matrix(J)
    if m < n:
        U, S, Vt = mp.svd_r(Jm.T)
        return U, S, Vt, True
    U, S, Vt = mp.svd_r(Jm)
    return U, S, Vt, False


def _solve_from_svd_mp(U, S, Vt, transposed: bool, r: List[mp.mpf], lam: mp.mpf) -> List[mp.mpf]:
    """
    Compute Tikhonov-regularized Gauss-Newton step from precomputed SVD of J:
      dx = -V * diag(s_i / (s_i^2 + lam^2)) * U^T * r
    with exact zero-cutoff at 1e-55 * s_max when lam == 0.
    """
    rm = mp.matrix([-v for v in r])
    k_len = len(S)
    s_max = S[0] if k_len > 0 else mp.mpf(0)
    lam2 = lam * lam
    cutoff = s_max * mp.mpf("1e-58")

    if transposed:
        # J = V * S * U^T  (here Vt is V^T (m x m), U is (n x m))
        proj = Vt * rm
        z = mp.matrix(k_len, 1)
        for i in range(k_len):
            si = S[i]
            if si > cutoff:
                z[i] = proj[i] * (si / (si * si + lam2))
        dx_m = U * z
        return [dx_m[i] for i in range(U.rows)]
    else:
        # J = U * S * Vt  (U is (m x n), Vt is (n x n))
        proj = U.T * rm
        z = mp.matrix(k_len, 1)
        for i in range(k_len):
            si = S[i]
            if si > cutoff:
                z[i] = proj[i] * (si / (si * si + lam2))
        dx_m = Vt.T * z
        return [dx_m[i] for i in range(Vt.cols)]


def eval_residual_only_mp(
    x_mp: Sequence[mp.mpf], s: int, p: int, q: int, dps: int = 80
) -> List[mp.mpf]:
    """Fast residual-only evaluation in arbitrary precision (for line search)."""
    trees = TABLES["trees"]
    mod_terms = TABLES["mod_eq_terms"]
    n_trees = sum(1 for t in trees if t["order"] <= q)
    with mp.workdps(dps):
        zero = mp.mpf(0)
        one = mp.mpf(1)
        xv = [mp.mpf(val) for val in x_mp]
        A = [[zero] * s for _ in range(s)]
        idx = 0
        for i in range(1, s):
            for j in range(i):
                A[i][j] = xv[idx]
                idx += 1
        b = xv[idx : idx + s]

        Aphi = [[zero] * s for _ in range(n_trees)]
        u = [zero] * n_trees
        for ti in range(n_trees):
            mults = trees[ti]["child_mults"]
            if not mults:
                phi_t = [one] * s
            else:
                phi_t = [one] * s
                for c_idx, pw in mults:
                    ap = Aphi[c_idx]
                    for i in range(s):
                        phi_t[i] *= ap[i] if pw == 1 else (ap[i] ** pw)
            ap_t = [zero] * s
            for i in range(1, s):
                row = A[i]
                ap_t[i] = mp.fsum(row[j] * phi_t[j] for j in range(i))
            Aphi[ti] = ap_t
            u[ti] = mp.fsum(b[i] * phi_t[i] for i in range(s))

        v = [zero] * n_trees
        v[0] = u[0]
        for ti in range(1, n_trees):
            acc = zero
            for term in mod_terms[ti]:
                pval = mp.mpf(term["num"]) / mp.mpf(term["den"])
                for tj, pw in term["factors"]:
                    pval *= v[tj] if pw == 1 else (v[tj] ** pw)
                acc += pval
            v[ti] = u[ti] - acc

        eqs = equation_spec(p, q)
        res = []
        for eq in eqs:
            if eq["kind"] == "classical":
                ti = eq["tree_idx"]
                res.append(u[ti] - one / mp.mpf(eq["gamma"]))
            else:
                inv_norm = one / mp.sqrt(mp.mpf(eq["norm_sq"]))
                r_val = mp.fsum(
                    (mp.mpf(coeff) / mp.mpf(trees[ti]["sigma"])) * inv_norm * v[ti]
                    for ti, coeff in eq["w_sparse"]
                )
                res.append(r_val)
        return res


def polish_candidate_mp(
    A_init: Sequence[Sequence[Any]],
    b_init: Sequence[Any],
    p: int,
    q: int,
    max_iter: int = 35,
    target_tol: float = 1e-45,
    dps: int = 80,
    verbose: bool = False,
) -> Dict[str, Any]:
    """
    Polish an approximate Butcher tableau (A_init, b_init) in 256-bit+ (dps=80)
    Levenberg-Marquardt / Gauss-Newton with backtracking line search to drive
    residual < 1e-45 (well below 1e-30 gate).
    """
    s = len(b_init)
    with mp.workdps(dps):
        x = [mp.mpf(str(v)) for v in pack_tableau(A_init, b_init)]
        r, J = eval_residual_and_jacobian_mp(x, s, p, q, dps=dps)
        res_max = float(max(abs(val) for val in r))
        res_l2 = mp.sqrt(mp.fsum(val * val for val in r))
        # Adaptive initial SVD damping (lambda, NOT lambda^2!)
        lam = mp.mpf(0)
        history = [{"iter": 0, "res_max": res_max, "res_l2": float(res_l2)}]
        if verbose:
            print(f"  [polish] iter= 0 res_max={res_max:.3e} res_l2={float(res_l2):.3e}")

        for it in range(1, max_iter + 1):
            if res_max <= target_tol:
                break
            U, S, Vt, transp = _compute_svd_mp(J)
            s_max = S[0] if len(S) > 0 else mp.mpf(1)
            # Compute ONE SVD per iteration and cheaply test damping values lambda = 0, small, medium, large!
            lam_trials = [
                mp.mpf(0),
                lam,
                res_l2 * mp.mpf("1e-2"),
                res_l2,
                s_max * mp.mpf("1e-12"),
                s_max * mp.mpf("1e-6"),
                s_max * mp.mpf("1e-3"),
                s_max * mp.mpf("1e-1"),
            ]
            accepted = False
            best_x = None
            best_l2 = res_l2
            best_lam = lam
            for lam_try in lam_trials:
                dx = _solve_from_svd_mp(U, S, Vt, transp, r, lam_try)
                # Always test BOTH sc=1 and sc=2 (exact double-root accelerator!) plus backtracking
                for step_scale in (mp.mpf(1), mp.mpf(2), mp.mpf("0.5"), mp.mpf("0.25"), mp.mpf("0.1")):
                    x_try = [x[k] + step_scale * dx[k] for k in range(len(x))]
                    r_try = eval_residual_only_mp(x_try, s, p, q, dps=dps)
                    l2_try = mp.sqrt(mp.fsum(val * val for val in r_try))
                    if l2_try < best_l2:
                        best_l2 = l2_try
                        best_x = x_try
                        best_lam = lam_try
                        accepted = True
                if accepted and best_l2 < res_l2 * mp.mpf("0.1"):
                    break

            if accepted and best_x is not None:
                x = best_x
                r, J = eval_residual_and_jacobian_mp(x, s, p, q, dps=dps)
                res_l2 = mp.sqrt(mp.fsum(val * val for val in r))
                res_max = float(max(abs(val) for val in r))
                lam = best_lam * mp.mpf("0.2")
                history.append({"iter": it, "res_max": res_max, "res_l2": float(res_l2)})
                if verbose:
                    print(f"  [polish] iter={it:2d} res_max={res_max:.3e} res_l2={float(res_l2):.3e} lam={float(best_lam):.2e}")
            else:
                if verbose:
                    print(f"  [polish] iter={it:2d} stalled at res_max={res_max:.3e}")
                break

        A_mp, b_mp = unpack_tableau(x, s, zero=mp.mpf(0))
        A_str = [[mp.nstr(A_mp[i][j], 55) if j < i else "0" for j in range(s)] for i in range(s)]
        b_str = [mp.nstr(b_mp[i], 55) for i in range(s)]

    return {
        "s": s,
        "p": p,
        "q": q,
        "A": A_str,
        "b": b_str,
        "final_res_max": res_max,
        "final_res_l2": float(res_l2),
        "converged_1e30": res_max <= 1e-30,
        "iterations": len(history) - 1,
        "history": history,
    }


def diagnose_svd_obstruction(
    A_init: Sequence[Sequence[Any]],
    b_init: Sequence[Any],
    p: int,
    q: int,
    top_k: int = 8,
) -> Dict[str, Any]:
    """
    Exact SVD & Jacobian Obstruction Analysis at a candidate/local minimum.
    Identifies:
      - numerical rank of J, singular values, condition number
      - component of residual lying in the left nullspace of J (true geometric obstruction!)
      - which specific classical/PEP equations dominate the obstruction vector
    """
    s = len(b_init)
    x = np.array([float(mp.mpf(str(v))) for v in pack_tableau(A_init, b_init)], dtype=np.float64)
    r, J = eval_residual_and_jacobian_f64(x, s, p, q)
    eqs = equation_spec(p, q)

    U, S, Vt = np.linalg.svd(J, full_matrices=True)
    tol_rank = max(J.shape) * np.finfo(np.float64).eps * (S[0] if len(S) else 1.0) * 1e2
    num_rank = int(np.sum(S > tol_rank))

    # Project r onto range(J) and left-nullspace(J)
    U_range = U[:, :num_rank]
    r_range = U_range @ (U_range.T @ r)
    r_null = r - r_range
    r_norm = float(np.linalg.norm(r))
    null_frac = float(np.linalg.norm(r_null) / r_norm) if r_norm > 0 else 0.0

    # Top blocking equations by |r_null[i]|
    order_idx = np.argsort(-np.abs(r_null))
    top_blockers = []
    for i in order_idx[:top_k]:
        top_blockers.append(
            {
                "eq_idx": int(i),
                "label": eqs[i]["label"],
                "order": eqs[i]["order"],
                "kind": eqs[i]["kind"],
                "residual": float(r[i]),
                "nullspace_component": float(r_null[i]),
            }
        )

    return {
        "s": s,
        "p": p,
        "q": q,
        "n_vars": len(x),
        "n_eqs": len(eqs),
        "jacobian_rank": num_rank,
        "codimension": len(eqs) - num_rank,
        "nullity_vars": len(x) - num_rank,
        "res_l2": r_norm,
        "res_max": float(np.max(np.abs(r))),
        "nullspace_obstruction_norm": float(np.linalg.norm(r_null)),
        "nullspace_obstruction_fraction": null_frac,
        "singular_values_top5": [float(v) for v in S[:5]],
        "singular_values_bot5": [float(v) for v in S[-5:]],
        "top_blocking_equations": top_blockers,
    }


if __name__ == "__main__":
    # Quick self-test: polish 16-digit published PEP(6,3,6) -> < 1e-50 and verify lock!
    from referee.published_methods import PUBLISHED_METHODS

    assert verify_lock(), "Referee SHA-256 lock check failed!"
    m = PUBLISHED_METHODS["PEP(6,3,6)"]
    print("Self-test: Polishing 16-digit published PEP(6,3,6) to 256-bit precision...")
    pol = polish_candidate_mp(m["A"], m["b"], p=3, q=6, max_iter=10, target_tol=1e-50, verbose=True)
    cert = certify_candidate(pol["A"], pol["b"], target_p=3, target_q=6, tol_cert=1e-30, run_empirical=False)
    print(f"Certified PEP(6,3,6) after polish: certified={cert['certified']}, max_cl={cert['max_classical_residual']:.2e}, max_pep={cert['max_pep_residual']:.2e}")
    diag = diagnose_svd_obstruction(pol["A"], pol["b"], p=3, q=7, top_k=5)
    print(f"SVD diagnosis of PEP(6,3,6) lifted to q=7: rank={diag['jacobian_rank']}/{diag['n_eqs']} eqs ({diag['n_vars']} vars), null_frac={diag['nullspace_obstruction_fraction']:.3f}")
    for blk in diag["top_blocking_equations"][:3]:
        print(f"  blocker: {blk['label']} | r={blk['residual']:.3e} | r_null={blk['nullspace_component']:.3e}")

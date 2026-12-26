"""
Island Neon-Feasibility: Complete Exact Jacobian Rank, Syzygy Collapse & Obstruction Mapper
for PEP(s, p, q) Explicit Runge-Kutta Methods.

Executes:
  Task 1: Unconstrained Generic Jacobian Rank Matrix (s=5..13, q in {6,7,8}, p in 2..min(q-1,6))
          with 5 float64 SVD evaluations + exact F_P algebraic rank certification.
  Task 2: Simplifying-Assumption Syzygy Collapse Matrix for:
            - q=7 (p=3,4), s in {7,8,9}
            - q=8 (p=4,5), s in {9,10,11,12}
            - plus asymptotic intrinsic rank (dim_M >> n_eqs), second-prime verification,
              float64 cross-validation on winning manifolds, and bonus high-p / q=6 checks.
  Task 3: Unconstrained scipy.optimize.least_squares (LM + TRF) multi-seed probes on
          PEP(7,3,7) (20 seeds) and PEP(9,4,8) (16 seeds) + exact SVD obstruction tree diagnosis
          via arena.polisher.diagnose_svd_obstruction.

Outputs:
  D:\\pep-rk-arena\\solvers\\neon_diag\\feasibility_matrix.json
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
from scipy.optimize import least_squares

ARENA_ROOT = Path(__file__).resolve().parents[2]
if str(ARENA_ROOT) not in sys.path:
    sys.path.insert(0, str(ARENA_ROOT))

from arena.polisher import (  # noqa: E402
    diagnose_svd_obstruction,
    equation_spec,
    eval_residual_and_jacobian_f64,
    unpack_tableau,
)
from referee.oracle import TABLES, verify_lock  # noqa: E402
from solvers.neon_diag.exact_fp import (  # noqa: E402
    DEFAULT_PRIME,
    eval_residual_and_jacobian_fp,
    fp_nullspace,
    fp_rank,
    fp_rref,
)
from solvers.neon_diag.manifolds import (  # noqa: E402
    PRIME_ALT,
    analyze_manifold_fp,
    get_manifold_catalog,
)

OUT_DIR = Path(__file__).resolve().parent


# ---------------------------------------------------------------------------
# Task 1 Worker: Unconstrained Generic Jacobian Rank Matrix
# ---------------------------------------------------------------------------

def _task1_worker(args: Tuple[int, int, int]) -> Dict[str, Any]:
    s, p, q = args
    n_vars = s * (s + 1) // 2
    eqs = equation_spec(p, q)
    n_eqs = len(eqs)
    n_cl = sum(1 for e in eqs if e["kind"] == "classical")
    n_pep = n_eqs - n_cl
    nA = s * (s - 1) // 2

    # 5 independent generic random points in float64 (well-scaled so c_i ~ O(1))
    f64_ranks = []
    f64_conds = []
    f64_smax = []
    f64_smin_nz = []
    f64_snext = []
    seed0_top5: List[float] = []
    seed0_bot5: List[float] = []

    a_scale = 1.2 / math.sqrt(s)
    for k in range(5):
        rng = np.random.default_rng(10000 + 313 * s + 37 * p + 11 * q + k)
        x_a = rng.uniform(-0.5, 0.5, size=nA) * a_scale
        x_b = rng.uniform(-0.6, 0.6, size=s)
        x = np.concatenate([x_a, x_b])
        _, J = eval_residual_and_jacobian_f64(x, s, p, q)
        S = np.linalg.svd(J, compute_uv=False)
        tol = max(J.shape) * np.finfo(np.float64).eps * (S[0] if len(S) else 1.0) * 1e2
        rk = int(np.sum(S > tol))
        f64_ranks.append(rk)
        f64_smax.append(float(S[0]))
        f64_smin_nz.append(float(S[rk - 1]) if rk > 0 else 0.0)
        f64_snext.append(float(S[rk]) if rk < len(S) else None)
        f64_conds.append(float(S[0] / S[rk - 1]) if rk > 0 and S[rk - 1] > 0 else float("inf"))
        if k == 0:
            seed0_top5 = [float(v) for v in S[:5]]
            seed0_bot5 = [float(v) for v in S[-5:]]

    # Exact F_p algebraic rank at 2 independent generic points
    fp_ranks = []
    deficient_eqs: List[Dict[str, Any]] = []
    for k in range(2):
        rng_fp = np.random.default_rng(50000 + 313 * s + 37 * p + 11 * q + k)
        x_fp = rng_fp.integers(2, DEFAULT_PRIME - 2, size=n_vars, dtype=np.int64)
        r_fp, J_fp = eval_residual_and_jacobian_fp(x_fp, s, p, q, DEFAULT_PRIME)
        rk_fp = fp_rank(J_fp, DEFAULT_PRIME)
        fp_ranks.append(rk_fp)
        if k == 0 and rk_fp < min(n_vars, n_eqs):
            # Identify zero rows (identically constant/zero equations) and left-null dependencies
            for i in range(n_eqs):
                if np.all(J_fp[i] == 0):
                    deficient_eqs.append(
                        {
                            "eq_idx": i,
                            "label": eqs[i]["label"],
                            "kind": eqs[i]["kind"],
                            "order": eqs[i]["order"],
                            "reason": "identically_zero_gradient",
                            "residual_nonzero_mod_P": bool(r_fp[i] != 0),
                        }
                    )

    exact_rank = max(fp_ranks)
    # Cross-check with second prime if rank deficient or f64 disagreed with F_p
    f64_consensus = int(np.median(f64_ranks))
    alt_prime_rank = None
    if exact_rank < min(n_vars, n_eqs) or any(r != exact_rank for r in f64_ranks):
        rng_alt = np.random.default_rng(90000 + 313 * s + 37 * p + 11 * q)
        x_alt = rng_alt.integers(2, PRIME_ALT - 2, size=n_vars, dtype=np.int64)
        _, J_alt = eval_residual_and_jacobian_fp(x_alt, s, p, q, PRIME_ALT)
        alt_prime_rank = fp_rank(J_alt, PRIME_ALT)

    return {
        "s": s,
        "p": p,
        "q": q,
        "n_vars": n_vars,
        "n_eqs": n_eqs,
        "n_cl": n_cl,
        "n_pep": n_pep,
        "exact_rank_Fp": exact_rank,
        "alt_prime_rank": alt_prime_rank,
        "f64_ranks_5seeds": f64_ranks,
        "f64_rank_consensus": f64_consensus,
        "f64_matches_exact": all(r == exact_rank for r in f64_ranks),
        "generic_codim": n_eqs - exact_rank,
        "nullity_vars": n_vars - exact_rank,
        "naive_deficit": n_eqs - n_vars,
        "structural_rank_deficiency": min(n_vars, n_eqs) - exact_rank,
        "structural_deficient_eqs": deficient_eqs,
        "sv_max_median": float(np.median(f64_smax)),
        "sv_min_nz_median": float(np.median(f64_smin_nz)),
        "sv_next_seed0": f64_snext[0],
        "cond_median": float(np.median(f64_conds)),
        "seed0_sv_top5": seed0_top5,
        "seed0_sv_bot5": seed0_bot5,
    }


# ---------------------------------------------------------------------------
# Task 2 Workers: Asymptotic + Target-s Syzygy Collapse Matrix
# ---------------------------------------------------------------------------

def _task2_asymp_worker(args: Tuple[int, int, str, Dict[str, Any]]) -> Tuple[int, int, str, Dict[str, Any]]:
    p, q, name, spec = args
    # Choose s_asymp large enough that dim_M > n_eqs (42 for q=7, 94 for q=8)
    param = spec.get("parametric")
    if param == "2N":
        s_asymp = 24 if q == 7 else 49  # dim = 47 (>42) or 97 (>94)
    elif param == "3S*":
        s_asymp = 15 if q == 7 else 26  # dim = 54 (>42) or 98 (>94)
    else:
        s_asymp = 15  # dim >= 62 > n_eqs for q=7; wait: for C(3)_strong+D(1)+Q(8), dim(15)=62 > 18 and > 63?
        # Wait: at s=15, C(3)_strong+D(1)+Q(8) had dim=62 vs surv=63, r_indep=18 << 62!
        # Even better, use s=16 for constraint manifolds on q=8 -> dim >= 74 > 68!
        if q == 8:
            s_asymp = 16
    res = analyze_manifold_fp(s_asymp, p, q, spec, seed=2025 + 17 * p + 5 * q, P=DEFAULT_PRIME, extract_basis=True)
    res["s_asymp_used"] = s_asymp

    # Second-prime verification on every manifold that exhibits syzygies or zero equations
    if res.get("feasible") and (
        res["num_identically_zero_eqs"] > 0 or res["rank_surviving_on_TM"] < res["num_surviving_eqs"]
    ):
        res_alt = analyze_manifold_fp(s_asymp, p, q, spec, seed=7777 + 17 * p + 5 * q, P=PRIME_ALT, extract_basis=False)
        res["alt_prime_verified"] = (
            res_alt.get("feasible")
            and res_alt["dim_manifold"] == res["dim_manifold"]
            and res_alt["num_identically_zero_eqs"] == res["num_identically_zero_eqs"]
            and res_alt["rank_surviving_on_TM"] == res["rank_surviving_on_TM"]
        )
    else:
        res["alt_prime_verified"] = None

    # Annotate zero equations and basis equations with labels
    if res.get("feasible"):
        eqs = equation_spec(p, q)
        z_idxs = res["zero_eq_indices"]
        res["num_zero_classical"] = sum(1 for i in z_idxs if eqs[i]["kind"] == "classical")
        res["num_zero_pep"] = sum(1 for i in z_idxs if eqs[i]["kind"] == "pep")
        res["zero_eq_labels"] = [eqs[i]["label"] for i in z_idxs]
        if "independent_surviving_eq_basis" in res:
            res["independent_surviving_eq_labels"] = [
                eqs[i]["label"] for i in res["independent_surviving_eq_basis"]
            ]
    return p, q, name, res


def _task2_target_worker(args: Tuple[int, int, int, str, Dict[str, Any]]) -> Tuple[int, int, int, str, Dict[str, Any]]:
    s, p, q, name, spec = args
    res = analyze_manifold_fp(s, p, q, spec, seed=4000 + 97 * s + 13 * p + 7 * q, P=DEFAULT_PRIME, extract_basis=False)
    if res.get("feasible"):
        eqs = equation_spec(p, q)
        z_idxs = res["zero_eq_indices"]
        res["num_zero_classical"] = sum(1 for i in z_idxs if eqs[i]["kind"] == "classical")
        res["num_zero_pep"] = sum(1 for i in z_idxs if eqs[i]["kind"] == "pep")
    return s, p, q, name, res


# ---------------------------------------------------------------------------
# Float64 SVD Cross-Verification on Real Points of Top Winning Manifolds
# ---------------------------------------------------------------------------

def cross_verify_winning_manifolds_f64() -> List[Dict[str, Any]]:
    """
    Construct real float64 generic points on the top winning manifolds
    and verify float64 SVD rank & singular value gap match exact F_p results!
    """
    from scipy.optimize import root

    checks = []
    rng = np.random.default_rng(202601)

    def build_real_quad(s: int, q_ord: int, fix_cs_one: bool, zero_b: Tuple[int, ...], c2_23_c3: bool = False):
        active = [i for i in range(s) if i not in zero_b]
        # Pick well-spaced real nodes in [0, 1]
        c = np.linspace(0.0, 1.0, s)
        if not fix_cs_one:
            c[-1] = 0.93
        # Small generic perturbation on interior
        for i in range(1, s - 1):
            c[i] += rng.uniform(-0.025, 0.025)
        if c2_23_c3:
            c[2] = (2.0 / 3.0) * c[3]
        assert len(active) >= q_ord, "Helper expects len(active) >= q_ord for linear real Vandermonde"
        V = np.array([[c[i] ** (k - 1) for i in active] for k in range(1, q_ord + 1)], dtype=np.float64)
        rhs = np.array([1.0 / k for k in range(1, q_ord + 1)], dtype=np.float64)
        b_act, _, _, _ = np.linalg.lstsq(V, rhs, rcond=None)
        if len(active) > q_ord:
            _, _, Vt = np.linalg.svd(V, full_matrices=True)
            b_act = b_act + Vt[q_ord:, :].T @ rng.uniform(-0.05, 0.05, size=len(active) - q_ord)
        b = np.zeros(s, dtype=np.float64)
        for ai, val in zip(active, b_act):
            b[ai] = val
        return c, b

    def solve_real_A(c: np.ndarray, b: np.ndarray, use_c2: bool, use_c3: bool, zero_col1_from: Optional[int], use_d1: bool):
        s = len(b)
        nA = s * (s - 1) // 2
        idx_map = {}
        idx = 0
        for i in range(1, s):
            for j in range(i):
                idx_map[(i, j)] = idx
                idx += 1
        rows, rhs = [], []
        for i in range(1, s):
            r = np.zeros(nA); [r.__setitem__(idx_map[(i, j)], 1.0) for j in range(i)]
            rows.append(r); rhs.append(c[i])
        if use_c2 or use_c3:
            for i in range(2, s):
                r = np.zeros(nA)
                for j in range(i): r[idx_map[(i, j)]] = c[j]
                rows.append(r); rhs.append(0.5 * c[i] ** 2)
        if use_c3:
            for i in range(3, s):
                r = np.zeros(nA)
                for j in range(i): r[idx_map[(i, j)]] = c[j] ** 2
                rows.append(r); rhs.append((1.0 / 3.0) * c[i] ** 3)
        if zero_col1_from is not None:
            for i in range(zero_col1_from, s):
                r = np.zeros(nA); r[idx_map[(i, 1)]] = 1.0
                rows.append(r); rhs.append(0.0)
        if use_d1:
            for j in range(s):
                r = np.zeros(nA)
                for i in range(j + 1, s): r[idx_map[(i, j)]] = b[i]
                rows.append(r); rhs.append(b[j] * (1.0 - c[j]))
        M = np.array(rows)
        y = np.array(rhs)
        a_part, _, _, _ = np.linalg.lstsq(M, y, rcond=None)
        err = float(np.max(np.abs(M @ a_part - y)))
        assert err < 1e-11, f"Real linear solve failed: err={err}"
        _, Sm, Vtm = np.linalg.svd(M, full_matrices=True)
        rm = int(np.sum(Sm > 1e-11 * Sm[0]))
        nullM = Vtm[rm:, :].T
        a_sol = a_part + nullM @ rng.uniform(-0.15, 0.15, size=nullM.shape[1])
        return np.concatenate([a_sol, b])

    def complex_step_Jg(x: np.ndarray, s: int, q_ord: int, use_c2: bool, use_c3: bool, zero_col1_from: Optional[int], zero_b: Tuple[int, ...], use_d1: bool):
        def g_eval(xc):
            A = np.zeros((s, s), dtype=xc.dtype)
            idx = 0
            for i in range(1, s):
                for j in range(i): A[i, j] = xc[idx]; idx += 1
            b = xc[idx:]
            c = A.sum(axis=1)
            out = []
            for k in range(1, q_ord + 1):
                out.append(np.sum(b * (c ** (k - 1))) - 1.0 / k)
            if use_c2 or use_c3:
                for i in range(2, s):
                    out.append(np.dot(A[i, :i], c[:i]) - 0.5 * c[i] ** 2)
            if use_c3:
                for i in range(3, s):
                    out.append(np.dot(A[i, :i], c[:i] ** 2) - (1.0 / 3.0) * c[i] ** 3)
            if zero_col1_from is not None:
                for i in range(zero_col1_from, s):
                    out.append(A[i, 1])
            for k in zero_b:
                out.append(b[k])
            if use_d1:
                for j in range(s):
                    out.append(np.dot(b[j + 1:], A[j + 1:, j]) - b[j] * (1.0 - c[j]))
            return np.array(out, dtype=xc.dtype)

        g0 = g_eval(x)
        h = 1e-30
        Jg = np.zeros((len(g0), len(x)), dtype=np.float64)
        for k in range(len(x)):
            xc = x.astype(np.complex128)
            xc[k] += 1j * h
            Jg[:, k] = np.imag(g_eval(xc)) / h
        return g0, Jg

    cases = [
        ("C(2)+D(1)+Q(7)", 8, 4, 7, True, False, None, (1,), True, False, 16, 19, 14),
        ("C(2)_col2+D(1)+Q(7)", 9, 4, 7, True, False, 3, (1, 2), True, False, 17, 21, 10),
        ("C(3)_strong+D(1)+Q(7)", 9, 4, 7, True, True, 3, (1, 2), True, True, 12, 21, 8),
        ("C(2)+D(1)+Q(8)", 11, 5, 8, True, False, None, (1,), True, False, 39, 26, 34),
        ("C(2)_col2+D(1)+Q(8)", 10, 4, 8, True, False, 3, (1, 2), True, False, 23, 26, 23),
        ("C(2)_col2+D(1)+Q(8)", 11, 4, 8, True, False, 3, (1, 2), True, False, 31, 26, 23),
        ("C(3)_strong+D(1)+Q(8)", 11, 5, 8, True, True, 3, (1, 2), True, True, 24, 31, 18),
    ]
    for name, s, p, q, use_c2, use_c3, zc1, zb, use_d1, c2_23, exp_dim, exp_zero, exp_rk in cases:
        c, b = build_real_quad(s, q, fix_cs_one=use_d1, zero_b=zb, c2_23_c3=c2_23)
        x = solve_real_A(c, b, use_c2, use_c3, zc1, use_d1)
        g0, Jg = complex_step_Jg(x, s, q, use_c2, use_c3, zc1, zb, use_d1)
        assert np.max(np.abs(g0)) < 1e-11
        _, Sg, Vtg = np.linalg.svd(Jg, full_matrices=True)
        rk_g = int(np.sum(Sg > 1e-10 * Sg[0]))
        T = Vtg[rk_g:, :].T
        dim_f64 = T.shape[1]
        r, J = eval_residual_and_jacobian_f64(x, s, p, q)
        n_zero_f64 = int(np.sum(np.abs(r) < 1e-11))
        surv = np.abs(r) >= 1e-11
        JT_s = J[surv] @ T
        S = np.linalg.svd(JT_s, compute_uv=False)
        # Check exact gap around exp_rk
        sv_at_rk = float(S[exp_rk - 1])
        sv_after_rk = float(S[exp_rk]) if exp_rk < len(S) else None
        gap = (sv_at_rk / sv_after_rk) if (sv_after_rk is not None and sv_after_rk > 0) else float("inf")
        rk_f64 = int(np.sum(S > 1e-10 * S[0]))
        checks.append(
            {
                "manifold": name,
                "s": s,
                "p": p,
                "q": q,
                "constraint_max_err_f64": float(np.max(np.abs(g0))),
                "dim_f64": dim_f64,
                "dim_expected_Fp": exp_dim,
                "zero_eqs_f64": n_zero_f64,
                "zero_eqs_expected_Fp": exp_zero,
                "rank_surv_f64": rk_f64,
                "rank_surv_expected_Fp": exp_rk,
                "sv_max": float(S[0]),
                "sv_at_expected_rank": sv_at_rk,
                "sv_after_expected_rank": sv_after_rk,
                "singular_value_drop_ratio": gap,
                "matches_exact_Fp": (dim_f64 == exp_dim and n_zero_f64 == exp_zero and rk_f64 == exp_rk),
            }
        )
    return checks


# ---------------------------------------------------------------------------
# Task 3 Worker: Obstruction Tree Diagnosis via LM / TRF Probes
# ---------------------------------------------------------------------------

def _task3_probe_worker(args: Tuple[int, int, int, int, str, int]) -> Dict[str, Any]:
    s, p, q, seed_idx, method, max_nfev = args
    n_vars = s * (s + 1) // 2
    nA = s * (s - 1) // 2
    rng = np.random.default_rng(70000 + 101 * s + 17 * q + seed_idx)

    # Well-scaled initial guess: random A in [-0.4, 0.4] * (1.2/sqrt(s)), b normalized sum(b)=1
    a_scale = 1.2 / math.sqrt(s)
    x_a = rng.uniform(-0.4, 0.4, size=nA) * a_scale
    x_b = rng.uniform(-0.2, 0.6, size=s)
    if abs(np.sum(x_b)) < 1e-3:
        x_b[0] += 0.5
    x_b = x_b / np.sum(x_b)
    x0 = np.concatenate([x_a, x_b])

    # Cache last (x, r, J) so fun and jac don't double-evaluate
    cache: Dict[str, Any] = {"x": None, "r": None, "J": None}

    def _eval(x: np.ndarray):
        if cache["x"] is None or not np.array_equal(x, cache["x"]):
            r, J = eval_residual_and_jacobian_f64(x, s, p, q)
            cache["x"] = x.copy()
            cache["r"] = r
            cache["J"] = J
        return cache["r"], cache["J"]

    def fun(x: np.ndarray) -> np.ndarray:
        return _eval(x)[0]

    def jac(x: np.ndarray) -> np.ndarray:
        return _eval(x)[1]

    t0 = time.perf_counter()
    try:
        if method == "trf":
            res = least_squares(
                fun, x0, jac=jac, method="trf", bounds=(-15.0, 15.0),
                ftol=1e-13, xtol=1e-13, gtol=1e-13, max_nfev=max_nfev
            )
        else:
            res = least_squares(
                fun, x0, jac=jac, method="lm",
                ftol=1e-13, xtol=1e-13, gtol=1e-13, max_nfev=max_nfev
            )
        elapsed = time.perf_counter() - t0
        x_opt = res.x
        A_opt, b_opt = unpack_tableau(x_opt.tolist(), s, zero=0.0)
        max_abs_coeff = float(np.max(np.abs(x_opt)))
        eqs = equation_spec(p, q)
        diag = diagnose_svd_obstruction(A_opt, b_opt, p, q, top_k=len(eqs))
        # Build per-eq array aligned by eq_idx
        r_null_by_eq = [0.0] * len(eqs)
        r_by_eq = [0.0] * len(eqs)
        for blk in diag["top_blocking_equations"]:
            r_null_by_eq[blk["eq_idx"]] = blk["nullspace_component"]
            r_by_eq[blk["eq_idx"]] = blk["residual"]

        return {
            "seed_idx": seed_idx,
            "method": method,
            "success": bool(res.success),
            "status": int(res.status),
            "nfev": int(res.nfev),
            "elapsed_sec": elapsed,
            "max_abs_coeff": max_abs_coeff,
            "res_l2": diag["res_l2"],
            "res_max": diag["res_max"],
            "jacobian_rank": diag["jacobian_rank"],
            "codimension": diag["codimension"],
            "nullspace_obstruction_norm": diag["nullspace_obstruction_norm"],
            "nullspace_obstruction_fraction": diag["nullspace_obstruction_fraction"],
            "singular_values_top5": diag["singular_values_top5"],
            "singular_values_bot5": diag["singular_values_bot5"],
            "r_null_by_eq": r_null_by_eq,
            "r_by_eq": r_by_eq,
            "top5_eq_indices": [b["eq_idx"] for b in diag["top_blocking_equations"][:5]],
        }
    except Exception as exc:
        return {
            "seed_idx": seed_idx,
            "method": method,
            "error": str(exc),
        }


def aggregate_obstruction_probes(
    s: int,
    p: int,
    q: int,
    probes: List[Dict[str, Any]],
    asymp_map: Dict[str, Dict[str, Any]],
) -> Dict[str, Any]:
    eqs = equation_spec(p, q)
    trees = TABLES["trees"]
    m_eq = len(eqs)

    valid = [
        pr for pr in probes
        if "error" not in pr and np.isfinite(pr["res_l2"]) and pr["res_l2"] < 0.25 and pr["max_abs_coeff"] < 25.0
    ]
    # Specifically stuck non-zero local minima (not trivially converged to 0, and genuinely near stationary)
    stuck = [pr for pr in valid if pr["res_l2"] > 1e-10]
    if not stuck:
        stuck = valid

    # Aggregate obstruction energy fraction r_null[i]^2 / ||r_null||^2 and |r_null[i]|
    energy_fracs = np.zeros((len(stuck), m_eq), dtype=np.float64)
    abs_rnull = np.zeros((len(stuck), m_eq), dtype=np.float64)
    abs_r = np.zeros((len(stuck), m_eq), dtype=np.float64)
    top5_counts = np.zeros(m_eq, dtype=np.int32)

    for k, pr in enumerate(stuck):
        rn = np.array(pr["r_null_by_eq"], dtype=np.float64)
        rv = np.array(pr["r_by_eq"], dtype=np.float64)
        norm_sq = float(np.dot(rn, rn))
        if norm_sq > 0:
            energy_fracs[k] = (rn * rn) / norm_sq
        abs_rnull[k] = np.abs(rn)
        abs_r[k] = np.abs(rv)
        for ei in pr["top5_eq_indices"]:
            top5_counts[ei] += 1

    mean_efrac = energy_fracs.mean(axis=0) if len(stuck) else np.zeros(m_eq)
    mean_rnull = abs_rnull.mean(axis=0) if len(stuck) else np.zeros(m_eq)
    mean_r = abs_r.mean(axis=0) if len(stuck) else np.zeros(m_eq)

    # Helper: fate of eq_idx on a given manifold
    def eq_fate(eq_idx: int, man_name: str) -> str:
        info = asymp_map.get(man_name)
        if not info or not info.get("feasible"):
            return "N/A"
        if eq_idx in info.get("zero_eq_indices", []):
            return "ZERO"
        if eq_idx in info.get("independent_surviving_eq_basis", []):
            return "BASIS_SURVIVES"
        return "SYZYGY_DEPENDENT"

    man_c2d1 = f"C(2)+D(1)+Q({q})"
    man_c2col2 = f"C(2)_col2+D(1)+Q({q})"
    man_c3str = f"C(3)_strong+D(1)+Q({q})"

    order_idx = np.argsort(-mean_efrac)
    top_blockers = []
    for ei in order_idx[:15]:
        eq = eqs[int(ei)]
        tree_details = []
        if eq["kind"] == "classical":
            ti = eq["tree_idx"]
            t = trees[ti]
            tree_details.append({"tree_idx": ti, "butcher": t["butcher"], "order": t["order"], "sigma": t["sigma"], "gamma": t["gamma"], "coeff": 1})
        else:
            for ti, coeff in eq["w_sparse"]:
                t = trees[ti]
                tree_details.append({"tree_idx": ti, "butcher": t["butcher"], "order": t["order"], "sigma": t["sigma"], "gamma": t["gamma"], "coeff": coeff})
        top_blockers.append(
            {
                "eq_idx": int(ei),
                "label": eq["label"],
                "kind": eq["kind"],
                "order": eq["order"],
                "mean_obstruction_energy_frac": float(mean_efrac[ei]),
                "mean_abs_r_null": float(mean_rnull[ei]),
                "mean_abs_residual": float(mean_r[ei]),
                "top5_frequency": int(top5_counts[ei]),
                "top5_rate": float(top5_counts[ei] / len(stuck)) if len(stuck) else 0.0,
                "num_trees_in_row": len(tree_details),
                "trees": tree_details,
                "fate_C2_D1_Q": eq_fate(int(ei), man_c2d1),
                "fate_C2col2_D1_Q": eq_fate(int(ei), man_c2col2),
                "fate_C3strong_D1_Q": eq_fate(int(ei), man_c3str),
            }
        )

    # Breakdown by order and kind
    by_order: Dict[str, float] = {}
    for r_ord in range(1, q + 1):
        idxs = [i for i, e in enumerate(eqs) if e["order"] == r_ord]
        by_order[str(r_ord)] = float(np.sum(mean_efrac[idxs])) if idxs else 0.0
    cl_efrac = float(np.sum(mean_efrac[[i for i, e in enumerate(eqs) if e["kind"] == "classical"]]))
    pep_efrac = float(np.sum(mean_efrac[[i for i, e in enumerate(eqs) if e["kind"] == "pep"]]))

    # Fraction of total obstruction energy eliminated (ZERO + SYZYGY? Specifically ZERO directly!)
    zero_efrac_c2d1 = float(np.sum(mean_efrac[asymp_map[man_c2d1]["zero_eq_indices"]]))
    zero_efrac_c3str = float(np.sum(mean_efrac[asymp_map[man_c3str]["zero_eq_indices"]]))

    # Compact per-seed summary (drop huge r_null arrays from JSON summary)
    seed_summaries = [
        {k: v for k, v in pr.items() if k not in ("r_null_by_eq", "r_by_eq")}
        for pr in probes
    ]

    return {
        "s": s,
        "p": p,
        "q": q,
        "n_vars": s * (s + 1) // 2,
        "n_eqs": m_eq,
        "total_seeds": len(probes),
        "clean_stuck_minima_count": len(stuck),
        "converged_zero_count": sum(1 for pr in valid if pr["res_l2"] <= 1e-10),
        "res_l2_min": float(min(pr["res_l2"] for pr in stuck)) if stuck else None,
        "res_l2_median": float(np.median([pr["res_l2"] for pr in stuck])) if stuck else None,
        "res_l2_max": float(max(pr["res_l2"] for pr in stuck)) if stuck else None,
        "res_max_min": float(min(pr["res_max"] for pr in stuck)) if stuck else None,
        "res_max_median": float(np.median([pr["res_max"] for pr in stuck])) if stuck else None,
        "nullspace_frac_median": float(np.median([pr["nullspace_obstruction_fraction"] for pr in stuck])) if stuck else None,
        "jacobian_rank_min": int(min(pr["jacobian_rank"] for pr in stuck)) if stuck else None,
        "jacobian_rank_median": float(np.median([pr["jacobian_rank"] for pr in stuck])) if stuck else None,
        "obstruction_energy_by_order": by_order,
        "obstruction_energy_classical_frac": cl_efrac,
        "obstruction_energy_pep_frac": pep_efrac,
        "obstruction_energy_identically_zeroed_by_C2_D1_Q": zero_efrac_c2d1,
        "obstruction_energy_identically_zeroed_by_C3strong_D1_Q": zero_efrac_c3str,
        "top_blocking_equations": top_blockers,
        "seed_summaries": seed_summaries,
    }


# ---------------------------------------------------------------------------
# Main Driver
# ---------------------------------------------------------------------------

def main() -> None:
    t_start = time.perf_counter()
    assert verify_lock(), "CRITICAL: Referee SHA-256 lock verification failed!"
    n_workers = min(16, max(4, (os.cpu_count() or 8) // 2))
    print(f"[Neon-Feasibility] Starting full analysis with {n_workers} workers...")

    # =======================================================================
    # TASK 1: Unconstrained Generic Jacobian Rank Matrix (126 triples)
    # =======================================================================
    t1_start = time.perf_counter()
    t1_jobs = [
        (s, p, q)
        for q in (6, 7, 8)
        for p in range(2, min(q - 1, 6) + 1)
        for s in range(5, 14)
    ]
    print(f"[Task 1] Computing generic Jacobian rank for {len(t1_jobs)} (s,p,q) triples...")
    task1_results: List[Dict[str, Any]] = []
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        for res in ex.map(_task1_worker, t1_jobs):
            task1_results.append(res)
    task1_results.sort(key=lambda r: (r["q"], r["p"], r["s"]))
    n_defic = sum(1 for r in task1_results if r["structural_rank_deficiency"] > 0)
    n_mismatch = sum(1 for r in task1_results if not r["f64_matches_exact"])
    print(
        f"[Task 1] Done in {time.perf_counter() - t1_start:.1f}s: "
        f"{len(task1_results)} triples, {n_defic} structural rank deficiencies, "
        f"{n_mismatch} f64-vs-Fp mismatches."
    )

    # =======================================================================
    # TASK 2: Simplifying-Assumption Syzygy Collapse Matrix
    # =======================================================================
    t2_start = time.perf_counter()
    primary_pq_pairs = [(3, 7), (4, 7), (4, 8), (5, 8)]
    bonus_pq_pairs = [(5, 7), (6, 8)]
    all_pq_pairs = primary_pq_pairs + bonus_pq_pairs

    # Step 2A: Asymptotic intrinsic rank (dim_M >> n_eqs)
    asymp_jobs = []
    for p, q in all_pq_pairs:
        for name, spec in get_manifold_catalog(q):
            asymp_jobs.append((p, q, name, spec))
    print(f"[Task 2A] Computing asymptotic intrinsic syzygy ranks ({len(asymp_jobs)} jobs)...")
    asymp_by_pq: Dict[str, Dict[str, Dict[str, Any]]] = {f"p{p}_q{q}": {} for p, q in all_pq_pairs}
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        for p, q, name, res in ex.map(_task2_asymp_worker, asymp_jobs):
            asymp_by_pq[f"p{p}_q{q}"][name] = res
    print(f"[Task 2A] Done in {time.perf_counter() - t2_start:.1f}s.")

    # Step 2B: Target-s exact manifold analysis
    t2b_start = time.perf_counter()
    primary_targets = (
        [(s, p, 7) for p in (3, 4) for s in (7, 8, 9)]
        + [(s, p, 8) for p in (4, 5) for s in (9, 10, 11, 12)]
    )
    bonus_targets = [(8, 5, 7), (9, 5, 7), (11, 6, 8), (12, 6, 8)]
    all_targets = primary_targets + bonus_targets

    target_jobs = []
    for s, p, q in all_targets:
        for name, spec in get_manifold_catalog(q):
            target_jobs.append((s, p, q, name, spec))
    print(f"[Task 2B] Computing target-s exact manifold ranks ({len(target_jobs)} jobs)...")
    target_raw: Dict[str, Dict[str, Dict[str, Any]]] = {f"PEP({s},{p},{q})": {} for s, p, q in all_targets}
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        for s, p, q, name, res in ex.map(_task2_target_worker, target_jobs):
            target_raw[f"PEP({s},{p},{q})"][name] = res
    print(f"[Task 2B] Done in {time.perf_counter() - t2b_start:.1f}s.")

    # Combine Step 2A + Step 2B into unified syzygy collapse records
    task2_primary: Dict[str, List[Dict[str, Any]]] = {}
    task2_bonus: Dict[str, List[Dict[str, Any]]] = {}
    winning_manifolds: List[Dict[str, Any]] = []

    for s, p, q in all_targets:
        tkey = f"PEP({s},{p},{q})"
        pq_key = f"p{p}_q{q}"
        rows = []
        for name, _ in get_manifold_catalog(q):
            loc = target_raw[tkey][name]
            asy = asymp_by_pq[pq_key][name]
            if not loc.get("feasible"):
                rows.append(
                    {
                        "s": s,
                        "p": p,
                        "q": q,
                        "manifold": name,
                        "feasible": False,
                        "status": "INFEASIBLE",
                    }
                )
                continue
            dim_M = loc["dim_manifold"]
            r_indep_asy = asy["rank_surviving_on_TM"] if asy.get("feasible") else loc["rank_surviving_on_TM"]
            rk_loc = loc["rank_surviving_on_TM"]
            extra_finite_drop = min(r_indep_asy, dim_M) - rk_loc
            # Effective independent surviving equations at this s:
            # If finite-s creates an extra zero-preserving rank drop below min(r_indep_asy, dim_M), record it!
            r_indep_eff = rk_loc if (extra_finite_drop > 0 and loc["all_syzygies_zero_preserving"]) else r_indep_asy
            net_deficit = r_indep_eff - dim_M
            if net_deficit < 0:
                status = "UNDERDETERMINED"
            elif net_deficit == 0:
                status = "SQUARE"
            elif net_deficit <= 4:
                status = "NEAR_SQUARE"
            else:
                status = "OVERDETERMINED"

            rec = {
                "s": s,
                "p": p,
                "q": q,
                "manifold": name,
                "feasible": True,
                "n_vars_ambient": loc["n_vars_ambient"],
                "num_active_constraints": loc["num_active_constraints"],
                "dim_manifold": dim_M,
                "n_eqs_total": loc["n_eqs"],
                "num_identically_zero_eqs": loc["num_identically_zero_eqs"],
                "num_zero_classical": loc["num_zero_classical"],
                "num_zero_pep": loc["num_zero_pep"],
                "num_surviving_eqs": loc["num_surviving_eqs"],
                "r_indep_asymptotic": r_indep_asy,
                "rank_surviving_on_TM_local": rk_loc,
                "extra_finite_s_rank_drop": extra_finite_drop,
                "syzygy_count_in_surviving": loc["num_surviving_eqs"] - r_indep_eff,
                "total_eqs_collapsed": loc["n_eqs"] - r_indep_eff,
                "all_syzygies_zero_preserving": loc["all_syzygies_zero_preserving"],
                "net_effective_deficit": net_deficit,
                "local_rank_minus_dim": rk_loc - dim_M,
                "status": status,
                "alt_prime_verified": asy.get("alt_prime_verified"),
            }
            rows.append(rec)
            if (s, p, q) in primary_targets and net_deficit <= 0 and name != "Unconstrained" and not name.startswith("Q("):
                winning_manifolds.append(rec)

        if (s, p, q) in primary_targets:
            task2_primary[tkey] = rows
        else:
            task2_bonus[tkey] = rows

    # Step 2C: Real float64 SVD cross-verification on winning manifolds
    print("[Task 2C] Cross-verifying top winning manifolds in real float64 SVD...")
    f64_cross_checks = cross_verify_winning_manifolds_f64()
    for chk in f64_cross_checks:
        print(
            f"  [f64 check] PEP({chk['s']},{chk['p']},{chk['q']}) on {chk['manifold']}: "
            f"dim={chk['dim_f64']}/{chk['dim_expected_Fp']}, zero={chk['zero_eqs_f64']}/{chk['zero_eqs_expected_Fp']}, "
            f"rk={chk['rank_surv_f64']}/{chk['rank_surv_expected_Fp']}, gap={chk['singular_value_drop_ratio']:.2e}, "
            f"match={chk['matches_exact_Fp']}"
        )

    # =======================================================================
    # TASK 3: Obstruction Tree Diagnosis (PEP(7,3,7) & PEP(9,4,8))
    # =======================================================================
    t3_start = time.perf_counter()
    print("[Task 3] Running LM/TRF unconstrained probes on PEP(7,3,7) (20 seeds) & PEP(9,4,8) (16 seeds)...")
    jobs_737 = [
        (7, 3, 7, k, "lm" if k < 10 else "trf", 400) for k in range(20)
    ]
    jobs_948 = [
        (9, 4, 8, k, "lm" if k < 8 else "trf", 300) for k in range(16)
    ]
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        probes_737 = list(ex.map(_task3_probe_worker, jobs_737))
        probes_948 = list(ex.map(_task3_probe_worker, jobs_948))

    obs_737 = aggregate_obstruction_probes(7, 3, 7, probes_737, asymp_by_pq["p3_q7"])
    obs_948 = aggregate_obstruction_probes(9, 4, 8, probes_948, asymp_by_pq["p4_q8"])
    print(
        f"[Task 3] Done in {time.perf_counter() - t3_start:.1f}s: "
        f"PEP(7,3,7) {obs_737['clean_stuck_minima_count']}/{obs_737['total_seeds']} clean stuck "
        f"(med res_l2={obs_737['res_l2_median']:.3e}, null_frac={obs_737['nullspace_frac_median']:.4f}); "
        f"PEP(9,4,8) {obs_948['clean_stuck_minima_count']}/{obs_948['total_seeds']} clean stuck "
        f"(med res_l2={obs_948['res_l2_median']:.3e}, null_frac={obs_948['nullspace_frac_median']:.4f})."
    )

    # =======================================================================
    # Assemble & Save Complete JSON Artifact
    # =======================================================================
    assert verify_lock(), "CRITICAL: Referee SHA-256 lock check failed at completion!"
    payload = {
        "meta": {
            "island": "Neon-Feasibility",
            "exact_prime_primary": DEFAULT_PRIME,
            "exact_prime_alt": PRIME_ALT,
            "referee_lock_verified": True,
            "total_elapsed_sec": round(time.perf_counter() - t_start, 2),
        },
        "algebraic_theorems": {
            "Q_q_mandatory": (
                "For every order r >= 2, the bushy tree B_r = [t,...,t] (order r) has zero EP conjugates, "
                "giving the standalone PEP condition v(B_r) = 0. By induction on partitions of bushy trees, "
                "u(t)=1 and v(B_2)=...=v(B_q)=0 is algebraically equivalent to exact quadrature Q(q): "
                "sum_i b_i c_i^{k-1} = 1/k for k=1..q. Every PEP(s,p,q) method lies on Q(q)."
            ),
            "D1_plus_D2_strict_impossibility": (
                "Strict D(1) + D(2) for all j=1..s is PROVABLY EMPTY for every explicit RK method with "
                "sum b_i = 1, sum b_i c_i = 1/2. Proof: let m be the largest index with b_m != 0; D(1) at j=m "
                "forces c_m = 1. At j = m-1, D(1) and D(2) have identical LHS b_m A[m, m-1] = b_m c_m A[m, m-1], "
                "forcing 0.5 b_{m-1}(1 - c_{m-1})^2 = 0 (so b_{m-1}=0 or c_{m-1}=1). By downward induction all "
                "active nodes have c_j = 1, contradicting c_1 = 0 and sum b_i c_i = 1/2. Even relaxing D(2) at "
                "only j = s-1 fails on Q(3) because sum_j D(2)_j = 0 identically on Q(3), forcing D(2) at j = s-1 "
                "back into contradiction. Pure D(2) (without D(1)) IS non-empty, as is D(1)+D(2) skipping >= 2 columns."
            ),
            "C2_nob2_plus_D1_Q3_collapse": (
                "Imposing C(2)_nob2 + D(1) + Q(3) gives (3/2) sum b_i c_i^2 - (1/2) b_2 c_2^2 = sum b_i c_i, "
                "which on Q(3) forces b_2 c_2^2 = 0. Since c_2 != 0 is required by C(2) at i=3, b_2 = 0 is forced "
                "automatically, collapsing C(2)_nob2+D(1)+Q(q) onto C(2)+D(1)+Q(q)."
            ),
            "free_order_p4_on_C2_D1_Q": (
                "Every explicit RK method on C(2)+D(1)+Q(4) automatically satisfies ALL 8 classical order-4 "
                "conditions identically. Consequently, on C(2)+D(1)+Q(7), PEP(s,3,7) and PEP(s,4,7) have the "
                "exact same 14 independent surviving equations (zero extra cost for p=4 over p=3!)."
            ),
            "free_order_p5_on_C3strong_D1_Q": (
                "Every explicit RK method on C(3)_strong+D(1)+Q(5) (C(3) + A[4:,2]=0 + b_2=b_3=0 + D(1) + Q(5)) "
                "automatically satisfies ALL 17 classical order-5 conditions identically. Consequently, on "
                "C(3)_strong+D(1)+Q(8), PEP(s,4,8) and PEP(s,5,8) have the exact same 18 independent surviving "
                "equations (76 out of 94 equations eliminated for p=5, q=8!)."
            ),
            "low_storage_zero_syzygy_theorem": (
                "Both Williamson 2N (dim = 2s - 1) and Ketcheson 3S* (dim = 4s - 6) induce ZERO exact PEP or "
                "classical syzygies (verified at s=49 for 2N and s=26 for 3S* over F_P). They only reduce parameter "
                "dimension without eliminating a single equation, making them strictly inferior to unconstrained "
                "and dramatically inferior to C(2)+D(1)+Q(q) manifolds."
            ),
        },
        "task1_unconstrained_rank_matrix": task1_results,
        "task2_asymptotic_syzygy_limits": asymp_by_pq,
        "task2_target_syzygy_matrix": task2_primary,
        "task2_bonus_syzygy_matrix": task2_bonus,
        "task2_winning_manifolds_summary": winning_manifolds,
        "task2_float64_cross_verification": f64_cross_checks,
        "task3_obstruction_diagnosis": {
            "PEP(7,3,7)": obs_737,
            "PEP(9,4,8)": obs_948,
        },
    }

    out_path = OUT_DIR / "feasibility_matrix.json"
    with out_path.open("w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2)
    print(f"[Neon-Feasibility] Wrote {out_path} ({out_path.stat().st_size:,} bytes) in {time.perf_counter() - t_start:.1f}s.")


if __name__ == "__main__":
    main()

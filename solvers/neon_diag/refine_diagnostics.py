"""
Refine Task 1 (explicit zero-gradient inconsistent equation check on all 126 triples),
Task 2 (annotate SymQuad+C(2)+D(1) dead-stage theorem & effective active dimension),
and Task 3 (deeper LM/TRF convergence to stationary local minima on PEP(7,3,7) & PEP(9,4,8)
with fast residual-only fun(x) + exact analytical jac(x)).
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Any, Dict, List, Tuple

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
from solvers.neon_diag.exact_fp import DEFAULT_PRIME, eval_residual_and_jacobian_fp  # noqa: E402
from solvers.neon_diag.run_feasibility_analysis import aggregate_obstruction_probes  # noqa: E402

OUT_DIR = Path(__file__).resolve().parent


def eval_residual_only_f64(x: np.ndarray, s: int, p: int, q: int) -> np.ndarray:
    """Fast residual-only evaluator in float64 (matching eval_residual_and_jacobian_f64 bit-for-bit)."""
    trees = TABLES["trees"]
    mod_terms = TABLES["mod_eq_terms"]
    n_trees = sum(1 for t in trees if t["order"] <= q)

    A = np.zeros((s, s), dtype=np.float64)
    idx = 0
    for i in range(1, s):
        for j in range(i):
            A[i, j] = x[idx]
            idx += 1
    b = x[idx : idx + s]

    Aphi = np.zeros((n_trees, s), dtype=np.float64)
    u = np.zeros(n_trees, dtype=np.float64)
    for ti in range(n_trees):
        mults = trees[ti]["child_mults"]
        if not mults:
            phi_t = np.ones(s, dtype=np.float64)
        else:
            phi_t = np.ones(s, dtype=np.float64)
            for c_idx, pw in mults:
                ap = Aphi[c_idx]
                phi_t = phi_t * (ap if pw == 1 else ap ** pw)
        Aphi[ti] = A @ phi_t
        u[ti] = float(b @ phi_t)

    v = np.zeros(n_trees, dtype=np.float64)
    v[0] = u[0]
    for ti in range(1, n_trees):
        acc = 0.0
        for term in mod_terms[ti]:
            prod = term["num"] / term["den"]
            for tj, pw in term["factors"]:
                vt = v[tj]
                prod *= vt if pw == 1 else (vt ** pw)
            acc += prod
        v[ti] = u[ti] - acc

    eqs = equation_spec(p, q)
    res = np.zeros(len(eqs), dtype=np.float64)
    for row_i, eq in enumerate(eqs):
        if eq["kind"] == "classical":
            res[row_i] = u[eq["tree_idx"]] - 1.0 / eq["gamma"]
        else:
            inv_norm = 1.0 / math.sqrt(eq["norm_sq"])
            r_val = 0.0
            for ti, coeff in eq["w_sparse"]:
                r_val += ((coeff / trees[ti]["sigma"]) * inv_norm) * v[ti]
            res[row_i] = r_val
    return res


def _deep_probe_worker(args: Tuple[int, int, int, int, str, int]) -> Dict[str, Any]:
    s, p, q, seed_idx, method, max_nfev = args
    nA = s * (s - 1) // 2
    rng = np.random.default_rng(88000 + 131 * s + 19 * q + seed_idx)
    a_scale = 1.2 / math.sqrt(s)
    x_a = rng.uniform(-0.4, 0.4, size=nA) * a_scale
    x_b = rng.uniform(-0.2, 0.6, size=s)
    if abs(np.sum(x_b)) < 1e-3:
        x_b[0] += 0.5
    x_b = x_b / np.sum(x_b)
    x0 = np.concatenate([x_a, x_b])

    def fun(x: np.ndarray) -> np.ndarray:
        return eval_residual_only_f64(x, s, p, q)

    def jac(x: np.ndarray) -> np.ndarray:
        return eval_residual_and_jacobian_f64(x, s, p, q)[1]

    t0 = time.perf_counter()
    try:
        if method == "trf":
            res = least_squares(
                fun, x0, jac=jac, method="trf", bounds=(-15.0, 15.0),
                ftol=1e-12, xtol=1e-12, gtol=1e-12, max_nfev=max_nfev
            )
        else:
            res = least_squares(
                fun, x0, jac=jac, method="lm",
                ftol=1e-12, xtol=1e-12, gtol=1e-12, max_nfev=max_nfev
            )
        elapsed = time.perf_counter() - t0
        x_opt = res.x
        A_opt, b_opt = unpack_tableau(x_opt.tolist(), s, zero=0.0)
        eqs = equation_spec(p, q)
        diag = diagnose_svd_obstruction(A_opt, b_opt, p, q, top_k=len(eqs))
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
            "max_abs_coeff": float(np.max(np.abs(x_opt))),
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
        return {"seed_idx": seed_idx, "method": method, "error": str(exc)}


def main() -> None:
    assert verify_lock(), "Referee lock failed!"
    json_path = OUT_DIR / "feasibility_matrix.json"
    with json_path.open("r", encoding="utf-8") as f:
        data = json.load(f)

    # 1. Check all Task 1 triples for identically zero-gradient rows (Butcher s < p barriers!)
    print("[Refine 1] Scanning Task 1 triples with s < p for identically zero-gradient inconsistent rows...")
    for rec in data["task1_unconstrained_rank_matrix"]:
        s, p, q = rec["s"], rec["p"], rec["q"]
        if s < p:
            n_vars = s * (s + 1) // 2
            rng = np.random.default_rng(12345 + s * 7 + p * 3 + q)
            x_fp = rng.integers(2, DEFAULT_PRIME - 2, size=n_vars, dtype=np.int64)
            r_fp, J_fp = eval_residual_and_jacobian_fp(x_fp, s, p, q, DEFAULT_PRIME)
            eqs = equation_spec(p, q)
            zero_grad_eqs = []
            for i in range(len(eqs)):
                if np.all(J_fp[i] == 0):
                    zero_grad_eqs.append(
                        {
                            "eq_idx": i,
                            "label": eqs[i]["label"],
                            "kind": eqs[i]["kind"],
                            "order": eqs[i]["order"],
                            "inconsistent_nonzero_residual": bool(r_fp[i] != 0),
                        }
                    )
            rec["identically_zero_gradient_eqs"] = zero_grad_eqs
            if zero_grad_eqs:
                print(f"  PEP({s},{p},{q}): {len(zero_grad_eqs)} zero-gradient inconsistent eqs: {[e['label'] for e in zero_grad_eqs]}")
        else:
            rec["identically_zero_gradient_eqs"] = []

    # 2. Add SymQuad + C(2) + D(1) dead-stage theorem & update dead-stage records
    data["algebraic_theorems"]["SymQuad_plus_C2_D1_dead_stage_theorem"] = (
        "On SymQuad + C(2) + D(1), C(2) forces b_2 = 0, so node/weight symmetry forces b_{s-1} = 0. "
        "Then D(1) at column j = s-1 gives b_s * a_{s, s-1} = b_{s-1}(1 - c_{s-1}) = 0, forcing a_{s, s-1} = 0 "
        "(since b_s != 0). Consequently stage s-1 is completely decoupled from the final update and every higher stage: "
        "its s - 4 free row entries in A[s-1, :] never enter ANY elementary weight u(tau), creating s - 4 dummy "
        "parameters (e.g., 4 dead params at s=8, 5 at s=9, 6 at s=10, 7 at s=11). On SymQuad + C(2)_col2 + D(1), "
        "BOTH stages s-1 and s-2 decouple completely (wasting two full stages!). Therefore combining SymQuad with "
        "C(2) + D(1) is strictly counterproductive."
    )

    # 3. Deeper Task 3 probes on PEP(7,3,7) (16 seeds, max_nfev=2000) & PEP(9,4,8) (12 seeds, max_nfev=900)
    t0 = time.perf_counter()
    n_workers = min(16, max(4, (os.cpu_count() or 8) // 2))
    print(f"[Refine 3] Running deep LM/TRF probes on PEP(7,3,7) (16 seeds x 2000 nfev) & PEP(9,4,8) (12 seeds x 900 nfev)...")
    jobs_737 = [(7, 3, 7, k, "lm" if k < 10 else "trf", 2000) for k in range(16)]
    jobs_948 = [(9, 4, 8, k, "lm" if k < 8 else "trf", 900) for k in range(12)]
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        probes_737 = list(ex.map(_deep_probe_worker, jobs_737))
        probes_948 = list(ex.map(_deep_probe_worker, jobs_948))

    obs_737 = aggregate_obstruction_probes(7, 3, 7, probes_737, data["task2_asymptotic_syzygy_limits"]["p3_q7"])
    obs_948 = aggregate_obstruction_probes(9, 4, 8, probes_948, data["task2_asymptotic_syzygy_limits"]["p4_q8"])
    data["task3_obstruction_diagnosis"] = {
        "PEP(7,3,7)": obs_737,
        "PEP(9,4,8)": obs_948,
    }
    print(
        f"[Refine 3] Done in {time.perf_counter() - t0:.1f}s:\n"
        f"  PEP(7,3,7): {obs_737['clean_stuck_minima_count']}/{obs_737['total_seeds']} clean stuck, "
        f"zero_conv={obs_737['converged_zero_count']}, med_l2={obs_737['res_l2_median']:.3e}, "
        f"min_l2={obs_737['res_l2_min']:.3e}, med_null_frac={obs_737['nullspace_frac_median']:.5f}\n"
        f"  PEP(9,4,8): {obs_948['clean_stuck_minima_count']}/{obs_948['total_seeds']} clean stuck, "
        f"zero_conv={obs_948['converged_zero_count']}, med_l2={obs_948['res_l2_median']:.3e}, "
        f"min_l2={obs_948['res_l2_min']:.3e}, med_null_frac={obs_948['nullspace_frac_median']:.5f}"
    )

    # Verify lock and save updated JSON
    assert verify_lock(), "Referee lock failed!"
    with json_path.open("w", encoding="utf-8") as f:
        json.dump(data, f, indent=2)
    print(f"[Refine] Updated {json_path} successfully.")


if __name__ == "__main__":
    main()

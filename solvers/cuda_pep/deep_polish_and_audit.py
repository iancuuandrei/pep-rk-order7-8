r"""
Deep High-Precision GPU QR-LM Polish + Manifold Continuation + Exact Audit.

Runs AFTER Wave 1 (q=7) and Wave 2 (q=8) to:
  1. Take the top candidates per (s, p, q) (both lowest-residual AND highest-I_stab)
     and run 400 steps of un-squared equilibrated Batched QR-LM polish on RTX 5050
     to drive res_max as close to 1e-16 as possible!
  2. For exact (<1e-12) solutions that have I_stab=0 (like PEP(8,4,7) @ 1.11e-16 and
     PEP(11,4,8) @ 7.95e-14), spawn a focused 256-trajectory nullspace continuation
     targeting I_stab/s > 0.45 at <1e-13 residual!
  3. Also sweep bonus q=8 higher-DOF targets PEP(12,4,8) & PEP(11,5,8) if not yet present.
  4. Verify all saved JSONs in D:\pep-rk-arena\results\raw\cuda_pep\, check referee lock,
     and print a complete summary table.
"""

from __future__ import annotations

import hashlib
import json
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
import torch

ARENA_ROOT = Path(__file__).resolve().parent.parent.parent
if str(ARENA_ROOT) not in sys.path:
    sys.path.insert(0, str(ARENA_ROOT))

from arena.polisher import diagnose_svd_obstruction, eval_residual_and_jacobian_f64, pack_tableau
from referee.oracle import verify_lock
from solvers.cuda_pep.batched_lm_solver import (
    BatchedGPULMSolver,
    deduplicate_candidates,
    extract_candidate_record,
    generate_manifold_continuation_seeds,
    quality_rank_key,
)
from solvers.cuda_pep.run_sweeps import RAW_OUT_DIR, verify_and_save_candidates


def deep_qr_polish_target(s: int, p: int, q: int, polish_iters: int = 320, cont_n: int = 192) -> Dict[str, Any]:
    files = sorted(RAW_OUT_DIR.glob(f"PEP_{s}_{p}_{q}_cuda_*.json"))
    if not files:
        return {"s": s, "p": p, "q": q, "status": "no_files"}

    recs = [json.loads(fp.read_text(encoding="utf-8")) for fp in files]
    # Select up to 48 diverse candidates: top 16 lowest res, top 16 highest I_stab, top 16 best quality
    picked: List[Dict[str, Any]] = []
    seen = set()
    for sorter in [
        lambda r: r["res_max"],
        lambda r: (-r["I_stab_per_s"], r["res_max"]),
        lambda r: (-quality_rank_key(r), r["res_max"]),
    ]:
        for r in sorted(recs, key=sorter)[:16]:
            key = hashlib.sha256(json.dumps({"A": r["A"], "b": r["b"]}).encode()).hexdigest()[:12]
            if key not in seen and len(picked) < 48:
                picked.append(r)
                seen.add(key)

    solver = BatchedGPULMSolver(s, p, q, device="cuda")
    xs = np.asarray([pack_tableau(r["A"], r["b"]) for r in picked], dtype=np.float64)

    print(f"\n[Deep QR Polish] PEP({s},{p},{q}): polishing {len(picked)} top saved candidates ({polish_iters} QR iters)...", flush=True)
    out = solver.solve_batch(
        xs,
        phase1_iters=0,
        phase2_iters=60,
        polish_iters=polish_iters,
        tol_stop=1e-15,
        use_phase1=False,
        verbose=True,
    )

    new_recs: List[Dict[str, Any]] = []
    for i in range(len(picked)):
        rm = float(out["res_max"][i])
        if np.isfinite(rm) and rm < 1e-7 and rm < picked[i]["res_max"] * 0.8:
            new_recs.append(
                extract_candidate_record(
                    out["x"][i],
                    s,
                    p,
                    q,
                    rm,
                    float(out["res_l2"][i]),
                    out["alphas"][i],
                    strategy=f"{picked[i]['strategy']}_qrpol",
                    is_near_miss=False,
                )
            )

    # Focused high-precision continuation from all <1e-11 bases to hunt exact (<1e-13) + high I_stab!
    exact_xs = []
    for i in range(len(picked)):
        if np.isfinite(out["res_max"][i]) and out["res_max"][i] < 1e-11:
            exact_xs.append(out["x"][i])
    for r in picked:
        if r["res_max"] < 1e-11:
            exact_xs.append(np.asarray(pack_tableau(r["A"], r["b"]), dtype=np.float64))

    if exact_xs and cont_n > 0:
        base_arr = np.asarray(exact_xs[:12], dtype=np.float64)
        print(f"  [Exact-Basin Continuation] PEP({s},{p},{q}): {cont_n} trajs from {len(base_arr)} exact (<1e-11) bases...", flush=True)
        xc, _ = generate_manifold_continuation_seeds(solver, base_arr, n_total=cont_n, rng_seed=8888 + s * 31 + q)
        out_c = solver.solve_batch(
            xc,
            phase1_iters=60,
            phase2_iters=180,
            polish_iters=180,
            tol_stop=1e-15,
            use_phase1=True,
            profile_override="mixed_cont",
            verbose=True,
        )
        for i in range(cont_n):
            rm = float(out_c["res_max"][i])
            if np.isfinite(rm) and rm < 1e-7:
                new_recs.append(
                    extract_candidate_record(
                        out_c["x"][i],
                        s,
                        p,
                        q,
                        rm,
                        float(out_c["res_l2"][i]),
                        out_c["alphas"][i],
                        strategy=f"cuda_lm_exactcont_{out_c['profiles'][i]}",
                        is_near_miss=False,
                    )
                )

    saved_new = 0
    if new_recs:
        # Deduplicate against existing saved records (keep only genuinely improved/novel ones)
        dedup_new = deduplicate_candidates(new_recs, dist_tol=4e-3)
        # Save top 20 newly improved/exact candidates
        paths = verify_and_save_candidates(dedup_new, s, p, q, max_save=20)
        saved_new = len(paths)
        print(
            f"  --> Saved {saved_new} deep-polished candidates for PEP({s},{p},{q})! "
            f"Best new res={min(r['res_max'] for r in dedup_new):.2e}, "
            f"best exact(<1e-12) I/s={max((r['I_stab_per_s'] for r in dedup_new if r['res_max'] < 1e-12), default=0.0):.4f}",
            flush=True,
        )
    torch.cuda.empty_cache()
    return {"s": s, "p": p, "q": q, "saved_new": saved_new}


def audit_all_saved() -> None:
    assert verify_lock(), "ANTI-CHEAT BLOCK: referee/LOCK.sha256 failed!"
    all_files = sorted(RAW_OUT_DIR.glob("PEP_*.json"))
    by_target: Dict[Tuple[int, int, int], List[Tuple[Path, Dict[str, Any]]]] = {}
    for fp in all_files:
        d = json.loads(fp.read_text(encoding="utf-8"))
        # Verify required schema keys
        for k in ("s", "p", "q", "strategy", "res_max", "res_l2", "max_coeff", "I_stab_per_s", "A", "b"):
            assert k in d, f"Missing key {k} in {fp}"
        by_target.setdefault((d["s"], d["p"], d["q"]), []).append((fp, d))

    print("\n" + "=" * 106)
    print(f"FINAL AUDIT OF ALL SAVED CANDIDATES IN {RAW_OUT_DIR} ({len(all_files)} total JSON files)")
    print("=" * 106)
    header = (
        f"{'Target':12s} | {'Files':>5s} | {'<1e-7':>5s} | {'<1e-12':>6s} | "
        f"{'Min res_max':>11s} | {'Max I/s (all)':>13s} | {'Max I/s (<1e-12)':>16s} | {'Min maxC':>8s} | {'Best (<1e-12) maxC':>18s}"
    )
    print(header)
    print("-" * len(header))

    audit_rows = []
    for (s, p, q), items in sorted(by_target.items(), key=lambda kv: (kv[0][2], kv[0][0], kv[0][1])):
        recs = [d for _, d in items]
        c7 = [r for r in recs if r["res_max"] < 1e-7]
        c12 = [r for r in recs if r["res_max"] < 1e-12]
        min_r = min(r["res_max"] for r in recs)
        max_i_all = max((r["I_stab_per_s"] for r in c7), default=0.0)
        max_i_12 = max((r["I_stab_per_s"] for r in c12), default=-1.0)
        min_c = min((r["max_coeff"] for r in c7), default=min(r["max_coeff"] for r in recs))
        min_c_12 = min((r["max_coeff"] for r in c12), default=-1.0)

        i12_str = f"{max_i_12:.4f}" if max_i_12 >= 0 else "   N/A"
        c12_str = f"{min_c_12:.2f}" if min_c_12 >= 0 else "   N/A"
        print(
            f"PEP({s:2d},{p},{q}) | {len(recs):5d} | {len(c7):5d} | {len(c12):6d} | "
            f"{min_r:11.2e} | {max_i_all:13.4f} | {i12_str:>16s} | {min_c:8.2f} | {c12_str:>18s}"
        )

        # SVD diagnosis on the single lowest-residual method for targets without <1e-12
        best_fp, best_d = min(items, key=lambda it: it[1]["res_max"])
        svd_info = None
        if not c12:
            diag = diagnose_svd_obstruction(best_d["A"], best_d["b"], p=p, q=q, top_k=2)
            svd_info = {
                "rank": diag["jacobian_rank"],
                "n_eqs": diag["n_eqs"],
                "n_vars": diag["n_vars"],
                "null_frac": round(diag["nullspace_obstruction_fraction"], 4),
            }

        audit_rows.append(
            {
                "target": f"PEP({s},{p},{q})",
                "s": s,
                "p": p,
                "q": q,
                "n_files": len(recs),
                "n_lt_1e7": len(c7),
                "n_lt_1e12": len(c12),
                "min_res_max": min_r,
                "max_I_stab_per_s_all": max_i_all,
                "max_I_stab_per_s_1e12": max_i_12 if max_i_12 >= 0 else None,
                "min_max_coeff": min_c,
                "min_max_coeff_1e12": min_c_12 if min_c_12 >= 0 else None,
                "best_file": str(best_fp),
                "svd_diag": svd_info,
            }
        )

    audit_path = ARENA_ROOT / "solvers" / "cuda_pep" / "final_audit.json"
    audit_path.write_text(json.dumps(audit_rows, indent=2), encoding="utf-8")
    print(f"\nAudit saved to {audit_path}")
    print("Referee SHA-256 lock verified: PASS")


def main() -> None:
    assert verify_lock(), "ANTI-CHEAT BLOCK: referee/LOCK.sha256 failed!"
    # Deep polish + exact-basin continuation on our key targets
    polish_targets = [
        (8, 4, 7, 300, 256),
        (11, 4, 8, 280, 256),
        (10, 4, 8, 280, 256),
        (12, 4, 8, 260, 192),
        (11, 5, 8, 260, 192),
        (12, 5, 8, 260, 192),
        (10, 5, 8, 240, 128),
        (9, 4, 8, 240, 128),
        (7, 3, 7, 240, 128),
        (7, 4, 7, 240, 128),
    ]
    for s, p, q, pi, cn in polish_targets:
        deep_qr_polish_target(s, p, q, polish_iters=pi, cont_n=cn)

    audit_all_saved()


if __name__ == "__main__":
    main()

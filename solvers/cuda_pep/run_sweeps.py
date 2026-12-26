r"""
RTX 5050 Massively Parallel Sweep Orchestrator for PEP(s, p, q) Discovery.

Sweeps q=7 (s=7,8,9; p=3,4) and q=8 (s=9,10,11,12; p=4,5), applies Phase-3
nullspace manifold continuation on converged solutions to maximize I_stab/s and
minimize max_coeff, deduplicates basins, verifies against arena/polisher.py,
and saves clean candidate JSONs to D:\pep-rk-arena\results\raw\cuda_pep\.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
import time
from collections import Counter
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
import torch

ARENA_ROOT = Path(__file__).resolve().parent.parent.parent
if str(ARENA_ROOT) not in sys.path:
    sys.path.insert(0, str(ARENA_ROOT))

from arena.polisher import eval_residual_and_jacobian_f64, pack_tableau
from referee.oracle import verify_lock
from solvers.cuda_pep.batched_lm_solver import (
    BatchedGPULMSolver,
    deduplicate_candidates,
    extract_candidate_record,
    generate_diverse_seeds,
    generate_manifold_continuation_seeds,
    quality_rank_key,
)

RAW_OUT_DIR = ARENA_ROOT / "results" / "raw" / "cuda_pep"
SUMMARY_PATH = ARENA_ROOT / "solvers" / "cuda_pep" / "sweep_summary.json"


def _stability_bin(i_per_s: float) -> str:
    if i_per_s <= 1e-6:
        return "I0"
    if i_per_s < 0.20:
        return "I1"
    if i_per_s < 0.45:
        return "I2"
    return "I3"


def _clean_bin(max_c: float) -> str:
    if max_c <= 3.0:
        return "C0"
    if max_c <= 10.0:
        return "C1"
    if max_c <= 30.0:
        return "C2"
    return "C3"


def _select_diverse_to_save(
    dedup: List[Dict[str, Any]], max_save: int = 80
) -> List[Dict[str, Any]]:
    """
    If <= max_save distinct candidates exist, save EVERY single one.
    Otherwise preserve full MAP-Elites coverage across (I_bin, C_bin) plus top quality.
    """
    if len(dedup) <= max_save:
        return dedup

    # First take top 4 from each (I_bin, C_bin) cell
    by_cell: Dict[str, List[Dict[str, Any]]] = {}
    for rec in dedup:
        cell = f"{_stability_bin(rec['I_stab_per_s'])}_{_clean_bin(rec['max_coeff'])}"
        by_cell.setdefault(cell, []).append(rec)

    selected: List[Dict[str, Any]] = []
    seen_ids = set()

    # ALWAYS guarantee top 15 lowest-residual candidates are saved (never drop a 1e-16 exact root!)
    for rec in sorted(dedup, key=lambda r: (r["res_max"], -quality_rank_key(r)))[:15]:
        rid = id(rec)
        if rid not in seen_ids:
            selected.append(rec)
            seen_ids.add(rid)

    # Take top 6 from each (I_bin, C_bin) MAP-Elites cell
    for cell, items in sorted(by_cell.items()):
        items_sorted = sorted(items, key=lambda r: (-quality_rank_key(r), r["res_max"]))
        for rec in items_sorted[:6]:
            rid = id(rec)
            if rid not in seen_ids:
                selected.append(rec)
                seen_ids.add(rid)

    # Fill remaining slots with globally best quality (and best lowest max_coeff / highest I_stab)
    for rec in sorted(dedup, key=lambda r: (-quality_rank_key(r), r["res_max"])):
        if len(selected) >= max_save:
            break
        if id(rec) not in seen_ids:
            selected.append(rec)
            seen_ids.add(id(rec))

    return sorted(selected, key=lambda r: (-quality_rank_key(r), r["res_max"]))


def verify_and_save_candidates(
    records: List[Dict[str, Any]],
    s: int,
    p: int,
    q: int,
    out_dir: Path = RAW_OUT_DIR,
    max_save: int = 80,
) -> List[str]:
    out_dir.mkdir(parents=True, exist_ok=True)
    to_save = _select_diverse_to_save(records, max_save=max_save)
    saved_paths: List[str] = []

    for rank, rec in enumerate(to_save, start=1):
        # Cross-verify residual against referee/polisher float64 evaluator
        x_vec = np.asarray(pack_tableau(rec["A"], rec["b"]), dtype=np.float64)
        r_ref, _ = eval_residual_and_jacobian_f64(x_vec, s, p, q)
        ref_max = float(np.max(np.abs(r_ref)))
        ref_l2 = float(np.linalg.norm(r_ref))
        # Update with reference-verified residuals
        rec["res_max"] = ref_max
        rec["res_l2"] = ref_l2

        # Clean JSON schema with all required fields at top level
        payload = {
            "s": rec["s"],
            "p": rec["p"],
            "q": rec["q"],
            "strategy": rec["strategy"],
            "res_max": rec["res_max"],
            "res_l2": rec["res_l2"],
            "max_coeff": rec["max_coeff"],
            "I_stab_per_s": rec["I_stab_per_s"],
            "I_stab": rec["I_stab"],
            "max_abs_A": rec["max_abs_A"],
            "max_abs_b": rec["max_abs_b"],
            "b_l1": rec["b_l1"],
            "c_min": rec["c_min"],
            "c_max": rec["c_max"],
            "is_near_miss": rec["is_near_miss"],
            "A": rec["A"],
            "b": rec["b"],
        }

        h = hashlib.sha256(json.dumps({"A": rec["A"], "b": rec["b"]}).encode()).hexdigest()[:8]
        if rec["is_near_miss"]:
            fname = f"PEP_{s}_{p}_{q}_cuda_nearmiss_{rank:02d}_{h}.json"
        else:
            i_tag = int(round(rec["I_stab_per_s"] * 1000))
            c_tag = min(9999, int(round(rec["max_coeff"] * 10)))
            fname = f"PEP_{s}_{p}_{q}_cuda_{rank:02d}_I{i_tag:04d}_C{c_tag:04d}_{h}.json"

        fpath = out_dir / fname
        fpath.write_text(json.dumps(payload, indent=2), encoding="utf-8")
        saved_paths.append(str(fpath))

    return saved_paths


def sweep_target(
    s: int,
    p: int,
    q: int,
    batch_size: int,
    n_rounds: int = 1,
    phase1_iters: int = 110,
    phase2_iters: int = 240,
    polish_iters: int = 140,
    cont_batch: int = 256,
    warm_pool: Optional[Sequence[Tuple[np.ndarray, np.ndarray]]] = None,
    seed_base: int = 202601,
    save_results: bool = True,
    max_save: int = 60,
    hard_target: bool = False,
) -> Dict[str, Any]:
    """
    Run multi-round batched GPU LM sweep + Phase-3 manifold continuation for PEP(s, p, q).
    """
    t0 = time.perf_counter()
    print(f"\n{'='*78}")
    print(f"TARGET PEP({s}, {p}, {q}) | B={batch_size} x {n_rounds} round(s) | cont={cont_batch}")
    print(f"{'='*78}")

    solver = BatchedGPULMSolver(s, p, q, device="cuda")
    converged_recs: List[Dict[str, Any]] = []
    near_miss_recs: List[Dict[str, Any]] = []
    total_trajs = 0
    best_overall_res = float("inf")

    for rnd in range(n_rounds):
        rng_seed = seed_base + rnd * 10007 + s * 131 + p * 17 + q * 7
        xs, fams = generate_diverse_seeds(
            s, p, q, batch_size=batch_size, rng_seed=rng_seed, warm_pool=warm_pool
        )
        # For hard targets on later rounds, run pure exact without Phase 1 distraction
        use_p1 = not (hard_target and (rnd % 2 == 1))
        prof_ovr = "pure" if not use_p1 else None

        out = solver.solve_batch(
            xs,
            phase1_iters=phase1_iters if use_p1 else 0,
            phase2_iters=phase2_iters + (80 if not use_p1 else 0),
            polish_iters=polish_iters,
            use_phase1=use_p1,
            profile_override=prof_ovr,
            verbose=True,
        )
        total_trajs += batch_size

        rmax = out["res_max"]
        best_overall_res = min(best_overall_res, float(np.nanmin(rmax)))

        # Collect converged (< 1e-7) and top near-misses
        for i in range(batch_size):
            if np.isfinite(rmax[i]) and rmax[i] < 1e-7:
                strat = f"cuda_lm_{fams[i]}_{out['profiles'][i]}"
                converged_recs.append(
                    extract_candidate_record(
                        out["x"][i],
                        s,
                        p,
                        q,
                        float(rmax[i]),
                        float(out["res_l2"][i]),
                        out["alphas"][i],
                        strategy=strat,
                        is_near_miss=False,
                    )
                )

        # Keep top 10 near-misses per round in case none converge
        finite_idx = np.where(np.isfinite(rmax))[0]
        if len(finite_idx) > 0:
            order = finite_idx[np.argsort(rmax[finite_idx])[:10]]
            for i in order:
                if rmax[i] >= 1e-7:
                    strat = f"cuda_lm_{fams[i]}_{out['profiles'][i]}"
                    near_miss_recs.append(
                        extract_candidate_record(
                            out["x"][i],
                            s,
                            p,
                            q,
                            float(rmax[i]),
                            float(out["res_l2"][i]),
                            out["alphas"][i],
                            strategy=strat,
                            is_near_miss=True,
                        )
                    )

        # Free cached GPU blocks between rounds
        torch.cuda.empty_cache()

    # Phase 3: Manifold Continuation on converged solutions to hunt C0_ultra_clean & I3_high!
    if converged_recs and cont_batch > 0:
        dedup_pre = deduplicate_candidates(converged_recs, dist_tol=5e-3)
        # Pick up to 16 diverse best bases (mix of best quality, lowest max_coeff, highest I_stab)
        bases: List[Dict[str, Any]] = []
        seen_b = set()
        for sorter in [
            lambda r: -quality_rank_key(r),
            lambda r: r["max_coeff"],
            lambda r: -r["I_stab_per_s"],
            lambda r: r["res_max"],
        ]:
            for rec in sorted(dedup_pre, key=sorter)[:6]:
                if id(rec) not in seen_b and len(bases) < 16:
                    bases.append(rec)
                    seen_b.add(id(rec))

        base_xs = np.asarray([pack_tableau(r["A"], r["b"]) for r in bases], dtype=np.float64)
        print(f"  [Phase-3 Continuation] Spawning {cont_batch} manifold-continuation trajectories from {len(bases)} bases...")
        xc, _ = generate_manifold_continuation_seeds(solver, base_xs, n_total=cont_batch, rng_seed=seed_base + 777)

        # Run ALL Phase-3 continuation trajectories in ONE single GPU batch (half clean_stab, half ultra_stab)!
        out_c = solver.solve_batch(
            xc,
            phase1_iters=75,
            phase2_iters=140,
            polish_iters=60,
            use_phase1=True,
            profile_override="mixed_cont",
            verbose=True,
        )
        total_trajs += xc.shape[0]
        rmax_c = out_c["res_max"]
        for i in range(xc.shape[0]):
            if np.isfinite(rmax_c[i]) and rmax_c[i] < 1e-7:
                converged_recs.append(
                    extract_candidate_record(
                        out_c["x"][i],
                        s,
                        p,
                        q,
                        float(rmax_c[i]),
                        float(out_c["res_l2"][i]),
                        out_c["alphas"][i],
                        strategy=f"cuda_lm_cont_{out_c['profiles'][i]}",
                        is_near_miss=False,
                    )
                )
        torch.cuda.empty_cache()

    elapsed = time.perf_counter() - t0
    dedup_conv = deduplicate_candidates(converged_recs, dist_tol=5e-3)
    dedup_nm = deduplicate_candidates(near_miss_recs, dist_tol=5e-3)[:5]

    saved_paths: List[str] = []
    if save_results:
        if dedup_conv:
            saved_paths = verify_and_save_candidates(dedup_conv, s, p, q, max_save=max_save)
        elif dedup_nm:
            saved_paths = verify_and_save_candidates(dedup_nm[:3], s, p, q, max_save=3)

    # Print target summary
    print(f"  --> PEP({s},{p},{q}) DONE in {elapsed:.1f}s ({total_trajs} total trajs):", flush=True)
    if dedup_conv:
        best_q = dedup_conv[0]
        best_i = max(dedup_conv, key=lambda r: r["I_stab_per_s"])
        best_c = min(dedup_conv, key=lambda r: r["max_coeff"])
        best_r = min(dedup_conv, key=lambda r: r["res_max"])
        n_pos_i = sum(1 for r in dedup_conv if r["I_stab_per_s"] > 1e-4)
        n_clean = sum(1 for r in dedup_conv if r["max_coeff"] <= 10.0)
        n_ultra = sum(1 for r in dedup_conv if r["max_coeff"] <= 3.0)
        n_1e12 = sum(1 for r in dedup_conv if r["res_max"] < 1e-12)
        n_1e10 = sum(1 for r in dedup_conv if r["res_max"] < 1e-10)
        print(
            f"      Converged (<1e-7): {len(converged_recs)} raw -> {len(dedup_conv)} distinct "
            f"(saved {len(saved_paths)}) | <1e-10: {n_1e10} | <1e-12: {n_1e12} | "
            f"I>0: {n_pos_i} | C<=10: {n_clean} | C<=3: {n_ultra}",
            flush=True,
        )
        print(
            f"      Lowest res  : res={best_r['res_max']:.2e}, I/s={best_r['I_stab_per_s']:.4f}, "
            f"maxC={best_r['max_coeff']:.2f} ({best_r['strategy']})",
            flush=True,
        )
        print(
            f"      Best overall: res={best_q['res_max']:.2e}, I/s={best_q['I_stab_per_s']:.4f}, "
            f"maxC={best_q['max_coeff']:.2f} ({best_q['strategy']})",
            flush=True,
        )
        print(
            f"      Best I_stab : res={best_i['res_max']:.2e}, I/s={best_i['I_stab_per_s']:.4f}, "
            f"maxC={best_i['max_coeff']:.2f} ({best_i['strategy']})",
            flush=True,
        )
        print(
            f"      Cleanest    : res={best_c['res_max']:.2e}, I/s={best_c['I_stab_per_s']:.4f}, "
            f"maxC={best_c['max_coeff']:.2f} ({best_c['strategy']})",
            flush=True,
        )
        fam_counts = Counter(r["strategy"] for r in dedup_conv)
        print(f"      Top strategies: {fam_counts.most_common(5)}", flush=True)
    else:
        print(
            f"      NO convergence <1e-7! Best near-miss res_max={best_overall_res:.3e} "
            f"(saved {len(saved_paths)} near-misses)",
            flush=True,
        )
        for nm in dedup_nm[:3]:
            print(
                f"      Near-miss: res={nm['res_max']:.3e}, l2={nm['res_l2']:.3e}, "
                f"maxC={nm['max_coeff']:.2f}, I/s={nm['I_stab_per_s']:.4f} ({nm['strategy']})",
                flush=True,
            )

    return {
        "s": s,
        "p": p,
        "q": q,
        "total_trajs": total_trajs,
        "elapsed_s": round(elapsed, 2),
        "raw_converged": len(converged_recs),
        "distinct_converged": len(dedup_conv),
        "distinct_1e12": sum(1 for r in dedup_conv if r["res_max"] < 1e-12),
        "saved_count": len(saved_paths),
        "best_res_max": best_overall_res if not dedup_conv else min(r["res_max"] for r in dedup_conv),
        "best_I_stab_per_s": max((r["I_stab_per_s"] for r in dedup_conv), default=0.0),
        "min_max_coeff": min((r["max_coeff"] for r in dedup_conv), default=float("inf")),
        "best_quality_rec": (
            {
                "res_max": dedup_conv[0]["res_max"],
                "max_coeff": dedup_conv[0]["max_coeff"],
                "I_stab_per_s": dedup_conv[0]["I_stab_per_s"],
                "strategy": dedup_conv[0]["strategy"],
            }
            if dedup_conv
            else None
        ),
        "saved_paths": saved_paths,
        "top_tableaux": [
            (np.asarray(r["A"], dtype=np.float64), np.asarray(r["b"], dtype=np.float64))
            for r in dedup_conv[:8]
        ],
    }


def _save_summary_incremental(new_summaries: List[Dict[str, Any]]) -> None:
    by_key: Dict[Tuple[int, int, int], Dict[str, Any]] = {}
    if SUMMARY_PATH.exists():
        for r in json.loads(SUMMARY_PATH.read_text(encoding="utf-8")):
            by_key[(r["s"], r["p"], r["q"])] = r
    for r in new_summaries:
        by_key[(r["s"], r["p"], r["q"])] = r
    merged = sorted(by_key.values(), key=lambda r: (r["q"], r["s"], r["p"]))
    SUMMARY_PATH.write_text(json.dumps(merged, indent=2), encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser(description="RTX 5050 Batched GPU PEP-RK Sweep")
    parser.add_argument("--smoke", action="store_true", help="Fast smoke test on PEP(8,4,7) & PEP(10,4,8)")
    parser.add_argument("--wave", choices=["all", "q7", "q8", "bonus"], default="all")
    args = parser.parse_args()

    assert verify_lock(), "ANTI-CHEAT BLOCK: referee/LOCK.sha256 failed!"
    print(f"GPU: {torch.cuda.get_device_name(0)} | PyTorch {torch.__version__} | CUDA {torch.version.cuda}", flush=True)

    if args.smoke:
        sweep_target(8, 4, 7, batch_size=512, n_rounds=1, phase1_iters=90, phase2_iters=200, polish_iters=80, cont_batch=128, save_results=False)
        sweep_target(10, 4, 8, batch_size=256, n_rounds=1, phase1_iters=90, phase2_iters=200, polish_iters=80, cont_batch=64, save_results=False)
        return

    all_summaries: List[Dict[str, Any]] = []
    q7_warm_pool: List[Tuple[np.ndarray, np.ndarray]] = []
    q8_warm_pool: List[Tuple[np.ndarray, np.ndarray]] = []

    if args.wave in ("all", "q7"):
        # --- Wave 1: q = 7 (s = 9, 8, 7; p = 3, 4) ---
        q7_plan = [
            # (s, p, q, B, rounds, p1, p2, pol, cont, hard)
            (9, 4, 7, 1024, 1, 90, 240, 100, 256, False),
            (8, 3, 7, 1536, 2, 90, 260, 120, 320, False),
            (8, 4, 7, 1536, 2, 90, 280, 140, 384, True),
            (7, 3, 7, 1536, 2, 80, 300, 140, 256, True),
            (7, 4, 7, 1536, 2, 80, 300, 140, 256, True),
        ]
        for s, p, q, B, rnds, p1, p2, pol, cont, hard in q7_plan:
            res = sweep_target(
                s, p, q, batch_size=B, n_rounds=rnds,
                phase1_iters=p1, phase2_iters=p2, polish_iters=pol,
                cont_batch=cont, warm_pool=q7_warm_pool if s >= 8 else None,
                save_results=True, max_save=50, hard_target=hard,
            )
            q7_warm_pool.extend(res.pop("top_tableaux"))
            all_summaries.append(res)
            _save_summary_incremental(all_summaries)

    if args.wave in ("all", "q8"):
        # Load best previously saved exact q=7 methods (lowest res_max first!) for warm-seeding q=8!
        if not q7_warm_pool and RAW_OUT_DIR.exists():
            q7_loaded = []
            for fp in RAW_OUT_DIR.glob("PEP_*_*_7_*.json"):
                if "nearmiss" in fp.name:
                    continue
                d = json.loads(fp.read_text(encoding="utf-8"))
                q7_loaded.append(d)
            q7_loaded.sort(key=lambda d: (0 if d["res_max"] < 1e-12 else 1, d["res_max"], -d["I_stab_per_s"]))
            for d in q7_loaded[:16]:
                q7_warm_pool.append((np.asarray(d["A"], dtype=np.float64), np.asarray(d["b"], dtype=np.float64)))
            print(f"Loaded {len(q7_warm_pool)} best q=7 methods into warm pool (min res={q7_loaded[0]['res_max']:.2e}).", flush=True)

        # --- Wave 2: q = 8 (s = 12, 11, 10, 9; p = 4, 5) ---
        q8_plan = [
            (11, 4, 8, 768, 2, 85, 250, 120, 256, False),
            (10, 4, 8, 1024, 2, 85, 270, 130, 256, True),
            (10, 5, 8, 1024, 2, 80, 280, 130, 256, True),
            (9, 4, 8, 1024, 2, 80, 280, 130, 256, True),
        ]
        for s, p, q, B, rnds, p1, p2, pol, cont, hard in q8_plan:
            wp = q7_warm_pool + q8_warm_pool
            res = sweep_target(
                s, p, q, batch_size=B, n_rounds=rnds,
                phase1_iters=p1, phase2_iters=p2, polish_iters=pol,
                cont_batch=cont, warm_pool=wp if wp else None,
                save_results=True, max_save=50, hard_target=hard,
            )
            q8_warm_pool.extend(res.pop("top_tableaux"))
            all_summaries.append(res)
            _save_summary_incremental(all_summaries)

    if args.wave in ("all", "bonus"):
        if not q7_warm_pool and RAW_OUT_DIR.exists():
            for fp in sorted(RAW_OUT_DIR.glob("PEP_*_*_7_*.json"))[:16]:
                if "nearmiss" in fp.name:
                    continue
                d = json.loads(fp.read_text(encoding="utf-8"))
                q7_warm_pool.append((np.asarray(d["A"], dtype=np.float64), np.asarray(d["b"], dtype=np.float64)))
        if not q8_warm_pool and RAW_OUT_DIR.exists():
            for fp in sorted(RAW_OUT_DIR.glob("PEP_*_*_8_*.json"))[:16]:
                if "nearmiss" in fp.name:
                    continue
                d = json.loads(fp.read_text(encoding="utf-8"))
                q8_warm_pool.append((np.asarray(d["A"], dtype=np.float64), np.asarray(d["b"], dtype=np.float64)))
        wp = q7_warm_pool + q8_warm_pool
        bonus_plan = [
            (12, 4, 8, 512, 1, 80, 240, 120, 192, False),
            (11, 5, 8, 640, 1, 80, 260, 120, 192, True),
            (12, 5, 8, 512, 1, 80, 260, 120, 192, True),
        ]
        for s, p, q, B, rnds, p1, p2, pol, cont, hard in bonus_plan:
            res = sweep_target(
                s, p, q, batch_size=B, n_rounds=rnds,
                phase1_iters=p1, phase2_iters=p2, polish_iters=pol,
                cont_batch=cont, warm_pool=wp if wp else None,
                save_results=True, max_save=40, hard_target=hard,
            )
            q8_warm_pool.extend(res.pop("top_tableaux"))
            all_summaries.append(res)
            _save_summary_incremental(all_summaries)

    print(f"\nSaved sweep summary to {SUMMARY_PATH}", flush=True)


if __name__ == "__main__":
    main()

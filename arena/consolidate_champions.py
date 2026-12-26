"""
Consolidate, polish (where needed), independently certify through the SHA-256-locked
Referee, and archive the standout champions across ALL 5 solver islands into
D:\pep-rk-arena\arena\state.json and D:\pep-rk-arena\results\PEP_CHAMPIONS_CATALOG.json.
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path
from typing import List, Tuple

ARENA_ROOT = Path(__file__).resolve().parent.parent
if str(ARENA_ROOT) not in sys.path:
    sys.path.insert(0, str(ARENA_ROOT))

from arena.archive import PEPShinkaArena, STATE_PATH  # noqa: E402
from referee.oracle import verify_lock  # noqa: E402

# Curated top candidates from all 5 islands:
# (island, strategy_tag, relative_path_under_results_raw, needs_mp_polish)
CANDIDATES: List[Tuple[str, str, str, bool]] = [
    # --- Island Astra (Rust + Rayon + Double-Double) ---
    ("astra_rust", "c2d1_clean", "rust_pep/g1_8_4_7_c2d1_000001_hit.json", False),
    ("astra_rust", "c2d1_stab", "rust_pep/fine84_8_4_7_c2d1_000069_hit.json", False),
    ("astra_rust", "free_stab", "rust_pep/cont83_8_3_7_free_000000_hit.json", False),
    ("astra_rust", "c2d1_high_stab", "rust_pep/fine94_9_4_7_c2d1_000029_hit.json", False),
    ("astra_rust", "c2d1_stab", "rust_pep/cont95_9_5_7_c2d1_000081_hit.json", False),
    ("astra_rust", "c2d1_clean", "rust_pep/g1_9_5_7_c2d1_000004_hit.json", False),
    ("astra_rust", "c2d1", "rust_pep/final104_10_4_8_c2d1_000000_hit.json", False),
    ("astra_rust", "c2d1", "rust_pep/final105_10_5_8_c2d1_000009_hit.json", False),
    ("astra_rust", "c2d1_stab", "rust_pep/sweep114_11_4_8_c2d1_000014_hit.json", False),
    ("astra_rust", "c3d1_p6", "rust_pep/g1q8_11_4_8_c3d1_000049_hit.json", False),
    ("astra_rust", "c2d1", "rust_pep/cont124_12_4_8_c2d1_000000_hit.json", False),
    ("astra_rust", "c3d1_p6", "rust_pep/g1_12_4_8_c3d1_000021_hit.json", False),

    # --- Island Neon-GPU (RTX 5050 Batched FP64 -> polish to 256-bit!) ---
    ("neon_gpu", "rtx5050_lm_stab", "cuda_pep/PEP_8_3_7_cuda_01_I0547_C0006_5a003084.json", True),
    ("neon_gpu", "rtx5050_lm_clean", "cuda_pep/PEP_8_3_7_cuda_04_I0499_C0004_9089f458.json", True),
    ("neon_gpu", "rtx5050_lm_clean", "cuda_pep/PEP_8_4_7_cuda_10_I0000_C0006_0057885b.json", True),
    ("neon_gpu", "rtx5050_lm_stab", "cuda_pep/PEP_9_4_7_cuda_01_I0577_C0005_47785aa2.json", True),
    ("neon_gpu", "rtx5050_lm_clean", "cuda_pep/PEP_9_4_7_cuda_18_I0475_C0003_5618d3f4.json", True),
    ("neon_gpu", "rtx5050_lm", "cuda_pep/PEP_11_4_8_cuda_06_I0176_C0007_8872c072.json", True),

    # --- Island Opus-CPP-VarPro (C++20/OpenMP/__float128) ---
    ("opus_cpp", "varpro_stab", "cpp_pep/PEP_8_4_7_cpp_3fff402387.json", False),
    ("opus_cpp", "varpro_clean", "cpp_pep/PEP_8_4_7_cpp_3f189b0ece.json", False),
    ("opus_cpp", "varpro_high_stab", "cpp_pep/PEP_8_4_7_cpp_1e95882e50.json", False),
    ("opus_cpp", "varpro_high_stab", "cpp_pep/PEP_8_3_7_cpp_81ea12976b.json", False),
    ("opus_cpp", "varpro_clean", "cpp_pep/PEP_8_3_7_cpp_a2d29d4c20.json", False),
    ("opus_cpp", "varpro_p5", "cpp_pep/PEP_8_5_7_cpp_b917f3d371.json", False),
    ("opus_cpp", "varpro_q8_clean", "cpp_pep/PEP_10_4_8_cpp_03adef17bc.json", False),
    ("opus_cpp", "varpro_q8_stab", "cpp_pep/PEP_10_4_8_cpp_c442a6c786.json", False),
    ("opus_cpp", "varpro_q8_p5", "cpp_pep/PEP_10_5_8_cpp_fc40be4051.json", False),
    ("opus_cpp", "varpro_q8_s11", "cpp_pep/PEP_11_4_8_cpp_07ea60d059.json", False),

    # --- Island Opus-Homotopy (Stage Pruning + Manifold Optimization, 70-digit!) ---
    ("opus_homotopy", "manifold_opt", "homotopy/PEP_6_2_7_free_multistart_manifold_opt_4c491ff23e.json", False),
    ("opus_homotopy", "manifold_opt", "homotopy/PEP_7_2_7_free_multistart_manifold_opt_1ed4de86bd.json", False),
    ("opus_homotopy", "manifold_opt_maxI", "homotopy/PEP_8_3_7_free_lift_deflated_manifold_opt_085892627b.json", False),
    ("opus_homotopy", "manifold_opt_clean", "homotopy/PEP_8_3_7_free_lift_deflated_manifold_opt_f12b05acba.json", False),
    ("opus_homotopy", "manifold_opt_maxI", "homotopy/PEP_8_4_7_multistart_D1C2_manifold_opt_f4ecbc598f.json", False),
    ("opus_homotopy", "manifold_opt_clean", "homotopy/PEP_8_4_7_free_lift_deflated_bbbfa9a7d1.json", False),
    ("opus_homotopy", "prune_RK97", "homotopy/PEP_8_4_7_prune_RK97_manifold_opt_99f65da61a.json", False),
    ("opus_homotopy", "manifold_opt_p5", "homotopy/PEP_8_5_7_multistart_D1C2_manifold_opt_4a1ff9efff.json", False),
    ("opus_homotopy", "order_lift_p6", "homotopy/PEP_8_6_7_free_lift_deflated_manifold_opt_4551a82984.json", False),
    ("opus_homotopy", "manifold_opt_q8", "homotopy/PEP_8_2_8_lift_deflated_manifold_opt_a766a8d9e7.json", False),
    ("opus_homotopy", "manifold_opt_q8", "homotopy/PEP_9_2_8_free_multistart_manifold_opt_e5d36e3713.json", False),
    ("opus_homotopy", "manifold_opt_q8", "homotopy/PEP_10_4_8_lift_deflated_manifold_opt_14894cd814.json", False),
    ("opus_homotopy", "prune_DOP853", "homotopy/PEP_10_4_8_prune_DOP853_manifold_opt_fd1a57347b.json", False),
    ("opus_homotopy", "manifold_opt_q8_p5", "homotopy/PEP_10_5_8_lift_deflated_manifold_opt_4fecc826b7.json", False),
    ("opus_homotopy", "prune_DOP853_maxI", "homotopy/PEP_11_4_8_prune_DOP853_manifold_opt_1068107c48.json", False),
    ("opus_homotopy", "prune_DOP853_clean", "homotopy/PEP_11_4_8_prune_DOP853_manifold_opt_5d777fc9cc.json", False),
    ("opus_homotopy", "prune_DOP853_p5", "homotopy/PEP_11_5_8_prune_DOP853_raise_p_manifold_opt_a7b96eb535.json", False),

    # --- Island Opus-Algebra (deformed_C2D1 + C2D1 symbolic families, 60-digit!) ---
    ("opus_algebra", "deformed_C2D1", "algebra/PEP_6_2_7_deformed_C2D1_0a1219475c.json", False),
    ("opus_algebra", "deformed_C2D1_stab", "algebra/PEP_7_2_7_deformed_C2D1_family_d6632e901c.json", False),
    ("opus_algebra", "deformed_C2D1_q8", "algebra/PEP_8_2_8_deformed_C2D1_reg_1a6c306b8b.json", False),
]


def _discover_extra_algebra() -> List[Tuple[str, str, str, bool]]:
    """Also pull best algebra candidates for (9,6,7) and (11,7,8)."""
    alg_dir = ARENA_ROOT / "results" / "raw" / "algebra"
    extras = []
    for prefix, tag in [("PEP_9_6_7_", "c2d1_p6"), ("PEP_11_7_8_", "c2d1_p7")]:
        matches = sorted(alg_dir.glob(f"{prefix}*.json"))
        best = None
        for f in matches:
            d = json.loads(f.read_text(encoding="utf-8"))
            score = float(d.get("I_stab_per_s", 0.0)) - 0.1 * float(d.get("max_coeff", 10.0))
            if best is None or score > best[0]:
                best = (score, f.name)
        if best:
            extras.append(("opus_algebra", tag, f"algebra/{best[1]}", False))
    return extras


def main() -> None:
    assert verify_lock(), "ANTI-CHEAT ERROR: referee/LOCK.sha256 FAILED!"
    print("[LOCK] referee/LOCK.sha256 VERIFIED INTACT.")

    # Start clean consolidated state so Elo/MAP-Elites reflects the fair full tournament
    if STATE_PATH.exists():
        STATE_PATH.unlink()
    arena = PEPShinkaArena()
    arena.state["generation"] = 1
    arena.save()

    all_cands = CANDIDATES + _discover_extra_algebra()
    raw_root = ARENA_ROOT / "results" / "raw"
    accepted_count = 0
    rejected = []

    for island, strat, rel_path, do_polish in all_cands:
        fpath = raw_root / rel_path
        if not fpath.exists():
            print(f"[SKIP MISSING] {rel_path}")
            continue
        d = json.loads(fpath.read_text(encoding="utf-8"))
        res = arena.submit_candidate(
            d["A"],
            d["b"],
            p=int(d["p"]),
            q=int(d["q"]),
            island=island,
            strategy=strat,
            generation=1,
            polish_first=do_polish,
            run_empirical=True,
            notes=f"Consolidated from {rel_path}",
        )
        if res["accepted"]:
            accepted_count += 1
            c = res["cert"]
            print(
                f"[CERTIFIED] {island:13s} | PEP({c['s']:2d},{c['certified_p']},{c['certified_q']}) "
                f"| I/s={c['stability']['I_stab_per_stage']:.3f} | maxC={max(c['max_abs_A'], c['max_abs_b']):.3f} "
                f"| res={max(c['max_classical_residual'], c['max_pep_residual']):.1e} "
                f"| fit={res['fitness']:5.2f} | elite={res['replaced_elite']} | {Path(rel_path).name}"
            )
        else:
            c = res["cert"]
            rejected.append((rel_path, c["algebraic_passed"], c["empirical_passed"], c["max_classical_residual"], c["max_pep_residual"]))
            print(
                f"[REJECTED ] {island:13s} | {Path(rel_path).name} | alg={c['algebraic_passed']} emp={c['empirical_passed']} "
                f"cl={c['max_classical_residual']:.1e} pep={c['max_pep_residual']:.1e}"
            )

    print("\n" + arena.summary())
    print(f"\nTotal submitted: {len(all_cands)}, Certified: {accepted_count}, Rejected: {len(rejected)}")

    # Build clean per-(s,p,q) top champion catalog (best overall fitness + best high-stability per family)
    by_spq = {}
    for cell, e in arena.state["elites"].items():
        spq = (e["s"], e["p"], e["q"])
        by_spq.setdefault(spq, []).append(e)

    catalog = {"lock_verified": True, "champions_by_family": {}}
    for spq in sorted(by_spq):
        entries = by_spq[spq]
        best_fit = max(entries, key=lambda x: x["fitness"])
        best_stab = max(entries, key=lambda x: (x["I_stab_per_s"], -x["max_coeff"]))
        best_clean = min(entries, key=lambda x: (x["max_coeff"], -x["I_stab_per_s"]))
        key = f"PEP({spq[0]},{spq[1]},{spq[2]})"
        catalog["champions_by_family"][key] = {
            "s": spq[0],
            "p": spq[1],
            "q": spq[2],
            "best_overall": best_fit,
            "best_stability": best_stab,
            "cleanest": best_clean,
        }

    out_cat = ARENA_ROOT / "results" / "PEP_CHAMPIONS_CATALOG.json"
    out_cat.write_text(json.dumps(catalog, indent=2), encoding="utf-8")
    print(f"\nSaved unified champions catalog to {out_cat}")


if __name__ == "__main__":
    main()

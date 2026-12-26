"""
ShinkaEvolve / AlphaEvolve Arena Manager for PEP(s, p, q) Runge-Kutta Discovery:
  - MAP-Elites grid: (s, p, q, stability_bin, cleanliness_bin)
  - Structural novelty filter (rejects stage-permutation / duplicate basins)
  - Bradley-Terry Elo + UCB1 Multi-Armed Bandit across islands & strategies
  - Strict Anti-Cheating Gate: enforces referee/LOCK.sha256 + 256-bit mpmath (<1e-30)
    + independent empirical canonical Hamiltonian verification before archival.
"""

from __future__ import annotations

import hashlib
import json
import math
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import mpmath as mp

ARENA_ROOT = Path(__file__).resolve().parent.parent
if str(ARENA_ROOT) not in sys.path:
    sys.path.insert(0, str(ARENA_ROOT))

from arena.polisher import polish_candidate_mp  # noqa: E402
from referee.oracle import certify_candidate, verify_lock  # noqa: E402

STATE_PATH = ARENA_ROOT / "arena" / "state.json"
CERTIFIED_DIR = ARENA_ROOT / "results" / "certified"


def stability_bin(i_stab_per_s: float) -> str:
    if i_stab_per_s <= 1e-6:
        return "I0_unstable"
    if i_stab_per_s < 0.20:
        return "I1_low"
    if i_stab_per_s < 0.45:
        return "I2_good"
    return "I3_high"


def cleanliness_bin(max_coeff: float) -> str:
    if max_coeff <= 3.0:
        return "C0_ultra_clean"
    if max_coeff <= 10.0:
        return "C1_clean"
    if max_coeff <= 30.0:
        return "C2_moderate"
    return "C3_large"


def composite_fitness(cert: Dict[str, Any]) -> float:
    """
    Higher is better. Balances:
      - Practical imaginary-axis stability I_stab/s (strong bonus for wave/Hamiltonian PDEs)
      - Small coefficients max(|A|, |b|) (prevents catastrophic cancellation)
      - Small leading PEP energy error E^(q+1) and leading classical error A^(p+1)
    """
    i_stab_s = float(cert["stability"]["I_stab_per_stage"])
    max_c = max(float(cert["max_abs_A"]), float(cert["max_abs_b"]), 1e-12)
    e_pep = float(cert["leading_pep_err_norm"] or 1.0)
    e_cl = float(cert["leading_classical_err_norm"] or 1.0)

    score = 0.0
    score += 4.0 * min(i_stab_s, 1.0)
    score -= 2.5 * math.log10(max(max_c, 1.0))
    score -= 0.8 * math.log10(max(e_pep, 1e-16))
    score -= 0.4 * math.log10(max(e_cl, 1e-16))
    return score


def structural_fingerprint(A: Sequence[Sequence[Any]], b: Sequence[Any], cert: Dict[str, Any]) -> List[float]:
    """Permutation-invariant fingerprint of a Runge-Kutta method for novelty detection."""
    s = len(b)
    c = [sum(float(mp.mpf(str(A[i][j]))) for j in range(i)) for i in range(s)]
    bf = [float(mp.mpf(str(x))) for x in b]
    return (
        sorted(c)
        + sorted(bf)
        + [
            float(cert["stability"]["I_stab_per_stage"]),
            math.log10(max(float(cert["leading_pep_err_norm"] or 1e-16), 1e-16)),
        ]
    )


def fingerprint_distance(fp1: Sequence[float], fp2: Sequence[float]) -> float:
    if len(fp1) != len(fp2):
        return float("inf")
    return math.sqrt(sum((a - b) ** 2 for a, b in zip(fp1, fp2)) / len(fp1))


class PEPShinkaArena:
    def __init__(self, state_path: Path = STATE_PATH) -> None:
        self.state_path = state_path
        CERTIFIED_DIR.mkdir(parents=True, exist_ok=True)
        if self.state_path.exists():
            self.state = json.loads(self.state_path.read_text(encoding="utf-8"))
        else:
            self.state = {
                "generation": 0,
                "elites": {},          # cell_key -> entry
                "all_certified": [],   # list of certified IDs + metadata
                "islands": {},         # island_name -> {elo, trials, wins, successes, best_res_by_target}
                "history": [],
            }
            self.save()

    def save(self) -> None:
        self.state_path.parent.mkdir(parents=True, exist_ok=True)
        tmp = self.state_path.with_suffix(".tmp")
        tmp.write_text(json.dumps(self.state, indent=2), encoding="utf-8")
        tmp.replace(self.state_path)

    def _ensure_island(self, island: str) -> dict:
        if island not in self.state["islands"]:
            self.state["islands"][island] = {
                "elo": 1200.0,
                "trials": 0,
                "certified_count": 0,
                "elite_wins": 0,
                "best_score": -1e9,
            }
        return self.state["islands"][island]

    def update_elo(self, winner: str, loser: str, k_factor: float = 32.0) -> None:
        w = self._ensure_island(winner)
        l = self._ensure_island(loser)
        ew = 1.0 / (1.0 + 10.0 ** ((l["elo"] - w["elo"]) / 400.0))
        w["elo"] += k_factor * (1.0 - ew)
        l["elo"] += k_factor * (0.0 - (1.0 - ew))

    def ucb1_scores(self, exploration: float = 1.414) -> Dict[str, float]:
        total_trials = sum(v["trials"] for v in self.state["islands"].values()) + 1
        scores = {}
        for name, info in self.state["islands"].items():
            n = max(info["trials"], 1)
            mean_reward = (info["certified_count"] + 2.0 * info["elite_wins"]) / n
            bonus = exploration * math.sqrt(math.log(total_trials + 1) / n)
            scores[name] = round(mean_reward + bonus, 4)
        return scores

    def submit_candidate(
        self,
        A: Sequence[Sequence[Any]],
        b: Sequence[Any],
        p: int,
        q: int,
        island: str,
        strategy: str,
        generation: Optional[int] = None,
        polish_first: bool = True,
        run_empirical: bool = True,
        novelty_tol: float = 1e-3,
        notes: str = "",
    ) -> Dict[str, Any]:
        """
        Full Anti-Cheating Submission Pipeline:
          1. Verify referee SHA-256 lock.
          2. Optional 256-bit mpmath polish to < 1e-45.
          3. Official Referee Certification Gate (< 1e-30 algebraic + empirical ODEs/BBM).
          4. Structural novelty check & MAP-Elites insertion + Elo update.
        """
        if not verify_lock():
            raise RuntimeError("ANTI-CHEAT BLOCK: referee/LOCK.sha256 verification FAILED!")

        gen = self.state["generation"] if generation is None else generation
        isl = self._ensure_island(island)
        isl["trials"] += 1

        A_use, b_use = A, b
        polish_info = None
        if polish_first:
            polish_info = polish_candidate_mp(A, b, p=p, q=q, max_iter=30, target_tol=1e-45, dps=80)
            A_use, b_use = polish_info["A"], polish_info["b"]

        cert = certify_candidate(
            A_use,
            b_use,
            target_p=p,
            target_q=q,
            tol_cert=1e-30,
            dps=80,
            run_empirical=run_empirical,
        )

        if not cert["certified"]:
            self.state["history"].append(
                {
                    "ts": time.time(),
                    "gen": gen,
                    "island": island,
                    "strategy": strategy,
                    "s": len(b),
                    "p": p,
                    "q": q,
                    "status": "REJECTED",
                    "max_cl": cert["max_classical_residual"],
                    "max_pep": cert["max_pep_residual"],
                    "emp_passed": cert["empirical_passed"],
                }
            )
            self.save()
            return {"accepted": False, "reason": "failed_certification", "cert": cert}

        # Use ACTUAL certified orders (a candidate targeting (3,7) might even achieve (4,7)!)
        s = cert["s"]
        cp = cert["certified_p"]
        cq = cert["certified_q"]
        fit = composite_fitness(cert)
        fp = structural_fingerprint(A_use, b_use, cert)
        max_coeff = max(cert["max_abs_A"], cert["max_abs_b"])
        cell_key = f"PEP({s},{cp},{cq})|{stability_bin(cert['stability']['I_stab_per_stage'])}|{cleanliness_bin(max_coeff)}"

        # Novelty check against existing certified methods of same (s, cp, cq)
        is_novel = True
        nearest_dist = float("inf")
        for prev in self.state["all_certified"]:
            if prev["s"] == s and prev["p"] == cp and prev["q"] == cq:
                d = fingerprint_distance(fp, prev["fingerprint"])
                nearest_dist = min(nearest_dist, d)
                if d < novelty_tol:
                    is_novel = False

        cand_hash = hashlib.sha256(json.dumps({"A": A_use, "b": b_use}).encode()).hexdigest()[:10]
        cand_id = f"PEP_{s}_{cp}_{cq}_{island}_{cand_hash}"

        # Save certified method JSON
        record = {
            "id": cand_id,
            "s": s,
            "p": cp,
            "q": cq,
            "island": island,
            "strategy": strategy,
            "generation": gen,
            "cell_key": cell_key,
            "fitness": fit,
            "is_novel": is_novel,
            "nearest_dist": nearest_dist if math.isfinite(nearest_dist) else None,
            "notes": notes,
            "A": A_use,
            "b": b_use,
            "certification": cert,
        }
        out_file = CERTIFIED_DIR / f"{cand_id}.json"
        out_file.write_text(json.dumps(record, indent=2), encoding="utf-8")

        isl["certified_count"] += 1
        isl["best_score"] = max(isl["best_score"], fit)

        replaced_elite = False
        prev_elite = self.state["elites"].get(cell_key)
        if prev_elite is None or fit > prev_elite["fitness"]:
            if prev_elite is not None and prev_elite["island"] != island:
                self.update_elo(island, prev_elite["island"])
            self.state["elites"][cell_key] = {
                "id": cand_id,
                "file": str(out_file),
                "s": s,
                "p": cp,
                "q": cq,
                "island": island,
                "strategy": strategy,
                "generation": gen,
                "fitness": fit,
                "I_stab_per_s": cert["stability"]["I_stab_per_stage"],
                "max_coeff": max_coeff,
                "leading_pep_err": cert["leading_pep_err_norm"],
                "leading_cl_err": cert["leading_classical_err_norm"],
                "max_res": max(cert["max_classical_residual"], cert["max_pep_residual"]),
            }
            isl["elite_wins"] += 1
            replaced_elite = True

        if is_novel:
            self.state["all_certified"].append(
                {
                    "id": cand_id,
                    "file": str(out_file),
                    "s": s,
                    "p": cp,
                    "q": cq,
                    "island": island,
                    "strategy": strategy,
                    "fitness": fit,
                    "I_stab_per_s": cert["stability"]["I_stab_per_stage"],
                    "max_coeff": max_coeff,
                    "fingerprint": fp,
                }
            )

        self.state["history"].append(
            {
                "ts": time.time(),
                "gen": gen,
                "island": island,
                "strategy": strategy,
                "id": cand_id,
                "s": s,
                "p": cp,
                "q": cq,
                "status": "ELITE" if replaced_elite else ("CERTIFIED" if is_novel else "DUPLICATE_CERTIFIED"),
                "fitness": fit,
                "I_stab_per_s": cert["stability"]["I_stab_per_stage"],
                "max_coeff": max_coeff,
            }
        )
        self.save()
        return {
            "accepted": True,
            "id": cand_id,
            "file": str(out_file),
            "cell_key": cell_key,
            "replaced_elite": replaced_elite,
            "is_novel": is_novel,
            "fitness": fit,
            "cert": cert,
        }

    def summary(self) -> str:
        lines = [
            "=" * 78,
            f"SHINKAEVOLVE PEP-RK ARENA SUMMARY (Gen {self.state['generation']}, "
            f"{len(self.state['elites'])} MAP-Elite cells, {len(self.state['all_certified'])} novel certified)",
            "=" * 78,
            "Islands (Elo / UCB1):",
        ]
        ucb = self.ucb1_scores()
        for name, info in sorted(self.state["islands"].items(), key=lambda kv: -kv[1]["elo"]):
            lines.append(
                f"  {name:20s}: Elo={info['elo']:6.1f} | UCB1={ucb[name]:.3f} | "
                f"trials={info['trials']:3d} | cert={info['certified_count']:3d} | elites={info['elite_wins']:2d}"
            )
        lines.append("\nMAP-Elites Board:")
        for cell, e in sorted(self.state["elites"].items()):
            lines.append(
                f"  {cell:45s} | fit={e['fitness']:6.2f} | I/s={e['I_stab_per_s']:.3f} | "
                f"maxC={e['max_coeff']:6.2f} | res={e['max_res']:.1e} | {e['island']}/{e['strategy']}"
            )
        return "\n".join(lines)

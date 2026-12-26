"""mp polish (arena.polisher) + full referee gate for homotopy candidates.

usage: python certify.py file.json [file.json ...]      (results are written back into the JSON)
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import mpmath as mp

from engine import ROOT  # noqa: F401  (sets sys.path)
from arena.polisher import polish_candidate_mp
from catalog import referee_report
from referee.oracle import certify_candidate, verify_lock


def polish_and_certify(path: Path, target_tol: float = 1e-45, max_iter: int = 60, dps: int = 90, gate: bool = True,
                       verbose: bool = False) -> dict:
    rec = json.loads(Path(path).read_text(encoding="utf-8"))
    p, q = rec["target_p"], rec["target_q"]
    t0 = time.time()
    out = polish_candidate_mp(rec["A"], rec["b"], p, q, max_iter=max_iter, target_tol=target_tol, dps=dps, verbose=verbose)
    if out["final_res_max"] < rec["res_max"]:
        drift = max(abs(mp.mpf(a) - mp.mpf(str(b))) for ra, rb in zip(out["A"], rec["A"]) for a, b in zip(ra, rb))
        rec["A"], rec["b"] = out["A"], out["b"]
        rep = referee_report(rec["A"], rec["b"], p, q, dps=dps)
        for k in ("res_max", "res_l2", "max_coeff", "I_stab_per_s", "I_stab_practical_per_s", "R_stab_per_s",
                  "leading_pep_err", "leading_classical_err", "c_min", "c_max", "b_l1"):
            rec[k] = rep[k]
        rec["mp_polish"] = dict(final_res_max=out["final_res_max"], iterations=out["iterations"], max_shift_A=float(drift),
                                seconds=round(time.time() - t0, 1))
    if gate:
        cert = certify_candidate(rec["A"], rec["b"], p, q)
        ode = cert["empirical_odes"]
        rec["certification"] = dict(certified=cert["certified"], algebraic_passed=cert["algebraic_passed"],
                                    empirical_passed=cert["empirical_passed"], certified_p=cert["certified_p"],
                                    certified_q=cert["certified_q"], max_classical_residual=cert["max_classical_residual"],
                                    max_pep_residual=cert["max_pep_residual"], empirical_odes=ode, empirical_bbm=cert["empirical_bbm"])
    rec["seconds_certify"] = round(time.time() - t0, 1)
    Path(path).write_text(json.dumps(rec, indent=1, default=str), encoding="utf-8")
    return rec


def summary(rec: dict) -> str:
    c = rec.get("certification", {})
    s = (f"PEP({rec['s']},{rec['p']},{rec['q']}) res_max={rec['res_max']:.1e} max_coeff={rec['max_coeff']:.3f} "
         f"I/s={rec['I_stab_per_s']:.3f}")
    if c:
        s += (f" | certified={c['certified']} (algebraic {c['algebraic_passed']}, empirical {c['empirical_passed']}) "
              f"orders ({c['certified_p']},{c['certified_q']})")
    return s


if __name__ == "__main__":
    assert verify_lock(), "referee lock broken"
    for f in sys.argv[1:]:
        r = polish_and_certify(Path(f))
        print(Path(f).name, "->", summary(r), f"[{r['seconds_certify']}s]", flush=True)

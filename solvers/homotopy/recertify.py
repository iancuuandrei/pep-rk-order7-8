"""Certify saved JSON files at the classical order they actually reach (a solution found with target p can have a higher order).
usage: python recertify.py file.json [file.json ...]      (names relative to results/raw/homotopy)"""

from __future__ import annotations

import json
import sys

from arena.polisher import polish_candidate_mp
from engine import RAW_DIR
from referee.oracle import certify_candidate, verify_lock

KEYS = ("certified", "algebraic_passed", "empirical_passed", "certified_p", "certified_q", "max_classical_residual", "max_pep_residual",
        "max_pep_raw_residual", "empirical_odes", "empirical_bbm")


def recertify(name: str) -> str:
    f = RAW_DIR / name
    r = json.loads(f.read_text(encoding="utf-8"))
    p, q = int(r["p"]), int(r["q"])
    o = polish_candidate_mp(r["A"], r["b"], p, q, max_iter=20, target_tol=1e-45, dps=90)
    assert o["iterations"] == 0, "coefficients would change"
    r["official_polisher"] = dict(final_res_max=o["final_res_max"], iterations=o["iterations"], target_tol=1e-45, reached=bool(o["final_res_max"] <= 1e-45))
    c = certify_candidate(r["A"], r["b"], p, q)
    r["target_p"], r["target_q"] = p, q
    r["certification"] = {k: c[k] for k in KEYS}
    f.write_text(json.dumps(r, indent=1, default=str), encoding="utf-8")
    return f"{f.name}: certified at (p,q)=({p},{q}): {c['certified']} (algebraic {c['algebraic_passed']}, empirical {c['empirical_passed']}), official residual {o['final_res_max']:.1e}"


if __name__ == "__main__":
    assert verify_lock()
    for n in sys.argv[1:]:
        print(recertify(n), flush=True)
    assert verify_lock()

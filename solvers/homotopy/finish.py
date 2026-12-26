"""Final treatment of selected solutions:
     double-double vector -> multiprecision polish (|F| ~ 1e-64, multiple roots included) -> JSON with 70-digit coefficients
     -> arena.polisher.polish_candidate_mp (official residual / polish) -> optional full referee gate.

usage: python finish.py spec.json        spec: list of {npy, row, s, p, q, struct, strategy, combo?, gate?, extra?}
"""

from __future__ import annotations

import os
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
os.environ.setdefault("PEP_THREADS", "2")

import json
import sys
import time
from multiprocessing import Pool
from pathlib import Path
from typing import Optional

import numpy as np

from catalog import save_tableau
from engine import ROOT, nvars
from mp_polish import multi_polish, to_strings


def finish(hi, lo, s: int, p: int, q: int, struct: str = "none", strategy: str = "homotopy", combo=None, gate: bool = False,
           official: bool = True, extra: Optional[dict] = None, digits: int = 70, quiet: bool = True) -> Optional[Path]:
    from prune_manifold import STRUCT

    t0 = time.time()
    ex = STRUCT[struct](s)
    x, hist = multi_polish(hi, lo, s, p, q, ex, combo=combo)
    A, b = to_strings(x, s, digits=digits)
    ext = dict(extra or {})
    ext["mp_polish"] = dict(method="chord iteration on the (deflated) system, 110 digits", engine_residual=min(hist), iterations=len(hist))
    f = save_tableau(A, b, s, p, q, strategy, extra=ext, dps=110, quiet=quiet)
    if f is None:
        return None
    rec = json.loads(f.read_text(encoding="utf-8"))
    if official:
        from arena.polisher import polish_candidate_mp

        out = polish_candidate_mp(rec["A"], rec["b"], p, q, max_iter=20, target_tol=1e-45, dps=90)
        rec["official_polisher"] = dict(final_res_max=out["final_res_max"], iterations=out["iterations"], target_tol=1e-45,
                                        reached=bool(out["final_res_max"] <= 1e-45))
        if out["iterations"] > 0 and out["final_res_max"] < rec["res_max"]:
            rec["A"], rec["b"] = out["A"], out["b"]
    if gate:
        from referee.oracle import certify_candidate

        c = certify_candidate(rec["A"], rec["b"], p, q)
        rec["certification"] = {k: c[k] for k in ("certified", "algebraic_passed", "empirical_passed", "certified_p", "certified_q",
                                                  "max_classical_residual", "max_pep_residual", "max_pep_raw_residual",
                                                  "empirical_odes", "empirical_bbm")}
    rec["seconds_finish"] = round(time.time() - t0, 1)
    f.write_text(json.dumps(rec, indent=1, default=str), encoding="utf-8")
    return f


def _one(e):
    try:
        r = np.load(e["npy"])[e["row"]]
        n = nvars(e["s"])
        f = finish(r[:n], r[n : 2 * n] if len(r) >= 2 * n else np.zeros(n), e["s"], e["p"], e["q"], e.get("struct", "none"),
                   e["strategy"], e.get("combo"), e.get("gate", False), e.get("official", True), e.get("extra"))
        return e, None if f is None else str(f), None
    except Exception as err:
        return e, None, repr(err)


def describe(path: str) -> str:
    r = json.loads(Path(path).read_text(encoding="utf-8"))
    s = (f"PEP({r['s']},{r['p']},{r['q']}) res {r['res_max']:.1e} max {r['max_coeff']:.3f} I/s {r['I_stab_per_s']:.3f} "
         f"R/s {r['R_stab_per_s']:.3f} eff {r['effective_stages']}")
    if "official_polisher" in r:
        s += f" official {r['official_polisher']['final_res_max']:.0e}/{r['official_polisher']['iterations']}it"
    c = r.get("certification")
    if c:
        s += f" | CERTIFIED={c['certified']} alg {c['algebraic_passed']} emp {c['empirical_passed']} orders ({c['certified_p']},{c['certified_q']})"
    return s + f" [{r.get('seconds_finish')}s]"


def main():
    from referee.oracle import verify_lock

    assert verify_lock(), "referee lock broken"
    spec = json.loads(Path(sys.argv[1]).read_text(encoding="utf-8"))
    with Pool(int(sys.argv[2]) if len(sys.argv) > 2 else 6) as pool:
        for e, f, err in pool.imap_unordered(_one, spec):
            print((f"{Path(f).name}: " + describe(f)) if f else f"REJECTED {e['npy']} row {e['row']}: {err}", flush=True)
    assert verify_lock(), "referee lock broken"


if __name__ == "__main__":
    main()

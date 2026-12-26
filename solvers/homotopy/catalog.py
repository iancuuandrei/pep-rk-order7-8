"""Save / load / de-duplicate discovered candidates.

Every record stores decimal-string coefficients and residuals measured by the
referee's own evaluator (referee/oracle.py), never by the search engine."""

from __future__ import annotations

import hashlib
import json
import math
import time
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import mpmath as mp
import numpy as np

from engine import PEP, RAW_DIR, Extra, nvars, pack, rank_info, unpack
from referee.oracle import TABLES, evaluate_bseries_mpmath


def dd_to_strings(hi: np.ndarray, lo: np.ndarray, s: int, digits: int = 34):
    """double-double coefficient vector -> decimal strings (A, b)"""
    with mp.workdps(60):
        v = [mp.mpf(float(h)) + mp.mpf(float(l)) for h, l in zip(hi, lo)]
        A = [["0"] * s for _ in range(s)]
        k = 0
        for i in range(1, s):
            for j in range(i):
                A[i][j] = mp.nstr(v[k], digits)
                k += 1
        b = [mp.nstr(v[k + i], digits) for i in range(s)]
    return A, b


def referee_report(A, b, p: int, q: int, dps: int = 60) -> dict:
    """Residuals of all classical (<=p) and PEP (<=q) conditions from the oracle."""
    ev = evaluate_bseries_mpmath(A, b, max_order=8, dps=dps)
    cl, pp = ev["classical_max_by_order"], ev["pep_max_by_order"]
    res_max = max([cl[r] for r in range(1, p + 1)] + [pp[r] for r in range(1, q + 1)])
    l2 = math.sqrt(
        sum(ev["classical_l2_by_order"][r] ** 2 for r in range(1, p + 1))
        + sum(ev["pep_l2_by_order"][r] ** 2 for r in range(1, q + 1))
    )
    tol = max(1e-13, 10 * res_max)
    pa = 0
    for r in range(1, 9):
        if cl[r] > tol:
            break
        pa = r
    qa = 0
    for r in range(1, 9):
        if pp[r] > tol:
            break
        qa = r
    st = ev["stability"]
    return {
        "res_max": res_max,
        "res_l2": l2,
        "p_actual": pa,
        "q_actual": qa,
        "max_abs_A": ev["max_abs_A"],
        "max_abs_b": ev["max_abs_b"],
        "max_coeff": max(ev["max_abs_A"], ev["max_abs_b"]),
        "b_l1": ev["b_l1"],
        "c_min": ev["c_min"],
        "c_max": ev["c_max"],
        "I_stab": st["I_stab"],
        "I_stab_per_s": st["I_stab_per_stage"],
        "I_stab_practical_per_s": st["I_stab_practical_per_stage"],
        "R_stab_per_s": st["R_stab_per_stage"],
        "leading_pep_err": ev["pep_l2_by_order"].get(qa + 1),
        "leading_classical_err": ev["classical_l2_by_order"].get(pa + 1),
        "classical_max_by_order": cl,
        "pep_max_by_order": pp,
    }


def effective_stages(x: np.ndarray, s: int, tol: float = 1e-9) -> Tuple[int, str]:
    """Number of stages after removing unused and duplicated stages (DJ-/S-reducibility)."""
    A, b = unpack(np.asarray(x), s)
    keep = list(range(s))
    note = []
    changed = True
    while changed:
        changed = False
        # unused stages: no contribution to b nor to any later kept stage
        for k in list(keep):
            later = [i for i in keep if i > k]
            if abs(b[k]) < tol and all(abs(A[i, k]) < tol for i in later):
                keep.remove(k)
                note.append(f"unused {k + 1}")
                changed = True
        # duplicated stages: identical rows (on kept columns)
        for ai in range(len(keep)):
            for bi in range(ai + 1, len(keep)):
                i, j = keep[ai], keep[bi]
                if np.abs(A[i, keep] - A[j, keep]).max() < tol:
                    A[:, i] += A[:, j]
                    b[i] += b[j]
                    keep.pop(bi)
                    note.append(f"dup {j + 1}={i + 1}")
                    changed = True
                    break
            if changed:
                break
    return len(keep), "; ".join(note)


def reduce_tableau(x: np.ndarray, s: int, tol: float = 1e-9) -> Tuple[np.ndarray, int]:
    """Return the tableau with unused / duplicated stages removed."""
    A, b = unpack(np.asarray(x), s)
    keep = list(range(s))
    while True:
        done = True
        for k in list(keep):
            later = [i for i in keep if i > k]
            if abs(b[k]) < tol and all(abs(A[i, k]) < tol for i in later):
                keep.remove(k)
                done = False
        for ai in range(len(keep)):
            hit = False
            for bi in range(ai + 1, len(keep)):
                i, j = keep[ai], keep[bi]
                if np.abs(A[i, keep] - A[j, keep]).max() < tol:
                    A[:, i] += A[:, j]
                    b[i] += b[j]
                    keep.pop(bi)
                    hit = True
                    break
            if hit:
                done = False
                break
        if done:
            break
    return pack(A[np.ix_(keep, keep)], b[keep]), len(keep)


def signature(x: np.ndarray, s: int) -> np.ndarray:
    """Permutation-insensitive fingerprint used for de-duplication."""
    A, b = unpack(np.asarray(x), s)
    c = A.sum(1)
    o = np.lexsort((np.round(b, 6), np.round(c, 6)))
    return np.concatenate([c[o], b[o], [np.linalg.norm(A)], (A @ c)[o]])


def save_candidate(hi, lo, s: int, p: int, q: int, strategy: str, extra: Optional[dict] = None,
                   out_dir: Path = RAW_DIR, tol: float = 1e-8, quiet: bool = False) -> Optional[Path]:
    """Referee-evaluate and write one candidate; returns its path or None if rejected."""
    lo = np.zeros_like(hi) if lo is None else lo
    A, b = dd_to_strings(hi, lo, s)
    return save_tableau(A, b, s, p, q, strategy, extra=extra, out_dir=out_dir, tol=tol, quiet=quiet)


def save_tableau(A, b, s: int, p: int, q: int, strategy: str, extra: Optional[dict] = None, out_dir: Path = RAW_DIR,
                 tol: float = 1e-8, quiet: bool = False, dps: int = 60) -> Optional[Path]:
    """The same for decimal-string coefficients of any length (use dps > number of digits)."""
    rep = referee_report(A, b, p, q, dps=dps)
    if not (rep["res_max"] < tol):
        return None
    x = pack([[float(v) for v in row] for row in A], [float(v) for v in b])
    F, J = PEP(p, q).eval(x, s)
    r, sv = rank_info(J, 1e-8)
    es, note = effective_stages(x, s)
    rec = {
        "s": s,
        "p": rep["p_actual"] if rep["p_actual"] >= p else p,
        "q": rep["q_actual"] if rep["q_actual"] >= q else q,
        "target_p": p,
        "target_q": q,
        "strategy": strategy,
        "island": "homotopy",
        "res_max": rep["res_max"],
        "res_l2": rep["res_l2"],
        "max_coeff": rep["max_coeff"],
        "I_stab_per_s": rep["I_stab_per_s"],
        "I_stab_practical_per_s": rep["I_stab_practical_per_s"],
        "R_stab_per_s": rep["R_stab_per_s"],
        "leading_pep_err": rep["leading_pep_err"],
        "leading_classical_err": rep["leading_classical_err"],
        "c_min": rep["c_min"],
        "c_max": rep["c_max"],
        "b_l1": rep["b_l1"],
        "jacobian_rank": r,
        "manifold_tangent_dim": nvars(s) - r,
        "effective_stages": es,
        "reducibility_note": note,
        "A": A,
        "b": b,
    }
    if extra:
        rec.update(extra)
    h = hashlib.sha256(json.dumps([A, b]).encode()).hexdigest()[:10]
    out_dir.mkdir(parents=True, exist_ok=True)
    f = out_dir / f"PEP_{s}_{rec['p']}_{rec['q']}_{strategy}_{h}.json"
    f.write_text(json.dumps(rec, indent=1), encoding="utf-8")
    if not quiet:
        print(f"    saved {f.name}: res={rep['res_max']:.1e} max|A,b|={rep['max_coeff']:.3f} "
              f"I/s={rep['I_stab_per_s']:.3f} eff.stages={es}", flush=True)
    return f


def load_all(s=None, p=None, q=None, out_dir: Path = RAW_DIR) -> List[dict]:
    out = []
    for f in sorted(out_dir.glob("PEP_*.json")):
        r = json.loads(f.read_text(encoding="utf-8"))
        if (s is None or r["s"] == s) and (p is None or r["p"] == p) and (q is None or r["q"] == q):
            r["_file"] = str(f)
            r["_x"] = pack([[float(v) for v in row] for row in r["A"]], [float(v) for v in r["b"]])
            out.append(r)
    return out

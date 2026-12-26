"""Independent check of everything this island delivers.  Nothing is taken from the stored residuals: all of them are recomputed.

  1  coverage    every exact PEP(s, >=2, >=7) row of pools/*.npy is in a saved JSON file or in bulk/*.jsonl (distance < 1e-6;
                 up to 1e-3 is accepted and listed for rows that the quad-precision polish moved along a near-singular direction)
  2  files       required keys, shapes, strictly lower triangular A, finite numbers; residuals and orders recomputed with
                 referee.oracle.evaluate_bseries_mpmath and compared with the stored values
  3  baselines   all published tableaux of benchmarks/baselines.json, same recomputation
  4  lock        referee.oracle.verify_lock()

usage: python audit.py [nproc]        output: logs/audit.json, exit code 0 only if everything holds"""

from __future__ import annotations

import os
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
os.environ.setdefault("PEP_THREADS", "1")

import json
import math
import sys
import time
from collections import Counter, defaultdict
from fractions import Fraction
from multiprocessing import Pool
from pathlib import Path

import numpy as np

from catalog import effective_stages
from continuation import POOLS
from engine import PEP, RAW_DIR, ROOT, nvars, pack

LOGS = POOLS.parent / "logs"
KEYS = ("s", "p", "q", "strategy", "res_max", "res_l2", "max_coeff", "I_stab_per_s", "A", "b")
WIDTH = {}
for _s in range(4, 14):
    WIDTH[nvars(_s)] = WIDTH[2 * nvars(_s)] = _s


def vec(r):
    return pack([[float(v) for v in w] for w in r["A"]], [float(v) for v in r["b"]])


def residual(A, b, p, q, dps):
    from referee.oracle import evaluate_bseries_mpmath

    ev = evaluate_bseries_mpmath(A, b, max_order=8, dps=dps)
    cl, pp = ev["classical_max_by_order"], ev["pep_max_by_order"]
    return (max([float(cl[r]) for r in range(1, p + 1)]), max([float(pp[r]) for r in range(1, q + 1)]),
            float(max(ev["max_abs_A"], ev["max_abs_b"])), float(ev["stability"]["I_stab_per_stage"]))


def num(v):
    return float(Fraction(v)) if isinstance(v, str) and "/" in v else float(v)


def structure(r):
    s, A, b = r["s"], r["A"], r["b"]
    if len(b) != s or len(A) != s or any(len(w) != s for w in A):
        return "shape"
    if any(num(A[i][j]) != 0.0 for i in range(s) for j in range(i, s)):
        return "not strictly lower triangular"
    if not all(math.isfinite(num(v)) for w in A for v in w) or not all(math.isfinite(num(v)) for v in b):
        return "not finite"
    return None


def check(a):
    """(name, problem or None, recomputed residual, family)"""
    name, r = a
    try:
        miss = [k for k in KEYS if r.get(k) is None]
        if miss:
            return name, f"missing {miss}", 1.0, None
        bad = structure(r)
        if bad:
            return name, bad, 1.0, None
        digits = max(len(str(v).replace("-", "").replace(".", "").split("e")[0]) for w in r["A"] for v in w)
        cl, pp, mx, st = residual(r["A"], r["b"], int(r["p"]), int(r["q"]), 110 if digits > 45 else 60)
        res = max(cl, pp)
        fam = (r["q"], r["s"], r["p"])
        if not res < 1e-8:
            return name, f"residual {res:.1e}", res, fam
        if res > 10 * float(r["res_max"]) + 1e-29 and res > 1e-24:
            return name, f"stored residual {float(r['res_max']):.1e}, recomputed {res:.1e}", res, fam
        if abs(mx - float(r["max_coeff"])) > 1e-9 * max(1, mx) or abs(st - float(r["I_stab_per_s"])) > 1e-6:
            return name, f"stored max/I_stab {r['max_coeff']}/{r['I_stab_per_s']}, recomputed {mx}/{st}", res, fam
        return name, None, res, fam
    except Exception as e:
        return name, repr(e), 1.0, None


def _file(f):
    return check((Path(f).name, json.loads(Path(f).read_text(encoding="utf-8"))))


def _line(a):
    name, t = a
    return check((name, json.loads(t)))


def coverage(X):
    from scipy.spatial import cKDTree

    tree = {s: cKDTree(np.array(v)) for s, v in X.items()}
    rows, total = [], Counter()
    for f in sorted(POOLS.glob("*.npy")):
        Y = np.atleast_2d(np.load(f, mmap_mode="r"))
        s = WIDTH.get(Y.shape[1])
        if s is None or not len(Y):
            rows.append((f.name, len(Y), 0, 0, 0, "unknown width" if s is None else ""))
            continue
        x = np.array(Y[:, : nvars(s)])
        P = PEP(2, 7)
        ex = np.array([np.abs(P.eval(v, s, None, jac=False)).max() < 1e-11 for v in x])
        d = tree[s].query(x[ex])[0] if s in tree and ex.any() else np.full(int(ex.sum()), np.inf)
        near = d[(d >= 1e-6) & (d < 1e-3)]
        out = np.flatnonzero(ex)[~(d < 1e-3)]
        red = sum(effective_stages(x[i], s)[0] < s for i in out)
        rows.append((f.name, len(Y), int(ex.sum()), int((d < 1e-3).sum()), int(red), f"({len(near)} moved by up to {near.max():.0e})" if len(near) else ""))
        total["exact"] += int(ex.sum())
        total["saved"] += int((d < 1e-3).sum())
        total["reducible"] += int(red)
    return rows, total


def main():
    from referee.oracle import verify_lock

    n, t0, problems = int(sys.argv[1]) if len(sys.argv) > 1 else 12, time.time(), []
    lock0 = verify_lock()
    files = sorted(RAW_DIR.glob("*.json"))
    X = defaultdict(list)
    for f in files:
        r = json.loads(f.read_text(encoding="utf-8"))
        X[r["s"]].append(vec(r))
    lines = []
    for f in sorted((RAW_DIR / "bulk").glob("*.jsonl")):
        for i, t in enumerate(open(f, encoding="utf-8")):
            r = json.loads(t)
            X[r["s"]].append(vec(r))
            lines.append((f"{f.name}:{i+1}", t))
    rows, tot = coverage(X)
    print(f"1 coverage: {tot['exact']} exact rows in {len(rows)} pools, {tot['saved']} saved, {tot['reducible']} reducible to fewer stages, "
          f"{tot['exact'] - tot['saved'] - tot['reducible']} missing [{time.time()-t0:.0f}s]", flush=True)
    for nm, k, e, sv, red, note in rows:
        if note or e > sv + red:
            print(f"    {nm}: {k} rows, {e} exact, {sv} saved, {red} reducible {note}")
            if e > sv + red:
                problems.append(f"{nm}: {e - sv - red} rows not saved")
    out = {"coverage": rows}
    with Pool(n) as pool:
        for label, fn, items in (("2 files", _file, [str(f) for f in files]), ("2 bulk records", _line, lines)):
            fam, worst, bad = Counter(), defaultdict(float), []
            for nm, err, res, k in pool.imap_unordered(fn, items, chunksize=16):
                if err:
                    bad.append(f"{nm}: {err}")
                if k:
                    fam[k] += 1
                    worst[k] = max(worst[k], res)
            problems += bad
            print(f"{label}: {len(items)} recomputed, {len(bad)} problems, worst residual {max(worst.values(), default=0):.1e} [{time.time()-t0:.0f}s]", flush=True)
            print("    " + ", ".join(f"PEP({s},{p},{q}) {c} ({worst[(q, s, p)]:.0e})" for (q, s, p), c in sorted(fam.items())))
            for b in bad[:20]:
                print("    " + b)
            out[label] = {f"{s},{p},{q}": [c, worst[(q, s, p)]] for (q, s, p), c in fam.items()}
    B = json.loads((ROOT / "benchmarks" / "baselines.json").read_text(encoding="utf-8"))["methods"]
    out["baselines"] = []
    for m in B if isinstance(B, list) else B.values():
        cl, pp, mx, st = residual(m["A"], m["b"], m["p"], m["q"], 90)
        nxt = residual(m["A"], m["b"], m["p"] + 1, m["q"], 90)[0] if m["p"] < 8 else None
        lim = 1e-28 if m["name"] == "DOP853_published" else 1e-70
        ok = structure(m) is None and max(cl, pp) < lim and (nxt is None or nxt > 1e-12) and abs(mx - m["max_coeff"]) < 1e-9 * mx
        out["baselines"].append([m["name"], m["s"], m["p"], cl, pp, mx, st, bool(ok)])
        print(f"3 {m['name']:26s} s={m['s']:2d} p={m['p']} classical {cl:.1e} energy {pp:.1e} max {mx:.3f} I/s {st:.3f} {'PASS' if ok else 'FAIL'}")
        if not ok:
            problems.append(f"baseline {m['name']}")
    lock1 = verify_lock()
    print(f"4 referee lock intact: {lock0 and lock1}")
    if not (lock0 and lock1):
        problems.append("referee lock")
    out["problems"], out["lock"] = problems, bool(lock0 and lock1)
    (LOGS / "audit.json").write_text(json.dumps(out), encoding="utf-8")
    print(f"{'ALL CHECKS PASS' if not problems else str(len(problems)) + ' PROBLEMS'} [{time.time()-t0:.0f}s]")
    return int(bool(problems))


if __name__ == "__main__":
    sys.exit(main())

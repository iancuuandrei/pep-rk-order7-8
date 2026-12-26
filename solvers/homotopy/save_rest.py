"""Save every remaining distinct solution of the working pools as JSON (double-double coefficients, residuals from the referee's
evaluator, traced provenance).  The headline methods are written separately by finish.py with 70 digits and the official polisher.

usage: python save_rest.py [nproc]            individual JSON files for all optimisation / pruning / lifting pools
       python save_rest.py --bulk [nproc]     the raw p = 2 multistart pools -> results/raw/homotopy/bulk/*.jsonl, one record per line
                                              (existing files are kept unless --force is given)"""

from __future__ import annotations

import os
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
os.environ.setdefault("PEP_THREADS", "1")

import json
import sys
import time
from collections import Counter
from multiprocessing import Pool

import numpy as np

from catalog import dd_to_strings, effective_stages, load_all, referee_report, save_tableau
from continuation import POOLS
from engine import PEP, RAW_DIR, nvars
from provenance import FIT, origin_of, origin_of_fit

PRECISION = "double-double (about 1e-30); not passed through arena.polisher"
OPT = [("c847_c", 8, 4, 7), ("c847_top", 8, 4, 7), ("c627_a", 6, 2, 7), ("c727_a", 7, 2, 7), ("c1148_a", 11, 4, 8), ("c1148_top", 11, 4, 8),
       ("c1158_a", 11, 5, 8), ("c1048_a", 10, 4, 8), ("c1048_b", 10, 4, 8), ("c1058_a", 10, 5, 8), ("c1058_b", 10, 5, 8), ("c828_a", 8, 2, 8),
       ("c928_a", 9, 2, 8), ("c867_a", 8, 6, 7), ("c867_b", 8, 6, 7), ("g857_a", 8, 5, 7), ("g847_a", 8, 4, 7), ("g837_a", 8, 3, 7)]
GEN = "random start, no structural assumption: PEP(8,%d,6) -> PEP(8,%d,7) by LM lift + deflated endgame"
RAW = [("farm2_str_867_c2", 8, 6, 7, "C2_lift_deflated", "random start with C(2)+b2=0 rows: PEP(8,6,6) -> PEP(8,6,7) by LM lift + deflated endgame", None),
       ("farm2_str_867_none", 8, 6, 7, "free_lift_deflated", GEN % (6, 6), None),
       ("farm2_free_857_none", 8, 5, 7, "free_lift_deflated", GEN % (5, 5), None),
       ("farm2_free_847_none", 8, 4, 7, "free_lift_deflated", GEN % (4, 4), None),
       ("farm2_free_837_none", 8, 3, 7, "free_lift_deflated", GEN % (3, 3), None),
       ("line_837_a", 8, 3, 7, "free_lift_deflated_manifold_walk", GEN % (3, 3) + ", then steps along the one-dimensional solution curve", None),
       ("raise_837_847", 8, 4, 7) + FIT["847"][4][0][1] + (None,),
       ("all_11_4_8", 11, 4, 8, "lift_D1C2", "random D(1)+C(2) structured PEP(11,4,7) -> PEP(11,4,8) by order lift", range(0, 4)),
       ("raise_DOP853_11_5_8", 11, 5, 8, "prune_DOP853_raise_p", "DOP853 -> PEP(11,4,8) by stage merge -> PEP(11,5,8) by driving b.(c*Ac^2)-1/15 to 0", None),
       ("all_10_4_8_lift", 10, 4, 8, "lift_deflated", "random S3-structured PEP(10,4,7) -> PEP(10,4,8) by LM + deflated endgame", None),
       ("all_10_5_8_lift", 10, 5, 8, "lift_deflated", "random S3-structured PEP(10,5,7) -> PEP(10,5,8) by LM + deflated endgame", None),
       ("raise_lift_10_5_8", 10, 5, 8, "raise_p", "lifted PEP(10,4,8) -> PEP(10,5,8) by driving b.(c*Ac^2)-1/15 to 0 on the manifold", None),
       ("genuine_8_2_8", 8, 2, 8, "lift_deflated", "kappa-structured PEP(8,2,7) -> PEP(8,2,8) by LM + deflated endgame", None),
       ("members_c1048", 10, 4, 8, "prune_DOP853_manifold_walk", "DOP853 -> PEP(11,4,8) -> PEP(10,4,8) by stage pruning, then a random walk on the solution set", None),
       ("members_c1058", 10, 5, 8, "lift_deflated_manifold_walk", "lifted PEP(10,5,8), then a random walk on the solution set", None)]
BULK = [("pool_6_2_7_free_100000_0_0.5", 6, 2, 7), ("pool_7_2_7_free_100000_0_0.5", 7, 2, 7), ("pool_8_2_7_free_60000_0_0.5", 8, 2, 7),
        ("pool_9_2_8_free_60000_0_0.5", 9, 2, 8)]


def _dd(row, s, p, q):
    n = nvars(s)
    hi, lo = row[:n], row[n : 2 * n] if len(row) >= 2 * n else np.zeros(n)
    P = PEP(p, q)
    hi, lo, h = P.polish_quad(hi + lo if len(row) < 2 * n else hi, s, maxit=60, tol=1e-31)
    return hi, lo, float(h.min())


def true_p(x, s, p, q):
    """classical order actually reached (a row found with target p can have a higher one)"""
    while p + 1 < q and np.abs(PEP(p + 1, q).eval(x, s, None)[0]).max() < 1e-11:
        p += 1
    return p


def one(e):
    try:
        row, s, p, q = np.array(e["row"]), e["s"], e["p"], e["q"]
        n = nvars(s)
        if len(row) >= 2 * n:
            hi, lo = row[:n], row[n : 2 * n]
        else:
            hi, lo, f = _dd(row, s, p, q)
            if not f < 1e-24:
                return None, f"quad residual {f:.1e}"
        A, b = dd_to_strings(hi, lo, s, digits=34)
        f = save_tableau(A, b, s, p, q, e["strategy"], extra=dict(origin=e["origin"], precision=PRECISION), quiet=True)
        return (None, "referee residual above 1e-8") if f is None else (json.loads(f.read_text(encoding="utf-8"))["res_max"], None)
    except Exception as err:
        return None, repr(err)


def bulk_one(e):
    try:
        row, s, p, q = np.array(e["row"]), e["s"], e["p"], e["q"]
        if effective_stages(row[: nvars(s)], s)[0] < s:
            return None, "reducible"
        hi, lo, f = _dd(row, s, p, q)
        A, b = dd_to_strings(hi, lo, s, digits=32)
        r = referee_report(A, b, p, q, dps=50)
        if not r["res_max"] < 1e-8:
            return None, f"residual {r['res_max']:.1e}"
        return dict(s=s, p=r["p_actual"], q=r["q_actual"], strategy="free_multistart", island="homotopy", res_max=r["res_max"], res_l2=r["res_l2"],
                    max_coeff=r["max_coeff"], I_stab_per_s=r["I_stab_per_s"], R_stab_per_s=r["R_stab_per_s"], precision=PRECISION, A=A, b=b), None
    except Exception as err:
        return None, repr(err)


def bulk(nproc):
    d = RAW_DIR / "bulk"
    d.mkdir(exist_ok=True)
    for f, s, p, q in BULK:
        if (d / f"PEP_{s}_{p}_{q}_free_multistart.jsonl").exists() and "--force" not in sys.argv:
            continue
        X, t0, why, k, worst = np.load(POOLS / f"{f}.npy"), time.time(), Counter(), 0, 0.0
        out = d / f"PEP_{s}_{p}_{q}_free_multistart.jsonl"
        with Pool(nproc) as pool, open(out, "w", encoding="utf-8") as h:
            for r, err in pool.imap(bulk_one, [dict(row=x.tolist(), s=s, p=p, q=q) for x in X], chunksize=8):
                if r is None:
                    why[err if not err.startswith("residual") else "residual"] += 1
                    continue
                h.write(json.dumps(r) + "\n")
                k, worst = k + 1, max(worst, r["res_max"])
        print(f"{out.name}: {k} records of {len(X)} rows, worst residual {worst:.1e}, skipped {dict(why.most_common(4))} [{time.time()-t0:.0f}s]", flush=True)


def main():
    if "--bulk" in sys.argv:
        return bulk(int(sys.argv[2]) if len(sys.argv) > 2 else 8)
    nproc = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    seen, tasks = {}, []
    for r in load_all():
        seen.setdefault((r["s"], r["p"], r["q"]), []).append(r["_x"])
    jobs = [(f"opt_{t}", s, p, q, origin_of(t)) for t, s, p, q in OPT]
    jobs += [(f"fit_{t}", *FIT[t][:3], origin_of_fit(t)) for t in FIT]
    for f, s, p, q, strategy, origin, rows in RAW:
        X = np.atleast_2d(np.load(POOLS / f"{f}.npy"))
        jobs.append((f, s, p, q, [(strategy, origin) if rows is None or i in rows else None for i in range(len(X))]))
    for f, s, p, q, lab in jobs:
        X, k, red, n = np.atleast_2d(np.load(POOLS / f"{f}.npy")), 0, 0, nvars(s)
        assert len(X) == len(lab)
        for x, l in zip(X, lab):
            if l is None:
                continue
            pt = true_p(x[:n], s, p, q)
            have = seen.setdefault((s, pt, q), [])
            if (have and np.linalg.norm(np.array(have) - x[:n], axis=1).min() < 1e-6):
                continue
            if effective_stages(x[:n], s)[0] < s:
                red += 1
                continue
            have.append(x[:n])
            k += 1
            tasks.append(dict(row=x.tolist(), s=s, p=pt, q=q, strategy=l[0], origin=l[1]))
        print(f"  {f}: {k} new of {len(X)}" + (f" ({red} reducible, skipped)" if red else ""), flush=True)
    t0, ok, bad, worst = time.time(), 0, Counter(), 0.0
    with Pool(nproc) as pool:
        for i, (res, err) in enumerate(pool.imap_unordered(one, tasks, chunksize=2)):
            if err:
                bad[err] += 1
            else:
                ok, worst = ok + 1, max(worst, res)
            if i % 250 == 0:
                print(f"  [{i+1}/{len(tasks)}] {ok} saved, {sum(bad.values())} rejected [{time.time()-t0:.0f}s]", flush=True)
    print(f"saved {ok} of {len(tasks)} in {time.time()-t0:.0f}s, worst referee residual {worst:.1e}; rejected {dict(bad.most_common(5))}")


if __name__ == "__main__":
    main()

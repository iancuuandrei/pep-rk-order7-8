"""Write every distinct verified solution of the listed pools to results/raw/homotopy (mp polish to ~1e-64, referee residuals).
usage: python save_all.py plan.json [nproc]
plan: list of {npy, s, p, q, struct, strategy, origin, max?}.  Solutions closer than 1e-6 to one already saved are skipped."""

from __future__ import annotations

import os
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
os.environ.setdefault("PEP_THREADS", "1")

import json
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np

from catalog import effective_stages, load_all
from engine import PEP, nvars
from finish import finish
from optimize import istab
from prune_manifold import STRUCT


def one(e):
    try:
        n = nvars(e["s"])
        r = np.array(e["row"])
        hi, lo = r[:n], r[n : 2 * n] if len(r) >= 2 * n else np.zeros(n)
        if len(r) < 2 * n:                      # double-precision pools: quad polish first
            hi, lo, h = PEP(e["p"], e["q"]).polish_quad(hi, e["s"], ex=STRUCT[e["struct"]](e["s"]), maxit=120, tol=1e-31)
            if not h.min() < 1e-24:
                return e["tag"], None, f"quad residual {h.min():.1e}"
        f = finish(hi, lo, e["s"], e["p"], e["q"], e["struct"], e["strategy"], official=True, gate=False, extra=dict(origin=e["origin"]))
        if f is None:
            return e["tag"], None, "referee residual above 1e-8"
        r = json.loads(f.read_text(encoding="utf-8"))
        return e["tag"], str(f), f"{r['res_max']:.1e} {r['official_polisher']['reached']}"
    except Exception as err:
        return e["tag"], None, repr(err)


def main():
    plan = json.loads(Path(sys.argv[1]).read_text(encoding="utf-8"))
    nproc = int(sys.argv[2]) if len(sys.argv) > 2 else 8
    tasks, seen = [], {}
    for r in load_all():
        seen.setdefault((r["s"], r["target_p"], r["target_q"]), []).append(r["_x"])
    for d in plan:
        s, p, q = d["s"], d["p"], d["q"]
        n = nvars(s)
        X = np.atleast_2d(np.load(d["npy"]))
        if X.size == 0:
            continue
        have = seen.setdefault((s, p, q), [])
        order = np.arange(len(X))
        if d.get("max") and len(X) > d["max"]:   # cleanest and most stable representatives
            m = np.abs(X[:, :n]).max(1)
            I = np.array([istab(x[:n], s, q) for x in X])
            a, b = np.argsort(m), np.argsort(-I)
            order = [i for t in zip(a, b) for i in t]
        k = 0
        for i in order:
            x = X[i, :n]
            if have and np.linalg.norm(np.array(have) - x, axis=1).min() < 1e-6:
                continue
            if effective_stages(x, s)[0] < s:
                continue
            have.append(x)
            k += 1
            tasks.append(dict(tag=d["strategy"], row=X[i].tolist(), s=s, p=p, q=q, struct=d.get("struct", "none"), strategy=d["strategy"], origin=d["origin"]))
            if d.get("max") and k >= d["max"]:
                break
        print(f"  {Path(d['npy']).name}: {k} new distinct of {len(X)}", flush=True)
    t0, ok, bad = time.time(), 0, []
    with Pool(nproc) as pool:
        for i, (tag, f, msg) in enumerate(pool.imap_unordered(one, tasks)):
            if f:
                ok += 1
            else:
                bad.append((tag, msg))
            if i % 50 == 0:
                print(f"  [{i+1}/{len(tasks)}] {ok} saved, {len(bad)} rejected [{time.time()-t0:.0f}s]", flush=True)
    print(f"saved {ok} of {len(tasks)} in {time.time()-t0:.0f}s; rejected: {bad[:12]}")


if __name__ == "__main__":
    main()

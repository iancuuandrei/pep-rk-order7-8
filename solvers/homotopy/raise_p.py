"""PEP(s,4,q) -> PEP(s,5,q) along the solution set: on every family found all nine classical order-5 residuals collapse to the
single scalar  phi = b.(c * A c^2) - 1/15,  which is driven to zero by Riemannian LM (deflate.manifold_lm).
usage: python raise_p.py --s 10 --q 8 --struct none --src pools/a.npy --tag NAME [--n 40] [--cap 8]
output: pools/raise_NAME.npy (verified PEP(s,5,q), rows hi|lo)"""

import os
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
os.environ.setdefault("PEP_THREADS", "1")

import argparse
import json
import time
from multiprocessing import Pool

import numpy as np

from continuation import POOLS
from deflate import capped, deflated_endgame, manifold_lm
from engine import PEP, ib, nvars, unpack
from prune_manifold import LOGS, STRUCT, random_walk, start_point


def phi(x, s, jac=False):
    A, b = unpack(x, s)
    e = np.ones(s)
    c = A @ e
    Ac2 = A @ c**2
    v = float(b @ (c * Ac2) - 1.0 / 15.0)
    if not jac:
        return v
    # d/dA of b.(c*A c^2) with c = A e
    G = np.outer(b * Ac2, e) + np.outer(b * c, c**2) + np.outer(2 * c * ((b * c) @ A), e)
    il = np.tril_indices(s, -1)
    return v, np.r_[G[il], c * Ac2]


def job(a):
    x, s, q, kind, seed, nstep, cap, maxit = a
    np.seterr(all="ignore")
    P4, P5, ex = PEP(4, q), PEP(5, q), STRUCT[kind](s)
    r = dict(seed=seed, ok=False)
    try:
        pt = start_point(P4, x, s, ex)
        if pt is None:
            return r
        if seed:
            pt = random_walk(P4, pt, s, np.random.default_rng(seed), nstep, ex=ex, xmax=max(cap, 1.1 * np.abs(pt.x).max()))
        W = 3e3
        g, Jg = capped(lambda z: np.array([W * phi(z, s)]), lambda z: W * phi(z, s, True)[1][None], cap=cap, weight=0.1)
        rec = []
        pn, c = manifold_lm(P4, pt, s, g, Jg, ex=ex, maxit=maxit, radius=0.1, tol=1e-9, xmax=max(30.0, 1.5 * np.abs(pt.x).max()), record=rec)
        r.update(phi0=phi(pt.x, s), phi=phi(pn.x, s), max0=float(np.abs(pt.x).max()), max=float(np.abs(pn.x).max()), its=len(rec),
                 path=[(i, float("%.3e" % v), round(m, 3)) for i, v, m in rec][:: max(1, len(rec) // 30)])
        if abs(r["phi"]) < 1e-5:
            hi, lo, h = P5.polish_quad(pn.x, s, ex=ex, maxit=150, tol=1e-31)
            r["F"] = float(h.min())
            if not h.min() < 1e-25:
                e = deflated_endgame(P5, pn.x, s, ex)
                if e is not None:
                    hi, lo, r["F"] = e[0], e[1], e[2]
            if r["F"] < 1e-25 and np.abs(hi).max() < 60:
                r.update(ok=True, x=np.r_[hi, lo].tolist(), max=float(np.abs(hi).max()))
    except Exception as err:
        r["err"] = repr(err)
    return r


def main():
    ap = argparse.ArgumentParser()
    for nm, ty, df in (("s", int, 10), ("q", int, 8), ("n", int, 40), ("nstep", int, 8), ("proc", int, 8), ("cap", float, 8.0), ("maxit", int, 150), ("seed", int, 0)):
        ap.add_argument("--" + nm, type=ty, default=df)
    ap.add_argument("--struct", default="none", choices=list(STRUCT))
    ap.add_argument("--src", required=True)
    ap.add_argument("--tag", required=True)
    o = ap.parse_args()
    X = np.concatenate([np.atleast_2d(np.load(f))[:, : nvars(o.s)] for f in o.src.split(",")])
    rng = np.random.default_rng(o.seed)
    t0, res = time.time(), []
    with Pool(o.proc) as pool:
        for r in pool.imap_unordered(job, [(X[i % len(X)] if o.n <= len(X) else X[rng.integers(len(X))], o.s, o.q, o.struct, 1000 * o.seed + i, o.nstep, o.cap, o.maxit)
                                           for i in range(o.n)]):
            res.append(r)
            if "phi" in r:
                print(f"  seed {r['seed']:4d}: phi {r['phi0']:+.2e} -> {r['phi']:+.1e} in {r['its']} its, max {r['max0']:.2f} -> {r['max']:.2f}"
                      + (f"   ** PEP({o.s},5,{o.q}) |F| {r['F']:.0e} max {r['max']:.3f}" if r["ok"] else f"  |F| {r.get('F')}") + f" [{time.time()-t0:.0f}s]", flush=True)
    good = [r["x"] for r in res if r["ok"]]
    np.save(POOLS / f"raise_{o.tag}.npy", np.array(good))
    (LOGS / f"raise_{o.tag}.json").write_text(json.dumps(res), encoding="utf-8")
    print(f"{len(good)} of {len(res)} reach PEP({o.s},5,{o.q}); errors {sum('err' in r for r in res)}, no start {sum('phi' not in r for r in res)}")


if __name__ == "__main__":
    main()

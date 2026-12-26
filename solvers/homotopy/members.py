"""Sample a solution family: random walks on S(s,p,q) from given members (every sample polished in __float128).
usage: python members.py --s 10 --p 4 --q 8 --struct none --src pools/a.npy --tag NAME [--walkers 40] [--keep 5] [--xmax 6]
output: pools/members_NAME.npy (rows hi|lo)"""

import os
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
os.environ.setdefault("PEP_THREADS", "1")

import argparse
import time
from multiprocessing import Pool

import numpy as np

from continuation import POOLS
from engine import PEP, nvars
from optimize import istab
from prune_manifold import STRUCT, random_walk, start_point


def job(a):
    x, s, p, q, kind, seed, keep, nstep, xmax, h = a
    np.seterr(all="ignore")
    P, ex = PEP(p, q), STRUCT[kind](s)
    out = []
    try:
        pt = start_point(P, x, s, ex)
        if pt is None:
            return out
        rng = np.random.default_rng(seed)
        for _ in range(keep):
            pt = random_walk(P, pt, s, rng, nstep, h=h, ex=ex, xmax=max(xmax, 1.02 * np.abs(pt.x).max()))
            hi, lo, hist = P.polish_quad(pt.x, s, ex=ex, maxit=100, tol=1e-31)
            if hist.min() < 1e-24 and np.abs(hi).max() < xmax:
                out.append(np.r_[hi, lo])
    except Exception:
        pass
    return out


def main():
    ap = argparse.ArgumentParser()
    for nm, ty, df in (("s", int, 10), ("p", int, 4), ("q", int, 8), ("walkers", int, 40), ("keep", int, 4), ("nstep", int, 5), ("proc", int, 8),
                       ("xmax", float, 6.0), ("h", float, 0.15), ("seed", int, 0)):
        ap.add_argument("--" + nm, type=ty, default=df)
    ap.add_argument("--struct", default="none", choices=list(STRUCT))
    ap.add_argument("--src", required=True)
    ap.add_argument("--tag", required=True)
    o = ap.parse_args()
    X = np.concatenate([np.atleast_2d(np.load(f))[:, : nvars(o.s)] for f in o.src.split(",")])
    rng = np.random.default_rng(o.seed)
    t0, res = time.time(), []
    with Pool(o.proc) as pool:
        for r in pool.imap_unordered(job, [(X[rng.integers(len(X))], o.s, o.p, o.q, o.struct, 100 * o.seed + w, o.keep, o.nstep, o.xmax, o.h)
                                           for w in range(o.walkers)]):
            res += r
    R = np.array(res)
    np.save(POOLS / f"members_{o.tag}.npy", R)
    if len(R):
        m = np.abs(R[:, : nvars(o.s)]).max(1)
        I = np.array([istab(r[: nvars(o.s)], o.s, o.q) / o.s for r in R])
        print(f"{len(R)} members in {time.time()-t0:.0f}s; max|A,b| {m.min():.3f}..{m.max():.3f}; I/s {I.min():.3f}..{I.max():.3f}, I>0 for {(I > 0).mean():.0%}")


if __name__ == "__main__":
    main()

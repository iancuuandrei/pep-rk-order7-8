"""Order lift q-1 -> q with a deflated endgame (multiple roots are the rule at q = 8):
   random structured PEP(s,p,q-1) solutions -> LM on PEP(s,p,q) -> deflated Newton -> __float128 check.
usage: python farm2.py --s 10 --p 5 --q 8 --struct s3 --minutes 5 --proc 12 --tag NAME [--fmax 1e-6]
output: pools/farm2_NAME.npy (rows hi|lo)"""

import os
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
os.environ.setdefault("PEP_THREADS", "1")

import argparse
import time
from multiprocessing import Pool

import numpy as np

from continuation import POOLS
from deflate import deflated_endgame
from engine import PEP, nvars
from optimize import istab
from prune_manifold import STRUCT


def job(a):
    s, p, q, kind, seed, n, fmax, its, sig = a
    np.seterr(all="ignore")
    ex = STRUCT[kind](s)
    P7, P8 = PEP(p, q - 1), PEP(p, q)
    X, info = P7.random(s, n, seed=seed, sigA=sig, sigB=0.3, ex=ex, maxit=400, tol=1e-10, stall_ratio=0.6, xmax=20.0,
                        cs1=0 if kind in ("none", "c2", "c2v") else 1)
    out, stat = [], [len(X), 0, 0, np.inf]
    if len(X) == 0:
        return out, stat
    Y, mf, _, it, st = P8.solve(X, s, ex=ex, maxit=its, tol=1e-14, stall_every=250, stall_ratio=0.8, xmax=40.0)
    o = np.argsort(mf)
    stat[3] = float(np.nanmin(mf))
    for i in o[: max(6, len(o) // 6)]:
        if not mf[i] < fmax:
            break
        stat[1] += 1
        e = deflated_endgame(P8, Y[i], s, ex)
        if e is None:                       # give the slow linear phase some more iterations and try again
            Z, m2, _, _, _ = P8.solve(Y[i], s, ex=ex, maxit=3000, tol=1e-14, stall_every=1000, stall_ratio=0.8, xmax=40.0, mu0=1e-8)
            if m2[0] < 0.3 * mf[i]:
                e = deflated_endgame(P8, Z[0], s, ex)
        if e is not None:
            out.append((np.r_[e[0], e[1]], e[2], e[3], e[4]))
            stat[2] += 1
    return out, stat


def main():
    ap = argparse.ArgumentParser()
    for nm, ty, df in (("s", int, 10), ("p", int, 4), ("q", int, 8), ("proc", int, 12), ("batch", int, 60), ("seed", int, 0), ("its", int, 1500),
                       ("minutes", float, 5.0), ("fmax", float, 1e-6), ("sig", float, 0.5)):
        ap.add_argument("--" + nm, type=ty, default=df)
    ap.add_argument("--struct", default="s3", choices=list(STRUCT))
    ap.add_argument("--tag", required=True)
    o = ap.parse_args()
    n = nvars(o.s)
    f = POOLS / f"farm2_{o.tag}.npy"
    found, t0, tot, tl = [], time.time(), np.zeros(3, int), time.time()
    best = np.inf

    def gen():
        k = 0
        while time.time() - t0 < 60 * o.minutes:
            yield (o.s, o.p, o.q, o.struct, 10_000 * o.seed + k, o.batch, o.fmax, o.its, o.sig)
            k += 1

    with Pool(o.proc) as pool:
        g = gen()
        pend = [pool.apply_async(job, (a,)) for _, a in zip(range(2 * o.proc), g)]
        while pend:
            r = pend.pop(0)
            out, stat = r.get()
            tot += np.array(stat[:3])
            best = min(best, stat[3])
            for x, F, k, w in out:
                found.append(x)
                print(f"  ** PEP({o.s},{o.p},{o.q}) |F| {F:.0e} ker {k} w {w} max {np.abs(x[:n]).max():.3f} I/s {istab(x[:n], o.s, o.q)/o.s:.3f} [{time.time()-t0:.0f}s]", flush=True)
                np.save(f, np.array(found))
            a = next(g, None)
            if a is not None:
                pend.append(pool.apply_async(job, (a,)))
            if time.time() - tl > 60:
                tl = time.time()
                print(f"  [{tl-t0:.0f}s] q-1 solutions {tot[0]}, endgames {tot[1]}, genuine {tot[2]}, best LM |F| {best:.0e}", flush=True)
    print(f"done: {tot[0]} PEP({o.s},{o.p},{o.q-1}) solutions lifted, {tot[1]} endgames, {tot[2]} genuine PEP({o.s},{o.p},{o.q}), best LM |F| {best:.0e} [{time.time()-t0:.0f}s]")


if __name__ == "__main__":
    main()

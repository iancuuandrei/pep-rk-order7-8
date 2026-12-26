"""
Stage pruning by Riemannian Levenberg-Marquardt descent of |K x|^2 on the solution set S(s,p,q).

K x = (b_k, A[k+1:,k])            "delete k"
K x = A[k,:] - A[j,:]             "merge k into j"

Every iterate satisfies F_PEP = 0 (deflated Newton corrector, |F| ~ 1e-15).  When K x reaches 0, or
stalls close to it, the stage is removed and the (s-1)-stage tableau is polished in __float128; it is
accepted only if |F| < 1e-24 with bounded coefficients.

usage: python prune_manifold.py --s 9 --p 4 --q 7 --struct d1c2 --walk 8 --proc 10 --src Butcher97_sqrt21 [--stages 5,6] [--tag name]
"""

from __future__ import annotations

import os
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
os.environ.setdefault("PEP_THREADS", "1")

import argparse
import json
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np

from catalog import reduce_tableau
from continuation import POOLS, kstruct, prune_rows, structured, structured3
from deflate import DPoint, capped, deflated_endgame, make_point, manifold_lm, newton, regauge, step, tangent
from engine import PEP, Extra, ib, load_baseline, nvars, pack, unpack

LOGS = POOLS.parent / "logs"


# d1c2: D(1) + C(2) + b_2 = 0;  s3: additionally b_3 = 0 and stage 2 only feeds stage 3 (DOP853, Curtis8, PEP(10,4,8));
# t4: b_2 = b_3 = b_4 = 0 and stage 2 only feeds stages 3, 4 (Cooper-Verner)
# kappa: kappa-modified D(1)/C(2) of the p = 2 families
# c2: C(2) for stages 3..s with b_2 = 0, no D(1)  (the PEP(8,6,7) family);  c2v / s3v: stages 2 and 3 act together as one virtual
# stage (b_2 = b_3 = 0, C(2) from stage 4 on), without / with D(1)
def _c2only(s: int, first: int = 2, d1: float = 0.0) -> Extra:
    K = np.zeros((first - 1, nvars(s)))
    for r in range(first - 1):
        K[r, ib(s, r + 1)] = 1.0
    return Extra(s, wD1=d1, wC={2: {i: 1.0 for i in range(first, s)}}, K=K, rhs=np.zeros(first - 1))


STRUCT = {"none": lambda s: None, "d1c2": structured, "s3": structured3, "kappa": kstruct,
          "t4": lambda s: structured3(s, b0=(1, 2, 3), a2from=4), "c2": _c2only, "c2v": lambda s: _c2only(s, 3),
          "s3v": lambda s: _c2only(s, 3, 1.0),
          "s3c3": lambda s: structured3(s, c3=range(3, s)),                      # s3 plus C(3) from stage 4 on (DOP853's own structure)
          "t4c3": lambda s: structured3(s, b0=(1, 2, 3), a2from=4, c3=range(4, s))}   # C(3) from stage 5 on, b_4 = 0 (Cooper-Verner)


def generic_near(P, x0, s, seed, h=0.01, tries=12, verbose=False, ex=None):
    """a generic point of the solution set close to a (special) known solution"""
    rng = np.random.default_rng(seed)
    J = P.eval(x0, s, ex)[1]
    U, S, Vt = np.linalg.svd(J)
    N = Vt[int((S > 1e-10 * S[0]).sum()):].T
    for t in range(tries):
        d = N @ rng.normal(size=N.shape[1])
        x = x0 + h * d / np.linalg.norm(d)
        X, mf, _, it, st = P.solve(x, s, ex=ex, maxit=400, tol=1e-15, stall_every=80, stall_ratio=0.8, mu0=1e-8)
        if not mf[0] < 1e-9:
            h *= 0.7
            continue
        hi, lo, hist = P.polish_quad(X[0], s, ex=ex, maxit=60, tol=1e-31)
        if hist.min() < 1e-24 and np.abs(hi).max() < 100:
            if verbose:
                print(f"    generic point at distance {np.linalg.norm(hi - x0):.1e}, |F| {hist.min():.0e}", flush=True)
            return hi
    return None


def start_point(P, x, s, ex=None, verbose=False):
    """polished, deflated and regauged point"""
    hi, lo, h = P.polish_quad(x, s, ex=ex, maxit=80, tol=1e-31)
    if not h.min() < 1e-22:
        return None
    for rtol in (None, 1e-10, 1e-9):
        try:
            pt = make_point(P, hi, s, ex, rtol=rtol, verbose=verbose)
        except np.linalg.LinAlgError:
            continue
        if pt.dT == 0:
            continue
        q, ok, it = newton(P, pt, hi, s, ex, min_it=1)
        if ok:
            return regauge(P, q, s, ex)
    return None


def random_walk(P, pt, s, rng, nstep=10, h=0.15, xmax=12.0, ex=None):
    v = None
    for i in range(nstep):
        T, dV, gap = tangent(P, pt, s, ex, full=True)
        y = rng.normal(size=T.shape[1])
        y /= np.linalg.norm(y)
        if v is not None:
            y = y + T.T @ v
            y /= np.linalg.norm(y)
        q, ok, it = step(P, pt, s, h * y, T, dV, ex)
        if ok and np.abs(q.x).max() < xmax and np.linalg.norm(q.x - pt.x) < 3 * h:
            v = (q.x - pt.x) / np.linalg.norm(q.x - pt.x)
            pt = regauge(P, q, s, ex)
            h = min(h * 1.3, 0.5)
        else:
            h *= 0.4
            v = None
            if h < 1e-4:
                break
    return pt


def drop(x, s, k, j):
    A, b = unpack(x, s)
    if j is not None:
        A[:, j] += A[:, k]
        b[j] += b[k]
    keep = [r for r in range(s) if r != k]
    return pack(A[np.ix_(keep, keep)], b[keep])


def job(a):
    name, x, s, p, q, seed, jobs, nstep, first, kind, maxit, cap = a
    ex, ex1 = STRUCT[kind](s), STRUCT[kind](s - 1)
    np.seterr(all="ignore")
    P = PEP(p, q)
    rng = np.random.default_rng(seed)
    out = []
    try:
        pt0 = start_point(P, x, s, ex)
        if pt0 is None:
            return [dict(name=name, seed=seed, op="start", ok=False)]
        pt1 = pt0 if first else random_walk(P, pt0, s, rng, nstep, ex=ex, xmax=max(12.0, 1.3 * np.abs(pt0.x).max()))
        dist = float(np.linalg.norm(pt1.x - pt0.x))
        for k, j in jobs:
            t0 = time.time()
            K = prune_rows(s, k, j)
            rec = []
            G2, J2 = capped(lambda z: K @ z, lambda z: K, cap=cap, weight=0.02)
            pt, g = manifold_lm(P, pt1, s, G2, J2, ex=ex, maxit=maxit, radius=0.2, xmax=max(25.0, 1.5 * np.abs(pt1.x).max()), record=rec)
            g = float(np.linalg.norm(K @ pt.x))
            g0 = float(np.linalg.norm(K @ pt1.x))
            r = dict(name=name, seed=seed, op=("delete %d" % (k + 1)) if j is None else "merge %d->%d" % (k + 1, j + 1), dist=dist,
                     g0=g0, g=g, its=len(rec), max=float(np.abs(pt.x).max()), path=[(i, float("%.3e" % c), round(m, 3)) for i, c, m in rec],
                     dim=pt.dT, x=pt.x.tolist() if g < 0.05 else None, seconds=0.0)
            if g < 0.05 and np.abs(pt.x).max() < 24:
                y = drop(pt.x, s, k, j)
                e = deflated_endgame(P, y, s - 1, ex1) if g < 1e-3 else None
                if e is None:
                    Y, mf, _, it, st = P.solve(y, s - 1, ex=ex1, maxit=2000, tol=1e-14, stall_every=200, stall_ratio=0.8, xmax=30.0, mu0=1e-6)
                    hi, lo, h = P.polish_quad(Y[0], s - 1, ex=ex1, maxit=60, tol=1e-31)
                    r["small_F"] = float(h.min())
                    if h.min() < 1e-24 and np.abs(hi).max() < 60:
                        e = (hi, lo, float(h.min()), -1, -1)
                    elif r["small_F"] < 1e-7:
                        e = deflated_endgame(P, Y[0], s - 1, ex1)
                if e is not None:
                    r["small_F"], r["pruned"], r["endgame"] = e[2], np.r_[e[0], e[1]].tolist(), [int(e[3]), int(e[4])]
                    r["moved"] = float(np.linalg.norm(e[0] - y))
            r["seconds"] = round(time.time() - t0, 1)
            out.append(r)
    except Exception as e:  # keep the pool alive, but report
        out.append(dict(name=name, seed=seed, op="error", err=repr(e)))
    return out


def main():
    ap = argparse.ArgumentParser()
    for nm, ty, df in (("s", int, 9), ("p", int, 4), ("q", int, 7), ("walk", int, 6), ("proc", int, 10), ("block", int, 4),
                       ("near", float, 0.05), ("maxsrc", int, 20), ("maxit", int, 120), ("nnear", int, 3), ("mindim", int, 6), ("cap", float, 4.0)):
        ap.add_argument("--" + nm, type=ty, default=df)
    ap.add_argument("--struct", default="none", choices=list(STRUCT))
    ap.add_argument("--src", required=True)
    ap.add_argument("--stages", default="")
    ap.add_argument("--ops", default="", help="explicit list such as 8>7,7,3  (merge 8 into 7, delete 7, delete 3)")
    ap.add_argument("--tag", default="")
    ap.add_argument("--brief", action="store_true", help="only list successful operations in the summary")
    o = ap.parse_args()
    s, p, q = o.s, o.p, o.q
    P, ex = PEP(p, q), STRUCT[o.struct](o.s)
    LOGS.mkdir(exist_ok=True)
    starts = []
    for src in o.src.split(","):
        if src.endswith(".npy"):
            X = np.atleast_2d(np.load(src))[:, : nvars(s)]
            idx = np.linspace(0, len(X) - 1, min(len(X), o.maxsrc)).astype(int)
            starts += [(f"{Path(src).stem}#{i}", X[i]) for i in idx]
        else:
            x0, s0, meta = load_baseline(src)
            assert s0 == s
            pt = start_point(P, x0, s, ex)
            if pt is not None and pt.V.shape[1] == 0:
                starts.append((src, x0))              # smooth point: start from the published method itself
                continue
            i = nok = 0
            while nok < o.nnear and i < 5 * o.nnear:                 # otherwise neighbours lying on a regular stratum
                g = generic_near(P, x0, s, seed=i, h=o.near, verbose=True, ex=ex)
                i += 1
                pt = None if g is None else start_point(P, g, s, ex)
                if pt is not None and pt.V.shape[1] <= 3 and pt.dT >= o.mindim:
                    starts.append((f"{src}~{i-1}", g))
                    nok += 1
    print(f"{len(starts)} starting points", flush=True)
    for nm, x in starts[:6]:
        pt = start_point(P, x, s, ex, verbose=True)
        print(f"  {nm}: {'no deflated point' if pt is None else 'dim %d, %d singular directions' % (pt.dT, pt.V.shape[1])}", flush=True)
    jobs = [(k, None) for k in range(s - 1, 0, -1)] + [(k, j) for k in range(2, s) for j in range(1, k)]
    if o.stages:
        lim = [int(v) - 1 for v in o.stages.split(",")]
        jobs = [jb for jb in jobs if jb[0] in lim]
    if o.ops:
        jobs = [(int(v.split(">")[0]) - 1, int(v.split(">")[1]) - 1 if ">" in v else None) for v in o.ops.split(",")]
    tasks = [(nm, x, s, p, q, 1000 * w + 7, jobs[c : c + o.block], 10, w == 0, o.struct, o.maxit, o.cap)
             for w in range(o.walk) for nm, x in starts for c in range(0, len(jobs), o.block)]
    print(f"{len(tasks)} tasks, {len(jobs)} prune operations per walker", flush=True)
    tag = o.tag or f"prune_{s}_{p}_{q}_{Path(o.src.split(',')[0]).stem}"
    log, found, t0 = [], [], time.time()
    with Pool(o.proc) as pool:
        for i, res in enumerate(pool.imap_unordered(job, tasks)):
            for r in res:
                if "pruned" in r:
                    found.append(r["pruned"])
                    x = np.array(r["pruned"])[: nvars(s - 1)]
                    print(f"  ** {r['name']} seed {r['seed']} {r['op']}: |Kx| {r['g0']:.2f} -> {r['g']:.1e}; PEP({s-1},{p},{q}) |F|={r['small_F']:.0e} "
                          f"max={np.abs(x).max():.3f} endgame {r.get('endgame')} moved {r.get('moved', 0):.1e} [{time.time()-t0:.0f}s]", flush=True)
                    np.save(POOLS / f"{tag}_pruned.npy", np.array(found))
                log.append(r)
            if i % 20 == 0:
                (LOGS / f"{tag}.json").write_text(json.dumps(log), encoding="utf-8")
                g = [r["g"] / max(r["g0"], 1e-300) for r in log if "g" in r]
                print(f"  [{i+1}/{len(tasks)}] {time.time()-t0:.0f}s, {len(g)} paths, |Kx|->0 for {sum(z < 1e-9 for z in g)}, pruned {len(found)}", flush=True)
    (LOGS / f"{tag}.json").write_text(json.dumps(log), encoding="utf-8")
    for op in sorted({r["op"] for r in log if "g" in r}):
        rr = [r for r in log if r["op"] == op]
        if o.brief and not any("pruned" in r for r in rr):
            continue
        print(f"  {op:14s}: runs {len(rr)}, best |Kx|/|Kx0| {min(r['g']/max(r['g0'], 1e-300) for r in rr):.2e}, |Kx|->0: {sum(r['g'] < 1e-9 for r in rr)}, pruned {sum('pruned' in r for r in rr)}")
    print(f"done in {time.time()-t0:.0f}s: {len(found)} exact PEP({s-1},{p},{q}) tableaux; errors {sum(r['op'] in ('error', 'start') for r in log)}")


if __name__ == "__main__":
    main()

"""
Experiment B: q = 8 stage pruning on deflated solution sets.

Stage k is pruned by a Riemannian Levenberg-Marquardt descent of |K x|^2 on the solution set S(s,p,8),
where K x = (b_k, A[k+1:,k]) ("delete k") or K x = A[k,:] - A[j,:] ("merge k into j"); every iterate
satisfies F_PEP = 0 to ~1e-15.  When K x reaches 0 (or stalls close to it) the stage is removed and the
(s-1)-stage tableau is polished in __float128; only |F| < 1e-24 with bounded coefficients counts.

Starting points: RK(11,8) baselines pushed off their special point (perturb + quad polish), and any
stored solution of the s-stage system.

usage: python experiment_b.py s p nwalk nproc source[,source...] [stages]
       source = baseline name or .npy file with solutions (first nvars(s) columns)
"""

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

from catalog import reduce_tableau
from continuation import POOLS, prune_rows
from deflate import DPoint, capped, make_point, manifold_lm, newton, regauge, step, tangent
from engine import PEP, load_baseline, nvars, pack, unpack

LOGS = POOLS.parent / "logs"


def generic_near(P, x0, s, seed, h=0.01, tries=12, verbose=False):
    """a generic point of the solution set close to a (special) known solution"""
    rng = np.random.default_rng(seed)
    J = P.eval(x0, s)[1]
    U, S, Vt = np.linalg.svd(J)
    N = Vt[int((S > 1e-10 * S[0]).sum()):].T
    for t in range(tries):
        d = N @ rng.normal(size=N.shape[1])
        x = x0 + h * d / np.linalg.norm(d)
        X, mf, _, it, st = P.solve(x, s, maxit=400, tol=1e-15, stall_every=80, stall_ratio=0.8, mu0=1e-8)
        if not mf[0] < 1e-9:
            h *= 0.7
            continue
        hi, lo, hist = P.polish_quad(X[0], s, maxit=60, tol=1e-31)
        if hist.min() < 1e-24 and np.abs(hi).max() < 100:
            if verbose:
                print(f"    generic point at distance {np.linalg.norm(hi - x0):.1e}, |F| {hist.min():.0e}", flush=True)
            return hi
    return None


def start_point(P, x, s, verbose=False):
    """polished, deflated and regauged point"""
    hi, lo, h = P.polish_quad(x, s, maxit=80, tol=1e-31)
    if not h.min() < 1e-22:
        return None
    for rtol in (1e-10, 3e-11, 1e-9):
        try:
            pt = make_point(P, hi, s, rtol=rtol, verbose=verbose)
        except np.linalg.LinAlgError:
            continue
        if pt.dT == 0:
            continue
        q, ok, it = newton(P, pt, hi, s, min_it=1)
        if ok:
            return regauge(P, q, s)
    return None


def random_walk(P, pt, s, rng, nstep=10, h=0.15, xmax=12.0):
    v = None
    for i in range(nstep):
        T, dV, gap = tangent(P, pt, s, full=True)
        y = rng.normal(size=T.shape[1])
        y /= np.linalg.norm(y)
        if v is not None:
            y = y + T.T @ v
            y /= np.linalg.norm(y)
        q, ok, it = step(P, pt, s, h * y, T, dV)
        if ok and np.abs(q.x).max() < xmax and np.linalg.norm(q.x - pt.x) < 3 * h:
            v = (q.x - pt.x) / np.linalg.norm(q.x - pt.x)
            pt = regauge(P, q, s)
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
    name, x, s, p, q, seed, jobs, nstep, first = a
    np.seterr(all="ignore")
    P = PEP(p, q)
    rng = np.random.default_rng(seed)
    out = []
    try:
        pt0 = start_point(P, x, s)
        if pt0 is None:
            return [dict(name=name, seed=seed, op="start", ok=False)]
        pt1 = pt0 if first else random_walk(P, pt0, s, rng, nstep)
        dist = float(np.linalg.norm(pt1.x - pt0.x))
        for k, j in jobs:
            t0 = time.time()
            K = prune_rows(s, k, j)
            rec = []
            G2, J2 = capped(lambda z: K @ z, lambda z: K, cap=4.0, weight=0.02)
            pt, g = manifold_lm(P, pt1, s, G2, J2, maxit=120, radius=0.2, xmax=25.0, record=rec)
            g = float(np.linalg.norm(K @ pt.x))
            g0 = float(np.linalg.norm(K @ pt1.x))
            r = dict(name=name, seed=seed, op=("delete %d" % (k + 1)) if j is None else "merge %d->%d" % (k + 1, j + 1), dist=dist,
                     g0=g0, g=g, its=len(rec), max=float(np.abs(pt.x).max()), path=[(i, float("%.3e" % c), round(m, 3)) for i, c, m in rec],
                     dim=pt.dT, x=pt.x.tolist() if g < 1e-9 else None, seconds=0.0)
            if g < 0.05 and np.abs(pt.x).max() < 24:
                y = drop(pt.x, s, k, j)
                Y, mf, _, it, st = P.solve(y, s - 1, maxit=3000, tol=1e-14, stall_every=200, stall_ratio=0.8, xmax=30.0, mu0=1e-6)
                hi, lo, h = P.polish_quad(Y[0], s - 1, maxit=80, tol=1e-31)
                r["small_F"] = float(h.min())
                if h.min() < 1e-24 and np.abs(hi).max() < 60:
                    r["pruned"] = np.r_[hi, lo].tolist()
            r["seconds"] = round(time.time() - t0, 1)
            out.append(r)
    except Exception as e:  # keep the pool alive, but report
        out.append(dict(name=name, seed=seed, op="error", err=repr(e)))
    return out


def main():
    s, p, nwalk, nproc = (int(v) for v in sys.argv[1:5])
    sources = sys.argv[5].split(",")
    q = 8
    P = PEP(p, q)
    LOGS.mkdir(exist_ok=True)
    starts = []
    for src in sources:
        if src.endswith(".npy"):
            X = np.load(src)
            for i, x in enumerate(np.atleast_2d(X)[:, : nvars(s)]):
                starts.append((f"{Path(src).stem}#{i}", x))
        else:
            x0, s0, meta = load_baseline(src)
            assert s0 == s
            i = nok = 0
            while nok < 3 and i < 14:     # keep neighbours lying on a regular stratum (few singular directions)
                g = generic_near(P, x0, s, seed=i, h=0.05, verbose=True)
                i += 1
                pt = None if g is None else start_point(P, g, s)
                if pt is not None and pt.V.shape[1] <= 2 and pt.dT >= 6:
                    starts.append((f"{src}~{i-1}", g))
                    nok += 1
    print(f"{len(starts)} starting points", flush=True)
    for nm, x in starts[:6]:
        pt = start_point(P, x, s, verbose=True)
        print(f"  {nm}: {'no deflated point' if pt is None else 'dim %d, %d singular directions' % (pt.dT, pt.V.shape[1])}", flush=True)
    jobs = [(k, None) for k in range(s - 1, 2, -1)] + [(k, j) for k in range(3, s) for j in range(2, k)]
    if len(sys.argv) > 6:
        lim = [int(v) - 1 for v in sys.argv[6].split(",")]
        jobs = [jb for jb in jobs if jb[0] in lim]
    tasks = []
    for nm, x in starts:
        for w in range(nwalk):
            for c in range(0, len(jobs), 4):
                tasks.append((nm, x, s, p, q, 1000 * w + 7, jobs[c : c + 4], 10, w == 0))
    print(f"{len(tasks)} tasks x {len(jobs)} prune operations in blocks of 4", flush=True)
    tag = f"b_{s}_{p}_{q}_{Path(sources[0]).stem}"
    log, found, t0 = [], [], time.time()
    with Pool(nproc) as pool:
        for i, res in enumerate(pool.imap_unordered(job, tasks)):
            for r in res:
                if "pruned" in r:
                    found.append(r["pruned"])
                    x = np.array(r["pruned"])[: nvars(s - 1)]
                    print(f"  ** {r['name']} seed {r['seed']} {r['op']}: |Kx| {r['g0']:.2f} -> {r['g']:.1e}; PEP({s-1},{p},{q}) |F|={r['small_F']:.0e} "
                          f"max={np.abs(x).max():.3f} [{time.time()-t0:.0f}s]", flush=True)
                    np.save(POOLS / f"{tag}_pruned.npy", np.array(found))
                log.append(r)
            if i % 10 == 0:
                (LOGS / f"experiment_{tag}.json").write_text(json.dumps(log), encoding="utf-8")
                g = [r["g"] / max(r["g0"], 1e-300) for r in log if "g" in r]
                print(f"  [{i+1}/{len(tasks)}] {time.time()-t0:.0f}s, {len(g)} paths, |Kx|->0 for {sum(z < 1e-9 for z in g)}, pruned {len(found)}", flush=True)
    (LOGS / f"experiment_{tag}.json").write_text(json.dumps(log), encoding="utf-8")
    ops = sorted({r["op"] for r in log if "g" in r})
    for op in ops:
        rr = [r for r in log if r["op"] == op]
        print(f"  {op:14s}: runs {len(rr)}, best |Kx|/|Kx0| {min(r['g']/r['g0'] for r in rr):.2e}, reached 0: {sum(r['g'] < 1e-9 for r in rr)}, pruned {sum('pruned' in r for r in rr)}")
    print(f"done in {time.time()-t0:.0f}s: {len(found)} exact PEP({s-1},{p},{q}) tableaux; errors {sum(r['op']=='error' for r in log)}")


if __name__ == "__main__":
    main()

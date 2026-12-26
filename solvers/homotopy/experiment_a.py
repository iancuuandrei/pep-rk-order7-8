"""
Experiment A: q = 7 stage pruning by manifold continuation.

Start points: published order-7 methods (they satisfy F_PEP = 0 for (p,q) = (4,7) and (3,7)),
plus random walks along the solution manifold through them.  For every stage k the path

    F_PEP(x) = 0,   (b_k, A[k+1:,k]) = t * (initial values),   t : 1 -> 0        ("delete k")
    F_PEP(x) = 0,   A[k,:] - A[j,:]  = t * (initial values),   t : 1 -> 0        ("merge k into j")

is tracked by a secant predictor and a Gauss-Newton/LM corrector.  t = 0 means that the stage is
redundant, so it is removed and the (s-1)-stage tableau is refined and stored.

All order-7 baselines satisfy D(1), C(2) (stages >= 3) and b_2 = 0; these rows are appended to the
corrector because F_PEP alone is badly conditioned there (sigma_min ~ 1e-6: 1/64 correctors converge
from a step of 0.3, against 64/64 with the structural rows).

usage: python experiment_a.py walkers p baseline[,baseline...] [free|struct]
"""

from __future__ import annotations

import json
import sys
import time

import numpy as np

from catalog import reduce_tableau
from continuation import POOLS, prune_path, refine, structured, tangent_basis, walk
from engine import PEP, load_baseline, nvars, pack, unpack

LOGS = POOLS.parent / "logs"


def endgame(P, x, t, s, k, j, ex_small, tmax=0.3, xmax=60.0):
    """Paths that stop shortly before t = 0: remove the stage there and let LM close the gap."""
    n1 = nvars(s - 1)
    near = np.nonzero((t < tmax) & (np.abs(x).max(1) < xmax))[0]
    if len(near) == 0:
        return np.zeros((0, n1))
    Y = []
    for i in near:
        A, b = unpack(x[i], s)
        if j is not None:            # stage k has become (almost) equal to stage j
            A[:, j] += A[:, k]
            b[j] += b[k]
        keep = [r for r in range(s) if r != k]
        Y.append(pack(A[np.ix_(keep, keep)], b[keep]))
    Y = np.array(Y)
    Z, mf, _, _, _ = P.solve(Y, s - 1, ex=ex_small, maxit=400, tol=1e-12, stall_every=50, stall_ratio=0.5, xmax=xmax)
    return refine(P, Z[mf < 1e-11], s - 1)[0]


def prune_all(name, X, s, p, q, ex=None, ex_small=None, merges=True, log=None, steps=20, xmax=60.0, jobs=None, out=None,
              maxit=40, logfile=None):
    """Try to delete every stage / merge every pair for all walkers.  Returns pruned solutions."""
    P1 = PEP(p, q)
    got = []
    if jobs is None:
        jobs = [(k, None) for k in range(1, s)]
        if merges:
            jobs += [(k, j) for k in range(2, s) for j in range(1, k)]
    for k, j in jobs:
        t0 = time.time()
        x, t, hist = prune_path(X, s, p, q, k, merge_into=j, steps=steps, xmax=xmax, record=True, maxit=maxit, ex_base=ex,
                                min_dt=2e-3)
        done = np.nonzero(t <= 0)[0]
        Z = []
        for i in done:
            y, se = reduce_tableau(x[i], s, tol=1e-7)
            if se == s - 1:
                Z.append(y)
        Zr = refine(P1, np.array(Z), s - 1)[0] if Z else np.zeros((0, nvars(s - 1)))
        Ze = endgame(P1, x[t > 0], t[t > 0], s, k, j, ex_small, xmax=xmax)
        what = f"delete {k + 1}" if j is None else f"merge {k + 1}->{j + 1}"
        base = [(round(float(tt), 4), float(mx), int(itn)) for i, tt, mx, itn in hist if i == 0]
        allZ = np.concatenate([Zr, Ze])
        rec = dict(method=name, s=s, p=p, q=q, op=what, walkers=len(X), reached_t0=int(len(done)), refined=int(len(Zr)),
                   endgame=int(len(Ze)), t_end_baseline=float(t[0]), t_end_best=float(t.min()),
                   t_end_median=float(np.median(t)), baseline_path=base,
                   min_max_coeff=float(np.abs(allZ).max(1).min()) if len(allZ) else None, seconds=round(time.time() - t0, 1))
        if log is not None:
            log.append(rec)
        print(f"  {name:20s} ({s},{p},{q}) {what:12s}: baseline path t_end={t[0]:.3f}, best {t.min():.3f}, median "
              f"{np.median(t):.3f}; exact t=0: {len(Zr)}/{len(X)}, endgame +{len(Ze)}"
              + (f", smallest max coeff {rec['min_max_coeff']:.3f}" if len(allZ) else "") + f"  [{rec['seconds']}s]", flush=True)
        if len(allZ):
            got.append(allZ)
            if out is not None:
                np.save(out, np.concatenate(got))
        if logfile is not None:
            logfile.write_text(json.dumps(log, indent=1), encoding="utf-8")
    return np.concatenate(got) if got else np.zeros((0, nvars(s - 1)))


def main():
    nw = int(sys.argv[1]) if len(sys.argv) > 1 else 24
    p = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    names = sys.argv[3].split(",") if len(sys.argv) > 3 else ["Butcher97_sqrt21", "Butcher97_rational"]
    mode = sys.argv[4] if len(sys.argv) > 4 else "struct"
    LOGS.mkdir(exist_ok=True)
    P = PEP(p, 7)
    for name in names:
        x0, s, meta = load_baseline(name)
        ex = structured(s) if mode == "struct" else None
        t0 = time.time()
        X = walk(P, x0, s, nw, seed=1, ex=ex, steps=15, h=0.15)
        d = np.linalg.norm(X - x0, axis=1)
        print(f"{name}: s={s}, walkers {nw} at distance {np.round(np.quantile(d[1:], [0, .5, 1]), 2)} from the baseline "
              f"({time.time()-t0:.0f}s), tangent dim {tangent_basis(P, x0, s, ex=ex)[0].shape[1]}", flush=True)
        log = []
        Z = prune_all(name, X, s, p, 7, ex=ex, ex_small=structured(s - 1) if mode == "struct" else None, log=log,
                      xmax=max(60.0, 1.5 * np.abs(x0).max()), out=POOLS / f"pruned_{name}_{s-1}_{p}_7_{mode}.npy",
                      logfile=LOGS / f"experiment_a_{name}_p{p}_{mode}.json")
        print(f"  => {name}: {len(Z)} exact {s-1}-stage solutions of PEP({s-1},{p},7)", flush=True)


if __name__ == "__main__":
    main()

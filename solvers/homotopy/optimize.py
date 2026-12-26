"""
Experiment C: motion inside the exact solution set  S(s,p,q) = {F_PEP = 0}  towards

    * cleaner coefficients          max |A,b| <= cap,  cap -> small
    * larger imaginary stability    I_stab / s -> large   (|R(iy)| <= 1 on [0, I_stab])

i.e. descent of L(x) = alpha |x|^2 - beta I_stab(x) along ker J_PEP (tangent space of the deflated system when the set is
non-reduced).  I_stab is a non-smooth function (the first root of a polynomial jumps when a hump touches 1), so the ascent is done
by continuation in the target Y:  "find x in S with |R(iy)|^2 <= 1 for y in [0,Y] and |x_i| <= cap" is a smooth hinge
least-squares problem, solved by the Riemannian Levenberg-Marquardt iteration of deflate.manifold_lm; Y is raised until it fails.
Every accepted iterate satisfies F_PEP = 0 to rounding.

usage: python optimize.py --s 10 --p 4 --q 8 --struct none --src pools/X.npy --tag NAME [--caps 5,3,2] [--maxsrc 8] [--proc 8]
output: pools/opt_NAME.npy (rows hi|lo), logs/opt_NAME.json
"""

from __future__ import annotations

import os
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
os.environ.setdefault("PEP_THREADS", "1")

import argparse
import json
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np

from continuation import POOLS
from deflate import manifold_lm, regauge, step, tangent
from engine import PEP, ia, ib, nvars, unpack
from prune_manifold import LOGS, STRUCT, random_walk, start_point


# ---------------------------------------------------------------------------
# stability polynomial and its derivatives
# ---------------------------------------------------------------------------
def alphas(x: np.ndarray, s: int, jac: bool = False):
    """alpha_k = b^T A^(k-1) 1, k = 0..s, and d alpha / d x"""
    A, b = unpack(x, s)
    u = [np.ones(s)]
    l = [b]
    for k in range(s - 1):
        u.append(A @ u[-1])
        l.append(l[-1] @ A)
    a = np.zeros(s + 1)
    a[0] = 1.0
    for k in range(1, s + 1):
        a[k] = b @ u[k - 1]
    if not jac:
        return a
    J = np.zeros((s + 1, len(x)))
    il = np.tril_indices(s, -1)
    for k in range(1, s + 1):
        J[k, ib(s, 0):] = u[k - 1]
        if k >= 2:
            G = np.zeros((s, s))
            for m in range(k - 1):
                G += np.outer(l[m], u[k - 2 - m])
            J[k, : ib(s, 0)] = G[il]          # np.tril_indices runs row by row, the ordering of x
    return a, J


def dcoef(a: np.ndarray, jac: bool = False):
    """|R(iy)|^2 - 1 = sum_m d_m y^(2m)"""
    s = len(a) - 1
    d = np.zeros(s + 1)
    D = np.zeros((s + 1, s + 1))
    for m in range(1, s + 1):
        for j in range(max(0, 2 * m - s), min(s, 2 * m) + 1):
            k = 2 * m - j
            sg = 1.0 if ((j - k) // 2) % 2 == 0 else -1.0
            d[m] += sg * a[j] * a[k]
            D[m, j] += 2 * sg * a[k]
    return (d, D) if jac else d


def istab(x: np.ndarray, s: int, q: int) -> float:
    """imaginary stability limit; the coefficients d_m, 2m <= q, vanish identically on the solution set"""
    d = dcoef(alphas(x, s))
    m0 = q // 2 + 1
    while m0 <= s and abs(d[m0]) < 1e-18:
        m0 += 1
    if m0 > s or d[m0] > 0:
        return 0.0
    r = np.roots(d[m0:][::-1])
    r = r[(np.abs(r.imag) < 1e-9 * np.maximum(1.0, np.abs(r.real))) & (r.real > 1e-15)].real
    return float(np.sqrt(r.min())) if len(r) else float("inf")


def goal(s: int, q: int, Y: float, cap: float, ngrid: int = 70, wS: float = 1e4, wC: float = 0.3, margin: float = 1e-3):
    """hinge residuals of  Q(y) = (|R(iy)|^2 - 1) / y^(2 m0) <= 0 on (0,Y]  and  |x_i| <= cap"""
    m0 = q // 2 + 1
    y2 = (np.linspace(0.02, 1.0, ngrid) * Y) ** 2 if Y > 0 else np.zeros(0)
    V = np.array([y2 ** (m - m0) for m in range(m0, s + 1)]).T if Y > 0 else None

    def g(x):
        c = wC * np.maximum(np.abs(x) - cap, 0.0)
        if Y <= 0:
            return c
        d = dcoef(alphas(x, s))
        return np.r_[np.maximum(wS * (V @ d[m0:]) + margin, 0.0), c]

    def Jg(x):
        C = np.diag(np.where(np.abs(x) > cap, wC * np.sign(x), 0.0))
        if Y <= 0:
            return C
        a, Ja = alphas(x, s, True)
        d, D = dcoef(a, True)
        r = wS * (V @ d[m0:]) + margin
        G = wS * V @ (D[m0:] @ Ja)
        G[r <= 0] = 0.0
        return np.vstack([G, C])

    return g, Jg


# ---------------------------------------------------------------------------
# continuation in Y / cap
# ---------------------------------------------------------------------------
def reach(P, pt, s, q, Y, cap, ex, maxit=60, radius=0.1):
    d0 = abs(dcoef(alphas(pt.x, s))[q // 2 + 1])
    g, Jg = goal(s, q, Y, cap, wS=0.3 / max(d0, 1e-9))
    q_, c = manifold_lm(P, pt, s, g, Jg, ex=ex, maxit=maxit, radius=radius, tol=1e-9, xmax=max(30.0, 1.2 * np.abs(pt.x).max()))
    return q_, c < 1e-6


def shrink(P, pt, s, q, ex, Y=0.0, f0=0.85, fmin=0.985, budget=200.0, floor=0.0):
    """smallest cap on max |A,b| (keeping stability up to Y)"""
    t0, f = time.time(), f0
    cap = np.abs(pt.x).max()
    while f < fmin + 1e-9 and time.time() - t0 < budget and cap > floor:
        new, ok = reach(P, pt, s, q, Y, cap * f, ex)
        if ok:
            pt, cap = regauge(P, new, s, ex), np.abs(new.x).max()
        else:
            f = 1 - (1 - f) * 0.45
    return pt


def ascend(P, pt, s, q, cap, ex, f0=1.12, fmin=1.001, budget=300.0, rng=None):
    """raise the imaginary stability limit under max |A,b| <= cap"""
    t0, f = time.time(), f0
    best = pt
    Y = istab(pt.x, s, q)
    if not np.isfinite(Y):
        return pt
    Yt = max(Y, 0.6)
    if Y < 0.6:                                         # unstable next to the origin: first make d_{m0} < 0
        for Yt in (0.6, 0.3, 0.1):
            new, ok = reach(P, pt, s, q, Yt, cap, ex, maxit=150)
            if ok and istab(new.x, s, q) > 0:
                pt = best = regauge(P, new, s, ex)
                Y = istab(pt.x, s, q)
                break
        else:
            return pt
    while f > fmin and time.time() - t0 < budget:
        new, ok = reach(P, pt, s, q, Y * f, cap, ex)
        Yn = istab(new.x, s, q)
        if ok and Yn > Y * (1 + 0.3 * (f - 1)):
            pt = best = regauge(P, new, s, ex)
            Y = Yn
        else:
            f = 1 + (f - 1) * 0.45
    return best


def job(a):
    name, x, s, p, q, kind, seed, caps, budget, nstep = a
    np.seterr(all="ignore")
    ex = STRUCT[kind](s)
    P = PEP(p, q)
    out = []
    t0 = time.time()

    def rec(stage, pt, **kw):
        hi, lo, h = P.polish_quad(pt.x, s, ex=ex, maxit=60, tol=1e-31)
        if not h.min() < 1e-24:
            hi, lo, h = P.polish_quad(pt.x, s, ex=ex, maxit=300, tol=1e-31)
        out.append(dict(name=name, seed=seed, stage=stage, F=float(h.min()), max=float(np.abs(hi).max()), norm=float(np.linalg.norm(hi)),
                        I=istab(hi, s, q) / s, dim=pt.dT, t=round(time.time() - t0, 1), x=np.r_[hi, lo].tolist(), **kw))

    try:
        pt = start_point(P, x, s, ex)
        if pt is None:
            return [dict(name=name, seed=seed, stage="start failed")]
        if seed:
            pt = random_walk(P, pt, s, np.random.default_rng(seed), nstep, ex=ex, xmax=max(12.0, 1.3 * np.abs(pt.x).max()))
        rec("start", pt)
        pc = shrink(P, pt, s, q, ex, budget=budget)
        rec("min max|A,b|", pc)
        for cap in caps:
            c = max(cap, 1.02 * np.abs(pc.x).max())
            src = pt if np.abs(pt.x).max() <= c else pc
            for lab, p0 in (("start", src), ("clean", pc)):
                pi = ascend(P, p0, s, q, c, ex, budget=budget)
                Y = istab(pi.x, s, q)
                if Y > 0:
                    rec(f"max I_stab (cap {cap:g}) from {lab}", pi, cap=float(c))
                    if lab == "clean" or p0 is pt:
                        ps = shrink(P, pi, s, q, ex, Y=0.985 * Y, budget=budget / 2)
                        rec(f"clean at I_stab (cap {cap:g}) from {lab}", ps, cap=float(c))
    except Exception as e:
        out.append(dict(name=name, seed=seed, stage="error", err=repr(e)))
    return out


def main():
    ap = argparse.ArgumentParser()
    for nm, ty, df in (("s", int, 10), ("p", int, 4), ("q", int, 8), ("proc", int, 8), ("walk", int, 1), ("maxsrc", int, 8), ("nstep", int, 10)):
        ap.add_argument("--" + nm, type=ty, default=df)
    ap.add_argument("--budget", type=float, default=60.0)
    ap.add_argument("--struct", default="none", choices=list(STRUCT))
    ap.add_argument("--src", required=True)
    ap.add_argument("--caps", default="5,3,2")
    ap.add_argument("--tag", required=True)
    o = ap.parse_args()
    X = np.concatenate([np.atleast_2d(np.load(f))[:, : nvars(o.s)] for f in o.src.split(",")])
    idx = np.unique(np.linspace(0, len(X) - 1, min(len(X), o.maxsrc)).astype(int))
    caps = [float(v) for v in o.caps.split(",")]
    tasks = [(f"{o.tag}#{i}", X[i], o.s, o.p, o.q, o.struct, w, caps, o.budget, o.nstep) for w in range(o.walk) for i in idx]
    print(f"{len(tasks)} tasks", flush=True)
    res, t0 = [], time.time()
    with Pool(o.proc) as pool:
        for k, r in enumerate(pool.imap_unordered(job, tasks)):
            res += r
            ok = [z for z in r if z.get("F", 1) < 1e-24]
            (LOGS / f"opt_{o.tag}.json").write_text(json.dumps(res), encoding="utf-8")
            good = [z for z in res if z.get("F", 1) < 1e-24]
            if good:
                np.save(POOLS / f"opt_{o.tag}.npy", np.array([z["x"] for z in good]))
            if ok:
                b1, b2 = min(ok, key=lambda z: z["max"]), max(ok, key=lambda z: z["I"])
                print(f"  [{k+1}/{len(tasks)}] {r[0]['name']} seed {r[0]['seed']}: start max {r[0].get('max', 0):.2f} I/s {r[0].get('I', 0):.3f} -> "
                      f"cleanest max {b1['max']:.3f} (I/s {b1['I']:.3f}); best I/s {b2['I']:.3f} (max {b2['max']:.2f}) [{time.time()-t0:.0f}s]", flush=True)
            else:
                print(f"  [{k+1}/{len(tasks)}] {r[0]['name']} seed {r[0]['seed']}: {[(z['stage'], z.get('err'), z.get('F')) for z in r]}", flush=True)
    good = sorted([z for z in res if z.get("F", 1) < 1e-24], key=lambda z: -z["I"])
    print("best imaginary stability:")
    for z in good[:6]:
        print(f"   I/s {z['I']:.4f} max {z['max']:.3f} |x| {z['norm']:.2f} dim {z['dim']} {z['name']} seed {z['seed']} {z['stage']}")
    print("smallest coefficients:")
    for z in sorted(good, key=lambda z: z["max"])[:6]:
        print(f"   max {z['max']:.4f} I/s {z['I']:.4f} |x| {z['norm']:.2f} dim {z['dim']} {z['name']} seed {z['seed']} {z['stage']}")


if __name__ == "__main__":
    main()

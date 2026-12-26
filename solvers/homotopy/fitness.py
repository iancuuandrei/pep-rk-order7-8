"""The arena's composite fitness (arena/archive.py) in double precision for many tableaux at once, and its ascent on the solution set.

    S = 4 I_stab/s - 2.5 log10 max(1, max|A,b|) - 0.8 log10 e_PEP - 0.4 log10 e_cl

e_PEP, e_cl: L2 norms of the order q+1 energy residual and of the order p+1 classical residual with the referee's own tables and
weights (read-only import).  The tables stop at order 8, so for q = 8 the arena uses e_PEP = 1 and so does this module.

usage: python fitness.py --check                                          compare with the referee
       python fitness.py --s 8 --p 4 --q 7 --src a.npy,b.npy --tag T [--top 40] [--steps 400] [--proc 12] [--cap 3] [--floor 2e-4]
output: pools/fit_T.npy (rows hi|lo, best first), logs/fit_T.json"""

from __future__ import annotations

import os
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
os.environ.setdefault("PEP_THREADS", "1")

import argparse
import json
import math
import time
from multiprocessing import Pool

import numpy as np

from continuation import POOLS
from engine import PEP, nvars
from optimize import istab
from prune_manifold import LOGS, start_point
from referee.oracle import TABLES

_T = TABLES["trees"]
_MOD = TABLES["mod_eq_terms"]
_N = len(_T)
_SL = {int(k): np.array(v) for k, v in TABLES["order_slices"].items()}
_GAM = np.array([1.0 / float(t["gamma"]) for t in _T])
_SIG = np.array([float(t["sigma"]) for t in _T])


def _annihilator(r: int) -> np.ndarray:
    rows = TABLES["ep_by_order"][str(r)]["annihilator_sparse"]
    M = np.zeros((len(rows), _N))
    for k, row in enumerate(rows):
        for ti, c in row["w_sparse"]:
            M[k, ti] = float(c) / _SIG[ti]
        M[k] /= math.sqrt(sum(float(c) ** 2 for _, c in row["w_sparse"]))
    return M


_ANN = {r: _annihilator(r) for r in range(2, 9)}


def errors(X: np.ndarray, s: int, p: int, q: int):
    """(e_cl, e_pep) for every row of X; e_pep = 1 when order q+1 is not tabulated"""
    X = np.atleast_2d(X)
    N = len(X)
    A = np.zeros((N, s, s))
    il = np.tril_indices(s, -1)
    m = len(il[0])
    A[:, il[0], il[1]] = X[:, :m]
    b = X[:, m : m + s]
    top = min(8, max(p + 1, q + 1))
    n = sum(t["order"] <= top for t in _T)
    Aphi, u = [None] * n, np.zeros((N, n))
    for i in range(n):
        f = np.ones((N, s))
        for ci, pw in _T[i]["child_mults"] or []:
            f = f * (Aphi[ci] if pw == 1 else Aphi[ci] ** pw)
        Aphi[i] = np.einsum("nij,nj->ni", A, f)
        u[:, i] = np.einsum("ni,ni->n", b, f)
    k = _SL[p + 1]
    e_cl = np.sqrt((((u[:, k] - _GAM[k]) / _SIG[k]) ** 2).sum(1))
    if q + 1 > 8:
        return e_cl, np.ones(N)
    v = np.zeros((N, n))
    v[:, 0] = u[:, 0]
    small = np.abs(v).max(0)
    for i in range(1, n):
        acc = np.zeros(N)
        for t in _MOD[i]:
            if any(small[ti] < 1e-13 for ti, _ in t["factors"]):       # orders 2..p of the modified equation vanish
                continue
            w = float(t["num"]) / float(t["den"]) * np.ones(N)
            for ti, pw in t["factors"]:
                w = w * v[:, ti] ** pw
            acc += w
        v[:, i] = u[:, i] - acc
        small[i] = np.abs(v[:, i]).max()
    return e_cl, np.sqrt(((v @ _ANN[q + 1][:, :n].T) ** 2).sum(1))


def fitness(X: np.ndarray, s: int, p: int, q: int, floor: float = 0.0):
    """S, I/s, max|A,b|, e_cl, e_pep.  A floor on both errors keeps the ascent from drifting towards points where order p+1 (or q+1)
    holds by coincidence: there S diverges although the method is just a member of the next family (use raise_order for those)"""
    X = np.atleast_2d(X)[:, : nvars(s)]
    e_cl, e_pep = errors(X, s, p, q)
    m = np.abs(X).max(1)
    I = np.array([istab(x, s, q) for x in X]) / s
    I = np.where(np.isfinite(I), I, 0.0)
    fl = max(floor, 1e-16)
    S = 4 * np.minimum(I, 1) - 2.5 * np.log10(np.maximum(m, 1)) - 0.8 * np.log10(np.maximum(e_pep, min(fl, 1e-6) if floor else fl)) - 0.4 * np.log10(np.maximum(e_cl, fl))
    return S, I, m, e_cl, e_pep


def ascend(a):
    """(1+1) evolution strategy in tangent coordinates; every accepted point is corrected back onto F_PEP = 0"""
    from deflate import regauge, step, tangent

    x, s, p, q, nstep, cap, seed, tag, fl = a
    np.seterr(all="ignore")
    P, rng = PEP(p, q), np.random.default_rng(seed)
    n = nvars(s)
    out = dict(name=tag, seed=seed, ok=False)
    try:
        S0 = float(fitness(x, s, p, q, fl)[0][0])
        pt = start_point(P, x[:n], s, None)
        out.update(S0=S0, dim=0 if pt is None else pt.dT)
        best, acc, h = S0, 0, 0.05
        if pt is not None and pt.dT > 0:
            T, dV, _ = tangent(P, pt, s, None, full=True)
            for k in range(nstep):
                y = rng.normal(size=T.shape[1])
                y *= h / np.linalg.norm(y)
                z, ok, _ = step(P, pt, s, y, T, dV, None)
                better = False
                if ok and np.abs(z.x).max() < cap and np.linalg.norm(z.x - pt.x) < 4 * h:
                    S1 = float(fitness(z.x, s, p, q, fl)[0][0])
                    better = S1 > best + 1e-7
                if better:
                    best, acc = S1, acc + 1
                    pt = regauge(P, z, s, None)
                    T, dV, _ = tangent(P, pt, s, None, full=True)
                    h = min(h * 1.6, 0.5)
                else:
                    h *= 0.87
                    if h < 2e-5:
                        break
            x = pt.x
        hi, lo, f = P.polish_quad(np.asarray(x)[:n], s, maxit=80, tol=1e-31)
        S, I, m, ec, ep = (float(v[0]) for v in fitness(hi, s, p, q, fl))
        out.update(ok=bool(f.min() < 1e-24), S=S, I=I, max=m, e_cl=ec, e_pep=ep, accepted=acc, x=np.r_[hi, lo].tolist())
    except Exception as e:
        out["err"] = repr(e)
    return out


def check():
    from catalog import dd_to_strings, load_all
    from referee.oracle import certify_candidate

    seen, worst = {}, 0.0
    for r in load_all():
        k = (r["s"], r["p"], r["q"])
        if seen.get(k, 0) >= 2:
            continue
        seen[k] = seen.get(k, 0) + 1
        c = certify_candidate(r["A"], r["b"], r["p"], r["q"], run_empirical=False)
        S, I, m, ec, ep = (float(v[0]) for v in fitness(r["_x"], *k))
        rel = max(abs(ec / c["leading_classical_err_norm"] - 1), abs(ep / (c["leading_pep_err_norm"] or 1.0) - 1), abs(I - c["stability"]["I_stab_per_stage"]))
        worst = max(worst, rel)
        print(f"  PEP{k}: S {S:.4f}  e_cl {ec:.4e} / {c['leading_classical_err_norm']:.4e}  e_pep {ep:.4e} / {c['leading_pep_err_norm']}  I/s {I:.4f} / {c['stability']['I_stab_per_stage']:.4f}")
    print(f"largest relative difference to the referee: {worst:.1e}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true")
    for nm, ty, df in (("s", int, 8), ("p", int, 4), ("q", int, 7), ("top", int, 40), ("steps", int, 400), ("proc", int, 12), ("cap", float, 3.0), ("walk", int, 1), ("floor", float, 2e-4)):
        ap.add_argument("--" + nm, type=ty, default=df)
    ap.add_argument("--src", default="")
    ap.add_argument("--tag", default="")
    o = ap.parse_args()
    if o.check:
        return check()
    s, p, q, n = o.s, o.p, o.q, nvars(o.s)
    X = np.concatenate([np.atleast_2d(np.load(f))[:, :n] for f in o.src.split(",")])
    S, I, m, ec, ep = fitness(X, s, p, q, o.floor)
    S = np.where(np.isfinite(S) & (m < o.cap) & (ec > 1e-9) & (ep > 1e-9), S, -np.inf)       # rows of higher order belong to the next family
    sel = []
    for i in np.argsort(-S):
        if len(sel) >= o.top or not np.isfinite(S[i]):
            break
        if all(np.linalg.norm(X[i] - X[j]) > 0.05 for j in sel):
            sel.append(int(i))
    print(f"{len(X)} rows, best S before the ascent: {S.max():.3f}; {len(sel)} starts from S {S[sel[-1]]:.3f} up", flush=True)
    t0, res = time.time(), []
    with Pool(o.proc) as pool:
        for r in pool.imap_unordered(ascend, [(X[i], s, p, q, o.steps, o.cap, 100 * w + 1, f"{o.tag}#{i}", o.floor) for w in range(o.walk) for i in sel]):
            res.append(r)
    good = sorted([r for r in res if r["ok"]], key=lambda r: -r["S"])
    np.save(POOLS / f"fit_{o.tag}.npy", np.array([r["x"] for r in good]))
    (LOGS / f"fit_{o.tag}.json").write_text(json.dumps(good), encoding="utf-8")
    for r in good[:8]:
        print(f"  {r['name']}: S {r['S0']:.3f} -> {r['S']:.3f} (dim {r['dim']}, {r['accepted']} accepted)  I/s {r['I']:.3f}  max {r['max']:.3f}  e_pep {r['e_pep']:.2e}  e_cl {r['e_cl']:.2e}")
    print(f"done in {time.time()-t0:.0f}s; errors {sum('err' in r for r in res)} {next((r['err'] for r in res if 'err' in r), '')}")


if __name__ == "__main__":
    main()

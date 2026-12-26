"""
Continuation toolkit on the PEP(s,p,q) solution manifolds.

  pool(...)            multistart pool of genuine solutions (cached in ./pools)
  lift(...)            continue solutions to a harder system (raise p or q)
  drop_and_solve(...)  remove a stage and re-converge (big-step pruning)
  prune_path(...)      predictor-corrector path b_k, A[:,k] -> 0 (or stage merging)
                       that stays on F_PEP = 0 at every step
  tangent_basis(...)   orthonormal basis of ker J_PEP
  slide(...)           projected-gradient motion along the manifold
"""

from __future__ import annotations

import time
from pathlib import Path
from typing import Callable, Dict, List, Optional, Sequence, Tuple

import numpy as np

from engine import NTHREADS, PEP, Extra, ia, ib, load_baseline, nvars, pack, rank_info, unpack

POOLS = Path(__file__).resolve().parent / "pools"


# ---------------------------------------------------------------------------
# structural rows
# ---------------------------------------------------------------------------
def kstruct(s: int, w: float = 1.0) -> Extra:
    """kappa-modified D(1) + C(2) satisfied by the p = 2 families (see Extra)"""
    return Extra(s, wD1=w, wC={2: {i: w for i in range(2, s)}}, kappa=True)


def structured(s: int, w: float = 1.0, c3: float = 0.0, b2: bool = True) -> Extra:
    """D(1) + C(2) (stages 3..s) + b_2 = 0, optionally C(3) for stages 4..s"""
    n = nvars(s)
    K = rhs = None
    if b2:
        K = np.zeros((1, n))
        K[0, ib(s, 1)] = 1.0
        rhs = [0.0]
    wC = {2: {i: w for i in range(2, s)}}
    if c3:
        wC[3] = {i: c3 for i in range(3, s)}
    return Extra(s, wD1=w, wC=wC, K=K, rhs=rhs)


def structured3(s: int, w: float = 1.0, b0: Sequence[int] = (1, 2), a2from: int = 3, c3: Sequence[int] = (),
                extra0: Sequence[Tuple[int, int]] = (), c2from: int = 2) -> Extra:
    """D(1) + C(2) (stages c2from+1..s) with b_j = 0 for j in b0 (0-based) and a_{i,2} = 0 for stages i > a2from.
    This is the structure found on the PEP(10,4,8) solutions (stage 2 only feeds stage 3)."""
    fixed = [ib(s, j) for j in b0] + [ia(i, 1) for i in range(a2from, s)] + [ia(i, j) for i, j in extra0]
    K = np.zeros((len(fixed), nvars(s)))
    K[np.arange(len(fixed)), fixed] = 1.0
    wC = {2: {i: w for i in range(c2from, s)}}
    if len(c3):
        wC[3] = {i: w for i in c3}
    return Extra(s, wD1=w, wC=wC, K=K, rhs=np.zeros(len(fixed)))


# ---------------------------------------------------------------------------
# genuineness filter
# ---------------------------------------------------------------------------
def refine(P: PEP, X: np.ndarray, s: int, tol: float = 2e-14, ex: Optional[Extra] = None, maxit: int = 60,
           xmax: float = 1e3):
    """Undamped refinement in double precision.  Degenerate limits (colliding stages,
    coefficients drifting to infinity) stall far above rounding level; genuine
    solutions reach ~1e-15.  Returns (X_ok, maxF_ok)."""
    if len(X) == 0:
        return X, np.zeros(0)
    Y, mf, _, _, _ = P.solve(X, s, ex=ex, maxit=maxit, tol=1e-16, stall_every=10, stall_ratio=0.9, mu0=1e-13,
                             xmax=xmax)
    ok = np.isfinite(mf) & (mf < tol) & (np.abs(Y).max(axis=1) < xmax) & np.isfinite(Y).all(axis=1)
    return Y[ok], mf[ok]


def quad_check(P: PEP, X: np.ndarray, s: int, ex: Optional[Extra] = None, tol: float = 1e-24, maxit: int = 40,
               xmax: float = 100.0, nthreads: Optional[int] = None):
    """__float128 polish of every row of X in parallel; returns (indices, hi, lo, best |F|) of the genuine ones.
    This is the decisive test at order 8, where degenerate limits reach |F| ~ 1e-12 in double precision."""
    from concurrent.futures import ThreadPoolExecutor

    def one(x):
        hi, lo, h = P.polish_quad(x, s, ex=ex, maxit=maxit, tol=1e-30)
        return hi, lo, float(np.nanmin(h)) if len(h) else np.inf

    if len(X) == 0:
        return np.zeros(0, int), np.zeros((0, nvars(s))), np.zeros((0, nvars(s))), np.zeros(0)
    with ThreadPoolExecutor(nthreads or NTHREADS) as tp:
        r = list(tp.map(one, X))
    m = np.array([z[2] for z in r])
    hi, lo = np.array([z[0] for z in r]), np.array([z[1] for z in r])
    ok = np.nonzero((m < tol) & np.isfinite(hi).all(1) & (np.abs(hi).max(1) < xmax))[0]
    return ok, hi[ok], lo[ok], m[ok]


def random_starts(s: int, n: int, seed: int, sigA: float = 0.5, sigB: float = 0.3, cs1: bool = True,
                  c2: Optional[Tuple[float, float]] = None, c3: Optional[Tuple[float, float]] = None) -> np.ndarray:
    """random tableaux with prescribed uniform nodes (same law as the C++ generator)"""
    rng = np.random.default_rng(seed)
    c = rng.uniform(0, 1, size=(n, s))
    c[:, 0] = 0
    if cs1:
        c[:, -1] = 1
    if c2 is not None:
        c[:, 1] = rng.uniform(*c2, size=n)
    if c3 is not None:
        c[:, 2] = rng.uniform(*c3, size=n)
    X = np.zeros((n, nvars(s)))
    for i in range(1, s):
        a = sigA * rng.normal(size=(n, i))
        a += ((c[:, i] - a.sum(1)) / i)[:, None]
        X[:, ia(i, 0) : ia(i, 0) + i] = a
    b = sigB * rng.normal(size=(n, s))
    b += ((1 - b.sum(1)) / s)[:, None]
    X[:, ib(s, 0) :] = b
    return X


def node_rows(s: int, nodes: Sequence[int]) -> np.ndarray:
    """linear forms c_i = sum_j a_ij for the given 0-based stages"""
    K = np.zeros((len(nodes), nvars(s)))
    for r, i in enumerate(nodes):
        K[r, ia(i, 0) : ia(i, 0) + i] = 1
    return K


def with_rows(ex: Extra, K: np.ndarray, rhs: np.ndarray) -> Extra:
    """append linear rows K x = rhs (rhs: nlin or nstart x nlin) to a structural system"""
    s = ex.s
    rhs = np.asarray(rhs, dtype=float)
    if ex.nlin:
        r0 = ex.rhs if ex.rhs is not None else np.zeros(ex.nlin)
        rhs = np.concatenate([r0, rhs]) if rhs.ndim == 1 else np.hstack([np.broadcast_to(r0, (len(rhs), ex.nlin)), rhs])
        K = np.vstack([ex.K, K])
    out = Extra(s, wD1=ex.wD1, K=K, rhs=rhs, kappa=bool(ex.kap))
    out.wC, out.fixed = ex.wC, ex.fixed
    return out


def pool(s: int, p: int, q: int, nstart: int, seed: int = 0, sigA: float = 0.5, sigB: float = 0.3,
         ex: Optional[Extra] = None, tag: str = "free", cap: int = 20000, maxit: int = 400, xmax: float = 30.0,
         cs1: int = 0, stall_ratio: float = 0.5, verbose: bool = True, use_cache: bool = True) -> np.ndarray:
    POOLS.mkdir(exist_ok=True)
    f = POOLS / f"pool_{s}_{p}_{q}_{tag}_{nstart}_{seed}_{sigA}.npy"
    if use_cache and f.exists():
        return np.load(f)
    P = PEP(p, q)
    t = time.time()
    X, info = P.random(s, nstart, seed=seed, sigA=sigA, sigB=sigB, cs1=cs1, ex=ex, maxit=maxit, tol=1e-12,
                       stall_ratio=stall_ratio, xmax=xmax, cap=cap)
    X, mf = refine(P, X, s)
    np.save(f, X)
    if verbose:
        dt = time.time() - t
        mx = np.sort(np.abs(X).max(axis=1))[:3] if len(X) else []
        print(f"  pool PEP({s},{p},{q}) {tag}: {info['nconv']}/{nstart} converged, {len(X)} genuine, "
              f"{dt:.0f}s ({info['iters']/dt/1e3:.0f}k it/s), smallest max|A,b| {np.round(mx, 3)}", flush=True)
    return X


def lift(X: np.ndarray, s: int, p: int, q: int, maxit: int = 3000, stall_every: int = 200, stall_ratio: float = 0.9,
         xmax: float = 100.0, ex: Optional[Extra] = None, label: str = "", mu0: float = 1e-3) -> np.ndarray:
    """Converge the harder system PEP(s,p,q) from solutions of an easier one."""
    P = PEP(p, q)
    t = time.time()
    Y, mf, _, it, st = P.solve(X, s, ex=ex, maxit=maxit, tol=1e-12, stall_every=stall_every, stall_ratio=stall_ratio,
                               xmax=xmax, mu0=mu0)
    Z, _ = refine(P, Y[mf < 1e-11], s)
    b = np.sort(mf)[:3]
    print(f"  lift{label} -> PEP({s},{p},{q}): {(mf < 1e-11).sum()}/{len(X)} converged, {len(Z)} genuine, "
          f"best |F| {b[0] if len(b) else np.nan:.1e}, {time.time()-t:.0f}s", flush=True)
    return Z


def drop_stage(X: np.ndarray, s: int, k: int) -> np.ndarray:
    """Delete stage k (0-based) from every tableau; its column mass is moved onto the
    stage whose abscissa is closest so that row sums c_i and sum(b) are kept."""
    out = np.zeros((len(X), nvars(s - 1)))
    keep = [i for i in range(s) if i != k]
    for r, x in enumerate(X):
        A, b = unpack(x, s)
        c = A.sum(1)
        for i in range(k + 1, s):
            cand = [j for j in range(i) if j != k]
            j = min(cand, key=lambda z: abs(c[z] - c[k]))
            A[i, j] += A[i, k]
        j = min(keep, key=lambda z: abs(c[z] - c[k]))
        b[j] += b[k]
        out[r] = pack(A[np.ix_(keep, keep)], b[keep])
    return out


def drop_and_solve(X: np.ndarray, s: int, p: int, q: int, stages: Optional[Sequence[int]] = None, **kw) -> np.ndarray:
    res = []
    for k in stages if stages is not None else range(1, s):
        Z = lift(drop_stage(X, s, k), s - 1, p, q, label=f" (drop {k + 1} of {s})", **kw)
        if len(Z):
            res.append(Z)
    return np.concatenate(res) if res else np.zeros((0, nvars(s - 1)))


# ---------------------------------------------------------------------------
# predictor-corrector pruning paths
# ---------------------------------------------------------------------------
def prune_rows(s: int, k: int, merge_into: Optional[int] = None) -> np.ndarray:
    """Linear forms that vanish exactly when stage k (0-based) is redundant:
    b_k and A[i,k] (i>k), or, when merging, row k minus row j."""
    n = nvars(s)
    rows = []
    if merge_into is None:
        r = np.zeros(n)
        r[ib(s, k)] = 1
        rows.append(r)
        for i in range(k + 1, s):
            r = np.zeros(n)
            r[ia(i, k)] = 1
            rows.append(r)
    else:
        j0 = merge_into
        assert j0 < k
        for j in range(k):
            r = np.zeros(n)
            r[ia(k, j)] = 1
            if j < j0:
                r[ia(j0, j)] = -1
            rows.append(r)
    return np.array(rows)


def prune_path(X: np.ndarray, s: int, p: int, q: int, k: int, merge_into: Optional[int] = None, steps: int = 40,
               wK: float = 1.0, maxit: int = 60, tol: float = 1e-11, xmax: float = 50.0, record: bool = False,
               ex_base: Optional[Extra] = None, min_dt: float = 1e-3, jump_max: float = 0.5, mu0: float = 1e-8):
    """Track F_PEP(x)=0, K x = t * K x0 from t=1 to t=0 with adaptive steps for a batch.

    Secant predictor + LM corrector (minimum-norm on the kernel).  Paths that turn
    back (fold) or leave |x|<xmax die; returns (x_end, t_end, history)."""
    P = PEP(p, q)
    K = prune_rows(s, k, merge_into) * wK
    N = len(X)
    x = X.copy()
    xp = X.copy()
    t = np.ones(N)
    tp = np.ones(N)
    dt = np.full(N, 1.0 / steps)
    alive = np.ones(N, dtype=bool)
    r0 = X @ K.T
    hist = [] if record else None
    for it in range(20 * steps):
        idx = np.nonzero(alive & (t > 0))[0]
        if len(idx) == 0:
            break
        tn = np.maximum(t[idx] - dt[idx], 0.0)
        den = np.where(tp[idx] > t[idx], tp[idx] - t[idx], 1.0)
        pred = x[idx] + ((t[idx] - tn) / den)[:, None] * (x[idx] - xp[idx])
        rhs = tn[:, None] * r0[idx]
        kw = {}
        if ex_base is not None:
            KK = K if ex_base.K is None else np.vstack([K, ex_base.K])
            rr = rhs if ex_base.nlin == 0 else np.hstack([rhs, np.broadcast_to(ex_base.rhs, (len(idx), ex_base.nlin))])
            ex = Extra(s, wD1=ex_base.wD1, K=KK, rhs=rr, kappa=bool(ex_base.kap))
            ex.wC = ex_base.wC
        else:
            ex = Extra(s, K=K, rhs=rhs)
        Y, mf, _, itn, st = P.solve(pred, s, ex=ex, maxit=maxit, tol=tol, stall_every=20, stall_ratio=0.5, mu0=mu0,
                                    xmax=xmax)
        jump = np.abs(Y - pred).max(axis=1)
        ok = (mf < tol) & (jump < jump_max)
        for a, i in enumerate(idx):
            if ok[a]:
                xp[i], tp[i] = x[i], t[i]
                x[i], t[i] = Y[a], tn[a]
                if itn[a] < 12:
                    dt[i] = min(dt[i] * 1.6, 0.1)
                if record:
                    hist.append((i, t[i], np.abs(Y[a]).max(), itn[a]))
            else:
                dt[i] *= 0.4
                if dt[i] < min_dt:
                    alive[i] = False
    return x, t, hist


# ---------------------------------------------------------------------------
# tangent space and projected gradient motion
# ---------------------------------------------------------------------------
def tangent_basis(P: PEP, x: np.ndarray, s: int, rtol: float = 1e-8, ex: Optional[Extra] = None) -> Tuple[np.ndarray, int]:
    F, J = P.eval(x, s, ex)
    U, S, Vt = np.linalg.svd(J, full_matrices=True)
    r = int((S > rtol * S[0]).sum())
    return Vt[r:].T, r


def correct(P: PEP, X: np.ndarray, s: int, tol: float = 5e-15, maxit: int = 30, xmax: float = 100.0,
            ex: Optional[Extra] = None):
    Y, mf, _, _, _ = P.solve(X, s, ex=ex, maxit=maxit, tol=tol, stall_every=maxit, stall_ratio=2.0, mu0=1e-11, xmax=xmax)
    return Y, mf


def walk(P: PEP, x0: np.ndarray, s: int, n: int, seed: int = 1, steps: int = 12, h: float = 0.1, xmax: float = 40.0,
         ex: Optional[Extra] = None, keep_first: bool = True) -> np.ndarray:
    """n persistent random walkers on the solution manifold through x0 (the first stays at x0)."""
    rng = np.random.default_rng(seed)
    X = np.repeat(x0[None], n, axis=0)
    D = np.zeros_like(X)
    H = np.full(n, h)
    lim = max(xmax, 1.2 * np.abs(x0).max())
    for it in range(steps):
        T = X.copy()
        for i in range(1 if keep_first else 0, n):
            N, r = tangent_basis(P, X[i], s, ex=ex)
            if N.shape[1] == 0:
                continue
            d = N @ (N.T @ (0.7 * D[i]) + 0.7 * rng.normal(size=N.shape[1]) / N.shape[1] ** 0.5)
            d /= np.linalg.norm(d) + 1e-300
            D[i] = d
            T[i] = X[i] + H[i] * d
        Y, mf = correct(P, T, s, tol=3e-14, maxit=40, xmax=lim, ex=ex)
        ok = np.isfinite(mf) & (mf < 1e-12) & (np.abs(Y).max(1) < lim) & (np.abs(Y - T).max(1) < 0.6 * np.maximum(H, 0.02))
        if keep_first:
            ok[0] = False
        X[ok] = Y[ok]
        H = np.where(ok, np.minimum(H * 1.3, 4 * h), H * 0.4)
        D[~ok] = 0
    return X


def slide(P: PEP, x: np.ndarray, s: int, f: Callable[[np.ndarray], float], grad: Optional[Callable] = None,
          steps: int = 200, h0: float = 0.02, verbose: bool = False, ftol: float = 1e-9, fd: float = 1e-6,
          dim_guard: Optional[int] = None):
    """Minimise f along the solution manifold: nonlinear-CG direction in ker J_PEP,
    batched line search, Gauss-Newton retraction after every step."""
    fx = f(x)
    h = h0
    d_old = g_old = None
    for it in range(steps):
        N, r = tangent_basis(P, x, s)
        if grad is not None:
            g = N.T @ grad(x)
        else:
            g = np.array([(f(x + fd * N[:, j]) - f(x - fd * N[:, j])) / (2 * fd) for j in range(N.shape[1])])
        gn = np.linalg.norm(g)
        if gn < 1e-10:
            break
        d = -(N @ g)
        if d_old is not None:
            beta = max(0.0, float((N @ g) @ ((N @ g) - g_old)) / max(float(g_old @ g_old), 1e-300))
            d2 = d + beta * (N @ (N.T @ d_old))
            if d2 @ (N @ g) < 0:
                d = d2
        g_old = N @ g
        d_old = d.copy()
        dn = d / np.linalg.norm(d)
        hs = h * np.array([0.05, 0.2, 0.5, 1.0, 2.0, 4.0, 8.0])
        Y, mf = correct(P, x + hs[:, None] * dn, s)
        fs = np.array([f(Y[k]) if (np.isfinite(mf[k]) and mf[k] < 1e-12) else np.inf for k in range(len(hs))])
        k = int(np.argmin(fs))
        if not fs[k] < fx - 1e-15:
            h *= 0.1
            d_old = None
            if h < 1e-7:
                break
            continue
        gain = fx - fs[k]
        x, fx, h = Y[k], fs[k], max(hs[k], 1e-7)
        if verbose and it % 10 == 0:
            print(f"    slide it={it} f={fx:.6f} step={h:.1e} dim={N.shape[1]}", flush=True)
        if gain < ftol * max(1.0, abs(fx)):
            break
    return x, fx

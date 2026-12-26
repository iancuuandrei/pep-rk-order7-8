"""
Deflated Gauss-Newton on non-reduced PEP solution sets.

At order q = 8 every solution set found so far is a *multiple* zero set: ker J_PEP(x) is larger than the
tangent space T of the set, and the second-order obstruction on ker J consists of products of a few
linear forms (one form for PEP(8,2,8), two for PEP(10,4,8) / PEP(11,4,8)).  Plain Gauss-Newton is then
only (sub)linearly convergent, whatever the damping.  Here the singular directions V = (v_1..v_w) become
unknowns (Leykin-Verschelde-Zhao deflation)

        F(x) = 0,     J(x) v_i = 0,     G^T v_i = const,        G = basis of ker J at the reference point,

which is a regular system whose solution set projects one-to-one onto the original set, so predictor-
corrector motion, pruning paths and projected gradients work again with quadratic convergence.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable, List, Optional, Sequence, Tuple

import numpy as np
from scipy.linalg import solve_triangular

from engine import PEP, Extra, nvars


def gap_rank(S: np.ndarray, n: int, floor: float = 1e-12) -> int:
    """numerical rank by the largest gap: S[r:] <= floor * S[0] and S[r-1] / S[r] maximal.  Needed next to crossings of
    solution branches, where genuine singular values are as small as 1e-10 while rounding noise sits at 1e-15."""
    S = np.r_[S, np.zeros(max(0, n - len(S)))]
    z = np.maximum(S, 3e-17 * S[0])
    best, rk = 0.0, n
    for r in range(1, n + 1):
        nxt = z[r] if r < n else 3e-16 * S[0]
        if (r == n or S[r] <= floor * S[0]) and z[r - 1] / nxt > best:
            best, rk = z[r - 1] / nxt, r
    return rk


def cone(P: PEP, x: np.ndarray, s: int, ex: Optional[Extra] = None, rtol: Optional[float] = None, h: float = 2e-5,
         gap: Optional[int] = None):
    """Second-order analysis of ker J.  Returns (N, r, qs, W, T): ker basis, rank J, singular values of the
    quadric map, basis of the singular directions W and of the tangent space T (both as n-vectors)."""
    F, J = P.eval(x, s, ex)
    U, S, Vt = np.linalg.svd(J, full_matrices=True)
    r = gap if gap is not None else gap_rank(S, len(x)) if rtol is None else int((S > rtol * S[0]).sum())
    N, C = Vt[r:].T, U[:, r:]
    k = N.shape[1]
    if k == 0:
        return N, r, np.zeros(0), N[:, :0], N
    H = np.zeros((C.shape[1], k, k))
    for a in range(k):
        dJ = (P.eval(x + h * N[:, a], s, ex)[1] - P.eval(x - h * N[:, a], s, ex)[1]) / (2 * h)
        H[:, a, :] = C.T @ dJ @ N
    H = (H + H.transpose(0, 2, 1)) / 2
    qs = np.linalg.svd(H.reshape(len(H), -1), compute_uv=False)
    # accumulated row space of all quadrics, each independent quadric normalised
    Uq, Sq, Vq = np.linalg.svd(H.reshape(len(H), -1), full_matrices=False)
    # genuine obstructions are >= 1e-8 at q = 8; finite-difference noise of smooth points is ~1e-10
    keep = Sq > max(1.5e-9, 1e-5 * Sq[0])
    M = np.zeros((k, k))
    for q in Vq[keep]:
        Q = q.reshape(k, k)
        Q = (Q + Q.T) / 2
        M += Q @ Q.T
    ev, EV = np.linalg.eigh(M)
    w = int((ev > 1e-4).sum()) if keep.any() else 0
    return N, r, qs, N @ EV[:, k - w :], N @ EV[:, : k - w]


@dataclass
class DPoint:
    x: np.ndarray
    V: np.ndarray        # n x w singular directions (w = 0: ordinary smooth point)
    G: np.ndarray        # n x k gauge basis (ker J at the reference point)
    dT: int              # dimension of the solution set
    res: float = np.inf


def make_point(P: PEP, x: np.ndarray, s: int, ex: Optional[Extra] = None, rtol: Optional[float] = None, verbose: bool = False) -> DPoint:
    N, r, qs, W, T = cone(P, x, s, ex, rtol)
    if verbose:
        print(f"    rank {r}, ker {N.shape[1]}, quadrics {np.array2string(qs[:5], precision=1)}, singular dirs {W.shape[1]}, dim {T.shape[1]}")
    return DPoint(x=x.copy(), V=W.copy(), G=N, dT=T.shape[1])


def _reduced(P, x, V, G, C, s, ex, K, rhs, h):
    """Block elimination of the V-unknowns.  With S = [J; G^T] = Q [R; 0] every row block
        S dv_i + [H_i; 0] dx = -[J v_i; G^T v_i - c_i]
    splits into R dv_i = ... and a part that only involves dx.  Returns the reduced system for dx,
    a back-substitution closure for dv_i, and the residual sizes."""
    n, w = len(x), V.shape[1]
    F, J = P.eval(x, s, ex)
    M = len(F)
    rowsB, rowsR, back = [J], [-F], []
    jv = 0.0
    if w:
        k = G.shape[1]
        Q, R = np.linalg.qr(np.vstack([J, G.T]), mode="complete")
        R = R[:n]
        for i in range(w):
            v = V[:, i]
            H = (P.eval(x + h * v, s, ex)[1] - P.eval(x - h * v, s, ex)[1]) / (2 * h)
            r = J @ v
            jv = max(jv, float(np.abs(r).max()))
            QE = Q[:M].T @ H
            qb = -(Q[:M].T @ r + Q[M:].T @ (G.T @ v - C[:, i]))
            rowsB.append(QE[n:])
            rowsR.append(qb[n:])
            back.append((QE[:n], qb[:n]))
    if K is not None:
        rowsB.append(K)
        rowsR.append(rhs - K @ x)

    def dv(dx, hom=False):
        out = np.zeros((n, w) if dx.ndim == 1 else (n, w, dx.shape[1]))
        for i, (E, q) in enumerate(back):
            y = -(E @ dx)
            if not hom:
                y = y + (q if dx.ndim == 1 else q[:, None])
            out[:, i] = solve_triangular(R, y, check_finite=False)
        return out

    return np.vstack(rowsB), np.concatenate(rowsR), dv, float(np.abs(F).max()), jv


def _solve(B: np.ndarray, R: np.ndarray, damp: float = 1e-10) -> np.ndarray:
    """min-norm-like solution of B z = R through QR of the slightly damped system"""
    m = B.shape[1]
    M = np.zeros((B.shape[0] + m, m + 1))
    M[: B.shape[0], :m] = B
    M[: B.shape[0], m] = R
    M[np.arange(B.shape[0], B.shape[0] + m), np.arange(m)] = damp
    q = np.linalg.qr(M, mode="r")
    return solve_triangular(q[:m, :m], q[:m, m], check_finite=False)


def newton(P: PEP, pt: DPoint, x: np.ndarray, s: int, ex: Optional[Extra] = None, K=None, rhs=None, tol: float = 3e-15,
           maxit: int = 12, h: float = 1e-5, max_step: float = 1.0, V0: Optional[np.ndarray] = None,
           min_it: int = 0) -> Tuple[DPoint, bool, int]:
    """Correct x (and V) back to the solution set, optionally with extra linear rows K x = rhs."""
    G = pt.G
    C = G.T @ pt.V
    V = (pt.V if V0 is None else V0).copy()
    x = x.copy()
    last = np.inf
    for it in range(maxit + 1):
        B, R, dv, f, jv = _reduced(P, x, V, G, C, s, ex, K, rhs, h)
        kr = 0.0 if K is None else float(np.abs(R[-len(K):]).max())
        tot = max(f, 0.01 * jv, kr)
        sc = max(1.0, float(np.abs(x).max()) / 3.0) ** 1.5 if np.isfinite(x).all() else 1.0   # rounding level grows with max|A,b|
        if it >= min_it and f < tol * sc and jv < 2e-11 * sc and kr < 1e-12 * sc:
            return DPoint(x, V, G, pt.dT, f), True, it
        if it == maxit or not np.isfinite(tot) or tot > 1e3 or (it > 3 and tot > 5 * last):
            break
        last = tot
        dx = _solve(B, R)
        st = np.abs(dx).max()
        if not np.isfinite(st):
            break
        if st > max_step:
            dx *= max_step / st
        x = x + dx
        if V.shape[1]:
            V = V + dv(dx)
    ok = bool(np.isfinite(tot) and f < 30 * tol * sc and jv < 1e-9 * sc and kr < 1e-11 * sc)
    return DPoint(x, V, G, pt.dT, f), ok, maxit


def tangent(P: PEP, pt: DPoint, s: int, ex: Optional[Extra] = None, h: float = 1e-5, full: bool = False):
    """orthonormal basis of the tangent space of the solution set at a converged point
    (full: also the induced motion dV (n x w x dT) and the singular value gap)"""
    C = pt.G.T @ pt.V
    B, R, dv, f, jv = _reduced(P, pt.x, pt.V, pt.G, C, s, ex, None, None, h)
    U, S, Vt = np.linalg.svd(B, full_matrices=B.shape[0] < B.shape[1])
    m = len(pt.x)
    T = Vt[m - pt.dT :].T
    if not full:
        return T
    S = np.r_[S, np.zeros(m - len(S))]
    return T, dv(T, hom=True), (S[m - pt.dT - 1], S[m - pt.dT] if pt.dT else 0.0)


def step(P: PEP, pt: DPoint, s: int, y: np.ndarray, T: np.ndarray, dV: np.ndarray, ex: Optional[Extra] = None, **kw):
    """move by tangent coordinates y and correct"""
    n, w = len(pt.x), pt.V.shape[1]
    V0 = pt.V + dV @ y if w else pt.V
    return newton(P, pt, pt.x + T @ y, s, ex, V0=V0, **kw)


def capped(g: Callable, Jg: Callable, cap: float = 4.0, weight: float = 0.05):
    """append the hinge penalty weight * max(|x_i| - cap, 0) to a goal function"""
    def g2(x):
        return np.r_[g(x), weight * np.maximum(np.abs(x) - cap, 0.0)]

    def J2(x):
        return np.vstack([Jg(x), np.diag(np.where(np.abs(x) > cap, weight * np.sign(x), 0.0))])

    return g2, J2


def manifold_lm(P: PEP, pt: DPoint, s: int, g: Callable, Jg: Callable, ex: Optional[Extra] = None, maxit: int = 60,
                radius: float = 0.2, tol: float = 1e-12, xmax: float = 30.0, verbose: bool = False, record: Optional[list] = None):
    """Riemannian Levenberg-Marquardt: minimise |g(x)|^2 over the solution set (goal functions: raise p, prune a stage...)."""
    r = g(pt.x)
    c = float(r @ r)
    for it in range(maxit):
        if np.abs(r).max() < tol:
            break
        try:
            pt = regauge(P, pt, s, ex)
            T, dV, gap = tangent(P, pt, s, ex, full=True)
        except np.linalg.LinAlgError:
            break
        A = Jg(pt.x) @ T
        U, S, Vt = np.linalg.svd(A, full_matrices=False)
        ur = U.T @ r
        done = False
        for tr in range(8):
            # damping chosen so that |y| <= radius
            mu = 0.0
            y = -(Vt.T @ (ur * S / np.maximum(S * S, 1e-14 * max(S[0] ** 2, 1e-300))))
            if np.linalg.norm(y) > radius:
                lo, hi = 1e-16, 1e4
                for _ in range(60):
                    mu = (lo * hi) ** 0.5
                    y = -(Vt.T @ (ur * S / (S * S + mu)))
                    if np.linalg.norm(y) > radius:
                        lo = mu
                    else:
                        hi = mu
            q, ok, itn = step(P, pt, s, y, T, dV, ex)
            if ok and np.abs(q.x).max() < xmax and np.linalg.norm(q.x - pt.x) < 3 * radius + 1e-9:
                r1 = g(q.x)
                c1 = float(r1 @ r1)
                if c1 < c * (1 - 1e-9):
                    done = True
                    break
            radius *= 0.35
            if radius < 1e-7:
                break
        if not done:
            break
        gain = c1 / c
        pt, r, c = q, r1, c1
        radius = min(radius * 1.7, 0.6)
        if record is not None:
            record.append((it, float(np.sqrt(c)), float(np.abs(pt.x).max())))
        if verbose:
            print(f"      lm it={it} |g|={np.sqrt(c):.3e} radius={radius:.2e} max={np.abs(pt.x).max():.2f}", flush=True)
        if gain > 1 - 1e-5:
            break
    return pt, float(np.sqrt(c))


def regauge(P: PEP, pt: DPoint, s: int, ex: Optional[Extra] = None) -> DPoint:
    """refresh gauge basis: G <- the current ker J (span of tangent space and V), V orthonormal and transverse to T"""
    if pt.V.shape[1] == 0:
        return pt
    T = tangent(P, pt, s, ex)
    V = pt.V - T @ (T.T @ pt.V)
    V, _ = np.linalg.qr(V)
    G, _ = np.linalg.qr(np.hstack([T, V]))
    return DPoint(pt.x, V, G, pt.dT, pt.res)


def deflated_endgame(P: PEP, y: np.ndarray, s: int, ex: Optional[Extra] = None, combos: Optional[Sequence[Tuple[int, int]]] = None,
                     maxit: int = 25, xmax: float = 60.0, accept: float = 1e-26, verbose: bool = False):
    """Last step of a pruning path: y is an approximate (|F| ~ 1e-7 .. 1e-13) tableau close to a *multiple* root.
    Guess (dim ker J, number of singular directions) from the gaps of the singular values, solve the deflated system and
    verify in __float128.  Returns (hi, lo, |F|, ker, w) of the first verified solution, or None."""
    n = nvars(s)
    F, J = P.eval(y, s, ex)
    if not np.isfinite(J).all():
        return None
    S = np.linalg.svd(J, compute_uv=False)
    S = np.r_[S, np.zeros(max(0, n - len(S)))]
    if combos is None:
        z = np.maximum(S, 1e-16 * S[0])
        g = [(z[r - 1] / z[r], n - r) for r in range(max(1, n - 24), n) if z[r] < 3e-6 * S[0]]
        ks = [k for _, k in sorted(g, reverse=True)[:4]]
        combos = [(k, w) for k in ks for w in (2, 1, 3, 0) if w < k]
    last = None
    for k, w in combos:
        if last is None or last[0] != k:
            N, r, qs, W, T = cone(P, y, s, ex, gap=n - k)
            last = (k, N, np.hstack([T, W]))
        _, N, B = last
        x, V = y.copy(), B[:, k - w :].copy()
        C = N.T @ V
        ok = False
        for it in range(maxit):
            M, R, dv, f, jv = _reduced(P, x, V, N, C, s, ex, None, None, 1e-5)
            sc = max(1.0, float(np.abs(x).max()) / 3.0) ** 1.5
            if not np.isfinite(f) or f > 1e-2 or np.abs(x).max() > xmax:
                break
            if f < 5e-15 * sc and jv < 5e-11 * sc:
                ok = True
                break
            dx = _solve(M, R, damp=1e-9)
            st = float(np.abs(dx).max())
            if not np.isfinite(st):
                break
            if st > 0.2:
                dx *= 0.2 / st
            x = x + dx
            if w:
                V = V + dv(dx)
        if verbose:
            print(f"      endgame ker {k} w {w}: f {f:.1e} jv {jv:.1e} after {it} its, moved {np.linalg.norm(x-y):.1e}", flush=True)
        if ok or (np.isfinite(f) and f < 1e-13):
            hi, lo, h = P.polish_quad(x, s, ex=ex, maxit=120, tol=1e-31)
            m = float(np.nanmin(h)) if len(h) else np.inf
            if m < accept and np.isfinite(hi).all() and np.abs(hi).max() < xmax:
                return hi, lo, m, k, w
    return None

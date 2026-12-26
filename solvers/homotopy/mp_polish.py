"""Fast arbitrary-precision polishing.

chord_polish : x <- x - J^+ F(x) with F in mpmath and one fixed double-precision pseudo-inverse.
               Regular points gain ~8-12 digits per step, so 1e-32 -> 1e-60 costs a few residual
               evaluations instead of several mpmath SVDs.
deflated     : the same on Leykin-Verschelde-Zhao's system {F(x) = 0, J(x) v = 0, <n, v> = 1}, which is
               regular at simple double roots of F (where the plain iteration is only linear).
The result is always handed to arena.polisher.polish_candidate_mp / the referee for the verdict."""

from __future__ import annotations

from typing import List, Optional, Tuple

import mpmath as mp
import numpy as np

from engine import PEP, Extra, ia, ib, nvars, unpack
from pep_tables import EquationTables


def residual_mp(P: PEP, x: List[mp.mpf], s: int, ex: Optional[Extra] = None) -> List[mp.mpf]:
    """engine residual (same rows, same scaling) in the current mpmath precision"""
    t: EquationTables = P.tab
    rows, k = [], 0
    for i in range(s):
        rows.append(x[k : k + i])
        k += i
    b = x[k : k + s]
    zero, one = mp.mpf(0), mp.mpf(1)
    phi, aphi = [None] * t.nt, [None] * t.nt
    u = [None] * t.nt
    need = set(int(c) for c in t.child[1:])
    for n in range(t.nt):
        phi[n] = [one] * s if n == 0 else [a * c for a, c in zip(phi[t.rest[n]], aphi[t.child[n]])]
        if n in need:
            aphi[n] = [mp.fdot(rows[i], phi[n][:i]) if i else zero for i in range(s)]
        u[n] = mp.fdot(b, phi[n])
    F = []
    for e, (lab, r, const, terms) in enumerate(t.exact_eqs):
        j0 = t.eq_off[e]
        v = mp.mpf(const.numerator) / const.denominator
        for c, m in terms:
            pr = mp.mpf(c.numerator) / c.denominator
            for z in m:
                pr *= u[z]
            v += pr
        F.append(v * float(P.scale[e]))
    c = aphi[0]
    if ex is not None:
        if ex.wD1 != 0:
            for j in range(s):
                d = b[j] * (c[j] - 1) + sum((b[i] * rows[i][j] for i in range(j + 1, s)), zero)
                if ex.kap:
                    d = 2 * (1 - c[1]) * d - c[1] * b[j] * (1 - 2 * c[j])
                F.append(ex.wD1 * d)
        if ex.wC is not None:
            for kk in (2, 3, 4):
                for i in range(s):
                    w = float(ex.wC[kk - 2, i])
                    if w == 0:
                        continue
                    v = mp.fdot(rows[i], [z ** (kk - 1) for z in c[:i]]) if i else zero
                    if kk == 2 and ex.kap:
                        v = (1 - c[1]) * (2 * v - c[i] ** 2) + c[1] * c[i] * (1 - c[i])
                    else:
                        v = v - c[i] ** kk / kk
                    F.append(w * v)
        for l in range(ex.nlin):
            v = -mp.mpf(float(ex.rhs_for(1)[0, l]))
            for z in np.nonzero(ex.K[l])[0]:
                v += float(ex.K[l, z]) * x[z]
            F.append(v)
    return F


def _pinv(J: np.ndarray, rtol: float) -> Tuple[np.ndarray, int, np.ndarray]:
    U, S, Vt = np.linalg.svd(J, full_matrices=False)
    r = int((S > rtol * S[0]).sum())
    return (Vt[:r].T / S[:r]) @ U[:, :r].T, r, S


def _scaled(F: List[mp.mpf]) -> Tuple[np.ndarray, mp.mpf]:
    m = max(abs(v) for v in F)
    if m == 0:
        return np.zeros(len(F)), mp.mpf(0)
    return np.array([float(v / m) for v in F]), m


def chord_polish(hi, lo, s, p, q, ex: Optional[Extra] = None, dps: int = 100, tol: float = 1e-62, maxit: int = 25,
                 rtol: float = 1e-10, verbose: bool = False):
    P = PEP(p, q)
    pin, r, S = _pinv(P.eval(np.asarray(hi), s, ex)[1], rtol)
    hist = []
    with mp.workdps(dps):
        x = [mp.mpf(float(a)) + mp.mpf(float(b)) for a, b in zip(hi, lo)]
        best, xb = None, x
        for it in range(maxit):
            f, m = _scaled(residual_mp(P, x, s, ex))
            hist.append(float(m))
            if best is None or m < best:
                best, xb = m, x
            if m < tol or (len(hist) > 6 and hist[-1] > 0.5 * hist[-4]):
                break
            d = pin @ f
            x = [a - m * mp.mpf(float(z)) for a, z in zip(x, d)]
        if verbose:
            print(f"    chord polish rank {r}: " + " ".join(f"{h:.0e}" for h in hist), flush=True)
    return xb, hist


def deflated_polish(hi, lo, v0, s, p, q, ex: Optional[Extra] = None, dps: int = 110, tol: float = 1e-62, maxit: int = 60,
                    rtol: float = 1e-9, verbose: bool = False):
    """v0: approximate null vector of J transverse to the solution set (the direction in which the root is double)."""
    P = PEP(p, q)
    n = nvars(s)
    v0 = np.asarray(v0, dtype=float) / np.linalg.norm(v0)

    def big_jac(xf, vf):
        J = P.eval(xf, s, ex)[1]
        M = J.shape[0]
        H = np.zeros((M, n))          # d/dx (J(x) v) by central differences
        h = 1e-6
        for k in range(n):
            e = np.zeros(n)
            e[k] = h
            H[:, k] = (P.eval(xf + e, s, ex)[1] @ vf - P.eval(xf - e, s, ex)[1] @ vf) / (2 * h)
        return np.block([[J, np.zeros((M, n))], [H, J], [np.zeros((1, n)), v0[None]]])

    B = big_jac(np.asarray(hi), v0)
    pin, r, S = _pinv(B, rtol)
    hist = []
    with mp.workdps(dps):
        x = [mp.mpf(float(a)) + mp.mpf(float(b)) for a, b in zip(hi, lo)]
        v = [mp.mpf(float(a)) for a in v0]
        eps = mp.mpf(10) ** (-(dps // 3))
        best, xb = None, x
        for it in range(maxit):
            F0 = residual_mp(P, x, s, ex)
            Fp = residual_mp(P, [a + eps * b for a, b in zip(x, v)], s, ex)
            Fm = residual_mp(P, [a - eps * b for a, b in zip(x, v)], s, ex)
            Jv = [(a - b) / (2 * eps) for a, b in zip(Fp, Fm)]
            nrm = mp.fdot(v, [mp.mpf(float(z)) for z in v0]) - 1
            m0 = max(abs(z) for z in F0)
            hist.append((float(m0), float(max(abs(z) for z in Jv))))
            if best is None or m0 < best:
                best, xb = m0, x
            if m0 < tol:
                break
            if len(hist) > 12 and hist[-1][0] > 0.5 * hist[-8][0]:
                break
            f, m = _scaled(F0 + Jv + [nrm])
            d = pin @ f
            x = [a - m * mp.mpf(float(z)) for a, z in zip(x, d[:n])]
            v = [a - m * mp.mpf(float(z)) for a, z in zip(v, d[n:])]
        if verbose:
            print(f"    deflated polish rank {r}/{B.shape[1]} (sv {S[max(0,r-2)]:.0e} {S[r-1]:.0e} | {S[r] if r < len(S) else 0:.0e}): "
                  + " ".join(f"{a:.0e}/{b:.0e}" for a, b in hist[:12]) + f" ... final {hist[-1][0]:.0e}", flush=True)
    return xb, hist


def to_strings(x: List[mp.mpf], s: int, digits: int = 70):
    A = [["0"] * s for _ in range(s)]
    k = 0
    with mp.workdps(digits + 15):
        for i in range(1, s):
            for j in range(i):
                A[i][j] = mp.nstr(x[k], digits)
                k += 1
        b = [mp.nstr(x[k + i], digits) for i in range(s)]
    return A, b


def multi_polish(hi, lo, s, p, q, ex: Optional[Extra] = None, combo: Optional[Tuple[int, int]] = None, dps: int = 110,
                 tol: float = 1e-64, maxit: int = 40, verbose: bool = False):
    """Arbitrary-precision polish at a regular point (w = 0) or at a multiple root with w singular directions.
    Chord iteration for {F(x) = 0, J(x) v_i = 0, G^T v_i = const} with one double-precision pseudo-inverse.
    Returns (x as mpf list, history of max|F|)."""
    from deflate import cone, gap_rank

    P = PEP(p, q)
    n = nvars(s)
    xf = np.asarray(hi, dtype=float)
    if combo is None:
        N, r, qs, W, T = cone(P, xf, s, ex)
    else:
        N, r, qs, W, T = cone(P, xf, s, ex, gap=n - combo[0])
        B = np.hstack([T, W])
        W = B[:, combo[0] - combo[1]:]
    w, k = W.shape[1], N.shape[1]
    J = P.eval(xf, s, ex)[1]
    M = J.shape[0]
    big = np.zeros((M * (1 + w) + k * w, n * (1 + w)))
    big[:M, :n] = J
    h = 1e-5
    for i in range(w):
        v = W[:, i]
        H = (P.eval(xf + h * v, s, ex)[1] - P.eval(xf - h * v, s, ex)[1]) / (2 * h)
        big[M * (i + 1): M * (i + 2), :n] = H
        big[M * (i + 1): M * (i + 2), n * (i + 1): n * (i + 2)] = J
        big[M * (1 + w) + k * i: M * (1 + w) + k * (i + 1), n * (i + 1): n * (i + 2)] = N.T
    U, S, Vt = np.linalg.svd(big, full_matrices=False)
    rk = gap_rank(S, big.shape[1], floor=1e-9)
    pin = (Vt[:rk].T / S[:rk]) @ U[:, :rk].T
    hist = []
    with mp.workdps(dps):
        x = [mp.mpf(float(a)) + mp.mpf(float(b)) for a, b in zip(hi, lo)]
        V = [[mp.mpf(float(a)) for a in W[:, i]] for i in range(w)]
        C = [[mp.fdot([mp.mpf(float(z)) for z in N[:, a]], V[i]) for a in range(k)] for i in range(w)]
        Nm = [[mp.mpf(float(z)) for z in N[:, a]] for a in range(k)]
        eps = mp.mpf(10) ** (-(dps // 3))
        best, xb = None, x
        for it in range(maxit):
            F0 = residual_mp(P, x, s, ex)
            m0 = max(abs(z) for z in F0)
            hist.append(float(m0))
            if best is None or m0 < best:
                best, xb = m0, x
            if m0 < tol and it >= min(2, w + 1):
                break
            if len(hist) > 8 and hist[-1] > 0.3 * hist[-6]:
                break
            rhs = list(F0)
            for i in range(w):
                Fp = residual_mp(P, [a + eps * b for a, b in zip(x, V[i])], s, ex)
                Fm = residual_mp(P, [a - eps * b for a, b in zip(x, V[i])], s, ex)
                rhs += [(a - b) / (2 * eps) for a, b in zip(Fp, Fm)]
            for i in range(w):
                rhs += [mp.fdot(Nm[a], V[i]) - C[i][a] for a in range(k)]
            f, m = _scaled(rhs)
            d = pin @ f
            x = [a - m * mp.mpf(float(z)) for a, z in zip(x, d[:n])]
            V = [[a - m * mp.mpf(float(z)) for a, z in zip(V[i], d[n * (i + 1): n * (i + 2)])] for i in range(w)]
        if verbose:
            print(f"    mp polish: ker {k}, w {w}, rank {rk}/{big.shape[1]}: " + " ".join(f"{a:.0e}" for a in hist), flush=True)
    return xb, hist

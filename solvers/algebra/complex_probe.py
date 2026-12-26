"""
Holomorphic Levenberg-Marquardt for the PEP(s,p,q) system.

Purpose: decide whether a small positive local minimum of the real least-squares problem is the shadow
of a complex-conjugate pair of exact roots (|r|_min ~ Im^2) or of a high-multiplicity real root.

    python complex_probe.py near.jsonl [--imag 0.02] [--tries 24] [--struct def2+dd1] [--kpi 0]
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from solvers.algebra.bank import TAB  # noqa: E402


class System:
    """vectorised residual (batch of points) in complex128."""

    def __init__(self, s, p, q, struct="none", kpi=0, wexp=0.5):
        self.s, self.p, self.q = s, p, q
        self.tok, self.kpi = set(struct.split("+")), kpi
        self.nA = s * (s - 1) // 2
        self.n = self.nA + s + (s if kpi else 0)
        self.il = np.tril_indices(s, -1)
        self.N = sum(1 for o in TAB.order if o <= q)
        from math import factorial

        self.w = []
        for t in range(self.N):
            if TAB.order[t] <= p:
                self.w.append(factorial(TAB.order[t]) ** wexp)
        self.E = [(r, mons) for r, mons, _ in TAB.eq if p < r <= q]
        self.w += [factorial(r) ** wexp for r, _ in self.E]
        self.nplain = len(self.w)
        self.w = np.array(self.w)

    def __call__(self, Z, weighted=True):
        Z = np.atleast_2d(Z)
        B, s = Z.shape[0], self.s
        A = np.zeros((B, s, s), dtype=Z.dtype)
        A[:, self.il[0], self.il[1]] = Z[:, : self.nA]
        b = Z[:, self.nA : self.nA + s]
        y = Z[:, self.nA + s :]
        Aphi, u, out, pic = [], [], [], []
        for t in range(self.N):
            v = np.ones((B, s), dtype=Z.dtype)
            pi = np.ones(B, dtype=Z.dtype)
            for c, m in TAB.ch[t]:
                for _ in range(m):
                    v = v * Aphi[c]
                    pi = pi * u[c]
            Aphi.append(np.einsum("bij,bj->bi", A, v))
            u.append((b * v).sum(1))
            if TAB.order[t] <= self.p:
                out.append(u[t] - 1.0 / TAB.gamma[t])
            if self.kpi and TAB.order[t] <= self.kpi:
                pic.append((y * v).sum(1) - pi)
        for r, mons in self.E:
            val = np.zeros(B, dtype=Z.dtype)
            for cf, f in mons:
                pr = np.full(B, float(cf), dtype=Z.dtype)
                for t in f:
                    pr = pr * u[t]
                val = val + pr
            out.append(val)
        out = np.stack(out, 1)
        if weighted:
            out = out * self.w
        ex = []
        c = A.sum(2)
        Ac = np.einsum("bij,bj->bi", A, c)
        Atb = np.einsum("bij,bi->bj", A, b)
        if "c2" in self.tok:
            ex.append((Ac - c**2 / 2)[:, 2:])
        if "def2" in self.tok:
            ex.append((2 * (1 - c[:, 1:2]) * Ac - c * (c - c[:, 1:2]))[:, 2:])
        if "d1" in self.tok:
            ex.append(Atb - b * (1 - c))
        if "dd1" in self.tok:
            ex.append((1 - c[:, 1:2]) * Atb + b * (c - 1 + c[:, 1:2] / 2))
        if "b2" in self.tok:
            ex.append(b[:, 1:2])
        if pic:
            ex.append(np.stack(pic, 1))
        return np.concatenate([out] + ex, 1) if ex else out

    def jac(self, z, h=2e-6):
        n = self.n
        P = np.concatenate([z + h * np.eye(n), z - h * np.eye(n)])
        F = self(P)
        return ((F[:n] - F[n:]) / (2 * h)).T


def lm(S, z, maxit=400, mu=1e-3, tol=1e-15, verbose=False):
    F = S(z)[0]
    f = np.linalg.norm(F)
    hist = [f]
    for it in range(maxit):
        J = S.jac(z)
        U, sv, Vh = np.linalg.svd(J, full_matrices=False)
        g = U.conj().T @ F
        ok = False
        for _ in range(12):
            d = -Vh.conj().T @ (sv * g / (sv**2 + mu * f))
            zn = z + d
            Fn = S(zn)[0]
            fn = np.linalg.norm(Fn)
            if np.isfinite(fn) and fn < f:
                ok = True
                break
            mu *= 4
        if not ok:
            break
        mu = max(mu * 0.2, 1e-14)
        z, F, f = zn, Fn, fn
        hist.append(f)
        if f < tol:
            break
        if len(hist) > 60 and hist[-1] > 0.9 * hist[-50]:
            break
    return z, f, hist, sv


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("jsonl")
    ap.add_argument("--imag", type=float, default=0.02)
    ap.add_argument("--tries", type=int, default=16)
    ap.add_argument("--struct", default="none")
    ap.add_argument("--kpi", type=int, default=0)
    ap.add_argument("--limit", type=int, default=4)
    ap.add_argument("--maxit", type=int, default=400)
    ap.add_argument("--p", type=int, default=0)
    ap.add_argument("--q", type=int, default=0)
    a = ap.parse_args()
    np.set_printoptions(precision=4, suppress=True, linewidth=170)
    rng = np.random.default_rng(0)
    L = [json.loads(l) for l in open(a.jsonl) if l.strip()]
    L.sort(key=lambda d: d["res"])
    for d in L[: a.limit]:
        s = d["s"]
        S = System(s, a.p or d["p"], a.q or d["q"], a.struct, a.kpi)
        x = np.array([float(v) for v in d["x"]][: S.nA + s])
        if a.kpi:
            z = np.concatenate([x, np.zeros(s)])
            F0 = S(z)[0].real
            M = np.stack([(S(z + np.eye(S.n)[S.nA + s + k])[0].real - F0) for k in range(s)], 1)
            y = np.linalg.lstsq(M, -F0, rcond=1e-10)[0]
            x = np.concatenate([x, y])
        zr, fr, hr, sv = lm(S, x.astype(complex), a.maxit)
        print(f"real start: |r| {hr[0]:.2e} -> {fr:.3e} ({len(hr)} it), sv min {sv[-4:]}")
        for k in range(a.tries):
            z0 = x + 1j * a.imag * rng.normal(size=S.n) * np.maximum(np.abs(x), 0.05) + 0.3 * a.imag * rng.normal(size=S.n) * np.abs(x)
            z, f, h, sv = lm(S, z0, a.maxit)
            c = np.zeros((s, s), complex)
            c[S.il] = z[: S.nA]
            c = c.sum(1)
            print(f"  try {k:2d}: |r| {h[0]:.1e} -> {f:.2e} ({len(h)} it) maxIm={np.abs(z.imag).max():.2e} max|z|={np.abs(z[:S.nA+s]).max():.2f} sv {sv[-3:]} c={c}")


if __name__ == "__main__":
    main()

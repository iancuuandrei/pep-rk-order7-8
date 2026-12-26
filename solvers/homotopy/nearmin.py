"""Is a candidate that stalls at |F| ~ 1e-8 ... 1e-12 an unpolished root or a nonzero minimum of |F|^2 ?

The least-squares problem is converged with Levenberg-Marquardt and then with Newton steps on the exact Hessian
    H = J^T J + C,   C = sum_i F_i Hess(F_i)      (C by central differences of J)
in the basis of right singular vectors of J, where H is graded: the stiff block is eliminated and the Schur complement S of the
soft block is accurate to about |F| |J| 1e-12 although H itself has a condition number of 1e18.
Reported: |F|, the stationarity |J^T F| / (|J| |F|) and the lowest eigenvalues of S with that noise level.
    strict minimum    gradient zero, S > noise: no exact solution in that basin, polishing cannot help
    flat minimum      gradient zero, S >= 0 within noise
    drifting          |F| still falls, only by moving: compare |F| and max|A,b| along the way (--path)

usage: python nearmin.py --s 7 --p 3 --q 7 --json "results/raw/rust_pep/*.json" [--n 24] [--proc 8] [--newton 60] [--path]
       python nearmin.py --s 7 --p 2 --q 8 --npy pools/x.npy"""

from __future__ import annotations

import os
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
os.environ.setdefault("PEP_THREADS", "1")

import argparse
import glob
import json
from multiprocessing import Pool

import numpy as np

from engine import PEP, ROOT, nvars, pack


class Local:
    """second-order model of |F|^2/2 at x, split into stiff and soft directions"""

    def __init__(self, P: PEP, x: np.ndarray, s: int, h: float = 3e-5, cut: float = 1e-3):
        F, J = P.eval(x, s, None)[:2]
        n = len(x)
        C = np.empty((n, n))
        for k in range(n):
            e = np.zeros(n)
            e[k] = h
            C[:, k] = (P.eval(x + e, s, None)[1] - P.eval(x - e, s, None)[1]).T @ F / (2 * h)
        U, sv, Vt = np.linalg.svd(J, full_matrices=True)
        sig = np.zeros(n)
        sig[: len(sv)] = sv
        uf = np.zeros(n)
        k = min(n, U.shape[1])
        uf[:k] = (U.T @ F)[:k]
        M = Vt @ (0.5 * (C + C.T)) @ Vt.T + np.diag(sig**2)
        r = int((sig > cut * sig[0]).sum())
        self.F, self.f, self.V, self.r, self.M, self.sig = F, float(np.linalg.norm(F)), Vt.T, r, M, sig
        self.g = sig * uf
        Kl = np.linalg.solve(M[:r, :r], M[:r, r:])
        S = M[r:, r:] - M[r:, :r] @ Kl
        self.w, self.W = np.linalg.eigh(0.5 * (S + S.T))
        self.Kl = Kl
        self.noise = 1e-12 * self.f * sig[0]
        self.grad = float(np.linalg.norm(self.g) / (self.f * sig[0])) if self.f > 0 else 0.0

    def newton(self):
        r = self.r
        gl, gs = self.g[:r], self.g[r:]
        rs = self.W.T @ (gs - self.Kl.T @ gl)
        ds = -self.W @ (rs / np.maximum(np.abs(self.w), self.noise + 1e-300))
        dl = -np.linalg.solve(self.M[:r, :r], gl) - self.Kl @ ds
        return self.V @ np.r_[dl, ds]


def settle(P: PEP, x: np.ndarray, s: int, newton: int = 60, rounds: int = 4, trust: float = 0.2):
    f, path = np.inf, []
    for _ in range(rounds):
        Y, mf, _, _, _ = P.solve(x, s, maxit=4000, tol=1e-16, stall_every=1500, stall_ratio=0.9, xmax=200.0, mu0=1e-9)
        x = Y[0]
        if mf[0] > 0.7 * f:
            break
        f = mf[0]
    L = Local(P, x, s)
    for _ in range(newton):
        path.append((L.f, float(np.abs(x).max()), L.grad))
        if L.f < 1e-14:
            break
        d = L.newton()
        nd = np.linalg.norm(d)
        t, ok = min(1.0, trust / nd) if nd > 0 else 0.0, False
        for _ in range(14):
            y = x + t * d
            if np.linalg.norm(P.eval(y, s, None, jac=False)) < L.f * (1 - 1e-9):
                x, ok = y, True
                break
            t *= 0.4
        if not ok:
            break
        L = Local(P, x, s)
        if nd < 1e-9:
            break
    return x, L, path


def job(a):
    name, x0, s, p, q, newton = a
    np.seterr(all="ignore")
    P = PEP(p, q)
    f0 = float(np.abs(P.eval(x0, s, None)[0]).max())
    x, L, path = settle(P, x0.copy(), s, newton)
    fm = float(np.abs(L.F).max())
    if fm < 1e-14:
        verdict = "root to rounding level"
    elif L.grad > 1e-6:
        verdict = "drifting"
    elif L.w[0] > 10 * L.noise:
        verdict = "strict minimum, |F| > 0"
    elif L.w[0] > -10 * L.noise:
        verdict = "flat minimum, |F| > 0"
    else:
        verdict = "saddle, |F| > 0"
    return dict(name=name, start=f0, F=fm, l2=L.f, grad=L.grad, eig=[float(v) for v in L.w[:3]], noise=float(L.noise), soft=len(L.w),
                max=float(np.abs(x).max()), max0=float(np.abs(x0).max()), verdict=verdict, path=path, x=x.tolist())


def main():
    ap = argparse.ArgumentParser()
    for nm, ty, df in (("s", int, 7), ("p", int, 3), ("q", int, 7), ("n", int, 24), ("proc", int, 8), ("maxc", float, 1e9), ("newton", int, 60)):
        ap.add_argument("--" + nm, type=ty, default=df)
    ap.add_argument("--json", default="")
    ap.add_argument("--npy", default="")
    ap.add_argument("--tag", default="")
    ap.add_argument("--path", action="store_true")
    o = ap.parse_args()
    n, S = nvars(o.s), []
    for pat in o.json.split(",") if o.json else []:
        for f in glob.glob(str(ROOT / pat)):
            try:
                r = json.load(open(f, encoding="utf-8"))
                if (int(r["s"]), int(r["p"]), int(r["q"])) != (o.s, o.p, o.q):
                    continue
                x = pack([[float(v) for v in w] for w in r["A"]], [float(v) for v in r["b"]])
                if np.abs(x).max() < o.maxc:
                    S.append((float(r["res_max"]), "/".join(f.replace("\\", "/").split("/")[-2:]), x))
            except (KeyError, ValueError, TypeError, json.JSONDecodeError):
                continue
    for f in o.npy.split(",") if o.npy else []:
        X = np.atleast_2d(np.load(f))[:, :n]
        S += [(float(np.abs(PEP(o.p, o.q).eval(x, o.s, None)[0]).max()), f"{f}#{i}", x) for i, x in enumerate(X)]
    S.sort(key=lambda v: v[0])
    with Pool(o.proc) as pool:
        R = pool.map(job, [(nm, x, o.s, o.p, o.q, o.newton) for _, nm, x in S[: o.n]], chunksize=1)
    R.sort(key=lambda r: r["F"])
    for r in R:
        print(f"  {r['name'][-60:]:60s} |F| {r['start']:.1e} -> {r['F']:.2e}  max {r['max0']:.2f} -> {r['max']:.2f}  grad {r['grad']:.0e}  soft {r['soft']}  eig {' '.join(f'{v:.1e}' for v in r['eig'])} (noise {r['noise']:.0e})  {r['verdict']}")
        if o.path:
            print("      path (|F|_2, max): " + "  ".join(f"{f:.2e},{m:.1f}" for f, m, _ in r["path"][:: max(1, len(r["path"]) // 8)]))
    v = [r["verdict"] for r in R]
    print(f"PEP({o.s},{o.p},{o.q}): {len(R)} candidates of {len(S)}: " + ", ".join(f"{v.count(k)} {k}" for k in sorted(set(v))))
    if o.tag:
        (ROOT / "solvers" / "homotopy" / "logs" / f"nearmin_{o.tag}.json").write_text(json.dumps(R), encoding="utf-8")


if __name__ == "__main__":
    main()

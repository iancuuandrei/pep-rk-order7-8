"""Mass production of q = 8 solutions by continuation in q:
   random starts -> PEP(s,p,7) with D(1)+C(2) -> PEP(s,p,8) (QR-LM) -> __float128 verification.
usage: python lift_farm.py s p minutes [batch] [seed0] [struct: d1c2|s3|free]"""

import sys
import time

import numpy as np

from continuation import POOLS, quad_check, structured, structured3
from engine import PEP, nvars


def main():
    s, p, minutes = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3])
    batch = int(sys.argv[4]) if len(sys.argv) > 4 else 6000
    seed = int(sys.argv[5]) if len(sys.argv) > 5 else 100
    kind = sys.argv[6] if len(sys.argv) > 6 else "d1c2"
    ex = {"d1c2": structured, "s3": structured3, "free": lambda s: None}[kind](s)
    P7, P8 = PEP(p, 7), PEP(p, 8)
    out = POOLS / f"farm_{s}_{p}_8_{kind}.npy"
    found = [np.load(out)] if out.exists() else []
    t0, tot, ncheck = time.time(), 0, 0
    while time.time() - t0 < 60 * minutes:
        X, info = P7.random(s, batch, seed=seed, sigA=0.5, sigB=0.3, ex=ex, maxit=400, tol=1e-10, stall_ratio=0.6, xmax=20.0,
                            cs1=0 if kind == "free" else 1)
        seed += 1
        if len(X) == 0:
            continue
        Y, mf, _, it, st = P8.solve(X, s, ex=ex, maxit=1200, tol=1e-13, stall_every=200, stall_ratio=0.8, xmax=40.0)
        o = np.argsort(mf)[: max(40, len(X) // 8)]
        Y, mf, _, it, st = P8.solve(Y[o], s, ex=ex, maxit=8000, tol=1e-13, stall_every=800, stall_ratio=0.8, xmax=40.0, mu0=1e-7)
        c = np.nonzero(mf < 2e-9)[0]
        c = c[np.argsort(mf[c])][:60]
        i_, hi, lo, m = quad_check(P8, Y[c], s, ex, maxit=40)
        tot += len(X)
        ncheck += len(c)
        if len(hi):
            found.append(np.hstack([hi, lo]))
            np.save(out, np.concatenate(found))
        n = sum(len(f) for f in found)
        print(f"({s},{p},8) {kind} seed {seed}: lifted {tot}, quad-checked {ncheck}, genuine {n} (+{len(hi)}), best |F| {mf.min():.0e}, "
              f"max coeff {np.round(np.sort(np.abs(np.concatenate(found)[:, : nvars(s)]).max(1))[:3], 2) if n else '-'} [{time.time()-t0:.0f}s]", flush=True)


if __name__ == "__main__":
    main()

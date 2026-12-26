"""
Tangent dimension IN (A,b) of the solution family through each banked method.

The regularised system  F(A,b,y)=0  (plain equations + structure tokens + y.phi(tau)=pi(tau)) may have free
y-directions (whenever dim V_kpi < s); those must not be counted.  We compute the null space of dF at the
solution (80-digit residuals, central differences) and take the rank of its (A,b) block.

    python true_dim.py [file.json ...]     -> logs/true_dim.txt
"""
import glob
import json
import sys
from pathlib import Path

import mpmath as mp
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from solvers.algebra.bank import TAB  # noqa: E402
from solvers.algebra.bank_reg import residual  # noqa: E402


def tokens(d, name):
    if "kernel3" in name or "tied" in name:
        return "c2+b2+d1+ai2+b3"
    if "kernel2" in name or "C2D1" in name and "deformed" not in name:
        return "c2+b2+d1"
    if "deformed" in name:
        return "def2+dd1"
    return "none"


def main():
    files = sys.argv[1:] or sorted(glob.glob(str(HERE.parents[1] / "results/raw/algebra/*.json")))
    out = open(HERE / "logs" / "true_dim.txt", "w")
    for f in files:
        d = json.load(open(f))
        s, p, q = d["s"], d["p"], d["q"]
        name = Path(f).name
        st = tokens(d, name)
        kpi = (q + 2) // 2
        with mp.workdps(60):
            nA = s * (s - 1) // 2
            z = [mp.mpf(str(d["A"][i][j])) for i in range(s) for j in range(i)] + [mp.mpf(str(v)) for v in d["b"]]
            tok = set(st.split("+"))
            npi = sum(1 for o in TAB.order if o <= kpi)
            z0 = z + [mp.mpf(0)] * s
            base, _ = residual(z0, s, p, q, tok, kpi)
            M = np.zeros((npi, s))
            for k in range(s):
                zz = list(z0)
                zz[nA + s + k] = mp.mpf(1)
                fk, _ = residual(zz, s, p, q, tok, kpi)
                M[:, k] = [float(a - b) for a, b in zip(fk[-npi:], base[-npi:])]
            y = np.linalg.lstsq(M, -np.array([float(v) for v in base[-npi:]]), rcond=1e-11)[0]
            # refine y in mp (normal chord steps)
            P = np.linalg.pinv(M, rcond=1e-11)
            ym = [mp.mpf(float(v)) for v in y]
            for _ in range(5):
                f0, _ = residual(z + ym, s, p, q, tok, kpi)
                r = f0[-npi:]
                sc = max(abs(v) for v in r)
                if sc < mp.mpf(10) ** (-48):
                    break
                dy = -P @ np.array([float(v / sc) for v in r])
                ym = [a + mp.mpf(float(b)) * sc for a, b in zip(ym, dy)]
            zf = z + ym
            f0, npl = residual(zf, s, p, q, tok, kpi)
            rmax, pmax = max(abs(v) for v in f0), max(abs(v) for v in f0[-npi:])
            h = mp.mpf(10) ** (-20)
            J = np.zeros((len(f0), len(zf)))
            for k in range(len(zf)):
                a, b = list(zf), list(zf)
                a[k] += h
                b[k] -= h
                fa, _ = residual(a, s, p, q, tok, kpi)
                fb, _ = residual(b, s, p, q, tok, kpi)
                J[:, k] = [float((u - v) / (2 * h)) for u, v in zip(fa, fb)]
        J /= np.maximum(np.linalg.norm(J, axis=1), 1e-30)[:, None]
        U, sv, Vt = np.linalg.svd(J, full_matrices=True)
        rank = int((sv > 1e-11 * sv[0]).sum())
        gap = sv[rank - 1] / (sv[rank] if rank < len(sv) and sv[rank] > 0 else 1e-300)
        N = Vt[rank:].T
        if N.shape[1]:
            t = np.linalg.svd(N[: nA + s], compute_uv=False)
            dim = int((t > 1e-7).sum())
        else:
            dim = 0
        c2_free = "incl. c2" if "kernel" in name or "tied" in name or st.startswith("c2") else ""
        line = f"{name:62s} class {st:18s} kpi={kpi} |F|={mp.nstr(rmax, 2):8s} |pi|={mp.nstr(pmax, 2):8s} rank {rank}/{len(zf)} gap {gap:.0e} free-y {N.shape[1] - dim}  dim(A,b) = {dim} {c2_free}"
        print(line, flush=True)
        out.write(line + "\n")
        out.flush()


if __name__ == "__main__":
    main()

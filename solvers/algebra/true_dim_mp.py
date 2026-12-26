"""
Certified tangent dimension in (A,b):  dim = n_Ab - rank(J) + rank(J_y),  ranks from pivoted QR in 75-digit
arithmetic, so that genuinely small singular values (sloppy directions, 1e-9 and below) are not mistaken for zero.
J is the Jacobian of the regularised system (plain equations + structure tokens + y.phi(tau)=pi(tau), |tau|<=kpi),
y is refined in high precision first.  Also prints d_k = dim span{phi(tau): |tau|<=k}.

    python true_dim_mp.py [--struct tokens] file.json ...
    python true_dim_mp.py --jsonl hits.jsonl --struct tokens [--n 5] [--maxc 30]     (polishes double data first)
"""
import argparse
import json
import sys
from pathlib import Path

import mpmath as mp
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from solvers.algebra.bank import TAB  # noqa: E402
from solvers.algebra.bank_reg import polish_chord, residual  # noqa: E402
from solvers.algebra.true_dim import tokens  # noqa: E402


def pivots(cols, stop=mp.mpf(10) ** (-36)):
    """pivoted modified Gram-Schmidt on a list of mp columns; returns the pivot norms."""
    cols = [list(c) for c in cols]
    out = []
    while cols:
        nr = [mp.fsum(v * v for v in c) for c in cols]
        k = max(range(len(cols)), key=lambda i: nr[i])
        p = mp.sqrt(nr[k])
        out.append(p)
        if p < stop:
            break
        q = [v / p for v in cols.pop(k)]
        for c in cols:
            for _ in range(2):
                a = mp.fdot(q, c)
                for i, v in enumerate(q):
                    c[i] -= a * v
    return out


def rank_of(piv, tol=mp.mpf(10) ** (-25)):
    return sum(1 for p in piv if p > tol)


def dk(z, s, kmax=6):
    nA = s * (s - 1) // 2
    A = [[z[i * (i - 1) // 2 + j] if j < i else mp.mpf(0) for j in range(s)] for i in range(s)]
    one = mp.mpf(1)
    phi, Aphi = [], []
    for t in range(sum(1 for o in TAB.order if o <= kmax)):
        v = [one] * s
        for c, m in TAB.ch[t]:
            for _ in range(m):
                v = [x * w for x, w in zip(v, Aphi[c])]
        phi.append(v)
        Aphi.append([mp.fdot(A[i][:i], v[:i]) if i else mp.mpf(0) for i in range(s)])
    return [rank_of(pivots([v for v, o in zip(phi, TAB.order) if o <= k]), mp.mpf(10) ** (-22)) for k in range(1, kmax + 1)]


def report(name, z, s, p, q, st):
    kpi = (q + 2) // 2
    nA = s * (s - 1) // 2
    nAb = nA + s
    tok = set(st.split("+"))
    npi = sum(1 for o in TAB.order if o <= kpi)
    z0 = z + [mp.mpf(0)] * s
    base, _ = residual(z0, s, p, q, tok, kpi)
    M = np.zeros((npi, s))
    for k in range(s):
        zz = list(z0)
        zz[nAb + k] = mp.mpf(1)
        fk, _ = residual(zz, s, p, q, tok, kpi)
        M[:, k] = [float(a - b) for a, b in zip(fk[-npi:], base[-npi:])]
    P = np.linalg.pinv(M, rcond=1e-11)
    ym = [mp.mpf(0)] * s
    for _ in range(12):
        f0, _ = residual(z + ym, s, p, q, tok, kpi)
        r = f0[-npi:]
        sc = max(abs(v) for v in r)
        if sc < mp.mpf(10) ** (-52):
            break
        dy = -P @ np.array([float(v / sc) for v in r])
        ym = [a + mp.mpf(float(b)) * sc for a, b in zip(ym, dy)]
    zf = z + ym
    f0, _ = residual(zf, s, p, q, tok, kpi)
    rmax = max(abs(v) for v in f0)
    h = mp.mpf(10) ** (-22)
    cols = []
    for k in range(len(zf)):
        a, b = list(zf), list(zf)
        a[k] += h
        b[k] -= h
        fa, _ = residual(a, s, p, q, tok, kpi)
        fb, _ = residual(b, s, p, q, tok, kpi)
        cols.append([(u - v) / (2 * h) for u, v in zip(fa, fb)])
    m = len(f0)
    rn = [mp.sqrt(mp.fsum(cols[k][i] ** 2 for k in range(len(cols)))) + mp.mpf(10) ** (-60) for i in range(m)]
    cols = [[c[i] / rn[i] for i in range(m)] for c in cols]
    pv, py = pivots(cols), pivots(cols[nAb:])
    rk, ry = rank_of(pv), rank_of(py)
    tail = " ".join(mp.nstr(v, 2) for v in pv[max(0, rk - 3): rk + 1])
    print(f"{name:60s} {st:18s} |F|={mp.nstr(rmax, 2):8s} rank {rk}/{len(zf)} (y {ry}/{s})  dim(A,b)={nAb - rk + ry}  d_k={dk(z, s)}  pivots at the gap: {tail}", flush=True)
    return nAb - rk + ry


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("files", nargs="*")
    ap.add_argument("--struct", default=None)
    ap.add_argument("--jsonl", default=None)
    ap.add_argument("--n", type=int, default=5)
    ap.add_argument("--maxc", type=float, default=30.0)
    ap.add_argument("--p", type=int, default=0)
    a = ap.parse_args()
    if a.jsonl:
        k = 0
        for l in open(a.jsonl):
            z = json.loads(l)
            if z["max"] > a.maxc:
                continue
            s, p, q = z["s"], a.p or z["p"], z["q"]
            x, rm, _, hist, _ = polish_chord(z["x"], s, p, q, a.struct, (q + 2) // 2)
            if rm > 1e-40:
                print("   polish failed", rm, hist)
                continue
            with mp.workdps(75):
                c = [mp.fsum(x[i * (i - 1) // 2: i * (i - 1) // 2 + i]) for i in range(s)]
                report(f"line {k}: max={z['max']:.2f} c=" + ",".join(mp.nstr(v, 3) for v in c), [mp.mpf(v) for v in x], s, p, q, a.struct)
            k += 1
            if k >= a.n:
                break
    for f in a.files:
        d = json.load(open(f))
        s = d["s"]
        with mp.workdps(75):
            z = [mp.mpf(str(d["A"][i][j])) for i in range(s) for j in range(i)] + [mp.mpf(str(v)) for v in d["b"]]
            report(Path(f).name, z, s, d["p"], d["q"], a.struct or tokens(d, Path(f).name))


if __name__ == "__main__":
    main()

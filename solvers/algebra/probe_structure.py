"""
Reverse-engineer structure in numerically found solutions (jsonl from hunt.exe).
Prints, per solution: c, b, C(2)/D(1) defects, filtration dimensions dim V_k, dim G_k,
dim(B V_k + G_k), and the linear relations of low-order stage vectors.
"""
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from solvers.algebra.bank import TAB, aidx  # noqa: E402

np.set_printoptions(linewidth=220, precision=6, suppress=True)


def load(z):
    s = z["s"]
    A = np.zeros((s, s))
    x = z["x"]
    for i in range(s):
        for j in range(i):
            A[i, j] = x[aidx(i, j)]
    nA = s * (s - 1) // 2
    return A, np.array(x[nA : nA + s])


def filt(A, b, kmax):
    s = len(b)
    N = sum(1 for o in TAB.order if o <= kmax)
    phi, Aphi, u, G = [], [], [], []
    for t in range(N):
        v = np.ones(s)
        for c, m in TAB.ch[t]:
            v = v * Aphi[c] ** m
        phi.append(v)
        Aphi.append(A @ v)
        u.append(b @ v)
        g = b * np.prod([u[c] ** m for c, m in TAB.ch[t]])
        for k, (c, m) in enumerate(TAB.ch[t]):
            w = G[c] * m * Aphi[c] ** (m - 1)
            for l, (c2, m2) in enumerate(TAB.ch[t]):
                if l != k:
                    w = w * Aphi[c2] ** m2
            g = g - w @ A
        G.append(g)
    return phi, Aphi, u, G


def rk(M, tol=1e-7):
    M = np.array(M)
    M = M / np.maximum(np.linalg.norm(M, axis=1, keepdims=True), 1e-300)
    sv = np.linalg.svd(M, compute_uv=False)
    return int((sv > tol).sum())


def report(z, kmax=5):
    A, b = load(z)
    s = len(b)
    c = A.sum(1)
    phi, Aphi, u, G = filt(A, b, kmax)
    print("-" * 120)
    print(f"s={s} p={z['p']} q={z['q']} struct={z['struct']} max={z['max']:.3f}")
    print(" c     ", c)
    print(" b     ", b)
    print(" Ac-c2/2", A @ c - c * c / 2)
    print(" A'b-b(1-c)", b @ A - b * (1 - c))
    print(" (A'b-b(1-c))/b", (b @ A - b * (1 - c)) / b)
    dV = [rk([phi[t] for t in range(len(phi)) if TAB.order[t] <= k]) for k in range(1, kmax + 1)]
    dG = [rk([G[t] for t in range(len(G)) if TAB.order[t] <= k]) for k in range(1, kmax + 1)]
    dB = [rk([G[t] for t in range(len(G)) if TAB.order[t] <= k] + [b * phi[t] for t in range(len(G)) if TAB.order[t] <= k]) for k in range(1, kmax + 1)]
    dn = [sum(1 for o in TAB.order if o <= k) for k in range(1, kmax + 1)]
    print(f" #trees {dn}  dim V_k {dV}  dim G_k {dG}  dim(BV_k+G_k) {dB}")
    return A, b


if __name__ == "__main__":
    f = sys.argv[1]
    n = int(sys.argv[2]) if len(sys.argv) > 2 else 5
    L = [json.loads(l) for l in open(f)]
    L.sort(key=lambda z: z["max"])
    for z in L[:n]:
        report(z)
    print("nullities:", [z["nullity"] for z in L])

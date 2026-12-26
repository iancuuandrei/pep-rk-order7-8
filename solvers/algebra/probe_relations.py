"""Print the linear relations among low-order stage vectors phi(tau) and dual vectors G(tau)."""
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from solvers.algebra.bank import TAB  # noqa: E402
from solvers.algebra.free_trees import bstr, rooted  # noqa: E402
from solvers.algebra.probe_structure import filt, load  # noqa: E402

np.set_printoptions(linewidth=220, precision=6, suppress=True)
trees, _ = rooted(8)


def nullrel(vecs, tol=1e-7):
    M = np.array(vecs).T
    sc = np.linalg.norm(M, axis=0)
    U, S, Vt = np.linalg.svd(M / sc, full_matrices=True)
    r = int((S > tol).sum())
    N = Vt[r:].T / sc[:, None]
    return N


def rref(N, tol=1e-9):
    """row-reduce nullspace basis (columns) from the END so that relations read naturally"""
    M = N.T[:, ::-1].copy()
    r = 0
    piv = []
    for c in range(M.shape[1]):
        if r >= M.shape[0]:
            break
        k = r + np.argmax(np.abs(M[r:, c]))
        if abs(M[k, c]) < tol:
            continue
        M[[r, k]] = M[[k, r]]
        M[r] /= M[r, c]
        for i in range(M.shape[0]):
            if i != r:
                M[i] -= M[i, c] * M[r]
        piv.append(c)
        r += 1
    return M[:r, ::-1]


def main():
    f = sys.argv[1]
    n = int(sys.argv[2]) if len(sys.argv) > 2 else 5
    k = int(sys.argv[3]) if len(sys.argv) > 3 else 4
    L = [json.loads(l) for l in open(f)]
    L.sort(key=lambda z: z["max"])
    N = sum(1 for o in TAB.order if o <= k)
    names = [bstr(t) for t in trees[:N]]
    for z in L[:n]:
        A, b = load(z)
        phi, Aphi, u, G = filt(A, b, k)
        print("-" * 100)
        print("c", A.sum(1), " c2 =", A[1, 0], " cs =", A[-1].sum())
        print("u:", {names[i]: round(float(u[i]), 6) for i in range(min(N, 8))})
        for nm, V in (("phi", phi), ("G", G)):
            R = rref(nullrel(V))
            for row in R:
                print(f"  {nm}: 0 = " + " ".join(f"{v:+.6f}*{names[i]}" for i, v in enumerate(row) if abs(v) > 1e-8))


if __name__ == "__main__":
    main()

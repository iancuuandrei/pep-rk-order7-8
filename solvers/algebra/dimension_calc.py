"""
Expected-dimension calculator for structural classes of explicit RK matrices A.

By Theorem 3, for relations r, r' of A (phi(r)=phi(r')=0) one has E(r.r') = pi(r) pi(r').
So for A in a class S (dimension dim S) the PEP(s,p,q) system in (A,b) imposes at most

    #E(p,q)  -  dim E( sum_{k+k'<=q+2} R_k . R_k' )  +  dim( pi restricted to the R_k that occur )

independent conditions, and every component of the solution set inside S has dimension at least

    dim S + s - 1(consistency) - that number.

The quantity depends on A only through its relation spaces R_k = {r : |r|<=k, phi(r)=0}; it is
evaluated here at random members of S.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from solvers.algebra.bank import TAB  # noqa: E402
from solvers.algebra.free_trees import _adj  # noqa: E402
from solvers.algebra.relation_theory import FREE, NT, ORD, RS, merge  # noqa: E402

NV_FREE = np.array([len(_adj(T)) for T in FREE])  # number of vertices of each free tree


def phis(A, kmax):
    s = A.shape[0]
    N = NT[kmax]
    phi, Aphi = np.zeros((N, s)), np.zeros((N, s))
    for t in range(N):
        v = np.ones(s)
        for c, m in TAB.ch[t]:
            v = v * Aphi[c] ** m
        phi[t], Aphi[t] = v, A @ v
    return phi


def nullsp(M, tol=1e-9):
    """right nullspace with row scaling"""
    n = np.linalg.norm(M, axis=1, keepdims=True)
    M = M / np.where(n > 0, n, 1)
    U, S, Vt = np.linalg.svd(M, full_matrices=True)
    r = int((S > tol * S[0]).sum())
    return Vt[r:].T, r


_MERGE = {}


def merge_table(kmax=8):
    if not _MERGE:
        for i in range(NT[7]):
            for j in range(i, NT[7]):
                if ORD[i] + ORD[j] - 1 <= 8:
                    m = merge(i, j)
                    if m is not None:
                        _MERGE[(i, j)] = _MERGE[(j, i)] = RS[m]
    return _MERGE


def product_space(A, p, q, tol=1e-8, exclude=None):
    """returns (dim E(R.R) modulo classical orders<=p, dims of R_k, #pi-conditions)"""
    MT = merge_table()
    phi = phis(A, 7)
    R, d = {}, {}
    for k in range(2, 8):
        # column scaling keeps small high-order trees visible
        sc = np.linalg.norm(phi[: NT[k]], axis=1)
        sc = np.where(sc > 0, sc, 1)
        Nsp, r = nullsp((phi[: NT[k]] / sc[:, None]).T, tol)
        R[k] = Nsp / sc[:, None] if Nsp.size else Nsp
        d[k] = r
    keep = np.nonzero(NV_FREE > p + 1)[0]
    V = []
    kpi = 0
    for k in range(3, 8):
        kk = q + 2 - k
        if kk < k or kk > 7:
            continue
        if R[k].shape[1]:
            kpi = max(kpi, k)
        for a in range(R[k].shape[1]):
            ra = R[k][:, a]
            ia = np.nonzero(np.abs(ra) > 1e-12 * np.abs(ra).max())[0]
            for c in range(R[kk].shape[1]):
                rc = R[kk][:, c]
                ic = np.nonzero(np.abs(rc) > 1e-12 * np.abs(rc).max())[0]
                v = np.zeros(len(FREE))
                for i in ia:
                    for j in ic:
                        m = MT.get((i, j))
                        if m is None:
                            continue
                        v[m[0]] += m[1] * ra[i] * rc[j]
                n = np.linalg.norm(v)
                if n > 0:
                    V.append(v[keep] / n)
    if not V:
        return 0, d, 0
    V = np.array(V)
    # scale columns by a rough magnitude so that the rank decision is robust
    sv = np.linalg.svd(V, compute_uv=False)
    D = int((sv > 1e-7 * sv[0]).sum())
    return D, d, (R[kpi].shape[1] if kpi else 0)


NUM_E = {}


def num_eq(p, q):
    """classical trees up to p + PEP equations p+1..q  (includes consistency)"""
    cl = {1: 1, 2: 2, 3: 4, 4: 8, 5: 17, 6: 37}
    pe = {2: 1, 3: 1, 4: 3, 5: 4, 6: 11, 7: 19, 8: 47}
    return cl[p] + sum(pe[r] for r in range(p + 1, q + 1))


def expected(A, dimS, p, q, verbose=True, label=""):
    s = A.shape[0]
    D, d, npi = product_space(A, p, q)
    dim = dimS + s - (num_eq(p, q) - D + npi)
    if verbose:
        print(f"{label:34s} s={s} p={p} q={q}: dims V_k={[1]+[d[k] for k in range(2,8)]} dimS={dimS} #eq={num_eq(p,q)} "
              f"dim E(R.R)={D} #pi={npi}  => expected dim >= {dim}")
    return dim


# ------------------------------------------------------------------ samplers of classes
def rand_A(s, rng):
    c = np.sort(rng.uniform(0.05, 1, s - 1))
    A = np.tril(rng.normal(size=(s, s)), -1)
    for i in range(1, s):
        A[i, :i] += (c[i - 1] - A[i, :i].sum()) / i
    return A


def newton_class(A0, F, maxit=200):
    """Project A0 on {F(A)=0} by Gauss-Newton with finite-difference Jacobian; returns A, codim."""
    s = A0.shape[0]
    il = np.tril_indices(s, -1)
    x = A0[il].copy()

    def mk(x):
        A = np.zeros((s, s))
        A[il] = x
        return A

    f = F(mk(x))
    for _ in range(maxit):
        J = np.zeros((len(f), len(x)))
        for j in range(len(x)):
            h = 1e-6
            xp, xm = x.copy(), x.copy()
            xp[j] += h
            xm[j] -= h
            J[:, j] = (F(mk(xp)) - F(mk(xm))) / (2 * h)
        dx = np.linalg.lstsq(J, -f, rcond=1e-9)[0]
        t = 1.0
        while t > 1e-6:
            fn = F(mk(x + t * dx))
            if np.linalg.norm(fn) < np.linalg.norm(f) or np.linalg.norm(f) < 1e-14:
                break
            t *= 0.5
        x = x + t * dx
        f = F(mk(x))
        if np.linalg.norm(f) < 1e-14:
            break
    sv = np.linalg.svd(J, compute_uv=False)
    return mk(x), int((sv > 1e-7 * sv[0]).sum()), np.linalg.norm(f)


if __name__ == "__main__":
    rng = np.random.default_rng(1)
    print("== calibration against observed families ==")

    def F_def2(A):
        c = A.sum(1)
        be = 1 / (2 * (1 - c[1]))
        return (A @ c - be * c * (c - c[1]))[2:]

    def F_def2free(A):  # A c proportional to c(c-c2): beta free
        c = A.sum(1)
        y, z = (A @ c)[2:], (c * (c - c[1]))[2:]
        return np.array([y[i] * z[0] - y[0] * z[i] for i in range(1, len(y))])

    for s, q in ((3, 4), (4, 5), (5, 6), (6, 7), (7, 7), (7, 8), (8, 8), (9, 8)):
        A, cod, nf = newton_class(rand_A(s, rng), F_def2free) if s > 3 else (rand_A(s, rng), 0, 0)
        expected(A, s * (s - 1) // 2 - cod, 2, q, label=f"order-3 relation (|F|={nf:.0e})")
    print("observed: PEP(6,2,7) dim 1, PEP(7,2,7) dim 6")
    print("== generic A (no structure) ==")
    for s, p, q in ((5, 2, 6), (6, 3, 6), (7, 4, 6), (8, 3, 7), (9, 3, 7), (7, 3, 7), (9, 3, 8), (10, 3, 8), (11, 3, 8)):
        A = rand_A(s, rng)
        expected(A, s * (s - 1) // 2, p, q, label="generic")

"""
Expected dimension of PEP(s,p,q) solution families inside relation classes (Theorem 3), q <= 8.

    dim  >=  dim S  +  s  -  ( #E(p,q)  -  D  +  #pi )

  S     : variety of strictly lower triangular A with the prescribed tree relations phi(r) = 0
  D     : dim span{ E(r.r') : r in R_k, r' in R_k', k + k' <= q + 2 }  (free trees with > p+1 vertices)
  #pi   : number of generators r (not produced by B+ or by products) for which pi(r)=0 is needed

R_k = {formal combinations of rooted trees with <= k vertices, phi(r) = 0} is computed from A.
"""
from __future__ import annotations

import sys
from functools import lru_cache
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from solvers.algebra.bank import TAB  # noqa: E402
from solvers.algebra.free_trees import _adj, _root_at, free_canon, free_trees, is_superfluous, rooted  # noqa: E402

trees, IDX = rooted(8)
ORD = np.array(TAB.order)
NT = [int((ORD <= k).sum()) for k in range(9)]

FREE = []
for n in range(1, 10):
    FREE += [T for T in free_trees(n) if not is_superfluous(T)]
FIDX = {T: k for k, T in enumerate(FREE)}
NV_FREE = np.array([len(_adj(T)) for T in FREE])


@lru_cache(None)
def root_sign(t):
    T = free_canon(t)
    if T not in FIDX:
        return None
    adj = _adj(T)
    col = [None] * len(adj)
    col[0] = 1
    st = [0]
    while st:
        v = st.pop()
        for w in adj[v]:
            if col[w] is None:
                col[w] = -col[v]
                st.append(w)
    for v in range(len(adj)):
        if _root_at(adj, v) == t:
            return FIDX[T], col[v]
    raise RuntimeError("no root match")


@lru_cache(None)
def merged(i, j):
    if ORD[i] + ORD[j] - 1 > 9:
        return None
    return root_sign(tuple(sorted(trees[i] + trees[j])))


@lru_cache(None)
def merge_idx(i, j):
    return IDX.get(tuple(sorted(trees[i] + trees[j])))


BPLUS = {i: IDX.get((trees[i],)) for i in range(len(trees))}


def num_eq(p, q):
    n_pep = {2: 1, 3: 3, 4: 4, 5: 11, 6: 19, 7: 0, 8: 0}
    cnt = {r: int((NV_FREE == r + 1).sum()) for r in range(2, 9)}
    return NT[p] + sum(cnt[r] for r in range(p + 1, q + 1))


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


def nullsp(M, tol):
    U, S, Vt = np.linalg.svd(M, full_matrices=True)
    r = int((S > tol * S[0]).sum()) if S.size else 0
    return Vt[r:].T, r, S


def relspaces(A, kmax=6, tol=1e-9, drop=()):
    """R_k as columns; `drop` = stages that are ignored (exceptional stages, e.g. (1,) for C(2))."""
    keep = [i for i in range(A.shape[0]) if i not in drop]
    phi = phis(A, kmax)[:, keep]
    R, d, gap = {}, {1: 1}, {}
    for k in range(2, kmax + 1):
        sc = np.linalg.norm(phi[: NT[k]], axis=1)
        sc = np.where(sc > 0, sc, 1)
        Nsp, r, S = nullsp((phi[: NT[k]] / sc[:, None]).T, tol)
        R[k] = Nsp / sc[:, None]
        d[k] = r
        gap[k] = (S[r - 1] / S[0], (S[r] / S[0]) if r < len(S) else 0.0)
    return R, d, gap


def generated(R, k, tol=1e-8):
    vecs = []
    N = NT[k]
    if k - 1 in R:
        for a in range(R[k - 1].shape[1]):
            v = np.zeros(N)
            for i in np.nonzero(R[k - 1][:, a])[0]:
                v[BPLUS[i]] += R[k - 1][i, a]
            vecs.append(v)
    for j in range(3, k):
        if j not in R:
            continue
        for a in range(R[j].shape[1]):
            for x in range(0, N):
                if ORD[x] + j - 1 > k:
                    break
                v = np.zeros(N)
                for i in np.nonzero(R[j][:, a])[0]:
                    v[merge_idx(i, x)] += R[j][i, a]
                vecs.append(v)
    if not vecs:
        return 0
    V = np.array(vecs).T
    n = np.linalg.norm(V, axis=0)
    V = V[:, n > 0] / n[n > 0]
    S = np.linalg.svd(V, compute_uv=False)
    return int((S > tol * S[0]).sum())


def count(A, dimS, p, q, label="", tol=1e-7, verbose=True):
    s = A.shape[0]
    R, d, gap = relspaces(A)
    keep = np.nonzero(NV_FREE > p + 1)[0]
    V, kpi = [], 0
    for k in range(3, 7):
        kk = q + 2 - k
        if kk < k:
            continue
        kk = min(kk, 6)
        if not R[k].shape[1]:
            continue
        kpi = max(kpi, k)
        for a in range(R[k].shape[1]):
            ra = R[k][:, a]
            ia = np.nonzero(np.abs(ra) > 1e-14 * np.abs(ra).max())[0]
            for c in range(R[kk].shape[1]):
                rc = R[kk][:, c]
                ic = np.nonzero(np.abs(rc) > 1e-14 * np.abs(rc).max())[0]
                v = np.zeros(len(FREE))
                for i in ia:
                    for j in ic:
                        m = merged(i, j)
                        if m is not None:
                            v[m[0]] += m[1] * ra[i] * rc[j]
                v = v[keep]
                n = np.linalg.norm(v)
                if n > 1e-12:
                    V.append(v / n)
    D = 0
    svg = (1, 0)
    if V:
        sv = np.linalg.svd(np.array(V), compute_uv=False)
        D = int((sv > tol * sv[0]).sum())
        svg = (sv[D - 1] / sv[0], sv[D] / sv[0] if D < len(sv) else 0.0)
    gens, npi = {}, 0
    for k in range(3, kpi + 1):
        g = generated(R, k) if k > 3 else 0
        gens[k] = R[k].shape[1] - g
        npi += gens[k]
    dim = dimS + s - (num_eq(p, q) - D + npi)
    if verbose:
        print(
            f"{label:22s} PEP({s},{p},{q}) d_k={[d[k] for k in range(1, 7)]} gens={gens} dimS={dimS} #E={num_eq(p,q)} "
            f"D={D} (gap {svg[0]:.0e}/{svg[1]:.0e}) #pi={npi} => expected dim {dim}"
        )
    return dim


if __name__ == "__main__":
    print("equation counts:", {(p, q): num_eq(p, q) for q in (6, 7, 8) for p in (2, 3, 4, 5)})

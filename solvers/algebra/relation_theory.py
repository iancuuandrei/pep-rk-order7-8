"""
THEOREM 3 (relation products).  For a formal combination r = sum r_tau tau of rooted trees put
   phi(r) = sum r_tau phi(tau),  pi(r) = sum r_tau prod_{children} u(tau_i),
   w_r    = sum r_tau sum_i G(tau_i) o prod_{j!=i} A phi(tau_j)     (so G(r) = pi(r) b - A^T w_r).
If r.r' denotes the bilinear root-merging product, then
        E(r.r') = pi(r) pi(r') - w_r . phi(r') - w_r' . phi(r).
Consequently, whenever phi, w, pi vanish on r and r', the functional E(r.r') has a zero of
second order: every independent product r.r' of order <= q+1 removes one equation from the
Jacobian rank.   rank dE = #E - dim E(R.R).

This script checks the identity on random methods and compares the predicted rank deficiency
with the numerically observed one for solutions found by hunt.exe.
"""
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from solvers.algebra.bank import TAB  # noqa: E402
from solvers.algebra.free_trees import E_poly, free_canon, is_superfluous, rooted, _adj  # noqa: E402
from solvers.algebra.probe_structure import load  # noqa: E402

trees, IDX = rooted(8)
ORD = np.array(TAB.order)
NT = [int((ORD <= k).sum()) for k in range(9)]  # cumulative counts

# ---- free tree bookkeeping: E(rooted tree) = sign * E(canonical free tree), 0 if superfluous
FREE = []
for r in range(1, 9):
    seen = []
    for i, t in enumerate(trees):
        if ORD[i] == r:
            T = free_canon(t)
            if T not in seen:
                seen.append(T)
    FREE += [T for T in seen if not is_superfluous(T)]
FIDX = {T: k for k, T in enumerate(FREE)}


def root_sign(t):
    """(free index, sign) with E(t rooted at its root) = sign*E(T); sign from E_poly comparison."""
    T = free_canon(t)
    if T not in FIDX:
        return None
    # colour classes: find an isomorphism by comparing rooted forms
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

    def root_at(v, p=-1):
        return tuple(sorted(root_at(w, v) for w in adj[v] if w != p))

    for v in range(len(adj)):
        if root_at(v) == t:
            return FIDX[T], col[v]
    raise RuntimeError


RS = [root_sign(t) for t in trees]


def merge(i, j):
    """index of the root-merged tree of trees i and j (None when order > 8)."""
    t = tuple(sorted(trees[i] + trees[j]))
    return IDX.get(t)


def stage_data(A, b, kmax):
    s = len(b)
    N = NT[kmax]
    phi, Aphi, G, W = np.zeros((N, s)), np.zeros((N, s)), np.zeros((N, s)), np.zeros((N, s))
    u, pi = np.zeros(N), np.zeros(N)
    for t in range(N):
        v = np.ones(s)
        for c, m in TAB.ch[t]:
            v = v * Aphi[c] ** m
        phi[t], Aphi[t], u[t] = v, A @ v, b @ v
        pi[t] = np.prod([u[c] ** m for c, m in TAB.ch[t]]) if TAB.ch[t] else 1.0
        w = np.zeros(s)
        for k, (c, m) in enumerate(TAB.ch[t]):
            z = G[c] * m * Aphi[c] ** (m - 1)
            for l, (c2, m2) in enumerate(TAB.ch[t]):
                if l != k:
                    z = z * Aphi[c2] ** m2
            w = w + z
        W[t] = w
        G[t] = pi[t] * b - w @ A
    return phi, Aphi, u, pi, G, W


def E_value(T, u):
    from solvers.algebra.free_trees import E_poly as EP

    P = EP(T)
    return sum(float(c) * np.prod([u[m] for m in mon]) for mon, c in P.items())


def check_identity(seed=0):
    rng = np.random.default_rng(seed)
    s = 5
    A = np.tril(rng.normal(size=(s, s)), -1)
    b = rng.normal(size=s)
    phi, Aphi, u, pi, G, W = stage_data(A, b, 7)
    worst = 0
    for i in range(NT[4]):
        for j in range(NT[4]):
            k = merge(i, j)
            if k is None or ORD[k] > 7:
                continue
            T = free_canon(trees[k])
            rhs = pi[i] * pi[j] - W[i] @ phi[j] - W[j] @ phi[i]
            if RS[k] is None:
                lhs = 0.0
            else:
                f, sg = RS[k]
                # E normalised so that the root vertex has sign +1
                val = E_value(T, u)
                adj_sign = 1
                lhs = sg * val
            worst = max(worst, abs(lhs - rhs))
    return worst


def nullspace(M, tol=1e-7):
    """right nullspace of M (columns scaled)"""
    if M.size == 0:
        return np.zeros((M.shape[1], 0))
    U, S, Vt = np.linalg.svd(M, full_matrices=True)
    r = int((S > tol * max(1, S[0])).sum())
    return Vt[r:].T


def relations(A, b, k, tol=1e-7, need_w=True):
    """basis of R_k = {r : |r|<=k, phi(r)=0, pi(r)=0, w_r=0}"""
    phi, Aphi, u, pi, G, W = stage_data(A, b, k)
    N = NT[k]
    rows = [phi[:N].T]
    if need_w:
        rows += [pi[:N][None, :], W[:N].T]
    M = np.vstack(rows)
    return nullspace(M, tol)


def predicted_deficiency(A, b, q, p, tol=1e-7, need_w=True):
    """dim of E(R.R) restricted to |T| <= q+1, modulo functionals with |T|<=p+1 (classical)."""
    R = {k: relations(A, b, k, tol, need_w) for k in range(2, 8)}
    vecs = []
    for k in range(2, 8):
        kk = q + 2 - k
        if kk < k or kk > 7:
            continue
        for a in range(R[k].shape[1]):
            for c in range(R[kk].shape[1]):
                v = np.zeros(len(FREE))
                ra, rc = R[k][:, a], R[kk][:, c]
                for i in np.nonzero(np.abs(ra) > 1e-13)[0]:
                    for j in np.nonzero(np.abs(rc) > 1e-13)[0]:
                        m = merge(i, j)
                        if m is None or RS[m] is None:
                            continue
                        f, sg = RS[m]
                        v[f] += sg * ra[i] * rc[j]
                vecs.append(v)
    if not vecs:
        return 0, {k: R[k].shape[1] for k in R}
    V = np.array(vecs)
    keep = [f for f, T in enumerate(FREE) if len(_adj(T)) > p + 1]
    V = V[:, keep]
    sv = np.linalg.svd(V, compute_uv=False)
    return int((sv > 1e-6 * max(1.0, sv[0])).sum()), {k: R[k].shape[1] for k in R}


if __name__ == "__main__":
    print("identity E(r.r') = pi pi' - w.phi' - w'.phi, max error on random method:", check_identity())
    import subprocess

    for f in sys.argv[1:]:
        L = [json.loads(l) for l in open(f)]
        L.sort(key=lambda z: z["max"])
        neq = {(2, 6): 21, (2, 7): 40, (3, 7): 41, (4, 7): 42, (2, 8): 87, (3, 8): 88, (4, 8): 89, (3, 6): 22}
        for z in L[:6]:
            A, b = load(z)
            s, p, q = z["s"], z["p"], z["q"]
            d, dims = predicted_deficiency(A, b, q, p)
            phi = stage_data(A, b, 6)[0]
            dv = []
            for k in range(1, 7):
                M = phi[: NT[k]]
                M = M / np.linalg.norm(M, axis=1, keepdims=True)
                dv.append(int((np.linalg.svd(M, compute_uv=False) > 1e-7).sum()))
            nv = s * (s + 1) // 2
            E = neq[(p, q)]
            print(f"PEP({s},{p},{q}) max={z['max']:.2f} dimV={dv} dim R_k={dims}: predicted deficiency {d} -> "
                  f"predicted nullity {nv-E+d}, observed nullity (with structure) {z['nullity']}")

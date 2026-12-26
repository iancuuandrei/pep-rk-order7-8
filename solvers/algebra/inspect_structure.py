"""
Search for hidden linear structure in published PEP methods:
   (i)  A c in span{c, c^2}                       (deformed C(2))
   (ii) A^T b in span{b, b c}                     (deformed D(1))
   (iii) dimensions of the filtration V_k = span{phi(tau): |tau|<=k}
   (iv) dimensions of the dual filtration G_k = span{G(tau): |tau|<=k}
"""
import sys
from pathlib import Path

import mpmath as mp
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from arena.polisher import polish_candidate_mp  # noqa: E402
from referee.published_methods import PUBLISHED_METHODS  # noqa: E402
from solvers.algebra.free_trees import bstr, rooted  # noqa: E402

np.set_printoptions(linewidth=200, precision=6, suppress=True)


def get(name, p, q):
    m = PUBLISHED_METHODS[name]
    pol = polish_candidate_mp(m["A"], m["b"], p=p, q=q, max_iter=25, target_tol=1e-50)
    A = mp.matrix([[mp.mpf(str(x)) for x in r] for r in pol["A"]])
    b = mp.matrix([mp.mpf(str(x)) for x in pol["b"]])
    return A, b


def phis(A, b, k):
    """phi(tau), u(tau), G(tau) for |tau| <= k (mpmath)."""
    s = len(b)
    trees, idx = rooted(8)
    phi, Aphi, u, G = {}, {}, {}, {}
    for t in trees:
        from referee.bseries_exact import tree_order

        if tree_order(t) > k:
            break
        v = [mp.mpf(1)] * s
        for ch in t:
            v = [v[i] * Aphi[ch][i] for i in range(s)]
        phi[t] = v
        Aphi[t] = [mp.fsum(A[i, j] * v[j] for j in range(i)) for i in range(s)]
        u[t] = mp.fsum(b[i] * v[i] for i in range(s))
        # G([t1..tm]) = prod u(ti) b - sum_i A^T( G(ti) * prod_{j!=i} A phi(tj) )
        pr = mp.mpf(1)
        for ch in t:
            pr *= u[ch]
        g = [pr * b[i] for i in range(s)]
        for m, ch in enumerate(t):
            w = list(G[ch])
            for l, ch2 in enumerate(t):
                if l != m:
                    w = [w[i] * Aphi[ch2][i] for i in range(s)]
            for j in range(s):
                g[j] -= mp.fsum(A[i, j] * w[i] for i in range(j + 1, s))
        G[t] = g
    return phi, Aphi, u, G


def rank_mp(vecs, tol=mp.mpf(10) ** (-10)):
    M = mp.matrix([[x for x in v] for v in vecs])
    S = mp.svd_r(M, compute_uv=False)
    return sum(1 for i in range(len(S)) if S[i] > tol * S[0]), [float(S[i]) for i in range(len(S))]


def analyse(name, p, q):
    from referee.bseries_exact import tree_order

    A, b = get(name, p, q)
    s = len(b)
    c = [mp.fsum(A[i, j] for j in range(i)) for i in range(s)]
    phi, Aphi, u, G = phis(A, b, 5)
    print("=" * 110)
    print(name, " c =", [float(x) for x in c])
    # (i)
    Ac = Aphi[((),)]
    ratios = [Ac[i] / (c[i] * (c[i] - c[1])) if abs(c[i] * (c[i] - c[1])) > 1e-20 else None for i in range(s)]
    print("  Ac/(c(c-c2)) :", [mp.nstr(r, 14) if r is not None else None for r in ratios], " 1/(2(1-c2)) =", mp.nstr(1 / (2 * (1 - c[1])), 14))
    At = [mp.fsum(A[i, j] * b[i] for i in range(j + 1, s)) for j in range(s)]
    rr = [At[j] / (b[j] * (c[j] - c[s - 1])) if abs(b[j] * (c[j] - c[s - 1])) > 1e-20 else None for j in range(s)]
    print("  A^Tb/(b(c-cs)):", [mp.nstr(r, 14) if r is not None else None for r in rr], " -1/(1-c2) =", mp.nstr(-1 / (1 - c[1]), 14), " cs =", mp.nstr(c[s - 1], 14), " 1-c2/2 =", mp.nstr(1 - c[1] / 2, 14))
    for k in range(1, 6):
        vs = [phi[t] for t in phi if tree_order(t) <= k]
        gs = [G[t] for t in phi if tree_order(t) <= k]
        r1, _ = rank_mp(vs)
        r2, _ = rank_mp(gs)
        # polynomials in c and B*poly
        print(f"  k={k}: dim V_k = {r1},  dim G_k = {r2}  (#trees {len(vs)})")
    # relation of G to B*phi:  rank of span{G_k, B V_k}
    for k in range(1, 5):
        vs = [[b[i] * phi[t][i] for i in range(s)] for t in phi if tree_order(t) <= k]
        gs = [G[t] for t in phi if tree_order(t) <= k]
        r, _ = rank_mp(vs + gs)
        print(f"  dim(B V_{k} + G_{k}) = {r}")
    # is Ac a polynomial of low degree in c?
    for d in range(1, s):
        M = [[ci ** e for ci in c] for e in range(1, d + 1)]
        r0, _ = rank_mp(M)
        r, S = rank_mp(M + [Ac])
        r3, S3 = rank_mp([[b[i] * c[i] ** e for i in range(s)] for e in range(0, d + 1)] + [At])
        print(f"  Ac in span(c..c^{d})? rank {r0}->{r}  (smallest sv {S[-1]:.2e});   A^Tb in B*span(1..c^{d})? rank {r3} of {d+2} (smallest sv {S3[-1]:.2e})")


if __name__ == "__main__":
    mp.mp.dps = 50
    analyse("PEP(4,2,5)", 2, 5)
    analyse("PEP(5,2,6)", 2, 6)
    analyse("PEP(6,3,6)", 3, 6)
    analyse("PEP(7,4,6)", 4, 6)
    analyse("PEP(7,5,6)", 5, 6)

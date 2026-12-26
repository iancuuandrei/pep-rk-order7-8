"""8-vector dependencies on the 8 main stages (determinant = 0) that contain beta, i.e. relations of direct vectors modulo beta."""
import sys, itertools, numpy as np, mpmath as mp
from hend import rd
from depend2 import build
mp.mp.dps = 40
fn, s, pts, RM = sys.argv[1], int(sys.argv[2]), [int(v) for v in sys.argv[3].split(",")], int(sys.argv[4]); P = rd(fn, s)
hits = {}
for k in pts:
    r, A, b = P[k]; V, B = build(A, b, s, RM); n = s-RM; names = [x for x in V if x != "beta"]
    F = {m: V[m]/mp.norm(V[m]) for m in V}; Fd = {m: np.array([float(x) for x in F[m]]) for m in V}
    for sub in itertools.combinations(names, n-1):
        q = ("beta",) + sub
        sv = np.linalg.svd(np.array([Fd[m] for m in q]).T, compute_uv=False)
        if sv[-1] < 1e-9:
            Y = mp.matrix(n, n)
            for j, m in enumerate(q):
                for i in range(n): Y[i, j] = F[m][i]
            S = mp.svd_r(Y, compute_uv=False); hits.setdefault(q, []).append((k, float(S[n-1]), float(S[n-2])))
known = {"1", "c", "c2", "c3", "d2", "d3", "M*d2"}
for q, l in hits.items():
    if known <= set(q): continue
    if len(l) == len(pts): print("dependent: {%s}  " % ", ".join(q), "  ".join("p%d: %.0e (next %.0e)" % v for v in l))

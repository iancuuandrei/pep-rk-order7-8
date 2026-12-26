"""Hidden linear dependencies among natural stage vectors on the main stages (1, RM+2..s) at a homotopy end point."""
import sys, itertools, numpy as np, mpmath as mp
from hend import rd
mp.mp.dps = 40
fn, s, pts, RM = sys.argv[1], int(sys.argv[2]), [int(v) for v in sys.argv[3].split(",")], int(sys.argv[4])
P = rd(fn, s); main = [0] + list(range(RM+1, s))
def vecs(A, b):
    one = mp.ones(s, 1); c = A*one; C = mp.diag(list(c)); p = lambda k: mp.matrix([x**k for x in c])
    v2 = A*c - p(2)/2; w = A*p(2) - p(3)/3; z = A*p(3) - p(4)/4
    beta = mp.matrix([A[i, 1] if i > RM else 0 for i in range(s)]) if abs(A[s-1, 1]) > abs(A[s-1, 2]) else mp.matrix([A[i, 2] if i > RM else 0 for i in range(s)])
    y = A*p(4) - p(5)/5; Cv = C*v2
    V = {"1": one, "c": c, "c2": p(2), "c3": p(3), "w": w, "beta": beta, "c4": p(4), "Cw": C*w, "z": z, "Aw": A*w, "ACv2": A*Cv, "c5": p(5), "CCw": C*C*w, "Cz": C*z, "y": y}
    # adjoint (row) vectors, divided by b on the main stages:  B^-1 A^T B X
    return V
def bn(v): return np.array([float(v[i]) for i in main])
import collections
found = collections.OrderedDict()
for k in pts:
    r, A, b = P[k]; V = vecs(A, b); names = list(V)
    M = {n: mp.matrix([V[n][i] for i in main]) for n in names}
    M = {n: v/mp.norm(v) for n, v in M.items()}
    # smallest singular value of subsets via mp (Gram) -> use QR in double with refinement: mp svd is fine for small sets
    dep = []
    F = {n: np.array([mp.mpf(x) for x in v], dtype=object) for n, v in M.items()}
    for m in range(1, 7):
        for sub in itertools.combinations(names, m):
            if any(set(d[0]) <= set(sub) for d in dep): continue
            X = np.array([[float(x) for x in F[n]] for n in sub]).T
            sv = np.linalg.svd(X, compute_uv=False)
            if sv[-1] < 2e-9:
                Y = mp.matrix(len(main), m)
                for j, n in enumerate(sub):
                    for i in range(len(main)): Y[i, j] = F[n][i]
                S = mp.svd_r(Y, compute_uv=False)
                dep.append((sub, float(S[m-1]), sv))
    print("point %d (residual %.0e):" % (k, r))
    for d in dep: print("    dependent: {%s}  sigma_min=%.1e" % (", ".join(d[0]), d[1]))

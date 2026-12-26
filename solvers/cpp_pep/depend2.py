"""Gram structure: b-inner products between natural direct and adjoint stage vectors on the main stages; dependencies incl. adjoint vectors."""
import sys, itertools, numpy as np, mpmath as mp
from hend import rd
mp.mp.dps = 40
def build(A, b, s, RM):
    main = [0] + list(range(RM+1, s)); n = len(main)
    one = mp.ones(s, 1); c = A*one; p = lambda k: mp.matrix([x**k for x in c])
    w = A*p(2) - p(3)/3; z = A*p(3) - p(4)/4
    j = 1 if abs(A[s-1, 1]) > abs(A[s-1, 2]) else 2
    M = mp.matrix(n, n)
    for x, i in enumerate(main):
        for y, k in enumerate(main): M[x, y] = A[i, k]
    R = lambda v: mp.matrix([v[i] for i in main]); cc = R(c); C = mp.diag(list(cc)); B = mp.diag([b[i] for i in main]); Bi = mp.diag([1/b[i] for i in main])
    Ms = Bi*M.T*B; q = lambda k: mp.matrix([x**k for x in cc]); e = mp.ones(n, 1)
    d2 = Ms*q(1) - (e - q(2))/2; d3 = Ms*q(2) - (e - q(3))/3
    V = {"1": e, "c": q(1), "c2": q(2), "c3": q(3), "w": R(w), "beta": mp.matrix([A[i, j] if i > RM else 0 for i in main]), "d2": d2,
         "c4": q(4), "Cw": C*R(w), "z": R(z), "Mw": M*R(w), "Cd2": C*d2, "d3": d3, "M*d2": Ms*d2, "M*w": Ms*R(w), "Md2": M*d2}
    return V, B
if __name__ == "__main__":
    fn, s, pts, RM = sys.argv[1], int(sys.argv[2]), [int(v) for v in sys.argv[3].split(",")], int(sys.argv[4]); maxm = int(sys.argv[5])
    P = rd(fn, s); n = s - RM
    for k in pts:
        r, A, b = P[k]; V, B = build(A, b, s, RM); names = list(V)
        print("point %d (residual %.0e): log10 |<u,v>_b|" % (k, r)); print("        " + " ".join("%5s" % x for x in names))
        for u in names:
            print("  %5s " % u + " ".join("%5s" % ("." if abs(g) < 1e-60 else "%d" % int(mp.floor(mp.log10(abs(g))))) for g in [(V[u].T*B*V[v])[0] for v in names]))
        F = {m: V[m]/mp.norm(V[m]) for m in names}; dep = []
        for m in range(1, maxm+1):
            for sub in itertools.combinations(names, m):
                if any(set(d[0]) <= set(sub) for d in dep): continue
                X = np.array([[float(x) for x in F[q]] for q in sub]).T
                if np.linalg.svd(X, compute_uv=False)[-1] < 2e-9:
                    Y = mp.matrix(n, m)
                    for j, q in enumerate(sub):
                        for i in range(n): Y[i, j] = F[q][i]
                    U_, S, Vt = mp.svd_r(Y); dep.append((sub, float(S[m-1]), [float(Vt[m-1, j]/mp.norm(V[sub[j]])) for j in range(m)]))
        for d in dep: 
            co = np.array(d[2]); co = co/co[np.abs(co).argmax()]
            print("    dependent: {%s}  sigma_min=%.1e  coeff %s" % (", ".join(d[0]), d[1], " ".join("%.5f" % v for v in co)))

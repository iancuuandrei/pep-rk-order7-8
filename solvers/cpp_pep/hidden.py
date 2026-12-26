"""Scan bilinear stage quantities b^T X beta, b^T X w, sigma(Y) for values ~ sqrt(residual) (hidden factors of a double root)."""
import sys, itertools, mpmath as mp
from hend import rd
mp.mp.dps = 40
fn, s = sys.argv[1], int(sys.argv[2]); pts = [int(v) for v in sys.argv[3].split(",")]; L = int(sys.argv[4]) if len(sys.argv) > 4 else 4
P = rd(fn, s); res = {}
def lg(v): v = abs(v); return -99 if v == 0 else int(mp.floor(mp.log10(v)))
for k in pts:
    r, A, b = P[k]; one = mp.ones(s, 1); c = A*one; C = mp.diag(list(c)); B = mp.diag(list(b))
    al2, al3 = A[s-1, 1], A[s-1, 2]; nrm = mp.sqrt(al2**2 + al3**2)
    j = 1 if abs(al2) > abs(al3) else 2
    beta = mp.matrix([A[i, j]/A[s-1, j] if i >= 3 else 0 for i in range(s)])
    AM = A.copy()
    for i in range(3, s): AM[i, 1] = AM[i, 2] = 0                       # main block without the auxiliary path
    pw = lambda q: mp.matrix([ci**q for ci in c])
    v2 = A*c - pw(2)/2; w = A*pw(2) - pw(3)/3
    wm = mp.matrix([w[i] if i >= 3 else 0 for i in range(s)])
    al = mp.matrix([0, al2, al3] + [0]*(s-3))
    vecs = {"beta": beta, "w": wm}
    out = {}
    for nm, v0 in vecs.items():
        for l in range(L+1):
            for word in itertools.product("CM", repeat=l):
                v = v0
                for ch in reversed(word): v = (C if ch == "C" else AM)*v
                out["b.%s.%s" % ("".join(word), nm)] = (b.T*v)[0]
    for q in range(1, 6): out["sig(c^%d)" % q] = (al.T*pw(q))[0]
    for q in range(0, 4): out["sig(c^%d v2)" % q] = sum(al[i]*c[i]**q*v2[i] for i in range(s)); 
    for q in range(0, 3): out["sig(c^%d w)" % q] = sum(al[i]*c[i]**q*w[i] for i in range(s))
    res[k] = out
keys = list(res[pts[0]])
print("%-16s" % "quantity", " ".join("p%-4d" % k for k in pts), "   (log10; residuals:", " ".join("%.0e" % P[k][0] for k in pts), ")")
for q in keys:
    l = [lg(res[k][q]) for k in pts]
    if max(l) < -9: print("%-16s" % q, " ".join("%-5d" % v for v in l), "  <-- HIDDEN" if all(-24 < v < -9 for v in l) else "")

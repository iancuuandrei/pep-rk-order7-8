"""Structure of homotopy end points: which stage quantities vanish (order of magnitude per stage)."""
import sys, mpmath as mp
mp.mp.dps = 40
def rd(fn, s):
    out = []
    for l in open(fn):
        t = l.split(); 
        if len(t) != 1 + s*(s+1)//2: continue
        x = [mp.mpf(v) for v in t[1:]]; A = mp.zeros(s, s); k = 0
        for i in range(s):
            for j in range(i): A[i, j] = x[k]; k += 1
        out.append((float(t[0]), A, mp.matrix(x[k:])))
    return out
def lg(v): 
    v = abs(v); return "  ." if v == 0 else "%3d" % int(mp.floor(mp.log10(v)))
def quant(A, b, s):
    one = mp.ones(s, 1); c = A*one; p = lambda k: mp.matrix([ci**k for ci in c])
    C = mp.diag(list(c)); Q = {}
    Q["b"] = b
    for k in (2, 3, 4, 5): Q["C%d" % k] = A*p(k-1) - p(k)/k
    for k in (1, 2, 3, 4): Q["D%d" % k] = (A.T*mp.matrix([b[i]*c[i]**(k-1) for i in range(s)])) - mp.matrix([b[i]*(1-c[i]**k)/k for i in range(s)])
    v2 = Q["C2"]; v3 = Q["C3"]
    Q["b.C3"] = mp.matrix([b[i]*v3[i] for i in range(s)])
    Q["A.v2"] = A*v2; Q["A.v3"] = A*v3; Q["A.v4"] = A*Q["C4"]
    Q["A.C.v2"] = A*(C*v2)
    Q["A.A.v3"] = A*(A*v3)
    return c, Q
if __name__ == "__main__":
    fn, s = sys.argv[1], int(sys.argv[2]); sel = [int(v) for v in sys.argv[3].split(",")] if len(sys.argv) > 3 else None
    for n, (r, A, b) in enumerate(rd(fn, s)):
        if sel and n not in sel: continue
        c, Q = quant(A, b, s)
        print("== point %d  residual %.1e  c = %s" % (n, r, " ".join("%.4f" % float(v) for v in c)))
        for k, v in Q.items(): print("   %-7s" % k, " ".join(lg(z) for z in v))

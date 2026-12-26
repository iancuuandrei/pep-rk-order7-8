"""Rank of the differentials of tree weights on the tangent space T of the solution variety and on the null space N of J."""
import sys, numpy as np, mpmath as mp
from hend import rd
from dbl import weights, trees, size, show
mp.mp.dps = 40
fn, s = sys.argv[1], int(sys.argv[2]); nc = int(sys.argv[3]); h = mp.mpf("1e-11")
P = rd(fn, s); W = [weights(A, b, s) for r, A, b in P]; keys = list(W[0]); d = (len(P)-1)//2
D = np.array([[float((W[1+2*z][t]-W[2+2*z][t])/(2*h)) for z in range(d)] for t in keys])
val = np.array([float(W[0][t]) for t in keys]); o = np.array([size(t) for t in keys])
print("null dim %d, critical %d" % (d, nc))
def rk(M): 
    sv = np.linalg.svd(M, compute_uv=False); return int((sv > 1e-8*max(sv[0], 1e-300)).sum()), sv
for n in range(4, 9):
    m = o <= n
    a, sa = rk(D[m][:, nc:]); b, sb = rk(D[m])
    print("trees up to order %d: rank on T %d, rank on N %d    sv(T) %s  sv(N) %s" % (n, a, b, " ".join("%.0e" % v for v in sa), " ".join("%.0e" % v for v in sb)))
np.save("build/visible.npy", dict(D=D, val=val, o=o, keys=[show(t) for t in keys]), allow_pickle=True)

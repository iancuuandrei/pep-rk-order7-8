"""Look for reducible tableaux: unused stages (b_j=0 and column j=0) or duplicated stages (equal rows)."""
import sys, numpy as np
sys.dont_write_bytecode = True
from simpl import load
from collections import Counter
for fn in sys.argv[1:]:
    rs = load(fn); cnt = Counter(); best = {}
    for r in rs:
        A = np.array([[float(v) for v in row] for row in r["A"]]); b = np.array([float(v) for v in r["b"]]); s = len(b)
        use = np.array([max(abs(b[j]), np.abs(A[j+1:, j]).max() if j+1 < s else 0) for j in range(s)])
        dup = min((np.abs(A[i]-A[j]).max(), j+1, i+1) for i in range(s) for j in range(i))
        k = (r["solution_manifold_dim"], "unused" if use.min() < 1e-8 else "", "dup" if dup[0] < 1e-8 else "")
        cnt[k] += 1
        m = min(use.min(), dup[0])
        if k not in best or m < best[k][0]: best[k] = (m, int(use.argmin())+1, float(use.min()), dup)
    print("==", fn)
    for k in sorted(cnt): print("   dim=%d %s%s : %d   smallest usage: stage %d %.1e, closest duplicate rows %s" % (k[0], k[1], k[2], cnt[k], best[k][1], best[k][2], (float("%.1e" % best[k][3][0]),) + best[k][3][1:]))

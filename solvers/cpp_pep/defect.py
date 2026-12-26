import sys, numpy as np
sys.dont_write_bytecode = True
from simpl import load, sig
from collections import Counter
for fn in sys.argv[1:]:
    print("==", fn); cnt = Counter(); shown = Counter()
    for r in load(fn):
        A, b, c, d = sig(r); s = len(b)
        D1 = b@A - b*(1-c); C2 = A@c - c**2/2
        V = [i for i in range(s) if abs(D1[i]) > 1e-9]; W = [i for i in range(s) if abs(C2[i]) > 1e-9]
        eqc = len(V) == 2 and abs(c[V[0]]-c[V[1]]) < 1e-9
        opp = len(V) == 2 and abs(D1[V[0]]+D1[V[1]]) < 1e-9
        c2c = abs((b*C2).sum()) < 1e-9
        key = (r["solution_manifold_dim"], "D1 viol "+str([v+1 for v in V]), "equal nodes" if eqc else "", "opposite defects" if opp else "", "C2 viol "+str([v+1 for v in W]), "b.C2=0" if c2c else "")
        cnt[key] += 1
        if shown[key] < 1 and len(cnt) <= 40:
            shown[key] += 1
            extra = []
            if len(V) == 2:
                j, k = V; # does the pair also share C2 residual, A^2c, ...?
                extra.append("c_pair=%.6f delta=%.6f" % (c[j], D1[j]))
            print("  ", key, *extra, "c1count", int((abs(c-1)<1e-9).sum()), "c=", np.round(c, 4))
    for k, n in cnt.most_common(12): print("   %4d" % n, k)

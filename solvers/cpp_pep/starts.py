"""Distinct main methods (nodes of main stages + weights) of a solution set -> start file.   starts.py out p s RM tol prefix..."""
import sys, numpy as np
from simpl import load
out, p, s, RM, tol = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5]); R = []
for f in sys.argv[6:]: R += [r for r in load(f) if r["p"] == p and r["s"] == s and abs(float(r["b"][RM])) < 1e-25 and abs(float(r["b"][RM+1])) > 1e-20]
F, n = [], 0
with open(out, "w", newline="\n") as g:
    for r in sorted(R, key=lambda r: -r["fitness"]):
        A = np.array([[float(v) for v in row] for row in r["A"]]); b = np.array([float(v) for v in r["b"]]); f = np.concatenate([np.sort(A.sum(1)[RM+1:]), np.sort(b)])
        if F and np.sqrt(((np.array(F)-f)**2).mean(1)).min() < tol: continue
        F.append(f); n += 1; g.write(" ".join(["%.3e" % r["res_max"]] + [r["A"][i][j] for i in range(s) for j in range(i)] + r["b"]) + "\n")
print(out, ":", len(R), "solutions ->", n, "distinct main methods")

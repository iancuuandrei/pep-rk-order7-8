import sys, numpy as np
d = np.load("build/visible.npy", allow_pickle=True).item(); D, val, o, keys = d["D"], d["val"], d["o"], d["keys"]
nc = 2; ix = {k: i for i, k in enumerate(keys)}
i5 = [i for i in range(len(keys)) if keys[i] == "c[c2]" and o[i] == 5][0]; i6 = [i for i in range(len(keys)) if keys[i] == "c2[c2]" and o[i] == 6][0]
B = np.array([D[i5], D[i6]])                       # d e5, d f6
print("e5 = %.6e   f6 = %.6e" % (val[i5], val[i6]))
for n in (5, 6, 7):
    seen = {}
    for i in range(len(keys)):
        if o[i] != n or abs(val[i]) < 1e-20: continue
        co, res, *_ = np.linalg.lstsq(B[:, nc:].T, D[i][nc:], rcond=1e-12)      # on T: dg = a de5 + b df6
        rT = np.abs(D[i][nc:] - co@B[:, nc:]).max(); rN = (D[i] - co@B)[:nc]
        lin = co[0]*val[i5] + co[1]*val[i6]
        print("  order %d %-24s val % .6e | dg = %+.6f de5 %+.6f df6 | T-misfit %.0e | value - (a e5 + b f6) = % .1e | along critical: %+.2e %+.2e %s" % (n, keys[i], val[i], co[0], co[1], rT, val[i]-lin, rN[0], rN[1], "<== hidden" if np.abs(rN).max() > 1e-9 else ""))

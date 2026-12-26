"""Gauge check: in the class C(2)+D(1) the node c2 is a free parameter.
  kappa=3 (b2=b3=0, a_i2=0 for i>=4): c2 enters only a21=c2, a32=c3^2/(2c2), a31=c3-a32
  kappa=2 (b2=0, a_i2 arbitrary):     only alpha_i=a_i2*c2 matters; a_i1 absorbs the change of the row sum
Change c2 on the certified methods and re-evaluate all referee equations (orders must not change)."""
import json
import sys
from pathlib import Path

import mpmath as mp

sys.path.insert(0, r"D:\pep-rk-arena")
from referee.oracle import detect_orders, evaluate_bseries_mpmath  # noqa: E402

R = Path(r"D:\pep-rk-arena\results\raw\algebra")
bad = n = 0
with mp.workdps(70):
    for f in sorted(R.glob("PEP_*.json")):
        d = json.load(open(f))
        s, p, q = d["s"], d["p"], d["q"]
        A = [[mp.mpf(str(v)) for v in r] for r in d["A"]]
        b = [mp.mpf(str(v)) for v in d["b"]]
        c = [mp.fsum(r) for r in A]
        if abs(b[1]) > 1e-50 or max(abs(mp.fdot(A[i], c) - c[i] ** 2 / 2) for i in range(2, s)) > 1e-50:
            continue
        kap = 3 if abs(b[2]) < 1e-50 and max(abs(A[i][1]) for i in range(3, s)) < 1e-50 else 2
        row = []
        for t in ("0.2", "0.5", "1.0", "-0.7"):
            c2 = mp.mpf(t) * c[2]
            B = [list(r) for r in A]
            B[1][0] = c2
            for i in range(2, s):
                B[i][1] = A[i][1] * c[1] / c2
                B[i][0] = c[i] - mp.fsum(B[i][1:])
            o = detect_orders(evaluate_bseries_mpmath(B, b, max_order=8, dps=70), tol=1e-30)
            row.append((t, o))
            n += 1
            bad += tuple(o) != (p, q)
        print(f"{f.name:58s} kappa={kap}  c2/c3 -> orders {row}")
print(n, "gauge transformations tested,", bad, "changed the orders")

"""Which seeds of a jsonl have which classical/PEP order (referee tables) and node pattern."""
import json, sys
import mpmath as mp
sys.path.insert(0, r"D:\pep-rk-arena")
from solvers.algebra.bank_reg import polish_chord
from solvers.algebra.bank import to_tableau
from referee.oracle import evaluate_bseries_mpmath, detect_orders
f, struct, kpi, n = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
k = 0
for l in open(f):
    z = json.loads(l)
    s, p, q = z["s"], z["p"], z["q"]
    if z["max"] > 60: continue
    x, rm, nul, hist, sv = polish_chord(z["x"], s, p, q, struct, kpi)
    if rm > 1e-30:
        print("no convergence", rm, hist); continue
    A, b = to_tableau(x, s)
    with mp.workdps(70):
        AA = [[mp.mpf(str(v)) for v in r] for r in A]; bb = [mp.mpf(str(v)) for v in b]
        ev = evaluate_bseries_mpmath(AA, bb, max_order=8, dps=70)
        print("orders", detect_orders(ev, tol=1e-30), "max %.2f" % z["max"], "nul", nul, "c=", [mp.nstr(mp.fsum(r), 4) for r in AA], "b=", [mp.nstr(v, 3) for v in bb], flush=True)
    k += 1
    if k >= n: break

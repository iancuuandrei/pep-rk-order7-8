"""referee residuals by order for the first n lines of a jsonl (double data: ~1e-12*max^k is the expected level)."""
import json, sys
import mpmath as mp
sys.path.insert(0, r"D:\pep-rk-arena")
from solvers.algebra.bank import to_tableau
from referee.oracle import evaluate_bseries_mpmath
f, n = sys.argv[1], int(sys.argv[2])
g = lambda d: " ".join("%d:%.0e" % (int(k), float(v)) for k, v in (d.items() if isinstance(d, dict) else enumerate(d, 1)))
for l in list(open(f))[:n]:
    z = json.loads(l); s, p, q = z["s"], z["p"], z["q"]
    with mp.workdps(40):
        A, b = to_tableau([mp.mpf(repr(float(v))) for v in z["x"]], s)
        ev = evaluate_bseries_mpmath(A, b, max_order=8, dps=40)
        print(z["struct"], "max %.2f" % z["max"], "nul", z["nullity"], "| pep", g(ev["pep_max_by_order"]), "| cl", g(ev["classical_max_by_order"]))

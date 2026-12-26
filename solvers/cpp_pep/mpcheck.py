"""80-digit Newton polish + referee residual evaluation (no empirical part) for a JSONL prefix."""
import sys, os, time
sys.dont_write_bytecode = True
ROOT = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")); sys.path.insert(0, ROOT)
import mpmath as mp
from arena.polisher import polish_candidate_mp
from referee.oracle import evaluate_bseries_mpmath, detect_orders
from simpl import load
for r in load(sys.argv[1])[: int(sys.argv[2])]:
    t = time.time(); i = polish_candidate_mp(r["A"], r["b"], p=r["p"], q=r["q"], max_iter=int(sys.argv[3]) if len(sys.argv) > 3 else 6, target_tol=1e-45, dps=80)
    ev = evaluate_bseries_mpmath(i["A"], i["b"], dps=80)
    mv = max(abs(mp.mpf(str(i["A"][a][c])) - mp.mpf(str(r["A"][a][c]))) for a in range(r["s"]) for c in range(a))
    print(f"PEP({r['s']},{r['p']},{r['q']}): polish keys {[k for k in i if k not in ('A','b')]}, moved {float(mv):.1e}, orders detected at 1e-30: {detect_orders(ev, tol=1e-30)}  [{time.time()-t:.0f}s]")
    print("   classical max by order", {k: float('%.1e' % float(v)) for k, v in ev["classical_max_by_order"].items()}); print("   pep max by order", {k: float('%.1e' % float(v)) for k, v in ev["pep_max_by_order"].items()}, flush=True)

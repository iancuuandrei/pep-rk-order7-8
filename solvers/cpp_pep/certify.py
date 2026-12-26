"""Independent certification of JSONL / JSON candidates with the locked referee (read-only use)."""
import sys, json, os, time
sys.dont_write_bytecode = True
ROOT = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
sys.path.insert(0, ROOT)
from arena.polisher import polish_candidate_mp
from referee.oracle import certify_candidate, verify_lock

def cert(r, polish=True, empirical=True, dps=80):
    A, b = r["A"], r["b"]; info = {}
    if polish:
        info = polish_candidate_mp(A, b, p=r["p"], q=r["q"], max_iter=30, target_tol=1e-45, dps=dps)
        A, b = info["A"], info["b"]
    c = certify_candidate(A, b, target_p=r["p"], target_q=r["q"], tol_cert=1e-30, dps=dps, run_empirical=empirical)
    return c, A, b
def show(tag, r, c):
    st = c["stability"]
    print(f"{tag}: certified={c['certified']} order=PEP({c['s']},{c['certified_p']},{c['certified_q']}) cl={float(c['max_classical_residual']):.1e} pep={float(c['max_pep_residual']):.1e} "
          f"I/s={st['I_stab_per_stage']:.4f} (json {r['I_stab_per_s']:.4f}) maxc={max(c['max_abs_A'], c['max_abs_b']):.4f} empirical={c['empirical_passed']}", flush=True)
if __name__ == "__main__":
    print("verify_lock:", verify_lock())
    n = int(sys.argv[1]); 
    for fn in sys.argv[2:]:
        rs = [json.loads(l) for l in open(fn, encoding="utf-8") if l.endswith("}\n")] if fn.endswith("l") else [json.load(open(fn, encoding="utf-8"))]
        rs.sort(key=lambda r: -r["fitness"])
        for r in rs[:n]:
            t = time.time(); c, A, b = cert(r); show(f"{os.path.basename(fn)} [{time.time()-t:.0f}s]", r, c)

"""Run the referee's empirical gate (imported read-only) on many candidates in parallel processes and list pass/fail.
usage: empgate.py nproc nmax prefix_or_file...     prints one line per candidate, best fitness first"""
import sys, os
sys.dont_write_bytecode = True
ROOT = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")); sys.path.insert(0, ROOT)
from concurrent.futures import ProcessPoolExecutor
from simpl import load
def run(r):
    from referee.oracle import verify_empirical_odes_mp, verify_empirical_bbm_pde
    o = verify_empirical_odes_mp(r["A"], r["b"], expected_q=r["q"], dps=50); p = verify_empirical_bbm_pde(r["A"], r["b"], expected_q=r["q"])
    bad = []
    for k, v in o["systems"].items():
        if not v["passed"]: bad.append(k + " local " + "/".join("%.2f" % z for z in v["local_slopes"]) + " global " + "/".join("%.2f" % z for z in v["global_slopes"]))
    if not p["passed"]: bad.append("BBM " + "/".join("%.2f" % z for z in p["global_slopes"]))
    return bool(o["passed"] and p["passed"]), "; ".join(bad)
if __name__ == "__main__":
    import json
    n, m = int(sys.argv[1]), int(sys.argv[2]); R = []
    for fn in sys.argv[3:]: R += load(fn)
    R.sort(key=lambda r: -r["fitness"]); R = R[:m]; good = []
    with ProcessPoolExecutor(n) as ex:
        for r, (ok, why) in zip(R, ex.map(run, R)):
            print("%s PEP(%d,%d,%d) fit %.3f maxc %.3f I/s %.4f  %s" % ("PASS" if ok else "fail", r["s"], r["p"], r["q"], r["fitness"], r["max_coeff"], r["I_stab_per_s"], why), flush=True)
            if ok: good.append(r)
    print("%d of %d pass the empirical gate" % (len(good), len(R)))
    if good:
        out = "build/emp_pass_%d_%d_%d.jsonl" % (good[0]["s"], good[0]["p"], good[0]["q"])
        with open(out, "w", newline="\n") as g:
            for r in good: g.write(json.dumps(r) + "\n")
        print("written", out)

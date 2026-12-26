"""Best near points of the targets WITHOUT an exact solution -> results/raw/cpp_pep/near_misses.jsonl  ("exact": false; residuals measured by the referee at 80 digits)."""
import glob, json, os, sys
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.normpath(os.path.join(HERE, "..", "..")); sys.path.insert(0, HERE); sys.path.insert(0, ROOT)
from concurrent.futures import ProcessPoolExecutor
def run(a):
    s, p, q, w, src = a
    from referee.oracle import evaluate_bseries_mpmath
    n = s * (s - 1) // 2; k = 0; A = [["0"] * s for _ in range(s)]
    for i in range(s):
        for j in range(i): A[i][j] = w[k]; k += 1
    b = w[n:]; e = evaluate_bseries_mpmath(A, b, max_order=8, dps=80)
    cl = max(e["classical_max_by_order"][r] for r in range(1, p + 1)); pe = max(e["pep_max_by_order"][r] for r in range(1, q + 1))
    c = [sum(float(v) for v in row) for row in A]; gap = min([abs(c[i] - c[j]) for i in range(s) for j in range(i)])
    return dict(s=s, p=p, q=q, exact=False, note="near point, NOT a solution of the order conditions", res_max=max(cl, pe), referee_max_classical_residual=cl, referee_max_pep_residual=pe,
                max_coeff=max(e["max_abs_A"], e["max_abs_b"]), I_stab_per_s=e["stability"]["I_stab_per_stage"], smallest_node_gap=gap, source=src, A=A, b=b)
if __name__ == "__main__":
    jobs = []
    for t in sys.argv[2:]:
        s, p, q = map(int, t.split("_")); L = []
        for f in glob.glob(os.path.join(HERE, "**", "near_%s*" % t), recursive=True) + glob.glob(os.path.join(HERE, "**", "keep_near_%s*" % t), recursive=True):
            if not os.path.isfile(f): continue
            for l in open(f, errors="replace"):
                w = l.split()
                if len(w) >= 1 + s * (s + 1) // 2:
                    try: L.append((float(w[0]), w[1 : 1 + s * (s + 1) // 2], os.path.relpath(f, HERE).replace("\\", "/")))
                    except ValueError: pass
        L.sort(key=lambda z: z[0]); jobs += [(s, p, q, w, f) for _, w, f in L[: int(sys.argv[1])]]
    with ProcessPoolExecutor(20) as ex: R = list(ex.map(run, jobs))
    with open(os.path.join(ROOT, "results", "raw", "cpp_pep", "near_misses.jsonl"), "w", newline="\n") as g:
        for r in sorted(R, key=lambda r: (r["s"], r["p"], r["q"], r["res_max"])): g.write(json.dumps(r) + "\n")
    for t in sys.argv[2:]:
        k = [r for r in R if "%d_%d_%d" % (r["s"], r["p"], r["q"]) == t]
        if k: b = min(k, key=lambda r: r["res_max"]); print("%s: %d near points, smallest res_max %.2e (max coeff %.1f, node gap %.1e)" % (t, len(k), b["res_max"], b["max_coeff"], b["smallest_node_gap"]))
        else: print(t, "no file")

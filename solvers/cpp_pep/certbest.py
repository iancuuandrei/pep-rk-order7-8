"""Run the full locked-referee gate (certify_candidate: 80 digits <= 1e-30 + 3 Hamiltonian systems + BBM) on the best exported methods, in parallel.
usage: certbest.py nproc K S_P_Q[=n] ...    n (default K) candidates per target: best fitness of every arena cell, then best clean I/s, then fitness order
Writes results/raw/cpp_pep/referee_checks.jsonl (one line per tested file) and adds "referee_certified" to the tested single JSONs."""
import json, os, sys, time
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.normpath(os.path.join(HERE, "..", "..")); sys.path.insert(0, HERE); sys.path.insert(0, ROOT)
from concurrent.futures import ProcessPoolExecutor
from finalexport import OUT, name, text, cell
def key(r): return json.dumps(r["A"]) + json.dumps(r["b"])
def cert(r):
    from referee.oracle import certify_candidate
    c = certify_candidate(r["A"], r["b"], target_p=r["p"], target_q=r["q"], tol_cert=1e-30, dps=80, run_empirical=True)
    bad = []
    if c["empirical_odes"]:
        for k, v in c["empirical_odes"]["systems"].items():
            if not v["passed"]: bad.append(k + " local " + "/".join("%.2f" % z for z in v["local_slopes"]) + " global " + "/".join("%.2f" % z for z in v["global_slopes"]))
        if not c["empirical_bbm"]["passed"]: bad.append("BBM " + "/".join("%.2f" % z for z in c["empirical_bbm"]["global_slopes"]))
    return dict(certified=c["certified"], algebraic=c["algebraic_passed"], p=c["certified_p"], q=c["certified_q"], cl=float(c["max_classical_residual"]), pep=float(c["max_pep_residual"]),
                I_stab_per_s=c["stability"]["I_stab_per_stage"], max_coeff=max(c["max_abs_A"], c["max_abs_b"]), failed="; ".join(bad))
if __name__ == "__main__":
    from referee.oracle import verify_lock
    print("verify_lock:", verify_lock()); n, K = int(sys.argv[1]), int(sys.argv[2]); jobs = []
    log = os.path.join(OUT, "referee_checks.jsonl"); done = {}
    if os.path.exists(log):
        for l in open(log): z = json.loads(l); done[z["file"]] = z
    import glob
    path = {}
    for f in glob.glob(os.path.join(OUT, "PEP_*.json")): path[key(json.load(open(f, encoding="utf-8")))] = os.path.basename(f)
    fname = lambda r: path.get(key(r)) or name(r)
    for a in sys.argv[3:]:
        t, _, k = a.partition("="); k = int(k or K); R = [json.loads(l) for l in open(os.path.join(OUT, "all_PEP_%s.jsonl" % t))]
        best, pick = {}, []
        for r in R: best.setdefault(cell(r), r)
        clean = sorted([r for r in R if r["max_coeff"] <= 5], key=lambda r: -r["I_stab_per_s"])
        for r in list(best.values()) + clean[: max(2, k // 4)] + sorted(R, key=lambda r: r["max_coeff"])[: max(1, k // 6)] + R:
            if len(pick) >= k: break
            if fname(r) not in done and r not in pick: pick.append(r)
        jobs += pick
    t0 = time.time()
    with ProcessPoolExecutor(n) as ex, open(log, "a", newline="\n") as f:
        for r, c in zip(jobs, ex.map(cert, jobs)):
            fn = fname(r); z = dict(file=fn, s=r["s"], fitness=r["fitness"], **c); f.write(json.dumps(z) + "\n"); f.flush()
            r["referee_certified"] = c["certified"]; r["referee_empirical_failures"] = c["failed"]
            with open(os.path.join(OUT, fn), "w", newline="\n") as g: g.write(text(r))
            print("%s %s PEP(%d,%d,%d) I/s %.4f maxc %.4f fit %.3f res %.1e/%.1e %s" % ("CERTIFIED" if c["certified"] else "rejected ", fn, r["s"], c["p"], c["q"], c["I_stab_per_s"], c["max_coeff"], r["fitness"], c["cl"], c["pep"], c["failed"]), flush=True)
    print("%.0f s" % (time.time() - t0))

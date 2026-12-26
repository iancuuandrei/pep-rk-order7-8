"""Final export: every record is re-measured with the LOCKED referee (imported read-only) before it is written.

  * sources: pool/, build/gpool/, build/man/ (sol_S_P_Q*.jsonl) and the files already in results/raw/cpp_pep
  * distinct = the arena's novelty rule: RMS distance > 1e-3 on (sorted c, sorted b, I_stab/s, log10 leading PEP error)
  * order label, I_stab/s, max|A,b|, leading errors and fitness come from referee.oracle / the formula of arena/archive.py
    (order = largest p with all classical residuals <= 1e-30 at 80 digits; "almost p+1" records are re-polished at p+1 or dropped)
  * output: one JSON per selected solution, plus all_PEP_S_P_Q.jsonl with every distinct one
usage: finalexport.py nproc nbest [S_P_Q=N ...]        N = cap of evaluated records for a (huge) extra family
"""
import glob, hashlib, json, math, os, sys
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, HERE); sys.path.insert(0, ROOT)
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
import numpy as np
OUT = os.path.join(ROOT, "results", "raw", "cpp_pep")

def feat(r):
    A = np.array([[float(v) for v in row] for row in r["A"]]); b = np.array([float(v) for v in r["b"]])
    return np.concatenate([np.sort(A.sum(1)), np.sort(b), [r["I_stab_per_s"], math.log10(max(r["leading_pep_err"], 1e-16))]])
def distinct(recs, tol=1e-3):
    recs = sorted(recs, key=lambda r: -r["fitness"]); keep, F = [], np.zeros((len(recs), 2 * recs[0]["s"] + 2))
    for r in recs:
        f = feat(r)
        if keep and np.sqrt(((F[: len(keep)] - f) ** 2).mean(1)).min() < tol: continue
        F[len(keep)] = f; keep.append(r)
    return keep
def fitness(i, mc, ep, ec):
    return 4 * min(i, 1.0) - 2.5 * math.log10(max(mc, 1.0)) - 0.8 * math.log10(max(ep, 1e-16)) - 0.4 * math.log10(max(ec, 1e-16))
def measure(r):
    """referee values; None if the record is not an exact method of the order it is labelled with"""
    from referee.oracle import evaluate_bseries_mpmath, detect_orders
    from arena.polisher import polish_candidate_mp
    r = dict(r); e = evaluate_bseries_mpmath(r["A"], r["b"], max_order=8, dps=80); note = ""
    p, q = detect_orders(e, tol=1e-30)
    if p < q and e["classical_max_by_order"][p + 1] < 1e-8:            # belongs to order p+1
        try: z = polish_candidate_mp(r["A"], r["b"], p=p + 1, q=q, max_iter=30, target_tol=1e-45, dps=60)
        except Exception as ex: return None, "almost p+1, polish failed: %s" % ex
        import mpmath as mp
        with mp.workdps(60): r["A"], r["b"] = [[mp.nstr(mp.mpf(str(v)), 40) for v in row] for row in z["A"]], [mp.nstr(mp.mpf(str(v)), 40) for v in z["b"]]
        e = evaluate_bseries_mpmath(r["A"], r["b"], max_order=8, dps=80); p2, q2 = detect_orders(e, tol=1e-30)
        if p2 <= p or q2 < q: return None, "almost p+1, no convergence at p+1"
        p, q, note = p2, q2, "raised"; r["strategy"] += "+order-raise"; r["solution_manifold_dim"] = -1
    if q < r["q"] or p < 2: return None, "residual above 1e-30: detected PEP(%d,%d,%d)" % (r["s"], p, q)
    cl = max(e["classical_max_by_order"][k] for k in range(1, p + 1)); pe = max(e["pep_max_by_order"][k] for k in range(1, q + 1))
    mc = max(e["max_abs_A"], e["max_abs_b"]); i = e["stability"]["I_stab_per_stage"]
    ep = e["pep_l2_by_order"][q + 1] if q < 8 else 1.0; ec = e["classical_l2_by_order"][p + 1] if p < 8 else 1.0
    if note == "" and p != r["p"]: note = "relabelled"
    r.update(p=p, q=q, res_max=max(cl, pe) if note == "raised" else max(cl, pe, r["res_max"] if r["p"] == p else 0), max_coeff=mc, I_stab_per_s=i, I_stab=i * r["s"],
             leading_pep_err=ep, leading_classical_err=ec, fitness=fitness(i, mc, ep, ec), referee_max_classical_residual=cl, referee_max_pep_residual=pe)
    if note == "raised": r["res_l2"] = math.sqrt(sum(e["classical_l2_by_order"][k] ** 2 for k in range(1, p + 1)) + sum(e["pep_l2_by_order"][k] ** 2 for k in range(1, q + 1)))
    if r["s"] == 10 and "aux" in r["strategy"]: r["solution_manifold_dim"] = {4: 4, 5: 3}.get(p, -1)   # raw Jacobian over-counts at these double roots
    return r, note
def name(r): return "PEP_%d_%d_%d_cpp_%s.json" % (r["s"], r["p"], r["q"], hashlib.sha1((json.dumps(r["A"]) + json.dumps(r["b"])).encode()).hexdigest()[:10])
def text(r):
    head = {k: v for k, v in r.items() if k not in ("A", "b", "_old")}
    t = json.dumps(head, indent=2)[:-2] + ',\n  "A": [\n' + ",\n".join("    " + json.dumps(row) for row in r["A"]) + '\n  ],\n  "b": ' + json.dumps(r["b"]) + "\n}\n"
    json.loads(t); return t
def dump(r):
    p = os.path.join(OUT, name(r))
    with open(p + ".tmp", "w", newline="\n") as f: f.write(text(r))
    os.replace(p + ".tmp", p)
def tidy(known=()):
    """one file per method: a path that was already reported (known) keeps its name; files whose name shows the wrong order move to build/raw_mislabelled"""
    from collections import defaultdict
    g = defaultdict(list); moved = relab = 0; bad = os.path.join(HERE, "build", "raw_mislabelled"); dup = os.path.join(HERE, "build", "raw_duplicates")
    os.makedirs(bad, exist_ok=True); os.makedirs(dup, exist_ok=True)
    for f in glob.glob(os.path.join(OUT, "PEP_*.json")):
        r = json.load(open(f, encoding="utf-8")); g[json.dumps(r["A"]) + json.dumps(r["b"])].append((os.path.basename(f), r))
    for v in g.values():
        new = [(f, r) for f, r in v if "referee_max_pep_residual" in r]; assert new, v[0][0]
        r = new[0][1]; pre = "PEP_%d_%d_%d_" % (r["s"], r["p"], r["q"])
        good = [f for f, _ in v if f.startswith(pre)]; keep = ([f for f in good if f in known] + good)[0]
        for f, _ in v:
            if f == keep: continue
            wrong = not f.startswith(pre); os.replace(os.path.join(OUT, f), os.path.join(bad if wrong else dup, f)); relab += wrong; moved += not wrong
            if wrong: print("  relabelled: %s -> %s" % (f, keep))
        with open(os.path.join(OUT, keep), "w", newline="\n") as h: h.write(text(r))
    print("tidy: %d methods, %d duplicate files moved to build/raw_duplicates, %d mislabelled files moved to build/raw_mislabelled" % (len(g), moved, relab))
def cell(r): i, c = r["I_stab_per_s"], r["max_coeff"]; return (i <= 1e-6, i < .2, i < .45, c <= 3, c <= 10, c <= 30)

if __name__ == "__main__":
    from simpl import load
    from collections import Counter, defaultdict
    from referee.oracle import verify_lock
    assert verify_lock(), "referee lock"
    if sys.argv[1] == "tidy": tidy({os.path.basename(f) for f in glob.glob(os.path.join(HERE, "build", "raw_backup_before_final", "*.json"))}); sys.exit()
    nproc, nbest = int(sys.argv[1]), int(sys.argv[2]); caps = dict(a.split("=") for a in sys.argv[3:])
    old = []
    for f in glob.glob(os.path.join(OUT, "PEP_*.json")):
        r = json.load(open(f, encoding="utf-8")); r["_old"] = os.path.basename(f); old.append(r)
    src = defaultdict(list)
    for d in ("pool", "build/gpool", "build/man"):
        for f in glob.glob(os.path.join(HERE, d, "sol_*.jsonl")):
            if os.path.getsize(f): src[os.path.basename(f)[4:].split(".")[0]] += load(f)
    todo = []
    for t in sorted(src):
        if not src[t]: continue
        k = distinct(src[t]); n = len(k)
        if t in caps and n > int(caps[t]):
            best = {}
            for r in k: best.setdefault(cell(r), r)
            ids = {id(r) for r in best.values()}; m = int(caps[t]); k = k[:m] + [r for r in k[m:] if id(r) in ids]
        print("%s: %d records, %d distinct, %d to be measured" % (t, len(src[t]), n, len(k)), flush=True); todo += k
    print("existing files:", len(old), flush=True)
    with ProcessPoolExecutor(nproc) as ex: res = list(ex.map(measure, old + todo, chunksize=4))
    ob, nb = res[: len(old)], res[len(old):]
    why = Counter(); by = defaultdict(list)
    for r0, (r, note) in zip(old, ob):                                            # refresh my existing files
        if r is None: print("EXISTING FILE NOT EXACT:", r0["_old"], note); continue
        if abs(r["I_stab_per_s"] - r0["I_stab_per_s"]) > 1e-6 or note: print("existing %s: I/s %.4f -> %.4f %s PEP(%d,%d,%d)" % (r0["_old"], r0["I_stab_per_s"], r["I_stab_per_s"], note, r["s"], r["p"], r["q"]))
        r["_keep"] = r0["_old"]; by["%d_%d_%d" % (r["s"], r["p"], r["q"])].append(r)
    for r0, (r, note) in zip(todo, nb):
        why[(("%d_%d_%d" % (r0["s"], r0["p"], r0["q"])), note.split(":")[0] if r is None else note or "ok")] += 1
        if r is not None: by["%d_%d_%d" % (r["s"], r["p"], r["q"])].append(r)
    for k, n in sorted(why.items()): print("  ", k, n)
    for t in sorted(by):
        A = by[t]; pinned = [r for r in A if "_keep" in r]; rest = [r for r in A if "_keep" not in r]
        k = distinct(A)
        with open(os.path.join(OUT, "all_PEP_%s.jsonl.tmp" % t), "w", newline="\n") as f:
            for r in k: f.write(json.dumps({a: b for a, b in r.items() if a[0] != "_"}) + "\n")
        os.replace(os.path.join(OUT, "all_PEP_%s.jsonl.tmp" % t), os.path.join(OUT, "all_PEP_%s.jsonl" % t))
        best = {}
        for r in k: best.setdefault(cell(r), r)
        ids = {id(r) for r in best.values()}; order = {id(r): i for i, r in enumerate(k)}
        extra = sorted(k, key=lambda r: -r["I_stab_per_s"])[:15] + sorted(k, key=lambda r: r["max_coeff"])[:15]
        ids |= {id(r) for r in extra}
        sel = [r for i, r in enumerate(k) if i < nbest or id(r) in ids]
        for r in pinned:                                                          # keep the path of files that were already reported
            fn = r.pop("_keep")
            if r not in sel: sel.append(r)
        for r in sel: r.pop("_keep", None)
        with ThreadPoolExecutor(16) as ex: list(ex.map(dump, sel))
        s = [r for r in k if r["max_coeff"] <= 5 and r["I_stab_per_s"] >= 0.40]
        print("%s: %d distinct -> all_PEP_%s.jsonl, %d single JSONs | clean&stable (<=5, >=0.40): %d | best I/s %.4f (maxc %.3f) | min maxc %.4f | best fitness %.3f (I/s %.4f maxc %.3f Epep %.1e Ecl %.1e)" % (
            t, len(k), t, len(sel), len(s), *(lambda z: (z["I_stab_per_s"], z["max_coeff"]))(max(k, key=lambda r: r["I_stab_per_s"])), min(r["max_coeff"] for r in k),
            *(lambda z: (z["fitness"], z["I_stab_per_s"], z["max_coeff"], z["leading_pep_err"], z["leading_classical_err"]))(k[0])), flush=True)

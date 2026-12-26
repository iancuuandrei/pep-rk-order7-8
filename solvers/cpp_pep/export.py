"""Split pool/sol_S_P_Q.jsonl into one JSON per distinct solution in results/raw/cpp_pep (native Windows I/O, threaded).

usage: export.py [--cap S_P_Q=N ...] [S_P_Q ...]
Distinct = RMS distance > 1e-3 on (sorted c, sorted b), the same rule as the solver, applied across all runs.
"""
import glob, hashlib, json, os, sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
sys.dont_write_bytecode = True
from simpl import load

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.normpath(os.path.join(HERE, "..", "..", "results", "raw", "cpp_pep"))
os.makedirs(OUT, exist_ok=True)

def feat(r):
    A = np.array([[float(v) for v in row] for row in r["A"]]); b = np.array([float(v) for v in r["b"]])
    return np.concatenate([np.sort(A.sum(1)), np.sort(b)])
def name(r):
    h = hashlib.sha1((json.dumps(r["A"]) + json.dumps(r["b"])).encode()).hexdigest()[:10]
    return f"PEP_{r['s']}_{r['p']}_{r['q']}_cpp_{h}.json"
def dump(r):
    p = os.path.join(OUT, name(r))
    if os.path.exists(p): return 0
    A = ",\n".join("    " + json.dumps(row) for row in r["A"])
    head = {k: v for k, v in r.items() if k not in ("A", "b")}
    txt = json.dumps(head, indent=2)[:-2] + ',\n  "A": [\n' + A + '\n  ],\n  "b": ' + json.dumps(r["b"]) + "\n}\n"
    json.loads(txt)
    with open(p + ".tmp", "w", newline="\n") as f: f.write(txt)
    os.replace(p + ".tmp", p)
    return 1
def main():
    caps, sel, a = {}, [], sys.argv[1:]
    while a:
        k = a.pop(0)
        if k == "--cap": t, n = a.pop(0).split("="); caps[t] = int(n)
        else: sel.append(k)
    targets = sorted({os.path.basename(f)[4:].split(".")[0] for f in glob.glob(os.path.join(HERE, "pool", "sol_*.jsonl"))})
    for t in targets:
        if sel and t not in sel: continue
        recs = load(os.path.join(HERE, "pool", "sol_" + t))
        recs.sort(key=lambda r: -r["fitness"])
        keep, F = [], np.zeros((len(recs), 2 * recs[0]["s"] if recs else 0))
        for r in recs:
            f = feat(r)
            if keep and np.sqrt(((F[: len(keep)] - f) ** 2).mean(1)).min() < 1e-3: continue
            F[len(keep)] = f; keep.append(r)
        sel_r = keep
        if t in caps and len(keep) > caps[t]:                        # best by fitness + best of every map cell
            cell = {}
            for r in keep:
                i, c = r["I_stab_per_s"], r["max_coeff"]
                cell.setdefault((i <= 1e-6, i < .2, i < .45, c <= 3, c <= 10, c <= 30), r)
            ids = {id(r) for r in cell.values()}
            sel_r = keep[: caps[t]] + [r for r in keep[caps[t]:] if id(r) in ids]
        with ThreadPoolExecutor(32) as ex: n = sum(ex.map(dump, sel_r))
        print(f"{t}: {len(recs)} records, {len(keep)} distinct, {len(sel_r)} selected, {n} new files", flush=True)
main()

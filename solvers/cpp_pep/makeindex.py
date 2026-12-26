"""Integrity check of results/raw/cpp_pep and index.tsv (every saved candidate path with its referee values)."""
import glob, json, os, re, sys
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.normpath(os.path.join(HERE, "..", "..")); OUT = os.path.join(ROOT, "results", "raw", "cpp_pep"); sys.path.insert(0, ROOT)
need = {"s", "p", "q", "strategy", "res_max", "res_l2", "max_coeff", "I_stab_per_s", "A", "b"}
chk = {z["file"]: z for z in map(json.loads, open(os.path.join(OUT, "referee_checks.jsonl")))}
rows, bad, seen = [], [], set()
for f in glob.glob(os.path.join(OUT, "PEP_*.json")):
    n = os.path.basename(f); r = json.load(open(f, encoding="utf-8")); s = r["s"]
    if need - r.keys(): bad.append((n, "missing", need - r.keys()))
    if tuple(map(int, re.match(r"PEP_(\d+)_(\d+)_(\d+)_", n).groups())) != (s, r["p"], r["q"]): bad.append((n, "label"))
    if not r["res_max"] < 1e-30: bad.append((n, "res", r["res_max"]))
    A = [[float(v) for v in row] for row in r["A"]]; b = [float(v) for v in r["b"]]
    if len(A) != s or len(b) != s or any(A[i][j] != 0 for i in range(s) for j in range(i, s)): bad.append((n, "shape / not explicit"))
    if abs(max(max(abs(v) for row in A for v in row), max(map(abs, b))) - r["max_coeff"]) > 1e-9 * r["max_coeff"]: bad.append((n, "max_coeff"))
    k = json.dumps(r["A"]) + json.dumps(r["b"])
    if k in seen: bad.append((n, "duplicate"))
    seen.add(k); c = chk.get(n)
    if c and bool(r.get("referee_certified")) != c["certified"]: bad.append((n, "gate flag"))
    rows.append((s, r["p"], r["q"], -r["fitness"], n, r, "certified" if c and c["certified"] else "failed: " + c["failed"] if c else "not run"))
rows.sort(key=lambda z: z[:5])
with open(os.path.join(OUT, "index.tsv"), "w", newline="\n") as g:
    g.write("s\tp\tq\tI_stab_per_s\tmax_coeff\tfitness\tleading_pep_err\tleading_classical_err\tres_max\treferee_gate\tpath\n")
    for s, p, q, _, n, r, st in rows:
        g.write("%d\t%d\t%d\t%.6f\t%.6f\t%.4f\t%.3e\t%.3e\t%.1e\t%s\t%s\n" % (s, p, q, r["I_stab_per_s"], r["max_coeff"], r["fitness"], r["leading_pep_err"], r["leading_classical_err"], r["res_max"], st, os.path.join(OUT, n)))
with open(os.path.join(OUT, "relabelled.tsv"), "w", newline="\n") as g:
    g.write("old_name\tnew_name\n")
    for l in open(os.path.join(HERE, "logs", "tidy.log")):
        if "relabelled:" in l: a, b = l.split("relabelled:")[1].split("->"); g.write(a.strip() + "\t" + b.strip() + "\n")
from collections import Counter
print(len(rows), "single files;", len(bad), "problems", bad[:10]); print("gate:", Counter(z[6].split(":")[0] for z in rows))
from referee.oracle import verify_lock
print("verify_lock:", verify_lock())

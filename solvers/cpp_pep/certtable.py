"""Summary of results/raw/cpp_pep: distinct solutions per target, gate results, best certified methods (referee values only)."""
import json, glob, os, sys
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.normpath(os.path.join(HERE, "..", "..", "results", "raw", "cpp_pep"))
Z = [json.loads(l) for l in open(os.path.join(OUT, "referee_checks.jsonl"))]; T = {}
for z in Z: T.setdefault("%d_%d_%d" % (z["s"], z["p"], z["q"]), {})[z["file"]] = z
for f in sorted(glob.glob(os.path.join(OUT, "all_PEP_*.jsonl")), key=lambda f: [int(v) for v in os.path.basename(f)[8:-6].split("_")]):
    t = os.path.basename(f)[8:-6]; R = [json.loads(l) for l in open(f)]; z = list(T.get(t, {}).values()); c = [v for v in z if v["certified"]]
    alg = sum(v["algebraic"] for v in z); st = [r for r in R if r["max_coeff"] <= 5 and r["I_stab_per_s"] >= .4]
    print("PEP(%s): %d distinct, clean&stable %d | gate: %d tested, %d algebraic ok, %d certified, clean&stable certified %d" % (t.replace("_", ","), len(R), len(st), len(z), alg, len(c), sum(v["max_coeff"] <= 5 and v["I_stab_per_s"] >= .4 for v in c)))
    show = lambda tag, v: print("     %-26s %s  I/s %.4f  max %.4f  fit %.3f  res %.1e" % (tag, v["file"], v["I_stab_per_s"], v["max_coeff"], v["fitness"], max(v["cl"], v["pep"])))
    if c:
        for i, v in enumerate(sorted(c, key=lambda v: -v["fitness"])[:3]): show("fitness #%d" % (i + 1), v)
        k = [v for v in c if v["max_coeff"] <= 5]
        if k: show("best I/s, max<=5", max(k, key=lambda v: v["I_stab_per_s"]))
        show("smallest max|A,b|", min(c, key=lambda v: v["max_coeff"]))

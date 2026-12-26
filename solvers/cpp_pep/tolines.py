"""JSONL solutions -> '<res> x...' lines (36-digit strings) for modpol / dblsvd / relsearch.   tolines.py out in1.jsonl ..."""
import sys, json
from simpl import ok
n = 0
with open(sys.argv[1], "w", newline="\n") as g:
    for fn in sys.argv[2:]:
        for l in open(fn, encoding="utf-8"):
            try: r = json.loads(l)
            except ValueError: continue
            if not ok(r): continue
            s = r["s"]; g.write(" ".join(["%.3e" % r["res_max"]] + [r["A"][i][j] for i in range(s) for j in range(i)] + r["b"]) + "\n"); n += 1
print(n, "points")

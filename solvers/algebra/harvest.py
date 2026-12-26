"""
Rank the double-precision hits that are already on disk by the arena fitness (no search, evaluation only).

    python harvest.py --q 8 --p 4 --s 10 --top 6 --out logs/best_1048.jsonl logs/min4_1048.jsonl ...
"""
import argparse
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from arena.archive import composite_fitness  # noqa: E402
from referee.oracle import evaluate_bseries_mpmath  # noqa: E402


def one(z):
    s, p, q, x = z["s"], z["p"], z["q"], z["x"]
    A = [[x[i * (i - 1) // 2 + j] if j < i else 0.0 for j in range(s)] for i in range(s)]
    b = x[s * (s - 1) // 2 : s * (s - 1) // 2 + s]
    ev = evaluate_bseries_mpmath(A, b, max_order=8, dps=30)
    res = max([ev["classical_max_by_order"][r] for r in range(1, p + 1)] + [ev["pep_max_by_order"][r] for r in range(1, q + 1)])
    st = ev["stability"]
    cert = {"stability": st, "max_abs_A": ev["max_abs_A"], "max_abs_b": ev["max_abs_b"],
            "leading_pep_err_norm": ev["pep_l2_by_order"].get(q + 1), "leading_classical_err_norm": ev["classical_l2_by_order"].get(p + 1)}
    return dict(fit=composite_fitness(cert), res=res, max=max(ev["max_abs_A"], ev["max_abs_b"]), Is=st["I_stab_per_stage"], bmin=min(b), c=[sum(r) for r in A])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("files", nargs="+")
    ap.add_argument("--s", type=int)
    ap.add_argument("--p", type=int)
    ap.add_argument("--q", type=int)
    ap.add_argument("--top", type=int, default=5)
    ap.add_argument("--limit", type=int, default=3000)
    ap.add_argument("--maxc", type=float, default=6)
    ap.add_argument("--out", default="")
    a = ap.parse_args()
    H = []
    for f in a.files:
        for l in open(f):
            if l.strip():
                z = json.loads(l)
                if z["s"] == a.s and z["q"] == a.q and z["p"] >= a.p and z["max"] < a.maxc:
                    z["x"] = [float(v) for v in z["x"]]
                    H.append(z)
    H.sort(key=lambda z: z["max"])
    n0 = len(H)
    H = H[: a.limit]
    with ProcessPoolExecutor(14) as ex:
        R = list(ex.map(one, H, chunksize=8))
    I = [i for i in sorted(range(len(H)), key=lambda i: -R[i]["fit"]) if R[i]["res"] < 1e-9]
    print(f"PEP({a.s},{a.p},{a.q}): {n0} stored hits with max<{a.maxc}, {len(H)} evaluated, {len(I)} with referee residual <1e-9")
    for i in I[: a.top]:
        r = R[i]
        print(f"   fitness {r['fit']:.3f}  max {r['max']:.3f}  I/s {r['Is']:.3f}  min b {r['bmin']:.3f}  res {r['res']:.0e}  c={[round(v, 3) for v in r['c']]}")
    J = sorted(I, key=lambda i: R[i]["max"])
    if J:
        print("   smallest max:", round(R[J[0]]["max"], 4), " largest I/s with max<2:", max([round(R[i]["Is"], 4) for i in I if R[i]["max"] < 2] or [None], key=lambda v: v or 0),
              " all b>=0:", sum(R[i]["bmin"] > -1e-12 for i in I))
    if a.out:
        with open(a.out, "w") as fo:
            for i in I[: a.top]:
                fo.write(json.dumps(H[i], separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main()

"""
From stored hits: bank (a) the best arena fitness, (b) the smallest max coefficient, (c) the smallest max coefficient
with all b_i >= 0, (d) the largest I_stab/s with max < 2.5.  Every pick is polished to 1e-58 and passes through the official gate.

    python bank_best.py --s 8 --p 4 --q 7 --maxc 3 file.jsonl ...
"""
import argparse
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from solvers.algebra.bank import save_candidate, to_tableau, verify_lock  # noqa: E402
from solvers.algebra.bank_reg import polish_chord  # noqa: E402
from solvers.algebra.harvest import one  # noqa: E402

OUT = HERE.parents[1] / "results" / "raw" / "algebra"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("files", nargs="+")
    ap.add_argument("--s", type=int)
    ap.add_argument("--p", type=int)
    ap.add_argument("--q", type=int)
    ap.add_argument("--maxc", type=float, default=3)
    a = ap.parse_args()
    assert verify_lock()
    s, p, q, nA = a.s, a.p, a.q, a.s * (a.s - 1) // 2
    H = []
    for f in a.files:
        for l in open(f):
            if l.strip():
                z = json.loads(l)
                if z["s"] == s and z["q"] == q and z["p"] >= p and z["max"] < a.maxc:
                    z["x"] = [float(v) for v in z["x"]]
                    H.append(z)
    with ProcessPoolExecutor(14) as ex:
        R = list(ex.map(one, H, chunksize=8))
    ok = [i for i in range(len(H)) if R[i]["res"] < 1e-9]
    lab = [("fitness", lambda i: -R[i]["fit"], ok),
           ("smallmax", lambda i: R[i]["max"], ok),
           ("posweights", lambda i: R[i]["max"], [i for i in ok if R[i]["bmin"] > -1e-10]),
           ("stability", lambda i: -R[i]["Is"], [i for i in ok if R[i]["max"] < 2.5])]
    old = [sorted(float(v) for v in json.load(open(f))["b"]) for f in OUT.glob(f"PEP_{s}_*_{q}_*.json")]
    for name, key, S in lab:
        for i in sorted(S, key=key)[:4]:
            x = H[i]["x"]
            fp = sorted(x[nA : nA + s])
            if any(np.abs(np.array(fp) - np.array(o)).max() < 1e-5 for o in old):
                print(f"  {name}: already banked (max {R[i]['max']:.3f}, I/s {R[i]['Is']:.3f})")
                break
            k3 = max([abs(x[nA + 2])] + [abs(x[r * (r - 1) // 2 + 1]) for r in range(3, s)]) < 1e-8
            st = "c2+b2+d1+ai2+b3" if k3 else "c2+b2+d1"
            kpi = 5 if q == 8 else 4
            z, rm, nul, hist, sv = polish_chord(x, s, p, q, st, kpi)
            if rm > 1e-50:
                print(f"  {name}: polish stalled at {rm:.1e} {hist}")
                continue
            A, b = to_tableau(z, s)
            rec, f = save_candidate(A, b, p, q, f"C2D1_kernel{3 if k3 else 2}_{name}", empirical=True, extra={"structure": st, "family_dim": None, "kpi": kpi})
            old.append(fp)
            print(f"  {name}: {f.name} res={rec['res_max']:.1e} max={rec['max_coeff']:.3f} I/s={rec['I_stab_per_s']:.3f} min b={min(float(v) for v in b):.3f} orders={rec['referee_orders_tol1e-30']} cert={rec.get('certified_full')} log10res={hist}")
            break
    print("lock intact:", verify_lock())


if __name__ == "__main__":
    main()

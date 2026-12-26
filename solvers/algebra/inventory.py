"""
Re-certify every candidate of this island from its STORED strings and build the inventory table.

For each results/raw/algebra/*.json:
  * official gate  referee.oracle.certify_candidate (algebraic, 80 digits, tol 1e-30, + empirical ODE/BBM slopes)
  * structure residuals (deformed C(2)+D(1) or classical C(2)+D(1)), node range, sign of b
  * family dimension: tangent dimension of the regularised system from logs/true_dim.txt (true_dim.py); two methods are special points of
    their families, there the value comes from logs/special_points.txt (tmp/special_points.py, report section 10.3)

    python inventory.py [--procs 8] [--fix-meta]
    python inventory.py --dims-only      (no new certification: only refresh family_dim and its note)
--fix-meta writes the certified dimension and the gate result into the metadata of my JSONs (A, b untouched).
Output: logs/inventory.json, logs/inventory.md
"""
import argparse
import json
import re
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import mpmath as mp

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from arena.archive import composite_fitness  # noqa: E402
from referee.oracle import certify_candidate, compute_exact_stability, detect_orders, evaluate_bseries_mpmath, verify_lock  # noqa: E402

HERE = Path(__file__).resolve().parent
OUT = ROOT / "results" / "raw" / "algebra"
# special points: (dimension of the family, dimension of the subfamily that true_dim.py sees)
SPECIAL = {"PEP_8_2_8_deformed_C2D1_reg_3cfe47a4c8.json": (2, 1), "PEP_10_4_8_C2D1_kernel3_general_own_9f25aea68b.json": (3, 2)}


def dim_note(name):
    mp75 = any(name in open(HERE / "logs" / f).read() for f in ("true_dim_mp.txt", "true_dim_mp_2.txt"))
    n = "dimension in (A,b) of the solution family (THEORY_REPORT.md, section 10.3): tangent dimension of the regularised system, 60-digit Jacobian, double-precision SVD (true_dim.py)"
    n += ", repeated with 75-digit pivoting (true_dim_mp.py)" if mp75 else ""
    if name in SPECIAL:
        n += f"; special point: span{{phi(tau), |tau|<=5}} is smaller here than at neighbouring members, the subfamily with that property has dimension {SPECIAL[name][1]}, the family itself {SPECIAL[name][0]} (tmp/special_points.py)"
    return n + "; for C2+D1 methods it includes the gauge c2; kappa=3 methods have one more gauge parameter c3 (Theorem 10) that is not counted"


def one(path):
    d = json.load(open(path))
    s, p, q = d["s"], d["p"], d["q"]
    ev = evaluate_bseries_mpmath(d["A"], d["b"], max_order=8, dps=80)
    orders = detect_orders(ev, tol=1e-30)
    res = max([ev["classical_max_by_order"][r] for r in range(1, p + 1)] + [max(ev["pep_max_by_order"][r], ev["pep_raw_max_by_order"][r]) for r in range(1, q + 1)])
    cert = certify_candidate(d["A"], d["b"], p, q, run_empirical=True)
    with mp.workdps(80):
        A = [[mp.mpf(v) for v in r] for r in d["A"]]
        b = [mp.mpf(v) for v in d["b"]]
        c = [mp.fsum(r) for r in A]
        Ac = [mp.fdot(A[i], c) for i in range(s)]
        Atb = [mp.fsum(b[i] * A[i][j] for i in range(s)) for j in range(s)]
        be = 1 / (2 * (1 - c[1])) if c[1] != 1 else mp.mpf(0)
        deg = lambda v: float(max(abs(x) for x in v))
        dC2 = deg([Ac[i] - be * c[i] * (c[i] - c[1]) for i in range(1, s)])
        dD1 = deg([Atb[j] + 2 * be * b[j] * (c[j] - c[s - 1]) for j in range(s)])
        C2 = deg([Ac[i] - c[i] ** 2 / 2 for i in range(2, s)])
        D1 = deg([Atb[j] - b[j] * (1 - c[j]) for j in range(s)])
        C2w = deg([Ac[i] - c[i] ** 2 / 2 for i in range(3, s)])
        kern3 = float(max([abs(b[2])] + [abs(A[i][1]) for i in range(3, s)]))
        mxA, mxb = float(max(abs(v) for r in A for v in r)), float(max(abs(v) for v in b))
        bmin = float(min(b))
        cc = [float(v) for v in c]
    if dC2 < 1e-30 and dD1 < 1e-30:
        cls = "deformed C2+D1"
    elif C2 < 1e-30 and D1 < 1e-30:
        cls = "C2+D1, kappa=3" if kern3 < 1e-30 else "C2+D1, kappa=2 (b3!=0)"
    elif C2w < 1e-30 and D1 < 1e-30 and float(max(abs(b[1]), abs(b[2]))) < 1e-30:
        cls = "C2+D1, kappa=3 (gauge c3)"
    else:
        cls = "none"
    try:
        fit = composite_fitness(cert)
    except Exception as ex:  # noqa: BLE001
        fit = None
    return dict(file=Path(path).name, s=s, p=p, q=q, orders=list(orders), res=res, max=max(mxA, mxb), Is=ev["stability"]["I_stab_per_stage"], Rs=ev["stability"]["R_stab_per_stage"],
                cls=cls, alg=cert["algebraic_passed"], emp=cert["empirical_passed"], cert=cert["certified"], fitness=fit, bmin=bmin, c=cc, stored_cert=d.get("certified_full"),
                parent=d.get("gauge_of"), strategy=d["strategy"], stored_dim=d.get("family_dim"), stored_res=d["res_max"], stored_max=d["max_coeff"], stored_Is=d["I_stab_per_s"])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--procs", type=int, default=8)
    ap.add_argument("--fix-meta", action="store_true")
    ap.add_argument("--dims-only", action="store_true")
    a = ap.parse_args()
    assert verify_lock(), "referee lock broken"
    files = sorted(str(f) for f in OUT.glob("*.json"))
    dims = {}
    for l in open(HERE / "logs" / "true_dim.txt"):
        m = re.match(r"(\S+\.json)\s.*dim\(A,b\) = (\d+)", l)
        if m:
            dims[m[1]] = int(m[2])
            if m[1] in SPECIAL:
                assert dims[m[1]] == SPECIAL[m[1]][1]
                dims[m[1]] = SPECIAL[m[1]][0]
    if a.dims_only:
        rows = json.load(open(HERE / "logs" / "inventory.json"))
        assert sorted(r["file"] for r in rows) == [Path(f).name for f in files]
    else:
        with ProcessPoolExecutor(a.procs) as ex:
            rows = list(ex.map(one, files))
    for r in rows:
        r["dim"] = dims.get(r["file"], dims.get(r["parent"]))
    json.dump(rows, open(HERE / "logs" / "inventory.json", "w"), indent=1)
    with open(HERE / "logs" / "inventory.md", "w") as fo:
        fo.write("| file (`PEP_...json`) | (s,p,q) | referee residual | max coeff | I/s | R/s | min b | class | dim | gate | fitness |\n|---|---|---|---|---|---|---|---|---|---|---|\n")
        for r in sorted(rows, key=lambda r: (r["q"], r["s"], r["p"], r["file"])):
            fo.write(f"| `{r['file'][4:-5]}` | ({r['s']},{r['p']},{r['q']}) | {r['res']:.1e} | {r['max']:.3f} | {r['Is']:.3f} | {r['Rs']:.3f} | {r['bmin']:.3f} | {r['cls']} | {r['dim']} | "
                     f"{'pass' if r['cert'] else 'alg only' if r['alg'] else 'FAIL'} | {r['fitness']:.2f} |\n")
    bad = [r["file"] for r in rows if not r["alg"] or tuple(r["orders"]) != (r["p"], r["q"])]
    print(len(rows), "files;", sum(r["alg"] for r in rows), "pass the algebraic gate;", sum(r["cert"] for r in rows), "pass the full gate")
    print("algebraic failures or order mismatches:", bad)
    print("no certified dimension:", [r["file"] for r in rows if r["dim"] is None])
    print("stored metadata differs:", [r["file"] for r in rows if abs(r["max"] - r["stored_max"]) > 1e-9 or abs(r["Is"] - r["stored_Is"]) > 1e-9 or (r["stored_cert"] is not None and r["stored_cert"] != r["cert"])])
    if a.fix_meta or a.dims_only:
        n = 0
        for r in rows:
            f = OUT / r["file"]
            d = json.load(open(f))
            A0, b0 = d["A"], d["b"]
            d["family_dim"] = r["dim"]
            d["family_dim_note"] = dim_note(r["file"])
            d["certified_full"] = r["cert"]
            assert d["A"] == A0 and d["b"] == b0
            json.dump(d, open(f, "w"), indent=1)
            n += 1
        print("metadata refreshed in", n, "files")
    print("referee lock intact:", verify_lock())


if __name__ == "__main__":
    main()

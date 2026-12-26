"""
Builds THEORY_REPORT.md from report_template.md, the log files and the stored candidates.

All large tables are generated.  Numbers quoted in the running text are asserted against the same data, so a mismatch
between prose and tables stops the build.  Read-only except for THEORY_REPORT.md.

    python make_report.py
"""
import collections
import datetime
import glob
import json
import re
import sys
from pathlib import Path

import mpmath as mp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT))
LOGS = HERE / "logs"
CAND = ROOT / "results" / "raw" / "algebra"
FAIL = []


def rd(name):
    return (LOGS / name).read_text(encoding="utf-8-sig", errors="replace").replace("\r", "").splitlines()


def need(cond, msg):
    if not cond:
        FAIL.append(msg)


def tgt(k):
    return "(%d,%d,%d)" % tuple(k)


def table(head, rows, align=None):
    out = ["| " + " | ".join(head) + " |", "|" + "|".join(align or ["---"] * len(head)) + "|"]
    return "\n".join(out + ["| " + " | ".join(str(c) for c in r) + " |" for r in rows])


def bm(v):
    return "0" if abs(v) < 1e-30 else (f"{v:.3f}" if abs(v) >= 5e-4 else f"{v:.0e}")


def sgn(n):
    return f"+{n}" if n > 0 else (f"−{-n}" if n < 0 else "0")


def g(x):
    return f"{x:.0e}".replace("e+", "e")


# ------------------------------------------------------------------------------------------- collapse logs
HEAD = re.compile(r"^PEP\((\d+),(\d+),(\d+)\): (\d+) unknowns, (\d+) equations")
ROW = re.compile(r"^(\S+)\s+(\d+)\s+(\d+) \|\s+(\d+)\s+(\d+)\s+(\d+) \|\s+(-?\d+)\s+(-?\d+) \|\s*(\d+)\s+\(gaps (\S+) (\S+), (\d+) pts")
EMPTY = re.compile(r"^(\S+)\s+only (\d+) admissible samples in (\d+) tries")
ALIAS = {"c2+b2+d1+ai2": "c2+b2+b3+ai2+d1"}  # a_i2=0 (i>=4) and D(1) give b3=0
NAMES = [
    ("none", "no assumption"), ("b2", "b₂ = 0"), ("c2", "C(2)"), ("c2+b2", "C(2), b₂ = 0"), ("c2+c3w+b2+b3", "C(2)+C(3)"),
    ("c3w+b2+b3", "C(3) relation, b₂ = b₃ = 0"), ("c3w+b2+b3+d1", "C(3) relation + D(1)"), ("c3w+b2+b3+d2", "C(3) relation + D(2)"),
    ("d1", "D(1)"), ("d2", "D(2)"), ("c2+d1", "**C(2)+D(1)**"), ("c2+b2+d1", "**C(2)+D(1), b₂ = 0**"),
    ("c2+b2+b3+d1", "C(2)+D(1), b₂ = b₃ = 0"), ("c2+b2+b3+ai2+d1", "**C(2)+D(1), κ = 3**"),
    ("c2+b2+d1+k2", "κ = 2, moments and K1–K4"), ("c2+b2+d1+k2+k2q", "κ = 2, all kernel conditions (with S)"),
    ("c2+b2+b3+ai2+d1+k3", "κ = 3, all kernel conditions"), ("c2+b2+b3+ai2+d1+k3+c3d", "κ = 3, kernel conditions, deformed C(3)"),
    ("c2+b2+b3+ai2+d1+k3+c3d+c4d", "κ = 3, kernel conditions, deformed C(3), C(4)"),
    ("c2+c3w+b2+b3+d1", "C(2)+C(3)+D(1)"), ("c2+d2", "C(2)+D(2)"), ("c2+b2+d2", "C(2)+D(2), b₂ = 0"), ("c2+c3w+b2+b3+d2", "C(2)+C(3)+D(2)"),
    ("d1+d2", "D(1)+D(2)"), ("c2+b2+d1+d2", "C(2)+D(1)+D(2)"), ("c2+c3w+b2+b3+d1+d2", "C(2)+C(3)+D(1)+D(2)"),
    ("sym", "symmetric nodes and weights"), ("sym+c2", "symmetric + C(2)"), ("sym+d1", "symmetric + D(1)"), ("sym+c2+d1", "symmetric + C(2)+D(1)"),
    ("def2", "deformed C(2) ‡"), ("dd1", "deformed D(1) ‡"), ("def2+dd1", "deformed pair ‡")]
NAME = dict(NAMES)


def collapse():
    T, neq, unk = collections.defaultdict(dict), {}, {}
    for f in sorted(glob.glob(str(LOGS / "collapse_*.txt"))):
        k = None
        for ln in rd(Path(f).name):
            m = HEAD.match(ln)
            if m:
                k = tuple(int(v) for v in m.group(1, 2, 3))
                neq[k], unk[k] = int(m[5]), int(m[4])
                continue
            m = ROW.match(ln)
            if m:
                st = ALIAS.get(m[1], m[1])
                v = [int(m[i]) for i in range(2, 9)]
                r = dict(codim=v[0], dim=v[1], zero=v[2], lin=v[3], jac=v[4], net=v[5], dml=v[6], g1=float(m[10]), g2=float(m[11]), pts=int(m[12]))
                need(r["net"] == neq[k] - r["lin"] - r["codim"] and r["dml"] == r["dim"] - r["lin"], f"{f} {st}: net/dim-lin inconsistent")
                need(st in NAME, f"unknown structure {st}")
                if st in T[k] and "empty" not in T[k][st]:
                    o = T[k][st]
                    if flag(o) and not flag(r):
                        T[k][st] = r
                        continue
                    if flag(r):
                        continue
                    need(all(o[c] == r[c] for c in ("codim", "dim", "zero", "lin", "jac")), f"{k} {st}: two logs disagree {o} {r}")
                    if min(o["g1"], o["g2"]) >= min(r["g1"], r["g2"]):
                        continue
                T[k][st] = r
                continue
            m = EMPTY.match(ln)
            if m and ALIAS.get(m[1], m[1]) not in T[k]:
                T[k][ALIAS.get(m[1], m[1])] = dict(empty=(int(m[2]), int(m[3])))
    return T, neq, unk


def flag(r):
    return "†" if min(r["g1"], r["g2"]) < 1e10 else ""


MAIN = [(7, 3, 7), (7, 4, 7), (8, 3, 7), (8, 4, 7), (9, 4, 8), (10, 4, 8), (9, 5, 8), (10, 5, 8)]
P2 = [(5, 2, 6), (6, 2, 7), (7, 2, 7), (8, 2, 7), (7, 2, 8), (8, 2, 8), (9, 2, 8)]


def cell(T, k, st, key, neq):
    if {"d1", "d2"} <= set(st.split("+")):
        return "impossible"  # proof in 7.1, all s
    r = T[k].get(st)
    if r is None:
        return "–"
    if "empty" in r:
        return "impossible" if r["empty"][0] == 0 else "–"
    v = r[key]
    return (sgn(v) if key in ("net", "dml") else str(v)) + flag(r)


def pivot(T, neq, key):
    rows = []
    for st, nm in NAMES:
        c = [cell(T, k, st, key, neq) for k in MAIN]
        if any(x != "–" for x in c):
            rows.append([nm] + c)
    return table(["structure"] + [f"{tgt(k)}<br>{neq[k]} eq" for k in MAIN], rows, ["---"] + ["--:"] * len(MAIN))


def rng(T, st, q, key="net"):
    v = [T[k][st][key] for k in MAIN if k[2] == q and st in T[k] and "empty" not in T[k][st]]
    return (min(v), max(v)) if v else None


# ------------------------------------------------------------------------------------------- build
def main():
    V = {}
    T, neq, unk = collapse()
    # ---- section 2
    V["TABLE_NET"], V["TABLE_LIN"], V["TABLE_DML"] = (pivot(T, neq, k) for k in ("net", "lin", "dml"))
    rows = []
    for k in P2:
        r = [T[k][s] for s in ("none", "def2", "dd1", "def2+dd1")]
        rows.append([tgt(k), neq[k], r[1]["lin"], sgn(r[1]["net"]), r[2]["lin"], sgn(r[2]["net"]), f"**{r[3]['lin']}**", f"**{sgn(r[3]['net'])}**", sgn(r[3]["dml"])])
        need(r[3]["lin"] == {6: 5, 7: 9, 8: 19}[k[2]], f"{k}: lin of the deformed pair")
    V["TABLE_P2"] = table(["target", "equations", "deformed C(2) alone: left", "net", "deformed D(1) alone: left", "net", "pair: left", "net", "pair: dim − lin"], rows, ["---"] + ["--:"] * 8)
    good = [min(r["g1"], r["g2"]) for t in T.values() for r in t.values() if "empty" not in r and not flag(r)]
    bad = [(k, s) for k, t in T.items() for s, r in t.items() if "empty" not in r and flag(r)]
    V["MINGAP"] = g(10 ** (len(str(int(min(good)))) - 1))
    print("smallest unflagged gap", min(good), "| flagged:", bad)
    need(not bad, f"rows with an uncertain rank: {bad}")
    for st, q, want in (("c2", 7, (-3, -1)), ("c2", 8, (1, 5)), ("d1", 7, (-3, -1)), ("d1", 8, (-2, 3)), ("c2+d1", 7, (7, 10)), ("c2+d1", 8, (30, 36))):
        need(rng(T, st, q) == want, f"range of net for {st}, q={q}: {rng(T, st, q)}, text says {want}")
    al = lambda *st: [T[k][s]["net"] for k in MAIN for s in st if s in T[k] and "empty" not in T[k][s]]  # noqa: E731
    df = lambda a, b: [T[k][a]["net"] - T[k][b]["net"] for k in MAIN]  # noqa: E731
    mm = lambda v: (min(v), max(v))  # noqa: E731
    need(mm(al("c3w+b2+b3")) == (-8, -5), f"C(3) relation alone {mm(al('c3w+b2+b3'))}")
    need(mm(al("d2")) == (-7, -4), f"D(2) alone {mm(al('d2'))}")
    need(mm(al("c2+d2", "c2+b2+d2", "c2+c3w+b2+b3+d2", "c3w+b2+b3+d2")) == (-8, 9), "D(2) with C(2) or C(3)")
    need(mm(al("sym")) == (-6, -4) and mm(df("sym+c2", "c2")) == (-3, 1), f"symmetry {mm(al('sym'))} {mm(df('sym+c2', 'c2'))}")
    need(mm(df("sym+d1", "d1") + df("sym+c2+d1", "c2+d1")) == (-5, -3), f"symmetry on top of D(1) {mm(df('sym+d1', 'd1') + df('sym+c2+d1', 'c2+d1'))}")
    need(all(T[k]["c3w+b2+b3+d1"]["net"] < T[k]["d1"]["net"] for k in MAIN), "C(3) relation + D(1)")
    need((T[10, 4, 8]["c2+b2+b3+ai2+d1+k3"]["dml"], T[10, 5, 8]["c2+b2+b3+ai2+d1+k3"]["dml"]) == (2, 1), "naive dimensions quoted in 2.5")
    for q in (7, 8):
        for k in MAIN:
            if k[2] == q:
                dn = T[k]["c2+b2+d1"]["net"] - T[k]["c2+d1"]["net"]
                need(dn == (1 if q == 7 else 2), f"{k}: gain of b2=0 is {dn}")
                need(T[k]["c2+c3w+b2+b3"]["net"] < T[k]["c2+b2"]["net"] and T[k]["c2+c3w+b2+b3+d1"]["net"] < T[k]["c2+b2+d1"]["net"], f"{k}: C(3) pays?")
                if "sym+c2+d1" in T[k]:
                    need(T[k]["sym+c2+d1"]["net"] < T[k]["c2+d1"]["net"], f"{k}: symmetry pays?")
        print(f"q={q}: net ranges", {s: rng(T, s, q) for s in ("d2", "c2+d2", "c2+b2+d2", "c2+c3w+b2+b3+d2", "c2+b2+d1", "c2+b2+b3+ai2+d1", "sym", "sym+c2", "sym+d1", "sym+c2+d1", "def2", "dd1", "def2+dd1")})
        print(f"q={q}: lin ranges", {s: rng(T, s, q, "lin") for s in ("c2+d1", "c2+b2+d1", "c2+b2+b3+ai2+d1", "c2+b2+d1+k2+k2q", "c2+b2+b3+ai2+d1+k3")})
    # ---- appendix A
    A = []
    for k in P2[:1] + P2[1:4] + MAIN[:4] + P2[4:] + MAIN[4:]:
        rows = []
        for st, nm in NAMES:
            r = T[k].get(st)
            if r is None:
                continue
            if "empty" in r:
                rows.append([nm.replace("*", ""), f"`{st}`"] + ["–"] * 7 + [f"{r['empty'][0]} admissible points in {r['empty'][1]} tries"])
            else:
                rows.append([nm.replace("*", ""), f"`{st}`", r["codim"], r["dim"], r["zero"], r["lin"], r["jac"], sgn(r["net"]), sgn(r["dml"]), f"{g(r['g1'])}, {g(r['g2'])}{flag(r)}"])
        A.append(f"**PEP{tgt(k)}**: {unk[k]} unknowns, {neq[k]} equations beyond b·1 = 1\n\n" + table(["structure", "token", "codim", "dim", "zero", "lin", "jac", "net", "dim − lin", "gaps"], rows, ["---", "---"] + ["--:"] * 8))
    V["APPENDIX_A"] = "\n\n".join(A)
    # ---- inventory
    inv = json.loads((LOGS / "inventory.json").read_text(encoding="utf-8-sig"))
    files = sorted(p.name for p in CAND.glob("*.json"))
    need(sorted(r["file"] for r in inv) == files, "inventory.json does not match the candidate folder")
    need(all(r["alg"] and tuple(r["orders"]) == (r["p"], r["q"]) for r in inv), "a stored method fails the algebraic gate")
    V["NFILES"], V["NCERT"], V["NALG"] = str(len(inv)), str(sum(r["cert"] for r in inv)), str(sum(not r["cert"] for r in inv))
    V["MAXRES"] = f"{max(r['res'] for r in inv):.1e}"
    inv.sort(key=lambda r: (r["q"], r["s"], r["p"], r["file"]))
    V["TABLE_INV"] = table(["file (`PEP_….json`)", "(s,p,q)", "residual", "max coeff", "I/s", "R/s", "min b", "class", "dim", "gate", "fitness"],
                           [[f"[`{r['file'][4:-5]}`](../../results/raw/algebra/{r['file']})", tgt((r["s"], r["p"], r["q"])), f"{r['res']:.1e}", f"{r['max']:.3f}", f"{r['Is']:.3f}", f"{r['Rs']:.3f}",
                             bm(r["bmin"]), r["cls"], r["dim"], "pass" if r["cert"] else "alg only", f"{r['fitness']:.2f}"] for r in inv], ["---"] * 2 + ["--:"] * 5 + ["---", "--:", "---", "--:"])
    need(sum(abs(r["bmin"]) < 5e-4 and r["bmin"] < -1e-30 for r in inv) == 1, "small negative weights")
    best = {}
    for r in inv:
        k = (r["s"], r["p"], r["q"])
        if k not in best or r["fitness"] > best[k]["fitness"]:
            best[k] = r
    V["BESTFIT"] = "; ".join(f"{tgt(k)} `{r['file'][-15:-5]}` {r['fitness']:.2f}" + ("" if r["cert"] else " (alg only)") for k, r in best.items())
    pos = sorted({(r["s"], r["p"], r["q"]) for r in inv if r["bmin"] > -1e-30})
    print("targets with b >= 0:", pos)
    need({(8, 4, 7), (9, 6, 7), (10, 4, 8), (10, 5, 8)} <= set(pos), f"b>=0 examples: {pos}")
    cnt = collections.Counter((r["s"], r["p"], r["q"]) for r in inv)
    print("candidates per target:", dict(cnt))
    # ---- certified dimensions
    dims = {}
    for f in ("true_dim_mp.txt", "true_dim_mp_2.txt"):
        for ln in rd(f):
            m = re.match(r"^(PEP_\S+\.json).*dim\(A,b\)=(\d+)\s+.*?: (.*)$", ln)
            if m:
                pv = [float(v) for v in m[3].split()]
                dims[m[1]] = (int(m[2]), min(pv[:-1]) / pv[-1])
    by = {r["file"]: r["dim"] for r in inv}
    special = {"PEP_8_2_8_deformed_C2D1_reg_3cfe47a4c8.json": 1, "PEP_10_4_8_C2D1_kernel3_general_own_9f25aea68b.json": 2}  # dimension of the subfamily (10.3)
    need(all(d == special.get(f, by[f]) for f, (d, _) in dims.items()), "75-digit dimensions differ from the inventory")
    pl = {m[1]: (int(m[2]), int(m[3])) for m in (re.match(r"^(PEP_\S+\.json)\s+\S+\s+plain nullity (\d+)\s+stored dim (\d+)", x) for x in rd("plain_dim.txt")) if m}
    need(len(pl) == len(inv), "plain_dim.txt incomplete")
    for r in inv:
        ex = 1 if "fcad785ecd" in r["file"] else {(8, 2, 8): 1, (10, 4, 8): 2, (10, 5, 8): 2}.get((r["s"], r["p"], r["q"]), 0)
        need(pl[r["file"]][0] == r["dim"] + ex, f"plain nullity of {r['file']}: {pl[r['file']][0]}, dim {r['dim']}, expected excess {ex}")
    fo = [re.match(r"^\(.*?\) \S+\s+plain nullity (\d+)\s+regularised (\d+).*\s(\S+\.json)$", x) for x in rd("plain_dim_foreign.txt")]
    need(all(m and m[1] == m[2] for m in fo), "foreign nullities")
    V["NFOREIGN"] = str(len({m[3] for m in fo}))
    it = {}
    for x in rd("integrable.txt"):
        m = re.match(r"^(\d+_\S+)\s+null\(A,b,y\) \d+ dim\(A,b\) (\d+)\s+displaced roots (\d)/5", x)
        if m:
            it[f"PEP_{m[1]}.json"] = (int(m[2]), int(m[3]))
    need(all(n == 5 and d == special.get(f, by[f]) for f, (d, n) in it.items()), f"displacement test {it}")
    need(set(it) == {r["file"] for r in inv if r["q"] == 8 or (r["s"], r["p"]) == (8, 3)}, "methods of the displacement test")
    V["NINTEG"], V["NCOUNTED"] = str(len(it)), str(len(inv) - len(it))
    sp, cur = collections.defaultdict(list), None
    for x in rd("special_points.txt"):
        m = re.match(r"^(\d+_\S+)\s+plain nullity.*tangent cone of dimension (\d+)", x)
        cur = (f"PEP_{m[1]}.json", int(m[2])) if m else cur
        m = re.search(r"full residual (\S+)", x)
        if m:
            sp[cur].append(float(m[1]))
    for f in special:
        need((f, by[f]) in sp and len(sp[f, by[f]]) == 4 and max(sp[f, by[f]]) < 1e-46, f"special point {f}: {dict(sp)}")
    need(min(x for _, x in dims.values()) > 1e35, f"75-digit gap {min(x for _, x in dims.values()):.1e}")
    V["NDIMMP"] = str(len(dims))
    # ---- section 3.6, 4.1
    d = json.load(open(CAND / "PEP_6_2_7_deformed_C2D1_family_fab7620499.json"))
    nd = lambda s, n=22: (s if not s.startswith("-") else s)[: n + (1 if s.startswith("-") else 0) + 2]  # noqa: E731
    import mpmath as mp

    mp.mp.dps = 60
    f = lambda v, n=20: mp.nstr(mp.mpf(str(v)), n, strip_zeros=False, min_fixed=-5)  # noqa: E731
    c = [mp.fsum(mp.mpf(str(v)) for v in r) for r in d["A"]]
    ln = ["    c = (" + ", ".join("0" if i == 0 else f(v) for i, v in enumerate(c)) + ")", "    b = (" + ", ".join(f(v) for v in d["b"]) + ")"]
    for i in range(1, 6):
        ln.append(f"    a{i + 1}. = (" + ", ".join(f(d["A"][i][j]) for j in range(i)) + ")")
    r = next(x for x in inv if x["file"].endswith("fab7620499.json"))
    V["EXAMPLE_627"] = "\n".join(ln) + f"\n\n20 digits (60 in the file). Largest coefficient {r['max']:.3f}, all weights positive, imaginary stability interval {6 * r['Is']:.2f}, residual {r['res']:.1e}, full referee gate passed."
    need(r["bmin"] > 0 and r["cert"], "example method")
    ex = [float(m[1]) for m in (re.search(r"max=(\S+)\s+\(order-8", x) for x in rd("explicit.txt")) if m]
    need(len(ex) == len(inv), f"explicit.txt covers {len(ex)} methods")
    V["EXPLICITMAX"] = f"{max(ex):.1e}"
    e8 = {m[1]: float(m[2]) for m in (re.search(r"(PEP_7_2_7\S+?)_?(?:\.json)\s+max=\S+\s+\(order-8 block (\S+)\)", x) for x in rd("explicit.txt")) if m}
    print("order-8 block of the (7,2,7) methods:", e8)
    # ---- section 5
    m = re.search(r"(\d+) gauge transformations tested, 0 changed", "\n".join(rd("gauge_check.txt")))
    V["GAUGE1"] = m[1]
    m = re.search(r"(\d+) random gauge transformations of (\d+) methods, 0 changed", "\n".join(rd("kernel_gauge.txt")))
    V["GAUGE2"] = m[1]
    need(m[2] == "22", "number of gauge-tested methods")
    rows = []
    for x in rd("normal_form.txt"):
        m = re.match(r"^\((\d+), (\d+), (\d+)\) (\d+) (\d+) (\d+) (\d+)$", x)
        if m:
            v = [int(t) for t in m.groups()]
            need(v[4] == v[5] and v[6] == 0, f"normal form equivalence {x}")
            rows.append([tgt(v[:3]), v[3], v[5], v[3] - v[5]])
    need(sum(x[3] for x in rows) == 9 + 26 + 10 + 1 + 1 + 3, "number of exceptions to the normal form")
    V["TABLE_NF"] = table(["target", "roots in the class", "in normal form", "exceptions"], rows, ["---", "--:", "--:", "--:"])
    # ---- section 7.3
    E = {}
    for x in rd("expected_dim.txt"):
        m = re.match(r"^(\d+) (\d+) (\d+) (\d+) (\d+) \(([\d,]+)\) (\d+) (\d+) (\d+) (-?\d+) (\d+) (\d+)", x)
        if m:
            s, m4, p, q = (int(m[i]) for i in range(1, 5))
            if (s, m4, p, q) not in E or int(m[11]) > E[s, m4, p, q][1]:
                E[s, m4, p, q] = (int(m[10]), int(m[11]))
    rows = [[tgt((s, p, q))] + [sgn(E[s, k, p, q][0]) if (s, k, p, q) in E else "–" for k in (1, 2, 3)] for s, p, q in
            ((7, 3, 7), (7, 4, 7), (8, 3, 7), (8, 4, 7), (9, 3, 8), (9, 4, 8), (9, 5, 8), (10, 3, 8), (10, 4, 8), (10, 5, 8), (11, 3, 8), (11, 4, 8), (11, 5, 8))]
    V["TABLE_EXP"] = table(["target", "m₄ = 1", "m₄ = 2", "m₄ = 3"], rows, ["---", "--:", "--:", "--:"])
    for k in ((7, 3, 7), (7, 4, 7), (9, 4, 8), (10, 4, 8)):
        need(all(E[k[0], j, k[1], k[2]][0] < 0 for j in (1, 2, 3) if (k[0], j, k[1], k[2]) in E), f"expected dimension of {k} not negative")
    for k, j, v in (((8, 3, 7), 1, 1), ((8, 3, 7), 2, 2), ((8, 4, 7), 1, 0), ((8, 4, 7), 2, 1), ((11, 4, 8), 2, 5)):
        need(E[k[0], j, k[1], k[2]][0] == v, f"expected dimension {k} m4={j}")
    ob = collections.defaultdict(set)
    for x in rd("dims_by_m4.txt"):
        m = re.match(r"^\((\d+), (\d+), (\d+)\) m4=(\d) observed dim (\d+)", x)
        ob[tuple(int(v) for v in m.groups()[:4])].add(int(m[5]))
    need(ob[8, 3, 7, 1] == {1} and ob[8, 3, 7, 2] == {2} and ob[8, 4, 7, 1] == {0} and ob[8, 4, 7, 2] == {1} and ob[11, 4, 8, 2] == {5}, f"observed dimensions {dict(ob)}")
    # ---- section 8.5
    hit = {("(8,4,7)", 3, 0): "5,781 / 36,019", ("(8,4,7)", 2, 0): "1,618 / 69,610", ("(8,5,7)", 3, 0): "301 / 16,463", ("(8,5,7)", 2, 0): "165 / 91,489", ("(8,6,7)", 3, 0): "0 / 223,584", ("(8,6,7)", 2, 0): "0 / 168,256",
           ("(9,6,7)", 3, 0): "17,521 / 60,285", ("(9,7,7)", 3, 0): "1,609 / 81,836", ("(7,4,7)", 2, 0): "0 / 1,706,266", ("(9,4,8)", 3, 0): "0 / 327,052 (with y)", ("(9,4,8)", 3, 1): "0 / 308,923 (with y)",
           ("(9,4,8)", 3, 2): "0 / 538,906", ("(9,4,8)", 2, 0): "0 / 136,347", ("(10,4,8)", 3, 0): "5 / 66,876 (with y)", ("(10,4,8)", 3, 1): "7 / 101,097 (with y)", ("(10,4,8)", 3, 2): "201 / 308,893",
           ("(10,5,8)", 3, 0): "0 / 139,390 (with y)", ("(10,5,8)", 3, 2): "0 / 161,644", ("(11,4,8)", 3, 2): "96 / 17,129"}
    rows, agree = [], []
    for x in rd("chart_sizes.txt"):
        m = re.search(r"PEP(\(\d+,\d+,\d+\)) kap=(\d) active=(\d+)\s+unknowns (\d+) \(nodes (\d+), null (\d+), X (\d+), rows (\d+)\)\s+residuals (-?\d+)\s+theta-mode (\d)", x)
        if not m or int(m[9]) < 0:
            continue
        kp, th, u, res = int(m[2]), int(m[10]), int(m[4]), int(m[9])
        ch = f"κ = {kp}" + ("" if not th else (", deformed C(3) (θ-chart 1)" if th == 1 else ", deformed C(3)+C(4) (θ-chart 2, 8.4)"))
        extra = u - sum(int(m[i]) for i in (5, 6, 7, 8))
        s, p, q = (int(v) for v in m[1].strip("()").split(","))
        k = max(0, {(7, 3): 5, (7, 2): 6, (8, 3): 10, (8, 2): 12}[q, kp] - (s - 2 if kp == 3 else s - 1))  # y-conditions left over (8.5)
        ex = None if th else u - res + k * (k - 1) // 2 + 1
        obs = {r["dim"] for r in inv if (r["s"], r["p"], r["q"]) == (s, p, q) and f"kappa={kp}" in r["cls"]}
        need(len(obs) < 2 and (th or not obs or obs == {ex}), f"{m[1]} kappa={kp}: expected dimension {ex}, observed {obs}")
        if obs and not th:
            agree.append((m[1], kp, ex))
        rows.append([m[1], ch, u, f"{m[5]} nodes, {m[8]} row{'s' if m[8] != '1' else ''}" + (f", {m[7]} X" if m[7] != "0" else "") + (f", {m[6]} null" if m[6] != "0" else "") + (", g" if extra == 1 else (", g, ν" if extra == 2 else (f", {extra} other" if extra else ""))),
                     res, sgn(u - res), "–" if th else k, "–" if th else sgn(ex), "–" if th or not obs else str(max(obs)), hit.get((m[1], kp, th), "–")])
    V["TABLE_CHART"] = table(["target", "chart", "unknowns", "composition", "equations", "difference", "k", "expected dim", "observed dim", "hits / starts"], rows, ["---", "---", "--:", "---", "--:", "--:", "--:", "--:", "--:", "---"])
    print("expected = observed dimension:", agree)
    need(len(agree) == 8, f"number of verified dimension counts {agree}")
    exd = {(x[0], x[1]): x[7] for x in rows}
    need(exd["(7,4,7)", "κ = 2"] == "−3" and exd["(9,4,8)", "κ = 3"] == "−2" and exd["(9,4,8)", "κ = 2"] == "−4" and exd["(8,6,7)", "κ = 3"] == exd["(8,6,7)", "κ = 2"] == "+1", "expected dimensions quoted in 7.3, 8.5 and 9.5")
    # ---- section 9.3
    L = rd("survey_final.txt")
    m = re.match(r"^survey of (\d+) files with q>=6 at (.*)$", L[0])
    rows, open_ = [], []
    isl = {"algebra": "algebra (this island)", "cpp_pep": "C++", "homotopy": "homotopy", "rust_pep": "Rust", "cuda_pep": "CUDA"}
    for x in L[1:]:
        t = re.match(r"^\((\d+), (\d+), (\d+)\) (.*)$", x)
        if not t:
            continue
        k = tuple(int(t[i]) for i in (1, 2, 3))
        p = re.findall(r"(\w+): (\d+) files, (\d+) with res<1e-20, best (\S+)", t[4])
        nf, nc = sum(int(v[1]) for v in p), sum(int(v[2]) for v in p)
        rows.append([tgt(k), nf, nc, ", ".join(f"{isl[v[0]]} {v[2]}" for v in p if int(v[2])) or "**none**", f"{min(float(v[3]) for v in p):.1e}"])
        if nc == 0:
            open_.append(k)
    need({(7, 3, 7), (7, 4, 7), (9, 4, 8)} <= set(open_), f"survey: a target has been solved: open {open_}")
    V["SURVEY"] = f"State of {m[2]}: {int(m[1]):,} files with q ≥ 6 in `results/raw/`. \"Converged\" means referee residual below 1e-20.\n\n" + table(
        ["target", "files", "converged", "converged roots per island", "best residual"], rows, ["---", "--:", "--:", "---", "--:"]) + "\n\nTargets without a converged root on any island: " + ", ".join(tgt(k) for k in open_) + "."
    # ---- sections 3.8 and 9.3: limit c2 -> 0 (Theorem 11) and the near-misses of the open targets
    from solvers.algebra.tmp.jvp_limit import res_mp

    js = lambda name: [json.loads(x) for x in rd(name)]  # noqa: E731
    OPENT = ["7_3_7", "7_4_7", "9_4_8"]
    near = {t: js(f"nearall_{t}.jsonl") for t in OPENT}
    pol = {t: js(f"nearpol_{t}.jsonl") for t in OPENT}
    lim = {t: js(f"jvp_{t}.jsonl") for t in OPENT}
    ntot, nall = sum(len(v) for v in near.values()), {}
    for t in OPENT:
        need(len(near[t]) == len(pol[t]) == len(lim[t]), f"near-misses {t}: {len(near[t])} files, {len(pol[t])} polished, {len(lim[t])} limit runs")
        bad = [i for i, r in enumerate(lim[t]) if float(r["res"]) >= 1e-50]
        need(bad == ([90, 128] if t == "9_4_8" else []), f"limit system {t}: runs without root {bad}")
        nall[t] = len(lim[t])
        lim[t] = [r for r in lim[t] if float(r["res"]) < 1e-50]
        need({r["nullity"] for r in lim[t]} == {8 if t == "9_4_8" else 5}, f"limit nullity {t}: {sorted({r['nullity'] for r in lim[t]})}")
        need(min(r["res"] for r in pol[t]) > 4e-9, f"polished near-miss {t} below 4e-9")
    c2s = [abs(float(r["x"][0])) for t in OPENT for r in pol[t]]
    ctl = sorted(r["res"] for r in js("nearpol_ctl.jsonl"))
    need(len(ctl) == 30 and sum(v < 1e-31 for v in ctl) == 14 and 2e-20 < ctl[14] < 3e-20 and 9e-13 < ctl[-1] < 1e-12, f"positive control {ctl[13:15]} {ctl[-1]}")
    V["NEARN"], V["NEARLOW"] = str(ntot), str(sum(r["res"] < 1e-8 for t in OPENT for r in near[t]))
    V["NEARLIM"] = str(sum(len(lim[t]) for t in OPENT))
    two = js("jvptwo_9_4_8.jsonl") + [r for r in js("jvpchart_9_4_8.jsonl") if r["index"] in (90, 128)]
    need(len(two) == 6 and all(float(r["res"]) > 1e-9 for r in two), "the two (9,4,8) files without limit root")
    need([f"{sorted(r['res'] for r in pol['9_4_8'])[i]:.1e}" for i in (128, 90)] == ["4.7e-07", "9.9e-08"], "polished residuals of the two files")
    V["NEARMIN"] = f"{min(r['res'] for t in OPENT for r in pol[t]):.1e}"
    need(7e-5 < min(c2s) < 8e-5 and 0.07 < max(c2s) < 0.075, f"range of c2 quoted in 8.6 {min(c2s)} {max(c2s)}")
    V["NEARC2"] = f"{min(c2s):.1e} and {max(c2s):.3f}"
    ck = "\n".join(rd("jvp_checks.txt"))
    for t, o in (("7_3_7", "(4, 7)"), ("7_4_7", "(4, 7)"), ("9_4_8", "(4, 8)")):
        need(re.search(rf"{t}: near-misses {nall[t]}, limit roots with residual < 1e-50: {len(lim[t])}; orders \(p,q\): \{{{re.escape(o)}: {len(lim[t])}\}}", ck), f"jvp_checks: orders {t}")
    defect = [float(v) for v in re.findall(r"max [CD]\([12]\) defect (\S+?)[,;]", ck)]
    need(len(defect) == 6 and max(defect) < 1e-57, f"C(2)/D(1) defects of the limit roots {defect}")
    sc = [(float(a), float(b), float(c)) for a, b, c in re.findall(r"c2 = (\S+)\s+residual (\S+)\s+max coefficient (\S+)", ck)][:6]
    need(len(sc) == 6 and all(abs(b / a - 5.13e-3) < 2e-5 and abs(a * c - 0.0229) < 2e-4 for a, b, c in sc), f"scaling {sc}")
    six = js("jvp_six.jsonl")
    need(len(six) == 2 and all(r["nullity"] == 0 and (r["p"], r["q"]) == (4, 7) and float(r["res"]) < 1e-50 for r in six), "six-stage limit methods")
    hit6 = re.search(r"6 unknowns: (\d+) converged of (\d+) starts", ck)
    sl = [re.findall(r"slopes ([\d. ]+?)(?: \||   |$)", x) for x in rd("jvp_integrate.txt") if "slopes" in x]
    sl = [(float(a.split()[-1]), float(b.split()[-1])) for a, b in sl]  # per method: one step, time 2
    need(len(sl) == 10, f"jvp_integrate {len(sl)}")
    for i, q in enumerate((7, 7, 8, 7, 7)):
        need(abs(sl[2 * i][0] - 5) < 0.01 and abs(sl[2 * i][1] - q - 1) < 0.01 and abs(sl[2 * i + 1][0] - 4) < 0.01 and abs(sl[2 * i + 1][1] - q) < (0.01 if q == 7 else 0.25), f"slopes of limit method {i}: {sl[2 * i:2 * i + 2]}")
    need(abs(sl[5][1] - 8.24) < 0.005, f"energy slope of the 8 + 1 method {sl[5]}")
    mx = {t: sorted(max(abs(float(v)) for v in r["x"]) for r in lim[t]) for t in OPENT}
    m6 = sorted(max(abs(float(v)) for v in r["x"]) for r in six)
    V["JVP_TABLE"] = table(["evaluations + products", "s", "order (p,q)", "unknowns − equations", "found", "tangent dimension", "largest coefficient", "one-step slopes, solution / energy"], [
        ["**5 + 1**", 6, "(4,7)", "6 − 6 = 0", f"{len(six)} different methods ({hit6[1]} hits in {hit6[2]} random starts)", 0, " and ".join(f"{v:.2f}" for v in m6), f"{sl[8][0]:.2f} / {sl[8][1]:.2f}"],
        ["**6 + 1**", 7, "(4,7)", "10 − 5 = 5", f"{len(lim['7_3_7']) + len(lim['7_4_7'])} roots, one from each stored (7,3,7) and (7,4,7) file", 5, f"{min(mx['7_3_7'][0], mx['7_4_7'][0]):.2f} to {max(mx['7_3_7'][-1], mx['7_4_7'][-1]):.1f}", f"{sl[2][0]:.2f} / {sl[2][1]:.2f}"],
        ["7 + 1", 8, "(4,8)", "15 − 14 = 1", "none (4 starts only)", "–", "–", "–"],
        ["**8 + 1**", 9, "(4,8)", "22 − 14 = 8", f"{len(lim['9_4_8'])} roots, from {len(lim['9_4_8'])} of the {nall['9_4_8']} stored (9,4,8) files", 8, f"{mx['9_4_8'][0]:.2f} to {mx['9_4_8'][-1]:.1f}", f"{sl[4][0]:.2f} / {sl[4][1]:.2f}"]],
        ["---", "--:", "---", "---", "---", "--:", "---", "---"])

    def limit_method(c, a, s):  # the printed formulas of 3.8, 1-based indices
        c = dict(c)
        c[s] = mp.mpf(1)
        M = mp.matrix(s, s)
        for k in range(1, s + 1):
            M[k - 1, 0], M[k - 1, 1] = mp.mpf(k == 1), mp.mpf(k == 2)
            for i in range(3, s + 1):
                M[k - 1, i - 1] = c[i] ** (k - 1)
        w = mp.lu_solve(M, mp.matrix([mp.mpf(1) / k for k in range(1, s + 1)]))
        b1, e, b = w[0], w[1], {i: w[i - 1] for i in range(3, s + 1)}
        d = {i: c[i] ** 2 / 2 - mp.fsum(a[i, j] * c[j] for j in range(3, i)) for i in range(3, s)}
        a1 = {i: c[i] - mp.fsum(a[i, j] for j in range(3, i)) for i in range(3, s)}
        a = dict(a)
        for j in range(3, s):
            a[s, j] = (b[j] * (1 - c[j]) - mp.fsum(b[i] * a[i, j] for i in range(j + 1, s))) / b[s]
        d[s] = (e - mp.fsum(b[i] * d[i] for i in range(3, s))) / b[s]
        a1[s] = (b1 - 2 * e - mp.fsum(b[i] * a1[i] for i in range(3, s))) / b[s]
        z = [mp.mpf(0)]
        for i in range(3, s + 1):
            z += [a1[i], d[i]] + [a[i, j] for j in range(3, i)]
        return z + [b1, e] + [b[i] for i in range(3, s + 1)]

    out = []
    sub = "₀₁₂₃₄₅₆₇₈₉"
    with mp.workdps(60):
        for lab, r, s in (("5 + 1", min(six, key=lambda r: max(abs(float(v)) for v in r["x"])), 6),
                          ("6 + 1", min(lim["7_4_7"], key=lambda r: max(abs(float(v)) for v in r["x"])), 7)):
            z = [mp.mpf(v) for v in r["x"]]
            at = lambda i, j: z[(i - 1) * (i - 2) // 2 + j - 1]  # noqa: E731, B023
            ds = lambda v: mp.nstr(v, 36)  # noqa: E731
            c = {i: mp.mpf(ds(mp.fsum(at(i, j) for j in range(1, i) if j != 2))) for i in range(3, s)}
            a = {(i, j): mp.mpf(ds(at(i, j))) for i in range(4, s) for j in range(3, i)}
            y = limit_method(c, a, s)
            rs = max(abs(v) for v in res_mp(y, s, 4, 7))
            need(rs < 1e-32 and max(abs(u - v) for u, v in zip(y, z)) < 1e-28, f"printed limit method {lab}: residual {mp.nstr(rs, 3)}, difference {mp.nstr(max(abs(u - v) for u, v in zip(y, z)), 3)}")
            out.append(f"    {lab} (largest coefficient {float(max(abs(v) for v in z)):.2f})")
            out += [f"        c{sub[i]}  = {ds(c[i])}" for i in range(3, s)] + [f"        a{sub[i]}{sub[j]} = {ds(a[i, j])}" for i in range(4, s) for j in range(3, i)]
    V["JVP_EXAMPLES"] = "\n".join(out)
    br = {t: js(f"jvp_branch_{t}.jsonl") for t in OPENT}
    z0 = [r for r in br["7_3_7"] if r["r"] < 1e-12]
    need(len(z0) == 36 and all(max(abs(u - v) for u, v in zip(r["c"] + r["b"], z0[0]["c"] + z0[0]["b"])) < 1e-4 for r in z0), f"first-order zeros of (7,3,7): {len(z0)}")
    fin = lambda t: [r for r in br[t] if min(abs(u - v) for i, u in enumerate(r["c"][1:]) for v in r["c"][1:][:i]) > 1e-3]  # noqa: E731
    f747 = sorted(r["r"] for r in fin("7_4_7"))
    need(2.80e-6 < f747[0] < 2.82e-6 and sum(v < 2.82e-6 for v in f747) == 24, f"first-order violation (7,4,7): {f747[:3]} {sum(v < 2.82e-6 for v in f747)}")
    sec = re.search(r"R2 = (\S+),", "\n".join(rd("jvp_second.txt")))
    need(abs(float(sec[1]) - 0.00612639) < 1e-7, f"second-order obstruction {sec[1]}")
    f948 = sorted(r["r"] for r in fin("9_4_8"))
    low = [r["r"] for r in br["9_4_8"] if r["r"] < f948[0]]
    need(3.3e-7 < f948[0] < 3.5e-7 and len(low) == 2 and len(br["9_4_8"]) == 116 and all(abs(r["c"][2]) < 1e-3 for r in br["9_4_8"] if r["r"] < f948[0]), f"first-order violation (9,4,8): {f948[:3]} {low}")
    V["JVP_BRANCH_948"] = f"* (9,4,8): no zero. The smallest value is {f948[0]:.1e} ({len(br['9_4_8'])} starts, at most 90 s each); again smaller values occur only for c₃ → 0.".replace("e-07", "e-7")
    print("near-misses:", {t: len(near[t]) for t in OPENT}, "below 1e-8:", V["NEARLOW"], "| branch test:", {t: (len(br[t]), f"{br[t][0]['r']:.2e}", f"{min(r['r'] for r in fin(t)):.2e}") for t in OPENT})
    # ---- section 9.4
    cl = ["deformed", "C2D1-k2", "C2D1-k3", "C2D1-k3g", "tied", "tie", "dd", "C2-other", "none"]
    rows, tied, tot = [], [], {}
    for x in rd("census.txt"):
        m = re.match(r"^\((\d+), (\d+), (\d+)\)\s+(\d+)\s+(\S+:\d+.*)$", x)
        if m:
            q = dict((a, int(b)) for a, b in re.findall(r"(\S+):(\d+)", m[5]))
            need(sum(q.values()) == int(m[4]) and set(q) <= set(cl), f"census line {x}")
            tot[tuple(int(m[i]) for i in (1, 2, 3))] = (int(m[4]), q)
            rows.append([f"({m[1]},{m[2]},{m[3]})", m[4]] + [q.get(a, "") for a in cl])
        m = re.match(r"^\s+\((\d+), (\d+), (\d+)\): (\d+) roots, (\d+) checked: max \|a_s-a_j-Dhat/b_s\| = (\S+); orders \(p,q\) of the merged method \{(.*?)\}; orders after changing b_s: \{(.*?)\}", x)
        if m:
            fm = lambda t: ", ".join(f"({a},{b}) × {n}" for a, b, n in re.findall(r"\((\d+), (\d+)\): (\d+)", t))  # noqa: E731
            tied.append([f"({m[1]},{m[2]},{m[3]})", m[4], m[5], m[6], fm(m[7]), fm(m[8])])
    V["TABLE_CENSUS"] = table(["target", "roots"] + cl, rows, ["---"] + ["--:"] * (len(cl) + 1))
    V["TABLE_TIED"] = table(["target", "tied roots", "checked", "deviation from a_s = a_j + D̂/b_s", "order of the merged (s−1)-stage method", "order after changing b_s (3 values each)"], tied, ["---", "--:", "--:", "--:", "---", "---"])
    need(tot[8, 6, 7] == (363, {"tied": 332, "none": 31}), "census of (8,6,7)")
    V["N867"] = str(tot[8, 6, 7][0])
    need(tot[7, 2, 7][1]["deformed"] == 383 and tot[7, 2, 7][0] == 393 and tot[6, 2, 7] == (320, {"deformed": 320}) and tot[8, 2, 8] == (383, {"deformed": 383}) and tot[9, 2, 8] == (420, {"deformed": 420}), "census p=2")
    un = {tuple(int(v) for v in m.groups()[:3]): (int(m[4]), dict((int(a), int(b)) for a, b in re.findall(r"(\d): (\d+)", m[5]))) for m in (re.match(r"^\((\d+), (\d+), (\d+)\) unstructured roots (\d+)\s+by m4: \{(.*?)\}", x) for x in rd("unstructured.txt")) if m}
    need(un[8, 3, 7] == (1728, {1: 1104, 2: 624}) and un[8, 4, 7] == (627, {1: 201, 2: 426}) and un[9, 5, 7][0] == 25 and un[11, 4, 8] == (37, {2: 37}) and un[12, 4, 8][0] == 10, f"unstructured counts {un}")
    # ---- appendix B
    B = []
    for r in inv:
        d = json.load(open(CAND / r["file"]))
        c = [mp.fsum(mp.mpf(str(v)) for v in row) for row in d["A"]]
        b = [mp.mpf(str(v)) for v in d["b"]]
        h = lambda v: "0" if abs(v) < mp.mpf(10) ** -40 else ("1" if abs(v - 1) < mp.mpf(10) ** -40 else mp.nstr(v, 14, min_fixed=-4))  # noqa: E731
        B.append(f"{r['file'][4:-5]}\n  c = {', '.join(h(v) for v in c)}\n  b = {', '.join(h(v) for v in b)}")
    V["APPENDIX_B"] = "14 digits; the complete tableaux (60 digits) are in the JSON files.\n\n```\n" + "\n".join(B) + "\n```"
    # ---- appendix C
    S = {}
    for fn in sorted(glob.glob(str(LOGS / "fine_slopes*.txt"))):
        cur = None
        for x in rd(Path(fn).name):
            m = re.match(r"^(PEP_\S+\.json) expected local (\d+) global (\d+)", x)
            if m:
                cur = m[1]
                S[cur] = dict(el=int(m[2]), eg=int(m[3]), r={})
                continue
            m = re.match(r"^\s+(\S+)\s+local \[(.*?)\]\s+global \[(.*?)\]", x)
            if m and cur:
                S[cur]["r"][m[1]] = (float(m[2].split(",")[-1]), float(m[3].split(",")[-1]))
    alg = [r["file"] for r in inv if not r["cert"]]
    need(all(a in S for a in alg), f"no fine slopes for {[a for a in alg if a not in S]}")
    sy = ["exp_entropy", "henon_heiles", "nonsep_coupled_4d"]
    rows, settled, glob_off = [], 0, []
    for a in alg:
        z = S[a]
        rows.append([f"`{a[4:-5]}`", f"{z['el']} / {z['eg']}"] + [f"{z['r'][n][0]:.2f} / {z['r'][n][1]:.2f}" for n in sy])
        ok = all(abs(z["r"][n][0] - z["el"]) <= 0.0601 for n in sy)
        settled += ok
        if ok:
            glob_off += [(a[-15:-5], n, z["r"][n][1]) for n in sy if abs(z["r"][n][1] - z["eg"]) > 0.2]
        else:
            print("one-step slope not settled:", a, z["r"])
    need(settled == 19 and len(alg) == 20, f"{settled} of {len(alg)} one-step slopes settled")
    need(all(8.5 <= v <= 9.2 for _, _, v in glob_off), f"global slopes {glob_off}")
    print("global slopes off by more than 0.2:", glob_off)
    sm = rd("small_h_slopes.txt")
    i = next(j for j, x in enumerate(sm) if "e151a91078" in x)
    last = [float(re.search(r"2\^-4\.\.2\^-26: (.*?)\s+\|dH\|", sm[i + j])[1].split()[-1]) for j in (1, 2, 3)]
    need(all(abs(v - 8) < 0.0005 for v in last), f"small-h slopes {last}")
    V["APPENDIX_C"] = table(["method", "expected local / global"] + ["exp-entropy", "Hénon–Heiles", "non-separable 4D"], rows, ["---", "---", "--:", "--:", "--:"]) + "\n\n" + (
        "`7_2_7_deformed_C2D1_family_e151a91078` with one step of size h = 2⁻⁴ … 2⁻²⁶ and 120 digits (slope between consecutive values h and h/4; expected limit 8):\n\n" + table(
            ["problem"] + [f"2^{{−{4 + 2 * j}}}" for j in range(11)], [[n] + re.search(r"2\^-4\.\.2\^-26: (.*?)\s+\|dH\|", sm[i + 1 + j])[1].split() for j, n in enumerate(("exp-entropy", "Hénon–Heiles", "non-separable 4D"))], ["---"] + ["--:"] * 11).replace("2^{−", "from 2^−").replace("} |", " |"))
    # ---- frame
    from referee.oracle import verify_lock

    lock = verify_lock()
    need(lock is True, "referee lock broken")
    V["LOCK"], V["DATE"] = ("intact" if lock else "BROKEN"), datetime.datetime.now().strftime("%Y-%m-%d %H:%M")
    t = (HERE / "report_template.md").read_text(encoding="utf8")
    used = set(re.findall(r"<<([A-Z0-9_]+)>>", t))
    need(used == set(V), f"placeholders without value {used - set(V)}, values without placeholder {set(V) - used}")
    for k, v in V.items():
        t = t.replace(f"<<{k}>>", v)
    need("<<" not in t, "placeholder left")
    if FAIL:
        print("NOT WRITTEN:", *FAIL, sep="\n  - ")
        return 1
    (HERE / "THEORY_REPORT.md").write_text(t, encoding="utf8", newline="\n")
    print(f"THEORY_REPORT.md written: {len(t)} characters, {t.count(chr(10))} lines; lock {V['LOCK']}; {V['NFILES']} methods, {V['NCERT']} full gate, {V['NALG']} alg only, max residual {V['MAXRES']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

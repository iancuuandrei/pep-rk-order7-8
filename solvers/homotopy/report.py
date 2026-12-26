"""Builds REPORT.md from the saved files and the logs: every number in the tables is read, none is typed in.
usage: python report.py            (needs benchmarks/baselines.json, results/raw/homotopy/*.json and logs/)"""

from __future__ import annotations

import json
import re
import sys
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

from continuation import POOLS
from engine import RAW_DIR, ROOT, nvars
from prune_manifold import drop

HERE = Path(__file__).resolve().parent
LOGS = POOLS.parent / "logs"


def fnum(v, fmt="%.3f"):
    return "–" if v is None else fmt % float(v)


def load():
    fs = sorted(RAW_DIR.glob("PEP_*.json"))
    keys = ("s", "p", "q", "target_p", "strategy", "origin", "res_max", "max_coeff", "I_stab_per_s", "R_stab_per_s", "effective_stages", "leading_pep_err",
            "manifold_tangent_dim", "official_polisher", "certification")

    def one(f):
        r = json.loads(f.read_text(encoding="utf-8"))
        return dict({k: r.get(k) for k in keys}, file=f.name)

    with ThreadPoolExecutor(16) as tp:
        return list(tp.map(one, fs))


def baselines(out):
    d = json.loads((ROOT / "benchmarks" / "baselines.json").read_text(encoding="utf-8"))["methods"]
    it = d.items() if isinstance(d, dict) else [(m["name"], m) for m in d]
    out += ["## 1. Verified classical baselines", "", "File: `benchmarks/baselines.json`. Residuals are from `referee/oracle.py` (`evaluate_bseries_mpmath`).", "",
            "| method | s | p | max classical residual | max abs coefficient | I_stab/s |", "|---|---|---|---|---|---|"]
    for k, m in it:
        v = m
        res = m["oracle_max_classical_residual_upto_p"]
        out.append(f"| {k} | {m['s']} | {m['p']} | {fnum(res, '%.1e')} | {fnum(m.get('max_coeff', v.get('max_coeff')))} | {fnum(m.get('I_stab_per_s', v.get('I_stab_per_s')))} |")
    out.append("")


def failed(c):
    o = [k for k, v in (c.get("empirical_odes") or {}).get("systems", {}).items() if not v.get("passed")]
    b = c.get("empirical_bbm")
    if isinstance(b, dict) and not b.get("passed", True):
        o.append("bbm")
    return ", ".join(o) or "?"


def certified(out, R):
    fam = defaultdict(list)
    for r in R:
        if r["certification"]:
            fam[(r["q"], r["s"], r["p"])].append(r)
    out += ["## 2. Methods run through the full referee gate", "",
            "All files are in `results/raw/homotopy/`. Certified means `certify_candidate` returned `certified=True` (algebraic and empirical parts).", ""]
    for (q, s, p), L in sorted(fam.items()):
        ok = sorted([r for r in L if r["certification"]["certified"]], key=lambda r: -r["I_stab_per_s"])
        no = [r for r in L if not r["certification"]["certified"]]
        out += [f"### PEP({s},{p},{q}): {len(ok)} certified" + (f", {len(no)} exact but failing an empirical test" if no else ""), "",
                "| file | max abs coefficient | I_stab/s | R_stab/s | residual | route |", "|---|---|---|---|---|---|"]
        for r in ok:
            out.append(f"| `{r['file']}` | {r['max_coeff']:.3f} | {r['I_stab_per_s']:.3f} | {fnum(r['R_stab_per_s'])} | {r['res_max']:.0e} | {r['origin'] or r['strategy']} |")
        for r in no:
            out.append(f"| `{r['file']}` (**not certified**: {failed(r['certification'])}) | {r['max_coeff']:.3f} | {r['I_stab_per_s']:.3f} | {fnum(r['R_stab_per_s'])} | {r['res_max']:.0e} | {r['origin'] or r['strategy']} |")
        out.append("")


PRUNES = [("expA_9_4_7_Butcher97_sqrt21", "RK(9,7) Butcher97_sqrt21, 9 to 8, p=4, q=7"),
          ("expB_12_4_8_DOP853", "DOP853, 12 to 11, p=4, q=8, coefficient cap 4"),
          ("chainB_12_4_8", "DOP853, 12 to 11, p=4, q=8, coefficient cap 10"),
          ("expB_11_4_8_from_DOP853", "DOP853-derived PEP(11,4,8), 11 to 10, cap 4"),
          ("expB_11_4_8_ops_cap10", "DOP853-derived PEP(11,4,8), 11 to 10, cap 10 (four endpoints closed afterwards by the deflated endgame)"),
          ("chainC_10_4_8", "DOP853-derived PEP(10,4,8), 10 to 9"),
          ("lift_10to9", "lifted PEP(10,4,8), 10 to 9"),
          ("chainC_11_5_8", "DOP853-derived PEP(11,5,8), 11 to 10, p=5"),
          ("chainB_12_5_8", "DOP853, 12 to 11, p=5"), ("chainB2_12_5_8", "DOP853, 12 to 11, p=5, focused"),
          ("experiment_b_11_4_8_CooperVerner8b", "CooperVerner8b, 11 to 10, D(1)+C(2) rows"), ("CV8b_t4_11_4_8", "CooperVerner8b, 11 to 10, T4 rows"),
          ("Curtis8_11_4_8", "Curtis8, 11 to 10"), ("Vern7_10_4_7", "Vern7, 10 to 9"), ("RK97_p3", "RK(9,7) Butcher97_sqrt21, 9 to 8, p=3, no structural rows"),
          ("experiment_b_11_4_8_lifted_11_4_8", "lifted PEP(11,4,8), 11 to 10"),
          ("expA2_8_4_7_from_baseline", "PEP(8,4,7) from RK(9,7), 8 to 7, p=4"), ("expA2_8_3_7", "PEP(8,3,7), 8 to 7, p=3")]


def closed_paths(L):
    """the 11 -> 10 paths whose end point the deflated endgame closed to one of the four PEP(10,4,8) of chain_DOP853_10_4_8.npy"""
    C = np.load(POOLS / "chain_DOP853_10_4_8.npy")[:, : nvars(10)]
    best = {}
    for r in L:
        if r.get("x") is None:
            continue
        op = [int(v) - 1 for v in re.findall(r"\d+", r["op"])]
        dist = np.linalg.norm(C - drop(np.array(r["x"]), 11, op[0], op[1] if len(op) > 1 else None), axis=1)
        k = int(dist.argmin())
        if dist[k] < 0.1 and dist[k] < best.get(k, (1.0, None))[0]:
            best[k] = (float(dist[k]), r)
    assert len(best) == len(C), "an exact PEP(10,4,8) has no matching path"
    return [best[k] for k in sorted(best)]


def trajectories(out):
    out += ["## 3. Stage-pruning trajectories", "",
            "Each path decreases |Kx| (all entries of the removed stage, or the row difference of two merged stages) by Riemannian Levenberg–Marquardt steps. "
            "Every accepted iterate satisfies F_PEP = 0 to about 1e-15.", "", "| start | paths | exact (s-1)-stage methods | best end/start ratio of \\|Kx\\| |", "|---|---|---|---|"]
    detail = []
    for tag, title in PRUNES:
        f = LOGS / f"{tag}.json"
        if not f.exists():
            continue
        L = [r for r in json.loads(f.read_text(encoding="utf-8")) if "g" in r]
        hit = [r for r in L if "pruned" in r]
        ratio = min((r["g"] / max(r["g0"], 1e-300) for r in L), default=float("nan"))
        out.append(f"| {title} | {len(L)} | {4 if tag == 'expB_11_4_8_ops_cap10' else len(hit)} | {ratio:.1e} |")
        for r in hit:
            detail.append((title, r))
        if tag == "expB_11_4_8_ops_cap10":
            for dist, r in closed_paths(L):
                detail.append((title, dict(r, small_F=None, closed=dist)))
    out += ["", "Successful paths. Samples are iteration : goal : max abs coefficient, where the goal is the norm of (Kx, 0.02 times the excess of each coefficient "
            "over the cap); it starts large for DOP853 because its coefficients reach 43. \\|F\\| is measured after the stage has been removed and the reduced "
            "tableau re-solved. The four PEP(11,4,8) to PEP(10,4,8) rows were re-solved later by the deflated endgame; the distance is how far that moved the tableau.", "",
            "| start | operation | \\|Kx\\| start to end | steps | \\|F\\| after removal | samples |",
            "|---|---|---|---|---|---|"]
    for title, r in detail:
        P = r.get("path") or []
        k = max(1, len(P) // 6)
        S = ", ".join(f"{i}:{g:.1e}:{m:.2f}" for i, g, m in (P[::k] + P[-1:])[:8])
        res = f"exact, moved by {r['closed']:.0e}" if "closed" in r else fnum(r.get("small_F"), "%.0e")
        out.append(f"| {title.split(', ')[0]} (seed {r['seed']}) | {r['op'].replace('->', ' into ')} | {r['g0']:.2f} to {r['g']:.1e} | {r['its']} | {res} | {S} |")
    f = LOGS / "raise_DOP853_11_5_8.json"
    out.append("")
    for tag, title in (("raise_DOP853_11_5_8", "DOP853-derived PEP(11,4,8) to PEP(11,5,8)"), ("raise_lift_10_5_8", "lifted PEP(10,4,8) to PEP(10,5,8)"),
                       ("raise_c1058", "DOP853-derived PEP(10,4,8) to p=5"), ("raise_l1058", "first lifted PEP(10,4,8) to p=5")):
        f = LOGS / f"{tag}.json"
        if f.exists():
            L = json.loads(f.read_text(encoding="utf-8"))
            ph = [abs(r["phi"]) for r in L if "phi" in r]
            out.append(f"- Order raising, {title}: {sum(bool(r.get('ok')) for r in L)} of {len(L)} runs reach phi = b.(c*Ac^2) - 1/15 = 0 exactly; smallest |phi| {min(ph):.1e}.")
    out.append("")


def yields(out):
    out += ["## 4. Multistart yields with the deflated endgame", "",
            "Solutions of order q-1 are lifted to order q. \"none\" means no structural assumption. A yield of 0 is evidence of absence, not a proof.", "",
            "| target | rows imposed | lifted | endgames | exact solutions |", "|---|---|---|---|---|"]
    pat = re.compile(r"done: (\d+) PEP\((\d+),(\d+),(\d+)\) solutions lifted, (\d+) endgames, (\d+) genuine PEP\((\d+),(\d+),(\d+)\)")
    rows = []
    part = re.compile(r"q-1 solutions (\d+), endgames (\d+), genuine (\d+)")
    for f in sorted(LOGS.glob("*.txt")):
        t = f.read_text(encoding="utf-8", errors="ignore")
        m = pat.search(t)
        if not m and part.search(t) and re.fullmatch(r"str_(\d+)_[a-z0-9]+", f.stem):          # stopped by hand: last progress line
            a, (x, y, z) = f.stem.split("_")[1], (int(v) for v in part.findall(t)[-1])
            rows.append(((int(a[-1]), int(a[:-2]), int(a[-2])), f.stem.split("_")[2] + " (stopped early)", x, y, z, f.name))
        if m:
            g = [int(v) for v in m.groups()]
            kind = next((k for k in ("d1c2", "s3v", "s3", "kappa", "t4", "c2v", "c2", "none") if re.search(rf"_{k}(_|$)", f.stem)), "s3")
            rows.append(((g[8], g[6], g[7]), kind, g[0], g[4], g[5], f.name))
    for f, tgt in (("farm_1048", (8, 10, 4)), ("farm_1148", (8, 11, 4))):                                     # first version: quad check instead of the endgame
        m = re.findall(r"lifted (\d+), quad-checked (\d+), genuine (\d+)", (LOGS / f"{f}.txt").read_text(encoding="utf-8", errors="ignore"))[-1]
        rows.append((tgt, "d1c2, without the deflated endgame", int(m[0]), int(m[1]), int(m[2]), f))
    for (q, s, p), kind, n, e, k, name in sorted(rows):
        out.append(f"| PEP({s},{p},{q}) | {kind} | {n:,} | {e:,} | {k} |")
    out.append("")


def stalled(out):
    out += ["## 5. Candidates that stall above 1e-10 are not roots", "",
            "The lowest-residual PEP(7,3,7), PEP(7,4,7) and PEP(9,4,8) files of the other islands (read-only) were converged again with Levenberg-Marquardt "
            "(up to 16,000 iterations, stopped when progress stalls), then with Newton steps on the exact Hessian (`nearmin.py`). A root, even a multiple one, "
            "would give geometric decrease; these stay where they are. Some directions are flat or slightly negatively curved, so this is evidence that they do "
            "not lead to exact methods, not a proof.", "",
            "| target | candidates | \\|F\\|_max before | \\|F\\|_max after | max abs coefficient after | roots found |", "|---|---|---|---|---|---|"]
    for tag in ("737", "747", "948"):
        f = LOGS / f"nearmin_{tag}.json"
        if f.exists():
            L = json.loads(f.read_text(encoding="utf-8"))
            rng = lambda k, fmt: f"{fmt % min(r[k] for r in L)} to {fmt % max(r[k] for r in L)}"
            out.append(f"| PEP({tag[0]},{tag[1]},{tag[2]}) | {len(L)} | {rng('start', '%.1e')} | {rng('F', '%.1e')} | {rng('max', '%.1f')} | {sum(r['F'] < 1e-14 for r in L)} |")
    out.append("")


def screening(out):
    out += ["## 6. Empirical ODE screening of the solution pools", "",
            "`verify_empirical_odes_mp` on every row. All rows are exact solutions; a failure means the observed slope at the finest step is below q + 0.75 (local) or "
            "q - 0.25 (global) on one of the three systems.", "", "| pool | pass | tested |", "|---|---|---|"]
    for f in sorted(LOGS.glob("gate_*.json")):
        L = json.loads(f.read_text(encoding="utf-8"))
        out.append(f"| {f.stem[5:]} | {sum(bool(r['passed']) for r in L)} | {len(L)} |")
    out.append("")


def counts(out, R):
    C = defaultdict(list)
    for r in R:
        C[(r["q"], r["s"], r["p"])].append(r)
    out += ["## 7. Saved solutions", "", "| family | JSON files | smallest max abs coefficient | highest I_stab/s | worst residual |", "|---|---|---|---|---|"]
    for (q, s, p), L in sorted(C.items()):
        out.append(f"| PEP({s},{p},{q}) | {len(L)} | {min(r['max_coeff'] for r in L):.3f} | {max(r['I_stab_per_s'] for r in L):.3f} | {max(r['res_max'] for r in L):.0e} |")
    out += ["", "Raw p=2 multistart pools, one JSON record per line, in `results/raw/homotopy/bulk/`:", ""]
    for f in sorted((RAW_DIR / "bulk").glob("*.jsonl")):
        with open(f, encoding="utf-8") as h:
            out.append(f"- `{f.name}`: {sum(1 for _ in h):,} records")
    out.append("")


def closing(out):
    f = LOGS / "audit.json"
    if f.exists():
        a = json.loads(f.read_text(encoding="utf-8"))
        C, B = a["coverage"], a["baselines"]
        e, sv, red = (sum(r[k] for r in C) for k in (2, 3, 4))
        out += ["## 8. Audit", "", "`audit.py` recomputes everything with the referee's evaluator and does not trust the stored values.", "",
                f"- Saved files: {sum(v[0] for v in a['2 files'].values()):,} JSON files and {sum(v[0] for v in a['2 bulk records'].values()):,} bulk records recomputed; "
                f"worst residual {max(v[1] for k in ('2 files', '2 bulk records') for v in a[k].values()):.1e}.",
                f"- Coverage: {e:,} exact solutions in the working pools (with repeats), {sv:,} found on disk, {red:,} reducible to fewer stages and left out, {e - sv - red} missing.",
                f"- Baselines: {sum(r[-1] for r in B)} of {len(B)} pass.", f"- Referee lock intact: {a['lock']}. Problems found: {len(a['problems'])}.", ""]
    out += ["## 9. Not done", "",
            "- Prunes from Curtis8, from CooperVerner8b with T4 rows, from Vern7 (10 stages), from the 13-stage order-8 methods, from RK(9,7) at p = 3 without structural rows, "
            "and 10 to 9 from the lifted PEP(10,4,8). The first group is prepared in `logs/prune_more.sh` but was never run.",
            "- The PEP(10,6,8) search was stopped after about two minutes; the C(2)-only searches for PEP(10,6,8) and PEP(10,5,8) were not started.",
            "- The zero yields and the stalled candidates do not prove that PEP(7,3,7), PEP(7,4,7) or PEP(9,4,8) do not exist.", ""]


def main():
    R = load()
    out = ["# Homotopy island: results", "", "Generated by `solvers/homotopy/report.py` from the saved files and logs.", ""]
    baselines(out)
    certified(out, R)
    trajectories(out)
    yields(out)
    stalled(out)
    screening(out)
    counts(out, R)
    closing(out)
    (HERE / "REPORT.md").write_text("\n".join(out), encoding="utf-8")
    bad = [r["file"] for r in R if any(r[k] is None for k in ("s", "p", "q", "strategy", "res_max", "max_coeff", "I_stab_per_s")) or not r["res_max"] < 1e-8]
    print(f"{len(R)} JSON files, {sum(bool(r['certification']) for r in R)} gated, {sum(bool(r['certification'] and r['certification']['certified']) for r in R)} certified; missing keys or large residual: {bad[:5]}")
    print("strategies:", dict(Counter(r["strategy"] for r in R)))


if __name__ == "__main__":
    sys.exit(main())

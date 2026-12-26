"""Root source of every row of the optimisation pools, traced through the logs (never guessed).

optimize.py names each task TAG#i, where i is the row of the source pool.  origin_of(tag) follows that index back to the
published method or to the random start the row descends from, and returns one (strategy, origin) pair per row of pools/opt_TAG.npy.

usage: python provenance.py              prints a table: pool, strategy, number of rows
       python provenance.py --relabel    also corrects strategy/origin of the saved PEP(11,4,8) optimisation files"""

from __future__ import annotations

import json
import sys
from collections import Counter
from pathlib import Path
from typing import Callable, Dict, List, Tuple

import numpy as np

from continuation import POOLS
from engine import nvars

LOGS = POOLS.parent / "logs"
OPT = " -> tangent-space optimisation of max|A,b| and I_stab"
Label = Tuple[str, str]

RK97 = ("prune_RK97_manifold_opt", "RK(9,7) Butcher97_sqrt21 -> PEP(8,4,7) by stage pruning on F_PEP=0" + OPT)
D1C2 = ("multistart_D1C2_manifold_opt", "random D(1)+C(2)+b2=0 start" + OPT)
FREE = ("free_multistart_manifold_opt", "random start, no structural assumption" + OPT)
DOP11 = ("prune_DOP853_manifold_opt", "DOP853 (12 stages) -> merge stage 8 into 7 on F_PEP=0 -> PEP(11,4,8)" + OPT)
LIFT11 = ("lift_D1C2_manifold_opt", "random D(1)+C(2) structured PEP(11,4,7) -> PEP(11,4,8) by order lift" + OPT)
DOP10 = ("prune_DOP853_manifold_opt", "DOP853 (12 stages) -> PEP(11,4,8) -> PEP(10,4,8) by stage pruning on F_PEP=0" + OPT)
LIFT104 = ("lift_deflated_manifold_opt", "random S3-structured PEP(10,4,7) -> PEP(10,4,8) by LM + deflated endgame" + OPT)
LIFT105 = ("lift_deflated_manifold_opt", "random S3-structured PEP(10,5,7) -> PEP(10,5,8) by LM + deflated endgame" + OPT)
RAISE105 = ("raise_p_manifold_opt", "lifted PEP(10,4,8) -> PEP(10,5,8) by driving b.(c*Ac^2)-1/15 to 0 on the manifold" + OPT)
DOP115 = ("prune_DOP853_raise_p_manifold_opt", "DOP853 -> PEP(11,4,8) by stage merge -> PEP(11,5,8) by driving b.(c*Ac^2)-1/15 to 0" + OPT)
def _gen(p: int) -> Label:
    return ("free_lift_deflated_manifold_opt", f"random start, no structural assumption: PEP(8,{p},6) -> PEP(8,{p},7) by LM lift + deflated endgame" + OPT)


GEN6 = ("free_lift_deflated_manifold_opt", "C(2)-structured or unstructured random start: PEP(8,6,6) or PEP(8,5,6) -> PEP(8,6,7) by LM lift + deflated endgame" + OPT)
KAP8 = ("lift_deflated_manifold_opt", "kappa-structured PEP(8,2,7) -> PEP(8,2,8) by LM + deflated endgame" + OPT)


def _entries(tag: str) -> List[dict]:
    return [z for z in json.loads((LOGS / f"opt_{tag}.json").read_text(encoding="utf-8")) if z.get("F", 1) < 1e-24]


def _index(z: dict) -> int:
    return int(z["name"].split("#")[1])


def _nearest(x: np.ndarray, X: np.ndarray, n: int) -> Tuple[float, int]:
    d = np.linalg.norm(X[:, :n] - x[:n], axis=1)
    return float(d.min()), int(d.argmin())


def _via(selection: str, s: int, parents: Dict[str, Callable[[], List[Label]]]) -> Callable[[int], Label]:
    """label of row i of a hand-picked selection file, found by matching it to the parent optimisation pools"""
    n = nvars(s)
    S = np.atleast_2d(np.load(POOLS / selection))
    par = [(np.load(POOLS / f"opt_{t}.npy"), lab()) for t, lab in parents.items()]

    def look(i: int) -> Label:
        best = min(((*_nearest(S[i], X, n), lab) for X, lab in par), key=lambda v: v[0])
        assert best[0] < 1e-6, f"{selection} row {i} not found in its parents (distance {best[0]:.1e})"
        return best[2][best[1]]

    return look


def origin_of(tag: str) -> List[Label]:
    E = _entries(tag)
    const = {"c847_a": RK97, "c847_b": D1C2, "c847_c": D1C2, "c857_a": D1C2, "c837_a": FREE, "c1048_a": DOP10, "c1048_b": LIFT104,
             "c1058_a": LIFT105, "c1158_a": DOP115, "c828_a": KAP8, "c928_a": FREE, "c627_a": FREE, "c727_a": FREE,
             "g847_a": _gen(4), "g837_a": _gen(3), "g857_a": _gen(5), "c867_a": GEN6, "c867_b": GEN6}
    if tag in const:
        return [const[tag]] * len(E)
    if tag == "c1148_a":                       # all_11_4_8.npy: rows 0-3 order lifts, 4-7 DOP853 merges
        return [LIFT11 if _index(z) < 4 else DOP11 for z in E]
    if tag == "c1058_b":                       # raise_lift_10_5_8.npy (6 rows) + all_10_5_8_lift.npy
        return [RAISE105 if _index(z) < 6 else LIFT105 for z in E]
    if tag == "c847_top":
        look = _via("top_847.npy", 8, {t: (lambda t=t: origin_of(t)) for t in ("c847_a", "c847_b", "c847_c")})
        return [look(_index(z)) for z in E]
    if tag == "c1148_top":
        look = _via("top_1148.npy", 11, {"c1148_a": lambda: origin_of("c1148_a")})
        return [look(_index(z)) for z in E]
    raise KeyError(tag)


# ---- pools written by fitness.py: names are TAG#i with i = row of the concatenated sources, in the order given on the command line
ASCENT = " -> tangent-space ascent of the arena fitness"
_L = "random start, no structural assumption: PEP(8,%d,6) -> PEP(8,%d,7) by LM lift + deflated endgame"
FIT = {
    "837": (8, 3, 7, 2e-4, [("farm2_free_837_none", ("free_lift_deflated", _L % (3, 3))), ("opt_g837_a", None),
                            ("line_837_a", ("free_lift_deflated_manifold_walk", _L % (3, 3) + ", then steps along the one-dimensional solution curve")),
                            ("opt_c837_a", None), ("pool_8_3_7_free_100000_0_0.5", ("free_multistart", "random start, no structural assumption"))]),
    "847": (8, 4, 7, 2e-4, [("raise_837_847", ("raise_p", "random start, no structural assumption -> PEP(8,3,7) -> ascent of the arena fitness until the "
                                               "order-4 residual vanishes -> PEP(8,4,7) solved exactly from there")),
                            ("farm2_free_847_none", ("free_lift_deflated", _L % (4, 4))), ("opt_g847_a", None), ("opt_c847_a", None), ("opt_c847_b", None),
                            ("opt_c847_c", None), ("opt_c847_top", None)]),
    "857": (8, 5, 7, 2e-4, [("farm2_free_857_none", ("free_lift_deflated", _L % (5, 5))), ("opt_g857_a", None),
                            ("struct_8_5_7", ("multistart_D1C2", "random D(1)+C(2)+b2=0 start")), ("opt_c857_a", None)]),
    "867": (8, 6, 7, 2e-4, [("farm2_str_867_c2", ("C2_lift_deflated", "random start with C(2)+b2=0 rows: PEP(8,6,6) -> PEP(8,6,7) by LM lift + deflated endgame")),
                            ("farm2_str_867_none", ("free_lift_deflated", _L % (6, 6))), ("opt_c867_a", None), ("opt_c867_b", None)]),
    "627": (6, 2, 7, 1e-3, [("pool_6_2_7_free_100000_0_0.5", ("free_multistart", "random start, no structural assumption")), ("opt_c627_a", None)]),
    "727": (7, 2, 7, 1e-3, [("pool_7_2_7_free_100000_0_0.5", ("free_multistart", "random start, no structural assumption")), ("opt_c727_a", None)]),
    "828": (8, 2, 8, 2e-4, [("genuine_8_2_8", ("lift_deflated", "kappa-structured PEP(8,2,7) -> PEP(8,2,8) by LM + deflated endgame")), ("opt_c828_a", None)]),
    "1048": (10, 4, 8, 2e-4, [("opt_c1048_a", None),
                              ("members_c1048", ("prune_DOP853_manifold_walk", "DOP853 -> PEP(11,4,8) -> PEP(10,4,8) by stage pruning, then a random walk on the solution set")),
                              ("all_10_4_8_lift", ("lift_deflated", "random S3-structured PEP(10,4,7) -> PEP(10,4,8) by LM + deflated endgame")), ("opt_c1048_b", None),
                              ("chain_DOP853_10_4_8", ("prune_DOP853_12to11to10", "DOP853 -> PEP(11,4,8) -> PEP(10,4,8) by stage pruning on F_PEP=0"))]),
    "1058": (10, 5, 8, 2e-4, [("opt_c1058_a", None), ("members_c1058", ("lift_deflated_manifold_walk", "lifted PEP(10,5,8), then a random walk on the solution set")),
                              ("raise_lift_10_5_8", ("raise_p", "lifted PEP(10,4,8) -> PEP(10,5,8) by driving b.(c*Ac^2)-1/15 to 0 on the manifold")), ("opt_c1058_b", None)]),
}


def origin_of_fit(tag: str) -> List[Label]:
    """labels for the rows of pools/fit_TAG.npy; the recorded starting fitness of every row is recomputed from its source row"""
    from fitness import fitness

    s, p, q, floor, src = FIT[tag]
    n, X, lab = nvars(s), [], []
    for f, l in src:
        Y = np.atleast_2d(np.load(POOLS / f"{f}.npy"))[:, :n]
        X.append(Y)
        lab += [l] * len(Y) if l else origin_of(f[4:])
    X, out = np.concatenate(X), []
    assert len(X) == len(lab)
    E = json.loads((LOGS / f"fit_{tag}.json").read_text(encoding="utf-8"))
    S = fitness(X[[_index(z) for z in E]], s, p, q, floor)[0]
    for z, v in zip(E, S):
        assert abs(v - z["S0"]) < 1e-6, (tag, z["name"], z["S0"], float(v))
        strategy, origin = lab[_index(z)]
        out.append((strategy if strategy.endswith("_manifold_opt") else strategy.replace("_manifold_walk", "") + "_manifold_opt", origin + ASCENT))
    return out


def relabel_1148() -> None:
    """the first PEP(11,4,8) optimisation files carried an ambiguous origin; replace it by the traced one"""
    from engine import RAW_DIR, pack

    n = nvars(11)
    X = [(np.load(POOLS / f"opt_{t}.npy"), origin_of(t)) for t in ("c1148_a", "c1148_top")]
    for f in sorted(RAW_DIR.glob("PEP_11_4_8_manifold_opt_*.json")):
        r = json.loads(f.read_text(encoding="utf-8"))
        x = pack([[float(v) for v in row] for row in r["A"]], [float(v) for v in r["b"]])
        d, (strategy, origin) = min(((lambda v: (v[0], lab[v[1]]))(_nearest(x, Y, n)) for Y, lab in X), key=lambda v: v[0])
        assert d < 1e-5, (f.name, d)
        r["strategy"], r["origin"] = strategy, origin
        g = f.with_name(f"PEP_11_4_8_{strategy}_{f.stem.split('_')[-1]}.json")
        assert not g.exists()
        g.write_text(json.dumps(r, indent=1), encoding="utf-8")
        f.unlink()
        print(f"  {f.name} -> {g.name} (distance {d:.0e}, max {r['max_coeff']:.3f}, I/s {r['I_stab_per_s']:.3f})")


if __name__ == "__main__":
    for t in ("c847_a", "c847_b", "c847_c", "c847_top", "c857_a", "c837_a", "c627_a", "c727_a", "c1148_a", "c1148_top", "c1158_a", "c1048_a", "c1048_b",
              "c1058_a", "c1058_b", "c828_a", "c928_a"):
        lab, X = origin_of(t), np.load(POOLS / f"opt_{t}.npy")
        assert len(lab) == len(X), (t, len(lab), len(X))
        print(f"{t:10s} {len(X):5d} rows  {dict(Counter(v[0] for v in lab))}")
    for t in FIT:
        lab, X = origin_of_fit(t), np.load(POOLS / f"fit_{t}.npy")
        assert len(lab) == len(X), (t, len(lab), len(X))
        print(f"fit_{t:6s} {len(X):5d} rows  {dict(Counter(v[0] for v in lab))}", flush=True)
    if "--relabel" in sys.argv:
        relabel_1148()

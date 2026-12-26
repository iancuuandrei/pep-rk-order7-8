"""
Asymptotic energy slopes on finer grids for methods that pass the algebraic referee gate but fail the
empirical one (the gate uses h=1/16..1/64 only).  Read-only use of the referee's test systems.

    python fine_slopes.py [file.json ...]      (default: all certified_full==False files of this island)
"""
import glob
import json
import sys
from pathlib import Path

import mpmath as mp

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from referee.oracle import _ode_systems_mp, _rk_step_mp, _to_mpf  # noqa: E402

OUT = Path(__file__).resolve().parents[2] / "results" / "raw" / "algebra"


def slopes(e):
    return [round(float(mp.log(a / b) / mp.log(2)), 2) if b > 0 else None for a, b in zip(e, e[1:])]


def main():
    files = sys.argv[1:] or [f for f in sorted(glob.glob(str(OUT / "*.json"))) if json.load(open(f)).get("certified_full") is False]
    with mp.workdps(60):
        sy = _ode_systems_mp()
        for f in files:
            d = json.load(open(f))
            s, q = d["s"], d["q"]
            A = [[_to_mpf(v) for v in r] for r in d["A"]]
            b = [_to_mpf(v) for v in d["b"]]
            print(Path(f).name, "expected local", q + 1, "global", q)
            for name, sp in sy.items():
                fun, H, y0 = sp["f"], sp["H"], sp["y0"]
                H0 = H(y0)
                loc = [abs(H(_rk_step_mp(fun, y0, mp.mpf(1) / 2**k, A, b)) - H0) for k in range(5, 13)]
                glo = []
                for n in (32, 64, 128, 256, 512, 1024):
                    y, h = list(y0), sp["T_global"] / mp.mpf(n)
                    for _ in range(n):
                        y = _rk_step_mp(fun, y, h, A, b)
                    glo.append(abs(H(y) - H0))
                print(f"   {name:18s} local {slopes(loc)}  global {slopes(glo)}  global err {mp.nstr(glo[0], 2)} .. {mp.nstr(glo[-1], 2)}")


if __name__ == "__main__":
    main()

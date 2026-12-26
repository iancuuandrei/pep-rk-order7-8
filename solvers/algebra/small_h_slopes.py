"""
One-step energy slopes at very small step sizes (h down to 2^-26, 120 digits) for PEP(7,2,7) e151a91078, the only
"alg only" method whose slopes were not asymptotic at h >= 2^-12.  Read-only use of the referee's test systems.
The stored coefficients have 60 digits, i.e. an energy perturbation of about 1e-60*h^2, far below the leading term.
"""
import json, sys
from pathlib import Path
import mpmath as mp
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from referee.oracle import _ode_systems_mp, _rk_step_mp, _to_mpf
OUT = Path(__file__).resolve().parents[2] / "results" / "raw" / "algebra"
with mp.workdps(120):
    sy = _ode_systems_mp()
    for f in sys.argv[1:] or ["PEP_7_2_7_deformed_C2D1_family_e151a91078.json", "PEP_7_2_7_deformed_C2D1_family_d6632e901c.json"]:
        d = json.load(open(OUT / f)); s = d["s"]
        A = [[_to_mpf(v) for v in r] for r in d["A"]]; b = [_to_mpf(v) for v in d["b"]]
        print(f)
        for name, sp in sy.items():
            H0 = sp["H"](sp["y0"])
            ks = list(range(4, 27, 2))
            e = [sp["H"](_rk_step_mp(sp["f"], sp["y0"], mp.mpf(1) / 2**k, A, b)) - H0 for k in ks]
            sl = [mp.nstr(mp.log(abs(e[i] / e[i + 1])) / mp.log(4), 5) for i in range(len(e) - 1)]
            print(f"   {name:18s} slopes 2^-4..2^-26: {' '.join(sl)}   |dH|/h^8 at 2^-26: {mp.nstr(abs(e[-1]) * mp.mpf(2)**(8*26), 3)}   |dH|/h^9 at 2^-4: {mp.nstr(abs(e[0]) * mp.mpf(2)**(9*4), 3)}")

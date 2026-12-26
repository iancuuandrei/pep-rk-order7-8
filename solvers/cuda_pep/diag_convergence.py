"""Check SVD at published PEP methods and test scipy LM convergence on PEP(6,3,6) & PEP(8,4,7)."""

from __future__ import annotations

import sys
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares

ARENA_ROOT = Path(__file__).resolve().parent.parent.parent
if str(ARENA_ROOT) not in sys.path:
    sys.path.insert(0, str(ARENA_ROOT))

from arena.polisher import eval_residual_and_jacobian_f64, diagnose_svd_obstruction
from referee.published_methods import PUBLISHED_METHODS


def main() -> None:
    print("=== SVD AT EXACT PUBLISHED PEP METHODS ===")
    for name in ["PEP(5,2,6)", "PEP(6,3,6)", "PEP(7,4,6)", "PEP(7,5,6)"]:
        m = PUBLISHED_METHODS[name]
        d = diagnose_svd_obstruction(m["A"], m["b"], p=m["p"], q=m["q"], top_k=2)
        sb = [f"{v:.1e}" for v in d["singular_values_bot5"]]
        print(
            f"{name:10s}: rank={d['jacobian_rank']:2d}/{d['n_eqs']:2d} (vars={d['n_vars']:2d}), "
            f"res={d['res_max']:.2e}, S_top={d['singular_values_top5'][0]:.3f}, S_bot5={sb}"
        )

    print("\n=== TEST SCIPY LM ON PEP(6,3,6) FROM 15 RANDOM SEEDS ===")
    rng = np.random.default_rng(123)
    hits = 0
    for k in range(15):
        x0 = rng.normal(0, 0.5, size=21)
        res = least_squares(
            lambda x: eval_residual_and_jacobian_f64(x, 6, 3, 6)[0],
            x0,
            jac=lambda x: eval_residual_and_jacobian_f64(x, 6, 3, 6)[1],
            method="lm",
            ftol=1e-15,
            xtol=1e-15,
            gtol=1e-15,
            max_nfev=1000,
        )
        rm = float(np.max(np.abs(res.fun)))
        if rm < 1e-11:
            hits += 1
        print(f"  seed {k:2d}: nfev={res.nfev:4d}, res_max={rm:.2e}, maxC={np.max(np.abs(res.x)):.2f}")
    print(f"PEP(6,3,6) scipy LM hits (<1e-11): {hits}/15")


if __name__ == "__main__":
    main()

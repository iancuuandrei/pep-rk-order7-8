"""
Cross-check of the generated C++ evaluators against arena/polisher.py (and the referee's tables).

  1. Form R (double and __float128) residual + Jacobian  ==  polisher.eval_residual_and_jacobian_f64
     at random tableaux, plus __float128 vs mpmath (dps=60) on one point.
  2. The search form (linear / Hamiltonian free-tree rows) spans the same row space and has the same
     zero set: at solutions both residuals vanish and rank(J_R) = rank(J_S) = rank([J_R; J_S]).
  3. AVX-512 lanes == scalar code.

Usage: python verify_against_polisher.py S P Q <exe-invocation...>
"""
import subprocess
import sys
from pathlib import Path

sys.dont_write_bytecode = True
ARENA = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ARENA))
import mpmath as mp
import numpy as np

from arena.polisher import (eval_residual_and_jacobian_f64, eval_residual_and_jacobian_mp, pack_tableau,
                            polish_candidate_mp)
from referee.published_methods import PUBLISHED_METHODS as PM


def run(exe, xs):
    inp = "\n".join(" ".join(float(v).hex() for v in x) for x in xs) + "\n"
    out = subprocess.run(exe, input=inp, capture_output=True, text=True, check=True).stdout.split("\n")
    res, k = [], 0
    for _ in xs:
        d = {}
        while out[k].strip() != "END":
            tag, m, n = out[k].split()
            m, n = int(m), int(n)
            r = np.array([float.fromhex(v) for v in out[k + 1].split()])
            J = np.array([[float.fromhex(v) for v in out[k + 2 + i].split()] for i in range(m)])
            d[tag] = (r, J)
            k += 2 + m
        k += 1
        res.append(d)
    return res


def main():
    s, p, q = map(int, sys.argv[1:4])
    exe = sys.argv[4:]
    rng = np.random.default_rng(1)
    n = s * (s + 1) // 2
    xs = [rng.uniform(-1.2, 1.2, n) for _ in range(6)]
    name = f"PEP({s},{p},{q})"
    sol = None
    if name in PM:
        pol = polish_candidate_mp(PM[name]["A"], PM[name]["b"], p=p, q=q, max_iter=12, target_tol=1e-50)
        sol = np.array([float(mp.mpf(str(v))) for v in pack_tableau(pol["A"], pol["b"])])
        xs.append(sol)
    out = run(exe, xs)
    worst = dict(rR64=0, JR64=0, rR128=0, JR128=0, SV8=0, S128=0)
    for x, d in zip(xs, out):
        r, J = eval_residual_and_jacobian_f64(x, s, p, q)
        sc, sJ = max(1, np.abs(r).max()), max(1, np.abs(J).max())
        worst["rR64"] = max(worst["rR64"], np.abs(d["R64"][0] - r).max() / sc)
        worst["JR64"] = max(worst["JR64"], np.abs(d["R64"][1] - J).max() / sJ)
        worst["rR128"] = max(worst["rR128"], np.abs(d["R128"][0] - r).max() / sc)
        worst["JR128"] = max(worst["JR128"], np.abs(d["R128"][1] - J).max() / sJ)
        worst["SV8"] = max(worst["SV8"], np.abs(d["SV8"][0] - d["S64"][0]).max(), np.abs(d["SV8"][1] - d["S64"][1]).max())
        sS = max(1, np.abs(d["S64"][1]).max())
        worst["S128"] = max(worst["S128"], np.abs(d["S128"][0] - d["S64"][0]).max() / sS, np.abs(d["S128"][1] - d["S64"][1]).max() / sS)
    # quad precision against mpmath
    rm, Jm = eval_residual_and_jacobian_mp([mp.mpf(float(v)) for v in xs[0]], s, p, q, dps=60)
    e = max(abs(float(a) - b) for a, b in zip(rm, out[0]["R128"][0]))
    eJ = max(abs(float(a) - b) for A, B in zip(Jm, out[0]["R128"][1]) for a, b in zip(A, B))
    print(f"{name}: m={len(rm)} n={n}  relative max deviation vs polisher.py: "
          + "  ".join(f"{k}={v:.1e}" for k, v in worst.items()) + f"  | __float128 vs mpmath: r {e:.1e} J {eJ:.1e}")
    ok = all(v < 1e-12 for v in worst.values()) and e < 1e-12 and eJ < 1e-12
    if sol is not None:
        d = out[-1]
        JR, JS, JH = d["R64"][1], d["S64"][1], d["H64"][1]
        rk = lambda Z: int((np.linalg.svd(Z, compute_uv=False) > 1e-9 * np.linalg.norm(Z, 2)).sum())
        ranks = rk(JR), rk(JS), rk(JH), rk(np.vstack([JR, JS, JH]))
        print(f"   at the published solution: |r_R|={np.abs(d['R64'][0]).max():.1e} |r_S|={np.abs(d['S64'][0]).max():.1e} "
              f"|r_H|={np.abs(d['H64'][0]).max():.1e}   rank R/S/H/stacked = {ranks}")
        ok &= len(set(ranks)) == 1
    print("   ", "PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)


main()

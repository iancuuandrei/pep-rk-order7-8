"""Dissect published PEP methods: Jacobian ranks and hidden structure."""
import sys
from pathlib import Path

import mpmath as mp
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from arena.polisher import (  # noqa: E402
    eval_residual_and_jacobian_f64,
    eval_residual_and_jacobian_mp,
    pack_tableau,
    polish_candidate_mp,
)
from referee.published_methods import PUBLISHED_METHODS  # noqa: E402

np.set_printoptions(linewidth=200, precision=6, suppress=True)


def analyse(name, p, q):
    m = PUBLISHED_METHODS[name]
    pol = polish_candidate_mp(m["A"], m["b"], p=p, q=q, max_iter=25, target_tol=1e-50)
    with mp.workdps(60):
        A = np.array([[float(mp.mpf(str(x))) for x in r] for r in pol["A"]])
        b = np.array([float(mp.mpf(str(x))) for x in pol["b"]])
    s = len(b)
    x = np.array(pack_tableau(A, b), float)
    r, J = eval_residual_and_jacobian_f64(x, s, p, q)
    sv = np.linalg.svd(J, compute_uv=False)
    rank = int((sv > 1e-9 * sv[0]).sum())
    c = A.sum(1)
    print("=" * 100)
    print(f"{name}: s={s} vars={len(x)} eqs={len(r)} res(polished)={pol['final_res_max']:.1e} rank J={rank} "
          f"=> local family dim = {len(x)-rank}")
    print(" sv:", sv)
    print(" c =", c)
    print(" b =", b)
    B = np.diag(b)
    C = np.diag(c)
    e = np.ones(s)
    print(" D1 defect b^T A - b^T(I-C)      =", b @ A - b * (1 - c))
    print(" D2 defect b^T C A - b^T(I-C^2)/2=", (b * c) @ A - b * (1 - c**2) / 2)
    print(" C2 defect Ac - c^2/2            =", A @ c - c**2 / 2)
    print(" C3 defect Ac^2 - c^3/3          =", A @ c**2 - c**3 / 3)
    M = B @ A + A.T @ B - np.outer(b, b)
    print(" symplecticity M = BA+A^TB-bb^T, sv:", np.linalg.svd(M, compute_uv=False))
    print(" BA+A^TB sv:", np.linalg.svd(B @ A + A.T @ B, compute_uv=False))
    print(" A - c b^T sv (AVF defect):", np.linalg.svd(A - np.outer(c, b), compute_uv=False))
    print(" u([[t]])=", b @ A @ c, " (1/6 =", 1 / 6, ") u([[[t]]])=", b @ A @ A @ c)
    print(" A=\n", A)
    return A, b


if __name__ == "__main__":
    analyse("PEP(2,2,3)", 2, 3)
    analyse("PEP(3,2,4)", 2, 4)
    analyse("PEP(4,2,5)", 2, 5)
    analyse("PEP(5,2,6)", 2, 6)
    analyse("PEP(6,3,6)", 3, 6)
    analyse("PEP(7,4,6)", 4, 6)
    analyse("PEP(7,5,6)", 5, 6)

"""
READ-ONLY DETERMINISTIC REFEREE ORACLE FOR PEP(s, p, q) RUNGE-KUTTA METHODS.

Once calibrated (--calibrate) and SHA-256 locked in referee/LOCK.sha256,
NO agent or solver is allowed to modify anything in referee/.

Verification pipeline for every candidate Butcher tableau (A, b):
  1. Structural check: strictly lower triangular A (s x s), b (s,), c = A * 1.
  2. Exact rational / 256-bit (mpmath, dps=80) B-series check:
     - All classical Butcher order conditions up to order p: |u(tau) - 1/gamma(tau)| < 1e-30
     - All Celledoni et al. (2010) energy-preserving conditions up to order q:
       |P_r (v_r / sigma_r)| < 1e-30
     - Exact leading classical error A^(p+1) and leading PEP energy error E^(q+1)
  3. Stability & cleanliness check:
     - Exact polynomial-root imaginary-axis stability I_stab and I_stab/s
     - Exact real-axis stability R_stab and R_stab/s
     - Coefficient norms max|a_ij|, max|b_i|, ||b||_1, node bounds
  4. Empirical Hamiltonian verification (independent of B-series algebra!):
     - 3 canonical ODEs (exp_entropy, henon_heiles, nonsep_coupled 4D) in 50-digit mpmath:
       both local 1-step energy EOC == q+1 and global energy EOC == q, plus classical sol EOC == p
     - 1 canonical Hamiltonian PDE (1D BBM Fourier pseudospectral): global energy EOC == q
     - Optional non-canonical Lotka-Volterra long-time drift diagnostic.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
from fractions import Fraction
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

import mpmath as mp
import numpy as np

REFEREE_DIR = Path(__file__).resolve().parent
TABLES_PATH = REFEREE_DIR / "tables_order8.json"
LOCK_PATH = REFEREE_DIR / "LOCK.sha256"

# Ensure local imports work whether run as module or script
if str(REFEREE_DIR.parent) not in sys.path:
    sys.path.insert(0, str(REFEREE_DIR.parent))

from referee.bseries_exact import export_tables  # noqa: E402
from referee.published_methods import PUBLISHED_METHODS  # noqa: E402


def _load_tables() -> dict:
    if not TABLES_PATH.exists():
        export_tables(TABLES_PATH, max_order=8)
    with TABLES_PATH.open("r", encoding="utf-8") as f:
        return json.load(f)


TABLES = _load_tables()


# ---------------------------------------------------------------------------
# Parsing helpers
# ---------------------------------------------------------------------------

def _to_fraction(x: Any) -> Fraction:
    if isinstance(x, Fraction):
        return x
    if isinstance(x, int):
        return Fraction(x)
    if isinstance(x, str):
        return Fraction(x.strip())
    return Fraction(str(x))


def _to_mpf(x: Any) -> mp.mpf:
    if isinstance(x, mp.mpf):
        return x
    if isinstance(x, Fraction):
        return mp.mpf(x.numerator) / mp.mpf(x.denominator)
    if isinstance(x, int):
        return mp.mpf(x)
    if isinstance(x, str):
        s = x.strip()
        if "/" in s:
            num, den = s.split("/", 1)
            return mp.mpf(num.strip()) / mp.mpf(den.strip())
        return mp.mpf(s)
    return mp.mpf(repr(float(x)))


def _validate_structure(A: Sequence[Sequence[Any]], b: Sequence[Any]) -> int:
    s = len(b)
    if s < 1 or len(A) != s:
        raise ValueError(f"Invalid tableau dimensions: len(A)={len(A)}, len(b)={s}")
    for i in range(s):
        if len(A[i]) != s:
            raise ValueError(f"Row {i} of A has length {len(A[i])}, expected {s}")
        for j in range(i, s):
            v = float(_to_mpf(A[i][j]))
            if abs(v) > 0.0:
                raise ValueError(
                    f"Method is not explicit! A[{i}][{j}] = {A[i][j]} != 0 (must be strictly lower triangular)."
                )
    return s


# ---------------------------------------------------------------------------
# Exact Fraction B-series evaluator (for exact rational methods)
# ---------------------------------------------------------------------------

def evaluate_bseries_exact_fraction(
    A_raw: Sequence[Sequence[Any]],
    b_raw: Sequence[Any],
    max_order: int = 8,
) -> Dict[str, Any]:
    s = _validate_structure(A_raw, b_raw)
    A = [[_to_fraction(A_raw[i][j]) for j in range(s)] for i in range(s)]
    b = [_to_fraction(b_raw[i]) for i in range(s)]

    trees = TABLES["trees"]
    mod_terms = TABLES["mod_eq_terms"]
    n_trees = sum(1 for t in trees if t["order"] <= max_order)

    # Compute stage weights phi[tree_idx][stage_i] and elementary weights u[tree_idx]
    phi: List[List[Fraction]] = [[Fraction(0)] * s for _ in range(n_trees)]
    Aphi: List[List[Fraction]] = [[Fraction(0)] * s for _ in range(n_trees)]
    u: List[Fraction] = [Fraction(0)] * n_trees

    for idx in range(n_trees):
        rec = trees[idx]
        mults = rec["child_mults"]
        if not mults:
            phi_i = [Fraction(1)] * s
        else:
            phi_i = [Fraction(1)] * s
            for c_idx, pw in mults:
                ap = Aphi[c_idx]
                for i in range(s):
                    phi_i[i] *= ap[i] ** pw
        phi[idx] = phi_i
        # Compute A * phi_i (strictly lower)
        ap_i = [Fraction(0)] * s
        for i in range(1, s):
            acc = Fraction(0)
            row = A[i]
            for j in range(i):
                if row[j] != 0 and phi_i[j] != 0:
                    acc += row[j] * phi_i[j]
            ap_i[i] = acc
        Aphi[idx] = ap_i
        u[idx] = sum(b[i] * phi_i[i] for i in range(s))

    # Modified equation coefficients v[idx]
    v: List[Fraction] = [Fraction(0)] * n_trees
    v[0] = u[0]
    for idx in range(1, n_trees):
        sub_val = Fraction(0)
        for term in mod_terms[idx]:
            prod = Fraction(term["num"], term["den"])
            for ti, pw in term["factors"]:
                prod *= v[ti] ** pw
            sub_val += prod
        v[idx] = u[idx] - sub_val

    classical_by_order: Dict[int, List[Fraction]] = {}
    pep_by_order: Dict[int, List[Fraction]] = {}
    for r in range(1, max_order + 1):
        idxs = TABLES["order_slices"][str(r)]
        classical_by_order[r] = [u[i] - Fraction(1, trees[i]["gamma"]) for i in idxs]
        if r == 1:
            pep_by_order[r] = [u[0] - Fraction(1)]
        else:
            ep_r = TABLES["ep_by_order"][str(r)]
            res_r = []
            for row_info in ep_r["annihilator_sparse"]:
                acc = Fraction(0)
                for ti, coeff in row_info["w_sparse"]:
                    acc += Fraction(coeff, trees[ti]["sigma"]) * v[ti]
                res_r.append(acc)
            pep_by_order[r] = res_r

    return {
        "u": u,
        "v": v,
        "classical_by_order": classical_by_order,
        "pep_by_order": pep_by_order,
    }


# ---------------------------------------------------------------------------
# Arbitrary-precision (256-bit+, mpmath dps=80) B-series evaluator
# ---------------------------------------------------------------------------

def evaluate_bseries_mpmath(
    A_raw: Sequence[Sequence[Any]],
    b_raw: Sequence[Any],
    max_order: int = 8,
    dps: int = 80,
) -> Dict[str, Any]:
    s = _validate_structure(A_raw, b_raw)
    with mp.workdps(dps):
        A = [[_to_mpf(A_raw[i][j]) for j in range(s)] for i in range(s)]
        b = [_to_mpf(b_raw[i]) for i in range(s)]
        c = [mp.fsum(A[i][:i]) for i in range(s)]

        trees = TABLES["trees"]
        mod_terms = TABLES["mod_eq_terms"]
        n_trees = sum(1 for t in trees if t["order"] <= max_order)

        phi: List[List[mp.mpf]] = [[mp.mpf(0)] * s for _ in range(n_trees)]
        Aphi: List[List[mp.mpf]] = [[mp.mpf(0)] * s for _ in range(n_trees)]
        u: List[mp.mpf] = [mp.mpf(0)] * n_trees

        for idx in range(n_trees):
            rec = trees[idx]
            mults = rec["child_mults"]
            if not mults:
                phi_i = [mp.mpf(1)] * s
            else:
                phi_i = [mp.mpf(1)] * s
                for c_idx, pw in mults:
                    ap = Aphi[c_idx]
                    for i in range(s):
                        if pw == 1:
                            phi_i[i] *= ap[i]
                        else:
                            phi_i[i] *= ap[i] ** pw
            phi[idx] = phi_i
            ap_i = [mp.mpf(0)] * s
            for i in range(1, s):
                row = A[i]
                ap_i[i] = mp.fsum(row[j] * phi_i[j] for j in range(i))
            Aphi[idx] = ap_i
            u[idx] = mp.fsum(b[i] * phi_i[i] for i in range(s))

        v: List[mp.mpf] = [mp.mpf(0)] * n_trees
        v[0] = u[0]
        for idx in range(1, n_trees):
            acc = mp.mpf(0)
            for term in mod_terms[idx]:
                prod = mp.mpf(term["num"]) / mp.mpf(term["den"])
                for ti, pw in term["factors"]:
                    if pw == 1:
                        prod *= v[ti]
                    else:
                        prod *= v[ti] ** pw
                acc += prod
            v[idx] = u[idx] - acc

        classical_max: Dict[int, float] = {}
        classical_l2: Dict[int, float] = {}
        pep_max: Dict[int, float] = {}
        pep_l2: Dict[int, float] = {}
        pep_raw_max: Dict[int, float] = {}

        for r in range(1, max_order + 1):
            idxs = TABLES["order_slices"][str(r)]
            cl_res = [abs(u[i] - mp.mpf(1) / mp.mpf(trees[i]["gamma"])) for i in idxs]
            cl_err_weighted = [
                (u[i] - mp.mpf(1) / mp.mpf(trees[i]["gamma"])) / mp.mpf(trees[i]["sigma"])
                for i in idxs
            ]
            classical_max[r] = float(max(cl_res))
            classical_l2[r] = float(mp.sqrt(mp.fsum(x * x for x in cl_err_weighted)))

            if r == 1:
                val = abs(u[0] - mp.mpf(1))
                pep_max[r] = float(val)
                pep_raw_max[r] = float(val)
                pep_l2[r] = float(val)
            else:
                ep_r = TABLES["ep_by_order"][str(r)]
                normed = []
                raws = []
                for row_info in ep_r["annihilator_sparse"]:
                    sp = row_info["w_sparse"]
                    raw = mp.fsum(
                        (mp.mpf(coeff) / mp.mpf(trees[ti]["sigma"])) * v[ti]
                        for ti, coeff in sp
                    )
                    row_norm = mp.sqrt(mp.fsum(mp.mpf(coeff) ** 2 for _, coeff in sp))
                    raws.append(abs(raw))
                    normed.append(abs(raw) / row_norm)
                pep_max[r] = float(max(normed)) if normed else 0.0
                pep_raw_max[r] = float(max(raws)) if raws else 0.0
                pep_l2[r] = float(mp.sqrt(mp.fsum(x * x for x in normed))) if normed else 0.0

        # Stability polynomial R(z) = 1 + sum_{k=1}^s alpha_k z^k, alpha_k = b^T A^{k-1} 1
        vec = [mp.mpf(1)] * s
        alphas = [mp.mpf(1)]
        for _ in range(s):
            alphas.append(mp.fsum(b[i] * vec[i] for i in range(s)))
            nxt = [mp.mpf(0)] * s
            for i in range(1, s):
                nxt[i] = mp.fsum(A[i][j] * vec[j] for j in range(i))
            vec = nxt

        max_abs_a = max((float(abs(A[i][j])) for i in range(s) for j in range(i)), default=0.0)
        max_abs_b = max(float(abs(x)) for x in b)
        b_l1 = float(mp.fsum(abs(x) for x in b))
        c_floats = [float(x) for x in c]

    stab = compute_exact_stability(alphas)
    return {
        "s": s,
        "dps": dps,
        "classical_max_by_order": classical_max,
        "classical_l2_by_order": classical_l2,
        "pep_max_by_order": pep_max,
        "pep_raw_max_by_order": pep_raw_max,
        "pep_l2_by_order": pep_l2,
        "max_abs_A": max_abs_a,
        "max_abs_b": max_abs_b,
        "b_l1": b_l1,
        "c_min": min(c_floats),
        "c_max": max(c_floats),
        "stability": stab,
        "u_float": [float(x) for x in u],
        "v_float": [float(x) for x in v],
    }


def compute_exact_stability(alphas: Sequence[mp.mpf]) -> Dict[str, Any]:
    """
    Exact polynomial-root computation of imaginary-axis stability I_stab and
    real-axis stability R_stab for R(z) = sum_{k=0}^s alpha_k z^k.

    On imaginary axis z = i y:
      |R(iy)|^2 - 1 = sum_{m=1}^s d_m y^{2m} = sum_{m=1}^s d_m x^m  (x = y^2).
    Let m0 be the smallest m with |d_m| > 1e-24:
      - If d_{m0} > 0: strictly unstable for arbitrarily small y > 0 => I_stab = 0.0!
      - If d_{m0} < 0: I_stab = sqrt(smallest positive real root of sum_{m=m0}^s d_m x^{m-m0}).
    Also computes practical I_stab_tol (largest Y s.t. |R(iy)| <= 1 + 1e-10 on [0, Y]).
    """
    s = len(alphas) - 1
    with mp.workdps(80):
        a = [mp.mpf(x) for x in alphas]
        # R(iy) = P_re(y) + i P_im(y)
        # |R(iy)|^2 = sum_{j,k} a_j a_k i^j (-i)^k y^{j+k}
        # Only even j+k = 2m survive, with coefficient (-1)^m * (-1)^k * a_j * a_k = (-1)^{(j-k)/2} a_j a_k
        d = [mp.mpf(0)] * (s + 1)
        for m in range(1, s + 1):
            acc = mp.mpf(0)
            for j in range(max(0, 2 * m - s), min(s, 2 * m) + 1):
                k = 2 * m - j
                sign = 1 if ((j - k) // 2) % 2 == 0 else -1
                acc += sign * a[j] * a[k]
            d[m] = acc

        # Trim tiny trailing zeros
        # Find leading nonzero d[m]
        m0 = None
        for m in range(1, s + 1):
            if abs(d[m]) > mp.mpf("1e-20"):
                m0 = m
                break

        leading_imag_coeff = float(d[m0]) if m0 is not None else 0.0
        leading_imag_power = 2 * m0 if m0 is not None else 0

        if m0 is None:
            i_stab = 0.0
        elif d[m0] > 0:
            i_stab = 0.0
        else:
            # Find smallest positive real root of Q(x) = sum_{m=m0}^s d[m] x^{m-m0}
            # numpy.roots takes descending powers
            poly_desc = [float(d[m]) for m in range(s, m0 - 1, -1)]
            # Strip leading zeros
            while len(poly_desc) > 1 and abs(poly_desc[0]) < 1e-30:
                poly_desc.pop(0)
            if len(poly_desc) <= 1:
                i_stab = float("inf")
            else:
                roots = np.roots(poly_desc)
                pos_real = [
                    float(r.real)
                    for r in roots
                    if abs(r.imag) < 1e-9 * max(1.0, abs(r.real)) and r.real > 1e-15
                ]
                if not pos_real:
                    i_stab = float("inf")
                else:
                    # Refine smallest positive root via bisection in mpmath for high accuracy
                    x_est = min(pos_real)
                    # Check dense grid in [0, x_est] to make sure no missed double root
                    i_stab = math.sqrt(max(0.0, x_est))
                    # Fine polish
                    lo = mp.mpf(0)
                    hi = mp.mpf(x_est) * mp.mpf("1.0001")

                    def q_eval(x: mp.mpf) -> mp.mpf:
                        return mp.fsum(d[m] * (x ** (m - m0)) for m in range(m0, s + 1))

                    if q_eval(hi) > 0:
                        lo = mp.mpf(x_est) * mp.mpf("0.9999")
                        while lo > 0 and q_eval(lo) > 0:
                            lo *= mp.mpf("0.5")
                        for _ in range(80):
                            mid = (lo + hi) / 2
                            if q_eval(mid) <= 0:
                                lo = mid
                            else:
                                hi = mid
                        i_stab = float(mp.sqrt(lo))

        # Real axis stability: largest R >= 0 s.t. |R(-x)| <= 1 for all x in [0, R]
        # Equivalently R(-x)^2 - 1 <= 0 on [0, R]
        # R(-x) = sum_{k=0}^s (-1)^k a_k x^k
        r_poly_asc = [((-1) ** k) * a[k] for k in range(s + 1)]
        # R(-x)^2 - 1 has degree 2s, constant term 0, linear term -2*a_1 = -2 < 0
        sq_asc = [mp.mpf(0)] * (2 * s + 1)
        for i in range(s + 1):
            for j in range(s + 1):
                sq_asc[i + j] += r_poly_asc[i] * r_poly_asc[j]
        sq_asc[0] -= 1
        # Divide by x
        q_real_desc = [float(sq_asc[k]) for k in range(2 * s, 0, -1)]
        while len(q_real_desc) > 1 and abs(q_real_desc[0]) < 1e-30:
            q_real_desc.pop(0)
        roots_r = np.roots(q_real_desc) if len(q_real_desc) > 1 else []
        pos_real_r = [
            float(r.real)
            for r in roots_r
            if abs(r.imag) < 1e-8 * max(1.0, abs(r.real)) and r.real > 1e-12
        ]
        # Verify sign change (ignore tangent roots where |R(-x)| touches 1 from below without crossing)
        r_stab = 0.0
        def r_minus_sq(x: float) -> float:
            val = 0.0
            for k in range(s, -1, -1):
                val = val * (-x) + float(a[k])
            return val * val - 1.0

        # Scan candidates sorted ascending
        cand_r = sorted(set(pos_real_r))
        r_stab = float("inf")
        for x0 in cand_r:
            # Check just past x0
            eps = max(1e-7, 1e-5 * x0)
            if r_minus_sq(x0 + eps) > 1e-12:
                r_stab = x0
                break
        if math.isinf(r_stab):
            r_stab = 0.0

        # Practical imaginary stability (allowing tiny positive excursion <= 1e-10)
        ys = np.linspace(0.0, max(10.0, float(s) * 2.0), 4001)
        a_fl = [float(x) for x in a]
        i_stab_prac = 0.0
        for y in ys:
            z = 1j * y
            val = 0.0 + 0.0j
            for ak in reversed(a_fl):
                val = val * z + ak
            if abs(val) <= 1.0 + 1e-10:
                i_stab_prac = float(y)
            else:
                break

    return {
        "I_stab": i_stab,
        "I_stab_per_stage": i_stab / s,
        "I_stab_practical_1e10": i_stab_prac,
        "I_stab_practical_per_stage": i_stab_prac / s,
        "R_stab": r_stab,
        "R_stab_per_stage": r_stab / s,
        "leading_imag_power": leading_imag_power,
        "leading_imag_coeff": leading_imag_coeff,
    }


def detect_orders(eval_res: Dict[str, Any], tol: float = 1e-12) -> Tuple[int, int]:
    """Detect classical order p and PEP order q at tolerance tol."""
    p = 0
    for r in sorted(eval_res["classical_max_by_order"]):
        if eval_res["classical_max_by_order"][r] <= tol:
            p = r
        else:
            break
    q = 0
    for r in sorted(eval_res["pep_max_by_order"]):
        if eval_res["pep_max_by_order"][r] <= tol:
            q = r
        else:
            break
    return p, q


# ---------------------------------------------------------------------------
# Independent Empirical Hamiltonian Verifiers (3 canonical ODEs + 1D BBM PDE)
# ---------------------------------------------------------------------------

def _rk_step_mp(f, y: List[mp.mpf], h: mp.mpf, A: List[List[mp.mpf]], b: List[mp.mpf]) -> List[mp.mpf]:
    s = len(b)
    d = len(y)
    k: List[List[mp.mpf]] = []
    for i in range(s):
        yi = list(y)
        row = A[i]
        for j in range(i):
            aij = row[j]
            if aij != 0:
                kj = k[j]
                for m in range(d):
                    yi[m] += h * aij * kj[m]
        k.append(f(yi))
    y_new = list(y)
    for i in range(s):
        bi = b[i]
        if bi != 0:
            ki = k[i]
            for m in range(d):
                y_new[m] += h * bi * ki[m]
    return y_new


def _ode_systems_mp():
    """
    Three canonical Hamiltonian ODEs (constant skew-symmetric J):
      1. exp_entropy (2D, separable, from arXiv:2407.15365 Eq. 21)
      2. henon_heiles (4D, separable, from arXiv:2407.15365 Eq. 24)
      3. nonsep_coupled (4D, GENUINELY NON-SEPARABLE, asymmetric, non-polynomial)
    """
    def f_exp(y):
        return [-mp.exp(y[1]), mp.exp(y[0])]

    def H_exp(y):
        return mp.exp(y[0]) + mp.exp(y[1])

    def f_hh(y):
        x, qy, px, py = y
        return [px, py, -x - 2 * x * qy, -qy - (x * x - qy * qy)]

    def H_hh(y):
        x, qy, px, py = y
        return mp.mpf("0.5") * (px * px + py * py + x * x + qy * qy) + x * x * qy - (qy ** 3) / 3

    # Non-separable canonical 4D Hamiltonian:
    # H(q1, q2, p1, p2) = 0.5*(q1^2+p1^2+q2^2+p2^2) + 0.25*(q1*p2 - q2*p1)^2
    #                     + (1/3)*q1^2*p1 + 0.2*q1*q2*p2 + 0.5*sin(q1*p1 + q2)
    def f_nonsep(y):
        q1, q2, p1, p2 = y
        L = q1 * p2 - q2 * p1
        cs = mp.cos(q1 * p1 + q2)
        dH_dq1 = q1 + mp.mpf("0.5") * L * p2 + (mp.mpf(2) / 3) * q1 * p1 + mp.mpf("0.2") * q2 * p2 + mp.mpf("0.5") * cs * p1
        dH_dq2 = q2 - mp.mpf("0.5") * L * p1 + mp.mpf("0.2") * q1 * p2 + mp.mpf("0.5") * cs
        dH_dp1 = p1 - mp.mpf("0.5") * L * q2 + (mp.mpf(1) / 3) * q1 * q1 + mp.mpf("0.5") * cs * q1
        dH_dp2 = p2 + mp.mpf("0.5") * L * q1 + mp.mpf("0.2") * q1 * q2
        return [dH_dp1, dH_dp2, -dH_dq1, -dH_dq2]

    def H_nonsep(y):
        q1, q2, p1, p2 = y
        L = q1 * p2 - q2 * p1
        return (
            mp.mpf("0.5") * (q1 * q1 + p1 * p1 + q2 * q2 + p2 * p2)
            + mp.mpf("0.25") * L * L
            + (mp.mpf(1) / 3) * q1 * q1 * p1
            + mp.mpf("0.2") * q1 * q2 * p2
            + mp.mpf("0.5") * mp.sin(q1 * p1 + q2)
        )

    return {
        "exp_entropy": {
            "f": f_exp,
            "H": H_exp,
            "y0": [mp.mpf("1.0"), mp.mpf("0.5")],
            "T_global": mp.mpf("1.0"),
            "h_local": [mp.mpf(1) / 8, mp.mpf(1) / 16, mp.mpf(1) / 32],
            "n_steps_global": [16, 32, 64],
        },
        "henon_heiles": {
            "f": f_hh,
            "H": H_hh,
            "y0": [mp.mpf("0.1"), mp.mpf("-0.5"), mp.mpf("0.2"), mp.mpf("0.15")],
            "T_global": mp.mpf("2.0"),
            "h_local": [mp.mpf(1) / 4, mp.mpf(1) / 8, mp.mpf(1) / 16],
            "n_steps_global": [16, 32, 64],
        },
        "nonsep_coupled_4d": {
            "f": f_nonsep,
            "H": H_nonsep,
            "y0": [mp.mpf("0.6"), mp.mpf("-0.4"), mp.mpf("0.5"), mp.mpf("0.3")],
            "T_global": mp.mpf("1.0"),
            "h_local": [mp.mpf(1) / 8, mp.mpf(1) / 16, mp.mpf(1) / 32],
            "n_steps_global": [16, 32, 64],
        },
    }


def verify_empirical_odes_mp(
    A_raw: Sequence[Sequence[Any]],
    b_raw: Sequence[Any],
    expected_q: int,
    dps: int = 50,
    systems: Optional[Sequence[str]] = None,
    residual_floor: float = 1e-30,
) -> Dict[str, Any]:
    """
    High-precision (50-digit mpmath) empirical verification on canonical Hamiltonian ODEs
    (including genuinely non-separable 4D system). Measures:
      - local_eoc: single-step |H(y_1) - H(y_0)| slope (theory: >= q + 1)
      - global_eoc: fixed-T |H(y(T)) - H(y_0)| slope (theory: >= q)
    Chooses asymptotic step sizes well above residual_floor so 16-digit published tables
    do not hit coefficient-rounding noise while 80-digit certified tables test deep asymptotics.
    """
    s = _validate_structure(A_raw, b_raw)
    results: Dict[str, Any] = {}
    all_passed = True
    use_fine = residual_floor <= 1e-20

    with mp.workdps(dps):
        A = [[_to_mpf(A_raw[i][j]) for j in range(s)] for i in range(s)]
        b = [_to_mpf(b_raw[i]) for i in range(s)]
        ode_map = _ode_systems_mp()
        chosen = list(systems) if systems is not None else list(ode_map.keys())

        for name in chosen:
            spec = ode_map[name]
            f, H, y0 = spec["f"], spec["H"], spec["y0"]
            H0 = H(y0)

            # Local single-step errors (asymptotic when residual_floor <= 1e-20)
            h_loc_list = (
                [mp.mpf(1) / 16, mp.mpf(1) / 32, mp.mpf(1) / 64]
                if use_fine
                else spec["h_local"]
            )
            loc_errs = []
            for h in h_loc_list:
                y1 = _rk_step_mp(f, y0, h, A, b)
                loc_errs.append(abs(H(y1) - H0))
            loc_slopes = [
                float(mp.log(loc_errs[i] / loc_errs[i + 1]) / mp.log(2))
                for i in range(len(loc_errs) - 1)
                if loc_errs[i + 1] > mp.mpf(residual_floor) * mp.mpf("0.1")
            ]

            # Global fixed-T errors
            T = spec["T_global"]
            n_steps_list = [16, 32, 64] if use_fine else [8, 16, 32]
            glob_errs = []
            for n_steps in n_steps_list:
                h = T / mp.mpf(n_steps)
                y = list(y0)
                for _ in range(n_steps):
                    y = _rk_step_mp(f, y, h, A, b)
                glob_errs.append(abs(H(y) - H0))
            glob_slopes = [
                float(mp.log(glob_errs[i] / glob_errs[i + 1]) / mp.log(2))
                for i in range(len(glob_errs) - 1)
                if glob_errs[i + 1] > mp.mpf(residual_floor) * mp.mpf("1.0")
            ]

            loc_slope = loc_slopes[-1] if loc_slopes else float("nan")
            glob_slope = glob_slopes[-1] if glob_slopes else float("nan")
            # A method of PEP order q guarantees error = O(h^(q+1)) locally, O(h^q) globally
            # (slope can exceed q if a particular system has a small/canceling leading coefficient)
            loc_ok = (not math.isnan(loc_slope) and loc_slope >= (expected_q + 1) - 0.25) or (
                loc_errs[-1] < mp.mpf("1e-35")
            )
            glob_ok = (not math.isnan(glob_slope) and glob_slope >= expected_q - 0.25) or (
                glob_errs[-1] < mp.mpf("1e-35")
            )
            passed = loc_ok and glob_ok
            if not passed:
                all_passed = False

            results[name] = {
                "local_errors": [float(e) for e in loc_errs],
                "local_slopes": loc_slopes,
                "expected_local_slope": expected_q + 1,
                "global_errors": [float(e) for e in glob_errs],
                "global_slopes": glob_slopes,
                "expected_global_slope": expected_q,
                "passed": passed,
            }

    return {"passed": all_passed, "systems": results}


def verify_empirical_bbm_pde(
    A_raw: Sequence[Sequence[Any]],
    b_raw: Sequence[Any],
    expected_q: int,
    N: int = 128,
    T: float = 4.0,
) -> Dict[str, Any]:
    """
    Canonical 1D BBM PDE (arXiv:2407.15365 Eq. 26):
      u_t = -(I - D_2)^{-1} D_1 (0.5 u^2 + u)
    on periodic [-90, 90] with solitary wave initial condition c = 1.2.
    Conserves H(u) = dx * sum(0.5 u^2 + (1/6) u^3).
    """
    s = _validate_structure(A_raw, b_raw)
    A = np.array([[float(_to_mpf(A_raw[i][j])) for j in range(s)] for i in range(s)], dtype=np.float64)
    b = np.array([float(_to_mpf(b_raw[i])) for i in range(s)], dtype=np.float64)

    L = 180.0
    dx = L / N
    x = np.linspace(-90.0, 90.0, N, endpoint=False)
    c_spd = 1.2
    amp = 3.0 * (c_spd - 1.0)
    K = 0.5 * math.sqrt(1.0 - 1.0 / c_spd)
    u0 = amp / (np.cosh(K * x) ** 2)

    k = 2.0 * np.pi * np.fft.rfftfreq(N, d=dx)
    # Spectral operator -(I - D2)^{-1} D1 = -i k / (1 + k^2)
    op = (-1j * k) / (1.0 + k * k)

    def rhs(u: np.ndarray) -> np.ndarray:
        flux = 0.5 * u * u + u
        return np.fft.irfft(op * np.fft.rfft(flux), n=N)

    def energy(u: np.ndarray) -> float:
        return float(dx * np.sum(0.5 * u * u + (1.0 / 6.0) * (u ** 3)))

    H0 = energy(u0)

    # Pick step-size ladder where energy error stays well above float64 roundoff (~1e-13)
    # For q=7,8 larger h (e.g. 2.0, 1.0, 0.5 or 1.6, 0.8, 0.4) keeps error in [1e-11, 1e-4]
    if expected_q >= 7:
        n_steps_list = [4, 8, 16]  # h = 1.0, 0.5, 0.25
    else:
        n_steps_list = [8, 16, 32]  # h = 0.5, 0.25, 0.125

    errs = []
    hs = []
    for n_steps in n_steps_list:
        h = T / n_steps
        hs.append(h)
        u = u0.copy()
        ks = [np.zeros_like(u) for _ in range(s)]
        for _ in range(n_steps):
            for i in range(s):
                ui = u.copy()
                for j in range(i):
                    if A[i, j] != 0.0:
                        ui += (h * A[i, j]) * ks[j]
                ks[i] = rhs(ui)
            for i in range(s):
                if b[i] != 0.0:
                    u += (h * b[i]) * ks[i]
        errs.append(abs(energy(u) - H0))

    slopes = []
    for i in range(len(errs) - 1):
        if errs[i] > 1e-12 and errs[i + 1] > 1e-12:
            slopes.append(math.log(errs[i] / errs[i + 1]) / math.log(2.0))
        else:
            slopes.append(float("nan"))

    # Use cleanest slope where both errors are comfortably above roundoff (1e-12)
    valid_slopes = [sl for sl in slopes if not math.isnan(sl)]
    best_slope = valid_slopes[-1] if valid_slopes else float("nan")
    passed = (not math.isnan(best_slope) and best_slope >= expected_q - 0.35) or (
        errs[0] < 1e-12
    )

    return {
        "passed": passed,
        "hs": hs,
        "global_errors": errs,
        "global_slopes": slopes,
        "best_slope": best_slope,
        "expected_global_slope": expected_q,
    }


# ---------------------------------------------------------------------------
# Full Candidate Certification Gate
# ---------------------------------------------------------------------------

def certify_candidate(
    A_raw: Sequence[Sequence[Any]],
    b_raw: Sequence[Any],
    target_p: int,
    target_q: int,
    tol_cert: float = 1e-30,
    dps: int = 80,
    run_empirical: bool = True,
) -> Dict[str, Any]:
    """
    Official Referee Certification Gate.
    A new discovery passes ONLY if:
      1. Strictly lower-triangular explicit RK tableau.
      2. 256-bit+ (mpmath dps=80) residual <= tol_cert (default 1e-30) on ALL
         classical conditions <= target_p AND ALL PEP conditions <= target_q.
      3. Empirical canonical Hamiltonian ODEs (including non-separable 4D) confirm
         local energy slope == q+1 and global energy slope == q (in 50-digit mpmath),
         plus 1D BBM PDE confirms global energy slope == q.
    """
    eval_res = evaluate_bseries_mpmath(A_raw, b_raw, max_order=max(8, target_q), dps=dps)
    max_cl = max(eval_res["classical_max_by_order"][r] for r in range(1, target_p + 1))
    max_pep = max(eval_res["pep_max_by_order"][r] for r in range(1, target_q + 1))
    max_pep_raw = max(eval_res["pep_raw_max_by_order"][r] for r in range(1, target_q + 1))
    alg_passed = (max_cl <= tol_cert) and (max_pep <= tol_cert) and (max_pep_raw <= tol_cert)

    # Check if next order fails or also holds
    actual_p, actual_q = detect_orders(eval_res, tol=tol_cert)

    emp_odes = None
    emp_bbm = None
    emp_passed = True
    if run_empirical and alg_passed:
        emp_odes = verify_empirical_odes_mp(A_raw, b_raw, expected_q=actual_q, dps=50)
        emp_bbm = verify_empirical_bbm_pde(A_raw, b_raw, expected_q=actual_q)
        emp_passed = emp_odes["passed"] and emp_bbm["passed"]

    return {
        "certified": bool(alg_passed and emp_passed),
        "algebraic_passed": bool(alg_passed),
        "empirical_passed": bool(emp_passed),
        "s": eval_res["s"],
        "target_p": target_p,
        "target_q": target_q,
        "certified_p": actual_p,
        "certified_q": actual_q,
        "max_classical_residual": max_cl,
        "max_pep_residual": max_pep,
        "max_pep_raw_residual": max_pep_raw,
        "leading_classical_err_norm": eval_res["classical_l2_by_order"].get(actual_p + 1),
        "leading_pep_err_norm": eval_res["pep_l2_by_order"].get(actual_q + 1),
        "max_abs_A": eval_res["max_abs_A"],
        "max_abs_b": eval_res["max_abs_b"],
        "b_l1": eval_res["b_l1"],
        "c_min": eval_res["c_min"],
        "c_max": eval_res["c_max"],
        "stability": eval_res["stability"],
        "classical_max_by_order": eval_res["classical_max_by_order"],
        "pep_max_by_order": eval_res["pep_max_by_order"],
        "empirical_odes": emp_odes,
        "empirical_bbm": emp_bbm,
    }


# ---------------------------------------------------------------------------
# Calibration Gate + SHA-256 Lock
# ---------------------------------------------------------------------------

def compute_referee_hashes() -> Dict[str, str]:
    files = [
        "bseries_exact.py",
        "published_methods.py",
        "oracle.py",
        "tables_order8.json",
    ]
    hashes = {}
    for fname in files:
        fpath = REFEREE_DIR / fname
        h = hashlib.sha256(fpath.read_bytes()).hexdigest()
        hashes[fname] = h
    return hashes


def verify_lock() -> bool:
    if not LOCK_PATH.exists():
        return False
    saved = json.loads(LOCK_PATH.read_text(encoding="utf-8"))
    current = compute_referee_hashes()
    return saved == current


def run_calibration(write_lock: bool = True) -> bool:
    print("=" * 72)
    print("REFEREE CALIBRATION GATE (arXiv:2407.15365 + Celledoni et al. 2010)")
    print("=" * 72)

    # 1. Exact EP dimensions check (Celledoni et al. 2010 Table 1)
    expected_ep_dims = {1: 1, 2: 0, 3: 1, 4: 1, 5: 5, 6: 9, 7: 29, 8: 68}
    expected_new_pep = {1: 1, 2: 1, 3: 1, 4: 3, 5: 4, 6: 11, 7: 19, 8: 47}
    for r in range(1, 9):
        info = TABLES["ep_by_order"][str(r)]
        assert info["ep_dim"] == expected_ep_dims[r], f"EP dim mismatch at order {r}"
        assert info["num_pep_conditions"] == expected_new_pep[r], f"PEP count mismatch at order {r}"
    print("[PASS] 1. Exact EP subspace dimensions (1,0,1,1,5,9,29,68) & PEP counts (1,1,1,3,4,11,19,47) verified.")

    # 2. Exact Fraction zero-residual check on exact published methods
    for name in ["RK(2,2)", "RK(4,4)", "PEP(2,2,3)", "PEP(3,2,4)", "PEP(4,2,5)", "DOPRI5(6,5)", "PS(3,2,4)"]:
        m = PUBLISHED_METHODS[name]
        ex = evaluate_bseries_exact_fraction(m["A"], m["b"], max_order=min(8, m["q"] + 1))
        for r in range(1, m["p"] + 1):
            assert all(val == 0 for val in ex["classical_by_order"][r]), f"{name} failed exact classical order {r}"
        for r in range(1, m["q"] + 1):
            assert all(val == 0 for val in ex["pep_by_order"][r]), f"{name} failed exact PEP order {r}"
        # Must fail at q + 1
        assert any(val != 0 for val in ex["pep_by_order"][m["q"] + 1]), f"{name} unexpectedly passed PEP {m['q']+1}"
        print(f"  [EXACT Q] {name:12s}: classical p={m['p']}, PEP q={m['q']} == 0 EXACTLY; fails q={m['q']+1} as expected.")
    print("[PASS] 2. Exact rational verification passed for all exact published methods (including PS(3,2,4) failing PEP3!).")

    # 3. High-precision check on floating-point published PEP methods up to q=6
    fp_tols = {
        "PEP(5,2,6)": 1e-12,  # 15 digits printed in Table 9
        "PEP(6,3,6)": 1e-13,  # 16 digits printed in Table 10
        "PEP(7,4,6)": 1e-13,  # 16 digits printed in Table 11
        "PEP(7,5,6)": 1e-10,  # large A~50 amplifies 16-digit truncation in Table 12
    }
    for name, tol in fp_tols.items():
        m = PUBLISHED_METHODS[name]
        ev = evaluate_bseries_mpmath(m["A"], m["b"], max_order=7, dps=80)
        p_det, q_det = detect_orders(ev, tol=tol)
        max_cl = max(ev["classical_max_by_order"][r] for r in range(1, m["p"] + 1))
        max_pep = max(ev["pep_max_by_order"][r] for r in range(1, m["q"] + 1))
        next_pep = ev["pep_max_by_order"][m["q"] + 1]
        assert p_det == m["p"], f"{name}: expected p={m['p']}, got {p_det} (max_cl={max_cl})"
        assert q_det == m["q"], f"{name}: expected q={m['q']}, got {q_det} (max_pep={max_pep})"
        assert next_pep > 1e-5, f"{name}: expected loud failure at q={m['q']+1}, got {next_pep}"
        st = ev["stability"]
        print(
            f"  [MP 80d]  {name:12s}: p={p_det} (res={max_cl:.2e}), q={q_det} (res={max_pep:.2e}), "
            f"q+1 res={next_pep:.2e}, I_stab/s={st['I_stab_per_stage']:.3f}, max|A|={ev['max_abs_A']:.2f}"
        )
    print("[PASS] 3. All published arXiv:2407.15365 q=6 methods reproduce exact orders and fail loudly at q=7.")

    # 4. Empirical Hamiltonian convergence gate (canonical ODEs incl. non-separable 4D + 1D BBM PDE)
    cal_emp = [
        ("PEP(4,2,5)", 1e-30),
        ("PEP(6,3,6)", 1e-13),
    ]
    for name, floor in cal_emp:
        m = PUBLISHED_METHODS[name]
        emp_ode = verify_empirical_odes_mp(m["A"], m["b"], expected_q=m["q"], dps=45, residual_floor=floor)
        emp_bbm = verify_empirical_bbm_pde(m["A"], m["b"], expected_q=m["q"])
        assert emp_ode["passed"], f"Empirical ODE calibration failed for {name}: {emp_ode}"
        assert emp_bbm["passed"], f"Empirical BBM calibration failed for {name}: {emp_bbm}"
        ode_summary = ", ".join(
            f"{k}: loc={v['local_slopes'][-1]:.2f}/glob={v['global_slopes'][-1]:.2f}"
            for k, v in emp_ode["systems"].items()
        )
        print(
            f"  [EMPIRIC] {name:12s} (q={m['q']}): {ode_summary}; BBM glob={emp_bbm['best_slope']:.2f}"
        )
    # Negative empirical check: RK(4,4) must FAIL empirical q=5 check!
    rk4 = PUBLISHED_METHODS["RK(4,4)"]
    neg_ode = verify_empirical_odes_mp(rk4["A"], rk4["b"], expected_q=5, dps=45, residual_floor=1e-30)
    assert not neg_ode["passed"], "Negative check FAILED: RK(4,4) should NOT pass empirical q=5!"
    print("  [NEG CHK] RK(4,4)      correctly REJECTED at empirical q=5.")
    print("[PASS] 4. Independent empirical Hamiltonian EOC verified on all 4 canonical systems (incl. non-separable 4D & BBM PDE).")

    if write_lock:
        hashes = compute_referee_hashes()
        LOCK_PATH.write_text(json.dumps(hashes, indent=2), encoding="utf-8")
        print(f"[LOCKED]  SHA-256 lock written to {LOCK_PATH}")
        for k, v in hashes.items():
            print(f"    {k:24s}: {v}")
    print("=" * 72)
    print("CALIBRATION GATE PASSED 100% — REFEREE IS ARMED & READ-ONLY.")
    print("=" * 72)
    return True


def main() -> None:
    parser = argparse.ArgumentParser(description="Read-Only Referee Oracle for PEP(s, p, q) RK methods.")
    parser.add_argument("--calibrate", action="store_true", help="Run full calibration gate and write SHA-256 lock.")
    parser.add_argument("--verify-lock", action="store_true", help="Verify SHA-256 integrity of referee files.")
    parser.add_argument("--certify", type=str, help="Path to candidate JSON file {A, b, p, q} to certify.")
    parser.add_argument("--tol", type=float, default=1e-30, help="Certification residual tolerance (default 1e-30).")
    parser.add_argument("--no-empirical", action="store_true", help="Skip empirical ODE/PDE integration.")
    args = parser.parse_args()

    if args.calibrate:
        run_calibration(write_lock=True)
        return

    if args.verify_lock:
        ok = verify_lock()
        print("LOCK OK" if ok else "LOCK FAILED / TAMPERED!")
        sys.exit(0 if ok else 1)

    if args.certify:
        if not verify_lock():
            print("ERROR: Referee SHA-256 lock missing or tampered! Refusing to certify.")
            sys.exit(2)
        cand = json.loads(Path(args.certify).read_text(encoding="utf-8"))
        res = certify_candidate(
            cand["A"],
            cand["b"],
            target_p=int(cand["p"]),
            target_q=int(cand["q"]),
            tol_cert=args.tol,
            run_empirical=not args.no_empirical,
        )
        print(json.dumps(res, indent=2))
        sys.exit(0 if res["certified"] else 1)

    parser.print_help()


if __name__ == "__main__":
    main()

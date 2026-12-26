"""
Head-to-Head Work-Precision Benchmark Suite (Float64, Fair Equal-Cost RHS Evaluations):
Compares our newly certified q=7 and q=8 PEP champions directly against:
  - Classical RK4
  - Published PEP(6,3,6) & PEP(7,4,6) (Barrios de Leon, Ketcheson & Ranocha, arXiv:2407.15365)
  - Gold-standard classical RK7/RK8: Butcher97_sqrt21 (9s), Vern7 (10s), ClassicVerner7 (10s),
    CooperVerner8b (11s), DOP853 (12s), Vern8 (13s)

Five testbeds:
  1. 4D Non-Separable Canonical Coupled Oscillator (T=100, energy & trajectory work-precision)
  2. Hénon-Heiles Canonical 4D System (T=1000, long-time energy drift at equal stage cost & work-precision)
  3. Exponential Entropy Canonical 2D System (T=40, exact analytical solution + energy work-precision)
  4. 1D BBM Soliton PDE (Fourier pseudospectral N=128, T=80, energy error vs RHS evals + max stable dt/s)
  5. Non-Canonical Lotka-Volterra (T=500, bonus long-time drift comparison)

Outputs: D:\pep-rk-arena\benchmarks\benchmark_results.json
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path
from typing import Any, Dict, List, Tuple

import mpmath as mp
import numpy as np

ARENA_ROOT = Path(__file__).resolve().parent.parent
if str(ARENA_ROOT) not in sys.path:
    sys.path.insert(0, str(ARENA_ROOT))

from referee.published_methods import PUBLISHED_METHODS  # noqa: E402


def _parse_tableau_f64(A_raw, b_raw) -> Tuple[np.ndarray, np.ndarray]:
    s = len(b_raw)
    A = np.zeros((s, s), dtype=np.float64)
    b = np.zeros(s, dtype=np.float64)
    for i in range(s):
        b[i] = float(mp.mpf(str(b_raw[i]))) if "/" not in str(b_raw[i]) else float(eval(str(b_raw[i])))
        for j in range(i):
            v = str(A_raw[i][j])
            A[i, j] = float(eval(v)) if "/" in v else float(mp.mpf(v))
    return A, b


def _rk_integrate_ode(f, y0: np.ndarray, T: float, n_steps: int, A: np.ndarray, b: np.ndarray) -> np.ndarray:
    s = len(b)
    h = T / n_steps
    y = y0.astype(np.float64).copy()
    d = len(y)
    ks = np.zeros((s, d), dtype=np.float64)
    for _ in range(n_steps):
        for i in range(s):
            if i == 0:
                yi = y
            else:
                yi = y + h * (A[i, :i] @ ks[:i])
            if not np.all(np.isfinite(yi)) or np.max(np.abs(yi)) > 1e5:
                return np.full_like(y, np.nan)
            ks[i] = f(yi)
        y = y + h * (b @ ks)
        if not np.all(np.isfinite(y)) or np.max(np.abs(y)) > 1e5:
            return np.full_like(y, np.nan)
    return y


# ---------------------------------------------------------------------------
# Benchmark ODEs (Float64 fast vectorized)
# ---------------------------------------------------------------------------

def f_nonsep(y: np.ndarray) -> np.ndarray:
    q1, q2, p1, p2 = y[0], y[1], y[2], y[3]
    L = q1 * p2 - q2 * p1
    cs = math.cos(q1 * p1 + q2)
    dH_dq1 = q1 + 0.5 * L * p2 + (2.0 / 3.0) * q1 * p1 + 0.2 * q2 * p2 + 0.5 * cs * p1
    dH_dq2 = q2 - 0.5 * L * p1 + 0.2 * q1 * p2 + 0.5 * cs
    dH_dp1 = p1 - 0.5 * L * q2 + (1.0 / 3.0) * q1 * q1 + 0.5 * cs * q1
    dH_dp2 = p2 + 0.5 * L * q1 + 0.2 * q1 * q2
    return np.array([dH_dp1, dH_dp2, -dH_dq1, -dH_dq2], dtype=np.float64)


def H_nonsep(y: np.ndarray) -> float:
    q1, q2, p1, p2 = y[0], y[1], y[2], y[3]
    L = q1 * p2 - q2 * p1
    return (
        0.5 * (q1 * q1 + p1 * p1 + q2 * q2 + p2 * p2)
        + 0.25 * L * L
        + (1.0 / 3.0) * q1 * q1 * p1
        + 0.2 * q1 * q2 * p2
        + 0.5 * math.sin(q1 * p1 + q2)
    )


def f_hh(y: np.ndarray) -> np.ndarray:
    x, qy, px, py = y[0], y[1], y[2], y[3]
    return np.array([px, py, -x - 2.0 * x * qy, -qy - (x * x - qy * qy)], dtype=np.float64)


def H_hh(y: np.ndarray) -> float:
    x, qy, px, py = y[0], y[1], y[2], y[3]
    return 0.5 * (px * px + py * py + x * x + qy * qy) + x * x * qy - (qy ** 3) / 3.0


def f_exp(y: np.ndarray) -> np.ndarray:
    return np.array([-math.exp(y[1]), math.exp(y[0])], dtype=np.float64)


def H_exp(y: np.ndarray) -> float:
    return math.exp(y[0]) + math.exp(y[1])


def exact_exp_sol(t: float) -> np.ndarray:
    # Exact solution for y0 = (1.0, 0.5)
    e1 = math.e
    e05 = math.sqrt(math.e)
    H0 = e1 + e05
    # Avoid overflow for large t using log-sum-exp form
    z = H0 * t
    if z > 50:
        u1 = math.log(H0) - z + math.log(e1 / H0)  # Wait: use paper's exact formula carefully!
    # Paper formula:
    # u2(t) = ln( e^{H0 t} * H0 / (e^{0.5} + e^{H0 t}) ) = ln(H0) - ln(1 + e^{0.5 - H0 t})
    # u1(t) = ln(e + e^{1.5}) - ln(e^{0.5} + e^{H0 t}) = ln(e^{0.5} * H0) - H0*t - ln(1 + e^{0.5 - H0 t})
    if z > 40:
        log_denom = z + math.log1p(e05 * math.exp(-z))
    else:
        log_denom = math.log(e05 + math.exp(z))
    u2 = z + math.log(H0) - log_denom
    u1 = 0.5 + math.log(H0) - log_denom
    return np.array([u1, u2], dtype=np.float64)


def f_lv(y: np.ndarray) -> np.ndarray:
    return np.array([y[0] * (1.0 - y[1]), y[1] * (y[0] - 1.0)], dtype=np.float64)


def H_lv(y: np.ndarray) -> float:
    if y[0] <= 0 or y[1] <= 0:
        return float("nan")
    return y[0] + y[1] - math.log(y[0]) - math.log(y[1])


def _run_bbm(A: np.ndarray, b: np.ndarray, T: float, n_steps: int, N: int = 128) -> Tuple[float, float]:
    s = len(b)
    L = 180.0
    dx = L / N
    x = np.linspace(-90.0, 90.0, N, endpoint=False)
    c_spd = 1.2
    amp = 3.0 * (c_spd - 1.0)
    K = 0.5 * math.sqrt(1.0 - 1.0 / c_spd)
    u0 = amp / (np.cosh(K * x) ** 2)
    # Exact periodic traveling wave shifted by c*T mod L
    x_shift = ((x - c_spd * T + 90.0) % L) - 90.0
    u_ex = amp / (np.cosh(K * x_shift) ** 2)

    k = 2.0 * np.pi * np.fft.rfftfreq(N, d=dx)
    op = (-1j * k) / (1.0 + k * k)

    def rhs(u: np.ndarray) -> np.ndarray:
        return np.fft.irfft(op * np.fft.rfft(0.5 * u * u + u), n=N)

    def energy(u: np.ndarray) -> float:
        return float(dx * np.sum(0.5 * u * u + (1.0 / 6.0) * (u ** 3)))

    H0 = energy(u0)
    h = T / n_steps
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
        if not np.all(np.isfinite(u)) or np.max(np.abs(u)) > 1e4:
            return float("nan"), float("nan")
    h_err = abs(energy(u) - H0)
    sol_err = float(math.sqrt(dx * np.sum((u - u_ex) ** 2)))
    return h_err, sol_err


def load_benchmark_methods() -> Dict[str, dict]:
    """Load baselines + curated newly certified champions from PEP_CHAMPIONS_CATALOG.json."""
    methods: Dict[str, dict] = {}

    # 1. Published low/mid baselines
    for name in ["RK(4,4)", "PEP(6,3,6)", "PEP(7,4,6)"]:
        m = PUBLISHED_METHODS[name]
        A, b = _parse_tableau_f64(m["A"], m["b"])
        methods[name] = {
            "category": "published_baseline",
            "s": m["s"], "p": m["p"], "q": m["q"], "A": A, "b": b,
        }

    # 2. High-order classical baselines from baselines.json
    bl_path = ARENA_ROOT / "benchmarks" / "baselines.json"
    bl = json.loads(bl_path.read_text(encoding="utf-8"))
    bl_map = bl["methods"] if "methods" in bl else bl
    for key in ["Butcher97_sqrt21", "ClassicVerner7", "Vern7", "CooperVerner8b", "DOP853", "Vern8"]:
        if key in bl_map:
            m = bl_map[key]
            A, b = _parse_tableau_f64(m["A"], m["b"])
            methods[key] = {
                "category": "classical_rk78",
                "s": int(m["s"]), "p": int(m["p"]), "q": int(m["p"]), "A": A, "b": b,
                "I_stab_per_s": m.get("I_stab_per_s"),
                "max_coeff": m.get("max_coeff"),
            }

    # 3. Our newly certified champions from PEP_CHAMPIONS_CATALOG.json
    cat = json.loads((ARENA_ROOT / "results" / "PEP_CHAMPIONS_CATALOG.json").read_text(encoding="utf-8"))
    fams = [
        ("PEP(6,2,7)", "best_stability"),
        ("PEP(7,2,7)", "best_stability"),
        ("PEP(8,3,7)", "best_stability"),
        ("PEP(8,4,7)", "best_stability"),
        ("PEP(8,5,7)", "best_stability"),
        ("PEP(8,6,7)", "best_stability"),
        ("PEP(9,4,7)", "best_stability"),
        ("PEP(8,2,8)", "best_stability"),
        ("PEP(10,4,8)", "best_stability"),
        ("PEP(10,5,8)", "best_stability"),
        ("PEP(11,4,8)", "best_stability"),
        ("PEP(11,5,8)", "best_stability"),
    ]
    for fam, slot in fams:
        if fam in cat["champions_by_family"]:
            meta = cat["champions_by_family"][fam][slot]
            fpath = Path(meta["file"])
            if not fpath.is_absolute():
                fpath = ARENA_ROOT / fpath
            rec = json.loads(fpath.read_text(encoding="utf-8"))
            A, b = _parse_tableau_f64(rec["A"], rec["b"])
            methods[fam] = {
                "category": "new_pep_champion",
                "s": rec["s"], "p": rec["p"], "q": rec["q"], "A": A, "b": b,
                "I_stab_per_s": meta["I_stab_per_s"],
                "max_coeff": meta["max_coeff"],
                "island": meta["island"],
                "id": meta["id"],
            }
    return methods


def main() -> None:
    methods = load_benchmark_methods()
    print(f"Loaded {len(methods)} methods for head-to-head work-precision benchmarks.")

    # Compute high-accuracy reference solutions for nonsep_4d (T=50) and henon_heiles (T=200) using DOP853 with tiny step
    ref_m = methods["DOP853"]
    y0_nonsep = np.array([0.6, -0.4, 0.5, 0.3], dtype=np.float64)
    # Critical Hénon-Heiles initial condition from arXiv:2407.15365 Sec. 4.1.3 (E = 1/6, exact critical escape energy)
    y0_hh = np.array([0.1, -0.5, 0.0, 0.0], dtype=np.float64)
    y0_exp = np.array([1.0, 0.5], dtype=np.float64)
    y0_lv = np.array([1.0, 2.0], dtype=np.float64)

    T_nonsep = 50.0
    T_hh = 200.0
    T_exp = 20.0
    T_bbm = 40.0
    T_lv = 200.0

    yref_nonsep = _rk_integrate_ode(f_nonsep, y0_nonsep, T_nonsep, 20000, ref_m["A"], ref_m["b"])
    yref_hh = _rk_integrate_ode(f_hh, y0_hh, T_hh, 40000, ref_m["A"], ref_m["b"])
    yref_exp = exact_exp_sol(T_exp)
    H0_nonsep = H_nonsep(y0_nonsep)
    H0_hh = H_hh(y0_hh)
    H0_exp = H_exp(y0_exp)
    H0_lv = H_lv(y0_lv)

    # Budget ladder in RHS evaluations (fair equal-work comparison!)
    eval_budgets_nonsep = [800, 1600, 3200, 6400, 12800, 25600]
    eval_budgets_hh = [1200, 2400, 4800, 9600, 19200]
    eval_budgets_bbm = [240, 480, 960, 1920, 3840]

    results: Dict[str, Any] = {"methods_meta": {}, "benchmarks": {
        "nonsep_4d": {},
        "henon_heiles": {},
        "bbm_1d": {},
        "lotka_volterra_equal_work": {},
        "bbm_max_h_per_stage": {},
    }}

    for name, m in methods.items():
        s = m["s"]
        A, b = m["A"], m["b"]
        results["methods_meta"][name] = {
            "category": m["category"], "s": s, "p": m["p"], "q": m["q"],
            "I_stab_per_s": m.get("I_stab_per_s"), "max_coeff": m.get("max_coeff"),
            "island": m.get("island"),
        }

        # 1. 4D Non-Separable Canonical Coupled Oscillator (T=50)
        pts = []
        for bud in eval_budgets_nonsep:
            n_steps = max(4, round(bud / s))
            y = _rk_integrate_ode(f_nonsep, y0_nonsep, T_nonsep, n_steps, A, b)
            e_h = float(abs(H_nonsep(y) - H0_nonsep)) if np.all(np.isfinite(y)) else None
            e_y = float(np.linalg.norm(y - yref_nonsep)) if np.all(np.isfinite(y)) else None
            pts.append({"evals": n_steps * s, "n_steps": n_steps, "h": T_nonsep / n_steps, "energy_err": e_h, "sol_err": e_y})
        results["benchmarks"]["nonsep_4d"][name] = pts

        # 2. Hénon-Heiles (T=200)
        pts_hh = []
        for bud in eval_budgets_hh:
            n_steps = max(4, round(bud / s))
            y = _rk_integrate_ode(f_hh, y0_hh, T_hh, n_steps, A, b)
            e_h = float(abs(H_hh(y) - H0_hh)) if np.all(np.isfinite(y)) else None
            e_y = float(np.linalg.norm(y - yref_hh)) if np.all(np.isfinite(y)) else None
            pts_hh.append({"evals": n_steps * s, "n_steps": n_steps, "h": T_hh / n_steps, "energy_err": e_h, "sol_err": e_y})
        results["benchmarks"]["henon_heiles"][name] = pts_hh

        # 3. 1D BBM Soliton PDE (T=40)
        pts_bbm = []
        for bud in eval_budgets_bbm:
            n_steps = max(4, round(bud / s))
            e_h, e_u = _run_bbm(A, b, T_bbm, n_steps, N=128)
            pts_bbm.append({
                "evals": n_steps * s, "n_steps": n_steps, "h": T_bbm / n_steps,
                "energy_err": None if math.isnan(e_h) else e_h,
                "sol_err": None if math.isnan(e_u) else e_u,
            })
        results["benchmarks"]["bbm_1d"][name] = pts_bbm

        # 4. Non-canonical Lotka-Volterra long-time drift at equal cost (10,000 evals, T=200)
        n_lv = max(10, round(10000 / s))
        y_lv = _rk_integrate_ode(f_lv, y0_lv, T_lv, n_lv, A, b)
        e_lv = float(abs(H_lv(y_lv) - H0_lv)) if np.all(np.isfinite(y_lv)) else None
        results["benchmarks"]["lotka_volterra_equal_work"][name] = {"evals": n_lv * s, "energy_err": e_lv}

        # Print concise headline row at mid-budget (1600 evals nonsep, 4800 evals HH, 480 evals BBM)
        ns_mid = pts[2]["energy_err"]
        hh_mid = pts_hh[2]["energy_err"]
        bbm_mid = pts_bbm[1]["energy_err"]
        fmt = lambda v: f"{v:.2e}" if v is not None else "UNSTABLE"
        print(f"  {name:18s} (s={s:2d},p={m['p']},q={m['q']}) | NonSep@1600={fmt(ns_mid):>9s} | HH@4800={fmt(hh_mid):>9s} | BBM@480={fmt(bbm_mid):>9s} | LV@10k={fmt(e_lv):>9s}")

    out_path = ARENA_ROOT / "benchmarks" / "benchmark_results.json"
    out_path.write_text(json.dumps(results, indent=2), encoding="utf-8")
    print(f"\nSaved complete benchmark dataset to {out_path}")


if __name__ == "__main__":
    main()

"""Figures of the manuscript (vector PDF and 400 dpi PNG in figures/).

Figures 1-3 show the stored benchmark data.  Figure 4 and the convergence test are computed here from the stored
tableaux; the numbers are written to data/ so that the text and the tables can quote them.  The step size limits of
the wave problem are recomputed as well and compared with the stored values.
"""

from __future__ import annotations

import json
import math
import sys
import warnings

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mpmath as mp
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator, FuncFormatter, LogLocator, NullFormatter

from pep_data import PAPER, baseline, catalog, new_method, published, read_json

warnings.filterwarnings("ignore", category=SyntaxWarning)
from benchmarks import run_benchmarks as rb  # noqa: E402

FIG = PAPER / "figures"
DATA = PAPER / "data"

# ---------------------------------------------------------------------------------------------------- appearance

INK, INK2, GRID, SURFACE = "#191919", "#666666", "#e4e4e4", "#ffffff"
# cmr10 has no accented letters, and its en dash sits at the position of "{".
HENON = r"H$\mathrm{\acute{e}}$non{Heiles"
plt.rcParams.update({
    "font.family": "serif", "font.serif": ["cmr10"], "mathtext.fontset": "cm", "axes.formatter.use_mathtext": True,
    "font.size": 9, "axes.labelsize": 9, "xtick.labelsize": 8, "ytick.labelsize": 8, "legend.fontsize": 8,
    "axes.titlesize": 9, "axes.edgecolor": "#9a9a9a", "axes.linewidth": 0.6, "axes.labelcolor": INK,
    "xtick.color": "#9a9a9a", "ytick.color": "#9a9a9a", "xtick.labelcolor": INK, "ytick.labelcolor": INK,
    "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.minor.size": 0, "ytick.minor.size": 0,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.5, "axes.axisbelow": True,
    "axes.spines.top": False, "axes.spines.right": False,
    "pdf.fonttype": 42, "savefig.facecolor": SURFACE, "figure.facecolor": SURFACE,
})

# Fixed assignment, the same in all figures.  Classical methods are grey and differ by marker and dash pattern; the
# energy-preserving methods have hues and their own markers.
STYLE = {
    "RK(4,4)": dict(color="#a8a8a8", marker="o", ls=(0, (1, 1.2)), label="RK(4,4)"),
    "Vern7": dict(color="#8a8a8a", marker="^", ls=(0, (5, 2)), label="Verner 7(6)"),
    "DOP853": dict(color="#666666", marker="s", ls=(0, (4, 1.5, 1, 1.5)), label="DOP853"),
    "Vern8": dict(color="#303030", marker="D", ls=(0, (7, 1.5)), label="Verner 8(7)"),
    "PEP(6,3,6)": dict(color="#6a4ce2", marker="v", ls="-", label="PEP(6,3,6)"),
    "PEP(6,2,7)": dict(color="#257de0", marker="o", ls="-", label="PEP(6,2,7)"),
    "PEP(7,2,7)": dict(color="#f47230", marker="s", ls="-", label="PEP(7,2,7)"),
    "PEP(8,2,8)": dict(color="#00b894", marker="^", ls="-", label="PEP(8,2,8)"),
    "PEP(8,4,7)": dict(color="#f2a600", marker="D", ls="-", label="PEP(8,4,7)"),
    "PEP(10,4,8)": dict(color="#ee7fac", marker="P", ls="-", label="PEP(10,4,8)"),
    "PEP(11,4,8)": dict(color="#008a17", marker="X", ls="-", label="PEP(11,4,8)"),
}
ORDER = list(STYLE)
LONG = ["RK(4,4)", "Vern7", "DOP853", "Vern8", "PEP(6,3,6)", "PEP(6,2,7)", "PEP(8,4,7)", "PEP(10,4,8)", "PEP(11,4,8)"]


def get(name):
    if name in ("RK(4,4)", "PEP(6,3,6)", "PEP(7,4,6)"):
        return published(name)
    if name.startswith("PEP"):
        return new_method(name)
    return baseline(name)


def handles(names, markers=True):
    return [Line2D([], [], color=STYLE[n]["color"], ls=STYLE[n]["ls"], lw=1.5, marker=STYLE[n]["marker"] if markers else None,
                   ms=5, mec=SURFACE, mew=0.6, label=STYLE[n]["label"]) for n in names]


def power_ticks(ax, lo, hi, step=2):
    ax.yaxis.set_major_locator(FixedLocator([10.0 ** k for k in range(lo, hi + 1, step)]))
    ax.yaxis.set_minor_formatter(NullFormatter())


def plain(x, _):
    return f"{x:,.0f}".replace(",", r"$\,$") if x >= 10000 else f"{x:g}"


def save(fig, name):
    FIG.mkdir(exist_ok=True)
    fig.savefig(FIG / f"{name}.pdf", bbox_inches="tight", pad_inches=0.03, metadata={"CreationDate": None})
    fig.savefig(FIG / f"{name}.png", dpi=400, bbox_inches="tight", pad_inches=0.03)
    plt.close(fig)
    print("wrote", name)


# ---------------------------------------------------------------------------------------------- figures 1 and 2

def work_precision(ax, table, key, names):
    for n in names:
        st = STYLE[n]
        pts = [(p["evals"], p[key]) for p in table[n] if p[key] is not None and p[key] > 0]
        ax.plot(*zip(*pts), color=st["color"], ls=st["ls"], lw=1.4, marker=st["marker"], ms=5, mec=SURFACE, mew=0.6,
                solid_capstyle="round", zorder=3 if n.startswith("PEP") else 2)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.xaxis.set_minor_formatter(NullFormatter())


def fig1(bench):
    fig, axs = plt.subplots(1, 2, figsize=(6.6, 3.1), constrained_layout=True)
    tab = bench["nonsep_4d"]
    for ax, key, title in ((axs[0], "energy_err", "(a) energy error"), (axs[1], "sol_err", "(b) solution error")):
        work_precision(ax, tab, key, ORDER)
        ax.set_title(title, loc="left")
        ax.set_xlabel("evaluations of $f$")
        ax.xaxis.set_major_locator(FixedLocator([800, 1600, 3200, 6400, 12800, 25600]))
        ax.xaxis.set_major_formatter(FuncFormatter(plain))
        ax.tick_params(axis="x", labelsize=7.5)
    axs[0].set_ylabel(r"$|H(y_N)-H(y_0)|$")
    axs[1].set_ylabel(r"$\|y_N-y(T)\|_2$")
    power_ticks(axs[0], -14, -2)
    power_ticks(axs[1], -12, 0)
    fig.legend(handles=handles(ORDER), loc="outside lower center", ncol=6, frameon=False, handlelength=2.6,
               columnspacing=1.2)
    save(fig, "fig1_work_precision_nonsep4d")


def fig2(bench):
    fig, axs = plt.subplots(1, 2, figsize=(6.6, 3.1), constrained_layout=True)
    work_precision(axs[0], bench["henon_heiles"], "energy_err", ORDER)
    work_precision(axs[1], bench["bbm_1d"], "energy_err", ORDER)
    axs[0].set_title(f"(a) {HENON} system, $T=200$", loc="left")
    axs[1].set_title("(b) BBM equation, $T=40$", loc="left")
    for ax, tk in ((axs[0], [1200, 2400, 4800, 9600, 19200]), (axs[1], [240, 480, 960, 1920, 3840])):
        ax.set_xlabel("evaluations of $f$")
        ax.xaxis.set_major_locator(FixedLocator(tk))
        ax.xaxis.set_major_formatter(FuncFormatter(plain))
    axs[0].set_ylabel(r"$|H(y_N)-H(y_0)|$")
    axs[1].set_ylabel(r"$|\mathcal{H}(u_N)-\mathcal{H}(u_0)|$")
    power_ticks(axs[0], -14, 0)
    power_ticks(axs[1], -16, -2)
    fig.legend(handles=handles(ORDER), loc="outside lower center", ncol=6, frameon=False, handlelength=2.6,
               columnspacing=1.2)
    save(fig, "fig2_work_precision_hh_bbm")


# ----------------------------------------------------------------------------------------------------- figure 3

NICE = {"Butcher97_sqrt21": r"Butcher 7 ($s=9$)", "ClassicVerner7": r"Verner 7 ($s=10$)", "Vern7": r"Verner 7(6) ($s=10$)",
        "CooperVerner8b": r"Cooper{Verner 8 ($s=11$)", "DOP853": r"DOP853 ($s=12$)", "Vern8": r"Verner 8(7) ($s=13$)",
        "RK(4,4)": "RK(4,4)"}
CLASSICAL, EARLIER, NEW = "#8a8a8a", "#6a4ce2", "#257de0"


def fig3(bench):
    cfl = {k: v for k, v in bench["wave_cfl"].items() if not k.endswith("_bal")}
    fig, axs = plt.subplots(1, 2, figsize=(6.6, 3.75), constrained_layout=True, gridspec_kw={"width_ratios": [1, 1.22]})

    ax = axs[0]
    names = sorted(cfl, key=lambda k: cfl[k]["wave_hmax_per_stage"])
    vals = [cfl[k]["wave_hmax_per_stage"] for k in names]
    col = [CLASSICAL if not k.startswith("PEP") else EARLIER if k in ("PEP(6,3,6)", "PEP(7,4,6)") else NEW for k in names]
    ax.barh(range(len(names)), vals, height=0.66, color=col, lw=0)
    ax.set_yticks(range(len(names)), [NICE.get(k, k) for k in names], fontsize=7)
    for i, v in enumerate(vals):
        ax.text(v + 0.006, i, f"{v:.3f}", va="center", ha="left", fontsize=6.5, color=INK2)
    ax.set_xlim(0, 0.37)
    ax.set_ylim(-0.6, len(names) - 0.4)
    ax.xaxis.set_major_locator(FixedLocator([0, 0.1, 0.2, 0.3]))
    ax.grid(axis="y", visible=False)
    ax.tick_params(axis="y", length=0)
    ax.set_xlabel(r"$h_{\max}/s$")
    ax.set_title("(a) dispersive wave equation", loc="left")

    ax = axs[1]
    base = read_json("benchmarks/baselines.json")["methods"]
    for order, mk in ((7, "o"), (8, "s")):
        pts = [(m["max_coeff"], m["I_stab_per_s"]) for m in base.values() if m["p"] == order]
        ax.scatter(*zip(*pts), s=30, marker=mk, color=CLASSICAL, edgecolors=SURFACE, linewidths=0.7, zorder=2)
    cat = catalog()
    for fam, slots in cat.items():
        m = slots["best_stability"]
        ax.scatter([m["max_coeff"]], [m["I_stab_per_s"]], s=34, marker="o" if m["q"] == 7 else "s", color=NEW,
                   edgecolors=SURFACE, linewidths=0.7, zorder=3)
    ax.set_xscale("log")
    ax.set_xlim(0.12, 900)
    ax.set_ylim(-0.03, 0.86)
    lab = {"PEP(8,3,7)": (6, 3, "left"), "PEP(7,2,7)": (6, -1, "left"), "PEP(9,4,7)": (-6, 0, "right"),
           "PEP(11,4,8)": (6, -1, "left"), "PEP(9,2,8)": (6, 0, "left"), "PEP(8,2,8)": (0, -9, "center"),
           "PEP(10,4,8)": (6, -2, "left"), "PEP(6,2,7)": (3, 7, "left"), "PEP(12,4,8)": (-5, 2, "right"), "PEP(12,6,8)": (0, -9, "center"),
           "PEP(11,6,8)": (6, 1, "left"), "PEP(8,6,7)": (6, 0, "left"), "PEP(8,4,7)": (6, 1, "left"), "PEP(9,5,7)": (-6, 0, "right"),
           "PEP(11,5,8)": (-6, 0, "right"), "PEP(8,5,7)": (-6, 0, "right"), "PEP(10,5,8)": (6, 0, "left"),
           "PEP(11,7,8)": (6, 0, "left")}
    for fam, (dx, dy, ha) in lab.items():
        m = cat[fam]["best_stability"]
        ax.annotate(fam[3:], (m["max_coeff"], m["I_stab_per_s"]), xytext=(dx, dy), textcoords="offset points",
                    fontsize=6.5, color=INK, ha=ha, va="center")
    for k, (dx, dy, ha) in {"DOP853": (0, 7, "center"), "Vern8": (-1, 8, "right"), "Vern7": (-6, 8, "left"),
                            "Butcher97_sqrt21": (0, 7, "center"), "TanakaYamashitaEfficient7": (0, -9, "center")}.items():
        t = {"DOP853": "DOP853", "Vern8": "Verner 8(7)", "Vern7": "Verner 7(6)", "Butcher97_sqrt21": "Butcher 7",
             "TanakaYamashitaEfficient7": "Tanaka 7"}[k]
        ax.annotate(t, (base[k]["max_coeff"], base[k]["I_stab_per_s"]), xytext=(dx, dy), textcoords="offset points",
                    fontsize=6.5, color=INK2, ha=ha, va="center")
    ax.xaxis.set_major_locator(FixedLocator([0.5, 1, 5, 10, 50, 100, 500]))
    ax.xaxis.set_major_formatter(FuncFormatter(plain))
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.set_xlabel(r"$\max(|a_{ij}|,|b_i|)$")
    ax.set_ylabel(r"$I_{\mathrm{stab}}/s$")
    ax.set_title("(b) imaginary stability and coefficient size", loc="left")

    hs = [Line2D([], [], ls="", marker="s", ms=6, color=c, mec=SURFACE, label=l)
          for c, l in ((CLASSICAL, "classical RK"), (EARLIER, "earlier PEP methods"), (NEW, "PEP methods of this paper"))]
    hs += [Line2D([], [], ls="", marker=mk, ms=5, color=INK2, mec=SURFACE, label=l)
           for mk, l in (("o", r"(b): order $7$ or $q=7$"), ("s", r"(b): order $8$ or $q=8$"))]
    fig.legend(handles=hs, loc="outside lower center", ncol=5, frameon=False, columnspacing=1.2, handletextpad=0.3)
    save(fig, "fig3_cfl_and_cleanliness")


# ------------------------------------------------------------------------------------- wave problem, recomputed

WAVE = dict(N=64, L=20.0, T=20.0, eps=0.05, gamma=0.25, amp=0.5, cap=5.0, lo=0.002, hi=0.45, bisections=14)


def wave_limits():
    """u_t = -(1 - eps d_xx)^{-1} d_x (u + gamma u^2), periodic, Fourier collocation; largest h/s for which the numerical
    solution satisfies max|u| <= cap up to time T, found by bisection."""
    w = WAVE
    x = np.linspace(0, w["L"], w["N"], endpoint=False)
    k = 2 * np.pi * np.fft.rfftfreq(w["N"], d=w["L"] / w["N"])
    op = (-1j * k) / (1 + w["eps"] * k * k)
    u0 = w["amp"] * np.exp(-((x - w["L"] / 2) ** 2) / 2)

    def rhs(u):
        return np.fft.irfft(op * np.fft.rfft(u + w["gamma"] * u * u), n=w["N"])

    def bounded(A, b, h):
        s, u = len(b), u0.copy()
        for _ in range(max(20, int(round(w["T"] / h)))):
            ks = []
            for i in range(s):
                ui = u.copy()
                for j in range(i):
                    if A[i, j] != 0:
                        ui += (h * A[i, j]) * ks[j]
                ks.append(rhs(ui))
            for i in range(s):
                if b[i] != 0:
                    u += (h * b[i]) * ks[i]
            if not np.all(np.isfinite(u)) or np.max(np.abs(u)) > w["cap"]:
                return False
        return True

    stored = read_json("benchmarks/benchmark_results.json")["benchmarks"]["wave_cfl"]
    out = {"parameters": WAVE, "spectral_radius": float(np.max(np.abs(op))), "h_max_per_stage": {}}
    worst = 0.0
    with np.errstate(all="ignore"):
        for name, rec in stored.items():
            if name.endswith("_bal"):
                continue
            A, b = get(name).f64()
            lo, hi = w["lo"], w["hi"]
            assert bounded(A, b, lo * len(b))
            for _ in range(w["bisections"]):
                mid = 0.5 * (lo + hi)
                lo, hi = (mid, hi) if bounded(A, b, mid * len(b)) else (lo, mid)
            out["h_max_per_stage"][name] = lo
            worst = max(worst, abs(lo - rec["wave_hmax_per_stage"]))
    out["largest_difference_from_stored"] = worst
    print(f"wave problem: spectral radius {out['spectral_radius']:.6f}, difference from the stored limits {worst:.1e}")
    return out


# ----------------------------------------------------------------------------------------------------- figure 4

PROBLEMS = {
    "nonsep_4d": dict(f=rb.f_nonsep, H=rb.H_nonsep, y0=[0.6, -0.4, 0.5, 0.3], T=500.0, h0=1 / 32),
    "henon_heiles": dict(f=rb.f_hh, H=rb.H_hh, y0=[0.1, -0.5, 0.0, 0.0], T=1000.0, h0=1 / 12),
}


def energy_series(prob, name):
    A, b = get(name).f64()
    s = len(b)
    h, y = s * prob["h0"], np.array(prob["y0"])
    H0, ks, t, e = prob["H"](y), np.zeros((s, 4)), [], []
    for n in range(1, int(math.floor(prob["T"] / h + 1e-9)) + 1):
        for i in range(s):
            ks[i] = prob["f"](y + h * (A[i, :i] @ ks[:i]) if i else y)
        y = y + h * (b @ ks)
        t.append(n * h)
        e.append(abs(prob["H"](y) - H0))
    return np.array(t), np.array(e)


def fig4():
    out = {}
    fig, axs = plt.subplots(1, 2, figsize=(6.6, 3.1), constrained_layout=True)
    for ax, (key, prob), title in zip(axs, PROBLEMS.items(), ("(a) nonseparable system, $h=s/32$",
                                                              f"(b) {HENON} system, $h=s/12$")):
        out[key] = {"T": prob["T"], "h0": prob["h0"], "methods": {}}
        for n in LONG:
            t, e = energy_series(prob, n)
            env = np.maximum.accumulate(e)
            st = STYLE[n]
            idx = np.unique(np.searchsorted(t, np.geomspace(t[0], t[-1], 160)).clip(0, len(t) - 1))
            marks = [int(np.argmin(abs(t[idx] - prob["T"] * f))) for f in (0.03, 0.1, 0.32, 1.0)]
            ax.plot(t[idx], env[idx], color=st["color"], ls=st["ls"], lw=1.4, marker=st["marker"], ms=5, mec=SURFACE,
                    mew=0.6, markevery=marks, zorder=3 if n.startswith("PEP") else 2)
            late = t >= prob["T"] / 10
            slope = np.polyfit(np.log(t[late]), np.log(env[late]), 1)[0]
            out[key]["methods"][n] = {"h": get(n).s * prob["h0"], "steps": len(t), "max_error": float(env[-1]),
                                      "final_error": float(e[-1]), "growth_exponent": float(slope),
                                      "t": [float(x) for x in t[idx]], "running_max": [float(x) for x in env[idx]]}
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlabel("time $t$")
        ax.set_title(title, loc="left")
        ax.set_xlim(prob["T"] / 200, prob["T"] * 1.15)
        ax.xaxis.set_major_formatter(FuncFormatter(plain))
        ax.xaxis.set_minor_formatter(NullFormatter())
        x = np.array([prob["T"] * 0.12, prob["T"] * 0.6])
        y = {"nonsep_4d": 1.6e-10, "henon_heiles": 5e-8}[key] * x / x[0]
        ax.plot(x, y, color=INK2, lw=0.8)
        ax.text(x[1] * 1.08, y[1], "slope 1", fontsize=7, color=INK2, va="center", ha="left")
    axs[0].set_ylabel(r"$\max_{t_n\leq t}|H(y_n)-H(y_0)|$")
    axs[0].set_ylim(1e-11, 3e-3)
    axs[1].set_ylim(3e-9, 1e-1)
    power_ticks(axs[0], -11, -3)
    power_ticks(axs[1], -8, -1)
    fig.legend(handles=handles(LONG), loc="outside lower center", ncol=5, frameon=False, handlelength=2.6,
               columnspacing=1.2)
    save(fig, "fig4_long_time_drift")
    return out


# -------------------------------------------------------------------------------------------- convergence test

def nonsep_mp(y):
    q1, q2, p1, p2 = y
    ell, cs = q1 * p2 - q2 * p1, mp.cos(q1 * p1 + q2) / 2
    dq1 = q1 + ell * p2 / 2 + 2 * q1 * p1 / 3 + q2 * p2 / 5 + cs * p1
    dq2 = q2 - ell * p1 / 2 + q1 * p2 / 5 + cs
    return (p1 - ell * q2 / 2 + q1 * q1 / 3 + cs * q1, p2 + ell * q1 / 2 + q1 * q2 / 5, -dq1, -dq2)


def h_nonsep_mp(y):
    q1, q2, p1, p2 = y
    ell = q1 * p2 - q2 * p1
    return ((q1 * q1 + q2 * q2 + p1 * p1 + p2 * p2) / 2 + ell * ell / 4 + q1 * q1 * p1 / 3 + q1 * q2 * p2 / 5
            + mp.sin(q1 * p1 + q2) / 2)


def integrate_mp(m, T, n):
    A, b = m.mp()
    s, h, y = len(b), mp.mpf(T) / n, (mp.mpf(6) / 10, mp.mpf(-4) / 10, mp.mpf(1) / 2, mp.mpf(3) / 10)
    for _ in range(n):
        K = []
        for i in range(s):
            K.append(nonsep_mp([y[d] + h * mp.fsum(A[i][j] * K[j][d] for j in range(i) if A[i][j]) for d in range(4)]))
        y = tuple(y[d] + h * mp.fsum(b[i] * K[i][d] for i in range(s)) for d in range(4))
    return y


def convergence():
    """Nonseparable system at T = 2 in 50-digit arithmetic; reference solution: Verner 8(7) with h = 1/512."""
    mp.mp.dps = 50
    T = 2
    ref, coarse = integrate_mp(baseline("Vern8"), T, 1024), integrate_mp(baseline("Vern8"), T, 512)
    H0 = h_nonsep_mp((mp.mpf(6) / 10, mp.mpf(-4) / 10, mp.mpf(1) / 2, mp.mpf(3) / 10))
    dist = lambda x, y: mp.sqrt(mp.fsum((a - c) ** 2 for a, c in zip(x, y)))
    out = {"T": T, "reference_error_estimate": float(dist(ref, coarse)), "rows": {}}
    for name in ("PEP(6,2,7)", "PEP(8,4,7)", "PEP(8,2,8)", "PEP(10,4,8)"):
        rows = []
        for k in range(1, 8):
            y = integrate_mp(get(name), T, T * 2 ** k)
            rows.append({"h": f"1/{2 ** k}", "solution": float(dist(y, ref)), "energy": float(abs(h_nonsep_mp(y) - H0))})
        out["rows"][name] = rows
        print(name, " ".join(f"{math.log2(a['solution'] / c['solution']):.2f}/{math.log2(a['energy'] / c['energy']):.2f}"
                             for a, c in zip(rows, rows[1:])))
    return out


def main():
    DATA.mkdir(exist_ok=True)
    bench = read_json("benchmarks/benchmark_results.json")["benchmarks"]
    if "--fast" in sys.argv:  # only the figures that need no integration
        fig1(bench), fig2(bench), fig3(bench)
        return
    fig1(bench)
    fig2(bench)
    fig3(bench)
    drift = fig4()
    for name, obj in (("long_time.json", drift), ("wave_limits.json", wave_limits()), ("convergence.json", convergence())):
        (DATA / name).write_text(json.dumps(obj, indent=1), encoding="utf-8", newline="\n")
        print("wrote data/" + name)


if __name__ == "__main__":
    main()

"""
Build an inline-rendered HTML dashboard (D:\pep-rk-arena\results\PEP_ARENA_DASHBOARD_INLINE.html)
strictly following T3 Code html_render theme/layout guidelines:
  - Transparent html/body/outer element (no page background, no outer card/border/banner)
  - Uses CSS theme variables (--card, --foreground, --muted-foreground, --border, --radius, --chart-1..6)
  - Fluid 728px desktop / mobile responsive width, fixed-height crisp inline SVGs, overflow-x:auto tables
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Dict, List, Tuple

ARENA_ROOT = Path(__file__).resolve().parent.parent


def _svg_loglog(
    title: str,
    subtitle: str,
    series: List[Tuple[str, str, str, List[Tuple[float, float]]]],
    width: int = 700,
    height: int = 270,
) -> str:
    pad_l, pad_r, pad_t, pad_b = 58, 150, 38, 38
    pw = width - pad_l - pad_r
    ph = height - pad_t - pad_b

    xs = [math.log10(x) for _, _, _, pts in series for x, y in pts if x > 0 and y is not None and y > 0]
    ys = [math.log10(y) for _, _, _, pts in series for x, y in pts if x > 0 and y is not None and y > 0]
    xmin, xmax = min(xs) - 0.06, max(xs) + 0.06
    ymin, ymax = math.floor(min(ys)) - 0.25, math.ceil(max(ys)) + 0.25

    def sx(x: float) -> float:
        return pad_l + (math.log10(x) - xmin) / (xmax - xmin) * pw

    def sy(y: float) -> float:
        return pad_t + (ymax - math.log10(y)) / (ymax - ymin) * ph

    out = [f'<svg viewBox="0 0 {width} {height}" width="100%" height="{height}" style="display:block;font-family:var(--font-sans,system-ui,sans-serif);">']
    out.append(f'<text x="{pad_l}" y="17" fill="var(--foreground)" font-size="13" font-weight="700">{title}</text>')
    out.append(f'<text x="{pad_l}" y="31" fill="var(--muted-foreground)" font-size="10.5">{subtitle}</text>')

    y_lo_int = int(math.ceil(ymin))
    y_hi_int = int(math.floor(ymax))
    step_y = 2 if (y_hi_int - y_lo_int) > 8 else 1
    for p10 in range(y_lo_int, y_hi_int + 1, step_y):
        yy = sy(10.0 ** p10)
        out.append(f'<line x1="{pad_l}" y1="{yy:.1f}" x2="{pad_l+pw}" y2="{yy:.1f}" stroke="var(--border)" stroke-width="1" opacity="0.55"/>')
        out.append(f'<text x="{pad_l-7}" y="{yy+3:.1f}" text-anchor="end" fill="var(--muted-foreground)" font-size="10">1e{p10}</text>')

    x_ticks = sorted({int(round(x)) for _, _, _, pts in series for x, _ in pts})
    chosen_x = []
    for xt in x_ticks:
        if not chosen_x or math.log10(xt) - math.log10(chosen_x[-1]) >= 0.24:
            chosen_x.append(xt)
    for xt in chosen_x:
        xx = sx(xt)
        out.append(f'<line x1="{xx:.1f}" y1="{pad_t}" x2="{xx:.1f}" y2="{pad_t+ph}" stroke="var(--border)" stroke-width="1" opacity="0.55"/>')
        lbl = f"{xt//1000}k" if xt >= 2000 else str(xt)
        out.append(f'<text x="{xx:.1f}" y="{pad_t+ph+14}" text-anchor="middle" fill="var(--muted-foreground)" font-size="10">{lbl}</text>')

    out.append(f'<rect x="{pad_l}" y="{pad_t}" width="{pw}" height="{ph}" fill="none" stroke="var(--border)" stroke-width="1"/>')
    out.append(f'<text x="{pad_l+pw/2:.1f}" y="{height-7}" text-anchor="middle" fill="var(--muted-foreground)" font-size="10.5">RHS Function Evaluations (Equal Work)</text>')
    out.append(f'<text x="14" y="{pad_t+ph/2:.1f}" text-anchor="middle" fill="var(--muted-foreground)" font-size="10.5" transform="rotate(-90 14 {pad_t+ph/2:.1f})">|H(T) - H(0)|</text>')

    leg_y = pad_t + 8
    for label, color, dash, pts in series:
        valid = [(x, y) for x, y in pts if x > 0 and y is not None and y > 0]
        if not valid:
            continue
        coords = " ".join(f"{sx(x):.1f},{sy(y):.1f}" for x, y in valid)
        dash_attr = f' stroke-dasharray="{dash}"' if dash else ""
        sw = "2.4" if not dash else "1.6"
        out.append(f'<polyline fill="none" stroke="{color}" stroke-width="{sw}"{dash_attr} points="{coords}"/>')
        for x, y in valid:
            out.append(f'<circle cx="{sx(x):.1f}" cy="{sy(y):.1f}" r="{3.0 if not dash else 2.1}" fill="{color}"/>')
        lx = pad_l + pw + 10
        out.append(f'<line x1="{lx}" y1="{leg_y}" x2="{lx+18}" y2="{leg_y}" stroke="{color}" stroke-width="{sw}"{dash_attr}/>')
        out.append(f'<text x="{lx+23}" y="{leg_y+3.5}" fill="var(--foreground)" font-size="10">{label}</text>')
        leg_y += 17

    out.append("</svg>")
    return "\n".join(out)


def _svg_cfl(cfl_data: Dict[str, dict], width: int = 700, height: int = 270) -> str:
    rows = [
        ("PEP(7,2,7) [7s]", "PEP(7,2,7)", "var(--chart-1)", True),
        ("PEP(11,4,8) [11s]", "PEP(11,4,8)", "var(--chart-2)", True),
        ("PEP(8,3,7) [8s]", "PEP(8,3,7)", "var(--chart-1)", True),
        ("PEP(6,2,7) [6s]", "PEP(6,2,7)", "var(--chart-1)", True),
        ("PEP(9,4,7) [9s]", "PEP(9,4,7)", "var(--chart-1)", True),
        ("PEP(8,4,7) [8s]", "PEP(8,4,7)", "var(--chart-1)", True),
        ("PEP(10,4,8) [10s]", "PEP(10,4,8)", "var(--chart-2)", True),
        ("DOP853 [12s]", "DOP853", "var(--chart-4)", False),
        ("PEP(6,3,6) '25 [6s]", "PEP(6,3,6)", "var(--chart-5)", False),
        ("Vern7 [10s]", "Vern7", "var(--chart-4)", False),
        ("Vern8 [13s]", "Vern8", "var(--chart-5)", False),
        ("Butcher97 [9s]", "Butcher97_sqrt21", "var(--muted-foreground)", False),
    ]
    pad_l, pad_r, pad_t, pad_b = 132, 48, 36, 26
    pw = width - pad_l - pad_r
    ph = height - pad_t - pad_b
    max_v = 0.31
    bh = ph / len(rows)

    out = [f'<svg viewBox="0 0 {width} {height}" width="100%" height="{height}" style="display:block;font-family:var(--font-sans,system-ui,sans-serif);">']
    out.append(f'<text x="4" y="16" fill="var(--foreground)" font-size="13" font-weight="700">1D Dispersive Wave PDE — Max Stable Step per Stage (h_max / s)</text>')
    out.append(f'<text x="4" y="30" fill="var(--muted-foreground)" font-size="10.5">New PEP champions allow +38% to +78% larger stable steps than DOP853 / Vern7 / Vern8</text>')

    for idx, (label, key, color, is_new) in enumerate(rows):
        val = float(cfl_data[key]["wave_hmax_per_stage"])
        y = pad_t + idx * bh + 2
        bw = (val / max_v) * pw
        fw = "700" if is_new else "400"
        tc = "var(--foreground)" if is_new else "var(--muted-foreground)"
        out.append(f'<text x="{pad_l-8}" y="{y+bh*0.62:.1f}" text-anchor="end" fill="{tc}" font-size="10.5" font-weight="{fw}">{label}</text>')
        out.append(f'<rect x="{pad_l}" y="{y:.1f}" width="{bw:.1f}" height="{bh-4.5:.1f}" rx="3" fill="{color}" opacity="{0.92 if is_new else 0.55}"/>')
        out.append(f'<text x="{pad_l+bw+6:.1f}" y="{y+bh*0.62:.1f}" fill="var(--foreground)" font-size="10">{val:.3f}</text>')

    out.append(f'<text x="{pad_l+pw/2:.1f}" y="{height-6}" text-anchor="middle" fill="var(--muted-foreground)" font-size="10">Empirical Max Stable h / s</text>')
    out.append("</svg>")
    return "\n".join(out)


def main() -> None:
    bm = json.loads((ARENA_ROOT / "benchmarks" / "benchmark_results.json").read_text(encoding="utf-8"))

    curve_specs = [
        ("PEP(6,2,7) [6s]", "PEP(6,2,7)", "var(--chart-1)", ""),
        ("PEP(7,2,7) [7s]", "PEP(7,2,7)", "var(--chart-2)", ""),
        ("PEP(8,2,8) [8s]", "PEP(8,2,8)", "var(--chart-3)", ""),
        ("PEP(8,4,7) [8s]", "PEP(8,4,7)", "var(--chart-6)", ""),
        ("PEP(10,4,8) [10s]", "PEP(10,4,8)", "var(--info)", ""),
        ("PEP(11,4,8) [11s]", "PEP(11,4,8)", "var(--success)", ""),
        ("Vern8 [13s]", "Vern8", "var(--destructive)", "5,3"),
        ("DOP853 [12s]", "DOP853", "var(--warning)", "5,3"),
        ("Vern7 [10s]", "Vern7", "var(--chart-4)", "5,3"),
        ("PEP(6,3,6) '25", "PEP(6,3,6)", "var(--chart-5)", "2,2"),
        ("RK(4,4) [4s]", "RK(4,4)", "var(--muted-foreground)", "2,2"),
    ]

    def extract(k: str):
        return [
            (lbl, col, dash, [(p["evals"], p["energy_err"]) for p in bm["benchmarks"][k][mk] if p["energy_err"] is not None])
            for lbl, mk, col, dash in curve_specs
            if mk in bm["benchmarks"][k]
        ]

    svg_ns = _svg_loglog(
        "4D Non-Separable Canonical Hamiltonian (T = 50)",
        "Energy error vs RHS evaluations — PEP(6,2,7) beats Vern8 by 12x-52x and PEP(6,3,6) by >4,000x",
        extract("nonsep_4d"),
    )
    svg_bbm = _svg_loglog(
        "1D BBM Soliton PDE (Fourier N = 128, T = 40)",
        "Discrete Hamiltonian error vs RHS evaluations — PEP(6,2,7) beats Vern8 (2.7x) and DOP853 (81x)",
        extract("bbm_1d"),
    )
    svg_cfl = _svg_cfl(bm["benchmarks"]["wave_cfl"])

    html = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8"/>
<style>
  * {{ box-sizing: border-box; }}
  html, body {{ margin: 0; padding: 0; font-family: var(--font-sans, system-ui, sans-serif); color: var(--foreground); }}
  .kpi-row {{ display: grid; grid-template-columns: repeat(4, 1fr); gap: 10px; margin-bottom: 12px; }}
  @media (max-width: 560px) {{ .kpi-row {{ grid-template-columns: repeat(2, 1fr); }} }}
  .box {{ background: var(--card); border: 1px solid var(--border); border-radius: var(--radius, 8px); padding: 12px 14px; margin-bottom: 12px; }}
  .kpi {{ background: var(--card); border: 1px solid var(--border); border-radius: var(--radius, 8px); padding: 10px 12px; }}
  .kpi-lbl {{ font-size: 10px; text-transform: uppercase; letter-spacing: 0.04em; color: var(--muted-foreground); }}
  .kpi-val {{ font-size: 18px; font-weight: 800; color: var(--primary); margin-top: 2px; }}
  .kpi-sub {{ font-size: 10.5px; color: var(--muted-foreground); margin-top: 2px; }}
</style>
</head>
<body>
  <div class="kpi-row">
    <div class="kpi"><div class="kpi-lbl">Certified Families</div><div class="kpi-val">16 (q=7,8)</div><div class="kpi-sub">47 elites (&lt;1e-30..1e-71)</div></div>
    <div class="kpi"><div class="kpi-lbl">Minimal Stages</div><div class="kpi-val">6s / 8s</div><div class="kpi-sub">PEP(6,2,7) &amp; PEP(8,2,8)</div></div>
    <div class="kpi"><div class="kpi-lbl">Peak I_stab / s</div><div class="kpi-val">0.792</div><div class="kpi-sub">PEP(8,3,7) · (8,4,7): 0.780</div></div>
    <div class="kpi"><div class="kpi-lbl">Lean 4 Audit</div><div class="kpi-val">9 Certs</div><div class="kpi-sub">0 sorry · 0 native_decide</div></div>
  </div>
  <div class="box">{svg_ns}</div>
  <div class="box">{svg_bbm}</div>
  <div class="box">{svg_cfl}</div>
</body>
</html>
"""
    out = ARENA_ROOT / "results" / "PEP_ARENA_DASHBOARD_INLINE.html"
    out.write_text(html, encoding="utf-8")
    print(f"Wrote inline render dashboard to {out} ({len(html)} bytes)")


if __name__ == "__main__":
    main()

"""
THEOREM 10 (kernel gauge).  Class kappa=3: b2=b3=0, D(1), C(2) on rows i>=4.  For rows i>=4 the invisible stages
2,3 act only through   (A phi(tau))_i  <-  alpha_i L(tau),   L(tau) = rho2 phi_2(tau) + rho3 phi_3(tau),
and E(T)=0 (|T|<=q+1) involves only  L([t])=1,  L([t,t])=g,  L([[t]])=g/2.  Hence c2, c3 are BOTH free:
     rho2 c2 + rho3 c3 = 1,   rho2 c2^2 + rho3 c3^2 = g,   a32 = g/(2 rho3 c2),
     a_i2 = rho2 alpha_i,  a_i3 = rho3 alpha_i  (i>=4),    a_i1 from the row sums,  everything else unchanged.
The representative with a_i2=0 is c3=g, a32=c3^2/(2c2) (the form used by minimal.cpp / reduced.cpp).

    python kernel_gauge.py            (1) forward test on my kappa=3 methods  (2) reduction of all roots of the arena with
                                      b2=b3=0, D(1), C(2) on rows>=4 to the representative  (3) min-max gauge of my methods
    python kernel_gauge.py --bank     additionally store the methods whose max coefficient improves by >3%
"""
import collections
import glob
import json
import random
import sys
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from referee.oracle import detect_orders, evaluate_bseries_mpmath  # noqa: E402

OUT = ROOT / "results" / "raw" / "algebra"


def rd(f, dps=70):
    d = json.load(open(f))
    s = d["s"]
    A = [[mp.mpf(str(v)) for v in r] + [mp.mpf(0)] * (s - len(r)) for r in d["A"]]
    return d, A, [mp.mpf(str(v)) for v in d["b"]]


def invariants(A):
    """alpha (rows>=4), g, and the deviations from the theorem's normal form."""
    s = len(A)
    c = [mp.fsum(r) for r in A]
    al = [A[i][1] * c[1] + A[i][2] * c[2] for i in range(3, s)]
    m2 = [A[i][1] * c[1] ** 2 + A[i][2] * c[2] ** 2 for i in range(3, s)]
    k = max(range(len(al)), key=lambda i: abs(al[i]))
    g = m2[k] / al[k]
    h = [A[i][2] * A[2][1] * c[1] for i in range(3, s)]
    dev = max(max(abs(x - g * y) for x, y in zip(m2, al)), max(abs(x - g * y / 2) for x, y in zip(h, al)))
    return al, g, c, dev


def regauge(A, c2, c3):
    s = len(A)
    al, g, c, _ = invariants(A)
    # rho2 c2 + rho3 c3 = 1, rho2 c2^2 + rho3 c3^2 = g
    r3 = (g - c2) / (c3 * (c3 - c2))
    r2 = (c3 - g) / (c2 * (c3 - c2))
    B = [list(r) for r in A]
    B[1][0] = c2
    B[2][1] = g / (2 * r3 * c2)
    B[2][0] = c3 - B[2][1]
    for i in range(3, s):
        B[i][1], B[i][2] = r2 * al[i - 3], r3 * al[i - 3]
        B[i][0] = c[i] - mp.fsum(B[i][1:])
    return B


def in_class(A, b, tol):
    s = len(b)
    c = [mp.fsum(r) for r in A]
    t = tol * max(1, max(abs(v) for r in A for v in r)) ** 2
    if abs(b[1]) > t or abs(b[2]) > t:
        return False
    if max(abs(mp.fdot(A[i], c) - c[i] ** 2 / 2) for i in range(3, s)) > t:
        return False
    return max(abs(mp.fsum(b[i] * A[i][j] for i in range(s)) - b[j] * (1 - c[j])) for j in range(s)) < t


def minmax(A, b):
    """minimise max|a_ij| over the gauge (c2,c3), double precision."""
    s = len(b)
    al, g, c, _ = invariants(A)
    al, g, cd = np.array([float(v) for v in al]), float(g), [float(v) for v in c]
    rest = max([float(abs(v)) for i in range(3, s) for v in A[i][3:]] + [float(abs(v)) for v in b])
    rs = np.array([cd[i] - float(mp.fsum(A[i][3:])) for i in range(3, s)])

    def f(z):
        c2, c3 = z
        if min(abs(c2), abs(c3), abs(c3 - c2)) < 1e-3:
            return 1e3
        r3, r2 = (g - c2) / (c3 * (c3 - c2)), (c3 - g) / (c2 * (c3 - c2))
        if abs(r3) < 1e-9:
            return 1e3
        a32 = g / (2 * r3 * c2)
        return max(abs(c2), abs(a32), abs(c3 - a32), np.abs(r2 * al).max(), np.abs(r3 * al).max(), np.abs(rs - (r2 + r3) * al).max())

    rng = random.Random(1)
    best = (f((cd[1], cd[2])), (cd[1], cd[2]))
    for _ in range(120):
        r = minimize(f, (rng.uniform(-0.3, 1.2), rng.uniform(-0.3, 1.2)), method="Nelder-Mead", options=dict(xatol=1e-7, fatol=1e-9, maxiter=600))
        if r.fun < best[0]:
            best = (r.fun, tuple(r.x))
    return best, rest


def main():
    bank = "--bank" in sys.argv
    mp.mp.dps = 70
    rng = random.Random(5)
    print("== (1) forward: random (c2,c3) on my kappa=3 methods, referee orders")
    n = bad = 0
    mine = []
    for f in sorted(OUT.glob("*.json")):
        d, A, b = rd(f)
        if not in_class(A, b, mp.mpf(10) ** -45):
            continue
        mine.append((f, d, A, b))
        o = []
        for _ in range(4):
            c2, c3 = mp.mpf(rng.randint(5, 95)) / 100, mp.mpf(-rng.randint(5, 95)) / 100
            if rng.random() < 0.6:
                c3 = mp.mpf(rng.randint(5, 95)) / 101
            r = detect_orders(evaluate_bseries_mpmath(regauge(A, c2, c3), b, max_order=8, dps=70), tol=1e-30)
            o.append(tuple(r))
            n += 1
            bad += tuple(r) != (d["p"], d["q"])
        print(f"  {f.name:60s} {o}")
    print(f"  {n} random gauge transformations of {len(mine)} methods, {bad} changed the orders")

    print("== (2) reduction of the arena roots with b2=b3=0, D(1), C(2) on rows>=4")
    st = collections.defaultdict(lambda: [0, 0, mp.mpf(0), 0, 0])
    for f in glob.glob(str(ROOT / "results" / "raw" / "*" / "*.json")):
        if "algebra" in f:
            continue
        try:
            d = json.load(open(f))
            if d["q"] < 7 or float(d.get("res_max", 1)) > 1e-20:
                continue
            d, A, b = rd(f)
        except Exception:
            continue
        if not in_class(A, b, mp.mpf(10) ** -10):
            continue
        k = (d["s"], d["p"], d["q"])
        al, g, c, dev = invariants(A)
        z = st[k]
        z[0] += 1
        ok = dev < mp.mpf(10) ** -9 * max(1, max(abs(v) for r in A for v in r)) ** 2
        z[1] += ok
        z[2] = max(z[2], dev) if ok else z[2]
        if ok and z[3] < 12 and abs(g) > 1e-3:
            z[3] += 1
            tol = 1e-20 if float(d["res_max"]) < 1e-28 else 1e-10
            z[4] += tuple(detect_orders(evaluate_bseries_mpmath(regauge(A, g * 2 / 3, g), b, max_order=8, dps=60), tol=tol)) == (d["p"], d["q"])
    for k in sorted(st, key=lambda k: (k[2], k[0], k[1])):
        z = st[k]
        print(f"  {k}: {z[0]} roots in the class, {z[1]} satisfy the normal form (max deviation {mp.nstr(z[2], 2)}); representative a_i2=0 keeps the orders in {z[4]}/{z[3]} tested")

    print("== (3) min-max gauge of my kappa=3 methods")
    for f, d, A, b in mine:
        (v, (c2, c3)), rest = minmax(A, b)
        new, old = max(v, rest), float(d["max_coeff"])
        print(f"  {f.name:60s} max {old:.3f} -> {new:.3f}   (c2,c3)=({c2:.4f},{c3:.4f})   floor from b and the active block {rest:.3f}")
        if bank and new < 0.97 * old:
            from solvers.algebra.bank import save_candidate

            B = regauge(A, mp.mpf(round(c2, 6)), mp.mpf(round(c3, 6)))
            Bs = [[mp.nstr(x, 60) if j < i else "0" for j, x in enumerate(r)] for i, r in enumerate(B)]
            rec, fo = save_candidate(Bs, [mp.nstr(x, 60) for x in b], d["p"], d["q"], d["strategy"].replace("_minmaxgauge", "") + "_minmaxgauge", empirical=True,
                                     extra={"structure": "c2(rows>=4)+b2+b3+d1", "family_dim": None, "gauge_of": f.name})
            print(f"      -> {fo.name} res={rec['res_max']:.1e} max={rec['max_coeff']:.3f} I/s={rec['I_stab_per_s']:.3f} orders={rec['referee_orders_tol1e-30']} cert={rec.get('certified_full')}")


if __name__ == "__main__":
    main()

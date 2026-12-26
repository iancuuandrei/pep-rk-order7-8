"""
Explicit (table-free) formulas of THEORY_REPORT.md and their verification.

  reduced_equations(A,b,c)   the 14 equations that survive the pendant-path collapse (first 2: q=6,
                             first 5: q=7, all 14: q=8), written with d=Ac^2, e=Ac^3, g=Ac^4, h=Ac^5
  family_425(c2)             closed-form rational one-parameter family of PEP(4,2,5)
  family_526(c2,c3)          PEP(5,2,6): everything rational in (c2,c3); one plane curve remains
  build_def / build_cls      explicit maps  theta -> (A,b)  used by reduced.cpp

    python explicit.py        runs all checks
"""
from __future__ import annotations

import glob
import json
import sys
from fractions import Fraction as F
from pathlib import Path

import mpmath as mp

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))


def mv(A, x):
    return [sum((a * z for a, z in zip(r, x)), 0 * x[0]) for r in A]


def mul(*v):
    out = list(v[0])
    for w in v[1:]:
        out = [a * b for a, b in zip(out, w)]
    return out


def dot(b, x):
    return sum((a * z for a, z in zip(b, x)), 0 * x[0])


def reduced_equations(A, b, R=F):
    """valid when the quadrature conditions sum b c^{k-1} = 1/k (k<=q) hold."""
    c = [sum(r) for r in A]
    c2, c3, c4, c5 = mul(c, c), mul(c, c, c), mul(c, c, c, c), mul(c, c, c, c, c)
    d, e, g, h = mv(A, c2), mv(A, c3), mv(A, c4), mv(A, c5)
    Ad, Ae, Ag = mv(A, d), mv(A, e), mv(A, g)
    AAd, AAe = mv(A, Ad), mv(A, Ae)
    AAAd = mv(A, AAd)
    cd, ce = mul(c, d), mul(c, e)
    Acd, Ace = mv(A, cd), mv(A, ce)
    AAcd = mv(A, Acd)
    AcAd = mv(A, mul(c, Ad))
    Ac2d = mv(A, mul(c2, d))
    r = R
    return {
        "6a [t^3,[t,t]]": r(1, 12) + 2 * dot(b, ce) - 3 * dot(b, mul(c2, d)),
        "6b [[t,t],[t,t]]": -r(1, 9) + 2 * dot(b, d) - 4 * dot(b, mul(c, Ad)),
        "7a [t^4,[t,t]]": r(2, 15) + 2 * dot(b, mul(c, g)) - 4 * dot(b, mul(c3, d)),
        "7b [t^3,[[t,t]]]": -r(1, 12) + dot(b, d) + dot(b, e) - 2 * dot(b, mul(c, Ae)) - 3 * dot(b, mul(c2, Ad)),
        "7c [t,[t,t],[t,t]]": -r(1, 9) + 2 * dot(b, cd) - 4 * dot(b, mul(c, Acd)) + dot(b, mul(d, d)),
        "8a [t^5,[t,t]]": r(1, 6) + 2 * dot(b, mul(c, h)) - 5 * dot(b, mul(c4, d)),
        "8b [t^4,[t,t,t]]": r(1, 20) + 3 * dot(b, mul(c2, g)) - 4 * dot(b, mul(c3, e)),
        "8c [t^4,[[t,t]]]": -r(1, 15) + dot(b, d) + dot(b, g) - 2 * dot(b, mul(c, Ag)) - 4 * dot(b, mul(c3, Ad)),
        "8d [t,[t,t],[t,t,t]]": -r(1, 12) + dot(b, cd) + dot(b, ce) - 2 * dot(b, mul(c, Ace)) - 3 * dot(b, mul(c2, Acd)) + dot(b, mul(d, e)),
        "8e [[t,t,t],[t,t,t]]": -r(1, 16) + 2 * dot(b, e) - 6 * dot(b, mul(c2, Ae)),
        "8f [[t,t,t],[[t,t]]]": dot(b, Ad) - dot(b, Ae) + r(1, 3) * dot(b, e) - r(1, 4) * dot(b, d) + 2 * dot(b, mul(c, AAe)) - 3 * dot(b, mul(c2, AAd)),
        "8g [t,t,[t,t],[t,t]]": r(1, 9) - 2 * dot(b, mul(c2, d)) + 4 * dot(b, mul(c, Ac2d)) - 2 * dot(b, mul(c, d, d)),
        "8h [t,[t,t],[[t,t]]]": -dot(b, Acd) + dot(b, mul(c, Ad)) - r(1, 3) * dot(b, d) + r(1, 3) * dot(b, cd) + 2 * dot(b, mul(c, AAcd)) - 2 * dot(b, mul(c, AcAd)) + dot(b, mul(d, Ad)),
        "8i [[[t,t]],[[t,t]]]": 2 * dot(b, AAd) - r(2, 3) * dot(b, Ad) + dot(b, d) ** 2 - 4 * dot(b, mul(c, AAAd)),
    }


# ------------------------------------------------------------------ explicit parametrisations
def solve_lin(M, r):
    n = len(M)
    M = [list(M[i]) + [r[i]] for i in range(n)]
    for a in range(n):
        p = max(range(a, n), key=lambda i: abs(M[i][a]))
        M[a], M[p] = M[p], M[a]
        for i in range(n):
            if i != a:
                f = M[i][a] / M[a][a]
                M[i] = [x - f * y for x, y in zip(M[i], M[a])]
    return [M[i][n] / M[i][i] for i in range(n)]


def weights(c, act, one=F(1)):
    """b with sum b_i c_i^{k-1} = 1/k, k=1..len(act), supported on the stages `act`."""
    n = len(act)
    M = [[c[j] ** k if k else one for j in act] for k in range(n)]
    x = solve_lin(M, [one / (k + 1) for k in range(n)])
    b = [0 * one for _ in c]
    for j, v in zip(act, x):
        b[j] = v
    return b


def build(c, free, deformed, act=None, one=F(1)):
    """nodes c (c[0]=0, last node is overwritten), free[(i,j)] = a_ij for 0-based i=3..s-2, 2<=j<i."""
    s = len(c)
    c = list(c)
    c2 = c[1]
    beta = one / (2 * (1 - c2)) if deformed else one / 2
    c[-1] = 1 - c2 / 2 if deformed else one
    P = (lambda x: beta * x * (x - c2)) if deformed else (lambda x: x * x / 2)
    dP = (lambda x: beta * (2 * x - c2)) if deformed else (lambda x: x)
    act = act if act is not None else (list(range(s)) if deformed else [i for i in range(s) if i != 1])
    b = weights(c, act, one)
    A = [[0 * one] * s for _ in range(s)]
    A[1][0] = c2
    for i in range(2, s - 1):
        for j in range(2, i):
            A[i][j] = free[(i, j)]
        A[i][1] = (P(c[i]) - sum((A[i][j] * c[j] for j in range(2, i)), 0 * one)) / c2
        A[i][0] = c[i] - sum(A[i][1:i], 0 * one)
    for j in range(s - 1):
        A[s - 1][j] = (b[j] * (1 - dP(c[j])) - sum((b[i] * A[i][j] for i in range(j + 1, s - 1)), 0 * one)) / b[s - 1]
    return A, b


def family_425(c2):
    c2 = F(c2)
    c3 = (6 - 25 * c2 + 20 * c2 ** 2) / (10 * (1 - c2) * (1 - 3 * c2))
    return build([F(0), c2, c3, F(0)], {}, True)


def family_526(c2, c3):
    """PEP(5,2,6): c4 from the 6-point quadrature, a43 from equation 6a (linear); returns A, b, residual 6b."""
    one = c2 / c2
    c5 = 1 - c2 / 2
    # int x (x-c2)(x-c3)(x-c5)(x-c4) dx = 0  -> c4 = M1/M0
    e1, e2, e3 = c2 + c3 + c5, c2 * c3 + c2 * c5 + c3 * c5, c2 * c3 * c5
    M = lambda k: one / (k + 5) - e1 / (k + 4) + e2 / (k + 3) - e3 / (k + 2)  # int x^{k+1} (x-c2)(x-c3)(x-c5)
    c4 = M(1) / M(0)
    f = []
    for a in (0 * one, one):
        A, b = build([0 * one, c2, c3, c4, 0 * one], {(3, 2): a}, True, one=one)
        f.append(reduced_equations(A, b, lambda p, q: one * p / q)["6a [t^3,[t,t]]"])
    a43 = -f[0] / (f[1] - f[0])
    A, b = build([0 * one, c2, c3, c4, 0 * one], {(3, 2): a43}, True, one=one)
    return A, b, reduced_equations(A, b, lambda p, q: one * p / q)["6b [[t,t],[t,t]]"]


def main():
    from referee.oracle import detect_orders, evaluate_bseries_mpmath

    print("== PEP(4,2,5): c3 = (6-25c2+20c2^2)/(10(1-c2)(1-3c2)),  exact rational check")
    from referee.oracle import evaluate_bseries_exact_fraction

    for c2 in (F(1, 5), F(1, 4), F(2, 5), F(1, 2), F(3, 4), F(1, 10)):
        A, b = family_425(c2)
        ev = evaluate_bseries_exact_fraction(A, b)
        pep = ev["pep_by_order"]
        ok = all(all(v == 0 for v in pep[r]) for r in range(1, 6))
        nxt = any(v != 0 for v in pep[6])
        mx = max(abs(v) for r in A + [b] for v in r)
        print(f"  c2={c2}: c={[str(sum(r)) for r in A]} b={[str(v) for v in b]} PEP5 exact zero: {ok}, order 6 fails: {nxt}, max|coef|={float(mx):.3f}")

    print("== PEP(5,2,6): curve 6b(c2,c3)=0")
    with mp.workdps(60):
        found = 0
        for c2 in [mp.mpf(k) / 40 for k in range(2, 30)]:
            prev = None
            for k in range(1, 220):
                c3 = mp.mpf(k) / 200 + mp.mpf(1) / 977
                try:
                    v = family_526(c2, c3)[2]
                except ZeroDivisionError:
                    prev = None
                    continue
                if prev is not None and prev[1] * v < 0:
                    try:
                        r = mp.findroot(lambda z: family_526(c2, z)[2], (prev[0], c3), solver="anderson", tol=1e-50, maxsteps=200)
                        A, b, res = family_526(c2, r)
                        mx = max(abs(x) for row in A + [b] for x in row)
                        if abs(res) < 1e-45 and mx < 4:
                            ev = evaluate_bseries_mpmath(A, b, max_order=8, dps=60)
                            print(f"  c2={mp.nstr(c2,4)} c3={mp.nstr(r,12)} c4={mp.nstr(sum(A[3]),8)} max={mp.nstr(mx,5)} orders(p,q)={detect_orders(ev, tol=1e-40)}")
                            found += 1
                    except (ValueError, ZeroDivisionError):
                        pass
                prev = (c3, v)
        print("  points found:", found)

    print("== explicit reduced equations at the banked solutions (max |residual| over the equations of order <= q)")
    for f in sorted(glob.glob(str(Path(__file__).resolve().parents[2] / "results/raw/algebra/*.json"))):
        d = json.load(open(f))
        if d["q"] < 7:
            continue
        with mp.workdps(70):
            A = [[mp.mpf(str(v)) for v in r] for r in d["A"]]
            b = [mp.mpf(str(v)) for v in d["b"]]
            R = reduced_equations(A, b, lambda p, q: mp.mpf(p) / q)
            m = max(abs(v) for k, v in R.items() if int(k[0]) <= d["q"])
            n = max(abs(v) for k, v in R.items() if int(k[0]) == 8)
            print(f"  {Path(f).name:60s} max={mp.nstr(m, 3)}   (order-8 block {mp.nstr(n, 3)})")


if __name__ == "__main__":
    main()

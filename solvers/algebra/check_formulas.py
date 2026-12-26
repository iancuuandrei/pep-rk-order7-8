"""
Independent test of the formulas PRINTED in THEORY_REPORT.md (sections 3.4, 3.5, 4.2, 5.3, 5.4, 5.5, 6.1, 7.1, 7.2, 8.2, 8.3, 8.4).

Every chart is re-implemented here from the text of the report, not from the C++ engines: the free parameters are read off a
stored method, the tableau is rebuilt with the printed formulas and compared with the stored one (60 digits), the printed
residuals are evaluated, and the rebuilt method (with a different c2) goes through the referee's order detection.

    python check_formulas.py          -> logs/check_formulas.txt
"""
import glob
import json
import sys
from pathlib import Path

import mpmath as mp
import sympy as sp

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from referee.oracle import detect_orders, evaluate_bseries_mpmath  # noqa: E402

OUT = ROOT / "results" / "raw" / "algebra"
LOG = open(Path(__file__).resolve().parent / "logs" / "check_formulas.txt", "w", encoding="utf8")
BAD = []
mp.mp.dps = 70
M = mp.mpf
TOL = M(10) ** -48


def say(*a):
    t = " ".join(str(x) for x in a)
    print(t, flush=True)
    LOG.write(t + "\n")
    LOG.flush()


def check(name, val, tol=TOL):
    val = abs(val)
    ok = val < tol
    if not ok:
        BAD.append(name)
    say(f"   {'ok ' if ok else 'BAD'} {name:86s} {mp.nstr(val, 2)}")


def rd(f):
    d = json.load(open(f))
    s = d["s"]
    A = [[M(str(d["A"][i][j])) if j < i else M(0) for j in range(s)] for i in range(s)]
    return d, A, [M(str(v)) for v in d["b"]]


def orders(A, b):
    return tuple(detect_orders(evaluate_bseries_mpmath(A, b, max_order=8, dps=70), tol=1e-30))


def solve(rows, rhs):
    return list(mp.lu_solve(mp.matrix(rows), mp.matrix(rhs)))


def poly_int(roots, extra=0):
    """int_0^1 z^extra z(z-1) prod(z - r) dz"""
    p = [M(1)]
    for r in [M(0), M(1)] + list(roots):
        p = [(p[k - 1] if k else M(0)) - (r * p[k] if k < len(p) else M(0)) for k in range(len(p) + 1)]
    return mp.fsum(c / (k + 1 + extra) for k, c in enumerate(p))


# ------------------------------------------------------------------ section 3.4
def deformed():
    say("== 3.4 deformed chart: rebuild all stored deformed methods from c2..c_{s-1} and a_ij (3<=j<i<=s-1)")
    worst, n = M(0), 0
    for f in sorted(OUT.glob("*deformed*.json")):
        d, A, b = rd(f)
        s, q = d["s"], d["q"]
        c = [mp.fsum(r) for r in A]
        c2 = c[1]
        C = [M(0)] + c[1 : s - 1] + [1 - c2 / 2]
        be = 1 / (2 * (1 - c2))
        P = lambda x: be * x * (x - c2)  # noqa: E731
        w = lambda x: (C[-1] - x) / (1 - c2)  # noqa: E731   1 - P'(x)
        B = solve([[x**k for x in C] for k in range(s)], [M(1) / (k + 1) for k in range(s)])
        R = [[M(0)] * s for _ in range(s)]
        R[1][0] = c2
        for i in range(2, s - 1):
            for j in range(2, i):
                R[i][j] = A[i][j]
            R[i][1] = (P(C[i]) - mp.fsum(R[i][j] * C[j] for j in range(2, i))) / c2
            R[i][0] = C[i] - mp.fsum(R[i][1:])
        for j in range(s - 1):
            R[s - 1][j] = (B[j] * w(C[j]) - mp.fsum(B[i] * R[i][j] for i in range(j + 1, s - 1))) / B[s - 1]
        e = max([abs(R[i][j] - A[i][j]) for i in range(s) for j in range(s)] + [abs(x - y) for x, y in zip(B, b)])
        # quadrature conditions s < k <= q
        e = max([e] + [abs(mp.fsum(B[i] * C[i] ** (k - 1) for i in range(s)) - M(1) / k) for k in range(s + 1, q + 1)])
        worst, n = max(worst, e), n + 1
    check(f"max |rebuilt - stored| over {n} deformed methods", worst)
    # the last row satisfies its row sum and (a) automatically: random point, no solution
    s, c2 = 7, M("0.31")
    C = [M(0), c2, M("0.22"), M("0.47"), M("0.71"), M("0.93"), 1 - c2 / 2]
    be = 1 / (2 * (1 - c2))
    B = solve([[x**k for x in C] for k in range(s)], [M(1) / (k + 1) for k in range(s)])
    R = [[M(0)] * s for _ in range(s)]
    R[1][0] = c2
    for i in range(2, s - 1):
        for j in range(2, i):
            R[i][j] = M((7 * i + 3 * j) % 11 - 5) / 13
        R[i][1] = (be * C[i] * (C[i] - c2) - mp.fsum(R[i][j] * C[j] for j in range(2, i))) / c2
        R[i][0] = C[i] - mp.fsum(R[i][1:])
    for j in range(s - 1):
        R[s - 1][j] = (B[j] * (C[-1] - C[j]) / (1 - c2) - mp.fsum(B[i] * R[i][j] for i in range(j + 1, s - 1))) / B[s - 1]
    check("random chart point: row sum of the last row = c_s", mp.fsum(R[s - 1]) - C[-1])
    check("random chart point: (a) in the last row", mp.fsum(R[s - 1][j] * C[j] for j in range(s)) - be * C[-1] * (C[-1] - c2))
    check("3.3: u([[t]]) - 1/6 = -c2/(12(1-c2))", mp.fsum(B[i] * mp.fsum(R[i][j] * C[j] for j in range(s)) for i in range(s)) - M(1) / 6 + c2 / (12 * (1 - c2)))
    BA = [[B[i] * R[i][j] + R[j][i] * B[j] - B[i] * B[j] for j in range(s)] for i in range(s)]
    check("3.1: M_s 1 = c2/(1-c2) b(1/2-c)", max(abs(mp.fsum(BA[i]) - c2 / (1 - c2) * B[i] * (M(1) / 2 - C[i])) for i in range(s)))


# ------------------------------------------------------------------ section 3.5
def closed_forms():
    say("== 3.5 closed forms")
    u, v = sp.symbols("u v")
    c4 = (20 * u**2 * v - 15 * u**2 - 25 * u * v + 18 * u + 6 * v - 4) / (30 * u**2 * v - 20 * u**2 - 40 * u * v + 25 * u + 10 * v - 6)
    a43 = ((105 * u**3 - 215 * u**2 + 120 * u - 16) * (20 * u**2 * v - 15 * u**2 - 25 * u * v + 18 * u + 6 * v - 4) * (30 * u**3 * v - 20 * u**3 - 60 * u**2 * v + 40 * u**2 + 35 * u * v - 24 * u - 6 * v + 4)
           * (30 * u**2 * v**2 - 40 * u**2 * v + 15 * u**2 - 40 * u * v**2 + 50 * u * v - 18 * u + 10 * v**2 - 12 * v + 4)
           / (5 * v * (u - v) * (30 * u**2 * v - 20 * u**2 - 40 * u * v + 25 * u + 10 * v - 6) ** 3 * (42 * u**3 * v - 28 * u**3 + 24 * u**2 * v**2 - 132 * u**2 * v + 77 * u**2 - 32 * u * v**2 + 112 * u * v - 60 * u + 8 * v**2 - 24 * v + 12)))
    cur = -200 * (u - 1) * (3 * u - 1) * (9 * u**2 - 12 * u + 2) * v**2 + 10 * (945 * u**5 - 2160 * u**4 + 1260 * u**3 + 102 * u**2 - 176 * u + 24) * v - 6300 * u**5 + 15825 * u**4 - 12430 * u**3 + 3110 * u**2 - 120 * u - 24
    disc = 893025 * u**10 - 5443200 * u**9 + 14094000 * u**8 - 20225700 * u**7 + 17629560 * u**6 - 9652080 * u**5 + 3336580 * u**4 - 718560 * u**3 + 92736 * u**2 - 6528 * u + 192
    check("discriminant of the curve = 100 * printed polynomial", M(0) if sp.expand(sp.discriminant(sp.expand(cur), v) - 100 * disc) == 0 else M(1))
    check("the degree-10 polynomial is irreducible over Q", M(0) if len(sp.factor_list(disc)[1]) == 1 and sp.factor_list(disc)[1][0][1] == 1 else M(1))
    fc4, fa, fcur = (sp.lambdify((u, v), e, "mpmath") for e in (c4, a43, cur))
    worst = None
    for uu in (M(1) / 8, M("0.15"), M("0.2"), M("0.25")):
        a, b_, c_ = [M(sp.Rational(t).p) / sp.Rational(t).q for t in sp.Poly(cur.subs(u, sp.nsimplify(str(mp.nstr(uu, 10)))), v).all_coeffs()]
        for sg in (1, -1):
            vv = (-b_ + sg * mp.sqrt(b_ * b_ - 4 * a * c_)) / (2 * a)
            c2, C = uu, [M(0), uu, vv, fc4(uu, vv), 1 - uu / 2]
            B = solve([[x**k for x in C] for k in range(5)], [M(1) / (k + 1) for k in range(5)])
            be = 1 / (2 * (1 - c2))
            R = [[M(0)] * 5 for _ in range(5)]
            R[1][0] = c2
            R[2][1] = be * C[2] * (C[2] - c2) / c2
            R[2][0] = C[2] - R[2][1]
            R[3][2] = fa(uu, vv)
            R[3][1] = (be * C[3] * (C[3] - c2) - R[3][2] * C[2]) / c2
            R[3][0] = C[3] - R[3][1] - R[3][2]
            for j in range(4):
                R[4][j] = (B[j] * (C[4] - C[j]) / (1 - c2) - mp.fsum(B[i] * R[i][j] for i in range(j + 1, 4))) / B[4]
            o = orders(R, B)
            worst = o if o != (2, 6) else worst
    check("8 points of the printed curve give order (2,6) in the referee", M(0) if worst is None else M(1))
    # PEP(4,2,5)
    ok = True
    for c2 in (M(1) / 5, M("0.45"), M("0.8")):
        C = [M(0), c2, (6 - 25 * c2 + 20 * c2**2) / (10 * (1 - c2) * (1 - 3 * c2)), 1 - c2 / 2]
        B = solve([[x**k for x in C] for k in range(4)], [M(1) / (k + 1) for k in range(4)])
        be = 1 / (2 * (1 - c2))
        R = [[M(0)] * 4 for _ in range(4)]
        R[1][0] = c2
        R[2][1] = be * C[2] * (C[2] - c2) / c2
        R[2][0] = C[2] - R[2][1]
        for j in range(3):
            R[3][j] = (B[j] * (C[3] - C[j]) / (1 - c2) - mp.fsum(B[i] * R[i][j] for i in range(j + 1, 3))) / B[3]
        ok &= orders(R, B) == (2, 5)
    check("PEP(4,2,5): printed c3 gives order (2,5) for c2 = 1/5, 9/20, 4/5", M(0) if ok else M(1))


def rational_526():
    """the rational point c2=1/3 of the PEP(5,2,6) curve, exact arithmetic (referee's Fraction evaluation)"""
    from fractions import Fraction as F

    from referee.oracle import evaluate_bseries_exact_fraction

    say("== 3.5 exact rational PEP(5,2,6)")
    A = [["0"] * 5, ["1/3"] + ["0"] * 4, ["-103477/30000", "51359/10000", "0", "0", "0"], ["-60662801/7590000", "3156531/290000", "-57918/36685", "0", "0"],
         ["-331140355/2031555408", "1499803905/1486638832", "-6000000/305291903", "4500000/631180711", "0"]]
    b = ["50591/498410", "29591/59682", "234375/184070656", "-78125/19460448", "9341/23040"]
    A, b = [[F(v) for v in r] for r in A], [F(v) for v in b]
    check("c = (0, 1/3, 253/150, 197/150, 5/6)", M(0) if [sum(r) for r in A] == [F(0), F(1, 3), F(253, 150), F(197, 150), F(5, 6)] else M(1))
    ev = evaluate_bseries_exact_fraction(A, b)
    z = {k: {r: all(v == 0 for v in ev[k][r]) for r in ev[k]} for k in ("classical_by_order", "pep_by_order")}
    o = tuple(max(r for r in z[k] if all(z[k][t] for t in z[k] if t <= r)) for k in z)
    check(f"referee, exact rational arithmetic: all conditions exactly 0 up to orders {o}, not beyond", M(0) if o == (2, 6) else M(1))
    check("largest coefficient 3156531/290000 = 10.88", M(0) if max(abs(v) for r in A + [b] for v in r) == F(3156531, 290000) else M(1))

# ------------------------------------------------------------------ sections 8.2, 8.3, 5.3, 4.2
def visible(A, b, kap):
    """visible data of a kappa = 2/3 method: x (interior nodes), al (interior), alL, a (active block), g, weights b0, bi, bL"""
    s = len(b)
    c = [mp.fsum(r) for r in A]
    f = kap  # index of the first visible interior stage (0-based)
    al = [mp.fsum(A[i][k] * c[k] for k in range(1, kap)) for i in range(f, s)]
    k = max(range(len(al)), key=lambda i: abs(al[i]))
    g = mp.fsum(A[f + k][m] * c[m] ** 2 for m in range(1, kap)) / al[k]
    return c[f : s - 1], al[:-1], al[-1], [[A[i][j] for j in range(f, s - 1)] for i in range(f, s)], g, b[0], b[f : s - 1], b[s - 1], c


def residuals(x, bi, bL, al, alL, a, g, kap):
    """printed defect-form residuals, sums over the visible stages only (interior + last)"""
    n = len(x)
    X = list(x) + [M(1)]
    B = list(bi) + [bL]
    AL = list(al) + [alL]
    N = range(n + 1)
    mom = lambda m: [(AL[i] * g ** (m - 1) if kap == 3 else M(0)) + mp.fsum(a[i][j] * x[j] ** m for j in range(n)) for i in N]  # noqa: E731
    C = {m: [v - X[i] ** (m + 1) / (m + 1) for i, v in enumerate(mom(m))] for m in (2, 3, 4, 5)}
    de, rh, si = C[2], C[3], C[4]
    AT = lambda w: [mp.fsum(w[i] * a[i][j] for i in N) for j in range(n)] + [M(0)]  # noqa: E731
    Av = lambda w: [mp.fsum(a[i][j] * w[j] for j in range(n)) for i in N]  # noqa: E731
    # printed explicit column defects (last stage eliminated)
    ep = [B[j] * (1 - X[j]) ** 2 / 2 - mp.fsum(B[i] * (1 - X[i]) * a[i][j] for i in range(j + 1, n)) for j in range(n)] + [M(0)]
    ze = [B[j] * (1 - X[j]) ** 2 * (2 + X[j]) / 3 - mp.fsum(B[i] * (1 - X[i] ** 2) * a[i][j] for i in range(j + 1, n)) for j in range(n)] + [M(0)]
    et = [B[j] * (1 - X[j]) ** 2 * (3 + 2 * X[j] + X[j] ** 2) / 4 - mp.fsum(B[i] * (1 - X[i] ** 3) * a[i][j] for i in range(j + 1, n)) for j in range(n)] + [M(0)]
    # the same defects from their definition
    dfn = max(abs(ep[j] - (AT([B[i] * X[i] for i in N])[j] - B[j] * (1 - X[j] ** 2) / 2)) for j in range(n))
    dfn = max([dfn] + [abs(ze[j] - (AT([B[i] * X[i] ** 2 for i in N])[j] - B[j] * (1 - X[j] ** 3) / 3)) for j in range(n)])
    dfn = max([dfn] + [abs(et[j] - (AT([B[i] * X[i] ** 3 for i in N])[j] - B[j] * (1 - X[j] ** 4) / 4)) for j in range(n)])
    dot = lambda *v: mp.fsum(mp.fprod(w[i] for w in v) for i in N)  # noqa: E731
    Nk = lambda k, m: mp.fsum(B[i] * X[i] ** k * C[m][i] for i in N)  # noqa: E731
    X2 = [t * t for t in X]
    Ade, Arh = Av(de), Av(rh)
    ATe = AT(ep)
    R = {
        "K1": dot(ep, AL), "6a": 2 * Nk(1, 3) - 3 * Nk(2, 2), "6b": dot(ep, de), "7a": 2 * Nk(1, 4) - 4 * Nk(3, 2),
        "7b": 2 * dot(ep, rh) + 3 * dot(ze, de), "7c": dot(B, de, de) - 4 * dot(ep, X, de)}
    K = {"K2": dot(ze, AL), "K3": dot(ATe, AL), "K4": dot(B, de, AL) - 2 * dot(X, ep, AL), "S": dot(B, AL, AL)}
    E = {
        "8a": 2 * Nk(1, 5) - 5 * Nk(4, 2), "8b": 3 * Nk(2, 4) - 4 * Nk(3, 3), "8c": 2 * dot(ep, si) + 4 * dot(et, de),
        "8d": dot(B, de, rh) - 2 * dot(ep, X, rh) - 3 * dot(ze, X, de), "8e": dot(ze, rh), "8f": 2 * dot(ep, Arh) - 3 * dot(ze, Ade),
        "8g": dot(B, X, de, de) - 2 * dot(ep, X2, de), "8h": dot(B, de, Ade) - 2 * dot(ep, X, Ade) + 2 * dot(ep, Av([X[i] * de[i] for i in N])), "8i": dot(ep, Av(Ade))}
    P = {5: [Nk(1, 2)], 6: [Nk(1, 2), Nk(1, 3), Nk(2, 2)], 7: [Nk(1, 2), Nk(1, 3), Nk(2, 2), Nk(2, 3), Nk(1, 4), dot(ep, rh), dot(B, de, de)]}
    mo = [dot(B, AL)] + [mp.fsum(B[i] * (1 - X[i]) * AL[i] * X[i] ** k for i in range(n)) for k in range(4)]
    return R, K, E, P, mo, dfn


def charts(kap):
    say(f"== {'8.2' if kap == 3 else '8.3'} chart kappa={kap}: rebuild stored methods, printed residuals, tableau with another c2")
    keys = ("kernel3",) if kap == 3 else ("8_4_7_C2D1", "8_5_7_C2D1", "9_6_7_C2D1")
    for f in sorted(OUT.glob("*.json")):
        if not any(k in f.name for k in keys) or (kap == 2 and "kernel3" in f.name):
            continue
        d, A, b = rd(f)
        s, p, q = d["s"], d["p"], d["q"]
        x, al, alL, a, g, b0, bi, bL, c = visible(A, b, kap)
        n = len(x)
        err = {}
        err["c_s=1, invisible weights 0"] = max([abs(c[-1] - 1)] + [abs(b[k]) for k in range(1, kap)])
        # nodes
        if q == n + 3:
            err["x_n from quadrature"] = abs(poly_int(x[:-1], 1) / poly_int(x[:-1]) - x[-1])
            if n == 4:
                e1, e2, e3, e4 = sum(x), sum(x[i] * x[j] for i in range(4) for j in range(i)), sum(x[i] * x[j] * x[k] for i in range(4) for j in range(i) for k in range(j)), x[0] * x[1] * x[2] * x[3]
                err["10-14e1+21e2-35e3+70e4"] = abs(10 - 14 * e1 + 21 * e2 - 35 * e3 + 70 * e4)
        # weights: interpolatory + null vector
        nd = [M(0)] + list(x) + [M(1)]
        m = len(nd)
        W1 = [mp.fprod(nd[i] - nd[k] for k in range(m) if k != i) for i in range(m)]
        BI = solve([[t**k for t in nd] for k in range(m)], [M(1) / (k + 1) for k in range(m)])
        full = [b0] + list(bi) + [bL]
        nn = max(0, m - q)
        nu = solve([[nd[i] ** k / W1[i] for k in range(nn)] for i in range(nn)], [full[i] - BI[i] for i in range(nn)]) if nn else []
        BB = [BI[i] + mp.fsum(nu[k] * nd[i] ** k for k in range(nn)) / W1[i] for i in range(m)]
        err["weights"] = max(abs(u - v) for u, v in zip(BB, full))
        # alpha from X of the printed degree
        deg = n - 1 - (q - 5 if kap == 3 else q - 4)
        om1 = [mp.fprod(x[i] - x[k] for k in range(n) if k != i) for i in range(n)]
        t = (x[0] ** 2 / 2) * BB[1] * (1 - x[0]) * om1[0]
        Xv = [al[i] * BB[1 + i] * (1 - x[i]) * om1[i] / t for i in range(n)]
        mk = solve([[(x[i] - x[0]) ** k for k in range(1, deg + 1)] for i in range(1, deg + 1)], [Xv[i] - 1 for i in range(1, deg + 1)]) if deg else []
        AL = [t * (1 + mp.fsum(mk[k] * (x[i] - x[0]) ** (k + 1) for k in range(deg))) / (BB[1 + i] * (1 - x[i]) * om1[i]) for i in range(n)]
        err[f"alpha, deg X={deg}"] = max(abs(u - v) for u, v in zip(AL, al))
        # rows and last row
        R = [[a[i][j] if j >= 1 and j < i else M(0) for j in range(n)] for i in range(n)]
        for i in range(1, n):
            R[i][0] = (x[i] ** 2 / 2 - AL[i] - mp.fsum(R[i][j] * x[j] for j in range(1, i))) / x[0]
        last = [(BB[1 + j] * (1 - x[j]) - mp.fsum(BB[1 + i] * R[i][j] for i in range(j + 1, n))) / BB[-1] for j in range(n)]
        aL = -mp.fsum(BB[1 + i] * AL[i] for i in range(n)) / BB[-1]
        err["rows"] = max(abs(R[i][j] - a[i][j]) for i in range(n) for j in range(n))
        err["last row"] = max([abs(u - v) for u, v in zip(last, a[n])] + [abs(aL - alL)])
        r1, k1, e8, pp, mo, dfn = residuals(x, bi, bL, al, alL, a, g, kap)
        err["explicit eps,zeta,eta"] = dfn
        err["residuals q=7"] = max(abs(v) for v in r1.values())
        err["moments"] = max(abs(v) for v in mo[: (q - 4) if kap == 3 else (q - 3)])
        if kap == 2 or q == 8:
            err["K2,K3,K4" + (",S" if kap == 2 else "")] = max(abs(v) for k, v in k1.items() if k != "S" or kap == 2)
        if q == 8:
            err["residuals 8a-8i"] = max(abs(v) for v in e8.values())
        if p >= 5:
            err[f"p={p} conditions"] = max(abs(v) for v in pp[p])
        # tableau with a new c2
        c2 = M("0.37")
        T = [[M(0)] * s for _ in range(s)]
        T[1][0] = c2
        cc = [M(0), c2] + ([g] if kap == 3 else []) + list(x) + [M(1)]
        if kap == 3:
            T[2][1] = g * g / (2 * c2)
            T[2][0] = g - T[2][1]
        for i in range(n + 1):
            row = R[i] if i < n else last
            for j in range(n):
                T[kap + i][kap + j] = row[j]
            if kap == 3:
                T[kap + i][2] = (AL[i] if i < n else aL) / g
            else:
                T[kap + i][1] = (AL[i] if i < n else aL) / c2
            T[kap + i][0] = cc[kap + i] - mp.fsum(T[kap + i][1:])
        o = orders(T, [BB[0]] + [M(0)] * (kap - 1) + BB[1:])
        w = max(err.values())
        okk = w < TOL and o == (p, q)
        if not okk:
            BAD.append(f.name)
        say(f"   {'ok ' if okk else 'BAD'} {f.name:66s} n={n} max deviation {mp.nstr(w, 2):8s} ({max(err, key=err.get)}); c2 -> 0.37 gives orders {o}")


# ------------------------------------------------------------------ section 8.4
def theta_chart():
    say("== 8.4 theta-chart for (10,4,8): rebuild the theta-type methods from x1..x6, g, nu, a54, a64, a65")
    n = 0
    for f in sorted(OUT.glob("PEP_10_4_8*.json")):
        d, A, b = rd(f)
        x, al, alL, a, g, b0, bi, bL, c = visible(A, b, 3)
        th = (x[0] ** 2 / 2 * g - x[0] ** 3 / 3) / (x[0] * (x[0] - 1) * (2 * x[0] - 1))
        Q2 = lambda z: z**3 / 3 + th * z * (z - 1) * (2 * z - 1)  # noqa: E731
        d2 = max(abs(al[i] * g + mp.fsum(a[i][j] * x[j] ** 2 for j in range(6)) - Q2(x[i])) for i in range(6))
        if d2 > M(10) ** -40:
            continue
        n += 1
        # nu from row 1..2 of the stored method: Ac^3 + (G3-g^2) alpha = Q3
        base = lambda z: z**4 / 4 + 3 * th / 2 * z * (z - 1) * (2 * z - 1)  # noqa: E731
        sh = lambda z: z * (z - 1) * (5 * z * z - 5 * z + 1)  # noqa: E731
        m3 = [al[i] * g * g + mp.fsum(a[i][j] * x[j] ** 3 for j in range(6)) for i in range(6)]
        z0, z1 = solve([[al[0], -sh(x[0])], [al[1], -sh(x[1])]], [base(x[0]) - m3[0], base(x[1]) - m3[1]])  # z0 = G3-g^2, z1 = nu
        nu = z1
        Q3 = lambda z: base(z) + nu * sh(z)  # noqa: E731
        # printed chart
        A1 = x[0] ** 2 / 2
        G3 = Q3(x[0]) / A1
        A2 = (Q2(x[1]) - x[1] ** 2 * x[0] / 2) / (g - x[0])
        a21 = (x[1] ** 2 / 2 - A2) / x[0]
        r2 = A2 * G3 + a21 * x[0] ** 3 - Q3(x[1])
        A3, a31, a32 = solve([[1, x[0], x[1]], [g, x[0] ** 2, x[1] ** 2], [G3, x[0] ** 3, x[1] ** 3]], [x[2] ** 2 / 2, Q2(x[2]), Q3(x[2])])
        nd = [M(0)] + list(x) + [M(1)]
        B = solve([[t**k for t in nd] for k in range(8)], [M(1) / (k + 1) for k in range(8)])
        om1 = [mp.fprod(x[i] - x[k] for k in range(6) if k != i) for i in range(6)]
        t = A1 * B[1] * (1 - x[0]) * om1[0]
        Xv = [v * B[1 + i] * (1 - x[i]) * om1[i] / t - 1 for i, v in enumerate((A1, A2, A3))]
        m1, m2 = solve([[x[1] - x[0], (x[1] - x[0]) ** 2], [x[2] - x[0], (x[2] - x[0]) ** 2]], Xv[1:])
        AL = [t * (1 + m1 * (x[i] - x[0]) + m2 * (x[i] - x[0]) ** 2) / (B[1 + i] * (1 - x[i]) * om1[i]) for i in range(6)]
        R = [[M(0)] * 6 for _ in range(6)]
        R[1][0], R[2][0], R[2][1] = a21, a31, a32
        for i in range(3, 6):
            for j in range(3, i):
                R[i][j] = a[i][j]
            rh = [x[i] ** 2 / 2 - AL[i], Q2(x[i]) - AL[i] * g, Q3(x[i]) - AL[i] * G3]
            rh = [rh[k] - mp.fsum(R[i][j] * x[j] ** (k + 1) for j in range(3, i)) for k in range(3)]
            R[i][0], R[i][1], R[i][2] = solve([[x[j] ** (k + 1) for j in range(3)] for k in range(3)], rh)
        e = max([abs(r2)] + [abs(u - v) for u, v in zip(AL, al)] + [abs(R[i][j] - a[i][j]) for i in range(6) for j in range(6)] + [abs(u - v) for u, v in zip(B, [b0] + list(bi) + [bL])])
        check(f"{f.name}: theta={mp.nstr(th, 5)}, nu={mp.nstr(nu, 5)}", e, M(10) ** -44)
    check(f"number of theta-type methods found: {n}", M(0) if n else M(1))


# ------------------------------------------------------------------ sections 5.4, 5.5
def gauge_and_positivity():
    say("== 5.4 gauge formulas as printed, 5.5 positivity")
    bad = n = npos = 0
    pos = M(0)
    for f in sorted(OUT.glob("*.json")):
        d, A, b = rd(f)
        s = d["s"]
        c = [mp.fsum(r) for r in A]
        if "deformed" in f.name or "plainLM" in f.name:
            continue
        c2row = max(abs(mp.fsum(A[i][j] * c[j] for j in range(s)) - c[i] ** 2 / 2) for i in range(2, s))
        S = abs(mp.fsum(b[i] * A[i][1] ** 2 for i in range(2, s)))
        if c2row < TOL:  # Theorem 7 assumes C(2) on ALL rows >= 3
            pos, npos = max(pos, S), npos + 1
        else:
            say(f"   (5.5 not applicable to {f.name}: C(2) fails on a row >= 3 by {mp.nstr(c2row, 2)}, other gauge; sum b_i a_i2^2 = {mp.nstr(S, 2)})")
        if max(abs(b[1]), abs(b[2])) > TOL:
            continue
        al = [A[i][1] * c[1] + A[i][2] * c[2] for i in range(3, s)]
        k = max(range(len(al)), key=lambda i: abs(al[i]))
        g = (A[3 + k][1] * c[1] ** 2 + A[3 + k][2] * c[2] ** 2) / al[k]
        c2, c3 = M("0.61"), M("-0.29")
        r3, r2 = (g - c2) / (c3 * (c3 - c2)), (c3 - g) / (c2 * (c3 - c2))
        T = [list(r) for r in A]
        T[1][0], T[2][1] = c2, g / (2 * r3 * c2)
        T[2][0] = c3 - T[2][1]
        for i in range(3, s):
            T[i][1], T[i][2] = r2 * al[i - 3], r3 * al[i - 3]
            T[i][0] = c[i] - mp.fsum(T[i][1:])
        n += 1
        bad += orders(T, b) != (d["p"], d["q"])
    check(f"5.4: {n} methods regauged to (c2,c3)=(0.61,-0.29), changed orders", M(bad))
    check(f"5.5: max |sum b_i a_i2^2| over the {npos} stored methods with D(1) and C(2) on all rows >= 3", pos)


# ------------------------------------------------------------------ sections 6.1, 7.1, 7.2 (exact)
def symbolic():
    say("== 6.1, 7.1, 7.2 exact identities")
    c, z, th, nu, l1, h, w, x = sp.symbols("c z theta nu lambda1 h w x")
    L = [sp.Integer(1), 2 * z - 1, 6 * z**2 - 6 * z + 1, 20 * z**3 - 30 * z**2 + 12 * z - 1]
    lam = [1, l1, 1 + 6 * th, 1 + 20 * nu]

    def kern(k, l1v):
        f, out = z**k, 0
        for m in range(k + 1):
            co = sp.integrate(f * L[m], (z, 0, 1)) * (2 * m + 1)
            out += co * lam[m].subs(l1, l1v) * L[m] if m else co * L[m]
        return sp.expand(sp.integrate(sp.expand(out), (z, 0, c)))

    c2 = sp.Symbol("c2")
    zero = lambda e: M(0) if sp.simplify(sp.expand(e)) == 0 else M(1)  # noqa: E731
    check("Ac with lambda1 = 1/(1-c2) is c(c-c2)/(2(1-c2))", zero(kern(1, 1 / (1 - c2)) - c * (c - c2) / (2 * (1 - c2))))
    lam[1] = sp.Integer(1)
    Q2, Q3 = c**3 / 3 + th * c * (c - 1) * (2 * c - 1), c**4 / 4 + 3 * th / 2 * c * (c - 1) * (2 * c - 1) + nu * c * (c - 1) * (5 * c**2 - 5 * c + 1)
    lam_ = [1, sp.Integer(1), 1 + 6 * th, 1 + 20 * nu]
    K = lambda k: sp.expand(sp.integrate(sp.expand(sum(sp.integrate(z**k * L[m], (z, 0, 1)) * (2 * m + 1) * lam_[m] * L[m] for m in range(k + 1))), (z, 0, c)))  # noqa: E731
    check("Ac^2 = Q2 with lambda2 = 1+6 theta", zero(K(2) - Q2))
    check("Ac^3 = Q3 with lambda3 = 1+20 nu", zero(K(3) - Q3))
    check("u([t,[t,t]]) - 1/15 = -theta/60", zero(sp.integrate(c * Q2, (c, 0, 1)) - sp.Rational(1, 15) + th / 60))
    P2 = x * (x - h) * (x - 2 * h) / (3 * (1 - h) * (1 - 2 * h))
    check("7.1: b.P2(c) = 1/12 with moments 1/k (quadrature normalisation of P2: P2(1) = 1/3)", zero(P2.subs(x, 1) - sp.Rational(1, 3)))
    num = sp.numer(sp.together(sp.diff(P2, x).subs(x, 1 - h / 2) - 1))
    check("7.1: P2'(1-h/2) = 1 is equivalent to h^2 = 0 (h != 1, 1/2)", M(0) if sp.factor_list(num)[1] == [(h, 2)] else M(1))
    # 7.2: order-7 rule on 0,x,y,z,1
    cub = z**3 - (sp.Rational(8, 7) + 5 * w) * z**2 + (sp.Rational(2, 7) + 5 * w) * z - w
    check("7.2: z(z-1)*cubic is orthogonal to 1 and z", max(zero(sp.integrate(sp.expand(z * (z - 1) * cub * z**k), (z, 0, 1))) for k in (0, 1)))
    check("7.2: w = (x^3-8/7x^2+2/7x)/(5x^2-5x+1) makes x a root", zero(sp.together(cub.subs(z, x).subs(w, (x**3 - sp.Rational(8, 7) * x**2 + sp.Rational(2, 7) * x) / (5 * x**2 - 5 * x + 1)))))
    f6a = 2205 * x**6 - 2520 * x**5 - 364 * x**4 + 1050 * x**3 - 114 * x**2 - 96 * x + 17
    f6b = (7 * x**2 - 6 * x + 1) * (1260 * x**4 - 2280 * x**3 + 1357 * x**2 - 298 * x + 23)
    check("7.2: gcd of the two printed norms is constant", M(0) if sp.degree(sp.gcd(f6a, sp.expand(f6b)), x) == 0 else M(1))
    e = sp.symbols("e1:5")
    qu = z**4 - e[0] * z**3 + e[1] * z**2 - e[2] * z + e[3]
    check("8.2: node relation 10-14e1+21e2-35e3+70e4 = 0 is int z(z-1) prod(z-x_i) = 0", zero(sp.integrate(sp.expand(z * (z - 1) * qu), (z, 0, 1)) * (-420) - (10 - 14 * e[0] + 21 * e[1] - 35 * e[2] + 70 * e[3])))


if __name__ == "__main__":
    deformed()
    closed_forms()
    rational_526()
    charts(3)
    charts(2)
    theta_chart()
    gauge_and_positivity()
    symbolic()
    say(f"FAILED: {BAD}" if BAD else "all printed formulas verified")

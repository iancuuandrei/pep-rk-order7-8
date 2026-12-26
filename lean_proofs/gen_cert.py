"""From a high-precision tableau to a Lean proof that an exact real method exists.

    python gen_cert.py HIT.json [--name NAME] [--mode auto|c3d1|col2|c2d1] [--p P] [--q Q] [--bits 128] [--check]

Input : any JSON file with the keys "s", "p", "q", "A" (rows of decimal strings or numbers) and "b".
Output: PepRK/Certs/NAME.lean, which contains
          * a certificate `cert : KrawczykCert s p q` (integers only), and
          * the theorem `NAME.exists_method`: there is an explicit s-stage method with real coefficients, of classical
            order exactly p and energy-preserving order exactly q, within the given radius of the tableau.
        With --check the file is compiled by Lean (the proof uses kernel reduction, never `native_decide`).
        The default NAME is PEP_s_p_q; an existing certificate of another method is not overwritten without --force.

Nothing in this script is trusted. It only looks for the numbers that make the test `KrawczykCert.check` succeed; the
Lean kernel runs that test, and `KrawczykCert.sound` (PepRK/Krawczyk.lean) turns it into the existence theorem.

What the script does
  1. find the simplifying assumptions satisfied by the tableau ("mode") and take the matching basis of the order
     conditions, which is verified in PepRK/Collapse*.lean;
  2. make the system square: a set of well-conditioned unknowns is chosen by QR with column pivoting, the remaining
     coefficients are fixed at multiples of 2^(-bits);
  3. Newton's method in high precision, rounding to multiples of 2^(-bits);
  4. exact integer evaluation of the system, its gradient and rigorous slope bounds on a box (the same arithmetic as
     in PepRK/Arith.lean), an approximate inverse Y of the Jacobian, and the Krawczyk inequalities;
  5. write the Lean file.

The script stops with an explanation, and writes nothing, if the tableau does not satisfy C(2), b_1 = 0 and D(1), if
there is no basis for (p, q), or if the equations are dependent at the tableau (then no Krawczyk test can succeed).
"""
from __future__ import annotations

import argparse
import json
import re
import subprocess
import sys
import time
from fractions import Fraction
from functools import lru_cache
from math import lcm
from pathlib import Path

import mpmath as mp
import numpy as np

HERE = Path(__file__).resolve().parent
TABLES = HERE.parent / "referee" / "tables_order8.json"     # read-only
OUTDIR = HERE / "PepRK" / "Certs"

T = json.loads(TABLES.read_text(encoding="utf-8"))
TREES = T["trees"]
ORDER = [t["order"] for t in TREES]
GAMMA = [t["gamma"] for t in TREES]
SIGMA = [t["sigma"] for t in TREES]
CHILDREN = [t["children"] for t in TREES]
TERMS = [[(Fraction(m["num"], m["den"]), [tuple(f) for f in m["factors"]]) for m in ms] for ms in T["mod_eq_terms"]]
ANN = {int(r): [[tuple(x) for x in row["w_sparse"]] for row in d.get("annihilator_sparse", [])]
       for r, d in T["ep_by_order"].items()}

# mode -> (c2, d1, col2, c3)
FLAGS = {"c2d1": (1, 1, 0, 0), "col2": (1, 1, 1, 0), "c3d1": (1, 1, 1, 1)}


def library_reductions() -> dict:
    """The theorems `checkReduction ... = true` of the library: name -> module."""
    return {name: mod for mod in ("Collapse", "Collapse8", "Collapse8C2", "Collapse8C3")
            for name in re.findall(r"^theorem (\w+) : checkReduction",
                                   (HERE / "PepRK" / f"{mod}.lean").read_text(encoding="utf-8"), re.M)}

# ---------------------------------------------------------------------------------------------------------------------
# The bases of PepRK/Collapse.lean, copied from there
# ---------------------------------------------------------------------------------------------------------------------


def _b(cl, **pep):
    return [("cl", i) for i in cl] + [("pep", int(r[1:]), k) for r, ks in pep.items() for k in ks]


_c2_6, _c2_7 = [0, 1, 3, 4, 6], [0, 1, 2, 4, 6, 7, 8, 12, 15]
_c2_8 = [0, 1, 3, 4, 6, 8, 9, 10, 11, 12, 13, 18, 19, 20, 23, 24, 26, 27, 32, 40]
_co_6, _co_7 = [0, 1, 3, 4], [0, 1, 2, 4, 7, 15]
_co_8 = [0, 1, 3, 4, 6, 8, 9, 10, 12, 19, 23, 24, 26, 32]
_c3_6, _c3_7, _c3_8 = [0, 1, 3], [0, 1, 2, 4, 7], [0, 1, 3, 4, 6, 8, 10, 12, 19, 23, 24]
BASIS = {
    ("c2d1", 4, 6): _b([0, 4], r5=[0, 1], r6=_c2_6),
    ("c2d1", 5, 6): _b([0, 4, 8, 9, 10], r6=_c2_6),
    ("c2d1", 4, 7): _b([0, 4], r5=[0, 1], r6=_c2_6, r7=_c2_7),
    ("c2d1", 5, 7): _b([0, 4, 8, 9, 10], r6=_c2_6, r7=_c2_7),
    ("c2d1", 6, 7): _b([0, 4, 8, 9, 10, 17, 18, 19, 20, 23, 25], r7=_c2_7),
    ("c2d1", 4, 8): _b([0, 4], r5=[0, 1], r6=_c2_6, r7=_c2_7, r8=_c2_8),
    ("c2d1", 5, 8): _b([0, 4, 8, 9, 10], r6=_c2_6, r7=_c2_7, r8=_c2_8),
    ("c2d1", 6, 8): _b([0, 4, 8, 9, 10, 17, 18, 19, 20, 23, 25], r7=_c2_7, r8=_c2_8),
    ("col2", 4, 7): _b([0, 4], r5=[1], r6=_co_6, r7=_co_7),
    ("col2", 5, 7): _b([0, 4, 8, 10], r6=_co_6, r7=_co_7),
    ("col2", 6, 7): _b([0, 4, 8, 10, 17, 18, 19, 20, 25], r7=_co_7),
    ("col2", 4, 8): _b([0, 4], r5=[1], r6=_co_6, r7=_co_7, r8=_co_8),
    ("col2", 5, 8): _b([0, 4, 8, 10], r6=_co_6, r7=_co_7, r8=_co_8),
    ("col2", 6, 8): _b([0, 4, 8, 10, 17, 18, 19, 20, 25], r7=_co_7, r8=_co_8),
    ("c3d1", 4, 7): _b([0], r5=[1], r6=_c3_6, r7=_c3_7),
    ("c3d1", 5, 7): _b([0, 8], r6=_c3_6, r7=_c3_7),
    ("c3d1", 6, 7): _b([0, 8, 17, 18, 20], r7=_c3_7),
    ("c3d1", 4, 8): _b([0], r5=[1], r6=_c3_6, r7=_c3_7, r8=_c3_8),
    ("c3d1", 5, 8): _b([0, 8], r6=_c3_6, r7=_c3_7, r8=_c3_8),
    ("c3d1", 6, 8): _b([0, 8, 17, 18, 20], r7=_c3_7, r8=_c3_8),
}

# ---------------------------------------------------------------------------------------------------------------------
# Affine functions of the elementary weights: dict {0: constant, i + 1: coefficient of u(tree i)}
# ---------------------------------------------------------------------------------------------------------------------


def aff_v(p: int, n: int) -> list[dict]:
    """The coefficients v(tree i), i < n, of the modified vector field of a method of classical order p."""
    V: list[dict] = []
    for i in range(n):
        if i == 0:
            V.append({0: Fraction(1)})
        elif ORDER[i] <= p:
            V.append({})
        else:
            a = {i + 1: Fraction(1)}
            for c, factors in TERMS[i]:
                m = {0: Fraction(1)}
                for j, k in factors:
                    if j == 0 or not m:
                        continue
                    if not V[j]:
                        m = {}
                    elif k == 1 and set(m) == {0}:
                        m = {x: m[0] * y for x, y in V[j].items()}
                    else:
                        raise ValueError(f"v(tree {i}) is not affine for p = {p}")
                for x, y in m.items():
                    a[x] = a.get(x, 0) - c * y
            V.append({x: y for x, y in a.items() if y})
    return V


def aff_eqn(e, V) -> dict:
    if e[0] == "cl":
        return {0: Fraction(-1, GAMMA[e[1]]), e[1] + 1: Fraction(1)}
    a: dict = {}
    for i, c in ANN[e[1]][e[2]]:
        for x, y in V[i].items():
            a[x] = a.get(x, 0) + Fraction(c, SIGMA[i]) * y
    return {x: y for x, y in a.items() if y}


def num_trees(q: int) -> int:
    return sum(1 for o in ORDER if o <= q)


# ---------------------------------------------------------------------------------------------------------------------
# Forward-mode evaluation of the system, generic in the arithmetic
# ---------------------------------------------------------------------------------------------------------------------


class MpDual:
    """mpmath value with gradient."""
    __slots__ = ("v", "g")

    def __init__(self, v, g):
        self.v, self.g = v, g

    def __add__(self, o):
        return MpDual(self.v + o.v, [a + b for a, b in zip(self.g, o.g)])

    def __mul__(self, o):
        return MpDual(self.v * o.v, [self.v * b + o.v * a for a, b in zip(self.g, o.g)])

    def scale(self, c):
        return MpDual(self.v * c, [a * c for a in self.g])


class IntDual:
    """The arithmetic of `Ops.dual` in PepRK/Arith.lean, with an unpacked gradient."""
    __slots__ = ("v", "g", "L", "r")
    DELTA = 0

    def __init__(self, v, g, L, r):
        self.v, self.g, self.L, self.r = v, g, L, r

    def __add__(self, o):
        return IntDual(self.v + o.v, [a + b for a, b in zip(self.g, o.g)], self.L + o.L, self.r + o.r)

    def __mul__(self, o):
        a, b = self.v, o.v
        e = 2 * self.L * o.L * IntDual.DELTA
        if a == 0 and b == 0:
            g = [0] * len(self.g)
        else:
            g = [a * y + b * x for x, y in zip(self.g, o.g)]
        return IntDual(a * b, g, abs(a) * o.L + abs(b) * self.L + e, abs(a) * o.r + abs(b) * self.r + e)

    def scale(self, c):
        return IntDual(self.v * c, [a * c for a in self.g], self.L * abs(c), self.r * abs(c))


def system(flags, s, d, affs, A, b, one, omega):
    """The homogeneous system; returns a list of (label, value). `one` is the constant 1, `omega` the scaling factor."""
    c2, d1, _, c3 = flags
    zero = one.scale(0)

    def dot(x, y):
        r = zero
        for a, z in zip(x, y):
            r = r + a * z
        return r

    def mulvec(x):
        return [dot(row, x) for row in A]

    c = mulvec([one] * s)
    phi: dict = {}
    aphi: dict = {}

    def stage(i):
        if i not in phi:
            v = [one] * s
            for ch in CHILDREN[i]:
                if ch not in aphi:
                    aphi[ch] = mulvec(stage(ch))
                v = [x * y for x, y in zip(v, aphi[ch])] if v[0] is not one or v is not None else aphi[ch]
            phi[i] = v
        return phi[i]

    @lru_cache(None)
    def u(i):
        return dot(b, stage(i))

    out = []
    if c2:
        for i in range(s):
            if i != 1:
                out.append((f"C2[{i}]", (dot(A[i], c).scale(2) + (c[i] * c[i]).scale(-1)).scale(omega ** (d - 2))))
    if c3:
        cc = [x * x for x in c]
        for i in range(s):
            if i != 1:
                out.append((f"C3[{i}]", (dot(A[i], cc).scale(3) + (c[i] * cc[i]).scale(-1)).scale(omega ** (d - 3))))
    if d1:
        for j in range(s):
            col = [row[j] if j < len(row) else zero for row in A]
            out.append((f"D1[{j}]", (dot(b, col) + b[j] * (c[j] + one.scale(-omega))).scale(omega ** (d - 2))))
    for name, a in affs:
        out.append((name, res_aff(a, d, u, one, omega)))
    return out, u


def res_aff(a, d, u, one, omega):
    M = lcm(*[x.denominator for x in a.values()])
    r = one.scale(0)
    for k, x in sorted(a.items()):
        cf = int(x * M)
        r = r + (one.scale(cf * omega ** d) if k == 0 else u(k - 1).scale(cf * omega ** (d - ORDER[k - 1])))
    return r


# ---------------------------------------------------------------------------------------------------------------------


def load(path: Path):
    d = json.loads(path.read_text(encoding="utf-8"))
    for key in ("method", "tableau", "candidate"):
        if "A" not in d and isinstance(d.get(key), dict):
            d = {**d, **d[key]}
    s = int(d.get("s", len(d["b"])))
    A = [[mp.mpf(str(d["A"][i][j])) for j in range(i)] for i in range(s)]
    for i in range(s):
        for j in range(i, len(d["A"][i])):
            if mp.mpf(str(d["A"][i][j])) != 0:
                sys.exit("the tableau is not explicit")
    return s, d.get("p"), d.get("q"), A, [mp.mpf(str(x)) for x in d["b"]]


def detect_mode(s, A, b, tol) -> str:
    c = [mp.fsum(r) for r in A]
    c2 = max([abs(b[1])] + [abs(mp.fdot(A[i], c[:i]) - c[i] ** 2 / 2) for i in range(s) if i != 1])
    d1 = max(abs(mp.fsum(b[i] * A[i][j] for i in range(j + 1, s)) - b[j] * (1 - c[j])) for j in range(s))
    col = max([abs(b[2])] + [abs(A[i][1]) for i in range(3, s)])
    c3 = max(abs(mp.fdot(A[i], [x ** 2 for x in c[:i]]) - c[i] ** 3 / 3) for i in range(s) if i != 1)
    print(f"  residuals: C(2) {mp.nstr(c2, 3)}, D(1) {mp.nstr(d1, 3)}, column {mp.nstr(col, 3)}, C(3) {mp.nstr(c3, 3)}")
    if max(c2, d1) > tol:
        sys.exit("  the tableau does not satisfy C(2) with b_1 = 0 and D(1): there is no verified basis for this class")
    if col > tol:
        return "c2d1"
    return "c3d1" if c3 < tol else "col2"


def unknowns(s, mode):
    """Positions of the entries that are not fixed zeros."""
    c2, _, col2, _ = FLAGS[mode]
    pos = [(i, j) for i in range(s) for j in range(i) if not (col2 and j == 1 and i >= 3)]
    pos += [("b", i) for i in range(s) if not (c2 and i == 1) and not (col2 and i == 2)]
    return pos


def assemble(s, pos_index, entry):
    """Rows of A and b; `entry(pos)` gives the value of every position."""
    A = [[entry((i, j)) for j in range(i)] for i in range(s)]
    return A, [entry(("b", i)) for i in range(s)]


def evaluate_mp(mode, s, d, affs, x, pos, active):
    """Values and Jacobian with respect to the positions in `active`."""
    n = len(active)
    idx = {p: k for k, p in enumerate(active)}
    z = [mp.mpf(0)] * n
    one = MpDual(mp.mpf(1), z)
    posset = set(pos)

    def entry(p):
        if p not in posset:
            return MpDual(mp.mpf(0), z)
        g = z
        if p in idx:
            g = list(z)
            g[idx[p]] = mp.mpf(1)
        return MpDual(x[p], g)
    A, b = assemble(s, None, entry)
    return system(FLAGS[mode], s, d, affs, A, b, one, 1)


def choose_columns(J, n):
    """Greedy QR with column pivoting: n well-conditioned columns of the m x N matrix J (floats)."""
    R = J / np.maximum(1e-300, np.linalg.norm(J, axis=1, keepdims=True))
    chosen = []
    R = R.copy()
    for _ in range(n):
        nr = np.linalg.norm(R, axis=0)
        nr[chosen] = -1
        k = int(np.argmax(nr))
        chosen.append(k)
        qv = R[:, k] / nr[k]
        R = R - np.outer(qv, qv @ R)
    return sorted(chosen)


def mp_solve(J, rhs):
    return mp.lu_solve(mp.matrix(J), mp.matrix(rhs))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("hit", type=Path)
    ap.add_argument("--name")
    ap.add_argument("--mode", default="auto", choices=["auto", *FLAGS])
    ap.add_argument("--p", type=int)
    ap.add_argument("--q", type=int)
    ap.add_argument("--bits", type=int, default=128, help="all numbers are multiples of 2^(-bits)")
    ap.add_argument("--tol", type=float, default=1e-15, help="tolerance for recognising simplifying assumptions")
    ap.add_argument("--check", action="store_true", help="compile the result with Lean")
    ap.add_argument("--out", type=Path)
    ap.add_argument("--force", action="store_true", help="overwrite an existing, different certificate")
    args = ap.parse_args()

    P = args.bits
    mp.mp.prec = 4 * P + 200
    s, p, q, A, b = load(args.hit)
    p, q = args.p or p, args.q or q
    name = args.name or f"PEP_{s}_{p}_{q}"
    print(f"{args.hit.name}: s = {s}, p = {p}, q = {q}")
    mode = detect_mode(s, A, b, mp.mpf(args.tol)) if args.mode == "auto" else args.mode
    flags = FLAGS[mode]
    if (mode, p, q) not in BASIS or f"{mode}_{p}_{q}" not in library_reductions():
        sys.exit(f"  no verified basis for mode {mode}, p = {p}, q = {q}; see PepRK/Collapse.lean and BASIS")
    basis = BASIS[mode, p, q]
    d = max(q, 3)
    if d != q:
        sys.exit("q must be at least 3")
    V = aff_v(p, num_trees(q))
    affs = [(f"{e[0]}{list(e[1:])}", aff_eqn(e, V)) for e in basis]
    pos = unknowns(s, mode)
    x = {(i, j): A[i][j] for i in range(s) for j in range(i)}
    x.update({("b", i): b[i] for i in range(s)})
    print(f"  mode {mode}: {len(basis)} basis equations, {len(pos)} coefficients that are not fixed zeros")

    # --- equations that do not vanish identically, and the choice of the unknowns ---------------------------------
    eqs, u = evaluate_mp(mode, s, d, affs, x, pos, pos)
    scale = [mp.sqrt(mp.fsum(g * g for g in e.g)) for _, e in eqs]
    keep = [i for i, sc in enumerate(scale) if sc > mp.mpf(10) ** (-12)]
    print("  identically zero:", [eqs[i][0] for i in range(len(eqs)) if i not in keep])
    print("  largest residual of the input:", mp.nstr(max(abs(eqs[i][1].v) for i in keep), 3))
    J = np.array([[float(g / scale[i]) for g in eqs[i][1].g] for i in keep])
    sv = np.linalg.svd(J, compute_uv=False)
    m = len(keep)
    print(f"  {m} equations, singular values of the normalised Jacobian: {sv[0]:.2e} ... {sv[-1]:.2e}")
    if m > len(pos) or sv[-1] < 1e-9 * sv[0]:
        U = np.linalg.svd(J)[0]
        rank = int((sv > 1e-9 * sv[0]).sum())
        for k in range(rank, m):
            dep = [(eqs[keep[i]][0], round(float(U[i, k]), 3)) for i in range(m) if abs(U[i, k]) > 1e-6]
            print("    dependency:", dep)
        sys.exit(f"  the Jacobian has rank {rank} < {m}: the equations are dependent at this method; no certificate")
    cols = choose_columns(J, m)
    active = [pos[k] for k in cols]
    fixed = [pos[k] for k in range(len(pos)) if k not in cols]
    Js = J[:, cols]
    print(f"  unknowns: {len(active)}; fixed parameters: {[lab(t) for t in fixed]}; condition number "
          f"{np.linalg.cond(Js):.2e}")

    # --- Newton's method ------------------------------------------------------------------------------------------
    two = mp.mpf(2)
    for t in fixed:
        x[t] = mp.nint(x[t] * two ** P) / two ** P
    x0 = {t: x[t] for t in pos}
    for it in range(8):
        eqs, _ = evaluate_mp(mode, s, d, affs, x, pos, active)
        F = [eqs[i][1].v for i in keep]
        JJ = [eqs[i][1].g for i in keep]
        dx = mp_solve(JJ, F)
        for k, t in enumerate(active):
            x[t] -= dx[k]
        step = max(abs(v) for v in dx)
        print(f"  Newton step {it}: |F| = {mp.nstr(max(abs(v) for v in F), 3)}, |dx| = {mp.nstr(step, 3)}")
        if step < two ** (-2 * P):
            break
    moved = max(abs(x[t] - x0[t]) for t in pos)
    print("  distance from the input:", mp.nstr(moved, 3))

    # --- exact integer arithmetic -----------------------------------------------------------------------------------
    n = m
    zc = [int(mp.nint(x[t] * two ** P)) for t in active]
    entries = {t: ("v", k) for k, t in enumerate(active)}
    entries.update({t: ("f", int(mp.nint(x[t] * two ** P))) for t in fixed})
    g0 = [0] * n

    def int_dual(t):
        e = entries.get(t, ("f", 0))
        if e[0] == "f":
            return IntDual(e[1], g0, 0, 0)
        g = list(g0)
        g[e[1]] = 1
        return IntDual(zc[e[1]], g, 1, 0)

    def run(delta):
        IntDual.DELTA = delta
        AI, bI = assemble(s, None, int_dual)
        one = IntDual(1, g0, 0, 0)
        eq, uu = system(flags, s, d, affs, AI, bI, one, 2 ** P)
        E = [e for _, e in eq if not (e.v == 0 and e.L == 0)]
        assert len(E) == n, (len(E), n)
        return E, uu, one

    E, _, _ = run(0)
    # approximate inverse: x-units per unit of the equations
    Jm = mp.matrix([[mp.mpf(e.g[k]) for k in range(n)] for e in E])
    Ji = Jm ** -1
    big = max(abs(e.g[k]) for e in E for k in range(n))
    for extra in (14, 20, 28, 40):
        D = 2 ** (big.bit_length() + extra)
        Y = [[int(mp.nint(Ji[i, j] * D)) for j in range(n)] for i in range(n)]
        ok = False
        for ld in range(4, P):
            delta = 2 ** ld
            E, uu, one = run(delta)
            worst, kmax, wmax = None, 0, 0
            for i in range(n):
                y = Y[i]
                v = abs(sum(a * e.v for a, e in zip(y, E)))
                if v > D * delta:
                    break
                L = sum(abs(a) * e.L for a, e in zip(y, E))
                r = sum(abs(a) * e.r for a, e in zip(y, E))
                kap = r + sum(abs((D if k == i else 0) - sum(a * e.g[k] for a, e in zip(y, E))) for k in range(n))
                kmax, wmax = max(kmax, kap), max(wmax, D + L)
                if not (kap < D and v + kap * delta <= D * delta):
                    break
            else:
                ok = True
                break
        if ok:
            break
    if not ok:
        sys.exit("  the Krawczyk test fails for all radii; increase --bits or choose another method")
    w = wmax.bit_length() + 1
    print(f"  Krawczyk test: radius 2^{ld - P} = {float(mp.mpf(2) ** (ld - P)):.2e}, contraction factor "
          f"{float(mp.mpf(kmax) / D):.2e}, w = {w}")

    # --- conditions of the next order that fail ---------------------------------------------------------------------
    fail_cl, fail_pep = None, None
    best = 0
    for i in range(len(TREES)):
        if ORDER[i] == p + 1:
            r = res_aff({0: Fraction(-1, GAMMA[i]), i + 1: Fraction(1)}, p + 1, uu, one, 2 ** P)
            if abs(r.v) > r.L * delta and abs(r.v) * GAMMA[i] > best:
                best, fail_cl = abs(r.v) * GAMMA[i], i
    if fail_cl is None:
        print("  note: all classical conditions of order p + 1 seem to hold")
    if q + 1 <= 8:
        W = aff_v(p, num_trees(q + 1))
        best = 0
        for k in range(len(ANN[q + 1])):
            a = aff_eqn(("pep", q + 1, k), W)
            r = res_aff(a, q + 1, uu, one, 2 ** P)
            if abs(r.v) > r.L * delta and abs(r.v) > best:
                best, fail_pep = abs(r.v), k
        if fail_pep is None:
            print("  note: all energy-preserving conditions of order q + 1 seem to hold")
    print(f"  failing conditions of the next order: classical, tree {fail_cl}; energy-preserving, row {fail_pep}")

    out = args.out or OUTDIR / f"{name}.lean"
    text = emit(name, args.hit, s, p, q, mode, basis, P, entries, zc, delta, w, D, Y, fail_cl, fail_pep, ld)
    if out.exists() and not args.force and out.read_text(encoding="utf-8") != text:
        sys.exit(f"  {out} exists and is a different certificate; choose another --name, or pass --force")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(text, encoding="utf-8", newline="\n")
    print("  wrote", out)
    if args.check:
        t0 = time.time()
        r = subprocess.run(["lake", "env", "lean", str(out.relative_to(HERE))], cwd=HERE)
        print(f"  Lean: {'accepted' if r.returncode == 0 else 'FAILED'} after {time.time() - t0:.0f} s")
        sys.exit(r.returncode)


def lab(t):
    return f"b{t[1]}" if t[0] == "b" else f"a{t[0]},{t[1]}"


def wrap(items, indent, width=116):
    """Comma separated items, broken into lines."""
    lines, cur = [], " " * indent
    for k, it in enumerate(items):
        piece = it + (", " if k + 1 < len(items) else "")
        if len(cur) + len(piece.rstrip()) > width and cur.strip():
            lines.append(cur.rstrip())
            cur = " " * indent
        cur += piece
    lines.append(cur.rstrip())
    return "\n".join(lines)


def emit(name, hit, s, p, q, mode, basis, P, entries, zc, delta, w, D, Y, fail_cl, fail_pep, ld) -> str:
    def ent(t):
        k, x = entries.get(t, ("f", 0))
        return f"{k} {x}" if x >= 0 else f"{k} ({x})"
    rows = ["[" + ", ".join(ent((i, j)) for j in range(i)) + "]" for i in range(s)]
    A = ",\n    ".join(rows)
    b = ", ".join(ent(("b", i)) for i in range(s))
    Ys = ",\n".join("    [" + wrap([str(v) for v in r], 5).lstrip() + "]" for r in Y)
    opt = lambda v: "none" if v is None else f"some {v}"
    bas = f"Basis.{mode} {p} {q}"
    red = f"Collapse.{mode}_{p}_{q}"
    module = library_reductions()[f"{mode}_{p}_{q}"]
    try:
        src = hit.resolve().relative_to(HERE.parent).as_posix()
    except ValueError:
        src = hit.name
    concl = [f"HasOrder A b {p}"]
    if fail_cl is not None:
        concl.append(f"¬ HasOrder A b {p + 1}")
    concl.append(f"HasEnergyOrder A b {q}")
    if fail_pep is not None:
        concl.append(f"¬ HasEnergyOrder A b {q + 1}")
    proof = "⟨A, b, hA, hb, he, hp" + (", hp' rfl" if fail_cl is not None else "") + ", hq" + \
            (", hq' rfl" if fail_pep is not None else "") + "⟩"
    imports = "import PepRK.Krawczyk" + (f"\nimport PepRK.{module}" if module != "Collapse" else "")
    return f"""{imports}

/-!
# An exact method near `{src}`

Generated by `gen_cert.py`.  The numbers below are not trusted: the Lean kernel runs the Krawczyk test on them.
-/

namespace PepRK.Certs.{name}

private abbrev f : Int → Entry := .fix
private abbrev v : Nat → Entry := .var

/-- Certificate for an explicit method with {s} stages, classical order {p} and energy-preserving order {q}: {len(zc)} unknowns,
all numbers are multiples of `2^(-{P})`, the radius of the box is `2^({ld - P})`. -/
noncomputable def cert : KrawczykCert {s} {p} {q} where
  flags := Mode.{mode}
  basis := {bas}
  P := {P}
  A := [
    {A}]
  b := [{b}]
  z := [
{wrap([str(v) for v in zc], 4)}]
  Δ := {delta}
  w := {w}
  D := {D}
  Y := [
{Ys}]
  failCl := {opt(fail_cl)}
  failPep := {opt(fail_pep)}

set_option maxRecDepth 100000 in
/-- The Krawczyk test succeeds; evaluated by the Lean kernel. -/
theorem cert_check : cert.check = true := by decide +kernel

/-- There is an explicit Runge-Kutta method with {s} stages and real coefficients, of classical order {p} and
energy-preserving order {q}, whose coefficients differ from those of the centre by at most `2^({ld - P})`. -/
theorem exists_method : ∃ (A : Fin {s} → Fin {s} → ℝ) (b : Fin {s} → ℝ),
    (∀ i j, |A i j - cert.centreA i j| ≤ cert.radius) ∧ (∀ i, |b i - cert.centreB i| ≤ cert.radius) ∧ Explicit A ∧
    {' ∧ '.join(concl)} := by
  obtain ⟨A, b, hA, hb, he, -, hp, hq, hp', hq'⟩ := cert.sound {red} cert_check
  exact {proof}

end PepRK.Certs.{name}
"""


if __name__ == "__main__":
    main()

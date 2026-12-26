"""From a tableau with dependent order conditions to a Lean proof that an exact real method exists.

    python gen_relcert.py HIT.json [--kind auto|deformed|order4|kernel3] [--gauge] [--name NAME] [--bits 128] [--check]

For methods with few stages the order conditions are dependent, and `gen_cert.py` cannot succeed.  The dependencies come
from linear relations between the stage functions (PepRK/Relation.lean).  This script

  1. finds the relations of the tableau: for the classical order 2 the deformed pair C(2), D(1) of PepRK/Deformed.lean,
     and for q = 8 one relation of order 5; for the classical order 3 the relation between the 7 trees of order 2, 3, 4;
     for ten stages, q = 8, and C(2), D(1) with b_1 = b_2 = 0 ("kernel3") the two relations of PepRK/CollapseRel.lean,
     for eleven stages the relation of PepRK/CollapseRel11.lean;
  2. finds free trees T ("pairs") whose equations E(T) = 0 imply all others, and the derivation ("steps");
  3. takes the coefficients of the relations as additional unknowns and the relations as additional equations, and then
     does the same as gen_cert.py: choice of the unknowns, Newton's method, Krawczyk test in exact integer arithmetic;
  4. writes PepRK/Certs/NAME.lean with a certificate `cert : RelCert s p q` and the theorem `NAME.exists_method`.

Nothing in this script is trusted: the Lean kernel runs `RelCert.check` and `checkDerivation`, and `RelCert.sound`
(PepRK/RelCert.lean) turns them into the existence theorem.

--gauge: the methods of the class kernel3 form families with the same elementary weights up to order 8 and the same
stability polynomial; the tableau is replaced by the member of its family with a_i1 = 0 for i >= 3 (Theorem 10 of
solvers/algebra/THEORY_REPORT.md), because the verified reduction uses this condition.
"""
from __future__ import annotations

import argparse
import subprocess
import sys
import time
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

import mpmath as mp
import numpy as np

from gen_cert import (CHILDREN, FLAGS, GAMMA, HERE, ORDER, OUTDIR, IntDual, MpDual, choose_columns, detect_mode, load, mp_solve,
                      res_aff, system, wrap)
from gen_relations import INDEX, canon, free_trees, size, srt, tree, trees_of

TREES = range(len(ORDER))

# ---------------------------------------------------------------------------------------------------------------------
# Evaluation, generic in the arithmetic; the same operations in the same order as in PepRK/RelArith.lean
# ---------------------------------------------------------------------------------------------------------------------


class Evaluator:
    """Values for a tableau given by rows of A and by b; rooted trees are given by their index."""

    def __init__(self, A, b, one):
        self.A, self.b, self.one, self.zero, self.s = A, b, one, one.scale(0), len(b)
        self._st, self._co, self._u, self._pr = {}, {}, {}, {}

    def dot(self, x, y):
        r = self.zero
        for a, z in zip(x, y):
            r = r + a * z
        return r

    def mulvec(self, x):
        return [self.dot(row, x) for row in self.A]

    def vecmul(self, w):
        return [sum((w[i] * self.A[i][j] for i in range(j + 1, self.s)), self.zero) for j in range(self.s)]

    def stage(self, i):
        return self.stage_l(tuple(CHILDREN[i]))

    def stage_l(self, cs):
        if cs not in self._st:
            if not cs:
                r = [self.one] * self.s
            else:
                r = self.mulvec(self.stage(cs[0]))
                if len(cs) > 1:
                    r = [x * y for x, y in zip(r, self.stage_l(cs[1:]))]
            self._st[cs] = r
        return self._st[cs]

    def u(self, i):
        if i not in self._u:
            self._u[i] = self.dot(self.b, self.stage(i))
        return self._u[i]

    def prod(self, cs):
        if cs not in self._pr:
            self._pr[cs] = self.one if not cs else self.u(cs[0]) * self.prod(cs[1:])
        return self._pr[cs]

    def root(self, i):
        return self.prod(tuple(CHILDREN[i]))

    def co(self, i):
        return self.co_l(tuple(CHILDREN[i]))

    def co_l(self, cs):
        if cs not in self._co:
            if not cs:
                r = [self.zero] * self.s
            else:
                c, rest = cs[0], cs[1:]
                g = [self.root(c) * x + y.scale(-1) for x, y in zip(self.b, self.vecmul(self.co(c)))]
                r = [x * y + z * w for x, y, z, w in
                     zip(g, self.stage_l(rest), self.mulvec(self.stage(c)), self.co_l(rest))]
            self._co[cs] = r
        return self._co[cs]

    def epair(self, x, y):
        return self.root(x) * self.root(y) + (self.dot(self.co(x), self.stage(y)) +
                                              self.dot(self.co(y), self.stage(x))).scale(-1)

    def rel_eqs(self, terms, d, omega, exact):
        """Equations of the relation [(tree, coefficient)]: root products, stages, covectors."""
        cf = [(k, l.scale(omega ** (d - ORDER[k]))) for k, l in terms]
        out = [("pi", sum((l * self.root(k) for k, l in cf), self.zero))]
        out += [(f"phi{i}", sum((l * self.stage(k)[i] for k, l in cf), self.zero)) for i in range(self.s)]
        if exact:
            out += [(f"w{i}", sum((l * self.co(k)[i] for k, l in cf), self.zero)) for i in range(self.s)]
        return out


# ---------------------------------------------------------------------------------------------------------------------
# Relations
# ---------------------------------------------------------------------------------------------------------------------


class Value:
    """A number without gradient, with the interface of the dual numbers."""
    __slots__ = ("v",)

    def __init__(self, v):
        self.v = v

    def __add__(self, o):
        return Value(self.v + o.v)

    def __mul__(self, o):
        return Value(self.v * o.v)

    def scale(self, c):
        return Value(self.v * c)


def relation(ev: Evaluator, support, tol) -> list:
    """The coefficients of the relation with the given trees; the last one has the coefficient 1."""
    M = mp.matrix([[ev.stage(t)[i].v for t in support[:-1]] for i in range(1, ev.s)])
    rhs = mp.matrix([-ev.stage(support[-1])[i].v for i in range(1, ev.s)])
    x = list(mp.lu_solve(M, rhs)) if M.rows != M.cols else list(mp.lu_solve(M, rhs))
    res = max(abs(v) for v in (M * mp.matrix(x) - rhs))
    root = abs(mp.fsum(a * ev.root(t).v for a, t in zip(x + [1], support)))
    if max(res, root) > tol:
        sys.exit(f"  no relation with the trees {support}: residual {mp.nstr(max(res, root), 3)}")
    return x + [mp.mpf(1)]


def co_residual(ev, support, x):
    return max(abs(mp.fsum(a * ev.co(t)[i].v for a, t in zip(x, support))) for i in range(ev.s))


# ---------------------------------------------------------------------------------------------------------------------
# The derivation of the dependent equations
# ---------------------------------------------------------------------------------------------------------------------


@lru_cache(None)
def product(i, j):
    """Canonical form of the free tree obtained by merging the roots; None if E vanishes identically."""
    t, _, zero = canon(srt(tree(i) + tree(j)))
    return None if zero else t


def pendant_paths(t):
    """Number of pendant paths of length two, and of leaves, of a tree given with a root."""
    nb = {}

    def go(x, parent):
        me = len(nb)
        nb[me] = [] if parent is None else [parent]
        if parent is not None:
            nb[parent].append(me)
        for c in x:
            go(c, me)
    go(t, None)
    lv = [v for v in nb if len(nb[v]) == 1]
    return sum(1 for v in lv if len(nb[nb[v][0]]) == 2), len(lv)


def plan(p, q, rels, nonzero):
    """Kept free trees and derivation.  `rels`: list of (support, exact); `nonzero(k, t)`: may the coefficient number t
    of the relation k be divided by?"""
    prods = []
    for k, (sup, exact) in enumerate(rels):
        if exact:
            for o in range(1, q + 3 - max(ORDER[t] for t in sup)):
                for sg in (i for i in TREES if ORDER[i] == o):
                    prods.append((("w", k, sg), [((t,), product(x, sg)) for t, x in enumerate(sup)]))
    rest = [k for k, (_, exact) in enumerate(rels) if not exact]
    for a, k in enumerate(rest):
        for m in rest[a:]:
            prods.append((("pp", k, m), [((t, u), product(x, y)) for t, x in enumerate(rels[k][0])
                                         for u, y in enumerate(rels[m][0])]))
    prods = [(n, [(c, T) for c, T in l if T is not None]) for n, l in prods]
    ok = lambda n, c: nonzero(n[1], c[0]) and (n[0] == "w" or nonzero(n[2], c[1]))

    def close(known, todo, steps):
        change = True
        while change:
            change, rest = False, []
            for n, l in todo:
                un = [(c, T) for c, T in l if T not in known]
                if not un:
                    continue
                if len(un) == 1 and ok(n, un[0][0]):
                    known.add(un[0][1])
                    steps.append((n, un[0][0], un[0][1]))
                    change = True
                else:
                    rest.append((n, l))
            todo = rest
        return todo

    trees = [(product(INDEX[x], INDEX[y]), INDEX[x], INDEX[y]) for _, x, y in free_trees(p, q)]
    key = {T: (size(T),) + (lambda a: (a[0], -a[1]))(pendant_paths(T)) for T, _, _ in trees}
    trees.sort(key=lambda z: key[z[0]])
    base = {canon(t)[0] for n in range(1, p + 2) for t in trees_of(n) if not canon(t)[2]}
    known, kept = set(base), []
    todo = close(known, prods, [])
    for T, x, y in trees:
        if T not in known:
            kept.append((T, x, y))
            known.add(T)
            todo = close(known, todo, [])
    # the final derivation, restricted to the steps that are needed
    steps: list = []
    close(base | {T for T, _, _ in kept}, prods, steps)
    by, lists, need = {st[2]: st for st in steps}, dict(prods), set()
    stack = [T for T, _, _ in trees]
    while stack:
        T = stack.pop()
        if T in by and T not in need:
            need.add(T)
            stack += [U for _, U in lists[by[T][0]] if U != T]
    steps = sorted((st for st in steps if st[2] in need), key=lambda st: size(st[2]))
    out = [f".w {n[1]} {n[2]} {c[0]}" if n[0] == "w" else f".pp {n[1]} {n[2]} {c[0]} {c[1]}" for n, c, _ in steps]
    used = {(n[1], c[0]) for n, c, _ in steps} | {(n[2], c[1]) for n, c, _ in steps if n[0] == "pp"}
    return [(x, y) for _, x, y in kept], out, used, len(trees)


# ---------------------------------------------------------------------------------------------------------------------

LEAF1, TALL2, BUSHY2 = INDEX[((),)], INDEX[(((),),)], INDEX[((), ())]
DEFORMED = [LEAF1, BUSHY2, TALL2]


def relations_deformed(ev, p, q, tol):
    x = relation(ev, DEFORMED, tol)
    if co_residual(ev, DEFORMED, x) > tol:
        sys.exit("  the relation is not exact: the tableau does not satisfy the deformed D(1)")
    rels = [(DEFORMED, True, x)]
    if q == 8 and ev.s == 8:
        no_path = [i for i in TREES if 1 < ORDER[i] <= 5 and all_children_bushy(tree(i))]
        sup = sorted(no_path, key=lambda i: (ORDER[i], height(tree(i))))
        rels.append((sup, False, relation(ev, sup, tol)))
    return rels


def height(t):
    return 0 if not t else 1 + max(map(height, t))


def all_children_bushy(t):
    """The tree has no subtree [•], except possibly itself."""
    return all(c != ((),) and all_children_bushy(c) for c in t)


def relations_order4(ev, p, q, tol):
    sup = sorted((i for i in TREES if 2 <= ORDER[i] <= 4), key=lambda i: (ORDER[i], height(tree(i))))
    x = relation(ev, sup, tol)
    return [(sup, co_residual(ev, sup, x) < tol, x)]


# PepRK/CollapseRel.lean
KERNEL_TREES = [1, 3, 2, 7, 5, 4, 16, 9, 8]
KERNEL_PAIRS = [(7, 7), (7, 5), (5, 5), (5, 4), (7, 16), (7, 13), (7, 9), (5, 13), (7, 8), (5, 8), (16, 16), (16, 13),
                (16, 12), (16, 9), (16, 8), (13, 9), (13, 8), (12, 9), (12, 8), (9, 9), (9, 8)]


def relations_kernel3(ev, p, q, tol):
    """Two relations for ten stages; one relation for eleven stages (PepRK/CollapseRel11.lean)."""
    if ev.s == 11:
        return [(KERNEL_TREES + [13, 12], False, relation(ev, KERNEL_TREES + [13, 12], tol))]
    return [(KERNEL_TREES + [t], False, relation(ev, KERNEL_TREES + [t], tol)) for t in (13, 12)]


def to_gauge(A, b):
    """The method with the same elementary weights and a_i1 = 0 for i >= 3.  Requires b_1 = b_2 = 0."""
    s = len(b)
    c = [mp.fsum(r) for r in A]
    a = [mp.mpf(0)] * 3 + [A[i][1] * c[1] + A[i][2] * c[2] for i in range(3, s)]
    k = max(range(3, s), key=lambda i: abs(a[i]))
    c3 = (A[k][1] * c[1] ** 2 + A[k][2] * c[2] ** 2) / a[k]
    B = [list(r) for r in A]
    B[2] = [c3 - c3 ** 2 / (2 * c[1]), c3 ** 2 / (2 * c[1])]
    for i in range(3, s):
        B[i][1], B[i][2] = mp.mpf(0), a[i] / c3
        B[i][0] = c[i] - mp.fsum(B[i][1:])
    return B


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("hit", type=Path)
    ap.add_argument("--name")
    ap.add_argument("--kind", default="auto", choices=["auto", "deformed", "order4", "kernel3"])
    ap.add_argument("--gauge", action="store_true", help="kernel3: change the gauge to a_i1 = 0 for i >= 3")
    ap.add_argument("--bits", type=int, default=128, help="all numbers are multiples of 2^(-bits)")
    ap.add_argument("--tol", type=float, default=1e-28, help="tolerance for recognising relations")
    ap.add_argument("--check", action="store_true", help="compile the result with Lean")
    ap.add_argument("--out", type=Path)
    ap.add_argument("--force", action="store_true", help="overwrite an existing, different certificate")
    args = ap.parse_args()

    P = args.bits
    mp.mp.prec = 4 * P + 200
    s, p, q, A, b = load(args.hit)
    name = args.name or f"PEP_{s}_{p}_{q}"
    kind = args.kind if args.kind != "auto" else ("deformed" if p == 2 else "order4" if p == 3 else "kernel3")
    print(f"{args.hit.name}: s = {s}, p = {p}, q = {q}")
    tol = mp.mpf(args.tol)
    flags = (0, 0, 0, 0)
    zeros = set()
    if kind == "kernel3":
        if args.gauge:
            A = to_gauge(A, b)
            print(f"  gauge a_i1 = 0: largest coefficient {mp.nstr(max(abs(v) for r in A[1:] for v in r), 5)}")
        if detect_mode(s, A, b, tol) != "col2" or q != 8:
            sys.exit("  the kind kernel3 needs C(2), D(1), the column condition and q = 8; try --gauge")
        flags = FLAGS["col2"]
        zeros = {("b", 1), ("b", 2)} | {(i, 1) for i in range(3, s)}
    ev = Evaluator([[Value(x) for x in r] for r in A], [Value(x) for x in b], Value(mp.mpf(1)))
    rels = {"deformed": relations_deformed, "order4": relations_order4, "kernel3": relations_kernel3}[kind](ev, p, q, tol)
    for sup, exact, x in rels:
        print(f"  {'exact ' if exact else ''}relation: " + ", ".join(f"{mp.nstr(a, 5)} t{t}" for a, t in zip(x, sup)))
    if kind == "kernel3":
        pairs, steps, used, total = [(3, 7)] * (p == 4) + KERNEL_PAIRS, [], {(0, 9), (1, 9)}, 84
        if s == 11:
            pairs, used = pairs + [(13, 13), (13, 12)], {(0, 10)}
        cls = [0, 4] if p == 4 else [0, 4, 8, 10]
    else:
        pairs, steps, used, total = plan(p, q, [r[:2] for r in rels], lambda k, t: abs(rels[k][2][t]) > 1e-6)
        print(f"  {len(pairs)} of {total} free trees are kept; {len(steps)} steps derive the others")
        cls = [i for i in TREES if ORDER[i] <= p]

    # --- the system -----------------------------------------------------------------------------------------------
    d = q
    pos = [(i, j) for i in range(s) for j in range(i)] + [("b", i) for i in range(s)]
    pos += [("l", k, t) for k, r in enumerate(rels) for t in range(len(r[0]) - 1)]
    x = {(i, j): A[i][j] for i in range(s) for j in range(i)}
    x.update({("b", i): b[i] for i in range(s)})
    x.update({t: mp.mpf(0) for t in zeros})
    pos = [t for t in pos if t not in zeros]
    x.update({("l", k, t): v for k, r in enumerate(rels) for t, v in enumerate(r[2])})

    def equations(entry, one, omega, skip):
        Ax, bx = [[entry((i, j)) for j in range(i)] for i in range(s)], [entry(("b", i)) for i in range(s)]
        e = Evaluator(Ax, bx, one)
        out = system(flags, s, d, [], Ax, bx, one, omega)[0]
        out += [(f"cl{i}", res_aff({0: Fraction(-1, GAMMA[i]), i + 1: Fraction(1)}, d, e.u, one, omega)) for i in cls]
        for k, (sup, exact, _) in enumerate(rels):
            for lab, v in e.rel_eqs([(t, entry(("l", k, n))) for n, t in enumerate(sup)], d, omega, exact):
                if lab != f"w{skip.get(k)}":
                    out.append((f"r{k}.{lab}", v))
        for i, j in pairs:
            out.append((f"E({i},{j})", e.epair(i, j).scale(omega ** (d + 2 - ORDER[i] - ORDER[j]))))
        return out, e

    def mp_equations(active, skip):
        z = [mp.mpf(0)] * len(active)
        ix = {t: k for k, t in enumerate(active)}

        def entry(t):
            g = z
            if t in ix:
                g = list(z)
                g[ix[t]] = mp.mpf(1)
            return MpDual(x[t], g)
        return equations(entry, MpDual(mp.mpf(1), z), 1, skip)[0]

    def jacobian(eqs):
        keep = [i for i, (_, e) in enumerate(eqs) if max(abs(g) for g in e.g) > mp.mpf(10) ** (-12)]
        sc = [mp.sqrt(mp.fsum(g * g for g in eqs[i][1].g)) for i in keep]
        return keep, np.array([[float(g / c) for g in eqs[i][1].g] for i, c in zip(keep, sc)])

    # one component of every exact relation is superfluous
    eqs = mp_equations(pos, {})
    keep, J = jacobian(eqs)
    U, sv, _ = np.linalg.svd(J)
    rank = int((sv > 1e-10 * sv[0]).sum())
    N = U[:, rank:]
    print(f"  {len(pos)} coefficients that are not fixed, {len(keep)} equations, rank {rank}")
    skip = {}
    for k, r in enumerate(rels):
        if r[1]:
            w = {i: np.linalg.norm(N[n]) for n, m in enumerate(keep) for i in range(s) if eqs[m][0] == f"r{k}.w{i}"}
            skip[k] = max(w, key=w.get)
    eqs = mp_equations(pos, skip)
    keep, J = jacobian(eqs)
    sv = np.linalg.svd(J, compute_uv=False)
    m = len(keep)
    print(f"  omitted components {skip}: {m} equations, singular values {sv[0]:.2e} ... {sv[-1]:.2e}, largest residual "
          f"{mp.nstr(max(abs(eqs[i][1].v) for i in keep), 3)}")
    if m > len(pos) or sv[-1] < 1e-9 * sv[0]:
        U, sv, _ = np.linalg.svd(J)
        for k in range(int((sv > 1e-9 * sv[0]).sum()), m):
            print("    dependency:", [(eqs[keep[i]][0], round(float(U[i, k]), 3)) for i in range(m) if abs(U[i, k]) > 1e-6])
        sys.exit("  the equations are dependent at this method; no certificate")
    cols = choose_columns(J, m)
    active = [pos[k] for k in cols]
    fixed = [t for t in pos if t not in active]
    print(f"  unknowns: {m}; fixed parameters: {[t for t in fixed]}; condition number {np.linalg.cond(J[:, cols]):.2e}")

    # --- Newton's method ------------------------------------------------------------------------------------------
    two = mp.mpf(2)
    for t in fixed:
        x[t] = mp.nint(x[t] * two ** P) / two ** P
    x0 = dict(x)
    for it in range(8):
        eqs = mp_equations(active, skip)
        F = [eqs[i][1].v for i in keep]
        dx = mp_solve([eqs[i][1].g for i in keep], F)
        for k, t in enumerate(active):
            x[t] -= dx[k]
        step = max(abs(v) for v in dx)
        print(f"  Newton step {it}: |F| = {mp.nstr(max(abs(v) for v in F), 3)}, |dx| = {mp.nstr(step, 3)}")
        if step < two ** (-2 * P):
            break
    print("  distance from the input:", mp.nstr(max(abs(x[t] - x0[t]) for t in pos if t[0] != "l"), 3))

    # --- exact integer arithmetic -----------------------------------------------------------------------------------
    n = m
    zc = [int(mp.nint(x[t] * two ** P)) for t in active]
    entries = {t: ("f", int(mp.nint(x[t] * two ** P))) for t in x}
    entries.update({t: ("v", k) for k, t in enumerate(active)})
    g0 = [0] * n

    def int_dual(t):
        e = entries[t]
        if e[0] == "f":
            return IntDual(e[1], g0, 0, 0)
        g = list(g0)
        g[e[1]] = 1
        return IntDual(zc[e[1]], g, 1, 0)

    def run(delta):
        IntDual.DELTA = delta
        one = IntDual(1, g0, 0, 0)
        eq, e = equations(int_dual, one, 2 ** P, skip)
        E = [v for _, v in eq if not (v.v == 0 and v.L == 0)]
        assert len(E) == n, (len(E), n)
        return E, e, one

    E, _, _ = run(0)
    Ji = mp.matrix([[mp.mpf(e.g[k]) for k in range(n)] for e in E]) ** -1
    big = max(abs(e.g[k]) for e in E for k in range(n))
    ok = False
    for extra in (14, 20, 28, 40):
        D = 2 ** (big.bit_length() + extra)
        Y = [[int(mp.nint(Ji[i, j] * D)) for j in range(n)] for i in range(n)]
        for ld in range(4, P):
            delta = 2 ** ld
            E, ev, one = run(delta)
            kmax = wmax = 0
            for i, y in enumerate(Y):
                v = abs(sum(a * e.v for a, e in zip(y, E)))
                L = sum(abs(a) * e.L for a, e in zip(y, E))
                kap = sum(abs(a) * e.r for a, e in zip(y, E)) + \
                    sum(abs((D if k == i else 0) - sum(a * e.g[k] for a, e in zip(y, E))) for k in range(n))
                kmax, wmax = max(kmax, kap), max(wmax, D + L)
                if not (kap < D and v + kap * delta <= D * delta):
                    break
            else:
                ok = True
                break
            if kap >= D:        # a larger box cannot help
                break
        if ok:
            break
    if not ok:
        sys.exit("  the Krawczyk test fails for all radii; increase --bits or choose another method")
    w = wmax.bit_length() + 1
    print(f"  Krawczyk test: radius 2^{ld - P}, contraction factor {float(mp.mpf(kmax) / D):.2e}, w = {w}")

    def nonzero(v):
        return abs(v.v) > v.L * delta
    info = [[(k, t) in used for t in range(len(r[0]))] for k, r in enumerate(rels)]
    if kind == "deformed":
        info[0] = [False, True, True]       # as in `deformedInfo`
    for k, t in used:
        assert nonzero(int_dual(("l", k, t)))

    # --- conditions of the next order that fail ---------------------------------------------------------------------
    fail_cl = max((i for i in TREES if ORDER[i] == p + 1), key=lambda i: abs(ev.u(i).v * GAMMA[i] - 2 ** (P * (p + 1))))
    r = res_aff({0: Fraction(-1, GAMMA[fail_cl]), fail_cl + 1: Fraction(1)}, p + 1, ev.u, one, 2 ** P)
    assert nonzero(r), "all classical conditions of order p + 1 seem to hold"
    fail_e = None
    if q + 1 <= 8:
        cand = [(INDEX[a], INDEX[c]) for o, a, c in free_trees(p, q + 1) if size(a) + size(c) == q + 3]
        fail_e = max(cand, key=lambda t: abs(ev.epair(*t).v))
        assert nonzero(ev.epair(*fail_e)), "all energy-preserving conditions of order q + 1 seem to hold"
    print(f"  failing conditions of the next order: classical, tree {fail_cl}; free tree {fail_e}")

    text = emit(name, args.hit, s, p, q, kind, P, entries, zc, delta, w, D, Y, cls, rels, info, skip, pairs, steps,
                total, fail_cl, fail_e, ld, args.gauge)
    out = args.out or OUTDIR / f"{name}.lean"
    if out.exists() and not args.force and out.read_text(encoding="utf-8") != text:
        sys.exit(f"  {out} exists and is a different certificate; choose another --name, or pass --force")
    out.write_text(text, encoding="utf-8", newline="\n")
    print("  wrote", out)
    if args.check:
        t0 = time.time()
        r = subprocess.run(["lake", "env", "lean", str(out.relative_to(HERE))], cwd=HERE)
        print(f"  Lean: {'accepted' if r.returncode == 0 else 'FAILED'} after {time.time() - t0:.0f} s")
        sys.exit(r.returncode)


def emit(name, hit, s, p, q, kind, P, entries, zc, delta, w, D, Y, cls, rels, info, skip, pairs, steps, total, fail_cl,
         fail_e, ld, gauged) -> str:
    def ent(t):
        k, v = entries[t]
        return f"{k} {v}" if v >= 0 else f"{k} ({v})"
    rows = ",\n    ".join("[" + ", ".join(ent((i, j)) for j in range(i)) + "]" for i in range(s))
    bs = ", ".join(ent(("b", i)) for i in range(s))
    Ys = ",\n".join("    [" + wrap([str(v) for v in r], 5).lstrip() + "]" for r in Y)
    rs = []
    for k, (sup, exact, _) in enumerate(rels):
        terms = ",\n      ".join(f"({t}, {ent(('l', k, n))}, {str(info[k][n]).lower()})" for n, t in enumerate(sup))
        sk = f"some {skip[k]}" if k in skip else "none"
        rs.append(f"⟨{str(exact).lower()}, {sk}, [\n      {terms}]⟩")
    try:
        src = hit.resolve().relative_to(HERE.parent).as_posix()
    except ValueError:
        src = hit.name
    deformed = kind == "deformed"
    kernel3 = kind == "kernel3"
    shared = kernel3 or deformed and len(rels) == 1
    der = "" if shared else f"""
/-- The derivation of the other {total - len(pairs)} free trees from the relations and the {len(pairs)} free trees of the
certificate. -/
def steps : List RStep := [
{wrap(steps, 2)}]

set_option maxRecDepth 100000 in
theorem derivation : checkDerivation {p} {q} (cert.rels.map RelEntry.info) cert.pairs steps = true := by decide +kernel
"""
    dname = f"RelData.deformed_derivation_{q}" if shared else "derivation"
    concl = []
    if deformed:
        concl += ["absc A 1 ≠ 0", "DeformedC2D1 A b (absc A 1)"]
    concl += [f"HasOrder A b {p}", f"¬ HasOrder A b {p + 1}", f"HasEnergyOrder A b {q}"]
    if fail_e:
        concl.append(f"¬ HasEnergyOrder A b {q + 1}")
    tail = ", hq' rfl⟩" if fail_e else "⟩"
    conclusion = " ∧ ".join(concl)
    if len(conclusion) > 110:
        conclusion = " ∧ ".join(concl[:4]) + " ∧\n    " + " ∧ ".join(concl[4:])
    hq = "hq'" if fail_e else "-"
    if deformed:
        call = f"cert.sound_deformed (by decide +kernel) {dname}\n    (by norm_num) (by norm_num) cert_deformed (by norm_num) cert_check"
        proof = f"""  obtain ⟨A, b, hA, hb, he, h0, hd, hp, hp', hq, {hq}⟩ := {call}
  exact ⟨A, b, hA, hb, he, h0, hd, hp, hp', hq{tail}"""
        extra = """
/-- The first relation is the deformed pair. -/
theorem cert_deformed : cert.checkDeformed = true := by decide +kernel
"""
    elif kernel3:
        proof = f"""  obtain ⟨A, b, hA, hb, he, -, -, hp, hq, hp', {hq}⟩ := cert.sound_class Collapse.col2_rel{'11' * (s == 11)}_{p}_{q} cert_check
  exact ⟨A, b, hA, hb, he, hp, hp' rfl, hq{tail}"""
        extra = ""
    else:
        call = f"cert.sound (by decide +kernel) {dname}\n    (by norm_num) (by norm_num) (by norm_num) cert_check"
        proof = f"""  obtain ⟨A, b, hA, hb, he, -, hp, hq, hp', {hq}⟩ := {call}
  exact ⟨A, b, hA, hb, he, hp, hp' rfl, hq{tail}"""
        extra = ""
    gauge = "\nin the gauge `aᵢ₁ = 0`, `i ≥ 3` (same elementary weights up to order 8, same stability polynomial)" if gauged else ""
    return f"""import PepRK.RelCert{chr(10) + 'import PepRK.CollapseRel' + '11' * (s == 11) if kernel3 else ''}

/-!
# An exact method near `{src}`{gauge}

Generated by `gen_relcert.py`.  The numbers below are not trusted: the Lean kernel runs the Krawczyk test on them.
-/

namespace PepRK.Certs.{name}

private abbrev f : Int → Entry := .fix
private abbrev v : Nat → Entry := .var

/-- Certificate for an explicit method with {s} stages, classical order {p} and energy-preserving order {q}: {len(zc)} unknowns,
including the coefficients of the relations between the stage functions; all numbers are multiples of `2^(-{P})`, the
radius of the box is `2^({ld - P})`. -/
noncomputable def cert : RelCert {s} {p} {q} where
  flags := {'Mode.col2' if kind == 'kernel3' else '⟨false, false, false, false⟩'}
  basis := []
  P := {P}
  A := [
    {rows}]
  b := [{bs}]
  cls := {cls}
  rels := [
    {(',' + chr(10) + '    ').join(rs)}]
  pairs := {f"Kernel3.pairs{'11_' * (s == 11)}{p}" if kernel3 else '[' + wrap([str(t) for t in pairs], 4).lstrip() + ']'}
  z := [
{wrap([str(v) for v in zc], 4)}]
  Δ := {delta}
  w := {w}
  D := {D}
  Y := [
{Ys}]
  failCl := some {fail_cl}
  failPep := none
  failE := {f'some {fail_e}' if fail_e else 'none'}

set_option maxRecDepth 100000 in
/-- The Krawczyk test succeeds; evaluated by the Lean kernel. -/
theorem cert_check : cert.check = true := by decide +kernel
{extra}{der}
/-- There is an explicit Runge-Kutta method with {s} stages and real coefficients, of classical order {p} and
energy-preserving order {q}, whose coefficients differ from those of the centre by at most `2^({ld - P})`. -/
theorem exists_method : ∃ (A : Fin {s} → Fin {s} → ℝ) (b : Fin {s} → ℝ),
    (∀ i j, |A i j - cert.centreA i j| ≤ cert.radius) ∧ (∀ i, |b i - cert.centreB i| ≤ cert.radius) ∧ Explicit A ∧
    {conclusion} := by
{proof}

end PepRK.Certs.{name}
"""


if __name__ == "__main__":
    main()

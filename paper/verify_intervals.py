"""Existence proofs in interval arithmetic for the listed methods of classical order 2 (Theorem "existence" in Section 7).

    ../.venv/Scripts/python.exe verify_intervals.py

For a method of the class (pair) of Section 4 the free parameters are c_2..c_{s-1}, a_ij (3 <= j < i <= s-1) and, for s = 9,
the weight b_1.  The remaining equations are the quadrature conditions s < k <= q and E(T) = 0 for the free trees T with
at most q+1 vertices that are not superfluous, not stars, and have no pendant path of length two.
For s = 8, q = 8 one combination of these equations is a square, E(r.r) = pi(r)^2, where phi(r) = 0; one tree equation is
replaced by pi(r) = 0.  The Krawczyk test is carried out with the outward rounded interval arithmetic of mpmath
(mpmath.iv); derivatives are computed by forward differentiation in the same arithmetic.
Output: data/intervals.json.
"""

from __future__ import annotations

import json

import mpmath as mp
from mpmath import iv

from pep_data import LEAF, PAPER, free_trees, has_pendant_path, is_star, join, new_method, rooted_trees, rootings

BITS = 260
iv.prec = BITS
mp.mp.prec = BITS
RADIUS = mp.mpf(10) ** -40
FIXED_DIGITS = 45  # the parameters that are not solved for are fixed at decimal numbers with this many digits


class D:
    """Interval with an interval gradient."""
    __slots__ = ("v", "g")

    def __init__(self, v, g):
        self.v, self.g = v, g

    def __add__(self, o):
        if isinstance(o, D):
            return D(self.v + o.v, [a + b for a, b in zip(self.g, o.g)])
        return D(self.v + o, self.g)

    __radd__ = __add__

    def __neg__(self):
        return D(-self.v, [-a for a in self.g])

    def __sub__(self, o):
        return self + (-o)

    def __rsub__(self, o):
        return (-self) + o

    def __mul__(self, o):
        if isinstance(o, D):
            return D(self.v * o.v, [a * o.v + self.v * b for a, b in zip(self.g, o.g)])
        return D(self.v * o, [a * o for a in self.g])

    __rmul__ = __mul__

    def inv(self):
        assert not (0 in self.v), "division by an interval that contains 0"
        w = 1 / self.v
        return D(w, [-(w * w) * a for a in self.g])

    def __truediv__(self, o):
        return self * o.inv() if isinstance(o, D) else self * (1 / iv.mpf(o))

    def __rtruediv__(self, o):
        return self.inv() * o


def const(x, n):
    return D(iv.mpf(x), [iv.mpf(0)] * n)


def total(xs, zero):
    for x in xs:
        zero = zero + x
    return zero


def solve(M, rhs):
    """Gaussian elimination; the pivots are chosen by midpoints, and a pivot that contains 0 stops the run."""
    n = len(M)
    M = [row[:] + [r] for row, r in zip(M, rhs)]
    for c in range(n):
        p = max(range(c, n), key=lambda i: abs(iv.mpf(M[i][c].v).mid))
        M[c], M[p] = M[p], M[c]
        w = M[c][c].inv()
        M[c] = [x * w for x in M[c]]
        for i in range(n):
            if i != c:
                f = M[i][c]
                M[i] = [x - f * y for x, y in zip(M[i], M[c])]
    return [row[n] for row in M]


def irreducible(q):
    return [t for n in range(6, q + 2) for t, sup in free_trees(n) if not sup and not is_star(t) and not has_pendant_path(t)]


def names(s, q):
    return ([("c", i) for i in range(2, s)] + [("a", i, j) for i in range(4, s) for j in range(3, i)]
            + ([("b", 1)] if s == q + 1 else []))


def tableau(s, q, x, one):
    """The parametrisation of Section 4; x: name -> D."""
    zero = one * 0
    h = x["c", 2]
    c = {1: zero, s: one - h / 2, **{i: x["c", i] for i in range(2, s)}}
    den = (one - h).inv()
    P = {i: c[i] * (c[i] - h) * den / 2 for i in c}
    col = {i: (c[s] - c[i]) * den for i in c}  # 1 - P'(c_i)
    idx = list(range(1, s + 1))
    known = {}
    if s == q + 1:
        known[1] = x["b", 1]
        idx = idx[1:]
    n = len(idx)
    M, rhs, pw = [], [], {i: one for i in c}
    for k in range(1, n + 1):
        M.append([pw[i] for i in idx])
        rhs.append(one / k - total([known[i] * pw[i] for i in known], zero))
        pw = {i: pw[i] * c[i] for i in c}
    b = {**known, **dict(zip(idx, solve(M, rhs)))}
    a = {(2, 1): h}
    hinv, bsinv = h.inv(), b[s].inv()
    for i in range(3, s):
        for j in range(3, i):
            a[i, j] = x["a", i, j]
        a[i, 2] = (P[i] - total([a[i, j] * c[j] for j in range(3, i)], zero)) * hinv
        a[i, 1] = c[i] - total([a[i, j] for j in range(2, i)], zero)
    for j in range(1, s):
        a[s, j] = (b[j] * col[j] - total([b[i] * a[i, j] for i in range(j + 1, s)], zero)) * bsinv
    A = [[a.get((i, j), zero) for j in range(1, s + 1)] for i in range(1, s + 1)]
    return A, [b[i] for i in range(1, s + 1)], [c[i] for i in range(1, s + 1)]


class Phi:
    def __init__(self, A, b, one):
        self.A, self.b, self.one, self.zero, self.s, self.m = A, b, one, one * 0, len(b), {}
        self.um = {}

    def __call__(self, t):
        if t not in self.m:
            v = [self.one] * self.s
            for br in t:
                p = self(br)
                v = [y * total([self.A[i][j] * p[j] for j in range(i)], self.zero) for i, y in enumerate(v)]
            self.m[t] = v
        return self.m[t]

    def u(self, t):
        if t not in self.um:
            self.um[t] = total([x * y for x, y in zip(self.b, self(t))], self.zero)
        return self.um[t]

    def pi(self, t):
        r = self.one
        for br in t:
            r = r * self.u(br)
        return r

    def E(self, t):
        tot = self.zero
        for d, r in rootings(t):
            p = self.pi(r)
            tot = tot + (p if d % 2 == 0 else -p)
        return tot


def canonical(t):
    return min(r for _, r in rootings(t))


T2, T3 = join(LEAF, LEAF), join(LEAF, LEAF, LEAF)
# modulo the pair, the vectors phi(tau), |tau| <= 5, are spanned by c^m (m <= 4), Ac^2, Ac^3, c.Ac^2 and A.Ac^2
SPAN = [join(LEAF), T2, T3, join(*T3, LEAF), join(T2), join(T3), join(LEAF, T2), join(join(T2))]


def relation(phi):
    """r = sum lambda_tau tau over SPAN with phi(r) = 0 and coefficient 1 at the last tree (s = 8)."""
    s, one = phi.s, phi.one
    assert s - 1 == len(SPAN) - 1
    M = [[phi(t)[i] for t in SPAN[:-1]] for i in range(1, s)]
    rhs = [-phi(SPAN[-1])[i] for i in range(1, s)]
    return solve(M, rhs) + [one]


def merge(x, y):
    return join(*x, *y)


def system(s, q, x, one, drop=None):
    A, b, c = tableau(s, q, x, one)
    phi = Phi(A, b, one)
    out = []
    for k in range(s + 1, q + 1):
        out.append(phi.E(join(*[LEAF] * k)))
    trees = irreducible(q)
    extra = None
    if drop is not None:
        lam = relation(phi)
        out.append(total([l * phi.pi(t) for l, t in zip(lam, SPAN)], one * 0))
        # E(r.r) = pi(r)^2.  Reduce every product to irreducible trees and stars, and return the coefficient of `drop`.
        extra = (lam, phi)
    out += [phi.E(t) for t in trees if t != drop]
    return out, A, b, extra


def reduce_tree(t, p1, p2, one):
    """E(t) as a combination of trees without a pendant path: {canonical tree: coefficient} (pendant-path theorem)."""
    todo, out = {canonical(t): one}, {}
    while todo:
        t, w = todo.popitem()
        hit = None
        for _, r in rootings(t):
            if len(r) == 1 and len(r[0]) == 1:       # rooted at the leaf z; r[0] = [branch at x]
                hit = r[0][0]                        # the rest of the tree, rooted at x
                break
        if hit is None or is_star(t):
            out[t] = out[t] + w if t in out else w
            continue
        for new, coef in ((join(*hit, LEAF), p1), (join(*hit, LEAF, LEAF), p2)):
            k = canonical(new)
            todo[k] = todo[k] + w * coef if k in todo else w * coef
    return out


def coefficient_of(drop, lam, h, one):
    den = (one - h).inv()
    p1, p2 = -h * den / 2, den / 2
    tot = one * 0
    for l1, t1 in zip(lam, SPAN):
        for l2, t2 in zip(lam, SPAN):
            r = reduce_tree(merge(t1, t2), p1, p2, one)
            if canonical(drop) in r:
                tot = tot + l1 * l2 * r[canonical(drop)]
    return tot


def certify(fam):
    m = new_method(fam)
    s, q = m.s, m.q
    A0, b0 = m.mp()
    c0 = [mp.fsum(r) for r in A0]
    keys = names(s, q)
    start = {k: (c0[k[1] - 1] if k[0] == "c" else b0[0] if k[0] == "b" else A0[k[1] - 1][k[2] - 1]) for k in keys}
    drop = None
    if (s, q) == (8, 8):
        drop = irreducible(q)[-1]

    def evaluate(point, var, radius):
        n = len(var)
        one = const(1, n)
        x = {}
        for k in keys:
            if k in var:
                g = [iv.mpf(0)] * n
                g[var.index(k)] = iv.mpf(1)
                x[k] = D(iv.mpf([point[k] - radius, point[k] + radius]), g)
            else:
                x[k] = const(point[k], n)
        return system(s, q, x, one, drop) + (x["c", 2], one)

    # choose the variables by complete pivoting on the Jacobian at the stored method
    if (s, q) == (8, 8):
        # the tree that is dropped must have a nonzero coefficient in r.r
        best = None
        for t in irreducible(q):
            drop = t
            _, _, _, (lam, _), h, one = evaluate(start, keys[:1], mp.mpf(0))
            w = abs(mp.mpf(coefficient_of(t, lam, h, one).v.mid))
            if best is None or w > best[0]:
                best = (w, t)
        drop = best[1]
    F, *_ = evaluate(start, keys, mp.mpf(0))
    J = [[mp.mpf(g.mid) for g in f.g] for f in F]
    rows, var = list(range(len(J))), []
    W = [r[:] for r in J]
    for _ in range(len(J)):
        i, j = max(((i, j) for i in rows for j in range(len(keys)) if j not in var), key=lambda ij: abs(W[ij[0]][ij[1]]))
        var.append(j)
        rows.remove(i)
        for k in rows:
            f = W[k][j] / W[i][j]
            W[k] = [x - f * y for x, y in zip(W[k], W[i])]
    var = [keys[j] for j in sorted(var)]
    n = len(var)
    point = {k: (start[k] if k in var else mp.mpf(mp.nstr(start[k], FIXED_DIGITS))) for k in keys}
    for _ in range(4):  # Newton iteration in ordinary arithmetic
        F, *_ = evaluate(point, var, mp.mpf(0))
        J = mp.matrix([[mp.mpf(g.mid) for g in f.g] for f in F])
        dx = mp.lu_solve(J, -mp.matrix([mp.mpf(f.v.mid) for f in F]))
        for k, d in zip(var, dx):
            point[k] += d
    Y = mp.inverse(J)
    # the Krawczyk test
    F0, *_ = evaluate(point, var, mp.mpf(0))
    F1, A, b, extra, h, one = evaluate(point, var, RADIUS)
    if drop is not None:
        w = coefficient_of(drop, extra[0], h, one)
        assert not (0 in w.v), "the coefficient of the dropped equation may vanish"
    kappa, step = mp.mpf(0), mp.mpf(0)
    for i in range(n):
        yf = iv.mpf(0)
        for j in range(n):
            yf += iv.mpf(Y[i, j]) * F0[j].v
        rho = iv.mpf(0)
        for k in range(n):
            e = iv.mpf(1 if i == k else 0)
            for j in range(n):
                e -= iv.mpf(Y[i, j]) * F1[j].g[k]
            rho += abs(e)
        lhs = abs(yf) + rho * iv.mpf(RADIUS)
        kappa, step = max(kappa, mp.mpf(rho.b)), max(step, mp.mpf(abs(yf).b))
        assert lhs.b <= iv.mpf(RADIUS).a and rho.b < 1, (fam, i)
    # distance of the exact method from the stored tableau
    dist = max([abs(iv.mpf(A0[i][j]) - A[i][j].v).b for i in range(s) for j in range(i)]
               + [abs(iv.mpf(b0[i]) - b[i].v).b for i in range(s)])
    # u([[t]]) = 1/6 fails on the whole box, hence the classical order is exactly 2
    phi = Phi(A, b, one)
    assert not (0 in (phi.u(join(join(LEAF))) - one / 6).v)
    fails = [t for t, sup in free_trees(q + 2) if not sup and not (0 in phi.E(t).v)] if q == 7 else []
    if q == 7:
        assert fails, "PEP order q+1 is not excluded"
    return dict(unknowns=n, parameters=len(keys) - n, kappa=mp.nstr(kappa, 3), newton_step=mp.nstr(step, 3),
                radius=mp.nstr(RADIUS, 3), distance=mp.nstr(mp.mpf(dist), 3), exact_pep=bool(fails),
                solved_for=["".join(map(str, k)) for k in var])


def main():
    out = {}
    for fam in ("PEP(6,2,7)", "PEP(7,2,7)", "PEP(8,2,8)", "PEP(9,2,8)"):
        out[fam] = certify(fam)
        print(fam, {k: v for k, v in out[fam].items() if k != "solved_for"}, flush=True)
    (PAPER / "data").mkdir(exist_ok=True)
    (PAPER / "data/intervals.json").write_text(json.dumps(out, indent=1), encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()

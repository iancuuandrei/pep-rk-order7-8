"""
Last degenerate case of the s=7, q=7 no-go for C(2) (rows>=3) + D(1)  (THEORY_REPORT, Theorem 8, case A4).

If one of c3..c6 equals 1 and the aggregated weight at the node 1 vanishes (b_i+b_7=0), the visible nodes are
0 and the three interior Radau-I nodes (order 7 exactly).  The moments of X force alpha_i=0 at those three stages,
so the stage with c_i=1 has to be stage 3 (alpha_3=c3^2/2 != 0), and alpha_7=alpha_3=1/2.
Remaining unknowns: a54, a64, a65 and the split b_7.  The four equations
      K1: eps_3=0,   K2: zeta_3=0,   6a: 2 eps.c^3=3 zeta.c^2,   7a: 2 eps.c^4=4 eta.c^2
are linear in (a54,a64,a65) and do not contain b_7.  They are inconsistent if det[coefficients | rhs] != 0.
The determinants (rows scaled to unit length) are evaluated with 120 digits for the 6 orderings of the Radau nodes.
"""
import itertools
from fractions import Fraction

import mpmath as mp

mp.mp.dps = 120


def radau_cubic():
    """x^3 - e1 x^2 + e2 x - e3 orthogonal to 1,x,x^2 with weight x on (0,1), exact."""
    M = [[Fraction(1, k + 4), -Fraction(1, k + 3), Fraction(1, k + 2)] for k in range(3)]
    r = [Fraction(1, k + 5) for k in range(3)]
    n = 3
    M = [row + [v] for row, v in zip(M, r)]
    for a in range(n):
        p = next(i for i in range(a, n) if M[i][a] != 0)
        M[a], M[p] = M[p], M[a]
        M[a] = [v / M[a][a] for v in M[a]]
        for i in range(n):
            if i != a:
                f = M[i][a]
                M[i] = [v - f * w for v, w in zip(M[i], M[a])]
    return [M[i][3] for i in range(3)]


def main():
    e1, e2, e3 = radau_cubic()
    print("Radau-I cubic: x^3 - (%s) x^2 + (%s) x - (%s)" % (e1, e2, e3))
    f = lambda q: mp.mpf(q.numerator) / q.denominator
    x = [mp.re(r) for r in mp.polyroots([mp.mpf(1), -f(e1), f(e2), -f(e3)], maxsteps=500, extraprec=400)]
    nodes = [mp.mpf(0)] + x
    wt = mp.lu_solve(mp.matrix(4, 4) + mp.matrix([[v ** k if k else mp.mpf(1) for v in nodes] for k in range(4)]), mp.matrix([mp.mpf(1) / (k + 1) for k in range(4)]))
    err = max(abs(sum(wt[i] * (nodes[i] ** k if k else 1) for i in range(4)) - mp.mpf(1) / (k + 1)) for k in range(7))
    print("nodes", [mp.nstr(v, 8) for v in x], " quadrature order 7 residual", mp.nstr(err, 2))
    for perm in itertools.permutations(range(3)):
        c = {3: mp.mpf(1), 4: x[perm[0]], 5: x[perm[1]], 6: x[perm[2]]}
        b = {4: wt[1 + perm[0]], 5: wt[1 + perm[1]], 6: wt[1 + perm[2]]}

        def eqs(z):
            a54, a64, a65 = z
            a = {(4, 3): c[4] ** 2 / 2, (5, 3): c[5] ** 2 / 2 - a54 * c[4], (5, 4): a54,
                 (6, 3): c[6] ** 2 / 2 - a64 * c[4] - a65 * c[5], (6, 4): a64, (6, 5): a65}

            def D(k):  # D_k = A^T(b c^k) - b(1-c^{k+1})/(k+1), stages 3..6, D(1) used for the last stage (c=1)
                out = {}
                for j in (3, 4, 5, 6):
                    bj = b.get(j, 0)
                    # sum_{i<=6} b_i c_i^k a_ij + b_7 a_7j,  b_7 a_7j = b_j(1-c_j) - sum_{i<=6} b_i a_ij ; for j=3: b_3(1-c_3)=0
                    v = bj * (1 - c[j]) - sum(b[i] * (1 - c[i] ** k) * a[(i, j)] for i in (4, 5, 6) if i > j)
                    out[j] = v - bj * (1 - c[j] ** (k + 1)) / (k + 1)
                return out

            ep, ze, et = D(1), D(2), D(3)
            return [ep[3], ze[3], sum(2 * ep[j] * c[j] ** 3 - 3 * ze[j] * c[j] ** 2 for j in c), sum(2 * ep[j] * c[j] ** 4 - 4 * et[j] * c[j] ** 2 for j in c)]

        f0 = eqs((mp.mpf(0),) * 3)
        M = mp.matrix(4, 4)
        for k in range(3):
            e = [mp.mpf(0)] * 3
            e[k] = mp.mpf(1)
            fk = eqs(e)
            for i in range(4):
                M[i, k] = fk[i] - f0[i]
        for i in range(4):
            M[i, 3] = f0[i]
        for i in range(4):  # rows to unit length: scale-free size of the determinant
            nr = mp.sqrt(sum(M[i, k] ** 2 for k in range(4)))
            for k in range(4):
                M[i, k] /= nr
        d = mp.det(M)
        print("  c4,c5,c6 =", [mp.nstr(c[i], 6) for i in (4, 5, 6)], " normalised det =", mp.nstr(d, 8), " -> inconsistent" if abs(d) > 1e-60 else " -> CHECK")


if __name__ == "__main__":
    main()

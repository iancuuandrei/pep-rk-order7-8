"""
Defect form of the surviving PEP equations in the class C(2)+D(1)  (THEORY_REPORT, section 'defect calculus').

Let  C_m = A c^m - c^{m+1}/(m+1)          (defect of C(m+1);  delta=C_2, rho=C_3, sigma=C_4, chi=C_5)
     D_k = A^T(b c^k) - b(1-c^{k+1})/(k+1) (defect of D(k+1);  eps=D_1, zeta=D_2, eta=D_3, omega=D_4)
Then D_k . c^m = b.(c^k C_m) =: N_{k,m}.  The identities are polynomial identities in the entries of ANY real
matrix A with A1=c, Ac=c^2/2, A^T b=b(1-c) and a quadrature of order 8, so they can be tested exactly on
random rational dense A.  main() checks them in exact rational arithmetic.
"""
import random
import sys
from fractions import Fraction as F
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from solvers.algebra.explicit import dot, mul, mv, reduced_equations, weights  # noqa: E402


def defect_forms(A, b):
    """the same 14 left-hand sides as explicit.reduced_equations, written with defects only."""
    s = len(b)
    c = [sum(r) for r in A]
    one = c[0] * 0 + 1
    pw = [[one] * s]
    for _ in range(8):
        pw.append(mul(pw[-1], c))
    At = lambda w: [sum((A[i][j] * w[i] for i in range(s)), 0 * one) for j in range(s)]
    C = {m: [x - y / (m + 1) for x, y in zip(mv(A, pw[m]), pw[m + 1])] for m in range(2, 6)}
    D = {k: [x - w * (1 - y) / (k + 1) for x, w, y in zip(At(mul(b, pw[k])), b, pw[k + 1])] for k in range(1, 5)}
    N = lambda k, m: dot(b, mul(pw[k], C[m]))
    de, rh, si = C[2], C[3], C[4]
    ep, ze, et = D[1], D[2], D[3]
    Ade, Arh = mv(A, de), mv(A, rh)
    AAde = mv(A, Ade)
    return {
        "6a [t^3,[t,t]]": 2 * N(1, 3) - 3 * N(2, 2),
        "6b [[t,t],[t,t]]": -4 * dot(ep, de),
        "7a [t^4,[t,t]]": 2 * N(1, 4) - 4 * N(3, 2),
        "7b [t^3,[[t,t]]]": -2 * dot(ep, rh) - 3 * dot(ze, de),
        "7c [t,[t,t],[t,t]]": dot(b, mul(de, de)) - 4 * dot(ep, mul(c, de)),
        "8a [t^5,[t,t]]": 2 * N(1, 5) - 5 * N(4, 2),
        "8b [t^4,[t,t,t]]": 3 * N(2, 4) - 4 * N(3, 3),
        "8c [t^4,[[t,t]]]": -2 * dot(ep, si) - 4 * dot(et, de),
        "8d [t,[t,t],[t,t,t]]": dot(b, mul(de, rh)) - 2 * dot(ep, mul(c, rh)) - 3 * dot(ze, mul(c, de)),
        "8e [[t,t,t],[t,t,t]]": -6 * dot(ze, rh),
        "8f [[t,t,t],[[t,t]]]": 2 * dot(ep, Arh) - 3 * dot(ze, Ade),
        "8g [t,t,[t,t],[t,t]]": -2 * dot(b, mul(c, de, de)) + 4 * dot(ep, mul(pw[2], de)),
        "8h [t,[t,t],[[t,t]]]": dot(b, mul(de, Ade)) - 2 * dot(ep, mul(c, Ade)) + 2 * dot(At(ep), mul(c, de)),
        "8i [[[t,t]],[[t,t]]]": -4 * dot(ep, AAde),
    }, N


def random_class_member(s, rng):
    """random rational dense A with A1=c, Ac=c^2/2, A^T b=b(1-c); quadrature exact to order 8 (s>=8)."""
    nodes = rng.sample(range(-9, 30), s)
    c = [F(k, 23) for k in nodes]
    # interpolatory weights on s nodes: order >= s
    b = weights(c, list(range(s)), F(1))
    A = [[F(rng.randint(-9, 9), rng.randint(1, 7)) for _ in range(s)] for _ in range(s)]
    # fix the columns 0..s-3 of the last row by D(1), the last two columns of each row by A1=c, Ac=c^2/2
    for i in range(s - 1):
        r1 = c[i] - sum(A[i][: s - 2])
        r2 = c[i] ** 2 / 2 - sum(A[i][j] * c[j] for j in range(s - 2))
        det = c[s - 1] - c[s - 2]
        A[i][s - 2] = (r1 * c[s - 1] - r2) / det
        A[i][s - 1] = (r2 - r1 * c[s - 2]) / det
    for j in range(s):
        A[s - 1][j] = (b[j] * (1 - c[j]) - sum(b[i] * A[i][j] for i in range(s - 1))) / b[s - 1]
    assert sum(A[s - 1]) == c[s - 1] and sum(a * x for a, x in zip(A[s - 1], c)) == c[s - 1] ** 2 / 2
    return A, b


def solve_exact(M, r):
    """exact solution of an over-determined consistent system, or None."""
    m, n = len(M), len(M[0])
    M = [list(M[i]) + [r[i]] for i in range(m)]
    row, piv = 0, []
    for col in range(n):
        p = next((i for i in range(row, m) if M[i][col] != 0), None)
        if p is None:
            continue
        M[row], M[p] = M[p], M[row]
        M[row] = [x / M[row][col] for x in M[row]]
        for i in range(m):
            if i != row and M[i][col] != 0:
                f = M[i][col]
                M[i] = [x - f * y for x, y in zip(M[i], M[row])]
        piv.append(col)
        row += 1
    if any(M[i][n] != 0 for i in range(row, m)):
        return None
    x = [F(0)] * n
    for i, col in enumerate(piv):
        x[col] = M[i][n]
    return x


def main():
    """R_k = L_k + (rational combination of the double-star equations), checked on more samples than unknowns."""
    rng = random.Random(3)
    data = []
    for _ in range(17):
        A, b = random_class_member(8, rng)
        R = reduced_equations(A, b)
        L, N = defect_forms(A, b)
        data.append((R, L, N))
    base = ["6a [t^3,[t,t]]", "7a [t^4,[t,t]]", "8a [t^5,[t,t]]", "8b [t^4,[t,t,t]]"]
    for k in data[0][0]:
        M = [[d[0][j] for j in base] for d in data]
        r = [d[0][k] - d[1][k] for d in data]
        x = solve_exact(M, r)
        if x is not None:
            print(f"{k:26s} = defect form" + "".join(f" + ({v})*{j[:2]}" for v, j in zip(x, base) if v != 0), "   [exact, 17 members]")
        else:
            others = [j for j in data[0][0] if j != k and not (k[:2] == "8f" and j[:2] in ("8h", "8i")) and not (k[:2] == "8h" and j[:2] == "8i") and not (k[:2] == "8i" and j[:2] == "8h")]
            x = solve_exact([[d[0][j] for j in others] for d in data], r)
            print(f"{k:26s} = defect form" + (" + ???" if x is None else "".join(f" + ({v})*{j[:2]}" for v, j in zip(x, others) if v != 0)), "  [exact, 17 members]" if x else "")


if __name__ == "__main__":
    main()